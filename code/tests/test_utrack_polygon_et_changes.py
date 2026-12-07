"""Focused synthetic checks for the ET scenario workflow."""

import csv
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import shapefile
import xarray as xr


SCRIPT = Path(__file__).resolve().parents[1] / "UTrack-Polygon_04_PropagateETchanges.py"
SPEC = importlib.util.spec_from_file_location("et_changes", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
scenario = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(scenario)
ENGINE = scenario.load_engine()


def synthetic_inputs():
    coordinates = {
        "sourcelat": [0.0, 30.0],
        "sourcelon": [0.0, 180.0],
        "targetlat": [0.0, 30.0],
        "targetlon": [0.0, 180.0],
    }
    values = np.zeros((2, 2, 2, 2))
    values[0, 0] = [[0.5, 0.25], [0.25, 0]]
    values[1, 1] = [[0.1, 0.2], [0.3, 0.4]]
    flow = xr.DataArray(values, dims=tuple(coordinates), coords=coordinates, name="moisture_flow")
    era5 = xr.Dataset(
        {
            "ERA5_ET": (("lat", "lon"), [[1000.0, 100.0], [100.0, 2000.0]], {"units": "m^3"}),
            "ERA5_TP": (("lat", "lon"), [[100.0, 200.0], [400.0, 800.0]], {"units": "m^3"}),
        },
        coords={"lat": [0.0, 30.0], "lon": [0.0, 180.0]},
    )
    return flow, era5


class PropagationTests(unittest.TestCase):
    def calculate(self, reductions=(0.01, -0.02), batch_size=1, encoding="fraction", inputs=None):
        flow, era5 = synthetic_inputs() if inputs is None else inputs
        return scenario.propagate_month(
            flow, era5, np.array([0, 1]), np.array([0, 1]),
            np.array(reductions), batch_size, encoding, ENGINE,
        )

    def test_hand_computed_changes_and_batch_invariance(self):
        # Source ET changes are -10 and +40 m3.
        expected = np.array([[-1.0, 5.5], [9.5, 16.0]])
        result = self.calculate()
        np.testing.assert_allclose(result.precipitation_change_m3, expected)
        np.testing.assert_allclose(result.precipitation_change_prc, expected / [[100, 200], [400, 800]])
        np.testing.assert_allclose(
            result.precipitation_change_mm,
            expected * 1000 / result.receiving_cell_area_m2,
        )
        xr.testing.assert_identical(result, self.calculate(batch_size=2))
        self.assertEqual(result.precipitation_change_prc.attrs["units"], "1")
        self.assertEqual(result.precipitation_change_mm.dims, ("targetlat", "targetlon"))

    def test_zero_and_one_percent_reduction(self):
        np.testing.assert_array_equal(self.calculate((0, 0)).precipitation_change_mm, np.zeros((2, 2)))
        result = self.calculate((0.01, 0))
        self.assertAlmostEqual(float(result.precipitation_change_m3[0, 0]), -5)
        self.assertAlmostEqual(float(result.precipitation_change_prc[0, 0]), -0.05)

    def test_encoded_flow_and_unavailable_links(self):
        flow, era5 = synthetic_inputs()
        encoded = xr.where(flow > 0, -10 * np.log(flow.where(flow > 0, 1)), 0)
        result = self.calculate(encoding="encoded-log", inputs=(encoded, era5))
        np.testing.assert_allclose(result.precipitation_change_m3, self.calculate().precipitation_change_m3)
        encoded.values[0, 0, 0, 0] = 255
        with self.assertWarnsRegex(UserWarning, "1 unavailable"):
            result = self.calculate(encoding="encoded-log", inputs=(encoded, era5))
        self.assertEqual(result.attrs["unavailable_flow_link_count"], 1)
        self.assertAlmostEqual(float(result.precipitation_change_m3[0, 0]), 4)

    def test_zero_and_missing_precipitation(self):
        flow, era5 = synthetic_inputs()
        era5.ERA5_TP.values[0] = [0, np.nan]
        with self.assertWarnsRegex(UserWarning, "2 zero/missing"):
            result = self.calculate(inputs=(flow, era5))
        self.assertTrue(np.isnan(result.precipitation_change_prc.values[0]).all())
        self.assertTrue(np.isfinite(result.precipitation_change_mm).all())

    def test_invalid_scientific_inputs(self):
        for name, bad_value in (("ERA5_ET", np.nan), ("ERA5_ET", -1), ("ERA5_TP", -1), ("ERA5_TP", np.inf)):
            with self.subTest(name=name, value=bad_value):
                flow, era5 = synthetic_inputs()
                era5[name].values[0, 0] = bad_value
                with self.assertRaises(ValueError):
                    self.calculate(inputs=(flow, era5))
        for value in (-0.1, np.nan, 1.1):
            flow, era5 = synthetic_inputs()
            flow.values[0, 0, 0, 0] = value
            with self.assertRaisesRegex(ValueError, "invalid values"):
                self.calculate(inputs=(flow, era5))
        flow, era5 = synthetic_inputs()
        era5.ERA5_TP.attrs["units"] = "mm"
        with self.assertRaisesRegex(ValueError, "volumes in m3"):
            self.calculate(inputs=(flow, era5))
        with self.assertRaisesRegex(ValueError, "finite and <= 1"):
            self.calculate((1.1, 0))

    def test_grid_mismatch(self):
        flow, era5 = synthetic_inputs()
        era5 = era5.assign_coords(lon=[1.0, 181.0])
        with self.assertRaisesRegex(ValueError, "grids do not match"):
            self.calculate(inputs=(flow, era5))

    def test_area_latitude_dependence_and_global_polar_closure(self):
        flow, _ = synthetic_inputs()
        area = scenario.receiving_cell_areas(flow)
        expected = scenario.EARTH_RADIUS_M**2 * np.pi * 2 * np.sin(np.deg2rad(15))
        self.assertAlmostEqual(float(area[0, 0]) / expected, 1)
        self.assertLess(float(area[1, 0]), float(area[0, 0]))
        grid = xr.Dataset(coords={"targetlat": np.arange(90, -90, -0.5), "targetlon": np.arange(0, 360, 0.5)})
        global_area = scenario.receiving_cell_areas(grid)
        self.assertTrue(bool((global_area > 0).all()))
        self.assertAlmostEqual(float(global_area.sum()) / (4 * np.pi * scenario.EARTH_RADIUS_M**2), 1)
        reversed_grid = grid.isel(targetlat=slice(None, None, -1), targetlon=slice(None, None, -1))
        xr.testing.assert_equal(
            scenario.receiving_cell_areas(reversed_grid),
            global_area.isel(targetlat=slice(None, None, -1), targetlon=slice(None, None, -1)),
        )
        with self.assertRaisesRegex(ValueError, "regularly spaced"):
            scenario.receiving_cell_areas(grid.assign_coords(targetlat=np.arange(360)**2))

    def test_source_coordinate_mapping(self):
        flow, _ = synthetic_inputs()
        lat, lon = scenario.source_indices(np.array([[30, -180], [0, 360]]), flow, ENGINE)
        np.testing.assert_array_equal(lat, [1, 0])
        np.testing.assert_array_equal(lon, [1, 0])
        for centers in (np.array([[1, 0]]), np.array([[0, 0], [0, 360]])):
            with self.assertRaises(ValueError):
                scenario.source_indices(centers, flow, ENGINE)


class TableAndCliTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.table = self.root / "scenario.csv"

    def write_table(self, rows, fields=("cellid", "month", "custom_reduction", "unused")):
        with self.table.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(fields)
            writer.writerows(rows)

    def write_polygons(self, ids=(22, 11)):
        path = self.root / "sources.shp"
        with shapefile.Writer(str(path)) as writer:
            writer.field("cellid", "N", decimal=0)
            for cellid in ids:
                lat, lon = (30, -180) if cellid == 22 else (0, 0)
                writer.poly([[
                    (lon - 0.25, lat - 0.25), (lon - 0.25, lat + 0.25),
                    (lon + 0.25, lat + 0.25), (lon + 0.25, lat - 0.25),
                    (lon - 0.25, lat - 0.25),
                ]])
                writer.record(cellid)
        return path

    def test_explicit_arbitrary_column_selection(self):
        self.write_table([[11, 1, 0.01, -0.5], [22, 1, -0.02, "NA"]])
        self.assertEqual(scenario.read_scenario_table(self.table, "custom_reduction"), {(11, 1): 0.01, (22, 1): -0.02})
        self.assertEqual(scenario.read_scenario_table(self.table, "unused"), {(11, 1): -0.5, (22, 1): None})
        with self.assertRaisesRegex(ValueError, "missing required columns"):
            scenario.read_scenario_table(self.table, "ET_irr_prc")

    def test_invalid_rows_and_explicit_missing_values(self):
        for value in ("", "NA", "NaN", " na "):
            self.write_table([[11, 1, value, 0]])
            self.assertIsNone(scenario.read_scenario_table(self.table, "custom_reduction")[(11, 1)])
        for row in ([11, 13, 0, 0], [11, 1, 1.01, 0], [11, 1, "inf", 0],
                    [11, 1, "bad", 0], ["1.5", 1, 0, 0], [11, 1, 0]):
            self.write_table([row])
            with self.assertRaises(ValueError):
                scenario.read_scenario_table(self.table, "custom_reduction")
        self.write_table([[11, 1, 0, 0], [11, 1, 0, 0]])
        with self.assertRaisesRegex(ValueError, "duplicate cellid/month"):
            scenario.read_scenario_table(self.table, "custom_reduction")
        self.write_table([[11, 1, 0, 0]], fields=("cellid", "month", "custom_reduction", "custom_reduction"))
        with self.assertRaisesRegex(ValueError, "duplicate column"):
            scenario.read_scenario_table(self.table, "custom_reduction")

    def test_coverage_and_duplicate_polygon_ids(self):
        changes = {(11, month): None for month in range(1, 13)}
        scenario.validate_coverage(changes, np.array([11]))
        del changes[(11, 2)]
        with self.assertRaisesRegex(ValueError, "Missing"):
            scenario.validate_coverage(changes, np.array([11]))
        changes[(33, 2)] = 0
        with self.assertRaisesRegex(ValueError, "unexpected"):
            scenario.validate_coverage(changes, np.array([11]))
        with self.assertRaisesRegex(ValueError, "unique cellid"):
            scenario.read_source_polygons(self.write_polygons(ids=(11, 11)))

    def fixture_command(self):
        polygon = self.write_polygons()
        self.write_table([
            [cellid, month, ("NA" if month == 2 and cellid == 22 else reduction), 0.9]
            for month in reversed(range(1, 13))
            for cellid, reduction in ((11, 0.01), (22, -0.02))
        ])
        flow, era5 = synthetic_inputs()
        for month in range(1, 13):
            flow.to_dataset().to_netcdf(self.root / f"utrack_climatology_0.5_{month:02d}.nc")
            era5.to_netcdf(self.root / f"ERA5_{month:02d}_0.5_volumes_corrected.nc")
        return [
            sys.executable, str(SCRIPT), "--scenario-table", str(self.table),
            "--et-change-column", "custom_reduction", "--polygon-grid-file", str(polygon),
            "--utrack-directory", str(self.root), "--era5-directory", str(self.root),
            "--output-directory", str(self.root / "output"), "--flow-encoding", "fraction", "--batch-size", "1",
        ]

    def test_twelve_month_cli_roundtrip_and_exclusion(self):
        command = self.fixture_command()
        completed = subprocess.run(command, capture_output=True, text=True, check=True)
        self.assertIn("excluding 1 source cells", completed.stderr)
        paths = sorted((self.root / "output").glob("*.nc"))
        self.assertEqual(len(paths), 12)
        for month, path in enumerate(paths, 1):
            self.assertEqual(path.name, f"utrack_polygon_ETchanges_month_{month:02d}.nc")
            with xr.open_dataset(path) as result:
                expected = [[-5, -2.5], [-2.5, 0]] if month == 2 else [[-1, 5.5], [9.5, 16]]
                np.testing.assert_allclose(result.precipitation_change_m3, expected)
                np.testing.assert_allclose(result.precipitation_change_prc, np.array(expected) / [[100, 200], [400, 800]])
                self.assertEqual(dict(result.sizes), {"targetlat": 2, "targetlon": 2})
                self.assertEqual(result.attrs["month"], month)
                self.assertEqual(result.attrs["et_change_column"], "custom_reduction")
                self.assertEqual(result.attrs["excluded_source_cell_count"], int(month == 2))
                self.assertEqual(result.attrs["excluded_source_cellids"], "22" if month == 2 else "")
                self.assertEqual(result.precipitation_change_mm.attrs["units"], "mm month-1")
                self.assertEqual(result.precipitation_change_prc.attrs["units"], "1")
        ids, centers = scenario.read_source_polygons(self.root / "sources.shp")
        np.testing.assert_array_equal(ids, [22, 11])
        np.testing.assert_array_equal(centers, [[30, -180], [0, 0]])

    def test_cli_missing_column_argument_and_all_missing_month(self):
        command = self.fixture_command()
        column_index = command.index("--et-change-column")
        no_column = command[:column_index] + command[column_index + 2:]
        completed = subprocess.run(no_column, capture_output=True, text=True)
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn("--et-change-column", completed.stderr)
        self.write_table([[cellid, month, "NA", 0] for cellid in (11, 22) for month in range(1, 13)])
        completed = subprocess.run(command, capture_output=True, text=True)
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn("all source ET changes are missing", completed.stderr)
        self.assertFalse((self.root / "output").exists())

    def test_notebook_syntax_and_command_wiring(self):
        notebook = json.loads(SCRIPT.with_name("UTrack-Polygon_RunScript.ipynb").read_text(encoding="utf-8"))
        cells = ["".join(cell["source"]) for cell in notebook["cells"] if cell["cell_type"] == "code"]
        for index, code in enumerate(cells):
            compile(code, f"notebook-cell-{index}", "exec")
        namespace = {"__file__": str(SCRIPT)}
        exec(cells[0], namespace)
        namespace.update(
            et_changes_script=SCRIPT, scenario_table=self.table, et_change_column="arbitrary",
            polygon_grid_file=self.root / "sources.shp", utrack_directory=self.root,
            era5_directory=self.root, et_changes_output_directory=self.root / "out",
            flow_encoding="fraction", batch_size=2,
        )
        from unittest.mock import patch
        with patch("subprocess.run") as run:
            exec(cells[-1], namespace)
        args = run.call_args.args[0]
        self.assertEqual(args[args.index("--et-change-column") + 1], "arbitrary")
        self.assertEqual(args[0], sys.executable)
        self.assertTrue(run.call_args.kwargs["check"])

    def test_notebook_reuses_sheds_and_allows_explicit_recalculation(self):
        from unittest.mock import patch

        notebook = json.loads(SCRIPT.with_name("UTrack-Polygon_RunScript.ipynb").read_text(encoding="utf-8"))
        cells = {cell["id"]: "".join(cell["source"]) for cell in notebook["cells"]}
        self.assertIn("recalculate_polygon_sheds = False", cells["246f32a9"])
        namespace = {}
        exec(cells["6a4f29ab"], namespace)
        namespace.update(
            recalculate_polygon_sheds=False,
            polygon_engine_script=SCRIPT.with_name("UTrack-Polygon_01_MonthlyP+Eshed.py"),
            precipitationshed_script=SCRIPT.with_name("UTrack-Polygon_02_CalculateMonthlyP+Esheds.py"),
            polygon_grid_file=self.root / "sources.shp",
            utrack_directory=self.root, era5_directory=self.root,
            precipitationshed_output_directory=self.root / "precipitationshed",
            evaporationshed_output_directory=self.root / "evaporationshed",
            flow_encoding="fraction", batch_size=2,
        )
        for shed in ("precipitationshed", "evaporationshed"):
            directory = self.root / shed
            directory.mkdir()
            for month in range(1, 13):
                (directory / f"utrack_polygon_{shed}_month_{month:02d}.nc").touch()
        with patch("subprocess.run") as run, patch("builtins.print") as report:
            exec(cells["318fdac2"], namespace)
            run.assert_not_called()
            self.assertIn("Reusing all 24", report.call_args.args[0])
        missing = self.root / "evaporationshed" / "utrack_polygon_evaporationshed_month_12.nc"
        missing.unlink()
        with patch("subprocess.run") as run:
            with self.assertRaisesRegex(FileNotFoundError, "recalculate_polygon_sheds = True") as error:
                exec(cells["318fdac2"], namespace)
            self.assertIn(str(missing), str(error.exception))
            run.assert_not_called()
        namespace["recalculate_polygon_sheds"] = True
        with patch("subprocess.run") as run:
            exec(cells["318fdac2"], namespace)
        self.assertEqual(run.call_count, 2)
        self.assertEqual(run.call_args_list[0].args[0][1], str(namespace["polygon_engine_script"]))
        self.assertEqual(run.call_args_list[1].args[0][1], str(namespace["precipitationshed_script"]))
        self.assertTrue(all(call.kwargs["check"] for call in run.call_args_list))


if __name__ == "__main__":
    unittest.main()
