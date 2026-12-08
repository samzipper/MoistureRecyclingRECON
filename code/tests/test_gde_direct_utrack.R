# Run from the repository root with Rscript code/tests/test_gde_direct_utrack.R.
source(file.path("code", "GDE_05_TrackETgwUTrack.R"))

expect_error <- function(expr, pattern) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}

run_tests <- function() {
  directory <- tempfile("gde-direct-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  cells <- tibble(
    cellid = 101:105, latitude = c(1, 1, 0, 0, 0),
    longitude = c(0, 1, -0.5, 0, 0.5)
  ) |>
    mutate(coordinate_key = coordinate_key(latitude, longitude))
  tiles_directory <- file.path(directory, "tiles")
  dir.create(tiles_directory)
  tile <- tibble(cellid = c(101L, 102L, 104L, 105L), tile = "n00e000", area_m2 = 10)
  for (m in 1:12) {
    tile[[sprintf("ET_m3_%02d", m)]] <- 100
    tile[[sprintf("ETgw_m3_%02d", m)]] <- c(20, 10, 0.001, 0.0001)
  }
  write_csv(tile, file.path(tiles_directory, "GDE_04_ETgwByERA_n00e000.csv"))
  tile <- tile[1, ]
  tile$tile <- "n00e005"
  write_csv(tile, file.path(tiles_directory, "GDE_04_ETgwByERA_n00e005.csv"))
  # Neither spelling of a previous combined output may be counted as a tile.
  write_csv(tile, file.path(tiles_directory, "GDE_04_ETgwByERA-AllCells.csv"))
  write_csv(tile, file.path(tiles_directory, "GDE_04_ETgwByERA_AllCells.csv"))
  etgw <- summarize_etgw_tiles(tiles_directory, cells)
  stopifnot(etgw$ET_m3_01[etgw$cellid == 101] == 200,
            etgw$ETgw_m3_01[etgw$cellid == 101] == 40)

  lon <- ncdf4::ncdim_def("lon", "degrees_east", c(0, 0.5, 1, 359.5))
  lat <- ncdf4::ncdim_def("lat", "degrees_north", c(1, 0))
  era_file <- file.path(directory, "ERA5_01_0.5_volumes_corrected.nc")
  nc <- ncdf4::nc_create(era_file, list(
    ncdf4::ncvar_def("ERA5_ET", "m^3", list(lon, lat)),
    ncdf4::ncvar_def("ERA5_TP", "m^3", list(lon, lat))
  ))
  ncdf4::ncvar_put(nc, "ERA5_ET", matrix(seq_len(8) * 1000, 4))
  ncdf4::ncvar_put(nc, "ERA5_TP", matrix(seq_len(8) * 2000, 4))
  ncdf4::nc_close(nc)
  summary <- build_era_summary(cells, etgw, directory, months = 1L)
  stopifnot(nrow(summary) == 5,
            identical(summary$evaporation_m3, c(1000, 3000, 8000, 5000, 6000)),
            identical(summary$precipitation_m3, 2 * summary$evaporation_m3),
            is.na(summary$ETgw_m3[summary$cellid == 103]))
  missing_etgw <- etgw
  missing_etgw$ETgw_m3_01[1] <- NA_real_
  stopifnot(is.na(build_era_summary(cells, missing_etgw, directory, 1L)$ETgw_prc[1]))
  nc <- ncdf4::nc_open(era_file, write = TRUE)
  ncdf4::ncatt_put(nc, "ERA5_ET", "units", "mm")
  ncdf4::nc_close(nc)
  expect_error(read_era_month(1L, cells, directory), "units m\\^3")

  axes <- c("targetlon", "targetlat", "sourcelon", "sourcelat")
  dimensions <- list(
    ncdf4::ncdim_def("targetlon", "degrees_east", c(0, 0.5, 1, 359.5)),
    ncdf4::ncdim_def("targetlat", "degrees_north", c(1, 0)),
    ncdf4::ncdim_def("sourcelon", "degrees_east", c(0, 0.5, 1, 359.5)),
    ncdf4::ncdim_def("sourcelat", "degrees_north", c(1, 0))
  )
  encoded <- array(0, c(4, 2, 4, 2))
  encoded[, , 1, 1] <- c(8, 15, 120, 0, 9, 20, 0, 0)
  encoded[, , 3, 1] <- c(10, 11, 0, 0, 17, 100, 0, 0)
  encoded[, , 1, 2] <- c(15, 9, 11, 0, 4, 0, 0, 0)
  encoded[, , 2, 2] <- c(10, 0, 0, 0, 0, 0, 0, 0)
  utrack_file <- file.path(directory, "utrack_climatology_0.5_01.nc")
  write_utrack <- function(values, order = 1:4) {
    nc <- ncdf4::nc_create(utrack_file, ncdf4::ncvar_def(
      "moisture_flow", "fraction of evaporation", dimensions[order],
      missval = -9999, prec = "double"
    ))
    ncdf4::ncvar_put(nc, "moisture_flow", aperm(values, order))
    ncdf4::nc_close(nc)
  }
  write_utrack(encoded)
  actual <- track_month(summary, 1L, utrack_file, chunk_size = 4L)

  # Use the old step 05, then the old step 07 Cartesian-join calculation.
  legacy <- new.env()
  source(file.path("code", "GDE_05_UTrack-CellToCell.R"), local = legacy)
  legacy$utrack_directory <- directory
  legacy$output_directory <- file.path(directory, "legacy")
  source_cells <- cells |> filter(cellid %in% etgw$cellid)
  legacy$run_month(1L, source_cells, cells, min_frac = 1e-4)
  links <- read_csv(file.path(legacy$output_directory, "GDE_05_UTrack-CellToCell_01.csv"),
                    show_col_types = FALSE)
  source_data <- summary |>
    mutate(ETgw_prc = ETgw_m3 / ET_m3) |>
    filter(ETgw_prc >= 1e-5)
  links <- links |> filter(cellid_source %in% source_data$cellid, cellid_sink != -9999)
  pairs <- expand.grid(cellid_source = source_data$cellid,
                       cellid_sink = unique(links$cellid_sink))
  expected <- links |>
    right_join(pairs, by = c("cellid_source", "cellid_sink")) |>
    replace_na(list(fraction_sourceEvapToSink = 0)) |>
    left_join(dplyr::select(source_data, cellid, evaporation_m3, ETgw_prc),
              by = c("cellid_source" = "cellid")) |>
    mutate(contribution = fraction_sourceEvapToSink * evaporation_m3 * ETgw_prc) |>
    group_by(cellid_sink) |>
    summarize(precipAtSinkFromETgw_m3 = sum(contribution), .groups = "drop") |>
    right_join(dplyr::select(summary, cellid, precipitation_m3),
               by = c("cellid_sink" = "cellid")) |>
    rename(precipitation_m3_ERA = precipitation_m3) |>
    mutate(month = 1L) |>
    replace_na(list(precipAtSinkFromETgw_m3 = 0)) |>
    arrange(cellid_sink)
  stopifnot(isTRUE(all.equal(actual, expected, tolerance = 1e-12)),
            actual$precipAtSinkFromETgw_m3[actual$cellid_sink == 103] == 0)

  # Chunk boundaries, axis order, and supported encodings must not change totals.
  stopifnot(isTRUE(all.equal(actual, track_month(summary, 1L, utrack_file, chunk_size = 1L))))
  write_utrack(encoded, c(4, 2, 3, 1))
  stopifnot(isTRUE(all.equal(actual, track_month(summary, 1L, utrack_file))))
  write_utrack(decode_flow(encoded, "encoded-log"))
  stopifnot(isTRUE(all.equal(actual, track_month(summary, 1L, utrack_file, encoding = "fraction"))))
  one_source <- summary
  one_source$ETgw_m3[one_source$cellid != 101] <- 0
  cutoff_flow <- encoded * 0
  cutoff_flow[, , 1, 1] <- c(0.0002, 0.0001, 0.00020002, 0, 1.99949998, 0, 0, 0)
  write_utrack(cutoff_flow)
  cutoff_result <- track_month(one_source, 1L, utrack_file, encoding = "fraction")
  stopifnot(cutoff_result$precipAtSinkFromETgw_m3[1] == 0,
            abs(cutoff_result$precipAtSinkFromETgw_m3[2] - 0.020002) < 1e-12,
            abs(cutoff_result$precipAtSinkFromETgw_m3[4] - 199.949998) < 1e-12)
  zero <- summary
  zero$ETgw_m3 <- 0
  stopifnot(all(track_month(zero, 1L, "not-needed.nc")$precipAtSinkFromETgw_m3 == 0))
  bad <- summary
  bad$longitude[1] <- 40
  expect_error(track_month(bad, 1L, utrack_file), "do not match")
  bad <- summary
  bad$ET_m3[1] <- 0
  expect_error(track_month(bad, 1L, utrack_file), "Nonfinite ETgw/ET")
  write_utrack(encoded * 0)
  expect_error(track_month(summary, 1L, utrack_file), "no finite positive")

  output <- write_sink_month(actual, 1L, file.path(directory, "output"))
  reread <- read.csv(output, row.names = 1)
  stopifnot(identical(names(reread), names(actual)),
            isTRUE(all.equal(reread, as.data.frame(actual), check.attributes = FALSE)))
  # These are the exact columns selected by GDE_08_VisualizeETgwPrecip.R.
  visualization_input <- read_csv(output, show_col_types = FALSE) |>
    dplyr::select(cellid = cellid_sink, precipAtSinkFromETgw_m3, precipitation_m3_ERA, month)
  stopifnot(nrow(visualization_input) == 5,
            isTRUE(all.equal(visualization_input$precipAtSinkFromETgw_m3,
                             actual$precipAtSinkFromETgw_m3, tolerance = 1e-12)))
  message("All direct UTrack workflow tests passed.")
}

run_tests()
