## Combine GDE_04a tile outputs and monthly ERA5 volumes on the polygon grid.
# Replaces GDE_04b_SummarizeETgwByERA.R and GDE_06_MonthlyERASummary.R.
# Run this script before GDE_05_TrackETgwUTrack.R.

source(file.path("code", "paths+packages.R"))

polygon_grid_file <- file.path("data", "ERA5_grid", "ERA5_grid_Global-Land-NoPoles.shp")
etgw_directory <- file.path(path_data, "RohdeEtAl_GDEs", "SZ_Analysis", "GDE_04_ETgwByERA")
era5_directory <- file.path(path_data, "RECON")
era_summary_file <- file.path(
  path_data, "RohdeEtAl_GDEs", "SZ_Analysis", "GDE_04b_ERAsummary.csv"
)

coordinate_key <- function(latitude, longitude) {
  paste(
    formatC(latitude, format = "f", digits = 6),
    formatC((longitude + 180) %% 360 - 180, format = "f", digits = 6),
    sep = "|"
  )
}

read_grid_centres <- function(grid_file) {
  if (!file.exists(grid_file)) {
    stop("Grid shapefile not found: ", grid_file)
  }
  grid <- st_read(grid_file, quiet = TRUE)
  if (is.na(st_crs(grid))) {
    st_crs(grid) <- 4326
  } else {
    grid <- st_transform(grid, 4326)
  }
  if (!("cellid" %in% names(grid))) {
    stop(grid_file, " must contain a cellid field.")
  }
  cellid <- grid$cellid
  if (nrow(grid) == 0 || anyNA(cellid) || any(cellid != as.integer(cellid)) ||
      anyDuplicated(cellid) || any(cellid == -9999L)) {
    stop("Grid cellids must be unique, nonmissing integers other than -9999.")
  }
  centres <- t(vapply(st_geometry(grid), function(cell) {
    bbox <- st_bbox(cell)
    c(
      latitude = (bbox[["ymin"]] + bbox[["ymax"]]) / 2,
      longitude = (bbox[["xmin"]] + bbox[["xmax"]]) / 2
    )
  }, numeric(2)))
  if (any(!is.finite(centres))) {
    stop("Grid contains nonfinite grid-cell centres.")
  }
  cells <- tibble(
    cellid = as.integer(cellid),
    latitude = centres[, "latitude"],
    longitude = centres[, "longitude"],
    coordinate_key = coordinate_key(centres[, "latitude"], centres[, "longitude"])
  )
  if (anyDuplicated(cells$coordinate_key)) {
    stop("Distinct polygon cellids map to the same grid-cell centre.")
  }
  cells
}

summarize_etgw_tiles <- function(directory, grid_cells) {
  tile_files <- list.files(
    directory, pattern = "^GDE_04_ETgwByERA_[ns][0-9]+[ew][0-9]+\\.csv$",
    full.names = TRUE
  )
  if (length(tile_files) == 0) {
    stop("No GDE_04a tile CSVs found in ", directory)
  }
  required_columns <- c(
    "cellid", "area_m2", "tile", sprintf("ET_m3_%02d", 1:12),
    sprintf("ETgw_m3_%02d", 1:12)
  )
  tiles <- lapply(tile_files, function(file) {
    tile <- read_csv(file, show_col_types = FALSE)
    if (!all(required_columns %in% names(tile))) {
      stop("Missing ETgw tile columns in ", file)
    }
    if (anyNA(tile$cellid) || any(!tile$cellid %in% grid_cells$cellid)) {
      stop("ETgw tile cellids do not match the polygon grid: ", file)
    }
    dplyr::select(tile, all_of(required_columns))
  })
  bind_rows(tiles) |>
    group_by(cellid) |>
    summarize(across(-tile, \(x) sum(x, na.rm = FALSE)), .groups = "drop")
}

read_era_month <- function(month, grid_cells, directory) {
  file <- file.path(directory, sprintf("ERA5_%02d_0.5_volumes_corrected.nc", month))
  if (!file.exists(file)) {
    stop("ERA5 input file not found: ", file)
  }
  era5 <- tidync::tidync(file)
  required_variables <- c("ERA5_ET", "ERA5_TP")
  if (!all(required_variables %in% era5$variable$name)) {
    stop(file, " must contain ERA5_ET and ERA5_TP.")
  }
  for (variable in required_variables) {
    units <- era5$attribute |>
      filter(.data$variable == .env$variable, name == "units")
    if (nrow(units) != 1 || !identical(as.character(units$value[[1]]), "m^3")) {
      stop(file, ": ", variable, " must have units m^3.")
    }
  }
  volumes <- tidync::hyper_tibble(era5)
  if (!all(c("lat", "lon", required_variables) %in% names(volumes))) {
    stop(file, " must provide ERA5_ET and ERA5_TP on a lat/lon grid.")
  }
  keys <- coordinate_key(volumes$lat, volumes$lon)
  if (anyDuplicated(keys)) {
    stop(file, " contains duplicate grid-cell coordinates.")
  }
  indices <- match(grid_cells$coordinate_key, keys)
  if (anyNA(indices)) {
    stop(file, ": polygon centres do not match the ERA5 grid.")
  }
  # ERA5 values are monthly full-cell volumes, not depths or GDE-area volumes.
  result <- tibble(
    cellid = grid_cells$cellid,
    month = as.integer(month),
    evaporation_m3 = volumes$ERA5_ET[indices],
    precipitation_m3 = volumes$ERA5_TP[indices]
  )
  if (any(!is.finite(result$evaporation_m3)) ||
      any(!is.finite(result$precipitation_m3))) {
    stop(file, " contains missing or nonfinite volumes for polygon cells.")
  }
  message("Month ", sprintf("%02d", month), ": indexed ", nrow(result), " ERA5 cells.")
  result
}

build_era_summary <- function(grid_cells, etgw, directory, months = 1:12) {
  etgw_long <- etgw |>
    pivot_longer(
      cols = matches("^(ETgw_m3|ET_m3)_\\d{2}$"),
      names_to = c(".value", "month"),
      names_pattern = "(ETgw_m3|ET_m3)_(\\d{2})"
    ) |>
    mutate(month = as.integer(month), ETgw_prc = ETgw_m3 / ET_m3)
  bind_rows(lapply(months, read_era_month, grid_cells = grid_cells, directory = directory)) |>
    left_join(dplyr::select(grid_cells, -coordinate_key), by = "cellid") |>
    left_join(etgw_long, by = c("cellid", "month")) |>
    arrange(cellid, month)
}

if (sys.nframe() == 0) {
  grid_cells <- read_grid_centres(polygon_grid_file)
  etgw <- summarize_etgw_tiles(etgw_directory, grid_cells)
  monthly_summary <- build_era_summary(grid_cells, etgw, era5_directory)

  write_csv(etgw, file.path(etgw_directory, "GDE_04_ETgwByERA-AllCells.csv"))
  write_csv(monthly_summary, era_summary_file)
  message("Wrote ", nrow(monthly_summary), " cell-month records to ", era_summary_file)

  sf_grid <- st_read(polygon_grid_file, quiet = TRUE)
  sf_etgw <- monthly_summary |>
    filter(is.finite(ETgw_prc)) |>
    left_join(sf_grid, by = "cellid") |>
    st_as_sf()
  ggplot(sf_etgw, aes(fill = ETgw_prc)) +
    geom_sf(data = sf_grid, color = NA, fill = "grey85") +
    geom_sf(color = NA) +
    scale_fill_viridis_c(name = "ETgw [%]", direction = -1) +
    facet_wrap(~month) +
    labs(title = "Dryland GDE ETgw as % of monthly ET (grey = not analyzed)") +
    theme(axis.text = element_blank(), legend.position = "bottom")
  ggsave(file.path("figures+tables", "GDE_04b_MapETgwByPixel.png"),
         width = 260, height = 120, units = "mm")
}
