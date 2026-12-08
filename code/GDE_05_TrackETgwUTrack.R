## Track GDE ETgw directly through monthly UTrack NetCDF blocks.
# Replaces GDE_05_UTrack-CellToCell.R and GDE_07_TrackETgwToSink.R.
# Input: GDE_04b_ERAsummary.csv; output paths/schema remain compatible with
# GDE_08_VisualizeETgwPrecip.R. No source-sink CSVs or Cartesian joins are needed.

source(file.path("code", "GDE_04b_ERAsummary.R"))

utrack_directory <- file.path(path_data, "UTrack")
path_trackETgw <- file.path(path_data, "RohdeEtAl_GDEs", "SZ_Analysis", "GDE_05_TrackETgw")
flow_encoding <- "encoded-log"
source_lon_chunk_size <- 60L
months_run <- 1:12
min_fraction <- 1e-4

decode_flow <- function(moisture_flow, encoding) {
  if (encoding == "fraction") {
    return(ifelse(moisture_flow > 0, moisture_flow, 0))
  }
  if (encoding == "encoded-log") {
    return(ifelse(moisture_flow == 0, 0, exp(-0.1 * moisture_flow)))
  }
  stop("flow_encoding must be 'encoded-log' or 'fraction'.")
}

match_axis <- function(values, axis, name, longitude = FALSE) {
  if (longitude) {
    values <- (values + 180) %% 360 - 180
    axis <- (axis + 180) %% 360 - 180
  }
  if (any(!is.finite(axis)) || anyDuplicated(round(axis, 6))) {
    stop("UTrack ", name, " coordinates must be finite and unique.")
  }
  indices <- match(round(values, 6), round(axis, 6))
  if (anyNA(indices)) {
    stop("Polygon centres do not match UTrack ", name, " coordinates.")
  }
  indices
}

track_month <- function(summary, month, utrack_file,
                        encoding = flow_encoding,
                        chunk_size = source_lon_chunk_size,
                        min_flow = min_fraction,
                        min_source = min_fraction) {
  required <- c(
    "cellid", "month", "latitude", "longitude", "ETgw_m3", "ET_m3",
    "evaporation_m3", "precipitation_m3"
  )
  if (!all(required %in% names(summary))) {
    stop("ERA summary is missing required columns; run GDE_04b_ERAsummary.R.")
  }
  if (length(month) != 1L || !is.finite(month) || !month %in% 1:12) {
    stop("month must be an integer from 1 through 12.")
  }
  if (length(chunk_size) != 1L || !is.finite(chunk_size) ||
      chunk_size < 1 || chunk_size != as.integer(chunk_size)) {
    stop("chunk_size must be a positive integer.")
  }
  for (threshold in list(min_flow, min_source)) {
    if (length(threshold) != 1L || !is.finite(threshold) ||
        threshold < 0 || threshold >= 1) {
      stop("Fraction thresholds must be between zero (inclusive) and one (exclusive).")
    }
  }
  if (!encoding %in% c("encoded-log", "fraction")) {
    stop("flow_encoding must be 'encoded-log' or 'fraction'.")
  }
  cells <- summary |> filter(.data$month == .env$month)
  if (nrow(cells) == 0 || anyNA(cells$cellid) || anyDuplicated(cells$cellid) ||
      any(!is.finite(cells$latitude)) || any(!is.finite(cells$longitude)) ||
      anyDuplicated(coordinate_key(cells$latitude, cells$longitude))) {
    stop("ERA summary must have unique cellids and finite, unique centres for each month.")
  }
  if (any(!is.finite(cells$evaporation_m3)) ||
      any(!is.finite(cells$precipitation_m3))) {
    stop("ERA volumes must be finite for every sink and source.")
  }
  source_fraction <- cells$ETgw_m3 / cells$ET_m3
  if (any(!is.na(source_fraction) & !is.finite(source_fraction))) {
    stop("Nonfinite ETgw/ET ratio in ERA summary.")
  }
  sources <- which(!is.na(source_fraction) & source_fraction >= min_source &
                     !is.na(cells$ETgw_m3) & cells$ETgw_m3 > 0)
  result <- tibble(
    cellid_sink = cells$cellid,
    precipAtSinkFromETgw_m3 = rep(0, nrow(cells)),
    precipitation_m3_ERA = cells$precipitation_m3,
    month = as.integer(month)
  )
  if (length(sources) == 0) {
    message("Month ", sprintf("%02d", month), ": no qualifying ETgw sources.")
    return(result)
  }
  if (!requireNamespace("ncdf4", quietly = TRUE)) {
    stop("Package ncdf4 is required for direct UTrack block reads.")
  }
  if (!file.exists(utrack_file)) {
    stop("UTrack input file not found: ", utrack_file)
  }
  nc <- ncdf4::nc_open(utrack_file)
  on.exit(ncdf4::nc_close(nc))
  variable <- nc$var[["moisture_flow"]]
  axes <- c("targetlon", "targetlat", "sourcelon", "sourcelat")
  dimensions <- vapply(variable$dim, `[[`, character(1), "name")
  if (length(dimensions) != 4L || !setequal(dimensions, axes)) {
    stop("UTrack moisture_flow must have dimensions ", paste(axes, collapse = ", "), ".")
  }
  coordinates <- setNames(lapply(variable$dim, `[[`, "vals"), dimensions)
  sink_lon <- match_axis(cells$longitude, coordinates$targetlon, "targetlon", TRUE)
  sink_lat <- match_axis(cells$latitude, coordinates$targetlat, "targetlat")
  source_lon <- match_axis(cells$longitude[sources], coordinates$sourcelon, "sourcelon", TRUE)
  source_lat <- match_axis(cells$latitude[sources], coordinates$sourcelat, "sourcelat")
  n_targets <- length(coordinates$targetlon) * length(coordinates$targetlat)
  sink_indices <- sink_lon + (sink_lat - 1L) * length(coordinates$targetlon)
  chunks <- split(
    seq_along(sources),
    paste(source_lat, (source_lon - 1L) %/% chunk_size, sep = "|")
  )
  for (i in seq_along(chunks)) {
    selected <- chunks[[i]]
    lon_min <- min(source_lon[selected])
    lon_max <- max(source_lon[selected])
    start <- setNames(rep(1L, 4), dimensions)
    count <- setNames(variable$varsize, dimensions)
    start["sourcelat"] <- source_lat[selected[1]]
    count["sourcelat"] <- 1L
    start["sourcelon"] <- lon_min
    count["sourcelon"] <- lon_max - lon_min + 1L
    block <- ncdf4::ncvar_get(
      nc, "moisture_flow", start = start, count = count, collapse_degen = FALSE
    )
    block <- aperm(block, match(axes, dimensions))
    flows <- matrix(block, nrow = n_targets)[, source_lon[selected] - lon_min + 1L, drop = FALSE]
    flows <- decode_flow(flows, encoding)
    if (any(!is.finite(flows))) {
      warning("Ignoring unavailable UTrack links in month ", month, ", chunk ", i, ".")
      flows[!is.finite(flows)] <- 0
    }
    totals <- colSums(flows)
    if (any(!is.finite(totals) | totals <= 0)) {
      stop("Source cells have no finite positive UTrack total in month ", month, ".")
    }
    # Normalize over ALL targets, including non-polygon/ocean cells. Neither
    # land selection nor the subsequent link cutoff redistributes lost flow.
    fractions <- sweep(flows[sink_indices, , drop = FALSE], 2, totals, "/")
    fractions[fractions <= min_flow] <- 0
    weights <- cells$evaporation_m3[sources[selected]] * source_fraction[sources[selected]]
    result$precipAtSinkFromETgw_m3 <- result$precipAtSinkFromETgw_m3 +
      as.vector(fractions %*% weights)
    message("Month ", sprintf("%02d", month), ": chunk ", i, "/", length(chunks))
  }
  result
}

write_sink_month <- function(result, month, directory) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  file <- file.path(directory, sprintf("GDE_05_TrackETgwToSink_%02d.csv", month))
  # Keep the legacy row-name column as well as the four named data columns.
  write.csv(result, file)
  message("Wrote ", file)
  invisible(file)
}

if (sys.nframe() == 0) {
  if (!file.exists(era_summary_file)) {
    stop("ERA summary not found; run GDE_04b_ERAsummary.R first: ", era_summary_file)
  }
  monthly_summary <- read_csv(era_summary_file, show_col_types = FALSE)
  for (month in months_run) {
    result <- track_month(
      monthly_summary, month,
      file.path(utrack_directory, sprintf("utrack_climatology_0.5_%02d.nc", month))
    )
    write_sink_month(result, month, path_trackETgw)
  }
}
