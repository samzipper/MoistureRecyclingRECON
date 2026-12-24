## Track ETgw directly through monthly UTrack NetCDF blocks.
# Input: ETgw_02_PML-TerraClimate_avg2008-2017.csv

source(file.path("code", "paths+packages.R"))

utrack_directory <- file.path(path_data, "UTrack")
precipitationSource <- 'TerraClimate' # 'MSWEP' or 'TerraClimate'
ETsource <- 'PML' # 'PML'
yrs <- "2008-2017"
path_trackETgw <- file.path(path_data, "Processed", "ETgw_03_TrackETgwUTrack")
era_summary_file <- file.path(path_data, "Processed", paste0("ETgw_02_", ETsource, "-", precipitationSource, "_avg", yrs, ".csv"))
flow_encoding <- "encoded-log"
source_lon_chunk_size <- 30L
months_run <- 1:12
min_fraction <- 1e-4

# helper function to match grid cell centers with ERA5 coordinates
coordinate_key <- function(latitude, longitude) {
  paste(
    formatC(latitude, format = "f", digits = 6),
    formatC((longitude + 180) %% 360 - 180, format = "f", digits = 6),
    sep = "|"
  )
}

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
    "cellid", "month", "latitude", "longitude", 
    "ETgw_m3", "ETgw_crop_m3", "ETgw_noncrop_m3", "ET_m3_source",
    "E_m3_ERA", "P_m3_ERA"
  )
  if (!all(required %in% names(summary))) {
    stop("ERA summary is missing required columns; run ETgw_02_MonthlyETgw+ERA.R.")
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
  if (any(!is.finite(cells$E_m3_ERA)) ||
      any(!is.finite(cells$P_m3_ERA))) {
    stop("ERA volumes must be finite for every sink and source.")
  }
  source_fraction <- cells$ETgw_m3 / cells$ET_m3_source
  if (any(!is.na(source_fraction) & !is.finite(source_fraction))) {
    stop("Nonfinite ETgw/ET ratio in ERA summary.")
  }
  sources <- which(!is.na(source_fraction) & source_fraction >= min_source &
                     !is.na(cells$ETgw_m3) & cells$ETgw_m3 > 0)
  result <- tibble(
    cellid_sink = cells$cellid,
    precipAtSinkFromETgw_m3 = rep(0, nrow(cells)),
    P_m3_ERA = cells$P_m3_ERA,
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
    weights <- cells$E_m3_ERA[sources[selected]] * source_fraction[sources[selected]]
    result$precipAtSinkFromETgw_m3 <- result$precipAtSinkFromETgw_m3 +
      as.vector(fractions %*% weights)
    message("Month ", sprintf("%02d", month), ": chunk ", i, "/", length(chunks))
  }
  result
}

if (sys.nframe() == 0) {
  if (!file.exists(era_summary_file)) {
    stop("ERA summary not found; run ETgw_02_MonthlyETgw+ERA.R first: ", era_summary_file)
  }
  monthly_summary <- read_csv(era_summary_file, show_col_types = FALSE)
  for (month in months_run) {
    mo <- sprintf("%02d", month)
    result <- track_month(
      monthly_summary, month,
      file.path(utrack_directory, paste0("utrack_climatology_0.5_", mo, ".nc"))
    )
    dir.create(path_trackETgw, recursive = TRUE, showWarnings = FALSE)
    file <- file.path(path_trackETgw, paste0("ETgw_03_TrackETgwUTrack_", ETsource, "-", precipitationSource, "_avg", yrs, "_", mo, ".csv"))
    write.csv(result, file)
    message("Wrote ", file)
    invisible(file)
  }
}
