# Convert GLASS-MODIS 8-day ET flux tiles to monthly ET depth NetCDFs.
# Global outputs use the full native MODIS sinusoidal grid; missing cells are NA.
# Existing NetCDFs must be regenerated to use the same grid.
# Run from the repository root.

library(terra)

path_in <- "C:\\Users\\s947z036\\GLASS_ET\\global"
path_out <- paste0(
  "C:\\Users\\s947z036\\OneDrive - University of Kansas\\Research\\",
  "MoistureRecycling\\GLASS\\ET_MODIS_1KM\\global"
)

# Keep the initial run small; set test_mode to FALSE for all available years.
test_mode <- FALSE
test_tiles <- c("h10v05", "h09v05", "h10v04")
overwrite_output <- TRUE

if (test_mode) {
  years <- 2001L
  months <- c(1, 7)
} else {
  years <- seq(2021, 2024) #sort(as.integer(list.files(path_in, pattern = "^[0-9]{4}$")))
  months <- 1:12
}

if (!dir.exists(path_in)) stop("Input directory not found: ", path_in)
if (!dir.exists(path_out) && !dir.create(path_out, recursive = TRUE)) {
  stop("Could not create output directory: ", path_out)
}

# Bound the GDAL HDF4 handle pool when reading a global set of tiles.
terra::setGDALconfig("GDAL_MAX_DATASET_POOL_SIZE", "8")
terra::setGDALconfig("GDAL_NUM_THREADS", "1")
terra::setGDALconfig("VRT_NUM_THREADS", "1")

latent_heat_vaporization <- 2.45e6 # J/kg; 1 kg/m^2 of water is 1 mm.
seconds_per_day <- 86400
metadata_fields <- c("long_name", "units", "scale_factor", "add_offset", "_FillValue")

read_et_metadata <- function(file) {
  raster <- terra::rast(file)
  if (terra::nlyr(raster) != 1L || !nzchar(terra::crs(raster))) {
    stop("Expected one georeferenced ET band in: ", file)
  }

  tags <- terra::metags(raster)
  values <- tags$value[match(metadata_fields, tags$name)]
  names(values) <- metadata_fields
  if (anyNA(values) ||
      !grepl("Evapotranspiration", values[["long_name"]], ignore.case = TRUE) ||
      values[["units"]] != "W/m^2" ||
      !is.finite(as.numeric(values[["scale_factor"]])) ||
      !is.finite(as.numeric(values[["add_offset"]]))) {
    stop("Unexpected or incomplete GLASS ET metadata in: ", file)
  }

  list(raster = raster, metadata = values)
}

get_day_files <- function(year, doy, selected_tiles = NULL) {
  doy_name <- sprintf("%03d", doy)
  day_dir <- file.path(path_in, as.character(year), doy_name)
  manifest_file <- file.path(day_dir, ".glass-global.manifest")
  if (!file.exists(manifest_file)) {
    stop("Global download manifest not found: ", manifest_file)
  }

  manifest <- read.delim(
    manifest_file, header = FALSE, sep = "\t", colClasses = "character",
    quote = "", comment.char = "", stringsAsFactors = FALSE
  )
  filename_pattern <- paste0(
    "^GLASS11A01\\.V[0-9]+\\.A", year, doy_name,
    "\\.h[0-9]{2}v[0-9]{2}\\.[0-9]+\\.hdf$"
  )
  if (ncol(manifest) != 2L || nrow(manifest) == 0L ||
      anyNA(manifest) || any(!grepl(filename_pattern, manifest[[1]])) ||
      any(!manifest[[2]] %in% c("yes", "no"))) {
    stop("Invalid or empty global download manifest: ", manifest_file)
  }

  tile_ids <- sub(".*\\.(h[0-9]{2}v[0-9]{2})\\..*", "\\1", manifest[[1]])
  if (anyDuplicated(tile_ids)) {
    stop("Duplicate tile entries in manifest: ", manifest_file)
  }
  if (!is.null(selected_tiles)) {
    missing_tiles <- setdiff(selected_tiles, tile_ids)
    if (length(missing_tiles)) {
      stop("Test tiles missing from ", manifest_file, ": ",
           paste(missing_tiles, collapse = ", "))
    }
    manifest <- manifest[match(selected_tiles, tile_ids), , drop = FALSE]
  }

  files <- file.path(day_dir, manifest[[1]])
  missing_files <- files[!file.exists(files)]
  if (length(missing_files)) {
    stop("Missing GLASS HDF tile(s): ", paste(missing_files, collapse = ", "))
  }
  files
}

add_interval_depth <- function(total, interval_depth) {
  # Some dates have extra polar tiles; preserve the union and propagate
  # missing coverage rather than treating it as zero ET.
  month_extent <- terra::ext(
    min(terra::xmin(total), terra::xmin(interval_depth)),
    max(terra::xmax(total), terra::xmax(interval_depth)),
    min(terra::ymin(total), terra::ymin(interval_depth)),
    max(terra::ymax(total), terra::ymax(interval_depth))
  )
  terra::extend(total, month_extent) + terra::extend(interval_depth, month_extent)
}

glass_grid_template <- function(selected_tiles = NULL) {
  # GLASS uses the MODIS sinusoidal grid: 36 x 18 tiles, 1200 cells per side.
  h <- c(0L, 35L)
  v <- c(0L, 17L)
  if (!is.null(selected_tiles)) {
    if (!length(selected_tiles) || anyNA(selected_tiles) ||
        any(!grepl("^h[0-9]{2}v[0-9]{2}$", selected_tiles))) {
      stop("Invalid GLASS tile IDs.")
    }
    h <- as.integer(substr(selected_tiles, 2, 3))
    v <- as.integer(substr(selected_tiles, 5, 6))
    if (any(h > 35L) || any(v > 17L)) stop("GLASS tile ID outside the global grid.")
  }
  tile_width <- 40030218.708 / 36
  tile_height <- 20015109.354 / 18
  terra::rast(
    ncols = (max(h) - min(h) + 1L) * 1200L,
    nrows = (max(v) - min(v) + 1L) * 1200L,
    xmin = -20015109.354 + min(h) * tile_width,
    xmax = -20015109.354 + (max(h) + 1L) * tile_width,
    ymin = 10007554.677 - (max(v) + 1L) * tile_height,
    ymax = 10007554.677 - min(v) * tile_height,
    crs = "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs"
  )
}

align_monthly_grid <- function(x, template) {
  if (!terra::compareGeom(x, template, ext = FALSE, rowcol = FALSE, res = TRUE,
                          tolerance = 1e-7, stopOnError = FALSE)) {
    stop("Monthly GLASS raster has a different CRS or resolution from the template.")
  }
  offset <- c(terra::xmin(x) - terra::xmin(template),
              terra::ymin(x) - terra::ymin(template)) / terra::res(template)
  if (any(abs(offset - round(offset)) > 1e-5)) {
    stop("Monthly GLASS raster is not aligned with the template.")
  }
  aligned <- terra::extend(x, template, snap = "near")
  if (!terra::compareGeom(aligned, template, res = TRUE, tolerance = 1e-7,
                          stopOnError = FALSE)) {
    stop("Monthly GLASS raster does not fit the template.")
  }
  terra::ext(aligned) <- terra::ext(template)
  aligned
}

monthly_et <- function(year, month, selected_tiles = NULL) {
  month_start <- as.Date(sprintf("%04d-%02d-01", year, month))
  month_end <- seq(month_start, by = "month", length.out = 2L)[2]
  year_start <- as.Date(sprintf("%04d-01-01", year))
  days_in_year <- as.integer(as.Date(sprintf("%04d-01-01", year + 1L)) - year_start)
  doy_starts <- seq.int(1L, days_in_year, by = 8L)
  overlaps <- lapply(doy_starts, function(doy) {
    interval_start <- year_start + doy - 1L
    interval_end <- min(interval_start + 8L, year_start + days_in_year)
    overlap_start <- max(interval_start, month_start)
    overlap_end <- min(interval_end, month_end)
    overlap_days <- as.integer(overlap_end - overlap_start)
    if (overlap_days <= 0L) return(NULL)
    list(doy = doy, days = overlap_days)
  })
  overlaps <- Filter(Negate(is.null), overlaps)
  if (!length(overlaps)) stop("No GLASS intervals overlap ", month_start)

  temp_dir <- tempfile("glass-vrt-", tmpdir = terra::terraOptions(print = FALSE)$tempdir)
  if (!dir.create(temp_dir)) stop("Could not create temporary directory: ", temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)

  total <- NULL
  reference <- NULL
  reference_metadata <- NULL

  for (interval in overlaps) {
    files <- get_day_files(year, interval$doy, selected_tiles)
    for (file in files) {
      tile_info <- read_et_metadata(file)
      tile <- tile_info$raster
      if (is.null(reference)) {
        reference <- tile
        reference_metadata <- tile_info$metadata
      } else {
        if (!identical(unname(tile_info$metadata), unname(reference_metadata)) ||
            !terra::compareGeom(
              reference, tile, ext = FALSE, rowcol = FALSE, res = TRUE,
              stopOnError = FALSE
            )) {
          stop("GLASS tile geometry or ET metadata differ: ", file)
        }
        offset <- c(
          terra::xmin(tile) - terra::xmin(reference),
          terra::ymin(tile) - terra::ymin(reference)
        ) / terra::res(reference)
        if (any(abs(offset - round(offset)) > 1e-5)) {
          stop("GLASS tiles are not aligned to the same grid: ", file)
        }
      }
    }

    vrt_file <- file.path(temp_dir, sprintf("GLASS_%03d.vrt", interval$doy))
    composite <- terra::vrt(files, filename = vrt_file, overwrite = TRUE)
    if (length(terra::vrt_tiles(composite)) != length(files)) {
      stop("The GLASS VRT did not include every tile: ", vrt_file)
    }

    # GLASS values are scaled by terra to W/m^2. The selected test/production
    # policy treats each DOY value as a mean flux for the following 8 days.
    interval_factor <- interval$days * seconds_per_day / latent_heat_vaporization
    interval_depth <- composite * interval_factor
    if (is.null(total)) {
      total <- interval_depth
    } else {
      total <- add_interval_depth(total, interval_depth)
    }
    rm(composite, interval_depth)
    gc(FALSE)
  }

  names(total) <- "ET"
  total
}

write_month <- function(year, month, output_file, grid_template, selected_tiles = NULL,
                        overwrite = FALSE) {
  old_tempdir <- terra::terraOptions(print = FALSE)$tempdir
  month_tempdir <- tempfile("glass-month-", tmpdir = old_tempdir)
  if (!dir.create(month_tempdir)) {
    stop("Could not create monthly temporary directory: ", month_tempdir)
  }
  et_month <- NULL
  on.exit({
    et_month <- NULL
    gc(FALSE)
    terra::terraOptions(tempdir = old_tempdir, print = FALSE)
    if (unlink(month_tempdir, recursive = TRUE) != 0L || dir.exists(month_tempdir)) {
      stop("Could not remove monthly temporary directory: ", month_tempdir)
    }
  }, add = TRUE)
  terra::terraOptions(tempdir = month_tempdir, print = FALSE)

  et_month <- align_monthly_grid(monthly_et(year, month, selected_tiles), grid_template)
  terra::writeCDF(
    round(10*et_month),
    filename = output_file,
    varname = "ET",
    longname = "Monthly total evapotranspiration",
    unit = "10x mm month-1",
    overwrite = overwrite,
    prec = "integer",
    compression = 5,
    missval = -9999
  )
}

grid_template <- glass_grid_template(if (test_mode) test_tiles else NULL)

for (year in years) {
  for (month in months) {
    suffix <- if (test_mode) "_TEST3TILES" else ""
    output_file <- file.path(
      path_out, sprintf("ET_GLASS_1KM_%04d_%02d%s.nc", year, month, suffix)
    )
    if (file.exists(output_file) && !overwrite_output) {
      stop("Output already exists: ", output_file)
    }

    write_month(
      year, month, output_file, grid_template,
      selected_tiles = if (test_mode) test_tiles else NULL,
      overwrite = overwrite_output
    )
    message("Wrote ", output_file)
  }
}

# load and inspect test
if (test_mode){
  test_1 <- rast(file.path(path_out, "ET_GLASS_1KM_2001_01_TEST3TILES.nc"))
  plot(test_1)
  
  test_7 <- rast(file.path(path_out, "ET_GLASS_1KM_2001_07_TEST3TILES.nc"))
  plot(test_7)
  
  globe_2 <- rast(file.path(path_out, "ET_GLASS_1KM_2011_08-old.nc"))
  globe_1 <- rast(file.path(path_out, "ET_GLASS_1KM_2011_08.nc"))
  plot(globe_2)
}