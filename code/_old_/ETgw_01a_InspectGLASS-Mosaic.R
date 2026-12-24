## Inspect one GLASS MODIS 1 km ET acquisition as a native-grid mosaic.
# Run from the repository root after downloading a global date with the GLASS
# downloader. The VRT references the original HDF files; it is not a copy.

source(file.path("code", "paths+packages.R"))

# HDF4 cannot reliably open the default number of VRT sources concurrently.
# Keep these settings for later reads of the VRT in this R session.
terra::setGDALconfig("GDAL_MAX_DATASET_POOL_SIZE", "8")
terra::setGDALconfig("GDAL_NUM_THREADS", "1")
terra::setGDALconfig("VRT_NUM_THREADS", "1")

year <- 2012
doy <- "001"
allow_incomplete <- FALSE
overwrite_output <- FALSE

path_GLASS <- "C:\\Users\\s947z036\\GLASS_ET"
path_mosaics <- file.path(path_GLASS, "mosaics")

create_glass_mosaic <- function(path_GLASS, path_mosaics, year, doy,
                                allow_incomplete = FALSE, overwrite = FALSE) {
  if (length(year) != 1L || is.na(year) || !grepl("^[0-9]{4}$", as.character(year)) ||
      length(doy) != 1L || is.na(doy) || !grepl("^[0-9]{3}$", doy)) {
    stop("Supply a four-digit year and a three-digit day of year.")
  }
  date <- as.Date(paste0(year, "-01-01")) + as.integer(doy) - 1L
  if (as.integer(doy) < 1L || format(date, "%Y") != as.character(year)) {
    stop("Day of year is outside the selected year.")
  }

  path_day <- file.path(path_GLASS, "global", as.character(year), doy)
  manifest_file <- file.path(path_day, ".glass-global.manifest")
  if (!file.exists(manifest_file)) {
    stop("Global download manifest not found: ", manifest_file)
  }
  manifest <- read.delim(manifest_file, header = FALSE, sep = "\t",
                         colClasses = "character", quote = "", comment.char = "",
                         stringsAsFactors = FALSE)
  filename_pattern <- paste0("^GLASS11A01\\.V[0-9]+\\.A", year, doy,
                             "\\.h[0-9]{2}v[0-9]{2}\\.[0-9]+\\.hdf$")
  if (nrow(manifest) == 0L || ncol(manifest) != 2L ||
      anyNA(manifest) || any(!grepl(filename_pattern, manifest[[1]])) ||
      any(!manifest[[2]] %in% c("yes", "no")) || anyDuplicated(manifest[[1]])) {
    stop("Invalid or empty global download manifest: ", manifest_file)
  }
  tile_ids <- sub(".*\\.(h[0-9]{2}v[0-9]{2})\\..*", "\\1", manifest[[1]])
  if (anyDuplicated(tile_ids)) {
    stop("The manifest contains multiple files for at least one tile.")
  }

  files <- file.path(path_day, manifest[[1]])
  missing <- !file.exists(files)
  if (any(missing)) {
    msg <- paste(sum(missing), "of", length(files),
                 "manifest tiles are missing. The download may still be running.")
    if (!allow_incomplete) stop(msg, " Set allow_incomplete to TRUE to inspect a partial mosaic.")
    warning(msg, " The mosaic and map will be labeled INCOMPLETE.")
  }
  files <- files[!missing]
  if (!length(files)) stop("No HDF tiles are available in: ", path_day)
  files <- normalizePath(files, winslash = "\\", mustWork = TRUE)

  metadata_fields <- c("long_name", "units", "scale_factor", "add_offset", "_FillValue")
  metadata <- function(x) {
    tags <- terra::metags(x)
    values <- tags$value[match(metadata_fields, tags$name)]
    names(values) <- metadata_fields
    if (anyNA(values)) stop("Required raster metadata is missing.")
    values
  }
  reference <- terra::rast(files[1])
  reference_metadata <- metadata(reference)
  if (terra::nlyr(reference) != 1L || !nzchar(terra::crs(reference)) ||
      !grepl("Evapotranspiration", reference_metadata[["long_name"]], ignore.case = TRUE)) {
    stop("Expected a single georeferenced evapotranspiration layer: ", files[1])
  }
  for (file in files[-1]) {
    tile <- terra::rast(file)
    if (terra::nlyr(tile) != 1L ||
        !terra::compareGeom(reference, tile, ext = FALSE, rowcol = FALSE,
                            res = TRUE, stopOnError = FALSE) ||
        !identical(metadata(tile), reference_metadata)) {
      stop("Tile geometry or ET metadata differ from the first tile: ", file)
    }
    offset <- (c(terra::xmin(tile) - terra::xmin(reference),
                 terra::ymin(tile) - terra::ymin(reference)) / terra::res(reference))
    if (any(abs(offset - round(offset)) > 1e-5)) {
      stop("Tile grid is not aligned with the first tile: ", file)
    }
  }

  if (!dir.exists(path_mosaics) && !dir.create(path_mosaics, recursive = TRUE)) {
    stop("Cannot create output directory: ", path_mosaics)
  }
  suffix <- if (any(missing)) "_INCOMPLETE" else ""
  output_name <- paste0("GLASS_ET_", year, doy, suffix)
  vrt_file <- file.path(path_mosaics, paste0(output_name, ".vrt"))
  png_file <- file.path(path_mosaics, paste0(output_name, ".png"))
  if (!overwrite && (file.exists(vrt_file) || file.exists(png_file))) {
    stop("Output already exists; choose overwrite_output = TRUE to replace it.")
  }

  mosaic <- terra::vrt(files, filename = vrt_file, overwrite = overwrite)
  if (length(terra::vrt_tiles(mosaic)) != length(files)) {
    stop("The VRT did not include every requested tile: ", vrt_file)
  }
  names(mosaic) <- "GLASS_ET"
  preview <- terra::spatSample(mosaic, 1000000, method = "regular",
                               as.raster = TRUE)
  if (!terra::hasValues(preview) ||
      terra::global(preview, "notNA", na.rm = TRUE)[1, 1] == 0) {
    stop("No valid values were read for the preview. Check the HDF files and GDAL configuration.")
  }
  title <- paste0("GLASS ET: ", format(date, "%Y-%m-%d"),
                  if (any(missing)) " (INCOMPLETE)" else "")
  grDevices::png(png_file, width = 1800, height = 950, res = 150)
  tryCatch(
    terra::plot(preview, main = title, maxcell = 1000000,
                plg = list(title = reference_metadata[["units"]])),
    finally = grDevices::dev.off()
  )

  message("Tiles: ", length(files), " / ", nrow(manifest))
  message("Source metadata: ", paste(names(reference_metadata), reference_metadata,
                                    sep = "=", collapse = "; "))
  message("VRT: ", vrt_file, "\nMap: ", png_file)
  message("When reopening the VRT, set the same GDAL HDF4 pool and threading options.")
  message("Inspect units and temporal support before interpreting ET as water depth.")
  mosaic
}

glass_mosaic <- create_glass_mosaic(path_GLASS, path_mosaics, year, doy,
                                    allow_incomplete, overwrite_output)
print(glass_mosaic)
