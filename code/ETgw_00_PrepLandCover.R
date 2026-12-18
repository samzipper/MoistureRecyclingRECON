# ETGW_00_PrepLandCover.R

source(file.path("code", "paths+packages.R"))

# path to data
path_lc <- file.path(path_data, "geodata_landcover")

# load Huggins et al GDE dataset to use as the common projection for everything
r_datum <- rast(file.path(path_data, "HugginsEtAl_GDEs", "gde-map.tif"))

# set output extent
ext_out <- ext(r_datum)
ext_out$ymin <- -60

r_datum <- crop(r_datum, ext_out)

# load land cover data
lcfiles <- list.files(path_lc, pattern = "WorldCover_*", full.names = T)
r_lc <- rast(lcfiles)

# group into categories:
#  masked = "built" + "snow" + "water" > threshold
#  crop = cropland
#  noncrop = bare + grassland + mangroves

lyr_ignore <- which(names(r_lc) %in% c("built", "snow", "water", "bare"))
lyr_crop <- which(names(r_lc) == "cropland")
lyr_noncrop <- which(names(r_lc) %in% c("grassland", "mangroves", "moss", "shrubs", "trees", "wetland"))

r_ignore <- 
  r_lc[[lyr_ignore]] |> 
  sum(na.rm = T) |> 
  project(r_datum, method = "bilinear")

r_crop <- 
  r_lc[[lyr_crop]] |> 
  sum(na.rm = T) |> 
  clamp(lower = 0, upper = 1) |>  # to deal with rounding-induced decimals above/below limits
  project(r_datum, method = "bilinear")
names(r_crop) <- "Veg/Crop"

r_noncrop <- 
  r_lc[[lyr_noncrop]] |> 
  sum(na.rm = T) |> 
  clamp(lower = 0, upper = 1) |> 
  project(r_datum, method = "bilinear")
names(r_noncrop) <- "Veg/Noncrop"

r_other <- 
  (1 - r_crop - r_noncrop)  |>  # instead of doing r_ignore directly, because of white missing areas, calculate as the remainder
  clamp(lower = 0, upper = 1)
names(r_other) <- "Other/Mask"

# stack and save
r_stack <- 
  c(r_other, r_crop, r_noncrop)
names(r_stack) <- c("other", "crop", "noncrop")

# save land cover
writeRaster(r_crop, file.path(path_lc, "Combined_Crop_prc.tif"))
writeRaster(r_noncrop, file.path(path_lc, "Combined_Noncrop_prc.tif"))
writeRaster(r_other, file.path(path_lc, "Combined_Other_prc.tif"))
