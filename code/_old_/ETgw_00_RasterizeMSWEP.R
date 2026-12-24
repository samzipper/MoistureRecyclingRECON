## ETgw_00_RasterizeMSWEP.R
# This script takes the downloaded MSWEP NetCDFs and converts them to TIFs
# so they can be used in GEE.

# set up workspace
source(file.path("code", "paths+packages.R"))

## inputs and outputs
path_MSWEP <- file.path(path_data, "MSWEP", "V316test_Monthly")

# loop
for (y in seq(2001, 2024)){
  for (m in seq(1, 12)){
    mo <- sprintf("%02d", m)
    
    # load precipitation
    p_mo <- 
      rast(file.path(path_MSWEP, paste0(y, mo, ".nc"))) |> 
      clamp(lower = 0) # ensure no negatives
    
    # conver to mm/day to match PML data and scale by 100
    p_mo_mm.d_scale <- round(100 * p_mo / days_in_month(ymd(paste0(y, "-", m, "-01"))))
    
    # save raster
    writeRaster(p_mo_mm.d_scale, file.path(path_MSWEP, paste0(y, mo, "mmd_scale.tif")),
                datatype = "INT2U", filetype="GTiff", overwrite = TRUE)
  }
}

# # make single band raster
# ppt <- rast(list.files(
#   path_MSWEP,
#   pattern = "\\.tif$",
#   full.names = TRUE
# ))
# 
# names(ppt) <- format(
#   seq(as.Date("2001-01-01"),
#       by = "month",
#       length.out = nlyr(ppt)),
#   "%Y_%m"
# )
# 
# writeRaster(
#   ppt,
#   file.path(path_MSWEP, "MSWEPv316test_Stack_mmd_scale.tif"),
#   datatype = "INT2U", 
#   filetype="GTiff", 
#   overwrite = TRUE
# )
