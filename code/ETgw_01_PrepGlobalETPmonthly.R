## ETgw_01_PrepGlobalETP.R
# This script is intended to load in each ET and P dataset and write the output
# to a common format and units.
# Resolution/CRS: 30 arcsec
# Units: mm/month

source(file.path("code", "paths+packages.R"))

# flags for which datasets to process
process_MSWEP <- FALSE
process_TerraClimate <- FALSE
process_GLASS <- TRUE
process_FLUXCOM <- FALSE
process_PML <- FALSE

# years and months to process
years <- seq(2001, 2024)
months <- 1:12 #seq(1, 12)

# output path
path_out <- file.path(path_data, "Processed", "ETgw_01_PrepGlobalETPmonthly")

# load Huggins et al GDE dataset to use as the common projection for everything
r_datum <- rast(file.path(path_data, "HugginsEtAl_GDEs", "gde-map.tif"))

# set output extent
ext_out <- ext(r_datum)
ext_out$ymin <- -60

r_datum <- crop(r_datum, ext_out)

# MSWEP -------------------------------------------------------------------

if (process_MSWEP){
  # MSWEP format: monthly NetCDFs
  path_MSWEP <- file.path(path_data, "MSWEP", "V316test_Monthly")
  
  for (m in months){
    # get file names for all years
    mo <- sprintf("%02d", m)
    fnames <- file.path(path_MSWEP, paste0(years, mo, ".nc"))
    
    # load files
    r_mo <- 
      rast(fnames) |> 
      clamp(lower = 0) # ensure no negatives
    
    # average each grid cell and project to datum raster
    r_mo_mean_project <-
      r_mo |> 
      mean(na.rm = T) |> # there is some missing data in December 2002; use na.rm
      project(r_datum, method = "bilinear")
    
    # check crs
    if (crs(r_mo_mean_project) != crs(r_datum)) stop("MSWEP CRS does not match")
    
    # save plot
    png(file.path(path_out, "maps", paste0("P_MSWEP_", mo, "_mmMoAvg.png")), 
        width = 3200, height = 1600, res = 300)
    plot(r_mo_mean_project, main = paste0("MSWEP P, month ", mo))
    dev.off()
    
    # save raster as 10x integer
    writeRaster(round(10*r_mo_mean_project),
                file.path(path_out, paste0("P_MSWEP_", mo, "_10xmmMoAvg.tif")),
                datatype = "INT2U", filetype="GTiff", overwrite = TRUE)
    
    rm(r_mo_mean_project)
    rm(r_mo)
    gc()
    
    print(paste0("MSWEP ", mo, " complete, ", Sys.time()))
  }
}


# TerraClimate ------------------------------------------------------------

if (process_TerraClimate){
  # TerraClimate format: annual NetCDFs with layer for each month
  path_TerraClimate <- file.path(path_data, "TerraClimate")
  
  # get file names for all years
  fnames <- file.path(path_TerraClimate, paste0("TerraClimate_ppt_", years, ".nc"))
  
  # load files
  r_all <- 
    rast(fnames) |> 
    clamp(lower = 0) # ensure no negatives
  
  for (m in months){
    mo <- sprintf("%02d", m)
    
    # figure out which layers for that month
    lyr_mo <- which(names(r_all) == paste0("ppt_", m))
    
    # average each grid cell and project to datum raster
    r_mo_mean_project <-
      r_all[[lyr_mo]] |> 
      mean() |> 
      project(r_datum, method = "bilinear")
    
    # check crs
    if (crs(r_mo_mean_project) != crs(r_datum)) stop("TerraClimate CRS does not match")
    
    # save plot
    png(file.path(path_out, "maps", paste0("P_TerraClimate_", mo, "_mmMoAvg.png")), 
        width = 3200, height = 1600, res = 300)
    plot(r_mo_mean_project, main = paste0("TerraClimate P, month ", mo))
    dev.off()
    
    # save raster as 10x integer
    writeRaster(round(10*r_mo_mean_project),
                file.path(path_out, paste0("P_TerraClimate_", mo, "_10xmmMoAvg.tif")),
                datatype = "INT2U", filetype="GTiff", overwrite = TRUE)
    
    print(paste0("TerraClimate ", mo, " complete, ", Sys.time()))
    
    rm(r_mo_mean_project)
    gc()
  }
  
}

# GLASS -------------------------------------------------------------------

if (process_GLASS){
  # GLASS format: monthly NetCDFs
  path_GLASS <- file.path(path_data, "GLASS", "ET_MODIS_1KM", "global")
  
  for (m in months){
    # get file names for all years
    mo <- sprintf("%02d", m)
    fnames <- file.path(path_GLASS, paste0("ET_GLASS_1KM_", years, "_", mo, ".nc"))
    
    # load files
    r_mo <- 
      rast(fnames) |> 
      clamp(lower = 0) # ensure no negatives
    
    # average each grid cell and project to datum raster
    #  GLASS is saved as 10x mm/mo, so already in 10x
    r_mo_mean_project <-
      r_mo |> 
      mean(na.rm = T) |> 
      project(r_datum, method = "bilinear")
    
    # check crs
    if (crs(r_mo_mean_project) != crs(r_datum)) stop("GLASS CRS does not match")
    
    # save plot
    png(file.path(path_out, "maps", paste0("ET_GLASS_", mo, "_mmMoAvg.png")), 
        width = 3200, height = 1600, res = 300)
    plot(r_mo_mean_project/10, main = paste0("GLASS ET, month ", mo))
    dev.off()
    
    # save raster as 10x integer - GLASS is already saved as 10x
    writeRaster(round(r_mo_mean_project),
                file.path(path_out, paste0("ET_GLASS_", mo, "_10xmmMoAvg.tif")),
                datatype = "INT2U", filetype="GTiff", overwrite = TRUE)
    
    rm(r_mo_mean_project)
    rm(r_mo)
    gc()
    
    print(paste0("GLASS ", mo, " complete, ", Sys.time()))
  }
}

# FLUXCOM -----------------------------------------------------------------

if (process_FLUXCOM){
  # FLUXCOM format: annual NetCDFs with layer for each month
  # variable is LE with units MJ m-2 d-1
  path_FLUXCOM <- file.path(path_data, "FLUXCOM", "RS_ENSEMBLE_4320x2160_monthly")
  
  # get file names for all years
  # FLUXCOM only has 2001-2015 data
  years_FLUXCOM <- seq(2001, 2015)
  fnames <- file.path(path_FLUXCOM, paste0("LE.RS.EBC-ALL.MLM-ALL.METEO-NONE.4320_2160.monthly.", years_FLUXCOM, ".nc"))
  
  # load files
  r_all <- 
    rast(fnames, lyrs = paste0("LE_", months)) |> 
    clamp(lower = 0) # ensure no negatives
  
  for (m in months){
    mo <- sprintf("%02d", m)
    
    # figure out which layers for that month
    lyr_mo <- which(names(r_all) == paste0("LE_", m))
    
    # convert from LE to ET in mm/mo, average each grid cell and project to datum raster
    mo_days <- days_in_month(ymd(paste0("2026-", mo, "-01")))
    if (m == 2) mo_days <- 28.25 # average February length
    r_mo_ET <- r_all[[lyr_mo]]*mo_days/2.45
    r_mo_mean_project <-
      r_mo_ET |> 
      mean(na.rm = T) |> 
      project(r_datum, method = "bilinear")
    
    # check crs
    if (crs(r_mo_mean_project) != crs(r_datum)) stop("FLUXCOM CRS does not match")
    
    # save plot
    png(file.path(path_out, "maps", paste0("ET_FLUXCOM_", mo, "_mmMoAvg.png")), 
        width = 3200, height = 1600, res = 300)
    plot(r_mo_mean_project, main = paste0("FLUXCOM ET, month ", mo))
    dev.off()
    
    # save raster as 10x integer
    writeRaster(round(10*r_mo_mean_project),
                file.path(path_out, paste0("ET_FLUXCOM_", mo, "_10xmmMoAvg.tif")),
                datatype = "INT2U", filetype="GTiff", overwrite = TRUE)
    
    rm(r_mo_mean_project)
    rm(r_mo_ET)
    gc()
    
    print(paste0("FLUXCOM ", mo, " complete, ", Sys.time()))
  }
  
}

# PML ---------------------------------------------------------------------

if (process_PML){
  # PML format: monthly TIFs that are already long-term averages from GEE;
  #  4 TIFs (NE, NW, SE, SW) per month
  path_PML <- file.path(path_data, "PML", "ETgw_00_PrepPML")
  
  for (m in months){
    # get file names for all years
    mo <- sprintf("%02d", m)
    fnames <- file.path(path_PML, paste0("PML_ET_30arcsec_", min(years), "-", max(years), "_", mo, "_", c("NE", "NW", "SW", "SE"), ".tif"))
    
    # load files as raster collection and mosaic
    r_mo <- 
      sprc(fnames) |> 
      mosaic() |> 
      clamp(lower = 0) # ensure no negatives
    
    # project to datum raster
    r_mo_mean_project <-
      r_mo |> 
      project(r_datum, method = "bilinear")
    
    # check crs
    if (crs(r_mo_mean_project) != crs(r_datum)) stop("PML CRS does not match")
    
    # save plot
    png(file.path(path_out, "maps", paste0("ET_PML_", mo, "_mmMoAvg.png")), 
        width = 3200, height = 1600, res = 300)
    plot(r_mo_mean_project, main = paste0("PML ET, month ", mo))
    dev.off()
    
    # save raster as 10x integer
    writeRaster(round(10*r_mo_mean_project),
                file.path(path_out, paste0("ET_PML_", mo, "_10xmmMoAvg.tif")),
                datatype = "INT2U", filetype="GTiff", overwrite = TRUE)
    
    rm(r_mo_mean_project)
    rm(r_mo)
    gc()
    
    print(paste0("PML ", mo, " complete, ", Sys.time()))
  }
}
