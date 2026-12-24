## ETgw_01a_Check30arcsec.R

# set up workspace
source(file.path("code", "paths+packages.R"))

## inputs and outputs
path_extraET <- "G:/My Drive/GEEexports/ETgw_00_PrepPML"
#path_extraET <- file.path(path_data, "Processed", "ETgw_01_GlobalExtraET")
ETsource <- 'PML' # 'PML'

# load data
r_ET <- sprc(file.path(path_extraET, c("PML_ET_30arcsec_2001-2024_07_NE.tif",
                                       "PML_ET_30arcsec_2001-2024_07_NW.tif",
                                       "PML_ET_30arcsec_2001-2024_07_SE.tif",
                                       "PML_ET_30arcsec_2001-2024_07_SW.tif")))
r_ET_mosaic <- mosaic(r_ET)

plot(r_ET_mosaic)
summary(r_ET_mosaic)
