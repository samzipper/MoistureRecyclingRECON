## ETgw_02a_CheckETgw_RohdeEtAl.R
# This script is intended to check agreement between the ExtraET-based approach to
# identifying GDEs and the dryland dataset from Rohde et al (2024).

# set up workspace
source(file.path("code", "paths+packages.R"))

# set up
precipitationSource <- 'TerraClimate' # 'MSWEP' or 'TerraClimate'
ETsource <- 'PML' # 'PML'
yrs <- "2008-2017"
era_summary_file <- file.path(path_data, "Processed", paste0("ETgw_02_", ETsource, "-", precipitationSource, "_avg", yrs, ".csv"))
path_GDEs <- file.path(path_data, "RohdeEtAl_GDEs", "D_Data_GDE_AggregatedLayers")
polygon_grid_file <- file.path("data", "ERA5_grid", "ERA5_grid_Global-NoSouthPole.shp")

# load GDEs
r_GDE <- rast(file.path(path_GDEs, "GDE_05arcmin.tif"))
# Explanation from README:
# Layer: GDE_sqm
# Values: Range varies per dataset.
# GDE area (m2) within grid cell.
# 
# Layer: GDE_frac_AA
# Values: [0-10^8]
# Fraction of analyzed area (i.e., area within the model domain) that is a GDE. This fraction is multiplied by
# 10^8 and saved as an integer. To convert this layer to the range [0-1], divide by 10^8.
# 
# Layer: GDE_frac_GA
# Values: [0-10^8]
# Fraction of grid cell area that is a GDE. This fraction is multiplied by 10^8 and saved as an integer. To
# convert this layer to the range [0-1], divide by 10^8.
# 
# Layer: AA_sqm
# Values: Range varies per dataset.
# Analyzed area (m2) within grid cell, rounded to nearest square meter.
# 
# Layer: AA_frac_GA
# Values: [0-1e8]
# Fraction of grid cell area that is analyzed (i.e., within the model domain). This fraction is multiplied by 10^8
# and saved as an integer. To convert this layer to the range [0-1], divide by 10^8.

# load ERA grid
sf_grid <- st_read(polygon_grid_file)
sf_grid$area_m2 <- as.numeric(st_area(sf_grid))

# aggregate GDEs to ERA grid resolution
sf_grid$GDE_m2 <- exact_extract(r_GDE["GDE_sqm"], sf_grid, fun = "sum")
sf_grid$AA_m2 <- exact_extract(r_GDE["AA_sqm"], sf_grid, fun = "sum")

# check: area not exceeding grid cell
ggplot(sf_grid, aes(x = AA_m2, y = area_m2)) +
  geom_abline(intercept = 0, slope = 1) + 
  geom_point()
