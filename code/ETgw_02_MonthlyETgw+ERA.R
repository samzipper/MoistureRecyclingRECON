## ETgw_02_MonthlyETgw+ERA.R
# This script takes long-term average annual ExtraET as a proxy for mean annual ETgw.
# It then distributes this to monthly ETgw using monthly ExtraET.
# It also compiles monthly ERA data (precipitation and evaporation volumes).

# set up workspace
source(file.path("code", "paths+packages.R"))

## inputs and outputs
path_extraET <- file.path(path_data, "Processed", "ETgw_01_GlobalExtraET-MultiYrAvg")
global_land_grid_file <- file.path("data", "ERA5_grid", "ERA5_grid_Global-NoSouthPole.shp")
precipitationSource <- 'TerraClimate' # 'MSWEP' or 'TerraClimate'
ETsource <- 'PML' # 'PML'
yrs <- "2008-2017"
era5_directory <- file.path(path_data, "RECON")

# helper function to match grid cell centers with ERA5 coordinates
coordinate_key <- function(latitude, longitude) {
  paste(
    formatC(latitude, format = "f", digits = 6),
    formatC((longitude + 180) %% 360 - 180, format = "f", digits = 6),
    sep = "|"
  )
}

# helper function to read ERA5 monthly data from NetCDF
read_era_month <- function(month, grid_coords, directory) {
  file <- file.path(directory, sprintf("ERA5_%02d_0.5_volumes_corrected.nc", month))
  if (!file.exists(file)) {
    stop("ERA5 input file not found: ", file)
  }
  era5 <- tidync::tidync(file)
  volumes <- tidync::hyper_tibble(era5)
  
  keys <- coordinate_key(volumes$lat, volumes$lon)
  indices <- match(grid_coords$coordinate_key, keys)
  
  if (anyNA(indices)) {
    warning("Some polygon centres do not match the ERA5 grid for month ", sprintf("%02d", month))
  }
  
  result <- tibble(
    cellid = grid_coords$cellid,
    month = as.integer(month),
    evaporation_m3 = ifelse(!is.na(indices), volumes$ERA5_ET[indices], NA_real_),
    precipitation_m3 = ifelse(!is.na(indices), volumes$ERA5_TP[indices], NA_real_)
  )
  result
}

# load grid data
sf_grid <- st_read(global_land_grid_file)
sf_grid$area_m2 <- as.numeric(st_area(sf_grid))

# get grid cell centers for ERA5 matching
centres <- t(vapply(st_geometry(sf_grid), function(cell) {
  bbox <- st_bbox(cell)
  c(
    latitude = (bbox[["ymin"]] + bbox[["ymax"]]) / 2,
    longitude = (bbox[["xmin"]] + bbox[["xmax"]]) / 2
  )
}, numeric(2)))

grid_coords <- tibble(
  cellid = sf_grid$cellid,
  latitude = centres[, "latitude"],
  longitude = centres[, "longitude"],
  coordinate_key = coordinate_key(centres[, "latitude"], centres[, "longitude"])
)

# months
months_run <- seq(1, 12)
for (m in months_run){
  mo <- sprintf("%02d", m)
  df_m <- read_csv(file.path(path_extraET, paste0("ExtraET_ERAgrid_", ETsource, "-", precipitationSource, "_avg", yrs, "_", mo, ".csv"))) |> 
    mutate(Month = m)
  
  if (m == 1){
    df_avgMonthly <- df_m
  } else {
    df_avgMonthly <- bind_rows(df_avgMonthly, df_m)
  }
}

# read ERA5 monthly data
df_era_monthly <- bind_rows(lapply(seq(1, 12), read_era_month, grid_coords = grid_coords, directory = era5_directory))

# merge ERA5 data with monthly ExtraET
df_avgMonthly <- 
  left_join(df_avgMonthly, df_era_monthly, by = c("cellid", "Month" = "month")) |> 
  left_join(dplyr::select(grid_coords, cellid, latitude, longitude), by = "cellid")

# annual (used to mask out any monthly values where annual ET-P < 0)
df_y <- read_csv(file.path(path_extraET, paste0("ExtraET_ERAgrid_", ETsource, "-", precipitationSource, "_avg", yrs, ".csv")))

# set avgMonthly ExtraET to 0 for cells with ExtraET == 0 at annual scale
cellid_annual0 <- df_y$cellid[which(df_y$ExtraET_m3 == 0)]
df_avgMonthly[df_avgMonthly$cellid %in% cellid_annual0, c("ExtraET_m3", "ExtraETcrop_m3", "ExtraETnoncrop_m3")] <- 0

# average
df_avgAnnual <- 
  df_avgMonthly |> 
  group_by(cellid) |> 
  summarize(P_m3_monthSum = sum(P_m3),
            ET_m3_monthSum = sum(ET_m3),
            ExtraET_m3_monthSum = sum(ExtraET_m3),
            ExtraETcrop_m3_monthSum = sum(ExtraETcrop_m3),
            ExtraETnoncrop_m3_monthSum = sum(ExtraETnoncrop_m3))

df_ExtraET_monthly <-
  left_join(df_avgMonthly, df_avgAnnual, by = "cellid") |> 
  mutate(ExtraET_prc_month_tmp = ExtraET_m3 / ExtraET_m3_monthSum,
         ExtraETcrop_prc_month_tmp = ExtraETcrop_m3 / ExtraETcrop_m3_monthSum,
         ExtraETnoncrop_prc_month_tmp = ExtraETnoncrop_m3 / ExtraETnoncrop_m3_monthSum) |> 
  replace_na(list(ExtraET_prc_month_tmp = 0, ExtraETcrop_prc_month_tmp = 0, ExtraETnoncrop_prc_month_tmp = 0)) |> 
  group_by(cellid) |> 
  # get rid of small values (month is < 1% of annual total) and proportionally reallocate to other months
  mutate(ExtraET_prc_month = redistribute_proportions(ExtraET_prc_month_tmp),
         ExtraETcrop_prc_month = redistribute_proportions(ExtraETcrop_prc_month_tmp),
         ExtraETnoncrop_prc_month = redistribute_proportions(ExtraETnoncrop_prc_month_tmp)) |> 
  mutate(ETgw_m3 = ExtraET_m3*ExtraET_prc_month,
         ETgw_crop_m3 = ExtraETcrop_m3*ExtraETcrop_prc_month,
         ETgw_noncrop_m3 = ExtraETnoncrop_m3*ExtraETnoncrop_prc_month)

# combine for desired output: for each month:
#  ET_m3, P_m3, % of ET from GW (total, crop, and noncrop)
#  ERA5 evaporation and precipitation, latitude, longitude
df_out <- 
  df_ExtraET_monthly |> 
  dplyr::select(
    cellid, 
    month = Month, 
    ET_m3_source = ET_m3, 
    P_m3_source = P_m3, 
    ETgw_m3, 
    ETgw_crop_m3, 
    ETgw_noncrop_m3,
    E_m3_ERA = evaporation_m3,
    P_m3_ERA = precipitation_m3,
    latitude,
    longitude
  ) |> 
  arrange(cellid, month)

write_csv(df_out, 
          file.path(path_data, "Processed", paste0("ETgw_02_", ETsource, "-", precipitationSource, "_avg", yrs, ".csv")))  

# # check
# df_check <- subset(df_out, month == 7)
# ggplot(df_check, aes(x = P_m3_source, y = P_m3_ERA)) + 
#   geom_abline(intercept = 0, slope = 1) +
#   geom_point()
# 
# ggplot(df_check, aes(x = ET_m3_source, y = E_m3_ERA)) + 
#   geom_abline(intercept = 0, slope = 1) +
#   geom_point()
# 
# ggplot(df_check, aes(x = longitude, y = latitude, color = P_m3_ERA)) + 
#   geom_point() +
#   scale_color_viridis_c()
# 
# ggplot(df_check, aes(x = longitude, y = latitude, color = P_m3_source)) + 
#   geom_point() +
#   scale_color_viridis_c()
# 
# ggplot(df_check, aes(x = longitude, y = latitude, color = E_m3_ERA)) + 
#   geom_point() +
#   scale_color_viridis_c()
# 
# ggplot(df_check, aes(x = longitude, y = latitude, color = ET_m3_source)) + 
#   geom_point() +
#   scale_color_viridis_c()

# ETgw_check <-
#   df_ExtraET_monthly |> 
#   left_join(df_y, by = "cellid", suffix = c("", "_yr")) |> 
#   group_by(cellid) |> 
#   summarize(ETgw_m3_monthToYear = sum(ETgw_m3),
#             ETgw_crop_m3_monthToYear = sum(ETgw_crop_m3),
#             ETgw_noncrop_m3_monthToYear = sum(ETgw_noncrop_m3),
#             ET_m3_yearToYear = mean(ET_m3_yr),
#             ETgw_m3_yearToYear = mean(ExtraET_m3_yr),
#             ETgw_crop_m3_yearToYear = mean(ExtraETcrop_m3_yr ),
#             ETgw_noncrop_m3_yearToYear = mean(ExtraETnoncrop_m3_yr ))
# 
# hist(ETgw_check$ET_m3_monthToYear - ETgw_check$ET_m3_yearToYear)
# hist(ETgw_check$ETgw_m3_monthToYear - ETgw_check$ETgw_m3_yearToYear)
# hist(ETgw_check$ETgw_crop_m3_monthToYear - ETgw_check$ETgw_crop_m3_yearToYear)
# hist(ETgw_check$ETgw_noncrop_m3_monthToYear - ETgw_check$ETgw_noncrop_m3_yearToYear)
