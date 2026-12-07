## ETgw_02_MonthlyETgw.R
# This script takes long-term average annual ExtraET as a proxy for mean annual ETgw.
# It then distributes this to monthly ETgw using monthly ExtraET.

# set up workspace
source(file.path("code", "paths+packages.R"))

## inputs and outputs
path_extraET <- file.path(path_data, "Processed", "ETgw_01_GlobalExtraET-MultiYrAvg")
precipitationSource <- 'TerraClimate' # 'MSWEP' or 'TerraClimate'
ETsource <- 'PML' # 'PML'
yrs <- "2008-2017"

# load grid data
sf_grid <- st_read(file.path("data", "ERA5_grid", "ERA5_grid_Global-NoSouthPole.shp"))
sf_grid$area_m2 <- as.numeric(st_area(sf_grid))

# months
for (m in seq(1, 12)){
  mo <- sprintf("%02d", m)
  df_m <- read_csv(file.path(path_extraET, paste0("ExtraET_ERAgrid_", ETsource, "-", precipitationSource, "_avg", yrs, "_", mo, ".csv"))) |> 
    mutate(Month = m)
  
  if (m == 1){
    df_avgMonthly <- df_m
  } else {
    df_avgMonthly <- bind_rows(df_avgMonthly, df_m)
  }
}

# annual (not used)
df_y <- read_csv(file.path(path_extraET, paste0("ExtraET_ERAgrid_", ETsource, "-", precipitationSource, "_avg", yrs, ".csv")))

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

# desired output: for each month:
#  ET_m3, P_m3, % of ET from GW (total, crop, and noncrop)
df_ExtraET_monthly |> 
  dplyr::select(cellid, Month, ET_m3, P_m3, ETgw_m3, ETgw_crop_m3, ETgw_noncrop_m3) |> 
  arrange(cellid, Month) |> 
  write_csv(file.path("data", "ETgw_02_MonthlyETgw.csv"))  

# # check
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
