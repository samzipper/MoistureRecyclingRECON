## ETgw_01a_CheckExtraET-MultiYrAvg.R

# set up workspace
source(file.path("code", "paths+packages.R"))

## inputs and outputs
path_extraET <- "G:/My Drive/GEEexports/ETgw_01_GlobalExtraET-MultiYrAvg"
#path_extraET <- file.path(path_data, "Processed", "ETgw_01_GlobalExtraET")
precipitationSource <- 'TerraClimate' # 'MSWEP' or 'TerraClimate'
ETsource <- 'PML' # 'PML'

# load data
sf_grid <- st_read(file.path("data", "ERA5_grid", "ERA5_grid_Global-NoSouthPole.shp"))
sf_grid$area_m2 <- as.numeric(st_area(sf_grid))

# testing
yrs <- "2008-2017"

# months
for (m in seq(1, 12)){
  mo <- sprintf("%02d", m)
  df_m <- read_csv(file.path(path_extraET, paste0("ExtraET_ERAgrid_", ETsource, "-", precipitationSource, "_avg", yrs, "_", mo, ".csv"))) |> 
    mutate(Month = m)
  
  if (m == 1){
    df_my <- df_m
  } else {
    df_my <- bind_rows(df_my, df_m)
  }
}

# annual
df_y <- read_csv(file.path(path_extraET, paste0("ExtraET_ERAgrid_", ETsource, "-", precipitationSource, "_avg", yrs, ".csv")))

# check: no cell that is 0 in df_y should be positive in any month in df_my
y_0 <- unique(df_y$cellid[which(df_y$ExtraET_m3 == 0)])
my_non0 <- unique(df_my$cellid[which(df_my$ExtraET_m3 > 0)])
which(!(my_non0 %in% y_0))

# check: month and year P totals add up?
df_m2y <- 
  df_my |> 
  group_by(cellid) |> 
  summarize(P_m3_m2y = sum(P_m3),
            ET_m3_m2y = sum(ET_m3))

df_check <- 
  left_join(df_y, df_m2y, by = "cellid") |> 
  mutate(ET.P_m3_m2y = ET_m3_m2y - P_m3_m2y)

ggplot(df_check, aes(x = P_m3, y = P_m3_m2y)) + 
  geom_abline(intercept = 0, slope = 1) + geom_point()

ggplot(df_check, aes(x = ET_m3, y = ET_m3_m2y)) + 
  geom_abline(intercept = 0, slope = 1) + geom_point()

ggplot(df_check, aes(x = ExtraET_m3, y = ET.P_m3_m2y)) + 
  geom_abline(intercept = 0, slope = 1) + geom_point()

df_check |> 
  subset(ExtraET_m3 > 0) |> 
  ggplot(aes(x = ExtraET_m3, y = ET.P_m3_m2y)) + 
  geom_abline(intercept = 0, slope = 1) + geom_point()

# join
sf_extraET <- left_join(sf_grid, df_y, by = "cellid")
sf_extraET$ExtraET_mm <- 1000*(sf_extraET$ExtraET_m3 / sf_extraET$area_m2)
sf_extraET$ExtraETcrop_mm <- 1000*(sf_extraET$ExtraETcrop_m3 / sf_extraET$area_m2)
sf_extraET$ExtraETnoncrop_mm <- 1000*(sf_extraET$ExtraETnoncrop_m3 / sf_extraET$area_m2)

ggplot(sf_extraET, aes(fill = ExtraET_mm)) +
  geom_sf(color = NA) +
  scale_fill_viridis_c(direction = -1)
ggplot(sf_extraET, aes(fill = ExtraETcrop_mm)) +
  geom_sf(color = NA) +
  scale_fill_viridis_c(direction = -1)

ggplot(sf_extraET, aes(fill = ExtraETnoncrop_mm)) +
  geom_sf(color = NA) +
  scale_fill_viridis_c(direction = -1)

# check sums
hist((df_y$ExtraETnoncrop_m3 + df_y$ExtraETcrop_m3) - df_y$ExtraET_m3)
