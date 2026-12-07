library(sf)
library(terra)
library(gstat)
library(ggplot2)



# -------------------------------------------------------------------
# idw depth + habitat probabilities, extract values and write pred_grid.gpkg
# -------------------------------------------------------------------

# read and prep spatial data for rasters
regions <- st_read("region_polys/Regions_2013.shp") |>
  st_transform(26916)

shoreline <- st_read("AOC_MI_StMarys_2022/AOC_MI_StMarys_2022.shp") |>
  st_transform(26916)

shoreline_f <- st_intersection(shoreline, regions)

# catch and habitat data
catch <- readRDS('catchHQ.rds')

##set up loop for moving window average habitat map
habitat_stack2river_list=list()
grid_sf_out_list=list()
catch_data_mwa_list=list()

years=data.frame(year=min(catch$year):max(catch$year))
years$id=1:nrow(years)


#set raster resolution based on intended cell area
shoreline_f_bbox<-st_bbox(shoreline_f)
width_m  <- shoreline_f_bbox["xmax"] - shoreline_f_bbox["xmin"]
height_m <- shoreline_f_bbox["ymax"] - shoreline_f_bbox["ymin"]

cell_hieght=50
cell_width=50

nrows_pred_raster=round(width_m/cell_width)
ncols_pred_raster=round(height_m/cell_hieght)

# prediction rasters
pred_raster_temp <- rast(
  nrows = nrows_pred_raster,
  ncols = ncols_pred_raster,
  extent = ext(shoreline_f_bbox),
  crs = "epsg:26916"
)


for(i in 10:nrow(years)){
  catch_mwa=catch[catch$year %in% years$year[i:(i-9)],]
  

catch_sf <- st_as_sf(
  catch_mwa,
  coords = c("longitude", "latitude"),
  crs = 4326
) |>
  st_transform(26916)

coords <- st_coordinates(catch_sf)
catch_sf$x <- coords[, 1]
catch_sf$y <- coords[, 2]

catch_sf$Type1 <- as.integer(catch_sf$hab.type == 1)
catch_sf$Type2 <- as.integer(catch_sf$hab.type == 2)
catch_sf$Type3 <- as.integer(catch_sf$hab.type == 3)

# gstat idw models
depth_gs <- gstat(
  id = "depth",
  formula = depth ~ 1,
  locations = ~ x + y,
  data = as.data.frame(catch_sf),
  nmax = 3,
 set = list(idp = 1)
)

habTypeI_gs <- gstat(
  id = "prob_type_I",
  formula = Type1 ~ 1,
  locations = ~ x + y,
  data = as.data.frame(catch_sf),
  nmax = 10,
  set = list(idp = 1)
)

habTypeII_gs <- gstat(
  id = "prob_type_II",
  formula = Type2 ~ 1,
  locations = ~ x + y,
  data = as.data.frame(catch_sf),
  nmax = 10,
  set = list(idp = 1)
)

habTypeIII_gs <- gstat(
  id = "prob_type_III",
  formula = Type3 ~ 1,
  locations = ~ x + y,
  data = as.data.frame(catch_sf),
  nmax = 10,
  set = list(idp = 1)
)

habQuality_gs <- gstat(
  id = "habitat_quality",
  formula = habitat.quality.score ~ 1,
  locations = ~ x + y,
  data = as.data.frame(catch_sf),
  nmax = 10,
  set = list(idp = 1)
)

depth_raster <- interpolate(pred_raster_temp, depth_gs, debug.level = 0, index = 1)
TypeIhab_rast <- interpolate(pred_raster_temp, habTypeI_gs, debug.level = 0, index = 1)
TypeIIhab_rast <- interpolate(pred_raster_temp, habTypeII_gs, debug.level = 0, index = 1)
TypeIIIhab_rast <- interpolate(pred_raster_temp, habTypeIII_gs, debug.level = 0, index = 1)
habQuality_rast <- interpolate(pred_raster_temp, habQuality_gs, debug.level = 0, index = 1)

cellArea <- cellSize(pred_raster_temp)

habitat_stack <- c(
  depth_raster,
  TypeIhab_rast,
  TypeIIhab_rast,
  TypeIIIhab_rast,
  habQuality_rast,
  cellArea
)

habitat_stack2river <- mask(habitat_stack, shoreline_f)
plot(habitat_stack2river$depth.pred)
grid_out<-as.data.frame(habitat_stack2river, xy = TRUE)
grid_sf_out<-st_as_sf(grid_out,coords=c('x','y'),crs=26916)

names(grid_sf_out)[names(grid_sf_out) == "depth.pred"] <- "depth"
names(grid_sf_out)[names(grid_sf_out) == "prob_type_I.pred"] <- "prob_I"
names(grid_sf_out)[names(grid_sf_out) == "prob_type_II.pred"] <- "prob_II"
names(grid_sf_out)[names(grid_sf_out) == "prob_type_III.pred"] <- "prob_III"
names(grid_sf_out)[names(grid_sf_out) == "habitat_quality.pred"] <- "habitat_quality"

summary(grid_sf_out$prob_I + grid_sf_out$prob_II + grid_sf_out$prob_III)


habitat_stack2river_list[[i-9]]=habitat_stack2river
grid_sf_out_list[[i-9]]=grid_sf_out
catch_data_mwa_list[[i-9]]=catch_sf
print(i)
}

saveRDS(habitat_stack2river_list,'habitat_stack2river_list.rds')
saveRDS(grid_sf_out_list,'grid_sf_out_list.rds')

##year to mwa habitat map
year2mwa=data.frame(habitat_map_id=c(rep(1,10),2:length(grid_sf_out_list)),
                    year=years$year)

saveRDS(year2mwa,'year2mwa.rds')
