# start of processing script
library(sdmTMB)
library(sf)
library(ggplot2)
library(terra)


#----------------------------------------------------------------------
# predictions 
#----------------------------------------------------------------------

# read and prep spatial data for rasters
regions <- st_read("region_polys/Regions_2013.shp") |>
  st_transform(26916)

shoreline <- st_read("AOC_MI_StMarys_2022/AOC_MI_StMarys_2022.shp") |>
  st_transform(26916)

shoreline_f <- st_intersection(shoreline, regions)

#set raster resolution based on intended cell area
shoreline_f_bbox<-st_bbox(shoreline_f)
width_m  <- shoreline_f_bbox["xmax"] - shoreline_f_bbox["xmin"]
height_m <- shoreline_f_bbox["ymax"] - shoreline_f_bbox["ymin"]

cell_hieght=50
cell_width=50

nrows_pred_raster=round(width_m/cell_width)
ncols_pred_raster=round(height_m/cell_hieght)

# prediction rasters
pred_grid <- rast(
  nrows = nrows_pred_raster,
  ncols = ncols_pred_raster,
  extent = ext(shoreline_f_bbox),
  crs = "epsg:26916"
)

grid_out<-as.data.frame(pred_grid, xy = TRUE)

xy <- crds(pred_grid)
grid_sf_out<-st_as_sf(as.data.frame(xy),coords=c('x','y'),crs=26916)
grid_sf_out_river_coords=st_coordinates(grid_sf_out[shoreline_f,])

grid_yrs=data.frame(X=grid_sf_out_river_coords[,1]/1000,
                    Y=grid_sf_out_river_coords[,2]/1000,
                    year=rep(unique(data$year),each=nrow(grid_sf_out_river_coords)))

grid_yrs$year_fac=as.factor(grid_yrs$year)

predictions <- predict(m1, newdata = grid_yrs, return_tmb_object = FALSE, se_fit = FALSE)

ggplot(predictions[predictions$year %in% 2010:2025,]) + geom_raster(aes(x=X,y=Y,fill=est)) +
  coord_equal() + scale_fill_viridis_c() + facet_wrap(~year) 
