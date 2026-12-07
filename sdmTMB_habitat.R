# fit some index standardization models using sdmTMB
# see https://sdmtmb.github.io/sdmTMB/
library(sdmTMB)
library(sf)
library(ggplot2)
library(dplyr)
library(raster)
library(patchwork)
library(gstat)

# read CSV and convert to sf with lat/lon in degrees
data <- readRDS('catchHQ.rds')

data <- st_as_sf(data, coords = c("longitude", "latitude"), crs = 4326) # WGS84

# transform to UTM Zone 16N (NAD83)
data <- st_transform(data, crs = 26916) # EPSG:26916

# extract UTM coordinates in km
coords <- st_coordinates(data) / 1000
data$X <- coords[, 1]
data$Y <- coords[, 2]
data <- sf::st_drop_geometry(data)


mesh <- make_mesh(data,
                  xy_cols = c("X", "Y"),
                  fmesher_func = fmesher::fm_mesh_2d_inla,
                  cutoff = 0.25)
mesh$mesh$n


# test mesh for speed:
# mesh <- make_mesh(data, xy_cols = c("X", "Y"), cutoff = 1)
# mesh$mesh$n
# pdf("mesh.pdf", width = 8, height = 11)
# plot(mesh, cex = 0.1)
# dev.off()

# intercept factor by year, spatio-temporal AR1 among years
data$year_fac <- as.factor(data$year)

m1 <- sdmTMB(
  habitat.quality.score.scaled ~ 1 + year_fac,
  time = "year",
  data = data,
  mesh = mesh,
  family = gaussian(link = "identity"),
  spatial = "on",
  spatiotemporal = "ar1",
  extra_time = c(2020), # ensure regular spacing
  silent = FALSE
)

sanity(m1)

data$resid=resid(m1)
data$UTM_X=data$X*1000
data$UTM_Y=data$Y*1000

data_sf <- st_as_sf(data,
                    coords = c("UTM_X", "UTM_Y"),
                    crs = 26916)

v <- variogram(resid ~ 1, data = data_sf[data_sf$year==2002,],
               cutoff = 5000, width = 100)

plot(v)


ggplot(data_sf[data_sf$year==2002,]) + geom_sf(aes(color=resid)) +
  scale_color_gradient2()
    
    

