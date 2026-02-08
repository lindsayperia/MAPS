library(ggspatial)
library(sf)
library(terra)
library(tidyverse)
library(here)
library(broom)

#############################################
### load MAPS station data 


stations <- readRDS(here("Outputs", "STA_finallist.rds"))


# make a new data frame called st_coord_10yr which only contains the coordinates for the stations
#st_coord <- stations  %>% dplyr::select(DECLNG, DECLAT) %>% # keep columns DECLNG and DECLAT
 # rename (Long=DECLNG, Lat = DECLAT) # Rename the columns to Long and Lat
# need to order the columns with longitude first, latitude second


#############################################
### Import Nighttime Light Rasters ###

# import all .tif for nighttime lights: 1992 to 2018, every 2 years. Annual values
nightlight_rasters <- list.files(path="~/Documents/Cal Poly/Thesis/MAPS-Phenology/Data/Old Nighttime Light Files", pattern='tif$', full.names = T)

# combine rasters into a stack
NTL_1992to18 <- terra::rast(nightlight_rasters)

# 2009 to 2011 have a slightly different extent
NTL_diffextent <- list.files(path="~/Documents/Cal Poly/Thesis/MAPS-Phenology/Data/Old Nighttime Light Files/2009 to 2011", pattern='tif$', full.names = T)
NTL_2009to11 <-terra::rast(NTL_diffextent)

ext(NTL_1992to18)
ext(NTL_2009to11)
# different extents

# change extent of 2009 to 2011 to match other years
ext(NTL_2009to11) <- ext(NTL_1992to18)

# put all years together into a single raster
stackNL <- c(NTL_1992to18, NTL_2009to11)

# store projection details for Nighttime Lights rasters as an object called crs_NL
crs_NL <- crs(stackNL) # EPSG:4326 is the projection (+proj=longlat +datum=WGS84 +no_defs)


##################################################################

### make the station locations into spatial points and set CRS as NAD83
stlocs <- st_as_sf(st_coord, coords = c(1:2), crs="+proj=longlat +ellps=GRS80 +datum=NAD83 +no_defs +towgs84=0,0,0")
class(stlocs)

# using the terra package
st_coord <- stations  %>% dplyr::select(DECLNG, DECLAT) %>% # keep columns DECLNG and DECLAT
  rename(lon=DECLNG, lat = DECLAT) # make a df of coordinates with columns lon and lat
points <- vect(st_coord, crs ="EPSG:4269") # make the df into a vector and specify CRS as NAD83
points_prj <- points %>% project(crs_NL) # project points to WGS84 to match the light layers

###########################################################################
#### get values for points with a 500m buffer

# uses the object points_prj and the terra package
pts_buffer <- points_prj %>% terra::buffer(width=500)

# zonal function with the buffered points
#pts_buff_sf_vect <- vect(pts_buffer_terra)
zonal <- terra::zonal(stackNL, pts_buffer, fun=mean, na.rm=T)
zonal$ID <- 1:388

###### merge with stations and pivot
stlist <- stations %>% dplyr::select(STA, DECLNG, DECLAT) %>% # keeping some identifier columns for the stations
  rename (Long=DECLNG, Lat = DECLAT) # rename columns to Long and Lat
stlist$ID <- 1:388
zonal_sta <- merge(stlist, zonal, by = "ID") 

zonal_pivot <- zonal_sta %>% 
  pivot_longer(
    cols = `Harmonized_DN_NTL_1992_calDMSP`:`Harmonized_DN_NTL_2011_calDMSP`, # includes 1992 - 2018, but the columns are not in order
    names_to = "year",
    values_to = "light"
  ) %>%
  mutate(year = as.numeric(parse_number(year)), 
         STA = as.character(STA)) %>%
  select(-ID)

saveRDS(zonal_pivot, here("Outputs", "old_light_years.rds"))
##############################################################################
# calculate change statistics

## old zonal
STA <- unique(zonal_pivot$STA)
zonal_models <- as.data.frame(matrix(ncol = 7))
names(zonal_models) <- c("term", "estimate", "std.error", "statistic", "p.value","STA", "id")

for(i in 1:length(STA)){
  model <- tidy(lm(light ~ year, 
                   data = zonal_pivot[zonal_pivot$STA==STA[i], ],))
  model$STA <- STA[i]
  model$id <- "light"
  zonal_models <- rbind(zonal_models, model)
}
# replaces NA's (no light the whole time) with 0
zonal_models_sub <- zonal_models %>% 
  mutate(statistic = ifelse(is.na(statistic), 0, statistic)) %>%
  filter(term == "year") 

# save data
saveRDS(zonal_models_sub, here("Outputs/old_light.rds"))
