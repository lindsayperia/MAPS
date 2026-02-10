library(tidyverse)
library(here)
library(terra)
library(ncdf4)
library(lubridate)
library(stringr)

############################################################
##### PRECIPITATION DATA ##### RAIN YEAR AND DECISION WINDOW

daymet <- read_csv(here("Data", "DAYMET_4_24.csv"))
head(daymet)
prcp <- daymet %>%
  select(STA, date, prcp)
prcp$year <- format(as.Date(prcp$date), "%Y")

# first HY capture dates
HY_timeline <- readRDS(here("Outputs", "FirstFY_final_LP.rds"))

# assign date of Oct 1 the year prior for the rain year start
HY_rain <- HY_timeline %>%
  select(STA, SPEC, SPEC_STA, year, DATE, decision_end, decision_start)

HY_rain$RY_start <- ymd("2025-10-01")
year(HY_rain$RY_start) <- HY_rain$year-1

# assign id number
HY_rain$number <- 1:13581

HY_rain <- HY_rain %>%
  mutate(SPEC_STA_YR = paste(SPEC_STA, year, sep = "_"))

# for loop to calculate sum and coefficient of variation for decision window
HY_rain_decision <- as.data.frame(matrix(nrow = 13581, ncol = 3))
names(HY_rain_decision) <- c("SPEC_STA_YR", "prcp_sum_decision", "prcp_cov_decision")

for(i in HY_rain$number){ 
  num <- HY_rain %>%
    filter(number == i)
  
  rain <- prcp %>%
    filter(STA == num$STA & 
             date >= num$decision_start & 
             date < num$decision_end)
  
  HY_rain_decision[i, 1] <- num$SPEC_STA_YR
  HY_rain_decision[i, 2] <- sum(rain$prcp)
  HY_rain_decision[i, 3] <- sd(rain$prcp)/mean(rain$prcp)
}


data.na <- HY_rain_decision[rowSums(is.na(HY_rain_decision)) > 0,]
# replace NA's from COV of 0's with 0

HY_rain_decision <- HY_rain_decision %>% 
  mutate(prcp_cov_decision = ifelse(is.na(prcp_cov_decision), 0, prcp_cov_decision))

# for loop to calculate sum and coefficient of variation for rain year
HY_rain_year <- as.data.frame(matrix(nrow = 12581, ncol = 3))
names(HY_rain_year) <- c("SPEC_STA_YR", "prcp_sum_yr", "prcp_cov_yr")

for(i in HY_rain$number){ 
  num <- HY_rain %>%
    filter(number == i)
  
  rain <- prcp %>%
    filter(STA == num$STA & 
             date >= num$RY_start & 
             date < num$decision_start)
  
  HY_rain_year[i, 1] <- num$SPEC_STA_YR
  HY_rain_year[i, 2] <- sum(rain$prcp)
  HY_rain_year[i, 3] <- sd(rain$prcp)/mean(rain$prcp)
}

# merge decision window with rain year data
HY_rain_data <- merge(HY_rain_decision, HY_rain_year, by = "SPEC_STA_YR")
data.na <- HY_rain_data[rowSums(is.na(HY_rain_data)) > 0,]

saveRDS(HY_rain_data, here("Outputs", "summarized_prcp.rds"))


###############################
##### TEMPERATURE ANOMALY ##### EXTRACTING VALUES
# 1. Load the NetCDF data
ras.global <- rast(here("Data", "North_America_TAVG_Gridded_0p25deg.nc"))
sta <- readRDS(here("Outputs", "STA_finallist.rds"))

one <- ras.global$temperature_1

# 2. Define the point coordinates
lon <- sta$DECLNG
lat <- sta$DECLAT
coords <- data.frame(lon = lon, lat = lat)
pts <- vect(coords, crs="EPSG:4269")
crs <- crs(ras.global)
pts <- pts %>%
  project(crs)

# 3. Extract the value
extracted.global <- extract(ras.global, pts)

# new column names 537 columns
select.global <- extracted.global %>%
  select(starts_with("temperature"))

sta.names <- sta$STA
pivot <- names(select.global)
select.global$STA <- sta.names

pivoted <- pivot_longer(select.global, cols = pivot)
months<-rep(c(rep(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),times=175), 1, 2), times = 388)
pivoted$month <- months

years <- rep(c(rep(1850:2024, each = 12), rep(2025, each = 2)), times = 388)

pivoted$year <- years

TAVGanom <- pivoted %>%
  select(STA, value, month, year) %>%
  filter(year >= 1989 & 
           year <= 2018)
names(TAVGanom) <- c("STA", "TAVGanom", "month", "year")

saveRDS(TAVGanom, here("Outputs", "TAVGanomaly.rds"))


###############################################
##### TEMPERATURE ANOMALY ##### DECISION WINDOW
# calculating average anomaly for each spec/station/year combo
HY_timeline <- readRDS(here("Outputs", "FirstFY_final_LP.rds"))
TAVGanom <- readRDS(here("Outputs", "TAVGanomaly.rds"))

# create STA_YR column to match data
HY_timeline <- HY_timeline %>%
  mutate(SPEC_STA_YR = paste(SPEC_STA, year, sep = "_"), 
         STA_YR = paste(STA, year, sep = "_"))

TAVGanom <- TAVGanom %>%
  mutate(STA_YR = paste(STA, year, sep = "_"))

## proportion of each month that the decision window covers
HY_timeline_date <- HY_timeline %>%
  mutate(m1_days = as.numeric(days_in_month(decision_end) - mday(decision_start)), 
         m2_days = mday(decision_end), 
         m1_month = as.numeric(month(decision_start)), 
         m2_month = as.numeric(month(decision_end)))

## anomalies from months in each decision window 
decision_window <- HY_timeline_date %>%
  select("STA", "SPEC", "year", "SPEC_STA_YR","decision_start", "decision_end", "m1_month", "m2_month", "m1_days", "m2_days")
decision_window$m1_anom <- NA
decision_window$m2_anom <- NA
decision_window$id <- 1:13581

for(i in unique(decision_window$id)){ 
  id <- decision_window %>%
    filter(id == i)
  anom1 <- TAVGanom %>%
    filter(STA == id$STA & 
             year == id$year & 
             month == id$m1_month)
  decision_window[i, 11] <- anom1$TAVGanom
  anom2 <- TAVGanom %>%
    filter(STA == id$STA & 
             year == id$year & 
             month == id$m2_month) 
  decision_window[i, 12] <- anom2$TAVGanom
  
}

# weighted mean of anomalies
decision_window$decision_anom <- ((decision_window$m1_days*decision_window$m1_anom)+(decision_window$m2_days*decision_window$m2_anom))/30

# simplify df 
decision_window_anom <- decision_window %>%
  select("STA", "SPEC", "year", "SPEC_STA_YR", "decision_anom")
saveRDS(decision_window_anom, here("Outputs", "summarized_decision_TAVGanomaly.rds"))



#########################################
##### TEMPERATURE ANOMALY ##### LONG
HY_timeline_long <- HY_timeline_date %>%
  select("STA", "SPEC", "year", "SPEC_STA_YR","decision_start", "temp_start")

# calculating days in the first and last month of the period
HY_timeline_long <- HY_timeline_long %>%
  mutate(m1_days = as.numeric(days_in_month(temp_start) - mday(temp_start)), 
         m2_days = mday(decision_start),
         other_days = as.numeric((decision_start-temp_start)-m1_days-m2_days),
         m1_month = as.numeric(month(temp_start)), 
         m2_month = as.numeric(month(decision_start))
  )
# calculating days in the intermediate months (some timelines span 4 month while some span 2)
HY_timeline_long_intervals <- HY_timeline_long %>%
  mutate(m3_month = m1_month +1, 
         m4_month = m3_month +1, 
         m3_days = 60-m1_days-m2_days, 
         m4_days = m3_days - days_in_month(m3_month), 
         m3_days = 60-m1_days - m2_days - m4_days) # no NA's here

# recode negatives in m4_days as 0 using replace
#HY_temp_long_0 <- HY_timeline_long_intervals %>%
# mutate(m4_days = replace(HY_timeline_long_intervals$m4_days, -30, 0))

HY_temp_long_0 <- HY_timeline_long_intervals %>%
  mutate(m4_days = pmax(HY_timeline_long_intervals$m4_days, 0))


data.na <- HY_temp_long_0[rowSums(is.na(HY_temp_long_0)) > 0,]

unique(HY_temp_long_0$m4_days)

# check to see if days add up to 60 (yay!)
HY_temp_long_0$days <- HY_temp_long_0$m1_days + HY_temp_long_0$m2_days + HY_temp_long_0$m3_days + HY_temp_long_0$m4_days

# create column for temp anomaly
HY_temp_long_0$m1_anom <- NA
HY_temp_long_0$m2_anom <- NA
HY_temp_long_0$m3_anom <- NA
HY_temp_long_0$m4_anom <- NA

# pull anomalies for each month
HY_temp_long_0$id <- 1:13581
for(i in unique(HY_temp_long_0$id)){ 
  id <- HY_temp_long_0 %>%
    filter(id == i)
  anom1 <- TAVGanom %>%
    filter(STA == id$STA & 
             year == id$year & 
             month == id$m1_month)
  HY_temp_long_0[i, 17] <- anom1$TAVGanom
  anom2 <- TAVGanom %>%
    filter(STA == id$STA & 
             year == id$year & 
             month == id$m2_month) 
  HY_temp_long_0[i, 18] <- anom2$TAVGanom
  anom3 <- TAVGanom %>%
    filter(STA == id$STA & 
             year == id$year & 
             month == id$m3_month) 
  HY_temp_long_0[i, 19] <- anom3$TAVGanom
  anom4 <- TAVGanom %>%
    filter(STA == id$STA & 
             year == id$year & 
             month == id$m4_month) 
  HY_temp_long_0[i, 20] <- anom4$TAVGanom
}
data.na <- HY_temp_long_0[rowSums(is.na(HY_temp_long_0)) > 0,]

# weighted mean of anomalies
HY_temp_long_0$long_anom <- ((HY_temp_long_0$m1_days*HY_temp_long_0$m1_anom)+(HY_temp_long_0$m2_days*HY_temp_long_0$m2_anom)+(HY_temp_long_0$m3_days*HY_temp_long_0$m3_anom)+(HY_temp_long_0$m4_days*HY_temp_long_0$m4_anom))/60
data.na <- HY_temp_long_0[rowSums(is.na(HY_temp_long_0)) > 0,]

# simplify df 
temp_long_anom <- HY_temp_long_0 %>%
  select("STA", "SPEC", "year", "SPEC_STA_YR", "long_anom")

saveRDS(temp_long_anom, here("Outputs", "summarized_long_TAVGanomaly.rds"))


##################################
##### COMBINING CLIMATE DATA #####
anomaly_decision <- readRDS(here("Outputs", "summarized_decision_TAVGanomaly.rds"))
anomaly_long <- readRDS(here("Outputs", "summarized_long_TAVGanomaly.rds")) %>%
  select(-STA, -SPEC, -year)
prcp <- readRDS(here("Outputs", "summarized_prcp.rds"))

list <- list(anomaly_decision, anomaly_long, prcp)
climate <- list %>%
  reduce(full_join, by = "SPEC_STA_YR") 

data.na <- climate[rowSums(is.na(climate)) > 0,]

saveRDS(climate, here("Outputs", "climate_vars.rds"))



##############################################################
##### COMBINING CLIMATE, LIGHT, COORDINATES, AND FY DATE #####
# combining environmental data with date of first HY at each station, each year
climate_vars <- readRDS(here("Outputs", "climate_vars.rds"))
light <- readRDS(here("Outputs", "old_light_years.rds"))
stations <- read_csv(here("Data", "MAPS_STATION_location_and_operations.csv")) %>%
  select(STA, STATION)
firstFY <- readRDS(here("Outputs", "FirstFY_final_LP.rds"))
final_stations <- readRDS(here("Outputs", "STA_finallist.rds"))

station_list <- firstFY$STA

# original light df had values for every station, filter to just those we care about - also create STA_YR combo to merge
light <- light %>%
  filter(STA %in% station_list) %>%
  mutate(STA_YR = paste(STA, year, sep = "_"))

climate_vars <- climate_vars %>%
  mutate(STA_YR = paste(STA, year, sep = "_"))

firstFY <- firstFY %>%
  mutate(STA_YR = paste(STA, year, sep = "_"), 
         SPEC_STA_YR = paste(SPEC, STA_YR, sep = "_"))

final_stations <- final_stations %>%
  filter(STA %in% station_list)


envir_vars <- merge(climate_vars, light, by = "STA_YR")
FY_envir <- merge(firstFY, envir_vars, by = "SPEC_STA_YR") 

FY_envir_STA <- merge(FY_envir, final_stations, by = "STA") %>%
  select(STA_YR.x, STA, DECLAT, DECLNG, SPEC.x, year, DATE,  decision_anom, long_anom, prcp_sum_decision, prcp_cov_decision, prcp_sum_yr, prcp_cov_yr, light)
names(FY_envir_STA) <- c("STA_YR", "STA", "DECLAT", "DECLNG", "SPEC", "year", "FY_date", "anom_decision", "anom_long", "prcp_sum_decision", "prcp_cov_decision", "prcp_sum_long", "prcp_cov_long", "light")




# make sure this is empty
data.na <- data[rowSums(is.na(data)) > 0,]


#saveRDS(data, here("Outputs", "combined_climate_light_FY.rds"))
saveRDS(FY_envir_STA, here("Outputs", "combined_climate_light_FY.rds"))





################################################################################
### creating map of temperature and precipitation ###
### March ###
library(daymetr)


ras.global <- rast(here("Data", "Land_TAVG_Gridded_0p25deg_2010s.nc"))

plot(ras.global$temperature_3)

sta_vect <- vect(sta, geom = c("DECLNG", "DECLAT"))
plot(sta_vect, xlim = c(-62, -152), ylim = c(23, 67))
plot(ras.global$temperature_3, xlim = c(-62, -152), ylim = c(23, 67))
plot(sta_vect, add = T)
bbox <- "(-171.791110603, 18.91619, -66.96466, 71.3577635769)"
