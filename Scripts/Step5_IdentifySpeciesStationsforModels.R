###### MAPS Phenology #######
### Script name: Step5_IdentifySpeciesStationsforModels.R
## Author(s): SLJ
## Most recent update: March 16, 2025

########## Objective/Description of Script #####################
# Examine remaining capture records
# Decide on the criteria to keep a species/station combination
#################################################################

#### Setup ####
# load packages
library(tidyverse)
library(here)
library(stringr)
library(ggforce)
library(lubridate)

# import filtered capture data
capturedat_final <- readRDS(here("Outputs", "capturedat_final.rds"))

# import list of retain stations, years and IPs
STA_Yr_IP_final <- readRDS(here("Outputs", "STA_Yr_IP_final.rds"))

# make a new df that contains the number of years of data at each station
STAYrsOp <- STA_Yr_IP_final %>% 
  group_by(STA) %>%
  count() %>%
  rename(NumYrsOp = n)

range(STAYrsOp$NumYrsOp) # perform a quick check to make sure all stations have between 10 and 27 yrs
mean(STAYrsOp$NumYrsOp) # average station timeseries is 14.6 yrs

####################################################################

# Find counts of adults and first years for each station, species, and year
allsppcounts <- capturedat_final %>% 
  group_nest(STA, SPEC, AgeCat) %>% # put each station, species and age category into its own tibble
  mutate(
    yrcount = map(data,. %>% group_by(year) %>% summarize(NumObs=n())) # within each tibble, group by the year and find the number observed
  ) %>%
  unnest(yrcount) %>% # unnest to see results in a flat tibble
  arrange(STA, SPEC)

# Reorganize the data frame slightly 
allsppcounts_age <- allsppcounts %>% 
  dplyr::select(-data) %>% # remove the data
  pivot_wider(., names_from=AgeCat, values_from = NumObs) %>% # make wider to put Adult counts and First year counts into their own columns
  mutate(Adult=replace_na(Adult,0), # replace all NAs in column Adult with 0
         FirstYear = replace_na(FirstYear, 0)) # replace all NAs in column FirstYear with 0

# check there are no NAs left in these two columns (Adult and FirstYear):         
sum(is.na(allsppcounts_age$Adult)) # should equal 0
sum(is.na(allsppcounts_age$FirstYear)) # should equal 0

# Expand the data to get every combination of years/species at each station
allsppcounts_expand <- allsppcounts_age %>% 
  group_by(STA) %>% # group by station ID
  tidyr::expand(SPEC, year) # expand the data to make sure all combinations of species and years are present

# did this work as expected?
allsppcounts_expand %>% group_by(STA) %>% summarize(count=n_distinct(SPEC)) # do we have different number of species at each station? yes
# next, confirm that SppYrs==NumYrsOp in allspp_expand
equal.test <- allsppcounts_expand %>%
  group_by(STA, SPEC) %>% # group by the station and species
  summarize(SppYrs = n()) %>% # count the number of years associated with each species
  inner_join(., STAYrsOp, by="STA") %>% # add the number of years of operation for each station
  mutate(check = if_else(SppYrs==NumYrsOp, "ok", # compare number of years for a species with number of years at that station
                         if_else(SppYrs < NumYrsOp, "less", "more"))) # identify rows where they are not equal. Mark if SppYrs is either Less than or More than NumOpYrs

unique(equal.test$check) # All should be "ok" if this worked

# Join adult and first year counts with new expanded data and make all rows with missing values have a count of zero
allsppcounts_combine <- allsppcounts_expand %>%
  left_join(., allsppcounts_age) %>% # left_join will keep all rows in allspp_expand and add rows that match in allspp_age
  mutate(Adult=replace_na(Adult,0), # replace all NAs in column Adult with 0
         FirstYear = replace_na(FirstYear, 0)) # replace all NAs in column FirstYear with 0
print(allsppcounts_combine, n=50)

# summarize data for each station and species combination
# make columns that contain:
# NumYrs_ZeroFY = number of years where no first years were captured at the station
# NumYrs_AnyFY = number of years where at least 1 first year bird was captured at the station -> needed to get earliest capture date
# TotalFY = the number of first year birds caught across all the station's years of operation
# NumYrsOp = total number of years of data for the station

FY_summary <- allsppcounts_combine %>% 
  group_by(STA, SPEC) %>% # 
  summarize(NumYrs_ZeroFY = sum(FirstYear==0), # number of years where no FY birds captured
            NumYrs_AnyFY = sum(FirstYear >0), # number of years where one or more FY bird captured
            TotalFY = sum(FirstYear)) %>% # total number of FY birds of each species at each station across all years the station operated
            inner_join(.,STAYrsOp, by="STA") # add number years operation for each station
#View(FY_summary)  

# we  don't want to measure change in phenology at stations where many of the years had no captures of first year birds
# this step applies a filter to keep only species/station combinations where there were 10 or more operating years where first year birds were caught
FY_filter <- FY_summary %>%
  filter(NumYrs_AnyFY >= 10)

# this prints the number of stations for each species based on the thresholds set in the previous two steps
spp_summary <- FY_filter %>%
  group_by(SPEC) %>%
  count() %>%
  arrange(desc(n))
#View(spp_summary)

# keep all species with 30 or more models
spp_summary_30 <- spp_summary %>%
  filter(n >=30)

spp30 <- spp_summary_30 %>% pull(SPEC) # get vector of species with 30 or more models

# use the vector of species to get a vector of species/station combinations to examine
SPECSTA_spp30 <- FY_filter %>%
  filter(SPEC %in% spp30) %>%
  mutate(SPEC_STA = paste(SPEC, STA, sep ="_")) %>%
  pull(SPEC_STA)

# examine each species/station time series and calculate time lags where no first year birds were caught
lags <- allsppcounts_combine %>% 
  mutate(SPEC_STA = paste(SPEC, STA, sep ="_")) %>%
  filter(SPEC_STA %in% SPECSTA_spp30) %>%
  group_by(SPEC, STA) %>% # group by SPEC and STA 
  filter(FirstYear >= 1) %>%
  arrange(SPEC, STA, year) %>%
  mutate(yrlag = year - lag(year)) # calculates the lag between the consecutive rows of year

# restrict to species/stations combinations where the lags are 5 or more years
# we will examine these visually using plots
lags5ormore <- lags %>%
  filter(yrlag >=5) %>%
  select(SPEC, STA, SPEC_STA, yrlag)
nrow(lags5ormore) # there are 106 to examine

# make vector of species/stations that we want to plot
STASPEClags <- lags5ormore %>% pull(SPEC_STA)

# make plots
# creating a bar chart for each species/station where time (year) is on x-axis and number of FY caught is on y-axis
# need to examine these plots for large time stretches where there are no bars (aka no FY birds)
plots <- allsppcounts_combine %>% 
  mutate(SPEC_STA = paste(SPEC, STA, sep ="_")) %>%
  filter(SPEC_STA %in% STASPEClags) %>%
  ggplot(aes(x = year, y=FirstYear)) +
  geom_col() +
  labs(x = "years", y = "# of first year captures") +
  theme_classic()

# print on multiple pages with one plot per species/station
plots + facet_wrap_paginate(~SPEC_STA, scales="free", nrow=3, ncol=3, page = 1) # view page 1 to check this is working as expected

# export all the plots in a single pdf to examine
pdf(here("Figures", "SPEC_STA_lag_plots.pdf"), onefile = TRUE)
for(i in 1:11){ 
  print(plots + facet_wrap_paginate(~SPEC_STA, scales="free", nrow =3 , ncol = 3, page = i))
}
dev.off()
# after examining these plots, we decided to keep all stations and species


# combine identified species/stations/years with the actual capture data
# keep only earliest FY birds for each species/station/year:
FirstFY_spp30 <- capturedat_final %>% 
  mutate(SPEC_STA = paste(SPEC, STA, sep ="_"),
         date_capture = as.Date(DATE, format = "%Y-%m-%d")) %>% # convert capture date to date format %>%
  filter(SPEC_STA %in% SPECSTA_spp30) %>%
  filter(AgeCat == "FirstYear") %>%
  group_by(STA, SPEC, year) %>%
  arrange(IP, date_capture) %>%
  slice_head() # keep the first row in each group, which will be the earliest date


# get mean capture date for each species and station
# also get the mean date one month prior to the capture date for each species and station
str(FirstFY_spp30)
meanFYcapture_spp30 <- FirstFY_spp30 %>%
  mutate(date_monthprior = as.Date(DATE, format = "%Y-%m-%d") - days(31), # get the date 31 days prior to the capture
        dayofyr_capture = yday(date_capture), # convert date to day of year (julian)
        dayofyr_monthprior = yday(date_monthprior)) %>% # convert the timepoint 1 month before capture to day of year (julian)
  group_by(STA, SPEC) %>% # group data by station and species
  summarize(meandayofyr_capture = mean(dayofyr_capture), # find the mean julian of capture date for each species/station combination
            meandayofyr_monthprior = mean(dayofyr_monthprior)) %>%
  mutate(across(starts_with("mean"), ~round(.x, 0))) # round all columns that start with "mean" to nearest integer

# join the date ranges identified in the previous step back to the larger data frame
FirstFY_final <- left_join(FirstFY_spp30, meanFYcapture_spp30) %>%
  select(LOC, STATION, STA, SPEC, SPEC_STA, year, DATE, AgeCat:meandayofyr_monthprior)
# there are a lot of unnecessary columns here
# I have simplified this but any of the dropped columns could be added back in during this step if needed

# save output for use in subsequent scripts
saveRDS(FirstFY_final, here("Outputs", "FirstFY_final.rds"))






# first day of year for each species and station
firstFYcapture_spp30 <- FirstFY_spp30 %>%
  mutate(dayofyr_capture = yday(date_capture)) %>% # convert date to day of year (julian)
  group_by(STA, SPEC) %>% # group data by station and species
  summarize(firstdayofyr_capture = min(dayofyr_capture)) # find the mean julian of capture date for each species/station combination

BreedingTimeline <- read_csv(here("Data", "BreedingTimeline.csv"))
BreedingTimeline <- BreedingTimeline %>%
  select(SPEC, DelayAvg) %>%
  mutate(DelayAvg = round(DelayAvg))

BreedingTimeline_yr <- merge()

# calculating 30 day decision window and longer temperature window
## CHANGE THIS TO USE ACTUAL DATES INSTEAD OF DAY OF YEAR
decision_window <- firstFYcapture_spp30 %>%
  merge(BreedingTimeline, by = "SPEC") %>%
  mutate(SPEC_STA = paste(SPEC, STA, sep = "_"))

first_FY_timeline <- merge(FirstFY_spp30, decision_window, by = "SPEC_STA") %>%
  mutate(firstdayofyr_capture = as.Date(firstdayofyr_capture, format = "%m-%d-%y"))
year(first_FY_timeline$firstdayofyr_capture) <- first_FY_timeline$year       

first_FY_timeline <- first_FY_timeline %>%
  mutate(decision_end = firstdayofyr_capture - DelayAvg, 
         decision_start = decision_end -30, 
         temp_start = decision_start - 60) %>%
  select(STA.x, SPEC.x, SPEC_STA, year, DATE, decision_end, decision_start, temp_start)
names(first_FY_timeline) <- c("STA", "SPEC", "SPEC_STA", "year", "DATE", "decision_end", "decision_start", "temp_start")

saveRDS(first_FY_timeline, here("Outputs", "FirstFY_final_LP.rds"))















######## EXAMPLE OF HOW TO JOIN WITH CLIMATE DATA #######

# make small data set to experiment with
# keeping only STA 11101 and 11106 for 3 species
subset <- FirstFY_final %>%
  filter(STA %in% c("11101", "11106")) %>%
  filter(SPEC %in% c("MGWA", "WIWA", "BCCH"))

# import simulated precip data with daily values
here()
fakeprcp <- read.csv("fakeprcp.csv", header=T)
head(fakeprcp) # you'll want your climate data in long format similar to this. This may require some wrangling steps not shown here
str(fakeprcp) # the date column is stored as characters

# get the mean precipitation for each species/station 
example <- subset %>%
  select(-DATE, -date_capture) %>% # remove capture date columns as these are no longer needed and could be confusing
  left_join(fakeprcp, ., by = c("STA", "year"), relationship = "many-to-many") %>% # we expect a many-to-many relationship for this join
  mutate( prcp_date = as.Date(date, format = "%Y-%m-%d"), # convert the climate dates to date format. This may need to be modified depending on the format of the date
          prcp_dayofyr = yday(prcp_date), # get day of year (julian date) for the climate measurements
          range = if_else(prcp_dayofyr < meandayofyr_capture &  # identify the range of climates dates to keep
                            prcp_dayofyr >= meandayofyr_monthprior, 'keep', 'drop')) %>%
  filter(range == "keep") %>% # remove all the dates that are not needed
  group_by(STA, SPEC, year) %>% # group data
  summarize(meanprcp = mean(prcp)) # calculate the mean precip within each year for each station/species
# Note: you could also calculate total precip in the last step of this series of pipes, but I imagine for most temp related measures you'll want the mean

# assuming you had all the years for each species/station, you could now use the "example" data frame to model change in climate over time
