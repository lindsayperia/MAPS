###### MAPS Phenology #######
### Author(s): SLJ
### Script name: Step1_IncorporateMissingEffort.R
### Most recent update: March 17, 2025

########## Objective/Description of Script #####################
# some of the more recent years of data (2016-2018) were missing from MAPS_Calculated_NET-HOURS.csv even though they had capture records
# we reached out to MAPS staff to obtain the missing information for these stations and years
# they sent us the file imported below called "MAPS_missing_effort.csv"
# we need values that described the number of effort hours at each station in each SP/IP/Year
# these numbers are calculated by taking into account the open & close times of the nets, the number of nets open, and the size of the nets across each SP/IP/Year
# these values were missing for the records in "MAPS_missing_effort.csv"
# this script performs the calculations to obtain these values
# it also combines the missing values with the larger, original net hours data in MAPS_Calculated_NET-HOURS 
#################################################################

#### Setup #####

# load packages
library(tidyverse)
library(stringr)
library(lubridate)
library(here)

# import net open and close times sent by Dani (9/28/23)
# these are the missing effort data
nets <- read.csv(here("Data", "MAPS_missing_effort.csv"), header = T)

# import the larger effort data spread sheet that contains the bulk of the effort data
calcnethrs <- read.csv(here("Data", "MAPS_Calculated_NET-HOURS.csv"), header=T)

#####################################################################
# First, we need to change the formatting of start and end times
# Current format: 53 is 5:30AM and 105 is 10:50AM
# all times are reported to the nearest 10 mins
# need to adjust numeric values (53, 105 etc) that are used in START and END into actual times so we can find how long the net was open

# look at START times
sort(unique(nets$START))
# these look ok

# look at END times
sort(unique(nets$END))
# looks good. All nets closed between 6 am and 2:10 pm (14:10 or 141)

# make formatting adjustments to get start and end time into a usable format
timefix <- nets %>%
  filter(if_all(c(START, END), complete.cases)) %>% # some stations have no values for START/END, so remove them
  mutate(
    start.hour = as.numeric(str_sub(START, end=-2)), # keep everything except last digit as the hour
    start.mins = ((as.numeric(str_sub(START, start=-1, end=-1)))*10), # make last digit in string into mins
    start.time = hm(str_c(start.hour, start.mins, sep=":")), # concatenate start.hour and start.mins together separated by : and convert to hour/min format using hm()
    end.hour = as.numeric(str_sub(END, end=-2)),
    end.mins = ((as.numeric(str_sub(END, start=-1, end=-1)))*10),
    end.time = hm(str_c(end.hour, end.mins, sep=":"))
    
  ) %>%
  select(-start.hour, -start.mins, -end.hour, -end.mins) # remove some columns to simplify

head(timefix)

# get a list of stations in nets that are missing start and end times
missingtimes <- nets %>%
  filter(if_all(c(START, END), is.na))

# which stations are affected?
unique(missingtimes$STA)
unique(missingtimes$YEAR)
# just STA = 15661 in YEAR = 2018

# Returning to work on timefix data frame...
# Do another check: are there rows any where the start and end time are the same or the end time is before start time?
oddtimes <- timefix %>%
  mutate(timediff = time_length(end.time - start.time, unit="hour")) %>% # find difference between start and end time in mins
  mutate(compare = if_else(timediff < 0, "before", if_else(timediff == 0, "same", "after"))) %>% # label rows to identify places where timediff is negative or equal to 0
  filter(compare %in% c("before", "same")) # filter to look only at problematic rows

nrow(oddtimes) # 4 instances
print(oddtimes)
# It is not obvious how/if we can fix this. Going to remove these rows

# remove rows:
timefix_clean <- timefix %>% 
  anti_join(., oddtimes) 

# check this worked:
nrow(timefix)-nrow(timefix_clean) # this should equal 4 because 4 rows have been removed

#####################################################################
### Calculate effort as the amount of time the nets were open adjusted by net size
# we need a total for:
# 1) each SP or subperiod (nested within IP and year) -> SP_NETHRS
# 2) each IP (nested within a year) -> IP_NETHRS
# 3) each year -> YR_NETHRS

SP_Eff <- timefix_clean %>%
  mutate( # create some new columns
    OpenTime = time_length(end.time - start.time, unit="hour"), # OpenTime contains the number of hours the net was open
    AdjEff= OpenTime * LENGTH # AdjEff is the time open adjusted by the length of the net
  ) %>%
  group_by(STA, YEAR, IP, SP) %>%
  summarize(SP_NETHRS = sum(AdjEff)) 
head(SP_Eff)

IP_Eff <- timefix_clean %>%
  mutate( # create some new columns
    OpenTime = time_length(end.time - start.time, unit="hour"), # OpenTime contains the number of hours the net was open
    AdjEff= OpenTime * LENGTH # AdjEff is the time open adjusted by the length of the net
  ) %>%
  group_by(STA, YEAR, IP) %>%
  summarize(IP_NETHRS = sum(AdjEff)) 
head(IP_Eff)

Yr_Eff <- timefix_clean %>%
  mutate( # create some new columns
    OpenTime = time_length(end.time - start.time, unit="hour"), # OpenTime contains the number of hours the net was open
    AdjEff= OpenTime * LENGTH # AdjEff is the time open adjusted by the length of the net
  ) %>%
  group_by(STA, YEAR)%>% # group by year and STA (station)
  summarize(YR_NETHRS =sum(AdjEff)) # find the total of adjusted effort for each year
head(Yr_Eff)

# combine
missingnethrs_SPIPYr <- SP_Eff %>% 
  left_join(., IP_Eff) %>%
  left_join(., Yr_Eff)

# examine the effort values to make sure they make sense and their are no extreme outliers
hist(missingnethrs_SPIPYr$SP_NETHRS, breaks=30) # plot histogram
fivenum(missingnethrs_SPIPYr$SP_NETHRS) # five number summary

hist(missingnethrs_SPIPYr$IP_NETHRS, breaks=30)
fivenum(missingnethrs_SPIPYr$IP_NETHRS)

hist(missingnethrs_SPIPYr$YR_NETHRS, breaks=30)
fivenum(missingnethrs_SPIPYr$YR_NETHRS) 

#####################################################################
# Return to the non-missing values
head(calcnethrs)
# IP_NETHRS here reflects the effort for the sub-period within the IP
# to make this more consistent with what we have created above, make some modifications
calcnethrs_SP <- calcnethrs %>%
  rename(SP_NETHRS = IP_NETHRS) # rename column

calcnethrs_IP <- calcnethrs_SP %>% 
  group_by(STA, YEAR, IP) %>%
  summarize(IP_NETHRS = sum(SP_NETHRS)) # calculate the IP_NETHRS

calcnethrs_SPIPYr <- left_join(calcnethrs_SP, calcnethrs_IP) %>% # join data frames
  arrange(STA, YEAR, IP, SP) %>%
  select(LOC:SP_NETHRS, IP_NETHRS, YR_NETHRS) # reorder columns

# put missing effort and original effort data together into one data frame
# missing effort needs columns LOC and STATION added

STAIDList <- calcnethrs %>% # get station identifying info
  select(LOC, STA, STATION) %>%
  distinct()

allnethrs_SPIPYr <- missingnethrs_SPIPYr %>%
  left_join(., STAIDList) %>% # join identifying info to the missing effort stations/years
  bind_rows(calcnethrs_SPIPYr) %>% # combine with original effort data
  select(LOC, STA, STATION, YEAR:YR_NETHRS) %>%
  arrange(STA, YEAR, IP, SP)
head(allnethrs_SPIPYr)

# save as RDS to incorporate into subsequent scripts
saveRDS(allnethrs_SPIPYr, here("Outputs","CalcNETHRs_Complete.rds"))

