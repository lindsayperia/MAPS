library(tidyverse)
library(here)
library(broom)
library(ggplot2)

data <- readRDS(here("Outputs", "combined_climate_light_FY.rds"))
data <- data %>%
  mutate(FY_doy = yday(FY_date), 
         SPEC_STA = paste(SPEC, STA, sep = "_"))

data2010 <- data %>%
  filter(year == 2010)
plot(x = data2010$anom_decision, y = data2010$temp_decision)

data %>%
  filter(STA == 11107 & 
           SPEC == "AMRO") %>%
  ggplot(aes(x = year, y = anom_decision)) + 
  geom_smooth(color = "steelblue", lwd = 1.5, method = "lm") + 
  geom_point(color = "steelblue") + 
  xlab("Year") +
  ylab("Temperature anomaly") +
  theme(strip.text = element_blank()) +
  theme(legend.position = "none") + theme(plot.subtitle = element_text(face="bold",size = 13)) +
  theme(panel.border = element_rect(colour = "black", fill=NA, linewidth =1),                        
        legend.position = "none", axis.line = element_line(colour = "black"),
        axis.text.x = element_text(color = "black", size = 12),axis.text.y =                        
          element_text(color = "black", size = 12),axis.title.x = element_text                        
        (color = "black", size = 12),
        axis.title.y = element_text(color = "black", size = 12)) + 
  theme_classic()

data %>%
  filter(STA == 11107 & 
           SPEC == "AMRO") %>%
  ggplot(aes(x = year, y = FY_doy)) + 
  geom_smooth(color = "steelblue", lwd = 1.5, method = "lm") + 
  geom_point(color = "steelblue") + 
  xlab("Year") +
  ylab("First hatch year capture day of the year") +
  theme(strip.text = element_blank()) +
  theme(legend.position = "none") + theme(plot.subtitle = element_text(face="bold",size = 13)) +
  theme(panel.border = element_rect(colour = "black", fill=NA, linewidth =1),                        
        legend.position = "none", axis.line = element_line(colour = "black"),
        axis.text.x = element_text(color = "black", size = 12),axis.text.y =                        
          element_text(color = "black", size = 12),axis.title.x = element_text                        
        (color = "black", size = 12),
        axis.title.y = element_text(color = "black", size = 12)) + 
  theme_classic()

##########################
### FY_doy - station model
SPEC_STA <- data$SPEC_STA

SPEC_STA_model <- as.data.frame(matrix(ncol = 6))
names(SPEC_STA_model) <- c("term", "estimate", "std.error", "statistic", "p.value","id")

for(i in 1:length(SPEC_STA)){
  model <- tidy(glm(FY_doy ~ year, 
                    family = gaussian,
                    data = data[data$SPEC_STA==SPEC_STA[i], ],))
  model$id <- SPEC_STA[i]
  SPEC_STA_model <- rbind(SPEC_STA_model, model)
}

# cleaning up station - species model data frame
SPEC_STA_model <- SPEC_STA_model %>%
  filter(term == "year") %>%
  select("id", "statistic") %>%
  mutate(STA = str_extract(id, "\\d+"),
         id = str_extract(id, "[[:upper:]][[:upper:]][[:upper:]][[:upper:]]"))

length(unique(SPEC_STA_model$STA))

#################################
### anom_decision - station model
STA <- unique(data$STA)

environmental_models <- as.data.frame(matrix(ncol = 7))
names(environmental_models) <- c("term", "estimate", "std.error", "statistic", "p.value","STA", "id")

for(i in 1:length(STA)){
  model <- tidy(lm(anom_decision ~ year, 
                   data = data[data$STA==STA[i], ],))
  model$STA <- STA[i]
  model$id <- "anom_decision"
  environmental_models <- rbind(environmental_models, model)
}

#################################
### anom_long - station model

for(i in 1:length(STA)){
  model <- tidy(lm(anom_long ~ year, 
                   data = data[data$STA==STA[i], ],))
  model$STA <- STA[i]
  model$id <- "anom_long"
  environmental_models <- rbind(environmental_models, model)
}

################################
### prcp_sum_decision - station model

for(i in 1:length(STA)){
  model <- tidy(lm(prcp_sum_decision ~ year, 
                   data = data[data$STA==STA[i], ],))
  model$STA <- STA[i]
  model$id <- "prcp_sum_decision"
  environmental_models <- rbind(environmental_models, model)
}

################################
### prcp_cov_decision - station model

for(i in 1:length(STA)){
  model <- tidy(lm(prcp_cov_decision ~ year, 
                   data = data[data$STA==STA[i], ],))
  model$STA <- STA[i]
  model$id <- "prcp_cov_decision"
  environmental_models <- rbind(environmental_models, model)
}

################################
### prcp_sum_long - station model

for(i in 1:length(STA)){
  model <- tidy(lm(prcp_sum_long ~ year, 
                   data = data[data$STA==STA[i], ],))
  model$STA <- STA[i]
  model$id <- "prcp_sum_long"
  environmental_models <- rbind(environmental_models, model)
}

plot(x = data$year, y = data$prcp_sum_long)
################################
### prcp_cov_long - station model

for(i in 1:length(STA)){
  model <- tidy(lm(prcp_cov_long ~ year, 
                   data = data[data$STA==STA[i], ],))
  model$STA <- STA[i]
  model$id <- "prcp_cov_long"
  environmental_models <- rbind(environmental_models, model)
}

################################
### light - station model

for(i in 1:length(STA)){
  model <- tidy(lm(light ~ year, 
                   data = data[data$STA==STA[i], ],))
  model$STA <- STA[i]
  model$id <- "light"
  environmental_models <- rbind(environmental_models, model)
}
# replaces NA's (no light the whole time) with 0
environmental_models <- environmental_models %>% 
  mutate(statistic = ifelse(is.na(statistic), 0, statistic))


################################################
### cleaning up environmental models data frame
env_models <- environmental_models %>%
  filter(term == "year") %>%
  select("STA", "id", "statistic") %>%
  pivot_wider(id_cols = "STA", 
              names_from = "id", 
              values_from = "statistic")


################################################
### merging data frames ###
combined_t_stats <- merge(SPEC_STA_model, env_models, by = "STA")
# saving data frame
saveRDS(combined_t_stats, here("Outputs", "combined_t_stats.rds"))

combined_t_stats <- combined_t_stats %>%
  mutate(SPEC_STA = paste(id, STA, sep = "_"))
distinct_t_stats <- distinct(combined_t_stats)

saveRDS(distinct_t_stats, here("Outputs", "distinct_t_stats.rds"))

################################################
### HISTOGRAMS OF VARIABLES ###
distinct_t_stats <- readRDS(here("Outputs", "distinct_t_stats.rds"))


# FY_doy tstat
ggplot(distinct_t_stats, aes(x = statistic)) + 
  geom_histogram(bins = 50) + 
  facet_wrap("id")

ggplot(distinct_t_stats, aes(x = statistic)) + 
  geom_histogram(bins = 50)

# anom_decision
ggplot(distinct_t_stats, aes(x = anom_decision)) + 
  geom_histogram(bins = 50)

# anom_long
ggplot(distinct_t_stats, aes(x = anom_long)) + 
  geom_histogram(bins = 50)

# prcp_sum_decision
ggplot(distinct_t_stats, aes(x = prcp_sum_decision)) + 
  geom_histogram(bins = 50)

# prcp cov decision
ggplot(distinct_t_stats, aes(x = prcp_cov_decision)) + 
  geom_histogram(bins = 50)

# prcp sum long
ggplot(distinct_t_stats, aes(x = prcp_sum_long)) + 
  geom_histogram(bins = 50)

# prcp cov long
ggplot(distinct_t_stats, aes(x = prcp_cov_long)) + 
  geom_histogram(bins = 50)

# light
ggplot(distinct_t_stats, aes(x = light)) + 
  geom_histogram(bins = 50)

######################################
# calculate years that each station-species combo covered
combined_climate_light_FY <- readRDS(here("Outputs", "combined_climate_light_FY.rds"))

range <- combined_climate_light_FY %>%
  group_by(SPEC, STA) %>%
  summarize(min(year), max(year))

range <- range %>%
  mutate(SPEC_STA = paste(SPEC, STA, sep = "_"))

combined_t_stats <- combined_t_stats %>%
  mutate(SPEC_STA = paste(id, STA, sep = "_"))

range_tstats <- merge(range, combined_t_stats, by = "SPEC_STA") %>%
  select(SPEC_STA, "min(year)", "max(year)", light) %>%
  distinct(SPEC_STA, .keep_all = T)

write.csv(range_tstats, "Outputs/range_light_tstats.csv")

