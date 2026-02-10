#library(spaMM) 
#library(spmodel)
library(performance) 
library(lme4)
#library(glmmTMB)
library(tidyverse)
library(here)
#library(DHARMa)
library(ggplot2)
library(patchwork)
library(colorspace)

# load models
file_list <- list.files(path=here("Models/model_outputs"), pattern = ".rds")
file_names <- gsub(pattern = ".rds$", replacement = "", x = basename(file_list))

for(i in 1:length(file_names)){
  assign( file_names[i],readRDS(here("Models/model_outputs", file_list[i])))
}

#########################################################################################################################
### heatmap visualization ###
library(ape)
library(geiger)
library(ggtree)
# import phylogenetic tree for birds
birdtree<- read.tree(here("Data", "Jetz_ConsensusPhy.tre"))

### decision window model
df1 <- read.csv(here("Outputs", "decision_model_summaries.csv"), header =T)
df2 <- read.csv(here("Outputs", "long_model_summaries.csv"), header = T) %>%
  filter(parameter != "scalelight")
#filter to columns of interest
df <- rbind(df1, df2)

df_filtered <- df %>%
  filter(parameter %in% c(
    "scaleanom_decision",
    "scaleanom_long",
    "scaleprcp_sum_decision",
    "scaleprcp_sum_long",
    "scaleprcp_cov_decision",
    "scaleprcp_cov_long",
    "scalelight"
  ))

df_filtered$tvalue <- df_filtered$estimate/df_filtered$est_error
head(df_filtered)

df_sel <-df_filtered %>%
  select(SPEC,parameter,tvalue)


# pivot to wide so that each parameter t value has it a column
df_wide <- df_sel %>%
  pivot_wider(
    names_from = parameter,   # new column names from "parameter"
    values_from = tvalue           # values to fill from "tvalue"
  ) %>%
  select("SPEC", "scaleanom_decision", "scaleanom_long", "scaleprcp_sum_decision", "scaleprcp_sum_long",
         "scaleprcp_cov_decision", "scaleprcp_cov_long", "scalelight")

#### join df_wide with data.frame with STI and Species names

SN <- read.csv(here("Data", "Peria_SpeciesSTI.csv"), header =T)

jDat <- full_join(df_wide,SN, by="SPEC")

names(jDat)

## first resolve names in data to match birdtree taxonomy for below
jDat$Species3 <- ifelse(jDat$Species2 == "Cardellina_pusilla", "Wilsonia_pusilla", jDat$Species2)
jDat$Species3 <- ifelse(jDat$Species3 == "Dryobates_pubescens", "Picoides_pubescens", jDat$Species3)
jDat$Species3 <- ifelse(jDat$Species3 == "Poecile_atricapillus", "Parus_atricapillus", jDat$Species3)
jDat$Species3 <- ifelse(jDat$Species3 == "Setophaga_magnolia", "Dendroica_magnolia", jDat$Species3)
jDat$Species3 <- ifelse(jDat$Species3 == "Setophaga_petechia", "Dendroica_petechia", jDat$Species3)

rownames(jDat) <- jDat$Species3

phydat <- treedata(birdtree,jDat, sort=T)

birdtree <- phydat$phy
birddat <- as.data.frame(phydat$data)

#names(birddat)
# batch convert values to numeric
cols_to_convert <- c(2:5, 7, 11,12,14,16)

#birddat[cols_to_convert] <- lapply(birddat[cols_to_convert], function(x) as.numeric(as.character(x)))
#str(birddat)


# store reduced tree as a new object
birdtree_trim <- phydat$phy


# plot simplified phylogenetic tree
p <- ggtree(birdtree_trim) + geom_tiplab(as_ylab=TRUE) # plot names as y-axis to avoid them being truncated when plotting

p
# create a data frame with different potential species labels
codetospec <- read_csv(here("Data", "BirdCodetoSpecies.csv")) %>%
  select(SPEC, COMMONNAME)


specdat <- merge(birddat, codetospec, by = "SPEC")

namescodes <- specdat %>% dplyr::select(Species3, SPEC, COMMONNAME) %>% 
  rename(Species=SPEC) %>%
  mutate(SciName_Labels = str_replace(Species3, "_", " ")) # create version of scientific name without the underscore for labeling plot

# make plot of phylogenetic tree
treeplot <- ggtree(birdtree_trim) %<+% 
  namescodes + geom_tiplab(aes(label=COMMONNAME), # use SciName_Labels column from namescode to name tree tips
                           size = 3, # font size for tip labels
                           color="black", # font color for tip labels
                           offset=1, # amount of space between tips and labels
                           #family="opensans",
                           #fontface="italic"
  ) +
  hexpand(0.9) # specify a fraction of x range to expand the x-axis limit by. direction = 1 is for right side

treeplot

# organize data frame of species effects for plotting 
namescodes <- namescodes %>%
  mutate(SPEC = Species)



heatmap_dat <- df_filtered %>% #filter(! Variable %in% c("(Intercept)", "year2017", "year2018")) %>%
  left_join(., namescodes) %>%
  dplyr::select(Species3, parameter, tvalue) %>%
  pivot_wider(., names_from = parameter, values_from=tvalue ) %>%
  select("Species3", "scaleanom_decision", "scaleanom_long", "scaleprcp_sum_decision", "scaleprcp_sum_long",
         "scaleprcp_cov_decision", "scaleprcp_cov_long", "scalelight") %>%
  column_to_rownames(., var="Species3")

# plot species effects as heatmap with phylogenetic tree on left
library(colorspace)
# set up divergent palette
colorspace::diverging_hcl(n = 11, h = c(294, 146), c = c(32, 68), l = c(20, 97), power = c(1, 1.4), 
                          register = "custom_greenpurple" )


treeplusheatmap <- gheatmap(
  treeplot, heatmap_dat, offset=50, width=1.2,
  colnames_angle = 75, 
  colnames_offset_y = -0.2, 
  colnames_position="top",
  font.size=3,
  #family="opensans",
  hjust=0, 
  custom_column_labels = c("Temp. Anomaly - decision", "Temp. Anomaly - long", "Precipitation - decision", "Precipitation - long",
                           "Precipitation COV - decision", "Precipitation COV - long", "Light Pollution")) +
  scale_fill_continuous_diverging(palette = "cork", n_interp=11, mid = 0, limits=c(-3.5,3.5), name="t-statistic", rev=F)+
  vexpand(.2,1) +
  theme(axis.title.x = element_text(size = 8, face = "bold"),
        legend.title = element_text(size= 8),
        legend.text = element_text(size= 8))

treeplusheatmap


# save
ggsave(treeplusheatmap, filename = "Fig3_TreePlusHeatMap.pdf", path = here("Figures"), width=20, height=20, units = "cm")
ggsave(treeplusheatmap, filename = "Fig3_TreePlusHeatMap.jpg", path = here("Figures"), width=20, height=20, units = "cm")


############################################################################################################################
#########################################################################################################################
### change statistic histogram ###

tstats <- readRDS(here("Outputs", "distinct_t_stats.rds"))

changestat <- tstats %>%
  ggplot(aes(x = statistic)) + 
  geom_histogram(aes(fill = after_stat(x)), binwidth = 0.2, position = "identity") + 
  scale_fill_continuous_diverging(palette = "cork", mid = 0, limits=c(-5,5), name="t-statistic", rev=F) + 
  geom_vline(aes(xintercept = -1), 
             color = "darkgray", 
             linetype = "dashed", 
             size = 1) +
  geom_vline(aes(xintercept = 1), 
             color = "darkgray", 
             linetype = "dashed", 
             size = 1) +
  labs(x = "Breeding phenology change statistic", 
       y = "Number of models") +
  theme(axis.title.x = element_text(size = 8, face = "bold"),
        legend.title = element_text(size= 8),
        legend.text = element_text(size= 8)) +
  theme_classic()

changestat

ggsave(changestat, filename = "Fig2.0_ChangeStat.pdf", path = here("Figures"), width=20, height=12, units = "cm")
ggsave(changestat, filename = "Fig2.0_ChangeStat.jpg", path = here("Figures"), width=20, height=12, units = "cm")


#########################################################################################################################
### change stat for each species ###

tstats <- readRDS(here("Outputs", "distinct_t_stats.rds")) %>%
  mutate(SPEC = id)
names <- read.csv(here("Data", "BirdCodetoSpecies.csv"))
tstats_name <- merge(tstats, names)

for(i in unique(tstats$id)){
  
  tstats_sub <- tstats_name %>%
    filter(id == i)
  
  name <- unique(tstats_sub$COMMONNAME)
  specstat <- tstats_sub %>%
    ggplot(aes(x = statistic)) + 
    geom_histogram(aes(fill = after_stat(x)), binwidth = 0.2, position = "identity") + 
    scale_fill_continuous_diverging(palette = "cork", mid = 0, limits=c(-5,5), name="t-statistic", rev=F) + 
    geom_vline(aes(xintercept = -1), 
               color = "darkgray", 
               linetype = "dashed", 
               size = 1) +
    geom_vline(aes(xintercept = 1), 
               color = "darkgray", 
               linetype = "dashed", 
               size = 1) +
    xlim(-5, 5) +
    labs(x = "Breeding phenology change statistic", 
         y = "Number of models") +
    theme(axis.title.x = element_text(size = 8, face = "bold"),
          legend.title = element_text(size= 8),
          legend.text = element_text(size= 8)) +
    theme_classic() + 
    labs(subtitle = name) +
    theme(plot.subtitle = element_text(face="bold", size = 14))
  # temp anomaly
  anomstat <- tstats_sub %>%
    ggplot(aes(x = anom_decision)) + 
    geom_histogram(aes(fill = after_stat(x)), binwidth = 0.2, position = "identity") + 
    scale_fill_continuous_diverging(palette = "cork", mid = 0, limits=c(-8,8), name="t-statistic", rev=F) + 
    geom_vline(aes(xintercept = -1), 
               color = "darkgray", 
               linetype = "dashed", 
               size = 1) +
    geom_vline(aes(xintercept = 1), 
               color = "darkgray", 
               linetype = "dashed", 
               size = 1) +
    xlim(-8, 8) +
    labs(x = "Temperature anomaly change statistic", 
         y = "Number of models") +
    theme(axis.title.x = element_text(size = 8, face = "bold"),
          legend.title = element_text(size= 8),
          legend.text = element_text(size= 8)) +
    theme_classic() 
  # prcp sum 
  prcpsumstat <- tstats_sub %>%
    ggplot(aes(x = prcp_sum_decision)) + 
    geom_histogram(aes(fill = after_stat(x)), binwidth = 0.2, position = "identity") + 
    scale_fill_continuous_diverging(palette = "cork", mid = 0, limits=c(-8,8), name="t-statistic", rev=F) + 
    geom_vline(aes(xintercept = -1), 
               color = "darkgray", 
               linetype = "dashed", 
               size = 1) +
    geom_vline(aes(xintercept = 1), 
               color = "darkgray", 
               linetype = "dashed", 
               size = 1) +
    xlim(-8, 8) +
    labs(x = "Precipitation sum change statistic", 
         y = "Number of models") +
    theme(axis.title.x = element_text(size = 8, face = "bold"),
          legend.title = element_text(size= 8),
          legend.text = element_text(size= 8)) +
    theme_classic() 
  # prcp cov
  prcpcovstat <- tstats_sub %>%
    ggplot(aes(x = prcp_cov_decision)) + 
    geom_histogram(aes(fill = after_stat(x)), binwidth = 0.2, position = "identity") + 
    scale_fill_continuous_diverging(palette = "cork", mid = 0, limits=c(-8,8), name="t-statistic", rev=F) + 
    geom_vline(aes(xintercept = -1), 
               color = "darkgray", 
               linetype = "dashed", 
               size = 1) +
    geom_vline(aes(xintercept = 1), 
               color = "darkgray", 
               linetype = "dashed", 
               size = 1) +
    xlim(-8, 8) +
    labs(x = "Precipitation COV change statistic", 
         y = "Number of models") +
    theme(axis.title.x = element_text(size = 8, face = "bold"),
          legend.title = element_text(size= 8),
          legend.text = element_text(size= 8)) +
    theme_classic() 
  #light
  lightstat <- tstats_sub %>%
    ggplot(aes(x = light)) + 
    geom_histogram(aes(fill = after_stat(x)), binwidth = 0.2, position = "identity") + 
    scale_fill_continuous_diverging(palette = "cork", mid = 0, limits=c(-8,8), name="t-statistic", rev=F) + 
    geom_vline(aes(xintercept = -1), 
               color = "darkgray", 
               linetype = "dashed", 
               size = 1) +
    geom_vline(aes(xintercept = 1), 
               color = "darkgray", 
               linetype = "dashed", 
               size = 1) +
    xlim(-8, 8) +
    labs(x = "Light pollution change statistic", 
         y = "Number of models") +
    theme(axis.title.x = element_text(size = 8, face = "bold"),
          legend.title = element_text(size= 8),
          legend.text = element_text(size= 8)) +
    theme_classic() 
  
  plot <- specstat / (anomstat + lightstat) / (prcpcovstat +prcpsumstat)
  
  
  ggsave(plot, filename = paste(i, "decision_changestat.png", sep = "_"), path = here("Figures/Change stats"), width=20, height=12, units = "cm")
  
}



# all temp anomaly change stats
# temp anomaly
anomstat <- tstats %>%
  ggplot(aes(x = anom_decision)) + 
  geom_histogram(aes(fill = after_stat(x)), binwidth = 0.2, position = "identity") + 
  scale_fill_continuous_diverging(palette = "cork", mid = 0, limits=c(-8,8), name="t-statistic", rev=F) + 
  geom_vline(aes(xintercept = -1), 
             color = "darkgray", 
             linetype = "dashed", 
             size = 1) +
  geom_vline(aes(xintercept = 1), 
             color = "darkgray", 
             linetype = "dashed", 
             size = 1) +
  xlim(-8, 8) +
  labs(x = "Temperature anomaly change statistic", 
       y = "Number of models") +
  theme(axis.title.x = element_text(size = 8, face = "bold"),
        legend.title = element_text(size= 8),
        legend.text = element_text(size= 8)) +
  theme_classic() 
anomstat
ggsave(anomstat, filename = "Anom_ChangeStat.pdf", path = here("Figures"), width=20, height=12, units = "cm")

# prcp sum 
prcpsumstat <- tstats %>%
  ggplot(aes(x = prcp_sum_decision)) + 
  geom_histogram(aes(fill = after_stat(x)), binwidth = 0.2, position = "identity") + 
  scale_fill_continuous_diverging(palette = "cork", mid = 0, limits=c(-8,8), name="t-statistic", rev=F) + 
  geom_vline(aes(xintercept = -1), 
             color = "darkgray", 
             linetype = "dashed", 
             size = 1) +
  geom_vline(aes(xintercept = 1), 
             color = "darkgray", 
             linetype = "dashed", 
             size = 1) +
  xlim(-8, 8) +
  labs(x = "Precipitation sum change statistic", 
       y = "Number of models") +
  theme(axis.title.x = element_text(size = 8, face = "bold"),
        legend.title = element_text(size= 8),
        legend.text = element_text(size= 8)) +
  theme_classic() 
prcpsumstat
ggsave(prcpsumstat, filename = "PrcpSum_ChangeStat.pdf", path = here("Figures"), width=20, height=12, units = "cm")


