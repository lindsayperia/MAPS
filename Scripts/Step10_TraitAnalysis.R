library(ggplot2)
library(ggeffects)
library(ape)
library(geiger)
library(nlme)
library(effects)
library(here)
library(tidyr)
library(dplyr)
library(performance)
library(tidyverse)


### decision window model
df <- read.csv(here("Outputs", "decision_model_summaries.csv"), header =T)

#filter to columns of interest

df_filtered <- df %>%
  filter(parameter %in% c(
    "scaleanom_decision",
    "scaleprcp_sum_decision",
    "scaleprcp_cov_decision",
    "scalelight"
  ))

df_filtered$tvalue <- df_filtered$estimate/df_filtered$est_error
head(df_filtered)

df1 <-df_filtered %>%
  select(SPEC,parameter,tvalue)


# pivot to wide so that each parameter t value has it a column
df_wide <- df1 %>%
  pivot_wider(
    names_from = parameter,   # new column names from "parameter"
    values_from = tvalue           # values to fill from "tvalue"
  )

write_csv(df_wide, here("Outputs", "decision_results.csv"))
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


### join jDat with precip range, body mass, handwing index, diet, annual precip data

Pdat <- read.csv(here("Data", "traits.csv"),header=TRUE)

Pdat2 <-Pdat %>%
  select(Tree.name, HWI, Body.mass..log., Diet, AnnualPrecip)
Pdat2$Species3 <- Pdat2$Tree.name

jdat2 <- left_join(jDat, Pdat2, by = "Species3")


### join jDat2 with eye data
eyeD <- read.csv(here("Data", "eye.csv"), header =T)
head(eyeD)

eyeD2 <- eyeD %>%
  select(GS, C.T, Source)
eyeD2$Species3 <- eyeD2$GS

jdat3_d <- left_join(jdat2, eyeD2, by = "Species3")

# save jdat3 so you don't have to keep all other huge databases

write.csv(jdat3_d,here("Outputs", "DecisionTraits.csv"))

######################
### load and pair tree

rownames(jdat3_d) <- jdat3_d$Species3

tree_out<- read.tree(here("Data", "Jetz_ConsensusPhy.tre"))


phydat <- treedata(tree_out,jdat3_d, sort=T)

birdtree <- phydat$phy
birddat <- as.data.frame(phydat$data)

names(birddat)
# batch convert values to numeric
cols_to_convert <- c(2:5, 7, 11,12,14,16)

birddat[cols_to_convert] <- lapply(birddat[cols_to_convert], function(x) as.numeric(as.character(x)))
str(birddat)


############################
##### Anomaly model
############################
# fixed lambda at zero because estimated outside of bounds below zero
m1 <- gls(scaleanom_decision ~ STI+Body.mass..log., data =birddat, correlation = corPagel(0, phy=birdtree,fixed=T, form = ~Species3))
summary(m1)
check_model(m1)

dfM1 <- predictorEffect("STI", m1)
plot(dfM1, ask =FALSE, xlab = "Thermal niche", ylab = "Sensitivity to decision window temperature anomaly", main="")
dfM1df<-data.frame(dfM1)

D1<-ggplot(data=dfM1df,aes(x=STI,y=fit))+
  geom_line(color="steelblue",lwd=1.5)+
  geom_ribbon(aes(ymin=lower, ymax=upper), fill = "steelblue", alpha=.2, lwd=.1)
#+xlim(min(dat$CT_imp),max(dat$CT_imp))

trait_plot1<-D1+geom_point(data=jDat,aes(x=STI,y=scaleanom_decision),color="steelblue",pch=19, size = 3.1)+
  labs(x="Thermal niche", y = "Sensitivity to temperature anomaly")+
  theme_classic()  +theme(panel.border = element_rect(colour = "black", fill=NA, size=1), panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"),
                          axis.text.x = element_text(color = "black", size = 12),axis.text.y = element_text(color = "black", size = 12),axis.title.x = element_text(color = "black", size = 12),
                          axis.title.y = element_text(color = "black", size = 12))+geom_hline(yintercept=0, linetype="dashed", color = "gray", size=.6) +
  labs(subtitle = "(a)")+ theme(plot.subtitle = element_text(face="bold", size = 14))

trait_plot1


############################
##### Precip cov decision model
############################
m3 <- gls(scaleprcp_cov_decision ~ AnnualPrecip+Body.mass..log., data =birddat, correlation = corPagel(0, phy=birdtree,fixed=F, form = ~Species3))
summary(m3) # no relationship
check_model(m3)
############################
##### Precip sum decision model
############################
m2 <- gls(scaleprcp_sum_decision ~ AnnualPrecip+Body.mass..log., data =birddat, correlation = corPagel(0, phy=birdtree,fixed=F, form = ~Species3))
summary(m2) # no relationship
check_model(m2)
########################
### HWI and anomaly ###
########################
m4 <- gls(scaleanom_decision ~ HWI+Body.mass..log., data =birddat, correlation = corPagel(0, phy=birdtree,fixed=T, form = ~Species3))
summary(m4) # no relationship
check_model(m4)
#################################
#################################
## now CT (dim light vision), but remove NA of 2 missing species
#################################
#################################

# Remove rows where the 'C.T column has NA values
dfCT <- jdat3_d %>% 
  filter(!is.na(C.T)) #%>%
  #filter(SPEC != "WIWA")

## now need to pair the tree again, etc

phyCTdat <- treedata(tree_out,dfCT, sort=T)

CTtree <- phyCTdat$phy
CTdat <- as.data.frame(phyCTdat$data)

# batch convert values to numeric
cols_to_convert <- c(2:5, 7, 11,12,14,16)

CTdat[cols_to_convert] <- lapply(CTdat[cols_to_convert], function(x) as.numeric(as.character(x)))
str(CTdat)

#############################################################################################
### light and dim light vision ###
# fixed lambda at zero because estimated at lower
mCT <- gls(scalelight ~ Body.mass..log. + C.T, data =CTdat, correlation = corPagel(0, phy=birdtree,fixed=T, form = ~Species3))
summary(mCT) 
check_model(mCT)

dfCT <- predictorEffect("C.T", mCT)
plot(dfCT, ask =FALSE, xlab = "Dim light vision", ylab = "Sensitivity to light pollution", main="")
dfCTdf<-data.frame(dfCT)

E1<-ggplot(data=dfCTdf,aes(x=C.T,y=fit))+
  geom_line(color="steelblue",lwd=1.5)+
  geom_ribbon(aes(ymin=lower, ymax=upper), fill="steelblue",alpha=.2, lwd=.1)
#+xlim(min(dat$CT_imp),max(dat$CT_imp))

E1+geom_point(data=CTdat,aes(x=C.T,y=scalelight),color="steelblue",size=3.1,pch=19)+
  labs(x="Dim light vision", y = "Sensitivity to light pollution")+
  theme_classic()  +theme(panel.border = element_rect(colour = "black", fill=NA, size=1), panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"),
                          axis.text.x = element_text(color = "black", size = 12),axis.text.y = element_text(color = "black", size = 12),
                          axis.title.x = element_text(color = "black", size = 12),axis.title.y = element_text(color = "black", size = 12))+geom_hline(yintercept=0, linetype="dashed", color = "gray", size=.6)+
  labs(subtitle = "(b)")+ theme(plot.subtitle = element_text(face="bold", size = 14))



dfCT <- predictorEffect("Body.mass..log.", mCT)
plot(dfCT, ask =FALSE, xlab = "Dim light vision", ylab = "Log of body mass (g)", main="")
dfCTdf<-data.frame(dfCT)

E1<-ggplot(data=dfCTdf,aes(x=Body.mass..log.,y=fit))+
  geom_line(color="steelblue",lwd=1.5)+
  geom_ribbon(aes(ymin=lower, ymax=upper), fill="steelblue",alpha=.2, lwd=.1)
#+xlim(min(dat$CT_imp),max(dat$CT_imp))

E1+geom_point(data=CTdat,aes(x=Body.mass..log.,y=scalelight),color="steelblue",size=3.1,pch=19)+
  labs(x="Log of body mass (g)", y = "Sensitivity to light pollution")+
  theme_classic()  +theme(panel.border = element_rect(colour = "black", fill=NA, size=1), panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"),
                          axis.text.x = element_text(color = "black", size = 12),axis.text.y = element_text(color = "black", size = 12),
                          axis.title.x = element_text(color = "black", size = 12),axis.title.y = element_text(color = "black", size = 12))+geom_hline(yintercept=0, linetype="dashed", color = "gray", size=.6)+
  labs(subtitle = "(c)")+ theme(plot.subtitle = element_text(face="bold", size = 14))


##############################################################################################################################
#########################
### long window model ###
#########################
df <- read.csv(here("Outputs", "long_model_summaries.csv"), header =T)

#filter to columns of interest

df_filtered <- df %>%
  filter(parameter %in% c(
    "scaleanom_long",
    "scaleprcp_sum_long",
    "scaleprcp_cov_long",
    "scalelight"
  ))

df_filtered$tvalue <- df_filtered$estimate/df_filtered$est_error
head(df_filtered)

df1 <-df_filtered %>%
  select(SPEC,parameter,tvalue)


# pivot to wide so that each parameter t value has it a column
df_wide <- df1 %>%
  pivot_wider(
    names_from = parameter,   # new column names from "parameter"
    values_from = tvalue           # values to fill from "tvalue"
  )

write_csv(df_wide, here("Outputs", "long_results.csv"))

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



### join jDat with precip range, body mass, handwing index, diet, annual precip data

Pdat <- read.csv(here("Data", "traits.csv"),header=TRUE)

Pdat2 <-Pdat %>%
  select(Tree.name, HWI, Body.mass..log., Diet, AnnualPrecip)
Pdat2$Species3 <- Pdat2$Tree.name

jdat2 <- left_join(jDat, Pdat2, by = "Species3")


### join jDat2 with eye data
eyeD <- read.csv(here("Data", "eye.csv"), header =T)
head(eyeD)

eyeD2 <- eyeD %>%
  select(GS, C.T, Source)
eyeD2$Species3 <- eyeD2$GS

jdat3 <- left_join(jdat2, eyeD2, by = "Species3")
str(jdat3)
# save jdat3 so you don't have to keep all other huge databases

write.csv(jdat3,here("Outputs", "LongTraits.csv"))

######################
### load and pair tree

rownames(jdat3) <- jdat3$Species3

tree_out<- read.tree(here("Data", "Jetz_ConsensusPhy.tre"))


phydat <- treedata(tree_out,jdat3, sort=T)

birdtree <- phydat$phy
birddat <- as.data.frame(phydat$data)

names(birddat)
# batch convert values to numeric
cols_to_convert <- c(2:5, 7, 11,12,14,16)

birddat[cols_to_convert] <- lapply(birddat[cols_to_convert], function(x) as.numeric(as.character(x)))
str(birddat)


############################
##### Anomaly long model
############################
# fixed lambda at zero because estimated outside of bounds below zero
m1 <- gls(scaleanom_long ~ STI+Body.mass..log., data =birddat, correlation = corPagel(0, phy=birdtree,fixed=T, form = ~Species3))
summary(m1)
check_model(m1)
# no relationship


############################
##### Precip cov long model
############################
dfPRCP <- birddat %>% 
  filter(SPEC != "HOWR")
m3 <- gls(scaleprcp_cov_long ~ AnnualPrecip+Body.mass..log., data =dfPRCP, correlation = corPagel(0, phy=birdtree,fixed=F, form = ~Species3))
summary(m3) # no relationship
check_model(m3)

#######################jdat3############################
##### Precip sum decision model
############################
m2 <- gls(scaleprcp_sum_long ~ AnnualPrecip+Body.mass..log., data =dfPRCP, correlation = corPagel(0, phy=birdtree,fixed=T, form = ~Species3))
summary(m2) 
check_model(m2)

#######################
### HWI and anomaly ###
m2 <- gls(scaleanom_long ~ HWI+Body.mass..log., data = birddat, correlation = corPagel(0, phy=birdtree,fixed=T, form = ~Species3))

summary(m2) # no relationship
check_model(m2)

#######################
##### light model #####

# Remove rows where the 'C.T column has NA values
dfCT <- jdat3 %>% 
  filter(!is.na(C.T)) #%>%
 # filter(SPEC != "WIWA")

## now need to pair the tree again, etc

phyCTdat <- treedata(tree_out,dfCT, sort=T)

CTtree <- phyCTdat$phy
CTdat <- as.data.frame(phyCTdat$data)

# batch convert values to numeric
cols_to_convert <- c(2:5, 7, 11,12,14,16)

CTdat[cols_to_convert] <- lapply(CTdat[cols_to_convert], function(x) as.numeric(as.character(x)))
str(CTdat)

# fixed lambda at zero because estimated at lower
mCT <- gls(scalelight ~ Body.mass..log. + C.T, data =CTdat, correlation = corPagel(0, phy=birdtree,fixed=T, form = ~Species3))
summary(mCT) 
check_model(mCT)

dfCT <- predictorEffect("C.T", mCT)

plot(dfCT, ask =FALSE, xlab = "Dim light vision", ylab = "Sensitivity to light pollution", main="")

dfCTdf<-data.frame(dfCT)

E1<-ggplot(data=dfCTdf,aes(x=C.T,y=fit))+
  geom_line(color="steelblue",lwd=1.5)+
  geom_ribbon(aes(ymin=lower, ymax=upper), fill="steelblue",alpha=.2, lwd=.1)
#+xlim(min(dat$CT_imp),max(dat$CT_imp))

trait_plot2<-E1+geom_point(data=CTdat,aes(x=C.T,y=scalelight),color="steelblue",size=3.1,pch=19)+
  labs(x="Dim light vision", y = "Sensitivity to light pollution")+
  theme_classic()  +theme(panel.border = element_rect(colour = "black", fill=NA, size=1), panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"),
                          axis.text.x = element_text(color = "black", size = 12),axis.text.y = element_text(color = "black", size = 12),
                          axis.title.x = element_text(color = "black", size = 12),axis.title.y = element_text(color = "black", size = 12))+geom_hline(yintercept=0, linetype="dashed", color = "gray", size=.6)+
  labs(subtitle = "(b)")+ theme(plot.subtitle = element_text(face="bold", size = 14))

trait_plot2

##
dfCT2 <- predictorEffect("Body.mass..log.", mCT)

plot(dfCT2, ask =FALSE, xlab = "Natural log body mass (g)", ylab = "Sensitivity to light pollution", main="")

dfCTdf2<-data.frame(dfCT2)

E1<-ggplot(data=dfCTdf2,aes(x=Body.mass..log.,y=fit))+
  geom_line(color="steelblue",lwd=1.5)+
  geom_ribbon(aes(ymin=lower, ymax=upper), fill="steelblue",alpha=.2, lwd=.1)
#+xlim(min(dat$CT_imp),max(dat$CT_imp))

E2<-E1+geom_point(data=CTdat,aes(x=Body.mass..log.,y=scalelight),color="steelblue",size=3.1,pch=19)+
  labs(x="Natural log body mass (g)", y = "Sensitivity to light pollution")+
  theme_classic()  +theme(panel.border = element_rect(colour = "black", fill=NA, size=1), panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"),
                          axis.text.x = element_text(color = "black", size = 12),axis.text.y = element_text(color = "black", size = 12),
                          axis.title.x = element_text(color = "black", size = 12),axis.title.y = element_text(color = "black", size = 12))+geom_hline(yintercept=0, linetype="dashed", color = "gray", size=.6)+
  labs(subtitle = "a")+ theme(plot.subtitle = element_text(face="bold", size = 14))

E2

###############################################################################################################################################################
### Panel of 2 trait plots ###
library(patchwork)

trait_panel <- trait_plot1 + trait_plot2
trait_panel

# save
ggsave(trait_panel, filename = "Fig5_TraitPanel.pdf", path = here("Figures"), width=24, height=10, units = "cm")
ggsave(trait_panel, filename = "Fig5_TraitPanel.png", path = here("Figures"), width=24, height=10, units = "cm")


###############################################################################################################################################################
### Model fit x migration tendency (HWI) ###

traits <- read_csv(here("Outputs", "LongTraits.csv"))
fit <- read_csv(here("Outputs", "ModelFit.csv"))

trait_fit <- merge(traits, fit, by = "SPEC")

mHWI <- gls(ModelDiff ~ HWI, data =trait_fit, correlation = corPagel(0, phy=birdtree,fixed=T, form = ~Species3), weights = varFixed(~1/sqrt(SEdifference)), method = "ML")
summary(mHWI) 
check_model(mHWI)

dfHWI <- predictorEffect("HWI", mHWI)

plot(dfHWI, ask =FALSE, xlab = "Hand-wing index", ylab = "Model strength", main="")

dfHWIdf<-data.frame(dfHWI)

HWI1<-ggplot(data=dfHWIdf,aes(x=HWI,y=fit))+
  geom_line(color="steelblue",lwd=1.5)+
  geom_ribbon(aes(ymin=lower, ymax=upper), fill="steelblue",alpha=.2, lwd=.1)
#+xlim(min(dat$CT_imp),max(dat$CT_imp))
HWI1

trait_fit <- trait_fit %>%
  mutate(ymin = ModelDiff - SEdifference, 
         ymax = ModelDiff + SEdifference)

HWI2<-HWI1+geom_point(data=trait_fit,aes(x=HWI,y=ModelDiff),color="steelblue",size=3.1,pch=19)+
  #geom_errorbar(data=trait_fit, aes(ymin = ymin, ymax = ymax),color = "steelblue", alpha = 0.5, width = 0) +
  labs(x="Hand-wing index", y = "Model strength")+
  theme_classic()  +theme(panel.border = element_rect(colour = "black", fill=NA, size=1), panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"),
                          axis.text.x = element_text(color = "black", size = 12),axis.text.y = element_text(color = "black", size = 12),
                          axis.title.x = element_text(color = "black", size = 12),axis.title.y = element_text(color = "black", size = 12))+geom_hline(yintercept=0, linetype="dashed", color = "gray", size=.6)

HWI2
# I can't get the errorbars for work on this plot!
# save plot
ggsave(HWI2, filename = "Fig4_HWI.pdf", path = here("Figures"), width=20, height=12, units = "cm")
ggsave(HWI2, filename = "Fig4_HWI.jpg", path = here("Figures"), width=20, height=12, units = "cm")


