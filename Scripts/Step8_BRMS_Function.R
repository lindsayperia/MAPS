library(spaMM) 
library(spmodel)
library(performance) 
library(lme4)
library(glmmTMB)
library(tidyverse)
library(here)
library(DHARMa)
library(ggplot2)
library(patchwork)
library(colorspace)

## Entire Dataset
a <- readRDS(here("Outputs", "distinct_t_stats.rds"))
final_stations <- readRDS(here("Outputs", "STA_finallist.rds")) %>%
  select("STA", "DECLAT", "DECLNG")
data <- merge(a, final_stations, by = "STA")

### round spatial coordinates to include in spatial correlation structure of models
data$LatR <- round(data$DECLAT, digits = 3)
data$LongR <- round(data$DECLNG, digits = 3)

LatLongR <- paste(data$LatR,data$LongR,sep="")
length(unique(LatLongR)) # results in 270 unique points

colnames(data)[2] <- "SPEC"

data <- data %>%
  mutate(SPEC_STA = paste(SPEC, STA, sep = "_"))



#######################################################
#######################################################
##### subset data to two species for testing
#######################################################
#######################################################

#data2 <- data %>%
  #filter(SPEC %in% c("ORJU", "SOSP", "WIWA", "MGWA", "BCCH", "AMRO", "SWTH", "DOWO", "YEWA", "HOWR", "GRCA", "COYE", "BEWR", "OVEN", "NOCA", "TUTI", "WOTH", "CARW"))

unique(data$SPEC)
#unique(data2$SPEC)
#######################################################
#######################################################

library(brms)
library(tidyverse)
library(posterior)
library(rstan)

#######################################################
#######################################################
##### set up model priors and forumula
#######################################################
#######################################################

## weakly informative priors
priors2 <- c(
  prior(normal(0, 5), class = "b"),         # Fixed effects
  prior(normal(0, 5), class = "Intercept"),   # Intercept
  prior(normal(0, 1), class = "sdgp"),        # GP std dev
  prior(gamma(2, 1), class = "lscale")        # GP length-scale
)

## forumula
decisionFormula <- statistic ~ scale(anom_decision) + scale(prcp_sum_decision) + scale(prcp_cov_decision) + scale(light)  + gp(LongR, LatR, k = 5, c = 1)
longFormula <- statistic ~ scale(anom_long) + scale(prcp_sum_long) + scale(prcp_cov_long) + scale(light)  + gp(LongR, LatR, k = 5, c = 1)

#######################################################
#######################################################
##### set up directories to save model output and plots
#######################################################
#######################################################


dir.create(here("Models", "model_outputs"), showWarnings = FALSE)
dir.create(here("Models", "model_plots"), showWarnings = FALSE)

#######################################################
#######################################################
##### set up the function
#######################################################
#######################################################


run_brm_by_spec <- function(data, formula, family = gaussian(), output_csv = "summary_results.csv", gp_csv = "gp_hyperparameters.csv") {
  unique_species <- unique(data$SPEC)
  summary_list <- list()
  gp_list <- list()
  
  for (spec in unique_species) {
    cat("Fitting model for SPEC:", spec, "\n")
    # Subset data
    data_sub <- filter(data, SPEC == spec)
    
    # Skip if not enough data
    if (nrow(data_sub) < 10) next
    
    # Fit brm model
    fit <- brm(
      formula = formula,
      data = data_sub,
      family = gaussian(),
      prior = priors2,
      warmup = 1000, 
      thin = 2,
      chains = 4,
      cores = 4,
      iter = 7000,
      control = list(max_treedepth = 17, adapt_delta = 0.99),
      seed = 123,
      silent = TRUE
    )
    
    # Extract clean parameter summaries (1 row per parameter)
    param_summ <- posterior_summary(fit) %>%
      as.data.frame() %>%
      rownames_to_column("parameter") %>%
      rename(
        estimate = Estimate,
        est_error = Est.Error,
        l95 = Q2.5,
        u95 = Q97.5
      ) %>%
      mutate(SPEC = spec)
    
    # Add Rhat, Bulk_ESS, Tail_ESS
    sum <- summary(fit)
    
    diag_vals <- sum$fixed
    
    diag_vals <- diag_vals %>%
      mutate(parameter = rownames(diag_vals))
    
    diagnostics <- diag_vals %>%
      select(parameter, Rhat, Bulk_ESS, Tail_ESS)
    
    param_summ <- param_summ %>%
      mutate(parameter = str_remove(parameter, "^b_")) %>%
      left_join(diagnostics, by = "parameter") %>%
      filter(!str_detect(parameter, "zgp"))
    
    
    summary_list[[spec]] <- param_summ
    
    # Extract and save GP hyperparameters (if present)
    gp_params <- sum$gp
    gp_params$SPEC <- spec
    
    if (nrow(gp_params) > 0) {
      gp_list[[spec]] <- gp_params
    }
    
    # Save all trace plots to PDF
    trace_plots <- plot(fit, ask = FALSE)
    pdf(file = here("Models", paste0("model_plots/", spec, "_traceplots_decision.pdf")), width = 7, height = 5)
    for (p in trace_plots) {
      print(p)
    }
    dev.off()
    
    # Save posterior predictive check
    posterior_plot <- pp_check(fit, ndraws = 100)
    ggsave(here("Models", filename = paste0("model_plots/", spec, "_posterior_decision.png")),
           plot = posterior_plot, width = 7, height = 5)
    
    # Optionally save model
    saveRDS(fit, here("Models", file = paste0("model_outputs/", spec, "_model_decision.rds")))
  }
  
  # Combine and write outputs
  full_summary <- bind_rows(summary_list)
  write_csv(full_summary, output_csv)
  
  if (length(gp_list) > 0) {
    gp_summary <- bind_rows(gp_list)
    write_csv(gp_summary, gp_csv)
  }
}


#######################################################
#######################################################
##### Run the function
#######################################################
#######################################################

run_brm_by_spec(
  data = data,
  formula = decisionFormula,
  output_csv = "decision_model_summaries.csv",
  gp_csv = "decision_gp_summary.csv"
)

longFormula <- statistic ~ scale(anom_long) + scale(prcp_sum_long) + scale(prcp_cov_long) + scale(light)  + gp(LongR, LatR, k = 5, c = 1)
### re run formula with long names
run_brm_by_spec(
  data = data, 
  formula = longFormula, 
  output_csv = "long_model_summaries.csv", 
  gp_csv = "long_gp_summaries.csv"
)


###################################################
###################################################
## Model Comparisons ##
###################################################
###################################################
file_list <- list.files(path=here("Models/model_outputs"), pattern = ".rds")
file_names <- gsub(pattern = ".rds$", replacement = "", x = basename(file_list))

for(i in 1:length(file_names)){
  assign( file_names[i],readRDS(here("Models/model_outputs", file_list[i])))
}

AUWA_d_loo <- loo(AUWA_model_decision)
AUWA_l_loo <- loo(AUWA_model_long, reloo = T)
loo_compare(AUWA_d_loo, AUWA_l_loo) # 
AUWA_d_aic <- waic(AUWA_model_decision)
AUWA_d_aic$waic
AUWA_l_aic <- waic(AUWA_model_long)
AUWA_l_aic$waic

LISP_d_loo <- loo(LISP_model_decision, reloo = T)
LISP_l_loo <- loo(LISP_model_long)
loo_compare(LISP_d_loo, LISP_l_loo) # 
LISP_d_aic <- waic(LISP_model_decision)
LISP_d_aic$waic
LISP_l_aic <- waic(LISP_model_long)
LISP_l_aic$waic

AMRO_d_loo <- loo(AMRO_model_decision)
AMRO_l_loo <- loo(AMRO_model_long)
loo_compare(AMRO_d_loo, AMRO_l_loo) # DECISION
AMRO_d_aic <- waic(AMRO_model_decision)
AMRO_d_aic$waic
AMRO_l_aic <- waic(AMRO_model_long)
AMRO_l_aic$waic

BCCH_d_loo <- loo(BCCH_model_decision)
BCCH_l_loo <- loo(BCCH_model_long)
loo_compare(BCCH_d_loo, BCCH_l_loo) # NO DIFFERENCE
BCCH_d_aic <- waic(BCCH_model_decision)
BCCH_d_aic$waic
BCCH_l_aic <- waic(BCCH_model_long)
BCCH_l_aic$waic


BEWR_d_loo <- loo(BEWR_model_decision)
BEWR_l_loo <- loo(BEWR_model_long, reloo = T)
loo_compare(BEWR_d_loo, BEWR_l_loo) # DECISION - LOW SUPPORT
BEWR_d_aic <- waic(BEWR_model_decision)
BEWR_d_aic$waic
BEWR_l_aic <- waic(BEWR_model_long)
BEWR_l_aic$waic

CARW_d_loo <- loo(CARW_model_decision)
CARW_l_loo <- loo(CARW_model_long)
loo_compare(CARW_d_loo, CARW_l_loo) # NO DIFFERENCE
CARW_d_aic <- waic(CARW_model_decision)
CARW_d_aic$waic
CARW_l_aic <- waic(CARW_model_long)
CARW_l_aic$waic

COYE_d_loo <- loo(COYE_model_decision)
COYE_l_loo <- loo(COYE_model_long)
loo_compare(COYE_d_loo, COYE_l_loo) # long - low support
COYE_d_aic <- waic(COYE_model_decision)
COYE_d_aic$waic
COYE_l_aic <- waic(COYE_model_long)
COYE_l_aic$waic

DOWO_d_loo <- loo(DOWO_model_decision)
DOWO_l_loo <- loo(DOWO_model_long)
loo_compare(DOWO_d_loo, DOWO_l_loo) # NO DIFFERENCE
DOWO_d_aic <- waic(DOWO_model_decision)
DOWO_d_aic$waic
DOWO_l_aic <- waic(DOWO_model_long)
DOWO_l_aic$waic

GRCA_d_loo <- loo(GRCA_model_decision)
GRCA_l_loo <- loo(GRCA_model_long)
loo_compare(GRCA_d_loo, GRCA_l_loo) # NO DIFFERENCE
GRCA_d_aic <- waic(GRCA_model_decision)
GRCA_d_aic$waic
GRCA_l_aic <- waic(GRCA_model_long)
GRCA_l_aic$waic

HOWR_d_loo <- loo(HOWR_model_decision)
HOWR_l_loo <- loo(HOWR_model_long, reloo = T)
loo_compare(HOWR_d_loo, HOWR_l_loo) # LONG
HOWR_d_aic <- waic(HOWR_model_decision)
HOWR_d_aic$waic
HOWR_l_aic <- waic(HOWR_model_long)
HOWR_l_aic$waic

MGWA_d_loo <- loo(MGWA_model_decision, reloo = T)
MGWA_l_loo <- loo(MGWA_model_long, reloo = T)
loo_compare(MGWA_d_loo, MGWA_l_loo) # NO DIFFERENCE
MGWA_d_aic <- waic(MGWA_model_decision)
MGWA_d_aic$waic
MGWA_l_aic <- waic(MGWA_model_long)
MGWA_l_aic$waic

NOCA_d_loo <- loo(NOCA_model_decision)
NOCA_l_loo <- loo(NOCA_model_long)
loo_compare(NOCA_d_loo, NOCA_l_loo) # NO DIFFERENCE
NOCA_d_aic <- waic(NOCA_model_decision)
NOCA_d_aic$waic
NOCA_l_aic <- waic(NOCA_model_long)
NOCA_l_aic$waic

ORJU_d_loo <- loo(ORJU_model_decision)
ORJU_l_loo <- loo(ORJU_model_long)
loo_compare(ORJU_d_loo, ORJU_l_loo) # LONG
ORJU_d_aic <- waic(ORJU_model_decision)
ORJU_d_aic$waic
ORJU_l_aic <- waic(ORJU_model_long)
ORJU_l_aic$waic

OVEN_d_loo <- loo(OVEN_model_decision)
OVEN_l_loo <- loo(OVEN_model_long)
loo_compare(OVEN_d_loo, OVEN_l_loo) # NO DIFFERENCE
OVEN_d_aic <- waic(OVEN_model_decision)
OVEN_d_aic$waic
OVEN_l_aic <- waic(OVEN_model_long)
OVEN_l_aic$waic

SOSP_d_loo <- loo(SOSP_model_decision)
SOSP_l_loo <- loo(SOSP_model_long)
loo_compare(SOSP_d_loo, SOSP_l_loo) # NO DIFFERENCE
SOSP_d_aic <- waic(SOSP_model_decision)
SOSP_d_aic$waic
SOSP_l_aic <- waic(SOSP_model_long)
SOSP_l_aic$waic

SWTH_d_loo <- loo(SWTH_model_decision)
SWTH_l_loo <- loo(SWTH_model_long)
loo_compare(SWTH_d_loo, SWTH_l_loo) # NO DIFFERENCE
SWTH_d_aic <- waic(SWTH_model_decision)
SWTH_d_aic$waic
SWTH_l_aic <- waic(SWTH_model_long)
SWTH_l_aic$waic

TUTI_d_loo <- loo(TUTI_model_decision)
TUTI_l_loo <- loo(TUTI_model_long, reloo = T)
loo_compare(TUTI_d_loo, TUTI_l_loo) # NO DIFFERENCE
TUTI_d_aic <- waic(TUTI_model_decision)
TUTI_d_aic$waic
TUTI_l_aic <- waic(TUTI_model_long)
TUTI_l_aic$waic

WIWA_d_loo <- loo(WIWA_model_decision)
WIWA_l_loo <- loo(WIWA_model_long)
loo_compare(WIWA_d_loo, WIWA_l_loo) # LONG - LOW SUPPORT
WIWA_d_aic <- waic(WIWA_model_decision)
WIWA_d_aic$waic
WIWA_l_aic <- waic(WIWA_model_long)
WIWA_l_aic$waic

WOTH_d_loo <- loo(WOTH_model_decision, reloo = T)
WOTH_l_loo <- loo(WOTH_model_long)
loo_compare(WOTH_d_loo, WOTH_l_loo) # NO DIFFERENCE
WOTH_d_aic <- waic(WOTH_model_decision)
WOTH_d_aic$waic
WOTH_l_aic <- waic(WOTH_model_long)
WOTH_l_aic$waic

YEWA_d_loo <- loo(YEWA_model_decision, reloo = T)
YEWA_l_loo <- loo(YEWA_model_long, reloo = T)
loo_compare(YEWA_d_loo, YEWA_l_loo) # DECISION - LOW SUPPORT
YEWA_d_aic <- waic(YEWA_model_decision)
YEWA_d_aic$waic
YEWA_l_aic <- waic(YEWA_model_long)
YEWA_l_aic$waic


