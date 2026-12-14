
# -----------------------------
# 1. LOAD PACKAGES
# -----------------------------

# Packages ----
rm(list = ls())
set.seed(999)
library(tidyverse)
library(tidybayes)
library(viridis)
library(ggpubr)
library(ggdist)
library(ggimage)
library(coda)
library(png)
library(gt)
library(flextable)
library(officer)
library(here) # better then file.path()
library(magick)

dir.create(here("results", "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("images"), showWarnings = FALSE)

# -----------------------------
# RE-CREATE ANALYSIS DATASET  
# -----------------------------

fullDataset <- read.csv(here("data", "fullDataset.csv"))
goodData    <- read.csv(here("data", "goodData.csv"))
sites = read.csv(here("data", "urbanization_USA_Canada_500m.csv"))%>%
  rename(dev = urban_percent) %>%
  dplyr::select(-any_of(c("ID", "X", "Longitude")))

dataset <- goodData %>%
  left_join(sites, by = "Name") %>%
  tidyr::drop_na()

# Must match the values used in 01_prepare_data.R
minSurveys    <- 50
julianWindow  <- 152:213


# Load the rjags model fits saved as RDS files ----
all_fits_500m  <- readRDS(here("results", "models", "500m", "arthropod_all_fits_500m.rds"))
caterpillarFit <- readRDS(here("results", "models", "500m", "caterpillarFit500.rds"))
spiderFit      <- readRDS(here("results", "models", "500m", "spiderFit500.rds"))
beetleFit      <- readRDS(here("results", "models", "500m", "beetleFit500.rds"))
truebugFit     <- readRDS(here("results", "models", "500m", "truebugFit500.rds"))
hopperFit      <- readRDS(here("results", "models", "500m", "hopperFit500.rds"))
antFit         <- readRDS(here("results", "models", "500m", "antFit500.rds"))
grasshopperFit <- readRDS(here("results", "models", "500m", "grasshopperFit500.rds"))

get_mcmc_diagnostics <- function(fit, model_name) {
  
  rhat <- gelman.diag(fit, autoburnin = FALSE)$psrf[, 1]
  ess <- effectiveSize(fit)
  
  summary_stats <- summary(fit)$statistics
  quantiles <- summary(fit)$quantiles
  
  tibble(
    model = model_name,
    Parameter = names(rhat),
    Mean = summary_stats[, "Mean"],
    SE = summary_stats[, "SD"],      # posterior SD
    CI_lower = quantiles[, "2.5%"],
    CI_upper = quantiles[, "97.5%"],
    Rhat = as.numeric(rhat),
    ESS = as.numeric(ess)
  )
}

fits <- list(
  Caterpillar = caterpillarFit,
  Spider = spiderFit,
  Beetle = beetleFit,
  TrueBug = truebugFit,
  Hopper = hopperFit,
  Ant = antFit,
  Grasshopper = grasshopperFit
)

diagnostics_table <- bind_rows(
  lapply(names(fits), function(name) {
    get_mcmc_diagnostics(fits[[name]], name)
  })
) %>%
  as.data.frame() %>%
  mutate(
    model = case_when(
      model == "Caterpillar" ~ "caterpillars",
      model == "Beetle" ~ "beetles",
      model == "Spider" ~ "spiders",
      model == "TrueBug" ~ "true bugs",
      model == "Hopper" ~ "hoppers",
      model == "Ant" ~ "ants",
      model == "Grasshopper" ~ "orthopterans"
    )
  )

diagnostics_table




# Arthropod silhouette images ----

catImage <- readPNG(here("images", "caterpillar.png"))
antImage <- readPNG(here("images", "ant.png"))
beetleImage <- readPNG(here("images", "beetle.png"))
spiderImage <- readPNG(here("images", "spider.png"))
hopperImage <- readPNG(here("images", "leafhopper.png"))
truebugImage <- readPNG(here("images", "truebugs.png"))
# grasshopperImage <- readPNG(here("images", "grasshopper.png")) 
# https://www.phylopic.org/images/0de35750-d9ba-472a-b4f2-3c630777fcc3/acrididae

# https://www.phylopic.org/images/0de35750-d9ba-472a-b4f2-3c630777fcc3/acrididae
grasshopperImage = image_read('images/grasshopper.png') %>% 
  image_convert(type = "truecolor") %>% 
  as.raster()


################################################################################

dataset$dev_c = as.numeric(scale(dataset$dev))
dataset$lat_c  = as.numeric(scale(dataset$Latitude))
dataset$dev_lat = dataset$dev_c * dataset$lat_c
dataset$method = as.numeric(dataset$ObservationMethod == "Visual")


# Three latitude levels: -1 SD, mean (0), +1 SD
lat_levels = c(-1, 0, 1)
latitudes = c(-1, 0, 1)
# levels of urbanization to compare: 95% and 5%

dev_low  <- quantile(dataset$dev_c, 0.05)
dev_high <- quantile(dataset$dev_c, 0.95)
pred_grid = expand.grid(
  dev_c = seq(min(dataset$dev_c), max(dataset$dev_c), length.out = 50),
  lat_c = lat_levels,
  method = 0  # fix ObservationMethod, as Visual. Change to 1 if you prefer beating sheet.
)

latitude_colors <- c(
  "Low"  = "#F2B134",  # orange-yellow
  "Mid"  = "#56B4E9",  # sky blue
  "High" = "#1D4E89"   # dark blue
)
################################################################################
# Caterpillar
################################################################################

yymax = 0.018
xxmax = 40

# Extract posterior draws
caterpillarPost_draws = as.mcmc(do.call(rbind, caterpillarFit)) %>%
  as.data.frame()

# For each posterior sample, calculate predicted probability
caterpillarPred_grid_long = pred_grid %>%
  crossing(post_draw = 1:nrow(caterpillarPost_draws)) %>%
  mutate(
    beta_0      = caterpillarPost_draws$beta_0[post_draw],
    beta_dev    = caterpillarPost_draws$beta_dev[post_draw],
    beta_lat    = caterpillarPost_draws$beta_lat[post_draw],
    beta_int    = caterpillarPost_draws$beta_int[post_draw],
    beta_method = caterpillarPost_draws$beta_method[post_draw],
    logit_p = beta_0 + beta_dev*dev_c + beta_lat*lat_c + beta_int*(dev_c*lat_c) + beta_method*method,
    p       = plogis(logit_p), # marginal estimates of dev
    marginal_dev = p * (1 - p) * (beta_dev + beta_int * lat_c) # This is calculated on probability scale
  )

caterpillarDevAME =  caterpillarPred_grid_long %>%
  group_by(post_draw) %>%
  summarise(AME = mean(marginal_dev), .groups = "drop") %>% 
  summarise(
    mean_AME = mean(AME),
    CI_lower = quantile(AME, 0.025),
    CI_upper = quantile(AME, 0.975)
  )

# AME is change in P divided by change in dev (for this case). dp/ddev.
# see: https://clas.ucdenver.edu/marcelo-perraillon/content/marginal-effects-lisbon
# Using the chain rule, ...dp/ddev = dp/dn * dn/ddev. dn is simply the linear predictors of the model
# p(1-p) = dp/dn; beta_dev + beta_int * lat_c = dn/ddev. 
# so, dp/ddev = p * (1 - p) * (beta_dev + beta_int * lat_c) 


caterpillarSlopes = caterpillarPost_draws %>%
  as.data.frame() %>%
  mutate(
    slope_low  = beta_dev + beta_int * -1,
    slope_mid  = beta_dev + beta_int * 0,
    slope_high = beta_dev + beta_int * 1
  ) %>%
  summarise(
    mean_low  = mean(slope_low),
    se_low    = sd(slope_low),
    ci_low_l  = quantile(slope_low, 0.025),
    ci_low_u  = quantile(slope_low, 0.975),
    
    mean_mid  = mean(slope_mid),
    se_mid    = sd(slope_mid),
    ci_mid_l  = quantile(slope_mid, 0.025),
    ci_mid_u  = quantile(slope_mid, 0.975),
    
    mean_high = mean(slope_high),
    se_high   = sd(slope_high),
    ci_high_l = quantile(slope_high, 0.025),
    ci_high_u = quantile(slope_high, 0.975),
    
    # Bayesian tail-area p-values
    p_low  = 2 * min(mean(slope_low  > 0), mean(slope_low  < 0)),
    p_mid  = 2 * min(mean(slope_mid  > 0), mean(slope_mid  < 0)),
    p_high = 2 * min(mean(slope_high > 0), mean(slope_high < 0))
  )

# Because the model produces samples from the posterior distribution, we can easily compute probabilities for any hypothesis about the parameter values. For example, we can estimate the probability that the effect of urbanization exceeds a biologically meaningful threshold (e.g., 0.028) by calculating the Proportion of posterior samples greater than that value. you can further compute P(a<slope<b∣data)

caterpillarSlopes_long = tibble(
  Latitude = factor(c("Low", "Mid", "High"),
                    levels = c("Low", "Mid", "High")),
  Estimate = c(caterpillarSlopes$mean_low,
               caterpillarSlopes$mean_mid,
               caterpillarSlopes$mean_high),
  SE       = c(caterpillarSlopes$se_low,
               caterpillarSlopes$se_mid,
               caterpillarSlopes$se_high),
  CI_lower = c(caterpillarSlopes$ci_low_l,
               caterpillarSlopes$ci_mid_l,
               caterpillarSlopes$ci_high_l),
  CI_upper = c(caterpillarSlopes$ci_low_u,
               caterpillarSlopes$ci_mid_u,
               caterpillarSlopes$ci_high_u),
  p_value  = c(caterpillarSlopes$p_low,
               caterpillarSlopes$p_mid,
               caterpillarSlopes$p_high)
) %>% mutate('95% credible interval' = ifelse(p_value < 0.05, 'Excludes zero', 'Includes zero'))


caterpillarSlopes_long

caterpillarPred_summary = caterpillarPred_grid_long %>%
  group_by(dev_c, lat_c) %>%
  summarise(
    p_median = median(p, na.rm = TRUE),
    p_lower  = quantile(p, 0.025, na.rm = TRUE),
    p_upper  = quantile(p, 0.975, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    Latitude = case_when(
      lat_c == -1 ~ "Low",
      lat_c ==  0 ~ "Mid",
      lat_c ==  1 ~ "High",
      TRUE ~ NA_character_
    ),
    Latitude = factor(
      Latitude,
      levels = c("Low", "Mid", "High")),
    dev = dev_c * sd(dataset$dev, na.rm = TRUE) +
      mean(dataset$dev, na.rm = TRUE)) %>%
  left_join(
    caterpillarSlopes_long,
    by = "Latitude")



CaterpillarPlot <- ggplot(
  caterpillarPred_summary,
  aes(
    x = dev,
    y = p_median,
    color = Latitude,
    group = Latitude
  )
) +
  geom_ribbon(
    aes(
      ymin = p_lower,
      ymax = p_upper,
      fill = Latitude
    ),
    alpha = 0.20,
    color = NA
  ) +
  geom_line(
    aes(linetype = `95% credible interval`),
    linewidth = 1
  ) +
  scale_color_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_fill_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_linetype_manual(
    name = "95% Credible interval",
    values = c(
      "Includes zero" = "dotdash",
      "Excludes zero" = "solid"
    ),
    drop = FALSE
  ) +
  labs(
    x = "% Urban Development",
    y = "Proportion of surveys"
  ) +
  annotation_raster(
    catImage,
    ymin = 0.085,
    ymax = 0.085 + yymax,
    xmin = 60,
    xmax = 60 + xxmax
  ) +
  guides(
    fill = "none",
    linetype = guide_legend(
      keywidth = 2.5,
      override.aes = list(linewidth = 1.2)
    )
  ) +
  theme_minimal()

CaterpillarPlot



caterpillar_slope_draws = caterpillarPost_draws %>%
  as.data.frame() %>%
  mutate(
    Low  = beta_dev + beta_int * -1,
    Mid  = beta_dev + beta_int * 0,
    High = beta_dev + beta_int * 1
  ) %>%
  dplyr::select(Low, Mid, High) %>%   
  tidyr::pivot_longer(
    cols = everything(),
    names_to = "Latitude",
    values_to = "Slope"
  ) %>% 
  mutate(Latitude = factor(Latitude, 
                           levels= c("Low","Mid","High")))


ggplot(caterpillar_slope_draws, aes(x = Slope, y = Latitude, fill = Latitude)) +
  stat_halfeye(.width = 0.95) +
  scale_color_viridis_d(name = "Latitude", direction = -1) +
  scale_fill_viridis_d(name = "Latitude", direction = -1) +
  labs(
    x = "Urbanization effect",
    y = "",
    title = "Caterpillars: Posterior slopes by latitude"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_minimal()


caterpillarPercent_grid = dataset %>%
  dplyr::ungroup() %>%
  dplyr::select(lat_c, method) %>%
  tidyr::crossing(post_draw = 1:nrow(caterpillarPost_draws)) %>%
  mutate( # for each posterior draw, pull the corresponding regression coefficients
    beta_0      = caterpillarPost_draws$beta_0[post_draw],
    beta_dev    = caterpillarPost_draws$beta_dev[post_draw],
    beta_lat    = caterpillarPost_draws$beta_lat[post_draw],
    beta_int    = caterpillarPost_draws$beta_int[post_draw],
    beta_method = caterpillarPost_draws$beta_method[post_draw],
    
    eta_low = # log odds at low urbanization
      beta_0 +
      beta_dev * dev_low +
      beta_lat * lat_c +
      beta_int * (dev_low * lat_c) +
      beta_method * method,
    
    eta_high = # log odds at high urbanization
      beta_0 +
      beta_dev * dev_high +
      beta_lat * lat_c +
      beta_int * (dev_high * lat_c) +
      beta_method * method,
    # Convert log-odds → probabilities
    p_low  = plogis(eta_low),
    p_high = plogis(eta_high),
    
    PercentChange =
      100 * (p_high - p_low) / p_low )


caterpillarPercentAME =
  caterpillarPercent_grid %>%
  group_by(post_draw) %>%
  summarise(
    PercentChange = mean(PercentChange),
    .groups="drop") %>%
  summarise(
    Mean = mean(PercentChange),
    Lower = quantile(PercentChange,.025),
    Upper = quantile(PercentChange,.975))


###  Percentage change at low mid and high latitude
percent_change <- lapply(latitudes, function(L){
  
  ## Prediction at minimum observed urbanization
  eta_low <-
    caterpillarPost_draws$beta_0 +
    caterpillarPost_draws$beta_dev * dev_low +
    caterpillarPost_draws$beta_lat * L +
    caterpillarPost_draws$beta_int * (dev_low * L) +
    caterpillarPost_draws$beta_method * 0
  
  ## Prediction at maximum observed urbanization
  eta_high <-
    caterpillarPost_draws$beta_0 +
    caterpillarPost_draws$beta_dev * dev_high +
    caterpillarPost_draws$beta_lat * L +
    caterpillarPost_draws$beta_int * (dev_high * L) +
    caterpillarPost_draws$beta_method * 0
  
  p_low  <- plogis(eta_low)
  p_high <- plogis(eta_high)
  
  tibble(
    Latitude = factor(L,
                      levels = c(-1,0,1),
                      labels = c("Low","Mid","High")),
    PercentChange =
      100 * (p_high - p_low) / p_low
  )
  
}) %>%
  bind_rows()

percent_change %>%
  group_by(Latitude) %>%
  summarise(
    Mean  = mean(PercentChange),
    Lower = quantile(PercentChange, 0.025),
    Upper = quantile(PercentChange, 0.975)
  )

################################################################################
# spider
################################################################################


# Extract posterior draws
spiderPost_draws = as.mcmc(do.call(rbind, spiderFit)) %>%
  as.data.frame()

# For each posterior sample, calculate predicted probability
spiderPred_grid_long <- pred_grid %>%
  crossing(post_draw = 1:nrow(spiderPost_draws)) %>%
  mutate(
    beta_0      = spiderPost_draws$beta_0[post_draw],
    beta_dev    = spiderPost_draws$beta_dev[post_draw],
    beta_lat    = spiderPost_draws$beta_lat[post_draw],
    beta_int    = spiderPost_draws$beta_int[post_draw],
    beta_method = spiderPost_draws$beta_method[post_draw],
    logit_p = beta_0 + beta_dev*dev_c + beta_lat*lat_c + beta_int*(dev_c*lat_c) + beta_method*method,
    p       = plogis(logit_p),
    marginal_dev = p * (1 - p) * (beta_dev + beta_int * lat_c) # dev marginal estimate at probability scale
  )

spiderDevAME =  spiderPred_grid_long %>%
  group_by(post_draw) %>%
  summarise(AME = mean(marginal_dev), .groups = "drop") %>% 
  summarise(
    mean_AME = mean(AME),
    CI_lower = quantile(AME, 0.025),
    CI_upper = quantile(AME, 0.975)
  )

spiderSlopes = spiderPost_draws %>%
  as.data.frame() %>%
  mutate(
    slope_low  = beta_dev + beta_int * -1,
    slope_mid  = beta_dev + beta_int * 0,
    slope_high = beta_dev + beta_int * 1
  ) %>%
  summarise(
    mean_low  = mean(slope_low),
    se_low    = sd(slope_low),
    ci_low_l  = quantile(slope_low, 0.025),
    ci_low_u  = quantile(slope_low, 0.975),
    
    mean_mid  = mean(slope_mid),
    se_mid    = sd(slope_mid),
    ci_mid_l  = quantile(slope_mid, 0.025),
    ci_mid_u  = quantile(slope_mid, 0.975),
    
    mean_high = mean(slope_high),
    se_high   = sd(slope_high),
    ci_high_l = quantile(slope_high, 0.025),
    ci_high_u = quantile(slope_high, 0.975),
    
    # Bayesian p-values (two-tailed)
    p_low  = 2 * min(mean(slope_low  > 0), mean(slope_low  < 0)),
    p_mid  = 2 * min(mean(slope_mid  > 0), mean(slope_mid  < 0)),
    p_high = 2 * min(mean(slope_high > 0), mean(slope_high < 0)))

spiderSlopes_long = tibble(
  Latitude = factor(c("Low", "Mid", "High"),
                    levels = c("Low", "Mid", "High")),
  Estimate = c(spiderSlopes$mean_low,
               spiderSlopes$mean_mid,
               spiderSlopes$mean_high),
  SE       = c(spiderSlopes$se_low,
               spiderSlopes$se_mid,
               spiderSlopes$se_high),
  CI_lower = c(spiderSlopes$ci_low_l,
               spiderSlopes$ci_mid_l,
               spiderSlopes$ci_high_l),
  CI_upper = c(spiderSlopes$ci_low_u,
               spiderSlopes$ci_mid_u,
               spiderSlopes$ci_high_u),
  p_value  = c(spiderSlopes$p_low,
               spiderSlopes$p_mid,
               spiderSlopes$p_high)) %>% 
  mutate('95% credible interval' = ifelse(p_value < 0.05, 'Excludes zero', 'Includes zero'))

spiderSlopes_long

spiderPred_summary = spiderPred_grid_long %>%
  group_by(dev_c, lat_c) %>%
  summarise(
    p_median = median(p, na.rm = TRUE),
    p_lower  = quantile(p, 0.025, na.rm = TRUE),
    p_upper  = quantile(p, 0.975, na.rm = TRUE),
    .groups = "drop") %>%
  mutate(
    Latitude = case_when(
      lat_c == -1 ~ "Low",
      lat_c ==  0 ~ "Mid",
      lat_c ==  1 ~ "High"),
    Latitude = factor(
      Latitude,
      levels = c("Low", "Mid", "High")),
    dev = dev_c * sd(dataset$dev) + mean(dataset$dev)) %>%
  left_join(spiderSlopes_long, by = "Latitude") %>%
  mutate(
    `95% credible interval` = factor(
      `95% credible interval`,
      levels = c("Includes zero", "Excludes zero")))


spiderPlot <- ggplot(
  spiderPred_summary,
  aes(
    x = dev,
    y = p_median,
    color = Latitude,
    group = Latitude
  )
) +
  geom_ribbon(
    aes(
      ymin = p_lower,
      ymax = p_upper,
      fill = Latitude
    ),
    alpha = 0.20,
    color = NA
  ) +
  geom_line(
    aes(linetype = `95% credible interval`),
    linewidth = 1
  ) +
  scale_color_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_fill_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_linetype_manual(
    name = "95% Credible interval",
    values = c(
      "Includes zero" = "dotdash",
      "Excludes zero" = "solid"
    ),
    drop = FALSE
  ) +
  labs(
    x = "% Urban Development",
    y = "Proportion of surveys"
  ) +
  annotation_raster(
    spiderImage,
    ymin = 0.29,
    ymax = 0.35,
    xmin = 60,
    xmax = 60 + xxmax
  ) +
  guides(
    fill = "none",
    linetype = guide_legend(
      keywidth = 2.5,
      override.aes = list(linewidth = 1.2)
    )
  ) +
  theme_minimal()

spiderPlot



spider_slope_draws = spiderPost_draws %>%
  as.data.frame() %>%
  mutate(
    Low  = beta_dev + beta_int * -1,
    Mid  = beta_dev + beta_int * 0,
    High = beta_dev + beta_int * 1
  ) %>%
  dplyr::select(Low, Mid, High) %>%
  tidyr::pivot_longer(
    cols = everything(),
    names_to = "Latitude",
    values_to = "Slope"
  ) %>%
  mutate(Latitude = factor(Latitude,
                           levels = c("Low","Mid","High")))


ggplot(spider_slope_draws,
       aes(x = Slope, y = Latitude, fill = Latitude)) +
  stat_halfeye(.width = 0.95) +
  scale_fill_viridis_d(name = "Latitude", direction = -1) +
  labs(
    x = "Urbanization effect",
    y = "",
    title = "Spiders: Posterior slopes by latitude"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_minimal()

spiderPercent_grid = dataset %>%
  dplyr::ungroup() %>%
  dplyr::select(lat_c, method) %>%
  tidyr::crossing(post_draw = 1:nrow(spiderPost_draws)) %>%
  mutate( # for each posterior draw, pull the corresponding regression coefficients
    beta_0      = spiderPost_draws$beta_0[post_draw],
    beta_dev    = spiderPost_draws$beta_dev[post_draw],
    beta_lat    = spiderPost_draws$beta_lat[post_draw],
    beta_int    = spiderPost_draws$beta_int[post_draw],
    beta_method = spiderPost_draws$beta_method[post_draw],
    
    eta_low = # log odds at low urbanization
      beta_0 +
      beta_dev * dev_low +
      beta_lat * lat_c +
      beta_int * (dev_low * lat_c) +
      beta_method * method,
    
    eta_high = # log odds at high urbanization
      beta_0 +
      beta_dev * dev_high +
      beta_lat * lat_c +
      beta_int * (dev_high * lat_c) +
      beta_method * method,
    # Convert log-odds → probabilities
    p_low  = plogis(eta_low),
    p_high = plogis(eta_high),
    
    PercentChange =
      100 * (p_high - p_low) / p_low )


spiderPercentAME =
  spiderPercent_grid %>%
  group_by(post_draw) %>%
  summarise(
    PercentChange = mean(PercentChange),
    .groups="drop") %>%
  summarise(
    Mean = mean(PercentChange),
    Lower = quantile(PercentChange,.025),
    Upper = quantile(PercentChange,.975))
################################################################################
# beetle
################################################################################


# Extract posterior draws
beetlePost_draws = as.mcmc(do.call(rbind, beetleFit)) %>%
  as.data.frame()

# For each posterior sample, calculate predicted probability
beetlePred_grid_long <- pred_grid %>%
  crossing(post_draw = 1:nrow(beetlePost_draws)) %>%
  mutate(
    beta_0      = beetlePost_draws$beta_0[post_draw],
    beta_dev    = beetlePost_draws$beta_dev[post_draw],
    beta_lat    = beetlePost_draws$beta_lat[post_draw],
    beta_int    = beetlePost_draws$beta_int[post_draw],
    beta_method = beetlePost_draws$beta_method[post_draw],
    logit_p = beta_0 + beta_dev*dev_c + beta_lat*lat_c + beta_int*(dev_c*lat_c) + beta_method*method,
    p       = plogis(logit_p),
    marginal_dev = p * (1 - p) * (beta_dev + beta_int * lat_c) # dev marginal estimate at probability scale
  )

beetleDevAME =  beetlePred_grid_long %>%
  group_by(post_draw) %>%
  summarise(AME = mean(marginal_dev), .groups = "drop") %>% 
  summarise(
    mean_AME = mean(AME),
    CI_lower = quantile(AME, 0.025),
    CI_upper = quantile(AME, 0.975)
  )



beetleSlopes = beetlePost_draws %>%
  as.data.frame() %>%
  mutate(
    slope_low  = beta_dev + beta_int * -1,
    slope_mid  = beta_dev + beta_int * 0,
    slope_high = beta_dev + beta_int * 1
  ) %>%
  summarise(
    mean_low  = mean(slope_low),
    se_low    = sd(slope_low),
    ci_low_l  = quantile(slope_low, 0.025),
    ci_low_u  = quantile(slope_low, 0.975),
    
    mean_mid  = mean(slope_mid),
    se_mid    = sd(slope_mid),
    ci_mid_l  = quantile(slope_mid, 0.025),
    ci_mid_u  = quantile(slope_mid, 0.975),
    
    mean_high = mean(slope_high),
    se_high   = sd(slope_high),
    ci_high_l = quantile(slope_high, 0.025),
    ci_high_u = quantile(slope_high, 0.975),
    
    # Bayesian p-values (two-tailed)
    p_low  = 2 * min(mean(slope_low  > 0), mean(slope_low  < 0)),
    p_mid  = 2 * min(mean(slope_mid  > 0), mean(slope_mid  < 0)),
    p_high = 2 * min(mean(slope_high > 0), mean(slope_high < 0)))

beetleSlopes_long = tibble(
  Latitude = factor(c("Low", "Mid", "High"),
                    levels = c("Low", "Mid", "High")),
  Estimate = c(beetleSlopes$mean_low,
               beetleSlopes$mean_mid,
               beetleSlopes$mean_high),
  SE       = c(beetleSlopes$se_low,
               beetleSlopes$se_mid,
               beetleSlopes$se_high),
  CI_lower = c(beetleSlopes$ci_low_l,
               beetleSlopes$ci_mid_l,
               beetleSlopes$ci_high_l),
  CI_upper = c(beetleSlopes$ci_low_u,
               beetleSlopes$ci_mid_u,
               beetleSlopes$ci_high_u),
  p_value  = c(beetleSlopes$p_low,
               beetleSlopes$p_mid,
               beetleSlopes$p_high)) %>% 
  mutate('95% credible interval' = ifelse(p_value < 0.05, 'Excludes zero', 'Includes zero'))

beetleSlopes_long

beetlePred_summary = beetlePred_grid_long %>%
  group_by(dev_c, lat_c) %>%
  summarise(
    p_median = median(p, na.rm = TRUE),
    p_lower  = quantile(p, 0.025, na.rm = TRUE),
    p_upper  = quantile(p, 0.975, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    Latitude = case_when(
      lat_c == -1 ~ "Low",
      lat_c ==  0 ~ "Mid",
      lat_c ==  1 ~ "High",
      TRUE ~ NA_character_),
    Latitude = factor(
      Latitude,
      levels = c("Low", "Mid", "High")),
    # Convert standardized development values back to raw values
    dev = dev_c * sd(dataset$dev, na.rm = TRUE) +
      mean(dataset$dev, na.rm = TRUE)) %>%
  left_join(
    beetleSlopes_long,
    by = "Latitude") %>%
  mutate(
    `95% credible interval` = factor(
      `95% credible interval`,
      levels = c("Includes zero", "Excludes zero")))


beetlePlot <- ggplot(
  beetlePred_summary,
  aes(
    x = dev,
    y = p_median,
    color = Latitude,
    group = Latitude
  )
) +
  geom_ribbon(
    aes(
      ymin = p_lower,
      ymax = p_upper,
      fill = Latitude
    ),
    alpha = 0.20,
    color = NA
  ) +
  geom_line(
    aes(linetype = `95% credible interval`),
    linewidth = 1
  ) +
  scale_color_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_fill_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_linetype_manual(
    name = "95% Credible interval",
    values = c(
      "Includes zero" = "dotdash",
      "Excludes zero" = "solid"
    ),
    drop = FALSE
  ) +
  labs(
    x = "% Urban Development",
    y = "Proportion of surveys"
  ) +
  annotation_raster(
    beetleImage,
    ymin = 0.295,
    ymax = 0.30 + yymax,
    xmin = 65,
    xmax = 60 + xxmax - 10
  ) +
  guides(
    fill = "none",
    linetype = guide_legend(
      keywidth = 2.5,
      override.aes = list(linewidth = 1.2)
    )
  ) +
  theme_minimal()

beetlePlot





beetlePost_draws %>%
  mutate(
    slope_low  = beta_dev + beta_int * -1,
    slope_mid  = beta_dev + beta_int * 0,
    slope_high = beta_dev + beta_int * 1
  ) %>%
  summarise(
    P_low  = mean(slope_low  > 0),
    P_mid  = mean(slope_mid  > 0),
    P_high = mean(slope_high > 0)
  )




beetle_slope_draws = beetlePost_draws %>%
  as.data.frame() %>%
  mutate(
    Low  = beta_dev + beta_int * -1,
    Mid  = beta_dev + beta_int * 0,
    High = beta_dev + beta_int * 1
  ) %>%
  dplyr::select(Low, Mid, High) %>%
  tidyr::pivot_longer(
    cols = everything(),
    names_to = "Latitude",
    values_to = "Slope"
  ) %>%
  mutate(Latitude = factor(Latitude,
                           levels = c("Low","Mid","High")))


ggplot(beetle_slope_draws,
       aes(x = Slope, y = Latitude, fill = Latitude)) +
  stat_halfeye(.width = 0.95) +
  scale_fill_viridis_d(name = "Latitude") +
  labs(
    x = "Urbanization effect",
    y = "",
    title = "beetles: Posterior slopes by latitude"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_minimal()


# Average marginal percentage change in predicted probability

beetlePercent_grid = dataset %>%
  dplyr::ungroup() %>%
  dplyr::select(lat_c, method) %>%
  tidyr::crossing(post_draw = 1:nrow(beetlePost_draws)) %>%
  mutate( # for each posterior draw, pull the corresponding regression coefficients
    beta_0      = beetlePost_draws$beta_0[post_draw],
    beta_dev    = beetlePost_draws$beta_dev[post_draw],
    beta_lat    = beetlePost_draws$beta_lat[post_draw],
    beta_int    = beetlePost_draws$beta_int[post_draw],
    beta_method = beetlePost_draws$beta_method[post_draw],
    
    eta_low = # log odds at low urbanization
      beta_0 +
      beta_dev * dev_low +
      beta_lat * lat_c +
      beta_int * (dev_low * lat_c) +
      beta_method * method,
    
    eta_high = # log odds at high urbanization
      beta_0 +
      beta_dev * dev_high +
      beta_lat * lat_c +
      beta_int * (dev_high * lat_c) +
      beta_method * method,
    # Convert log-odds → probabilities
    p_low  = plogis(eta_low),
    p_high = plogis(eta_high),
    
    PercentChange =
      100 * (p_high - p_low) / p_low )


beetlePercentAME =
  beetlePercent_grid %>%
  group_by(post_draw) %>%
  summarise(
    PercentChange = mean(PercentChange),
    .groups="drop") %>%
  summarise(
    Mean = mean(PercentChange),
    Lower = quantile(PercentChange,.025),
    Upper = quantile(PercentChange,.975))


################################################################################
# truebug
################################################################################


# Extract posterior draws
truebugPost_draws = as.mcmc(do.call(rbind, truebugFit)) %>%
  as.data.frame()

# For each posterior sample, calculate predicted probability
truebugPred_grid_long <- pred_grid %>%
  crossing(post_draw = 1:nrow(truebugPost_draws)) %>%
  mutate(
    beta_0      = truebugPost_draws$beta_0[post_draw],
    beta_dev    = truebugPost_draws$beta_dev[post_draw],
    beta_lat    = truebugPost_draws$beta_lat[post_draw],
    beta_int    = truebugPost_draws$beta_int[post_draw],
    beta_method = truebugPost_draws$beta_method[post_draw],
    logit_p = beta_0 + beta_dev*dev_c + beta_lat*lat_c + beta_int*(dev_c*lat_c) + beta_method*method,
    p       = plogis(logit_p),
    marginal_dev = p * (1 - p) * (beta_dev + beta_int * lat_c)  
  )

truebugDevAME =  truebugPred_grid_long %>%
  group_by(post_draw) %>%
  summarise(AME = mean(marginal_dev), .groups = "drop") %>% 
  summarise(
    mean_AME = mean(AME),
    CI_lower = quantile(AME, 0.025),
    CI_upper = quantile(AME, 0.975)
  )



truebugSlopes = truebugPost_draws %>%
  as.data.frame() %>%
  mutate(
    slope_low  = beta_dev + beta_int * -1,
    slope_mid  = beta_dev + beta_int * 0,
    slope_high = beta_dev + beta_int * 1
  ) %>%
  summarise(
    mean_low  = mean(slope_low),
    se_low    = sd(slope_low),
    ci_low_l  = quantile(slope_low, 0.025),
    ci_low_u  = quantile(slope_low, 0.975),
    
    mean_mid  = mean(slope_mid),
    se_mid    = sd(slope_mid),
    ci_mid_l  = quantile(slope_mid, 0.025),
    ci_mid_u  = quantile(slope_mid, 0.975),
    
    mean_high = mean(slope_high),
    se_high   = sd(slope_high),
    ci_high_l = quantile(slope_high, 0.025),
    ci_high_u = quantile(slope_high, 0.975),
    
    # Bayesian p-values (two-tailed)
    p_low  = 2 * min(mean(slope_low  > 0), mean(slope_low  < 0)),
    p_mid  = 2 * min(mean(slope_mid  > 0), mean(slope_mid  < 0)),
    p_high = 2 * min(mean(slope_high > 0), mean(slope_high < 0)))

truebugSlopes_long = tibble(
  Latitude = factor(c("Low", "Mid", "High"),
                    levels = c("Low", "Mid", "High")),
  Estimate = c(truebugSlopes$mean_low,
               truebugSlopes$mean_mid,
               truebugSlopes$mean_high),
  SE       = c(truebugSlopes$se_low,
               truebugSlopes$se_mid,
               truebugSlopes$se_high),
  CI_lower = c(truebugSlopes$ci_low_l,
               truebugSlopes$ci_mid_l,
               truebugSlopes$ci_high_l),
  CI_upper = c(truebugSlopes$ci_low_u,
               truebugSlopes$ci_mid_u,
               truebugSlopes$ci_high_u),
  p_value  = c(truebugSlopes$p_low,
               truebugSlopes$p_mid,
               truebugSlopes$p_high)) %>% 
  mutate('95% credible interval' = ifelse(p_value < 0.05, 'Excludes zero', 'Includes zero'))  

truebugSlopes_long



truebugPred_summary = truebugPred_grid_long %>%
  group_by(dev_c, lat_c) %>%
  summarise(
    p_median = median(p, na.rm = TRUE),
    p_lower  = quantile(p, 0.025, na.rm = TRUE),
    p_upper  = quantile(p, 0.975, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    Latitude = case_when(
      lat_c == -1 ~ "Low",
      lat_c ==  0 ~ "Mid",
      lat_c ==  1 ~ "High",
      TRUE ~ NA_character_),
    Latitude = factor(
      Latitude,
      levels = c("Low", "Mid", "High")),
    # Convert standardized development values back to raw values
    dev = dev_c * sd(dataset$dev, na.rm = TRUE) +
      mean(dataset$dev, na.rm = TRUE)) %>%
  left_join(
    truebugSlopes_long,
    by = "Latitude") %>%
  mutate(
    `95% credible interval` = factor(
      `95% credible interval`,
      levels = c("Includes zero", "Excludes zero")))


truebugPlot <- ggplot(
  truebugPred_summary,
  aes(
    x = dev,
    y = p_median,
    color = Latitude,
    group = Latitude
  )
) +
  geom_ribbon(
    aes(
      ymin = p_lower,
      ymax = p_upper,
      fill = Latitude
    ),
    alpha = 0.20,
    color = NA
  ) +
  geom_line(
    aes(linetype = `95% credible interval`),
    linewidth = 1
  ) +
  scale_color_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_fill_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_linetype_manual(
    name = "95% Credible interval",
    values = c(
      "Includes zero" = "dotdash",
      "Excludes zero" = "solid"
    ),
    drop = FALSE
  ) +
  labs(
    x = "% Urban Development",
    y = "Proportion of surveys"
  ) +
  annotation_raster(
    truebugImage,
    ymin = 0.10,
    ymax = 0.128,
    xmin = 0,
    xmax = xxmax
  ) +
  guides(
    fill = "none",
    linetype = guide_legend(
      keywidth = 2.5,
      override.aes = list(linewidth = 1.2)
    )
  ) +
  theme_minimal()

truebugPlot

truebugPlot

truebug_slope_draws = truebugPost_draws %>%
  as.data.frame() %>%
  mutate(
    Low  = beta_dev + beta_int * -1,
    Mid  = beta_dev + beta_int * 0,
    High = beta_dev + beta_int * 1
  ) %>%
  dplyr::select(Low, Mid, High) %>%
  tidyr::pivot_longer(
    cols = everything(),
    names_to = "Latitude",
    values_to = "Slope"
  ) %>%
  mutate(Latitude = factor(Latitude,
                           levels = c("Low","Mid","High")))


ggplot(truebug_slope_draws,
       aes(x = Slope, y = Latitude, fill = Latitude)) +
  stat_halfeye(.width = 0.95) +
  scale_fill_viridis_d(name = "Latitude") +
  labs(
    x = "Urbanization effect",
    y = "",
    title = "truebugs: Posterior slopes by latitude"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_minimal()

# Average marginal percentage change in predicted probability

truebugPercent_grid = dataset %>%
  dplyr::ungroup() %>%
  dplyr::select(lat_c, method) %>%
  tidyr::crossing(post_draw = 1:nrow(truebugPost_draws)) %>%
  mutate( # for each posterior draw, pull the corresponding regression coefficients
    beta_0      = truebugPost_draws$beta_0[post_draw],
    beta_dev    = truebugPost_draws$beta_dev[post_draw],
    beta_lat    = truebugPost_draws$beta_lat[post_draw],
    beta_int    = truebugPost_draws$beta_int[post_draw],
    beta_method = truebugPost_draws$beta_method[post_draw],
    
    eta_low = # log odds at low urbanization
      beta_0 +
      beta_dev * dev_low +
      beta_lat * lat_c +
      beta_int * (dev_low * lat_c) +
      beta_method * method,
    
    eta_high = # log odds at high urbanization
      beta_0 +
      beta_dev * dev_high +
      beta_lat * lat_c +
      beta_int * (dev_high * lat_c) +
      beta_method * method,
    # Convert log-odds → probabilities
    p_low  = plogis(eta_low),
    p_high = plogis(eta_high),
    
    PercentChange =
      100 * (p_high - p_low) / p_low )


truebugPercentAME =
  truebugPercent_grid %>%
  group_by(post_draw) %>%
  summarise(
    PercentChange = mean(PercentChange),
    .groups="drop") %>%
  summarise(
    Mean = mean(PercentChange),
    Lower = quantile(PercentChange,.025),
    Upper = quantile(PercentChange,.975))


################################################################################
# hopper
################################################################################

# Extract posterior draws
hopperPost_draws = as.mcmc(do.call(rbind, hopperFit)) %>%
  as.data.frame()

# For each posterior sample, calculate predicted probability
hopperPred_grid_long <- pred_grid %>%
  crossing(post_draw = 1:nrow(hopperPost_draws)) %>%
  mutate(
    beta_0      = hopperPost_draws$beta_0[post_draw],
    beta_dev    = hopperPost_draws$beta_dev[post_draw],
    beta_lat    = hopperPost_draws$beta_lat[post_draw],
    beta_int    = hopperPost_draws$beta_int[post_draw],
    beta_method = hopperPost_draws$beta_method[post_draw],
    logit_p = beta_0 + beta_dev*dev_c + beta_lat*lat_c + beta_int*(dev_c*lat_c) + beta_method*method,
    p       = plogis(logit_p),
    marginal_dev = p * (1 - p) * (beta_dev + beta_int * lat_c)  
  )

hopperDevAME =  hopperPred_grid_long %>%
  group_by(post_draw) %>%
  summarise(AME = mean(marginal_dev), .groups = "drop") %>% 
  summarise(
    mean_AME = mean(AME),
    CI_lower = quantile(AME, 0.025),
    CI_upper = quantile(AME, 0.975)
  )



hopperSlopes = hopperPost_draws %>%
  as.data.frame() %>%
  mutate(
    slope_low  = beta_dev + beta_int * -1,
    slope_mid  = beta_dev + beta_int * 0,
    slope_high = beta_dev + beta_int * 1
  ) %>%
  summarise(
    mean_low  = mean(slope_low),
    se_low    = sd(slope_low),
    ci_low_l  = quantile(slope_low, 0.025),
    ci_low_u  = quantile(slope_low, 0.975),
    
    mean_mid  = mean(slope_mid),
    se_mid    = sd(slope_mid),
    ci_mid_l  = quantile(slope_mid, 0.025),
    ci_mid_u  = quantile(slope_mid, 0.975),
    
    mean_high = mean(slope_high),
    se_high   = sd(slope_high),
    ci_high_l = quantile(slope_high, 0.025),
    ci_high_u = quantile(slope_high, 0.975),
    
    # Bayesian p-values (two-tailed)
    p_low  = 2 * min(mean(slope_low  > 0), mean(slope_low  < 0)),
    p_mid  = 2 * min(mean(slope_mid  > 0), mean(slope_mid  < 0)),
    p_high = 2 * min(mean(slope_high > 0), mean(slope_high < 0)))

hopperSlopes_long = tibble(
  Latitude = factor(c("Low", "Mid", "High"),
                    levels = c("Low", "Mid", "High")),
  Estimate = c(hopperSlopes$mean_low,
               hopperSlopes$mean_mid,
               hopperSlopes$mean_high),
  SE       = c(hopperSlopes$se_low,
               hopperSlopes$se_mid,
               hopperSlopes$se_high),
  CI_lower = c(hopperSlopes$ci_low_l,
               hopperSlopes$ci_mid_l,
               hopperSlopes$ci_high_l),
  CI_upper = c(hopperSlopes$ci_low_u,
               hopperSlopes$ci_mid_u,
               hopperSlopes$ci_high_u),
  p_value  = c(hopperSlopes$p_low,
               hopperSlopes$p_mid,
               hopperSlopes$p_high)) %>% 
  mutate('95% credible interval' = ifelse(p_value < 0.05, 'Excludes zero', 'Includes zero')) 

hopperSlopes_long


hopperPred_summary = hopperPred_grid_long %>%
  group_by(dev_c, lat_c) %>%
  summarise(
    p_median = median(p, na.rm = TRUE),
    p_lower  = quantile(p, 0.025, na.rm = TRUE),
    p_upper  = quantile(p, 0.975, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    Latitude = case_when(
      lat_c == -1 ~ "Low",
      lat_c ==  0 ~ "Mid",
      lat_c ==  1 ~ "High",
      TRUE ~ NA_character_
    ),
    Latitude = factor(
      Latitude,
      levels = c("Low", "Mid", "High")),
    # Convert standardized development values back to raw values
    dev = dev_c * sd(dataset$dev, na.rm = TRUE) +
      mean(dataset$dev, na.rm = TRUE)) %>%
  left_join(
    hopperSlopes_long,
    by = "Latitude") %>%
  mutate(
    `95% credible interval` = factor(
      `95% credible interval`,
      levels = c("Includes zero", "Excludes zero")))


hopperPlot <- ggplot(
  hopperPred_summary,
  aes(
    x = dev,
    y = p_median,
    color = Latitude,
    group = Latitude
  )
) +
  geom_ribbon(
    aes(
      ymin = p_lower,
      ymax = p_upper,
      fill = Latitude
    ),
    alpha = 0.20,
    color = NA
  ) +
  geom_line(
    aes(linetype = `95% credible interval`),
    linewidth = 1
  ) +
  scale_color_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_fill_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_linetype_manual(
    name = "95% Credible interval",
    values = c(
      "Includes zero" = "dotdash",
      "Excludes zero" = "solid"
    ),
    drop = FALSE
  ) +
  labs(
    x = "% Urban Development",
    y = "Proportion of surveys"
  ) +
  annotation_raster(
    hopperImage,
    ymin = 0.07,
    ymax = 0.10,
    xmin = 60,
    xmax = 60 + xxmax
  ) +
  guides(
    fill = "none",
    linetype = guide_legend(
      keywidth = 2.5,
      override.aes = list(linewidth = 1.2)
    )
  ) +
  theme_minimal()

hopperPlot

hopperPlot

hopper_slope_draws = hopperPost_draws %>%
  as.data.frame() %>%
  mutate(
    Low  = beta_dev + beta_int * -1,
    Mid  = beta_dev + beta_int * 0,
    High = beta_dev + beta_int * 1
  ) %>%
  dplyr::select(Low, Mid, High) %>%
  tidyr::pivot_longer(
    cols = everything(),
    names_to = "Latitude",
    values_to = "Slope"
  ) %>%
  mutate(Latitude = factor(Latitude,
                           levels = c("Low","Mid","High")))


ggplot(hopper_slope_draws,
       aes(x = Slope, y = Latitude, fill = Latitude)) +
  stat_halfeye(.width = 0.95) +
  scale_fill_viridis_d(name = "Latitude") +
  labs(
    x = "Urbanization effect",
    y = "",
    title = "hoppers: Posterior slopes by latitude"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_minimal()

# Average marginal percentage change in predicted probability

hopperPercent_grid = dataset %>%
  dplyr::ungroup() %>%
  dplyr::select(lat_c, method) %>%
  tidyr::crossing(post_draw = 1:nrow(hopperPost_draws)) %>%
  mutate( # for each posterior draw, pull the corresponding regression coefficients
    beta_0      = hopperPost_draws$beta_0[post_draw],
    beta_dev    = hopperPost_draws$beta_dev[post_draw],
    beta_lat    = hopperPost_draws$beta_lat[post_draw],
    beta_int    = hopperPost_draws$beta_int[post_draw],
    beta_method = hopperPost_draws$beta_method[post_draw],
    
    eta_low = # log odds at low urbanization
      beta_0 +
      beta_dev * dev_low +
      beta_lat * lat_c +
      beta_int * (dev_low * lat_c) +
      beta_method * method,
    
    eta_high = # log odds at high urbanization
      beta_0 +
      beta_dev * dev_high +
      beta_lat * lat_c +
      beta_int * (dev_high * lat_c) +
      beta_method * method,
    # Convert log-odds → probabilities
    p_low  = plogis(eta_low),
    p_high = plogis(eta_high),
    
    PercentChange =
      100 * (p_high - p_low) / p_low )


hopperPercentAME =
  hopperPercent_grid %>%
  group_by(post_draw) %>%
  summarise(
    PercentChange = mean(PercentChange),
    .groups="drop") %>%
  summarise(
    Mean = mean(PercentChange),
    Lower = quantile(PercentChange,.025),
    Upper = quantile(PercentChange,.975))


################################################################################
# ant
################################################################################


# Extract posterior draws
antPost_draws = as.mcmc(do.call(rbind, antFit)) %>%
  as.data.frame()

# For each posterior sample, calculate predicted probability
antPred_grid_long <- pred_grid %>%
  crossing(post_draw = 1:nrow(antPost_draws)) %>%
  mutate(
    beta_0      = antPost_draws$beta_0[post_draw],
    beta_dev    = antPost_draws$beta_dev[post_draw],
    beta_lat    = antPost_draws$beta_lat[post_draw],
    beta_int    = antPost_draws$beta_int[post_draw],
    beta_method = antPost_draws$beta_method[post_draw],
    logit_p = beta_0 + beta_dev*dev_c + beta_lat*lat_c + beta_int*(dev_c*lat_c) + beta_method*method,
    p       = plogis(logit_p),
    marginal_dev = p * (1 - p) * (beta_dev + beta_int * lat_c)  
  )

antDevAME =  antPred_grid_long %>%
  group_by(post_draw) %>%
  summarise(AME = mean(marginal_dev), .groups = "drop") %>% 
  summarise(
    mean_AME = mean(AME),
    CI_lower = quantile(AME, 0.025),
    CI_upper = quantile(AME, 0.975)
  )


antSlopes = antPost_draws %>%
  as.data.frame() %>%
  mutate(
    slope_low  = beta_dev + beta_int * -1,
    slope_mid  = beta_dev + beta_int * 0,
    slope_high = beta_dev + beta_int * 1
  ) %>%
  summarise(
    mean_low  = mean(slope_low),
    se_low    = sd(slope_low),
    ci_low_l  = quantile(slope_low, 0.025),
    ci_low_u  = quantile(slope_low, 0.975),
    
    mean_mid  = mean(slope_mid),
    se_mid    = sd(slope_mid),
    ci_mid_l  = quantile(slope_mid, 0.025),
    ci_mid_u  = quantile(slope_mid, 0.975),
    
    mean_high = mean(slope_high),
    se_high   = sd(slope_high),
    ci_high_l = quantile(slope_high, 0.025),
    ci_high_u = quantile(slope_high, 0.975),
    
    # Bayesian p-values (two-tailed)
    p_low  = 2 * min(mean(slope_low  > 0), mean(slope_low  < 0)),
    p_mid  = 2 * min(mean(slope_mid  > 0), mean(slope_mid  < 0)),
    p_high = 2 * min(mean(slope_high > 0), mean(slope_high < 0)))

antSlopes_long = tibble(
  Latitude = factor(c("Low", "Mid", "High"),
                    levels = c("Low", "Mid", "High")),
  Estimate = c(antSlopes$mean_low,
               antSlopes$mean_mid,
               antSlopes$mean_high),
  SE       = c(antSlopes$se_low,
               antSlopes$se_mid,
               antSlopes$se_high),
  CI_lower = c(antSlopes$ci_low_l,
               antSlopes$ci_mid_l,
               antSlopes$ci_high_l),
  CI_upper = c(antSlopes$ci_low_u,
               antSlopes$ci_mid_u,
               antSlopes$ci_high_u),
  p_value  = c(antSlopes$p_low,
               antSlopes$p_mid,
               antSlopes$p_high)) %>% 
  mutate( '95% credible interval' = ifelse(p_value < 0.05, "Excludes zero", "Includes zero"))
# this p<0.05 just an easy way to the answer; may not be robust in other case but will let it fly here.
antSlopes_long

antPred_summary = antPred_grid_long %>%
  group_by(dev_c, lat_c) %>%
  summarise(
    p_median = median(p),
    p_lower  = quantile(p, 0.025),
    p_upper  = quantile(p, 0.975),
    .groups = "drop"
  ) %>% 
  mutate(Latitude = case_when(
    lat_c == -1 ~ "Low",
    lat_c == 0  ~ "Mid",
    lat_c == 1  ~ "High"
  )) %>%
  mutate(Latitude = factor(Latitude, levels = c("Low", "Mid", "High"))) %>% 
  mutate(dev = dev_c * sd(dataset$dev) + mean(dataset$dev)) %>% 
  left_join(antSlopes_long, by = "Latitude") %>% 
  mutate( '95% credible interval' = ifelse(p_value < 0.05, "Excludes zero", "Includes zero"))  %>%
  mutate(
    `95% credible interval` = factor(
      `95% credible interval`, levels = c("Includes zero", "Excludes zero")))

antPlot <- ggplot(
  antPred_summary,
  aes(
    x = dev,
    y = p_median,
    color = Latitude,
    group = Latitude
  )
) +
  geom_ribbon(
    aes(
      ymin = p_lower,
      ymax = p_upper,
      fill = Latitude
    ),
    alpha = 0.20,
    color = NA
  ) +
  geom_line(
    aes(linetype = `95% credible interval`),
    linewidth = 1
  ) +
  scale_color_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_fill_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_linetype_manual(
    name = "95% Credible interval",
    values = c(
      "Includes zero" = "dotdash",
      "Excludes zero" = "solid"
    ),
    drop = FALSE
  ) +
  labs(
    x = "% Urban Development",
    y = "Proportion of surveys"
  ) +
  annotation_raster(
    antImage,
    ymin = 0.16,
    ymax = 0.142,
    xmin = 59,
    xmax = 59 + xxmax
  ) +
  guides(
    fill = "none",
    linetype = guide_legend(
      keywidth = 2.5,
      override.aes = list(linewidth = 1.2)
    )
  ) +
  theme_minimal()

antPlot




ant_slope_draws = antPost_draws %>%
  as.data.frame() %>%
  mutate(
    Low  = beta_dev + beta_int * -1,
    Mid  = beta_dev + beta_int * 0,
    High = beta_dev + beta_int * 1
  ) %>%
  dplyr::select(Low, Mid, High) %>%
  tidyr::pivot_longer(
    cols = everything(),
    names_to = "Latitude",
    values_to = "Slope"
  ) %>%
  mutate(Latitude = factor(Latitude,
                           levels = c("Low","Mid","High")))


ggplot(ant_slope_draws,
       aes(x = Slope, y = Latitude, fill = Latitude)) +
  stat_halfeye(.width = 0.95) +
  scale_fill_viridis_d(name = "Latitude") +
  labs(
    x = "Urbanization effect",
    y = "",
    title = "ants: Posterior slopes by latitude"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_minimal()


# Average marginal percentage change in predicted probability

antPercent_grid = dataset %>%
  dplyr::ungroup() %>%
  dplyr::select(lat_c, method) %>%
  tidyr::crossing(post_draw = 1:nrow(antPost_draws)) %>%
  mutate( # for each posterior draw, pull the corresponding regression coefficients
    beta_0      = antPost_draws$beta_0[post_draw],
    beta_dev    = antPost_draws$beta_dev[post_draw],
    beta_lat    = antPost_draws$beta_lat[post_draw],
    beta_int    = antPost_draws$beta_int[post_draw],
    beta_method = antPost_draws$beta_method[post_draw],
    
    eta_low = # log odds at low urbanization
      beta_0 +
      beta_dev * dev_low +
      beta_lat * lat_c +
      beta_int * (dev_low * lat_c) +
      beta_method * method,
    
    eta_high = # log odds at high urbanization
      beta_0 +
      beta_dev * dev_high +
      beta_lat * lat_c +
      beta_int * (dev_high * lat_c) +
      beta_method * method,
    # Convert log-odds → probabilities
    p_low  = plogis(eta_low),
    p_high = plogis(eta_high),
    
    PercentChange =
      100 * (p_high - p_low) / p_low )


antPercentAME =
  antPercent_grid %>%
  group_by(post_draw) %>%
  summarise(
    PercentChange = mean(PercentChange),
    .groups="drop") %>%
  summarise(
    Mean = mean(PercentChange),
    Lower = quantile(PercentChange,.025),
    Upper = quantile(PercentChange,.975))


################################################################################
# grasshopper
################################################################################


# Extract posterior draws
grasshopperPost_draws = as.mcmc(do.call(rbind, grasshopperFit)) %>%
  as.data.frame()

# For each posterior sample, calculate predicted probability
grasshopperPred_grid_long <- pred_grid %>%
  crossing(post_draw = 1:nrow(grasshopperPost_draws)) %>%
  mutate(
    beta_0      = grasshopperPost_draws$beta_0[post_draw],
    beta_dev    = grasshopperPost_draws$beta_dev[post_draw],
    beta_lat    = grasshopperPost_draws$beta_lat[post_draw],
    beta_int    = grasshopperPost_draws$beta_int[post_draw],
    beta_method = grasshopperPost_draws$beta_method[post_draw],
    logit_p = beta_0 + beta_dev*dev_c + beta_lat*lat_c + beta_int*(dev_c*lat_c) + beta_method*method,
    p       = plogis(logit_p),
    marginal_dev = p * (1 - p) * (beta_dev + beta_int * lat_c)  
  )

grasshopperDevAME =  grasshopperPred_grid_long %>%
  group_by(post_draw) %>%
  summarise(AME = mean(marginal_dev), .groups = "drop") %>% 
  summarise(
    mean_AME = mean(AME),
    CI_lower = quantile(AME, 0.025),
    CI_upper = quantile(AME, 0.975)
  )


grasshopperSlopes = grasshopperPost_draws %>%
  as.data.frame() %>%
  mutate(
    slope_low  = beta_dev + beta_int * -1,
    slope_mid  = beta_dev + beta_int * 0,
    slope_high = beta_dev + beta_int * 1
  ) %>%
  summarise(
    mean_low  = mean(slope_low),
    se_low    = sd(slope_low),
    ci_low_l  = quantile(slope_low, 0.025),
    ci_low_u  = quantile(slope_low, 0.975),
    
    mean_mid  = mean(slope_mid),
    se_mid    = sd(slope_mid),
    ci_mid_l  = quantile(slope_mid, 0.025),
    ci_mid_u  = quantile(slope_mid, 0.975),
    
    mean_high = mean(slope_high),
    se_high   = sd(slope_high),
    ci_high_l = quantile(slope_high, 0.025),
    ci_high_u = quantile(slope_high, 0.975),
    
    # Bayesian p-values (two-tailed)
    p_low  = 2 * min(mean(slope_low  > 0), mean(slope_low  < 0)),
    p_mid  = 2 * min(mean(slope_mid  > 0), mean(slope_mid  < 0)),
    p_high = 2 * min(mean(slope_high > 0), mean(slope_high < 0)))

grasshopperSlopes_long = tibble(
  Latitude = factor(c("Low", "Mid", "High"),
                    levels = c("Low", "Mid", "High")),
  Estimate = c(grasshopperSlopes$mean_low,
               grasshopperSlopes$mean_mid,
               grasshopperSlopes$mean_high),
  SE       = c(grasshopperSlopes$se_low,
               grasshopperSlopes$se_mid,
               grasshopperSlopes$se_high),
  CI_lower = c(grasshopperSlopes$ci_low_l,
               grasshopperSlopes$ci_mid_l,
               grasshopperSlopes$ci_high_l),
  CI_upper = c(grasshopperSlopes$ci_low_u,
               grasshopperSlopes$ci_mid_u,
               grasshopperSlopes$ci_high_u),
  p_value  = c(grasshopperSlopes$p_low,
               grasshopperSlopes$p_mid,
               grasshopperSlopes$p_high)) %>% 
  mutate('95% credible interval' = ifelse(p_value < 0.05, 'Excludes zero', 'Includes zero'))

grasshopperSlopes_long


grasshopperPred_summary = grasshopperPred_grid_long %>%
  group_by(dev_c, lat_c) %>%
  summarise(
    p_median = median(p, na.rm = TRUE),
    p_lower  = quantile(p, 0.025, na.rm = TRUE),
    p_upper  = quantile(p, 0.975, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    Latitude = case_when(
      lat_c == -1 ~ "Low",
      lat_c ==  0 ~ "Mid",
      lat_c ==  1 ~ "High",
      TRUE ~ NA_character_),
    Latitude = factor(
      Latitude,
      levels = c("Low", "Mid", "High")),
    # Convert standardized development values back to raw values
    dev = dev_c * sd(dataset$dev, na.rm = TRUE) +
      mean(dataset$dev, na.rm = TRUE)) %>%
  left_join(
    grasshopperSlopes_long,
    by = "Latitude") %>%
  mutate(
    `95% credible interval` = factor(
      `95% credible interval`,
      levels = c("Includes zero", "Excludes zero")))


grasshopperPlot <- ggplot(
  grasshopperPred_summary,
  aes(
    x = dev,
    y = p_median,
    color = Latitude,
    group = Latitude
  )
) +
  geom_ribbon(
    aes(
      ymin = p_lower,
      ymax = p_upper,
      fill = Latitude
    ),
    alpha = 0.20,
    color = NA
  ) +
  geom_line(
    aes(linetype = `95% credible interval`),
    linewidth = 1
  ) +
  scale_color_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_fill_manual(
    name = "Latitude",
    values = latitude_colors
  ) +
  scale_linetype_manual(
    name = "95% Credible interval",
    values = c(
      "Includes zero" = "dotdash",
      "Excludes zero" = "solid"
    ),
    drop = FALSE
  ) +
  labs(
    x = "% Urban Development",
    y = "Proportion of surveys"
  ) +
  annotation_raster(
    grasshopperImage,
    ymin = 0.125,
    ymax = 0.175,
    xmin = 5,
    xmax = xxmax - 10
  ) +
  guides(
    fill = "none",
    linetype = guide_legend(
      keywidth = 2.5,
      override.aes = list(linewidth = 1.2)
    )
  ) +
  theme_minimal()

grasshopperPlot
grasshopperPlot

#xxmax 


grasshopper_slope_draws = grasshopperPost_draws %>%
  as.data.frame() %>%
  mutate(
    Low  = beta_dev + beta_int * -1,
    Mid  = beta_dev + beta_int * 0,
    High = beta_dev + beta_int * 1
  ) %>%
  dplyr::select(Low, Mid, High) %>%
  tidyr::pivot_longer(
    cols = everything(),
    names_to = "Latitude",
    values_to = "Slope"
  ) %>%
  mutate(Latitude = factor(Latitude,
                           levels = c("Low","Mid","High")))


ggplot(grasshopper_slope_draws,
       aes(x = Slope, y = Latitude, fill = Latitude)) +
  stat_halfeye(.width = 0.95) +
  scale_fill_viridis_d(name = "Latitude") +
  labs(
    x = "Urbanization effect",
    y = "",
    title = "grasshoppers: Posterior slopes by latitude"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_minimal()

# Average marginal percentage change in predicted probability

grasshopperPercent_grid = dataset %>%
  dplyr::ungroup() %>%
  dplyr::select(lat_c, method) %>%
  tidyr::crossing(post_draw = 1:nrow(grasshopperPost_draws)) %>%
  mutate( # for each posterior draw, pull the corresponding regression coefficients
    beta_0      = grasshopperPost_draws$beta_0[post_draw],
    beta_dev    = grasshopperPost_draws$beta_dev[post_draw],
    beta_lat    = grasshopperPost_draws$beta_lat[post_draw],
    beta_int    = grasshopperPost_draws$beta_int[post_draw],
    beta_method = grasshopperPost_draws$beta_method[post_draw],
    
    eta_low = # log odds at low urbanization
      beta_0 +
      beta_dev * dev_low +
      beta_lat * lat_c +
      beta_int * (dev_low * lat_c) +
      beta_method * method,
    
    eta_high = # log odds at high urbanization
      beta_0 +
      beta_dev * dev_high +
      beta_lat * lat_c +
      beta_int * (dev_high * lat_c) +
      beta_method * method,
    # Convert log-odds → probabilities
    p_low  = plogis(eta_low),
    p_high = plogis(eta_high),
    
    PercentChange =
      100 * (p_high - p_low) / p_low )


grasshopperPercentAME =
  grasshopperPercent_grid %>%
  group_by(post_draw) %>%
  summarise(
    PercentChange = mean(PercentChange),
    .groups="drop") %>%
  summarise(
    Mean = mean(PercentChange),
    Lower = quantile(PercentChange,.025),
    Upper = quantile(PercentChange,.975))


antlegend = get_legend(antPlot + theme(legend.position = "right")) # choose ant because it has sig and n.s

CaterpillarPlot  = CaterpillarPlot  + theme(legend.position = "none") +
  scale_y_continuous(
    labels = scales::label_number(accuracy = 0.01)
  )
spiderPlot       = spiderPlot       + theme(legend.position = "none")+
  scale_y_continuous(
    labels = scales::label_number(accuracy = 0.01)
  )
beetlePlot       = beetlePlot       + theme(legend.position = "none")+
  scale_y_continuous(
    labels = scales::label_number(accuracy = 0.01)
  )
truebugPlot      = truebugPlot      + theme(legend.position = "none")+
  scale_y_continuous(
    labels = scales::label_number(accuracy = 0.01)
  )
hopperPlot       = hopperPlot       + theme(legend.position = "none")+
  scale_y_continuous(
    labels = scales::label_number(accuracy = 0.01)
  )
antPlot          = antPlot          + theme(legend.position = "none")+
  scale_y_continuous(
    labels = scales::label_number(accuracy = 0.01)
  )
grasshopperPlot  = grasshopperPlot  + theme(legend.position = "none")+
  scale_y_continuous(
    labels = scales::label_number(accuracy = 0.01)
  )



uhiPlots = ggarrange(CaterpillarPlot + # negative
                       annotate("text", x = I(0.05), y = I(0.95), label = "a", size = 8,
                                fontface = "bold"), 
                     
                     grasshopperPlot +
                       annotate("text", x = I(0.05), y = I(0.95), label = "d", size = 8,
                                fontface = "bold"), 
                     
                     spiderPlot +  # negative
                       annotate("text", x = I(0.05), y = I(0.95), label = "b", size = 8,
                                fontface = "bold"), 
                     antPlot +
                       annotate("text", x = I(0.05), y = I(0.95), label = "e", size = 8,
                                fontface = "bold"), 
                     
                     beetlePlot +  # negative
                       annotate("text", x = I(0.05), y = I(0.95), label = "c", size = 8,
                                fontface = "bold"), 
                     
                     hopperPlot +
                       annotate("text", x = I(0.05), y = I(0.93), label = "f", size = 8,
                                fontface = "bold"),
                     antlegend,# this is for the legend
                     truebugPlot +
                       annotate("text", x = I(0.05), y = I(0.95), label = "g", size = 8,
                                fontface = "bold"), 
                     ncol= 2, nrow= 4)

uhiPlots

ggsave(
  here("results", "figures", "uhiPlots.jpeg"),
  plot = uhiPlots,  width = 6,
  height = 10,  units = "in", dpi = 600)

posteriorSlopes = bind_rows(
  caterpillar = caterpillarSlopes_long,
  beetle      = beetleSlopes_long,
  spider      = spiderSlopes_long,
  trueBug     = truebugSlopes_long,
  hopper      = hopperSlopes_long,
  ant         = antSlopes_long,
  orthopterans = grasshopperSlopes_long,
  .id = "Arthropod"
)

posteriorSlopes %>% 
  dplyr::select(-p_value) %>% 
  rename(
    "2.5% CI" =  "CI_lower",
    "97.5% CI" =  "CI_upper",
  ) %>% 
  gt() %>% 
  # tab_header(
  #   title = "Table 1. Effect of urbanization on arthropod occurence at low, mid, and high latitudes"
  # ) %>% 
  fmt_number(
    columns = where(is.numeric),
    decimals = 3
  ) %>% 
  gtsave(here("images", "table S3.png"))


ftS3 = posteriorSlopes %>% 
  dplyr::select(-p_value) %>% 
  rename(
    `2.5% CI` = CI_lower,
    `97.5% CI` = CI_upper
  ) %>% 
  mutate(
    across(
      where(is.numeric),
      ~ round(.x, 3)
    )
  ) %>% 
  flextable() %>% 
  merge_v(j = "Arthropod") %>% 
  valign(j = "Arthropod", valign = "center") %>% 
  autofit()

doc_tableS3 = read_docx() %>%
  body_add_par(
    "Table S3. Effects of urbanization on arthropod occurrence at low, mid, and high latitudes",
    style = "heading 1"
  ) %>%
  body_add_flextable(ftS3)

print(doc_tableS3, target = here("images", "Table_S3.docx"))

posteriorSlopes %>% 
  ggplot( aes(Estimate, Arthropod, color = Latitude)) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(xmin = CI_lower, xmax = CI_upper),
                position = position_dodge(width = 0.5)) +
  scale_color_viridis_d(name = "Latitude") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Estimates") +
  theme_minimal()



diagnostics_table %>% 
  rename("Arthropod" = "model",
         "2.5% CI" =  "CI_lower",
         "97.5% CI" =  "CI_upper",
  ) %>% 
  gt() %>% 
  # tab_header(
  #   title = "Table 2. Model summaries"
  # ) %>% 
  fmt_number(
    columns = where(is.numeric),
    decimals = 3
  ) %>% 
  gtsave(here("images", "table S2.png"))


tabS2 = diagnostics_table %>% 
  rename(
    Arthropod = model,
    `2.5% CI` = CI_lower,
    `97.5% CI` = CI_upper
  ) %>% 
  mutate(
    Parameter = recode(
      Parameter,
      beta_0 = "Intercept",
      beta_dev = "Urbanization",
      beta_lat = "Latitude",
      beta_int = "Urbanization × Latitude",
      beta_method = "Survey method"
    )
  ) %>% 
  gt() %>% 
  fmt_number(
    columns = where(is.numeric),
    decimals = 3
  ) %>% 
  gtsave(here("images", "table S2.png"))




ftS2 = diagnostics_table %>% 
  rename(
    Arthropod = model,
    `2.5% CI` = CI_lower,
    `97.5% CI` = CI_upper
  ) %>% 
  mutate(
    Parameter = recode(
      Parameter,
      beta_0 = "Intercept",
      beta_dev = "Urbanization",
      beta_lat = "Latitude",
      beta_int = "Urbanization × Latitude",
      beta_method = "Survey method"
    )
  ) %>% 
  mutate(
    across(
      c(Mean, SE, `2.5% CI`, `97.5% CI`, Rhat, ESS),
      ~ round(.x, 3)
    )
  ) %>% 
  flextable() %>% 
  merge_v(j = "Arthropod") %>% 
  valign(j = "Arthropod", valign = "center") %>% 
  autofit()

doc_tableS2 = read_docx() %>%
  body_add_par(
    "Table S2. Posterior summaries and convergence diagnostics",
    style = "heading 1"
  ) %>%
  body_add_flextable(ftS2)

print(doc_tableS2, target = here("images", "Table_S2.docx"))





# Calculate posterior probability that beta_int > 0
interaction_probabilities <- purrr::imap_dfr(
  all_fits_500m,
  function(fit, group) {
    
    draws <- as.matrix(fit)
    
    tibble(
      Group = group,
      Posterior_prob_positive = mean(draws[, "beta_int"] > 0),
      Posterior_prob_negative = mean(draws[, "beta_int"] < 0)
    )
  }
)

interaction_probabilities


# Average marginal effects


AME = bind_rows(
  caterpillars = caterpillarDevAME,
  beetles      = beetleDevAME,
  spiders      = spiderDevAME,
  `true bugs`  = truebugDevAME,
  hoppers      = hopperDevAME,
  ants         = antDevAME,
  orthopterans = grasshopperDevAME,
  .id = "Arthropod"
)

AME %>% 
  ggplot(aes(x = mean_AME, y = reorder(Arthropod, mean_AME))) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(
    x = "Average Marginal Effect of Urbanization",
    y = "Arthropod Group"
  ) +
  theme_minimal(base_size = 14)

AME %>% 
  rename("2.5% CI" =  "CI_lower",
         "97.5% CI" =  "CI_upper",
         "Mean" = "mean_AME"
  ) %>% 
  gt() %>% 
  # tab_header(
  #   title = "Table S3: Average marginal effects of urban development (%)"
  # ) %>% 
  fmt_number(
    columns = where(is.numeric),
    decimals = 3
  ) %>% 
  gtsave(here("images", "table S1.png"))


interaction_probabilities <- purrr::imap_dfr(
  all_fits_500m,
  function(fit, group) {
    
    draws <- as.matrix(fit)
    
    tibble(
      Arthropod = recode(
        group,
        caterpillar = "caterpillars",
        beetle = "beetles",
        spider = "spiders",
        truebug = "true bugs",
        hopper = "hoppers",
        ant = "ants",
        grasshopper = "orthopterans"
      ),
      Posterior_prob_positive = mean(draws[, "beta_int"] > 0),
    )
  }
)

combined_results <- AME %>%
  left_join(
    interaction_probabilities,
    by = "Arthropod"
  )%>%
  rename(
    `AME (Mean)` = mean_AME,
    `2.5% CI` = CI_lower,
    `97.5% CI` = CI_upper,
    `P(Interaction > 0)` = Posterior_prob_positive,
  ) %>%
  mutate(
    across(
      where(is.numeric),
      ~ round(.x, 3)
    )
  )



ftS1 <- combined_results %>%
  flextable() %>%
  merge_v(j = "Arthropod") %>%
  valign(j = "Arthropod", valign = "center") %>%
  autofit()

doc_tableS1 <- read_docx() %>%
  body_add_par(
    "Table S3. Average marginal effects of urban development and posterior probabilities of positive and negative urbanization × latitude interactions.",
    style = "heading 1"
  ) %>%
  body_add_flextable(ftS1)

print(
  doc_tableS1,
  target = here("images", "Table_S1.docx")
)









##################################################################################



AME_plot = AME %>%
  mutate(
    image = case_when(
      Arthropod == "caterpillars"   ~ here("images", "caterpillar.png"),
      Arthropod == "beetles"        ~ here("images", "beetle.png"),
      Arthropod == "spiders"        ~ here("images", "spider.png"),
      Arthropod == "true bugs"       ~ here("images", "truebugs.png"),
      Arthropod == "hoppers"        ~ here("images", "leafhopper.png"),
      Arthropod == "ants"           ~ here("images", "ant.png"),
      Arthropod == "orthopterans"   ~ here("images", "grasshopper.png")
    ),
    Arthropod = case_when(
      Arthropod == "caterpillars"   ~ "caterpillars",
      Arthropod == "beetles"        ~ "beetles",
      Arthropod == "spiders"        ~ "spiders",
      Arthropod == "true bugs"       ~ "true bugs",
      Arthropod == "hoppers"        ~ "hoppers",
      Arthropod == "ants"           ~ "ants",
      Arthropod == "orthopterans"   ~ "orthopterans"
    )
  )




AMEplot = AME_plot %>%
  ggplot(aes(x = mean_AME,
             y = reorder(Arthropod, mean_AME))) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), color = "grey20",  width = 0.2) +
  geom_point(size = 3, color = "grey20") +
  geom_image(
    aes(image = image),
    size = 0.06,
    asp = 1.5, # aspect ratio
    position = position_nudge(y = 0.35)
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(
    x = "Average Marginal Effect of Urbanization",
    y = ""
  ) +
  theme_minimal(base_size = 20)

ggsave(
  here("results", "figures", "AME_500m.png"),
  plot = AMEplot,  width = 7.5,
  height = 6.2,  units = "in", dpi = 600)






percentAME = bind_rows(
  caterpillars = caterpillarPercentAME,
  beetles      = beetlePercentAME,
  spiders      = spiderPercentAME,
  `true bugs`     = truebugPercentAME,
  hoppers      = hopperPercentAME,
  ants         = antPercentAME,
  orthopterans = grasshopperPercentAME,
  .id = "Arthropod"
)




percentAME_plot_data = percentAME %>%
  mutate(
    image = case_when(
      Arthropod == "caterpillars"   ~ here("images", "caterpillar.png"),
      Arthropod == "beetles"        ~ here("images", "beetle.png"),
      Arthropod == "spiders"        ~ here("images", "spider.png"),
      Arthropod == "true bugs"       ~ here("images", "truebugs.png"),
      Arthropod == "hoppers"        ~ here("images", "leafhopper.png"),
      Arthropod == "ants"           ~ here("images", "ant.png"),
      Arthropod == "orthopterans"   ~ here("images", "grasshopper.png")
    ),
    Arthropod = case_when(
      Arthropod == "caterpillars"   ~ "caterpillars",
      Arthropod == "beetles"        ~ "beetles",
      Arthropod == "spiders"        ~ "spiders",
      Arthropod == "true bugs"       ~ "true bugs",
      Arthropod == "hoppers"        ~ "hoppers",
      Arthropod == "ants"           ~ "ants",
      Arthropod == "orthopterans"   ~ "orthopterans"
    )
  )






percentAME_plot = percentAME_plot_data %>%
  ggplot(aes(x = Mean,
             y = reorder(Arthropod, Mean))) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), color = "grey20",  width = 0.2) +
  geom_point(size = 3, color = "grey20") +
  geom_image(
    aes(image = image),
    size = 0.08,
    asp = 1.5, # aspect ratio
    position = position_nudge(y = 0.37)
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_x_continuous(limits = c(-50, NA)) +
  labs(
    x = "Average marginal change in occurrence (%)",
    y = ""
  ) +
  theme_minimal(base_size = 21)

ggsave(
  here("results", "figures", "percentAME_plot.png"),
  plot = percentAME_plot,  width = 7.2,
  height = 7,  units = "in", dpi = 600)



percentAME_plot_data_rakedByUpperTherm = percentAME_plot_data %>%
  mutate(
    number = case_when(
      Arthropod == "caterpillars" ~ 5, # ranking based on expected upper thermal limits
      Arthropod == "beetles" ~ 4,
      Arthropod == "spiders" ~ 3,
      Arthropod == "ants" ~ 6,
      Arthropod == "hoppers" ~ 1,
      Arthropod == "true bugs" ~ 2,
      Arthropod == "orthopterans" ~ 7
    )
  ) %>% 
  ggplot(aes(x = Mean,
             y = reorder(Arthropod, number))) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), color = "grey20",  width = 0.2) +
  geom_point(size = 3, color = "grey20") +
  geom_image(
    aes(image = image),
    size = 0.06,
    asp = 1.5, # aspect ratio
    position = position_nudge(y = 0.37)
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_x_continuous(limits = c(-52, NA)) +
  labs(
    x = "Average marginal change in occurence (%)",
    y = ""
  ) +
  theme_minimal(base_size = 22)

ggsave(
  here("results", "figures", "percentAME_rankedByUpperThermal.png"),
  plot = percentAME_plot_data_rakedByUpperTherm,  width = 7.8,
  height = 7.5,  units = "in", dpi = 600)




rank = percentAME_plot_data %>%
  mutate(
    number = case_when(
      Arthropod == "caterpillars" ~ 5, # ranking based on expected upper thermal limits
      Arthropod == "beetles" ~ 4,
      Arthropod == "spiders" ~ 3,
      Arthropod == "ants" ~ 6,
      Arthropod == "hoppers" ~ 1,
      Arthropod == "true bugs" ~ 2,
      Arthropod == "orthopterans" ~ 7
    )
  ) |> 
  dplyr::select(-c(Lower, Upper, image))



cor.test(
  x = rank$Mean,
  y = rank$number,
  method = "spearman")


# Making comparison to 1000m urban resolution.


# Load 1000-m resolution model fits ----

caterpillarFit1000 <- readRDS(here("results", "models", "1km", "caterpillarFit_1km.rds"))
spiderFit1000      <- readRDS(here("results", "models", "1km", "spiderFit_1km.rds"))
beetleFit1000      <- readRDS(here("results", "models", "1km", "beetleFit_1km.rds"))
truebugFit1000     <- readRDS(here("results", "models", "1km", "truebugFit_1km.rds"))
hopperFit1000      <- readRDS(here("results", "models", "1km", "hopperFit_1km.rds"))
antFit1000         <- readRDS(here("results", "models", "1km", "antFit_1km.rds"))
grasshopperFit1000 <- readRDS(here("results", "models", "1km", "grasshopperFit_1km.rds"))



get_mcmc_diagnostics1000 = function(fit, model_name) {
  
  rhat <- gelman.diag(fit, autoburnin = FALSE)$psrf[,1]
  
  ess <- effectiveSize(fit)
  
  
  
  summary_stats <- summary(fit)$statistics
  quantiles <- summary(fit)$quantiles
  
  tibble(
    model = model_name,
    Parameter = names(rhat),
    Mean = summary_stats[, "Mean"],
    SE = summary_stats[, "SD"],      # posterior SD
    CI_lower = quantiles[, "2.5%"],
    CI_upper = quantiles[, "97.5%"],
    Rhat = as.numeric(rhat),
    ESS = as.numeric(ess)
  )
}

fits1000 = list(
  Caterpillar = caterpillarFit1000,
  Spider = spiderFit1000,
  Beetle = beetleFit1000,
  TrueBug = truebugFit1000,
  Hopper = hopperFit1000,
  Ant = antFit1000,
  Grasshopper = grasshopperFit1000)

diagnostics_table1000 = bind_rows(
  lapply(names(fits1000), function(name) {
    get_mcmc_diagnostics1000(fits1000[[name]], name)
  })
) %>% as.data.frame() |> 
  mutate(model =   case_when(
    model == "Caterpillar"   ~ "caterpillars",
    model == "Beetle"        ~ "beetles",
    model == "Spider"        ~ "spiders",
    model == "TrueBug"       ~ "true bugs",
    model == "Hopper"        ~ "hoppers",
    model == "Ant"           ~ "ants",
    model == "Grasshopper"   ~ "orthopterans"
  ))

diagnostics_table1000 |> as.data.frame()

diagnostics_table |> 
  as.data.frame() |> 
  dplyr::select(-Rhat, -ESS)



# Combine the two model tables  
compare500m_to_1000m_data <- bind_rows(
  diagnostics_table |>
    mutate(Model = "500m"),
  
  diagnostics_table1000 |>
    mutate(Model = "1000m")
) |>
  mutate(
    Arthropod = factor(
      model,
      levels = c(
        "caterpillars", "spiders", "beetles",
        "true bugs", "hoppers", "ants", "orthopterans"
      )
    ),
    Parameter = factor(
      Parameter,
      levels = c(
        "beta_0", "beta_dev", "beta_int",
        "beta_lat", "beta_method"
      ),
      labels = c(
        "Intercept", "Urbanization",
        "Urbanization × latitude",
        "Latitude", "Survey method"
      )
    ),
    Model = factor(Model, levels = c("500m", "1000m"))
  )

# Plot
compare500m_to_1000m = ggplot(
  compare500m_to_1000m_data,
  aes(x = Mean, y = Parameter, colour = Model, shape = Model)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey60"
  ) +
  geom_errorbar(
    aes(xmin = CI_lower, xmax = CI_upper),
    orientation = "y",
    width = 0.2,
    position = position_dodge(width = 0.5)
  ) +
  geom_point(
    position = position_dodge(width = 0.5),
    size = 2.5
  ) +
  facet_wrap(~ Arthropod, scales = "free_x", ncol = 2) +
  scale_colour_manual(
    values = c("500m" = "#0072B2", "1000m" = "#D55E00")
  ) +
  labs(
    x = "Posterior mean (95% credible interval)",
    y = NULL,
    colour = "Urban scale",
    shape = "Urban scale",
    title = ""
  )+
  theme_bw(base_size = 16) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95"),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 9)
  )

print(compare500m_to_1000m)

ggsave(
  here("results", "figures", "resolution_comparison.png"),
  plot = compare500m_to_1000m,  width = 6,
  height = 10.5,  units = "in", dpi = 600)



###############################################################

# NATIVE VS ALIEN PLANT EFFECTS/ASOCIATIONS

# Requires objects created earlier in this script (fullDataset, julianWindow, minSurveys).


# Read in plant files (up-to-date versions in caterpillars-count-data repo)
# Data is caterpillars count data subset from Whitener & Hurlbert (2026)
# https://esajournals.onlinelibrary.wiley.com/doi/pdf/10.1002/ecs2.70615


officialPlantList = read.csv(here("data", "officialPlantList2024-10-04.csv"))
inferredPlantNames = read.csv(here("data", "inferredPlantNames_2024-08-20.csv"))
plantOrigin = read.csv(here("data", "plant_origin_status.csv")) %>%
  dplyr::select(scientificName, nativeStatus, plantOrigin)


ccPlants = fullDataset %>%
  left_join(inferredPlantNames[, c('PlantFK', 'InferredSciName', 'NameConfidence')], by = 'PlantFK') %>%
  left_join(plantOrigin, by = c('sciName' = 'scientificName'))

table(ccPlants$plantOrigin)
sum(is.na(ccPlants$plantOrigin)) 

# Plants with unknown status and the number of sites they appear
ccPlants %>% 
  filter(is.na(plantOrigin)) %>%
  dplyr::select(Name, PlantSpecies) %>% 
  group_by(PlantSpecies) %>% 
  summarise(nSite = n_distinct(Name)) %>% 
  data.frame()


ccplants_dev = ccPlants %>% 
  left_join(sites, by = c("Latitude", "Name"))%>%
  filter(julianday %in% julianWindow,
         Longitude > -100,
         WetLeaves == 0) 


good_ccplants  = ccplants_dev %>%
  filter(julianday %in% julianWindow,
         Longitude > -100,
         WetLeaves == 0) %>%
  group_by(Latitude, Longitude, ObservationMethod) %>%
  summarize(nSurvs = n_distinct(ID)) %>%
  filter(nSurvs >= minSurveys) 


ccplantDataset = ccplants_dev %>% 
  inner_join(good_ccplants, 
             by = c("Latitude", "Longitude", "ObservationMethod"))

ccdata = ccplantDataset %>%
  filter(
    !Name %in% c('Coweeta - BS', 'Coweeta - BB', 'Coweeta - RK')) %>%
  group_by(Name, Latitude, Longitude, dev, nSurvs, ID, plantOrigin, ObservationMethod) %>%
  summarize(caterpillar = ifelse(sum(Group == 'caterpillar', na.rm = TRUE) > 0, 1, 0),
            spider = ifelse(sum(Group == 'spider', na.rm = TRUE) > 0, 1, 0),
            beetle = ifelse(sum(Group == 'beetle', na.rm = TRUE) > 0, 1, 0),
            truebug = ifelse(sum(Group == 'truebugs', na.rm = TRUE) > 0, 1, 0),
            hopper = ifelse(sum(Group == 'leafhopper', na.rm = TRUE) > 0, 1, 0),
            ant = ifelse(sum(Group == 'ant', na.rm = TRUE) > 0, 1, 0),
            grasshopper = ifelse(sum(Group == "grasshopper", na.rm = TRUE) > 0, 1, 0),
            fly = ifelse(sum(Group == "fly", na.rm = TRUE) > 0, 1, 0),
            daddylonglegs = ifelse(sum(Group == "daddylonglegs", na.rm = TRUE) > 0, 1, 0)) %>% 
  filter(!is.na(dev),
         !is.na(Latitude))






plotData <- ccdata %>% 
  group_by(Latitude, dev) %>% 
  summarise(
    nSurvs = mean(nSurvs),
    alienProportion = sum(plantOrigin == "alien", na.rm = TRUE) /
      sum(plantOrigin %in% c("alien", "native"), na.rm = TRUE),
    .groups = "drop"
  )

# Fit overall linear regression
model <- lm(alienProportion ~ dev, data = plotData)

# Extract statistics
r2 <- summary(model)$r.squared
slope <- coef(model)[["dev"]]
p <- summary(model)$coefficients["dev", "Pr(>|t|)"]

# Create annotation
statsLabel <- sprintf(
  "Slope = %.4f\nR² = %.3f\np = %.3g",
  slope, r2, p
)

alienProp =  ggplot(plotData, aes(x = dev, y = alienProportion, colour = Latitude)) +
  scale_color_gradientn(
    colours = c("#F2B134", "#56B4E9", "#1D4E89"),
    name = "Latitude (°)"
  ) +
  geom_jitter(
    aes(size = nSurvs),
    width = 0.5,
    height = 0.005,
    alpha = 0.8
  ) +
  geom_smooth(
    aes(group = 1),
    method = "lm",
    se = TRUE,
    colour = "black"
  ) +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = statsLabel,
    hjust = 1.1, vjust = 1.2,
    colour = "black",
    size = 5
  ) +
  guides(size = "none") +
  labs(
    x = "% Urban Development",
    y = "Proportion of Alien Plants",
    subtitle = ""
  ) +
  theme_bw(base_size = 20)

ggsave(
  here("results", "figures", "alienProp.png"),
  plot = alienProp,  width = 6.5,
  height = 5.2,  units = "in", dpi = 600)



statusPersite =   ccdata %>% 
  group_by(Latitude, dev) %>% 
  summarise(nSurvs = mean(nSurvs),
            alienRatio = sum(plantOrigin == "alien", na.rm = TRUE) /
              sum(plantOrigin == "native", na.rm = TRUE),
            alienProp = sum(plantOrigin == "alien", na.rm = TRUE)/ nSurvs,
            nativeProp =  sum(plantOrigin == "native", na.rm = TRUE)/ nSurvs) %>% 
  as.data.frame()


alien.dev.lat = glm(alienProp  ~ dev + Latitude, 
                    data = statusPersite, weights = nSurvs,  family = "binomial")

summary(alien.dev.lat)
