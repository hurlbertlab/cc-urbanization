
# -----------------------------
#  LOAD PACKAGES AND DATA
# -----------------------------

# Packages ----
rm(list = ls())
set.seed(999)
library(tidyverse)
library(rjags)
library(coda)
library(here)

dir.create(here("results", "models", "500m"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("results", "diagnostics", "500m"), recursive = TRUE, showWarnings = FALSE)

fullDataset <- read.csv(here("data", "fullDataset.csv"))
goodData    <- read.csv(here("data", "goodData.csv"))

# -----------------------------
#  PREPARE 500-m URBANIZATION DATA
# -----------------------------

urban500m <- read.csv(here("data", "urbanization_USA_Canada_500m.csv")) %>%
  rename(dev = urban_percent) %>%
  dplyr::select(-any_of(c("ID", "X", "Longitude")))


# Match 500-m urbanization values to site locations
sites_500m <- distinct(
  fullDataset,
  Name, Region, Longitude, Latitude) %>%
  inner_join(
    urban500m |>  dplyr::select(-"Region"),
    by = c("Name", "Latitude"))


# Keep only site identifiers and 500-m developed-cover values
site_development_500m <- sites_500m %>%
  dplyr::select(Name, Region, Latitude, dev) %>%
  distinct()



# Join 500-m urbanization values to the arthropod observations
dataset_500m <- goodData %>%
  filter(!Name %in% c(
    "Coweeta - BB",
    "Coweeta - BS",
    "Coweeta - RK"
  )) %>%
  inner_join(
    site_development_500m,
    by = c("Name")
  ) %>%
  tidyr::drop_na()

# -----------------------------
#  PREPARE MODEL VARIABLES
# -----------------------------

dataset_500m$dev_c <- as.numeric(scale(dataset_500m$dev))

dataset_500m$lat_c <- as.numeric(scale(dataset_500m$Latitude))

dataset_500m$dev_lat <- dataset_500m$dev_c * dataset_500m$lat_c


dataset_500m$method <- as.numeric(
  dataset_500m$ObservationMethod == "Visual")


# Arthropod response variables
response_variables <- c(
  "caterpillar",
  "spider",
  "beetle",
  "truebug",
  "hopper",
  "ant",
  "grasshopper"
)


# Check for missing values in model variables
model_variables <- c(
  response_variables,
  "dev_c",
  "lat_c",
  "dev_lat",
  "method")



# -----------------------------
#  WRITE JAGS MODEL
# -----------------------------

cat("
model {

  # --------------------
  # Likelihood
  # --------------------

  for (i in 1:n) {

    y[i] ~ dbern(p[i])

    logit(p[i]) <-
      beta_0 +
      beta_dev * dev[i] +
      beta_lat * lat[i] +
      beta_int * dev_lat[i] +
      beta_method * method[i]
  }


  # --------------------
  # Priors
  # --------------------

  beta_0      ~ dnorm(0.0, 0.01)
  beta_dev    ~ dnorm(0.0, 0.01)
  beta_lat    ~ dnorm(0.0, 0.01)
  beta_int    ~ dnorm(0.0, 0.01)
  beta_method ~ dnorm(0.0, 0.01)

}
", file = here("results", "models", "500m", "urbanDevLat_500m.jags"))


# -----------------------------
#  FIT ARTHROPOD MODELS
# -----------------------------

fit_arthropod_model_500m <- function(response_var) {
  
  dataset_500m$y <- as.numeric(dataset_500m[[response_var]])
  
  jags_data <- list(
    y       = dataset_500m$y,
    dev     = dataset_500m$dev_c,
    lat     = dataset_500m$lat_c,
    dev_lat = dataset_500m$dev_lat,
    method  = dataset_500m$method,
    n       = nrow(dataset_500m)
  )
  
  model <- jags.model(
    file = here("results", "models", "500m", "urbanDevLat_500m.jags"),
    data = jags_data,
    n.chains = 3
  )
  
  update(model, 1000)  # Burn-in
  
  fit <- coda.samples(
    model,
    variable.names = c(
      "beta_0",
      "beta_dev",
      "beta_lat",
      "beta_int",
      "beta_method"
    ),
    n.iter = 2000
  )
  
  return(fit)
}


# Fit seven arthropod models
caterpillarFit500 <- fit_arthropod_model_500m("caterpillar")
spiderFit500      <- fit_arthropod_model_500m("spider")
beetleFit500      <- fit_arthropod_model_500m("beetle")
truebugFit500     <- fit_arthropod_model_500m("truebug")
hopperFit500      <- fit_arthropod_model_500m("hopper")
antFit500         <- fit_arthropod_model_500m("ant")
grasshopperFit500 <- fit_arthropod_model_500m("grasshopper")


# -----------------------------
#  COLLECT AND SAVE MODEL FITS
# -----------------------------

all_fits_500m <- list(
  caterpillar = caterpillarFit500,
  spider = spiderFit500,
  beetle = beetleFit500,
  truebug = truebugFit500,
  hopper = hopperFit500,
  ant = antFit500,
  grasshopper = grasshopperFit500)


# Save combined model fits
saveRDS(
  all_fits_500m,
  here("results", "models", "500m", "arthropod_all_fits_500m.rds"))


# Save individual model fits
saveRDS(caterpillarFit500, here("results", "models", "500m", "caterpillarFit500.rds"))
saveRDS(spiderFit500,      here("results", "models", "500m", "spiderFit500.rds"))
saveRDS(beetleFit500,      here("results", "models", "500m", "beetleFit500.rds"))
saveRDS(truebugFit500,     here("results", "models", "500m", "truebugFit500.rds"))
saveRDS(hopperFit500,      here("results", "models", "500m", "hopperFit500.rds"))
saveRDS(antFit500,         here("results", "models", "500m", "antFit500.rds"))
saveRDS(grasshopperFit500, here("results", "models", "500m", "grasshopperFit500.rds"))


# -----------------------------
#  MODEL DIAGNOSTICS
# -----------------------------

convergence_500m <- lapply(
  all_fits_500m,
  function(x) gelman.diag(x, autoburnin = FALSE))

effective_sample_sizes_500m <- lapply(
  all_fits_500m,
  effectiveSize)


# Save diagnostics
saveRDS(
  convergence_500m,
  here("results", "diagnostics", "500m", "convergence_500m.rds"))

saveRDS(
  effective_sample_sizes_500m,
  here("results", "diagnostics", "500m", "effective_sample_sizes_500m.rds"))


# -----------------------------
#  TRACEPLOTS
# -----------------------------

pdf(
  here("results", "diagnostics", "500m", "all_fits_500m_traceplots.pdf"),
  width = 10,
  height = 8)

for (name in names(all_fits_500m)) {
  
  traceplot(
    all_fits_500m[[name]],
    main = paste("500-m resolution:", name)
  )
}

dev.off()
