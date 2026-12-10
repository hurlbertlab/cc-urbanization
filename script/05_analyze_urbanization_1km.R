

# -----------------------------
#  LOAD PACKAGES
# -----------------------------

# Packages ----
rm(list = ls())
set.seed(999)
library(tidyverse)
library(rjags)
library(coda)
library(here)

# Create output directories if they do not exist ----
dir.create(here("results", "models", "1km"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("results", "diagnostics", "1km"), recursive = TRUE, showWarnings = FALSE)

# Load data prepared by 01_prepare_data.R ----
goodData <- read.csv(here("data", "goodData.csv"))

sites = read.csv("data", "urbanization_USA_Canada_1km.csv")%>%
  rename(dev = urban_percent) %>%
  dplyr::select(-any_of(c("ID", "X", "Longitude")))
# -----------------------------
#  ANALYSIS DATASET
# -----------------------------

dataset <- goodData %>%
  left_join(sites, by = "Name") %>%
  tidyr::drop_na()
  

head(dataset)


# Bayesian analysis----

dataset$dev_c = as.numeric(scale(dataset$dev))
dataset$lat_c  = as.numeric(scale(dataset$Latitude))
dataset$dev_lat = dataset$dev_c * dataset$lat_c
dataset$method = as.numeric(dataset$ObservationMethod == "Visual")




cat("
model {

  # --------------------
  # Likelihood
  # --------------------
 for (i in 1:n) {
  y[i] ~ dbern(p[i])
  logit(p[i]) <- 
    beta_0 +                # global intercept
    beta_dev * dev[i] +     # urban development slope
    beta_lat * lat[i] +     # Latitide slope
    beta_int * dev_lat[i] + # Interaction effect of dev and latitude
    beta_method * method[i] # Observation method ( visual or beeting sheet; visual is the reference)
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
", file = here("results", "models", "1km", "urbanDevLat_1km.jags"))


# this function takes each arthropod group as reponse_var and ensures that it is a numeric 
# variable. The JAGs data list is created and we use a specified burn in.
fit_arthropod_model <- function(response_var) {
  
  dataset$y <- as.numeric(dataset[[response_var]])
  
  jags_data <- list(
    y       = dataset$y,
    dev     = as.numeric(dataset$dev_c),
    lat     = as.numeric(dataset$lat_c),
    dev_lat = as.numeric(dataset$dev_lat),
    method  = as.numeric(dataset$method),
    n       = nrow(dataset)
  )
  
  model <- jags.model(
    file = here("results", "models", "1km", "urbanDevLat_1km.jags"),
    data = jags_data,
    n.chains = 4
  )
  
  update(model, 2000) # I think this burn-in takes to much computation time
  
  fit <- coda.samples(
    model,
    variable.names = c("beta_0","beta_dev",
                       "beta_lat","beta_int",
                       "beta_method"),
    n.iter = 5000
  )
  
  return(fit)
}

# -----------------------------
# FIT ARTHROPOD MODELS
# -----------------------------

caterpillarFit <- fit_arthropod_model("caterpillar")
spiderFit <- fit_arthropod_model("spider")
beetleFit <- fit_arthropod_model("beetle")
truebugFit <- fit_arthropod_model("truebug")
hopperFit <- fit_arthropod_model("hopper")
antFit <- fit_arthropod_model("ant")
grasshopperFit <- fit_arthropod_model("grasshopper")

all_fits <- list(
  caterpillar = caterpillarFit,
  spider = spiderFit,
  beetle = beetleFit,
  truebug = truebugFit,
  hopper = hopperFit,
  ant = antFit,
  grasshopper = grasshopperFit
)
# -----------------------------
# SAVE MODEL OUTPUTS
# -----------------------------

# (output directories were created at the top of this script)

# Save all models together
saveRDS(
  all_fits,
  here("results", "models", "1km", "arthropod_fits_all_1km.rds"))

# Save individual models
for (name in names(all_fits)) {
  saveRDS(
    all_fits[[name]],
    file = here("results", "models", "1km", paste0(name, "Fit_1km.rds"))
  )
}


# -----------------------------
# MODEL DIAGNOSTICS
# -----------------------------

# Convergence diagnostics
convergence <- lapply(all_fits, gelman.diag)

effective_samples <- lapply(all_fits, effectiveSize)

# Save traceplots
pdf(
  here("results", "diagnostics", "1km", "all_traceplots_1km.pdf"),
  width = 10,
  height = 8
)

for (name in names(all_fits)) {
  traceplot(
    all_fits[[name]],
    main = paste("Traceplot:", name, "(1 km)")
  )
}

dev.off()

# Save diagnostics for later inspection
saveRDS(
  convergence,
  here("results", "diagnostics", "1km", "convergence_1km.rds")
)

saveRDS(
  effective_samples,
  here("results", "diagnostics", "1km", "effective_sample_sizes_1km.rds")
)
