
# -----------------------------
#  LOAD PACKAGES
# -----------------------------

rm(list = ls())
set.seed(999)
library(tidyverse)
library(terra)
library(here)


# -----------------------------
#  LOAD CATERPILLARS COUNT! DATA
# -----------------------------

fullDataset <- read.csv(
  here("data", "fullDataset.csv")
)


# -----------------------------
#  FILTER DATA
# -----------------------------

# Minimum number of branch surveys per site and observation method
minSurveys <- 50

# June-July sampling window
julianWindow <- 152:213

# Identify qualifying sites
goodSites <- fullDataset %>%
  filter(
    julianday %in% julianWindow,
    Longitude > -100,
    WetLeaves == 0
  ) %>%
  group_by(Name, ObservationMethod) %>%
  summarize(
    nSurvs = n_distinct(ID),
    .groups = "drop"
  ) %>%
  filter(nSurvs >= minSurveys)


# -----------------------------
#  PREPARE ARTHROPOD OCCURRENCE DATA
# -----------------------------

goodData <- goodSites %>%
  left_join(
    fullDataset %>%
      filter(
        julianday %in% julianWindow,
        WetLeaves == 0,
        Longitude > -100,
        !Name %in% c(
          "Coweeta - BS",
          "Coweeta - BB",
          "Coweeta - RK"
        )
      ) %>%
      group_by(Name, ID, ObservationMethod) %>%
      summarize(
        caterpillar = as.integer(any(Group == "caterpillar", na.rm = TRUE)),
        spider = as.integer(any(Group == "spider", na.rm = TRUE)),
        beetle = as.integer(any(Group == "beetle", na.rm = TRUE)),
        truebug = as.integer(any(Group == "truebugs", na.rm = TRUE)),
        hopper = as.integer(any(Group == "leafhopper", na.rm = TRUE)),
        ant = as.integer(any(Group == "ant", na.rm = TRUE)),
        grasshopper = as.integer(any(Group == "grasshopper", na.rm = TRUE)),
        .groups = "drop"
      ),
    by = c("Name", "ObservationMethod")
  )



# -----------------------------
#  CREATE FINAL ANALYSIS DATASET
# -----------------------------

# Join developed cover to survey-level occurrence data.
# This is deliberately done AFTER raster extraction.


sites = read.csv(here("data", "urbanization_USA_Canada_500m.csv")) %>%
  rename(dev = urban_percent) %>%
  dplyr::select(-any_of(c("ID", "X", "Longitude")))


dataset <- goodData %>%
  left_join(
    sites %>%
      select(Name, dev),
    by = "Name"
  )


# Check final dataset

cat("\nFinal analysis dataset:\n")
cat("Number of observations:", nrow(dataset), "\n")
cat("Number of sites:", n_distinct(dataset$Name), "\n")
cat("Missing developed-cover values:",
    sum(is.na(dataset$dev)), "\n")

print(summary(dataset$dev))




# -----------------------------
#  SAVE PREPARED DATA
# -----------------------------


# Save survey-level occurrence data

write.csv(
  goodData,
  file = here("data", "goodData.csv"),
  row.names = FALSE
)

# Save final analysis-ready dataset for Script 02



cat("\nData preparation completed successfully.\n")
