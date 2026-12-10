
# Urbanization and Arthropod Occurrence

This repository contains R scripts for preparing arthropod survey data, examining relationships between survey-level arthropod occurrence, urban development, and latitude, fitting Bayesian logistic-regression models at two urbanization-data resolutions, and producing figures, tables, diagnostics, and maps.

The primary analysis fits separate Bayesian models for seven arthropod groups:

1. Caterpillars
2. Spiders
3. Beetles
4. True bugs
5. Hoppers (leafhoppers)
6. Ants
7. Grasshoppers (reported as orthopterans in some figures and tables)

The repository also includes supplementary analyses comparing 500 m and 1 km urbanization data and exploring the relationship between arthropod occurrence and native versus alien plant status.

A thermal-performance-curve plotting snippet was also supplied but is not included among the numbered R scripts described below.

> **Important:** The data files and figure-image assets required to run the analyses are not included in the supplied scripts. These files must be provided in the expected locations, or the corresponding file paths must be updated.

---

## Table of Contents

- [Repository Structure](#repository-structure)
- [Analysis Overview](#analysis-overview)
- [Requirements](#requirements)
- [Input Data](#input-data)
- [Running the Analyses](#running-the-analyses)
- [Scripts and Outputs](#scripts-and-outputs)
- [Model Specification](#model-specification)
- [Reproducibility and Interpretation Notes](#reproducibility-and-interpretation-notes)
- [Known Issues to Resolve](#known-issues-to-resolve)
- [Data Provenance and Citation](#data-provenance-and-citation)
- [License](#license)

---

## Repository Structure

The scripts use paths relative to the project root, with most paths constructed using the R package [`here`](https://here.r-lib.org/).

The intended repository structure is:

```text
.
├── README.md
├── data/
│   ├── fullDataset.csv
│   ├── urbanization_USA_Canada_500m.csv
│   ├── urbanization_USA_Canada_1km.csv
│   ├── officialPlantList2024-10-04.csv
│   ├── inferredPlantNames_2024-08-20.csv
│   └── plant_origin_status.csv
├── images/
│   ├── caterpillar.png
│   ├── ant.png
│   ├── beetle.png
│   ├── spider.png
│   ├── leafhopper.png
│   ├── truebugs.png
│   └── grasshopper.png
├── results/
│   ├── diagnostics/
│   ├── figures/
│   └── models/
├── 02_analyze_urbanization_500m.R
├── 03_prepare_data.R
├── 04_extract_urbanization_plot_500m.R
├── 05_analyze_urbanization_1km.R
└── 06_visualize_results_and_tables.R
```

The analysis scripts create some subdirectories within `results/` when they run. However, they do not generate or supply the original input CSV files or arthropod image assets.

The three plant-related CSV files are required only for the supplementary plant-origin analysis.

---

## Analysis Overview

### 1. Data Preparation

**Script:** `03_prepare_data.R`

This script reads the original survey-level dataset, applies the sampling and location filters, identifies qualifying site and observation-method combinations, and constructs presence/absence indicators for the seven arthropod groups.

The following screening criteria are applied:

- **Sampling period:** Julian day (`julianday`) between 152 and 213, inclusive.
- **Geographic extent:** Longitude greater than -100.
- **Leaf condition:** `WetLeaves == 0`.
- **Minimum sampling effort:** At least 50 distinct survey IDs for each site and observation-method combination.

Arthropod occurrence indicators are calculated at the `Name`, `ID`, and `ObservationMethod` level. An arthropod group is classified as present if at least one matching observation occurs within that survey grouping.

Three Coweeta sites are excluded during occurrence-data construction:

- Coweeta - BS
- Coweeta - BB
- Coweeta - RK

**Main outputs:**

- `data/goodData.csv`
- `data/dataset_1km.rds`

> **Note:** Despite its filename, `dataset_1km.rds` is constructed using the 500 m urbanization data. The 1 km model script does not use this RDS file; instead, it constructs its own analysis dataset from `goodData.csv` and the 1 km urbanization CSV.

### 2. Bayesian Arthropod Occurrence Models

**Scripts:**

- `02_analyze_urbanization_500m.R`
- `05_analyze_urbanization_1km.R`

These scripts fit separate Bayesian logistic-regression models for each of the seven arthropod groups.

The models examine associations between survey-level arthropod occurrence and:

- Urban development.
- Latitude.
- The interaction between urban development and latitude.
- Observation method.

The analyses are conducted independently using two urbanization-data resolutions:

- **500 m urbanization data**
- **1 km urbanization data**

Model fitting is performed using JAGS through the R package `rjags`. The scripts also calculate MCMC diagnostics and save model outputs.

### 3. Visualization and Tables

**Script:** `06_visualize_results_and_tables.R`

This script reads the fitted model objects and survey data to summarize posterior estimates, calculate marginal effects, and generate visualizations and supplementary tables.

The outputs include:

- Model summaries.
- Arthropod occurrence-probability plots.
- Marginal-effect plots.
- Posterior estimates and associated summaries.
- Supplementary tables.
- Comparisons between the 500 m and 1 km urbanization analyses.
- Supplementary analyses of native and alien plant status.

### 4. Urbanization Map

**Script:** `04_extract_urbanization_plot_500m.R`

This script reads the prepared 500 m site-level urbanization CSV and produces a map of study sites across the cropped North American study area.

Despite the word "extract" in its filename, the script does not extract urbanization values from a raster. Instead, it maps the `urban_percent` values already present in the CSV file.

**Main output:**

- `images/mapUrban.jpeg`

---

## Requirements

### R and JAGS

Install R and the standalone [JAGS](https://mcmc-jags.sourceforge.io/) software before fitting the Bayesian models.

The R package `rjags` provides the connection between R and JAGS. Installing `rjags` alone does not necessarily install the standalone JAGS program.

### R Packages

The scripts use the following R packages across the workflow:

```r
install.packages(c(
  "tidyverse",
  "rjags",
  "coda",
  "here",
  "terra",
  "rnaturalearth",
  "sf",
  "viridis",
  "tidybayes",
  "ggpubr",
  "ggdist",
  "ggimage",
  "png",
  "gt",
  "flextable",
  "officer",
  "magick"
))
```

Not every script requires every package. Some packages are used specifically for spatial analysis, visualization, table formatting, and image processing.

Exporting tables or spatial figures may also require additional system libraries or rendering support, depending on the operating system.

> **Reproducibility note:** The supplied scripts do not include an R version specification or package lockfile. Recording the R version and package dependencies (for example, using `renv`) would improve reproducibility.

---

## Input Data

### Required for the Main 500 m Analysis

| File | Used by | Description |
|---|---|---|
| `data/fullDataset.csv` | `03_prepare_data.R`, `02_analyze_urbanization_500m.R`, `06_visualize_results_and_tables.R` | Original survey-level arthropod and plant observations. Includes variables such as `Name`, `ID`, `ObservationMethod`, `julianday`, `Longitude`, `Latitude`, `WetLeaves`, and `Group`. |
| `data/urbanization_USA_Canada_500m.csv` | `03_prepare_data.R`, `02_analyze_urbanization_500m.R`, `04_extract_urbanization_plot_500m.R`, `06_visualize_results_and_tables.R` | Site-level 500 m urbanization estimates. Includes variables such as `Name`, `Latitude`, `Longitude`, and `urban_percent`; some operations also use `Region` and `ID`. |
| `data/goodData.csv` | `02_analyze_urbanization_500m.R`, `05_analyze_urbanization_1km.R`, `06_visualize_results_and_tables.R` | Generated by `03_prepare_data.R`. Contains survey-level occurrence indicators for the seven arthropod groups. |

### Required for the 1 km Analysis and Resolution Comparison

| File | Used by | Description |
|---|---|---|
| `data/urbanization_USA_Canada_1km.csv` | `05_analyze_urbanization_1km.R` | Site-level 1 km urbanization estimates. Contains `Name` and `urban_percent`, with compatible site latitude information supplied through the data join. |
| `results/models/1km/*Fit_1km.rds` | `06_visualize_results_and_tables.R` | Model objects generated by running `05_analyze_urbanization_1km.R`. |

> **Important:** The 1 km urbanization CSV is not generated by the supplied data-preparation script. It must be available before running the 1 km analysis.

### Required for Figures

The script `06_visualize_results_and_tables.R` reads the following image assets from the `images/` directory:

- `caterpillar.png`
- `ant.png`
- `beetle.png`
- `spider.png`
- `leafhopper.png`
- `truebugs.png`
- `grasshopper.png`

These images are used as plot annotations or icons. The scripts do not download or generate them.

### Required Only for the Supplementary Plant-Origin Analysis

The final section of `06_visualize_results_and_tables.R` requires the following additional CSV files:

- `data/officialPlantList2024-10-04.csv`
- `data/inferredPlantNames_2024-08-20.csv`
- `data/plant_origin_status.csv`

This supplementary analysis also requires `fullDataset.csv` and the 500 m urbanization data.

> **Note:** This section currently contains a machine-specific absolute file path. See [Known Issues to Resolve](#known-issues-to-resolve).

---

## Running the Analyses

Run all commands from the repository root so that relative paths and `here()` resolve as expected.

### Step 1. Prepare the Survey Data

```bash
Rscript 03_prepare_data.R
```

**Expected outputs:**

```text
data/goodData.csv
data/dataset_1km.rds
```

This step filters the original survey data and constructs survey-level arthropod occurrence indicators.

Remember that `dataset_1km.rds` currently incorporates the 500 m urbanization data. The 1 km analysis uses a separate data-preparation procedure.

### Step 2. Fit the 500 m Models

```bash
Rscript 02_analyze_urbanization_500m.R
```

This step requires:

- `data/goodData.csv`
- The original survey data.
- `data/urbanization_USA_Canada_500m.csv`

It fits the seven Bayesian logistic-regression models using the 500 m urbanization data.

### Step 3. Fit the 1 km Models (Optional)

```bash
Rscript 05_analyze_urbanization_1km.R
```

This step requires:

- `data/goodData.csv`
- `data/urbanization_USA_Canada_1km.csv`

It fits the seven corresponding Bayesian models using the 1 km urbanization data.

This step is necessary if you intend to run the urbanization-resolution comparison in the visualization script.

### Step 4. Generate Figures, Tables, and Comparisons

```bash
Rscript 06_visualize_results_and_tables.R
```

This script requires:

- The 500 m model fits.
- The required arthropod image files.
- The original survey data.
- The 500 m urbanization data.

The resolution-comparison section additionally requires the 1 km model fits.

The final plant-origin section requires the additional plant-related CSV files and a valid file path.

### Step 5. Generate the 500 m Urbanization Map (Optional)

```bash
Rscript 04_extract_urbanization_plot_500m.R
```

This script reads the 500 m urbanization CSV and saves a map to:

```text
images/mapUrban.jpeg
```

It uses relative paths such as `data/...` and `images/...`, so it must also be run from the repository root.

---

## Scripts and Outputs

| Script | Purpose | Main outputs |
|---|---|---|
| `03_prepare_data.R` | Filters the survey data and constructs survey-level arthropod occurrence indicators. | `data/goodData.csv`; `data/dataset_1km.rds` (currently constructed using 500 m data). |
| `02_analyze_urbanization_500m.R` | Fits seven Bayesian logistic-regression models using 500 m urbanization data and calculates MCMC diagnostics. | `results/models/500m/` model files and JAGS model; `results/diagnostics/500m/` diagnostic RDS files and traceplot PDF. |
| `05_analyze_urbanization_1km.R` | Fits seven Bayesian logistic-regression models using 1 km urbanization data and calculates MCMC diagnostics. | `results/models/1km/` model files and JAGS model; `results/diagnostics/1km/` diagnostic RDS files and traceplot PDF. |
| `06_visualize_results_and_tables.R` | Creates model summaries, occurrence-probability plots, marginal-effect plots, tables, resolution comparisons, and supplementary analyses. | Figures, tables, model summaries, and supplementary outputs in the relevant results directories. |
| `04_extract_urbanization_plot_500m.R` | Maps study sites and their 500 m urbanization values. | `images/mapUrban.jpeg`. |

---

## Model Specification

The primary analysis uses separate Bayesian logistic-regression models for the seven arthropod groups.

The response variable is survey-level occurrence (presence/absence). The models examine the effects of urban development, latitude, their interaction, and observation method.

The two urbanization resolutions (500 m and 1 km) are analyzed separately to evaluate whether the estimated relationships are consistent across spatial resolutions.

---

## Reproducibility and Interpretation Notes

- The analysis scripts should be executed from the repository root.
- The original survey dataset and urbanization CSV files are required inputs and are not generated by the scripts.
- The 1 km urbanization dataset must be supplied independently.
- The 500 m and 1 km analyses generate separate model objects and diagnostic outputs.
- The `dataset_1km.rds` filename is potentially misleading because it is currently constructed using the 500 m urbanization data.
- The visualization script requires previously generated model objects and image assets.
- The supplementary plant-origin analysis has additional data and file-path requirements.
- Bayesian model diagnostics should be examined before interpreting posterior estimates.

---

## Known Issues to Resolve

The following issues should be addressed to improve the portability and reproducibility of the repository:

1. **Misleading RDS filename:** `03_prepare_data.R` generates `dataset_1km.rds` using 500 m urbanization data. The filename or the underlying data preparation should be corrected.

2. **Machine-specific absolute path:** The supplementary plant-origin analysis in `06_visualize_results_and_tables.R` contains an absolute file path that should be replaced with a project-relative path using `here()`.

3. **Missing input data:** The repository does not include all required input CSV files and arthropod image assets. These should be made available or their locations documented.

4. **Dependency specification:** An R version and package lockfile should be included to improve computational reproducibility.

5. **Output directory consistency:** Confirm that all output directories are created automatically before files are saved, particularly when running individual scripts independently.

---

## Data Provenance and Citation

Please provide the relevant data sources and citations here, including the original arthropod survey dataset and the urbanization datasets used in the analyses.

If you use this repository in a publication, presentation, or other research output, please cite the associated manuscript or repository as appropriate.

---

## License

Please specify the license governing the code and any associated materials here.
