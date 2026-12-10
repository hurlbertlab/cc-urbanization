# cc-urbanization: Urbanization and Arthropod Occurrence

This repository contains R scripts for preparing arthropod survey data, relating survey-level arthropod occurrence to urban development and latitude, fitting Bayesian logistic-regression models at two urbanization-data resolutions (500 m and 1 km), and producing figures, tables, diagnostics, and a map.

The primary analysis fits separate models for seven arthropod groups:
* **Caterpillars**
* **Spiders**
* **Beetles**
* **True bugs**
* **Hoppers** (leafhoppers)
* **Ants**
* **Grasshoppers** (reported as orthopterans in some figures and tables)

The scripts also contain supplementary analyses, including a comparison of 500 m and 1 km urbanization data, and an exploratory analysis of native and alien plant status. *(Note: A thermal-performance-curve plotting snippet was also supplied, though it is not among the numbered `.R` scripts listed below.)*

> **Data and Results:** The required data files and figure-image assets are not included in this repository. Provide them in the expected locations below, or update the file paths in the scripts before running.

---

## Table of Contents
1. [Repository Layout](#repository-layout)
2. [Analysis Overview](#analysis-overview)
3. [Requirements](#requirements)
4. [Input Files](#input-files)
5. [Running the Analyses](#running-the-analyses)
6. [Scripts and Outputs](#scripts-and-outputs)

---

## Repository Layout

The scripts use paths relative to the project root, with most paths built using the `here` R package. Your repository may contain additional files, but the intended directory structure is:

```text
.
├── README.md
├── data/
│   ├── fullDataset.csv
│   ├── urbanization_USA_Canada_500m.csv
│   ├── urbanization_USA_Canada_1km.csv
│   ├── officialPlantList2024-10-04.csv      # Supplementary plant analysis
│   ├── inferredPlantNames_2024-08-20.csv    # Supplementary plant analysis
│   └── plant_origin_status.csv              # Supplementary plant analysis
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
