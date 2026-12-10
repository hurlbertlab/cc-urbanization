# cc-urbanization

Urbanization and Arthropod OccurrenceThis repository contains R scripts for preparing arthropod survey data, relating survey-level arthropod occurrence to urban development and latitude, fitting Bayesian logistic-regression models at two urbanization-data resolutions, and producing figures, tables, diagnostics, and a map.The primary analysis fits separate models for seven arthropod groups:
Caterpillars
Spiders
Beetles
True bugs
Hoppers (leafhoppers)
Ants
Grasshoppers (reported as orthopterans in some figures and tables)
The scripts also contain supplementary analyses, including a comparison of 500 m and 1 km urbanization data, and an exploratory analysis of native and alien plant status. A thermal-performance-curve plotting snippet was also supplied, but it is not among the numbered .R scripts listed below.
Data and results: The data files and figure-image assets are required to run all parts of the workflow. They are not included in the supplied scripts. Provide them in the expected locations, or update the paths in the scripts.
Contents
Repository layout
Analysis overview
Requirements
Input files
Run the analyses
Scripts and outputs
Model specification
Reproducibility and interpretation notes
Known issues to resolve
Data provenance and citation
License
Repository layoutThe scripts use paths relative to the project root, with most paths built using the R package here. The following layout is the intended arrangement; your repository may contain additional files..
├── README.md
├── data/
│   ├── fullDataset.csv
│   ├── urbanization_USA_Canada_500m.csv
│   ├── urbanization_USA_Canada_1km.csv
│   ├── officialPlantList2024-10-04.csv                 # supplementary plant analysis
│   ├── inferredPlantNames_2024-08-20.csv               # supplementary plant analysis
│   └── plant_origin_status.csv                         # supplementary plant analysis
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
The analysis scripts create some results/ subdirectories when they run. They do not create or supply the required input CSVs or arthropod image files.Analysis overviewData preparation03_prepare_data.R reads the survey-level data, applies the date, location, and wet-leaf filters, identifies qualifying site and observation-method combinations, and creates presence/absence indicators for the seven arthropod groups.The script uses these screening criteria:
Sampling day (julianday) is between 152 and 213, inclusive.
Longitude is greater than -100.
WetLeaves equals 0.
At least 50 distinct survey IDs are present for a site and observation method.
The occurrence indicators are calculated at the Name, ID, and ObservationMethod level: an arthropod group is coded as present if at least one matching record occurs within that survey grouping. The script excludes three named Coweeta sites from the occurrence-data construction: Coweeta - BS, Coweeta - BB, and Coweeta - RK.The script writes data/goodData.csv. It also writes data/dataset_1km.rds, but despite that filename, the code joins the 500 m urbanization data when creating that object. The 1 km model script does not use this RDS file; it constructs its own analysis dataset from goodData.csv and the 1 km urbanization CSV.Bayesian occurrence models02_analyze_urbanization_500m.R and 05_analyze_urbanization_1km.R fit separate Bayesian logistic-regression models for each of the seven arthropod groups. Each model estimates the association between survey-level occurrence and developed cover, latitude, their interaction, and observation method.Visualization and tables06_visualize_results_and_tables.R reads model fits and survey data to summarize posterior estimates, calculate marginal effects, and create plots and supplementary tables. It also includes a comparison of the two urbanization resolutions and a supplementary plant-origin analysis.Urbanization map04_extract_urbanization_plot_500m.R reads the prepared 500 m site-level urbanization CSV and produces a map of sites in a cropped North American study area. Despite “extract” in the filename, the script does not extract values from a raster; it maps the urban_percent values already present in the CSV.RequirementsR and JAGSInstall R and the standalone JAGS software before fitting the Bayesian models. The R package rjags connects R to JAGS; installing that package alone may not install the JAGS program.The scripts use the following R packages across the workflow:install.packages(c(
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
Not every script uses every package. In addition, exporting tables or spatial plots may require system libraries or rendering support appropriate to your R and operating-system setup.No package lockfile or R version specification was included with the supplied scripts. For repeatable project setup, consider recording the R version and dependency versions in the repository.Input filesRequired for the main 500 m analysisFileUsed byExpected contentsdata/fullDataset.csv03_prepare_data.R, 02_analyze_urbanization_500m.R, 06_visualize_results_and_tables.RSurvey-level arthropod and plant observations, with fields used by the scripts such as Name, ID, ObservationMethod, julianday, Longitude, Latitude, WetLeaves, and Group.data/urbanization_USA_Canada_500m.csv03_prepare_data.R, 02_analyze_urbanization_500m.R, 04_extract_urbanization_plot_500m.R, 06_visualize_results_and_tables.RSite-level 500 m urbanization values. Scripts refer to columns including Name, Latitude, Longitude, and urban_percent; some paths also use Region and ID.data/goodData.csv02_analyze_urbanization_500m.R, 05_analyze_urbanization_1km.R, 06_visualize_results_and_tables.RGenerated by 03_prepare_data.R. Contains survey-level occurrence indicators for the seven arthropod groups.Required for the 1 km analysis and resolution comparisonFileUsed byExpected contentsdata/urbanization_USA_Canada_1km.csv05_analyze_urbanization_1km.RSite-level 1 km urbanization data with Name and urban_percent; the model also needs compatible site latitude information from the joined data.results/models/1km/*Fit_1km.rds06_visualize_results_and_tables.RModel fits generated by running 05_analyze_urbanization_1km.R.The 1 km urbanization CSV is not created by the supplied data-preparation script. Make sure it exists before running the 1 km analysis.Required for figures06_visualize_results_and_tables.R reads the following image files from images/:
caterpillar.png
ant.png
beetle.png
spider.png
leafhopper.png
truebugs.png
grasshopper.png
These are used as plot annotations or icons. The code does not download or generate them.Required only for the supplementary plant-origin analysisThe final section of 06_visualize_results_and_tables.R expects:
data/officialPlantList2024-10-04.csv
data/inferredPlantNames_2024-08-20.csv
data/plant_origin_status.csv
It also needs fullDataset.csv and the 500 m urbanization data. That section currently contains a machine-specific absolute file path; see Known issues to resolve.Run the analysesRun commands from the repository root so that relative paths and here() resolve as expected.1. Prepare the survey dataRscript 03_prepare_data.R
Expected main output:data/goodData.csv
data/dataset_1km.rds
The RDS filename is potentially misleading: this script joins the 500 m urbanization data, and the supplied 1 km model script does not read this RDS file.2. Fit the 500 m modelsRscript 02_analyze_urbanization_500m.R
This step requires goodData.csv, the original survey data, and the 500 m urbanization CSV.3. Fit the 1 km models (optional, for resolution comparison)Rscript 05_analyze_urbanization_1km.R
This step requires goodData.csv and urbanization_USA_Canada_1km.csv.4. Create figures, tables, and comparisonsRscript 06_visualize_results_and_tables.R
This script requires the 500 m model fits and all six required input image files. Its resolution-comparison section also requires the 1 km model fits. The final plant-origin section has additional CSV and path requirements.5. Create the 500 m urbanization map (optional)Rscript 04_extract_urbanization_plot_500m.R
This script reads the 500 m urbanization CSV and saves a map to images/mapUrban.jpeg. It uses relative paths such as "data/..." and "images/...", so run it from the repository root.Scripts and outputsScriptPurposeMain outputs03_prepare_data.RFilters the survey data and constructs survey-level arthropod occurrence indicators.data/goodData.csv; data/dataset_1km.rds (currently built with 500 m data).02_analyze_urbanization_500m.RFits seven Bayesian logistic-regression models using 500 m urbanization data and calculates MCMC diagnostics.results/models/500m/ model files and JAGS model; results/diagnostics/500m/ diagnostic RDS files and traceplot PDF.05_analyze_urbanization_1km.RFits seven Bayesian logistic-regression models using 1 km urbanization data and calculates MCMC diagnostics.results/models/1km/ model files and JAGS model; results/diagnostics/1km/ diagnostic RDS files and traceplot PDF.06_visualize_results_and_tables.RCreates model summaries, occurrence-probability plots, marginal-effect plots, tables, a resolution comparison, and
