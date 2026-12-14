# A Frailty-Based Defective Gompertz Joint Model for Longitudinal and Cure-Survival Data
## Overview

This repository contains the R scripts, data, simulation routines, and results associated with the development and evaluation of joint modeling for longitudinal and survival data using a defective Gompertz distribution with frailty.

The project is organized into separate directories to facilitate code maintenance and reproducibility of simulation studies and real-data applications.

## Directory Structure

### `application/`

Contains the scripts used for the real-data application, including data processing, model fitting, statistical inference, and the generation of tables and figures. These scripts demonstrate the application of the proposed modeling framework to triple-negative breast cancer data.

### `simulation/`

Contains the scripts used to conduct Monte Carlo simulation studies. These files implement the simulation scenarios and an exemple how to fit our model in `INLAjoint`.

### `results/`

Contains selected outputs from the application and simulation studies, such as summary tables, figures, parameter estimates, and model evaluation results.

## Data Source and Preparation

The real-data application uses information from the **MSK-CHORD (Memorial Sloan Kettering Cancer Center – Clinicogenomic Harmonized Oncologic Real-World Dataset)** study, available through cBioPortal.

The original dataset can be accessed at:

[MSK-CHORD 2024 – cBioPortal](https://www.cbioportal.org/study/summary?id=msk_chord_2024)

Find the download button on the right side.

The final dataset is obtained through a data-processing procedure implemented in the R script `filtering_TN_breast_cancer.R`.

### Data preparation workflow

The following steps describe the procedure used to obtain the final dataset:

1. **Accessing the original data:** Download the required clinical and longitudinal biomarker data from the MSK-CHORD study available on cBioPortal.

2. **Selecting breast cancer patients:** Restrict the original dataset to patients with triple-negative breast cancer samples.

3. **Selecting longitudinal biomarker information:** Extract the longitudinal measurements of carcinoembryonic antigen (CEA) and cancer antigen 15-3 (CA15-3), retaining patients who satisfy the inclusion criteria for both biomarkers.

4. **Data cleaning and preprocessing:** Apply the data-quality and inclusion criteria implemented in the script, including the processing of measurement times, biomarker values, and patient-level clinical information.

5. **Generating the final analytical dataset:** Organize the processed patient-level and longitudinal biomarker information into the datasets required for the joint modeling application.

### Reproducing the data preparation

To reproduce the data preparation procedure, first obtain the required MSK-CHORD data files from cBioPortal and place them in the input directory expected by the script.

Then execute:

```r
source("application/filtering_TN_breast_cancer.R")
```

