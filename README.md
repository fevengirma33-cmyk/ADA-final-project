# Type 2 Diabetes, Smoking, and Pancreatic Cancer: Do the Associations Differ by Income and Education?

ADA final project. Feven Girma Taye, MPH student (Epidemiology and Biostatistics), WashU Bursky School of Public Health.

## Question

Are type 2 diabetes and smoking associated with a new pancreatic cancer diagnosis, and do household income and education modify these associations?

## Data

- **Source:** NIH All of Us Research Program, Registered Tier, Curated Data Repository (CDR) v9.
- **Access:** data can only be analyzed inside the All of Us Researcher Workbench. **No participant-level data are included in this repository**, in line with the All of Us Data and Statistics Dissemination Policy. Any count below 20 is suppressed in all outputs.
- **Design:** retrospective cohort.
  - Baseline (exposures and covariates): January 1, 2015, to December 31, 2017
  - Index date: January 1, 2018
  - Follow-up (outcome): January 1, 2018, to December 31, 2024
- **Final cohort:** 187,876 adults aged 40 or older; 451 new pancreatic cancer diagnoses.

## Files

Run the scripts in this order:

| File | What it does |
| --- | --- |
| `01_build_cohort.R` | Builds the cohort, applies the exclusion criteria, creates the outcome and variables, and saves `analytic.rds` |
| `02_add_height_bmi.R` | Adds BMI calculated from EHR height and weight |
| `03_analysis.R` | Runs all analyses: logistic models (Objective 1), interaction tests (Objective 2), assumption checks, and the sensitivity analysis |
| `README.md` | This file |

## How to run

1. Open RStudio in your All of Us Researcher Workbench workspace (R 4.x).
2. Upload the scripts to your home folder.
3. In the R console, run them in order:

```r
source("~/01_build_cohort.R")
source("~/02_add_height_bmi.R")
source("~/03_analysis.R")
```

4. Results tables are saved as CSV files in `~/pancreatic_outputs` (files starting with `class_`), and a summary prints in the console.

No packages beyond base R and `splines` (included with R) are needed for `03_analysis.R`. R and package versions are printed at the end of the analysis script with `sessionInfo()`.

## Analysis summary

- **Outcome:** new pancreatic cancer diagnosis, 2018 to 2024 (yes or no).
- **Exposures:** type 2 diabetes (EHR) and ever smoking (survey).
- **Effect modifiers:** income (<$35,000 vs ≥$35,000) and education (high school or less vs some college or more).
- **Confounders:** selected with directed acyclic graphs (DAGs): age, sex, race and ethnicity, income, education, BMI, chronic pancreatitis, smoking, and EHR completeness (number of visits and years of EHR history). Smoking models are not adjusted for diabetes, BMI, or chronic pancreatitis, because these lie on the path from smoking to pancreatic cancer.
- **Models:** logistic regression. M1 unadjusted, M2 adjusted for demographics, M3 fully adjusted. Odds ratios with 95% confidence intervals.
- **Effect modification:** exposure-by-income and exposure-by-education interaction terms added to M3, tested with likelihood ratio tests.
- **Assumption checks:** linearity of age (spline comparison), multicollinearity (generalized VIF), and cases per model parameter.
- **Sensitivity analysis:** M3 refit after excluding cancers diagnosed in 2018.
- Participants who skipped a survey question are kept in an "Unknown" category, so all Objective 1 models use the same participants. Participants with unknown income, education, or smoking are excluded from the Objective 2 interaction models only.
- A fixed random seed (2026) is set at the start of each script.
