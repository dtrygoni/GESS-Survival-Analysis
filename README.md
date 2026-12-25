# GESS Survival Analysis

R code for the survival analysis of the **Genetic SYNTAX Score (GESS)** study ([NCT03150680](https://clinicaltrials.gov/study/NCT03150680)). The analysis asks whether adding single nucleotide polymorphisms (SNPs) to clinical and angiographic risk models improves the prediction of all-cause mortality in patients undergoing coronary angiography.

Three baseline Cox models are each compared with a version that also includes SNPs:

| Comparison | Baseline model | SNP-augmented model |
|---|---|---|
| Data-driven | Clinical variables chosen by stepwise selection | Clinical variables + SNPs chosen by stepwise selection |
| SYNTAX score | SYNTAX score | SYNTAX score + selected SNPs |
| SYNTAX score II | SYNTAX score II | SYNTAX score II + selected SNPs |

The main analysis uses 529 patients (107 deaths), a panel of 228 SNPs, and follow-up to 22 December 2025.

## Workflow

```mermaid
flowchart TD
    A["1. Clinical and SNP tables"] --> C["3. SNP quality control and join"]
    B["2. Survival outcomes"] --> C
    C --> D["4. Univariate Cox screening"]
    D --> E["5. Multivariable Cox models"]
    E --> F["6-8. Model comparison, tables and figures"]
    E --> G["10-17. Validation, sensitivity and supplementary analyses"]
    C --> H["9. Baseline table"]
```

Scripts 1 to 5 must be run in order. The later scripts use their outputs and can be run separately.

## Scripts

All scripts are in [`Code/`](Code/).

### Main analysis

| Script | What it does |
|---|---|
| `1.Engineering_Data_tables_code.R` | Merges the clinical, laboratory, angiographic and genotype tables and computes derived ratios |
| `2.Engineering_outcomes_data_code.R` | Builds follow-up time and event status for each outcome |
| `3.SNP_QC_full_join.R` | Joins predictors and outcomes, then applies SNP quality control: Hardy-Weinberg equilibrium (FDR-adjusted P < 0.05 excluded), minor allele frequency (< 5% excluded) and linkage disequilibrium (r² > 0.5, one SNP kept per group) |
| `4.Univariate_Cox_regression_models.R` | Removes variables with more than 40% missing values, chooses the inheritance model of each SNP by AIC, and fits univariate Cox models |
| `5.Multivariate_COX_regression_modelling_Data_Driven.R` | Takes candidates with P < 0.10, imputes missing values with `missForest`, computes SYNTAX score II, and fits the six Cox models with bidirectional stepwise selection |

### Model comparison

| Script | What it does |
|---|---|
| `6.COX_model_comparison.R` | AIC, BIC, likelihood ratio tests, time-dependent AUC and C-index comparison |
| `7.Additional_metrics_cox.R` | Proportional hazards checks, calibration, integrated Brier score, NRI, IDI and Kaplan-Meier curves |
| `8.Model_comparison_tables_plots.R` | Main tables and figures: C-index and integrated AUC with bootstrap confidence intervals, AUC at 1, 3 and 5 years, ROC curves and Kaplan-Meier curves |
| `9.Descriptive_Table.R` | Baseline characteristics by survival status |

### Validation, sensitivity and supplementary analyses

| Script | What it does | Main output |
|---|---|---|
| `10.bootstrap_optimism.R` | Model-specific bootstrap: keeps the final formulas and re-estimates the coefficients in each sample | `bootstrap_optimism_results.csv` |
| `11.Penalized_COX_sensitivity_6year.R` | LASSO and elastic net Cox regression as an alternative to stepwise selection | `Penalized_Cox_sensitivity_6year.xlsx` |
| `12.SNP_QC_supplementary_table.R` | Quality control summary of all 228 SNPs, and deaths by genotype for the selected SNPs | `Supplementary_Table_SNP_QC.xlsx` |
| `13.Calibration_DCA_6year.R` | Calibration and decision curve analysis at 1, 3 and 5 years | `Calibration_DCA_6year.xlsx`, plots |
| `14.rs4244285_clopidogrel_PCI_HR.R` | Hazard ratio of rs4244285 (*CYP2C19\*2*) by clopidogrel use and PCI | `rs4244285_clopidogrel_PCI_HR.xlsx` |
| `15.Missing_data_complete_case_6year.R` | Missing data summary and complete-case analysis | `Missing_data_complete_case_6year.xlsx` |
| `16.Model_coefficients_baseline_survival_6year.R` | Coefficients, baseline survival and risk formula of each final model | `Model_coefficients_baseline_survival_6year.xlsx` |
| `17.Bootstrap_full_pipeline_optimism_6year.R` | Model-selection bootstrap: repeats quality control, screening, imputation and stepwise selection in each sample | `Bootstrap_full_pipeline_optimism.xlsx` |

Scripts 1 to 5 also contain code for earlier 3-year mortality and MACCE analyses. The main analysis is the **6-year all-cause mortality** section of each script (`6year` in the object and file names).

## Requirements

The analysis was run in **R 4.2.2**. To install the packages:

```r
install.packages(c(
  # data handling and export
  "tidyverse", "readxl", "writexl", "openxlsx", "reshape2",
  "arsenal", "officer", "flextable",
  # genetics, imputation and modelling
  "SNPassoc", "missForest", "survival", "StepReg", "glmnet",
  # model performance
  "survAUC", "timeROC", "compareC", "pec", "prodlim", "riskRegression",
  "nricens", "survIDINRI", "boot", "boot.pval",
  # figures and Kaplan-Meier tests
  "survminer", "ggsurvfit", "patchwork", "scales", "coin"
))
```

Script 5 reads the selected model from `res$performance$model`. If your version of `StepReg` returns a different structure, change that line.

## Data

The patient data used in the analysis are available from the corresponding author of the study upon reasonable request.

The pipeline starts from these files:

| File | Used by |
|---|---|
| `PatientData_final_TD_ap_22.10.xlsx` | 1, 3, 12, 17 |
| `Coding Book for Survival Analysis_ap.xlsx` | 1 |
| `Galectin.xlsx` | 1 |
| `GESS_SNPs_final.xlsx` | 1 |
| `Enrollment Data_revised.xlsx` | 2 |
| `Survival Data revised_DT_ap_corrected.xlsx` | 2 |
| `6_year mortality_GESS.xlsx` | 2 |

## Running the analysis

1. Put the input files in your R working directory. Script 12 looks for the patient workbook in a `GESS/` subfolder. Paths are relative and are set in each script, so check them before you run it. A few lines still use a full local path (in scripts 8 and 10) and need to be changed.
2. Create the output folders:

   ```r
   dirs <- c("Data", "Results_paper",
             "Results/COX_univariate_Death",
             "Results/COX_univariate_MACCE",
             "Results/COX_univariate_Death_6year")
   for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
   ```

3. Run scripts 1 to 5 in order. Scripts 3 and 4 save to `Data/` and `Results/`, while later scripts mostly read from the working directory, so copy the files or adjust the paths. Script 3 saves the 6-year dataset with the suffix `_MAF_5`, and later scripts load it with the suffix `_MAF_10` (script 9 uses no suffix).
4. While running the 6-year section of script 5, save the imputed dataset and each fitted model. The scripts do not save them for you, and the later scripts need them:

   ```r
   # after SYNTAX score II has been added to the imputed data
   save(all_cause_SNP_filtered_6year, file = "Dataset.Rda")

   # after each model is fitted, using the matching file name
   save(final_cox, file = "SYNTAX_model.Rda")
   ```

   | Model | File name |
   |---|---|
   | Data-driven | `Data_driven_Clinical_model.Rda` |
   | Data-driven + SNPs | `Data_driven_SNP_model.Rda` |
   | SYNTAX score | `SYNTAX_model.Rda` |
   | SYNTAX score + SNPs | `SYNTAX_SNP_model.Rda` |
   | SYNTAX score II | `SYNTAXII_model.Rda` |
   | SYNTAX score II + SNPs | `SYNTAXII_SNP_model.Rda` |

   Store these files together with the original data.
5. Run the scripts you need from 6 to 17.

### Notes on the bootstrap scripts

- **Script 10** takes the number of bootstrap samples as an argument, for example `Rscript Code/10.bootstrap_optimism.R 500`. The default is 1000.
- **Script 17** is set to summarise saved replicates only. To run the bootstrap, set `run_replicates <- 1:B` in the inputs section. It can take many hours, but it saves each replicate and can be stopped and resumed. Increase `n_cores` to run replicates in parallel.

## Reference

The design of the GESS study is described in:

> Vizirianakis IS, Chatzopoulou F, Papazoglou AS, et al. The GEnetic Syntax Score: a genetic risk assessment implementation tool grading the complexity of coronary artery disease: rationale and design of the GESS study. *BMC Cardiovasc Disord* 2021;21:284. https://doi.org/10.1186/s12872-021-02092-5

## Contact

For questions about the code, please open an issue in this repository.
