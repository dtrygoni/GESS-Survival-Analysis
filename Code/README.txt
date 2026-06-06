#################### SCRIPTS FOR SURVIVAL ANALYSIS - FOLLOWUP DATA GESS ############

1. RUN "Engineering_Data_tables_code.R" to generate the clinical and clinical+SNP datasets

2. RUN "Engineering_outcomes_data_code.R" to generate the survival outcomes 

3. RUN "SNP_QC_full_join.R" ---> SNP quality control, full join of survival outcomes and data tables and Other.other subpopulation selection ---> final datasets

4. RUN "Univariate_Cox_regression_models.R" ---> Univariate Cox models for covariates selection and calculation of univariate HR

5. RUN "Multivariate_COX_regression_modelling_Data_Driven.R" ----> Multivariate COX models for all scenarios (C-index as performance indicator)


