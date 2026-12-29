# Diabetes Analysis with SAS

I studied how age, stable glucose and cholesterol relate to glycohemoglobin in 403 records, then checked how influential observations affected the results.

![Aggregate project results](figures/results.svg)

## Model and sensitivity

The full model explained 58.85% of the variation in glycohemoglobin (adjusted R² 0.5854). The analysis used HC3 robust standard errors after examining unequal residual variance. Cholesterol was sensitive to excluding two influential observations. The in-sample mean absolute error was 0.905. These are associations in this dataset, with no independent clinical validation.

## Run the analysis

1. Open the [final stepwise SAS program](sas/diabetes_analysis.sas). Set the local project_dir macro variable to a dedicated writable folder containing an authorized copy of diabetes.csv. The program creates SAS datasets there.
2. Run the quality checks, regression and diagnostics. For optional sensitivity models, identify two influential records locally and set case_a and case_b to their numeric IDs in your private working copy. These steps are skipped by default.
3. For independent checks, place the data at `data/diabetes.csv` under the repository root. Run `python -m pip install -r requirements.txt`, then `python validation/analyze_diabetes.py`. The [R check](validation/validate_analysis.R) runs with `Rscript validation/validate_analysis.R` and requires sandwich and lmtest.

The source has 403 rows and 19 fields. The outcome is glyhb. The final predictors are age, stab.glu and chol. The study used single imputation, including the median for 13 missing outcomes. Review the original SAS constants when adapting this workflow. Keep output listings and local sensitivity identifiers private.

## Data handling

Figures and summaries reflect the original recorded analysis. This repository contains source code and aggregate results only. Raw records and saved execution outputs are excluded. Run privately and review generated files before sharing.
