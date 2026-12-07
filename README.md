# CHG indices and depressive symptoms: analysis code

R scripts for the statistical analyses of NHANES, KNHANES and ELSA. This repository contains code and documentation only. It does not contain participant records, analysis datasets, survey design extracts, imputation masks or credentials.

## Run with prepared inputs

Use R 4.5.1 or a compatible R version. Required packages: `survey`, `survival`, and `rpart`. From the repository root:

```sh
Rscript R/run_analysis.R
```

The entry point does not download data or install packages. It reads harmonized CSVs that have already been assembled under the applicable dataset access and use terms. Obtain source data and documentation from [NHANES](https://wwwn.cdc.gov/nchs/nhanes/Default.aspx), [KNHANES](https://knhanes.kdca.go.kr/knhanes/main.do), and [ELSA via the UK Data Service](https://datacatalogue.ukdataservice.ac.uk/studies/study/5050).

| Input or setting | Default | Environment override |
| --- | --- | --- |
| Prepared analysis-data directory | `data/` | `CHG_DATA_DIR` |
| Design and covariate-mask directory | `data/design_and_masks/` | `CHG_AUX_DIR` |
| NHANES analysis CSV | `nhanes.csv` | `CHG_NHANES_FILE` |
| KNHANES analysis CSV | `knhanes.csv` | `CHG_KNHANES_FILE` |
| ELSA analysis CSV | `elsa.csv` | `CHG_ELSA_FILE` |
| NHANES fasting design CSV | `nhanes_design.csv` | `CHG_NHANES_DESIGN` |
| NHANES original covariate values and masks | `nhanes_covariate_mask.csv` | `CHG_NHANES_MI_MASK` |
| KNHANES original covariate values and masks | `knhanes_covariate_mask.csv` | `CHG_KNHANES_MI_MASK` |
| Optional NHANES antidepressant classification | `nhanes_antidepressants.csv` | `CHG_NHANES_MEDICATION` |
| Output directory | `results/` | `CHG_OUTPUT_DIR` |

An individual file override is a path to that file, not a directory. See `R/inputs_and_models.R` and the analytic scripts for required columns and model terms. The NHANES design file requires `SEQN`, `WTSAF2YR`, `SDMVSTRA`, and `SDMVPSU`; design records outside the analytic domain may have missing identifiers. There must be one design record per nonmissing identifier. The analytic records must match their fasting weights in the design. Covariate-mask inputs are linked by `SEQN` for NHANES and `id` for KNHANES. ELSA mask flags are in its prepared analysis table. The optional medication CSV takes `SEQN` and the binary column `antidep`, with unclassifiable records omitted or missing.

## Outputs

- `models_and_splines.R`: survey-weighted models, Efron Cox models, quartile trends, dose–response estimates, exploratory strata, and continuous PHQ-9 sensitivity analyses.
- `fixed_effect_meta.R`: fixed-effect pooling of Model 3 odds ratios from NHANES and KNHANES.
- `multiple_imputation.R`: covariate imputation on separate eligible sensitivity samples. In NHANES, primary analyses include adults aged 18 or older. The imputation check uses adults aged 20 or older because the cardiovascular history items were not administered to younger participants. This does not change PHQ-9 eligibility or the primary sample.
- `additional_sensitivity_checks.R`: NHANES analyses addressing the age-dependent cardiovascular history measurement and ELSA proportional hazards diagnostics and time-varying covariate checks.

The scripts write numerical results as CSV files. Always keep authorized individual-level inputs outside version control.
