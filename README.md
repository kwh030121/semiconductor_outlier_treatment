**Archived release (v1.0.0):** [DOI: 10.5281/zenodo.25265524](https://doi.org/10.5281/zenodo.25265524)

# Semiconductor outlier treatment: replication package

**Status:** Version 1.0.0 publicly released and archived in Zenodo on 16 December 2026. Scripts 00–19 were executed end-to-end in a clean restored environment, and the additional Figure 2 generation script (20) was verified separately. Documented convergence limitations and reproducibility audit flags are retained.

Companion code for *Effects of Outlier Treatment Rules on Defect Information Loss and Feature Selection Stability in Semiconductor Manufacturing* (revised manuscript, 15 December 2026).

## Data

Raw data are not redistributed. Obtain AlCu V2 from https://doi.org/10.5281/zenodo.23442538 and SECOM from https://doi.org/10.24432/C54305. Create the following directories locally and place the unchanged source files at:

```
Input_data/raw_data/apc_spc_AlCu_inputs_outputs.csv
Input_data/raw_data/secom/secom.data
Input_data/raw_data/secom/secom_labels.data
```

## Environment

Recorded from the supplementary-analysis environment: R 4.4.3 (Windows 11 x64), dplyr 1.2.1, isotree 0.6.1-5, glmnet 4.1-10, ranger 0.18.0, xgboost 3.2.1.1, Matrix 1.7-2 and Rcpp 1.0.14. The supplied `renv.lock` records 33 packages, including renv 1.3.1. Python 3.13.7 and NumPy 2.4.0 are recorded in `.python-version` and `requirements.txt`. Use R 4.4.3 and Python 3.13.7; these files do not install the interpreters. The pinned R environment was restored and all 33 recorded R package versions matched the environment audit. Scripts 00–19 completed the clean-environment run, retaining documented convergence warnings and C-rate REVIEW flags. `install_packages.R` is a convenience fallback, not the pinned reproduction workflow.

## Full reproduction

Use a fresh extracted package directory with only the raw data and code. Do not copy preprocessed objects or existing result directories. Start a clean R session without restoring a workspace. Install renv 1.3.1 if it is not already available (using its CRAN archive if required). From the package root in R:

```r
renv::activate()
# After the session restarts, check that getwd() is the package root.
renv::restore(prompt = FALSE, retry = FALSE)
renv::status()
```

Use a Python 3.13.7 environment with the pinned dependency. For example, from the package root in a Windows terminal:

```sh
python -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
```

Verify the base Python interpreter is 3.13.7 before creating the environment. In the activated R project, set the Python executable and verify all recorded package versions before running the full analysis:

```r
Sys.setenv(QC_PYTHON = normalizePath(".venv/Scripts/python.exe", winslash = "/"))
source("verify_environment.R")
Sys.unsetenv("QC_FEEDBACK")
source("run_all.R", encoding = "UTF-8")
```

On Unix-like systems use `.venv/bin/python` instead. If restoration fails, resolve the exact-version installation problem rather than accepting newer packages. Do not run `install_packages.R` or overwrite the lockfile as a workaround.

The updated runner is configured to execute scripts 00–20 in one R session, as early stages share functions and objects. Existing result folders are rejected. Inspect all statuses and audits; C-rate REVIEW flags require comparison with reported valid-replicate counts.

| Scripts | Scope |
|---|---|
| 00–09 | Data checks, chronological splitting, training-only preprocessing and pipeline audit |
| 10–13 | Main analysis, random-deletion figure, convergence repair and AP inference |
| 14–15 | Stable-state and removal-rate sensitivity |
| 16–17 | Matched holdout comparison, Pareto synthesis and Figure 3 |
| 18 | Natural deletion, grouped permutation, conditional KI intervals, OOF and inspection metrics, exploratory defect mechanism |
| 19 | Paired KI contrasts against size-matched random deletion (60 comparisons) |
| 20 | Figure 2: holdout AP estimates and percentile bootstrap intervals from existing script 13 outputs (no model refitting) |

Use convergence-repaired outputs in preference to preliminary B estimates. Script 18 stores full-precision OOF scores in RDS as well as CSV. Script 19 subtracts the paired delta-versus-M0 bootstrap vectors, then takes percentile limits; it checks the newly calculated values against the separately stored manuscript reference CSV. The reference is never used to calculate the statistics.

## Partial reproduction from existing results

From the root, define `QC_ROOT <- normalizePath(getwd())`. Scripts 16–17 use existing B/C results. Script 18 additionally requires the original raw files, preprocessed objects and repaired B results. Set `Sys.setenv(QC_FEEDBACK='1,2,3,5')` or `Sys.setenv(QC_FEEDBACK='4')` before sourcing script 18 to select analyses. For script 19, retain exactly one successful F3 run per dataset under `Results_Feedback`. To reproduce the new KI contrasts from existing outputs without refitting:

```r
QC_ROOT <- normalizePath(getwd())
source('scripts/19_KI_random_contrasts.R', encoding='UTF-8')
```

To generate Figure 2 alone from an existing successful analysis run:

```r
QC_ROOT <- normalizePath(getwd())
source("scripts/20_B6_AP_figure.R", encoding = "UTF-8")
```

The script requires exactly one `AP_95CI.csv` under `Results_B_feedback/AP_inference/`, unless `QC_AP_CI_FILE` explicitly identifies the intended CSV. It writes Figure2.png and Figure2.pdf beside that CSV. The dashed reference is holdout defect prevalence.

## Interpretation and verification

C-8-C and D-9 were reconstructed from analysis reports. All five manuscript comparison files passed in the earlier validation, and F1–F5 completed on the original machine. KI intervals are conditional on the existing valid replicate sets and are not multiplicity-adjusted. OOF scores are conditional on tuning. Group permutation assumes exchangeability among equal-sized groups. Mechanism results are descriptive. The clean-environment execution of scripts 00–19 completed, and the supplied manuscript reference comparisons passed, including 42 OOF AP and 60 random-control KI comparisons. AlCu C-rate retained REVIEW (56 final fit failures; common valid counts 161/200 for Lasso and 193/200 for Elastic Net); this is a documented limitation, not an indication that every planned fit succeeded. These checks do not constitute a cell-by-cell audit of the entire manuscript. Script 20 was executed separately using the existing AP inference results and successfully generated Figure 2 from 42 AP estimates. The updated runner including script 20 has not been rerun end-to-end. Figure 1 is produced by script 11, Figure 2 by script 20, and Figure 3 by script 17. Figure 4 is a conceptual decision framework, not an empirical plot; its static manuscript image is provided separately in `figures/Figure4.png`. Final manuscript typesetting is not regenerated automatically.

## Release and citation

The code is publicly available under the [MIT License](LICENSE). Version 1.0.0 was released and archived in Zenodo on 16 December 2026.

- GitHub repository: https://github.com/kwh030121/semiconductor_outlier_treatment
- GitHub release: https://github.com/kwh030121/semiconductor_outlier_treatment/releases/tag/v1.0.0
- Archived version DOI: https://doi.org/10.5281/zenodo.25265524

When using this package, cite the archived software version:

Kim, W., & Kim, K. (2026). *Replication Code for: Effects of Outlier Treatment Rules on Defect Information Loss and Feature Selection Stability in Semiconductor Manufacturing* (Version 1.0.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25265524

See `CITATION.cff` for machine-readable citation metadata. The DOI identifies the archived v1.0.0 release; subsequent documentation and citation metadata updates on the `main` branch do not modify that archived snapshot.

Dataset licenses are separate from the software license. Cite the datasets separately. The `validation/` directory holds manuscript comparison values only, not raw or intermediate research data.
