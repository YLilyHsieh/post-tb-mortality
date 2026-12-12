# Code for "Elevated long-term mortality following tuberculosis disease"

R scripts for the matched cohort and survival analyses in the manuscript.

## Data availability

The analyses use individual-level health screening (MJ), national health insurance enrollment and diagnosis, TB registry, and mortality data. These data cannot be shared publicly, so the scripts cannot be run end to end without access to the original data. The scripts are provided to document the methods.

## Setup

Edit the four placeholders in `00-libraries.R`:

| Variable | Meaning |
|---|---|
| `setwd("MY_WORKING_DIRECTORY")` | Folder containing these scripts (scripts call each other with relative paths) |
| `dir_raw` | Raw data |
| `dir_data` | Cleaned and intermediate data |
| `dir_out` | Output (tables, model results, bootstrap results) |

Also set the raw MJ file name in `00-helper.R`. Output subfolders such as `survival_mort/{main,subgroup,...}` and the matched-data folders under `dir_data` must exist before running.

Required R packages are loaded in `00-libraries.R`. The scripts also use `future.apply` for parallel runs; uncomment the `library(future.apply)` and `plan()` lines in `00-libraries.R` before running them.

## Run order

| Step | Script | Purpose |
|---|---|---|
| 0 | `00-libraries.R`, `00-helper.R` | Packages, directories, and the raw MJ data helper |
| 1 | `01-data_mj.R`, `01-data_mort.R`, `01-data_tb_reg.R` | Clean MJ, mortality, and TB registry data |
| 2 | `02-data_comorb_all.R`, `02-data_enrol.R`, `02-match_helper.R` | Comorbidity first-diagnosis dates, insurance enrollment (income), matching look-up lists and specifications |
| 3 | `03-data_matching.R`, `03-matching.R`, `03-matching_balance.R` | Build risk-set baseline data, run exact/nearest-neighbour matching by month, combine matched sets and check covariate balance |
| 4 | `04-survival_helper.R`, `04-survival_helper_supp.R`, `04-survival_mort_main.R`, `04-survival_mort_main_supp_v3.R`, `04-survival_mort_subgroup.R`, `04-survival_subgroup_helper.R` | Cox models, time-varying effects, standardized survival and bootstrap variance estimation for the main and subgroup analyses |
| 5 | `05-boot_subgroup_driver.R` | Driver for the subgroup bootstrap runs |
| 6 | `06-causes.R` | Cause-of-death frequency tables for the main and subgroup analyses |

The survival scripts set `dirName` (matching specification, e.g. `"exact14"`) and `matchedratio` before sourcing `04-survival_helper.R`.

`05-boot_subgroup_driver.R` sources `05-subgroup_boot_spec12.R`, `05-subgroup_boot_spec13.R` and `05-subgroup_boot_spec14.R`, which are not included in this repository.
