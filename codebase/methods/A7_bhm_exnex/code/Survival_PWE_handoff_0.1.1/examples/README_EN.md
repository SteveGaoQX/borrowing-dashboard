# English survival package demonstrations

Use the installed development package `survborrowpaper` (0.1.0/0.1.1), its R dependencies and system JAGS. These files do not install dependencies automatically.

## Working directory and execution
Unzip this folder. In RStudio open the selected script and choose **Session > Set Working Directory > To Source File Location**. Run the script from top to bottom, or use `source('02_Lung_IPD_package_demo_EN.R')`. Do not paste Markdown fences into R.

1. `01_Fiocco_package_demo_EN.R`: retrieves aggregate data embedded in the package. No external CSV is needed. Fits STRAT, exchangeable MAP/MAC and interval-specific EXNEX (named RMAP in this package). Exports direct posterior survival summaries, legacy Combined endpoints and annual paper comparisons. Combined is separate post-processing, not a new fit or an established equal-tail survival interval; the author's exact reporting algorithm remains unconfirmed.
2. `02_Lung_IPD_package_demo_EN.R`: reads the included public individual-level `lung_raw.csv`; downloads the public source if missing. No events/exposure columns are supplied. The package computes both automatically after event coding and units are declared. It runs all three methods and exports posterior target survival at 0.5, 1, 1.5 and 2 years.

## Public individual-level data
Source: https://vincentarelbundock.github.io/Rdatasets/csv/survival/cancer.csv
Official variable documentation: https://www.stat.ethz.ch/R-manual/R-devel/library/survival/html/lung.html
The CSV is the `cancer` alias of the NCCTG `survival::lung` dataset. Its required columns were checked and its observations compared with `survival::lung` in the execution environment. There are 228 patients. Follow-up is in days; status 1=censored, 2=dead. One missing institution is excluded, leaving 227 patients. Unused covariates with missing values do not trigger exclusion.

Center 1 is selected as a demonstration target; other centers are reference groups. These are centers within one study, not actual historical trials. This illustrates the adapter and computational workflow; it does not establish clinical exchangeability, validate statistical performance or estimate a treatment effect. The original covariates are not adjusted for. Real-data survival truth is unknown. Use known-truth simulations for bias and coverage evaluation.

## New CSVs
Supply one row per independent subject, a study identifier, follow-up time and event status. Set target_study and explicit event/censor codes. Convert times and interval boundaries to the SAME unit before fitting. Optional delayed-entry mapping is available. The present adapter is not a general handler for competing risks, recurrent events or interval censoring. New datasets need explicitly justified prior and NEX settings; the lung settings are demonstrations, not universal defaults.

## Files produced by the lung script
- `clean_individual_input.csv`: selected participants, in years, retaining original 1/2 event codes.
- `excluded_source_rows.csv`: excluded original observations.
- `aggregated_events_exposure.csv`: package-computed study-by-interval events and person-years. This is input to the likelihood, not posterior output.
- `survival_method_comparison.csv`: posterior mean, median, SD and pointwise equal-tail credible intervals for target survival.
- `diagnostic_status.csv`, `diagnostics.rds`: sampling screening status and details; passing does not imply full validation.
- `EXNEX_probabilities.csv`: interval-specific posterior EX probabilities, not percentages of historical patients borrowed.
- `fits.rds`: complete fits; load with `readRDS()` to avoid resampling.
- `settings.rds`, `sessionInfo.txt`: settings and software versions.
- `EXNEX_survival.pdf`: posterior target survival plot.

The Fiocco English script was syntax-checked in this delivery; it was not rerun here. See the separate lung execution log for this delivery's actual IPD run. Large `fits.rds` files may be omitted from the download archive; scripts recreate them.
