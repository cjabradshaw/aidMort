# Copilot instructions

## Project overview

This repository contains an R analysis of relationships between foreign aid,
health indicators, and mortality outcomes. The main executable is
`scripts/for_aid_hlth.R`; the `dat/` directory contains the annual country
data (`aiddat.csv`) and population data (`pop.csv`), with XLSX copies of the
same source data.

The script is a single, stateful analysis pipeline:

1. Load the analysis packages and annual aid/health data.
2. Summarise annual observations by `ISO3` into country-level means.
3. Explore aid against child, infant, neonatal, and maternal mortality using
   transformed linear models, plots, and Spearman correlation matrices.
4. Merge population by `ISO3` and `year` to convert diarrhoea totals into
   per-capita measures, then repeat the country-level summaries and selected
   analyses.
5. Examine health expenditure, drinking water, sanitation, and electricity as
   potential confounders.
6. Transform selected predictors and fit an adaptive boosted regression tree
   for square-root child mortality.

The script currently prints summaries and renders plots; it does not write
analysis results to files.

## Running the analysis

There is no build system, package manifest, test suite, or lint configuration
in this repository. The required R packages are `boot`, `dismo`, `dplyr`,
`gbm`, `ggplot2`, `ggpubr`, and `ggrepel`.

Run the analysis from the repository root with:

```sh
Rscript scripts/for_aid_hlth.R
```

The script changes to the hard-coded directory
`~/Documents/GitHub/aidMort/dat` before reading `aiddat.csv` and `pop.csv`.
When working in another checkout, update that `setwd()` call or run the
analysis from a matching path; do not assume relative paths currently work.

Because there are no automated tests, validate changes by running the script
and checking that the data import, summaries, model fits, and final BRT
diagnostics complete without errors. There is no single-test command.

## Analysis conventions

- `ISO3` and `year` are the join keys. Population is merged with
  `merge(..., by = c("ISO3", "year"), all.x = TRUE)` so the aid/health rows
  remain the primary observations.
- Country-level annual means are produced with `dplyr::group_by(ISO3)` and
  `summarise(..., na.rm = TRUE)`. Preserve the existing `_avg_ann` naming
  convention when adding derived summaries.
- Mortality responses are generally square-root transformed and positive
  monetary/health-expenditure predictors are log10 transformed. Percentage
  variables are converted to proportions and passed through `logit()` before
  modelling. Diarrhoea source columns are totals and must be divided by
  population before averaging.
- The script keeps exploratory plots and their corresponding model objects
  together. Plot labels, axes, and transformations should remain aligned with
  the model formula.
- Missing values are handled explicitly with `na.rm = TRUE`, `na.omit()`,
  finite-value checks, or model-specific complete cases. Do not silently
  replace missing observations with zero.
- The BRT section intentionally wraps `dismo::gbm.step` in
  `adaptive.gbm.step`. The wrapper searches learning rates, bag fractions,
  fold counts, and tree settings, records calibration metadata on
  `fit$adaptive.meta`, and has a reduced-fold retry path for small samples.
  Preserve that metadata and fallback behaviour when changing BRT fitting.
- Predictor and response columns for the BRT are selected by column names,
  transformed into new columns, and passed to `gbm.step` using the data-frame
  column names. Keep this name-based selection rather than relying on
  hard-coded numeric positions.

