# Foreign aid and child health analysis

This repository contains an R analysis of associations between foreign aid,
child mortality, childhood diarrhoea, child stunting, and country-level health
and development indicators.

## Data

The script expects these local files in `dat/`:

- `aiddat.csv`: annual country-level aid, health, mortality, diarrhoea, and
  household-service data keyed by `ISO3` and `year`.
- `pop.csv`: annual population data keyed by `ISO3` and `year`, from the
  [United Nations World Population Prospects](https://population.un.org/wpp/downloads/).

These files are excluded from version control because they are local source
data. The analysis also downloads supplementary indicators at runtime:

| Variable | Source and indicator |
| --- | --- |
| `wgi_rule_of_law` | World Bank Worldwide Governance Indicators, `RL.EST` |
| `wgi_control_corruption` | World Bank Worldwide Governance Indicators, `CC.EST` |
| `wdi_physicians_per_1000` | World Bank WDI, `SH.MED.PHYS.ZS` |
| `jme_stunting` | UNICEF/WHO/World Bank Joint Malnutrition Estimates, `SH.STA.STNT.ME.ZS` |
| `wdi_gdp_per_capita_usd` | World Bank WDI, `NY.GDP.PCAP.CD` |
| `wdi_societal_poverty_headcount` | World Bank WDI, `SI.POV.SOPO` |
| `pip_poverty_headcount_3usd_pct` | World Bank Poverty and Inequality Platform, lined-up US$3/day series with `fill_gaps=true` |
| `undp_female_male_mys_ratio` | UNDP Human Development Report female-to-male mean-years-of-schooling ratio |

Network access is therefore required for a complete run.

## Analysis pipeline

The pipeline is implemented in `scripts/for_aid_hlth.R`.

### 1. Response selection checks

At the beginning of the script, country-level Spearman correlation matrices
are printed separately for:

- child, infant, neonatal, and maternal mortality; and
- per-capita diarrhoea prevalence in children under 5 years, under 1 year, and
  under 28 days.

These matrices document the strong within-theme correlations supporting one
child mortality response and one under-5 diarrhoea response.

### 2. External indicator augmentation

The annual aid/population panel is augmented with the governance, physician,
stunting, GDP, poverty, and female-education indicators listed above.
Foreign aid per capita is calculated as `for_aidpc = for_aid / pop`.

The principal response variables are:

- `child_mort`: child mortality;
- `diar_prev_5`: under-5 diarrhoea prevalence, converted to a per-capita
  measure as `diar_prev_5_pc`; and
- `jme_stunting`: modelled child stunting prevalence.

The main predictor set is:

- `for_aidpc`;
- `pip_poverty_headcount_3usd_pct`;
- `hlthexppc`;
- `wdi_physicians_per_1000`;
- `drinkwat`;
- `wgi_rule_of_law`; and
- `undp_female_male_mys_ratio`.

### 3. Temporal multiple imputation

`mice` performs five predictive-mean-matching imputations using country,
calendar year, and within-country one-year lag/lead information. Responses are
not imputed. The imputation targets include population, GDP, total and
per-capita aid, poverty, health expenditure, drinking water, sanitation,
governance, physician density, and female-to-male education.

Important objects are:

| Object | Description |
| --- | --- |
| `aiddat_upd_pop_mids` | `mice` imputation object |
| `aiddat_upd_pop_imputed_all` | Five completed datasets |
| `aiddat_upd_pop_imputed` | First completed dataset |
| `aiddat_upd_pop_imputed_mean` | Row-wise mean-imputed analysis dataset |
| `aiddat_imp_avg_ann` | Country-level annual-average dataset |

### 4. Adaptive annual-average BRTs

The retained `adaptive.gbm.step()` wrapper adapts bounded calibration settings
to the available sample while preserving cross-validation diagnostics.
Deterministic annual-average BRTs are fitted separately for:

- square-root child mortality;
- log10 under-5 diarrhoea; and
- logit child stunting.

The predictor transformations are:

- log10: per-capita aid, health expenditure, and physician density;
- logit: poverty, drinking water, and stunting percentages; and
- untransformed: rule of law and female-to-male education ratio.

### 5. Distribution-aware resampled BRTs

Separate resampled BRT procedures are run for mortality, diarrhoea, and
stunting. Each iteration:

1. resamples countries with replacement within Africa, the Americas, Asia,
   Europe, and Oceania;
2. simulates country values from their means and SDs using log-normal, beta,
   normal, or square-root distributions;
3. fits the adaptive BRT; and
4. stores cross-validation statistics, relative influence, and partial
   relationships.

The script prints progress meters, relative-influence plots, partial-
relationship plots with 95% resampled intervals, and a cross-validation
summary table.

### 6. Autoregressive GAMs with aid-only lag sensitivity

Updated-panel GAMs use `mgcv::bam()` with:

- nonlinear smooths for all seven main predictors;
- country random effects;
- a centred year smooth; and
- estimated within-country AR(1) residual correlation.

Only the lag of per-capita foreign aid varies, from 0 to 10 years. All other
predictors remain at lag 0. The transformed responses are square-root mortality,
log10 diarrhoea, and logit stunting. Predictor transformations are applied
before lag construction and standardised for modelling.

The script compares models using AIC, prints the best aid lag for each
response, and produces:

- ΔAIC by aid lag;
- partial-effect panels with 95% confidence ribbons; and
- predictor rankings based on fitted-effect range and observed-row
  smooth-effect SD, with relative-contribution error-bar charts.

## Running the analysis

From the repository root:

```sh
Rscript scripts/for_aid_hlth.R
```

Required R packages are `boot`, `countrycode`, `dismo`, `dplyr`, `gbm`,
`ggplot2`, `mgcv`, `mice`, and `stats`.

The script prints diagnostics, imputation summaries, selected aid lags,
predictor rankings, and renders the analysis plots.

## Licence

This repository is released under the
[CC BY-NC-ND 4.0 International licence](LICENSE).
