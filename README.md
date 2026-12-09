# Foreign aid and child health analysis
<a href="https://doi.org/10.5281/zenodo.25011569"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25011569.svg" alt="DOI"></a>
<img align="right" src="www/stomachache.jpg" alt="" width="70" style="margin-top: 20px">
<img align="right" src="www/infmort.png" alt="" width="100" style="margin-top: 20px">

This repository contains R code to analyse associations between foreign aid, child mortality, childhood diarrhoea, child stunting, and country-level health and development indicators.
<br>
<br>
Prof <a href="https://globalecologyflinders.com/people/#DIRECTOR">Corey J. A. Bradshaw</a> <br>
<a href="http://globalecologyflinders.com" target="_blank">Global Ecology</a> | <em><a href="https://globalecologyflinders.com/partuyarta-ngadluku-wardli-kuu/" target="_blank">Partuyarta Ngadluku Wardli Kuu</a></em>, <a href="http://flinders.edu.au" target="_blank">Flinders University</a>, Adelaide, Australia <br>
December 2026<br>
<a href="mailto:corey.bradshaw@flinders.edu.au">e-mail</a> <br>
<br>
Dr <a href="https://www.researchgate.net/profile/Melinda-Judge">Melinda Judge</a> <br>
<a href="https://www.uwa.edu.au/">University of Western Australia</a> / <a href="https://www.thekids.org.au/">The Kids Research Institute Australia</a> <br>
<br>
<a href="mailto:Julia.Walker@thekids.org.au">Julia Walker</a><br>
<a href="https://www.thekids.org.au/">The Kids Research Institute Australia</a>
<br>

## data

script expects these local files in `dat/`:

- `aiddat.csv`: annual country-level aid, health, mortality, diarrhoea, and household-service data keyed by `ISO3` and `year`.
- `pop.csv`: annual population data keyed by `ISO3` and `year`, from the [United Nations World Population Prospects](https://population.un.org/wpp/downloads/).

analysis also downloads supplementary indicators at runtime:

| variable | source & indicator |
| --- | --- |
| `wgi_rule_of_law` | World Bank Worldwide Governance Indicators, `RL.EST` |
| `wgi_control_corruption` | World Bank Worldwide Governance Indicators, `CC.EST` |
| `wdi_physicians_per_1000` | World Bank WDI, `SH.MED.PHYS.ZS` |
| `jme_stunting` | UNICEF/WHO/World Bank Joint Malnutrition Estimates, `SH.STA.STNT.ME.ZS` |
| `wdi_gdp_per_capita_usd` | World Bank WDI, `NY.GDP.PCAP.CD` |
| `wdi_societal_poverty_headcount` | World Bank WDI, `SI.POV.SOPO` |
| `pip_poverty_headcount_3usd_pct` | World Bank Poverty and Inequality Platform, lined-up US$3/day series with `fill_gaps=true` |
| `undp_female_male_mys_ratio` | UNDP Human Development Report female-to-male mean-years-of-schooling ratio |

## analysis pipeline

pipeline implemented in `scripts/for_aid_hlth.R`

### 1. response selection checks

at beginning of script, country-level Spearman <em>ρ</em> correlation matrices printed separately for:

- child, infant, neonatal, and maternal mortality; and
- per-capita diarrhoea prevalence in children under 5 years, under 1 year, and
  under 28 days.

matrices document strong within-theme correlations supporting one child mortality response and one under-5 diarrhoea response

### 2. external indicator augmentation

annual aid/population panel augmented with governance, physician, stunting, GDP, poverty, and female-education indicators listed above; foreign aid per capita calculated as `for_aidpc = for_aid / pop`.

principal response variables:

- `child_mort`: child mortality;
- `diar_prev_5`: under-5 diarrhoea prevalence, converted to per-capita measure as `diar_prev_5_pc`;
- `jme_stunting`: modelled child stunting prevalence

main predictor set:

- `for_aidpc`;
- `pip_poverty_headcount_3usd_pct`;
- `hlthexppc`;
- `wdi_physicians_per_1000`;
- `drinkwat`;
- `wgi_rule_of_law`; and
- `undp_female_male_mys_ratio`.

### 3. temporal multiple imputation

- `mice` performs five predictive-mean-matching imputations using country, calendar year, and within-country one-year lag/lead information
- responses not imputed
- imputation targets include population, GDP, total and per-capita aid, poverty, health expenditure, drinking water, sanitation, governance, physician density, and female-to-male education

important objects:

| object | description |
| --- | --- |
| `aiddat_upd_pop_mids` | `mice` imputation object |
| `aiddat_upd_pop_imputed_all` | 5 completed datasets |
| `aiddat_upd_pop_imputed` | 1<sup>st</sup> completed dataset |
| `aiddat_upd_pop_imputed_mean` | row-wise mean-imputed analysis dataset |
| `aiddat_imp_avg_ann` | country-level annual-average dataset |

### 4. adaptive annual-average boosted regression trees

retained `adaptive.gbm.step()` wrapper adapts bounded calibration settings to available sample while preserving cross-validation diagnostics; deterministic annual-average BRTs fitted separately for:

- square-root child mortality;
- log10 under-5 diarrhoea;
- logit child stunting

predictor transformations:

- log<sub>10</sub>: per-capita aid, health expenditure, and physician density;
- logit: poverty, drinking water, and stunting percentages;
- untransformed: rule of law and female-to-male education ratio

### 5. distribution-aware resampled BRTs

separate resampled BRT procedures run for mortality, diarrhoea, and stunting; each iteration:

1. resamples countries with replacement within Africa, Americas, Asia, Europe, and Oceania;
2. simulates country values from their means and SDs using log-normal, beta, normal, or square-root distributions;
3. fits adaptive BRT; and
4. stores cross-validation statistics, relative influence, and partial relationships

script prints relative-influence plots, partial-relationship plots with 95% resampled intervals, and a cross-validation
summary table

### 6. autoregressive generalised additive models with aid-only lag sensitivity

GAMs use `mgcv::bam()` with:

- nonlinear smooths for all 7 main predictors;
- country random effects;
- centred year smooth;
- estimated within-country AR(1) residual correlation

only lag of per-capita foreign aid varies from 0 to 10 years; all other predictors remain at lag = 0; transformed responses square-root mortality, log<sub>10</sub> diarrhoea, and logit stunting; predictor transformations applied before lag construction and standardised for modelling

compares models using AIC, prints best aid lag for each response, and produces:

- ΔAIC by aid lag;
- partial-effect panels with 95% confidence ribbons; and
- predictor rankings based on fitted-effect range and observed-row smooth-effect SD, with relative-contribution error-bar charts

## running analysis

from repository root:

```sh
Rscript scripts/for_aid_hlth.R
```

required R packages: `boot`, `countrycode`, `dismo`, `dplyr`, `gbm`, `ggplot2`, `mgcv`, `mice`, `stats`

prints diagnostics, imputation summaries, selected aid lags, predictor rankings, and renders analysis plots

<br>
<br>
<p><a href="https://www.flinders.edu.au"><img align="bottom-left" src="www/Flinders_University_Logo_Stacked_RGB_Master.jpg" alt="Flinders University" width="60" style="margin-top: 20px"></a> &nbsp; <a href="https://globalecologyflinders.com"><img align="bottom-left" src="www/GEL Logo Kaurna New Transp.png" alt="Global Ecology Lab" width="120" style="margin-top: 20px"></a> &nbsp; &nbsp; <a href="https://www.uwa.edu.au/"><img align="bottom-left" src="www/uwa2.png" alt="UWA" width="100" style="margin-top: 20px"></a> &nbsp; &nbsp; &nbsp; <a href="http://futurechildhealth.org"><img align="bottom-left" src="www/FCHlogoFinaltransp.png" alt="Future Child Health" width="180" style="margin-top: 20px"></a></p>
