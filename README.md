# Foreign aid and child health analysis
<img align="right" src="www/stomachache.jpg" alt="" width="70" style="margin-top: 20px">
<img align="right" src="www/infmort.png" alt="" width="100" style="margin-top: 20px">
This repository is an R analysis of relationships between foreign aid, health-system and household-service indicators, child mortality, and childhood diarrhoea. The primary analysis script is [`scripts/for_aid_hlth.R`](scripts/for_aid_hlth.R).

<br>
<br>
Prof <a href="https://globalecologyflinders.com/people/#DIRECTOR">Corey J. A. Bradshaw</a> <br>
<a href="http://globalecologyflinders.com" target="_blank">Global Ecology</a> | <em><a href="https://globalecologyflinders.com/partuyarta-ngadluku-wardli-kuu/" target="_blank">Partuyarta Ngadluku Wardli Kuu</a></em>, <a href="http://flinders.edu.au" target="_blank">Flinders University</a>, Adelaide, Australia <br>
December 2026<br>
<a href=mailto:corey.bradshaw@flinders.edu.au>e-mail</a> <br>
<br>
Dr <a href="https://www.researchgate.net/profile/Melinda-Judge">Melinda Judge</a> <br>
<a href="https://www.uwa.edu.au/">University of Western Australia</a> / <a href="https://www.thekids.org.au/">The Kids Research Institute Australia</a> <br>
<br>
<a href="mailto:Julia.Walker@thekids.org.au">Julia Walker</a><br>
<a href="https://www.thekids.org.au/">The Kids Research Institute Australia</a>
<br>

## Data

The script expects the following files in `dat/`:

- `aiddat.csv`: annual country-level aid, health, mortality, diarrhoea, and service indicators, keyed by `ISO3` and `year`
- `pop.csv`: annual country population values, keyed by `ISO3` and `year` (from United Nations Population Division, <a href="https://population.un.org/wpp/downloads?folder=Standard%20Projections&group=Most%20used">World Population Prospects 2024</a>)

## Analysis

### 1. import and exploratory summaries

script:

1. loads required R packages and annual data
2. reports missingness and documents main-column meanings
3. calculates country-level annual averages for exploratory comparisons
4. examines correlations and plots for mortality, diarrhoea, foreign aid, and potential explanatory variables

Diarrhoea totals merged with population and converted to per-capita measures before fitting diarrhoea summaries and models

### 2. annual-average boosted regression trees

adaptive boosted regression trees (BRTs) fitted for:

- square-root child mortality; and
- per-capita diarrhoea in children < 5 years old

explanatory variables:

- foreign aid;
- health expenditure per capita;
- basic drinking water availability; and
- improved sanitation availability

Positive monetary variables log<sub>10</sub>-transformed and percentage variables logit-transformed. Adaptive wrapper tunes BRT settings within bounded limits so calibration remains practical for available sample. Partial-dependence curves and variable contributions extracted for comparison.

### 3. multiple imputation

final imputation section uses `mice` on annual country panel:

- preserves country and year structure;
- uses country, time, population, and eligible within-country lag predictors;
- applies predictive mean matching;
- screens out variables with excessive missingness or insufficient observed information; and
- deliberately excludes mortality and diarrhoea variables from imputation

main objects produced:

| object | description |
| --- | --- |
| `aiddat_pop_mids` | `mice` multiple-imputation object |
| `aiddat_pop_imputed_all` | all 5 completed datasets |
| `aiddat_pop_imputed` | convenience completed dataset |
| `aiddat_pop_imputed_mean` | mean-imputed point-estimate dataset |
| `aiddat_pop_imputed_use` | analysis-ready subset used by time-series models |

formal multiple-imputation inference should use `aiddat_pop_imputed_all`; mean-imputed dataset intended as a convenience point estimate

### 4. lagged full-series GAMs

time-series analysis uses imputed annual observations rather than country averages; predictors transformed and standardised before constructing lags:

- log<sub>10</sub> foreign aid;
- log<sub>10</sub> health expenditure per capita;
- logit drinking water availability;
- logit improved sanitation availability

child mortality log<sub>10</sub>-transformed and per-capita diarrhoea transformed with `log1p`; candidate predictor lags evaluated independently for each response; non-linear effects fitted with `mgcv::bam()`, including:

- 1 smooth for each lagged predictor;
- country random effects;
- year trend; and
- estimated within-country AR(1) residual correlation

models compared with AIC and 'best' lag printed for each response; partial-effect curves include confidence bands and explicitly labelled as conditional on country effects, year trend, and other predictors

### 5. GAM variable rankings and plots

`gam_variable_ranks` reports 2 complementary importance measures:

- range of each plotted fitted smooth; and
- standard deviation of each smooth contribution over observed rows

final plots include:

- response-specific partial-effect panels;
- response-specific <em>y</em>-axis ranges;
- manually controlled predictor and response labels; and
- `gam_variable_rank_plot` that displays actual effect magnitudes with square-root scaling and smooth-effect SD error bands

## Running analysis

from repository root:

```sh
Rscript scripts/for_aid_hlth.R
```

required R packages include `boot`, `dismo`, `dplyr`, `gbm`, `ggplot2`, `ggpubr`, `ggrepel`, `mgcv`, `mice`, and `purrr`

script prints model summaries, selected lags, variable rankings, and renders plots

<br>
<br>
<p><a href="https://www.flinders.edu.au"><img align="bottom-left" src="www/Flinders_University_Logo_Stacked_RGB_Master.jpg" alt="Flinders University" width="60" style="margin-top: 20px"></a> &nbsp; <a href="https://globalecologyflinders.com"><img align="bottom-left" src="www/GEL Logo Kaurna New Transp.png" alt="Global Ecology Lab" width="120" style="margin-top: 20px"></a> &nbsp; &nbsp; <a href="https://www.uwa.edu.au/"><img align="bottom-left" src="www/uwa2.png" alt="UWA" width="100" style="margin-top: 20px"></a> &nbsp; &nbsp; &nbsp; <a href="http://futurechildhealth.org"><img align="bottom-left" src="www/FCHlogoFinaltransp.png" alt="Future Child Health" width="180" style="margin-top: 20px"></a></p>

