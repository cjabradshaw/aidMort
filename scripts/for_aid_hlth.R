##################################################################
## mortality patterns (child; maternal) related to foreign aid ##
##################################################################
## Corey Bradshaw
## 06.12.2026

## libraries
library(boot)
library(countrycode)
library(dismo)
library(dplyr)
library(gbm)
library(ggplot2)
library(mgcv)
library(mice)
library(stats)

## import raw data
## import raw data and construct the panel used by all updated analyses
setwd("~/Documents/GitHub/aidMort/dat")
aiddat <- read.csv("aiddat.csv", header = TRUE)
pop <- read.csv("pop.csv", header = TRUE)
aiddat_pop <- merge(aiddat, pop, by = c("ISO3", "year"), all.x = TRUE)
aiddat_pop$diar_prev_5_pc <- aiddat_pop$diar_prev_5 / aiddat_pop$pop
aiddat_pop$diar_prev_1_pc <- aiddat_pop$diar_prev_1 / aiddat_pop$pop
aiddat_pop$diar_prev_28d_pc <- aiddat_pop$diar_prev_28d / aiddat_pop$pop

## Spearman correlations supporting one mortality and one diarrhoea response
## per child age group
mean_or_na <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}

mortality_index_names <- c(
  "child_mort",
  "inf_mort",
  "neonat_mort",
  "mat_mort"
)
mortality_country_means <- aiddat %>%
  dplyr::group_by(ISO3) %>%
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(mortality_index_names),
      mean_or_na
    ),
    .groups = "drop"
  )
mortality_spearman_rho <- cor(
  mortality_country_means[mortality_index_names],
  method = "spearman",
  use = "pairwise.complete.obs"
)
cat("\nSpearman correlation matrix: mortality indices\n")
print(round(mortality_spearman_rho, 3))

diarrhoea_index_names <- c(
  "diar_prev_5_pc",
  "diar_prev_1_pc",
  "diar_prev_28d_pc"
)
diarrhoea_country_means <- aiddat_pop %>%
  dplyr::group_by(ISO3) %>%
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(diarrhoea_index_names),
      mean_or_na
    ),
    .groups = "drop"
  )
diarrhoea_spearman_rho <- cor(
  diarrhoea_country_means[diarrhoea_index_names],
  method = "spearman",
  use = "pairwise.complete.obs"
)
cat("\nSpearman correlation matrix: per-capita diarrhoea indices\n")
print(round(diarrhoea_spearman_rho, 3))


# set up adaptive gbm functions
# adaptive BRT calibration 
# preserves all existing gbm.step calls below while adapting calibration
# settings to  available sample and retaining diagnostics on  fitted object
`%||%` <- function(x, y) if (is.null(x)) y else x

gbm.step.base <- get("gbm.step", envir = asNamespace("dismo"))
gbm.step.patched <- local({
  gbm.step.fn <- gbm.step.base
  body.lines <- deparse(body(gbm.step.fn), width.cutoff = 500)
  body.lines <- gsub("verbose = FALSE\\)",
                     "verbose = FALSE, n.minobsinnode = n.minobsinnode)",
                     body.lines)
  formals(gbm.step.fn)$n.minobsinnode <- 10L
  body(gbm.step.fn) <- parse(text = paste(body.lines, collapse = "\n"))
  gbm.step.fn
})

gbm.cv.cor <- function(fit) {
  value <- fit$cv.statistics$correlation.mean
  if (length(value) != 1L || !is.finite(value)) -Inf else unname(value)
}

gbm.cv.cor.se <- function(fit) {
  value <- fit$cv.statistics$correlation.se
  if (length(value) != 1L || !is.finite(value)) Inf else unname(value)
}

gbm.cv.jitter <- function(fit) {
  values <- fit$cv.values
  values <- values[is.finite(values)]
  if (length(values) < 7L) return(Inf)
  k <- min(7L, length(values) - 1L + length(values) %% 2L)
  smooth <- stats::runmed(values, k = k, endrule = "median")
  scale.value <- diff(range(values))
  if (!is.finite(scale.value) || scale.value == 0) scale.value <- stats::sd(values)
  if (!is.finite(scale.value) || scale.value == 0) scale.value <- 1
  stats::mad(values - smooth, center = 0, constant = 1) / scale.value
}

gbm.bag.candidates <- function(n, requested = NULL) {
  base <- if (n < 75L) 0.85 else if (n < 150L) 0.75 else if (n < 300L) 0.65 else 0.55
  candidates <- unique(round(c(requested, base), 2))
  candidates[is.finite(candidates) & candidates >= 0.5 & candidates <= 0.9]
}

gbm.learning.rate.candidates <- function(requested = NULL) {
  candidates <- unique(c(requested, 0.001, 0.0001))
  candidates[is.finite(candidates) & candidates > 0]
}

gbm.fit.is.better <- function(candidate, candidate.meta, current, current.meta) {
  if (is.null(current)) return(TRUE)
  if (candidate.meta$acceptable != current.meta$acceptable) {
    return(candidate.meta$acceptable)
  }
  candidate.cor <- gbm.cv.cor(candidate)
  current.cor <- gbm.cv.cor(current)
  if (abs(candidate.cor - current.cor) > 0.01) return(candidate.cor > current.cor)
  candidate.jitter <- candidate.meta$jitter
  current.jitter <- current.meta$jitter
  if (abs(candidate.jitter - current.jitter) > 0.02) {
    return(candidate.jitter < current.jitter)
  }
  candidate.se <- gbm.cv.cor.se(candidate)
  current.se <- gbm.cv.cor.se(current)
  if (!isTRUE(all.equal(candidate.se, current.se))) return(candidate.se < current.se)
  abs(candidate$n.trees - candidate.meta$target.min) <
    abs(current$n.trees - current.meta$target.min)
}

adaptive.gbm.step <- function(data, ..., .adaptive.target.min = NULL,
                              .adaptive.refined = FALSE) {
  gbm.args <- list(...)
  gbm.x <- gbm.args$gbm.x
  gbm.y <- gbm.args$gbm.y
  if (is.null(gbm.x) || is.null(gbm.y)) {
    return(do.call(gbm.step.patched, c(list(data = data), gbm.args)))
  }
  data <- as.data.frame(data)
  required <- unique(c(gbm.x, gbm.y))
  if (!all(required %in% names(data))) {
    stop("BRT variables are not all present in data: ",
         paste(setdiff(required, names(data)), collapse = ", "),
         call. = FALSE)
  }
  keep <- complete.cases(data[, required, drop = FALSE])
  keep <- keep & apply(data[, required, drop = FALSE], 1, function(row) {
    all(is.finite(as.numeric(row)))
  })
  if (!any(keep)) {
    stop("No complete finite observations remain for the BRT", call. = FALSE)
  }
  if (!is.null(gbm.args$weights)) {
    if (length(gbm.args$weights) != nrow(data)) {
      stop("BRT weights must have one value per input row", call. = FALSE)
    }
    gbm.args$weights <- gbm.args$weights[keep]
  }
  data <- data[keep, , drop = FALSE]
  n <- nrow(data)
  n.folds <- min(as.integer(gbm.args$n.folds %||% 5L), max(2L, n - 1L))
  max.trees <- gbm.args$max.trees %||% 20000L
  target.min <- .adaptive.target.min %||% if (n < 120L) 300L else 500L
  tree.complexities <- unique(gbm.args$tree.complexity %||% 1L)
  bag.candidates <- gbm.bag.candidates(n, gbm.args$bag.fraction %||% NULL)
  learning.rates <- gbm.learning.rate.candidates(gbm.args$learning.rate %||% NULL)
  max.calibration.fits <- as.integer(gbm.args$max.calibration.fits %||% 8L)
  extra.args <- gbm.args[setdiff(names(gbm.args), c(
    "gbm.x", "gbm.y", "weights", "family", "max.trees", "tolerance",
    "learning.rate", "bag.fraction", "tree.complexity", "step.size", "n.folds",
    "silent", "plot.main", "plot.folds", "n.minobsinnode",
    "max.calibration.fits"
  ))]
  best.fit <- NULL
  best.meta <- NULL
  errors <- character()
  attempts <- 0L
  
  for (tree.complexity in tree.complexities) {
    for (bag.fraction in bag.candidates) {
      step.size <- max(5L, round(n * bag.fraction / 2))
      tolerance <- max(1e-06, 0.001 * sqrt(30 / max(2, n * bag.fraction)))
      n.train <- n * (n.folds - 1L) / n.folds
      n.minobsinnode <- max(2L, min(10L, floor(n.train * bag.fraction / 5)))
      for (learning.rate in learning.rates) {
        attempts <- attempts + 1L
        fit.args <- modifyList(extra.args, list(
          data = data, gbm.x = gbm.x, gbm.y = gbm.y,
          weights = gbm.args$weights %||% NULL,
          family = gbm.args$family %||% "gaussian",
          max.trees = max.trees, tree.complexity = tree.complexity,
          n.folds = n.folds, learning.rate = learning.rate,
          bag.fraction = bag.fraction, step.size = step.size,
          tolerance = tolerance, n.minobsinnode = n.minobsinnode,
          silent = gbm.args$silent %||% TRUE,
          plot.main = gbm.args$plot.main %||% FALSE,
          plot.folds = gbm.args$plot.folds %||% FALSE
        ))
        fit <- tryCatch(
          suppressMessages(suppressWarnings(do.call(gbm.step.patched, fit.args))),
          error = function(error) {
            errors <<- c(errors, conditionMessage(error))
            NULL
          }
        )
        if (is.null(fit)) {
          errors <- c(errors, "gbm.step returned NULL")
          next
        }
        if (length(fit$n.trees) != 1L || !is.finite(fit$n.trees)) {
          errors <- c(errors, "gbm.step returned no finite tree count")
          next
        }
        jitter <- gbm.cv.jitter(fit)
        meta <- list(
          learning.rate = learning.rate, bag.fraction = bag.fraction,
          tree.complexity = tree.complexity, n.folds = n.folds,
          step.size = step.size, tolerance = tolerance,
          n.minobsinnode = n.minobsinnode, target.min = target.min,
          jitter = jitter,
          acceptable = fit$n.trees >= target.min &&
            fit$n.trees < floor(max.trees * 0.95) && jitter <= 0.12
        )
        if (gbm.fit.is.better(fit, meta, best.fit, best.meta)) {
          best.fit <- fit
          best.meta <- meta
        }
        if (meta$acceptable) break
        if (attempts >= max.calibration.fits) break
      }
      if (attempts >= max.calibration.fits) break
    }
    if (attempts >= max.calibration.fits) break
  }
  if (is.null(best.fit)) {
    if (!.adaptive.refined) {
      # Some small samples have no CV improvement under 5-10 folds. Retain the
      # requested conservative learning rate and retry with two folds.
      retry.args <- gbm.args
      retry.args$n.folds <- 2L
      retry.args$tree.complexity <- 1L
      retry.args$bag.fraction <- 0.9
      retry.args$learning.rate <- gbm.args$learning.rate %||% 0.00001
      retry <- do.call(
        adaptive.gbm.step,
        c(list(data = data), retry.args,
          list(.adaptive.target.min = max(200L, round(target.min * 0.5)),
               .adaptive.refined = TRUE))
      )
      retry$adaptive.meta$strategy <- "reduced_folds_simpler_tree"
      return(retry)
    }
    stop("Adaptive gbm.step failed: ", paste(unique(errors), collapse = "; "), call. = FALSE)
  }
  best.fit$adaptive.meta <- c(
    best.meta,
    list(strategy = "default", attempts = attempts, cv.correlation = gbm.cv.cor(best.fit),
         cv.correlation.se = gbm.cv.cor.se(best.fit),
         calibration.errors = unique(errors))
  )
  best.fit
}

gbm.step <- adaptive.gbm.step

# helpers retained for autoregressive GAM analysis
z_score <- function(x) as.numeric(scale(x))

estimate_panel_rho <- function(data, residuals) {
  lagged_residuals <- ave(
    residuals,
    data$ISO3,
    FUN = function(x) c(NA_real_, head(x, -1L))
  )
  rho <- cor(residuals, lagged_residuals, use = "complete.obs")
  if (!is.finite(rho)) 0 else max(min(rho, 0.95), -0.95)
}


## augment aiddat_pop with external API/download indicators
################################################################################

# ┌────────────────────┬───────────────────────────────────────┬──────────────────────────────────────────────────────────────────────────────────────────────┐
# │ Theme              │ Recommended dataset/indicator         │ Temporal coverage and suitability                                                            │
# ├────────────────────┼───────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────────────────────────┤
# │ Doctors or         │ WHO Global Health Observatory;        │ Broad global coverage. Hospital-bed data often reach back to ~1990; physician data are       │
# │ hospital beds per  │ alternatively World Bank WDI          │ substantially denser after 2000. Observations remain irregular, so use observed-value flags  │
# │ capita             │ SH.MED.PHYS.ZS and SH.MED.BEDS.ZS     │ and avoid long interpolations.                                                               │
# ├────────────────────┼───────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────────────────────────┤
# │ Corruption/rule of │ World Bank Worldwide Governance       │ More than 200 economies, annual 1996–2025 in the current release. This is the best directly  │
# │ law                │ Indicators: Rule of Law and Control   │ comparable replacement for cpi. Historical estimates have been recalculated for consistency. │
# │                    │ of Corruption                         │                                                                                              │
# ├────────────────────┼───────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────────────────────────┤
# │ Alternative        │ V-Dem: v2x_rule, v2x_corr, or         │ Annual, long historical coverage, approximately 1990 onward for most countries. It provides  │
# │ governance/freedom │ v2x_polyarchy                         │ uncertainty bounds but is revised between releases; pin the dataset version. Use only one    │
# │                    │                                       │ governance index per model because the indices are highly correlated.                        │
# ├────────────────────┼───────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────────────────────────┤
# │ Child stunting     │ UNICEF/WHO/World Bank Joint Child     │ Modelled annual under-five stunting estimates from approximately 1990 onward, with much      │
# │                    │ Malnutrition Estimates                │ broader coverage than survey-only data. This is the best replacement for stunt, but the      │
# │                    │                                       │ estimates are model-derived and revised between releases. Validate against DHS observations  │
# │                    │                                       │ where available.                                                                             │
# ├────────────────────┼───────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────────────────────────┤
# │ Relative female    │ UNDP Human Development Report data:   │ Broad country coverage and long temporal coverage. A female-to-male mean-years-of-schooling  │
# │ education          │ female/male mean-years-of-schooling   │ ratio is closest to the requested concept. Pin one HDR release because historical values can │
# │                    │ ratio or Gender Development Index     │ be revised.                                                                                  │
# │                    │ components                            │                                                                                              │
# ├────────────────────┼───────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────────────────────────┤
# │ Female education   │ UNESCO UIS Data Browser               │ Annual gender-parity indicators for primary, secondary, and tertiary enrolment. These        │
# │ alternative        │                                       │ measure current educational access rather than the accumulated education stock, and are      │
# │                    │                                       │ noisier but often more temporally populated.                                                 │
# └────────────────────┴───────────────────────────────────────┴──────────────────────────────────────────────────────────────────────────────────────────────┘

# World Bank GDP per capita (NY.GDP.PCAP.CD): wdi_gdp_per_capita_usd

# poverty:
# variable: wdi_societal_poverty_headcount; indicator: SI.POV.SOPO
# definition: poverty headcount at max(US$3.00, US$1.30 + 0.5 × national median welfare)
# summary: societal_poverty_avg_ann

# Relative-poverty candidate: the World Bank/PIP societal poverty line
# (SI.POV.SOPO) is max(US$3.00, US$1.30 + 0.5 * national median welfare).
# It therefore has a relative component, but is not purely relative where the
# US$3.00 floor binds. Values are survey/model based and may be sparse.

# World Bank Poverty and Inequality Platform (PIP) lined-up $3/day headcount series:
# API: https://api.worldbank.org/pip/v1/pip?...&povline=3&fill_gaps=true&format=csv
# provides annual modelled/interpolated estimates.
# retains pip_poverty_headcount_3usd_interpolated to identify non-observed values
# reduced missingness against  analysis panel from 76.28% to approximately 38.2%.

read_wdi_indicator <- function(indicator_code) {
  download_url <- paste0(
    "https://api.worldbank.org/v2/en/indicator/",
    indicator_code,
    "?downloadformat=csv"
  )
  zip_file <- tempfile(fileext = ".zip")
  on.exit(unlink(zip_file), add = TRUE)

  download_status <- tryCatch(
    utils::download.file(
      download_url,
      zip_file,
      mode = "wb",
      quiet = TRUE
    ),
    error = function(error) {
      stop(
        "could not download World Bank indicator ",
        indicator_code,
        ": ",
        conditionMessage(error),
        call. = FALSE
      )
    }
  )
  if (!identical(download_status, 0L)) {
    stop(
      "World Bank download failed for indicator ",
      indicator_code,
      call. = FALSE
    )
  }

  archive_files <- utils::unzip(zip_file, list = TRUE)$Name
  data_file <- archive_files[
    grepl(
      paste0("^API_", indicator_code, "_.*\\.csv$"),
      basename(archive_files)
    )
  ]
  if (length(data_file) != 1L) {
    stop(
      "could not identify the World Bank data CSV for indicator ",
      indicator_code,
      call. = FALSE
    )
  }

  indicator_data <- utils::read.csv(
    unz(zip_file, data_file),
    skip = 4,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  year_columns <- grep("^[0-9]{4}$", names(indicator_data), value = TRUE)
  if (!all(c("Country Code", "Country Name") %in% names(indicator_data))) {
    stop(
      "World Bank indicator has unexpected columns: ",
      indicator_code,
      call. = FALSE
    )
  }

  do.call(
    rbind,
    lapply(year_columns, function(year_column) {
      data.frame(
        ISO3 = indicator_data[["Country Code"]],
        year = as.integer(year_column),
        value = as.numeric(indicator_data[[year_column]]),
        stringsAsFactors = FALSE,
        row.names = NULL
      )
    })
  )
}

wdi_indicator_map <- c(
  wgi_rule_of_law = "RL.EST",
  wgi_control_corruption = "CC.EST",
  wdi_physicians_per_1000 = "SH.MED.PHYS.ZS",
  jme_stunting = "SH.STA.STNT.ME.ZS",
  wdi_gdp_per_capita_usd = "NY.GDP.PCAP.CD",
  wdi_societal_poverty_headcount = "SI.POV.SOPO"
)
wdi_downloads <- lapply(
  unname(wdi_indicator_map),
  read_wdi_indicator
)
names(wdi_downloads) <- names(wdi_indicator_map)

wdi_external_data <- Reduce(
  function(left, right) merge(
    left,
    right,
    by = c("ISO3", "year"),
    all = TRUE,
    sort = FALSE
  ),
  Map(
    function(data, variable) {
      names(data)[names(data) == "value"] <- variable
      data
    },
    wdi_downloads,
    names(wdi_downloads)
  )
)

undp_hdr_url <- paste0(
  "https://hdr.undp.org/sites/default/files/2026_HDR/",
  "HDR26_Composite_indices_complete_time_series.csv"
)
undp_hdr_data <- utils::read.csv(
  undp_hdr_url,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
if (!all(c("iso3", "mys_f_1990", "mys_m_1990") %in% names(undp_hdr_data))) {
  stop(
    "UNDP HDR download does not contain female and male mean-years-of-schooling fields",
    call. = FALSE
  )
}

education_years <- intersect(
  sub("^mys_f_", "", grep("^mys_f_[0-9]{4}$", names(undp_hdr_data), value = TRUE)),
  sub("^mys_m_", "", grep("^mys_m_[0-9]{4}$", names(undp_hdr_data), value = TRUE))
)
undp_education_data <- do.call(
  rbind,
  lapply(education_years, function(year) {
    female_schooling <- as.numeric(undp_hdr_data[[paste0("mys_f_", year)]])
    male_schooling <- as.numeric(undp_hdr_data[[paste0("mys_m_", year)]])
    data.frame(
      ISO3 = undp_hdr_data$iso3,
      year = as.integer(year),
      undp_female_male_mys_ratio = ifelse(
        is.finite(female_schooling) &
          is.finite(male_schooling) &
          male_schooling > 0,
        female_schooling / male_schooling,
        NA_real_
      ),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  })
)

## more complete poverty alternative from World Bank Poverty and
## Inequality Platform; lined-up US$3/day headcount series:
## fill_gaps=true supplies modelled/interpolated years and flag retained
## not a within-country relative-poverty measure, but substantially
## more complete than SI.POV.SOPO
pip_poverty_url <- paste0(
  "https://api.worldbank.org/pip/v1/pip?",
  "country=all&year=all&povline=3&fill_gaps=true&format=csv"
)
pip_poverty_data <- utils::read.csv(
  pip_poverty_url,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
required_pip_columns <- c(
  "country_code",
  "reporting_year",
  "reporting_level",
  "headcount",
  "is_interpolated"
)
if (!all(required_pip_columns %in% names(pip_poverty_data))) {
  stop(
    "PIP download does not contain expected poverty fields",
    call. = FALSE
  )
}
pip_poverty_data <- pip_poverty_data[
  pip_poverty_data$reporting_level == "national",
  required_pip_columns
]
names(pip_poverty_data) <- c(
  "ISO3",
  "year",
  "reporting_level",
  "pip_poverty_headcount_3usd_pct",
  "pip_poverty_headcount_3usd_interpolated"
)
pip_poverty_data$year <- as.integer(pip_poverty_data$year)
pip_poverty_data$pip_poverty_headcount_3usd_pct <-
  100 * as.numeric(pip_poverty_data$pip_poverty_headcount_3usd_pct)
pip_poverty_data$pip_poverty_headcount_3usd_interpolated <-
  as.logical(pip_poverty_data$pip_poverty_headcount_3usd_interpolated)
pip_poverty_data$reporting_level <- NULL

external_indicator_data <- merge(
  wdi_external_data,
  undp_education_data,
  by = c("ISO3", "year"),
  all = TRUE,
  sort = FALSE
)
external_indicator_data <- merge(
  external_indicator_data,
  pip_poverty_data,
  by = c("ISO3", "year"),
  all = TRUE,
  sort = FALSE
)
aiddat_upd_pop <- dplyr::as_tibble(merge(
  aiddat_pop,
  external_indicator_data,
  by = c("ISO3", "year"),
  all.x = TRUE,
  sort = FALSE
))

cat("\nexternal indicators added to aiddat_upd_pop:\n")
print(names(external_indicator_data)[
  !names(external_indicator_data) %in% c("ISO3", "year")
])
print(
  sapply(
    aiddat_upd_pop[
      names(external_indicator_data)[
        !names(external_indicator_data) %in% c("ISO3", "year")
      ]
    ],
    function(x) sum(!is.na(x))
  )
)

aiddat_upd_pop

## calculate foreign aid received per capita
aiddat_upd_pop$for_aidpc <- aiddat_upd_pop$for_aid / aiddat_upd_pop$pop

## temporal-trend multiple imputation for augmented predictor panel
## mortality, diarrhoea, and stunting variables not imputed
################################################################################

if (!requireNamespace("mice", quietly = TRUE)) {
  stop("mice package required for augmented imputation block", call. = FALSE)
}

upd_mice_impute_vars <- c(
  "pop",
  "wdi_gdp_per_capita_usd",
  "for_aid",
  "for_aidpc",
  "pip_poverty_headcount_3usd_pct",
  "hlthexppc",
  "drinkwat",
  "impr_sanit",
  "wgi_rule_of_law",
  "wgi_control_corruption",
  "wdi_physicians_per_1000",
  "undp_female_male_mys_ratio"
)
upd_mice_missing_vars <- setdiff(
  upd_mice_impute_vars,
  names(aiddat_upd_pop)
)
if (length(upd_mice_missing_vars) > 0L) {
  stop(
    "augmented imputation variables missing from aiddat_upd_pop: ",
    paste(upd_mice_missing_vars, collapse = ", "),
    call. = FALSE
  )
}

# keep response variables in restored datasets, but never place them
# in imputation model or alter their observed/missing values
upd_mice_response_vars <- unique(c(
  names(aiddat_upd_pop)[grepl(
    "mort|diar|stunt",
    names(aiddat_upd_pop),
    ignore.case = TRUE
  )],
  "child_mort",
  "diar_prev_5_pc",
  "jme_stunting"
))
upd_mice_response_vars <- intersect(
  upd_mice_response_vars,
  names(aiddat_upd_pop)
)
if (any(upd_mice_impute_vars %in% upd_mice_response_vars)) {
  stop(
    "response variable included in augmented imputation targets",
    call. = FALSE
  )
}

upd_mice_profile <- data.frame(
  variable = upd_mice_impute_vars,
  missing_prop = vapply(
    aiddat_upd_pop[upd_mice_impute_vars],
    function(x) mean(is.na(x)),
    numeric(1)
  ),
  observed_n = vapply(
    aiddat_upd_pop[upd_mice_impute_vars],
    function(x) sum(!is.na(x)),
    integer(1)
  ),
  unique_n = vapply(
    aiddat_upd_pop[upd_mice_impute_vars],
    function(x) length(unique(x[!is.na(x)])),
    integer(1)
  ),
  row.names = NULL
)

# variables with too little observed information reported and retained
# unchanged rather than being filled by an unsupported fallback
upd_mice_min_observed <- 20L
upd_mice_min_unique <- 3L
upd_mice_profile$eligible <- with(
  upd_mice_profile,
  observed_n >= upd_mice_min_observed &
    unique_n >= upd_mice_min_unique
)
upd_mice_active_vars <- upd_mice_profile$variable[
  upd_mice_profile$eligible
]
upd_mice_skipped_vars <- upd_mice_profile$variable[
  !upd_mice_profile$eligible
]
if (length(upd_mice_active_vars) == 0L) {
  stop(
    "none of requested augmented predictors has enough observed information for mice",
    call. = FALSE
  )
}

upd_mice_data <- aiddat_upd_pop[, c("ISO3", "year", upd_mice_impute_vars)]
upd_mice_data$.source_row <- seq_len(nrow(upd_mice_data))
upd_mice_data <- upd_mice_data[
  order(upd_mice_data$ISO3, upd_mice_data$year, upd_mice_data$.source_row),
]
upd_mice_data$country_id_c <- as.numeric(scale(
  as.integer(factor(upd_mice_data$ISO3))
))
upd_mice_data$time_c <- as.numeric(scale(upd_mice_data$year))

# add 1-year within-country lag and lead information; helper values
# filled only for use as predictors; source variables remain untouched
upd_mice_temporal_vars <- character()
for (variable in upd_mice_active_vars) {
  for (direction in c("lag1", "lead1")) {
    helper_name <- paste0(variable, "_", direction)
    helper_values <- ave(
      upd_mice_data[[variable]],
      upd_mice_data$ISO3,
      FUN = function(x) {
        if (direction == "lag1") {
          if (length(x) < 2L) rep(NA_real_, length(x)) else c(NA, x[-length(x)])
        } else {
          if (length(x) < 2L) rep(NA_real_, length(x)) else c(x[-1L], NA)
        }
      }
    )
    country_median <- ave(
      upd_mice_data[[variable]],
      upd_mice_data$ISO3,
      FUN = function(x) {
        value <- median(x, na.rm = TRUE)
        if (is.finite(value)) value else NA_real_
      }
    )
    global_median <- median(upd_mice_data[[variable]], na.rm = TRUE)
    helper_values[is.na(helper_values)] <- country_median[
      is.na(helper_values)
    ]
    helper_values[is.na(helper_values)] <- global_median
    upd_mice_data[[helper_name]] <- as.numeric(scale(helper_values))
    upd_mice_temporal_vars <- c(upd_mice_temporal_vars, helper_name)
  }
}

upd_mice_methods <- setNames(
  rep("", ncol(upd_mice_data)),
  names(upd_mice_data)
)
upd_mice_methods[upd_mice_active_vars] <- "pmm"

upd_mice_predictors <- matrix(
  0L,
  nrow = ncol(upd_mice_data),
  ncol = ncol(upd_mice_data),
  dimnames = list(names(upd_mice_data), names(upd_mice_data))
)
for (variable in upd_mice_active_vars) {
  predictors <- setdiff(
    c(
      "time_c",
      "country_id_c",
      paste0(variable, "_lag1"),
      paste0(variable, "_lead1")
    ),
    variable
  )
  upd_mice_predictors[variable, predictors] <- 1L
}

cat("\naugmented-panel imputation profile:\n")
print(upd_mice_profile)
if (length(upd_mice_skipped_vars) > 0L) {
  cat(
    "\nvariables retained unchanged because of insufficient observed information:\n",
    paste(upd_mice_skipped_vars, collapse = ", "),
    "\n"
  )
}

aiddat_upd_pop_mids <- mice::mice(
  upd_mice_data,
  m = 5,
  maxit = 15,
  method = upd_mice_methods,
  predictorMatrix = upd_mice_predictors,
  visitSequence = upd_mice_active_vars,
  ridge = 0.01,
  seed = 12062026,
  printFlag = FALSE
)
if (!is.null(aiddat_upd_pop_mids$loggedEvents) &&
    nrow(aiddat_upd_pop_mids$loggedEvents) > 0L) {
  cat(
    "\nMICE logged events (usually collinear or removed predictors):\n"
  )
  print(utils::head(aiddat_upd_pop_mids$loggedEvents, 20L))
}

upd_mice_restore_completed <- function(action) {
  completed <- mice::complete(aiddat_upd_pop_mids, action = action)
  completed <- completed[order(completed$.source_row), , drop = FALSE]
  restored <- aiddat_upd_pop
  restored[upd_mice_active_vars] <- completed[upd_mice_active_vars]
  restored
}

# 5 complete datasets for analyses that retain between-imputation uncertainty
aiddat_upd_pop_imputed_all <- lapply(
  seq_len(aiddat_upd_pop_mids$m),
  upd_mice_restore_completed
)

# convenience single completed dataset
aiddat_upd_pop_imputed <- aiddat_upd_pop_imputed_all[[1L]]

# point-estimate dataset: average 5 completed values while preserving
# all observed source values and leaving skipped variables/responses unchanged
aiddat_upd_pop_imputed_mean <- aiddat_upd_pop
for (variable in upd_mice_active_vars) {
  imputed_values <- do.call(
    cbind,
    lapply(
      aiddat_upd_pop_imputed_all,
      function(data) data[[variable]]
    )
  )
  mean_values <- rowMeans(imputed_values, na.rm = TRUE)
  mean_values[is.nan(mean_values)] <- aiddat_upd_pop[[variable]][
    is.nan(mean_values)
  ]
  aiddat_upd_pop_imputed_mean[[variable]] <- mean_values
}

cat("\naugmented imputed datasets created:\n")
cat("aiddat_upd_pop_imputed_all: ", length(aiddat_upd_pop_imputed_all), " datasets\n", sep = "")
cat("aiddat_upd_pop_imputed_mean: averaged analysis dataset\n")
print(
  data.frame(
    variable = upd_mice_impute_vars,
    original_missing = vapply(
      aiddat_upd_pop[upd_mice_impute_vars],
      function(x) sum(is.na(x)),
      integer(1)
    ),
    averaged_missing = vapply(
      aiddat_upd_pop_imputed_mean[upd_mice_impute_vars],
      function(x) sum(is.na(x)),
      integer(1)
    ),
    row.names = NULL
  )
)
if (length(upd_mice_response_vars) > 0L) {
  response_unchanged <- vapply(
    upd_mice_response_vars,
    function(variable) {
      identical(
        aiddat_upd_pop[[variable]],
        aiddat_upd_pop_imputed_mean[[variable]]
      )
    },
    logical(1)
  )
  cat("\nresponse variables unchanged by augmented imputation:\n")
  print(data.frame(
    variable = upd_mice_response_vars,
    unchanged = response_unchanged,
    row.names = NULL
  ))
}


## annual averages per country
colnames(aiddat_upd_pop_imputed_mean)

aiddat_imp_avg_ann <- aiddat_upd_pop_imputed_mean %>%
  group_by(ISO3) %>%
  summarise(
    n = n(),
    
    # responses
    chmort_avg_ann = mean(child_mort, na.rm=T),
    chmort_sd_ann = sd(child_mort, na.rm=T),
    diar5_avg_ann = mean(diar_prev_5, na.rm=T),
    diar5_sd_ann = sd(diar_prev_5, na.rm=T),
    stunt_avg_ann = mean(jme_stunting, na.rm=T),
    stunt_sd_ann = sd(jme_stunting, na.rm=T),
    
    # foreign aid
    aidpc_avg_ann = mean(for_aidpc, na.rm=T),
    aidpc_sd_ann = sd(for_aidpc, na.rm=T),
    
    # poverty
    pov_avg_ann = mean(pip_poverty_headcount_3usd_pct, na.rm=T),
    pov_sd_ann = sd(pip_poverty_headcount_3usd_pct, na.rm=T),
    
    # healthcare
    hlthexppc_avg_ann = mean(hlthexppc, na.rm=T),
    hlthexppc_sd_ann = sd(hlthexppc, na.rm=T),
    docpc_avg_ann = mean(wdi_physicians_per_1000, na.rm=T),
    docpc_sd_ann = sd(wdi_physicians_per_1000, na.rm=T),
    
    # infrastructure
    drinkwat_avg_ann = mean(drinkwat, na.rm=T),
    drinkwat_sd_ann = sd(drinkwat, na.rm=T),
    
    # corruption/rule of law
    rol_avg_ann = mean(wgi_rule_of_law, na.rm=T),
    rol_sd_ann = sd(wgi_rule_of_law, na.rm=T),
    
    # female education
    fmeducrat_avg_ann = mean(undp_female_male_mys_ratio, na.rm=T),
    femeducrat_sd_ann = sd(undp_female_male_mys_ratio, na.rm=T)
    
  )
head(aiddat_imp_avg_ann)


## deterministic BRT model for child mortality with augmented predictors
# histograms
hist(sqrt(aiddat_imp_avg_ann$chmort_avg_ann), xlab="sqrt child mortality", main="child mortality")
hist(log10(aiddat_imp_avg_ann$diar5_avg_ann), xlab="log10 per-capita child diarrhoea", main="child diarrhoea")
hist(logit(aiddat_imp_avg_ann$stunt_avg_ann/100), xlab="logit child stunting", main="child stunting")

hist(log10(aiddat_imp_avg_ann$aidpc_avg_ann), xlab="log10 per-capita foreign aid", main="foreign aid")
hist(logit(aiddat_imp_avg_ann$pov_avg_ann/100), xlab="logit poverty rate", main="poverty rate")
hist(log10(aiddat_imp_avg_ann$hlthexppc_avg_ann), xlab="log10 health expenditure", main="health expenditure")
hist(log10(aiddat_imp_avg_ann$docpc_avg_ann), xlab="log10 per-capita physicians", main="per-capita physicians")
hist(logit(aiddat_imp_avg_ann$drinkwat_avg_ann/100), xlab="logit drinking water availability", main="drinking water availability")
hist(aiddat_imp_avg_ann$rol_avg_ann, xlab="rule of law score", main="rule of law")
hist(aiddat_imp_avg_ann$fmeducrat_avg_ann, xlab="female:male education ratio", main="female:male education ratio")

# transforms
aiddat_imp_avg_ann$schmort_avg_ann <- sqrt(aiddat_imp_avg_ann$chmort_avg_ann)
aiddat_imp_avg_ann$ldiar5_avg_ann <- log10(aiddat_imp_avg_ann$diar5_avg_ann)
aiddat_imp_avg_ann$lstunt_avg_ann <- logit(aiddat_imp_avg_ann$stunt_avg_ann/100)

aiddat_imp_avg_ann$laidpc_avg_ann <- log10(aiddat_imp_avg_ann$aidpc_avg_ann)
aiddat_imp_avg_ann$lpov_avg_ann <- logit(aiddat_imp_avg_ann$pov_avg_ann/100)
aiddat_imp_avg_ann$lhlthexppc_avg_ann <- log10(aiddat_imp_avg_ann$hlthexppc_avg_ann)
aiddat_imp_avg_ann$ldocpc_avg_ann <- log10(aiddat_imp_avg_ann$docpc_avg_ann)
aiddat_imp_avg_ann$ldrinkwat_avg_ann <- logit(aiddat_imp_avg_ann$drinkwat_avg_ann/100)

# predictors
pred.aidpc.sub <- which(colnames(aiddat_imp_avg_ann)=='laidpc_avg_ann')
pred.lpov.sub <- which(colnames(aiddat_imp_avg_ann)=='lpov_avg_ann')
pred.hlthexp.sub <- which(colnames(aiddat_imp_avg_ann)=='lhlthexppc_avg_ann')
pred.ldocpc.sub <- which(colnames(aiddat_imp_avg_ann)=='ldocpc_avg_ann')
pred.drinkwat.sub <- which(colnames(aiddat_imp_avg_ann)=='ldrinkwat_avg_ann')
pred.rol.sub <- which(colnames(aiddat_imp_avg_ann)=='rol_avg_ann')
pred.fmeducrat.sub <- which(colnames(aiddat_imp_avg_ann)=='fmeducrat_avg_ann')

## correlation matrix among predictors
pred.cor.mat <- cor(aiddat_imp_avg_ann[,c(pred.aidpc.sub, pred.lpov.sub, pred.hlthexp.sub, pred.ldocpc.sub,
                        pred.drinkwat.sub, pred.rol.sub, pred.fmeducrat.sub)], use="pairwise.complete.obs",
                        method="spearman")
pred.cor.mat[upper.tri(pred.cor.mat, diag=TRUE)] <- NA
pred.cor.mat[,1:6]

predictors.sub <- c(pred.aidpc.sub, pred.lpov.sub, pred.hlthexp.sub, pred.ldocpc.sub,
                    pred.drinkwat.sub, pred.rol.sub, pred.fmeducrat.sub)

predictors.sub
colnames(aiddat_imp_avg_ann[,predictors.sub])

## child mortality response
resp.sub <- which(colnames(aiddat_imp_avg_ann)=='schmort_avg_ann')
resp.sub
colnames(aiddat_imp_avg_ann[,resp.sub])

chmort_brt_fit <- adaptive.gbm.step(aiddat_imp_avg_ann, gbm.x = attr(aiddat_imp_avg_ann, "names")[predictors.sub],
                             gbm.y = attr(aiddat_imp_avg_ann, "names")[resp.sub], 
                             family = "gaussian", tolerance = 0.0001,
                             learning.rate = 0.00001,
                             bag.fraction = 0.75, tree.complexity = 2,
                             n.folds = 5, max.trees = 20000,
                             max.calibration.fits = 8, silent = F,
                             plot.main = FALSE)
summary(chmort_brt_fit)
D2 <- 100 * (chmort_brt_fit$cv.statistics$deviance.mean - chmort_brt_fit$self.statistics$mean.resid) / chmort_brt_fit$cv.statistics$deviance.mean
D2 # % deviance explained
gbm.plot(chmort_brt_fit)

# extract partial dependence for each predictor
# contributions$var is sorted by importance; var.names is the model order
predictor_names <- chmort_brt_fit$var.names
predictor_titles <- c(
  laidpc_avg_ann = "per-capita foreign aid received",
  lpov_avg_ann = "poverty rate",
  lhlthexppc_avg_ann = "per-capita health expenditure",
  ldocpc_avg_ann = "per-capita physicians",
  ldrinkwat_avg_ann = "basic drinking water availability",
  rol_avg_ann = "rule of law score",
  fmeducrat_avg_ann = "female educational attainment"
)
if (!all(predictor_names %in% names(predictor_titles))) {
  stop("missing panel title for BRT predictor: ",
       paste(setdiff(predictor_names, names(predictor_titles)), collapse = ", "),
       call. = FALSE)
}

brt_plot_all <- bind_rows(lapply(seq_along(predictor_names), function(i) {
  d <- as.data.frame(gbm::plot.gbm(
    chmort_brt_fit,
    i.var = i,
    n.trees = chmort_brt_fit$n.trees,
    return.grid = TRUE,
    level.plot = FALSE
  ))
  names(d)[1:2] <- c("x", "y")
  d$variable <- predictor_names[i]
  d$panel_title <- unname(predictor_titles[predictor_names[i]])
  d
}))

brt_y_range <- range(brt_plot_all$y, finite = TRUE)
if (diff(brt_y_range) == 0) {
  brt_y_range <- brt_y_range + c(-0.5, 0.5)
}

# plot
ggplot(brt_plot_all, aes(x = x, y = y)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ panel_title, scales = "free_x") +
  scale_y_continuous(limits = brt_y_range) +
  theme_bw() +
  labs(
    x = NULL,
    y = "sqrt child mortality (partial dependence)"
  )

chmort.brt.CV.cor <- 100 * chmort_brt_fit$cv.statistics$correlation.mean
chmort.brt.CV.cor
chmort.brt.CV.cor.se <- 100 * chmort_brt_fit$cv.statistics$correlation.se
chmort.brt.CV.cor.se
print(c(chmort.brt.CV.cor, chmort.brt.CV.cor.se))


## child diarrhoea response
resp.sub <- which(colnames(aiddat_imp_avg_ann)=='ldiar5_avg_ann')
resp.sub
colnames(aiddat_imp_avg_ann[,resp.sub])

chdiar_brt_fit <- adaptive.gbm.step(aiddat_imp_avg_ann, gbm.x = attr(aiddat_imp_avg_ann, "names")[predictors.sub],
                                    gbm.y = attr(aiddat_imp_avg_ann, "names")[resp.sub], 
                                    family = "gaussian", tolerance = 0.0001,
                                    learning.rate = 0.00001,
                                    bag.fraction = 0.75, tree.complexity = 2,
                                    n.folds = 5, max.trees = 20000,
                                    max.calibration.fits = 8, silent = F,
                                    plot.main = FALSE)
summary(chdiar_brt_fit)
D2 <- 100 * (chdiar_brt_fit$cv.statistics$deviance.mean - chdiar_brt_fit$self.statistics$mean.resid) / chdiar_brt_fit$cv.statistics$deviance.mean
D2 # % deviance explained
gbm.plot(chdiar_brt_fit)

# extract partial dependence for each predictor
# contributions$var is sorted by importance; var.names is the model order
predictor_names <- chdiar_brt_fit$var.names
predictor_titles <- c(
  laidpc_avg_ann = "per-capita foreign aid received",
  lpov_avg_ann = "poverty rate",
  lhlthexppc_avg_ann = "per-capita health expenditure",
  ldocpc_avg_ann = "per-capita physicians",
  ldrinkwat_avg_ann = "basic drinking water availability",
  rol_avg_ann = "rule of law score",
  fmeducrat_avg_ann = "female educational attainment"
)
if (!all(predictor_names %in% names(predictor_titles))) {
  stop("missing panel title for BRT predictor: ",
       paste(setdiff(predictor_names, names(predictor_titles)), collapse = ", "),
       call. = FALSE)
}

brt_plot_all <- bind_rows(lapply(seq_along(predictor_names), function(i) {
  d <- as.data.frame(gbm::plot.gbm(
    chdiar_brt_fit,
    i.var = i,
    n.trees = chdiar_brt_fit$n.trees,
    return.grid = TRUE,
    level.plot = FALSE
  ))
  names(d)[1:2] <- c("x", "y")
  d$variable <- predictor_names[i]
  d$panel_title <- unname(predictor_titles[predictor_names[i]])
  d
}))

brt_y_range <- range(brt_plot_all$y, finite = TRUE)
if (diff(brt_y_range) == 0) {
  brt_y_range <- brt_y_range + c(-0.5, 0.5)
}

# plot
ggplot(brt_plot_all, aes(x = x, y = y)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ panel_title, scales = "free_x") +
  scale_y_continuous(limits = brt_y_range) +
  theme_bw() +
  labs(
    x = NULL,
    y = "log10 per-capita child diarrhoea (partial dependence)"
  )

chdiar.brt.CV.cor <- 100 * chdiar_brt_fit$cv.statistics$correlation.mean
chdiar.brt.CV.cor
chdiar.brt.CV.cor.se <- 100 * chdiar_brt_fit$cv.statistics$correlation.se
chdiar.brt.CV.cor.se
print(c(chdiar.brt.CV.cor, chdiar.brt.CV.cor.se))


## child stunting response
resp.sub <- which(colnames(aiddat_imp_avg_ann)=='lstunt_avg_ann')
resp.sub
colnames(aiddat_imp_avg_ann[,resp.sub])

chstunt_brt_fit <- adaptive.gbm.step(aiddat_imp_avg_ann, gbm.x = attr(aiddat_imp_avg_ann, "names")[predictors.sub],
                                    gbm.y = attr(aiddat_imp_avg_ann, "names")[resp.sub], 
                                    family = "gaussian", tolerance = 0.0001,
                                    learning.rate = 0.00001,
                                    bag.fraction = 0.75, tree.complexity = 2,
                                    n.folds = 5, max.trees = 20000,
                                    max.calibration.fits = 8, silent = F,
                                    plot.main = FALSE)
summary(chstunt_brt_fit)
D2 <- 100 * (chstunt_brt_fit$cv.statistics$deviance.mean - chstunt_brt_fit$self.statistics$mean.resid) / chstunt_brt_fit$cv.statistics$deviance.mean
D2 # % deviance explained
gbm.plot(chstunt_brt_fit)

# extract partial dependence for each predictor
# contributions$var is sorted by importance; var.names is the model order
predictor_names <- chstunt_brt_fit$var.names
predictor_titles <- c(
  laidpc_avg_ann = "per-capita foreign aid received",
  lpov_avg_ann = "poverty rate",
  lhlthexppc_avg_ann = "per-capita health expenditure",
  ldocpc_avg_ann = "per-capita physicians",
  ldrinkwat_avg_ann = "basic drinking water availability",
  rol_avg_ann = "rule of law score",
  fmeducrat_avg_ann = "female educational attainment"
)
if (!all(predictor_names %in% names(predictor_titles))) {
  stop("missing panel title for BRT predictor: ",
       paste(setdiff(predictor_names, names(predictor_titles)), collapse = ", "),
       call. = FALSE)
}

brt_plot_all <- bind_rows(lapply(seq_along(predictor_names), function(i) {
  d <- as.data.frame(gbm::plot.gbm(
    chstunt_brt_fit,
    i.var = i,
    n.trees = chstunt_brt_fit$n.trees,
    return.grid = TRUE,
    level.plot = FALSE
  ))
  names(d)[1:2] <- c("x", "y")
  d$variable <- predictor_names[i]
  d$panel_title <- unname(predictor_titles[predictor_names[i]])
  d
}))

brt_y_range <- range(brt_plot_all$y, finite = TRUE)
if (diff(brt_y_range) == 0) {
  brt_y_range <- brt_y_range + c(-0.5, 0.5)
}

# plot
ggplot(brt_plot_all, aes(x = x, y = y)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ panel_title, scales = "free_x") +
  scale_y_continuous(limits = brt_y_range) +
  theme_bw() +
  labs(
    x = NULL,
    y = "logit child stunting (partial dependence)"
  )

chstunt.brt.CV.cor <- 100 * chstunt_brt_fit$cv.statistics$correlation.mean
chstunt.brt.CV.cor
chstunt.brt.CV.cor.se <- 100 * chstunt_brt_fit$cv.statistics$correlation.se
chstunt.brt.CV.cor.se
print(c(chstunt.brt.CV.cor, chstunt.brt.CV.cor.se))


################################################################################
## distribution-aware, continent-stratified resampled BRTs
################################################################################

if (!requireNamespace("countrycode", quietly = TRUE)) {
  stop(
    "countrycode package required for continent-stratified BRT resampling",
    call. = FALSE
  )
}

# each specification refers to annual country mean and SD columns in aiddat_imp_avg_ann
# simulation occurs on raw scale and then transformed to scale used by deterministic BRTs
resampled_brt_specs <- list(
  lognormal = list(
    mean = c(
      diar5 = "diar5_avg_ann",
      aidpc = "aidpc_avg_ann",
      hlthexppc = "hlthexppc_avg_ann",
      docpc = "docpc_avg_ann"
    ),
    sd = c(
      diar5 = "diar5_sd_ann",
      aidpc = "aidpc_sd_ann",
      hlthexppc = "hlthexppc_sd_ann",
      docpc = "docpc_sd_ann"
    )
  ),
  beta = list(
    mean = c(
      stunt = "stunt_avg_ann",
      pov = "pov_avg_ann",
      drinkwat = "drinkwat_avg_ann"
    ),
    sd = c(
      stunt = "stunt_sd_ann",
      pov = "pov_sd_ann",
      drinkwat = "drinkwat_sd_ann"
    )
  ),
  normal = list(
    mean = c(
      rol = "rol_avg_ann",
      fmeducrat = "fmeducrat_avg_ann"
    ),
    sd = c(
      rol = "rol_sd_ann",
      fmeducrat = "femeducrat_sd_ann"
    )
  ),
  sqrt = list(
    mean = c(chmort = "chmort_avg_ann"),
    sd = c(chmort = "chmort_sd_ann")
  )
)

resampled_brt_predictors <- c(
  "laidpc_avg_ann",
  "lpov_avg_ann",
  "lhlthexppc_avg_ann",
  "ldocpc_avg_ann",
  "ldrinkwat_avg_ann",
  "rol_avg_ann",
  "fmeducrat_avg_ann"
)
resampled_brt_predictor_titles <- c(
  laidpc_avg_ann = "per-capita foreign aid received",
  lpov_avg_ann = "poverty rate",
  lhlthexppc_avg_ann = "per-capita health expenditure",
  ldocpc_avg_ann = "per-capita physicians",
  ldrinkwat_avg_ann = "basic drinking water availability",
  rol_avg_ann = "rule of law score",
  fmeducrat_avg_ann = "female:male education ratio"
)

resampled_brt_transform <- function(data, variable, distribution) {
  mean_col <- resampled_brt_specs[[distribution]]$mean[[variable]]
  sd_col <- resampled_brt_specs[[distribution]]$sd[[variable]]
  mean_value <- as.numeric(data[[mean_col]])
  sd_value <- as.numeric(data[[sd_col]])
  sd_value[!is.finite(sd_value) | sd_value < 0] <- 0

  if (distribution == "lognormal") {
    mean_value <- pmax(mean_value, .Machine$double.eps)
    coefficient <- sd_value / mean_value
    log_variance <- log1p(coefficient^2)
    log_mean <- log(mean_value) - 0.5 * log_variance
    return(log10(rlnorm(
      length(mean_value),
      meanlog = log_mean,
      sdlog = sqrt(log_variance)
    )))
  }

  if (distribution == "beta") {
    probability <- pmin(
      pmax(mean_value / 100, 1e-06),
      1 - 1e-06
    )
    variance <- (sd_value / 100)^2
    maximum_variance <- probability * (1 - probability)
    valid_beta <- variance > 0 & variance < maximum_variance
    alpha <- probability * ((maximum_variance / pmax(variance, 1e-12)) - 1)
    beta <- (1 - probability) *
      ((maximum_variance / pmax(variance, 1e-12)) - 1)
    simulated_probability <- probability
    simulated_probability[valid_beta] <- rbeta(
      sum(valid_beta),
      shape1 = alpha[valid_beta],
      shape2 = beta[valid_beta]
    )
    return(qlogis(pmin(pmax(simulated_probability, 1e-06), 1 - 1e-06)))
  }

  if (distribution == "normal") {
    return(rnorm(length(mean_value), mean_value, sd_value))
  }

  if (distribution == "sqrt") {
    sqrt_mean <- sqrt(pmax(mean_value, 0))
    sqrt_sd <- sd_value / pmax(2 * sqrt_mean, .Machine$double.eps)
    return(pmax(rnorm(length(sqrt_mean), sqrt_mean, sqrt_sd), 0))
  }

  stop("unknown resampling distribution: ", distribution, call. = FALSE)
}

resampled_brt_summary <- function(result) {
  successful <- is.finite(result$iterations$cv_correlation)
  if (!any(successful)) {
    stop(
      "all resampled BRT fits failed for ",
      result$response_label,
      ": ",
      paste(
        unique(stats::na.omit(result$iterations$model_error)),
        collapse = "; "
      ),
      call. = FALSE
    )
  }
  interval <- function(x) {
    x <- x[is.finite(x)]
    c(
      lower = unname(stats::quantile(x, 0.025)),
      median = stats::median(x),
      upper = unname(stats::quantile(x, 0.975))
    )
  }
  influence <- t(vapply(
    resampled_brt_predictors,
    function(variable) {
      interval(result$influence[successful, variable])
    },
    numeric(3)
  ))
  influence <- data.frame(
    variable = rownames(influence),
    influence,
    row.names = NULL,
    check.names = FALSE
  )
  influence <- influence[
    order(influence$median, decreasing = TRUE),
  ]
  list(
    successful_n = sum(successful),
    cv_correlation = interval(result$iterations$cv_correlation),
    cv_correlation_se = interval(result$iterations$cv_correlation_se),
    relative_influence = influence
  )
}

run_resampled_brt <- function(
    data,
    response_label,
    response_variable,
    response_distribution,
    n_resamples = 100L,
    seed = 12062026L,
    grid_points = 80L
) {
  required_columns <- unique(c(
    "ISO3",
    unname(unlist(lapply(
      resampled_brt_specs,
      function(spec) c(spec$mean, spec$sd)
    )))
  ))
  missing_columns <- setdiff(required_columns, names(data))
  if (length(missing_columns) > 0L) {
    stop(
      "missing BRT resampling columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }

  required_mean_columns <- unique(unname(unlist(lapply(
    resampled_brt_specs,
    function(spec) spec$mean
  ))))
  model_data <- data[
    apply(
      data[, required_mean_columns, drop = FALSE],
      1L,
      function(row) all(is.finite(as.numeric(row)))
    ),
    ,
    drop = FALSE
  ]
  model_data$continent <- countrycode::countrycode(
    model_data$ISO3,
    origin = "iso3c",
    destination = "continent",
    custom_match = c(SRM = "Americas", XKX = "Europe"),
    warn = TRUE
  )
  missing_continents <- unique(model_data$ISO3[is.na(model_data$continent)])
  if (length(missing_continents) > 0L) {
    stop(
      "no continent assignment for: ",
      paste(missing_continents, collapse = ", "),
      call. = FALSE
    )
  }
  continent_rows <- split(
    seq_len(nrow(model_data)),
    model_data$continent
  )
  if (length(continent_rows) < 2L) {
    stop("≥ 2 continents required for resampling", call. = FALSE)
  }

  iterations <- data.frame(
    iteration = seq_len(n_resamples),
    cv_correlation = NA_real_,
    cv_correlation_se = NA_real_,
    n_trees = NA_integer_,
    model_error = NA_character_,
    stringsAsFactors = FALSE
  )
  influence <- matrix(
    NA_real_,
    nrow = n_resamples,
    ncol = length(resampled_brt_predictors),
    dimnames = list(NULL, resampled_brt_predictors)
  )
  partial_x <- array(
    NA_real_,
    dim = c(grid_points, length(resampled_brt_predictors), n_resamples),
    dimnames = list(NULL, resampled_brt_predictors, NULL)
  )
  partial_y <- partial_x
  progress <- utils::txtProgressBar(
    min = 0,
    max = n_resamples,
    style = 3
  )
  on.exit(close(progress), add = TRUE)
  message(
    "running resampled ",
    response_label,
    " BRTs (",
    n_resamples,
    " iterations)"
  )

  for (iteration in seq_len(n_resamples)) {
    set.seed(seed + iteration)
    resampled_rows <- unlist(
      lapply(
        continent_rows,
        function(rows) sample(rows, size = length(rows), replace = TRUE)
      ),
      use.names = FALSE
    )
    resample <- model_data[resampled_rows, , drop = FALSE]

    resample$laidpc_avg_ann <- resampled_brt_transform(
      resample,
      "aidpc",
      "lognormal"
    )
    resample$lpov_avg_ann <- resampled_brt_transform(
      resample,
      "pov",
      "beta"
    )
    resample$lhlthexppc_avg_ann <- resampled_brt_transform(
      resample,
      "hlthexppc",
      "lognormal"
    )
    resample$ldocpc_avg_ann <- resampled_brt_transform(
      resample,
      "docpc",
      "lognormal"
    )
    resample$ldrinkwat_avg_ann <- resampled_brt_transform(
      resample,
      "drinkwat",
      "beta"
    )
    resample$rol_avg_ann <- resampled_brt_transform(
      resample,
      "rol",
      "normal"
    )
    resample$fmeducrat_avg_ann <- resampled_brt_transform(
      resample,
      "fmeducrat",
      "normal"
    )
    resample[[response_label]] <- resampled_brt_transform(
      resample,
      response_variable,
      response_distribution
    )

    brt_fit <- tryCatch(
      adaptive.gbm.step(
        resample,
        gbm.x = resampled_brt_predictors,
        gbm.y = response_label,
        family = "gaussian",
        tolerance = 0.0001,
        learning.rate = 0.00001,
        bag.fraction = 0.75,
        tree.complexity = 2,
        n.folds = 5,
        max.trees = 10000,
        max.calibration.fits = 4,
        .adaptive.target.min = 300L,
        silent = TRUE,
        plot.main = FALSE,
        plot.folds = FALSE
      ),
      error = function(error) error
    )
    if (inherits(brt_fit, "error")) {
      iterations$model_error[iteration] <- conditionMessage(brt_fit)
      utils::setTxtProgressBar(progress, iteration)
      next
    }

    iterations$cv_correlation[iteration] <-
      brt_fit$cv.statistics$correlation.mean
    iterations$cv_correlation_se[iteration] <-
      brt_fit$cv.statistics$correlation.se
    iterations$n_trees[iteration] <- brt_fit$n.trees
    brt_summary <- summary(brt_fit, plotit = FALSE)
    influence[iteration, brt_summary$var] <- brt_summary$rel.inf

    for (predictor_index in seq_along(resampled_brt_predictors)) {
      partial_grid <- as.data.frame(gbm::plot.gbm(
        brt_fit,
        i.var = predictor_index,
        continuous.resolution = grid_points,
        return.grid = TRUE,
        level.plot = FALSE
      ))
      partial_x[, predictor_index, iteration] <- partial_grid[[1L]]
      partial_y[, predictor_index, iteration] <- partial_grid[[2L]]
    }
    utils::setTxtProgressBar(progress, iteration)
  }

  result <- list(
    response_label = response_label,
    response_distribution = response_distribution,
    iterations = iterations,
    influence = influence,
    partial_x = partial_x,
    partial_y = partial_y,
    predictor_titles = resampled_brt_predictor_titles
  )
  result$summary <- resampled_brt_summary(result)
  result
}

resampled_brt_mortality <- run_resampled_brt(
  aiddat_imp_avg_ann,
  response_label = "schmort_avg_ann",
  response_variable = "chmort",
  response_distribution = "sqrt",
  seed = 12062026L
)
resampled_brt_diarrhoea <- run_resampled_brt(
  aiddat_imp_avg_ann,
  response_label = "ldiar5_avg_ann",
  response_variable = "diar5",
  response_distribution = "lognormal",
  seed = 12072026L
)
resampled_brt_stunting <- run_resampled_brt(
  aiddat_imp_avg_ann,
  response_label = "lstunt_avg_ann",
  response_variable = "stunt",
  response_distribution = "beta",
  seed = 12082026L
)

cat("\nresampled mortality BRT summary:\n")
print(resampled_brt_mortality$summary)
cat("\nresampled diarrhoea BRT summary:\n")
print(resampled_brt_diarrhoea$summary)
cat("\nresampled stunting BRT summary:\n")
print(resampled_brt_stunting$summary)


## plots and cross-validation summaries for the resampled BRTs
resampled_brt_influence_data <- function(result) {
  successful <- is.finite(result$iterations$cv_correlation)
  if (!any(successful)) {
    stop(
      "no successful resampled BRT fits available for influence plotting",
      call. = FALSE
    )
  }
  influence <- result$influence[successful, , drop = FALSE]
  do.call(
    rbind,
    lapply(colnames(influence), function(predictor) {
      values <- influence[, predictor]
      values <- values[is.finite(values)]
      data.frame(
        predictor = predictor,
        lower = unname(stats::quantile(values, 0.025)),
        median = stats::median(values),
        upper = unname(stats::quantile(values, 0.975)),
        stringsAsFactors = FALSE
      )
    })
  )
}

resampled_brt_partial_data <- function(result, grid_points = 80L) {
  successful <- which(is.finite(result$iterations$cv_correlation))
  if (length(successful) == 0L) {
    stop(
      "no successful resampled BRT fits available for partial plotting",
      call. = FALSE
    )
  }

  do.call(
    rbind,
    lapply(seq_along(resampled_brt_predictors), function(predictor_index) {
      predictor <- resampled_brt_predictors[predictor_index]
      x_values <- result$partial_x[, predictor_index, successful, drop = FALSE]
      y_values <- result$partial_y[, predictor_index, successful, drop = FALSE]
      x_min <- apply(x_values, 3L, min, na.rm = TRUE)
      x_max <- apply(x_values, 3L, max, na.rm = TRUE)
      common_min <- max(x_min[is.finite(x_min)])
      common_max <- min(x_max[is.finite(x_max)])

      if (!is.finite(common_min) ||
          !is.finite(common_max) ||
          common_min >= common_max) {
        all_x <- as.numeric(x_values)
        common_min <- min(all_x[is.finite(all_x)])
        common_max <- max(all_x[is.finite(all_x)])
      }
      grid <- seq(common_min, common_max, length.out = grid_points)
      curves <- vapply(
        seq_along(successful),
        function(iteration_index) {
          x <- x_values[, , iteration_index]
          y <- y_values[, , iteration_index]
          keep <- is.finite(x) & is.finite(y)
          if (sum(keep) < 2L) {
            return(rep(NA_real_, grid_points))
          }
          x <- x[keep]
          y <- y[keep]
          ordering <- order(x)
          x <- x[ordering]
          y <- y[ordering]
          keep <- !duplicated(x)
          approx(
            x[keep],
            y[keep],
            xout = grid,
            ties = mean,
            rule = 1
          )$y
        },
        numeric(grid_points)
      )
      intervals <- apply(
        curves,
        1L,
        function(values) {
          stats::quantile(
            values,
            probs = c(0.025, 0.5, 0.975),
            na.rm = TRUE,
            names = FALSE
          )
        }
      )
      data.frame(
        predictor = predictor,
        x = grid,
        lower = intervals[1L, ],
        median = intervals[2L, ],
        upper = intervals[3L, ],
        stringsAsFactors = FALSE
      )
    })
  )
}

resampled_brt_make_plots <- function(result) {
  influence_data <- resampled_brt_influence_data(result)
  influence_order <- influence_data$predictor[
    order(influence_data$median, decreasing = TRUE)
  ]
  influence_data$predictor <- factor(
    influence_data$predictor,
    levels = rev(influence_order)
  )

  influence_plot <- ggplot(
    influence_data,
    aes(x = predictor, y = median)
  ) +
    geom_col(fill = "#4472C4") +
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      width = 0.2
    ) +
    coord_flip() +
    scale_x_discrete(
      labels = result$predictor_titles
    ) +
    labs(
      x = NULL,
      y = "relative influence (%)",
      title = paste("resampled BRT relative influence:", result$response_label)
    ) +
    theme_minimal()

  partial_data <- resampled_brt_partial_data(result)
  partial_plot <- ggplot(
    partial_data,
    aes(x = x, y = median)
  ) +
    geom_ribbon(
      aes(ymin = lower, ymax = upper),
      fill = "#9DC3E6",
      alpha = 0.5
    ) +
    geom_line(colour = "#1F4E79", linewidth = 0.7) +
    facet_wrap(
      ~ predictor,
      scales = "free_x",
      labeller = ggplot2::as_labeller(result$predictor_titles)
    ) +
    labs(
      x = "transformed predictor value",
      y = paste(result$response_label, "partial effect"),
      title = paste(
        "resampled BRT partial relationships:",
        result$response_label
      ),
      subtitle = "line: median; ribbon: 95% resampled interval"
    ) +
    theme_minimal()

  list(
    influence_data = influence_data,
    influence_plot = influence_plot,
    partial_data = partial_data,
    partial_plot = partial_plot
  )
}

resampled_brt_mortality_plots <- resampled_brt_make_plots(
  resampled_brt_mortality
)
resampled_brt_diarrhoea_plots <- resampled_brt_make_plots(
  resampled_brt_diarrhoea
)
resampled_brt_stunting_plots <- resampled_brt_make_plots(
  resampled_brt_stunting
)

print(resampled_brt_mortality_plots$influence_plot)
print(resampled_brt_mortality_plots$partial_plot)
print(resampled_brt_diarrhoea_plots$influence_plot)
print(resampled_brt_diarrhoea_plots$partial_plot)
print(resampled_brt_stunting_plots$influence_plot)
print(resampled_brt_stunting_plots$partial_plot)

resampled_brt_cv_table <- do.call(
  rbind,
  lapply(
    c(
      "child mortality",
      "child diarrhoea",
      "child stunting"
    ),
    function(response) {
      result <- list(
        "child mortality" = resampled_brt_mortality,
        "child diarrhoea" = resampled_brt_diarrhoea,
        "child stunting" = resampled_brt_stunting
      )[[response]]
      cv <- result$summary$cv_correlation
      data.frame(
        response = response,
        `%CV` = 100 * cv[["median"]],
        `95% lower` = 100 * cv[["lower"]],
        `95% upper` = 100 * cv[["upper"]],
        successful_n = result$summary$successful_n,
        row.names = NULL,
        check.names = FALSE
      )
    }
  )
)

cat("\nresampled BRT cross-validation correlation (%CV) table:\n")
print(resampled_brt_cv_table, row.names = FALSE)


################################################################################
## autoregressive GAMs: vary only foreign-aid lag
################################################################################

updated_aid_gam_lag_max <- 10L
updated_aid_gam_data <- aiddat_upd_pop_imputed_mean[
  ,
  c(
    "ISO3",
    "year",
    "child_mort",
    "diar_prev_5",
    "jme_stunting",
    "for_aidpc",
    "pip_poverty_headcount_3usd_pct",
    "hlthexppc",
    "wdi_physicians_per_1000",
    "drinkwat",
    "wgi_rule_of_law",
    "undp_female_male_mys_ratio"
  ),
  drop = FALSE
]
updated_aid_gam_data <- updated_aid_gam_data[
  order(updated_aid_gam_data$ISO3, updated_aid_gam_data$year),
  ,
  drop = FALSE
]

updated_aid_gam_data$schmort <- sqrt(
  pmax(updated_aid_gam_data$child_mort, 0)
)
updated_aid_gam_data$ldiar5 <- log10(
  pmax(updated_aid_gam_data$diar_prev_5, .Machine$double.eps)
)
updated_aid_gam_data$lstunt <- qlogis(
  pmin(
    pmax(updated_aid_gam_data$jme_stunting / 100, 1e-06),
    1 - 1e-06
  )
)

updated_aid_gam_data$z_laidpc <- z_score(
  log10(pmax(updated_aid_gam_data$for_aidpc, .Machine$double.eps))
)
updated_aid_gam_data$z_lpov <- z_score(
  qlogis(
    pmin(
      pmax(
        updated_aid_gam_data$pip_poverty_headcount_3usd_pct / 100,
        1e-06
      ),
      1 - 1e-06
    )
  )
)
updated_aid_gam_data$z_lhlthexppc <- z_score(
  log10(pmax(updated_aid_gam_data$hlthexppc, .Machine$double.eps))
)
updated_aid_gam_data$z_ldocpc <- z_score(
  log10(
    pmax(
      updated_aid_gam_data$wdi_physicians_per_1000,
      .Machine$double.eps
    )
  )
)
updated_aid_gam_data$z_ldrinkwat <- z_score(
  qlogis(
    pmin(
      pmax(updated_aid_gam_data$drinkwat / 100, 1e-06),
      1 - 1e-06
    )
  )
)
updated_aid_gam_data$z_rol <- z_score(
  updated_aid_gam_data$wgi_rule_of_law
)
updated_aid_gam_data$z_fmeducrat <- z_score(
  updated_aid_gam_data$undp_female_male_mys_ratio
)

updated_aid_gam_predictor_transforms <- c(
  aidpc = "z_laidpc",
  pov = "z_lpov",
  hlthexppc = "z_lhlthexppc",
  docpc = "z_ldocpc",
  drinkwat = "z_ldrinkwat",
  rol = "z_rol",
  fmeducrat = "z_fmeducrat"
)

for (transformed in unname(updated_aid_gam_predictor_transforms)) {
  for (lag in 0:updated_aid_gam_lag_max) {
    updated_aid_gam_data[[paste0(transformed, "_lag", lag)]] <-
      ave(
        updated_aid_gam_data[[transformed]],
        updated_aid_gam_data$ISO3,
        FUN = function(values) {
          if (lag == 0L) values else dplyr::lag(values, lag)
        }
      )
  }
}

fit_updated_aid_lag_gams <- function(
    data,
    response,
    aid_lags = 0:updated_aid_gam_lag_max,
    k = 6L
) {
  models <- vector("list", length(aid_lags))
  names(models) <- paste0("aid_lag_", aid_lags)
  results <- vector("list", length(aid_lags))

  for (i in seq_along(aid_lags)) {
    aid_lag <- aid_lags[i]
    aid_predictor <- paste0(
      updated_aid_gam_predictor_transforms[["aidpc"]],
      "_lag",
      aid_lag
    )
    other_predictors <- paste0(
      unname(updated_aid_gam_predictor_transforms)[-1],
      "_lag0"
    )
    predictors <- c(aid_predictor, other_predictors)
    model_data <- data[
      complete.cases(data[, c(response, predictors), drop = FALSE]),
      c("ISO3", "year", response, predictors),
      drop = FALSE
    ]
    model_data$country <- factor(model_data$ISO3)
    model_data$year_c <- as.numeric(scale(model_data$year))
    model_data <- model_data[order(model_data$country, model_data$year), ]

    if (nrow(model_data) < 20L ||
        nlevels(model_data$country) < 2L) {
      stop(
        "insufficient data for updated autoregressive GAM: ",
        response,
        " at aid lag ",
        aid_lag,
        call. = FALSE
      )
    }

    formula <- as.formula(paste(
      response,
      "~",
      paste(
        c(
          paste0("s(", predictors, ", k = ", k, ")"),
          paste0("s(year_c, k = ", k, ")"),
          "s(country, bs = 're')"
        ),
        collapse = " + "
      )
    ))
    initial_fit <- mgcv::bam(
      formula,
      data = model_data,
      method = "fREML",
      discrete = TRUE
    )
    rho <- estimate_panel_rho(model_data, residuals(initial_fit))
    final_fit <- mgcv::bam(
      formula,
      data = model_data,
      method = "fREML",
      discrete = TRUE,
      rho = rho,
      AR.start = !duplicated(model_data$country)
    )

    models[[i]] <- final_fit
    results[[i]] <- data.frame(
      response = response,
      aid_lag = aid_lag,
      other_predictor_lag = 0L,
      n = nrow(model_data),
      countries = nlevels(model_data$country),
      rho = rho,
      AIC = AIC(final_fit),
      deviance_explained = summary(final_fit)$dev.expl,
      row.names = NULL
    )
  }

  list(
    models = models,
    results = dplyr::bind_rows(results)
  )
}

updated_child_mortality_aid_lag_gams <- fit_updated_aid_lag_gams(
  updated_aid_gam_data,
  response = "schmort"
)
updated_child_diarrhoea_aid_lag_gams <- fit_updated_aid_lag_gams(
  updated_aid_gam_data,
  response = "ldiar5"
)
updated_child_stunting_aid_lag_gams <- fit_updated_aid_lag_gams(
  updated_aid_gam_data,
  response = "lstunt"
)

updated_aid_lag_gam_results <- dplyr::bind_rows(
  updated_child_mortality_aid_lag_gams$results,
  updated_child_diarrhoea_aid_lag_gams$results,
  updated_child_stunting_aid_lag_gams$results
)
updated_aid_lag_gam_results$delta_AIC <- ave(
  updated_aid_lag_gam_results$AIC,
  updated_aid_lag_gam_results$response,
  FUN = function(values) values - min(values)
)

updated_selected_aid_lag_gam_results <- updated_aid_lag_gam_results[
  ave(
    updated_aid_lag_gam_results$AIC,
    updated_aid_lag_gam_results$response,
    FUN = function(values) values == min(values)
  ) == 1,
  ,
  drop = FALSE
]
cat("\nbest updated-panel foreign-aid-only lag by response:\n")
print(updated_selected_aid_lag_gam_results)

updated_aid_lag_gam_plot <- ggplot(
  updated_aid_lag_gam_results,
  aes(x = aid_lag, y = delta_AIC, colour = response)
) +
  geom_line() +
  geom_point() +
  scale_x_continuous(breaks = 0:updated_aid_gam_lag_max) +
  theme_bw() +
  labs(
    x = "foreign-aid lag (years)",
    y = "ΔAIC",
    colour = "response",
    title = "updated-panel GAM comparison with foreign-aid lag only",
    subtitle = paste(
      "all other predictors fixed at lag 0;",
      "responses and predictors transformed before modelling"
    )
  )
print(updated_aid_lag_gam_plot)

extract_updated_aid_gam_partials <- function(
    fit_set,
    data,
    response,
    response_title,
    grid_n = 100L
) {
  best_row <- which.min(fit_set$results$AIC)
  selected <- fit_set$results[best_row, , drop = FALSE]
  model <- fit_set$models[[best_row]]
  aid_predictor <- paste0(
    updated_aid_gam_predictor_transforms[["aidpc"]],
    "_lag",
    selected$aid_lag
  )
  other_predictors <- paste0(
    unname(updated_aid_gam_predictor_transforms)[-1],
    "_lag0"
  )
  predictors <- c(aid_predictor, other_predictors)
  model_data <- data[
    complete.cases(data[, c(response, predictors), drop = FALSE]),
    c("ISO3", "year", response, predictors),
    drop = FALSE
  ]
  model_data$country <- factor(model_data$ISO3)
  model_data$year_c <- as.numeric(scale(model_data$year))

  partials <- lapply(predictors, function(predictor) {
    newdata <- as.data.frame(
      setNames(
        lapply(c(predictors, "year_c", "country"), function(variable) {
          rep(NA_real_, grid_n)
        }),
        c(predictors, "year_c", "country")
      )
    )
    for (other_predictor in predictors) {
      newdata[[other_predictor]] <- median(
        model_data[[other_predictor]],
        na.rm = TRUE
      )
    }
    newdata[[predictor]] <- seq(
      min(model_data[[predictor]], na.rm = TRUE),
      max(model_data[[predictor]], na.rm = TRUE),
      length.out = grid_n
    )
    newdata$year_c <- 0
    newdata$country <- factor(
      rep(levels(model_data$country)[1L], grid_n),
      levels = levels(model_data$country)
    )

    term <- paste0("s(", predictor, ")")
    prediction <- predict(
      model,
      newdata = newdata,
      type = "terms",
      terms = term,
      se.fit = TRUE
    )
    data.frame(
      predictor = predictor,
      x = newdata[[predictor]],
      fit = as.numeric(prediction$fit[, 1L]),
      se = as.numeric(prediction$se.fit[, 1L]),
      response = response,
      response_panel = paste0(
        response_title,
        " (best aid lag = ",
        selected$aid_lag,
        " years)"
      ),
      row.names = NULL
    )
  })

  partials <- dplyr::bind_rows(partials)
  partials$lower <- partials$fit - 1.96 * partials$se
  partials$upper <- partials$fit + 1.96 * partials$se
  partials$panel_title <- unname(c(
    z_laidpc = "foreign aid",
    z_lpov = "poverty rate",
    z_lhlthexppc = "health expenditure",
    z_ldocpc = "physicians per 1000",
    z_ldrinkwat = "drinking water",
    z_rol = "rule of law",
    z_fmeducrat = "female:male education ratio"
  )[sub("_lag[0-9]+$", "", partials$predictor)])
  partials$panel_title[is.na(partials$panel_title)] <-
    partials$predictor[is.na(partials$panel_title)]
  partials
}

updated_aid_gam_partials <- dplyr::bind_rows(
  extract_updated_aid_gam_partials(
    updated_child_mortality_aid_lag_gams,
    updated_aid_gam_data,
    response = "schmort",
    response_title = "child mortality"
  ),
  extract_updated_aid_gam_partials(
    updated_child_diarrhoea_aid_lag_gams,
    updated_aid_gam_data,
    response = "ldiar5",
    response_title = "per-capita child diarrhoea"
  ),
  extract_updated_aid_gam_partials(
    updated_child_stunting_aid_lag_gams,
    updated_aid_gam_data,
    response = "lstunt",
    response_title = "child stunting"
  )
)

updated_aid_gam_results_plot <- ggplot(
  updated_aid_gam_partials,
  aes(x = x, y = fit)
) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.2
  ) +
  geom_line(linewidth = 0.8) +
  facet_grid(
    response_panel ~ panel_title,
    scales = "free",
    space = "fixed"
  ) +
  theme_bw() +
  labs(
    x = "standardised transformed predictor",
    y = "partial contribution to transformed response",
    title = "updated-panel autoregressive GAM results",
    subtitle = paste(
      "conditional on country effects, year trend, and other predictors;",
      "ribbons show 95% confidence intervals"
    )
  )
print(updated_aid_gam_results_plot)

updated_aid_gam_observed_effects <- function(fit_set, data, response) {
  best_row <- which.min(fit_set$results$AIC)
  selected <- fit_set$results[best_row, , drop = FALSE]
  predictors <- c(
    paste0(
      updated_aid_gam_predictor_transforms[["aidpc"]],
      "_lag",
      selected$aid_lag
    ),
    paste0(
      unname(updated_aid_gam_predictor_transforms)[-1],
      "_lag0"
    )
  )
  model_data <- data[
    complete.cases(data[, c(response, predictors), drop = FALSE]),
    c("ISO3", "year", response, predictors),
    drop = FALSE
  ]
  model_data$country <- factor(model_data$ISO3)
  model_data$year_c <- as.numeric(scale(model_data$year))
  term_names <- paste0("s(", predictors, ")")
  term_fit <- predict(
    fit_set$models[[best_row]],
    newdata = model_data,
    type = "terms",
    terms = term_names
  )
  data.frame(
    response = response,
    predictor = predictors,
    observed_effect_sd = vapply(
      seq_along(predictors),
      function(i) sd(term_fit[, term_names[i]], na.rm = TRUE),
      numeric(1)
    ),
    row.names = NULL
  )
}

updated_aid_gam_observed_effects_all <- dplyr::bind_rows(
  updated_aid_gam_observed_effects(
    updated_child_mortality_aid_lag_gams,
    updated_aid_gam_data,
    "schmort"
  ),
  updated_aid_gam_observed_effects(
    updated_child_diarrhoea_aid_lag_gams,
    updated_aid_gam_data,
    "ldiar5"
  ),
  updated_aid_gam_observed_effects(
    updated_child_stunting_aid_lag_gams,
    updated_aid_gam_data,
    "lstunt"
  )
)

updated_aid_gam_variable_ranks <- updated_aid_gam_partials %>%
  dplyr::group_by(response, predictor) %>%
  dplyr::summarise(
    plot_effect_range = diff(range(fit, na.rm = TRUE)),
    plot_effect_sd = sd(fit, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    updated_aid_gam_observed_effects_all,
    by = c("response", "predictor")
  ) %>%
  dplyr::group_by(response) %>%
  dplyr::mutate(
    plot_rank = rank(-plot_effect_range, ties.method = "first"),
    observed_rank = rank(-observed_effect_sd, ties.method = "first")
  ) %>%
  dplyr::ungroup()

cat("\nGAM predictor ranks by response:\n")
print(updated_aid_gam_variable_ranks)

updated_aid_gam_rank_data <- dplyr::bind_rows(
  updated_aid_gam_variable_ranks %>%
    dplyr::transmute(
      response,
      predictor,
      metric = "fitted-effect range",
      value = plot_effect_range,
      error = plot_effect_sd,
      rank_order = plot_rank
    ),
  updated_aid_gam_variable_ranks %>%
    dplyr::transmute(
      response,
      predictor,
      metric = "observed-effect SD",
      value = observed_effect_sd,
      error = observed_effect_sd,
      rank_order = observed_rank
    )
) %>%
  dplyr::group_by(response, predictor) %>%
  dplyr::mutate(predictor_order = min(rank_order, na.rm = TRUE)) %>%
  dplyr::ungroup()

updated_aid_gam_rank_data$predictor_key <- with(
  updated_aid_gam_rank_data,
  paste(response, predictor, sep = "::")
)
updated_aid_gam_rank_data$predictor_key <- factor(
  updated_aid_gam_rank_data$predictor_key,
  levels = updated_aid_gam_rank_data %>%
    dplyr::distinct(response, predictor, predictor_order, predictor_key) %>%
    dplyr::arrange(response, predictor_order, predictor) %>%
    dplyr::pull(predictor_key)
)
updated_aid_gam_rank_labels <- c(
  z_laidpc = "foreign aid",
  z_lpov = "poverty rate",
  z_lhlthexppc = "health expenditure",
  z_ldocpc = "physicians per 1000",
  z_ldrinkwat = "drinking water",
  z_rol = "rule of law",
  z_fmeducrat = "female:male education ratio"
)
updated_aid_gam_rank_x_labels <- function(x) {
  predictor <- sub("^[^:]+::", "", x)
  base <- sub("_lag[0-9]+$", "", predictor)
  labels <- unname(updated_aid_gam_rank_labels[base])
  labels[is.na(labels)] <- predictor[is.na(labels)]
  labels
}
updated_aid_gam_rank_plot <- ggplot(
  updated_aid_gam_rank_data,
  aes(x = predictor_key, y = value, fill = metric)
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_errorbar(
    aes(ymin = pmax(0, value - error), ymax = value + error),
    position = position_dodge(width = 0.8),
    width = 0.2
  ) +
  facet_wrap(
    ~ response,
    scales = "free",
    labeller = ggplot2::as_labeller(c(
      schmort = "child mortality",
      ldiar5 = "per-capita child diarrhoea",
      lstunt = "child stunting"
    ))
  ) +
  scale_x_discrete(labels = updated_aid_gam_rank_x_labels) +
  scale_y_sqrt() +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    )
  ) +
  labs(
    x = NULL,
    y = "GAM effect magnitude (relative contribution)",
    fill = "effect metric",
    title = "GAM predictor ranking by response",
    subtitle = "error bars = smooth-effect variability"
  )
print(updated_aid_gam_rank_plot)

