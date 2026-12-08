##################################################################
## mortality patterns (child; maternal) related to foreign aid ##
##################################################################
## Corey Bradshaw
## 06.12.2026

## libraries
library(boot)
library(dismo)
library(dplyr)
library(gbm)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(mgcv)
library(mice)
library(purrr)
library(stats)

## import raw data
## column key
# ISO3	= country code (ISO 3)
# year	= year
# for_aid	= foreign aid recieved
# child_mort = child under-5 mortality per 1000 live births
# inf_mort = infant mortality per 1000 live births
# neonat_mort	= neonatal mortality per 1000 live births
# mat_mort	= maternal mortality ratio modelled estimate per 100 000 live births
# hlthexppc	= health expenditure per capita
# physp1000	= physicians per 1,000
# hospbedsp1000	= hospital beds per 1,000
# cpi	= corruption perception index
# extr_pov = population in extreme poverty < $3 a day
# handwash = population share with basic hand-washing facilities
# drinkwat = population with basic drinking water
# impr_sanit = population share with improved sanitation facilities
# stunt = stunting prevalence
# waste = wasting prevalence
# ARI_treat	= prevalence of ARI treatment
# wElectr	= population with electricity
# wom_2educ	= women in secondary education
# diar_prev_5	= prevalence of diarrhoea in children < 5 years
# diarr_prev_1 = prevalence of diarrhoea in children < 1 year
# diarr_prev_28d = prevalence of diarrhoea in children < 28 days

setwd("~/Documents/GitHub/aidMort/dat")
aiddat <- read.csv("aiddat.csv", header=T)
head(aiddat)
colnames(aiddat)

# % missingness
recs <- dim(aiddat)[1]
pc_missing <- as.data.frame(round(100 * sapply(aiddat, function(x) sum(is.na(x))) / recs, 2))
pc_missing$column <- rownames(pc_missing)
colnames(pc_missing)[1] <- c("pc_missing")
sub_miss <- which(pc_missing$pc_missing > 50)
pc_missing[sub_miss,]

## average annual values by country
aiddat_avg_ann <- aiddat %>%
  group_by(ISO3) %>%
  summarise(
    n = n(),
    aid_avg_ann = mean(for_aid, na.rm=T),
    child_mort_avg_ann = mean(child_mort, na.rm=T),
    inf_mort_avg_ann = mean(inf_mort, na.rm=T),
    neonat_mort_avg_ann = mean(mat_mort, na.rm=T),
    mat_mort_avg_ann = mean(neonat_mort, na.rm=T),
    diar_prev_5_avg_ann = mean(diar_prev_5, na.rm=T),
    diar_prev_1_avg_ann = mean(diar_prev_1, na.rm=T),
    diar_prev_28d_avg_ann = mean(diar_prev_28d, na.rm=T),
    hlthexppc_avg_ann = mean(hlthexppc, na.rm=T),
    drinkwat_avg_ann = mean(drinkwat, na.rm=T),
    impr_sanit_avg_ann = mean(impr_sanit, na.rm=T),
    wElectr_avg_ann = mean(wElectr, na.rm=T),
  )
head(aiddat_avg_ann)

## mortality outcomes
## plots
range(aiddat_avg_ann$child_mort_avg_ann, na.rm=T)
chmort_aid_plt <- ggplot(aiddat_avg_ann, aes(x = aid_avg_ann, y = child_mort_avg_ann)) +
  geom_point() +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_sqrt() +
  scale_x_log10() +
  labs(x = "avg annual foreign aid received", y = "avg annual child mortality (per 1000 live births)") +
  geom_label_repel(aes(label = ISO3),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=1,
                   max.overlaps = 3) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))

chmort_aid_plt
fit_chmort_aid <- lm(sqrt(child_mort_avg_ann) ~ log10(aid_avg_ann), data = aiddat_avg_ann)
summary(fit_chmort_aid)

infmort_aid_plt <- ggplot(aiddat_avg_ann, aes(x = aid_avg_ann, y = inf_mort_avg_ann)) +
  geom_point() +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_sqrt() +
  scale_x_log10() +
  labs(x = "avg annual foreign aid received", y = "avg annual infant mortality (per 1000 live births)") +
  geom_label_repel(aes(label = ISO3),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=1,
                   max.overlaps = 3) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))

infmort_aid_plt
fit_infmort_aid <- lm(sqrt(inf_mort_avg_ann) ~ log10(aid_avg_ann), data = aiddat_avg_ann)
summary(fit_infmort_aid)

neonatmort_aid_plt <- ggplot(aiddat_avg_ann, aes(x = aid_avg_ann, y = neonat_mort_avg_ann)) +
  geom_point() +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_sqrt() +
  scale_x_log10() +
  labs(x = "avg annual foreign aid received", y = "avg annual neonate mortality (per 1000 live births)") +
  geom_label_repel(aes(label = ISO3),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=1,
                   max.overlaps = 3) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))

neonatmort_aid_plt
fit_neonatmort_aid <- lm(sqrt(neonat_mort_avg_ann) ~ log10(aid_avg_ann), data = aiddat_avg_ann)
summary(fit_neonatmort_aid)

matmort_aid_plt <- ggplot(aiddat_avg_ann, aes(x = aid_avg_ann, y = mat_mort_avg_ann)) +
  geom_point() +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_sqrt() +
  scale_x_log10() +
  labs(x = "avg annual foreign aid received", y = "avg annual maternal mortality ratio / 100,000 live births") +
  geom_label_repel(aes(label = ISO3),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=1,
                   max.overlaps = 3) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))

matmort_aid_plt
fit_matmort_aid <- lm(sqrt(mat_mort_avg_ann) ~ log10(aid_avg_ann), data = aiddat_avg_ann)
summary(fit_matmort_aid)

ggarrange(chmort_aid_plt, infmort_aid_plt, 
          neonatmort_aid_plt, matmort_aid_plt, ncol=2, nrow=2)


## mortality categories highly correlated
ch_mort_sub <- which(colnames(aiddat_avg_ann) == 'child_mort_avg_ann')
inf_mort_sub <- which(colnames(aiddat_avg_ann) == 'inf_mort_avg_ann')
neonat_mort_sub <- which(colnames(aiddat_avg_ann) == 'neonat_mort_avg_ann')
mat_mort_sub <- which(colnames(aiddat_avg_ann) == 'mat_mort_avg_ann')
mort_sub_vec <- c(ch_mort_sub,inf_mort_sub,neonat_mort_sub,mat_mort_sub)

mort_cor_mat <- cor(na.omit(as.matrix(aiddat_avg_ann[,mort_sub_vec])), method = 'spearman')
mort_cor_mat[upper.tri(mort_cor_mat)] <- NA
diag(mort_cor_mat) <- NA
mort_cor_mat[,1:3]



## diarrhoea outcomes (expressed as total N, so need to transform to per-capita)
head(aiddat)
range(aiddat_avg_ann$diar_prev_28d_avg_ann, na.rm=T)
range(aiddat$year, na.rm=T)

# import population data 
# https://population.un.org/wpp/downloads?folder=Standard%20Projections&group=Most%20used
pop <- read.csv("pop.csv", header=T)
head(pop)

# merge
aiddat_pop <- merge(aiddat, pop, by = c("ISO3", "year"), all.x = TRUE)
head(aiddat_pop)

# calculate per-capita diarrhoea scores
aiddat_pop$diar_prev_5_pc <- aiddat_pop$diar_prev_5 / aiddat_pop$pop
aiddat_pop$diar_prev_1_pc <- aiddat_pop$diar_prev_1 / aiddat_pop$pop
aiddat_pop$diar_prev_28d_pc <- aiddat_pop$diar_prev_28d / aiddat_pop$pop

range(aiddat_pop$diar_prev_5_pc, na.rm=T)
range(aiddat_pop$diar_prev_1_pc, na.rm=T)
range(aiddat_pop$diar_prev_28d_pc, na.rm=T)

## redo average annual values by country
aiddat_avg_ann2 <- aiddat_pop %>%
  group_by(ISO3) %>%
  summarise(
    n = n(),
    aid_avg_ann = mean(for_aid, na.rm=T),
    child_mort_avg_ann = mean(child_mort, na.rm=T),
    inf_mort_avg_ann = mean(inf_mort, na.rm=T),
    neonat_mort_avg_ann = mean(mat_mort, na.rm=T),
    mat_mort_avg_ann = mean(neonat_mort, na.rm=T),
    diar_prev_5_avg_ann = mean(diar_prev_5_pc, na.rm=T),
    diar_prev_1_avg_ann = mean(diar_prev_1_pc, na.rm=T),
    diar_prev_28d_avg_ann = mean(diar_prev_28d_pc, na.rm=T),
    hlthexppc_avg_ann = mean(hlthexppc, na.rm=T),
    drinkwat_avg_ann = mean(drinkwat, na.rm=T),
    impr_sanit_avg_ann = mean(impr_sanit, na.rm=T),
    wElectr_avg_ann = mean(wElectr, na.rm=T),
  )
head(aiddat_avg_ann2)

## diarrhoea columns correlation matrix
diar_prev_5_pc_sub <- which(colnames(aiddat_avg_ann2) == 'diar_prev_5_avg_ann')
diar_prev_1_pc_sub <- which(colnames(aiddat_avg_ann2) == 'diar_prev_1_avg_ann')
diar_prev_28d_pc_sub <- which(colnames(aiddat_avg_ann2) == 'diar_prev_28d_avg_ann')
diar_sub_vec <- c(diar_prev_5_pc_sub,diar_prev_1_pc_sub,diar_prev_28d_pc_sub)

diar_cor_mat <- cor(na.omit(as.matrix(aiddat_avg_ann2[,diar_sub_vec])), method = 'spearman')
diar_cor_mat[upper.tri(diar_cor_mat)] <- NA
diag(diar_cor_mat) <- NA
diar_cor_mat[,1:2]

## plots
range(aiddat_avg_ann2$diar_prev_5_avg_ann, na.rm=T)
hist(aiddat_avg_ann2$diar_prev_5_avg_ann,
     xlab="per-capita diarrhoea (< 5-year olds)", main="child diarrhoea")

diar5_aid_plt <- ggplot(aiddat_avg_ann2, aes(x = aid_avg_ann, y = diar_prev_5_avg_ann)) +
  geom_point() +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_x_log10() +
  labs(x = "avg annual foreign aid received", y = "avg per capita diarrhoea in children < 5 years") +
  geom_label_repel(aes(label = ISO3),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=1,
                   max.overlaps = 3) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))

diar5_aid_plt
fit_diar_aid <- lm(diar_prev_5_avg_ann ~ log10(aid_avg_ann), data = aiddat_avg_ann2)
summary(fit_diar_aid)



## confounding variables
## plots
chmort_hlthexp_plt <- ggplot(aiddat_avg_ann, aes(x = hlthexppc_avg_ann, y = child_mort_avg_ann)) +
  geom_point() +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_sqrt() +
  scale_x_log10() +
  labs(x = "avg annual health expenditure per capita", y = "avg annual child mortality (per 1000 live births") +
  geom_label_repel(aes(label = ISO3),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=1,
                   max.overlaps = 3) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))

chmort_hlthexp_plt
fit_chmort_hlthexp <- lm(sqrt(child_mort_avg_ann) ~ log10(hlthexppc_avg_ann), data = aiddat_avg_ann)
summary(fit_chmort_hlthexp)

range(aiddat_avg_ann$drinkwat_avg_ann, na.rm=T)
chmort_drinkwat_plt <- ggplot(aiddat_avg_ann, aes(x = logit(drinkwat_avg_ann/100), y = child_mort_avg_ann)) +
  geom_point() +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_sqrt() +
  #scale_x_log10() +
  labs(x = "avg annual logit proportion of population with basic drinking water", y = "avg annual child mortality (per 1000 live births") +
  geom_label_repel(aes(label = ISO3),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=1,
                   max.overlaps = 3) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))

chmort_drinkwat_plt
fit_chmort_drinkwat <- lm(sqrt(child_mort_avg_ann) ~ logit(drinkwat_avg_ann/100), data = na.omit(aiddat_avg_ann))
summary(fit_chmort_drinkwat)

range(aiddat_avg_ann$impr_sanit_avg_ann, na.rm=T)
chmort_imprsanit_plt <- ggplot(aiddat_avg_ann, aes(x = logit(impr_sanit_avg_ann/100), y = child_mort_avg_ann)) +
  geom_point() +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_sqrt() +
  #scale_x_log10() +
  labs(x = "avg annual logit proportion of population with improved sanitation facilities", y = "avg annual child mortality (per 1000 live births") +
  geom_label_repel(aes(label = ISO3),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=1,
                   max.overlaps = 3) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))

chmort_imprsanit_plt
fit_chmort_imprsanit <- lm(sqrt(child_mort_avg_ann) ~ logit(impr_sanit_avg_ann/100), data = na.omit(aiddat_avg_ann))
summary(fit_chmort_imprsanit)

range(aiddat_avg_ann$wElectr_avg_ann, na.rm=T)
chmort_wElectr_plt <- ggplot(aiddat_avg_ann, aes(x = logit(wElectr_avg_ann/100), y = child_mort_avg_ann)) +
  geom_point() +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_sqrt() +
  #scale_x_log10() +
  labs(x = "avg annual logit proportion of population with electricity", y = "avg annual child mortality (per 1000 live births") +
  geom_label_repel(aes(label = ISO3),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=1,
                   max.overlaps = 3) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))

chmort_wElectr_plt

aiddat_avg_ann_noNA <- na.omit(aiddat_avg_ann <- aiddat_avg_ann[!apply(aiddat_avg_ann, 1, function(x) any(is.infinite(x))), ])
aiddat_avg_ann_noNA$wElectr_avg_ann_logit <- logit(aiddat_avg_ann_noNA$wElectr_avg_ann/100)
aiddat_avg_ann_noNA <- aiddat_avg_ann_noNA[-which(is.infinite(aiddat_avg_ann_noNA$wElectr_avg_ann_logit)),]
fit_chmort_wElectr <- lm(sqrt(child_mort_avg_ann) ~ wElectr_avg_ann_logit, data = aiddat_avg_ann_noNA)
summary(fit_chmort_wElectr)


## confounding variables correlation matrix
hlthexppc_avg_ann_sub <- which(colnames(aiddat_avg_ann_noNA) == 'hlthexppc_avg_ann')
drinkwat_avg_ann_sub <- which(colnames(aiddat_avg_ann_noNA) == 'drinkwat_avg_ann')
impr_sanit_avg_ann_sub <- which(colnames(aiddat_avg_ann_noNA) == 'impr_sanit_avg_ann')
wElectr_avg_ann_logit_sub <- which(colnames(aiddat_avg_ann_noNA) == 'wElectr_avg_ann_logit')

confound_sub_vec <- c(hlthexppc_avg_ann_sub,drinkwat_avg_ann_sub,impr_sanit_avg_ann_sub,wElectr_avg_ann_logit_sub)
confound_cor_mat <- cor(na.omit(as.matrix(aiddat_avg_ann_noNA[,confound_sub_vec])), method = 'spearman')
confound_cor_mat[upper.tri(confound_cor_mat)] <- NA
diag(confound_cor_mat) <- NA
confound_cor_mat[,1:3]

# redo % missingness on annual averages
recs2 <- dim(aiddat_avg_ann2)[1]
pc_missing2 <- as.data.frame(round(100 * sapply(aiddat_avg_ann2, function(x) sum(is.na(x))) / recs, 2))
pc_missing2$column <- rownames(pc_missing2)
colnames(pc_missing2)[1] <- c("pc_missing")
pc_missing2


################################################
## boosted regression tree on annual averages
################################################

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

AICc <- function(...) {
  models <- list(...)
  vapply(models, function(model) {
    n <- stats::nobs(model)
    k <- attr(stats::logLik(model), "df")
    if (!is.finite(n) || !is.finite(k) || n <= k + 1) return(Inf)
    stats::AIC(model) + (2 * k * (k + 1)) / (n - k - 1)
  }, numeric(1))
}

## functions
in_interval <- function(year, start_year, end_year) {
  !is.na(year) & year >= start_year & year <= end_year
}

delta.IC <- function(x) x - min(x) ## where x is a vector of an IC
weight.IC <- function(x) (exp(-0.5*x))/sum(exp(-0.5*x)) ## Where x is a vector of dIC
ch.dev <- function(x) ((( as.numeric(x$null.deviance) - as.numeric(x$deviance) )/ as.numeric(x$null.deviance))*100) ## % change in deviance, where x is glm object

linreg.ER <- function(x,y) { # where x and y are vectors of the same length; calls AICc, delta.AIC, weight.AIC functions
  fit.full <- lm(y ~ x); fit.null <- lm(y ~ 1)
  AIC.vec <- c(AICc(fit.full),AICc(fit.null))
  dAIC.vec <- delta.IC(AIC.vec); wAIC.vec <- weight.IC(dAIC.vec)
  ER <- wAIC.vec[1]/wAIC.vec[2]
  r.sq.adj <- as.numeric(summary(fit.full)[9])
  return(c(ER,r.sq.adj))
}

## boosted regression tree of annual averages
## adaptive BRT for child mortality as response
## variable selection
colnames(aiddat_avg_ann2)
hist(log10(aiddat_avg_ann2$aid_avg_ann), xlab="log10 foreign aid", main="foreign aid")
hist(log10(aiddat_avg_ann2$hlthexppc_avg_ann), xlab="log10 health expenditure", main="health expenditure")
hist(logit(aiddat_avg_ann2$drinkwat_avg_ann/100), xlab="logit drinking water availability", main="drinking water availability")
hist(logit(aiddat_avg_ann2$impr_sanit_avg_ann/100), xlab="logit improved sanitation availability", main="improved sanitation availability")
hist(sqrt(aiddat_avg_ann2$child_mort_avg_ann), xlab="sqrt child mortality", main="child mortality")

# transforms
aiddat_avg_ann2$laid_avg_ann <- log10(aiddat_avg_ann2$aid_avg_ann)
aiddat_avg_ann2$lhlthexppc_avg_ann <- log10(aiddat_avg_ann2$hlthexppc_avg_ann)
aiddat_avg_ann2$ldrinkwat_avg_ann <- logit(aiddat_avg_ann2$drinkwat_avg_ann/100)
aiddat_avg_ann2$limpr_sanit_avg_ann <- logit(aiddat_avg_ann2$impr_sanit_avg_ann/100)

aiddat_avg_ann2$schild_mort_avg_ann <- sqrt(aiddat_avg_ann2$child_mort_avg_ann)

pred.aid.sub <- which(colnames(aiddat_avg_ann2)=='laid_avg_ann')
pred.hlthexp.sub <- which(colnames(aiddat_avg_ann2)=='lhlthexppc_avg_ann')
pred.drinkwat.sub <- which(colnames(aiddat_avg_ann2)=='ldrinkwat_avg_ann')
pred.imprsanit.sub <- which(colnames(aiddat_avg_ann2)=='limpr_sanit_avg_ann')

predictors.sub <- c(pred.aid.sub,pred.hlthexp.sub,pred.drinkwat.sub,pred.imprsanit.sub)
predictors.sub

## child mortality response
colnames(aiddat_avg_ann2[,predictors.sub])
resp.sub <- which(colnames(aiddat_avg_ann2)=='schild_mort_avg_ann')
resp.sub

brt.fit <- adaptive.gbm.step(aiddat_avg_ann2, gbm.x = attr(aiddat_avg_ann2, "names")[predictors.sub],
                             gbm.y = attr(aiddat_avg_ann2, "names")[resp.sub], 
                             family = "gaussian", tolerance = 0.0001,
                             learning.rate = 0.00001,
                             bag.fraction = 0.75, tree.complexity = 2,
                             n.folds = 5, max.trees = 20000,
                             max.calibration.fits = 8, silent = F,
                             plot.main = FALSE)
summary(brt.fit)
D2 <- 100 * (brt.fit$cv.statistics$deviance.mean - brt.fit$self.statistics$mean.resid) / brt.fit$cv.statistics$deviance.mean
D2 # % deviance explained
gbm.plot(brt.fit)

plot(brt.fit, i.var = 1, common.scale = TRUE, smooth = TRUE, rug = TRUE, 
     write.title = F, xlab = "log10 foreign aid", ylab = "sqrt child mortality")
plot(brt.fit, i.var = 2, common.scale = TRUE, smooth = TRUE, rug = TRUE, 
     write.title = F, xlab = "log10 health expenditure", ylab = "sqrt child mortality")
plot(brt.fit, i.var = 3, common.scale = TRUE, smooth = TRUE, rug = TRUE, 
     write.title = F, xlab = "logit drinking water availability", ylab = "sqrt child mortality")
plot(brt.fit, i.var = 4, common.scale = TRUE, smooth = TRUE, rug = TRUE, 
     write.title = F, xlab = "logit improved sanitation availability", ylab = "sqrt child mortality")

# extract partial dependence for each predictor
# contributions$var is sorted by importance; var.names is the model order
predictor_names <- brt.fit$var.names
predictor_titles <- c(
  laid_avg_ann = "foreign aid received",
  lhlthexppc_avg_ann = "health expenditure per capita",
  ldrinkwat_avg_ann = "basic drinking water availability",
  limpr_sanit_avg_ann = "improved sanitation availability"
)
if (!all(predictor_names %in% names(predictor_titles))) {
  stop("missing panel title for BRT predictor: ",
       paste(setdiff(predictor_names, names(predictor_titles)), collapse = ", "),
       call. = FALSE)
}

brt_plot_all <- bind_rows(lapply(seq_along(predictor_names), function(i) {
  d <- as.data.frame(gbm::plot.gbm(
    brt.fit,
    i.var = i,
    n.trees = brt.fit$n.trees,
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


brt.CV.cor <- 100 * brt.fit$cv.statistics$correlation.mean
brt.CV.cor
brt.CV.cor.se <- 100 * brt.fit$cv.statistics$correlation.se
brt.CV.cor.se
print(c(brt.CV.cor, brt.CV.cor.se))


## diarrhoea in < 5-year olds response
colnames(aiddat_avg_ann2[,predictors.sub])
resp.sub <- which(colnames(aiddat_avg_ann2)=='diar_prev_5_avg_ann')
resp.sub

brt.fit_diar <- adaptive.gbm.step(aiddat_avg_ann2, gbm.x = attr(aiddat_avg_ann2, "names")[predictors.sub],
                             gbm.y = attr(aiddat_avg_ann2, "names")[resp.sub], 
                             family = "gaussian", tolerance = 0.0001,
                             learning.rate = 0.00001,
                             bag.fraction = 0.75, tree.complexity = 2,
                             n.folds = 5, max.trees = 20000,
                             max.calibration.fits = 8, silent = F,
                             plot.main = FALSE)
summary(brt.fit_diar)
D2 <- 100 * (brt.fit_diar$cv.statistics$deviance.mean - brt.fit_diar$self.statistics$mean.resid) / brt.fit_diar$cv.statistics$deviance.mean
D2 # % deviance explained
gbm.plot(brt.fit_diar)

plot(brt.fit_diar, i.var = 1, common.scale = TRUE, smooth = TRUE, rug = TRUE, 
     write.title = F, xlab = "log10 foreign aid", ylab = "per-capita child diarrhoea")
plot(brt.fit_diar, i.var = 2, common.scale = TRUE, smooth = TRUE, rug = TRUE, 
     write.title = F, xlab = "log10 health expenditure", ylab = "per-capita child diarrhoea")
plot(brt.fit_diar, i.var = 3, common.scale = TRUE, smooth = TRUE, rug = TRUE, 
     write.title = F, xlab = "logit drinking water availability", ylab = "per-capita child diarrhoea")
plot(brt.fit_diar, i.var = 4, common.scale = TRUE, smooth = TRUE, rug = TRUE, 
     write.title = F, xlab = "logit improved sanitation availability", ylab = "per-capita child diarrhoea")

# extract partial dependence for each predictor
# contributions$var is sorted by importance; var.names is the model order
predictor_names <- brt.fit_diar$var.names
predictor_titles <- c(
  laid_avg_ann = "foreign aid received",
  lhlthexppc_avg_ann = "health expenditure per capita",
  ldrinkwat_avg_ann = "basic drinking water availability",
  limpr_sanit_avg_ann = "improved sanitation availability"
)
if (!all(predictor_names %in% names(predictor_titles))) {
  stop("missing panel title for BRT predictor: ",
       paste(setdiff(predictor_names, names(predictor_titles)), collapse = ", "),
       call. = FALSE)
}

brt_plot_all <- bind_rows(lapply(seq_along(predictor_names), function(i) {
  d <- as.data.frame(gbm::plot.gbm(
    brt.fit_diar,
    i.var = i,
    n.trees = brt.fit_diar$n.trees,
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
    y = "per-capita child diarrhoea (partial dependence)"
  )


brt.CV.cor <- 100 * brt.fit_diar$cv.statistics$correlation.mean
brt.CV.cor
brt.CV.cor.se <- 100 * brt.fit_diar$cv.statistics$correlation.se
brt.CV.cor.se
print(c(brt.CV.cor, brt.CV.cor.se))


########################################################################
## multiple imputation of explanatory variables in annual time series
## mortality & diarrhoea variables deliberately excluded
########################################################################

if (!requireNamespace("mice", quietly = TRUE)) {
  stop("mice package required for imputation block", call. = FALSE)
}

mice_excluded <- unique(c(
  "child_mort", "inf_mort", "neonat_mort", "mat_mort",
  "diar_prev_5", "diar_prev_1", "diar_prev_28d",
  names(aiddat_pop)[grepl("^diar_prev", names(aiddat_pop))]
))
mice_candidates <- setdiff(
  names(aiddat_pop),
  c("ISO3", "year", "pop", mice_excluded)
)

mice_variable_profile <- data.frame(
  variable = mice_candidates,
  missing_prop = vapply(
    aiddat_pop[mice_candidates],
    function(x) mean(is.na(x)),
    numeric(1)
  ),
  observed_n = vapply(
    aiddat_pop[mice_candidates],
    function(x) sum(!is.na(x)),
    integer(1)
  ),
  unique_n = vapply(
    aiddat_pop[mice_candidates],
    function(x) length(unique(x[!is.na(x)])),
    integer(1)
  ),
  row.names = NULL
)

mice_max_missing <- 0.50
mice_max_lag_missing <- 0.35
mice_min_observed <- 100L
mice_variable_profile$impute <- with(
  mice_variable_profile,
  missing_prop <= mice_max_missing &
    observed_n >= mice_min_observed &
    unique_n >= 3L
)
mice_impute_vars <- mice_variable_profile$variable[
  mice_variable_profile$impute
]
mice_skipped_vars <- mice_variable_profile$variable[
  !mice_variable_profile$impute
]

# sort observations before constructing temporal predictors
# original row identifier allows completed dataset to be restored to source order
aiddat_pop_mice <- aiddat_pop[
  order(aiddat_pop$ISO3, aiddat_pop$year),
  c("ISO3", "year", "pop", mice_candidates),
]
aiddat_pop_mice$.source_row <- match(
  paste(aiddat_pop_mice$ISO3, aiddat_pop_mice$year),
  paste(aiddat_pop$ISO3, aiddat_pop$year)
)
aiddat_pop_mice$country_id_c <- as.numeric(scale(
  as.integer(factor(aiddat_pop_mice$ISO3))
))
aiddat_pop_mice$time_c <- as.numeric(scale(aiddat_pop_mice$year))
aiddat_pop_mice$log_pop_c <- as.numeric(scale(log1p(aiddat_pop_mice$pop)))

# 1-year within-country lag values provide observed temporal information to
# chained imputation models
mice_temporal_vars <- character()
for (variable in mice_impute_vars) {
  lag_name <- paste0(variable, "_lag1")
  lag_values <- ave(
    aiddat_pop_mice[[variable]],
    aiddat_pop_mice$ISO3,
    FUN = function(x) {
      if (length(x) < 2L) rep(NA_real_, length(x)) else c(NA, x[-length(x)])
    }
  )
  country_median <- ave(
    aiddat_pop_mice[[variable]],
    aiddat_pop_mice$ISO3,
    FUN = function(x) {
      value <- median(x, na.rm = TRUE)
      if (is.finite(value)) value else NA_real_
    }
  )
  global_median <- median(aiddat_pop_mice[[variable]], na.rm = TRUE)
  lag_values[is.na(lag_values)] <- country_median[is.na(lag_values)]
  lag_values[is.na(lag_values)] <- global_median
  aiddat_pop_mice[[lag_name]] <- as.numeric(scale(lag_values))
  mice_temporal_vars <- c(mice_temporal_vars, lag_name)
}

mice_methods <- setNames(rep("", ncol(aiddat_pop_mice)), names(aiddat_pop_mice))
mice_methods[mice_impute_vars] <- "pmm"

mice_predictors <- matrix(
  0L,
  nrow = ncol(aiddat_pop_mice),
  ncol = ncol(aiddat_pop_mice),
  dimnames = list(names(aiddat_pop_mice), names(aiddat_pop_mice))
)
for (variable in mice_impute_vars) {
  predictors <- c("log_pop_c", "time_c", "country_id_c")
  missing_prop <- mice_variable_profile$missing_prop[
    mice_variable_profile$variable == variable
  ]
  if (missing_prop <= mice_max_lag_missing) {
    predictors <- c(predictors, paste0(variable, "_lag1"))
  }
  mice_predictors[variable, predictors] <- 1L
}

# `aiddat_pop_mids` is imputation object; no completed data or downstream analyses generated
aiddat_pop_mids <- mice::mice(
  aiddat_pop_mice,
  m = 5,
  maxit = 10,
  method = mice_methods,
  predictorMatrix = mice_predictors,
  visitSequence = mice_impute_vars,
  ridge = 0.01,
  seed = 12062026,
  printFlag = FALSE
)

# restore each completed imputation to original row order and columns
# mortality, diarrhoea, & skipped high-missingness variables remain unchanged
mice_restore_completed <- function(action) {
  completed <- mice::complete(aiddat_pop_mids, action = action)
  completed <- completed[order(completed$.source_row), , drop = FALSE]
  restored <- aiddat_pop
  restored[mice_impute_vars] <- completed[mice_impute_vars]
  restored
}

# all 5 completed datasets  retained for valid multiple-imputation
aiddat_pop_imputed_all <- lapply(
  seq_len(aiddat_pop_mids$m),
  mice_restore_completed
)

# convenience single completed dataset; use aiddat_pop_imputed_all for
# analyses that should retain between-imputation uncertainty
aiddat_pop_imputed <- aiddat_pop_imputed_all[[1L]]

# point-estimate output: average each eligible variable across all 5 completed
# datasets while retaining original observed values
aiddat_pop_imputed_mean <- aiddat_pop
for (variable in mice_impute_vars) {
  imputed_values <- do.call(
    cbind,
    lapply(aiddat_pop_imputed_all, function(data) data[[variable]])
  )
  mean_values <- rowMeans(imputed_values, na.rm = TRUE)
  mean_values[is.nan(mean_values)] <- aiddat_pop[[variable]][is.nan(mean_values)]
  aiddat_pop_imputed_mean[[variable]] <- mean_values
}
head(aiddat_pop_imputed_mean)

# restrict dataset to useable columns
aiddat_pop_imputed_use <- aiddat_pop_imputed_mean[, c("ISO3", "year", 'child_mort', 'diar_prev_5_pc',
                          "pop", 'for_aid', 'hlthexppc', 'drinkwat', 'impr_sanit')]
head(aiddat_pop_imputed_use)


## consider subset of countries with more data in high-missingness variables
## to increase potential predictor information for imputation of other variables,
## BRTs, and GAMS

pc_missing[sub_miss,]

var_missingXcntry <- aiddat_pop %>%
  group_by(ISO3) %>%
  summarise(
    n = n(),
    pc_physp1000_miss = sum(ifelse(is.na(physp1000)==TRUE, 1, 0), na.rm=T) / n * 100,
    pc_hospbedsp1000_miss = sum(ifelse(is.na(hospbedsp1000)==TRUE, 1, 0), na.rm=T) / n * 100,
    pc_cpi_miss = sum(ifelse(is.na(cpi)==TRUE, 1, 0), na.rm=T) / n * 100,
    pc_extr_pov_miss = sum(ifelse(is.na(extr_pov)==TRUE, 1, 0), na.rm=T) / n * 100,
    pc_handwash_miss = sum(ifelse(is.na(handwash)==TRUE, 1, 0), na.rm=T) / n * 100,
    pc_stunt_miss = sum(ifelse(is.na(stunt)==TRUE, 1, 0), na.rm=T) / n * 100,
    pc_waste_miss = sum(ifelse(is.na(waste)==TRUE, 1, 0), na.rm=T) / n * 100,
    pc_ARI_treat_miss = sum(ifelse(is.na(ARI_treat)==TRUE, 1, 0), na.rm=T) / n * 100,
    pc_wom_2educ_miss = sum(ifelse(is.na(wom_2educ)==TRUE, 1, 0), na.rm=T) / n * 100
   )
head(var_missingXcntry)

## remove countries with > 50% missingness in any of the high-missingness variables
miss_thresh <- 80

rows_gt_thresh <- var_missingXcntry %>%
  filter(if_any(c("pc_physp1000_miss", "pc_cpi_miss",
                  "pc_extr_pov_miss", "pc_wom_2educ_miss"), ~ . > miss_thresh))
rows_gt_thresh$ISO3

aiddat_pop_lowmiss <- rows_gt_thresh %>%
  filter(!ISO3 %in% rows_gt_thresh$ISO3)
aiddat_pop_lowmiss

########################################################################
## lagged full-series analyses
## primary approach: non-linear distributed-lag generalised linear
## models (GAM) with panel AR(1) errors
########################################################################

if (!requireNamespace("mgcv", quietly = TRUE)) {
  stop("mgcv package required for lagged full-series models", call. = FALSE)
}

lag_max <- 10L
lag_predictors <- c("for_aid", "hlthexppc", "drinkwat", "impr_sanit")

lag_analysis_data <- aiddat_pop_imputed_use[
  order(aiddat_pop_imputed_use$ISO3, aiddat_pop_imputed_use$year),
]
lag_analysis_data$log_child_mort <- log10(
  pmax(lag_analysis_data$child_mort, .Machine$double.eps)
)
lag_analysis_data$log_diar_prev_5 <- log1p(
  pmax(lag_analysis_data$diar_prev_5_pc, 0)
)
lag_analysis_data$log_for_aid <- log10(
  pmax(lag_analysis_data$for_aid, .Machine$double.eps)
)
lag_analysis_data$log_hlthexppc <- log10(
  pmax(lag_analysis_data$hlthexppc, .Machine$double.eps)
)
lag_analysis_data$logit_drinkwat <- qlogis(
  pmin(pmax(lag_analysis_data$drinkwat / 100, 1e-06), 1 - 1e-06)
)
lag_analysis_data$logit_impr_sanit <- qlogis(
  pmin(pmax(lag_analysis_data$impr_sanit / 100, 1e-06), 1 - 1e-06)
)

z_score <- function(x) as.numeric(scale(x))
lag_analysis_data$z_log_for_aid <- z_score(lag_analysis_data$log_for_aid)
lag_analysis_data$z_log_hlthexppc <- z_score(lag_analysis_data$log_hlthexppc)
lag_analysis_data$z_logit_drinkwat <- z_score(lag_analysis_data$logit_drinkwat)
lag_analysis_data$z_logit_impr_sanit <- z_score(
  lag_analysis_data$logit_impr_sanit
)

lag_predictor_transforms <- c(
  for_aid = "z_log_for_aid",
  hlthexppc = "z_log_hlthexppc",
  drinkwat = "z_logit_drinkwat",
  impr_sanit = "z_logit_impr_sanit"
)

for (predictor in names(lag_predictor_transforms)) {
  transformed <- lag_predictor_transforms[[predictor]]
  for (lag in 0:lag_max) {
    lag_analysis_data[[paste0(transformed, "_lag", lag)]] <-
      ave(
        lag_analysis_data[[transformed]],
        lag_analysis_data$ISO3,
        FUN = function(x) {
          if (lag == 0L) x else dplyr::lag(x, lag)
        }
      )
  }
}

estimate_panel_rho <- function(data, residuals) {
  lagged_residuals <- ave(
    residuals,
    data$ISO3,
    FUN = function(x) c(NA_real_, head(x, -1L))
  )
  rho <- cor(residuals, lagged_residuals, use = "complete.obs")
  if (!is.finite(rho)) 0 else max(min(rho, 0.95), -0.95)
}

fit_lagged_gams <- function(data, response, lags = 0:lag_max, k = 6L) {
  models <- vector("list", length(lags))
  names(models) <- paste0("lag_", lags)
  results <- vector("list", length(lags))

  for (i in seq_along(lags)) {
    lag <- lags[i]
    predictors <- paste0(
      unname(lag_predictor_transforms),
      "_lag",
      lag
    )
    model_data <- data[, c("ISO3", "year", response, predictors)]
    model_data <- model_data[complete.cases(model_data), , drop = FALSE]
    model_data$country <- factor(model_data$ISO3)
    model_data$year_c <- as.numeric(scale(model_data$year))
    model_data <- model_data[order(model_data$country, model_data$year), ]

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
      lag = lag,
      n = nrow(model_data),
      rho = rho,
      AIC = AIC(final_fit),
      deviance_explained = summary(final_fit)$dev.expl,
      row.names = NULL
    )
  }

  list(models = models, results = dplyr::bind_rows(results))
}

child_mortality_lag_gams <- fit_lagged_gams(
  lag_analysis_data,
  response = "log_child_mort",
  lags = 0:lag_max
)
child_diarrhoea_lag_gams <- fit_lagged_gams(
  lag_analysis_data,
  response = "log_diar_prev_5",
  lags = 0:lag_max
)

lag_gam_results <- dplyr::bind_rows(
  child_mortality_lag_gams$results,
  child_diarrhoea_lag_gams$results
)
lag_gam_results$delta_AIC <- ave(
  lag_gam_results$AIC,
  lag_gam_results$response,
  FUN = function(x) x - min(x)
)

ggplot(lag_gam_results, aes(x = lag, y = delta_AIC, colour = response)) +
  geom_line() +
  geom_point() +
  scale_x_continuous(breaks = 0:lag_max) +
  theme_bw() +
  labs(
    x = "predictor lag (years)",
    y = "delta AIC",
    colour = "response"
  )

select_best_lag_model <- function(fit_set) {
  best_row <- which.min(fit_set$results$AIC)
  list(
    lag = fit_set$results$lag[best_row],
    model = fit_set$models[[best_row]],
    result = fit_set$results[best_row, , drop = FALSE]
  )
}

best_child_mortality_gam <- select_best_lag_model(child_mortality_lag_gams)
best_child_diarrhoea_gam <- select_best_lag_model(child_diarrhoea_lag_gams)

# estimate VIFs for transformed lagged predictor design matrix
# these are linear-design diagnostics; concurvity below is corresponding diagnostic
# for fitted nonlinear smooth terms
estimate_gam_vif <- function(selected_gam, response_label) {
  predictors <- paste0(
    unname(lag_predictor_transforms),
    "_lag",
    selected_gam$lag
  )
  model_data <- lag_analysis_data[
    complete.cases(lag_analysis_data[, predictors, drop = FALSE]),
    predictors,
    drop = FALSE
  ]

  vif <- vapply(seq_along(predictors), function(i) {
    other_predictors <- predictors[-i]
    if (length(other_predictors) == 0L) {
      return(1)
    }

    auxiliary_fit <- stats::lm(
      model_data[[predictors[i]]] ~ .,
      data = model_data[, other_predictors, drop = FALSE]
    )
    r_squared <- summary(auxiliary_fit)$r.squared
    if (!is.finite(r_squared) || r_squared >= 1) Inf else 1 / (1 - r_squared)
  }, numeric(1))

  data.frame(
    response = response_label,
    lag = selected_gam$lag,
    predictor = predictors,
    VIF = vif,
    row.names = NULL
  )
}

gam_parameter_vif <- dplyr::bind_rows(
  estimate_gam_vif(best_child_mortality_gam, "log_child_mort"),
  estimate_gam_vif(best_child_diarrhoea_gam, "log_diar_prev_5")
)
cat("\nGAM predictor VIFs for the selected lags:\n")
print(gam_parameter_vif)

gam_smooth_concurvity <- list(
  log_child_mort = mgcv::concurvity(
    best_child_mortality_gam$model,
    full = TRUE
  ),
  log_diar_prev_5 = mgcv::concurvity(
    best_child_diarrhoea_gam$model,
    full = TRUE
  )
)
cat("\nGAM smooth-term concurvity for the selected models:\n")
print(gam_smooth_concurvity)

selected_lag_gam_results <- dplyr::bind_rows(
  best_child_mortality_gam$result,
  best_child_diarrhoea_gam$result
)
cat("\nbest GAM lag by response:\n")
print(selected_lag_gam_results[, c(
  "response", "lag", "n", "AIC", "deviance_explained", "rho"
)])

extract_gam_partials <- function(fit_set, response_label, grid_n = 100L) {
  selected <- select_best_lag_model(fit_set)
  lag <- selected$lag
  model <- selected$model
  predictors <- paste0(unname(lag_predictor_transforms), "_lag", lag)
  model_data <- lag_analysis_data[
    complete.cases(lag_analysis_data[, c(response_label, predictors)]),
    c("ISO3", "year", response_label, predictors),
    drop = FALSE
  ]
  model_data$country <- factor(model_data$ISO3)
  model_data$year_c <- as.numeric(scale(model_data$year))

  partials <- lapply(predictors, function(predictor) {
    newdata <- as.data.frame(
      setNames(
        lapply(c(predictors, "year_c", "country"), function(x) {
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
      lag = lag,
      response = response_label,
      row.names = NULL
    )
  })

  partials <- dplyr::bind_rows(partials)
  partials$lower <- partials$fit - 1.96 * partials$se
  partials$upper <- partials$fit + 1.96 * partials$se
  partials$panel_title <- unname(
    c(
      z_log_for_aid = "foreign aid received",
      z_log_hlthexppc = "health expenditure per capita",
      z_logit_drinkwat = "basic drinking water availability",
      z_logit_impr_sanit = "improved sanitation availability"
    )[sub("_lag[0-9]+$", "", partials$predictor)]
  )
  partials
}

gam_partials <- dplyr::bind_rows(
  extract_gam_partials(
    child_mortality_lag_gams,
    response_label = "log_child_mort"
  ),
  extract_gam_partials(
    child_diarrhoea_lag_gams,
    response_label = "log_diar_prev_5"
  )
)
response_panel_map <- c(
  log_child_mort = paste0(
    "child mortality (best lag = ",
    best_child_mortality_gam$lag,
    " years)"
  ),
  log_diar_prev_5 = paste0(
    "child diarrhoea (best lag = ",
    best_child_diarrhoea_gam$lag,
    " years)"
  )
)
if (!all(gam_partials$response %in% names(response_panel_map))) {
  stop("unexpected response label in GAM partials", call. = FALSE)
}
gam_partials$response_panel <- factor(
  unname(response_panel_map[gam_partials$response]),
  levels = unname(response_panel_map)
)

# rank predictors using both observed-row smooth contributions and the fitted
# curves shown in the plot
observed_gam_effects <- function(fit_set, response_label) {
  selected <- select_best_lag_model(fit_set)
  lag <- selected$lag
  predictors <- paste0(unname(lag_predictor_transforms), "_lag", lag)
  model_data <- lag_analysis_data[
    complete.cases(lag_analysis_data[, c(response_label, predictors)]),
    c("ISO3", "year", response_label, predictors),
    drop = FALSE
  ]
  model_data$country <- factor(model_data$ISO3)
  model_data$year_c <- as.numeric(scale(model_data$year))
  term_names <- paste0("s(", predictors, ")")
  term_fit <- predict(
    selected$model,
    newdata = model_data,
    type = "terms",
    terms = term_names
  )
  data.frame(
    response = response_label,
    predictor = predictors,
    observed_effect_sd = vapply(
      seq_along(predictors),
      function(i) sd(term_fit[, term_names[i]], na.rm = TRUE),
      numeric(1)
    ),
    row.names = NULL
  )
}

observed_gam_effects_all <- dplyr::bind_rows(
  observed_gam_effects(child_mortality_lag_gams, "log_child_mort"),
  observed_gam_effects(child_diarrhoea_lag_gams, "log_diar_prev_5")
)

gam_variable_ranks <- gam_partials %>%
  dplyr::group_by(response, predictor) %>%
  dplyr::summarise(
    lag = first(lag),
    plot_effect_range = diff(range(fit, na.rm = TRUE)),
    plot_effect_sd = sd(fit, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    observed_gam_effects_all,
    by = c("response", "predictor")
  ) %>%
  dplyr::group_by(response) %>%
  dplyr::mutate(
    plot_rank = rank(-plot_effect_range, ties.method = "first"),
    observed_rank = rank(-observed_effect_sd, ties.method = "first")
  ) %>%
  dplyr::ungroup()
cat("\nGAM predictor ranks by response:\n")
print(gam_variable_ranks)

gam_rank_plot_data <- dplyr::bind_rows(
  gam_variable_ranks %>%
    dplyr::transmute(
      response,
      predictor,
      rank_metric = "fitted-effect range",
      value = plot_effect_range,
      value_sd = plot_effect_sd,
      rank_order = plot_rank
    ),
  gam_variable_ranks %>%
    dplyr::transmute(
      response,
      predictor,
      rank_metric = "observed-effect SD",
      value = observed_effect_sd,
      value_sd = observed_effect_sd,
      rank_order = observed_rank
    )
) %>%
  dplyr::group_by(response, predictor) %>%
  dplyr::mutate(predictor_order = min(rank_order, na.rm = TRUE)) %>%
  dplyr::ungroup()

gam_rank_plot_data$predictor_key <- with(
  gam_rank_plot_data,
  paste(response, predictor, sep = "::")
)
gam_rank_plot_data$predictor_key <- factor(
  gam_rank_plot_data$predictor_key,
  levels = gam_rank_plot_data %>%
    dplyr::distinct(response, predictor, predictor_order, predictor_key) %>%
    dplyr::arrange(response, predictor_order, predictor) %>%
    dplyr::pull(predictor_key)
)

gam_rank_predictor_labels <- c(
  z_log_for_aid = "foreign aid",
  z_log_hlthexppc = "health expenditure",
  z_logit_drinkwat = "drinking water",
  z_logit_impr_sanit = "improved sanitation"
)
gam_rank_response_titles <- c(
  log_child_mort = "child mortality",
  log_diar_prev_5 = "per-capita child diarrhoea"
)
gam_rank_x_labels <- function(x) {
  predictor <- sub("^[^:]+::", "", x)
  predictor_base <- sub("_lag[0-9]+$", "", predictor)
  labels <- unname(gam_rank_predictor_labels[predictor_base])
  labels[is.na(labels)] <- predictor[is.na(labels)]
  labels
}

gam_variable_rank_plot <- ggplot(
  gam_rank_plot_data,
  aes(x = predictor_key, y = value, fill = rank_metric)
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_errorbar(
    aes(
      ymin = pmax(0, value - value_sd),
      ymax = value + value_sd
    ),
    position = position_dodge(width = 0.8),
    width = 0.2
  ) +
  facet_wrap(
    ~ response,
    scales = "free",
    labeller = ggplot2::as_labeller(gam_rank_response_titles)
  ) +
  scale_x_discrete(labels = gam_rank_x_labels) +
  scale_y_sqrt() +
  theme_bw() +
  labs(
    x = NULL,
    y = "GAM effect magnitude",
    fill = "effect metric"
    #title = "GAM predictor effect magnitudes",
    #subtitle = "predictors ordered by rank; error bands show smooth-effect SD"
  )
gam_variable_rank_plot

ggplot(gam_partials, aes(x = x, y = fit)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2) +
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
    subtitle = paste(
      "conditional on country effects, year trend, and other predictors"
    )
  )


########################################################################
## sensitivity GAMs: increment foreign-aid lag only
## all other predictors remain at lag 0 relative to the response
########################################################################

fit_aid_lag_gams <- function(
    data,
    response,
    aid_lags = 0:lag_max,
    k = 6L
) {
  models <- vector("list", length(aid_lags))
  names(models) <- paste0("aid_lag_", aid_lags)
  results <- vector("list", length(aid_lags))

  for (i in seq_along(aid_lags)) {
    aid_lag <- aid_lags[i]
    aid_predictor <- paste0(
      lag_predictor_transforms[["for_aid"]],
      "_lag",
      aid_lag
    )
    other_predictors <- paste0(
      unname(lag_predictor_transforms)[-1],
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
      rho = rho,
      AIC = AIC(final_fit),
      deviance_explained = summary(final_fit)$dev.expl,
      row.names = NULL
    )
  }

  list(models = models, results = dplyr::bind_rows(results))
}

child_mortality_aid_lag_gams <- fit_aid_lag_gams(
  lag_analysis_data,
  response = "log_child_mort"
)
child_diarrhoea_aid_lag_gams <- fit_aid_lag_gams(
  lag_analysis_data,
  response = "log_diar_prev_5"
)

aid_lag_gam_results <- dplyr::bind_rows(
  child_mortality_aid_lag_gams$results,
  child_diarrhoea_aid_lag_gams$results
)
aid_lag_gam_results$delta_AIC <- ave(
  aid_lag_gam_results$AIC,
  aid_lag_gam_results$response,
  FUN = function(x) x - min(x)
)

best_child_mortality_aid_lag <- child_mortality_aid_lag_gams$results[
  which.min(child_mortality_aid_lag_gams$results$AIC),
  ,
  drop = FALSE
]
best_child_diarrhoea_aid_lag <- child_diarrhoea_aid_lag_gams$results[
  which.min(child_diarrhoea_aid_lag_gams$results$AIC),
  ,
  drop = FALSE
]

selected_aid_lag_gam_results <- dplyr::bind_rows(
  best_child_mortality_aid_lag,
  best_child_diarrhoea_aid_lag
)
cat("\nbest foreign-aid-only lag by response:\n")
print(selected_aid_lag_gam_results)

ggplot(
  aid_lag_gam_results,
  aes(x = aid_lag, y = delta_AIC, colour = response)
) +
  geom_line() +
  geom_point() +
  scale_x_continuous(breaks = 0:lag_max) +
  theme_bw() +
  labs(
    x = "foreign-aid lag (years)",
    y = "ΔAIC",
    colour = "response",
    title = "GAM comparison with foreign-aid lag only",
    subtitle = "health expenditure, drinking water, sanitation fixed at lag = 0"
  )

