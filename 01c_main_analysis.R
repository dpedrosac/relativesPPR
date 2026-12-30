#!/usr/bin/env Rscript
# =============================================================================
# Script name:  01c_main_analysis.R
# Purpose:      Compute parts 1 to 4 of analysis_plan.md and additions A and B
#               (version 1.0): participation, baseline (MAIN ANALYSIS), course,
#               mixed-model check of the group comparison, correlations, NMSS
#               and BDI-II of the patients.
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       Data/derived/relatives_scores.csv, relatives_baseline.csv
#               (from 01)
#               Data/derived/patients.csv (from 01a)
#               Data/manual/corrections.csv, checklist.csv
#               zbi_raw from 00_setup.R (row order only)
# Outputs:      Output/results/part*.csv, addition_a_correlations.csv,
#               addition_b_nmss_bdi.csv (summarised results only)
#               Output/results/sessionInfo.txt
#
# Usage:        Rscript 01c_main_analysis.R
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

source("00_setup.R")
suppressPackageStartupMessages({
  library(mice)       # multiple imputation
  library(ordinal)    # clm(): proportional-odds regression
  library(lmerTest)   # lmer(): mixed models with p-values
})


# =========================================================
# 0) Settings and small helpers
# =========================================================
SEED          <- 20251130
N_IMPUTATIONS <- 50
SCALES        <- c("ZBI", "BDI-II", "WHO-5")
OUT_DIR       <- "Output/results"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Parallel computing saves time
N_CORES <- if (.Platform$OS.type == "windows") 1 else 4
run_parallel <- function(x, fun) {
  dplyr::bind_rows(parallel::mclapply(x, fun, mc.cores = N_CORES))
}

# derived: written by 01 and 01a; manual: maintained by hand
read_derived <- function(file) {
  readr::read_csv(file.path("Data/derived", file), show_col_types = FALSE)
}
read_manual <- function(file) {
  readr::read_csv(file.path("Data/manual", file), show_col_types = FALSE)
}

print_table <- function(title, d) {
  cat("\n###", title, "\n")
  d <- dplyr::mutate(d, dplyr::across(dplyr::where(is.numeric),
                                      \(x) round(x, 3)))
  print(as.data.frame(d), row.names = FALSE)
}

# Print a result and write it to Output/results/
report <- function(title, d, file) {
  readr::write_csv(d, file.path(OUT_DIR, file))
  print_table(title, d)
}


# =========================================================
# 1) Data
# =========================================================
relatives <- read_derived("relatives_baseline.csv") |>
  dplyr::transmute(
    patient,
    relative_female = as.integer(geschlecht == "weiblich"),
    is_partner      = beziehung == "Ehepartner/in"
  )

# One row per patient (210). Predictors are rescaled, so that an estimate
# refers to a meaningful step, e.g. 10 points instead of 1 point.
patients <- read_derived("patients.csv") |>
  dplyr::left_join(relatives, by = "patient") |>
  dplyr::mutate(
    participates   = as.integer(patient %in% relatives$patient),
    intervention   = as.integer(group == "Intervention"),
    patient_male   = as.integer(sex == "Männlich"),
    lives_alone    = as.integer(allein),
    updrs3_per10   = updrs3_T0 / 10,
    duration_per5  = dauer / 5,
    pdq39_per10    = pdq39_T0 / 10,
    age_per10      = age / 10,
    bdi_per4       = pbdi_T0 / 4,
    nmss_per20     = nmss_T0 / 20
  )
stopifnot(sum(patients$participates) == 77)

# One row per relative, scale and visit. days_off = distance to the planned
# date (T0 or T0 + 183 days).
scores <- read_derived("relatives_scores.csv") |>
  dplyr::filter(!is.na(score)) |>
  dplyr::left_join(dplyr::select(patients, patient, t0), by = "patient") |>
  dplyr::mutate(
    days_off = abs(as.numeric(date - t0) - ifelse(tp == "T0", 0, 183))
  ) |>
  # The imputation draws random numbers row by row, so another row order
  # changes the second decimal of some results. Keep this order.
  dplyr::arrange(days_off, match(patient, zbi_raw$patient))

print_table("Forms per scale and visit", dplyr::summarise(
  scores, n = dplyr::n(), median = median(score),
  q1 = quantile(score, .25), q3 = quantile(score, .75),
  max_days_off = max(days_off), .by = c(scale, tp)
))

# Baseline data of one scale: score of the relative plus patient data
baseline_data <- function(s) {
  scores |>
    dplyr::filter(scale == s, tp == "T0") |>
    dplyr::select(patient, score) |>
    dplyr::left_join(patients, by = "patient")
}


# =========================================================
# 2) Multiple imputation: impute, fit, pool
# =========================================================
# Missing predictors are filled in 50 times, the model is fitted to each of
# the 50 datasets, and the 50 results are combined with Rubin's rules. The
# interval then includes the uncertainty caused by the missing values.

impute <- function(d) {
  # Nothing missing: no imputation needed; two copies keep pooling simple
  if (!anyNA(d)) return(list(d, d))
  imputed <- mice(d, m = N_IMPUTATIONS, maxit = 20, method = "pmm",
                  seed = SEED, printFlag = FALSE)
  if (!is.null(imputed$loggedEvents)) warning("mice reported problems")
  complete(imputed, "all")
}

# fits: one list(est, se) per imputed dataset; n_coef includes the intercept
pool_fits <- function(fits, n, n_coef) {
  pool_term <- function(term) {
    p <- pool.scalar(
      Q = vapply(fits, \(f) f$est[[term]], numeric(1)),
      U = vapply(fits, \(f) f$se[[term]]^2, numeric(1)),
      n = n, k = n_coef
    )
    dplyr::tibble(term = term, est = p$qbar, se = sqrt(p$t), df = p$df)
  }
  dplyr::bind_rows(lapply(names(fits[[1]]$est), pool_term)) |>
    dplyr::mutate(
      lo = est - qt(.975, df) * se,
      hi = est + qt(.975, df) * se,
      p  = 2 * pt(-abs(est / se), df)
    )
}

# The three models. Each returns estimates and standard errors of the
# predictors (log odds ratios for the first two).
fit_logistic <- function(d, predictors) {
  m <- glm(reformulate(predictors, "participates"), binomial, d)
  b <- coef(summary(m))[predictors, , drop = FALSE]
  list(est = setNames(b[, 1], predictors), se = setNames(b[, 2], predictors))
}

fit_ordinal <- function(d, predictors) {
  d$score <- factor(round(d$score, 4), ordered = TRUE)
  m <- clm(reformulate(predictors, "score"), data = d)
  if (m$convergence$code != 0) stop("Ordinal model did not converge")
  b <- coef(summary(m))[predictors, , drop = FALSE]
  list(est = setNames(b[, 1], predictors), se = setNames(b[, 2], predictors))
}

fit_linear <- function(d, predictors) {
  m <- lm(reformulate(predictors, "score"), d)
  list(est = coef(m)[predictors],
       se  = sqrt(diag(sandwich::vcovHC(m, "HC3")))[predictors])
}


# =========================================================
# 3) Part 1: which patients have a participating relative?
# =========================================================

# 3a) Standardised mean difference: difference in units of the standard
#     deviation; above 0.2 counts as noteworthy
describe_participation <- function(label, variable) {
  yes <- patients[[variable]][patients$participates == 1]
  no  <- patients[[variable]][patients$participates == 0]
  pooled_sd <- sqrt((var(yes, na.rm = TRUE) + var(no, na.rm = TRUE)) / 2)
  dplyr::tibble(
    merkmal = label,
    n_mit = sum(!is.na(yes)), mittel_mit = mean(yes, na.rm = TRUE),
    sd_mit = sd(yes, na.rm = TRUE),
    n_ohne = sum(!is.na(no)), mittel_ohne = mean(no, na.rm = TRUE),
    sd_ohne = sd(no, na.rm = TRUE),
    smd = (mittel_mit - mittel_ohne) / pooled_sd
  )
}

characteristics <- c(
  "Alter" = "age", "männlich" = "patient_male", "Krankheitsdauer" = "dauer",
  "Hoehn & Yahr" = "hy_T0", "UPDRS III" = "updrs3_T0", "PDQ-39" = "pdq39_T0",
  "BDI" = "pbdi_T0", "allein lebend" = "lives_alone",
  "Intervention" = "intervention"
)
smd_table <- dplyr::bind_rows(Map(
  describe_participation, names(characteristics), characteristics
))
report("Part 1: with and without participating relative", smd_table,
       "part1_smd.csv")

# 3b) Logistic regression: participates (yes/no) on seven characteristics
PARTICIPATION <- c("age_per10", "patient_male", "duration_per5", "hy_T0",
                   "pdq39_per10", "lives_alone", "intervention")
d1 <- as.data.frame(patients[c("participates", PARTICIPATION)])
participation <- impute(d1) |>
  lapply(fit_logistic, predictors = PARTICIPATION) |>
  pool_fits(n = nrow(d1), n_coef = length(PARTICIPATION) + 1) |>
  dplyr::transmute(term, OR = exp(est), lo = exp(lo), hi = exp(hi), p)
report("Part 1: odds ratios for participation", participation,
       "part1_logit.csv")


# =========================================================
# 4) Part 2: MAIN ANALYSIS, burden of the relatives at baseline
# =========================================================
PREDICTORS <- c("updrs3_per10", "duration_per5", "pdq39_per10", "age_per10",
                "relative_female")

# One complete analysis: impute, fit, pool. Ordinal models are returned as
# odds ratios (above 1 = higher score), linear models in points.
run_baseline <- function(d, label, scale, predictors = PREDICTORS,
                         fit = fit_ordinal, complete_only = FALSE) {
  x <- as.data.frame(d[c("score", predictors)])
  if (complete_only) x <- na.omit(x)
  result <- impute(x) |>
    lapply(fit, predictors = predictors) |>
    pool_fits(n = nrow(x), n_coef = length(predictors) + 1)
  if (identical(fit, fit_ordinal)) {
    result <- dplyr::mutate(result, dplyr::across(c(est, lo, hi), exp))
  }
  dplyr::transmute(result, skala = scale, analyse = label, n = nrow(x),
                   term, est, lo, hi, p)
}

# 4a) Main model for all three scales. Only the ZBI is primary: its five
#     p-values are corrected for multiple testing (Holm).
main <- run_parallel(SCALES, \(s) {
  run_baseline(baseline_data(s), "Hauptanalyse", s)
})
is_zbi <- main$skala == "ZBI"
main$p_holm <- NA_real_
main$p_holm[is_zbi] <- p.adjust(main$p[is_zbi], "holm")
report("Part 2: odds ratios for a higher score (MAIN ANALYSIS)", main,
       "part2_main.csv")

# 4b) Sensitivity analyses for the ZBI, numbered as in the plan (section 8)
zbi <- baseline_data("ZBI")
unclear <- read_manual("checklist.csv")$patient
excluded_in_trial <- read_manual("corrections.csv") |>
  dplyr::filter(feld == "person", aktion == "sensitivitaet") |>
  dplyr::pull(patient)
stopifnot(length(excluded_in_trial) == 12,
          all(excluded_in_trial %in% patients$patient))

with_bdi <- replace(PREDICTORS, PREDICTORS == "pdq39_per10", "bdi_per4")
sensitivity_runs <- list(
  \() run_baseline(zbi, "1 nur vollständige Paare", "ZBI",
                   complete_only = TRUE),
  \() run_baseline(dplyr::filter(zbi, !dplyr::coalesce(off_T0, FALSE)),
                   "2 ohne OFF-Zustand", "ZBI"),
  \() run_baseline(dplyr::filter(zbi, !patient %in% unclear),
                   "3 ohne ungeklärte Einträge", "ZBI"),
  \() run_baseline(zbi, "4 BDI der Betroffenen statt PDQ-39", "ZBI",
                   predictors = with_bdi),
  \() run_baseline(zbi, "5 linear, robuste SE (Punkte ZBI)", "ZBI",
                   fit = fit_linear),
  \() run_baseline(dplyr::filter(zbi, dplyr::coalesce(is_partner, FALSE)),
                   "6 nur Partner:innen", "ZBI"),
  \() run_baseline(dplyr::filter(zbi, !patient %in% excluded_in_trial),
                   "7 ohne Ausschlüsse der Studien-Hauptanalyse", "ZBI")
)
sensitivity <- run_parallel(sensitivity_runs, \(run) run())
report("Part 2: sensitivity analyses, ZBI", sensitivity,
       "part2_sensitivity.csv")

# 4c) Checks of the model, complete pairs only, printed but not saved
check_model <- function(d, predictors, title) {
  d <- na.omit(as.data.frame(d[c("score", predictors)]))

  # Do the predictors overlap too much? Problematic above about 5
  vif <- car::vif(lm(reformulate(predictors, "score"), d))
  print_table(paste0(title, ": variance inflation"),
              dplyr::tibble(term = names(vif), vif = vif))

  # Proportional odds: the odds ratios should be similar at every cut-off
  cutoffs <- quantile(d$score, c(.25, .5, .75))
  by_cutoff <- lapply(cutoffs, \(cutoff) {
    m <- glm(reformulate(predictors, "score > cutoff"), binomial,
             transform(d, cutoff = cutoff))
    dplyr::tibble(cutoff = cutoff, !!!round(exp(coef(m)[-1]), 2))
  })
  print_table(paste0(title, ": odds ratio by cut-off"),
              dplyr::bind_rows(by_cutoff))

  # Does the result depend on a single pair? Leave out one pair at a time
  loo <- sapply(seq_len(nrow(d)),
                \(i) exp(fit_ordinal(d[-i, ], predictors)$est))
  print_table(paste0(title, ": odds ratio when leaving out one pair"),
              dplyr::tibble(term = predictors, min = apply(loo, 1, min),
                            max = apply(loo, 1, max)))
}
check_model(zbi, PREDICTORS, "Part 2 check")


# =========================================================
# 5) Part 3: does burden change together with the patient?
# =========================================================
# Each patient score is split into the mean of the pair over T0 and T6
# ("between": do pairs differ?) and the deviation from it ("within": does the
# burden change when the patient changes?). Part 3 is about "within".

mixed_model_table <- function(m) {
  b <- coef(summary(m))
  q <- qt(.975, b[, "df"])
  dplyr::tibble(term = rownames(b), est = b[, "Estimate"],
                lo = est - q * b[, "Std. Error"],
                hi = est + q * b[, "Std. Error"], p = b[, "Pr(>|t|)"])
}

patients_long <- patients |>
  dplyr::select(patient, group, age_per10, duration_per5, relative_female,
                updrs3_T0, updrs3_T6, pdq39_T0, pdq39_T6) |>
  tidyr::pivot_longer(matches("_T[06]$"), names_to = c(".value", "tp"),
                      names_pattern = "(.*)_(T[06])")

course <- scores |>
  dplyr::filter(scale == "ZBI") |>
  dplyr::select(patient, tp, score) |>
  dplyr::inner_join(patients_long, by = c("patient", "tp")) |>
  na.omit() |>
  dplyr::mutate(
    updrs3_between = mean(updrs3) / 10,
    updrs3_within  = updrs3 / 10 - updrs3_between,
    pdq39_between  = mean(pdq39) / 10,
    pdq39_within   = pdq39 / 10 - pdq39_between,
    .by = patient
  )

m_course <- lmer(
  score ~ updrs3_between + updrs3_within + pdq39_between + pdq39_within +
    tp + group + age_per10 + duration_per5 + relative_female + (1 | patient),
  data = course
)
forms_per_pair <- table(course$patient)
cat("\nPart 3:", length(forms_per_pair), "pairs,", nrow(course), "forms,",
    sum(forms_per_pair == 2), "pairs with both forms; singular fit:",
    isSingular(m_course), "\n")
report("Part 3: ZBI points per 10 points of UPDRS III / PDQ-39",
       mixed_model_table(m_course), "part3_course.csv")


# =========================================================
# 6) Part 4: check of the group comparison
# =========================================================
# The main model is the ANCOVA in 02_longitudinal_anova.R. This mixed model
# also uses pairs with only one form.
check_group_effect <- function(s) {
  covariates <- c("pbdi_T0", "hy_T0", "pdq8_T0", "age")
  d <- scores |>
    dplyr::filter(scale == s) |>
    dplyr::select(patient, tp, score) |>
    dplyr::inner_join(patients, by = "patient") |>
    tidyr::drop_na(dplyr::all_of(covariates))
  m <- lmer(score ~ group * tp + pbdi_T0 + hy_T0 + pdq8_T0 + age +
              (1 | patient), data = d)
  mixed_model_table(m) |>
    dplyr::filter(term == "groupIntervention:tpT6") |>
    dplyr::transmute(skala = s, paare = dplyr::n_distinct(d$patient),
                     boegen = nrow(d), differenz = est, lo, hi)
}
report("Part 4: difference in change (Intervention - Control)",
       dplyr::bind_rows(lapply(SCALES, check_group_effect)),
       "part4_group_check.csv")


# =========================================================
# 7) Addition A: simple correlations at baseline
# =========================================================
# Added later, exploratory. Spearman's rho with 95 % confidence interval
# (Fisher's z transformation).
spearman_ci <- function(x, y) {
  ok   <- complete.cases(x, y)
  n    <- sum(ok)
  rho  <- cor(x[ok], y[ok], method = "spearman")
  half <- 1.96 * sqrt((1 + rho^2 / 2) / (n - 3))
  dplyr::tibble(n, rho, lo = tanh(atanh(rho) - half),
                hi = tanh(atanh(rho) + half))
}

patient_scales <- c(
  "UPDRS III" = "updrs3_T0", "Hoehn & Yahr" = "hy_T0",
  "Krankheitsdauer" = "dauer", "PDQ-39" = "pdq39_T0", "BDI-II" = "pbdi_T0",
  "NMSS" = "nmss_T0", "UPDRS I (nichtmotorisch)" = "updrs1_T0", "Alter" = "age"
)
correlate_scale <- function(s) {
  d <- baseline_data(s)
  dplyr::bind_rows(lapply(names(patient_scales), \(label) {
    dplyr::bind_cols(angehoerige = s, betroffene = label,
                     spearman_ci(d[[patient_scales[label]]], d$score))
  }))
}
report("Addition A: Spearman, patient x relative",
       dplyr::bind_rows(lapply(SCALES, correlate_scale)),
       "addition_a_correlations.csv")

cat("\n### Addition A: overlap of the patient scales (Spearman, pairs)\n")
pairs_only <- dplyr::filter(patients, participates == 1)
print(round(cor(pairs_only[unname(patient_scales)], method = "spearman",
                use = "pairwise"), 2))


# =========================================================
# 8) Addition B: NMSS and BDI-II of the patients instead of PDQ-39
# =========================================================
# Added later, exploratory: same model as in part 2, no p-values.
PREDICTORS_B <- c("updrs3_per10", "duration_per5", "nmss_per20", "bdi_per4",
                  "age_per10", "relative_female")

run_addition_b <- function(s, label, without = NULL, complete_only = FALSE) {
  run_baseline(baseline_data(s), label, s,
               predictors = setdiff(PREDICTORS_B, without),
               complete_only = complete_only)
}
runs_b <- c(
  lapply(SCALES, \(s) \() run_addition_b(s, "B NMSS + BDI-II")),
  lapply(SCALES, \(s) \() run_addition_b(s, "B1 nur NMSS", "bdi_per4")),
  lapply(SCALES, \(s) \() run_addition_b(s, "B2 nur BDI-II", "nmss_per20")),
  \() run_addition_b("ZBI", "B nur vollständige Paare", complete_only = TRUE)
)
addition_b <- run_parallel(runs_b, \(run) run()) |>
  dplyr::select(-p)
report("Addition B: NMSS and BDI-II of the patients", addition_b,
       "addition_b_nmss_bdi.csv")
check_model(zbi, PREDICTORS_B, "Addition B check")


# =========================================================
# 9) Package versions
# =========================================================
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
