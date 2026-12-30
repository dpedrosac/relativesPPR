#!/usr/bin/env Rscript
# =============================================================================
# Script name:  15_indirect_effects.R
# Purpose:      EXPLORATORY additions C and D of analysis_plan.md, specified
#               before they were computed. C: indirect effect (intervention ->
#               condition of the patient -> relative). D: effect by baseline
#               score of the relative (group x T0).
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       Data/derived/patients.csv (from 01a), relatives_scores.csv
#               (from 01)
# Outputs:      Output/results/addition_c_indirect.csv
#               Output/results/addition_d_baseline_score.csv
#
# Usage:        Rscript 15_indirect_effects.R
#
# -----------------------------------------------------------------------------
# HOW TO READ
#   Addition C asks whether the intervention reaches the relatives through the
#   patients:
#
#       intervention --(a)--> patient at T6 --(b)--> relative at T6
#             \------------------(direct)---------------^
#
#       indirect effect = a * b        total effect = a * b + direct
#
#   Addition D asks whether the intervention works differently in relatives
#   with a high or a low score at T0.
#   Both report estimates with 95 % intervals and no p-values.
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

source("00_setup.R")


# =========================================================
# 0) Settings and small helpers
# =========================================================
SEED        <- 20251130
N_BOOTSTRAP <- 5000
SCALES      <- c("ZBI", "BDI-II", "WHO-5")               # relatives
MEDIATORS   <- c("PDQ-39" = "pdq39", "NMSS" = "nmss",    # patients
                 "BDI-II" = "pbdi")
OUT_DIR     <- "Output/results"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Parallel computing saves time but is not available on Windows
N_CORES <- if (.Platform$OS.type == "windows") 1 else 4

# Print a result and write it to Output/results/
report <- function(title, d, file) {
  readr::write_csv(d, file.path(OUT_DIR, file))
  cat("\n###", title, "\n")
  d <- dplyr::mutate(d, dplyr::across(dplyr::where(is.numeric),
                                      \(x) round(x, 2)))
  print(as.data.frame(d), row.names = FALSE)
}


# =========================================================
# 1) Data: one row per relative and scale
# =========================================================
patients <- readr::read_csv("Data/derived/patients.csv",
                            show_col_types = FALSE)

pairs <- readr::read_csv("Data/derived/relatives_scores.csv",
                         show_col_types = FALSE) |>
  dplyr::select(patient, scale, tp, score) |>
  tidyr::pivot_wider(names_from = tp, values_from = score,
                     names_prefix = "relative_") |>
  dplyr::inner_join(patients, by = "patient") |>
  dplyr::mutate(intervention = as.integer(group == "Intervention"))


# =========================================================
# 2) Addition C: indirect effect through the patient
# =========================================================
COVARIATES <- c("patient_T0", "relative_T0", "age", "hy_T0")

# Complete pairs for one patient scale (mediator) and one relative scale.
# A matrix instead of a data frame makes the 5000 repetitions fast.
mediation_data <- function(mediator, s) {
  pairs |>
    dplyr::filter(scale == s) |>
    dplyr::transmute(
      intervention,
      patient_T0  = .data[[paste0(MEDIATORS[[mediator]], "_T0")]],
      patient_T6  = .data[[paste0(MEDIATORS[[mediator]], "_T6")]],
      relative_T0, relative_T6, age, hy_T0
    ) |>
    na.omit() |>
    as.matrix()
}

# Linear regression, coefficients only (the fast core of lm())
fit_coefs <- function(d, outcome, predictors) {
  X <- cbind(1, d[, predictors])
  setNames(.lm.fit(X, d[, outcome])$coefficients, c("(Intercept)", predictors))
}

# Two regressions give the paths of the diagram in the header
estimate_paths <- function(d) {
  patient_model  <- fit_coefs(d, "patient_T6", c("intervention", COVARIATES))
  relative_model <- fit_coefs(d, "relative_T6",
                              c("intervention", COVARIATES, "patient_T6"))
  a      <- patient_model[["intervention"]]
  b      <- relative_model[["patient_T6"]]
  direct <- relative_model[["intervention"]]
  c(a = a, b = b, direkt = direct, indirekt = a * b, gesamt = a * b + direct)
}

# Bootstrap: a * b has no simple formula for its interval. The pairs are
# therefore drawn again 5000 times (with replacement, within each group) and
# the paths estimated each time. The middle 95 % of the results are the
# interval.
bootstrap_ci <- function(d, seed) {
  set.seed(seed)
  control      <- which(d[, "intervention"] == 0)
  intervention <- which(d[, "intervention"] == 1)
  draws <- replicate(N_BOOTSTRAP, {
    rows <- c(sample(control, replace = TRUE),
              sample(intervention, replace = TRUE))
    estimate_paths(d[rows, ])
  })
  apply(draws, 1, quantile, c(.025, .975))
}

run_mediation <- function(mediator, s, seed) {
  d   <- mediation_data(mediator, s)
  est <- estimate_paths(d)

  # Check the fast regression against lm()
  reference <- coef(lm(relative_T6 ~ ., as.data.frame(d)))
  stopifnot(all.equal(est[["b"]], reference[["patient_T6"]]))

  ci <- bootstrap_ci(d, seed)
  dplyr::tibble(mediator = mediator, ziel = s, n = nrow(d),
                effekt = names(est), est = est, lo = ci[1, ], hi = ci[2, ])
}

# All nine combinations; PDQ-39 -> ZBI is the one of main interest
combinations <- expand.grid(mediator = names(MEDIATORS), scale = SCALES,
                            stringsAsFactors = FALSE)
results <- parallel::mclapply(seq_len(nrow(combinations)), \(i) {
  run_mediation(combinations$mediator[i], combinations$scale[i],
                seed = SEED + i)
}, mc.cores = N_CORES)
if (any(vapply(results, inherits, logical(1), "try-error"))) {
  stop("Error in the bootstrap")
}
indirect <- dplyr::bind_rows(results)

# Path b of the BDI-II also per 4 points, about the size of the smallest
# clinically relevant change (see analysis_plan.md)
b_per_4_points <- indirect |>
  dplyr::filter(mediator == "BDI-II", effekt == "b") |>
  dplyr::mutate(effekt = "b je 4 Punkte",
                dplyr::across(c(est, lo, hi), \(x) 4 * x))

report("Addition C: paths with 95 % bootstrap interval",
       dplyr::bind_rows(indirect, b_per_4_points), "addition_c_indirect.csv")


# =========================================================
# 3) Addition D: does the effect depend on the score at T0?
# =========================================================
# Same ANCOVA as in 02_longitudinal_anova.R plus the interaction
# intervention x score at T0. The score at T0 is centred: the coefficient of
# "intervention" is then the group difference for relatives who start exactly
# at the value `center`.
MODEL_D <- relative_T6 ~ intervention * start +
  pbdi_T0 + hy_T0 + pdq8_T0 + age

# One coefficient with robust 95 % interval (HC3). loo_min and loo_max: smallest
# and largest estimate when single pairs are left out one at a time.
estimate_term <- function(d, center, term) {
  d   <- dplyr::mutate(d, start = (relative_T0 - center) / 10)
  m   <- lm(MODEL_D, d)
  est <- coef(m)[[term]]
  se  <- sqrt(diag(sandwich::vcovHC(m, "HC3")))[[term]]
  t   <- qt(.975, m$df.residual)
  loo <- vapply(seq_len(nrow(d)),
                \(i) coef(lm(MODEL_D, d[-i, ]))[[term]], numeric(1))
  dplyr::tibble(est, lo = est - t * se, hi = est + t * se,
                loo_min = min(loo), loo_max = max(loo))
}

effect_by_baseline <- function(s) {
  d <- pairs |>
    dplyr::filter(scale == s) |>
    dplyr::select(relative_T6, relative_T0, intervention, pbdi_T0, hy_T0,
                  pdq8_T0, age) |>
    na.omit()

  # Group difference at a low, middle and high score at T0
  start <- quantile(d$relative_T0, c(.25, .5, .75))
  labels <- dplyr::tibble(
    skala = s, n = nrow(d), wert_T0 = c(NA, start),
    groesse = c("Interaktion je 10 Punkte T0",
                "Gruppeneffekt bei T0 = Q1",
                "Gruppeneffekt bei T0 = Median",
                "Gruppeneffekt bei T0 = Q3")
  )
  estimates <- dplyr::bind_rows(
    estimate_term(d, start[[2]], "intervention:start"),
    estimate_term(d, start[[1]], "intervention"),
    estimate_term(d, start[[2]], "intervention"),
    estimate_term(d, start[[3]], "intervention")
  )
  dplyr::bind_cols(labels, estimates)
}

report("Addition D: group difference by score at T0",
       dplyr::bind_rows(lapply(SCALES, effect_by_baseline)),
       "addition_d_baseline_score.csv")
