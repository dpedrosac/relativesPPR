#!/usr/bin/env Rscript
# =============================================================================
# Script name:  02_longitudinal_anova.R
# Purpose:      Exploratory group comparison at 6 months, adjusted for baseline
#               (analysis_plan.md, part 4).
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       Data/derived/relatives_scores.csv (from 01)
#               Data/derived/patients.csv (from 01a)
# Outputs:      Output/gruppenvergleich_deskriptiv.csv
#               Output/gruppenvergleich_ancova.csv
#               Output/gruppenvergleich_zentrum.csv
#               objects zbi_long, bdi_long, who5_long for older scripts
#
# Usage:        Rscript 02_longitudinal_anova.R
#
# -----------------------------------------------------------------------------
# MODEL
#   score_T6 ~ group + score_T0 + allocation factors, HC3 standard errors.
#   Allocation factors (D-optimal randomisation), patients at T0: BDI-II,
#   Hoehn & Yahr, PDQ-8, age.
#
# -----------------------------------------------------------------------------
# MISSING DATA
#   - Single answers: prorated in 01_clean_baseline.R.
#   - Whole questionnaires: not imputed. The ANCOVA uses pairs with both
#     forms; the mixed model in 01c_main_analysis.R also uses pairs with
#     one form.
#
# -----------------------------------------------------------------------------
# CHECKS
#   - Ordinal regression with the same variables (skewed scores).
#   - Range of the group effect when leaving out single pairs.
#   - Study centre as an additional covariate, as in the main trial.
#
# -----------------------------------------------------------------------------
# CHANGES
#   2026-12-27: **[CHANGES RESULTS]** ANCOVA replaces the mixed ANOVA. The
#     file name is kept because older scripts source it.
#   2026-12-27: sensitivity analysis with study centre added.
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

# =========================================================
# 0) Load setup and data
# =========================================================
source("00_setup.R")

scores   <- readr::read_csv("Data/derived/relatives_scores.csv",
                            show_col_types = FALSE)
patients <- readr::read_csv("Data/derived/patients.csv",
                            show_col_types = FALSE)

SCALES     <- c("ZBI", "BDI-II", "WHO-5")
COVARIATES <- c("pbdi_T0", "hy_T0", "pdq8_T0", "age")


# =========================================================
# 1) Long format: only for older scripts, not used below
# =========================================================
make_long <- function(s, label) {
  scores |>
    dplyr::filter(scale == s) |>
    dplyr::inner_join(df_pat, by = c("patient" = "patient_id")) |>
    dplyr::transmute(
      patient,
      time = factor(tp, levels = c("T0", "T6"), labels = c("pre", "post")),
      score, when_dt = as.POSIXct(date), group, instrument = label
    )
}

zbi_long  <- make_long("ZBI",    "ZBI")
bdi_long  <- make_long("BDI-II", "BDI-II (0–63)")
who5_long <- make_long("WHO-5",  "WHO-5 (0–100 %)")
crf_long  <- NULL   # the export contains no fatigue items


# =========================================================
# 2) One row per pair
# =========================================================
pairs_wide <- scores |>
  dplyr::select(patient, scale, tp, score) |>
  tidyr::pivot_wider(names_from = tp, values_from = score) |>
  dplyr::inner_join(
    dplyr::select(patients, patient, group, zentrum, dplyr::all_of(COVARIATES)),
    by = "patient"
  ) |>
  dplyr::mutate(group = factor(group, levels = c("Control", "Intervention")))

analysis_data <- function(s) {
  d <- dplyr::filter(pairs_wide, scale == s)
  as.data.frame(d[stats::complete.cases(d[c("T0", "T6", COVARIATES)]), ])
}


# =========================================================
# 3) Description of the analysed pairs
# =========================================================
descriptives <- lapply(SCALES, analysis_data) |>
  dplyr::bind_rows() |>
  dplyr::summarise(
    n         = dplyr::n(),
    mean_T0   = mean(T0), median_T0 = stats::median(T0),
    mean_T6   = mean(T6), median_T6 = stats::median(T6),
    .by = c(scale, group)
  ) |>
  dplyr::arrange(match(scale, SCALES), group)


# =========================================================
# 4) ANCOVA with robust standard errors, plus checks
# =========================================================
# Comment: with respect to previous versions, this is a slightly
# different model. Instead of looking for different changes for
# the groups, it controls for differences in T0 and checks for
# differences at T6.

TERM <- "groupIntervention"

# extra: further covariates, e.g. the study centre
fit_ancova <- function(d, extra = NULL) {
  stats::lm(stats::reformulate(c("group", "T0", COVARIATES, extra), "T6"), d)
}

# Coefficients with HC3 standard errors and 95 % confidence intervals,
# one row per term
robust_ci <- function(m) {
  b  <- stats::coef(m)
  se <- sqrt(diag(sandwich::vcovHC(m, "HC3")))
  q  <- stats::qt(.975, m$df.residual)
  cbind(estimate = b, se_HC3 = se,
        conf.low = b - q * se, conf.high = b + q * se)
}

compare_groups <- function(s) {
  d  <- analysis_data(s)
  ci <- robust_ci(fit_ancova(d))[TERM, ]

  loo <- vapply(
    seq_len(nrow(d)),
    \(i) stats::coef(fit_ancova(d[-i, ]))[[TERM]],
    numeric(1)
  )

  o <- ordinal::clm(
    stats::reformulate(c("group", "T0", COVARIATES), "y"),
    data = transform(d, y = factor(round(T6, 4), ordered = TRUE))
  )
  if (o$convergence$code != 0) stop("Ordinal model did not converge: ", s)
  oc <- stats::coef(summary(o))[TERM, ]

  dplyr::tibble(
    scale = s, n_control = sum(d$group == "Control"),
    n_intervention = sum(d$group == "Intervention"),
    difference = ci[["estimate"]],
    conf.low = ci[["conf.low"]], conf.high = ci[["conf.high"]],
    loo_min = min(loo), loo_max = max(loo),
    ordinal_or = exp(oc[[1]]),
    ordinal_low = exp(oc[[1]] - 1.96 * oc[[2]]),
    ordinal_high = exp(oc[[1]] + 1.96 * oc[[2]])
  )
}

# Show the fitted model in the terminal: equation and all coefficients.
print_model <- function(s) {
  d <- analysis_data(s)
  m <- fit_ancova(d)
  b <- stats::coef(m)

  terms <- sprintf("%s %.2f*%s", ifelse(b[-1] < 0, "-", "+"), abs(b[-1]),
                   names(b)[-1])
  cat("\n---- ", s, " (n = ", nrow(d), " pairs) ----\n", sep = "")
  cat("Model:  ", deparse1(stats::formula(m)), "\n", sep = "")
  cat("Fitted: T6 = ", sprintf("%.2f", b[1]), " ",
      paste(terms, collapse = " "), "\n\n", sep = "")
  print(round(robust_ci(m), 2))
}
invisible(lapply(SCALES, print_model))

ancova_table <- dplyr::bind_rows(lapply(SCALES, compare_groups))


# =========================================================
# 5) Sensitivity analysis: study centre as covariate
# =========================================================
# Added after the results of the group comparison were known. Both rows use
# the same pairs (centre known), so that they differ only in the adjustment.
fit_centre <- function(s) {
  d <- analysis_data(s)
  d <- d[!is.na(d$zentrum), ]
  models <- list(
    "without centre" = fit_ancova(d),
    "with centre"    = fit_ancova(d, extra = "zentrum")
  )
  dplyr::bind_rows(lapply(names(models), \(label) {
    ci <- robust_ci(models[[label]])[TERM, ]
    dplyr::tibble(
      scale = s, model = label, n = nrow(d),
      n_hamburg = sum(d$zentrum == "Hamburg"),
      difference = ci[["estimate"]],
      conf.low = ci[["conf.low"]], conf.high = ci[["conf.high"]]
    )
  }))
}

centre_table <- dplyr::bind_rows(lapply(SCALES, fit_centre))


# =========================================================
# 6) Save
# =========================================================
if (!dir.exists("Output")) dir.create("Output", recursive = TRUE)
readr::write_csv(descriptives, "Output/gruppenvergleich_deskriptiv.csv")
readr::write_csv(ancova_table, "Output/gruppenvergleich_ancova.csv")
readr::write_csv(centre_table, "Output/gruppenvergleich_zentrum.csv")

round_print <- function(d) {
  d <- dplyr::mutate(
    d, dplyr::across(dplyr::where(is.numeric), \(x) round(x, 2))
  )
  print(as.data.frame(d))
}
round_print(descriptives)
cat("\nDifference at T6 (Intervention - Control), adjusted for baseline:\n")
round_print(ancova_table)
cat("\nSame comparison with study centre (sensitivity analysis):\n")
round_print(centre_table)
