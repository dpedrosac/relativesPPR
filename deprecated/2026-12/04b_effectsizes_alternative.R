#!/usr/bin/env Rscript
# =============================================================================
# Script name:  04b_effectsizes_alternative.R
# Purpose:      Alternative to 04: effect sizes for ZBI, BDI-II and WHO-5
#               pooled over the multiple imputations from 02b, for persons with
#               both forms.
# Status:       documentation only, not part of run_all.R. Do not report its
#               results; see README.md for the reason and the replacement.
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       objects scales and mids; 02b_imputation_alternative.R is
#               sourced if they are absent (takes a good minute)
# Outputs:      Output/effektstaerken_alternative.csv
#               Output/leave_one_out.csv
#
# Usage:        Rscript 04b_effectsizes_alternative.R
#
# -----------------------------------------------------------------------------
# DIFFERENCES FROM 04
#   - Missing ZBI items come from multiple imputation instead of the group
#     mean.
#   - Outliers are not deleted. Robust regression gives extreme values less
#     weight, and leave-one-out shows how much the effect depends on a single
#     person.
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

# Liefert scales (Items je Bogen) und mids (Imputationen); dauert gut 1 Minute
if (!exists("scales") || !exists("mids")) source("deprecated/2026-12/02b_imputation_alternative.R")

# 1) Pre/post-Tabelle je Imputation (ohne fehlende Items: ein einziger Datensatz)
wide_sets <- function(name) {
  s <- scales[[name]]
  items <- if (is.null(mids[[name]])) {
    list(s$d[s$items])
  } else {
    lapply(seq_len(mids[[name]]$m), \(k) {
      mice::complete(mids[[name]], k)[paste0("i", seq_along(s$items))]
    })
  }
  lapply(items, \(x) {
    s$d |>
      dplyr::transmute(patient, group, time, score = rowSums(x) * s$factor) |>
      tidyr::pivot_wider(names_from = time, values_from = score) |>
      dplyr::filter(!is.na(pre), !is.na(post)) |>
      dplyr::mutate(delta = post - pre)
  })
}

# 2) Kennwerte in einem Datensatz: Schätzer und Standardfehler
effects_one <- function(w) {
  dz <- function(x) {
    n <- length(x)
    z <- mean(x) / sd(x)
    c(z, sqrt(1 / n + z^2 / (2 * (n - 1))))
  }
  x0 <- w$delta[w$group == "Control"]
  x1 <- w$delta[w$group == "Intervention"]
  n0 <- length(x0)
  n1 <- length(x1)
  sp <- sqrt(((n0 - 1) * var(x0) + (n1 - 1) * var(x1)) / (n0 + n1 - 2))
  g  <- (mean(x1) - mean(x0)) / sp * (1 - 3 / (4 * (n0 + n1) - 9))

  ancova <- summary(lm(post ~ pre + group, data = w))$coefficients
  robust <- summary(MASS::rlm(post ~ pre + group, data = w, maxit = 200))$coefficients

  rbind(
    "dz Kontrolle"                   = dz(x0),
    "dz Intervention"                = dz(x1),
    "Hedges g (Veränderung)"         = c(g, sqrt(1 / n0 + 1 / n1 + g^2 / (2 * (n0 + n1 - 2)))),
    "ANCOVA: Punkte I - K"           = ancova["groupIntervention", 1:2],
    "Robuste ANCOVA: Punkte I - K"   = robust["groupIntervention", 1:2]
  )
}

# 3) Poolen nach Rubin
pool_effects <- function(name) {
  sets <- wide_sets(name)
  res  <- lapply(sets, effects_one)
  n    <- table(sets[[1]]$group)
  purrr::map(rownames(res[[1]]), \(m) {
    q <- vapply(res, \(r) r[m, 1], numeric(1))
    u <- vapply(res, \(r) r[m, 2]^2, numeric(1))
    if (length(q) > 1) {
      p <- mice::pool.scalar(q, u, n = sum(n), k = 3)
      est <- p$qbar; se <- sqrt(p$t); df <- p$df
    } else {
      est <- q; se <- sqrt(u); df <- sum(n) - 3
    }
    tibble::tibble(
      scale = name, metric = m, estimate = est, se = se,
      conf.low = est - qt(.975, df) * se, conf.high = est + qt(.975, df) * se,
      n_control = n[["Control"]], n_intervention = n[["Intervention"]]
    )
  }) |> dplyr::bind_rows()
}

effects <- purrr::map(names(scales), pool_effects) |> dplyr::bind_rows()
print(as.data.frame(dplyr::mutate(effects, dplyr::across(where(is.numeric), \(x) round(x, 2)))))

# 4) Leave-one-out: Gruppenunterschied der Veränderung ohne jeweils eine Person
#    (Veränderung je Person über die Imputationen gemittelt)
leave_one_out <- function(name) {
  w <- dplyr::bind_rows(wide_sets(name)) |>
    dplyr::summarise(delta = mean(delta), .by = c(patient, group))
  did <- function(d) mean(d$delta[d$group == "Intervention"]) - mean(d$delta[d$group == "Control"])
  w |>
    dplyr::mutate(
      scale       = name,
      did_all     = did(w),
      did_without = vapply(seq_len(nrow(w)), \(i) did(w[-i, ]), numeric(1)),
      influence   = did_all - did_without
    ) |>
    dplyr::arrange(dplyr::desc(abs(influence)))
}

loo <- purrr::map(names(scales), leave_one_out) |> dplyr::bind_rows()
print(as.data.frame(dplyr::summarise(
  loo, did_all = did_all[1], min = min(did_without), max = max(did_without), .by = scale
)))

if (!dir.exists("Output")) dir.create("Output")
readr::write_csv(effects, "Output/effektstaerken_alternative.csv")
readr::write_csv(loo, "Output/leave_one_out.csv")
