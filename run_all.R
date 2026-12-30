#!/usr/bin/env Rscript
# =============================================================================
# Script name:  run_all.R
# Purpose:      Runs complete analysis in the correct order, with checks
#               before the start and after each script terminats.
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       raw data in Data/, listed in section 2
# Outputs:      Output/logs/<script>.log; the results are written by the
#               scripts it calls
#
# Usage:        Rscript run_all.R
#
# -----------------------------------------------------------------------------
# HOW IT WORKS
#   - Each script runs in its own R process, so no script can depend on
#     objects or packages left behind by another.
#   - A script only counts as successful if it has written all of its
#     expected output files during this run.
#   - Earlier scripts kept for documentation only are not included (see
#     README.md).
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

# ---- 1. Scripts in order, with their expected output ----
DER <- "Data/derived"
OUT <- "Output"
DRA <- "Output/entwurf"

STEPS <- list(
  "01_clean_baseline.R" = file.path(DER, c(
    "patients_nmss_bdi.csv", "relatives_scores.csv", "relatives_baseline.csv")),
  "01a_prepare_patients.R" = file.path(DER, "patients.csv"),
  "01b_table1.R" = file.path(OUT, c("table1_paare.html", "table1_paare.csv")),
  "01c_main_analysis.R" = file.path(DRA, c(
    "teil1_smd.csv", "teil1_logit.csv", "teil2_haupt.csv",
    "teil2_sensitivitaet.csv", "teil3.csv", "teil4.csv",
    "zusatz_korrelationen.csv", "zusatz_nmss_bdi.csv", "sessionInfo.txt")),
  "02_longitudinal_anova.R" = file.path(OUT, c(
    "gruppenvergleich_deskriptiv.csv", "gruppenvergleich_ancova.csv",
    "gruppenvergleich_zentrum.csv")),
  "15_indirect_effects.R" = file.path(DRA, c(
    "zusatz_indirekt.csv", "zusatz_ausgangsbelastung.csv")),
  "16_figures.R" = file.path(OUT, "figures", paste0(
    rep(c("fig1_predictors", "fig2_pdq39", "fig3_course", "fig4_correlations"),
        each = 2), c(".pdf", ".png")))
)

# ---- 2. Check requirements before starting ----
INPUTS <- c(
  "00_setup.R", names(STEPS),
  file.path("Data/exports_demapped_251013", c(
    paste0("cleaned_export_qform_5_2025-10-13-09-54_", c(12, 15, 16, 27),
           "_demapped.csv"),
    "export_patients_5_2025-10-13-09-52_demapped.csv")),
  file.path("Data/patients_raw", c(
    "bdi_new.csv", "nmss_raw.csv", "hoehnyahr_new.csv", "updrs_new.csv",
    "pdq39_sortiert_Final.csv", "randomisation_table.csv",
    "cleaned_export_qform_5_2025-10-13-09-54_30_demapped.csv")),
  file.path("Data/manual", c("korrekturen.csv", "pruefliste.csv"))
)

PACKAGES <- c(
  "readr", "dplyr", "lubridate", "janitor", "broom", "gtsummary", "gt",
  "stringr", "tidyr", "survival", "tableone", "rlang", "purrr", "glmmTMB",
  "ggplot2", "scales", "afex", "mice", "ordinal", "lmerTest", "sandwich", "car",
  "patchwork", "ragg", "systemfonts", "tibble"
)

absent <- INPUTS[!file.exists(INPUTS)]
if (length(absent)) {
  stop("Files not found (start from the project folder):\n  ",
       paste(absent, collapse = "\n  "), call. = FALSE)
}
missing_pkgs <- PACKAGES[!nzchar(vapply(PACKAGES, \(p) system.file(package = p), ""))]
if (length(missing_pkgs)) {
  stop("Please install: ", paste(missing_pkgs, collapse = ", "), call. = FALSE)
}

# ---- 3. Run ----
LOG_DIR <- file.path(OUT, "logs")
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
RSCRIPT <- file.path(R.home("bin"), "Rscript")

run_step <- function(script, i) {
  log_file <- file.path(LOG_DIR, sub("\\.R$", ".log", script))
  cat(sprintf("[%d/%d] %-28s", i, length(STEPS), script))
  start  <- Sys.time()
  status <- system2(RSCRIPT, shQuote(script), stdout = log_file, stderr = log_file)
  secs   <- as.numeric(difftime(Sys.time(), start, units = "secs"))

  files <- STEPS[[script]]
  # 2 s tolerance: some file systems store coarse time stamps
  stale <- files[!file.exists(files) | file.mtime(files) < start - 2]

  if (status != 0 || length(stale)) {
    cat(" FAILED\n\n")
    log_lines <- readLines(log_file, warn = FALSE)
    cat(utils::tail(log_lines, 15), sep = "\n")
    stop(script, if (status != 0) " stopped with an error." else
      paste0(" did not write: ", paste(stale, collapse = ", ")),
      "\n  Full log: ", log_file, call. = FALSE)
  }
  cat(sprintf(" ok  %5.1f s\n", secs))
}

for (i in seq_along(STEPS)) run_step(names(STEPS)[i], i)
cat("\nAll steps finished. Results: Output/ and Output/entwurf/\n")
