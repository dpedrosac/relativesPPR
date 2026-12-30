#!/usr/bin/env Rscript
# =============================================================================
# Script name:  00_setup.R
# Purpose:      Shared setup, loaded by the other scripts: checks and loads
#               packages, reads questionnaires of the relatives and the
#               trial arm of the patients, provides helper functions. No scores
#               and no statistics are computed, no files written.
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       Data/exports_demapped_251013/ (export of 2025-10-13)
#                 ..._12_demapped.csv      WHO-5 of the relatives
#                 ..._15_demapped.csv      BDI-II of the relatives
#                 ..._16_demapped.csv      ZBI of the relatives
#                 ..._27_demapped.csv      characteristics of the relatives
#                 export_patients_...csv   patient ID and trial arm
# Outputs:      no files; objects in the workspace:
#                 who5_raw, bdi_raw, zbi_raw, crf_raw   questionnaires
#                 df_pat                                patient_id, group
#
# Usage:        source("00_setup.R")   # from the project folder
#
# -----------------------------------------------------------------------------
# HELPERS
#   - In use: read_latest(), detect_patient_id_col(), parse_any_datetime(),
#     get_when(), get_bdi_items().
#   - Only for scripts kept as documentation: add_pre_post() (03, 04).
#
# -----------------------------------------------------------------------------
# CHANGES
#   2026-12-24: **[CHANGES RESULTS]** get_when() uses the completion date
#     (postmark) instead of the date of data entry.
#   2026-12-27: missing packages stop the script with a message; they are no
#     longer installed automatically.
#   2026-12-27: impute_scale() moved to 03_plots_main_analysis.R and
#     recode_zbi_item() removed. Neither is needed any more since this version:
#     01_clean_baseline.R prorates single missing answers (prorated_sum()).
#     02b_imputation_alternative.R holds the tested alternative, multiple
#     imputation of single answers. Both scripts are in deprecated/2026-12/.
#     Last commit with both functions here: c925594.
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

# =========================================================
# 0) Check and load all packages
# =========================================================

pkgs <- c(
  "readr", "dplyr", "lubridate", "janitor", "broom",
  "gtsummary", "gt", "stringr", "tidyr",
  "survival", "tableone", "rlang", "purrr",
  "glmmTMB", "ggplot2", "scales", "afex"
)

# Packages are never installed without asking; the message says what to run
missing_pkgs <- pkgs[!nzchar(vapply(pkgs, \(p) system.file(package = p), ""))]
if (length(missing_pkgs) > 0) {
  stop("Missing package(s): ", paste(missing_pkgs, collapse = ", "),
       "\n  Install with: install.packages(c(",
       paste(sprintf('"%s"', missing_pkgs), collapse = ", "), "))",
       call. = FALSE)
}

invisible(lapply(pkgs, library, character.only = TRUE))

options(dplyr.summarise.inform = FALSE)


# =========================================================
# 1) Helpers
#      read_latest()            read one CSV export
#      detect_patient_id_col()  find the patient ID column
#      parse_any_datetime()     dates in any format to POSIXct
#      get_when()               completion date of a form
#      add_pre_post()           label first and last form (only 03, 04)
#      get_bdi_items()          BDI-II item columns
# =========================================================

# Directory containing the latest CSV exports (2025-10-13)
data_dir <- normalizePath(
  "Data/exports_demapped_251013",
  winslash  = "/",
  mustWork  = FALSE
)

# ---- read_latest(): read one CSV export (raw data) ----
read_latest <- function(filename) {
  # Read a CSV from the data directory with robust encoding and NA handling
  readr::read_csv(
    file.path(data_dir, filename),
    locale         = readr::locale(encoding = "UTF-8"),  # fallback: "Latin1"
    na             = c("", "NA", "NaN", "NULL"),
    guess_max      = 100000,
    show_col_types = FALSE
  ) |>
    janitor::clean_names()
}


# ---- detect_patient_id_col(): find the patient ID column ----
detect_patient_id_col <- function(df) {
  # Returns the first matching candidate column name for patient ID
  candidates <- c("patient", "patient_id", "pat_id", "pid", "id_patient", "id")
  hit <- intersect(candidates, names(df))

  if (length(hit) == 0) {
    stop(
      "No patient ID column found. Available columns: ",
      paste(names(df), collapse = ", ")
    )
  }

  hit[1]
}


# ---- parse_any_datetime(): dates in any format to POSIXct ----
# Supports: ISO, German d.m.Y, m/d/Y, and Excel serial numbers.

parse_any_datetime <- function(x, tz = "UTC") {

  if (inherits(x, "POSIXct")) return(x)
  if (inherits(x, "Date"))    return(as.POSIXct(x, tz = tz))
  if (is.factor(x))           x <- as.character(x)

  # Excel serial numbers (plausible range ~1997–2120)
  if (is.numeric(x)) {
    ok  <- !is.na(x) & x > 10000 & x < 80000
    out <- rep(NA_real_, length(x))
    out[ok] <- as.numeric(
      as.POSIXct(as.Date(x[ok], origin = "1899-12-30"), tz = tz)
    )
    return(as.POSIXct(out, origin = "1970-01-01", tz = tz))
  }

  x <- as.character(x)

  # Broad parser covering German and ISO formats, with and without time
  p <- suppressWarnings(lubridate::parse_date_time(
    x,
    orders = c(
      "Ymd HMS", "Ymd HM", "Ymd",
      "Y-m-d H:M:S", "Y-m-d H:M", "Y-m-d",
      "dmY HMS", "dmY HM", "dmY",
      "d.m.Y H:M:S", "d.m.Y H:M", "d.m.Y",
      "mdY HMS", "mdY HM", "mdY",
      "m/d/Y H:M:S", "m/d/Y H:M", "m/d/Y"
    ),
    tz    = tz,
    quiet = TRUE
  ))

  # Fallback: try standard single-format parsers if all NA
  if (all(is.na(p))) {
    p <- suppressWarnings(lubridate::ymd(x, tz = tz, quiet = TRUE))
    if (all(is.na(p))) p <- suppressWarnings(lubridate::dmy(x, tz = tz, quiet = TRUE))
    if (all(is.na(p))) p <- suppressWarnings(lubridate::mdy(x, tz = tz, quiet = TRUE))
    if (!all(is.na(p))) return(as.POSIXct(p, tz = tz))
  }

  as.POSIXct(p, tz = tz)
}


# ---- get_when(): completion date of a form (column when_dt) ----
# Uses the completion date ("Ausgefüllt am / Poststempeldatum") if available.
# `authored` is only the date of data entry, which can be months later.
# Falls back to row-number ordering per patient if no date found.

get_when <- function(df, tz = "UTC") {

  # Preferred: completion date of the questionnaire (dd.mm.yyyy)
  fill_col <- grep("ausgefullt_am_poststempeldatum$", names(df), value = TRUE)
  if (length(fill_col) == 1) {
    df$when_dt <- as.POSIXct(as.Date(df[[fill_col]], format = "%d.%m.%Y"), tz = tz)
    if (anyNA(df$when_dt)) stop("Missing or unreadable completion date in ", fill_col)
    return(df)
  }

  candidates <- intersect(
    c("when_dt", "authored", "created_at", "created",
      "timestamp", "time", "date", "datum", "submitted_at"),
    names(df)
  )

  # No date column available: use row order as fallback
  if (length(candidates) == 0) {
    id_col <- detect_patient_id_col(df)
    return(
      df |>
        dplyr::group_by(dplyr::across(dplyr::all_of(id_col))) |>
        dplyr::mutate(
          when_dt = as.POSIXct(dplyr::row_number(), origin = "1970-01-01", tz = tz)
        ) |>
        dplyr::ungroup()
    )
  }

  # Parse each candidate column and coalesce results
  dd <- df
  for (v in candidates) {
    dd[[paste0(v, "_dt")]] <- parse_any_datetime(dd[[v]], tz = tz)
  }

  dt_cols      <- paste0(candidates, "_dt")
  dd$when_dt   <- purrr::reduce(dd[dt_cols], dplyr::coalesce)

  # Second fallback: if all parsed values are NA, use row order
  if (all(is.na(dd$when_dt))) {
    id_col <- detect_patient_id_col(dd)
    dd <- dd |>
      dplyr::group_by(dplyr::across(dplyr::all_of(id_col))) |>
      dplyr::mutate(
        when_dt = as.POSIXct(dplyr::row_number(), origin = "1970-01-01", tz = tz)
      ) |>
      dplyr::ungroup()
  }

  dd
}


# ---- add_pre_post(): label first and last form (only used by 03, 04) ----
add_pre_post <- function(df_long, time_col = "when_dt", id_col = NULL) {
  # Labels first row per patient as "pre" and last as "post".
  # Rows in between and patients with a single row are dropped.

  stopifnot(time_col %in% names(df_long))

  if (is.null(id_col)) id_col <- detect_patient_id_col(df_long)

  df_long |>
    dplyr::filter(!is.na(.data[[time_col]])) |>
    dplyr::arrange(.data[[id_col]], .data[[time_col]]) |>
    dplyr::group_by(.data[[id_col]]) |>
    dplyr::mutate(
      rk   = dplyr::row_number(),
      mrk  = max(rk),
      time = dplyr::case_when(
        mrk == 1  ~ "single",
        rk  == 1  ~ "pre",
        rk  == mrk ~ "post",
        TRUE       ~ NA_character_
      )
    ) |>
    dplyr::ungroup() |>
    dplyr::filter(time %in% c("pre", "post")) |>
    dplyr::mutate(time = factor(time, levels = c("pre", "post")))
}


# ---- get_bdi_items(): BDI-II item columns ----
get_bdi_items <- function(df) {
  # Returns column names matching BDI item pattern, excluding id25_* range
  names(df)[
    stringr::str_detect(names(df), "^id\\d{1,2}_\\d+") &
      !stringr::str_detect(names(df), "^id25_")
  ]
}


# =========================================================
# 2) Read data: WHO-5, BDI-II, ZBI, characteristics of the relatives (crf_raw)
#    and trial arm of the patients (df_pat)
# =========================================================

who5_raw <- read_latest("cleaned_export_qform_5_2025-10-13-09-54_12_demapped.csv")
bdi_raw  <- read_latest("cleaned_export_qform_5_2025-10-13-09-54_15_demapped.csv")
zbi_raw  <- read_latest("cleaned_export_qform_5_2025-10-13-09-54_16_demapped.csv")
crf_raw  <- read_latest("cleaned_export_qform_5_2025-10-13-09-54_27_demapped.csv")

df_pat <- read_latest("export_patients_5_2025-10-13-09-52_demapped.csv") |>
  dplyr::mutate(
    group = dplyr::if_else(active, "Intervention", "Control", missing = "Control"),
    group = factor(group, levels = c("Control", "Intervention"))
  ) |>
  dplyr::select(patient_id, group)

