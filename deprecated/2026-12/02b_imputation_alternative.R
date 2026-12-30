#!/usr/bin/env Rscript
# =============================================================================
# Script name:  02b_imputation_alternative.R
# Purpose:      Alternative to the imputation formerly used in 02: single
#               missing items are multiply imputed at item level; a missing
#               form is not imputed but handled by a mixed model that also uses
#               persons with one form (assumption: MAR).
# Status:       documentation only, not part of run_all.R. Do not report its
#               results; see README.md for the reason and the replacement.
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       exports loaded in 00_setup.R
# Outputs:      Output/imputation_vergleich.csv
#
# Usage:        Rscript 02b_imputation_alternative.R
#
# -----------------------------------------------------------------------------
# DIFFERENCES FROM THE FORMER 02
#   - Unknown answer texts stop the script instead of becoming NA.
#   - Persons with only one form stay in the analysis. Their form counts as
#     pre or post by the distance to the person's earliest date in all four
#     questionnaires (limit 90 days); without any other date, pre is assumed.
#   - Time point is the completion date (postmark date), as in 02.
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

source("00_setup.R")
library(mice)
library(lmerTest)

M_IMP <- 50
MAXIT <- 40
SEED  <- 20251130

# 1) Daten einlesen
read_form <- function(nr) {
  read_latest(paste0("cleaned_export_qform_5_2025-10-13-09-54_", nr, "_demapped.csv"))
}
who5_raw <- read_form(12)
bdi_raw  <- read_form(15)
zbi_raw  <- read_form(16)
crf_raw  <- read_form(27)

fill_date <- function(df) {
  date_col <- grep("ausgefullt_am_poststempeldatum$", names(df), value = TRUE)
  stopifnot(length(date_col) == 1)
  out <- as.Date(df[[date_col]], format = "%d.%m.%Y")
  if (anyNA(out)) stop("Fehlendes oder unlesbares Ausfülldatum")
  out
}

# Frühestes Ausfülldatum je Person über alle Fragebögen
first_date <- list(who5_raw, bdi_raw, zbi_raw, crf_raw) |>
  purrr::map(\(d) tibble::tibble(patient = d$patient, date = fill_date(d))) |>
  dplyr::bind_rows() |>
  dplyr::summarise(first_date = min(date), .by = patient)

df_pat <- read_latest("export_patients_5_2025-10-13-09-52_demapped.csv") |>
  dplyr::transmute(
    patient = patient_id,
    group   = factor(ifelse(active, "Intervention", "Control"),
                     levels = c("Control", "Intervention"))
  )

# 2) Items kodieren: Abbruch, sobald eine Antwort nicht zugeordnet werden kann
zbi_map <- c("nie" = 0, "zu keiner zeit" = 0, "selten" = 1, "manchmal" = 2,
             "häufig" = 3, "ziemlich oft" = 3, "fast immer" = 4)
who5_map <- c("zu keinem zeitpunkt" = 0, "ab und zu" = 1,
              "etwas weniger als die hälfte der zeit" = 2,
              "etwas mehr als die hälfte der zeit" = 3,
              "meistens" = 4, "die ganze zeit" = 5)

code_text <- function(x, map) {
  unname(map[stringr::str_to_lower(stringr::str_squish(as.character(x)))])
}
# BDI-Antworten beginnen mit der Punktzahl ("0 Ich bin nicht traurig.")
code_bdi <- function(x) as.numeric(stringr::str_extract(as.character(x), "^\\s*[0-3]"))

code_items <- function(df, items, fun) {
  out <- df
  out[items] <- lapply(df[items], fun)
  bad <- unlist(lapply(items, function(i) unique(df[[i]][!is.na(df[[i]]) & is.na(out[[i]])])))
  if (length(bad)) stop("Nicht zugeordnete Antworten: ", paste(unique(bad), collapse = " | "))
  out
}

zbi_items  <- grep("^id\\d+_\\d+_", names(zbi_raw), value = TRUE)
bdi_items  <- get_bdi_items(bdi_raw)
who5_items <- grep("^id[1-5]_", names(who5_raw), value = TRUE)
stopifnot(length(zbi_items) == 22, length(bdi_items) == 21, length(who5_items) == 5)

# 3) Erster Bogen = pre, letzter = post; Personen mit nur einem Bogen bleiben drin
prepare <- function(df, items, fun) {
  df$when_dt <- fill_date(df)

  code_items(df, items, fun) |>
    dplyr::arrange(patient, when_dt) |>
    dplyr::group_by(patient) |>
    dplyr::filter(dplyr::row_number() == 1 | dplyr::row_number() == dplyr::n()) |>
    dplyr::mutate(rk = dplyr::row_number(), n_forms = dplyr::n()) |>
    dplyr::ungroup() |>
    dplyr::left_join(first_date, by = "patient") |>
    dplyr::mutate(
      is_post = ifelse(n_forms == 1, as.numeric(when_dt - first_date) > 90, rk == 2),
      time    = factor(ifelse(is_post, "post", "pre"), levels = c("pre", "post"))
    ) |>
    dplyr::left_join(df_pat, by = "patient") |>
    dplyr::select(patient, group, time, dplyr::all_of(items))
}

scales <- list(
  "ZBI"    = list(d = prepare(zbi_raw, zbi_items, \(x) code_text(x, zbi_map)),
                  items = zbi_items, factor = 1),
  "BDI-II" = list(d = prepare(bdi_raw, bdi_items, code_bdi),
                  items = bdi_items, factor = 1),
  "WHO-5"  = list(d = prepare(who5_raw, who5_items, \(x) code_text(x, who5_map)),
                  items = who5_items, factor = 4)   # 0-25 -> 0-100
)

# 4) Multiple Imputation auf Itemebene (eine Zeile = ein Bogen)
#    Prädiktoren: korrelierte Items desselben Bogens, Gruppe, Zeitpunkt, deren
#    Interaktion und das Itemmittel derselben Person am anderen Termin.
#    pmm zieht beobachtete Werte: Imputationen bleiben ganzzahlig und in der Skala.
impute_items <- function(d, items) {
  avg <- rowMeans(d[items], na.rm = TRUE)
  key <- paste(d$patient, d$time)
  oth <- paste(d$patient, ifelse(d$time == "pre", "post", "pre"))
  x <- data.frame(
    d[items],
    grp = as.integer(d$group == "Intervention"),
    tim = as.integer(d$time == "post"),
    other_visit = avg[match(oth, key)]
  )
  names(x)[seq_along(items)] <- paste0("i", seq_along(items))
  x$grp_tim <- x$grp * x$tim
  pred <- mice::quickpred(x, mincor = 0.3,
                          include = c("grp", "tim", "grp_tim", "other_visit"))
  mice::mice(x, m = M_IMP, maxit = MAXIT, method = "pmm",
             predictorMatrix = pred, seed = SEED, printFlag = FALSE)
}

# 5) Modell: score ~ group * time + (1 | patient); berichtet wird Gruppe x Zeit
fit_lmm <- function(d) {
  s <- summary(lmerTest::lmer(score ~ group * time + (1 | patient), data = d))
  s$coefficients["groupIntervention:timepost", ]
}

as_row <- function(scale, method, d, est, se, df) {
  tibble::tibble(
    scale, method,
    persons = dplyr::n_distinct(d$patient), forms = nrow(d),
    estimate = est, se = se,
    conf.low = est - qt(.975, df) * se, conf.high = est + qt(.975, df) * se,
    p.value = 2 * pt(-abs(est / se), df)
  )
}

mids <- list()
analyse <- function(name) {
  s <- scales[[name]]
  d <- s$d
  complete_score <- rowSums(d[s$items]) * s$factor   # NA, sobald ein Item fehlt

  obs <- dplyr::mutate(d, score = complete_score) |> dplyr::filter(!is.na(score))
  f   <- fit_lmm(obs)
  res <- as_row(name, "LMM, nur vollständige Bögen", obs, f["Estimate"], f["Std. Error"], f["df"])

  if (anyNA(d[s$items])) {
    imp <- impute_items(d, s$items)
    mids[[name]] <<- imp
    fits <- vapply(seq_len(M_IMP), function(k) {
      ic <- mice::complete(imp, k)[paste0("i", seq_along(s$items))]
      fit_lmm(dplyr::mutate(d, score = rowSums(ic) * s$factor))
    }, numeric(5))
    p <- mice::pool.scalar(fits["Estimate", ], fits["Std. Error", ]^2,
                           n = dplyr::n_distinct(d$patient), k = 4)
    res <- dplyr::bind_rows(
      res, as_row(name, "Item-MI + LMM", d, p$qbar, sqrt(p$t), p$df)
    )
  }
  res
}

comparison <- purrr::map(names(scales), analyse) |> dplyr::bind_rows()
print(as.data.frame(dplyr::mutate(comparison, dplyr::across(where(is.numeric), \(x) round(x, 3)))))

if (!dir.exists("Output")) dir.create("Output")
readr::write_csv(comparison, "Output/imputation_vergleich.csv")

# Konvergenz prüfen (interaktiv): plot(mids[["ZBI"]])
