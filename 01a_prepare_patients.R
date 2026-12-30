#!/usr/bin/env Rscript
# =============================================================================
# Script name:  01a_prepare_patients.R
# Purpose:      Prepare the patient data for analysis_plan.md: sum scores from
#               single answers, age, disease duration, living situation, study
#               centre.
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       Data/patients_raw/ (or the folder given as argument)
#               Data/derived/patients_nmss_bdi.csv (from 01)
#               Data/manual/corrections.csv (documented corrections)
# Outputs:      Data/derived/patients.csv (ID, age and scores only; no birth
#               dates, postal codes or free text)
#
# Usage:        Rscript 01a_prepare_patients.R [folder]
#
# -----------------------------------------------------------------------------
# CHANGES
#   2026-12-27: study centre added, same rule as in the main trial (postal
#     code below 30000 = Hamburg, otherwise Marburg).
#
# -----------------------------------------------------------------------------
# RULES
#   - All answers are read as text and recoded here. Unknown answers stop the
#     script instead of becoming missing.
#   - Few missing answers are prorated with the mean of the person's other
#     answers; above the limit the score is missing (limits: analysis_plan.md,
#     section 5).
#   - Corrections of single persons are listed in corrections.csv with the
#     reason. No study IDs in this script.
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(tidyr)
})


# =========================================================
# 0) Settings and small helpers
# =========================================================
RAW_DIR <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(RAW_DIR)) RAW_DIR <- "Data/patients_raw"
EXPORT_FILE <- file.path(
  "Data/exports_demapped_251013",
  "export_patients_5_2025-10-13-09-52_demapped.csv"
)

# Every column is read as text, so nothing is converted unnoticed
read_text <- function(file, delim = ",") {
  read_delim(file, delim, col_types = cols(.default = "c"),
             na = c("", "NA"), name_repair = "unique_quiet")
}

# Read the one file in the raw data folder whose name matches the pattern
read_raw <- function(pattern, delim = ",") {
  file <- list.files(RAW_DIR, pattern, full.names = TRUE)
  if (length(file) != 1) stop("Not exactly one file matches: ", pattern)
  read_text(file, delim)
}

# Corrections for one field, e.g. corr("person", "ausschluss")
corrections <- read_text("Data/manual/corrections.csv")
corr <- function(field, action) {
  filter(corrections, feld == field, aktion == action)
}

# Replace values by the documented correction of the same patient, if any
apply_correction <- function(values, patient, correction) {
  coalesce(correction$neu[match(patient, correction$patient)], values)
}

# Sum score; missing answers are replaced by the mean of the others. NA if
# more than max_missing answers are missing.
prorated_sum <- function(answers, max_missing) {
  m <- as.matrix(as.data.frame(lapply(answers, as.numeric)))
  n_missing <- rowSums(is.na(m))
  ifelse(n_missing <= max_missing, rowMeans(m, na.rm = TRUE) * ncol(m), NA)
}

# Names of all columns that match a pattern; stops if the number is wrong
find_columns <- function(d, pattern, n) {
  found <- grep(pattern, names(d), value = TRUE)
  if (length(found) != n) stop("Expected ", n, " columns for: ", pattern)
  found
}


# =========================================================
# 1) Who belongs to the study: ID and group
# =========================================================
patients <- read_text(EXPORT_FILE) |>
  transmute(
    patient = patient_id,
    group   = ifelse(toupper(active) == "TRUE", "Intervention", "Control")
  ) |>
  filter(!patient %in% corr("person", "ausschluss")$patient)


# =========================================================
# 2) BDI-II and NMSS: already scored in 01_clean_baseline.R
# =========================================================
bdi_nmss <- read_csv("Data/derived/patients_nmss_bdi.csv",
                     show_col_types = FALSE)

# T0 = date of the first BDI-II
t0_dates <- bdi_nmss |>
  filter(tp == "T0") |>
  transmute(patient, t0 = date)


# =========================================================
# 3) Hoehn & Yahr: stage I to V as 1 to 5
# =========================================================
hoehn_yahr <- read_raw("hoehnyahr_new\\.csv$") |>
  transmute(patient, tp = Timepoint,
            hy = match(hoehnyahrlevel, c("I", "II", "III", "IV", "V"))) |>
  filter(!is.na(hy)) |>
  distinct(patient, tp, .keep_all = TRUE)


# =========================================================
# 4) MDS-UPDRS parts I and III
# =========================================================
updrs_raw <- read_raw("updrs_new\\.csv$")

# Part I: 13 items, at most 1 missing
part1_items <- find_columns(updrs_raw, "_1\\.\\d+\\.", 13)

# Part III: 33 items from 3.1 to 3.18, at most 7 missing. Items with several
# ratings (e.g. 3.3 rigidity: neck, arms, legs) also have a column that holds
# only the heading; these columns are left out.
first_item  <- grep("^id41_3\\.1\\.", names(updrs_raw))
last_item   <- grep("^id77_3\\.18", names(updrs_raw))
headings    <- grep("_3\\.(3|4|5|6|7|8|15|16|17)\\.", names(updrs_raw))
part3_items <- names(updrs_raw)[setdiff(first_item:last_item, headings)]
stopifnot(length(part3_items) == 33)

# Examined in the OFF state? No entry counts as "not OFF".
state <- updrs_raw[[find_columns(updrs_raw, "^id37_3b", 1)]]

updrs <- tibble(
  patient = updrs_raw$patient,
  tp      = updrs_raw$Timepoint,
  updrs1  = prorated_sum(updrs_raw[part1_items], 1),
  updrs3  = prorated_sum(updrs_raw[part3_items], 7),
  off     = str_starts(coalesce(state, ""), "OFF")
)

# Documented correction: form labelled T0 that belongs to T6
wrong_visit <- updrs$tp == "T0" &
  updrs$patient %in% corr("updrs_T0", "zeitpunkt")$patient
updrs$tp[wrong_visit] <- "T6"
stopifnot(!anyDuplicated(updrs[c("patient", "tp")]))


# =========================================================
# 5) PDQ-39 and PDQ-8 (0-100, higher = worse)
# =========================================================
pdq_raw <- read_raw("pdq39_sortiert_Final\\.csv$", ";") |>
  filter(!id %in% corr("pdq39", "fehlend")$neu)

# 5a) Answers as 0 to 4: one row per form, one column per question
PDQ_ANSWERS <- c("niemals", "selten", "manchmal", "häufig",
                 "immer/kann ich überhaupt nicht")
question_no <- as.integer(
  str_match(names(pdq_raw), "^id\\d+_(\\d+) ?\\.\\.\\.")[, 2]
)
stopifnot(setequal(na.omit(question_no), 1:39))

recode_question <- function(i) {
  answer <- pdq_raw[[which(question_no == i)]]
  value  <- match(answer, PDQ_ANSWERS) - 1
  if (any(is.na(value) & !is.na(answer))) stop("Unknown PDQ-39 answer")
  value
}
answers <- sapply(1:39, recode_question)

# 5b) PDQ-39: mean of the eight domains; at least half of the questions of
#     a domain must be answered, and all eight domains must be available
PDQ_DOMAINS <- list(
  mobility = 1:10, daily_living = 11:16, emotions = 17:22, stigma = 23:26,
  support = 27:29, cognition = 30:33, communication = 34:36, pain = 37:39
)
domain_score <- function(questions) {
  m <- answers[, questions]
  ifelse(rowMeans(is.na(m)) <= .5, rowMeans(m, na.rm = TRUE) * 25, NA)
}
domains <- sapply(PDQ_DOMAINS, domain_score)

# 5c) PDQ-8: one question per domain, at most 1 missing
pdq8_answers <- answers[, c(7, 12, 17, 25, 27, 31, 35, 37)]
pdq8 <- ifelse(rowSums(is.na(pdq8_answers)) <= 1,
               rowMeans(pdq8_answers, na.rm = TRUE) * 25, NA)

# 5d) Visits: first form = T0; last form = T6 if at least 120 days later
date_column <- find_columns(pdq_raw, "^id85_", 1)
pdq <- tibble(
  patient = pdq_raw$patient,
  date    = as.Date(pdq_raw[[date_column]], "%d.%m.%Y"),
  pdq39   = rowMeans(domains),
  pdq8    = pdq8
) |>
  filter(!is.na(date)) |>
  arrange(patient, date) |>
  mutate(
    days_since_first = as.numeric(date - first(date)),
    tp = case_when(
      row_number() == 1                             ~ "T0",
      row_number() == n() & days_since_first >= 120 ~ "T6"
    ),
    .by = patient
  ) |>
  filter(!is.na(tp)) |>
  select(patient, tp, pdq39, pdq8)

# Documented correction: PDQ-39 at T6 that is not used
not_used <- pdq$tp == "T6" &
  pdq$patient %in% corr("pdq39_T6", "fehlend")$patient
pdq$pdq39[not_used] <- NA


# =========================================================
# 6) Demographics: sex, diagnosis, living situation, centre
# =========================================================
# Several forms per person are possible; the last one counts
demo_raw <- read_raw("_30_demapped\\.csv$") |>
  slice_tail(n = 1, by = patient)
demo_answer <- function(id) {
  demo_raw[[find_columns(demo_raw, paste0("^", id, "_"), 1)]]
}

# Date of diagnosis is free text: find month and year, use the first day
month_year <- str_match(demo_answer("id27"),
                        "(0[1-9]|1[0-2])[\\s\\-/.]*((?:19|20)\\d{2})")
diagnosis <- as.Date(ifelse(
  is.na(month_year[, 1]), NA,
  paste(month_year[, 3], month_year[, 2], "01", sep = "-")
))

living <- demo_answer("id17")

postal_code <- suppressWarnings(as.numeric(demo_answer("id22")))
stopifnot(all(is.na(postal_code) |
                (postal_code >= 1000 & postal_code <= 99999)))

demographics <- tibble(
  patient   = demo_raw$patient,
  sex       = demo_answer("id15"),
  diagnosis = diagnosis,
  allein    = str_detect(living, "– alleinlebend") &
    !str_detect(living, "nicht"),
  # Same rule as in the main trial. Persons without a postal code are
  # assigned by the list of the trial.
  zentrum   = ifelse(postal_code < 30000, "Hamburg", "Marburg") |>
    apply_correction(demo_raw$patient, corr("zentrum", "ersetzen"))
)


# =========================================================
# 7) Age at inclusion, as in the main trial
# =========================================================
# Dates are written out in German, e.g. "Freitag, 3. März 1950". The umlaut in
# "März" is damaged in one entry.
GERMAN_MONTHS <- c("Januar", "Februar", "März", "April", "Mai", "Juni", "Juli",
                   "August", "September", "Oktober", "November", "Dezember")
parse_german_date <- function(x) {
  parts <- str_match(str_replace(x, "M.{1,2}rz", "März"),
                     "(\\d+)\\. (\\S+) (\\d{4})")
  month <- match(parts[, 3], GERMAN_MONTHS)
  as.Date(ifelse(
    is.na(month), NA,
    sprintf("%s-%02d-%02d", parts[, 4], month, as.integer(parts[, 2]))
  ))
}

ages <- read_raw("randomisation_table\\.csv$", ";") |>
  mutate(
    patient   = apply_correction(patient, patient,
                                 corr("patient", "ersetzen")),
    birth     = parse_german_date(birth_date),
    inclusion = parse_german_date(inclusion_date),
    birth     = replace(
      birth, patient %in% corr("geburtsdatum", "fehlend")$patient, NA
    ),
    age = floor(lubridate::interval(birth, inclusion) / lubridate::years(1))
  ) |>
  select(patient, age)


# =========================================================
# 8) Combine: one row per patient, columns for T0 and T6
# =========================================================
scores_wide <- bdi_nmss |>
  select(-date) |>
  full_join(hoehn_yahr, by = c("patient", "tp")) |>
  full_join(updrs, by = c("patient", "tp")) |>
  full_join(pdq, by = c("patient", "tp")) |>
  filter(tp %in% c("T0", "T6")) |>
  pivot_wider(
    id_cols = patient, names_from = tp,
    values_from = c(pbdi, nmss, hy, updrs1, updrs3, off, pdq39, pdq8)
  )

result <- patients |>
  left_join(t0_dates, by = "patient") |>
  left_join(ages, by = "patient") |>
  left_join(demographics, by = "patient") |>
  left_join(scores_wide, by = "patient") |>
  # Disease duration in years. A diagnosis dated after T0 counts as 0.
  mutate(dauer = pmax(as.numeric(t0 - diagnosis) / 365.25, 0)) |>
  select(-diagnosis)

stopifnot(
  nrow(result) == 210,
  !anyDuplicated(result$patient),
  all(result$age > 18, na.rm = TRUE)
)
write_csv(result, "Data/derived/patients.csv")

cat("Patients:", nrow(result), "\n")
print(table(result$group, result$zentrum, useNA = "ifany"))
cat("\nAvailable values per column:\n")
print(colSums(!is.na(result)))
