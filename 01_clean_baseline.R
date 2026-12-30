#!/usr/bin/env Rscript
# =============================================================================
# Script name:  01_clean_baseline.R
# Purpose:      Clean the baseline characteristics of the relatives and compute
#               all sum scores used later on: ZBI, BDI-II and WHO-5 of the
#               relatives, BDI-II and NMSS of the patients.
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       exports loaded in 00_setup.R (forms 12, 15, 16, 27)
#               Data/patients_raw/bdi_new.csv, nmss_raw.csv
#               Data/manual/korrekturen.csv (documented corrections)
# Outputs:      Data/derived/patients_nmss_bdi.csv (patient, tp, date, pbdi,
#               nmss)
#               Data/derived/relatives_scores.csv (patient, scale, tp, date,
#               score)
#               Data/derived/relatives_baseline.csv
#
# Usage:        Rscript 01_clean_baseline.R
#
# -----------------------------------------------------------------------------
# RULES (see analysis_plan.md, section 5)
#   - Few missing answers are prorated (mean of the person's other answers);
#     above the limit the score is missing.
#   - Whole questionnaires are never imputed.
#   - Forms are assigned to T0 or T6 by date (nearest to the patient's T0 or
#     T0 + 183 days), not by their order.
#
# -----------------------------------------------------------------------------
# CHANGES
#   2026-03-12: ZBI had multiple combinations, so data were previously not
#     uniquely identifiable.
#   2026-12-27: Missing answers no longer count as 0;
#     NMSS and BDI-II of the patients added; Table 1 moved to 01b_table1.R.
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

# =========================================================
# 0) Load setup and helpers
# =========================================================
source("00_setup.R")

# =========================================================
# 1) Harmonize IDs from randomisation and DIZ Gießen
# =========================================================

idcol_zbi <- detect_patient_id_col(zbi_raw)
if (idcol_zbi != "patient_id") {
  zbi_raw <- zbi_raw |>
    dplyr::rename(patient_id = !!rlang::sym(idcol_zbi))
}

idcol_crf <- detect_patient_id_col(crf_raw)
if (idcol_crf != "patient_id") {
  crf_raw <- crf_raw |>
    dplyr::rename(patient_id = !!rlang::sym(idcol_crf))
}

standardize_id <- function(x) {
  trimws(as.character(x)) # removes white space
}

zbi_raw$patient_id <- standardize_id(zbi_raw$patient_id)
crf_raw$patient_id <- standardize_id(crf_raw$patient_id)
df_pat$patient_id  <- standardize_id(df_pat$patient_id)


# =========================================================
# 2) CRF: age / sex / marital status (robust extraction)
# =========================================================

# 2a) Select age column heuristically
# Exclude questionnaire-like metadata fields where possible
age_candidates <- grep(
  "(alter|geburtsjahr|geburtsdatum|age|birth)",
  names(crf_raw),
  ignore.case = TRUE,
  value = TRUE
)

pick_age <- function(df, cands) {
  if (!length(cands)) return(NA_character_)

  # Restrict to candidates that can plausibly be parsed as numeric
  cands_num <- cands[
    vapply(
      df[cands],
      function(x) {
        is.numeric(x) || is.integer(x) || all(suppressWarnings(!is.na(as.numeric(x))))
      },
      logical(1)
    )
  ]

  if (!length(cands_num)) return(NA_character_)

  # Prefer columns with plausible median (10..110) and non-zero variance
  score <- sapply(cands_num, function(nm) {
    x <- suppressWarnings(as.numeric(df[[nm]]))
    x <- x[is.finite(x)]

    if (!length(x)) return(-Inf)

    med <- stats::median(x, na.rm = TRUE)
    sdv <- stats::sd(x, na.rm = TRUE)

    as.numeric((med >= 10 && med <= 110)) +
      as.numeric(is.finite(sdv) && sdv > 0.5)
  })

  best <- cands_num[which.max(score)]

  if (!length(best) || is.infinite(score[which.max(score)]) || max(score) == 0) {
    NA_character_
  } else {
    best
  }
}

age_col2 <- pick_age(crf_raw, age_candidates)

crf_raw$alter <- if (is.na(age_col2)) {
  NA_real_
} else {
  suppressWarnings(as.numeric(crf_raw[[age_col2]]))
}


# 2b) Detect sex
sex_candidates <- c(
  "id2_2_ihr_geschlecht",
  "geschlecht",
  "sex",
  "gender",
  "biologisches_geschlecht",
  "sexus"
)

sex_col <- intersect(sex_candidates, names(crf_raw))[1]

if (is.na(sex_col) || is.null(sex_col)) {
  # Heuristic token search across character/factor columns
  chr_cols <- names(crf_raw)[
    vapply(crf_raw, function(x) is.character(x) || is.factor(x), logical(1))
  ]

  hit <- NA_character_

  for (nm in chr_cols) {
    v <- tolower(trimws(as.character(crf_raw[[nm]])))
    if (any(grepl("\\b(w|f|m|weiblich|männlich|maennlich|female|male|divers|non[- ]binary|nb)\\b", v))) {
      hit <- nm
      break
    }
  }

  sex_col <- hit
}

if (is.na(sex_col) || is.null(sex_col)) {
  crf_raw$geschlecht <- factor(
    NA_character_,
    levels = c("weiblich", "männlich", "divers")
  )
} else {
  sx <- tolower(trimws(as.character(crf_raw[[sex_col]])))

  sx <- dplyr::case_when(
    sx %in% c("w", "f", "weiblich", "female", "frau") ~ "weiblich",
    sx %in% c("m", "male", "männlich", "maennlich", "mann") ~ "männlich",
    sx %in% c("divers", "d", "non-binary", "non binary", "nb") ~ "divers",
    TRUE ~ NA_character_
  )

  crf_raw$geschlecht <- factor(
    sx,
    levels = c("weiblich", "männlich", "divers")
  )
}


# 2c) Detect marital status
fs_candidates <- c(
  "id3_3_ihr_familienstand",
  "familienstand",
  "family_status",
  "marital_status"
)

fs_col <- intersect(fs_candidates, names(crf_raw))[1]

default_fs_levels <- c(
  "Ledig",
  "Verheiratet",
  "Geschieden",
  "Verwitwet",
  "Sonstiges"
)

if (is.na(fs_col) || is.null(fs_col)) {
  crf_raw$familienstand <- factor(
    NA_character_,
    levels = default_fs_levels
  )
} else {
  fs <- tolower(trimws(as.character(crf_raw[[fs_col]])))

  fs <- dplyr::case_when(
    grepl("ledig", fs) ~ "Ledig",
    grepl("verheiratet|lebenspartnerschaft|eingetragene", fs) ~ "Verheiratet",
    grepl("geschieden", fs) ~ "Geschieden",
    grepl("verwitwet", fs) ~ "Verwitwet",
    TRUE ~ "Sonstiges"
  )

  crf_raw$familienstand <- factor(
    fs,
    levels = default_fs_levels
  )
}


# 2d) Relationship to the patient
rel_col <- grep("beziehung.*patient", names(crf_raw), value = TRUE)[1]
default_rel_levels <- c("Ehepartner/in", "Kind", "Andere")

if (is.na(rel_col)) {
  crf_raw$beziehung <- factor(NA_character_, levels = default_rel_levels)
} else {
  rel <- tolower(trimws(as.character(crf_raw[[rel_col]])))

  rel <- dplyr::case_when(
    is.na(rel) ~ NA_character_,
    grepl("ehefrau|ehemann|partner", rel) ~ "Ehepartner/in",
    grepl("tochter|sohn|kind", rel) ~ "Kind",
    TRUE ~ "Andere"
  )

  crf_raw$beziehung <- factor(rel, levels = default_rel_levels)
}


# 2e) Create CRF subset (one row per relative, earliest form)
care_col  <- grep("^id22_14_welchen_pflegegrad", names(crf_raw), value = TRUE)
house_col <- grep("^id16_12_leben_sie", names(crf_raw), value = TRUE)
stopifnot(length(care_col) == 1, length(house_col) == 1)

crf_clean <- crf_raw |>
  get_when() |>
  dplyr::arrange(when_dt) |>
  dplyr::distinct(patient_id, .keep_all = TRUE) |>
  dplyr::transmute(
    patient = patient_id, alter, geschlecht, familienstand, beziehung,
    pflegegrad = .data[[care_col]],
    gemeinsamer_haushalt = .data[[house_col]]
  )


# =========================================================
# 3) Scoring helpers
# =========================================================

# Recode answers; stop on any answer that cannot be mapped
recode_items <- function(df, items, fun) {
  out <- lapply(df[items], fun)
  bad <- unlist(Map(\(o, n) unique(o[!is.na(o) & is.na(n)]), df[items], out))
  if (length(bad)) stop("Unknown answers: ", paste(unique(bad), collapse = " | "))
  as.matrix(as.data.frame(out))
}

# Sum score, prorated if at most max_missing answers are missing
prorated_sum <- function(m, max_missing) {
  ifelse(rowSums(is.na(m)) <= max_missing, rowMeans(m, na.rm = TRUE) * ncol(m), NA_real_)
}

# T0 or T6, whichever is closer to the date of the form
nearest_tp <- function(date, t0) {
  gap <- as.numeric(date - t0)
  ifelse(abs(gap) <= abs(gap - 183), "T0", "T6")
}

from_text <- function(map) {
  \(x) unname(map[stringr::str_to_lower(stringr::str_squish(as.character(x)))])
}

zbi_map <- c("nie" = 0, "zu keiner zeit" = 0, "selten" = 1, "manchmal" = 2,
             "häufig" = 3, "ziemlich oft" = 3, "fast immer" = 4)
who5_map <- c("zu keinem zeitpunkt" = 0, "ab und zu" = 1,
              "etwas weniger als die hälfte der zeit" = 2,
              "etwas mehr als die hälfte der zeit" = 3,
              "meistens" = 4, "die ganze zeit" = 5)
bdi_code <- function(x) as.numeric(stringr::str_extract(as.character(x), "^\\s*[0-3]"))


# =========================================================
# 4) Patients: BDI-II and NMSS
# =========================================================

corrections <- readr::read_csv(
  "Data/manual/korrekturen.csv", col_types = readr::cols(.default = "c")
)
corr <- function(f, a) dplyr::filter(corrections, feld == f, aktion == a)

read_patient_file <- function(name) {
  readr::read_csv(
    file.path("Data/patients_raw", name),
    col_types = readr::cols(.default = "c"), na = c("", "NA"),
    name_repair = "unique_quiet"
  ) |>
    dplyr::filter(!patient %in% corr("person", "ausschluss")$patient)
}

# 4a) BDI-II: 21 items, at most 2 missing
pbdi_raw   <- read_patient_file("bdi_new.csv")
pbdi_items <- grep("^id\\d+_\\d+\\.", names(pbdi_raw), value = TRUE)
stopifnot(length(pbdi_items) == 21)

pbdi <- pbdi_raw |>
  dplyr::transmute(
    patient, tp = Timepoint, date = as.Date(postdate),
    pbdi = prorated_sum(recode_items(pbdi_raw, pbdi_items, as.numeric), 2)
  )

# The date of the patient's first BDI-II defines T0
t0 <- pbdi |> dplyr::filter(tp == "T0") |> dplyr::select(patient, t0 = date)
stopifnot(!anyNA(t0$t0), !anyDuplicated(t0$patient))

# 4b) NMSS: 30 items (severity x frequency), at least 80 % answered
nmss_raw   <- read_patient_file("nmss_raw.csv")
nmss_items <- grep("^id\\d+_\\d+\\.\\.", names(nmss_raw), value = TRUE)
stopifnot(length(nmss_items) == 30)

nmss_num <- recode_items(nmss_raw, nmss_items, as.numeric)
stopifnot(all(nmss_num %in% c(0, 1, 2, 3, 4, 6, 8, 9, 12, NA)))

date_fix <- corr("nmss_datum", "ersetzen")
nmss <- nmss_raw |>
  dplyr::mutate(
    nmss = prorated_sum(nmss_num, 6),
    date = as.Date(ifelse(
      stringr::str_detect(postdate, "^20"), postdate,
      date_fix$neu[match(patient, date_fix$patient)]
    ))
  ) |>
  dplyr::filter(!id %in% corr("nmss", "fehlend")$neu) |>
  dplyr::inner_join(t0, by = "patient") |>
  dplyr::mutate(tp = nearest_tp(date, t0)) |>
  dplyr::select(patient, tp, nmss)
stopifnot(!anyNA(nmss$tp), !anyDuplicated(nmss[c("patient", "tp")]))

patients_nmss_bdi <- dplyr::full_join(pbdi, nmss, by = c("patient", "tp"))


# =========================================================
# 5) Relatives: ZBI, BDI-II, WHO-5
# =========================================================

score_relatives <- function(df, scale, items, fun, max_missing, factor = 1) {
  df |>
    get_when() |>
    dplyr::transmute(
      patient = trimws(.data[[detect_patient_id_col(df)]]),
      scale   = scale,
      date    = as.Date(when_dt),
      score   = prorated_sum(recode_items(df, items, fun), max_missing) * factor
    ) |>
    dplyr::inner_join(t0, by = "patient") |>
    dplyr::mutate(
      tp         = nearest_tp(date, t0),
      off_target = abs(as.numeric(date - t0) - ifelse(tp == "T0", 0, 183))
    ) |>
    # several forms at one time point: complete before incomplete, then nearest
    dplyr::arrange(is.na(score), off_target) |>
    dplyr::distinct(patient, tp, .keep_all = TRUE) |>
    dplyr::select(patient, scale, tp, date, score)
}

zbi_items  <- grep("^id\\d+_\\d+_", names(zbi_raw), value = TRUE)
bdi_items  <- get_bdi_items(bdi_raw)
who5_items <- grep("^id[1-5]_", names(who5_raw), value = TRUE)
stopifnot(length(zbi_items) == 22, length(bdi_items) == 21, length(who5_items) == 5)

relatives_scores <- dplyr::bind_rows(
  score_relatives(zbi_raw,  "ZBI",    zbi_items,  from_text(zbi_map),  4),
  score_relatives(bdi_raw,  "BDI-II", bdi_items,  bdi_code,            2),
  score_relatives(who5_raw, "WHO-5",  who5_items, from_text(who5_map), 0, factor = 4)
) |>
  dplyr::arrange(scale, patient, tp)


# =========================================================
# 6) Baseline dataset: one row per participating relative
# =========================================================

relatives_baseline <- relatives_scores |>
  dplyr::distinct(patient) |>
  dplyr::left_join(crf_clean, by = "patient") |>
  dplyr::left_join(df_pat, by = c("patient" = "patient_id"))
stopifnot(!anyDuplicated(relatives_baseline$patient), !anyNA(relatives_baseline$group))


# =========================================================
# 7) Save
# =========================================================

readr::write_csv(patients_nmss_bdi,  "Data/derived/patients_nmss_bdi.csv")
readr::write_csv(relatives_scores,   "Data/derived/relatives_scores.csv")
readr::write_csv(relatives_baseline, "Data/derived/relatives_baseline.csv")

message("Patients: ", nrow(t0), " | relatives: ", nrow(relatives_baseline))
print(dplyr::count(dplyr::filter(relatives_scores, !is.na(score)), scale, tp))
