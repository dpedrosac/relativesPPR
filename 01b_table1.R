#!/usr/bin/env Rscript
# =============================================================================
# Script name:  01b_table1.R
# Purpose:      Table 1: relatives and patients at baseline (T0), pairs with
#               participating relatives, by group. No p-values: differences
#               after randomisation are not tested.
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       Data/derived/relatives_baseline.csv, relatives_scores.csv (from
#               01)
#               Data/derived/patients.csv (from 01a)
# Outputs:      Output/table1_pairs.html, Output/table1_pairs.csv
#
# Usage:        Rscript 01b_table1.R
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

source("00_setup.R")

rd <- function(f) readr::read_csv(file.path("Data/derived", f), show_col_types = FALSE)

t0_scores <- rd("relatives_scores.csv") |>
  dplyr::filter(tp == "T0") |>
  dplyr::select(patient, scale, score) |>
  tidyr::pivot_wider(names_from = scale, values_from = score)

tab_data <- rd("relatives_baseline.csv") |>
  dplyr::left_join(t0_scores, by = "patient") |>
  dplyr::inner_join(dplyr::select(rd("patients.csv"), -group), by = "patient")
stopifnot(nrow(tab_data) == 77)

tab_data <- tab_data |>
  dplyr::transmute(
    group = factor(group, levels = c("Control", "Intervention")),
    r_age    = alter,
    r_female = geschlecht == "weiblich",
    r_rel    = factor(beziehung, c("Ehepartner/in", "Kind", "Andere"),
                      c("Spouse / partner", "Child or child-in-law", "Other")),
    r_house  = gemeinsamer_haushalt,
    r_zbi    = ZBI,
    r_zbicat = cut(ZBI, c(-Inf, 20, 40, 60, Inf),
                   c("0-20 none or little", "21-40 mild to moderate",
                     "41-60 moderate to severe", "61-88 severe")),
    r_bdi    = `BDI-II`,
    r_who    = `WHO-5`,
    p_age    = age,
    p_female = sex == "Weiblich",
    p_dur    = dauer,
    p_hy     = factor(hy_T0, 1:5, c("I", "II", "III", "IV", "V")),
    p_updrs  = updrs3_T0,
    p_pdq    = pdq39_T0,
    p_nmss   = nmss_T0,
    p_bdi    = pbdi_T0,
    p_care   = factor(sub("Pflegegrad ", "", pflegegrad),
                      c("Keinen Pflegegrad", "1", "2", "3", "4", "5"),
                      c("none", "1", "2", "3", "4", "5")) |> droplevels()
  )

# Unknown category labels must not disappear silently
stopifnot(sum(is.na(tab_data$p_care)) == sum(is.na(rd("relatives_baseline.csv")$pflegegrad)))

labels <- list(
  r_age ~ "Age, years", r_female ~ "Female", r_rel ~ "Relationship to patient",
  r_house ~ "Same household", r_zbi ~ "ZBI (0-88)", r_zbicat ~ "ZBI category",
  r_bdi ~ "BDI-II (0-63)", r_who ~ "WHO-5 (0-100)",
  p_age ~ "Age, years", p_female ~ "Female", p_dur ~ "Disease duration, years",
  p_hy ~ "Hoehn & Yahr stage", p_updrs ~ "MDS-UPDRS III", p_pdq ~ "PDQ-39 summary index",
  p_nmss ~ "NMSS (0-360)", p_bdi ~ "BDI-II (0-63)", p_care ~ "German care level<br>(Pflegegrad)"
)

make_table <- function(prefix) {
  vars <- grep(paste0("^", prefix, "_"), names(tab_data), value = TRUE)
  gtsummary::tbl_summary(
    tab_data[c("group", vars)],
    by = group,
    type = gtsummary::all_continuous() ~ "continuous",
    statistic = list(
      gtsummary::all_continuous()  ~ "{median} ({p25}, {p75})",
      gtsummary::all_categorical() ~ "{n} ({p}%)"
    ),
    digits = gtsummary::all_continuous() ~ 0,
    label = labels[vapply(labels, \(l) all.vars(l)[1] %in% vars, logical(1))],
    missing_text = "Missing"
  ) |>
    gtsummary::add_overall()
}

table1 <- gtsummary::tbl_stack(
  list(make_table("r"), make_table("p")),
  group_header = c("Relatives", "Patients")
) |>
  gtsummary::modify_caption(
    "**Table 1.** Relatives and patients at baseline. Median (IQR) or n (%)."
  )

if (!dir.exists("Output")) dir.create("Output", recursive = TRUE)

# Markdown in the labels: only after tbl_stack(), which needs gtsummary tables
table1_gt <- gtsummary::as_gt(table1) |>
  gt::fmt_markdown(columns = label)
gt::gtsave(table1_gt, normalizePath("Output/table1_pairs.html", mustWork = FALSE))

# The CSV cannot show line breaks
table1_csv <- tibble::as_tibble(table1, col_labels = FALSE) |>
  dplyr::mutate(label = gsub("<br>", " ", label, fixed = TRUE))
readr::write_csv(table1_csv, "Output/table1_pairs.csv", na = "")
print(as.data.frame(table1_csv))
