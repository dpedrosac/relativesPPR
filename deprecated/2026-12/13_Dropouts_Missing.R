#!/usr/bin/env Rscript
# =============================================================================
# Script name:  13_Dropouts_Missing.R
# Purpose:      Count missing forms and missing answers per scale and group.
# Status:       documentation only, not part of run_all.R. Do not report its
#               results; see README.md for the reason and the replacement.
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       zbi_long, bdi_long, who5_long (from 02_longitudinal_anova.R;
#               must already exist)
# Outputs:      none (printed to the console)
#
# Usage:        source("02_longitudinal_anova.R");
#               source("13_Dropouts_Missing.R")
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

library(dplyr)
#ZBI

zbi_long %>%
  group_by(patient) %>%
  summarise(
    group = first(group),
    has_pre = any(time == "pre" & !is.na(score)),
    has_post = any(time == "post" & !is.na(score)),
    n_rows = n(),
    n_missing = sum(is.na(score)),
    perc_missing = mean(is.na(score)) * 100,
    .groups = "drop"
  ) %>%
  summarise(
    N_gesamt = n(),
    Intervention = sum(group == "Intervention", na.rm = TRUE),
    Kontrolle = sum(group == "Control", na.rm = TRUE),
    mit_pre = sum(has_pre),
    mit_post = sum(has_post),
    Dropout_kein_post = sum(!has_post),
    Missing_mehr_als_30 = sum(perc_missing > 30, na.rm = TRUE),
    Analyse_N_bei_30_Prozent_Regel = sum(perc_missing <= 30, na.rm = TRUE)
  )


library(dplyr)

zbi_missing_check <- zbi_long %>%
  group_by(patient) %>%
  summarise(
    group = first(group),
    has_pre = any(time == "pre" & !is.na(score)),
    has_post = any(time == "post" & !is.na(score)),
    n_rows = n(),
    n_missing = sum(is.na(score)),
    perc_missing = mean(is.na(score)) * 100,
    .groups = "drop"
  )

zbi_missing_check

zbi_missing_check %>%
  summarise(
    N_gesamt = n(),
    Intervention = sum(group == "Intervention", na.rm = TRUE),
    Kontrolle = sum(group == "Control", na.rm = TRUE),
    mit_pre = sum(has_pre),
    mit_post = sum(has_post),
    Dropout_kein_post = sum(!has_post),
    Missing_mehr_als_30 = sum(perc_missing > 30, na.rm = TRUE),
    Analyse_N_bei_30_Prozent_Regel = sum(perc_missing <= 30, na.rm = TRUE)
  )

zbi_missing_check %>%
  filter(perc_missing > 30)

#BDI 
bdi_long %>%
  group_by(patient) %>%
  summarise(
    group = first(group),
    has_pre = any(time == "pre" & !is.na(score)),
    has_post = any(time == "post" & !is.na(score)),
    n_missing = sum(is.na(score)),
    perc_missing = mean(is.na(score)) * 100,
    .groups = "drop"
  ) %>%
  summarise(
    N_gesamt = n(),
    Intervention = sum(group == "Intervention", na.rm = TRUE),
    Kontrolle = sum(group == "Control", na.rm = TRUE),
    mit_pre = sum(has_pre),
    mit_post = sum(has_post),
    Dropout = sum(!has_post),
    Analyse_N = sum(has_pre & has_post)
  )
#WHO-5
who5_long %>%
  group_by(patient) %>%
  summarise(
    group = first(group),
    has_pre = any(time == "pre" & !is.na(score)),
    has_post = any(time == "post" & !is.na(score)),
    n_missing = sum(is.na(score)),
    perc_missing = mean(is.na(score)) * 100,
    .groups = "drop"
  ) %>%
  summarise(
    N_gesamt = n(),
    Intervention = sum(group == "Intervention", na.rm = TRUE),
    Kontrolle = sum(group == "Control", na.rm = TRUE),
    mit_pre = sum(has_pre),
    mit_post = sum(has_post),
    Dropout = sum(!has_post),
    Analyse_N = sum(has_pre & has_post)
  )