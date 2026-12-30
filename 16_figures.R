#!/usr/bin/env Rscript
# =============================================================================
# Script name:  16_figures.R
# Purpose:      All figures of the manuscript, each with panels A to C for ZBI,
#               BDI-II and WHO-5. Computes only medians and the trend lines
#               of figure 2; all estimates are read from the result files.
#
# Authors:      Liz Wappler, Anna Pedrosa, David Pedrosa
#
# Project:      ParkProReakt (2022-2025), study of the relatives
# Repository:   https://github.com/dpedrosac/relativesPPR/
# Inputs:       Output/entwurf/teil2_haupt.csv, zusatz_korrelationen.csv (from
#               01c)
#               Output/gruppenvergleich_deskriptiv.csv (from 02)
#               Data/derived/relatives_scores.csv (from 01), patients.csv (from
#               01a)
# Outputs:      Output/figures/fig1_predictors, fig2_pdq39, fig3_course,
#               fig4_correlations (pdf and png)
#
# Usage:        Rscript 16_figures.R
#
# -----------------------------------------------------------------------------
# HOW TO READ
#   Sections 0 to 2 prepare font, look and data. Sections 3 to 5 each draw one
#   figure in the same way: a function draws one panel, draw_figure() calls it
#   for ZBI, BDI-II and WHO-5 and joins the three panels. Section 6 draws one
#   shaded table with a column for each scale.
#
#   To change ...                          look at ...
#     colours, text sizes, width           section 1, constants
#     titles and subheadings               end of sections 3 to 6
#     row labels of figures 1 and 4        FIG1_ROWS, FIG4_ROWS
#     height of a figure                   save_figure() in sections 3 to 6
#
# See STYLE_GUIDE.md for conventions and analysis_plan.md for the analysis plan.
# =============================================================================

PACKAGES <- c("ggplot2", "patchwork", "dplyr", "tidyr", "readr", "ragg",
              "sandwich", "scales", "systemfonts", "tibble")
absent <- PACKAGES[!nzchar(vapply(PACKAGES, \(p) system.file(package = p), ""))]
if (length(absent)) stop("Please install: ", paste(absent, collapse = ", "))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})


# =========================================================
# 0) Font: Arial
# =========================================================
# Arial is part of Windows and macOS but not of most Linux systems. If it is
# not installed, it is used directly from a Windows partition, if there is one.
# This has to happen before the first graphics device is opened.
FONT      <- "Arial"
FONT_DIRS <- c(Sys.getenv("RELATIVES_FONT_DIR"), "/media/OS/Windows/Fonts")

# Tell the font system of Linux (fontconfig) about an additional folder
add_font_folder <- function(folder) {
  config <- tempfile(fileext = ".conf")
  writeLines(c(
    '<?xml version="1.0"?>',
    '<!DOCTYPE fontconfig SYSTEM "fonts.dtd">',
    "<fontconfig>",
    '<include ignore_missing="yes">/etc/fonts/fonts.conf</include>',
    paste0("<dir>", folder, "</dir>"),
    "</fontconfig>"
  ), config)
  Sys.setenv(FONTCONFIG_FILE = config)
}

folders <- FONT_DIRS[file.exists(file.path(FONT_DIRS, "arial.ttf"))]
if (.Platform$OS.type == "unix" && length(folders)) add_font_folder(folders[1])

font_found <- basename(systemfonts::match_fonts(FONT)$path)
if (!grepl("^arial", font_found, ignore.case = TRUE)) {
  warning("Arial not found, figures use ", font_found, " instead. Install ",
          "Arial or set RELATIVES_FONT_DIR to a folder with arial.ttf.",
          call. = FALSE)
}


# =========================================================
# 1) Look, the same for all figures (STYLE_GUIDE.md, part III)
# =========================================================
# Colours
INK         <- "#222222"   # titles, axis text, numbers
INK_LIGHT   <- "#6B6B6B"   # subheadings, axis titles
DATA        <- "#333333"   # data without trial arms
LINE        <- "#9A9A9A"   # axis and reference lines
BAND        <- "#E3E3E3"   # interval of a trend line
ARM_COLOURS <- c(Control = "#4D4D4D", Intervention = "#D95F02")
ARM_SHAPES  <- c(Control = 16, Intervention = 17)   # circle, triangle

# Text sizes in points
SIZE_TITLE <- 21
SIZE       <- 16      # panel titles, subheading
SIZE_SMALL <- 15      # everything else, nothing is smaller
# geom_text() and geom_label() measure text in mm instead of points
SIZE_LABEL <- SIZE_SMALL / .pt

WIDTH <- 270          # mm

# Panels: always A = ZBI, B = BDI-II, C = WHO-5
SCALES       <- c("ZBI", "BDI-II", "WHO-5")
PANEL_TITLES <- c("ZBI" = "A  Burden", "BDI-II" = "B  Depression",
                  "WHO-5" = "C  Wellbeing")
DIRECTIONS   <- c("ZBI" = "ZBI, higher = worse",
                  "BDI-II" = "BDI-II, higher = worse",
                  "WHO-5" = "WHO-5, higher = better")

theme_relatives <- function() {
  text <- function(...) element_text(family = FONT, ...)
  line <- element_line(colour = LINE, linewidth = 0.4)
  theme_minimal(base_size = SIZE, base_family = FONT) +
    theme(
      text                = text(colour = INK),
      plot.title          = text(face = "bold", size = SIZE, hjust = 0),
      plot.subtitle       = text(colour = INK_LIGHT, size = SIZE_SMALL,
                                 hjust = 0, margin = margin(1, 0, 8, 0)),
      plot.title.position = "plot",
      axis.text           = text(colour = INK, size = SIZE_SMALL),
      axis.title          = text(colour = INK_LIGHT, size = SIZE_SMALL),
      axis.line           = line,
      axis.ticks          = line,
      axis.ticks.length   = unit(1.5, "mm"),
      panel.grid          = element_blank(),
      legend.position     = "none",
      plot.background     = element_rect(fill = "white", colour = NA),
      plot.margin         = margin(2, 4, 2, 2, "mm")
    )
}

# Axis line only as long as the labelled range
SHORT_AXIS <- guide_axis(cap = "both")

# Numbers with a real minus sign, by default with two decimals
format_number <- function(x, format = "%.2f") {
  gsub("-", "\u2212", sprintf(format, x))
}

# One axis title for the whole figure: shown below panel B only. A and C get a
# blank of the same height, so that the panels stay aligned.
shared_x_title <- function(s, title) if (s == "BDI-II") title else " "

# Put a list of panels side by side under one title and a grey subheading
join_panels <- function(panels, title, subheading) {
  patchwork::wrap_plots(panels, nrow = 1) +
    patchwork::plot_annotation(
      title = title, subtitle = subheading,
      theme = theme(
        plot.title    = element_text(family = FONT, face = "bold",
                                     colour = INK, size = SIZE_TITLE),
        plot.subtitle = element_text(family = FONT, colour = INK_LIGHT,
                                     size = SIZE, margin = margin(2, 0, 12, 0)),
        plot.margin   = margin(5, 5, 4, 5, "mm")
      )
    )
}

# Draw panels A, B and C with draw_panel() and join them
draw_figure <- function(draw_panel, title, subheading) {
  join_panels(lapply(SCALES, draw_panel), title, subheading)
}

# PNG for drafts, PDF for submission; height in mm
save_figure <- function(plot, name, height) {
  dir.create("Output/figures", recursive = TRUE, showWarnings = FALSE)
  file <- file.path("Output/figures", name)
  ggsave(paste0(file, ".png"), plot, width = WIDTH, height = height,
         units = "mm", dpi = 300, device = ragg::agg_png)
  ggsave(paste0(file, ".pdf"), plot, width = WIDTH, height = height,
         units = "mm", device = grDevices::cairo_pdf)
}


# =========================================================
# 2) Data
# =========================================================
read_table <- function(file) readr::read_csv(file, show_col_types = FALSE)

# Results computed in 01c_main_analysis.R and 02_longitudinal_anova.R
main_model   <- read_table("Output/entwurf/teil2_haupt.csv")
correlations <- read_table("Output/entwurf/zusatz_korrelationen.csv")
descriptives <- read_table("Output/gruppenvergleich_deskriptiv.csv")

# One row per relative and scale, with the scores in columns T0 and T6.
# in_group_model: all four allocation variables known, as needed by the model
# in 02_longitudinal_anova.R
patients <- read_table("Data/derived/patients.csv") |>
  mutate(in_group_model = complete.cases(pbdi_T0, hy_T0, pdq8_T0, age)) |>
  select(patient, group, pdq39_T0, in_group_model)
scores <- read_table("Data/derived/relatives_scores.csv") |>
  tidyr::pivot_wider(id_cols = c(patient, scale), names_from = tp,
                     values_from = score) |>
  inner_join(patients, by = "patient") |>
  mutate(group = factor(group, levels = names(ARM_COLOURS)))

stopifnot(setequal(scores$scale, SCALES), !anyNA(scores$group),
          n_distinct(scores$patient) == 77)


# =========================================================
# 3) Figure 1: odds ratios of the main analysis
# =========================================================

# One row per characteristic: point = estimate, line = 95 % interval, number
# above the point.
#   d          columns row, est, lo, hi
#   labels     names = values of d$row, in the order from top to bottom
#   reference  value that means "no association"
panel_estimates <- function(d, s, n, labels, reference, breaks, limits,
                            transform = "identity") {
  # Stop if a row is missing or an interval would be cut off
  stopifnot(setequal(d$row, names(labels)), !anyNA(d$est),
            min(d$lo) >= limits[1], max(d$hi) <= limits[2])
  d$row <- factor(d$row, levels = rev(names(labels)))

  p <- ggplot(d, aes(est, row)) +
    geom_vline(xintercept = reference, colour = LINE, linewidth = 0.4) +
    geom_linerange(aes(xmin = lo, xmax = hi), colour = DATA, linewidth = 0.7) +
    geom_point(colour = DATA, size = 3) +
    # White background, so that the reference line does not cross the number
    geom_label(aes(label = format_number(est)), family = FONT, colour = INK,
               size = SIZE_LABEL, vjust = 0, nudge_y = 0.13, fill = "white",
               border.colour = NA, label.padding = unit(0.4, "mm")) +
    scale_x_continuous(transform = transform, breaks = breaks,
                       labels = \(x) format_number(x, "%g")) +
    scale_y_discrete(labels = labels, expand = expansion(add = c(0.4, 0.7))) +
    coord_cartesian(xlim = limits, clip = "off") +
    guides(x = SHORT_AXIS) +
    labs(title = PANEL_TITLES[[s]],
         subtitle = paste0(DIRECTIONS[[s]], "\nn = ", n),
         x = NULL, y = NULL) +
    theme_relatives() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

  # Row labels only in panel A, they are the same in B and C
  if (s != "ZBI") p <- p + theme(axis.text.y = element_blank())
  # The ZBI is the primary outcome of the main analysis
  if (s == "ZBI") {
    p <- p + labs(title = paste(PANEL_TITLES[[s]], "(primary outcome)"))
  }
  p
}

FIG1_ROWS <- c(
  updrs3_per10    = "MDS-UPDRS III,\nper 10 points",
  duration_per5   = "Disease duration,\nper 5 years",
  pdq39_per10     = "PDQ-39,\nper 10 points",
  age_per10       = "Age of patient,\nper 10 years",
  relative_female = "Relative female\nvs. male"
)

panel_odds_ratios <- function(s) {
  d <- filter(main_model, skala == s) |> rename(row = term)
  # Logarithmic axis: 0.25 and 4 are equally far from 1
  panel_estimates(d, s, n = unique(d$n), labels = FIG1_ROWS, reference = 1,
                  breaks = c(0.25, 1, 4), limits = c(0.14, 7),
                  transform = "log10")
}

draw_figure(
  panel_odds_ratios,
  title      = "Patient characteristics and relatives\u2019 scores",
  subheading = "Odds ratio for a higher score at baseline, with 95 % interval"
) |>
  save_figure("fig1_predictors", height = 170)


# =========================================================
# 4) Figure 2: PDQ-39 of the patient and scores of the relative
# =========================================================
# One open circle per pair; where circles overlap, all of them stay visible.
# The straight line is an unadjusted linear regression. It only guides the eye
# and is not the main model, which is ordinal and adjusted.
Y_BREAKS <- list("ZBI" = seq(0, 60, 20), "BDI-II" = seq(0, 40, 10),
                 "WHO-5" = seq(0, 100, 25))

# Linear trend with 95 % confidence band; robust standard errors (HC3) as in
# the other linear models, because the scores spread more at a high PDQ-39
linear_trend <- function(d) {
  m    <- lm(T0 ~ pdq39_T0, data = d)
  grid <- data.frame(pdq39_T0 = seq(min(d$pdq39_T0), max(d$pdq39_T0),
                                    length.out = 100))
  X    <- cbind(1, grid$pdq39_T0)
  se   <- sqrt(rowSums((X %*% sandwich::vcovHC(m, "HC3")) * X))
  half <- qt(0.975, m$df.residual) * se
  mutate(grid, T0 = predict(m, grid), lower = T0 - half, upper = T0 + half)
}

panel_scatter <- function(s) {
  d   <- filter(scores, scale == s, !is.na(T0), !is.na(pdq39_T0))
  rho <- filter(correlations, angehoerige == s, betroffene == "PDQ-39")
  # The correlation must belong to exactly the pairs shown
  stopifnot(nrow(rho) == 1, rho$n == nrow(d))
  trend <- linear_trend(d)
  # Nothing may lie outside the axis
  stopifnot(max(d$T0, trend$upper) <= max(Y_BREAKS[[s]]), trend$lower >= 0)

  rho_text <- paste0("\u03c1 = ", format_number(rho$rho), " (",
                     format_number(rho$lo), " to ", format_number(rho$hi), ")")

  ggplot(d, aes(pdq39_T0, T0)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), data = trend, fill = BAND) +
    geom_line(data = trend, colour = INK_LIGHT, linewidth = 1) +
    geom_point(shape = 1, colour = DATA, size = 1.8, stroke = 0.7) +
    scale_x_continuous(breaks = seq(0, 60, 20)) +
    scale_y_continuous(breaks = Y_BREAKS[[s]], limits = range(Y_BREAKS[[s]]),
                       expand = expansion(mult = 0.03)) +
    coord_cartesian(clip = "off") +
    guides(x = SHORT_AXIS, y = SHORT_AXIS) +
    labs(title = PANEL_TITLES[[s]],
         subtitle = paste0(DIRECTIONS[[s]], "\nn = ", rho$n, "\n", rho_text),
         x = shared_x_title(s, "PDQ-39 of the patient (higher = worse)"),
         y = s) +
    theme_relatives()
}

draw_figure(
  panel_scatter,
  title      = "Patients\u2019 quality of life and relatives\u2019 scores",
  subheading = paste("Circles: pairs at baseline. Line: linear trend with",
                     "95 % interval. \u03c1: Spearman correlation")
) |>
  save_figure("fig2_pdq39", height = 140)


# =========================================================
# 5) Figure 3: scores at baseline and after 6 months
# =========================================================
# Thin line = one relative, thick line = median. Same relatives as in the group
# comparison of 02_longitudinal_anova.R: both forms, all allocation variables.
# Both arms share one x axis: control at 0 and 1, intervention at 2.35 and 3.35.
ARM_START <- c(Control = 0, Intervention = 2.35)

panel_course <- function(s) {
  both_forms <- filter(scores, scale == s, !is.na(T0), !is.na(T6),
                       in_group_model)

  single <- both_forms |>
    tidyr::pivot_longer(c(T0, T6), names_to = "visit", values_to = "score") |>
    mutate(x = ARM_START[as.character(group)] + (visit == "T6"))

  # Numbers stand left of the median at T0 and right of the median at T6
  medians <- single |>
    summarise(score = median(score), .by = c(group, visit, x)) |>
    mutate(label   = format(score, drop0trailing = TRUE, trim = TRUE),
           label_x = x + ifelse(visit == "T0", -0.14, 0.14),
           align   = ifelse(visit == "T0", 1, 0))

  # Numbers of persons and medians must agree with the table from 02
  shown <- both_forms |>
    summarise(n = n(), median_T0 = median(T0), median_T6 = median(T6),
              .by = group) |>
    arrange(group)
  table_02 <- filter(descriptives, scale == s) |> arrange(group)
  stopifnot(as.character(shown$group) == table_02$group,
            shown$n == table_02$n,
            all.equal(shown$median_T0, table_02$median_T0),
            all.equal(shown$median_T6, table_02$median_T6))

  highest <- max(single$score)
  arm_names <- count(both_forms, group) |>
    mutate(x = ARM_START[as.character(group)] + 0.5,
           y = highest * 1.06,
           label = paste0(group, "\nn = ", n))

  ggplot(single, aes(x, score, colour = group)) +
    geom_line(aes(group = patient), alpha = 0.3, linewidth = 0.4) +
    geom_line(aes(group = group), data = medians, linewidth = 1.6) +
    geom_point(aes(shape = group), data = medians, size = 4) +
    geom_text(aes(label_x, label = label, hjust = align), data = medians,
              family = FONT, fontface = "bold", colour = INK,
              size = SIZE_LABEL) +
    geom_text(aes(x, y, label = label), data = arm_names, family = FONT,
              colour = INK, size = SIZE_LABEL, lineheight = 1, vjust = 0) +
    scale_colour_manual(values = ARM_COLOURS) +
    scale_shape_manual(values = ARM_SHAPES) +
    scale_x_continuous(breaks = sort(c(ARM_START, ARM_START + 1)),
                       labels = c("0", "6", "0", "6"),
                       expand = expansion(add = 0.45)) +
    scale_y_continuous(breaks = scales::breaks_extended(5)(c(0, highest)),
                       limits = c(0, NA),
                       expand = expansion(mult = c(0.02, 0.2))) +
    coord_cartesian(clip = "off") +
    guides(y = SHORT_AXIS) +
    labs(title = PANEL_TITLES[[s]], subtitle = DIRECTIONS[[s]],
         x = shared_x_title(s, "Months after baseline"), y = NULL) +
    theme_relatives() +
    theme(axis.line.x = element_blank(), axis.ticks.x = element_blank())
}

draw_figure(
  panel_course,
  title      = "Relatives\u2019 scores before and after the 6-month trial",
  subheading = "Thin lines: single relatives. Thick lines and numbers: median"
) |>
  save_figure("fig3_course", height = 160)


# =========================================================
# 6) Figure 4: simple correlations (added later, exploratory)
# =========================================================
# A shaded table: rows = condition of the patient, columns = scales of the
# relative. The WHO-5 is reversed, so that a positive number always means: the
# worse the patient's condition, the worse the relative feels.

# file = label in zusatz_korrelationen.csv; rows of one block stand together
FIG4_ROWS <- tibble::tribble(
  ~file,                      ~label,                              ~block,
  "PDQ-39",                   "Worse quality of life (PDQ-39)",    1,
  "NMSS",                     "Non-motor symptoms (NMSS)",         2,
  "UPDRS I (nichtmotorisch)", "Non-motor symptoms (MDS-UPDRS I)",  2,
  "BDI-II",                   "Depression (BDI-II)",               2,
  "UPDRS III",                "Motor signs (MDS-UPDRS III)",       3,
  "Hoehn & Yahr",             "Disease stage (Hoehn & Yahr)",      3,
  "Krankheitsdauer",          "Disease duration",                  4,
  "Alter",                    "Age",                               4
)
FIG4_COLUMNS <- c("ZBI"    = "A  More burden\n(ZBI)",
                  "BDI-II" = "B  More depression\n(BDI-II)",
                  "WHO-5"  = "C  Less wellbeing\n(WHO-5, reversed)")

# n differs between the rows, so the smallest and largest are shown
n_ranges <- correlations |>
  summarise(n = paste(unique(range(n)), collapse = "\u2013"),
            .by = angehoerige)
column_labels <- paste0(FIG4_COLUMNS, "\nn = ",
                        n_ranges$n[match(names(FIG4_COLUMNS),
                                         n_ranges$angehoerige)])

cells <- correlations |>
  inner_join(FIG4_ROWS, by = c(betroffene = "file")) |>
  mutate(
    sign   = ifelse(angehoerige == "WHO-5", -1, 1),
    est    = sign * rho,
    lower  = pmin(sign * lo, sign * hi),
    upper  = pmax(sign * lo, sign * hi),
    column = factor(angehoerige, levels = names(FIG4_COLUMNS),
                    labels = column_labels),
    row    = factor(label, levels = rev(FIG4_ROWS$label))
  )
stopifnot(nrow(cells) == 24, nrow(correlations) == 24, max(cells$est) < 0.45)

shaded_table <- ggplot(cells, aes(column, row)) +
  geom_tile(aes(fill = est), colour = "white", linewidth = 1.5) +
  geom_text(aes(label = format_number(est)), family = FONT, fontface = "bold",
            colour = INK, size = 18 / .pt, nudge_y = 0.16) +
  geom_text(aes(label = paste(format_number(lower), "to",
                              format_number(upper))),
            family = FONT, colour = INK, size = SIZE_LABEL, nudge_y = -0.2) +
  facet_grid(block ~ ., scales = "free_y", space = "free_y") +
  # White = 0 or below, darker = stronger; light enough for dark text
  scale_fill_gradient(low = "#FFFFFF", high = "#9A9A9A", limits = c(0, 0.45),
                      oob = scales::squish) +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_relatives() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        strip.text = element_blank(), panel.spacing.y = unit(4, "mm"))

join_panels(
  list(shaded_table),
  title      = "Patients\u2019 condition and relatives\u2019 wellbeing",
  subheading = paste0("Spearman correlation at baseline with 95 % interval; ",
                      "darker = stronger\n",
                      "0 = no association, 1 = perfect association")
) |>
  save_figure("fig4_correlations", height = 202)

cat("Saved: Output/figures/fig1 to fig4 (pdf, png)\n")
