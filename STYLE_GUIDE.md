# Relatives of patients with Parkinson's disease: style guide

Conventions for the active scripts in `relativesPPR/`. The guide follows the
ParkProReakt style guide (`flagshipPPR/`) and says where this project differs.

- **Part I:** code style
- **Part II:** analysis conventions
- **Part III:** figures
- **Part IV:** where the code does not follow this guide yet

If this guide and `analysis_plan.md` disagree on an analysis, **the analysis plan
applies**. Earlier scripts listed in the README as "documentation only" are not
adapted to this guide.

---

# Part I: Code style

## 1. Files

- `NN_topic.R`, lowercase, without a version number. Git keeps the versions;
  changes to the analysis are logged in section 11 of `analysis_plan.md`.
  (ParkProReakt puts the version in the file name.)
- The file name in the header must match the actual file name.
- **`run_all.R` defines the order**, not the number in the file name. A new
  script is added there together with the files it writes.
- Every script starts with the same header as in the main trial, 79 characters
  wide: script name, purpose, authors (Liz Wappler, Anna Pedrosa, David Pedrosa),
  project, repository, inputs, outputs, usage. Notes such as rules and changes
  follow below a dashed line. Changes that move a result are dated and marked
  `**[CHANGES RESULTS]**`. Scripts kept for documentation carry a `Status` line.

## 2. Division of labour

| Script | Does | Does not |
|---|---|---|
| `00_setup.R` | packages, helpers, import of the relatives' exports | score, model |
| `01_clean_baseline.R` | sum scores of relatives; BDI-II and NMSS of patients; T0/T6 | model |
| `01a_prepare_patients.R` | all other patient data, writes `patients.csv` | model |
| `01b_table1.R` | Table 1 | test differences |
| `01c_main_analysis.R` | participation, main analysis, course, additional models | change raw data |
| `02_longitudinal_anova.R` | group comparison (ANCOVA) | impute questionnaires |
| `15_indirect_effects.R` | exploratory indirect effect and interaction | search for further mediators |
| `16_figures.R` | all figures | estimate; numbers come from the result files |
| `run_all.R` | run everything in order | compute |

Corrections of single values are never written into a script. They go into
`Data/manual/corrections.csv` with the reason, and **study IDs never appear in
code or documentation in the repository**.

## 3. Names

`snake_case`, constants in `UPPER_SNAKE`. A name describes the content, not the
operation that produced it.

| Kind | Pattern | Example |
|---|---|---|
| Constant | `UPPER_SNAKE` | `N_BOOT`, `COVARIATES` |
| Long data | `<scale>_long` | `zbi_long` |
| Function | `verb_noun()` | `score_relatives()` |
| Values at a visit | `<name>_T0`, `<name>_T6` | `pdq39_T0` |
| Rescaled predictor | name + `_per` + step | `pdq39_per10` = PDQ-39 per 10 points |
| Figure, table object | `fig_*`, `tab_*` | `fig_main_forest` |

Groups are always `Control`, `Intervention`, in this order. Scales are written
`ZBI`, `BDI-II`, `WHO-5`, `PDQ-39`, `NMSS`, `MDS-UPDRS III`. Because the BDI-II
exists for both persons, always say whose it is: `pbdi` is the patient's.

## 4. Code

- 2 spaces, `<-`, base pipe `|>`, lines up to 80 characters.
- ASCII in code, comments and messages. Exceptions: German answer texts that
  must match the export, and figure labels.
- Comments explain why, not what. English in new scripts.
- `library()` only for packages used throughout; otherwise `pkg::fun()`.
  `dplyr::select()` and `dplyr::filter()` are masked easily.

## 5. Fail loudly

```r
# Unknown answers stop the script instead of becoming NA
if (length(bad)) stop("Unknown answers: ", paste(bad, collapse = " | "))

# One row per person before every join
stopifnot(!anyDuplicated(d$patient))

# Expected sample size
stopifnot(nrow(tab_data) == 77)

# Factor levels are always explicit
factor(group, levels = c("Control", "Intervention"))
```

## 6. Reproducibility

- One fixed seed (`20251130`) wherever random numbers are used.
- Every script runs on its own in a fresh R session.
- Package versions are written to `Output/results/sessionInfo.txt`.
- `Data/` and `Output/` stay out of Git. Tables with single persons are not
  shared.

---

# Part II: Analysis conventions

## 7. Question and sample

The main question is cross-sectional: which patient characteristics are
associated with the relatives' burden (ZBI) at T0? The group comparison is
exploratory. 211 patients were randomised, 210 are analysed, 77 relatives took
part. Relatives who did not take part are not dropouts.

Unlike the main trial, the 12 patients excluded there stay in; the analysis
without them is a sensitivity analysis.

## 8. Direction and units

| Scale | Person | Range | Higher means | Reported per |
|---|---|---|---|---|
| ZBI | relative | 0-88 | more burden | 1 point |
| BDI-II | relative | 0-63 | more depressive symptoms | 1 point |
| WHO-5 | relative | 0-100 | **better** wellbeing | 1 point |
| PDQ-39 | patient | 0-100 | worse quality of life | 10 points |
| NMSS | patient | 0-360 | more symptoms | 20 points |
| BDI-II | patient | 0-63 | more depressive symptoms | 4 points |
| MDS-UPDRS III | patient | 0-132 | worse motor function | 10 points |
| Disease duration | patient | | | 5 years |
| Age | patient | | | 10 years |

Group differences are always **Intervention minus Control**. Odds ratios above 1
mean higher values on the scale, which is unfavourable for ZBI and BDI-II but
favourable for WHO-5.

## 9. Models

| Question | Model |
|---|---|
| Baseline, main analysis | proportional-odds regression, five predictors |
| Course within pairs | linear mixed model, between and within separated |
| Group comparison | `T6 ~ group + T0 + allocation factors`, HC3 standard errors |
| Indirect effect | product a x b, bootstrap interval |

- Baseline is a covariate, never also an outcome in the ANCOVA.
- Allocation factors are BDI-II, Hoehn & Yahr, PDQ-8 and age of the patient.
- The total effect of the group is never adjusted for values measured after
  randomisation. Only the mediation model contains them, on purpose.
- Predictors are chosen for content before seeing the result. No automatic
  selection, no predictor added or removed because of its p-value.

## 10. Missing data

- Few missing answers: prorated. The limits per scale are in the plan.
- Missing questionnaire: not imputed.
- Missing predictors in the participation and baseline models: multiple
  imputation, 50 datasets.
- T0 or T6 is assigned by date, not by the order of the forms. (The main trial
  ranks seven forms per patient; here there are only two visits.)

## 11. Reporting

- Estimate with 95 % confidence interval first. P-values only in the main
  analysis, Holm-corrected for the ZBI.
- Write "no difference was detected", never "there was no effect".
- Baseline differences between the groups are described, never tested.
- Everything added after results were known is labelled as added later.
- Associations are not described as effects. "Indirect effect" is the name of
  the statistic, not evidence of a mechanism.
- Two decimals for odds ratios and correlations, one for scale points.

---

# Part III: Figures

All figures are drawn with ggplot2 in `16_figures.R`; colours, sizes, theme and
panel functions are defined there once. This part says why they look as they do.

## 12. Principles

The style follows Tufte: ink is spent on data, not on decoration.

1. **At most four figures.** Related results are panels A, B, C of one figure,
   not separate figures. The letters always mean the same scale: A = ZBI,
   B = BDI-II, C = WHO-5.
2. **No decoration.** No grid, no frame, no background, no legend box. The axis
   line covers only the labelled range. Lines and groups are labelled directly.
3. **Show people and uncertainty.** Single persons where possible, 95 %
   intervals for every estimate. No bar charts of means.
4. **One colour.** Everything is grey; only the intervention arm is orange. Never
   colour by significance, no stars. In the shaded table (figure 4) the grey
   shows the size of the correlation, nothing else.
5. **Data fill the panel.** Score axes start at 0 and end at the data, not at the
   end of the scale.

## 13. Type, colours, sizes

| Element | Value |
|---|---|
| Font | Arial, embedded in the PDF |
| Title | 21 pt bold, `#222222`, a few words, says what is shown, no verdict |
| Subheading | 16 pt, lighter grey `#6B6B6B`, says how to read the figure |
| Panel title | 16 pt bold; below it scale, direction and n in `#6B6B6B` |
| All other text | 15 pt, nothing smaller |
| Data without arms | `#333333` |
| Axis and reference lines | `#9A9A9A`, thin |
| Control | `#4D4D4D` grey, circle |
| Intervention | `#D95F02` orange (as in the main trial), triangle |
| Format | 270 mm wide; PDF for submission, PNG with 300 dpi for drafts |

Sizes hold at the full width of 270 mm. Printed at 175 mm, the smallest text is
still about 10 pt.

If Arial is not installed, the script takes it from a Windows partition or from
the folder in `RELATIVES_FONT_DIR`; otherwise it warns and uses a substitute.

## 14. The four figures

| File | Content | Source |
|---|---|---|
| `fig1_predictors` | **main result (panel A):** odds ratios of the five predictors | `part2_main.csv` |
| `fig2_pdq39` | relatives' scores by PDQ-39 of the patient, one point per pair | derived data, `addition_a_correlations.csv` |
| `fig3_course` | scores at baseline and 6 months by arm, single lines and median | derived data |
| `fig4_correlations` | shaded table: Spearman correlations of eight patient characteristics | `addition_a_correlations.csv` |

Group differences and the indirect effect are reported in a table or in the
text. A figure of their own would give these exploratory results too much weight.

## 15. Rules per type

- **Estimates (figure 1):** number above the point, interval as a line.
  Order fixed by content, not by size or p-value. Odds ratios on a logarithmic
  axis; the row label contains the unit.
- **Scatter plot (figure 2):** open circles without transparency, so that overlap
  does not look like a darker group. The straight line (linear
  regression with 95 % confidence band, HC3) guides the eye; it is not the main
  model, which is ordinal and adjusted, and the caption says so. Spearman's rho with interval stands above the panel.
- **Shaded table (figure 4):** every cell shows the correlation and its interval.
  Rows are grouped by topic, not sorted by size. The WHO-5 is reversed and
  labelled so; a positive number always means that relatives feel worse when the
  patient's condition is worse. The values in the CSV file are not reversed.
- **Course (figure 3):** the same persons as in the model of
  `02_longitudinal_anova.R` (both forms, all allocation variables). The script
  stops if numbers or medians differ from its table. The numbers beside the thick line are the medians.

## 16. Captions

Every caption contains: what is shown, number of pairs, meaning of points and
lines, model and adjustment, direction of the scale, and "exploratory" where it
applies. Example for figure 1:

> **Figure 1.** Patient characteristics and caregiver burden at baseline (ZBI, 70
> pairs). Points are odds ratios for higher burden from one proportional-odds
> model containing all five predictors, lines are 95 % confidence intervals (not
> corrected for multiple testing). Missing predictors were multiply imputed.

Figure 2:

> **Figure 2.** Quality of life of the patients (PDQ-39) and scores of the
> relatives at baseline. Each circle is one pair. The line is an unadjusted
> linear regression with 95 % confidence band (robust standard errors), for
> illustration only; it is not the main model. ρ is Spearman's correlation with
> 95 % confidence interval.

Figure 4 (no p-values: they would not show how weak the associations are):

> **Figure 4.** Spearman correlations between characteristics of the patients
> and scores of the relatives at baseline, with 95 % confidence intervals. The
> WHO-5 is reversed, so that positive values always mean that relatives feel
> worse. All correlations were weak to moderate; the strongest (PDQ-39 and ZBI,
> ρ = 0.37) corresponds to about 14 % shared variance in ranks. The shading
> shows relative differences only: the darkest grey stands for 0.45, not for 1.
> Exploratory, added later, not corrected for multiple testing.

## 17. Check before saving

- Printed at final size: is all text legible?
- Printed in greyscale: are the arms still distinguishable?
- Do all numbers match the CSV file in `Output/`?
- Does a warning say that points were removed? Then the axis cuts off data.
- Can a single person be recognised, for example by an extreme value together
  with age? Then summarise.

---

# Part IV: Known deviations

| Where | Deviation | Consequence |
|---|---|---|
| `02_longitudinal_anova.R` | contains an ANCOVA; name kept because the scripts in `deprecated/` load it | none |
| `01b_table1.R` | no standardised mean differences between the arms | add if the journal asks for them |
