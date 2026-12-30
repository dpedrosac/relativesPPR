# Caregiver Burden in Relatives of Patients with Parkinson’s Disease

## Overview
This repository contains the analysis code for a study of relatives of patients with Parkinson’s disease who took part in a randomised trial (6-month intervention with Parkinson nurse, physician care and app; 211 patients randomised, 77 relatives analysed).

The main question is which characteristics of the patients are associated with the relatives' burden at baseline. The comparison between trial arms is exploratory. Questions, models and all later changes are documented in [analysis_plan.md](analysis_plan.md). The plan is not a preregistration.

---

## Outcomes

- **Caregiver burden** — Zarit Burden Interview (ZBI)
- **Psychological wellbeing** — WHO-5 Well-Being Index
- **Depressive symptoms** — Beck Depression Inventory II (BDI-II)

---

## Which Scripts to Run

Run in this order from the project folder:

| Step | Script | Purpose |
|---|---|---|
| 1 | `01_clean_baseline.R` | Sum scores of the relatives (ZBI, BDI-II, WHO-5) and of the patients (BDI-II, NMSS); characteristics of the relatives |
| 2 | `01a_prepare_patients.R` | Remaining patient data (age, disease duration, Hoehn & Yahr, MDS-UPDRS, PDQ-39) |
| 3 | `01b_table1.R` | Table 1: relatives and patients at baseline |
| 4 | `01c_main_analysis.R` | Participation, **main analysis (baseline)**, course over time, mixed-model check of the group comparison, additional NMSS/BDI-II model |
| 5 | `02_longitudinal_anova.R` | Exploratory group comparison at 6 months: linear regression adjusted for baseline (ANCOVA); sensitivity analysis with study centre |
| 6 | `15_indirect_effects.R` | Exploratory: indirect effect via the patients' condition, effect by baseline score |
| 7 | `16_figures.R` | All figures (PDF and PNG in `Output/figures/`) |

`00_setup.R` (packages, helpers, import) is loaded by the other scripts, except `01a` and `16`. Patient files are expected in `Data/patients_raw/`, the two files maintained by hand (`korrekturen.csv`, `pruefliste.csv`) in `Data/manual/`. `Data/derived/` holds intermediate results only and is rewritten on every run. None of these folders is in the repository.

Run everything in this order with one command (about one minute):

```bash
Rscript run_all.R
```

Conventions for code, analysis and figures are described in [STYLE_GUIDE.md](STYLE_GUIDE.md).

### Missing data
- Few missing answers within a questionnaire are prorated; the limits are listed in the analysis plan.
- Missing questionnaires are not imputed.
- Missing predictors in the participation and baseline models are handled by multiple imputation (50 datasets).

---

## Earlier Scripts (documentation only)

These scripts are kept in `deprecated/2026-12/` for transparency. **Do not report their results.** Their output is not part of the repository.

| Script | Reason | Replaced by |
|---|---|---|
| `02b_imputation_alternative.R`, `04b_effectsizes_alternative.R` | Alternatives tested during the revision | `01c`, `02` |
| `03_plots_main_analysis.R` | Figure does not show which line is which group | – |
| `04_sensitivity_effectsizes.R`, `05_outlier_sensitivity.R` | Group mean imputed for missing sums; largest changes deleted as outliers | `02` |
| `06_predictors_zbi.R`, `07_plots_predictors.R` | Many uncorrected single tests, no patient characteristics, care level lost in conversion | `01c` |
| `08_mcid_responder.R` | Many relatives start too low to improve by the threshold | `02` |
| `09_mice_sensitivity.R` | Hardly any values to impute | `02` |
| `13_Dropouts_Missing.R` | Written for an earlier data format | `01`, `01c` |

---

## Software Requirements

R ≥ 4.2. The current results were computed with R 4.6; package versions are written to `Output/entwurf/sessionInfo.txt`.

**Core packages:** tidyverse packages, gtsummary, gt, mice, ordinal, lmerTest, sandwich, car, patchwork, ragg, systemfonts

---

## Data Availability

Raw data cannot be shared due to ethical and privacy constraints.  
This repository provides analysis code to ensure reproducibility.

---

## Use of Large Language Models

Large language models (LLMs) were first used for code polishing, formatting and readability.

During the revision in December 2026, an LLM (Claude, Anthropic) was used mainly for implementation. It reviewed the existing scripts, suggested statistical methods, drafted the analysis plan and the style guide, and wrote most of the current code (`run_all.R`, `01a`, `01b`, `01c`, `02`, `02b`, `04b`, `15`, `16` and parts of `00` and `01`).

The research questions, the interpretation, and all decisions on study facts, exclusions, and analyses are the authors' own. David Pedrosa reviewed and verified all changes. The authors take full responsibility for the content; the LLM is not an author.

---

## Authors

Clinical research project on caregiver burden in Parkinson’s disease.

**Doctoral student:** Liz Wappler
Philipps-University Marburg / UKGM

**Author:** Anna Pedrosa
Department of Neurology  
Philipps-University Marburg / UKGM


**Supervisor:** David Pedrosa  
Department of Neurology  
Philipps-University Marburg / UKGM

---

## License

Code is provided for scientific transparency and reproducibility.
