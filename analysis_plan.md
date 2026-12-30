# Analysis plan: burden of relatives of people with Parkinson's disease

**As of:** 2026-12-30, version 1.0 (translated from the German working version)
**Status:** approved by David Pedrosa on 2026-12-30. The results were known at the time of approval: all four parts were computed as a draft on 2026-12-24, based on version 0.2 (`01a_prepare_patients.R`, `01c_main_analysis.R`), and the later additions on 2026-12-27.

## 1. What was known before this plan

This plan is not a preregistration. The following was available before it was written:

- the distribution of the relatives' ZBI, BDI-II and WHO-5 at baseline (mostly low burden)
- the group comparisons of change for all three scales (no difference detected)
- earlier predictor analyses in the project (`06_predictors_zbi.R`), which contain no characteristics of the patients

At version 0.2, associations between characteristics of the patients and scores of the relatives had **not** yet been computed. For parts 2 and 3, the plan therefore defines the procedure before these results were first seen. Part 4 is explicitly exploratory.

## 2. Research questions

| Part | Question | Role |
|---|---|---|
| 1 | Do patients with and without a participating relative differ? | description of selection |
| 2 | Which characteristics are associated with the relatives' burden at baseline? | **main analysis** |
| 3 | Does burden change together with the patient's condition? | secondary analysis |
| 4 | Does the course differ between intervention and control? | exploratory |

## 3. Study and sample

- **211 patients** were randomised: 103 control, 108 intervention. This agrees with the main manuscript. The patient export contains three further IDs (all intervention). They are not in the randomisation table and are not analysed. One of them did not meet the inclusion criteria; for the other two there are no clinical data. None of the three has ZBI, BDI-II or WHO-5 forms from a relative.
- One randomised person (intervention, with a participating relative) is excluded because the date of birth was entered incorrectly and cannot be clarified. This was decided on 2026-12-27, after the first draft computation.
- **210 patients** are analysed: 103 control, 107 intervention. Allocation followed a D-optimal procedure using BDI, Hoehn & Yahr, PDQ-8 and age.
- The main analysis of the trial excludes 12 randomised persons (withdrawal, death or technical problems). They remain included here, because part 2 analyses the baseline and a later dropout does not invalidate the values at T0. 4 of the 12 belong to the 77 pairs, all with forms from the relative at T0 only. The analysis without them is sensitivity analysis 7.
- The date of inclusion is also the date of randomisation.
- The intervention lasted 6 months and consisted of a Parkinson nurse, physician care and an app. It did not target burden, depression or wellbeing of the relatives.
- All relatives were contacted, 78 took part. After the exclusion, **77 pairs** remain: 41 control, 36 intervention.
- Missing forms of relatives who did not take part are **not dropout** and are not imputed.
- The study protocol names the relatives' questionnaires as endpoints but does not specify analyses for them. The choice of analyses comes from this plan and is reported as such.

## 4. Outcomes and predictors

### Outcomes (relatives)

- **Primary:** ZBI sum score (22 items, 0–88, higher = more burden)
- **Secondary:** BDI-II (0–63), WHO-5 (0–100)

### Predictors of the main analysis

| Predictor | Person | Unit of the estimate |
|---|---|---|
| MDS-UPDRS part III | patient | per 10 points |
| Disease duration since diagnosis | patient | per 5 years |
| PDQ-39 summary index | patient | per 10 points |
| Age at inclusion | patient | per 10 years |
| Sex | relative | female vs. male |

Five predictors are the upper limit for about 70 to 77 pairs. No further predictors are added after seeing the results, and there is no automatic variable selection.

Deliberately not in the model: Hoehn & Yahr (overlaps with UPDRS III), PDQ-8 (part of the PDQ-39) and the patients' BDI (overlaps with the emotional part of the PDQ-39; see sensitivity analysis).

## 5. Data preparation

### Visits

- The date "completed on / postmark" counts, not the date of data entry.
- T0 is the baseline, T6 the assessment after 6 months.
- Each form of a relative is assigned to the nearer visit: T0 of the patient or T0 plus 183 days. If there are several forms, the closest one counts.
- For the PDQ-39, T0 is the first form and T6 the last one, provided it was completed at least 120 days later.
- For the NMSS, the visit is determined by the date, not by the order of the forms. One duplicate form and one incorrectly entered year were corrected in the process.
- Age refers to the date of inclusion, as in the main analysis of the trial. Disease duration is calculated from month and year of diagnosis to T0.

### Sum scores

All sum scores are recalculated from the single answers, because missing answers count as 0 in the sums that were delivered. If few answers are missing, the score is prorated with the mean of the person's other answers; otherwise it is missing.

| Scale | At most missing | Basis |
|---|---|---|
| ZBI | 4 of 22 | own rule (below 20 %) |
| BDI-II | 2 of 21 | own rule (below 10 %) |
| WHO-5 | 0 of 5 | own rule |
| MDS-UPDRS part III | 7 of 33 | Goetz et al. 2015 (doi:10.1002/mds.26153): 7 if values are missing at random, 3 if always the same ones are missing. In the pairs, at most 3 are missing at T0, so both limits give the same result. |
| PDQ-39 | at most half per domain | as in the main analysis of the trial |
| NMSS | 6 of 30 | limit (80 % answered) as in the main analysis of the trial, but without prorating there |
| PDQ-8 | 1 of 8 | own rule |

The PDQ-39 summary index is the mean of the eight domains (0–100 each, higher = worse). It is only calculated if all eight domains are available. The question on support by a partner (question 28) is left blank by persons living alone and then counts as missing.

### Implausible entries

Because of the study IDs, entries to be checked in the original forms are kept in a separate list outside the repository. Every correction is documented with old value, new value and reason. Entries that cannot be clarified count as missing. Dates of birth in which only the weekday does not match are used as entered; the date counts.

### Availability in the 77 pairs (files as delivered)

| Characteristic | Available |
|---|---|
| UPDRS III | 77 |
| PDQ-39 | 76 |
| Age of the patient | 77 |
| Disease duration | 73 |
| Sex of the relative | 73 |
| **all five predictors** | **68** |

## 6. Statistical analysis

### Part 1: participation

- Comparison of patients with (77) and without (133) a participating relative: age, sex, disease duration, Hoehn & Yahr, UPDRS III, PDQ-39, BDI, living situation (alone or not) and group.
- Standardised differences are reported. Values above 0.2 are considered noteworthy; p-values are not reported.
- Logistic regression of participation on age, sex, disease duration, Hoehn & Yahr, PDQ-39, living situation and group, with odds ratios and 95 % confidence intervals.
- The demographic form with the intention to participate was mostly completed after randomisation, but the group was not yet known at that time. The intention can therefore not have been influenced by the group. Intention and actual participation agree with few exceptions. The group stays in the model as a check.
- Limitation: patients were not asked whether they have a person who could take part as a relative. This includes not only partners but also other family members and acquaintances. Part 1 therefore describes participation among all patients and cannot distinguish whether nobody was available or somebody did not want to take part. "Living alone" is not taken to mean that there are no relatives.

### Part 2: baseline (main analysis)

- **Model:** ordinal regression (proportional odds) of the ZBI sum score on the five predictors. It suits the skewed distribution with many low values and does not require a normal distribution.
- All five predictors are entered together, continuous predictors linearly.
- **Reporting:** odds ratios with 95 % confidence intervals. The p-values of the five predictors for the ZBI are corrected according to Holm.
- BDI-II and WHO-5 are analysed with the same model and labelled as secondary.
- **Checks:** proportional odds assumption graphically, collinearity by variance inflation factors, influential persons by leaving out single pairs.
- The group is not a predictor, because the intervention cannot have had an effect at baseline.
- Only pairs with a form of the relative at T0 are included.

### Part 3: course

- Linear mixed model for the ZBI at T0 and T6 with a random intercept per pair.
- UPDRS III and PDQ-39 are each split into the mean of the pair (differences **between** pairs) and the deviation from it (change **within** a pair).
- Further terms: visit, group, age, disease duration at T0, sex of the relative.
- The two effects within pairs are of interest. They describe joint change and do not prove a cause.

### Part 4: group comparison (exploratory)

- **Model (since version 0.11):** linear regression of the score at T6 on group and score at T0 (ANCOVA) for each scale, with robust standard errors (HC3). Adjusting for the baseline score usually makes better use of the data than comparing changes, and it balances chance differences at baseline. Pairs with both forms are included, without imputing missing forms (`02_longitudinal_anova.R`).
- **Checks:** ordinal regression with the same variables, because the scores are skewed, and the linear mixed model planned originally with group, visit, their interaction and a random intercept, which also uses pairs with only one form.
- **Sensitivity analysis study centre (added later, since version 0.13):** the same ANCOVA, additionally adjusted for the centre (Hamburg or Marburg), because the main analysis of the trial does so too. The centre was not used for allocation. It is assigned as in the trial: postal code below 30000 = Hamburg, otherwise Marburg; if the postal code is missing, by the list of the trial. Of the 77 pairs, 37 belong to Hamburg and 39 to Marburg; for one, the centre is unknown. This pair is not among those with both forms, so the sample stays the same.
- All models are adjusted for the four allocation variables of the patients at T0: BDI, Hoehn & Yahr, PDQ-8 and age.
- The group difference is reported with a 95 % confidence interval, without a statement on significance.
- With this sample, only differences from about 5.6 points (ZBI), 4.8 points (BDI-II) and 13 points (WHO-5) would have been detectable with 80 % power. Not detecting a difference does not mean that there is no effect.
- Relatives took part voluntarily, but the intention to do so was stated without knowledge of the group. Bias through participation is therefore unlikely. It remains possible through the few deviations from the intention and through missing forms at T6.

### Additions: made later, exploratory

Additions A and B were decided on 2026-12-27, when the results of the main analysis were already known. They do not replace the main analysis and are labelled as added later in the report.

**A. Simple associations at baseline.** Spearman correlations with 95 % confidence intervals, without p-values, between the scores of the relatives (ZBI, BDI-II, WHO-5) and those of the patients (UPDRS III, Hoehn & Yahr, disease duration, PDQ-39, BDI-II, NMSS, MDS-UPDRS part I as a further measure of non-motor symptoms, age). In the UPDRS I, at most 1 of 13 values may be missing.

**B. Non-motor symptoms and depression.** The same ordinal model as in part 2, for all three scales of the relatives, with the patients' NMSS (per 20 points) and BDI-II (per 4 points) **instead of** the PDQ-39, plus UPDRS III, disease duration, age and sex of the relative. Reason: non-motor symptoms and depression influence quality of life. With the PDQ-39 in the same model, part of their association with burden would be adjusted away.

- The NMSS itself contains questions on mood and overlaps with the BDI-II. The model is therefore also computed with the NMSS only (B1) and with the BDI-II only (B2).
- With six predictors, model B exceeds the upper limit of five given in section 4. The estimates are correspondingly uncertain.
- Odds ratios with 95 % confidence intervals are reported, without p-values. Missing values are handled as in section 7, additionally with complete pairs only.
- This procedure was defined before the NMSS was compared with the scores of the relatives. The correlations of the BDI-II were already known.

**C. Indirect effect of the intervention.** Question: does the intervention affect the relatives by changing the patients' condition?

- Path a: condition of the patient at T6 on group. Path b: score of the relative at T6 on the condition of the patient at T6 and group. Both models contain the T0 values of patient and relative as well as age and Hoehn & Yahr of the patient. The indirect effect is a × b, with a 95 % bootstrap interval (5000 draws, within groups).
- The main interest is PDQ-39 → ZBI. NMSS and BDI-II of the patients as well as BDI-II and WHO-5 of the relatives are also computed, and all are reported.
- Path b for the patients' BDI-II is additionally given per 4 points (see below).
- MDS-UPDRS part III is not examined as a mediator, although the main trial plans to do so. The intervention was directed at the patients, not at the relatives, and there is no hypothesis for this pathway that was justified in advance (decided on 2026-12-27).
- Limitations: condition and burden are measured at the same time, so the direction remains open. Path b is not randomised, and the sample is small for indirect effects. The result can support a hypothesis but cannot prove a mechanism.

**D. Effect by burden at baseline.** Because most relatives have little burden at T0, an effect might only be visible in those with more burden. For each scale, the ANCOVA of part 4 is extended by the interaction group × score at T0, with a check whether the result depends on single pairs.

C and D were defined on 2026-12-27, after the group comparisons were known but before C and D were computed. An interaction of the group with WHO-5 and BDI-II at T0 for the ZBI was already known from `06_predictors_zbi.R`. Estimates with intervals are reported, no p-values. No further mediators or subgroups are searched for (`15_indirect_effects.R`).

**Unit for the patients' BDI-II.** Associations are given per 4 points throughout, because a single point has little clinical meaning. This is about the size of the minimal clinically important difference (MCID) in Parkinson's disease: about 3 to 6 points, depending on the method (Soltaninejad et al. 2025, doi:10.1007/s40520-025-03212-3; 112 persons with Parkinson's disease and depression, improvement under behavioural therapy). In general, the MCID depends on the baseline score (Button et al. 2015, estimated reduction of 17.5 %). The unit was chosen later, when the results were known. It only changes the presentation, not models or conclusions. The BDI-II is not split into groups at this value.

## 7. Missing values

- **Single answers:** rules in section 5.
- **Predictors in parts 1 and 2:** multiple imputation with 50 datasets. The imputation model contains all variables of the analysis model including the outcome. The analysis with complete pairs only is a sensitivity analysis.
- **Missing form at T0 or T6:** not imputed. The ANCOVA uses pairs with both forms. The mixed models also use pairs with only one form and assume that missingness can be explained by the observed values.

## 8. Sensitivity analyses

1. pairs with complete data only
2. without patients who were examined in the OFF state according to the UPDRS
3. without pairs with unclear entries from the checklist
4. part 2 with the patients' BDI instead of the PDQ-39
5. part 2 with linear regression and robust standard errors
6. only relatives who are partners
7. without the 12 persons who were excluded from the main analysis of the trial

The conclusion is based on the main analysis. Deviating results are reported.

## 9. Implementation and data protection

- Analysis in R. New analyses go into their own files. `01_clean_baseline.R` (sum scores, NMSS and BDI of the patients) and `02_longitudinal_anova.R` (ANCOVA instead of ANOVA) were adapted. The README lists the older scripts that are kept for documentation only.
- Random numbers use a fixed seed, package versions are recorded.
- Data and results at the level of single persons stay outside the repository. Dates of birth, postal codes and free text are not included in the analysis dataset.
- Changes after approval are entered in section 11 with date and reason.

## 10. Open points

None. The plan was approved on 2026-12-30.

## 11. Changes

| Date | Version | Change |
|---|---|---|
| 2026-12-24 | 0.1 | first draft |
| 2026-12-24 | 0.2 | one person who had not been included was removed (213 instead of 214); date of randomisation, unknown group at the time of the intention to participate, and status of the protocol added |
| 2026-12-24 | 0.3 | draft computation before approval documented; technical definitions added (assignment of forms to T0 and T6, rule for PDQ-8). Research questions, predictors and models unchanged |
| 2026-12-27 | 0.4 | one person excluded because the date of birth cannot be clarified (212 patients, 77 pairs), everything recomputed. For comparison, OR of the PDQ-39 for the ZBI with this person 1.47 (95 % CI 1.02–2.12), without 1.46 (1.01–2.11) |
| 2026-12-27 | 0.5 | sample aligned with the randomisation table (211 randomised, 210 analysed); two IDs that were not randomised removed. Part 1 recomputed, parts 2 to 4 unchanged. Handling of dates of birth defined |
| 2026-12-27 | 0.6 | limit for UPDRS III confirmed at the source; "no relatives" no longer an open point but described as a limitation of the study. No change to the computations |
| 2026-12-27 | 0.7 | group sizes checked against the main manuscript (103 and 108), last open point on content closed |
| 2026-12-27 | 0.8 | added later: table of correlations (computed) and additional model with NMSS and BDI-II of the patients (not yet computed, data missing). Main analysis unchanged |
| 2026-12-27 | 0.9 | NMSS included (two persons with a wrong visit in the export corrected), addition B defined and computed. Data preparation aligned with the main analysis of the trial: age at inclusion instead of at T0 (28 persons, 1 year each), one PDQ-39 at T6 left out. Everything recomputed, parts 1 to 4 practically unchanged (OR of the PDQ-39 for the ZBI 1.46; 95 % CI 1.01–2.10) |
| 2026-12-27 | 0.10 | decided: the 12 persons excluded from the main analysis of the trial remain included; analysis without them added as sensitivity analysis 7. The result was known when this was decided. Other computations unchanged |
| 2026-12-27 | 0.11 | part 4: regression adjusted for baseline instead of the mixed model as main model; the mixed model remains as a check. Additions C (indirect effect) and D (effect by burden at baseline) defined before computation. Parts 1 to 3 unchanged |
| 2026-12-27 | 0.12 | patients' BDI-II given per 4 points instead of per 5 points (addition B, sensitivity analysis 4) or per 1 point (addition C). Conversion only, models unchanged |
| 2026-12-27 | 0.13 | part 4: sensitivity analysis with study centre added after the group comparisons were known. Difference without and with centre: ZBI 1.3 and 1.3; BDI-II −1.9 and −2.0; WHO-5 1.2 and 1.9 points. MDS-UPDRS III deliberately not added as a mediator. Other computations unchanged |
| 2026-12-30 | 1.0 | plan approved, results already known. Scripts renamed (now `01a_prepare_patients.R`, `01c_main_analysis.R`, `15_indirect_effects.R`); in section 4, "age at T0" corrected to "age at inclusion", as computed since version 0.9. Models and results unchanged |
