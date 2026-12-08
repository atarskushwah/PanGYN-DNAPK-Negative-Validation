# PI Guide for Integrating the Additional Analysis into Manuscript v2.00

This document is for manuscript integration after the student has completed the analysis and the PI has checked Tables S4-S7.

Do not revise the manuscript before the original analysis has reproduced successfully.

---

# 1. Results section 3.1

The biological purpose of this section is to show that c-NHEJ proteins do not have equivalent effects on baseline cancer-cell fitness.

After the existing XRCC5/XRCC6/LIG4/NHEJ1 dependency paragraph, add the final distribution and paired-comparison results.

The paragraph must include:

- pooled XRCC5 median
- pooled XRCC6 median
- descriptive proportion of XRCC5 scores below -0.5
- descriptive proportion of XRCC6 scores below -0.5
- descriptive proportion of XRCC6 scores below -1.0
- LIG4 proportion below -0.5
- NHEJ1 proportion below -0.5
- XRCC5 vs LIG4 paired result
- XRCC5 vs NHEJ1 paired result
- XRCC6 vs LIG4 paired result
- XRCC6 vs NHEJ1 paired result

Preferred biological wording:

> Ku70 and Ku80 showed strong dependency across gynecologic cancer models, whereas LIG4 and NHEJ1 showed substantially weaker fitness effects.

Do not use:

> Ku dependency was uniformly constrained.

The analysis supports strong and consistent dependency, not necessarily uniformly low variance.

---

# 2. Methods

Add a short subsection after the existing dependency/co-dependency methods.

Suggested heading:

## Dependency distribution and repeated validation analyses

Include:

- descriptive Chronos distribution analysis
- lineage-specific and pooled summaries
- paired within-model Ku versus LIG4/NHEJ1 comparisons
- paired Wilcoxon signed-rank tests
- Holm correction
- repeated CACX XRCC6 outer cross-validation
- predefined TP53-MDM2 positive control

State clearly that:

> TP53 molecular status and MDM2 dependency were used as a prespecified biological positive control.

Do not imply that the positive control was selected after screening multiple alternatives.

---

# 3. CACX XRCC6 result

The original cervical XRCC6 result must be interpreted only after the repeated-resampling analysis is complete.

## If stable

Use the predefined criteria:

- median Delta_RMSE < 0
- at least 70% of repeats with Delta_RMSE < 0
- median OOF Pearson R > 0

If all are met, state cautiously that a cervical-specific predictive relationship persisted under repeated resampling.

Also state that the cervical cohort is small and requires validation in a larger independent dataset.

Do not call this a biomarker.

Do not state clinical utility.

## If not stable

Use wording equivalent to:

> The lower prediction error initially observed for XRCC6 in the small cervical cancer cohort was not stable under repeated resampling and was not reproduced in the larger ovarian, endometrial or pooled gynecologic cohorts.

This result is compatible with the main conclusion that baseline molecular features do not reproducibly explain Ku dependency across validation settings.

---

# 4. Positive-control analysis

The positive control should normally remain in Supplementary Results.

## If supportive

The main point is analytical validity.

Suggested interpretation:

> In the prespecified positive-control analysis, TP53 molecular status showed the expected relationship with MDM2 dependency and improved out-of-fold prediction relative to the intercept-only null. This indicated that the analytical framework could recover a biologically established dependency relationship when such a relationship was present.

Then contrast with DNA-PK/c-NHEJ:

> In contrast, baseline transcriptomic and genomic features did not reproducibly predict variation in Ku or PRKDC dependency.

## If not supportive

Do not force the control into the main manuscript.

Report it in Supplementary material.

Do not replace it with another control merely to obtain a favorable result.

---

# 5. Discussion

The revised Discussion should maintain the following biological sequence.

1. Ku70/Ku80 are strongly required for baseline cancer-cell fitness.
2. LIG4/NHEJ1 show much weaker baseline fitness effects.
3. The difference is present within individual cancer models.
4. Baseline molecular features do not reproducibly explain variation in Ku/PRKDC dependency.
5. Biochemical pathway membership does not imply equivalent dependency during unperturbed proliferation.
6. DNA damage-induced measurements may be more informative for pathway activity than basal molecular abundance.

Preferred wording:

> The requirement for individual c-NHEJ proteins during unperturbed proliferation does not necessarily correspond to their essential biochemical roles during DNA double-strand break repair.

Do not claim that this analysis identifies a new molecular mechanism.

Do not infer pathway switching solely from co-dependency.

---

# 6. Supplementary tables

Add:

- Table S4. Distribution of DNA-PK/c-NHEJ dependency across gynecologic cancer models
- Table S5. Paired comparison of Ku and downstream c-NHEJ dependency within gynecologic cancer models
- Table S6. Stability of XRCC6 molecular prediction in cervical cancer models
- Table S7. Prespecified positive-control analysis of TP53 status and MDM2 dependency

Table S6 and Table S7 should remain supplementary unless the final result materially changes the main manuscript conclusion.

---

# 7. Figures

Do not automatically add another main-text figure.

A supplementary figure may be considered if it adds information that is not already clear from Tables S4-S7.

Possible supplementary plots:

- XRCC5/XRCC6/LIG4/NHEJ1 distributions by gynecologic lineage
- repeated CACX XRCC6 Delta_RMSE distribution

Do not create a figure simply to increase figure count.

---

# 8. Abstract

Revise the Abstract only after Tables S4-S7 are finalized.

Safe biological sentence:

> Ku70 and Ku80 showed strong dependency across gynecologic cancer models, whereas LIG4 and NHEJ1 showed substantially weaker fitness effects.

Safe prediction sentence:

> Baseline transcriptomic and genomic features did not reproducibly predict variation in DNA-PK/c-NHEJ dependency across validation settings.

If the CACX XRCC6 signal is unstable, it does not need to be highlighted in the Abstract.

---

# 9. Conclusion

The Conclusion should remain biologically focused.

A suitable structure is:

> Across cervical, ovarian and endometrial cancer models, DNA-PK/c-NHEJ components showed distinct functional requirements. Ku70 and Ku80 were strongly required for cancer-cell fitness, whereas LIG4 and NHEJ1 showed substantially weaker dependency. Baseline transcriptomic and genomic features did not reproducibly explain variation in Ku or PRKDC dependency. These findings indicate that basal molecular abundance does not adequately represent functional dependence on DNA-PK/c-NHEJ and support direct assessment of DNA damage-induced pathway activity when defining DNA repair vulnerabilities in gynecologic cancer.

Modify this only if the final additional analysis changes the interpretation.

---

# 10. Final PI check before manuscript revision

Before integrating any text, confirm:

- original cohort sizes reproduce
- original Tables 1-3 reproduce
- Tables S4-S7 are complete
- CACX XRCC6 is classified using the predefined rule
- TP53-MDM2 positive control is interpreted without changing the prespecified control
- all numerical values in manuscript text match final CSV files
- no causal language is used for correlation or co-dependency
- no unsupported PRKDC missingness mechanism is stated
- no new exploratory analysis has been added without PI approval

Only after these checks should manuscript v2.00 be revised.
