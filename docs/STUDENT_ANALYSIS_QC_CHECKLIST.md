# Student Analysis and QC Checklist

Use this checklist before adding any result to manuscript v2.00.

## A. Data and environment

- [ ] Exact DepMap Public 26Q1 files used
- [ ] DEMETER2 v6 file used
- [ ] No raw file manually edited
- [ ] `Rscript 00_check_environment.R` completed
- [ ] Required packages installed
- [ ] All six raw files reported FOUND

## B. Reproduce original pipeline first

- [ ] `01_pangyn_harmonization.R` completed
- [ ] Pan-GYN N = 108
- [ ] CACX N = 18
- [ ] OVCX N = 56
- [ ] ENDOCX N = 34
- [ ] epithelial-only N = 89
- [ ] original Table 1 regenerated
- [ ] original Table 2 regenerated
- [ ] original Table 3A regenerated
- [ ] original Table 3B regenerated
- [ ] original Table S2A regenerated
- [ ] original Table S2B regenerated
- [ ] original Table S3 regenerated

If any original number changes materially, stop before interpreting the additional analysis.

## C. Dependency distribution analysis

Check `TableS4_DNAPK_cNHEJ_Dependency_Distributions.csv`.

- [ ] XRCC5 values present
- [ ] XRCC6 values present
- [ ] LIG4 values present
- [ ] NHEJ1 values present
- [ ] Pan-GYN statistics present
- [ ] CACX statistics present
- [ ] OVCX statistics present
- [ ] ENDOCX statistics present
- [ ] epithelial-only statistics present
- [ ] no impossible percentages
- [ ] N matches evaluable models

Do not interpret <-0.5 or <-1.0 as universal biological cutoffs. They are descriptive summaries.

## D. Paired analysis

Check `TableS5_Paired_Ku_vs_Downstream_cNHEJ.csv`.

- [ ] XRCC5-LIG4 present
- [ ] XRCC5-NHEJ1 present
- [ ] XRCC6-LIG4 present
- [ ] XRCC6-NHEJ1 present
- [ ] paired N is correct
- [ ] median paired differences have expected sign
- [ ] Holm-adjusted P values present

Primary interpretation: whether Ku dependency is consistently stronger within the same cancer models.

## E. CACX XRCC6 stability

Check `TableS6_CACX_XRCC6_Stability.csv`.

Record:

```
Number of repeats:
Median Delta_RMSE:
Percent repeats Delta_RMSE < 0:
Median OOF Pearson R:
```

Classification:

- Stable only if median Delta_RMSE < 0
- AND >=70% repeats improve on null
- AND median OOF R > 0

Otherwise call the apparent CACX result unstable/non-generalizing.

## F. Positive control

Check both Table S7 files.

Record:

```
TP53-WT N:
TP53-altered N:
TP53-WT median MDM2 dependency:
TP53-altered median MDM2 dependency:
Wilcoxon P:
Median positive-control Delta_RMSE:
Percent positive-control repeats Delta_RMSE < 0:
Median positive-control OOF R:
```

Expected direction: stronger MDM2 dependency in TP53-WT models.

Do not replace the control if it is unfavorable.

## G. Manuscript integration

Run:

```
Rscript 07_generate_v2_integration.R
```

Then inspect:

```
results/manuscript/v2_integration_ready_to_paste.md
```

- [ ] Every number checked against final CSV
- [ ] No claim stronger than the data
- [ ] No wording "comparatively constrained" unless justified
- [ ] Results distinguish baseline proliferation from DNA-damage-induced repair biology
- [ ] Co-dependency remains described as association, not mechanism
- [ ] Positive control remains supplementary unless clearly needed in main text
- [ ] CACX stability result interpreted according to the prespecified rule

## H. Final files to send PI

- [ ] Table S4
- [ ] Table S5
- [ ] Table S6
- [ ] Table S7 group comparison
- [ ] Table S7 CV
- [ ] analysis_decision_summary.txt
- [ ] v2_integration_ready_to_paste.md
- [ ] R warnings/errors copied into message if any
