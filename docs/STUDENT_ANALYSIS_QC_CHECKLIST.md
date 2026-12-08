# PI QC Checklist for Student Analysis

Use this checklist while running the PanGYN DNA-PK/c-NHEJ analysis.

Do not move to the next section until the current section is complete.

---

## 1. Repository and data

- [ ] Repository cloned successfully
- [ ] Working directory is the repository root
- [ ] Exact DepMap Public 26Q1 release used
- [ ] DEMETER2 v6 used
- [ ] All six raw files placed in `data/raw/`
- [ ] Raw CSV files not manually edited
- [ ] No columns renamed
- [ ] No rows manually removed

Required raw files:

```
Model.csv
CRISPRGeneEffect.csv
OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
OmicsCNGeneWGS.csv
OmicsSomaticMutations.csv
D2_combined_gene_dep_scores.csv
```

---

## 2. Environment check

Run:

```
Rscript 00_check_environment.R
```

Confirm:

- [ ] tidyverse installed
- [ ] data.table installed
- [ ] glmnet installed
- [ ] rsample installed
- [ ] broom installed
- [ ] all six raw data files reported FOUND

If any item is missing, stop and correct it.

---

## 3. Original analysis reproduction

Run:

```
Rscript 01_pangyn_harmonization.R
Rscript 02_pangyn_comparative_cv.R
Rscript 03_pangyn_codependency.R
Rscript 04_generate_pangyn_figures.R
```

Confirm:

- [ ] Pan-GYN N = 108
- [ ] CACX N = 18
- [ ] OVCX N = 56
- [ ] ENDOCX N = 34
- [ ] epithelial-only N = 89
- [ ] Table 1 generated
- [ ] Table 2 generated
- [ ] Table 3A generated
- [ ] Table 3B generated
- [ ] Table S1 generated
- [ ] Table S2A generated
- [ ] Table S2B generated
- [ ] Table S3 generated
- [ ] Figures regenerate without error

If any main manuscript value changes materially, stop and report it before continuing.

---

## 4. Additional analysis execution

Final run:

```
N_REPEATS=100 Rscript 06_additional_reanalysis.R
```

Windows PowerShell alternative:

```
$env:N_REPEATS="100"
Rscript 06_additional_reanalysis.R
```

Confirm:

- [ ] script finishes without fatal error
- [ ] `results/additional/` created
- [ ] analysis decision summary created

---

## 5. Table S4 check

Open:

```
TableS4_DNAPK_cNHEJ_Dependency_Distributions.csv
```

Confirm:

- [ ] XRCC5 present
- [ ] XRCC6 present
- [ ] LIG4 present
- [ ] NHEJ1 present
- [ ] Pan-GYN present
- [ ] CACX present
- [ ] OVCX present
- [ ] ENDOCX present
- [ ] epithelial-only Pan-GYN present
- [ ] N values are plausible
- [ ] percentages are between 0 and 100
- [ ] no unexpected missing values

Record for Pan-GYN:

```
XRCC5 median:
XRCC5 IQR:
XRCC5 % < -0.5:

XRCC6 median:
XRCC6 IQR:
XRCC6 % < -0.5:
XRCC6 % < -1.0:

LIG4 median:
LIG4 % < -0.5:

NHEJ1 median:
NHEJ1 % < -0.5:
```

---

## 6. Table S5 check

Open:

```
TableS5_Paired_Ku_vs_Downstream_cNHEJ.csv
```

Confirm all comparisons are present:

- [ ] XRCC5 vs LIG4
- [ ] XRCC5 vs NHEJ1
- [ ] XRCC6 vs LIG4
- [ ] XRCC6 vs NHEJ1

Record for pooled Pan-GYN:

```
XRCC5 vs LIG4
N:
Median paired difference:
Ku more negative n/N:
Holm P:

XRCC5 vs NHEJ1
N:
Median paired difference:
Ku more negative n/N:
Holm P:

XRCC6 vs LIG4
N:
Median paired difference:
Ku more negative n/N:
Holm P:

XRCC6 vs NHEJ1
N:
Median paired difference:
Ku more negative n/N:
Holm P:
```

---

## 7. CACX XRCC6 stability check

Open:

```
TableS6_CACX_XRCC6_Stability.csv
```

Record:

```
Number of repeated runs:
Median Delta_RMSE:
Percentage Delta_RMSE < 0:
Median OOF Pearson R:
Median active features:
```

Classify as stable only if:

- [ ] median Delta_RMSE < 0
- [ ] at least 70% of repeated runs have Delta_RMSE < 0
- [ ] median OOF Pearson R > 0

Final classification:

```
STABLE / NOT STABLE
```

Do not change the classification rule after seeing the result.

---

## 8. TP53-MDM2 positive control check

Open:

```
TableS7_TP53_MDM2_Positive_Control.csv
TableS7_TP53_MDM2_Positive_Control_CV.csv
```

Record:

```
TP53-WT N:
TP53-altered N:

TP53-WT median MDM2 dependency:
TP53-altered median MDM2 dependency:

Wilcoxon P:

Median Delta_RMSE:
Percentage Delta_RMSE < 0:
Median OOF Pearson R:
```

Check expected direction:

- [ ] TP53-WT shows more negative MDM2 dependency than TP53-altered

Do not replace this control if the result is unfavorable.

---

## 9. Manuscript integration file

Run:

```
Rscript 07_generate_v2_integration.R
```

Confirm:

- [ ] `results/manuscript/v2_integration_ready_to_paste.md` generated
- [ ] every number checked against final CSV files
- [ ] no number copied without verification
- [ ] no unsupported biological mechanism added
- [ ] no correlation described as causation
- [ ] no wording "uniformly constrained" used unless directly supported

---

## 10. Files to send to PI

Send:

- [ ] Table S4
- [ ] Table S5
- [ ] Table S6
- [ ] Table S6 OOF predictions
- [ ] Table S7 group comparison
- [ ] Table S7 CV
- [ ] analysis_decision_summary.txt
- [ ] v2_integration_ready_to_paste.md

Also report:

- [ ] all warnings
- [ ] all errors
- [ ] any mismatch in cohort size
- [ ] any mismatch with original manuscript values

---

## 11. Stop conditions

Stop the analysis and report to the PI if:

- cohort size differs from the expected value
- original tables do not reproduce
- script 01 fails
- script 02 fails
- script 03 fails
- script 06 fails
- a required raw file is missing
- the number of transcriptomic predictors is unexpectedly small
- MDM2 cannot be identified in the CRISPR file
- mutation columns required for TP53 classification are absent
- output tables contain impossible or obviously corrupted values

Do not repair these problems by manually editing the output.

Report the exact error message and the step at which it occurred.
