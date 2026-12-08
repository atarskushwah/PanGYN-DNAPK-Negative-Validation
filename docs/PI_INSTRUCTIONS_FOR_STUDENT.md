# PI Instructions for Completing the PanGYN DNA-PK/c-NHEJ Reanalysis

## Purpose of this work

Please complete the additional analyses for our PanGYN DNA-PK/c-NHEJ manuscript using the existing GitHub repository:

`PanGYN-DNAPK-Negative-Validation`

The purpose is not to redesign the study or add new exploratory analyses. The aim is to complete a small number of prespecified checks that will strengthen the current manuscript and allow us to revise version 2.00 with fully reproducible results.

Please follow the steps below exactly and do not change the analysis plan unless you discuss it with me first.

---

## 1. Use the existing GitHub repository only

Clone or download the latest version of the repository.

Do not create a separate analysis folder outside the repository.

All raw data should go into:

```
data/raw/
```

All processed files and results should remain in the folders already defined by the scripts.

---

## 2. Required data

The manuscript was developed using DepMap Public 26Q1 and DEMETER2 v6.

Please use the same release.

Do not use a newer DepMap release for this reanalysis, because changing the release may change model coverage, Chronos scores, mutation annotation and expression data.

The following files are required:

```
Model.csv
CRISPRGeneEffect.csv
OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
OmicsCNGeneWGS.csv
OmicsSomaticMutations.csv
D2_combined_gene_dep_scores.csv
```

Place all six files directly inside:

```
data/raw/
```

Do not edit, reformat or open-save these raw files in Excel before running the analysis.

If the downloaded file names are slightly different, confirm that they correspond to the correct DepMap 26Q1 datasets before renaming them.

---

## 3. Software requirements

Use R and preferably RStudio.

The following packages are required:

```r
install.packages(c(
  "tidyverse",
  "data.table",
  "glmnet",
  "rsample",
  "broom"
))
```

Once the packages are installed, open the repository folder as the working directory.

Run:

```bash
Rscript 00_check_environment.R
```

Before proceeding, confirm that all required raw files are reported as:

```
FOUND
```

If any file is reported as missing, stop and correct the file location before continuing.

---

## 4. First reproduce the existing manuscript analysis

Before running any additional analysis, the original results must reproduce.

Run these scripts in order:

```bash
Rscript 01_pangyn_harmonization.R
Rscript 02_pangyn_comparative_cv.R
Rscript 03_pangyn_codependency.R
Rscript 04_generate_pangyn_figures.R
```

Do not proceed to the new analysis if the original cohort numbers or major results differ materially from the manuscript.

The expected cohort structure is:

```
Pan-GYN: 108 models
CACX: 18
OVCX: 56
ENDOCX: 34
Epithelial-only Pan-GYN: 89
```

The original Tables 1, 2, 3A, 3B and Supplementary Tables S2A, S2B and S3 should regenerate.

If any of these fail to reproduce, send me the error message and the affected output before changing any script.

Do not try to fix a discrepancy by manually editing the output.

---

## 5. Run the additional analysis

After the original analysis reproduces, run:

```bash
N_REPEATS=100 Rscript 06_additional_reanalysis.R
```

Use 100 repeats for the final analysis.

This script performs four additional analyses.

### A. Dependency distribution analysis

This analysis summarizes dependency on:

- XRCC5 / Ku80
- XRCC6 / Ku70
- LIG4
- NHEJ1 / XLF

for:

- pooled Pan-GYN
- CACX
- OVCX
- ENDOCX
- epithelial-only Pan-GYN

The output will be:

```
results/additional/TableS4_DNAPK_cNHEJ_Dependency_Distributions.csv
```

Please check that the table contains:

- N
- mean
- SD
- variance
- median
- Q1
- Q3
- IQR
- minimum
- maximum
- number and percentage below -0.5
- number and percentage below -1.0

Do not interpret -0.5 or -1.0 as absolute biological definitions of essentiality. They are descriptive thresholds only.

The main point is to compare the strength and consistency of Ku dependency with LIG4 and NHEJ1 dependency.

---

### B. Paired Ku versus downstream c-NHEJ analysis

The same cancer model is used for each paired comparison.

The comparisons are:

```
XRCC5 vs LIG4
XRCC5 vs NHEJ1
XRCC6 vs LIG4
XRCC6 vs NHEJ1
```

The output will be:

```
results/additional/TableS5_Paired_Ku_vs_Downstream_cNHEJ.csv
```

Please check:

- paired N
- median dependency for each gene
- median paired difference
- percentage of models in which Ku dependency is stronger
- paired Wilcoxon P value
- Holm-adjusted P value

This analysis is important because it shows whether the difference between Ku and downstream c-NHEJ components is present within the same individual cancer models.

---

### C. CACX XRCC6 stability analysis

The earlier analysis showed an apparently favorable XRCC6 prediction result in the small cervical cancer group.

Because CACX contains only 18 models, this needs a stability check.

The script repeats the outer 5-fold cross-validation 100 times.

The outputs will be:

```
results/additional/TableS6_CACX_XRCC6_Stability.csv
results/additional/TableS6_CACX_XRCC6_OOF_Predictions.csv
```

Please report the following values to me:

```
Number of repeats:
Median Delta_RMSE:
Percentage of repeats with Delta_RMSE < 0:
Median out-of-fold Pearson R:
Median active feature count:
```

Use the following rule exactly.

Treat the CACX XRCC6 result as reasonably stable only if:

1. median Delta_RMSE is below 0
2. at least 70% of repeats have Delta_RMSE below 0
3. median out-of-fold Pearson R is above 0

If these conditions are not met, the result should be considered unstable under repeated resampling.

Do not change these criteria after seeing the result.

---

### D. Positive-control analysis

The positive control is prespecified as:

**TP53 molecular status and MDM2 dependency**

The expected biological direction is stronger MDM2 dependency in TP53-wild-type models.

The outputs will be:

```
results/additional/TableS7_TP53_MDM2_Positive_Control.csv
results/additional/TableS7_TP53_MDM2_Positive_Control_CV.csv
```

Please report:

```
TP53-WT N:
TP53-altered N:
Median MDM2 dependency in TP53-WT:
Median MDM2 dependency in TP53-altered:
Wilcoxon P value:
Median Delta_RMSE:
Percentage of repeats with Delta_RMSE < 0:
Median out-of-fold Pearson R:
```

Do not replace this positive control with another gene pair if the result is weak or non-significant.

The control was chosen before seeing the result and must remain prespecified.

---

## 6. Generate the manuscript integration text

After the additional analysis is complete, run:

```bash
Rscript 07_generate_v2_integration.R
```

This will create:

```
results/manuscript/v2_integration_ready_to_paste.md
```

This file contains draft text for:

- Methods
- Results
- Discussion
- CACX XRCC6 interpretation
- positive-control interpretation

Do not copy this text into the manuscript until all numerical values have been checked against the corresponding CSV files.

---

## 7. Important scientific interpretation rules

Please follow these points when checking the results.

### Ku dependency

Do not write that Ku dependency is "uniformly constrained" or "low variance".

The main biological conclusion should remain:

**Ku70 and Ku80 show strong dependency across gynecologic cancer models, whereas LIG4 and NHEJ1 show substantially weaker fitness effects.**

### c-NHEJ interpretation

Do not interpret the weaker LIG4 or NHEJ1 dependency as evidence that these proteins are unimportant for DNA repair.

The correct interpretation is that:

**the requirement for individual c-NHEJ proteins during unperturbed proliferation does not necessarily match their established biochemical roles during DNA double-strand break repair.**

### Co-dependency

Use the term:

**association**

Do not use:

- mechanism
- causal interaction
- synthetic lethality

unless experimentally demonstrated.

### Baseline molecular prediction

The conclusion is not that prediction is impossible.

The conclusion is that:

**baseline transcriptomic and genomic features do not reproducibly explain variation in DNA-PK/c-NHEJ dependency across the tested validation settings.**

---

## 8. Analyses not to add

Please do not add any of the following unless I specifically ask for them:

- TCGA survival analysis
- drug sensitivity screening
- CIBERSORT or immune infiltration analysis
- pathway enrichment fishing
- docking
- ROC analysis
- nomograms
- additional machine-learning algorithms
- additional positive controls
- new cancer cohorts
- new gene panels

The current study should remain focused.

---

## 9. Files to send me after completion

After all analyses are complete, send only the following files:

```
results/additional/TableS4_DNAPK_cNHEJ_Dependency_Distributions.csv
results/additional/TableS5_Paired_Ku_vs_Downstream_cNHEJ.csv
results/additional/TableS6_CACX_XRCC6_Stability.csv
results/additional/TableS6_CACX_XRCC6_OOF_Predictions.csv
results/additional/TableS7_TP53_MDM2_Positive_Control.csv
results/additional/TableS7_TP53_MDM2_Positive_Control_CV.csv
results/additional/analysis_decision_summary.txt
results/manuscript/v2_integration_ready_to_paste.md
```

Also send:

- the R version used
- any warning messages
- any error messages
- confirmation that the original 108-model analysis reproduced before the additional analysis was run

Do not send the large raw DepMap files unless requested.

---

## 10. Short summary to include in your message to me

When the analysis is complete, send a short summary in this format:

```
Original analysis reproduced: Yes / No

Pan-GYN N:
CACX N:
OVCX N:
ENDOCX N:

XRCC5 median dependency:
XRCC6 median dependency:
LIG4 median dependency:
NHEJ1 median dependency:

XRCC5 stronger than LIG4 in:
XRCC5 stronger than NHEJ1 in:
XRCC6 stronger than LIG4 in:
XRCC6 stronger than NHEJ1 in:

CACX XRCC6
Median Delta_RMSE:
% repeats Delta_RMSE < 0:
Median OOF R:
Stable by prespecified criteria: Yes / No

TP53-MDM2 positive control
Direction as expected: Yes / No
Median Delta_RMSE:
% repeats Delta_RMSE < 0:
Median OOF R:

Any warning/error:
```

Please do not interpret unexpected results independently. Send the outputs first and we will decide together how they should be incorporated into manuscript v2.00.
