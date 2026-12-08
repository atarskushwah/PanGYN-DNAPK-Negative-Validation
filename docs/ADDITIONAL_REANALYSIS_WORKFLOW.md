# Additional Reanalysis Workflow for the PanGYN DNA-PK/c-NHEJ Manuscript

## Purpose

This workflow completes the additional analyses requested after manuscript v2.00 and converts the results into manuscript-ready text.

The workflow answers four prespecified questions:

1. How strong and consistent is XRCC5/Ku80 and XRCC6/Ku70 dependency relative to LIG4 and NHEJ1/XLF?
2. Is the Ku-versus-downstream c-NHEJ difference present within the same individual cancer models?
3. Is the favorable CACX XRCC6 prediction result stable under repeated outer resampling?
4. Can the analytical framework recover a known biologically determined dependency relationship when one exists?

The positive control is prespecified as:

**TP53 molecular status -> MDM2 dependency**

Do not replace this control after inspecting the result solely to obtain a significant finding.

---

## 1. Required raw data

Use the exact DepMap Public 26Q1 and DEMETER2 v6 releases used in the original manuscript.

Create:

```
data/raw/
```

and place the following files inside it:

```
Model.csv
CRISPRGeneEffect.csv
OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
OmicsCNGeneWGS.csv
OmicsSomaticMutations.csv
D2_combined_gene_dep_scores.csv
```

### Important

Do not substitute a later DepMap release for the manuscript reanalysis. The objective is to extend the original analysis, not create a new release-specific study.

Do not manually edit the raw data files.

---

## 2. Required R packages

```r
install.packages(c(
  "tidyverse",
  "data.table",
  "glmnet",
  "rsample",
  "broom"
))
```

Run the environment check:

```bash
Rscript 00_check_environment.R
```

All raw files should report `FOUND`.

---

## 3. Complete execution order

From the repository root run:

```bash
Rscript 01_pangyn_harmonization.R
Rscript 02_pangyn_comparative_cv.R
Rscript 03_pangyn_codependency.R
Rscript 04_generate_pangyn_figures.R
N_REPEATS=100 Rscript 06_additional_reanalysis.R
Rscript 07_generate_v2_integration.R
```

Alternatively, after placing the raw data in `data/raw/`:

```bash
Rscript 08_run_all_student.R
```

The student-facing runner uses 50 repeats by default. For the final manuscript, rerun script 06 with:

```bash
N_REPEATS=100 Rscript 06_additional_reanalysis.R
Rscript 07_generate_v2_integration.R
```

---

## 4. Analysis A: DNA-PK/c-NHEJ dependency distributions

Genes:

- XRCC5 / Ku80
- XRCC6 / Ku70
- LIG4
- NHEJ1 / XLF

Cohorts:

- pooled Pan-GYN
- CACX
- OVCX
- ENDOCX
- epithelial-only Pan-GYN

For every gene/cohort combination the script reports:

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
- number and percentage with Chronos < -0.5
- number and percentage with Chronos < -1.0

Output:

```
results/additional/TableS4_DNAPK_cNHEJ_Dependency_Distributions.csv
```

### Interpretation

The continuous Chronos values are the primary result.

The <-0.5 and <-1.0 summaries are descriptive thresholds and should not be described as universal DepMap definitions of essentiality.

Do not describe Ku dependency as "comparatively constrained" unless the observed distribution supports that wording. The current committed data support strong dependency, not uniformly narrow variance.

---

## 5. Analysis B: paired Ku versus downstream c-NHEJ dependency

Within the same cancer model compare:

- XRCC5 vs LIG4
- XRCC5 vs NHEJ1
- XRCC6 vs LIG4
- XRCC6 vs NHEJ1

The analysis reports:

- median Ku dependency
- median downstream dependency
- median paired difference
- mean paired difference
- number and percentage of models with stronger Ku dependency
- paired Wilcoxon signed-rank test
- Holm-adjusted P value

Output:

```
results/additional/TableS5_Paired_Ku_vs_Downstream_cNHEJ.csv
```

### Biological question

This analysis determines whether the difference between Ku and downstream c-NHEJ factors is present within individual cancer models rather than being produced by differences in lineage composition.

---

## 6. Analysis C: CACX XRCC6 stability

The original analysis identified an apparently favorable CACX XRCC6 transcriptomic prediction result in a small cervical cohort.

This extension repeats the complete 5-fold outer evaluation many times.

Recommended final run:

```bash
N_REPEATS=100 Rscript 06_additional_reanalysis.R
```

Outputs:

```
results/additional/TableS6_CACX_XRCC6_Stability.csv
results/additional/TableS6_CACX_XRCC6_OOF_Predictions.csv
```

For each repeated outer cross-validation cycle the script reports:

- model RMSE
- null RMSE
- Delta_RMSE
- out-of-fold Pearson R
- median number of active features

### Prespecified interpretation rule

Treat the CACX XRCC6 finding as reasonably stable only if all three are satisfied:

1. median Delta_RMSE < 0
2. at least 70% of repeats have Delta_RMSE < 0
3. median out-of-fold Pearson R > 0

If these conditions are not met, describe the initial favorable CACX result as unstable under repeated resampling and non-generalizing.

Do not create a new threshold after seeing the result.

---

## 7. Analysis D: positive-control validation

Prespecified control:

**TP53 molecular status -> MDM2 CRISPR dependency**

Expected biological direction:

TP53-wild-type models should show stronger MDM2 dependency than TP53-altered models.

Outputs:

```
results/additional/TableS7_TP53_MDM2_Positive_Control.csv
results/additional/TableS7_TP53_MDM2_Positive_Control_CV.csv
```

The script tests:

1. difference in MDM2 dependency between TP53-WT and TP53-altered models
2. repeated out-of-fold prediction from TP53 status
3. comparison with an intercept-only null

### Supportive result

The control is supportive when:

- MDM2 dependency is more negative in TP53-WT models, and
- median Delta_RMSE is < 0 across repeated validation.

Do not replace the positive control after examining the result merely to obtain significance.

---

## 8. Final summary file

After script 06 finishes, inspect:

```
results/additional/analysis_decision_summary.txt
```

This is the first file the student should send to the PI.

Then inspect all Table S4-S7 outputs.

---

## 9. Automatic manuscript integration

Run:

```bash
Rscript 07_generate_v2_integration.R
```

This generates:

```
results/manuscript/v2_integration_ready_to_paste.md
```

It contains manuscript-ready additions for:

- Methods
- Results section 3.1
- Discussion
- CACX XRCC6 stability interpretation
- positive-control interpretation

The generated text must still be checked against the final output tables before insertion into the manuscript.

---

## 10. Analyses that should NOT be added

Do not expand the study into:

- TCGA survival analysis
- arbitrary drug-sensitivity correlations
- immune infiltration/deconvolution
- docking
- broad enrichment fishing
- ROC/nomogram construction
- additional machine-learning algorithms without a prespecified biological rationale

The objective is to strengthen the biological interpretation and validation of the existing study, not create a second study.

---

## 11. Files to return to the PI after analysis

Send only the following small files unless the PI asks for raw data:

```
results/additional/TableS4_DNAPK_cNHEJ_Dependency_Distributions.csv
results/additional/TableS5_Paired_Ku_vs_Downstream_cNHEJ.csv
results/additional/TableS6_CACX_XRCC6_Stability.csv
results/additional/TableS7_TP53_MDM2_Positive_Control.csv
results/additional/TableS7_TP53_MDM2_Positive_Control_CV.csv
results/additional/analysis_decision_summary.txt
results/manuscript/v2_integration_ready_to_paste.md
```

Also report any warnings or errors shown by R.
