# PI Instructions for Completing the PanGYN DNA-PK/c-NHEJ Reanalysis

## Read this document before starting

These instructions are for completing the additional analysis required for the PanGYN DNA-PK/c-NHEJ manuscript.

Do not change the scientific question, do not add new exploratory analyses, and do not modify any raw data file. The purpose of this work is to complete the predefined reanalysis, check the stability of the existing findings, and generate the final results required for manuscript v2.00.

If any step fails or any original number does not reproduce, stop at that point and report the problem before proceeding.

---

# 1. What you need before starting

You need:

- R installed
- RStudio optional but recommended
- the GitHub repository cloned to your computer
- exact DepMap Public 26Q1 data files
- DEMETER2 v6 data file

Repository:

```
https://github.com/atarskushwah/PanGYN-DNAPK-Negative-Validation
```

Clone the repository:

```bash
git clone https://github.com/atarskushwah/PanGYN-DNAPK-Negative-Validation.git
cd PanGYN-DNAPK-Negative-Validation
```

Do all analysis from the repository root folder.

---

# 2. Download the required data

Use the exact DepMap Public 26Q1 release used in the manuscript.

Do not use a later DepMap release for this reanalysis.

Download the following DepMap files:

```
Model.csv
CRISPRGeneEffect.csv
OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
OmicsCNGeneWGS.csv
OmicsSomaticMutations.csv
```

Also obtain:

```
D2_combined_gene_dep_scores.csv
```

from DEMETER2 v6.

Create this folder inside the repository if it does not already exist:

```
data/raw/
```

Place all six files inside this folder.

The final structure must be:

```
PanGYN-DNAPK-Negative-Validation/
│
├── 00_check_environment.R
├── 01_pangyn_harmonization.R
├── 02_pangyn_comparative_cv.R
├── 03_pangyn_codependency.R
├── 04_generate_pangyn_figures.R
├── 06_additional_reanalysis.R
├── 07_generate_v2_integration.R
├── 08_run_all_student.R
│
└── data/
    └── raw/
        ├── Model.csv
        ├── CRISPRGeneEffect.csv
        ├── OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
        ├── OmicsCNGeneWGS.csv
        ├── OmicsSomaticMutations.csv
        └── D2_combined_gene_dep_scores.csv
```

Do not rename columns.

Do not open and resave the raw CSV files in Excel.

Do not manually remove rows or columns.

---

# 3. Install the required R packages

Open R or RStudio and run:

```r
install.packages(c(
  "tidyverse",
  "data.table",
  "glmnet",
  "rsample",
  "broom"
))
```

This is required only once on a computer.

---

# 4. Check the environment before analysis

From the repository root run:

```bash
Rscript 00_check_environment.R
```

Confirm that all required packages are installed.

Confirm that all six raw files are reported as:

```
FOUND
```

If any file is reported as MISSING, do not continue.

Correct the file location first.

---

# 5. Reproduce the original analysis before running any new analysis

This is mandatory.

Run:

```bash
Rscript 01_pangyn_harmonization.R
```

Then:

```bash
Rscript 02_pangyn_comparative_cv.R
```

Then:

```bash
Rscript 03_pangyn_codependency.R
```

Then:

```bash
Rscript 04_generate_pangyn_figures.R
```

Do not run the additional analysis until the original analysis completes successfully.

---

# 6. Check the original cohort numbers

Before proceeding, confirm:

```
Pan-GYN total = 108
CACX = 18
OVCX = 56
ENDOCX = 34
Epithelial-only Pan-GYN = 89
```

Also confirm that the original output tables are regenerated.

Expected files include:

```
results/tables/Table1_PanGYN_Cohort_Architecture.csv
results/tables/Table2_PanGYN_Nested_CV_Benchmark.csv
results/tables/Table3A_Abundance_vs_Dependency_PanGYN.csv
results/tables/Table3B_DNAPK_Holoenzyme_CoDependency.csv
results/tables/TableS1_PanGYN_108_CellLines_Manifest.csv
results/tables/TableS2A_Epithelial_Sensitivity_CV.csv
results/tables/TableS2B_DEMETER2_PRKDC_RNAi_CV.csv
results/tables/TableS3_DEMETER2_RNAi_vs_CRISPR_Concordance.csv
```

If the cohort numbers or main manuscript values differ materially from the existing manuscript, stop and report the discrepancy.

Do not continue to the new analysis until this is resolved.

---

# 7. Run the additional reanalysis

For the final analysis use 100 repeated outer cross-validation cycles.

Run:

```bash
N_REPEATS=100 Rscript 06_additional_reanalysis.R
```

On Windows PowerShell, if the command above does not work, use:

```powershell
$env:N_REPEATS="100"
Rscript 06_additional_reanalysis.R
```

This script performs four predefined analyses.

---

# 8. Analysis 1: dependency distribution

The analysis summarizes CRISPR dependency for:

- XRCC5 / Ku80
- XRCC6 / Ku70
- LIG4
- NHEJ1 / XLF

in:

- Pan-GYN
- CACX
- OVCX
- ENDOCX
- epithelial-only Pan-GYN

The output is:

```
results/additional/TableS4_DNAPK_cNHEJ_Dependency_Distributions.csv
```

Check that each gene and each cohort is present.

The table reports:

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

Use the continuous Chronos values as the main result.

The -0.5 and -1.0 thresholds are descriptive summaries only.

Do not describe them as universal definitions of gene essentiality.

---

# 9. Analysis 2: paired Ku versus downstream c-NHEJ comparison

The analysis compares dependency within the same cell line for:

- XRCC5 versus LIG4
- XRCC5 versus NHEJ1
- XRCC6 versus LIG4
- XRCC6 versus NHEJ1

The output is:

```
results/additional/TableS5_Paired_Ku_vs_Downstream_cNHEJ.csv
```

The table reports:

- paired N
- median Ku dependency
- median downstream dependency
- median paired difference
- mean paired difference
- number and percentage of models in which Ku is more negatively dependent
- paired Wilcoxon P value
- Holm-adjusted P value

The biological question is whether the stronger Ku dependency is present within individual cancer models.

Do not describe this as a mechanistic experiment.

It is a functional dependency comparison.

---

# 10. Analysis 3: CACX XRCC6 stability

The original analysis showed a favorable XRCC6 prediction result in the small cervical cancer cohort.

Because CACX contains only 18 models, this result must be tested for stability.

The script repeats the complete outer 5-fold evaluation 100 times.

Outputs:

```
results/additional/TableS6_CACX_XRCC6_Stability.csv
results/additional/TableS6_CACX_XRCC6_OOF_Predictions.csv
```

After the run, calculate or read:

```
Median Delta_RMSE
Percentage of repeats with Delta_RMSE < 0
Median out-of-fold Pearson R
```

Use the following rule exactly.

Treat the CACX XRCC6 result as reasonably stable only if all three conditions are met:

1. median Delta_RMSE < 0
2. at least 70% of repeated runs have Delta_RMSE < 0
3. median out-of-fold Pearson R > 0

If any of these conditions fail, the result should be treated as unstable under repeated resampling.

Do not change this rule after seeing the result.

---

# 11. Analysis 4: biological positive control

The predefined positive control is:

```
TP53 molecular status -> MDM2 dependency
```

The expected biological direction is stronger MDM2 dependency in TP53-wild-type models than in TP53-altered models.

Outputs:

```
results/additional/TableS7_TP53_MDM2_Positive_Control.csv
results/additional/TableS7_TP53_MDM2_Positive_Control_CV.csv
```

Check:

- TP53-WT N
- TP53-altered N
- median MDM2 dependency in TP53-WT
- median MDM2 dependency in TP53-altered
- Wilcoxon P value
- median Delta_RMSE
- percentage of repeated runs with Delta_RMSE < 0
- median out-of-fold Pearson R

Do not replace this positive control with another gene pair simply because the result is unfavorable.

If the result is not supportive, report it as it is.

---

# 12. Read the automatic decision summary

After script 06 completes, open:

```
results/additional/analysis_decision_summary.txt
```

This file summarizes the main numerical findings.

Do not rely on this file alone.

Cross-check all reported values against Tables S4-S7.

---

# 13. Generate manuscript-ready integration text

After all analyses complete successfully, run:

```bash
Rscript 07_generate_v2_integration.R
```

This creates:

```
results/manuscript/v2_integration_ready_to_paste.md
```

This file contains draft additions for:

- Methods
- Results
- Discussion
- CACX XRCC6 interpretation
- positive-control interpretation

Do not paste this text directly into the manuscript without checking every number against the final tables.

The PI will make the final manuscript wording decision.

---

# 14. Files to send to the PI

After completing the analysis, send these files:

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

- any warning generated by R
- any error message
- any difference from the expected cohort numbers
- any difference from the original manuscript results

Do not send the large raw DepMap files unless specifically requested.

---

# 15. What not to do

Do not add:

- TCGA survival analysis
- drug-response screening
- immune infiltration analysis
- docking
- pathway enrichment fishing
- ROC curves
- nomograms
- additional machine-learning algorithms
- new candidate genes selected after seeing the results

These analyses are outside the scope of the present manuscript.

---

# 16. Scientific interpretation to maintain

The analysis is testing the following biological structure:

1. XRCC5/Ku80 and XRCC6/Ku70 are strongly required for baseline cell fitness.
2. LIG4 and NHEJ1 show substantially weaker baseline dependency.
3. This difference should be evaluated within individual cancer models.
4. Baseline molecular profiles do not reproducibly explain variation in Ku or PRKDC dependency.
5. Functional requirement during unperturbed proliferation is not equivalent to biochemical position within c-NHEJ.
6. DNA damage-induced functional measurements may be more informative than basal molecular abundance for evaluating pathway activity.

Do not claim that the present analysis proves a new DNA repair mechanism.

Do not convert correlation or co-dependency into causation.

---

# 17. Final stopping point for the student

Your analysis is complete when:

- the original analysis reproduces
- Tables S4-S7 are generated
- the CACX XRCC6 stability result is classified using the predefined rule
- the TP53-MDM2 positive-control result is reported
- the decision summary is checked
- the manuscript integration file is generated
- all requested output files are sent to the PI

At that point, do not make further analytical changes unless instructed by the PI.
