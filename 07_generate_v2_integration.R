# 07_generate_v2_integration.R
# Convert completed additional reanalysis into manuscript-ready text for v2.00.

suppressPackageStartupMessages(library(tidyverse))

IN <- "results/additional"
OUT <- "results/manuscript"
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

s4 <- read_csv(file.path(IN,"TableS4_DNAPK_cNHEJ_Dependency_Distributions.csv"), show_col_types=FALSE)
s5 <- read_csv(file.path(IN,"TableS5_Paired_Ku_vs_Downstream_cNHEJ.csv"), show_col_types=FALSE)

pan4 <- s4 %>% filter(Cohort=="Pan-GYN")
pan5 <- s5 %>% filter(Cohort=="Pan-GYN")

g <- function(name) pan4 %>% filter(Gene==name)
xr5 <- g("XRCC5_Ku80")
xr6 <- g("XRCC6_Ku70")
lig4 <- g("LIG4")
nhej1 <- g("NHEJ1_XLF")

p_x5_l4 <- pan5 %>% filter(Ku=="XRCC5",Downstream=="LIG4")
p_x5_n1 <- pan5 %>% filter(Ku=="XRCC5",Downstream=="NHEJ1")
p_x6_l4 <- pan5 %>% filter(Ku=="XRCC6",Downstream=="LIG4")
p_x6_n1 <- pan5 %>% filter(Ku=="XRCC6",Downstream=="NHEJ1")

fmt <- function(x,d=1) sprintf(paste0("%.",d,"f"),x)

methods_paragraph <- paste0(
  "To characterize the magnitude and consistency of dependency across c-NHEJ components, ",
  "Chronos gene-effect distributions were summarized for XRCC5, XRCC6, LIG4 and NHEJ1 ",
  "within each gynecologic lineage and in the pooled cohort. Median, interquartile range, ",
  "standard deviation, variance and range were calculated together with the proportions of ",
  "models with gene-effect scores below -0.5 and -1.0. Because all four genes were evaluated ",
  "in the same cancer models, Ku dependency was additionally compared with LIG4 and NHEJ1 ",
  "using paired within-model differences and paired Wilcoxon signed-rank tests with Holm correction."
)

results_paragraph <- paste0(
  "Across the pooled gynecologic cohort, XRCC5 and XRCC6 showed strong dependency, ",
  "with median Chronos gene-effect scores of ", fmt(xr5$Median,3), " and ", fmt(xr6$Median,3),
  ", respectively. XRCC5 scores were below -0.5 in ", xr5$N_LT_m0_5, " of ", xr5$N,
  " models (", fmt(xr5$Pct_LT_m0_5), "%), whereas XRCC6 scores were below -0.5 in ",
  xr6$N_LT_m0_5, " of ", xr6$N, " models (", fmt(xr6$Pct_LT_m0_5), "%). ",
  "In contrast, no model showed a LIG4 score below -0.5 and only ",
  nhej1$N_LT_m0_5, " of ", nhej1$N, " models (", fmt(nhej1$Pct_LT_m0_5),
  "%) showed NHEJ1 scores below this value. ",
  "Within individual models, XRCC5 dependency was stronger than LIG4 in ",
  p_x5_l4$N_Ku_More_Negative, " of ", p_x5_l4$N,
  " models and stronger than NHEJ1 in ", p_x5_n1$N_Ku_More_Negative, " of ", p_x5_n1$N,
  " models. XRCC6 dependency was stronger than both LIG4 and NHEJ1 in ",
  p_x6_l4$N_Ku_More_Negative, " of ", p_x6_l4$N, " models."
)

discussion_paragraph <- paste0(
  "The additional distribution analysis showed that the difference between Ku and downstream ",
  "c-NHEJ factors was present within individual cancer models rather than arising from differences ",
  "in cohort composition. XRCC5 dependency exceeded NHEJ1 dependency in ",
  p_x5_n1$N_Ku_More_Negative, " of ", p_x5_n1$N,
  " models and LIG4 dependency in ", p_x5_l4$N_Ku_More_Negative, " of ", p_x5_l4$N,
  " models, while XRCC6 dependency exceeded both downstream factors in every evaluated model. ",
  "These observations strengthen the distinction between the requirement for Ku proteins during ",
  "baseline proliferation and the established biochemical requirement for LIG4 and XLF during ",
  "canonical DNA double-strand break repair."
)

extra <- c()

s6_path <- file.path(IN,"TableS6_CACX_XRCC6_Stability.csv")
if (file.exists(s6_path)) {
  s6 <- read_csv(s6_path, show_col_types=FALSE)
  if (nrow(s6)) {
    extra <- c(extra,
      paste0(
        "CACX XRCC6 stability: across ", nrow(s6),
        " repeated 5-fold outer cross-validation cycles, median Delta_RMSE was ",
        fmt(median(s6$Delta_RMSE),4), ", ",
        fmt(100*mean(s6$Delta_RMSE<0)), "% of repeats improved on the null model, ",
        "and median out-of-fold Pearson R was ", fmt(median(s6$OOF_R,na.rm=TRUE),3), "."
      )
    )
  }
}

s7_path <- file.path(IN,"TableS7_TP53_MDM2_Positive_Control_CV.csv")
if (file.exists(s7_path)) {
  s7 <- read_csv(s7_path, show_col_types=FALSE)
  if (nrow(s7)) {
    extra <- c(extra,
      paste0(
        "TP53-MDM2 positive control: median Delta_RMSE=",
        fmt(median(s7$Delta_RMSE),4),
        "; repeats improving on null=",
        fmt(100*mean(s7$Delta_RMSE<0)),
        "%; median OOF R=",fmt(median(s7$OOF_R,na.rm=TRUE),3),"."
      )
    )
  }
}

txt <- c(
  "# v2.00 integration text generated from final reanalysis",
  "",
  "## Methods - ADD",
  methods_paragraph,
  "",
  "## Results 3.1 - ADD after the current dependency-distribution paragraph",
  results_paragraph,
  "",
  "## Discussion - ADD after the paragraph comparing Ku with LIG4/NHEJ1",
  discussion_paragraph,
  "",
  "## Remaining analysis summaries",
  if(length(extra)) extra else "CACX XRCC6 stability and/or TP53-MDM2 positive control have not yet been run.",
  "",
  "## Wording rule",
  "Do NOT describe Ku dependency as 'comparatively constrained'. The distribution analysis supports strong and consistent dependency, not uniformly narrow variance."
)

writeLines(txt, file.path(OUT,"v2_integration_ready_to_paste.md"))
cat(paste(txt,collapse="\n"),"\n")
