# 06_additional_reanalysis.R
# Additional prespecified analyses for PanGYN DNA-PK/c-NHEJ manuscript.
# Run from repository root after 01_pangyn_harmonization.R.

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(glmnet)
  library(rsample)
  library(broom)
})

set.seed(2026)

OUT <- "results/additional"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

N_REPEATS <- as.integer(Sys.getenv("N_REPEATS", "50"))
if (!is.finite(N_REPEATS) || N_REPEATS < 10) N_REPEATS <- 50

PANGYN_RDS <- "data/processed/01_pangyn_harmonized_108_models.rds"
PANCAN_RDS <- "data/processed/01_pancancer_reference_models.rds"

if (!file.exists(PANGYN_RDS)) {
  stop(
    "\nProcessed Pan-GYN RDS is missing.\n",
    "Restore the exact DepMap Public 26Q1 raw files to data/raw/ and run:\n",
    "Rscript 01_pangyn_harmonization.R\n"
  )
}

pangyn <- readRDS(PANGYN_RDS)
pancancer <- if (file.exists(PANCAN_RDS)) readRDS(PANCAN_RDS) else NULL

required_dep <- c("CRISPR_XRCC5","CRISPR_XRCC6","CRISPR_LIG4","CRISPR_NHEJ1")
miss <- setdiff(required_dep, names(pangyn))
if (length(miss)) stop("Missing columns in Pan-GYN RDS: ", paste(miss, collapse=", "))

summary_vec <- function(x) {
  x <- x[is.finite(x)]
  tibble(
    N = length(x),
    Mean = mean(x),
    SD = sd(x),
    Variance = var(x),
    Median = median(x),
    Q1 = unname(quantile(x, .25)),
    Q3 = unname(quantile(x, .75)),
    IQR = IQR(x),
    Min = min(x),
    Max = max(x),
    N_LT_m0_5 = sum(x < -0.5),
    Pct_LT_m0_5 = 100 * mean(x < -0.5),
    N_LT_m1_0 = sum(x < -1.0),
    Pct_LT_m1_0 = 100 * mean(x < -1.0)
  )
}

prep_train_test <- function(X_tr_raw, X_te_raw) {
  X_tr_raw <- as.matrix(X_tr_raw)
  X_te_raw <- as.matrix(X_te_raw)
  storage.mode(X_tr_raw) <- "double"
  storage.mode(X_te_raw) <- "double"

  for (j in seq_len(ncol(X_tr_raw))) {
    med_val <- median(X_tr_raw[, j], na.rm = TRUE)
    if (!is.finite(med_val)) med_val <- 0
    X_tr_raw[is.na(X_tr_raw[, j]), j] <- med_val
    X_te_raw[is.na(X_te_raw[, j]), j] <- med_val
  }

  tr_sds <- apply(X_tr_raw, 2, sd)
  keep <- is.finite(tr_sds) & tr_sds > 1e-8
  X_tr_raw <- X_tr_raw[, keep, drop=FALSE]
  X_te_raw <- X_te_raw[, keep, drop=FALSE]

  X_tr <- scale(X_tr_raw)
  X_te <- scale(X_te_raw,
                center = attr(X_tr, "scaled:center"),
                scale = attr(X_tr, "scaled:scale"))
  list(X_tr=X_tr, X_te=X_te)
}

safe_cor <- function(x,y) {
  ok <- complete.cases(x,y)
  if (sum(ok) < 4 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok]))
}

# ANALYSIS A: Dependency distributions
gene_map <- c(
  XRCC5_Ku80 = "CRISPR_XRCC5",
  XRCC6_Ku70 = "CRISPR_XRCC6",
  LIG4 = "CRISPR_LIG4",
  NHEJ1_XLF = "CRISPR_NHEJ1"
)

cohorts <- list(
  "Pan-GYN" = pangyn,
  "CACX" = pangyn %>% filter(Cancer_Code == "CACX"),
  "OVCX" = pangyn %>% filter(Cancer_Code == "OVCX"),
  "ENDOCX" = pangyn %>% filter(Cancer_Code == "ENDOCX"),
  "Epithelial Pan-GYN" = pangyn %>% filter(Is_Epithelial)
)

table_s4 <- imap_dfr(cohorts, function(df, cohort_name) {
  imap_dfr(gene_map, function(col, gene_name) {
    bind_cols(tibble(Cohort = cohort_name, Gene = gene_name), summary_vec(df[[col]]))
  })
})
write_csv(table_s4, file.path(OUT, "TableS4_DNAPK_cNHEJ_Dependency_Distributions.csv"))

# ANALYSIS B: Paired Ku vs downstream c-NHEJ
pair_specs <- tribble(
  ~Ku, ~Downstream,
  "CRISPR_XRCC5", "CRISPR_LIG4",
  "CRISPR_XRCC5", "CRISPR_NHEJ1",
  "CRISPR_XRCC6", "CRISPR_LIG4",
  "CRISPR_XRCC6", "CRISPR_NHEJ1"
)

paired_one <- function(df, cohort_name, ku, down) {
  d <- df %>%
    transmute(Ku = .data[[ku]], Downstream = .data[[down]]) %>%
    drop_na()

  delta <- d$Ku - d$Downstream
  wt <- suppressWarnings(wilcox.test(d$Ku, d$Downstream, paired=TRUE, exact=FALSE))

  tibble(
    Cohort = cohort_name,
    Ku = sub("^CRISPR_","",ku),
    Downstream = sub("^CRISPR_","",down),
    N = nrow(d),
    Ku_Median = median(d$Ku),
    Downstream_Median = median(d$Downstream),
    Median_Paired_Difference = median(delta),
    Mean_Paired_Difference = mean(delta),
    N_Ku_More_Negative = sum(delta < 0),
    Pct_Ku_More_Negative = 100 * mean(delta < 0),
    Wilcoxon_V = unname(wt$statistic),
    Wilcoxon_P = wt$p.value
  )
}

table_s5 <- imap_dfr(cohorts, function(df, cohort_name) {
  pmap_dfr(pair_specs, function(Ku, Downstream) paired_one(df, cohort_name, Ku, Downstream))
}) %>%
  group_by(Cohort) %>%
  mutate(Holm_P = p.adjust(Wilcoxon_P, method="holm")) %>%
  ungroup()

write_csv(table_s5, file.path(OUT, "TableS5_Paired_Ku_vs_Downstream_cNHEJ.csv"))

# ANALYSIS C: CACX XRCC6 repeated outer-resampling stability
leakage_cols <- c("RNA_PRKDC","RNA_XRCC5","RNA_XRCC6","RNA_LIG4","RNA_NHEJ1")
rna_cols <- setdiff(grep("^RNA_", names(pangyn), value=TRUE), leakage_cols)

table_s6 <- tibble()
oof_s6 <- tibble()

if (length(rna_cols) >= 1000) {
  cacx <- pangyn %>% filter(Cancer_Code == "CACX", !is.na(CRISPR_XRCC6))

  run_repeat_xrcc6 <- function(rep_id) {
    set.seed(2026000 + rep_id)
    folds <- vfold_cv(cacx, v=5)

    oof <- map_dfr(seq_len(nrow(folds)), function(i) {
      tr <- analysis(folds$splits[[i]])
      te <- assessment(folds$splits[[i]])

      mats <- prep_train_test(tr[, rna_cols, drop=FALSE], te[, rna_cols, drop=FALSE])
      y_tr <- tr$CRISPR_XRCC6
      y_te <- te$CRISPR_XRCC6

      n_inner <- min(4, max(3, floor(length(y_tr)/3)))
      inner_foldid <- sample(rep(seq_len(n_inner), length.out=length(y_tr)))

      fit <- cv.glmnet(
        mats$X_tr, y_tr,
        alpha=0.5,
        nfolds=n_inner,
        foldid=inner_foldid,
        standardize=FALSE
      )

      pred <- as.numeric(predict(fit, newx=mats$X_te, s="lambda.min"))
      n_active <- sum(as.numeric(coef(fit, s="lambda.min"))[-1] != 0)

      tibble(
        Repeat = rep_id,
        Fold = i,
        ModelID = te$ModelID,
        Observed = y_te,
        Predicted = pred,
        Null_Predicted = mean(y_tr),
        N_Active = n_active
      )
    })

    sm <- oof %>% summarise(
      Repeat = rep_id,
      N = n(),
      Model_RMSE = sqrt(mean((Observed-Predicted)^2)),
      Null_RMSE = sqrt(mean((Observed-Null_Predicted)^2)),
      Delta_RMSE = Model_RMSE - Null_RMSE,
      OOF_R = safe_cor(Observed, Predicted),
      Median_Active_Features = median(N_Active)
    )
    list(summary=sm, oof=oof)
  }

  rr <- map(seq_len(N_REPEATS), run_repeat_xrcc6)
  table_s6 <- bind_rows(map(rr, "summary"))
  oof_s6 <- bind_rows(map(rr, "oof"))
  write_csv(table_s6, file.path(OUT, "TableS6_CACX_XRCC6_Stability.csv"))
  write_csv(oof_s6, file.path(OUT, "TableS6_CACX_XRCC6_OOF_Predictions.csv"))
} else {
  warning("Full transcriptome predictors were not found; CACX XRCC6 stability analysis skipped.")
}

# ANALYSIS D: Prespecified positive control: TP53 status -> MDM2 dependency
crispr_path <- "data/raw/CRISPRGeneEffect.csv"
mut_path <- "data/raw/OmicsSomaticMutations.csv"
table_s7_group <- tibble()
table_s7_cv <- tibble()

if (file.exists(crispr_path) && file.exists(mut_path)) {
  crispr_raw <- fread(crispr_path, data.table=FALSE, check.names=FALSE)
  muts_raw <- fread(mut_path, data.table=FALSE, check.names=FALSE)

  if ("DepMap_ID" %in% names(crispr_raw) && !"ModelID" %in% names(crispr_raw))
    names(crispr_raw)[names(crispr_raw)=="DepMap_ID"] <- "ModelID"
  if (!"ModelID" %in% names(crispr_raw)) names(crispr_raw)[1] <- "ModelID"

  if ("DepMap_ID" %in% names(muts_raw) && !"ModelID" %in% names(muts_raw))
    names(muts_raw)[names(muts_raw)=="DepMap_ID"] <- "ModelID"
  if (!"ModelID" %in% names(muts_raw)) names(muts_raw)[1] <- "ModelID"

  mdm2_col <- grep("^MDM2\\s*\\([0-9]+\\)$", names(crispr_raw), value=TRUE)

  if (length(mdm2_col) == 1) {
    gene_col <- intersect(c("HugoSymbol","Hugo_Symbol"), names(muts_raw))[1]
    if (is.na(gene_col)) stop("Cannot identify mutation gene-symbol column.")

    tp53 <- muts_raw %>% filter(.data[[gene_col]] == "TP53", ModelID %in% pangyn$ModelID)

    is_alt <- rep(FALSE, nrow(tp53))
    if ("VepImpact" %in% names(tp53))
      is_alt <- is_alt | tp53$VepImpact %in% c("HIGH","MODERATE")
    if ("LikelyLoF" %in% names(tp53))
      is_alt <- is_alt | as.character(tp53$LikelyLoF) %in% c("TRUE","True","1")
    tp53_alt_ids <- unique(tp53$ModelID[is_alt])

    pc <- pangyn %>%
      select(ModelID, Cancer_Code) %>%
      left_join(
        tibble(ModelID=crispr_raw$ModelID, MDM2=as.numeric(crispr_raw[[mdm2_col]])),
        by="ModelID"
      ) %>%
      mutate(
        TP53_Status = if_else(ModelID %in% tp53_alt_ids, "TP53-altered", "TP53-WT"),
        TP53_Altered = as.integer(TP53_Status == "TP53-altered")
      ) %>%
      filter(is.finite(MDM2))

    w <- suppressWarnings(wilcox.test(MDM2 ~ TP53_Status, data=pc, exact=FALSE))
    table_s7_group <- pc %>%
      group_by(TP53_Status) %>%
      summarise(
        N=n(), MDM2_Mean=mean(MDM2), MDM2_SD=sd(MDM2),
        MDM2_Median=median(MDM2), MDM2_Q1=quantile(MDM2,.25),
        MDM2_Q3=quantile(MDM2,.75), .groups="drop"
      ) %>%
      mutate(Wilcoxon_P=w$p.value)

    write_csv(table_s7_group, file.path(OUT, "TableS7_TP53_MDM2_Positive_Control.csv"))

    run_pc_repeat <- function(rep_id) {
      set.seed(3030000 + rep_id)
      folds <- vfold_cv(pc, v=5, strata=TP53_Status)
      oof <- map_dfr(seq_len(nrow(folds)), function(i) {
        tr <- analysis(folds$splits[[i]])
        te <- assessment(folds$splits[[i]])
        if (length(unique(tr$TP53_Altered)) < 2) return(NULL)
        fit <- lm(MDM2 ~ TP53_Altered, data=tr)
        pred <- predict(fit, newdata=te)
        tibble(Observed=te$MDM2, Predicted=as.numeric(pred), Null_Predicted=mean(tr$MDM2))
      })
      if (!nrow(oof)) return(NULL)
      tibble(
        Repeat=rep_id,
        Model_RMSE=sqrt(mean((oof$Observed-oof$Predicted)^2)),
        Null_RMSE=sqrt(mean((oof$Observed-oof$Null_Predicted)^2)),
        Delta_RMSE=Model_RMSE-Null_RMSE,
        OOF_R=safe_cor(oof$Observed,oof$Predicted)
      )
    }

    table_s7_cv <- map_dfr(seq_len(N_REPEATS), run_pc_repeat)
    write_csv(table_s7_cv, file.path(OUT, "TableS7_TP53_MDM2_Positive_Control_CV.csv"))
  } else {
    warning("Exactly one MDM2 CRISPR column was not found; positive control skipped.")
  }
} else {
  warning("Raw CRISPRGeneEffect.csv and/or OmicsSomaticMutations.csv absent; positive control skipped.")
}

# Decision summary
s4_pan <- table_s4 %>% filter(Cohort=="Pan-GYN")
s5_pan <- table_s5 %>% filter(Cohort=="Pan-GYN")

decision <- c(
  "ADDITIONAL REANALYSIS DECISION SUMMARY",
  "======================================",
  "",
  paste0("Pan-GYN N: ", nrow(pangyn)),
  "",
  "Primary dependency distribution:",
  paste0(
    s4_pan$Gene, ": median=", sprintf("%.3f", s4_pan$Median),
    "; IQR=", sprintf("%.3f", s4_pan$IQR),
    "; < -0.5=", s4_pan$N_LT_m0_5, "/", s4_pan$N,
    " (", sprintf("%.1f", s4_pan$Pct_LT_m0_5), "%)"
  ),
  "",
  "Paired Ku vs downstream c-NHEJ:",
  paste0(
    s5_pan$Ku, " vs ", s5_pan$Downstream,
    ": median paired difference=", sprintf("%.3f", s5_pan$Median_Paired_Difference),
    "; Ku more negative=", s5_pan$N_Ku_More_Negative, "/", s5_pan$N,
    " (", sprintf("%.1f", s5_pan$Pct_Ku_More_Negative), "%)",
    "; Holm P=", format(s5_pan$Holm_P, scientific=TRUE, digits=3)
  )
)

if (nrow(table_s6)) {
  decision <- c(
    decision, "",
    "CACX XRCC6 stability:",
    paste0("Repeats=", nrow(table_s6)),
    paste0("Median Delta_RMSE=", sprintf("%.4f", median(table_s6$Delta_RMSE))),
    paste0("Percent repeats Delta_RMSE < 0=", sprintf("%.1f",100*mean(table_s6$Delta_RMSE<0)),"%"),
    paste0("Median OOF R=", sprintf("%.3f",median(table_s6$OOF_R,na.rm=TRUE)))
  )
}

if (nrow(table_s7_cv)) {
  decision <- c(
    decision, "",
    "TP53-MDM2 positive control:",
    paste0("Median Delta_RMSE=", sprintf("%.4f",median(table_s7_cv$Delta_RMSE))),
    paste0("Percent repeats Delta_RMSE < 0=", sprintf("%.1f",100*mean(table_s7_cv$Delta_RMSE<0)),"%"),
    paste0("Median OOF R=", sprintf("%.3f",median(table_s7_cv$OOF_R,na.rm=TRUE)))
  )
}

writeLines(decision, file.path(OUT, "analysis_decision_summary.txt"))
cat(paste(decision, collapse="\n"), "\n")
