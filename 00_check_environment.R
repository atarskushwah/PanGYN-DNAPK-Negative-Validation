# 00_check_environment.R
# Preflight checks for the PanGYN DNA-PK/c-NHEJ analysis pipeline.

required_packages <- c("tidyverse","data.table","glmnet","rsample","broom")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

cat("=== PanGYN DNA-PK/c-NHEJ environment check ===\n")

if (length(missing_packages)) {
  cat("Missing R packages:\n")
  cat(paste0(" - ", missing_packages, collapse = "\n"), "\n\n")
  cat("Install with:\n")
  cat('install.packages(c("', paste(missing_packages, collapse='","'), '"))\n', sep="")
} else {
  cat("All required R packages are installed.\n")
}

required_raw <- c(
  "data/raw/Model.csv",
  "data/raw/CRISPRGeneEffect.csv",
  "data/raw/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
  "data/raw/OmicsCNGeneWGS.csv",
  "data/raw/OmicsSomaticMutations.csv",
  "data/raw/D2_combined_gene_dep_scores.csv"
)

cat("\nRaw data check:\n")
for (f in required_raw) {
  cat(sprintf(" %-70s %s\n", f, ifelse(file.exists(f), "FOUND", "MISSING")))
}

processed <- c(
  "data/processed/01_pangyn_harmonized_108_models.rds",
  "data/processed/01_pancancer_reference_models.rds"
)

cat("\nProcessed data check:\n")
for (f in processed) {
  cat(sprintf(" %-70s %s\n", f, ifelse(file.exists(f), "FOUND", "MISSING")))
}

cat("\nIf raw files are present but processed RDS files are missing, run:\n")
cat("Rscript 01_pangyn_harmonization.R\n")
