# 08_run_all_student.R
# Student-facing sequential runner.
# Run from repository root: Rscript 08_run_all_student.R

steps <- c(
  "00_check_environment.R",
  "01_pangyn_harmonization.R",
  "02_pangyn_comparative_cv.R",
  "03_pangyn_codependency.R",
  "04_generate_pangyn_figures.R",
  "06_additional_reanalysis.R",
  "07_generate_v2_integration.R"
)

cat("=== PanGYN DNA-PK/c-NHEJ complete workflow ===\n")

for (s in steps) {
  if (!file.exists(s)) stop("Required script missing: ", s)
  cat("\n>>> RUNNING: ", s, "\n", sep="")
  status <- system2("Rscript", s)
  if (!identical(status, 0L)) stop("Pipeline stopped because ", s, " returned non-zero status.")
}

cat("\n=== PIPELINE COMPLETE ===\n")
cat("Review results/additional/analysis_decision_summary.txt\n")
cat("Review results/manuscript/v2_integration_ready_to_paste.md\n")
