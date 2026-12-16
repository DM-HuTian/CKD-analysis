# ============================================================
# run_all.R
#   一键串联整个 HIAC pipeline
#   用法: 在 R 里 source("run_all.R") 或终端 Rscript run_all.R
# ============================================================

SCRIPT_DIR <- if (interactive()) getwd() else
              dirname(normalizePath(sys.frame(1)$ofile))

step <- function(name, file) {
  message("\n========== ", name, " ==========")
  source(file.path(SCRIPT_DIR, file), local = FALSE)
}

step("00_setup",                 "00_setup.R")
step("01_pseudobulk",            "01_pseudobulk.R")
step("02_pAge_proportions",      "02_pAge_proportions.R")
step("03_apply_published_clock", "03_apply_published_clock.R")
step("04_aging_score",           "04_aging_score.R")
step("05_DEG_MAST",              "05_DEG_MAST.R")
step("06_visualization",         "06_visualization.R")

message("\n[run_all] DONE.\n  results -> HIAC_pipeline/results\n  figures -> HIAC_pipeline/figures")
