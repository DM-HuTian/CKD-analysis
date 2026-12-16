# ============================================================
# run_all_downstream.R  —  一键跑完 Tier 1+2 所有下游分析
#
# 顺序: 03 (senescence) → 07 (multi-clock) → 06 (TnCD8 sub) →
#       01 (pathway) → 02 (TF) → 05 (pseudotime) → 04 (CellChat)
# (按从快到慢, 从轻到重排序; CellChat 最慢放最后)
#
# 用法 (在 R 里): source("~/brain/downstream/run_all_downstream.R")
# 或服务器: Rscript ~/brain/downstream/run_all_downstream.R
# ============================================================

DIR <- if (interactive()) {
  d <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(d)) "~/brain/downstream" else d
} else {
  args <- commandArgs(trailingOnly = FALSE)
  m    <- grep("^--file=", args, value = TRUE)
  if (length(m)) dirname(normalizePath(sub("^--file=", "", m[1])))
  else "~/brain/downstream"
}

run_step <- function(file, name) {
  cat("\n", strrep("=", 60), "\n", sep = "")
  cat(name, "\n")
  cat(strrep("=", 60), "\n", sep = "")
  t0 <- Sys.time()
  ok <- tryCatch({ source(file.path(DIR, file), local = FALSE); TRUE },
                 error = function(e) {
                   cat("[error]", name, ":", conditionMessage(e), "\n")
                   FALSE
                 })
  dt <- round(difftime(Sys.time(), t0, units = "mins"), 1)
  cat("[done]", name, "in", dt, "min |",
      if (ok) "OK" else "FAILED", "\n")
}

# Tier 1+2 全部
run_step("03_senescence.R",       "Tier1 #3  senescence markers")
run_step("07_multiclock_benchmark.R", "Tier2 #7  multi-clock benchmark")
run_step("06_TnCD8_subcluster.R", "Tier2 #6  Tn_CD8 subclustering")
run_step("01_pathway_enrich.R",   "Tier1 #1  pathway enrichment")
run_step("02_TF_network.R",       "Tier1 #2  TF activity (decoupleR)")
run_step("05_pseudotime.R",       "Tier2 #5  T cell pseudotime")
run_step("04_cellchat.R",         "Tier1 #4  CellChat (LONGEST!)")

cat("\n", strrep("=", 60), "\n", sep = "")
cat("ALL DOWNSTREAM ANALYSES DONE\n")
cat("Outputs in: ~/brain/HIAC_downstream/\n")
cat(strrep("=", 60), "\n", sep = "")
