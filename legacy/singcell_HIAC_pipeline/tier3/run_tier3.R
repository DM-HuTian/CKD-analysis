# ============================================================
# run_tier3.R  —  一键跑 Tier 3 #1/#3/#4/#5 四个分析
# ============================================================

DIR <- if (interactive()) {
  d <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(d)) "~/brain/tier3" else d
} else {
  args <- commandArgs(trailingOnly = FALSE)
  m    <- grep("^--file=", args, value = TRUE)
  if (length(m)) dirname(normalizePath(sub("^--file=", "", m[1])))
  else "~/brain/tier3"
}

run_step <- function(file, name) {
  cat("\n", strrep("=", 60), "\n", sep = "")
  cat(name, "\n")
  cat(strrep("=", 60), "\n", sep = "")
  t0 <- Sys.time()
  ok <- tryCatch({ source(file.path(DIR, file), local = FALSE); TRUE },
                 error = function(e) {
                   cat("[error]", name, ":", conditionMessage(e), "\n"); FALSE
                 })
  dt <- round(difftime(Sys.time(), t0, units = "mins"), 1)
  cat("[done]", name, "in", dt, "min |",
      if (ok) "OK" else "FAILED", "\n")
}

run_step("tier3_01_stochastic_clock.R", "Tier3 #1 stochastic clock (Meyer 2024)")
run_step("tier3_03_heterogeneity.R",    "Tier3 #3 heterogeneity")
run_step("tier3_04_robustness.R",       "Tier3 #4 robustness")
run_step("tier3_05_TnCD8_fate.R",       "Tier3 #5 fate / stemness")

cat("\n", strrep("=", 60), "\n", sep = "")
cat("ALL TIER 3 ANALYSES DONE\n")
cat("Outputs in: ~/brain/HIAC_downstream/tier3_*\n")
cat(strrep("=", 60), "\n", sep = "")
