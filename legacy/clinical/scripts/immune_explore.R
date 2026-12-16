args <- commandArgs(trailingOnly = TRUE)
W <- read.csv(args[1]); imm <- read.csv(args[2]); names(imm)[1] <- "donor"
stopifnot(identical(W$donor, imm$donor))
cat("mGFR in F2 source vs manuscript column:", isTRUE(all.equal(imm$mGFR, W$mgfr_manuscript)), "| age F2 vs age_exam diff:", paste(imm$age - W$age_exam, collapse = " "), "\n")
x <- cbind(W, imm[, c("mGFR", "age", "nT", "nCD8", "nN8", "nN4", "pN8_CD8", "pN8_T", "pN4_T")])
sp <- function(a, b) { ok <- complete.cases(a, b); ct <- suppressWarnings(cor.test(a[ok], b[ok], method = "spearman", exact = FALSE)); c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok)) }
pc <- function(a, b, z) { ok <- complete.cases(a, b, z); n <- sum(ok); ra <- resid(lm(rank(a[ok]) ~ rank(z[ok]))); rb <- resid(lm(rank(b[ok]) ~ rank(z[ok]))); r <- cor(ra, rb); t <- r * sqrt((n - 3) / (1 - r^2)); c(rho = r, p = 2 * pt(-abs(t), n - 3), n = n) }
vars <- c("age", "age_exam", "bmi", "weight_kg", "waist_cm", "sbp_mean_1to3", "dbp_mean_1to3", "hr_mean_1to3", "gait_usual_m_s", "gait_max_m_s", "tug_best_s", "grip_max_kg", "chair_rise_5x_s", "tinetti_total",
          "jump_s2lj_height_max_cm", "jump_s2lj_efi_max_pct", "dxa_fat_pct", "dxa_lean_kg", "dxa_lean_index", "dxa_hip_left_t", "dxa_spine_t", "bia_phase_angle", "pwv_m_s", "mmse_total", "gds15_total_derived",
          "lymph_abs", "mono_abs", "nlr", "hgb_g_dl", "hba1c_pct", "uacr_mg_g", "egfr_ckdepi2009", "crea_s_umol_l", "urea_s_mmol_l", "uric_acid_umol_l", "ldl_mmol_l", "days_since_last_vaccination", "hours_since_last_meal")
for (f in c("pN8_CD8", "pN4_T")) {
  cat("\n=====", f, " vs mGFR:", sprintf("rho = %.2f, p = %.3f, n = %d", sp(x[[f]], x$mGFR)[1], sp(x[[f]], x$mGFR)[2], 12), "\n")
  res <- do.call(rbind, lapply(vars, function(v) { a <- sp(x[[f]], x[[v]]); b <- pc(x[[f]], x$mGFR, x[[v]]); cc <- pc(x[[f]], x[[v]], x$mGFR); m <- sp(x$mGFR, x[[v]])
    data.frame(variable = v, n = a[["n"]], rho = round(a[["rho"]], 2), p = signif(a[["p"]], 2), rho_var_given_mGFR = round(cc[["rho"]], 2), p2 = signif(cc[["p"]], 2),
               rho_mGFR_given_var = round(b[["rho"]], 2), p3 = signif(b[["p"]], 2), rho_var_mGFR = round(m[["rho"]], 2)) }))
  print(res, row.names = FALSE)
}
