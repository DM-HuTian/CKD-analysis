suppressPackageStartupMessages(library(glmmTMB))
W <- read.csv("out/MVFIT_clinical_function_wide.csv"); imm <- read.csv("/mnt/user-data/uploads/singcell/F2/SourceData_F2.csv"); names(imm)[1] <- "donor"; stopifnot(identical(W$donor, imm$donor))
x <- cbind(W, imm[, c("mGFR", "batch", "nT", "nCD8", "nN8", "nN4", "pN8_CD8")])
sp <- function(a, b) { ok <- complete.cases(a, b); c(rho = round(cor(a[ok], b[ok], method = "spearman"), 2), n = sum(ok)) }
bb <- function(dat, rhs) { co <- summary(glmmTMB(as.formula(paste("cbind(nN8, nCD8 - nN8) ~", rhs, "+ batch")), family = betabinomial(), data = dat))$coefficients$cond[2, ]
  sprintf("OR %.2f (%.2f-%.2f), P = %.3f, n = %d", exp(co[[1]]), exp(co[[1]] - 1.96 * co[[2]]), exp(co[[1]] + 1.96 * co[[2]]), co[[4]], nrow(dat)) }
cat("== 1. eGFR vs mGFR (11 donors with creatinine)\n")
e <- x[!is.na(x$egfr_ckdepi2009), ]
cat("rho(mGFR, eGFR2009):", sp(e$mGFR, e$egfr_ckdepi2009), "| rho(naive, mGFR):", sp(e$pN8_CD8, e$mGFR), "| rho(naive, eGFR2009):", sp(e$pN8_CD8, e$egfr_ckdepi2009), "| rho(naive, eGFR2021):", sp(e$pN8_CD8, e$egfr_ckdepi2021), "\n")
cat("beta-binomial per 10 units, mGFR:", bb(e, "I(mGFR / 10)"), "| eGFR 2009:", bb(e, "I(egfr_ckdepi2009 / 10)"), "\n")
print(data.frame(donor = e$donor, mGFR = e$mGFR, eGFR = e$egfr_ckdepi2009, diff = e$egfr_ckdepi2009 - e$mGFR, KDIGO_m = cut(e$mGFR, c(0, 15, 30, 45, 60, 90, Inf), c("G5", "G4", "G3b", "G3a", "G2", "G1"), right = FALSE),
                 KDIGO_e = cut(e$egfr_ckdepi2009, c(0, 15, 30, 45, 60, 90, Inf), c("G5", "G4", "G3b", "G3a", "G2", "G1"), right = FALSE)), row.names = FALSE)
cat("\n== 2. leaving out donors with clinical flags (primary model, OR per 10 mL/min)\n")
flags <- list(`all 12` = character(0), `LOW4 (antibiotic)` = "LOW4", `HIGH6, LOW6 (fever / cold)` = c("HIGH6", "LOW6"), `HIGH1 (tumour history)` = "HIGH1", `LOW2, LOW5 (diabetes)` = c("LOW2", "LOW5"),
              `all six flagged` = c("LOW4", "HIGH6", "LOW6", "HIGH1", "LOW2", "LOW5"))
for (nm in names(flags)) { d <- x[!x$donor %in% flags[[nm]], ]; r <- tryCatch(bb(d, "I(mGFR / 10)"), error = function(e) "model failed", warning = function(w) paste("warning:", conditionMessage(w))); cat(sprintf("%-28s %s | rho = %.2f\n", nm, r, cor(d$pN8_CD8, d$mGFR, method = "spearman"))) }
cat("\n== 3. composite physical performance score\n")
z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
gz <- ave(x$grip_max_kg, x$sex, FUN = z)
comp <- rowMeans(cbind(z(x$gait_usual_m_s), -z(x$tug_best_s), -z(x$chair_rise_5x_s), gz), na.rm = TRUE)
x$perf <- comp
print(data.frame(donor = x$donor, perf = round(comp, 2)), row.names = FALSE)
cat("rho(perf, mGFR):", sp(x$perf, x$mGFR), "| rho(perf, naive CD8):", sp(x$perf, x$pN8_CD8), "| rho(perf, age):", sp(x$perf, x$age_exam), "\n")
cat("primary model + perf:", bb(x, "I(mGFR / 10) + perf"), "\n")
cat("\n== 4. other kidney axes and pre-analytical factors vs naive CD8 (rho, n)\n")
for (v in c("uacr_mg_g", "urea_s_mmol_l", "uric_acid_umol_l", "hgb_g_dl", "lymph_abs", "mono_abs", "nlr", "hours_since_last_meal", "days_since_last_vaccination")) cat(sprintf("%-28s rho = %5.2f, n = %d | with mGFR: %5.2f\n", v, sp(x$pN8_CD8, x[[v]])[1], sp(x$pN8_CD8, x[[v]])[2], sp(x$mGFR, x[[v]])[1]))
bt <- as.numeric(substr(x$blood_draw_time, 1, 2)) + as.numeric(substr(x$blood_draw_time, 4, 5)) / 60
cat("blood draw clock time: rho with naive CD8", sp(x$pN8_CD8, bt), "| with mGFR", sp(x$mGFR, bt), "| median by group", tapply(bt, x$group, median), "\n")
cat("\n== 5. approximate absolute naive CD8 count needs lymphocyte totals in scRNA; available locally: nT only\n")
