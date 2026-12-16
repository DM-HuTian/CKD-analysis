# Estimated versus measured GFR, and absolute cell counts, in relation to the naive CD8 fraction (donor level).
suppressPackageStartupMessages(library(glmmTMB))
OUT <- "/home/claude/clin/ms/out"; M <- read.csv(file.path(OUT, "donor_master.csv"))
kd <- function(g) as.character(cut(g, c(0, 15, 30, 45, 60, 90, Inf), c("G5", "G4", "G3b", "G3a", "G2", "G1"), right = FALSE))
sp <- function(a, b) { ok <- complete.cases(a, b); ct <- suppressWarnings(cor.test(a[ok], b[ok], method = "spearman", exact = TRUE)); c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok)) }
bb <- function(dat, gfr) { wm <- NULL
  m <- withCallingHandlers(glmmTMB(as.formula(sprintf("cbind(nN8, nCD8 - nN8) ~ I(%s / 10) + batch", gfr)), family = betabinomial(), data = dat), warning = function(w) { wm <<- c(wm, conditionMessage(w)); invokeRestart("muffleWarning") })
  co <- summary(m)$coefficients$cond[2, ]; c(OR = exp(co[[1]]), lo = exp(co[[1]] - 1.96 * co[[2]]), hi = exp(co[[1]] + 1.96 * co[[2]]), P = co[[4]], AIC = AIC(m), ok = as.numeric(isTRUE(m$sdr$pdHess) && is.null(wm))) }
E <- M[!is.na(M$eGFR09), ]; cat("donors with serum creatinine:", nrow(E), "| missing:", setdiff(M$donor, E$donor), "\n")

# ---------------------------------------------------------------- agreement of eGFR with mGFR
agree <- function(e, lab) { d <- e - E$mGFR; r <- e / E$mGFR
  data.frame(equation = lab, n = length(e), spearman = cor(e, E$mGFR, method = "spearman"), pearson = cor(e, E$mGFR),
             bias_mean = mean(d), bias_sd = sd(d), loa_low = mean(d) - 1.96 * sd(d), loa_high = mean(d) + 1.96 * sd(d), bias_median = median(d), abs_diff_median = median(abs(d)),
             ratio_median = median(r), P30 = 100 * mean(abs(r - 1) <= 0.30), P20 = 100 * mean(abs(r - 1) <= 0.20), P10 = 100 * mean(abs(r - 1) <= 0.10),
             n_P30 = sum(abs(r - 1) <= 0.30), kdigo_same = sum(kd(e) == kd(E$mGFR)), kdigo_higher_function = sum(e > E$mGFR & kd(e) != kd(E$mGFR)), kdigo_lower_function = sum(e < E$mGFR & kd(e) != kd(E$mGFR)),
             bias_high = mean(d[E$group == "HIGH"]), bias_low = mean(d[E$group == "LOW"]), n_over_low = sum(d[E$group == "LOW"] > 0), n_low = sum(E$group == "LOW")) }
A <- rbind(agree(E$eGFR09, "CKD-EPI 2009 creatinine"), agree(E$eGFR21, "CKD-EPI 2021 creatinine"))
write.csv(A, file.path(OUT, "egfr_vs_mgfr_agreement.csv"), row.names = FALSE)
print(cbind(A[1], round(A[-1], 2)), row.names = FALSE)
D <- data.frame(donor = E$donor, group = E$group, sex = E$sex, mGFR = E$mGFR, eGFR09 = E$eGFR09, eGFR21 = E$eGFR21, diff09 = E$eGFR09 - E$mGFR, pct09 = 100 * (E$eGFR09 / E$mGFR - 1),
                kdigo_m = kd(E$mGFR), kdigo_e09 = kd(E$eGFR09), kdigo_e21 = kd(E$eGFR21), lean_kg = E$lean_kg, grip = E$grip, perf = E$perf, naive_cd8_pct = E$naive_cd8_pct)
print(cbind(D[1:3], round(D[c(4:8)], 1), D[9:11]), row.names = FALSE)

# ---------------------------------------------------------------- does the eGFR - mGFR difference follow muscle? (descriptive)
E$pct <- 100 * (E$eGFR09 / E$mGFR - 1); E$lean_index <- E$lean_kg / (E$height / 100)^2; E$grip_z <- ave(E$grip, E$sex, FUN = function(v) (v - mean(v)) / sd(v))
Q <- do.call(rbind, lapply(c("lean_kg", "lean_index", "grip", "grip_z", "perf", "age", "bmi", "weight", "mGFR"), function(v) { s <- sp(E$pct, E[[v]]); data.frame(variable = v, n = s[["n"]], rho_pct_overestimation = s[["rho"]], P = s[["p"]]) }))
write.csv(Q, file.path(OUT, "egfr_overestimation_correlates.csv"), row.names = FALSE); print(cbind(Q[1:2], round(Q[3:4], 3)), row.names = FALSE)

# ---------------------------------------------------------------- naive CD8 fraction against mGFR and against eGFR, same donors
R <- do.call(rbind, lapply(c("mGFR", "eGFR09", "eGFR21"), function(g) { b <- bb(E, g); s <- sp(E$naive_cd8_pct, E[[g]])
  data.frame(exposure = g, n = nrow(E), rho = s[["rho"]], rho_P = s[["p"]], OR = b[["OR"]], lo = b[["lo"]], hi = b[["hi"]], P = b[["P"]], AIC = b[["AIC"]], converged = b[["ok"]]) }))
m2 <- glmmTMB(cbind(nN8, nCD8 - nN8) ~ I(mGFR / 10) + I(eGFR09 / 10) + batch, family = betabinomial(), data = E); c2 <- summary(m2)$coefficients$cond
J <- data.frame(exposure = c("mGFR | eGFR09 in model", "eGFR09 | mGFR in model"), n = nrow(E), rho = NA, rho_P = NA, OR = exp(c2[2:3, 1]), lo = exp(c2[2:3, 1] - 1.96 * c2[2:3, 2]), hi = exp(c2[2:3, 1] + 1.96 * c2[2:3, 2]), P = c2[2:3, 4], AIC = AIC(m2), converged = as.numeric(isTRUE(m2$sdr$pdHess)))
R <- rbind(R, J); write.csv(R, file.path(OUT, "naive_cd8_mgfr_vs_egfr.csv"), row.names = FALSE); print(cbind(R[1:2], round(R[-(1:2)], 3)), row.names = FALSE)
cat("partial rho naive CD8 ~ mGFR | eGFR09:", round(cor(resid(lm(rank(E$naive_cd8_pct) ~ rank(E$eGFR09))), resid(lm(rank(E$mGFR) ~ rank(E$eGFR09)))), 2),
    "| naive CD8 ~ eGFR09 | mGFR:", round(cor(resid(lm(rank(E$naive_cd8_pct) ~ rank(E$mGFR))), resid(lm(rank(E$eGFR09) ~ rank(E$mGFR)))), 2), "\n")

# ---------------------------------------------------------------- absolute counts (lymphocyte count x single-cell fraction of lymphocytes)
AB <- do.call(rbind, lapply(list(c("abs_naive_cd8", "Naive CD8 T cells"), c("abs_cd8", "CD8 T cells"), c("abs_naive_cd4", "Naive CD4 T cells"), c("abs_cd4", "CD4 T cells"), c("lymph", "Lymphocytes (analyser)"), c("mono_cbc", "Monocytes (analyser)")), function(s) {
  v <- s[1]; d <- M[!is.na(M[[v]]), ]; r <- sp(d[[v]], d$mGFR); f <- lm(log2(d[[v]]) ~ I(mGFR / 10) + batch, data = d); co <- summary(f)$coefficients[2, ]; ci <- confint(f)[2, ]
  data.frame(quantity = s[2], variable = v, n = nrow(d), median = median(d[[v]]), min = min(d[[v]]), max = max(d[[v]]), rho_mGFR = r[["rho"]], rho_P = r[["p"]],
             fold_per_10 = 2^co[[1]], fold_lo = 2^ci[[1]], fold_hi = 2^ci[[2]], P_lm = co[[4]]) }))
write.csv(AB, file.path(OUT, "absolute_counts_vs_mgfr.csv"), row.names = FALSE); print(cbind(AB[1:3], round(AB[-(1:3)], 3)), row.names = FALSE)
E2 <- M[!is.na(M$abs_naive_cd8), ]
cat("same 11 donors: rho naive CD8 fraction ~ mGFR", round(cor(E2$naive_cd8_pct, E2$mGFR, method = "spearman"), 2), "| absolute ~ fraction", round(cor(E2$abs_naive_cd8, E2$naive_cd8_pct, method = "spearman"), 2),
    "| mono fraction analyser ~ scRNA rho", round(cor(E2$mono_frac_cbc, E2$mono_frac_sc, method = "spearman"), 2), "| median diff (scRNA - analyser)", round(median(E2$mono_frac_sc - E2$mono_frac_cbc), 1), "\n")
