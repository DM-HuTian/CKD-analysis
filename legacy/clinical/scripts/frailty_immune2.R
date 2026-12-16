suppressPackageStartupMessages(library(glmmTMB))
U <- "/mnt/user-data/uploads/singcell"
D <- read.csv("frailty/_donor_table.csv"); cc <- read.csv(file.path(U, "01_scRNA/01_cellcount_per_sample_ct.csv"), check.names = FALSE); f2 <- read.csv(file.path(U, "F2/SourceData_F2.csv"))
cd8 <- c("Naive CD8 T cells", "Central memory CD8 T cells", "Effector memory CD8 T cells", "Terminal effector CD8 T cells")
cd4 <- c("Naive CD4 T cells", "Th1 cells", "Th2 cells", "Th17 cells", "Th1/Th17 cells", "Follicular helper T cells", "T regulatory cells", "Terminal effector CD4 T cells")
tl <- c(cd8, cd4, "MAIT cells", "Vd2 gd T cells", "Non-Vd2 gd T cells")
cat("nT (F2) minus my 15-subset sum:", f2$nT - rowSums(cc[, tl]), "\n")
for (alt in list(c(cd8, cd4), c(cd8, cd4, "MAIT cells"), c(cd8, cd4, "Vd2 gd T cells", "Non-Vd2 gd T cells"))) cat(length(alt), "subsets -> equal nT:", identical(as.numeric(rowSums(cc[, alt])), as.numeric(f2$nT)), "\n")
feats <- c("naive_cd8", "te_cd8", "naive_cd4", "te_cd4", "cd4_cd8", "cd16_mono", "mono_pbmc", "nlr", "senmayo_mono", "senmayo_cm8")
deep <- as.numeric(D$batch == "Deep")
pc <- function(a, b, zc) { ok <- complete.cases(a, b, zc); cor(resid(lm(rank(a[ok]) ~ zc[ok])), resid(lm(rank(b[ok]) ~ zc[ok]))) }
sp <- function(a, b) { ok <- complete.cases(a, b); cor(a[ok], b[ok], method = "spearman") }
cat("\nperf by batch: Deep", round(D$perf[deep == 1], 2), "| Shallow median", round(median(D$perf[deep == 0]), 2), "| rho(perf, deep) =", round(sp(D$perf, deep), 2), "\n")
cat("feature ~ batch (rho with Deep) and feature ~ perf adjusted for batch:\n")
for (f in feats) cat(sprintf("  %-13s rho_deep = %5.2f | perf: raw %5.2f, adj batch %5.2f | mGFR: raw %5.2f, adj batch %5.2f | age: raw %5.2f, adj batch %5.2f\n", f, sp(D[[f]], deep), sp(D[[f]], D$perf), pc(D[[f]], D$perf, deep), sp(D[[f]], D$mGFR), pc(D[[f]], D$mGFR, deep), sp(D[[f]], D$age), pc(D[[f]], D$age, deep)))
cat("\nbeta-binomial (with batch): OR per 1 SD better performance score\n")
D$nCD8 <- rowSums(cc[, cd8]); D$nN8 <- cc[["Naive CD8 T cells"]]; D$nTE8 <- cc[["Terminal effector CD8 T cells"]]; D$nCD4 <- rowSums(cc[, cd4]); D$nTE4 <- cc[["Terminal effector CD4 T cells"]]; D$nN4 <- cc[["Naive CD4 T cells"]]
D$perf_sd <- D$perf / sd(D$perf)
fit <- function(num, den, rhs, dat = D) { f <- as.formula(sprintf("cbind(%s, %s - %s) ~ %s + batch", num, den, num, rhs)); m <- glmmTMB(f, family = betabinomial(), data = dat); co <- summary(m)$coefficients$cond
  paste(sapply(setdiff(rownames(co), c("(Intercept)", "batchShallow")), function(r) sprintf("%s: OR %.2f (%.2f-%.2f), P = %.3f", r, exp(co[r, 1]), exp(co[r, 1] - 1.96 * co[r, 2]), exp(co[r, 1] + 1.96 * co[r, 2]), co[r, 4])), collapse = " ; ") }
for (nm in list(c("nN8", "nCD8", "naive CD8"), c("nTE8", "nCD8", "TE CD8"), c("nN4", "nCD4", "naive CD4"), c("nTE4", "nCD4", "TE CD4"))) {
  cat(sprintf("%-10s perf only        -> %s\n", nm[3], fit(nm[1], nm[2], "perf_sd")))
  cat(sprintf("%-10s perf + mGFR      -> %s\n", nm[3], fit(nm[1], nm[2], "perf_sd + I(mGFR / 10)")))
  cat(sprintf("%-10s perf + age       -> %s\n", nm[3], fit(nm[1], nm[2], "perf_sd + I(age / 10)")))
  cat(sprintf("%-10s perf, no LOW1    -> %s\n", nm[3], fit(nm[1], nm[2], "perf_sd", D[D$donor != "LOW1", ])))
  cat(sprintf("%-10s mGFR only        -> %s\n", nm[3], fit(nm[1], nm[2], "I(mGFR / 10)")))
  cat(sprintf("%-10s age only         -> %s\n", nm[3], fit(nm[1], nm[2], "I(age / 10)")))
}
