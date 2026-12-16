suppressPackageStartupMessages(library(glmmTMB))
U <- "/mnt/user-data/uploads/singcell"
W <- read.csv("/home/claude/clin/out/MVFIT_clinical_function_wide.csv")
f2 <- read.csv(file.path(U, "F2/SourceData_F2.csv")); names(f2)[1] <- "donor"
f1 <- read.csv(file.path(U, "F1/SourceData_F1_donor_QC.csv")); names(f1)[1] <- "donor"
cc <- read.csv(file.path(U, "01_scRNA/01_cellcount_per_sample_ct.csv"), check.names = FALSE)
sen <- read.csv(file.path(U, "HIAC_downstream/03_senescence/senescence_score_per_sample_ct.csv"))
stopifnot(identical(W$donor, f2$donor), identical(W$donor, f1$donor), identical(W$donor, cc$sample))
ct <- setdiff(names(cc), c("sample", "group")); cat("cell types:", length(ct), "\n"); print(ct)
tot <- rowSums(cc[, ct]); cat("totals equal F1 n_cells:", identical(as.numeric(tot), as.numeric(f1$n_cells)), "\n")
cd8 <- c("Naive CD8 T cells", "Central memory CD8 T cells", "Effector memory CD8 T cells", "Terminal effector CD8 T cells")
cd4 <- c("Naive CD4 T cells", "Th1 cells", "Th2 cells", "Th17 cells", "Th1/Th17 cells", "Follicular helper T cells", "T regulatory cells", "Terminal effector CD4 T cells")
mono <- c("Classical monocytes", "Intermediate monocytes", "Non classical monocytes")
stopifnot(all(c(cd8, cd4, mono) %in% ct))
cat("CD8 sum equals F2 nCD8:", identical(as.numeric(rowSums(cc[, cd8])), as.numeric(f2$nCD8)), "| naive CD8 equals F2 nN8:", identical(as.numeric(cc[["Naive CD8 T cells"]]), as.numeric(f2$nN8)),
    "| naive CD4 equals F2 nN4:", identical(as.numeric(cc[["Naive CD4 T cells"]]), as.numeric(f2$nN4)), "\n")
tl <- c(cd8, cd4, "MAIT cells", "Vd2 gd T cells", "Non-Vd2 gd T cells"); cat("T-lineage (15 subsets) sum equals F2 nT:", identical(as.numeric(rowSums(cc[, tl])), as.numeric(f2$nT)), "\n")
x <- data.frame(donor = W$donor, group = W$group, sex = W$sex, mGFR = f2$mGFR, age = f2$age, batch = f2$batch)
z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
comp <- cbind(gait = z(W$gait_usual_m_s), tug = -z(W$tug_best_s), chair = -z(W$chair_rise_5x_s), grip = ave(W$grip_max_kg, W$sex, FUN = z))
x$perf <- rowMeans(comp, na.rm = TRUE)
rk <- cbind(rank(W$gait_usual_m_s, na.last = "keep"), rank(-W$tug_best_s), rank(-W$chair_rise_5x_s), ave(W$grip_max_kg, W$sex, FUN = function(v) rank(v) / length(v)) * 12)
x$perf_rank <- rowMeans(apply(rk, 2, function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)), na.rm = TRUE)
x <- cbind(x, comp)
n8 <- rowSums(cc[, cd8]); n4 <- rowSums(cc[, cd4]); nm <- rowSums(cc[, mono])
F <- data.frame(
  naive_cd8  = 100 * cc[["Naive CD8 T cells"]] / n8,
  te_cd8     = 100 * cc[["Terminal effector CD8 T cells"]] / n8,
  naive_cd4  = 100 * cc[["Naive CD4 T cells"]] / n4,
  te_cd4     = 100 * cc[["Terminal effector CD4 T cells"]] / n4,
  cd4_cd8    = log2(n4 / n8),
  cd16_mono  = 100 * (cc[["Intermediate monocytes"]] + cc[["Non classical monocytes"]]) / nm,
  mono_pbmc  = 100 * nm / tot,
  nlr        = W$nlr)
gs <- function(celltype, col = "SenMayo_score") { s <- sen[sen$celltype == celltype, ]; s[[col]][match(x$donor, s$sample)] }
F$senmayo_mono <- gs("Classical monocytes"); F$senmayo_cm8 <- gs("Central memory CD8 T cells")
cat("\nfeature values:\n"); print(cbind(donor = x$donor, round(F, 2)), row.names = FALSE)
cat("\ncounts behind fractions: nCD8 range", range(n8), "| nCD4 range", range(n4), "| nMono range", range(nm), "| TE CD8 count range", range(cc[["Terminal effector CD8 T cells"]]), "| TE CD4", range(cc[["Terminal effector CD4 T cells"]]), "\n")
sp <- function(a, b, keep = rep(TRUE, length(a))) { ok <- complete.cases(a, b) & keep; if (sum(ok) < 5) return(NA); cor(a[ok], b[ok], method = "spearman") }
pc <- function(a, b, zc) { ok <- complete.cases(a, b, zc); cor(resid(lm(rank(a[ok]) ~ rank(zc[ok]))), resid(lm(rank(b[ok]) ~ rank(zc[ok])))) }
cat("\nperformance score:\n"); print(cbind(donor = x$donor, round(x[, c("perf", "perf_rank", "gait", "tug", "chair", "grip")], 2)), row.names = FALSE)
cat(sprintf("perf vs age: rho %.2f (without LOW1 %.2f) | perf vs mGFR: rho %.2f (without LOW1 %.2f) | perf vs perf_rank %.2f\n", sp(x$perf, x$age), sp(x$perf, x$age, x$donor != "LOW1"), sp(x$perf, x$mGFR), sp(x$perf, x$mGFR, x$donor != "LOW1"), sp(x$perf, x$perf_rank)))
cat(sprintf("perf ~ age | mGFR: %.2f ; perf ~ mGFR | age: %.2f ; age vs mGFR: %.2f\n", pc(x$perf, x$age, x$mGFR), pc(x$perf, x$mGFR, x$age), sp(x$age, x$mGFR)))
res <- do.call(rbind, lapply(names(F), function(f) { v <- F[[f]]
  data.frame(feature = f, n = sum(!is.na(v)), rho_age = sp(v, x$age), rho_mGFR = sp(v, x$mGFR), rho_perf = sp(v, x$perf), rho_perf_noLOW1 = sp(v, x$perf, x$donor != "LOW1"), rho_perf_rank = sp(v, x$perf_rank),
             perf_adj_mGFR = pc(v, x$perf, x$mGFR), perf_adj_age = pc(v, x$perf, x$age), mGFR_adj_perf = pc(v, x$mGFR, x$perf), age_adj_perf = pc(v, x$age, x$perf),
             gait = sp(v, W$gait_usual_m_s), tug = sp(v, W$tug_best_s), chair = sp(v, W$chair_rise_5x_s), grip_z = sp(v, comp[, "grip"]), tinetti = sp(v, W$tinetti_total)) }))
cat("\ncorrelations:\n"); print(cbind(res[1:2], round(res[-(1:2)], 2)), row.names = FALSE)
write.csv(cbind(x, F), "/home/claude/clin/frailty/_donor_table.csv", row.names = FALSE)
write.csv(res, "/home/claude/clin/frailty/_correlations_full.csv", row.names = FALSE)
