base <- "~/Documents/Claude/Projects/singcell"
cc <- read.csv(file.path(base, "01_scRNA/01_cellcount_per_sample_ct.csv"), check.names = FALSE)   # 每位供者 29 种细胞的计数
cc <- cc[match(x$donor, cc$sample), ]
cd8  <- c("Naive CD8 T cells", "Central memory CD8 T cells", "Effector memory CD8 T cells", "Terminal effector CD8 T cells")
cd4  <- c("Naive CD4 T cells", "Th1 cells", "Th2 cells", "Th17 cells", "Th1/Th17 cells", "Follicular helper T cells",
          "T regulatory cells", "Terminal effector CD4 T cells")
mono <- c("Classical monocytes", "Intermediate monocytes", "Non classical monocytes")
n8 <- rowSums(cc[, cd8]); n4 <- rowSums(cc[, cd4]); nm <- rowSums(cc[, mono]); tot <- rowSums(cc[, -(1:2)])
wide <- read.csv(Sys.glob(path.expand(file.path(base, "*/MVFIT_clinical_function_wide.csv")))[1])
sen  <- read.csv(file.path(base, "HIAC_downstream/03_senescence/senescence_score_per_sample_ct.csv"))
sm   <- function(ct) { s <- sen[sen$celltype == ct, ]; s$SenMayo_score[match(x$donor, s$sample)] }

z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
x$perf <- rowMeans(cbind(z(x$gait_usual), -z(x$tug), -z(x$chair5), ave(x$grip_max, x$sex, FUN = z)), na.rm = TRUE)  # 体能综合评分，越高越好

imm2 <- data.frame(                                            # 预先定下的 10 个免疫衰老指标
  naive_cd8    = 100 * cc[["Naive CD8 T cells"]] / n8,             # naive CD8，占 CD8 T 细胞 %
  te_cd8       = 100 * cc[["Terminal effector CD8 T cells"]] / n8, # 终末效应 CD8，占 CD8 T 细胞 %
  naive_cd4    = 100 * cc[["Naive CD4 T cells"]] / n4,             # naive CD4，占 CD4 T 细胞 %
  te_cd4       = 100 * cc[["Terminal effector CD4 T cells"]] / n4, # 终末效应 CD4，占 CD4 T 细胞 %
  cd4_cd8      = log2(n4 / n8),                                    # CD4:CD8 比值（log2）
  cd16_mono    = 100 * (nm - cc[["Classical monocytes"]]) / nm,    # CD16+ 单核细胞，占单核细胞 %
  mono_pbmc    = 100 * nm / tot,                                   # 单核细胞，占全部细胞 %
  nlr          = wide$nlr[match(x$donor, wide$donor)],             # 血常规 NLR（LOW5 缺）
  senmayo_mono = sm("Classical monocytes"),                        # SenMayo 评分，经典单核细胞
  senmayo_cm8  = sm("Central memory CD8 T cells"))                 # SenMayo 评分，中央记忆 CD8

rho <- function(a, b, keep = TRUE) { ok <- complete.cases(a, b) & keep; cor(a[ok], b[ok], method = "spearman") }
deep <- as.numeric(x$batch == "Deep")
res2 <- do.call(rbind, lapply(names(imm2), function(f) { v <- imm2[[f]]
  data.frame(feature = f, n = sum(!is.na(v)),
             age = rho(v, x$age), mGFR = rho(v, x$mGFR), perf = rho(v, x$perf),   # 与年龄、mGFR、体能评分的 ρ
             perf_adj_mGFR  = pc(v, x$perf, x$mGFR)[["rho"]],                     # 与体能，调整 mGFR
             perf_adj_batch = pc(v, x$perf, deep)[["rho"]],                       # 与体能，调整测序深度批次
             perf_no_LOW1   = rho(v, x$perf, x$donor != "LOW1"))                  # 与体能，去掉 LOW1
}))
cat(sprintf("perf ~ age: %.2f (no LOW1 %.2f) | perf ~ mGFR: %.2f (no LOW1 %.2f)\n", rho(x$perf, x$age),
            rho(x$perf, x$age, x$donor != "LOW1"), rho(x$perf, x$mGFR), rho(x$perf, x$mGFR, x$donor != "LOW1")))
print(cbind(res2[1:2], round(res2[-(1:2)], 2)), row.names = FALSE)

panel <- function(a, b, xl, yl) {
  plot(a, b, pch = 21, cex = 1.7, bg = ifelse(x$group == "HIGH", "#3B7EA1", "#D9792B"), xlab = xl, ylab = yl,
       ylim = range(b, na.rm = TRUE) + c(-0.04, 0.12) * diff(range(b, na.rm = TRUE)),
       main = sprintf("rho = %.2f", rho(a, b)), font.main = 1, cex.main = 1)
  text(a, b, sub("HIGH", "H", sub("LOW", "L", x$donor)), pos = 3, cex = 0.7, xpd = NA)
}
op <- par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1), mgp = c(2.3, 0.7, 0), las = 1)
panel(x$age,  x$perf, "Age (years)", "Physical performance score (z)")
legend("topright", c("HIGH", "LOW"), pch = 21, pt.bg = c("#3B7EA1", "#D9792B"), pt.cex = 1.4, bty = "n", cex = 0.85)
panel(x$mGFR, x$perf, "mGFR (mL/min/1.73 m2)", "Physical performance score (z)")
panel(x$mGFR, imm2$naive_cd8, "mGFR (mL/min/1.73 m2)", "Naive CD8 (% of CD8 T cells)")
panel(x$perf, imm2$naive_cd8, "Physical performance score (z)", "Naive CD8 (% of CD8 T cells)")
panel(x$perf, imm2$te_cd8, "Physical performance score (z)", "Terminal effector CD8 (% of CD8 T cells)")
M <- as.matrix(res2[nrow(res2):1, c("age", "mGFR", "perf")])
par(mar = c(4, 7.5, 2.5, 1)); image(1:3, 1:nrow(M), t(M), zlim = c(-1, 1), col = hcl.colors(21, "Blue-Red 3"), axes = FALSE, xlab = "", ylab = "",
                                  main = "Spearman rho", font.main = 1, cex.main = 1)
axis(1, 1:3, c("Age", "mGFR", "Performance"), tick = FALSE, cex.axis = 0.85); axis(2, 1:nrow(M), rev(res2$feature), tick = FALSE, cex.axis = 0.85)
text(rep(1:3, each = nrow(M)), rep(1:nrow(M), 3), sprintf("%.2f", M), cex = 0.8); box()
par(op)
