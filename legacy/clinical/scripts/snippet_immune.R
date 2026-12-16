imm <- read.csv("~/Documents/Claude/Projects/singcell/F2/SourceData_F2.csv")   # 每位供者的 naive CD8 计数和比例
names(imm)[1] <- "donor"
x <- cbind(d, imm[match(d$donor, imm$donor), c("mGFR", "age", "batch", "nCD8", "nN8", "pN8_CD8")])
x$naive_cd8 <- 100 * x$pN8_CD8                                                 # naive CD8 占 CD8 T 细胞的百分比

sp <- function(a, b) { ok <- complete.cases(a, b); c(rho = cor(a[ok], b[ok], method = "spearman"), n = sum(ok)) }
pc <- function(a, b, z) {                                                       # 偏 Spearman：a 与 b 的相关，调整 z
  ok <- complete.cases(a, b, z)
  c(rho = cor(resid(lm(rank(a[ok]) ~ rank(z[ok]))), resid(lm(rank(b[ok]) ~ rank(z[ok])))), n = sum(ok))
}
look <- function(feature, vars) {                                               # feature：x 里任意一列免疫特征
  f <- x[[feature]]
  do.call(rbind, lapply(vars, function(v) {
    ok <- complete.cases(f, x$mGFR, x[[v]])
    data.frame(variable = v, n = sum(ok),
               feat_var      = sp(f, x[[v]])[["rho"]],                  # 特征 ~ 临床指标
               feat_var_adj  = pc(f, x[[v]], x$mGFR)[["rho"]],          # 特征 ~ 临床指标，调整 mGFR
               feat_mGFR     = sp(f[ok], x$mGFR[ok])[["rho"]],          # 特征 ~ mGFR（同一批人）
               feat_mGFR_adj = pc(f, x$mGFR, x[[v]])[["rho"]])          # 特征 ~ mGFR，调整该临床指标
  }))
}
vars <- c("age", "bmi", "sbp", "dbp", "gait_usual", "gait_max", "tug", "grip_max", "chair5", "tinetti",
          "jump_height", "jump_efi", "dxa_fat_pct", "dxa_lean_kg", "dxa_hip_l_t")
res <- look("naive_cd8", vars)
print(cbind(res[1:2], round(res[-(1:2)], 2)), row.names = FALSE)

show <- c(mGFR = "mGFR (mL/min/1.73 m2)", gait_usual = "Gait speed (m/s)", grip_max = "Grip strength (kg)",
          tug = "TUG (s)", chair5 = "5x chair rise (s)", tinetti = "Tinetti score")
op <- par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1), mgp = c(2.3, 0.7, 0), las = 1)
for (v in names(show)) {
  r <- sp(x$naive_cd8, x[[v]])
  plot(x[[v]], x$naive_cd8, pch = 21, cex = 1.7, bg = ifelse(x$group == "HIGH", "#3B7EA1", "#D9792B"),
       xlab = show[[v]], ylab = "Naive CD8 (% of CD8 T cells)", ylim = c(-2, 56),
       main = sprintf("rho = %.2f, n = %d", r[["rho"]], r[["n"]]), font.main = 1, cex.main = 1)
  text(x[[v]], x$naive_cd8, sub("HIGH", "H", sub("LOW", "L", x$donor)), pos = 3, cex = 0.7, xpd = NA)
  if (v == "mGFR") legend("topleft", c("HIGH", "LOW"), pch = 21, pt.bg = c("#3B7EA1", "#D9792B"), pt.cex = 1.4, bty = "n", cex = 0.85)
}
par(op)
