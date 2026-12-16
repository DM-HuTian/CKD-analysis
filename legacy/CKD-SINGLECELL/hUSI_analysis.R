# ============================================================================
# UUO × hUSI 正式分析（同源映射重算版）
#   细胞类型列 = customclassif,  分组列 = group,  样本列 = orig.ident
#   分数列     = hUSI_remap (minmax)  /  hUSI_remap_rho (原始 Spearman)
# 依赖环境：mat / obs / sce / OUT
# 用法：source("~/brain/hUSI_analysis.R")
# ============================================================================

suppressMessages({
  library(Matrix); library(ggplot2); library(dplyr); library(tidyr)
})
filter <- dplyr::filter; select <- dplyr::select; count <- dplyr::count
mutate <- dplyr::mutate; summarise <- dplyr::summarise; n <- dplyr::n

OUT <- if (exists("OUT_OVERRIDE")) OUT_OVERRIDE else path.expand("~/brain/HUSI_remap_out")
FIG <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
SD  <- file.path(OUT, "SourceData"); dir.create(SD,  showWarnings = FALSE, recursive = TRUE)

GRP <- c("CTRL", "UUOIH", "UUOVH")
PAL <- c(CTRL = "#4C72B0", UUOIH = "#DD8452", UUOVH = "#C44E52")

d <- data.frame(
  cell     = rownames(obs),
  sample   = as.character(obs$orig.ident),
  group    = factor(as.character(obs$group), levels = GRP),
  celltype = as.character(obs$customclassif),
  hUSI     = obs$hUSI_remap,
  rho      = obs$hUSI_remap_rho,
  nFeature = obs$nFeature_RNA,
  stringsAsFactors = FALSE
)
d <- d[!is.na(d$group) & !is.na(d$celltype), ]
cat("细胞类型:\n"); print(table(d$celltype))

thm <- theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_blank(), legend.position = "top")

# ---------------------------------------------------------------------------
# 1. 组间总体差异（混合模型，sample 为随机效应）
# ---------------------------------------------------------------------------
cat("\n===== 1. 组间差异 =====\n")
library(lmerTest)
d$nFz <- as.numeric(scale(log1p(d$nFeature)))

m_ctrl <- lmer(rho ~ group + nFz + (1|sample), data = d)
co1 <- summary(m_ctrl)$coefficients
print(round(co1, 5))

d2 <- d; d2$group <- relevel(d2$group, ref = "UUOIH")
co2 <- summary(lmer(rho ~ group + nFz + (1|sample), data = d2))$coefficients
cat("\n-- 以 UUOIH 为参照（UUOVH vs UUOIH）--\n"); print(round(co2, 5))

# 控制细胞类型组成后
co3 <- summary(lmer(rho ~ group + nFz + celltype + (1|sample), data = d2))$coefficients
cat("\n-- 加入 celltype 固定效应后（UUOVH vs UUOIH）--\n")
print(round(co3[grep("^group", rownames(co3)), , drop = FALSE], 5))

pv <- function(co, rn) if (rn %in% rownames(co)) co[rn, "Pr(>|t|)"] else NA
P <- c(`CTRL-UUOIH`  = pv(co1, "groupUUOIH"),
       `CTRL-UUOVH`  = pv(co1, "groupUUOVH"),
       `UUOIH-UUOVH` = pv(co2, "groupUUOVH"))
star <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "***",
                    ifelse(p < .01, "**", ifelse(p < .05, "*", "ns"))))
cat("\n三组两两 p:\n"); print(round(P, 5))

write.csv(data.frame(contrast = names(P), p = P, sig = star(P)),
          file.path(SD, "Fig1_group_stats.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 2. 图1：分组分布
# ---------------------------------------------------------------------------
smean <- d %>% group_by(sample, group) %>% summarise(hUSI = mean(hUSI), .groups = "drop")

p1 <- ggplot(d, aes(group, hUSI, fill = group)) +
  geom_violin(scale = "width", trim = TRUE, alpha = .75, colour = NA) +
  geom_boxplot(width = .13, outlier.shape = NA, fill = "white", alpha = .9) +
  geom_point(data = smean, shape = 21, size = 2.6, fill = "black",
             position = position_jitter(width = .06, height = 0)) +
  scale_fill_manual(values = PAL) + guides(fill = "none") +
  labs(x = NULL, y = "hUSI", title = "Senescence burden by group",
       subtitle = sprintf("CTRL vs UUOVH %s (p=%.3g) | UUOIH vs UUOVH %s (p=%.3g)",
                          star(P["CTRL-UUOVH"]), P["CTRL-UUOVH"],
                          star(P["UUOIH-UUOVH"]), P["UUOIH-UUOVH"])) +
  thm + theme(axis.text.x = element_text(angle = 0, hjust = .5))
ggsave(file.path(FIG, "Fig1_group_violin.pdf"), p1, width = 4.4, height = 4.6)
ggsave(file.path(FIG, "Fig1_group_violin.png"), p1, width = 4.4, height = 4.6, dpi = 300)
write.csv(smean, file.path(SD, "Fig1_sample_means.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 3. 图2：细胞类型 × 分组
# ---------------------------------------------------------------------------
cat("\n===== 2. 细胞类型层面 =====\n")

ct_stat <- d %>% group_by(celltype, group) %>%
  summarise(n = n(), med = median(hUSI), mean = mean(hUSI), .groups = "drop")

# 每个类型内部 CTRL vs UUOVH 的检验（样本层面，避免伪重复）
ct_test <- lapply(unique(d$celltype), function(cl) {
  s <- d %>% filter(celltype == cl) %>% group_by(sample, group) %>%
       summarise(m = mean(hUSI), nn = n(), .groups = "drop") %>% filter(nn >= 10)
  a <- s$m[s$group == "CTRL"]; b <- s$m[s$group == "UUOVH"]
  i <- s$m[s$group == "UUOIH"]
  data.frame(celltype = cl,
             n_CTRL = sum(d$celltype == cl & d$group == "CTRL"),
             n_UUOIH = sum(d$celltype == cl & d$group == "UUOIH"),
             n_UUOVH = sum(d$celltype == cl & d$group == "UUOVH"),
             delta_VH_CTRL = if (length(a) & length(b)) mean(b) - mean(a) else NA,
             p_VH_CTRL = if (length(a) > 1 & length(b) > 1)
               suppressWarnings(t.test(b, a)$p.value) else NA,
             delta_VH_IH = if (length(i) & length(b)) mean(b) - mean(i) else NA,
             p_VH_IH = if (length(i) > 1 & length(b) > 1)
               suppressWarnings(t.test(b, i)$p.value) else NA)
}) %>% bind_rows()
ct_test$fdr_VH_CTRL <- p.adjust(ct_test$p_VH_CTRL, "BH")
ct_test$fdr_VH_IH   <- p.adjust(ct_test$p_VH_IH,   "BH")
ct_test <- ct_test[order(-ct_test$delta_VH_CTRL), ]
print(ct_test, row.names = FALSE)
write.csv(ct_test, file.path(SD, "Fig2_celltype_tests.csv"), row.names = FALSE)

ord <- ct_test$celltype
d$celltype <- factor(d$celltype, levels = ord)
ct_stat$celltype <- factor(ct_stat$celltype, levels = ord)

p2 <- ggplot(d, aes(celltype, hUSI, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = .72, lwd = .3) +
  scale_fill_manual(values = PAL) +
  labs(x = NULL, y = "hUSI", fill = NULL, title = "hUSI by cell type") + thm
ggsave(file.path(FIG, "Fig2_celltype_box.pdf"), p2,
       width = max(6, 0.55 * length(ord) + 2), height = 4.8)
ggsave(file.path(FIG, "Fig2_celltype_box.png"), p2,
       width = max(6, 0.55 * length(ord) + 2), height = 4.8, dpi = 300)

p2b <- ggplot(ct_stat, aes(group, celltype)) +
  geom_point(aes(size = n, colour = med)) +
  scale_colour_gradient2(low = "#3AB370", mid = "#EAE7CC", high = "#FD1593",
                         midpoint = median(d$hUSI, na.rm = TRUE)) +
  scale_size_area(max_size = 7) +
  labs(x = NULL, y = NULL, colour = "median\nhUSI", size = "cells") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
ggsave(file.path(FIG, "Fig2b_celltype_dotplot.pdf"), p2b,
       width = 5.2, height = max(4, 0.3 * length(ord) + 1.5))

# ---------------------------------------------------------------------------
# 4. 图3：衰老细胞比例（作者原方法 SSE / GMM）
# ---------------------------------------------------------------------------
cat("\n===== 3. 衰老细胞比例 =====\n")

sse_thr <- function(x) {
  x <- sort(x[!is.na(x)])
  cs <- cumsum(x); cs2 <- cumsum(x^2); N <- length(x)
  k <- seq_len(N - 1)
  sse <- (cs2[k] - cs[k]^2 / k) +
         ((cs2[N] - cs2[k]) - (cs[N] - cs[k])^2 / (N - k))
  x[which.min(sse)]
}
th <- sse_thr(d$hUSI)
d$SenClass <- ifelse(d$hUSI > th, "Senescent", "Non-senescent")
cat("SSE 阈值:", round(th, 4), " 衰老细胞总占比:",
    round(mean(d$SenClass == "Senescent"), 3), "\n")

prop <- d %>% group_by(sample, group) %>%
  summarise(frac = mean(SenClass == "Senescent"), .groups = "drop")
print(prop %>% group_by(group) %>%
      summarise(mean = mean(frac), sd = sd(frac), .groups = "drop"))

pt <- suppressWarnings(list(
  `CTRL-UUOVH`  = t.test(prop$frac[prop$group=="UUOVH"], prop$frac[prop$group=="CTRL"])$p.value,
  `UUOIH-UUOVH` = t.test(prop$frac[prop$group=="UUOVH"], prop$frac[prop$group=="UUOIH"])$p.value))
cat("比例检验 p:\n"); print(unlist(pt))

p3 <- ggplot(prop, aes(group, frac, fill = group)) +
  stat_summary(fun = mean, geom = "col", width = .62, alpha = .85) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = .16) +
  geom_point(shape = 21, size = 2.4, fill = "black",
             position = position_jitter(width = .07, height = 0)) +
  scale_fill_manual(values = PAL) + guides(fill = "none") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Senescent cells", title = "Senescent fraction (SSE threshold)") +
  thm + theme(axis.text.x = element_text(angle = 0, hjust = .5))
ggsave(file.path(FIG, "Fig3_senescent_fraction.pdf"), p3, width = 4, height = 4.4)
ggsave(file.path(FIG, "Fig3_senescent_fraction.png"), p3, width = 4, height = 4.4, dpi = 300)

prop_ct <- d %>% group_by(celltype, group) %>%
  summarise(frac = mean(SenClass == "Senescent"), n = n(), .groups = "drop")
p3b <- ggplot(prop_ct, aes(celltype, frac, fill = group)) +
  geom_col(position = position_dodge(.8), width = .72) +
  scale_fill_manual(values = PAL) + scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Senescent cells", fill = NULL) + thm
ggsave(file.path(FIG, "Fig3b_senfrac_celltype.pdf"), p3b,
       width = max(6, 0.55 * length(ord) + 2), height = 4.4)
write.csv(prop,    file.path(SD, "Fig3_sen_fraction_sample.csv"),  row.names = FALSE)
write.csv(prop_ct, file.path(SD, "Fig3_sen_fraction_celltype.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 5. UMAP
# ---------------------------------------------------------------------------
cat("\n===== 4. UMAP =====\n")
rd <- reducedDimNames(sce)
um <- grep("umap|tsne", rd, ignore.case = TRUE, value = TRUE)[1]
if (!is.na(um)) {
  emb <- as.matrix(reducedDim(sce, um))[, 1:2]
  e <- data.frame(X = emb[, 1], Y = emb[, 2])[rownames(obs) %in% d$cell, ]
  e <- cbind(e, d[match(rownames(obs)[rownames(obs) %in% d$cell], d$cell),
                  c("group","celltype","hUSI")])

  p4 <- ggplot(e[sample(nrow(e)), ], aes(X, Y, colour = hUSI)) +
    geom_point(size = .22, alpha = .85) +
    scale_colour_gradient2(low = "#3AB370", mid = "#EAE7CC", high = "#FD1593",
                           midpoint = median(e$hUSI)) +
    facet_wrap(~group) + coord_fixed() +
    labs(x = um, y = NULL) + theme_classic(base_size = 10) +
    theme(strip.background = element_blank(), axis.text = element_blank(),
          axis.ticks = element_blank())
  ggsave(file.path(FIG, "Fig4_umap_hUSI.pdf"), p4, width = 10, height = 3.8)
  ggsave(file.path(FIG, "Fig4_umap_hUSI.png"), p4, width = 10, height = 3.8, dpi = 300)

  p4b <- ggplot(e[sample(nrow(e)), ], aes(X, Y, colour = celltype)) +
    geom_point(size = .22, alpha = .85) + coord_fixed() +
    guides(colour = guide_legend(override.aes = list(size = 3))) +
    labs(x = um, y = NULL, colour = NULL) + theme_classic(base_size = 10) +
    theme(axis.text = element_blank(), axis.ticks = element_blank())
  ggsave(file.path(FIG, "Fig4b_umap_celltype.pdf"), p4b, width = 6.5, height = 4.6)
} else cat("sce 里没有 UMAP/tSNE，跳过\n")

# ---------------------------------------------------------------------------
# 6. hUSI 高 vs 低 的差异基因
# ---------------------------------------------------------------------------
cat("\n===== 5. 高低 hUSI 差异基因 =====\n")
q <- quantile(d$hUSI, c(.25, .75))
hi <- d$cell[d$hUSI >= q[2]]; lo <- d$cell[d$hUSI <= q[1]]
sub <- mat[, c(hi, lo)]
grp <- rep(c("hi","lo"), c(length(hi), length(lo)))
keep <- Matrix::rowSums(sub > 0) >= 0.05 * ncol(sub)
sub <- sub[keep, ]
cat("检验基因数:", nrow(sub), " (hi=", length(hi), " lo=", length(lo), ")\n", sep = "")

mh <- Matrix::rowMeans(sub[, grp == "hi"]); ml <- Matrix::rowMeans(sub[, grp == "lo"])
pw <- apply(as.matrix(sub), 1, function(x)
  suppressWarnings(wilcox.test(x[grp == "hi"], x[grp == "lo"])$p.value))
deg <- data.frame(gene = rownames(sub), mean_hi = mh, mean_lo = ml,
                  log2FC = log2((mh + .01) / (ml + .01)),
                  p = pw, fdr = p.adjust(pw, "BH"))
deg <- deg[order(-deg$log2FC), ]
cat("\n上调 Top20:\n"); print(head(deg[deg$fdr < .05, c("gene","log2FC","fdr")], 20), row.names = FALSE)
cat("\n下调 Top20:\n"); print(head(deg[deg$fdr < .05, c("gene","log2FC","fdr")][order(deg$log2FC[deg$fdr < .05]), ], 20), row.names = FALSE)
write.csv(deg, file.path(SD, "Fig5_DEG_hUSI_hi_vs_lo.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 7. 汇总表
# ---------------------------------------------------------------------------
summ <- d %>% group_by(sample, group) %>%
  summarise(n_cells = n(), hUSI_mean = mean(hUSI), hUSI_median = median(hUSI),
            rho_mean = mean(rho), sen_frac = mean(SenClass == "Senescent"),
            .groups = "drop")
cat("\n===== 样本汇总 =====\n"); print(as.data.frame(summ), row.names = FALSE)
write.csv(summ, file.path(SD, "Table1_sample_summary.csv"), row.names = FALSE)
write.csv(d, file.path(SD, "cell_level_data.csv"), row.names = FALSE)
saveRDS(d, file.path(OUT, "analysis_celldata.rds"))

cat("\n>> 图:", FIG, "\n>> 表:", SD, "\n")
