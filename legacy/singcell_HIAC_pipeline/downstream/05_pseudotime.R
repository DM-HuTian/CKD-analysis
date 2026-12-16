# ============================================================
# 05_pseudotime.R  —  T cell 分化轨迹 + LOW vs HIGH pseudotime 分布
#
# 用 slingshot 在 T 细胞子集上跑分化轨迹.
# 期待发现: LOW 组 T 细胞 pseudotime 整体更靠后 → 分化加速 / 衰老加速
#
# 输入: SingleR 注释 Seurat
# 输出: ~/brain/HIAC_downstream/05_pseudotime/
# ============================================================

OUT        <- "~/brain/HIAC_downstream/05_pseudotime"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 装包 ----
need_install <- function(pkgs, bioc = FALSE) {
  miss <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if (length(miss) == 0) return()
  if (bioc) BiocManager::install(miss, ask = FALSE, update = FALSE,
                                 dependencies = c("Depends","Imports","LinkingTo"))
  else      install.packages(miss)
}
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
need_install(c("slingshot","SingleCellExperiment","tradeSeq"), bioc = TRUE)

suppressPackageStartupMessages({
  library(Seurat)
  library(slingshot)
  library(SingleCellExperiment)
  library(dplyr)
  library(ggplot2)
})

# ---- 1. 加载 + 取 T 细胞子集 ----
cat("[05] Loading Seurat...\n")
obj <- readRDS(SEURAT_RDS)

T_CTS <- c("Naive CD4 T cells","Naive CD8 T cells",
           "Central memory CD8 T cells","Effector memory CD8 T cells",
           "Terminal effector CD4 T cells","Terminal effector CD8 T cells",
           "Th1 cells","Th2 cells","Th17 cells","Th1/Th17 cells",
           "T regulatory cells","Follicular helper T cells",
           "MAIT cells","Vd2 gd T cells","Non-Vd2 gd T cells")
obj_t <- subset(obj, singleR_label %in% T_CTS)
cat("[05] T cells:", ncol(obj_t), "\n")

# ---- 2. 重新跑 PCA + UMAP (T-only) ----
cat("[05] T-only PCA + UMAP...\n")
obj_t <- NormalizeData(obj_t, verbose = FALSE)
obj_t <- FindVariableFeatures(obj_t, nfeatures = 2000, verbose = FALSE)
obj_t <- ScaleData(obj_t, verbose = FALSE)
obj_t <- RunPCA(obj_t, npcs = 30, verbose = FALSE)
obj_t <- RunUMAP(obj_t, dims = 1:20, verbose = FALSE)

# ---- 3. Slingshot 跑 trajectory ----
cat("[05] Slingshot trajectory inference...\n")
sce <- as.SingleCellExperiment(obj_t)
reducedDims(sce)$UMAP <- Embeddings(obj_t, "umap")

# 用 cell type 当 cluster, Naive CD4/CD8 作起点
sce <- slingshot(sce,
                 clusterLabels = "singleR_label",
                 reducedDim    = "UMAP",
                 start.clus    = c("Naive CD4 T cells","Naive CD8 T cells"))

# ---- 4. 提取 pseudotime ----
pt_mat <- slingPseudotime(sce, na = FALSE)
n_lin  <- ncol(pt_mat)
cat("[05] Lineages:", n_lin, "\n")

# 用主轨迹 (lineage 1) 为主, 也保存所有
obj_t$pseudotime_main <- pt_mat[, 1]
for (i in seq_len(n_lin)) obj_t[[paste0("pt_", i)]] <- pt_mat[, i]

# ---- 5. HIGH vs LOW pseudotime 分布对比 ----
md <- obj_t@meta.data
df <- md %>%
  dplyr::select(orig.ident, group, mGFR, age, singleR_label, pseudotime_main)
df$.ct <- df$singleR_label

# Sample-level: 每 sample × ct 平均 pseudotime
samp_pt <- df %>%
  dplyr::group_by(orig.ident, group, mGFR, .ct) %>%
  dplyr::summarise(mean_pt = mean(pseudotime_main, na.rm = TRUE),
                   n_cells = dplyr::n(),
                   .groups = "drop") %>%
  dplyr::filter(n_cells >= 10) %>%
  dplyr::rename(sample = orig.ident, celltype = .ct)
write.csv(samp_pt, file.path(OUT, "pseudotime_per_sample_ct.csv"), row.names = FALSE)

# 每 ct 的 group-wise 检验
test_pt <- samp_pt %>%
  dplyr::group_by(celltype) %>%
  dplyr::group_modify(~{
    d <- .x
    hi <- d$mean_pt[d$group == "HIGH"]
    lo <- d$mean_pt[d$group == "LOW"]
    if (length(hi) < 3 || length(lo) < 3)
      return(tibble::tibble(p_wilcox = NA_real_, delta = NA_real_,
                            cor_mGFR = NA_real_, cor_p = NA_real_,
                            n_high = length(hi), n_low = length(lo)))
    w  <- wilcox.test(lo, hi, exact = FALSE)
    ct <- suppressWarnings(cor.test(d$mean_pt, d$mGFR))
    tibble::tibble(p_wilcox = w$p.value, delta = mean(lo) - mean(hi),
                   cor_mGFR = ct$estimate, cor_p = ct$p.value,
                   n_high = length(hi), n_low = length(lo))
  }) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(p_wilcox)
write.csv(test_pt, file.path(OUT, "pseudotime_group_test.csv"), row.names = FALSE)
cat("[05] -> pseudotime_group_test.csv (top):\n")
print(head(test_pt, 10))

# ---- 6. UMAP 上叠加 pseudotime ----
p1 <- DimPlot(obj_t, group.by = "singleR_label", label = TRUE,
              repel = TRUE, label.size = 2.8) +
  NoLegend() + theme_classic() +
  labs(title = "T cell SingleR annotation")
p2 <- FeaturePlot(obj_t, features = "pseudotime_main",
                  cols = c("#3C5488","#F39B7F","#E64B35")) +
  theme_classic() + labs(title = "Slingshot pseudotime")
p3 <- DimPlot(obj_t, group.by = "group",
              cols = c(HIGH = "#4DBBD5", LOW = "#E64B35"),
              shuffle = TRUE) +
  theme_classic() + labs(title = "mGFR group")

ggsave(file.path(OUT, "01_T_UMAP_pseudotime.pdf"),
       p1 + p2 + p3, width = 18, height = 5.5)

# 每 ct 内 HIGH vs LOW pseudotime 密度
p4 <- ggplot(df, aes(x = pseudotime_main, fill = group, color = group)) +
  geom_density(alpha = .35) +
  scale_fill_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
  scale_color_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
  facet_wrap(~ .ct, scales = "free", ncol = 4) +
  theme_classic(base_size = 9) +
  theme(strip.background = element_blank()) +
  labs(title = "Pseudotime distribution per T cell subset",
       x = "Slingshot pseudotime (lineage 1)", y = "Density")
ggsave(file.path(OUT, "02_T_pseudotime_density.pdf"),
       p4, width = 14, height = 8)

cat("\n[05] 输出:\n"); print(list.files(OUT))
cat("\n关键解读:\n")
cat("  - 看 pseudotime_group_test.csv 哪些 ct 的 LOW 组 mean_pt 显著大于 HIGH\n")
cat("  - 02_T_pseudotime_density.pdf 直观查看 LOW 是否分布偏右 (更衰老)\n")
