# ============================================================
# 02_TF_network.R  —  TF 活性推断 (decoupleR + CollecTRI)
#
# 输入: 04_seurat_with_score.rds 或 SingleR 注释 Seurat
# 输出: ~/brain/HIAC_downstream/02_TF/
#
# 用 decoupleR 的 ULM (Univariate Linear Model) 方法,
# 比 SCENIC 快 100 倍, 适合 6v6 小样本探索.
# 重点关注: RUNX1 (论文核心), AP-1 family (FOS/JUN), TCF7/LEF1 等.
# ============================================================

OUT        <- "~/brain/HIAC_downstream/02_TF"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
DEG_CSV    <- "~/brain/HIAC_output_singleR/results/05_DEG_mGFR_low_vs_high_all.csv"
PB_RDS     <- "~/brain/HIAC_output_singleR/results/01_pseudobulk.rds"

FOCUS_TFS  <- c("RUNX1","RUNX3","FOS","JUN","JUND","FOSB","TCF7","LEF1",
                "BACH2","FOXP1","FOXO1","FOXO3","BCL11B","ID3","ETS1",
                "STAT1","STAT3","KLF2","KLF6","NFKB1","REL","TBX21",
                "GATA3","RORC","FOXP3","EOMES","TBET","RUNX2")

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 装包 ----
need_install <- function(pkgs, bioc = FALSE) {
  miss <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if (length(miss) == 0) return()
  if (bioc) BiocManager::install(miss, ask = FALSE, update = FALSE,
                                 dependencies = c("Depends","Imports","LinkingTo"))
  else      install.packages(miss)
}
need_install("BiocManager")
need_install(c("decoupleR","OmnipathR"), bioc = TRUE)

suppressPackageStartupMessages({
  library(decoupleR)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
})

# ---- 1. 拿 TF→target 网络 (CollecTRI 优先, msigdbr TFT 兜底) ----
cat("[02] 尝试下载 CollecTRI TF 网络...\n")
net <- tryCatch(
  decoupleR::get_collectri(organism = "human", split_complexes = FALSE),
  error = function(e) {
    cat("[02] CollecTRI 失败:", conditionMessage(e),
        "\n     尝试 dorothea ...\n")
    tryCatch(
      decoupleR::get_dorothea(organism = "human", levels = c("A","B","C")),
      error = function(e2) NULL)
  })

if (is.null(net) || nrow(net) == 0) {
  cat("[02] OmnipathR 不可用, 用 msigdbr TFT (GTRD + Legacy) 备选...\n")
  if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")
  library(msigdbr)
  tft_g <- tryCatch(
    msigdbr(species = "Homo sapiens", collection = "C3",
            subcollection = "TFT:GTRD"),
    error = function(e) NULL)
  tft_l <- tryCatch(
    msigdbr(species = "Homo sapiens", collection = "C3",
            subcollection = "TFT:TFT_LEGACY"),
    error = function(e) NULL)
  tft <- dplyr::bind_rows(tft_g, tft_l)
  if (is.null(tft) || nrow(tft) == 0)
    stop("msigdbr TFT 也下载失败, 请检查 R 网络.")

  # gs_name 形如 "TFNAME_TARGET_GENES"; 取 _ 之前作 TF
  tft$source <- sub("_.*", "", tft$gs_name)
  net <- data.frame(
    source = tft$source,
    target = tft$gene_symbol,
    mor    = 1,                # 假设全为正调控
    likelihood = 1,
    stringsAsFactors = FALSE
  )
  net <- unique(net)
  cat("[02] msigdbr TFT 网络:", nrow(net), "条边 |",
      length(unique(net$source)), "TFs\n")
} else {
  cat("[02] TF 网络: ", nrow(net), " 条边 |",
      length(unique(net$source)), "TFs\n", sep = "")
}

# ---- 2. 用 DEG 的 log2FC 当 "活性输入" (per ct) ----
deg <- read.csv(DEG_CSV, stringsAsFactors = FALSE)
cat("[02] DEG 加载:", nrow(deg), "行\n")

run_tf <- function(deg_ct, ct) {
  # 构造 gene × stat 矩阵 (用 -log10(p) * sign(log2FC))
  mat <- deg_ct %>%
    dplyr::filter(!is.na(p_val_adj)) %>%
    dplyr::mutate(t = sign(avg_log2FC) * (-log10(pmax(p_val_adj, 1e-300)))) %>%
    dplyr::select(gene, t) %>%
    tibble::column_to_rownames("gene") %>%
    as.matrix()
  if (nrow(mat) < 100) return(NULL)
  res <- tryCatch(
    decoupleR::run_ulm(mat = mat, net = net,
                       .source = "source", .target = "target",
                       .mor = "mor", minsize = 5),
    error = function(e) NULL)
  if (is.null(res) || nrow(res) == 0) return(NULL)
  res$celltype <- ct
  res
}

all_tf <- list()
for (ct in unique(deg$celltype)) {
  d <- subset(deg, celltype == ct)
  if (nrow(d) < 200) next
  cat(sprintf("[02] TF activity | %-30s\n", ct))
  r <- run_tf(d, ct)
  if (!is.null(r)) all_tf[[ct]] <- r
}
tf_df <- do.call(rbind, all_tf)
write.csv(tf_df, file.path(OUT, "TF_activity_per_celltype.csv"),
          row.names = FALSE)
cat("[02] TF activity 表:", nrow(tf_df), "行\n")

# ---- 3. 重点 TF 的 activity 矩阵 (TF × ct) ----
focus_df <- subset(tf_df, source %in% FOCUS_TFS)
mat_focus <- focus_df %>%
  dplyr::select(source, celltype, score) %>%
  tidyr::pivot_wider(names_from = celltype, values_from = score) %>%
  tibble::column_to_rownames("source") %>%
  as.matrix()

# 给 TF 排序: 按整体 |score| 平均
mat_focus <- mat_focus[order(-rowMeans(abs(mat_focus), na.rm = TRUE)), ]

# NA 用 0 填补 (hclust 不接受 NA)
mat_focus_clust <- mat_focus
mat_focus_clust[is.na(mat_focus_clust)] <- 0

# 热图
pdf(file.path(OUT, "TF_activity_focus_heatmap.pdf"),
    width = max(7, 0.4 * ncol(mat_focus_clust) + 3),
    height = max(5, 0.25 * nrow(mat_focus_clust) + 2))
pheatmap::pheatmap(
  mat_focus_clust,
  cluster_rows = TRUE, cluster_cols = TRUE,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks = seq(-5, 5, length.out = 101),
  na_col = "grey90",
  main = "TF activity (LOW vs HIGH) | red=up_in_LOW, blue=down_in_LOW",
  fontsize_row = 8, fontsize_col = 8, border_color = NA)
dev.off()
cat("[02] -> TF_activity_focus_heatmap.pdf\n")

# ---- 4. 重点 TF 的条形图 (单 ct: Tn_CD8) ----
for (ct in c("Naive CD8 T cells","Naive CD4 T cells","Th1 cells","Th2 cells",
             "T regulatory cells","Natural killer cells","Classical monocytes")) {
  d <- subset(tf_df, celltype == ct & source %in% FOCUS_TFS)
  if (nrow(d) == 0) next
  d$direction <- ifelse(d$score > 0, "UP_in_LOW", "DN_in_LOW")
  d <- d[order(d$score), ]
  d$source <- factor(d$source, levels = d$source)
  p <- ggplot(d, aes(x = source, y = score, fill = direction)) +
    geom_col() +
    coord_flip() +
    scale_fill_manual(values = c(UP_in_LOW = "#E64B35", DN_in_LOW = "#4DBBD5")) +
    geom_hline(yintercept = 0, color = "grey40") +
    theme_classic(base_size = 10) +
    labs(title = paste0("TF activity | ", ct),
         subtitle = "Positive = activated in LOW; Negative = repressed in LOW",
         x = NULL, y = "decoupleR ULM score", fill = NULL)
  ggsave(file.path(OUT, paste0("TF_bar_", make.names(ct), ".pdf")),
         p, width = 6.5, height = 7)
}

cat("\n[02] 输出目录:", OUT, "\n")
cat("[02] 重点关注:\n")
cat("  - RUNX1 在 T cell 亚群中 score 是否为负 (LOW 组下调) ?\n")
cat("  - FOS/JUN 等 AP-1 family 是否为正 (LOW 组激活) ?\n")
cat("  - TCF7/LEF1 在 Tn_CD4/Tn_CD8 是否为负 ?\n")
print(list.files(OUT))
