# ============================================================
# 04_cellchat.R  —  HIGH vs LOW 细胞间通讯比较
#
# 用 CellChat 分别给 HIGH 与 LOW 跑通讯网络, 然后对比:
#   - 总通讯强度 (LOW 是否炎症信号增强?)
#   - monocyte/DC → T cell 的特定 pathway (TNF/IL6/CXCL10)
#   - T cell 自分泌 IL2/IL15 信号 (维持幼稚池)
#
# 输入:  ~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds
# 输出:  ~/brain/HIAC_downstream/04_cellchat/
#
# ⚠ 此脚本耗时较长 (10-30 min, 取决于细胞数与并行)
# ============================================================

OUT        <- "~/brain/HIAC_downstream/04_cellchat"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 装包 ----
need_install <- function(pkgs, bioc = FALSE, github = NULL) {
  miss <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if (length(miss) == 0) return()
  if (!is.null(github)) {
    if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
    remotes::install_github(github, quiet = TRUE)
  } else if (bioc) {
    BiocManager::install(miss, ask = FALSE, update = FALSE,
                         dependencies = c("Depends","Imports","LinkingTo"))
  } else {
    install.packages(miss)
  }
}
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
need_install(c("ComplexHeatmap","NMF"), bioc = TRUE)
if (!requireNamespace("CellChat", quietly = TRUE))
  need_install("CellChat", github = "jinworks/CellChat")

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# ---- 1. 加载 Seurat ----
cat("[04] Loading Seurat...\n")
obj <- readRDS(SEURAT_RDS)

# 细胞类型清洗: 把同义合并 / 把太少的丢掉
ct_keep <- names(which(table(obj$singleR_label) >= 50))  # 至少 50 cells
obj <- subset(obj, singleR_label %in% ct_keep)
cat("[04] cells after filter:", ncol(obj),
    "| ct kept:", length(ct_keep), "\n")

# ---- 2. 构造 CellChat 对象 (per group) ----
make_cc <- function(obj_g, db_human) {
  # 取 log-normalized data
  expr <- if (inherits(obj_g[["RNA"]], "Assay5")) {
    obj_g <- SeuratObject::JoinLayers(obj_g, assay = "RNA")
    SeuratObject::LayerData(obj_g, assay = "RNA", layer = "data")
  } else {
    slot(obj_g[["RNA"]], "data")
  }
  meta <- obj_g@meta.data
  meta$labels <- meta$singleR_label
  cc <- createCellChat(object = expr, meta = meta, group.by = "labels")
  cc@DB <- db_human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean")
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  cc
}

cat("[04] 加载 CellChatDB.human...\n")
CellChatDB.use <- CellChatDB.human
# 可选: 只用 Secreted Signaling 子集加快 (默认含 secreted + ECM + cell-cell contact)
# CellChatDB.use <- subsetDB(CellChatDB.human, search = "Secreted Signaling")

cat("[04] === HIGH ===\n")
cc_hi <- make_cc(subset(obj, group == "HIGH"), CellChatDB.use)
cat("[04] === LOW ===\n")
cc_lo <- make_cc(subset(obj, group == "LOW"),  CellChatDB.use)

# ⚠ 跳过 subsetCellChat (CellChat 当前版本有 bug),
#   直接保存原始 per-group 对象, 后续做手动对比
cc_list <- list(HIGH = cc_hi, LOW = cc_lo)
saveRDS(cc_list, file.path(OUT, "cellchat_per_group.rds"))
cat("[04] per-group CellChat objects 已保存 (未做 subset/merge)\n")

# 尝试 merge, 失败也无所谓
cellchat <- tryCatch({
  # 对齐细胞类型 (取交集)
  common_ct <- intersect(levels(cc_hi@idents), levels(cc_lo@idents))
  if (length(common_ct) < length(levels(cc_hi@idents)) ||
      length(common_ct) < length(levels(cc_lo@idents))) {
    cc_hi_sub <- subsetCellChat(cc_hi, idents.use = common_ct)
    cc_lo_sub <- subsetCellChat(cc_lo, idents.use = common_ct)
  } else {
    cc_hi_sub <- cc_hi; cc_lo_sub <- cc_lo
  }
  mergeCellChat(list(HIGH = cc_hi_sub, LOW = cc_lo_sub),
                add.names = c("HIGH","LOW"), cell.prefix = TRUE)
},
error = function(e) {
  cat("[04] subset/merge 失败:", conditionMessage(e),
      "\n     跳过 merged 对象, 用 per-group 做手动对比\n")
  NULL
})
if (!is.null(cellchat)) {
  saveRDS(cellchat, file.path(OUT, "cellchat_merged.rds"))
  cat("[04] -> cellchat_merged.rds\n")
}

# ---- 3+4. merge 成功才能跑这些 ----
if (!is.null(cellchat)) {
  pdf(file.path(OUT, "01_overall_diff.pdf"), width = 11, height = 5)
  gg1 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1,2))
  gg2 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1,2),
                             measure = "weight")
  print(gg1 + gg2)
  dev.off()
  cat("[04] -> 01_overall_diff.pdf\n")

  tryCatch({
    pdf(file.path(OUT, "02_diff_network_circle.pdf"), width = 14, height = 7)
    par(mfrow = c(1, 2), xpd = TRUE)
    netVisual_diffInteraction(cellchat, weight.scale = TRUE)
    netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "weight")
    dev.off()
  }, error = function(e) cat("[04] 02 fig skipped:", conditionMessage(e), "\n"))

  tryCatch({
    pdf(file.path(OUT, "03_diff_network_heatmap.pdf"), width = 11, height = 7)
    gg1 <- netVisual_heatmap(cellchat)
    gg2 <- netVisual_heatmap(cellchat, measure = "weight")
    ComplexHeatmap::draw(gg1 + gg2, ht_gap = unit(0.5, "cm"))
    dev.off()
  }, error = function(e) cat("[04] 03 fig skipped:", conditionMessage(e), "\n"))
  cat("[04] -> 02/03_diff_network_*.pdf\n")
} else {
  cat("[04] 跳过 merged 对象的图 (merge 失败), 继续 per-group 分析\n")
}

# ---- 5. 单个 pathway 的 HIGH vs LOW (focus list) ----
focus_paths <- intersect(c("TNF","IL6","CXCL","IL1","IL2","IL15","CCL",
                            "TGFb","NKG2D","MHC-I","MHC-II"),
                          unique(c(cc_hi@netP$pathways, cc_lo@netP$pathways)))
cat("[04] 重点 pathway:", paste(focus_paths, collapse = ", "), "\n")

for (pw in focus_paths) {
  if (!(pw %in% cc_hi@netP$pathways) || !(pw %in% cc_lo@netP$pathways)) next
  pdf(file.path(OUT, paste0("04_pathway_", pw, ".pdf")),
      width = 13, height = 6)
  par(mfrow = c(1, 2), xpd = TRUE)
  netVisual_aggregate(cc_hi, signaling = pw, layout = "circle",
                      title = paste0("HIGH | ", pw))
  netVisual_aggregate(cc_lo, signaling = pw, layout = "circle",
                      title = paste0("LOW  | ", pw))
  dev.off()
}

# ---- 6. 信号源/汇 (sender/receiver) 重要性变化 ----
pdf(file.path(OUT, "05_sender_receiver_change.pdf"), width = 11, height = 6)
gg1 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Naive CD8 T cells")
gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Classical monocytes")
print(gg1 + gg2)
dev.off()

# ---- 7. 输出每对 ct 通讯强度变化 csv ----
df <- subsetCommunication(cellchat) # list per group
saveRDS(df, file.path(OUT, "communication_per_group.rds"))

# ============================================================
# 7. 手动对比 (无需 merged 对象, 直接从 per-group 提取通讯强度)
# ============================================================
cat("\n[04] === 手动 HIGH vs LOW 通讯强度对比 ===\n")

# 总通讯强度
total_hi <- sum(cc_hi@net$weight)
total_lo <- sum(cc_lo@net$weight)
n_int_hi <- sum(cc_hi@net$count)
n_int_lo <- sum(cc_lo@net$count)
cat(sprintf("  HIGH: total weight = %.2f | n_interactions = %d\n", total_hi, n_int_hi))
cat(sprintf("  LOW : total weight = %.2f | n_interactions = %d\n", total_lo, n_int_lo))

# 每对 ct 通讯权重: 得到差异表 (LOW - HIGH)
common_ct <- intersect(rownames(cc_hi@net$weight), rownames(cc_lo@net$weight))
w_hi <- cc_hi@net$weight[common_ct, common_ct, drop = FALSE]
w_lo <- cc_lo@net$weight[common_ct, common_ct, drop = FALSE]
diff_w <- w_lo - w_hi
write.csv(diff_w, file.path(OUT, "diff_weight_LOW_minus_HIGH.csv"))

# 每条 LR 在两组的强度比较 (LR-level)
df_hi <- subsetCommunication(cc_hi); df_hi$group <- "HIGH"
df_lo <- subsetCommunication(cc_lo); df_lo$group <- "LOW"
df_all <- dplyr::bind_rows(df_hi, df_lo)
write.csv(df_all, file.path(OUT, "communication_LR_per_group.csv"), row.names = FALSE)
cat("[04] -> communication_LR_per_group.csv (", nrow(df_all), "条 LR)\n")

# 关注 monocyte / DC → T cell 的 LR
focus <- subset(df_all,
  source %in% c("Classical monocytes","Non classical monocytes",
                "Intermediate monocytes","Myeloid dendritic cells",
                "Plasmacytoid dendritic cells") &
  target %in% c("Naive CD8 T cells","Naive CD4 T cells","Th1 cells",
                "Th2 cells","Th17 cells","T regulatory cells",
                "Central memory CD8 T cells","Effector memory CD8 T cells"))
write.csv(focus, file.path(OUT, "mono_DC_to_T_communication.csv"), row.names = FALSE)
cat("[04] -> mono_DC_to_T_communication.csv (",
    nrow(focus), "条 LR, focus on mono/DC→T)\n")

# 重点 LR 的可视化: 配对每条 LR 算 prob 差
pair_compare <- focus %>%
  dplyr::select(source, target, interaction_name, pathway_name, prob, group) %>%
  tidyr::pivot_wider(names_from = group, values_from = prob,
                     values_fn = list, values_fill = list(0)) %>%
  tidyr::unnest(c(HIGH, LOW), keep_empty = TRUE) %>%
  dplyr::mutate(HIGH = ifelse(is.na(HIGH), 0, HIGH),
                LOW  = ifelse(is.na(LOW),  0, LOW),
                delta = LOW - HIGH) %>%
  dplyr::filter(abs(delta) > 0) %>%
  dplyr::arrange(dplyr::desc(abs(delta)))
write.csv(pair_compare, file.path(OUT, "mono_DC_to_T_LR_delta.csv"), row.names = FALSE)

cat("\n[04] Top 15 LR (mono/DC → T) prob 差异 (LOW - HIGH):\n")
print(head(pair_compare, 15))

cat("\n[04] 输出:\n"); print(list.files(OUT))
cat("\n关键解读:\n")
cat("  - mono_DC_to_T_LR_delta.csv: 哪些 mono/DC→T 信号在 LOW 组增强 (delta > 0)\n")
cat("  - 看是否 TNF/IL6/CXCL10 等炎症 LR 在 LOW 组明显增强\n")
