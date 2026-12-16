# 下游分析 (Tier 1 + Tier 2) — 总共 7 个模块

基于您 HIAC pipeline 的核心发现（Tn_CD8 r = -0.722, p = 0.018）做深度机制分析。

## 文件结构

```
~/brain/downstream/
├── 01_pathway_enrich.R       — GO BP + KEGG + Hallmark + Reactome 富集 (Tier 1 #1)
├── 02_TF_network.R           — decoupleR + CollecTRI TF 活性 (Tier 1 #2)
├── 03_senescence.R           — SenMayo + 多 senescence signature (Tier 1 #3)
├── 04_cellchat.R             — HIGH vs LOW 细胞通讯对比 (Tier 1 #4) ⏰ 最慢
├── 05_pseudotime.R           — slingshot T cell trajectory (Tier 2 #5)
├── 06_TnCD8_subcluster.R     — Tn_CD8 内部聚类找衰老亚群 (Tier 2 #6)
├── 07_multiclock_benchmark.R — 7 个 aging signature 横向比对 (Tier 2 #7)
├── run_all_downstream.R      — 一键执行入口
└── README.md                 — 本文件
```

## 运行方式

### 全部跑（推荐第一次）
```r
source("~/brain/downstream/run_all_downstream.R")
```
预计 1.5–3 小时（CellChat 最慢，可能 30–60 分钟）。

### 单独跑某模块
```r
source("~/brain/downstream/03_senescence.R")
source("~/brain/downstream/07_multiclock_benchmark.R")
```

### 按时间预算选做
- **30 分钟**：03 + 07（最快出 senescence 与多 clock 验证）
- **1 小时**：03 + 07 + 06 + 01（核心机制画像）
- **2 小时**：再加 02 + 05
- **3 小时**：全部（含 CellChat）

## 输入依赖（来自上游 HIAC pipeline）

| 文件 | 用途 |
|---|---|
| `~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds` | Seurat 对象 |
| `~/brain/HIAC_output_singleR/results/05_DEG_mGFR_low_vs_high_*.csv` | DEG 表 |
| `~/brain/HIAC_output_singleR/results/01_pseudobulk.rds` | pseudobulk |

## 输出

所有结果都在 `~/brain/HIAC_downstream/` 下，每个模块一个子目录：

```
~/brain/HIAC_downstream/
├── 01_pathway/      → 通路富集 csv + dotplot pdf
├── 02_TF/           → TF activity 热图 + bar plot
├── 03_senescence/   → SenMayo etc. score 与 cor 检验
├── 04_cellchat/     → 通讯网络对比图
├── 05_pseudotime/   → slingshot trajectory + density
├── 06_TnCD8_sub/    → Tn_CD8 亚 cluster + marker
└── 07_multiclock/   → 7 signature × ct 热图
```

## 装包总清单（首次使用）

```r
# CRAN
install.packages(c("BiocManager","msigdbr","ggplot2","ggrepel",
                   "dplyr","tidyr","tibble","pheatmap","RColorBrewer",
                   "patchwork","remotes"))

# Bioconductor
BiocManager::install(c("clusterProfiler","org.Hs.eg.db","ReactomePA",
                       "decoupleR","OmnipathR",
                       "SingleR","celldex",
                       "slingshot","SingleCellExperiment","tradeSeq",
                       "ComplexHeatmap","NMF"),
                     ask = FALSE, update = FALSE,
                     dependencies = c("Depends","Imports","LinkingTo"))

# GitHub (CellChat)
remotes::install_github("jinworks/CellChat")
```

每个脚本顶部已自带"装包检查"逻辑，缺什么会自动尝试装，所以**不用一次性装全**。

## 装包失败的退路

| 包 | 装不上时的备选 |
|---|---|
| clusterProfiler | 可单独跳过 01；其他模块都不依赖 |
| decoupleR | 跳过 02；用论文 SCENIC 结果代替 |
| CellChat | 跳过 04；最难装，不影响其他模块 |
| slingshot | 跳过 05；改用 Seurat 内置 PHATE |
| msigdbr | 用 enricher() 不依赖 msigdbr 的版本（手动 hallmark gene set csv）|

## 关键解读重点

按重要性排，跑完后**优先看这 5 个文件**：

1. **`07_multiclock/01_signature_cor_mGFR_heatmap.pdf`**
   多个独立 aging signature 在 Tn_CD8 是否一致负相关 → convergent evidence
2. **`03_senescence/Tn_CD8_senescence_panels.pdf`**
   SenMayo / Hallmark / GenAge 在 Tn_CD8 是否同向
3. **`02_TF/TF_activity_focus_heatmap.pdf`**
   RUNX1 是否在 LOW 组 T 细胞下调 → 复现论文核心
4. **`06_TnCD8_sub/subcluster_proportion_test.csv`**
   是否存在 LOW 富集的 "aged Tn_CD8 subset"
5. **`04_cellchat/04_pathway_TNF.pdf` / `_IL6.pdf`**
   monocyte → T cell 炎症信号在 LOW 组是否增强

## 论文 Figure 升级路径

跑完后您的 Figure 可以从 5 张升级为 7-8 张：

- Figure 1 → UMAP 总览（已有）
- **Figure 2 → 多 signature 热图（07 输出 +Tn_CD8 panel from 03/07）**
- Figure 3 → TF activity 热图（02 输出，含 RUNX1）
- Figure 4 → DEG 火山图（已有）
- **Figure 5 → 通路富集（01 输出）**
- **Figure 6 → CellChat 网络（04 输出）**
- **Figure 7 → Tn_CD8 子群 + pseudotime（05 + 06）**
