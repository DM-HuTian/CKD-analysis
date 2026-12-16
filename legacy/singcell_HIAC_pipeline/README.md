# HIAC pipeline — 6v6 PBMC scRNA-seq 套用论文免疫衰老时钟

基于 **Ping et al., 2026, *Immunity*** ("Human immune aging clock identifies RUNX1 as a decelerator of T cell senescence", doi: 10.1016/j.immuni.2026.02.007) 的方法学，**直接套用论文已公开训练好的 tAge ElasticNet 系数**，给您的 12 例 PBMC scRNA-seq（mGFR-high vs mGFR-low）数据计算每个 sample×celltype 的 predicted age 与 aging pace，然后比较两组差异。

> **不再自行训练**。论文 n=230 训练好的模型一旦获得系数就可以直接套用 — 这正是这套时钟的设计意图。

---

## 1. 文件结构

```
HIAC_pipeline/
├── data/
│   ├── pbmc_annotated.rds                       # 您的已注释 Seurat 对象 (自行放入)
│   ├── tAge_coefficients_TableS3.csv            # 论文系数 (按 HOW_TO_PREPARE 整理)
│   ├── tAge_coefficients_TableS3_TEMPLATE.csv   # 格式样例
│   └── HOW_TO_PREPARE_COEFFICIENTS.md           # 系数文件准备步骤
├── scripts/
│   ├── 00_setup.R                  # 路径与参数 (先按您的元数据列名修改!)
│   ├── 01_pseudobulk.R             # sample × celltype 伪散装
│   ├── 02_pAge_proportions.R       # 细胞比例对比 (binary logistic)
│   ├── 03_apply_published_clock.R  # ★ 套用论文系数 → predicted age + aging pace
│   ├── 04_aging_score.R            # 细胞级 aging score (AddModuleScore)
│   ├── 05_DEG_MAST.R               # mGFR 高低组 DEG (MAST + age/sex 协变量)
│   ├── 06_visualization.R          # UMAP / violin / heatmap / volcano
│   └── run_all.R                   # 一键执行
├── results/                        # 中间矩阵与 csv
└── figures/                        # 所有 PDF 图
```

## 2. 与论文方法学的对应关系

| 论文模块 | 论文做法 | 本 pipeline | 文件 |
|---|---|---|---|
| **tAge clock 应用** | ElasticNet (cv.glmnet) 训练好后, 用 `predict(fit, newx, s=lambda)` 套到任意新样本 | 用论文 Table S3 的非零系数, **直接做线性组合**: `pred = intercept + Σ coef·log_expr + coef_sex·sex` | `03_apply_published_clock.R` |
| **Aging pace** | `pace = predicted_age − chronological_age` (residual) | 同, 计算每个 sample×celltype 的 pace | `03_apply_published_clock.R` |
| **Cell type proportion 比较** | binary logistic, adjust for age & sex | 同 | `02_pAge_proportions.R` |
| **Age-related gene set score** | AddModuleScore + Pearson 与年龄 | AddModuleScore + Wilcoxon (mGFR 组) + Pearson 与 mGFR | `04_aging_score.R` |
| **DEG (accelerator vs decelerator)** | MAST, FDR<0.05, \|log2FC\|>0.05, adjust age & sex | 同, 但比较 mGFR 高低组 | `05_DEG_MAST.R` |

## 3. 适配 6v6 / 全 >65 岁队列的关键点

1. **"Aging pace" 仍可计算**: 即使队列年龄差不大, `pace = pred - actual` 仍反映"相对预测的衰老程度"。论文里 pace 就是用来横向比较个体的 — 哪怕大家年龄相近, pace 高的人就是 immune-accelerator。
2. **本数据预期信号**: 肾功能差 (mGFR<60) → 系统老化加重 → 免疫细胞 transcriptome 更"老" → predicted age 更大 → pace 更高。如果 `03_aging_pace_group_test.csv` 里 low 组 pace 显著高于 high 组, 这就是免疫衰老与肾功能下降偶联的证据。
3. **不能复现 immAge 整合层**: TCR + 蛋白 + 代谢的多组学整合需要论文同款的多模态数据, 您只有 scRNA-seq。

## 4. 使用步骤

### Step A. 改 `scripts/00_setup.R`

```r
SEURAT_RDS    <- ".../pbmc_annotated.rds"   # 您的 Seurat .rds 路径
META_SAMPLE   <- "orig.ident"               # 样本ID列 (12 个 level)
META_CELLTYPE <- "celltype"                 # 已注释的细胞类型列
META_GROUP    <- "mGFR_group"               # 取值 "high"/"low"
META_MGFR     <- "mGFR"                     # 连续 mGFR 数值
META_AGE      <- "age"                      # 年龄 (协变量)
META_SEX      <- "sex"                      # "F"/"M"
GROUP_HIGH    <- "high"
GROUP_LOW     <- "low"
```

### Step B. 准备论文系数文件

按 `data/HOW_TO_PREPARE_COEFFICIENTS.md` 的步骤把论文 Table S3 整理为
`data/tAge_coefficients_TableS3.csv`。最少 3 列: `celltype, feature, coefficient`。

### Step C. 运行

```r
setwd("HIAC_pipeline/scripts")
source("run_all.R")
```

或单独跑某一步:
```r
source("00_setup.R")
source("01_pseudobulk.R")
source("03_apply_published_clock.R")
```

## 5. 依赖包

```r
install.packages(c("Seurat", "harmony", "glmnet", "dplyr", "tidyr",
                   "tibble", "ggplot2", "ggrepel", "pheatmap",
                   "RColorBrewer", "Matrix", "future", "future.apply",
                   "patchwork", "matrixStats"))
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("MAST")
```

R ≥ 4.0.5, Seurat ≥ 4.1.1（与论文一致）。

## 6. 关键输出

| 文件 | 含义 |
|---|---|
| `results/01_pseudobulk.rds` | sample × celltype 伪散装矩阵 (gene × `sample__celltype`) |
| `results/02_proportion_diff_test.csv` | 哪些 cell type 比例在 mGFR 两组间差异显著 |
| **`results/03_published_clock_predictions.csv`** | **每 sample × celltype 的 predicted age 与 aging pace** |
| **`results/03_aging_pace_group_test.csv`** | **每 ct 的 mGFR 高低组 pace Wilcoxon p-value** |
| `results/03_global_aging_pace_per_sample.csv` | 每个样本的全局平均 aging pace |
| `results/04_aging_score_group_test.csv` | aging-up/down 基因集 score 在两组间的差异 |
| `results/05_DEG_summary_per_celltype.csv` | 各 ct DEG 数 (mGFR-low vs mGFR-high) |
| `figures/03_aging_pace_boxplot.pdf` | 每 ct 的 pace 箱线图 |
| `figures/06_aging_pace_heatmap.pdf` | sample × celltype 的 pace 热图 |
| `figures/06_DEG_volcano.pdf` | 每 ct 的 DEG 火山图 |

## 7. 解读模板

读完上面输出, 您要回答的核心问题:

1. **整体上 mGFR-low 是否免疫加速衰老?**
   看 `03_global_aging_pace_per_sample.csv` 与 `03_aging_pace_group_test.csv`。
2. **是哪些 cell type 在驱动?**
   看 `03_aging_pace_group_test.csv` 按 `p_wilcox` 升序的 top ct。论文证据指向 T 细胞（尤其 Tn_CD4, Tn_CD8, Tem, Th2）。
3. **驱动 pace 差异的关键基因?**
   看 `05_DEG_*` 表里 top ct 的 DEG, 与论文 `tAge_coefficients_TableS3.csv` 中该 ct 的 top |coef| 基因比对。如果论文 RUNX1 也在您的 DEG 列表里 (low 组下降), 就能直接和论文主结论对接。

---

## 8. 已知限制

- **无 chronological-age 跨度**: 本数据全 >65 岁。若 mGFR 是免疫衰老的主驱动力, pace 仍能区分两组; 否则信号弱。
- **n=12** 显著性检验靠 Wilcoxon, 检验力有限。建议同时报 effect size (mean delta)。
- **批次效应**: 套用外部 clock 时, 您 scRNA-seq 平台 / 测序深度可能与论文不完全一致。论文用 UDA-seq + 10x。如差异明显, 请先做 SCT 或 Harmony 再 pseudobulk; 实在差异过大, 可对 pseudobulk 矩阵做 ComBat 校正后再喂入 03 脚本。
