# 在 R 服务器上运行 HIAC pipeline

只需 **一个文件**：`HIAC_full_pipeline.R`（自包含全部 6 步分析）

## 1. 准备文件

把这 3 个文件放在同一个目录里：

```
your_workdir/
├── HIAC_full_pipeline.R                  # 本脚本
├── data/
│   ├── pbmc_annotated.rds                # 您的已注释 Seurat 对象
│   └── tAge_coefficients_TableS3.csv     # 论文 Table S3 整理后的系数
```

系数 csv 格式（最少 3 列，long format）：

```
celltype,feature,coefficient
Th2,(Intercept),12.34
Th2,sex,1.50
Th2,CCR7,-0.32
Th2,RUNX1,-0.18
Tn_CD8,(Intercept),8.71
...
```

## 2. 安装依赖（一次性）

```r
install.packages(c("Seurat", "harmony", "glmnet", "dplyr", "tidyr",
                   "tibble", "ggplot2", "ggrepel", "pheatmap",
                   "RColorBrewer", "Matrix", "matrixStats", "patchwork"))
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("MAST")
```

## 3. 运行（在 R 里）

打开 `HIAC_full_pipeline.R`，**只需修改顶部 "USER CONFIG" 块**（前 ~70 行），把这些路径与列名改成您的实际值：

```r
SEURAT_RDS    <- "data/pbmc_annotated.rds"           # ← 改这里
COEFS_CSV     <- "data/tAge_coefficients_TableS3.csv" # ← 改这里
OUTDIR        <- "HIAC_output"                       # ← 改这里
META_SAMPLE   <- "orig.ident"                        # ← 改成您的样本ID列名
META_CELLTYPE <- "celltype"                          # ← 改成您的注释列名
META_GROUP    <- "mGFR_group"                        # ← 改成您的分组列名
META_MGFR     <- "mGFR"                              # ← 改成您的mGFR列名
META_AGE      <- "age"                               # ← 改成您的年龄列名
META_SEX      <- "sex"                               # ← 改成您的性别列名
GROUP_HIGH    <- "high"                              # ← 改成您的高组取值
GROUP_LOW     <- "low"                               # ← 改成您的低组取值
```

然后在 R 里：

```r
setwd("your_workdir")           # 切到刚才那个目录
source("HIAC_full_pipeline.R")  # 自动跑完全流程
```

跑完后所有结果在 `HIAC_output/` 目录里。

## 4. 进一步操作（可选）

跑完后 `.hiac_result` 这个对象里保存了所有内存中的结果：

```r
# 查看预测年龄
head(.hiac_result$clock_res$pred_df)

# 查看每 ct 的组间差异
.hiac_result$clock_res$test_df

# 查看 DEG
head(.hiac_result$deg_df)

# 重新画图
DimPlot(.hiac_result$obj, group.by = "celltype")
FeaturePlot(.hiac_result$obj, "aging_diff", split.by = "mGFR_group")
```

## 5. 想跳过某步？

修改顶部的 `SKIP_STEPS`：

```r
SKIP_STEPS <- c("04", "05")   # 跳过 aging-score 与 DEG, 只跑核心 03
```

## 6. 关键输出 (HIAC_output/)

```
results/
├── 01_pseudobulk.rds                          # gene × (sample×ct) 矩阵
├── 01_pseudobulk_meta.csv
├── 02_celltype_proportions.csv
├── 02_proportion_diff_test.csv                # 哪个 ct 比例差异显著
├── 03_published_clock_predictions.csv         # ★ 每 sample×ct 的 predicted age & pace
├── 03_aging_pace_group_test.csv               # ★ 每 ct mGFR 高低组 pace 差异
├── 03_global_aging_pace_per_sample.csv        # ★ 每 sample 全局 pace
├── 04_aging_score_per_sample_celltype.csv
├── 04_aging_score_group_test.csv
├── 04_seurat_with_score.rds                   # Seurat + aging scores
├── 05_DEG_mGFR_low_vs_high_all.csv
├── 05_DEG_mGFR_low_vs_high_significant.csv
└── 05_DEG_summary_per_celltype.csv

figures/
├── 02_proportions_boxplot.pdf
├── 03_aging_pace_boxplot.pdf                  # ★
├── 06_umap_aging.pdf
├── 06_violin_aging_score.pdf
├── 06_aging_pace_heatmap.pdf                  # ★
├── 06_clock_topgenes_<ct>.pdf
└── 06_DEG_volcano.pdf
```

## 7. 常见问题

**Q: 我 Seurat 列名不一样**
A: 改顶部 `META_*` 变量。

**Q: 我的 ct 名和论文不同**
A: 改顶部 `CELLTYPE_NAME_MAP` 列表，key 是论文里的 ct 名（系数 csv 中的 `celltype` 列），value 是您 Seurat 里的 ct 名。

**Q: 报错 "几乎所有基因缺失"**
A: 您 Seurat 用 Ensembl ID，论文系数用 SYMBOL（或反过来）。需统一命名后再跑。

**Q: 跑了多久没结束**
A: 6v6 数据估计 5–15 分钟（细胞总数 < 100k 时）。

**Q: 跑完想重新画图、不想重跑分析**
A: 先 `SKIP_STEPS <- c("01","02","03","04","05")`, 再 source。
