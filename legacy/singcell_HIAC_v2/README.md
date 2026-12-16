# HIAC v2 — Human Immune Aging in CKD

12 例老年人 PBMC scRNA-seq (6 HIGH vs 6 LOW mGFR) + 3v3 paired scATAC-seq, 跨多方法量化 CKD 相关免疫衰老.

## 目录结构

```
HIAC_v2/
├── 00_config.R              全局路径/调色板/工具函数
├── run_all.R                主串联 (run_part(i) 单跑某 part)
│
├── Part 1: scRNA 标准分析
│   ├── 01_overview_umap.R   UMAP + 注释展示
│   ├── 02_composition.R     HIGH vs LOW 细胞比例
│   ├── 03_DEG_MAST.R        MAST DEG (age/sex 协变量)
│   ├── 04_pathway_enrich.R  MSigDB Hallmark/Reactome/GO
│   └── 05_TF_decoupleR.R    decoupleR + CollecTRI
│
├── Part 2: Aging clocks (6 套独立 metric)
│   ├── 10_clock_Ping.R          Ping 2026 ElasticNet
│   ├── 11_clock_Meyer.R         Meyer 2024 stochastic
│   ├── 12_clock_Tarkhov.R       Tarkhov 2024 RNA
│   ├── 13_clock_scImmuAging.R   Sun 2025 LASSO (pseudobulk)
│   ├── 14_signature_senescence.R  SenMayo / Hallmark / SASP
│   └── 15_clock_benchmark.R     6 metric × ct 收敛矩阵
│
├── Part 3: 核心 ct 深度
│   ├── 20_core_ct_identify.R    自动选 top ct
│   ├── 21_TnCD8_subcluster.R    多分辨率 FindClusters
│   ├── 22_TnCD8_pseudotime.R    Slingshot
│   ├── 23_TnCD8_fate.R          stem vs effector module
│   └── 24_TnCD8_DEG.R           within-ct group 比较
│
├── Part 4: 细胞通讯
│   └── 30_cellchat.R            CellChat per-group + LR diff
│
├── Part 5: scATAC integration
│   ├── 40_atac_qc.R             Signac QC
│   ├── 41_atac_normalize.R      TF-IDF + LSI
│   ├── 42_atac_integration.R    Harmony 6 sample
│   ├── 43_atac_label_transfer.R 从 scRNA 注释迁移
│   ├── 44_atac_DAR.R            differential accessible regions
│   ├── 45_atac_motif.R          chromVAR motif activity
│   ├── 46_atac_footprint.R      AP-1 family footprinting
│   ├── 47_atac_RNA_pseudobulk.R per-donor multi-omics
│   └── 48_atac_LinkPeaks.R      peak-gene linkage
│
├── Part 5b: scATAC 扩展 ⭐ 新 (强化 F6, 只做下游不重算上游)
│   ├── 00_atac_config.R         共享头: 定位 Part5 处理后对象 + motif/donor 工具
│   ├── 50_atac_chromVAR_donorlevel.R  donor 级统计 (修 F6B 伪重复) + lmer
│   ├── 51_atac_motif_volcano.R  全 JASPAR motif 火山 (TCF7/LEF1 无偏 top hit)
│   ├── 52_atac_DAR_annotate.R   全基因组 DAR + 最近基因注释 + GO
│   ├── 53_atac_RNA_concordance.R per-donor RNA 表达 vs ATAC gene activity
│   └── 54_atac_footprint_quant.R footprint flanking 定量 + 与 chromVAR 自洽核对
│
└── Part 6: 论文图
    ├── 90_F1_overview.R
    ├── 91_F2_clock.R
    ├── 92_F3_TnCD8.R
    ├── 93_F4_mechanism.R
    ├── 94_F5_ATAC.R          ⭐ 新 (scATAC 证据)
    ├── 95_F6_robustness.R
    └── 96_F7_ATAC_extended.R ⭐ 新 (Part 5b 拼装补充图)
```

## 输出位置 (服务器)

```
~/brain/HIAC_v2_output/
├── 01_scRNA/      Part 1 输出
├── 02_clock/      Part 2 输出
├── 03_core_ct/    Part 3 输出
├── 04_cellchat/   Part 4 输出
├── 05_scATAC/     Part 5 输出
└── figures/       Part 6 论文图
```

## 跑法

```r
# 全套
source("~/brain/HIAC_v2/run_all.R"); run_all()

# 单 part
source("~/brain/HIAC_v2/run_all.R"); run_part(1)   # scRNA 标准
source("~/brain/HIAC_v2/run_all.R"); run_part(2)   # aging clock
source("~/brain/HIAC_v2/run_all.R"); run_part(5)   # scATAC
source("~/brain/HIAC_v2/run_all.R"); run_part("5b_scATAC_extended")  # 扩展
```

## 数据前提

- `~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds`: 已注释 Seurat (29 ct, mGFR/age/sex/BMI 在 meta)
- `~/brain/scATAC/{SAMPLE}/`: scATAC sample 的 Cell Ranger ATAC 输出
  - 必须有: `fragments.tsv.gz`, `singlecell.csv` (或 `per_barcode_metrics.csv`)
  - 跑 Part 5 前修改 `00_config.R` 里的 `ATAC_FRAGMENTS` 路径

## Part 5b 扩展 — 跑前须知

Part 5b 是**下游扩展**, 不重算 LSI/Harmony/chromVAR. 跑前确认:

1. **Part 5 已落盘处理后对象**: 一个带 `predicted.id`(29 ct 标签迁移)、
   `group`(HIGH/LOW)、`donor`、`chromvar` assay、`Motifs`、`Links`、
   gene activity assay 的 Signac 对象。把实际文件名填进
   `00_atac_config.R` 的 `ATAC_OBJ_PATH`。
2. **donor 映射 (53 需要)**: ATAC 用 `nh###_C`、RNA 用 `HIGH#/LOW#`,
   二者编号不同。在 `05_scATAC/atac2rna_donor.csv` 放一张
   `donor_atac, donor_rna, group` 映射表; 缺表则 53 退化为只落盘均值。
3. **可选依赖**: `lme4`+`lmerTest`(donor 混合模型)、`clusterProfiler`+
   `org.Hs.eg.db`(DAR GO)、`BSgenome.Hsapiens.UCSC.hg38`(footprint)。
   缺哪个对应步骤自动跳过并提示。

### 这一轮新增解决的问题

- **F6B 伪重复**: 原 p 值是 cell-level(几千细胞→p 被人为压低)。
  `50` 给 donor-mean 检验 + `lmer(z~group+(1|donor))`, 有效 n = donor 数。
- **hand-pick 5 个 TF**: `51` 对全部 JASPAR motif 做无偏火山, 让 TCF7/LEF1
  作为 top hit 自己浮出来。
- **只有 motif、没有区域**: `52` 全基因组 DAR + 注释 + GO。
- **单组学**: `53` per-donor RNA↔ATAC 一致性。
- **F6F footprint 方向疑似与 chromVAR 冲突**: `54` 归一后量化 flanking
  accessibility, 自动核对方向是否自洽。
