#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ============================================================
# V2c — GRN 边置换检验：BACH2 的具体靶基因重要吗？
#
# V2b 之后发现：镜像对照、按供者的剂量-反应、7/7 同号，全都是线性传播的
# 算术后果（delta_input = 目标值 - 当前值，delta_out 线性于它），没有判别力。
# 经验 P（与匹配对照比）三种算法都是 0.27-0.33，不过线。
#
# 唯一还能问的问题：把 BACH2 那一行的系数在靶基因之间随机打乱——出度不变、
# 系数数值集合不变，只改"打给谁"——真实网络的 stem 效应是否超过置换零分布？
#   超过 -> BACH2 的靶基因确实富集在 stem 模块，不是网络形状的副产品
#   不超过 -> 效应只反映 BACH2 的连接度和表达量，撤
#
# 内置对照：对 LEF1（V2b 里唯一真正起作用的阳性对照）做同样的置换。
#   LEF1 过而 BACH2 不过 -> 检验有判别力，BACH2 是真不行
#   两个都不过 -> 检验没判别力，整个结果不可用
#   ZEB1（超过 BACH2 的那个对照）一起跑，作参照
#
# 判读（跑前定好，不改）：BACH2 的置换 P < 0.05 且 LEF1 也 < 0.05 -> BACH2
# 的靶基因有特异性，可以进正文作为一致性证据。其余情况 -> 不进正文。
# ============================================================
import os, sys, warnings
import numpy as np
import pandas as pd
import scipy.io
warnings.filterwarnings("ignore")

IN_DIR  = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V1_celloracle")
OUT_DIR = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V2_celloracle")
os.makedirs(OUT_DIR, exist_ok=True)
BATCH_USE, N_PROP, ALPHA, NPERM, SEED = "Shallow", 3, 10, 200, 1
TEST_GENES = ["BACH2", "LEF1", "ZEB1"]
np.random.seed(SEED); rng = np.random.default_rng(SEED)

STEM = ["TCF7","LEF1","SELL","CCR7","IL7R","CD27","CD28","FOXO1","MYB","SATB1",
        "BACH2","NOSIP","ACTN1","TXK","MAL","LRRN3","PASK","S1PR1","BCL2","FOXP1"]
TERM = ["PRDM1","TBX21","ZEB2","KLRG1","GZMB","GZMH","GNLY","PRF1","NKG7","FGFBP2",
        "CX3CR1","KLRD1","EOMES","GZMA","CCL4","CCL5","ADGRG1","TIGIT","LAG3","ID2"]
def say(*a): print(*a, flush=True)

# ---------- 与 V2b 完全相同的前处理 ----------
say("\n>>> V2c GRN 边置换检验 <<<")
import scanpy as sc, anndata as ad
X = scipy.io.mmread(os.path.join(IN_DIR, "cd8_counts.mtx")).T.tocsr()
genes = pd.read_csv(os.path.join(IN_DIR,"cd8_genes.txt"),header=None)[0].astype(str).values
cells = pd.read_csv(os.path.join(IN_DIR,"cd8_cells.txt"),header=None)[0].astype(str).values
meta  = pd.read_csv(os.path.join(IN_DIR,"cd8_meta.csv")); meta["cell"]=meta["cell"].astype(str)
meta  = meta.set_index("cell").loc[cells]
adata = ad.AnnData(X=X, obs=meta.copy(), var=pd.DataFrame(index=genes))
adata.var_names_make_unique()
adata.X = adata.X.astype(np.float32)
adata = adata[adata.obs["batch"].astype(str)==BATCH_USE].copy()
sc.pp.filter_genes(adata, min_counts=1)
sc.pp.normalize_per_cell(adata, key_n_counts="n_counts_all")
filt = sc.pp.filter_genes_dispersion(adata.X, flavor="cell_ranger", n_top_genes=3000, log=False)
hvg  = set(adata.var_names[filt.gene_subset])
force= (set(STEM)|set(TERM)|{"BACH2","TCF7","LEF1","FOXO1","PRDM1","TBX21"}) & set(adata.var_names)
adata = adata[:, [g for g in adata.var_names if g in hvg or g in force]].copy()
sc.pp.normalize_per_cell(adata); adata.raw = adata
adata.layers["raw_count"] = adata.raw.X.copy()
sc.pp.log1p(adata); sc.pp.scale(adata)
sc.tl.pca(adata, svd_solver="arpack", n_comps=int(min(50,adata.n_obs-1,adata.n_vars-1)))
sc.pp.neighbors(adata, n_neighbors=15); sc.tl.umap(adata)
adata.X = adata.layers["raw_count"].copy()
say("    %d 细胞 x %d 基因" % adata.shape)

import celloracle as co
base_GRN = co.data.load_human_promoter_base_GRN()
oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata=adata, cluster_column_name="cluster",
                                   embedding_name="X_umap")
oracle.import_TF_data(TF_info_matrix=base_GRN)
oracle.perform_PCA()
ev = np.asarray(oracle.pca.explained_variance_ratio_)
n_comps = int(np.clip(int(np.searchsorted(np.cumsum(ev),0.70)+1), 10, min(50,len(ev))))
k = max(int(0.025*oracle.adata.n_obs), 10)
oracle.knn_imputation(n_pca_dims=n_comps, k=k, balanced=True, b_sight=k*8, b_maxl=k*4, n_jobs=4)
links = oracle.get_links(cluster_name_for_GRN_unit="cluster", alpha=ALPHA, verbose_level=0, n_jobs=4)
links.filter_links(p=0.001, weight="coef_abs", threshold_number=None)
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=ALPHA, use_cluster_specific_TFdict=True)

nai = (oracle.adata.obs["cluster"].astype(str)=="CD8_naive").values
say("    读数细胞（naive）%d / %d" % (nai.sum(), len(nai)))

# ---------- 系数矩阵 ----------
ATTR = "coef_matrix_per_cluster" if hasattr(oracle,"coef_matrix_per_cluster") else "coef_matrix"
say("    系数矩阵属性：%s" % ATTR)
CM0 = getattr(oracle, ATTR)
if not isinstance(CM0, dict): CM0 = {"_": CM0}
ORIG = {k: v.copy() for k, v in CM0.items()}
say("    cluster %d 个，矩阵 %s" % (len(ORIG), str(list(ORIG.values())[0].shape)))

def put(cm):
    setattr(oracle, ATTR, cm if len(cm) > 1 or "_" not in cm else cm["_"])

def mod_delta(delta, perturbed):
    out = []
    for mod in (STEM, TERM):
        g = [x for x in mod if x in delta.columns and x != perturbed]
        out.append(float(delta.loc[nai, g].values.mean()) if g else np.nan)
    return out[0], out[1]

def score(gene):
    oracle.simulate_shift(perturb_condition={gene: 0.0}, n_propagation=N_PROP)
    d = oracle.adata.to_df(layer="simulated_count") - oracle.adata.to_df(layer="imputed_count")
    ds, dt = mod_delta(d, gene)
    return dt - ds

def shuffled(gene, axis):
    """打乱 gene 在系数矩阵里的一行(axis=0)或一列(axis=1)。出度与系数集合不变。"""
    cm = {k: v.copy() for k, v in ORIG.items()}
    for v in cm.values():
        if axis == 0 and gene in v.index:
            a = v.loc[gene].values.copy(); rng.shuffle(a); v.loc[gene] = a
        elif axis == 1 and gene in v.columns:
            a = v[gene].values.copy(); rng.shuffle(a); v[gene] = a
    return cm

# ---------- 先确定矩阵方向：打乱哪一维才会改变结果 ----------
put(ORIG); real_b = score("BACH2")
say("\n    真实 BACH2 KO score = %+.8f" % real_b)
probe = {}
for ax in (0, 1):
    put(shuffled("BACH2", ax)); probe[ax] = score("BACH2")
    say("    打乱 axis=%d 后 score = %+.8f  （变化 %.1e）"
        % (ax, probe[ax], abs(probe[ax]-real_b)))
AX = 0 if abs(probe[0]-real_b) >= abs(probe[1]-real_b) else 1
say("    -> 用 axis=%d（%s）做置换" % (AX, "行 = 调控者→靶" if AX==0 else "列"))
if max(abs(probe[0]-real_b), abs(probe[1]-real_b)) < 1e-12:
    put(ORIG); sys.exit("两个方向打乱都不改变结果 —— 置换没生效，检验无法进行")

# ---------- 置换检验 ----------
res = {}
for g in TEST_GENES:
    put(ORIG); real = score(g)
    null = []
    for i in range(NPERM):
        put(shuffled(g, AX)); null.append(score(g))
        if (i+1) % 50 == 0: say("      %s 置换 %d/%d" % (g, i+1, NPERM))
    null = np.asarray(null)
    p = (1 + np.sum(np.abs(null) >= abs(real))) / (1 + NPERM)
    res[g] = dict(real=real, p=p, null_med=float(np.median(np.abs(null))),
                  null_max=float(np.max(np.abs(null))),
                  frac_same_sign=float(np.mean(np.sign(null) == np.sign(real))))
    say("\n  %-6s 真实 %+.8f | 置换 |score| 中位 %.8f 最大 %.8f | P = %.4f | 同号比例 %.2f"
        % (g, real, res[g]["null_med"], res[g]["null_max"], p, res[g]["frac_same_sign"]))
put(ORIG)

pd.DataFrame(res).T.to_csv(os.path.join(OUT_DIR, "V2c_permutation.csv"))
say("\n" + "="*72)
say("判读（跑前定好的）")
say("="*72)
say("  置换 P 的下限 = 1/(1+%d) = %.4f" % (NPERM, 1/(1+NPERM)))
lp, bp = res.get("LEF1",{}).get("p",1), res.get("BACH2",{}).get("p",1)
say("\n  LEF1  (检验有没有判别力) P = %.4f  -> %s" % (lp, "有" if lp<0.05 else "**没有**"))
say("  BACH2                    P = %.4f  -> %s" % (bp, "特异" if bp<0.05 else "**不特异**"))
if "ZEB1" in res: say("  ZEB1  (V2b 里超过 BACH2 的对照) P = %.4f" % res["ZEB1"]["p"])
say("")
if lp < 0.05 and bp < 0.05:
    say("  >>> 两个都过：BACH2 的靶基因确实富集在 stem 模块，不是网络形状的副产品。")
    say("      可以进正文，作为一致性证据（不是特异性驱动因子的证据）。")
elif lp < 0.05 and bp >= 0.05:
    say("  >>> 检验有判别力而 BACH2 不过：效应只反映连接度和表达量。不进正文。")
else:
    say("  >>> LEF1 也不过：这台检验没有判别力，整个置换结果不可用，按 V2b 的结论收尾。")
say("\n写入 %s/V2c_permutation.csv" % OUT_DIR)
