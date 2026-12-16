#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ============================================================
# V2d — 把 GRN 拟合当随机估计量，对它求平均
#
# 背景：celloracle 的 get_links 用 bagging ridge + bootstrap，网络本身随机。
# 三次同参数运行的 BACH2 KO score：-0.0003 / +0.000628 / -0.000275（符号两次翻转），
# 而 LEF1（+0.000713 / +0.000755，差 6%）和 ZEB1（差 3%）稳定。
# 所以要问的是：BACH2 的效应在重复拟合下的分布，是否稳定地偏离零。
#
# 判读（跑前定好，不改）
#   BACH2 符号一致 >=18/20 且 |mean|/sd > 2  -> 效应真实，可进正文
#   否则                                      -> 噪声，这条线彻底收尾
#   LEF1 作为参照：它的分布若也跨零，说明这台模拟整体分辨不了这个量级，
#   那就把结论写成"方法分辨率不足"，而不是"BACH2 阴性"。
# ============================================================
import os, sys, warnings
import numpy as np, pandas as pd, scipy.io
warnings.filterwarnings("ignore")

IN_DIR  = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V1_celloracle")
OUT_DIR = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V2_celloracle")
os.makedirs(OUT_DIR, exist_ok=True)
BATCH_USE, N_PROP, ALPHA = "Shallow", 3, 10
N_REFIT = 20
TESTS = [("BACH2", 0.0, "KO"), ("BACH2", None, "OE"), ("LEF1", 0.0, "KO"),
         ("ZEB1", 0.0, "KO")]          # ZEB1 = 稳定性上限参照

STEM = ["TCF7","LEF1","SELL","CCR7","IL7R","CD27","CD28","FOXO1","MYB","SATB1",
        "BACH2","NOSIP","ACTN1","TXK","MAL","LRRN3","PASK","S1PR1","BCL2","FOXP1"]
TERM = ["PRDM1","TBX21","ZEB2","KLRG1","GZMB","GZMH","GNLY","PRF1","NKG7","FGFBP2",
        "CX3CR1","KLRD1","EOMES","GZMA","CCL4","CCL5","ADGRG1","TIGIT","LAG3","ID2"]
def say(*a): print(*a, flush=True)

say("\n>>> V2d 重复拟合 GRN，看 BACH2 效应的分布 <<<")
np.random.seed(0)
import scanpy as sc, anndata as ad
X = scipy.io.mmread(os.path.join(IN_DIR,"cd8_counts.mtx")).T.tocsr()
genes = pd.read_csv(os.path.join(IN_DIR,"cd8_genes.txt"),header=None)[0].astype(str).values
cells = pd.read_csv(os.path.join(IN_DIR,"cd8_cells.txt"),header=None)[0].astype(str).values
meta  = pd.read_csv(os.path.join(IN_DIR,"cd8_meta.csv")); meta["cell"]=meta["cell"].astype(str)
adata = ad.AnnData(X=X, obs=meta.set_index("cell").loc[cells].copy(),
                   var=pd.DataFrame(index=genes))
adata.var_names_make_unique(); adata.X = adata.X.astype(np.float32)
adata = adata[adata.obs["batch"].astype(str)==BATCH_USE].copy()
sc.pp.filter_genes(adata, min_counts=1)
sc.pp.normalize_per_cell(adata, key_n_counts="n_counts_all")
filt = sc.pp.filter_genes_dispersion(adata.X, flavor="cell_ranger", n_top_genes=3000, log=False)
hvg  = set(adata.var_names[filt.gene_subset])
force= (set(STEM)|set(TERM)) & set(adata.var_names)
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
nc = int(np.clip(int(np.searchsorted(np.cumsum(ev),0.70)+1), 10, min(50,len(ev))))
k  = max(int(0.025*oracle.adata.n_obs), 10)
oracle.knn_imputation(n_pca_dims=nc, k=k, balanced=True, b_sight=k*8, b_maxl=k*4, n_jobs=4)
# 填补只做一次：它是确定性的（PCA + kNN），随机性只在 get_links 里
nai = (oracle.adata.obs["cluster"].astype(str)=="CD8_naive").values
imp = oracle.adata.to_df(layer="imputed_count")
OE_VAL = float(np.percentile(imp["BACH2"].values, 99))
say("    naive 读数细胞 %d；BACH2 过表达用值（99 分位）= %.4f" % (nai.sum(), OE_VAL))

def mod_delta(delta, perturbed):
    out=[]
    for mod in (STEM, TERM):
        g=[x for x in mod if x in delta.columns and x!=perturbed]
        out.append(float(delta.loc[nai,g].values.mean()) if g else np.nan)
    return out[0], out[1]

rows=[]
for it in range(N_REFIT):
    np.random.seed(1000+it)                 # 每轮一个不同的 bootstrap 流
    links = oracle.get_links(cluster_name_for_GRN_unit="cluster", alpha=ALPHA,
                             verbose_level=0, n_jobs=4)
    links.filter_links(p=0.001, weight="coef_abs", threshold_number=None)
    oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
    oracle.fit_GRN_for_simulation(alpha=ALPHA, use_cluster_specific_TFdict=True)
    ne = sum(len(d) for d in links.filtered_links.values())
    rec = {"refit": it, "n_edges": ne}
    for gene, val, tag in TESTS:
        v = OE_VAL if val is None else val
        if gene not in set(map(str, oracle.active_regulatory_genes)):
            rec["%s_%s" % (gene, tag)] = np.nan; continue
        oracle.simulate_shift(perturb_condition={gene: float(v)}, n_propagation=N_PROP)
        d = (oracle.adata.to_df(layer="simulated_count")
             - oracle.adata.to_df(layer="imputed_count"))
        ds, dt = mod_delta(d, gene)
        rec["%s_%s" % (gene, tag)] = dt - ds
    rows.append(rec)
    say("  refit %2d/%d  边 %6d | " % (it+1, N_REFIT, ne)
        + "  ".join("%s_%s %+.6f" % (g,t,rec["%s_%s"%(g,t)]) for g,_,t in TESTS))

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT_DIR, "V2d_refit_variance.csv"), index=False)

say("\n" + "="*78)
say("判读（跑前定好的）")
say("="*78)
say("  %-12s %12s %12s %9s %10s %9s" % ("扰动","均值","标准差","|均值|/sd","符号一致","95%CI 跨零"))
verdict={}
for g,_,t in TESTS:
    k2="%s_%s"%(g,t); v=df[k2].dropna().values
    if len(v)<5: say("  %-12s 可用轮次不足"%k2); continue
    m,s=float(np.mean(v)),float(np.std(v,ddof=1))
    same=max(np.mean(v>0),np.mean(v<0))
    lo,hi=m-1.96*s/np.sqrt(len(v)), m+1.96*s/np.sqrt(len(v))
    verdict[k2]=dict(mean=m,sd=s,ratio=abs(m)/s if s>0 else np.inf,
                     same=same,cross=(lo<0<hi))
    say("  %-12s %+12.6f %12.6f %9.2f %9.0f%% %9s"
        % (k2,m,s,abs(m)/s if s>0 else 9.99,100*same,"是" if lo<0<hi else "否"))
say("\n  （95% CI 用 %d 次重拟合的标准误；跨零 = 平均效应与零不可区分）" % N_REFIT)

b=verdict.get("BACH2_KO"); l=verdict.get("LEF1_KO")
say("")
if l and (l["same"]<0.9 or l["cross"]):
    say("  >>> LEF1 的分布也跨零 / 符号不稳 —— 这台模拟在这个量级上整体没有分辨率。")
    say("      结论写成『方法分辨率不足』，不是『BACH2 阴性』。虚拟扰动不进正文。")
elif b and b["same"]>=0.9 and b["ratio"]>2 and not b["cross"]:
    say("  >>> BACH2 符号一致 %.0f%%、|均值|/sd = %.2f、CI 不跨零 —— 效应真实。"
        % (100*b["same"], b["ratio"]))
    say("      可以进正文，作为一致性证据（仍不是特异性驱动因子的证据）。")
else:
    say("  >>> LEF1 稳定而 BACH2 不稳（符号一致 %.0f%%，|均值|/sd = %.2f）——"
        % (100*b["same"], b["ratio"]) if b else "  >>> BACH2 不稳 ——")
    say("      BACH2 的效应小于网络拟合自身的波动。这条线收尾，不进正文。")
    say("      但『模拟能分辨 LEF1、分辨不了 BACH2』本身可以作为方法学限制写一句。")
say("\n写入 %s/V2d_refit_variance.csv" % OUT_DIR)
