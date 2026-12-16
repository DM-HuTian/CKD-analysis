#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ============================================================
# V2e — 方差源在 PCA/填补，不在 GRN 拟合
#
# V2d 的发现：20 轮里前 7 轮逐位相同（边数 91338，score 到小数第 6 位相同），
# 说明 get_links 在给定填补数据下是确定的。我原来归因于 bagging bootstrap，错了。
# 而历史三次运行的边数不同（V2b 91354 / V2d 91338），说明输入数据本身在变。
# 嫌疑：oracle.perform_PCA() 用 sklearn randomized SVD，默认不设 random_state。
#
# 本脚本把 seed + perform_PCA + knn_imputation 全放进循环，让方差源正确暴露。
#
# 判读（跑前定好，不改）
#   若各轮仍然逐位相同 -> 整条流水线是确定的，历史差异来自我三个脚本之间
#     的细微不同（基因集/seed 位置）。那么结论是"结果对无关紧要的预处理选择敏感"。
#   若各轮不同：BACH2 符号一致 >=18/20 且 |mean|/sd > 2 且 CI 不跨零 -> 效应真实
#   否则 -> 噪声，收尾
#   LEF1 / ZEB1 作为稳定性参照。
# ============================================================
import os, warnings
import numpy as np, pandas as pd, scipy.io
warnings.filterwarnings("ignore")
IN_DIR  = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V1_celloracle")
OUT_DIR = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V2_celloracle")
os.makedirs(OUT_DIR, exist_ok=True)
BATCH_USE, N_PROP, ALPHA, N_ITER = "Shallow", 3, 10, 20
STEM = ["TCF7","LEF1","SELL","CCR7","IL7R","CD27","CD28","FOXO1","MYB","SATB1",
        "BACH2","NOSIP","ACTN1","TXK","MAL","LRRN3","PASK","S1PR1","BCL2","FOXP1"]
TERM = ["PRDM1","TBX21","ZEB2","KLRG1","GZMB","GZMH","GNLY","PRF1","NKG7","FGFBP2",
        "CX3CR1","KLRD1","EOMES","GZMA","CCL4","CCL5","ADGRG1","TIGIT","LAG3","ID2"]
def say(*a): print(*a, flush=True)

say("\n>>> V2e 全流水线方差（PCA + 填补 + GRN 每轮重做）<<<")
import scanpy as sc, anndata as ad, celloracle as co
X = scipy.io.mmread(os.path.join(IN_DIR,"cd8_counts.mtx")).T.tocsr()
genes = pd.read_csv(os.path.join(IN_DIR,"cd8_genes.txt"),header=None)[0].astype(str).values
cells = pd.read_csv(os.path.join(IN_DIR,"cd8_cells.txt"),header=None)[0].astype(str).values
meta  = pd.read_csv(os.path.join(IN_DIR,"cd8_meta.csv")); meta["cell"]=meta["cell"].astype(str)
A0 = ad.AnnData(X=X, obs=meta.set_index("cell").loc[cells].copy(),
                var=pd.DataFrame(index=genes))
A0.var_names_make_unique(); A0.X = A0.X.astype(np.float32)
A0 = A0[A0.obs["batch"].astype(str)==BATCH_USE].copy()
sc.pp.filter_genes(A0, min_counts=1)
sc.pp.normalize_per_cell(A0, key_n_counts="n_counts_all")
filt = sc.pp.filter_genes_dispersion(A0.X, flavor="cell_ranger", n_top_genes=3000, log=False)
hvg = set(A0.var_names[filt.gene_subset]); force=(set(STEM)|set(TERM)) & set(A0.var_names)
A0 = A0[:, [g for g in A0.var_names if g in hvg or g in force]].copy()
sc.pp.normalize_per_cell(A0); A0.raw = A0
A0.layers["raw_count"] = A0.raw.X.copy()
sc.pp.log1p(A0); sc.pp.scale(A0)
sc.tl.pca(A0, svd_solver="arpack", n_comps=int(min(50,A0.n_obs-1,A0.n_vars-1)))
sc.pp.neighbors(A0, n_neighbors=15); sc.tl.umap(A0)
A0.X = A0.layers["raw_count"].copy()
say("    %d 细胞 x %d 基因" % A0.shape)
base_GRN = co.data.load_human_promoter_base_GRN()
nai = (A0.obs["cluster"].astype(str)=="CD8_naive").values
say("    naive 读数细胞 %d" % nai.sum())

def mod_delta(delta, perturbed):
    out=[]
    for mod in (STEM, TERM):
        g=[x for x in mod if x in delta.columns and x!=perturbed]
        out.append(float(delta.loc[nai,g].values.mean()) if g else np.nan)
    return out[0], out[1]

rows=[]
for it in range(N_ITER):
    np.random.seed(2000+it)                      # 每轮一个独立的随机流
    orc = co.Oracle()
    orc.import_anndata_as_raw_count(adata=A0.copy(), cluster_column_name="cluster",
                                    embedding_name="X_umap")
    orc.import_TF_data(TF_info_matrix=base_GRN)
    orc.perform_PCA()                            # <- 真正的随机源在这里
    ev = np.asarray(orc.pca.explained_variance_ratio_)
    nc = int(np.clip(int(np.searchsorted(np.cumsum(ev),0.70)+1), 10, min(50,len(ev))))
    k  = max(int(0.025*orc.adata.n_obs), 10)
    orc.knn_imputation(n_pca_dims=nc, k=k, balanced=True, b_sight=k*8, b_maxl=k*4, n_jobs=4)
    lk = orc.get_links(cluster_name_for_GRN_unit="cluster", alpha=ALPHA,
                       verbose_level=0, n_jobs=4)
    lk.filter_links(p=0.001, weight="coef_abs", threshold_number=None)
    orc.get_cluster_specific_TFdict_from_Links(links_object=lk)
    orc.fit_GRN_for_simulation(alpha=ALPHA, use_cluster_specific_TFdict=True)
    imp = orc.adata.to_df(layer="imputed_count")
    oe_val = float(np.percentile(imp["BACH2"].values, 99))
    reg = set(map(str, orc.active_regulatory_genes))
    rec = {"iter": it, "n_pc": nc, "n_edges": sum(len(d) for d in lk.filtered_links.values()),
           "ev1": float(ev[0]), "oe_val": oe_val,
           "bach2_imp_mean": float(imp["BACH2"].mean())}
    for gene, val, tag in [("BACH2",0.0,"KO"),("BACH2",oe_val,"OE"),
                           ("LEF1",0.0,"KO"),("ZEB1",0.0,"KO")]:
        if gene not in reg: rec["%s_%s"%(gene,tag)]=np.nan; continue
        orc.simulate_shift(perturb_condition={gene: float(val)}, n_propagation=N_PROP)
        d = orc.adata.to_df(layer="simulated_count") - orc.adata.to_df(layer="imputed_count")
        ds, dt = mod_delta(d, gene)
        rec["%s_%s"%(gene,tag)] = dt - ds
    rows.append(rec)
    say("  iter %2d/%d  PC %2d  边 %6d  ev1 %.5f  B2填补均值 %.5f | "
        % (it+1, N_ITER, nc, rec["n_edges"], rec["ev1"], rec["bach2_imp_mean"])
        + "  ".join("%s %+.6f" % (kk, rec[kk]) for kk in
                    ["BACH2_KO","BACH2_OE","LEF1_KO","ZEB1_KO"]))
    del orc

df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT_DIR,"V2e_pipeline_variance.csv"), index=False)
say("\n" + "="*80)
say("判读（跑前定好的）")
say("="*80)
nd = df["n_edges"].nunique()
say("  各轮边数的不同取值数：%d / %d" % (nd, len(df)))
if nd == 1 and df["BACH2_KO"].nunique() == 1:
    say("  >>> 整条流水线是确定的。历史三次的差异来自我三个脚本之间的细微不同")
    say("      （基因集、np.random.seed 的位置），不是统计波动。")
    say("      结论：结果对无关紧要的预处理选择敏感 —— 同样不能进正文。")
else:
    say("  %-12s %12s %12s %9s %10s %9s" % ("扰动","均值","标准差","|均值|/sd","符号一致","CI跨零"))
    V={}
    for kk in ["BACH2_KO","BACH2_OE","LEF1_KO","ZEB1_KO"]:
        v=df[kk].dropna().values
        if len(v)<5: continue
        m,s=float(np.mean(v)),float(np.std(v,ddof=1))
        same=max(np.mean(v>0),np.mean(v<0))
        se=s/np.sqrt(len(v)); cross=(m-1.96*se)<0<(m+1.96*se)
        V[kk]=dict(m=m,s=s,r=abs(m)/s if s>0 else 9.99,same=same,cross=cross)
        say("  %-12s %+12.6f %12.6f %9.2f %9.0f%% %9s"
            % (kk,m,s,V[kk]["r"],100*same,"是" if cross else "否"))
    b,l=V.get("BACH2_KO"),V.get("LEF1_KO")
    say("")
    if l and (l["same"]<0.9 or l["cross"]):
        say("  >>> LEF1 也不稳 —— 这台模拟在 1e-4 量级整体没有分辨率。")
        say("      写成『方法分辨率不足』，不是 BACH2 阴性。不进正文。")
    elif b and b["same"]>=0.9 and b["r"]>2 and not b["cross"]:
        say("  >>> BACH2 符号一致 %.0f%%、|均值|/sd %.2f、CI 不跨零 —— 效应真实，可进正文。"
            % (100*b["same"], b["r"]))
    else:
        say("  >>> LEF1 稳而 BACH2 不稳 —— BACH2 的效应小于流水线自身波动。不进正文。")
say("\n写入 %s/V2e_pipeline_variance.csv" % OUT_DIR)
