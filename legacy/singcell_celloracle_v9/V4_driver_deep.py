# ============================================================
# V4 — 放宽筛选 + 保存位移向量 + 残差余弦
#   残差余弦 = 去掉"通用朝下"成分后,TF 特异的方向一致性
#   同时存 oracle 对象,以后迭代不用再等 get_links
# ============================================================
import os, sys, numpy as np, pandas as pd, scanpy as sc, anndata as ad
from scipy.io import mmread
from scipy import sparse
import celloracle as co

np.random.seed(0)
V1  = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V1_celloracle")
OUT = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V4")
os.makedirs(OUT, exist_ok=True)
MIN_DET, N_HVG, N_TF_MAX, N_PROP, ALPHA = 0.05, 4000, 120, 3, 10
NAIVE_PAT = "aive"

f = {}
for x in os.listdir(V1):
    p = os.path.join(V1, x)
    if x.endswith(".mtx"): f["mtx"] = p
    elif "gene" in x:      f["genes"] = p
    elif "cell" in x:      f["cells"] = p
    elif "meta" in x:      f["meta"] = p
X  = sparse.csr_matrix(mmread(f["mtx"]))
gn = [l.strip() for l in open(f["genes"])]
cn = [l.strip() for l in open(f["cells"])]
if X.shape[0] == len(gn): X = X.T.tocsr()
meta = pd.read_csv(f["meta"], index_col=0).loc[cn]
def pick(c_, w):
    for c in c_:
        if c in meta.columns: return c
    sys.exit(f"缺{w}: {list(meta.columns)}")
cD = pick(["donor","sample",".donor","orig.ident","Donor"], "供者列")
cG = pick(["group","Group","grp","mGFR_group"], "分组列")
cL = pick(["subset","stratum","naive_memory","nm","celltype","label",
           "predicted.id",".lab","cluster"], "标签列")

adata = ad.AnnData(X.astype(np.float32), obs=meta.copy(),
                   var=pd.DataFrame(index=gn))
adata.obs["group"] = adata.obs[cG].astype(str)
adata.obs["stratum"] = np.where(adata.obs[cL].astype(str)
    .str.contains(NAIVE_PAT, case=False, na=False), "naive", "memory")
adata.layers["raw_count"] = adata.X.copy()
sc.pp.filter_genes(adata, min_counts=1)
det0 = pd.Series(np.asarray((adata.layers["raw_count"] > 0).mean(axis=0)).ravel(),
                 index=adata.var_names)
sc.pp.normalize_per_cell(adata, key_n_counts="n_counts_all")
flt = sc.pp.filter_genes_dispersion(adata.X, flavor="cell_ranger",
                                    n_top_genes=N_HVG, log=False)
adata = adata[:, flt.gene_subset].copy()
sc.pp.log1p(adata); sc.pp.scale(adata)
sc.tl.pca(adata, svd_solver="arpack")
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30); sc.tl.umap(adata)
adata.X = adata.layers["raw_count"].copy()
sc.pp.normalize_per_cell(adata); adata.raw = adata
adata.layers["imputed_count"] = adata.X.copy()
print(f"[预处理] {adata.shape}", flush=True)

oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata=adata, cluster_column_name="stratum",
                                   embedding_name="X_umap")
oracle.import_TF_data(TF_info_matrix=co.data.load_human_promoter_base_GRN())
oracle.perform_PCA()
nc = min(50, oracle.pca.explained_variance_ratio_.shape[0])
k  = int(0.025 * oracle.adata.shape[0])
oracle.knn_imputation(n_pca_dims=nc, k=k, balanced=True, b_sight=k*8,
                      b_maxl=k*4, n_jobs=4)
print("[GRN] get_links ...", flush=True)
links = oracle.get_links(cluster_name_for_GRN_unit="stratum", alpha=ALPHA,
                         verbose_level=0)
links.filter_links(p=0.001, weight="coef_abs", threshold_number=None)
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=ALPHA, use_cluster_specific_TFdict=True)
oracle.to_hdf5(os.path.join(OUT, "oracle_fitted.celloracle.oracle"))
links.to_hdf5(os.path.join(OUT, "links.celloracle.links"))
print("[GRN] 拟合完成并已保存", flush=True)

deg = {}
for cl, df in links.filtered_links.items():
    for s, n in df["source"].value_counts().items():
        deg[s] = deg.get(s, 0) + int(n)

G   = list(oracle.adata.var_names)
imp = oracle.adata.layers["imputed_count"]
imp = np.asarray(imp.todense()) if sparse.issparse(imp) else np.asarray(imp)
nai = (oracle.adata.obs["stratum"] == "naive").values
hi  = nai & (oracle.adata.obs["group"].values == "HIGH")
lo  = nai & (oracle.adata.obs["group"].values != "HIGH")
obs = imp[lo].mean(axis=0) - imp[hi].mean(axis=0)
print(f"[观测] naive HIGH {hi.sum()} / LOW {lo.sum()} 细胞", flush=True)

cand = [g for g in G if g in deg and det0.get(g, 0) >= MIN_DET]
cand = sorted(cand, key=lambda g: -deg[g])[:N_TF_MAX]
print(f"[候选] {len(cand)} 个 TF;BACH2 在内: {'BACH2' in cand}", flush=True)

SIM, keep, rows = [], [], []
for i, g in enumerate(cand, 1):
    try:
        oracle.simulate_shift(perturb_condition={g: 0.0},
                              n_propagation=N_PROP, ignore_warning=True)
        d = oracle.adata.layers["delta_X"]
        d = np.asarray(d.todense()) if sparse.issparse(d) else np.asarray(d)
        s = d[nai].mean(axis=0)
        SIM.append(s); keep.append(g)
        j = G.index(g)
        rows.append(dict(TF=g, out_degree=deg[g], detect=float(det0[g]),
            obs_log2FC=float(np.log2((imp[lo][:,j].mean()+1e-3) /
                                     (imp[hi][:,j].mean()+1e-3))),
            sim_norm=float(np.linalg.norm(s))))
    except Exception as e:
        print(f"  [跳过] {g}: {type(e).__name__}", flush=True)
    if i % 10 == 0: print(f"  {i}/{len(cand)}", flush=True)

S = np.vstack(SIM)                      # TF x gene
np.savez_compressed(os.path.join(OUT, "sim_delta.npz"),
                    S=S, genes=np.array(G), tfs=np.array(keep), obs=obs)
R = pd.DataFrame(rows)

def cs(a, b):
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    return float(a @ b / (na*nb)) if na > 0 and nb > 0 else np.nan
R["cosine"] = [cs(S[i], obs) for i in range(len(keep))]

# 残差:减掉所有 TF 模拟位移的均值方向（"通用朝下"成分）
m  = S.mean(axis=0); mu = m / np.linalg.norm(m)
ob_r = obs - (obs @ mu) * mu
S_r  = S - np.outer(S @ mu, mu)
R["cosine_resid"] = [cs(S_r[i], ob_r) for i in range(len(keep))]
R["abs_resid"] = R["cosine_resid"].abs()
R = R.sort_values("abs_resid", ascending=False).reset_index(drop=True)
R.to_csv(os.path.join(OUT, "V4_driver_screen.csv"), index=False)

print("\n" + "="*104, flush=True)
print(f"{'TF':<12}{'出度':>6}{'检出':>7}{'自身log2FC':>12}{'幅度':>9}"
      f"{'余弦':>8}{'残差余弦':>10}", flush=True)
print("-"*104, flush=True)
for _, r in R.head(30).iterrows():
    print(f"{r['TF']:<12}{int(r['out_degree']):>6}{r['detect']:>7.3f}"
          f"{r['obs_log2FC']:>+12.3f}{r['sim_norm']:>9.4f}"
          f"{r['cosine']:>+8.3f}{r['cosine_resid']:>+10.3f}", flush=True)
print(f"\n原余弦 中位 {R['cosine'].median():+.3f}  "
      f"残差余弦 中位 {R['cosine_resid'].median():+.3f}  "
      f"97.5% {R['cosine_resid'].quantile(.975):+.3f}", flush=True)

# 前 8 名各自推动哪些基因,与观测变化最大的 50 个基因重叠多少
top50 = set(np.array(G)[np.argsort(-np.abs(obs))[:50]])
print("\n" + "="*104, flush=True)
for _, r in R.head(8).iterrows():
    i = keep.index(r["TF"]); s = S[i]
    idx = np.argsort(-np.abs(s))[:20]
    mv  = [G[j] for j in idx]
    ov  = sorted(set(mv) & top50)
    print(f"\n{r['TF']}（残差余弦 {r['cosine_resid']:+.3f}）推动最大的 20 个基因:",
          flush=True)
    print("  " + ", ".join(f"{G[j]}{'+' if s[j]>0 else '-'}" for j in idx),
          flush=True)
    print(f"  与观测前 50 重叠 {len(ov)}/20: {', '.join(ov) if ov else '无'}",
          flush=True)
print(f"\n写入 {OUT}", flush=True)
