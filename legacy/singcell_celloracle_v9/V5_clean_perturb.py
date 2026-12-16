# ============================================================
# V5 — 洗干净的空间里重跑虚拟扰动 + 完整标签置换对照
#
# 为什么这次不一样
#   ① 基因空间剔掉核糖体/线粒体/IEG —— 观测向量已验证干净(0/50 技术基因)
#   ② 只用 8 个深度平衡的浅库(3 HIGH / 5 LOW)
#   ③ 模拟位移不依赖标签 -> sim 只算一次,穷举全部 C(8,3)=56 种标签分配
#      得到完整的精确置换零分布,而不是抽样
#
# 读法
#   真实标签下最大的 |cos| vs 56 种分配下最大 |cos| 的分布
#   真实的排不进前列 -> 排序由网络拓扑决定,不是生物学。到此为止。
# ============================================================
import os, sys, itertools, numpy as np, pandas as pd, scanpy as sc, anndata as ad
from scipy.io import mmread
from scipy import sparse
import celloracle as co

np.random.seed(0)
V1  = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V1_celloracle")
OUT = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V5")
os.makedirs(OUT, exist_ok=True)
DEEP = {"HIGH4","HIGH5","HIGH6","LOW6"}
IEG  = {"FOS","FOSB","JUN","JUNB","JUND","EGR1","EGR2","EGR3","ATF3",
        "IER2","DUSP1","ZFP36","NR4A1","KLF6"}
MIN_DET, N_HVG, N_TF_MAX, N_PROP, ALPHA = 0.05, 3000, 150, 3, 10

f = {}
for x in os.listdir(V1):
    p = os.path.join(V1, x)
    if x.endswith(".mtx"): f["mtx"]=p
    elif "gene" in x: f["genes"]=p
    elif "cell" in x: f["cells"]=p
    elif "meta" in x: f["meta"]=p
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

don = meta[cD].astype(str).values
keepC = ~np.isin(don, list(DEEP))
bad = np.array([g.startswith(("RPL","RPS","RPLP","MT-","MTRNR")) or g in IEG
                for g in gn])
print(f"[清洗] 剔除基因 {bad.sum()};保留 {(~bad).sum()}", flush=True)
X = X[np.ix_(keepC, ~bad)]
gn = [g for g,b in zip(gn,bad) if not b]
meta = meta.iloc[keepC]
adata = ad.AnnData(X.astype(np.float32), obs=meta.copy(),
                   var=pd.DataFrame(index=gn))
adata.obs["donor"] = adata.obs[cD].astype(str)
adata.obs["group"] = adata.obs[cG].astype(str)
adata.obs["ct"] = "CD8"
dl = sorted(adata.obs["donor"].unique())
gm = {d: adata.obs.loc[adata.obs["donor"]==d,"group"].iloc[0] for d in dl}
print(f"[队列] {len(dl)} 供者:{gm}", flush=True)
print(f"[细胞] {adata.n_obs}", flush=True)

adata.layers["raw_count"] = adata.X.copy()
sc.pp.filter_genes(adata, min_counts=1)
det0 = pd.Series(np.asarray((adata.layers["raw_count"]>0).mean(axis=0)).ravel(),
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
oracle.import_anndata_as_raw_count(adata=adata, cluster_column_name="ct",
                                   embedding_name="X_umap")
oracle.import_TF_data(TF_info_matrix=co.data.load_human_promoter_base_GRN())
oracle.perform_PCA()
nc = min(50, oracle.pca.explained_variance_ratio_.shape[0])
k  = int(0.025 * oracle.adata.shape[0])
oracle.knn_imputation(n_pca_dims=nc, k=k, balanced=True, b_sight=k*8,
                      b_maxl=k*4, n_jobs=4)
print("[GRN] get_links ...", flush=True)
links = oracle.get_links(cluster_name_for_GRN_unit="ct", alpha=ALPHA,
                         verbose_level=0)
links.filter_links(p=0.001, weight="coef_abs", threshold_number=None)
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=ALPHA, use_cluster_specific_TFdict=True)
oracle.to_hdf5(os.path.join(OUT, "oracle_clean.celloracle.oracle"))
print("[GRN] 完成并保存", flush=True)

deg = {}
for cl, df in links.filtered_links.items():
    for s, n in df["source"].value_counts().items():
        deg[s] = deg.get(s,0)+int(n)

G   = list(oracle.adata.var_names)
imp = oracle.adata.layers["imputed_count"]
imp = np.asarray(imp.todense()) if sparse.issparse(imp) else np.asarray(imp)
od  = oracle.adata.obs["donor"].values
# 供者均值矩阵(供者 x 基因),后面所有 obs 都从它来
DM = np.vstack([imp[od==d].mean(axis=0) for d in dl])
lab = np.array([gm[d] for d in dl])
nH  = int((lab=="HIGH").sum())
print(f"[置换] C({len(dl)},{nH}) = {len(list(itertools.combinations(range(len(dl)),nH)))} 种分配",
      flush=True)

cand = [g for g in G if g in deg and det0.get(g,0) >= MIN_DET]
cand = sorted(cand, key=lambda g: -deg[g])[:N_TF_MAX]
print(f"[候选] {len(cand)} 个 TF;BACH2 在内: {'BACH2' in cand}", flush=True)

SIM, keep = [], []
for i,g in enumerate(cand,1):
    try:
        oracle.simulate_shift(perturb_condition={g:0.0}, n_propagation=N_PROP,
                              ignore_warning=True)
        d = oracle.adata.layers["delta_X"]
        d = np.asarray(d.todense()) if sparse.issparse(d) else np.asarray(d)
        SIM.append(d.mean(axis=0)); keep.append(g)
    except Exception as e:
        print(f"  [跳过] {g}: {type(e).__name__}", flush=True)
    if i%10==0: print(f"  {i}/{len(cand)}", flush=True)
S = np.vstack(SIM)
S = S / (np.linalg.norm(S,axis=1,keepdims=True)+1e-12)

# 穷举全部标签分配
combos = list(itertools.combinations(range(len(dl)), nH))
OBS = []
real_idx = None
for j,c in enumerate(combos):
    m = np.zeros(len(dl), bool); m[list(c)] = True
    if np.array_equal(m, lab=="HIGH"): real_idx = j
    OBS.append(DM[~m].mean(axis=0) - DM[m].mean(axis=0))
OBS = np.vstack(OBS)
OBS = OBS / (np.linalg.norm(OBS,axis=1,keepdims=True)+1e-12)
C = S @ OBS.T                      # TF x 分配
print(f"[置换] 真实分配是第 {real_idx} 个", flush=True)

real = C[:, real_idx]
R = pd.DataFrame({"TF":keep, "out_degree":[deg[g] for g in keep],
                  "detect":[float(det0[g]) for g in keep], "cosine":real})
# 每个 TF 的经验 P:有多少种分配给出不小于真实的 |cos|
R["P_perm"] = [(np.sum(np.abs(C[i])>=abs(real[i])))/C.shape[1]
               for i in range(len(keep))]
R["abs"] = R["cosine"].abs()
R = R.sort_values("abs", ascending=False).reset_index(drop=True)
R.to_csv(os.path.join(OUT,"V5_driver_screen.csv"), index=False)

maxnull = np.abs(C).max(axis=0)     # 每种分配下最大的 |cos| —— 校正多重性
mreal = maxnull[real_idx]
p_global = np.mean(maxnull >= mreal)

print("\n"+"="*90, flush=True)
print(f"{'TF':<12}{'出度':>7}{'检出':>8}{'余弦':>9}{'置换P':>9}", flush=True)
print("-"*90, flush=True)
for _,r in R.head(25).iterrows():
    print(f"{r['TF']:<12}{int(r['out_degree']):>7}{r['detect']:>8.3f}"
          f"{r['cosine']:>+9.3f}{r['P_perm']:>9.3f}", flush=True)
print("\n"+"="*90, flush=True)
print(f"全局检验(已校正 TF 的多重性):", flush=True)
print(f"  真实分配下的最大 |cos| = {mreal:.3f}", flush=True)
print(f"  56 种分配的最大 |cos|:中位 {np.median(maxnull):.3f},"
      f"范围 [{maxnull.min():.3f}, {maxnull.max():.3f}]", flush=True)
print(f"  >>> 全局 P = {p_global:.4f}(下限 {1/len(combos):.4f})", flush=True)
print("\n  真实的最大 |cos| 明显高于打乱分布 -> 排序里有标签相关的信号。", flush=True)
print("  混在分布中间 -> 排序由网络拓扑决定,与 mGFR 无关,到此为止。", flush=True)
print(f"\n写入 {OUT}", flush=True)
