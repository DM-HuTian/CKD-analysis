# ============================================================
# V3 — 驱动因子筛选 + 虚拟扰动（探索性,n=12 发现队列）
#
# 逻辑:哪个 TF 被扰动后,模拟出的位移最像我们实际观测到的 HIGH->LOW 位移
#   cos > 0  该 TF 降低可复现表型
#   cos < 0  该 TF 升高可复现表型
#   |cos| 越大 = 越像 = 优先级越高
#
# 全部在一个脚本、一个种子里跑完,内部可比、可重复。
# 不做 FDR、不做留一、不设通过门槛 —— 输出是排序,不是判决。
# ============================================================
import os, sys, numpy as np, pandas as pd, scanpy as sc, anndata as ad
from scipy.io import mmread
from scipy import sparse
import celloracle as co

np.random.seed(0)
V1   = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V1_celloracle")
OUT  = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V3")
os.makedirs(OUT, exist_ok=True)
MIN_DET   = 0.10     # 只扰动检出率 >= 10% 的 TF
N_TF_MAX  = 200      # 最多扰动多少个 TF（按出度排序取前 N）
N_PROP    = 3
ALPHA     = 10
NAIVE_PAT = "aive"

# ---------------- 读 V1 导出 ----------------
f = {n: None for n in ("mtx","genes","cells","meta")}
for x in os.listdir(V1):
    p = os.path.join(V1, x)
    if x.endswith(".mtx"): f["mtx"] = p
    elif "gene" in x:      f["genes"] = p
    elif "cell" in x:      f["cells"] = p
    elif "meta" in x:      f["meta"] = p
assert all(f.values()), f"V1 目录缺文件: {f}"

X  = mmread(f["mtx"])
gn = [l.strip() for l in open(f["genes"])]
cn = [l.strip() for l in open(f["cells"])]
X  = sparse.csr_matrix(X)
if X.shape[0] == len(gn):
    X = X.T.tocsr()
assert X.shape == (len(cn), len(gn)), f"维度不符 {X.shape} vs ({len(cn)},{len(gn)})"
meta = pd.read_csv(f["meta"], index_col=0).loc[cn]

def pick(cands, what):
    for c in cands:
        if c in meta.columns: return c
    sys.exit(f"meta 里找不到{what}。列: {list(meta.columns)}")
cD = pick(["donor","sample",".donor","orig.ident","Donor"], "供者列")
cG = pick(["group","Group","grp","mGFR_group"], "分组列")
cL = pick(["subset","stratum","naive_memory","nm","celltype","label",
           "predicted.id",".lab","cluster"], "naive/memory 列")
print(f"[列] 供者={cD} 分组={cG} 标签={cL}", flush=True)

adata = ad.AnnData(X.astype(np.float32),
                   obs=meta.copy(), var=pd.DataFrame(index=gn))
adata.obs["donor"] = adata.obs[cD].astype(str)
adata.obs["group"] = adata.obs[cG].astype(str)
adata.obs["lab"]   = adata.obs[cL].astype(str)
adata.obs["stratum"] = np.where(
    adata.obs["lab"].str.contains(NAIVE_PAT, case=False, na=False),
    "naive", "memory")
adata.layers["raw_count"] = adata.X.copy()
print(adata, flush=True)
print(adata.obs.groupby(["stratum","group"]).size(), flush=True)

# ---------------- 标准预处理 ----------------
sc.pp.filter_genes(adata, min_counts=1)
det_all = np.asarray((adata.layers["raw_count"] > 0).mean(axis=0)).ravel()
adata.var["detect"] = det_all
sc.pp.normalize_per_cell(adata, key_n_counts="n_counts_all")
filt = sc.pp.filter_genes_dispersion(adata.X, flavor="cell_ranger",
                                     n_top_genes=3000, log=False)
adata = adata[:, filt.gene_subset].copy()
sc.pp.log1p(adata)
sc.pp.scale(adata)
sc.tl.pca(adata, svd_solver="arpack")
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
sc.tl.umap(adata)
adata.X = adata.layers["raw_count"].copy()
sc.pp.normalize_per_cell(adata)
adata.raw = adata
adata.layers["imputed_count"] = adata.X.copy()
print(f"[预处理] {adata.shape}", flush=True)

# ---------------- CellOracle ----------------
oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata=adata,
                                   cluster_column_name="stratum",
                                   embedding_name="X_umap")
oracle.import_TF_data(TF_info_matrix=co.data.load_human_promoter_base_GRN())
oracle.perform_PCA()
n_comps = min(50, oracle.pca.explained_variance_ratio_.shape[0])
k = int(0.025 * oracle.adata.shape[0])
oracle.knn_imputation(n_pca_dims=n_comps, k=k, balanced=True,
                      b_sight=k * 8, b_maxl=k * 4, n_jobs=4)
print("[GRN] get_links ...", flush=True)
links = oracle.get_links(cluster_name_for_GRN_unit="stratum",
                         alpha=ALPHA, verbose_level=0)
links.filter_links(p=0.001, weight="coef_abs", threshold_number=None)
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=ALPHA, use_cluster_specific_TFdict=True)
print("[GRN] 拟合完成", flush=True)

# 出度 = 每个 TF 在过滤后网络里的靶基因数
deg = {}
for cl, df in links.filtered_links.items():
    for s, n in df["source"].value_counts().items():
        deg[s] = deg.get(s, 0) + int(n)

# ---------------- 观测位移向量（naive 层 LOW - HIGH）----------------
G   = oracle.adata.var_names
imp = oracle.adata.layers["imputed_count"]
imp = np.asarray(imp.todense()) if sparse.issparse(imp) else np.asarray(imp)
nai = (oracle.adata.obs["stratum"] == "naive").values
hi  = nai & (oracle.adata.obs["group"].values == "HIGH")
lo  = nai & (oracle.adata.obs["group"].values != "HIGH")
print(f"[观测] naive HIGH {hi.sum()} 细胞, LOW {lo.sum()} 细胞", flush=True)
obs_delta = imp[lo].mean(axis=0) - imp[hi].mean(axis=0)
obs_norm  = np.linalg.norm(obs_delta)

det = pd.Series(adata.var["detect"].values, index=adata.var_names)
cand = [g for g in G if g in deg and det.get(g, 0) >= MIN_DET]
cand = sorted(cand, key=lambda g: -deg[g])[:N_TF_MAX]
print(f"[候选] {len(cand)} 个 TF（出度排序,检出 >= {MIN_DET:.0%}）", flush=True)

# 每个 TF 自己在 naive 层的观测 log2FC
def tf_fc(g):
    j = list(G).index(g)
    return float(np.log2((imp[lo][:, j].mean() + 1e-3) /
                         (imp[hi][:, j].mean() + 1e-3)))

# ---------------- 逐个虚拟敲除 ----------------
rows, path = [], os.path.join(OUT, "V3_driver_screen.csv")
for i, g in enumerate(cand, 1):
    try:
        oracle.simulate_shift(perturb_condition={g: 0.0},
                              n_propagation=N_PROP, ignore_warning=True)
        d = oracle.adata.layers["delta_X"]
        d = np.asarray(d.todense()) if sparse.issparse(d) else np.asarray(d)
        sim = d[nai].mean(axis=0)
        sn  = np.linalg.norm(sim)
        cos = float(sim @ obs_delta / (sn * obs_norm)) if sn > 0 else np.nan
        rows.append(dict(TF=g, out_degree=deg[g], detect=float(det[g]),
                         obs_log2FC=tf_fc(g), sim_norm=float(sn),
                         cosine=cos, n_moved=int((np.abs(sim) > 1e-6).sum())))
    except Exception as e:
        rows.append(dict(TF=g, out_degree=deg[g], detect=float(det[g]),
                         obs_log2FC=np.nan, sim_norm=np.nan, cosine=np.nan,
                         n_moved=0))
        print(f"  [跳过] {g}: {type(e).__name__}", flush=True)
    if i % 10 == 0:
        pd.DataFrame(rows).to_csv(path, index=False)
        print(f"  {i}/{len(cand)}", flush=True)

R = pd.DataFrame(rows)
R["abs_cos"] = R["cosine"].abs()
R = R.sort_values("abs_cos", ascending=False)
R.to_csv(path, index=False)

print("\n" + "=" * 100, flush=True)
print("最能复现观测表型的 25 个 TF", flush=True)
print("=" * 100, flush=True)
print(f"{'TF':<12}{'出度':>6}{'检出':>8}{'自身log2FC':>12}"
      f"{'模拟幅度':>11}{'余弦':>9}  方向", flush=True)
for _, r in R.head(25).iterrows():
    if not np.isfinite(r["cosine"]): continue
    direc = "降低可复现" if r["cosine"] > 0 else "升高可复现"
    agree = "  <- 与自身变化方向一致" if (
        np.isfinite(r["obs_log2FC"]) and
        ((r["cosine"] > 0 and r["obs_log2FC"] < 0) or
         (r["cosine"] < 0 and r["obs_log2FC"] > 0))) else ""
    print(f"{r['TF']:<12}{int(r['out_degree']):>6}{r['detect']:>8.3f}"
          f"{r['obs_log2FC']:>+12.3f}{r['sim_norm']:>11.4f}"
          f"{r['cosine']:>+9.3f}  {direc}{agree}", flush=True)
print(f"\n余弦分布: 中位 {R['cosine'].median():+.3f}, "
      f"2.5%-97.5% [{R['cosine'].quantile(.025):+.3f}, "
      f"{R['cosine'].quantile(.975):+.3f}]", flush=True)
print(f"\n写入 {path}", flush=True)
