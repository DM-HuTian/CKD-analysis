#!/usr/bin/env python
# 15_celloracle.py - Supplementary Note 2: in silico transcription-factor knockout in CD8 T cells (CellOracle).
# Rebuilt from the v9 script V5_clean_perturb.py (reference/v9_celloracle); called by 15_celloracle.R, which exports
# the counts and writes params.json.
#  - Cells: CD8 T cells (four SingleR CD8 labels) of the eight shallow libraries (3 HIGH, 5 LOW); genes detected in >= 10
#    CD8 cells of all donors; ribosomal-protein, mitochondrial and 14 immediate-early genes removed.
#  - CellOracle: 3,000 dispersion-selected genes for the embedding, kNN imputation (k = 2.5% of cells, balanced), the
#    prebuilt human promoter base GRN (hg19_gimmemotifsv5_fpr2), links by bagging ridge (alpha 10) filtered at p 0.001,
#    simulation model fitted with the same alpha.
#  - Candidates: TFs in the filtered links detected in >= 5% of cells, the 150 with most targets.
#  - Each candidate set to 0, shift propagated 3 steps; readout = mean simulated shift over cells.
#  - Observed shift: mean imputed expression of LOW donors minus HIGH donors (donor means). The simulation does not use
#    group labels, so it is compared with the shift of every assignment of 3 donors to HIGH among the 8 (56). Per-TF P =
#    share of assignments with |cosine| >= the real one; global P = share of assignments whose largest |cosine| over TFs is
#    >= the real one (corrects for the number of TFs).
# Usage: python 15_celloracle.py <export_dir> <results_dir> <base GRN parquet> [v9 V5_driver_screen.csv]
import os, sys, json, itertools
import numpy as np, pandas as pd, scanpy as sc, anndata as ad
from scipy.io import mmread
from scipy import sparse
import celloracle as co

exp_dir, out_dir = sys.argv[1], sys.argv[2]
bg_file = sys.argv[3]
v9_csv = sys.argv[4] if len(sys.argv) > 4 else ""
os.makedirs(out_dir, exist_ok=True)
P = json.load(open(os.path.join(exp_dir, "params.json")))
np.random.seed(P["seed"])
print(f"celloracle {co.__version__}, scanpy {sc.__version__}, anndata {ad.__version__}, numpy {np.__version__}, "
      f"pandas {pd.__version__}", flush=True)

X = sparse.csr_matrix(mmread(os.path.join(exp_dir, "cd8_counts.mtx")))
gn = [l.strip() for l in open(os.path.join(exp_dir, "cd8_genes.txt"))]
cn = [l.strip() for l in open(os.path.join(exp_dir, "cd8_cells.txt"))]
if X.shape[0] == len(gn): X = X.T.tocsr()
meta = pd.read_csv(os.path.join(exp_dir, "cd8_meta.csv"), index_col=0).loc[cn]

keepC = (meta["batch"] != "Deep").values
bad = np.array([g.startswith(("RPL", "RPS", "RPLP", "MT-", "MTRNR")) or g in set(P["ieg"]) for g in gn])
print(f"[genes] removed {bad.sum()}, kept {(~bad).sum()} (v9: 122, 12449)", flush=True)
X = X[np.ix_(keepC, ~bad)]; gn = [g for g, b in zip(gn, bad) if not b]; meta = meta.iloc[keepC]
adata = ad.AnnData(X.astype(np.float32), obs=meta.copy(), var=pd.DataFrame(index=gn))
adata.obs["donor"] = adata.obs["donor"].astype(str); adata.obs["group"] = adata.obs["group"].astype(str)
adata.obs["ct"] = "CD8"
dl = sorted(adata.obs["donor"].unique())
gm = {d: adata.obs.loc[adata.obs["donor"] == d, "group"].iloc[0] for d in dl}
print(f"[donors] {len(dl)}: {gm}", flush=True)
print(f"[cells] {adata.n_obs} (v9: 3529)", flush=True)

# Checkpoint (fitted oracle and simulated shifts), so that an interrupted run resumes; removed by 15_celloracle.R on export
ck_dir = os.path.join(os.path.dirname(os.path.abspath(exp_dir)), "checkpoint"); os.makedirs(ck_dir, exist_ok=True)
ck_oracle, ck_info, ck_sim = (os.path.join(ck_dir, f) for f in ("oracle.celloracle.oracle", "info.json", "sim.npz"))

if os.path.exists(ck_oracle) and os.path.exists(ck_info):
    oracle = co.load_hdf5(ck_oracle); info = json.load(open(ck_info))
    deg, det0, n_links = info["deg"], pd.Series(info["det0"]), info["n_links"]
    print(f"[checkpoint] fitted oracle loaded ({oracle.adata.shape})", flush=True)
else:
    oracle, deg, det0, n_links = None, None, None, None

if oracle is None:
    # Preprocessing as in the CellOracle tutorial and V5
    adata.layers["raw_count"] = adata.X.copy()
    sc.pp.filter_genes(adata, min_counts=1)
    det0 = pd.Series(np.asarray((adata.layers["raw_count"] > 0).mean(axis=0)).ravel(), index=adata.var_names)
    sc.pp.normalize_per_cell(adata, key_n_counts="n_counts_all")
    flt = sc.pp.filter_genes_dispersion(adata.X, flavor="cell_ranger", n_top_genes=P["n_hvg"], log=False)
    adata = adata[:, flt.gene_subset].copy()
    sc.pp.log1p(adata); sc.pp.scale(adata)
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30); sc.tl.umap(adata)
    adata.X = adata.layers["raw_count"].copy()
    sc.pp.normalize_per_cell(adata); adata.raw = adata
    adata.layers["imputed_count"] = adata.X.copy()
    print(f"[preprocessed] {adata.shape} (v9: (3529, 2999))", flush=True)

    oracle = co.Oracle()
    oracle.import_anndata_as_raw_count(adata=adata, cluster_column_name="ct", embedding_name="X_umap")
    tf_info = pd.read_parquet(bg_file) if os.path.exists(bg_file) else co.data.load_human_promoter_base_GRN(version=P["base_grn"])
    oracle.import_TF_data(TF_info_matrix=tf_info)
    oracle.perform_PCA()
    nc = min(50, oracle.pca.explained_variance_ratio_.shape[0])
    k = int(0.025 * oracle.adata.shape[0])
    oracle.knn_imputation(n_pca_dims=nc, k=k, balanced=True, b_sight=k * 8, b_maxl=k * 4, n_jobs=4)
    links = oracle.get_links(cluster_name_for_GRN_unit="ct", alpha=P["alpha"], verbose_level=0)
    links.filter_links(p=P["link_p"], weight="coef_abs", threshold_number=None)
    oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
    oracle.fit_GRN_for_simulation(alpha=P["alpha"], use_cluster_specific_TFdict=True)
    deg = {}
    for cl, df in links.filtered_links.items():
        for s, n in df["source"].value_counts().items(): deg[s] = deg.get(s, 0) + int(n)
    n_links = int(sum(len(df) for df in links.filtered_links.values()))
    oracle.to_hdf5(ck_oracle)
    json.dump({"deg": deg, "det0": det0.to_dict(), "n_links": n_links}, open(ck_info, "w"))
print(f"[GRN] {n_links} links after filtering", flush=True)

G = list(oracle.adata.var_names)
imp = oracle.adata.layers["imputed_count"]
imp = np.asarray(imp.todense()) if sparse.issparse(imp) else np.asarray(imp)
od = oracle.adata.obs["donor"].values
DM = np.vstack([imp[od == d].mean(axis=0) for d in dl])           # donor x gene means of imputed expression
lab = np.array([gm[d] for d in dl]); nH = int((lab == "HIGH").sum())

cand = [g for g in G if g in deg and det0.get(g, 0) >= P["min_detect"]]
cand = sorted(cand, key=lambda g: -deg[g])[:P["n_tf_max"]]
print(f"[candidates] {len(cand)} TFs (v9: 27); BACH2 included: {'BACH2' in cand}", flush=True)

done = dict(np.load(ck_sim)) if os.path.exists(ck_sim) else {}
for i, g in enumerate(cand, 1):
    if g in done: continue
    try:
        oracle.simulate_shift(perturb_condition={g: 0.0}, n_propagation=P["n_prop"], ignore_warning=True)
        dx = oracle.adata.layers["delta_X"]
        dx = np.asarray(dx.todense()) if sparse.issparse(dx) else np.asarray(dx)
        done[g] = dx.mean(axis=0); np.savez(ck_sim, **done)
    except Exception as e:
        print(f"  [skipped] {g}: {type(e).__name__}", flush=True)
    if i % 5 == 0: print(f"  simulated {i}/{len(cand)}", flush=True)
keep = [g for g in cand if g in done]
S = np.vstack([done[g] for g in keep]); S = S / (np.linalg.norm(S, axis=1, keepdims=True) + 1e-12)

combos = list(itertools.combinations(range(len(dl)), nH))
OBS, real_idx, hi_sets = [], None, []
for j, c in enumerate(combos):
    m = np.zeros(len(dl), bool); m[list(c)] = True
    if np.array_equal(m, lab == "HIGH"): real_idx = j
    OBS.append(DM[~m].mean(axis=0) - DM[m].mean(axis=0)); hi_sets.append("+".join(np.array(dl)[m]))
OBS = np.vstack(OBS); OBS = OBS / (np.linalg.norm(OBS, axis=1, keepdims=True) + 1e-12)
C = S @ OBS.T                                                      # TF x assignment
print(f"[assignments] {len(combos)}; real assignment is number {real_idx + 1}", flush=True)

real = C[:, real_idx]
R = pd.DataFrame({"TF": keep, "out_degree": [deg[g] for g in keep], "detect": [float(det0[g]) for g in keep],
                  "cosine": real, "P_perm": [np.mean(np.abs(C[i]) >= abs(real[i])) for i in range(len(keep))]})
R["abs"] = R["cosine"].abs()
R = R.sort_values("abs", ascending=False).reset_index(drop=True)
R.to_csv(os.path.join(out_dir, "driver_screen.csv"), index=False)
long = pd.DataFrame(C, index=keep, columns=range(1, len(combos) + 1)).reset_index().melt(
    id_vars="index", var_name="assignment", value_name="cosine").rename(columns={"index": "TF"})
long["real"] = long["assignment"] == real_idx + 1
long.to_csv(os.path.join(out_dir, "assignments.csv"), index=False)
maxnull = np.abs(C).max(axis=0)
pd.DataFrame({"assignment": range(1, len(combos) + 1), "high_donors": hi_sets, "max_abs_cos": maxnull,
              "real": [j == real_idx for j in range(len(combos))]}).to_csv(os.path.join(out_dir, "max_null.csv"), index=False)
p_global = float(np.mean(maxnull >= maxnull[real_idx]))
summ = {"cells": int(adata.n_obs), "genes": int(len(gn)), "candidates": len(keep), "assignments": len(combos),
        "max_abs_cos_real": float(maxnull[real_idx]), "max_abs_cos_median": float(np.median(maxnull)),
        "max_abs_cos_min": float(maxnull.min()), "max_abs_cos_max": float(maxnull.max()), "p_global": p_global,
        "celloracle": co.__version__, "scanpy": sc.__version__}
json.dump(summ, open(os.path.join(out_dir, "summary.json"), "w"), indent=1)

print(R.head(15).to_string(index=False), flush=True)
print(f"\nLargest |cosine| under the real assignment {maxnull[real_idx]:.3f}; over the 56 assignments median "
      f"{np.median(maxnull):.3f}, range {maxnull.min():.3f} to {maxnull.max():.3f}; global P = {p_global:.3f} "
      f"(v9: 0.758; 0.729, 0.316 to 0.877; 0.339)", flush=True)
if v9_csv and os.path.exists(v9_csv):
    v9 = pd.read_csv(v9_csv)
    m = R.merge(v9[["TF", "cosine", "P_perm"]], on="TF", how="outer", suffixes=("", "_v9"))
    both = m.dropna(subset=["cosine", "cosine_v9"])
    print(f"\nvs v9: {len(R)} TFs here, {len(v9)} in v9, {len(both)} in both; largest |cosine difference| "
          f"{(both['cosine'] - both['cosine_v9']).abs().max():.3f}; Pearson r {both['cosine'].corr(both['cosine_v9']):.3f}")
    print(m[["TF", "cosine", "cosine_v9", "P_perm", "P_perm_v9"]].round(3).to_string(index=False), flush=True)
