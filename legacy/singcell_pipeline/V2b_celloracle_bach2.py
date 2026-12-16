#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ============================================================
# V2b — BACH2 虚拟扰动（CellOracle），读数限定在 naive CD8
#
# 为什么这一版和 V2 不同
# ----------------------
# V1b-V1d 定下来的事实：BACH2 是 naive 限定基因（naive baseMean 42.2 /
# 检出率 18.0%，memory 12.3 / 4.5%），下调发生在 naive 内部
# （log2FC -2.29 ~ -2.53，加深度协变量后更强；供者级两批次内部完全分离，
# 精确 P 触底 0.0286；不是长基因/深度轴；stem 模块其余成员全不动）。
#
# 所以：
#   * GRN 在**全部 CD8**（浅批次 3336 细胞）上拟合 —— 网络需要细胞量，
#     而且 embedding 需要 memory 细胞来定义 naive->memory 这条轴。
#   * 扰动效应**只在 naive 细胞里读** —— BACH2 住在那儿，在 memory 细胞上
#     读一个几乎不表达的基因的扰动，是在读噪声。
#   * 只用浅批次建网络：HIGH 组 16.1% 的细胞来自深测序而 LOW 只有 1.1%，
#     把深细胞放进去会让填补值里混进一条与 group 共线的深度轴。
#
# 三层对照，跑之前定好
#   阳性（方向已知）：TCF7/LEF1/FOXO1 敲低应朝 effector；
#                     PRDM1/TBX21/ZEB2 敲低应朝 stem。
#                     -> 全对不上 = 模拟没判断力，整表作废。
#   阴性（三维匹配）：表达量 / 网络出度 / **naive:memory 偏斜**最近邻。
#                     第三维最要紧：BACH2 在 naive 里是 memory 的 4 倍，
#                     任何这样偏斜的基因被敲低都会把细胞往 memory 推。
#   镜像：过表达应与敲低反号。同号 = 读的是网络主模态。
#
# 读数：score = ΔTERM - ΔSTEM，只在 naive 细胞上平均。正 = 朝终末效应。
#       被扰动的基因本身从模块里剔除。
#       另外按供者拆开报 —— 敲低把高表达的细胞推得更多是剂量效应，
#       不是 bug，但要看得见。
#
# 诊断（只报告，不中断）：填补后的 BACH2 有多少方差是 cluster/批次/供者。
#   这是循环风险的度量，不是通关条件 —— 看着数字自己判断。
#
# 用法：python V2b_celloracle_bach2.py
# 安装：conda create -n oracle -c conda-forge python=3.10 -y
#       conda activate oracle && pip install celloracle scanpy
# 约 20-40 分钟。
# ============================================================
import os
import sys
import warnings

import numpy as np
import pandas as pd
import scipy.io

warnings.filterwarnings("ignore")

IN_DIR = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V1_celloracle")
OUT_DIR = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V2_celloracle")
os.makedirs(OUT_DIR, exist_ok=True)

BATCH_USE = "Shallow"   # "Shallow"（默认，8 供者 3336 细胞）或 "all"
READ_IN = "CD8_naive"   # 读数限定的 cluster；设 None 则全 CD8 读
N_CTRL = 10
N_PROP = 3
ALPHA = 10
DO_EMBEDDING_SHIFT = True
SEED = 1
np.random.seed(SEED)

STEM = ["TCF7", "LEF1", "SELL", "CCR7", "IL7R", "CD27", "CD28", "FOXO1",
        "MYB", "SATB1", "BACH2", "NOSIP", "ACTN1", "TXK", "MAL", "LRRN3",
        "PASK", "S1PR1", "BCL2", "FOXP1"]
TERM = ["PRDM1", "TBX21", "ZEB2", "KLRG1", "GZMB", "GZMH", "GNLY", "PRF1",
        "NKG7", "FGFBP2", "CX3CR1", "KLRD1", "EOMES", "GZMA", "CCL4",
        "CCL5", "ADGRG1", "TIGIT", "LAG3", "ID2"]
POS_TO_EFFECTOR = ["TCF7", "LEF1", "FOXO1"]
POS_TO_STEM = ["PRDM1", "TBX21", "ZEB2"]
BLOCK = set(STEM) | set(TERM) | set(POS_TO_EFFECTOR) | set(POS_TO_STEM) | {
    "BACH2", "BATF", "JUN", "JUNB", "JUND", "FOS", "FOSB", "IRF4", "RUNX3",
    "GATA3", "STAT5A", "STAT5B", "MYC", "TOX", "NR4A1", "NFATC1", "KLF2"}


def say(*a):
    print(*a, flush=True)


# ============================================================
say("\n>>> V2b BACH2 虚拟扰动（读数限定 naive CD8）<<<")
say("[1/7] 读 V1 导出的 CD8 数据 ...")
need = ["cd8_counts.mtx", "cd8_genes.txt", "cd8_cells.txt", "cd8_meta.csv"]
miss = [f for f in need if not os.path.exists(os.path.join(IN_DIR, f))]
if miss:
    sys.exit("缺文件 %s —— 先在 R 里跑 V1_export_cd8_for_celloracle.R" % miss)
try:
    import scanpy as sc
    import anndata as ad
except ImportError:
    sys.exit("没有 scanpy。pip install scanpy")

X = scipy.io.mmread(os.path.join(IN_DIR, "cd8_counts.mtx")).T.tocsr()
genes = pd.read_csv(os.path.join(IN_DIR, "cd8_genes.txt"), header=None)[0].astype(str).values
cells = pd.read_csv(os.path.join(IN_DIR, "cd8_cells.txt"), header=None)[0].astype(str).values
meta = pd.read_csv(os.path.join(IN_DIR, "cd8_meta.csv"))
meta["cell"] = meta["cell"].astype(str)
meta = meta.set_index("cell").loc[cells]
adata = ad.AnnData(X=X, obs=meta.copy(), var=pd.DataFrame(index=genes))
adata.var_names_make_unique()
say("    %d 细胞 x %d 基因" % adata.shape)
if BATCH_USE != "all":
    adata = adata[adata.obs["batch"].astype(str) == BATCH_USE].copy()
    say("    只用 %s 批次 -> %d 细胞（%d 供者）"
        % (BATCH_USE, adata.n_obs, adata.obs["donor"].nunique()))
say("    cluster: %s" % dict(adata.obs["cluster"].value_counts()))
say("    供者 x cluster:\n%s"
    % pd.crosstab(adata.obs["donor"], adata.obs["cluster"]).to_string())
if adata.obs["cluster"].nunique() < 2:
    sys.exit("只有一个 cluster，CellOracle 的 cluster-specific GRN 做不了")

# ---- 预处理（CellOracle 官方流程 + 强制保留模块基因）----
say("[2/7] 预处理 ...")
sc.pp.filter_genes(adata, min_counts=1)
sc.pp.normalize_per_cell(adata, key_n_counts="n_counts_all")
filt = sc.pp.filter_genes_dispersion(adata.X, flavor="cell_ranger",
                                     n_top_genes=3000, log=False)
hvg = set(adata.var_names[filt.gene_subset])
force = (set(STEM) | set(TERM) | set(POS_TO_EFFECTOR) | set(POS_TO_STEM)
         | {"BACH2"}) & set(adata.var_names)
keep = [g for g in adata.var_names if g in hvg or g in force]
added = sorted(force - hvg)
say("    HVG %d + 强制保留 %d（%s）-> %d 基因"
    % (len(hvg), len(added), ",".join(added) if added else "无", len(keep)))
adata = adata[:, keep].copy()
sc.pp.normalize_per_cell(adata)
adata.raw = adata
adata.layers["raw_count"] = adata.raw.X.copy()
sc.pp.log1p(adata)
sc.pp.scale(adata)
sc.tl.pca(adata, svd_solver="arpack",
          n_comps=int(min(50, adata.n_obs - 1, adata.n_vars - 1)))
sc.pp.neighbors(adata, n_neighbors=15)
sc.tl.umap(adata)
adata.X = adata.layers["raw_count"].copy()
say("    UMAP 完成，%d 细胞 x %d 基因" % adata.shape)
if "BACH2" not in adata.var_names:
    sys.exit("BACH2 不在筛选后的基因里")

# ---- CellOracle ----
say("[3/7] CellOracle + 人类启动子 base GRN ...")
try:
    import celloracle as co
except ImportError:
    sys.exit("没有 celloracle。pip install celloracle")
base_GRN = None
for fn in ("load_human_promoter_base_GRN", "load_human_promoter_base_GRN_hg38"):
    if hasattr(co.data, fn):
        try:
            base_GRN = getattr(co.data, fn)()
            say("    base GRN: co.data.%s() -> %s" % (fn, str(base_GRN.shape)))
            break
        except Exception as e:                                  # noqa: BLE001
            say("    co.data.%s() 失败: %s" % (fn, e))
if base_GRN is None:
    say("    co.data 可用：%s" % [x for x in dir(co.data) if x.startswith("load")])
    sys.exit("拿不到自带的人类 base GRN，换上面列出的函数名")

oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata=adata, cluster_column_name="cluster",
                                   embedding_name="X_umap")
oracle.import_TF_data(TF_info_matrix=base_GRN)
oracle.perform_PCA()
ev = np.asarray(oracle.pca.explained_variance_ratio_)
n_comps = int(np.clip(int(np.searchsorted(np.cumsum(ev), 0.70) + 1), 10, min(50, len(ev))))
k = max(int(0.025 * oracle.adata.n_obs), 10)
say("    kNN 填补：n_pca_dims=%d, k=%d" % (n_comps, k))
oracle.knn_imputation(n_pca_dims=n_comps, k=k, balanced=True,
                      b_sight=k * 8, b_maxl=k * 4, n_jobs=4)

ob = oracle.adata.obs
nai = (ob["cluster"].astype(str) == "CD8_naive").values
imp = oracle.adata.to_df(layer="imputed_count")
rawdf = oracle.adata.to_df(layer="raw_count")


def r2_on(y, cols, mask=None):
    """y 对若干分类变量的 R2。"""
    idx = np.ones(len(y), bool) if mask is None else mask
    yy = np.asarray(y)[idx]
    if yy.std() == 0:
        return np.nan
    Dm = [np.ones(idx.sum())]
    for c in cols:
        v = ob[c].astype(str).values[idx]
        for lv in sorted(set(v))[1:]:
            Dm.append((v == lv).astype(float))
    Dm = np.column_stack(Dm)
    beta, *_ = np.linalg.lstsq(Dm, yy, rcond=None)
    ssr = float(np.sum((yy - Dm @ beta) ** 2)); sst = float(np.sum((yy - yy.mean()) ** 2))
    return 1 - ssr / sst if sst > 0 else np.nan


say("\n    --- 循环风险诊断（只报告，不中断）---")
y = imp["BACH2"].values.astype(float)
say("    填补后 BACH2：全部细胞 R2(cluster+batch) = %.3f" % r2_on(y, ["cluster", "batch"]))
say("                  naive 细胞内 R2(donor)      = %.3f" % r2_on(y, ["donor"], nai))
say("    原始检出率：全部 %.1f%%  naive %.1f%%"
    % (100 * float((rawdf["BACH2"] > 0).mean()),
       100 * float((rawdf["BACH2"][nai] > 0).mean())))
pd_ = pd.DataFrame({"donor": ob["donor"].astype(str), "group": ob["group"].astype(str),
                    "imp": y, "pos": (rawdf["BACH2"] > 0).values})[nai]
say("    naive 细胞按供者的填补均值 / 原始检出率：")
say(pd_.groupby(["group", "donor"]).agg(n=("imp", "size"), imp_mean=("imp", "mean"),
                                        det=("pos", "mean")).round(3).to_string())
say("    读法：naive 内 R2(donor) 高 = 填补值主要是供者身份，扰动会偏向高表达供者的细胞。")
say("          这是剂量效应，不是 bug，但下面按供者拆开的那一栏要一起看。")

# ---- GRN ----
say("\n[4/7] 按 cluster 拟合 GRN（最慢的一步）...")
links = oracle.get_links(cluster_name_for_GRN_unit="cluster", alpha=ALPHA,
                         verbose_level=0, n_jobs=4)
links.filter_links(p=0.001, weight="coef_abs", threshold_number=2000)
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=ALPHA, use_cluster_specific_TFdict=True)
reg = set(map(str, oracle.active_regulatory_genes))
say("    可扰动的 TF：%d 个" % len(reg))
if "BACH2" not in reg:
    sys.exit("BACH2 不在 active_regulatory_genes —— base GRN 里它没有通过筛选的靶基因，到此为止")

deg = {}
for cl, df in links.filtered_links.items():
    for g, n in df["source"].astype(str).value_counts().items():
        deg[g] = deg.get(g, 0) + int(n)
mean_expr = imp.mean(axis=0)

# ---- 阴性对照：三维匹配 ----
say("\n[5/7] 阴性对照（表达量 / 出度 / naive:memory 偏斜 三维匹配）...")
skew = np.log2((imp[nai].mean(axis=0) + 1e-3) / (imp[~nai].mean(axis=0) + 1e-3))
cand = [g for g in reg if g not in BLOCK and g in mean_expr.index and deg.get(g, 0) > 0]
if len(cand) < N_CTRL:
    sys.exit("可用对照 TF 只有 %d 个" % len(cand))
F = pd.DataFrame({"e": np.log1p(mean_expr[cand].values),
                  "d": np.log1p([deg[g] for g in cand]),
                  "s": skew[cand].values}, index=cand)
tgt = pd.Series({"e": np.log1p(mean_expr["BACH2"]), "d": np.log1p(deg.get("BACH2", 0)),
                 "s": float(skew["BACH2"])})
dist = (((F - tgt) / F.std(axis=0).replace(0, 1.0)) ** 2).sum(axis=1)
CTRL = list(dist.sort_values().index[:N_CTRL])
say("    BACH2      均值 %.3f  出度 %3d  偏斜 %+.2f"
    % (mean_expr["BACH2"], deg.get("BACH2", 0), tgt["s"]))
for g in CTRL:
    say("      对照 %-10s 均值 %.3f  出度 %3d  偏斜 %+.2f  距离 %.2f"
        % (g, mean_expr[g], deg[g], skew[g], dist[g]))
say("    对照偏斜中位 %+.2f vs BACH2 %+.2f" % (float(np.median(skew[CTRL])), tgt["s"]))

# ---- 扰动 ----
say("\n[6/7] 跑扰动（读数限定 %s）..." % (READ_IN or "全部 CD8"))
emb = oracle.adata.obsm["X_umap"]
axis = emb[~nai].mean(axis=0) - emb[nai].mean(axis=0)
axis = axis / (np.linalg.norm(axis) + 1e-12)
say("    naive->memory 轴（UMAP）：[%+.3f, %+.3f]" % (axis[0], axis[1]))
hi = float(np.percentile(imp["BACH2"].values, 99))
say("    过表达用值 = 观察分布 99 分位 = %.3f" % hi)
RD = nai if READ_IN == "CD8_naive" else np.ones(len(nai), bool)
say("    读数细胞数 %d / %d" % (RD.sum(), len(RD)))
donors = ob["donor"].astype(str).values


def mod_delta(delta, perturbed, mask):
    out = []
    for mod in (STEM, TERM):
        g = [x for x in mod if x in delta.columns and x != perturbed]
        out.append(float(delta.loc[mask, g].values.mean()) if g else np.nan)
    return out[0], out[1]


def run_one(gene, value, label, per_donor=False):
    try:
        oracle.simulate_shift(perturb_condition={gene: float(value)}, n_propagation=N_PROP)
    except Exception as e:                                      # noqa: BLE001
        say("    %-22s 跳过（%s）" % (label, e)); return None
    delta = (oracle.adata.to_df(layer="simulated_count")
             - oracle.adata.to_df(layer="imputed_count"))
    ds, dt = mod_delta(delta, gene, RD)
    shift = np.nan
    if DO_EMBEDDING_SHIFT:
        try:
            oracle.estimate_transition_prob(n_neighbors=200, knn_random=True,
                                            sampled_fraction=1, n_jobs=4)
            oracle.calculate_embedding_shift(sigma_corr=0.05)
            shift = float(np.mean(np.asarray(oracle.delta_embedding)[RD] @ axis))
        except Exception as e:                                  # noqa: BLE001
            say("      embedding shift 失败：%s" % e)
    row = dict(label=label, gene=gene, value=float(value), d_stem=ds, d_term=dt,
               score=dt - ds, shift_to_memory=shift)
    say("    %-22s ΔSTEM %+.4f  ΔTERM %+.4f  score %+.4f  shift %+.4f"
        % (label, ds, dt, row["score"], shift))
    if per_donor:
        say("      按供者拆（只看 score，确认不是单个供者的细胞在出力）：")
        for d in sorted(set(donors[RD])):
            mk = RD & (donors == d)
            if mk.sum() < 5:
                continue
            s2, t2 = mod_delta(delta, gene, mk)
            say("        %-7s n=%4d  score %+.4f" % (d, mk.sum(), t2 - s2))
    return row


rows = [run_one("BACH2", 0.0, "BACH2 KO", per_donor=True),
        run_one("BACH2", hi, "BACH2 OE", per_donor=True)]
for g in POS_TO_EFFECTOR:
    if g in reg:
        rows.append(run_one(g, 0.0, "POS->eff %s KO" % g))
for g in POS_TO_STEM:
    if g in reg:
        rows.append(run_one(g, 0.0, "POS->stem %s KO" % g))
for g in CTRL:
    rows.append(run_one(g, 0.0, "CTRL %s KO" % g))
res = pd.DataFrame([r for r in rows if r is not None])
res.to_csv(os.path.join(OUT_DIR, "V2b_perturbation.csv"), index=False)

# ---- 判读 ----
say("\n[7/7] 判读")
say("=" * 72)
eff = res[res["label"].str.startswith("POS->eff")]
stm = res[res["label"].str.startswith("POS->stem")]
say("\n--- 阳性对照（模拟有没有判断力）---")
for _, r in pd.concat([eff, stm]).iterrows():
    toeff = r["label"].startswith("POS->eff")
    ok = (r["score"] > 0) if toeff else (r["score"] < 0)
    say("  %-22s score %+.4f  期望 %s  %s"
        % (r["label"], r["score"], "正(朝effector)" if toeff else "负(朝stem)",
           "对" if ok else "**不对**"))
n_ok = int((eff["score"] > 0).sum() + (stm["score"] < 0).sum()); n_tot = len(eff) + len(stm)
say("  -> %d/%d 方向正确。" % (n_ok, n_tot))
if n_tot and n_ok >= max(2, int(np.ceil(0.7 * n_tot))):
    say("  -> 通过，下面的 BACH2 结果有解释价值。")
else:
    say("  -> 方向对不上，这台模拟没有判断力，BACH2 的数字不要用。")

say("\n--- BACH2 ---")
ko = res[res["label"] == "BACH2 KO"]; oe = res[res["label"] == "BACH2 OE"]
ctrl = res[res["label"].str.startswith("CTRL")]["score"].values
if len(ko):
    s_ko = float(ko["score"].iloc[0])
    p = (1 + np.sum(np.abs(ctrl) >= abs(s_ko) - 1e-12)) / (1 + len(ctrl))
    say("  KO score %+.4f | 对照 |score| 中位 %.4f 最大 %.4f (n=%d) | 经验 P = %.3f"
        % (s_ko, np.median(np.abs(ctrl)), np.max(np.abs(ctrl)), len(ctrl), p))
    say("  方向：%s" % ("朝终末效应（与文献预期一致）" if s_ko > 0 else "朝 stem（与预期相反）"))
    if len(oe):
        s_oe = float(oe["score"].iloc[0])
        say("  OE score %+.4f -> 镜像对照%s" % (s_oe, "通过（反号）" if s_ko * s_oe < 0
                                                else "失败（同号，读的是网络主模态）"))
    say("\n  合格线（跑前定的）：阳性对照方向对 + 镜像反号 + 经验 P<0.1 + score>0。")
    say("  四条全中 = 补充图里的方向性支持（不是定量预测，也不是机制证明）。")
    say("  经验 P 的下限是 1/(1+%d) = %.3f —— 到了下限就是到头了，不是没打中。"
        % (len(ctrl), 1 / (1 + len(ctrl))))

say("\n--- 全表（按 score 排）---")
say(res.sort_values("score", ascending=False).to_string(index=False, float_format="%+.4f"))

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = res.sort_values("score")
    col = ["#E64B35" if l.startswith("BACH2") else
           "#4DBBD5" if l.startswith("POS") else "grey" for l in d["label"]]
    fig, ax = plt.subplots(figsize=(6, 0.28 * len(d) + 1.2))
    ax.barh(range(len(d)), d["score"], color=col, height=.7)
    ax.set_yticks(range(len(d))); ax.set_yticklabels(d["label"], fontsize=7)
    ax.axvline(0, color="black", lw=.6)
    ax.set_xlabel("score = $\\Delta$TERM - $\\Delta$STEM  (read in naive CD8; >0 toward terminal)",
                  fontsize=7.5)
    ax.set_title("In-silico perturbation, naive CD8 readout (CellOracle)", fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(os.path.join(OUT_DIR, "V2b_perturbation.pdf"))
    say("\n图：%s/V2b_perturbation.pdf" % OUT_DIR)
except Exception as e:                                          # noqa: BLE001
    say("\n画图失败（不影响结果）：%s" % e)
say("\n写入 %s" % OUT_DIR)
