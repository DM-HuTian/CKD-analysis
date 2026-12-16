#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ============================================================
# V2 — BACH2 虚拟扰动（CellOracle），带预先登记的对照与失败条件
#
# 问题：BACH2 在低 mGFR 的 CD8 里转录降低 3.8 倍。文献说 BACH2 的功能是
#       把 CD8 按在 naive/stem 状态上、约束终末分化。那么在网络层面，
#       把 BACH2 敲低，细胞状态是不是真的朝 effector 方向移动？
#
# 这个脚本会怎么失败（必须先写下来）
# ----------------------------------
# 边的权重是在我们自己的 RNA 上拟合的，所以 BACH2 的"靶基因"里混着任何
# 与 BACH2 共变的东西 —— 批次、亚群构成、全局丰度轴。如果不设对照，
# 任何 TF 敲低都会把细胞沿着 embedding 的主轴推，看起来都像"朝 effector"。
# 这正是 F13 犯过的错：null 选错了，于是所有集合都显著。
#
# 所以这里放三层对照，全部在跑之前定好：
#   阳性对照（方向已知）：TCF7 / LEF1 / FOXO1 敲低 应朝 effector
#                         PRDM1 / TBX21 / ZEB2 敲低 应朝 stem
#     -> 如果这些方向都对不上，这台模拟没有判断力，整张表作废。
#   阴性对照：在 (表达量, 网络出度) 二维上与 BACH2 最近邻的 N 个 TF，
#            排除 stem/effector 模块本身。BACH2 的分数必须跑出这个分布。
#   镜像对照：BACH2 过表达应当把符号翻过来。
#     -> 敲低与过表达同号 = 模拟读的是网络主模态，不是 BACH2。
#
# 读出：ΔTERM − ΔSTEM。正 = 朝终末效应，负 = 朝 stem。
#       被扰动的基因本身从模块里剔除（否则平凡循环）。
#
# 用法：
#   python V2_celloracle_bach2.py
# 安装：
#   conda create -n oracle -c conda-forge python=3.10 -y
#   conda activate oracle && pip install celloracle scanpy
# 约 20-40 分钟（扰动数 x embedding shift 估计）。
# ============================================================
import os
import sys
import warnings

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

warnings.filterwarnings("ignore")

IN_DIR = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V1_celloracle")
OUT_DIR = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/V2_celloracle")
os.makedirs(OUT_DIR, exist_ok=True)

# ---- 参数。BATCH_USE 决定用哪些细胞建网络 ----
# "Shallow" = 只用 8 个浅测序供者（3H/5L），3336 个细胞。深度同质。
#             **默认用这个**：V1 显示 HIGH 组有 16.1% 的深测序细胞而 LOW 组
#             只有 1.1%，而基因检出率对深度极敏感。把深细胞放进网络，
#             BACH2 的填补值里会混进一条"深度轴"，而这条轴与 group 共线。
# "all"     = 12 个供者全上。细胞多 13%，但把上面那条轴带进来。只作敏感性分析。
BATCH_USE = "Shallow"
N_CTRL = 10            # 阴性对照 TF 个数
N_PROP = 3             # 网络传播轮数（CellOracle 默认 3）
ALPHA = 10             # ridge 正则强度（CellOracle 默认 10）
DO_EMBEDDING_SHIFT = True   # 关掉可省一半时间，只看基因层面的 Δ
SEED = 1
np.random.seed(SEED)

# ---- 模块定义。预先定好，跑完不改 ----
STEM = ["TCF7", "LEF1", "SELL", "CCR7", "IL7R", "CD27", "CD28", "FOXO1",
        "MYB", "SATB1", "BACH2", "NOSIP", "ACTN1", "TXK", "MAL", "LRRN3",
        "PASK", "S1PR1", "BCL2", "FOXP1"]
TERM = ["PRDM1", "TBX21", "ZEB2", "KLRG1", "GZMB", "GZMH", "GNLY", "PRF1",
        "NKG7", "FGFBP2", "CX3CR1", "KLRD1", "EOMES", "GZMA", "CCL4",
        "CCL5", "ADGRG1", "TIGIT", "LAG3", "ID2"]

# 阳性对照：方向在文献里是明确的
POS_TO_EFFECTOR = ["TCF7", "LEF1", "FOXO1"]   # 敲低 -> 失去 stem 约束 -> 朝 effector
POS_TO_STEM = ["PRDM1", "TBX21", "ZEB2"]      # 敲低 -> 去掉终末驱动 -> 朝 stem
BLOCK = set(STEM) | set(TERM) | set(POS_TO_EFFECTOR) | set(POS_TO_STEM) | {
    "BACH2", "BATF", "JUN", "JUNB", "JUND", "FOS", "FOSB", "IRF4", "RUNX3",
    "GATA3", "STAT5A", "STAT5B", "MYC", "TOX", "NR4A1", "NFATC1", "KLF2"}


def say(*a):
    print(*a, flush=True)


# ============================================================
# 1. 读数据
# ============================================================
say("\n>>> V2 BACH2 虚拟扰动 <<<")
say("[1/7] 读 V1 导出的 CD8 数据 ...")

need = ["cd8_counts.mtx", "cd8_genes.txt", "cd8_cells.txt", "cd8_meta.csv"]
missing = [f for f in need if not os.path.exists(os.path.join(IN_DIR, f))]
if missing:
    sys.exit("缺文件 %s —— 先在 R 里跑 V1_export_cd8_for_celloracle.R" % missing)

try:
    import scanpy as sc
    import anndata as ad
except ImportError:
    sys.exit("没有 scanpy。pip install scanpy")

X = scipy.io.mmread(os.path.join(IN_DIR, "cd8_counts.mtx")).T.tocsr()  # 细胞 x 基因
genes = pd.read_csv(os.path.join(IN_DIR, "cd8_genes.txt"), header=None)[0].astype(str).values
cells = pd.read_csv(os.path.join(IN_DIR, "cd8_cells.txt"), header=None)[0].astype(str).values
meta = pd.read_csv(os.path.join(IN_DIR, "cd8_meta.csv"))
meta["cell"] = meta["cell"].astype(str)
meta = meta.set_index("cell").loc[cells]

adata = ad.AnnData(X=X, obs=meta.copy(), var=pd.DataFrame(index=genes))
adata.var_names_make_unique()
say("    %d 细胞 x %d 基因" % adata.shape)

if BATCH_USE != "all":
    keep = adata.obs["batch"].astype(str) == BATCH_USE
    adata = adata[keep].copy()
    say("    只用 %s 批次 -> %d 细胞" % (BATCH_USE, adata.n_obs))

say("    cluster: %s" % dict(adata.obs["cluster"].value_counts()))
if adata.obs["cluster"].nunique() < 2:
    sys.exit("只有一个 cluster，CellOracle 的 cluster-specific GRN 做不了")

# ============================================================
# 2. 预处理（按 CellOracle 文档的流程）
# ============================================================
# 流程与 CellOracle 官方 tutorial 一致，只插入"强制保留"一步。
say("[2/7] 预处理 ...")
sc.pp.filter_genes(adata, min_counts=1)
sc.pp.normalize_per_cell(adata, key_n_counts="n_counts_all")

filt = sc.pp.filter_genes_dispersion(adata.X, flavor="cell_ranger",
                                     n_top_genes=3000, log=False)
hvg = set(adata.var_names[filt.gene_subset])

# 强制保留：模块基因、BACH2、阳性对照。HVG 筛选可能把它们扔掉，而我们要读的
# 恰好是它们。这一步要在 Methods 里写明（它会轻微放宽 HVG 的定义）。
force = (set(STEM) | set(TERM) | set(POS_TO_EFFECTOR) | set(POS_TO_STEM)
         | {"BACH2"}) & set(adata.var_names)
keep_genes = [g for g in adata.var_names if g in hvg or g in force]
added = sorted(force - hvg)
say("    HVG %d + 强制保留 %d 个（%s）-> %d 基因"
    % (len(hvg), len(added), ",".join(added) if added else "无", len(keep_genes)))

adata = adata[:, keep_genes].copy()
sc.pp.normalize_per_cell(adata)
adata.raw = adata
adata.layers["raw_count"] = adata.raw.X.copy()   # CellOracle 用这一层
sc.pp.log1p(adata)
sc.pp.scale(adata)
sc.tl.pca(adata, svd_solver="arpack",
          n_comps=int(min(50, adata.n_obs - 1, adata.n_vars - 1)))
sc.pp.neighbors(adata, n_neighbors=15)
sc.tl.umap(adata)
adata.X = adata.layers["raw_count"].copy()
say("    UMAP 完成，%d 细胞 x %d 基因" % adata.shape)

if "BACH2" not in adata.var_names:
    sys.exit("BACH2 不在筛选后的基因里 —— 检出率太低，这个分析做不了")

# ============================================================
# 3. CellOracle 初始化 + base GRN
# ============================================================
say("[3/7] CellOracle 初始化，载入人类启动子 base GRN ...")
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
        except Exception as e:                      # noqa: BLE001
            say("    co.data.%s() 失败: %s" % (fn, e))
if base_GRN is None:
    say("    co.data 里可用的函数：%s"
        % [x for x in dir(co.data) if x.startswith("load")])
    sys.exit("拿不到自带的人类 base GRN。看上面这行，换对应的函数名。")

oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata=adata,
                                   cluster_column_name="cluster",
                                   embedding_name="X_umap")
oracle.import_TF_data(TF_info_matrix=base_GRN)
oracle.perform_PCA()

# 取累计解释方差到 70% 所需的 PC 数，夹在 [10, 50]。
# （tutorial 的二阶差分启发式在小数据上会崩，这个等价且可解释。）
ev = np.asarray(oracle.pca.explained_variance_ratio_)
n_comps = int(np.searchsorted(np.cumsum(ev), 0.70) + 1)
n_comps = int(np.clip(n_comps, 10, min(50, len(ev))))
k = max(int(0.025 * oracle.adata.n_obs), 10)
say("    kNN 填补：n_pca_dims=%d, k=%d" % (n_comps, k))
oracle.knn_imputation(n_pca_dims=n_comps, k=k, balanced=True,
                      b_sight=k * 8, b_maxl=k * 4, n_jobs=4)

# ---- 前置检验：填补后的 BACH2 还剩多少不是 cluster + batch ----
# BACH2 在 CD8 里只有 8% 的细胞检出（naive 18%，memory 4.5%）。kNN 填补
# 之后，它的值很可能就是"邻域有多 naive / 有多深"的一个代理。
# 如果 cluster + batch 能解释掉它几乎全部方差，那么"把 BACH2 置 0"
# 实际上是在翻 cluster 标签，传播出来的位移必然指向 naive->memory
# —— 正好是我们想找的答案，而理由是错的。所以这里先量一下。
_imp0 = oracle.adata.to_df(layer="imputed_count")
if "BACH2" in _imp0.columns:
    y = _imp0["BACH2"].values.astype(float)
    ob = oracle.adata.obs
    D = [np.ones(len(y))]
    for col in ("cluster", "batch"):
        if col in ob.columns and ob[col].nunique() > 1:
            lv = sorted(map(str, ob[col].unique()))[1:]
            for v in lv:
                D.append((ob[col].astype(str) == v).values.astype(float))
    D = np.column_stack(D)
    beta, *_ = np.linalg.lstsq(D, y, rcond=None)
    ss_res = float(np.sum((y - D @ beta) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
    say("    前置检验：填补后 BACH2 的方差被 cluster+batch 解释掉 R2 = %.3f" % r2)
    say("               非零细胞比例 %.1f%%，填补后均值 %.4f"
        % (100 * float((oracle.adata.to_df(layer="raw_count")["BACH2"] > 0).mean()),
           float(y.mean())))
    if r2 > 0.80:
        say("    >>> R2 > 0.80：扰动 BACH2 基本等于翻 cluster 标签。")
        say("    >>> 继续跑也只能得到循环的阳性。到此停下，不要用这个结果。")
        say("    >>> 如果一定要看，把下面这行的 r2 阈值改大 —— 但那是自欺。")
        sys.exit(2)
    elif r2 > 0.60:
        say("    >>> R2 在 0.60-0.80：边缘。结果只能作探索，且必须通过")
        say("        下面全部三层对照才有意义。")
    else:
        say("    >>> R2 < 0.60：BACH2 的填补值里有 cluster/batch 之外的结构，可以继续。")

# ============================================================
# 4. 拟合 GRN
# ============================================================
say("[4/7] 按 cluster 拟合 GRN（这步最慢）...")
links = oracle.get_links(cluster_name_for_GRN_unit="cluster",
                         alpha=ALPHA, verbose_level=0, n_jobs=4)
links.filter_links(p=0.001, weight="coef_abs", threshold_number=2000)
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=ALPHA, use_cluster_specific_TFdict=True)

reg = set(map(str, oracle.active_regulatory_genes))
say("    可作为扰动起点的 TF（active regulatory genes）：%d 个" % len(reg))
if "BACH2" not in reg:
    sys.exit("BACH2 不在 active_regulatory_genes 里 —— base GRN 里它没有"
             "通过筛选的靶基因。到此为止，不要硬做。")

# 网络出度，用来给阴性对照做匹配
deg = {}
for cl, df in links.filtered_links.items():
    vc = df["source"].astype(str).value_counts()
    for g, n in vc.items():
        deg[g] = deg.get(g, 0) + int(n)

imp = oracle.adata.to_df(layer="imputed_count")
mean_expr = imp.mean(axis=0)

# ============================================================
# 5. 选阴性对照：三维匹配 —— 表达量、网络出度、**亚群偏斜**
# ============================================================
# 第三维是这次加的，也是最要紧的一维。BACH2 的填补值在 naive 里是 memory 的
# 4 倍，所以任何"naive 高、memory 低"的基因，被敲低时都会把细胞往 memory 推。
# 只匹配表达量和出度的对照不具备这个性质，于是 BACH2 会轻松胜出 —— 赢的是
# 偏斜，不是调控。对照必须和 BACH2 一样偏斜，差异才归因到网络。
say("[5/7] 选阴性对照 TF（表达量 / 出度 / 亚群偏斜 三维匹配）...")

nai = (oracle.adata.obs["cluster"].astype(str) == "CD8_naive").values
skew = np.log2((imp[nai].mean(axis=0) + 1e-3) / (imp[~nai].mean(axis=0) + 1e-3))

cand = [g for g in reg if g not in BLOCK and g in mean_expr.index and deg.get(g, 0) > 0]
if len(cand) < N_CTRL:
    sys.exit("可用的阴性对照 TF 只有 %d 个，不够" % len(cand))

F = pd.DataFrame({
    "e": np.log1p(mean_expr[cand].values),
    "d": np.log1p([deg[g] for g in cand]),
    "s": skew[cand].values}, index=cand)
tgt = pd.Series({"e": np.log1p(mean_expr["BACH2"]),
                 "d": np.log1p(deg.get("BACH2", 0)),
                 "s": float(skew["BACH2"])})
sd = F.std(axis=0).replace(0, 1.0)
dist = (((F - tgt) / sd) ** 2).sum(axis=1)
CTRL = list(dist.sort_values().index[:N_CTRL])

say("    BACH2      均值 %.3f  出度 %3d  naive/mem 偏斜 %+.2f (log2)"
    % (mean_expr["BACH2"], deg.get("BACH2", 0), tgt["s"]))
for g in CTRL:
    say("      对照 %-10s 均值 %.3f  出度 %3d  偏斜 %+.2f  距离 %.2f"
        % (g, mean_expr[g], deg[g], skew[g], dist[g]))
say("    对照偏斜的中位 %+.2f vs BACH2 %+.2f —— 两者接近，对照才有效"
    % (float(np.median(skew[CTRL])), tgt["s"]))

# ============================================================
# 6. 跑扰动
# ============================================================
say("[6/7] 跑扰动 ...")

naive_mask = (oracle.adata.obs["cluster"].astype(str) == "CD8_naive").values
emb = oracle.adata.obsm["X_umap"]
axis = emb[~naive_mask].mean(axis=0) - emb[naive_mask].mean(axis=0)
axis = axis / (np.linalg.norm(axis) + 1e-12)   # naive -> memory 的单位向量
say("    naive->memory 轴（UMAP）：[%.3f, %.3f]" % (axis[0], axis[1]))

hi = float(np.percentile(imp["BACH2"].values, 99))
say("    BACH2 过表达用的值 = 观察分布的 99 分位 = %.3f" % hi)


def module_delta(delta, perturbed):
    """返回 (ΔSTEM, ΔTERM)，把被扰动的基因本身剔除。"""
    out = []
    for mod in (STEM, TERM):
        g = [x for x in mod if x in delta.columns and x != perturbed]
        out.append(float(delta[g].values.mean()) if g else np.nan)
    return out[0], out[1]


def run_one(gene, value, label):
    try:
        oracle.simulate_shift(perturb_condition={gene: float(value)},
                              n_propagation=N_PROP)
    except Exception as e:                          # noqa: BLE001
        say("    %-22s 跳过（%s）" % (label, e))
        return None
    sim = oracle.adata.to_df(layer="simulated_count")
    base = oracle.adata.to_df(layer="imputed_count")
    delta = sim - base
    d_stem, d_term = module_delta(delta, gene)

    shift = np.nan
    shift_naive = np.nan
    if DO_EMBEDDING_SHIFT:
        try:
            oracle.estimate_transition_prob(n_neighbors=200, knn_random=True,
                                            sampled_fraction=1, n_jobs=4)
            oracle.calculate_embedding_shift(sigma_corr=0.05)
            de = np.asarray(oracle.delta_embedding)
            proj = de @ axis
            shift = float(np.mean(proj))
            shift_naive = float(np.mean(proj[naive_mask]))
        except Exception as e:                      # noqa: BLE001
            say("      embedding shift 失败：%s" % e)

    row = dict(label=label, gene=gene, value=float(value),
               d_stem=d_stem, d_term=d_term, score=d_term - d_stem,
               shift_to_memory=shift, shift_to_memory_naive=shift_naive)
    say("    %-22s ΔSTEM %+.4f  ΔTERM %+.4f  score %+.4f  shift %+.4f"
        % (label, d_stem, d_term, row["score"],
           shift if shift == shift else float("nan")))
    return row


rows = []
rows.append(run_one("BACH2", 0.0, "BACH2 KO"))
rows.append(run_one("BACH2", hi, "BACH2 OE"))
for g in POS_TO_EFFECTOR:
    if g in reg:
        rows.append(run_one(g, 0.0, "POS->eff %s KO" % g))
for g in POS_TO_STEM:
    if g in reg:
        rows.append(run_one(g, 0.0, "POS->stem %s KO" % g))
for g in CTRL:
    rows.append(run_one(g, 0.0, "CTRL %s KO" % g))

res = pd.DataFrame([r for r in rows if r is not None])
res.to_csv(os.path.join(OUT_DIR, "V2_perturbation.csv"), index=False)

# ============================================================
# 7. 预先登记的判读
# ============================================================
say("\n[7/7] 判读")
say("=" * 72)


def get(label_prefix):
    s = res[res["label"].str.startswith(label_prefix)]
    return s["score"].values


say("\n--- 这台模拟有没有判断力（看阳性对照）---")
eff = res[res["label"].str.startswith("POS->eff")]
stm = res[res["label"].str.startswith("POS->stem")]
for _, r in pd.concat([eff, stm]).iterrows():
    want = "正(朝 effector)" if r["label"].startswith("POS->eff") else "负(朝 stem)"
    ok = (r["score"] > 0) if r["label"].startswith("POS->eff") else (r["score"] < 0)
    say("  %-22s score %+.4f  期望 %s  %s"
        % (r["label"], r["score"], want, "对" if ok else "**不对**"))

n_ok = int((eff["score"] > 0).sum() + (stm["score"] < 0).sum())
n_tot = len(eff) + len(stm)
say("\n  阳性对照 %d/%d 方向正确。" % (n_ok, n_tot))
if n_tot == 0 or n_ok < max(2, int(np.ceil(0.7 * n_tot))):
    say("  >>> 方向对不上。这台模拟没有判断力，下面 BACH2 的数字不要用。")
    say("  >>> 可能的原因：GRN 边太少/太噪，细胞数不够，或 cluster 划分太粗。")
else:
    say("  >>> 通过。模拟能把已知方向还原，下面的 BACH2 结果有解释价值。")

say("\n--- BACH2 ---")
ko = res[res["label"] == "BACH2 KO"]
oe = res[res["label"] == "BACH2 OE"]
ctrl = res[res["label"].str.startswith("CTRL")]["score"].values

if len(ko):
    s_ko = float(ko["score"].iloc[0])
    p = (1 + np.sum(np.abs(ctrl) >= abs(s_ko) - 1e-12)) / (1 + len(ctrl))
    say("  BACH2 KO  score %+.4f" % s_ko)
    say("  阴性对照 |score| 中位 %.4f，最大 %.4f（n=%d）"
        % (np.median(np.abs(ctrl)), np.max(np.abs(ctrl)), len(ctrl)))
    say("  经验 P（BACH2 是否跑出匹配对照的分布）= %.3f" % p)
    say("  方向：%s" % ("朝终末效应（与文献预期一致）" if s_ko > 0
                        else "朝 stem（与文献预期相反）"))
    if len(oe):
        s_oe = float(oe["score"].iloc[0])
        say("  BACH2 OE  score %+.4f" % s_oe)
        if s_ko * s_oe < 0:
            say("  >>> 镜像对照通过：敲低与过表达反号，模拟读到的是 BACH2 本身。")
        else:
            say("  >>> 镜像对照失败：敲低与过表达同号。模拟读的是网络主模态，")
            say("      不是 BACH2。这个结果不能用。")
    say("\n  合格线（跑之前定的）：阳性对照方向对 + 镜像反号 + P<0.1 + score>0。")
    say("  四条全中 = 可以作为补充图里的一个方向性支持（不是定量预测）。")
    say("  任何一条不中 = 如实写成阴性或不确定，不要调参数重跑。")

say("\n--- 各扰动的完整表 ---")
say(res.sort_values("score", ascending=False).to_string(index=False,
                                                        float_format="%+.4f"))

# 图
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = res.sort_values("score")
    col = ["#E64B35" if l.startswith("BACH2") else
           "#4DBBD5" if l.startswith("POS") else "grey"
           for l in d["label"]]
    fig, ax = plt.subplots(figsize=(6, 0.28 * len(d) + 1.2))
    ax.barh(range(len(d)), d["score"], color=col, height=.7)
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels(d["label"], fontsize=7)
    ax.axvline(0, color="black", lw=.6)
    ax.set_xlabel("score = $\\Delta$TERM - $\\Delta$STEM"
                  "   (>0: toward terminal effector)", fontsize=8)
    ax.set_title("In-silico perturbation, CD8 T cells (CellOracle)", fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "V2_perturbation.pdf"))
    say("\n图：%s/V2_perturbation.pdf" % OUT_DIR)
except Exception as e:                              # noqa: BLE001
    say("\n画图失败（不影响结果）：%s" % e)

say("\n写入 %s" % OUT_DIR)
