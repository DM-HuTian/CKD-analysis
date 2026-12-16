# ============================================================
# F6 step 0, part 2 — Geneformer gate checks, BEFORE any perturbation
#
# The question this answers is not "which gene is a hit" but "is the
# HIGH/LOW axis in Geneformer's embedding space a biological axis or a
# sequencing-depth axis". The shallow batch in this cohort has a median of
# 484-958 detected genes per cell, which is short for a 4096-token model,
# so a depth axis is the most likely failure mode.
#
#   gate 1  cell projection on the HIGH->LOW axis vs detected genes   |r| < 0.4
#   gate 2  donor-level axis score vs mGFR, n = 12                    P  < 0.05
#   gate 3  leave-one-donor-out axis stability, pairwise cosine       > 0.9
#
# Gate 1 or 2 failing means stop, as with pAge. No rescue attempts.
# Runs on the output of F6_step0_export.R. Self-contained.
#   python F6_step0_gate.py
# ============================================================
import os, sys, glob, pickle, warnings
import numpy as np, pandas as pd
import scipy.io, scipy.sparse as sp
from scipy.stats import spearmanr, pearsonr

warnings.filterwarnings("ignore")
EXPORT = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/F6/export")
WORK   = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/F6")
GF_HOME = os.environ.get("GF_HOME", os.path.expanduser("~/Geneformer"))
# prefer the local snapshot; fall back to the hub only if it is absent
MODEL  = os.environ.get("GF_MODEL", GF_HOME if os.path.isdir(GF_HOME) else "ctheodoris/Geneformer")
SUBF   = os.environ.get("GF_SUBFOLDER", "Geneformer-V2-104M")
os.makedirs(WORK, exist_ok=True)

print("\n>>> F6 step 0 — Geneformer gate checks <<<")

# ------------------------------------------------------------
# 1. assemble AnnData from the R export
# ------------------------------------------------------------
import anndata as ad
import geneformer
print("geneformer:", getattr(geneformer, "__version__", "unknown"),
      "| path:", os.path.dirname(geneformer.__file__))

X = scipy.io.mmread(os.path.join(EXPORT, "counts.mtx")).T.tocsr()   # -> cells x genes
genes = pd.read_csv(os.path.join(EXPORT, "genes.tsv"), header=None)[0].astype(str).values
meta  = pd.read_csv(os.path.join(EXPORT, "meta.csv"))
assert X.shape == (meta.shape[0], genes.shape[0]), (X.shape, meta.shape, genes.shape)
print(f"loaded {X.shape[0]} cells x {X.shape[1]} genes, {meta.donor.nunique()} donors")

GF_DIR = os.path.dirname(geneformer.__file__)
def find_asset(pattern):
    hits = sorted(glob.glob(os.path.join(GF_DIR, "**", pattern), recursive=True))
    return hits

name_dicts = find_asset("*gene_name_id*")
print("name->ensembl dicts available:", [os.path.basename(p) for p in name_dicts])
assert name_dicts, "no gene_name_id dict in the geneformer package; check the install"
# prefer the 95M (V2) dict when present
pick = next((p for p in name_dicts if "95" in os.path.basename(p)), name_dicts[0])
print("using:", os.path.basename(pick))
with open(pick, "rb") as f:
    name2id = pickle.load(f)

ens = np.array([name2id.get(g, "") for g in genes], dtype=object)
keep = ens != ""
print(f"genes mapped to ensembl: {keep.sum()} / {len(genes)} "
      f"({100*keep.sum()/len(genes):.1f}%)")

adata = ad.AnnData(X=X[:, keep], obs=meta.copy())
adata.var_names = genes[keep]
adata.var["ensembl_id"] = ens[keep]
adata.obs_names = meta["cell"].astype(str).values
adata.obs["n_counts"] = np.asarray(adata.X.sum(axis=1)).ravel()   # tokenizer requires this
adata.obs["donor"] = adata.obs["donor"].astype(str)
adata.obs["grp"]   = adata.obs["grp"].astype(str)

h5dir = os.path.join(WORK, "h5ad"); os.makedirs(h5dir, exist_ok=True)
h5 = os.path.join(h5dir, "cd8.h5ad")
adata.write_h5ad(h5)
print("wrote", h5)

# ------------------------------------------------------------
# 2. tokenize
# ------------------------------------------------------------
from geneformer import TranscriptomeTokenizer
attrs = {"donor": "donor", "grp": "grp", "mGFR": "mGFR",
         "n_genes": "n_genes", "naive": "naive"}
try:                                    # V2 settings
    tk = TranscriptomeTokenizer(attrs, nproc=8, model_input_size=4096, special_token=True)
    special = True
except TypeError:                       # older package, V1 defaults
    tk = TranscriptomeTokenizer(attrs, nproc=8)
    special = False
print("tokenizer special_token =", special)

tok_dir = os.path.join(WORK, "tokenized"); os.makedirs(tok_dir, exist_ok=True)
tk.tokenize_data(h5dir, tok_dir, "cd8", file_format="h5ad")

from datasets import load_from_disk
ds = load_from_disk(os.path.join(tok_dir, "cd8.dataset"))
print("tokenized:", ds)
lens = np.array(ds["length"])
print(f"token length: median {np.median(lens):.0f}, range {lens.min()}-{lens.max()}")

tok_dicts = find_asset("*token_dictionary*")
pick_t = next((p for p in tok_dicts if "95" in os.path.basename(p)), tok_dicts[0])
with open(pick_t, "rb") as f:
    tok2id = pickle.load(f)
PAD = tok2id.get("<pad>", 0)

# ------------------------------------------------------------
# 3. embed
# ------------------------------------------------------------
import torch
from transformers import BertModel
dev = "cuda" if torch.cuda.is_available() else "cpu"
print("device:", dev, "|", torch.cuda.get_device_name(0) if dev == "cuda" else "CPU, expect ~1 h")

try:
    model = BertModel.from_pretrained(MODEL, subfolder=SUBF)
    print("loaded", MODEL, "/", SUBF)
except Exception as e:
    print("subfolder load failed (%s); trying plain" % type(e).__name__)
    model = BertModel.from_pretrained(MODEL)
    print("loaded", MODEL)
model = model.to(dev).eval()

ids_all = ds["input_ids"]
order = np.argsort(lens)                      # sort by length: less padding
BS = 16 if dev == "cuda" else 4
cls_emb, mean_emb = [], []
with torch.no_grad():
    for s in range(0, len(order), BS):
        chunk = [ids_all[i] for i in order[s:s+BS]]
        L = max(len(c) for c in chunk)
        ids  = torch.full((len(chunk), L), PAD, dtype=torch.long)
        mask = torch.zeros((len(chunk), L), dtype=torch.long)
        for j, c in enumerate(chunk):
            ids[j, :len(c)] = torch.tensor(c); mask[j, :len(c)] = 1
        ids, mask = ids.to(dev), mask.to(dev)
        h = model(input_ids=ids, attention_mask=mask).last_hidden_state
        cls_emb.append(h[:, 0, :].float().cpu().numpy())
        mean_emb.append(((h * mask.unsqueeze(-1)).sum(1) /
                          mask.sum(1, keepdim=True)).float().cpu().numpy())
        if (s // BS) % 25 == 0:
            print(f"  {min(s+BS, len(order))}/{len(order)}", flush=True)

inv = np.argsort(order)
E = {"cls": np.vstack(cls_emb)[inv], "mean": np.vstack(mean_emb)[inv]}
obs = pd.DataFrame({"donor": ds["donor"], "grp": ds["grp"],
                    "mGFR": np.array(ds["mGFR"], float),
                    "n_genes": np.array(ds["n_genes"], float)})
np.save(os.path.join(WORK, "emb_cls.npy"), E["cls"])
np.save(os.path.join(WORK, "emb_mean.npy"), E["mean"])
obs.to_csv(os.path.join(WORK, "emb_obs.csv"), index=False)
print("embeddings:", E["cls"].shape)

# ------------------------------------------------------------
# 4. the three gates
# ------------------------------------------------------------
don = obs.groupby("donor").agg(mGFR=("mGFR", "first"), grp=("grp", "first")).reset_index()
don = don.sort_values("donor").reset_index(drop=True)
print("\ndonors:", len(don), "| HIGH", (don.grp == "HIGH").sum(), "LOW", (don.grp == "LOW").sum())

def donor_means(emb):
    return np.vstack([emb[(obs.donor == d).values].mean(0) for d in don.donor])

def build_axis(dm, mask_keep=None):
    """LOW minus HIGH centroid, each centroid the mean of donor means so that
    a donor with more cells cannot dominate."""
    g = don.grp.values
    k = np.ones(len(don), bool) if mask_keep is None else mask_keep
    a = dm[k & (g == "LOW")].mean(0) - dm[k & (g == "HIGH")].mean(0)
    return a / np.linalg.norm(a)

def cosine(a, b):
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))

PASS = {}
for tag in ["cls", "mean"]:
    emb = E[tag]
    dm  = donor_means(emb)
    ax  = build_axis(dm)
    proj = emb @ ax

    r_dep, p_dep = pearsonr(proj, obs.n_genes.values)
    rs_dep, _    = spearmanr(proj, obs.n_genes.values)
    dproj = np.array([proj[(obs.donor == d).values].mean() for d in don.donor])
    rho_g, p_g  = spearmanr(dproj, don.mGFR.values)
    loo = [build_axis(dm, np.arange(len(don)) != i) for i in range(len(don))]
    cs  = [cosine(loo[i], loo[j]) for i in range(len(loo)) for j in range(i+1, len(loo))]
    r_depth_gfr, p_depth_gfr = spearmanr(
        [obs.n_genes.values[(obs.donor == d).values].mean() for d in don.donor], don.mGFR.values)

    g1 = abs(r_dep) < 0.40
    g2 = p_g < 0.05
    g3 = min(cs) > 0.90
    PASS[tag] = (g1, g2, g3)

    print(f"\n=== embedding: {tag} ===")
    print(f"  gate 1  projection vs detected genes   r = {r_dep:+.3f} (rho {rs_dep:+.3f})"
          f"   {'PASS' if g1 else 'FAIL  <- this is a depth axis'}")
    print(f"  gate 2  donor axis score vs mGFR       rho = {rho_g:+.3f}, P = {p_g:.4f} (n={len(don)})"
          f"   {'PASS' if g2 else 'FAIL  <- model does not read mGFR'}")
    print(f"  gate 3  LOO axis cosine                min {min(cs):.3f}, median {np.median(cs):.3f}"
          f"   {'PASS' if g3 else 'FAIL  <- axis driven by single donors'}")
    print(f"  context  donor detected-genes vs mGFR  rho = {r_depth_gfr:+.3f}, P = {p_depth_gfr:.3f}"
          f"   (cohort-level value was rho 0.21, P 0.51)")
    pd.DataFrame({"donor": don.donor, "mGFR": don.mGFR, "grp": don.grp,
                  "axis_score": dproj}).to_csv(
        os.path.join(WORK, f"gate_donor_scores_{tag}.csv"), index=False)

# ------------------------------------------------------------
print("\n########## verdict ##########")
ok = {t: (v[0] and v[1]) for t, v in PASS.items()}
for t, v in PASS.items():
    print(f"  {t:5s} gate1 {'P' if v[0] else 'F'}  gate2 {'P' if v[1] else 'F'}  gate3 {'P' if v[2] else 'F'}")
if any(ok.values()):
    best = [t for t, v in ok.items() if v]
    print(f"\n  PROCEED with embedding: {', '.join(best)}")
    print("  next: targeted 20-gene in-silico perturbation with the two nulls")
else:
    print("\n  STOP. Gate 1 or 2 failed on both embeddings.")
    print("  This is the pAge / hUSI outcome: the model reads sequencing depth,")
    print("  not kidney function. Record it as a negative result and make F6 the")
    print("  mechanism schematic instead. Do not tune thresholds to rescue it.")
print("\nsaved ->", WORK)
