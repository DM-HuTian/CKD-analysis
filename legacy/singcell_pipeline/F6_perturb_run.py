#!/usr/bin/env python
# ============================================================
# F6 in-silico deletion on Geneformer-V2-104M, paired within-cell design.
#
# Question: which CD8 identity factors, when deleted in silico, move cells
# along the naive <-> memory direction?  Each cell is its own control, so
# library depth is identical in both arms of the comparison.
#
# EXPLORATORY. The pre-check showed the naive<->memory direction is entangled
# with detected-gene count within each class (r = +0.69 naive / -0.40 memory),
# so this run produces a RANKING, not P values. Written up as hypothesis-
# generating. See HIAC-STAT-260930-004.
#
# Two things are computed on the SAME forward passes, so nothing is prejudged:
#   - displacement along the raw naive<->memory direction
#   - displacement along a direction built after residualising each embedding
#     dimension on log10(detected genes) WITHIN class
# and, if the checkpoint has a CLS token, both mean-pooled and CLS embeddings.
# Four columns per perturbation; pick which to read afterwards.
#
#   source ~/envs/gf/bin/activate
#   nohup python F6_perturb_run.py > ~/f6_perturb.log 2>&1 &
#   tail -f ~/f6_perturb.log
#
# Resumable: per-gene results are appended as they finish; re-running skips
# genes already present in the output file.
# ============================================================
import os, sys, glob, pickle, time, csv
import numpy as np
import scipy.io, scipy.sparse
import torch
from transformers import AutoModel

EXPORT   = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/F6/export")
OUTDIR   = os.path.expanduser("~/brain/HIAC_v2_output/REBUILD/F6")
ARM      = "ds"                 # primary arm (depth matched)
CELLS_PER_DONOR = 40
N_CONTROL       = 60
MIN_DETECT      = 0.10          # a gene must be detected in >= this fraction
SEED     = 1
THREADS  = 2

# candidates, pre-declared from T-cell identity biology (not from this data set)
CANDIDATES = {
    "BACH2":  "naive/memory identity guardian; expect shift toward memory",
    "TCF7":   "naive/stem identity; expect shift toward memory",
    "LEF1":   "naive identity, partner of TCF7; expect shift toward memory",
    "TBX21":  "effector driver (T-bet); expect shift toward naive",
    "PRDM1":  "terminal effector (BLIMP1); expect shift toward naive",
}
OVEREXPRESS = ["BACH2", "TBX21"]   # cos_OE vs -cos_KO check (graveyard #4)

rng = np.random.default_rng(SEED)
torch.set_num_threads(THREADS)
os.makedirs(OUTDIR, exist_ok=True)
OUT_LONG = os.path.join(OUTDIR, f"perturb_displacement_{ARM}.csv")
OUT_META = os.path.join(OUTDIR, f"perturb_runinfo_{ARM}.csv")


def log(*a):
    print(f"[{time.strftime('%H:%M:%S')}]", *a, flush=True)


# ---------------- dictionaries ----------------
def find_dicts():
    hub = os.path.expanduser("~/.cache/huggingface/hub")
    out = {}
    for key, pat in (("token", "token_dictionary_gc104M.pkl"),
                     ("median", "gene_median_dictionary_gc104M.pkl"),
                     ("name", "gene_name_id_dict_gc104M.pkl")):
        hits = glob.glob(os.path.join(hub, "**", pat), recursive=True)
        if not hits:
            sys.exit(f"missing dictionary {pat} - re-run the snapshot_download step")
        out[key] = hits[0]
    return out


D = find_dicts()
token_dict  = pickle.load(open(D["token"], "rb"))
median_dict = pickle.load(open(D["median"], "rb"))
name_dict   = pickle.load(open(D["name"], "rb"))
log(f"token_dict {len(token_dict)} | median_dict {len(median_dict)} | name_dict {len(name_dict)}")

SPECIAL = {k: v for k, v in token_dict.items() if isinstance(k, str) and k.startswith("<")}
log("special tokens:", SPECIAL)
CLS = token_dict.get("<cls>"); EOS = token_dict.get("<eos>")
PAD = token_dict.get("<pad>", 0)
log(f"using CLS={CLS} EOS={EOS} PAD={PAD}")
if CLS is None:
    log("no CLS token in this checkpoint -> the d_cls_* columns "
        "duplicate the mean-pooled ones")

# ---------------- data ----------------
log("reading export")
cnt = scipy.io.mmread(os.path.join(EXPORT, f"counts_{ARM}.mtx")).tocsc()
symbols = [l.strip() for l in open(os.path.join(EXPORT, f"genes_{ARM}.tsv"))]
meta = list(csv.DictReader(open(os.path.join(EXPORT, f"meta_{ARM}.csv"))))
assert cnt.shape[0] == len(symbols) and cnt.shape[1] == len(meta)
log(f"{cnt.shape[0]} genes x {cnt.shape[1]} cells")

# symbol -> ensembl -> token, keeping only genes the model knows
sym2ens = {s: name_dict[s] for s in symbols if s in name_dict}
keep_idx, keep_tok, keep_med, keep_sym = [], [], [], []
for i, s in enumerate(symbols):
    e = sym2ens.get(s)
    if e is not None and e in token_dict and e in median_dict and median_dict[e] > 0:
        keep_idx.append(i); keep_tok.append(token_dict[e])
        keep_med.append(median_dict[e]); keep_sym.append(s)
keep_idx = np.asarray(keep_idx)
keep_tok = np.asarray(keep_tok, dtype=np.int64)
keep_med = np.asarray(keep_med, dtype=np.float64)
log(f"genes mapped to tokens: {len(keep_idx)} / {len(symbols)} "
    f"({100*len(keep_idx)/len(symbols):.1f}%)")
sym_row = {s: r for r, s in enumerate(keep_sym)}

X = cnt[keep_idx, :].tocsc()            # genes(mapped) x cells
detect = np.asarray((X > 0).sum(axis=1)).ravel() / X.shape[1]

# ---------------- cell selection ----------------
donors = np.array([m["donor"] for m in meta])
naive  = np.array([int(m["naive"]) for m in meta])
ngenes = np.array([float(m["n_genes"]) for m in meta])
sel = []
for d in sorted(set(donors)):
    idx = np.where(donors == d)[0]
    take = idx if len(idx) <= CELLS_PER_DONOR else rng.choice(idx, CELLS_PER_DONOR, replace=False)
    sel.append(np.sort(take))
    log(f"  {d}: {len(idx)} cells -> {len(take)} perturbed")
sel = np.concatenate(sel)
Xsel = np.asarray((X[:, sel] > 0).todense())   # genes x selected cells
log(f"perturbing {len(sel)} cells; baseline embeddings for all {X.shape[1]}")

# ---------------- rank-value encoding ----------------
def encode(cell):
    """ordered token list for one cell, highest normalised rank first"""
    s, e = X.indptr[cell], X.indptr[cell + 1]
    rows = X.indices[s:e]; vals = X.data[s:e].astype(np.float64)
    if rows.size == 0:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    v = (vals / vals.sum()) / keep_med[rows]
    o = np.argsort(-v, kind="stable")
    return keep_tok[rows[o]], rows[o]          # tokens, and the gene rows behind them


def wrap(tokens, maxlen):
    t = tokens[:maxlen - (CLS is not None) - (EOS is not None)]
    if CLS is not None: t = np.concatenate(([CLS], t))
    if EOS is not None: t = np.concatenate((t, [EOS]))
    return t


# ---------------- model ----------------
mdir = glob.glob(os.path.expanduser(
    "~/.cache/huggingface/hub/**/Geneformer-V2-104M"), recursive=True)
if not mdir: sys.exit("model dir not found")
model = AutoModel.from_pretrained(mdir[0]); model.eval()
MAXLEN = model.config.max_position_embeddings
log(f"model loaded, max len {MAXLEN}")


@torch.inference_mode()
def embed(seqs, bs=8):
    """seqs: list of 1-D token arrays -> (n, 2, hidden): [mean-pooled, CLS]"""
    out = []
    for i in range(0, len(seqs), bs):
        chunk = [wrap(s, MAXLEN) for s in seqs[i:i + bs]]
        L = max(len(c) for c in chunk)
        ids = np.full((len(chunk), L), PAD, dtype=np.int64)
        msk = np.zeros((len(chunk), L), dtype=np.int64)
        for j, c in enumerate(chunk):
            ids[j, :len(c)] = c; msk[j, :len(c)] = 1
        h = model(input_ids=torch.from_numpy(ids),
                  attention_mask=torch.from_numpy(msk)).last_hidden_state
        m = torch.from_numpy(msk).unsqueeze(-1).float()
        pooled = (h * m).sum(1) / m.sum(1)                 # never pooler_output
        cls = h[:, 0, :] if CLS is not None else pooled
        out.append(torch.stack([pooled, cls], 1).numpy())
    return np.concatenate(out, 0)


# ---------------- baseline ----------------
log("baseline embeddings ...")
t0 = time.time()
base_seq = [encode(c)[0] for c in range(X.shape[1])]
B = embed(base_seq)
log(f"baseline done in {(time.time()-t0)/60:.1f} min, shape {B.shape}")

# ---------------- two directions, per embedding variant ----------------
def direction(E, resid):
    """within-donor (naive mean - memory mean), averaged over donors"""
    Z = E.copy()
    if resid:                                   # residualise on log10 genes, within class
        lg = np.log10(np.maximum(ngenes, 1))
        for cls_ in (0, 1):
            m = naive == cls_
            x = np.c_[np.ones(m.sum()), lg[m]]
            beta, *_ = np.linalg.lstsq(x, Z[m], rcond=None)
            Z[m] = Z[m] - x @ beta
    ws = []
    for d in sorted(set(donors)):
        i = (donors == d) & (naive == 1); j = (donors == d) & (naive == 0)
        if i.sum() < 10 or j.sum() < 10: continue
        ws.append(Z[i].mean(0) - Z[j].mean(0))
    w = np.mean(ws, 0); return w / np.linalg.norm(w), len(ws)


DIRS = {}
for vi, vname in enumerate(("meanpool", "cls")):
    for resid in (False, True):
        w, nd = direction(B[:, vi, :], resid)
        DIRS[(vname, "resid" if resid else "raw")] = w
        log(f"direction {vname}/{'resid' if resid else 'raw'}: from {nd} donors")
COLS = list(DIRS.keys())

# ---------------- gene panel ----------------
cand = [g for g in CANDIDATES if g in sym_row and detect[sym_row[g]] >= MIN_DETECT]
drop = [g for g in CANDIDATES if g not in cand]
for g in drop:
    r = sym_row.get(g)
    log(f"  NOT TESTABLE: {g} (" + ("not in model vocabulary" if r is None
        else f"detected in {100*detect[r]:.1f}% of cells, < {100*MIN_DETECT:.0f}%") + ")")
cand_rows = [sym_row[g] for g in cand]
pool = [r for r in range(len(keep_sym)) if r not in set(cand_rows) and detect[r] >= MIN_DETECT]
# match controls on detection rate: sample evenly across deciles of the candidates' range
if not cand_rows:
    sys.exit("no candidate gene passed the detection filter - nothing to run")
lo, hi = min(detect[cand_rows]), max(detect[cand_rows])
band = [r for r in pool if lo * 0.5 <= detect[r] <= min(1.0, hi * 1.5)] or pool
ctrl_rows = list(rng.choice(band, min(N_CONTROL, len(band)), replace=False))
log(f"candidates: {cand}")
log(f"controls: {len(ctrl_rows)} genes, detection {detect[ctrl_rows].min():.2f}-"
    f"{detect[ctrl_rows].max():.2f} (candidates {lo:.2f}-{hi:.2f})")

PANEL = ([(keep_sym[r], r, "candidate") for r in cand_rows] +
         [(keep_sym[r], r, "control") for r in ctrl_rows] +
         [(g, sym_row[g], "overexpress") for g in OVEREXPRESS if g in cand])

done = set()
if os.path.exists(OUT_LONG):
    done = {row["gene"] + "|" + row["kind"] for row in csv.DictReader(open(OUT_LONG))}
    log(f"resuming: {len(done)} gene/kind combinations already done")
else:
    with open(OUT_LONG, "w", newline="") as f:
        csv.writer(f).writerow(["gene", "kind", "cell", "donor", "naive", "n_genes"] +
                               [f"d_{v}_{k}" for v, k in COLS])

n_pass = sum(int(Xsel[r].sum()) for _, r, _ in PANEL)
log(f"panel: {len(PANEL)} genes, ~{n_pass:,} forward passes "
    f"-> ~{n_pass/2.76/3600:.1f} h at 2.76 passes/s")

# ---------------- perturb ----------------
for gi, (gname, grow, kind) in enumerate(PANEL, 1):
    if f"{gname}|{kind}" in done:
        continue
    gtok = keep_tok[grow]
    cells = (list(sel[Xsel[grow]]) if kind != "overexpress" else list(sel))
    if not cells:
        log(f"  [{gi}/{len(PANEL)}] {gname} ({kind}): detected in 0 selected cells, skipped")
        continue
    seqs = []
    for c in cells:
        t = base_seq[c]
        if kind == "overexpress":
            t = np.concatenate(([gtok], t[t != gtok]))          # move to rank 1
        else:
            t = t[t != gtok]                                    # delete
        seqs.append(t)
    t0 = time.time()
    E = embed(seqs)
    rows = []
    for k, c in enumerate(cells):
        delta = E[k] - B[c]                                     # (2, hidden)
        vals = [float(delta[0 if v == "meanpool" else 1] @ DIRS[(v, kk)])
                for v, kk in COLS]
        rows.append([gname, kind, meta[c]["cell"], donors[c], int(naive[c]),
                     float(ngenes[c])] + vals)
    with open(OUT_LONG, "a", newline="") as f:
        csv.writer(f).writerows(rows)
    log(f"  [{gi}/{len(PANEL)}] {gname} ({kind}): {len(cells)} cells, "
        f"{(time.time()-t0):.0f}s, mean d_meanpool_raw = "
        f"{np.mean([r[6] for r in rows]):+.4f}")

with open(OUT_META, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["key", "value"])
    for k, v in (("arm", ARM), ("cells_per_donor", CELLS_PER_DONOR),
                 ("n_cells_perturbed", len(sel)), ("n_cells_baseline", X.shape[1]),
                 ("n_controls", len(ctrl_rows)), ("min_detect", MIN_DETECT),
                 ("candidates", ";".join(cand)), ("not_testable", ";".join(drop)),
                 ("cls_token", str(CLS)), ("seed", SEED),
                 ("embedding", "mean of last_hidden_state over non-pad tokens; "
                               "pooler_output NOT used (randomly initialised)")):
        w.writerow([k, v])
log(f"done -> {OUT_LONG}")
