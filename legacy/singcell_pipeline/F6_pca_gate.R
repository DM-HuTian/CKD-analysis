# ============================================================
# F6 precursor gate — PCA embedding
#
# WHY THIS SCRIPT EXISTS
# ----------------------
# The pre-registered gate (HIAC-STAT-260928-003) asks one question: does a CD8
# embedding carry mGFR, or does it carry sequencing depth? It was written for a
# Geneformer embedding. This script runs the IDENTICAL statistical machine on a
# PCA embedding of the same two exported matrices, at ~1/60 of the cost.
#
# It is a precursor, not a substitute:
#   PASS  -> licenses nothing about Geneformer. It says the question is
#            answerable at n = 12 and the 3 h of CPU is worth spending.
#   FAIL  -> the cheap, fully transparent embedding cannot show the signal in
#            this cohort. A reason to stop; NOT evidence of absence.
#
# WRITTEN BEFORE SEEING ANY RESULT. Gates, thresholds, primary arm and stopping
# rule are copied unchanged from the pre-registration.
#
# ------------------------------------------------------------
# CALIBRATION CORRECTION (2026-09-29, before any result)
# ------------------------------------------------------------
# The pre-registration quotes "null 4.8%, strong-signal power 57%". Re-checking
# the simulation showed those numbers were measured with EQUAL cell counts per
# donor. The real export is 27..400 cells per donor, and cell count is itself
# correlated with mGFR (death cause 2). Re-measured under the real counts
# (12 donors, k = 27, 30 dims, NREP 25, NPERM 499, 1200-2000 runs):
#
#   scenario                      median-P rule (locked)
#   null, pure noise                 0.0%   <- conservative, not 4.8%
#   depth axis only                  0.0%   <- correctly rejected
#   weak per-cell signal   (0.15 SD) 0.5%
#   moderate per-cell sig. (0.30 SD) 91%
#   strong per-cell signal (0.60 SD) 100%
#
# So the locked test is MORE conservative than advertised and blind to weak
# effects. Read a FAIL as "no moderate-or-stronger per-cell axis is detectable
# with 27 cells per donor", not as "nothing there".
#
# The obvious way to buy power back — pool the statistic over the 25 draws and
# permute once — was tested and REJECTED as invalid: its null tail is 9.8%
# against a nominal 5%. Averaging the statistic over overlapping draws averages
# the donor means, which undoes equal-n sampling and lets donor cell count
# (correlated with mGFR) predict mGFR again. That is graveyard #7 re-entering
# through the aggregation step. With equal cell counts both rules sit at 4.5%,
# which is how the error was missed the first time. The locked rule stands.
# ------------------------------------------------------------
#
# Self-contained. Paste the whole file into R on the server.
# Runtime ~2-5 min. Needs only Matrix (irlba used if present, else svd).
# ============================================================

suppressPackageStartupMessages({ library(Matrix) })

## ---------------- CONFIG (locked) ----------------
EXPORT <- path.expand("~/brain/HIAC_v2_output/REBUILD/F6/export")
OUTCSV <- path.expand("~/brain/HIAC_v2_output/REBUILD/F6/gate_summary_pca.csv")

NPERM <- 499L   # permutations of the target; whole LOO redone for each
NREP  <- 25L    # equal-n subsample replicates
LAM   <- 1.0    # ridge penalty
SEED  <- 1L
MIN_K <- 20L    # smallest donor below this -> subset is NOT ASSESSABLE
GATE_A_MAX  <- 0.40   # |r| cell projection vs log10 detected genes
GATE_D_FLAG <- 0.70   # |rho| axis vs naive fraction: a flag, never a veto

# PCA-specific choices, fixed in advance:
NPC  <- 30L     # (1) embedding dimension; p > n_donors keeps the ridge in the
                #     dual form the calibration above was measured in.
NHVG <- 2000L   # (2) genes ranked by variance of log-normalised counts.
                #     Label-free: mGFR never enters the embedding.
PC_UNIT_VAR <- TRUE
                # (3) each PC standardised to unit variance, because the
                #     calibration above assumes unit-scale dimensions at
                #     LAM = 1. Leaving PC1's variance in would silently change
                #     the effective penalty and void it.
# Gate D memory-only reuses the full-CD8 PCA basis rather than refitting:
# Geneformer embeds each cell independently, so a cell's coordinates must not
# depend on which other cells are in the run.

set.seed(SEED)

## ---------------- statistics (unchanged from the pre-registration) ----------------

spear <- function(a, b) suppressWarnings(cor(a, b, method = "spearman"))

# leave-one-donor-out ridge, dual form for p >> n. No group label enters this.
loo_ridge <- function(dm, y, lam = LAM) {
  n <- length(y); pred <- numeric(n)
  for (i in seq_len(n)) {
    k  <- seq_len(n)[-i]
    X  <- dm[k, , drop = FALSE]; yy <- y[k]
    mu <- colMeans(X); ys <- mean(yy)
    Xc <- sweep(X, 2L, mu, "-")
    al <- solve(Xc %*% t(Xc) + lam * diag(n - 1L), yy - ys)
    pred[i] <- as.numeric(crossprod(dm[i, ] - mu, crossprod(Xc, al))) + ys
  }
  pred
}

# Donor means from k cells per donor, redrawn NREP times. Within one draw every
# donor contributes the same number of cells, so donor means are identically
# distributed and permuting the target is exact. The median of the per-draw P
# values is the locked criterion; do NOT replace it with a pooled statistic
# (see CALIBRATION CORRECTION above).
equal_n_test <- function(cells, target, k, nrep = NREP, nperm = NPERM, seed = SEED) {
  set.seed(seed)
  y <- as.numeric(target); n <- length(y); d <- ncol(cells[[1L]])
  rhos <- numeric(nrep); ps <- numeric(nrep)
  for (r in seq_len(nrep)) {
    dm <- t(vapply(cells, function(C)
      colMeans(C[sample.int(nrow(C), k), , drop = FALSE]), numeric(d)))
    st <- function(t) spear(loo_ridge(dm, t), t)
    o  <- st(y)
    nu <- vapply(seq_len(nperm), function(b) st(y[sample.int(n)]), numeric(1))
    rhos[r] <- o
    ps[r]   <- (1 + sum(nu >= o - 1e-12)) / (1 + nperm)
  }
  list(rho = median(rhos), p = median(ps), frac = mean(ps < 0.05),
       pmin = min(ps), pmax = max(ps))
}

## ---------------- embedding ----------------

embed <- function(tag) {
  f   <- function(x) file.path(EXPORT, sprintf(x, tag))
  cnt <- as(Matrix::readMM(f("counts_%s.mtx")), "CsparseMatrix")
  rownames(cnt) <- readLines(f("genes_%s.tsv"))
  md <- read.csv(f("meta_%s.csv"), stringsAsFactors = FALSE)
  stopifnot(ncol(cnt) == nrow(md), length(unique(md$donor)) == 12L)

  tot <- Matrix::colSums(cnt); tot[tot == 0] <- 1
  ln  <- cnt
  ln@x <- log1p(1e4 * ln@x / rep.int(tot, diff(ln@p)))

  n  <- ncol(ln)
  mu <- Matrix::rowMeans(ln)
  v  <- (Matrix::rowSums(ln * ln) - n * mu^2) / (n - 1)
  hv <- order(v, decreasing = TRUE)[seq_len(min(NHVG, nrow(ln)))]

  X <- as.matrix(ln[hv, , drop = FALSE])
  X <- (X - mu[hv]) / pmax(sqrt(v[hv]), 1e-8)
  X[X >  10] <-  10; X[X < -10] <- -10
  A <- t(X)                                   # cells x genes, gene-centred

  sc <- if (requireNamespace("irlba", quietly = TRUE)) {
    s <- irlba::irlba(A, nv = NPC, maxit = 2000); s$u %*% diag(s$d)
  } else {
    s <- svd(A, nu = NPC, nv = 0); s$u %*% diag(s$d[seq_len(NPC)])
  }
  if (PC_UNIT_VAR) sc <- sweep(sc, 2L, pmax(apply(sc, 2L, sd), 1e-8), "/")
  dimnames(sc) <- NULL
  cat(sprintf("  %s embedding: %d cells x %d PCs  (%d HVG)\n",
              tag, nrow(sc), ncol(sc), length(hv)))
  list(sc = sc, md = md)
}

## ---------------- donor bookkeeping ----------------

by_donor <- function(sc, md, rows, all_donors) {
  d <- md$donor[rows]
  present <- all_donors[all_donors %in% d]
  list(dn      = present,
       missing = setdiff(all_donors, present),
       cells   = lapply(present, function(x) sc[rows[d == x], , drop = FALSE]),
       mGFR    = vapply(present, function(x) md$mGFR[rows][d == x][1L], numeric(1)),
       depth   = vapply(present, function(x)
                        mean(log10(pmax(md$n_genes[rows][d == x], 1))), numeric(1)),
       naive   = vapply(present, function(x) mean(md$naive[rows][d == x]), numeric(1)))
}

# smallest donor count counted over ALL 12 donors (0 if a donor is absent)
min_k_all <- function(md, rows, all_donors) {
  tb <- table(factor(md$donor[rows], levels = all_donors))
  as.integer(min(tb))
}

# one equal-n draw, used by the descriptive gates A / D(i) / E
donor_means <- function(cells, k, seed = SEED + 99L) {
  set.seed(seed)
  t(vapply(cells, function(C) colMeans(C[sample.int(nrow(C), k), , drop = FALSE]),
           numeric(ncol(cells[[1L]]))))
}

contrast_axis <- function(dm, mGFR, drop = 0L) {
  i <- seq_len(nrow(dm)); if (drop > 0L) i <- i[-drop]
  colMeans(dm[i[mGFR[i] < 50], , drop = FALSE]) -
    colMeans(dm[i[mGFR[i] >= 50], , drop = FALSE])   # LOW - HIGH
}

## ---------------- one arm ----------------

run_arm <- function(tag, primary) {
  cat(sprintf("\n================ arm: %s  (%s) ================\n",
              tag, if (primary) "PRIMARY" else "secondary"))
  E  <- embed(tag); sc <- E$sc; md <- E$md
  AD <- sort(unique(md$donor))
  rows_all <- seq_len(nrow(sc))
  rows_mem <- which(md$naive == 0L)
  rows_nai <- which(md$naive == 1L)

  D <- by_donor(sc, md, rows_all, AD)
  k <- min_k_all(md, rows_all, AD)
  cat(sprintf("  donors %d | cells %d | smallest donor k = %d\n",
              length(D$dn), nrow(sc), k))
  cat("  per-donor cells: ",
      paste(sprintf("%s=%d", D$dn, vapply(D$cells, nrow, integer(1))),
            collapse = " "), "\n", sep = "")
  stopifnot(length(D$dn) == 12L, k >= MIN_K)

  dm   <- donor_means(D$cells, k)
  ax   <- contrast_axis(dm, D$mGFR); ax <- ax / sqrt(sum(ax^2))
  proj <- as.numeric(sc %*% ax)

  # ---- gate A: does the axis just read library depth? ----
  rA <- cor(proj, log10(pmax(md$n_genes, 1)))
  cat(sprintf("\n  gate A  r(cell projection, log10 genes) = %+.3f   [|r| < %.2f]  %s\n",
              rA, GATE_A_MAX, ifelse(abs(rA) < GATE_A_MAX, "PASS", "FAIL")))

  # ---- gate B: decisive ----
  B <- equal_n_test(D$cells, D$mGFR, k)
  cat(sprintf("  gate B  mGFR   rho = %+.3f  median P = %.4f  [P < 0.05]  %s\n",
              B$rho, B$p, ifelse(B$p < 0.05, "PASS", "FAIL")))
  cat(sprintf("          per-draw P: min %.4f  max %.4f  below 0.05 in %.0f%% of %d draws (descriptive)\n",
              B$pmin, B$pmax, 100 * B$frac, NREP))

  # ---- gate C: same machine, sequencing depth as the target ----
  Cc <- equal_n_test(D$cells, D$depth, k)
  cat(sprintf("  gate C  depth  rho = %+.3f  median P = %.4f  [P_mGFR <= P_depth]  %s\n",
              Cc$rho, Cc$p, ifelse(B$p <= Cc$p, "ok", "FAIL")))

  # ---- gate D: composition ----
  rD <- spear(as.numeric(dm %*% ax), D$naive)
  km <- min_k_all(md, rows_mem, AD)
  kn <- min_k_all(md, rows_nai, AD)
  cat(sprintf("\n  gate D  rho(donor axis, naive fraction) = %+.3f  [flag if |rho| > %.2f]  %s\n",
              rD, GATE_D_FLAG, ifelse(abs(rD) > GATE_D_FLAG, "FLAGGED", "ok")))
  if (km >= MIN_K) {
    Dm <- by_donor(sc, md, rows_mem, AD)
    Bm <- equal_n_test(Dm$cells, Dm$mGFR, km)
    cat(sprintf("          memory-only (k = %d): rho = %+.3f  median P = %.4f  -> %s\n",
                km, Bm$rho, Bm$p, ifelse(Bm$p < 0.05, "PASS", "FAIL")))
  } else {
    Bm <- list(rho = NA_real_, p = NA_real_)
    cat(sprintf("          memory-only: smallest donor has %d cells (< %d) -> NOT ASSESSABLE\n",
                km, MIN_K))
  }
  cat(sprintf("          naive-only:  smallest donor has %d cells (< %d) -> %s\n",
              kn, MIN_K,
              ifelse(kn >= MIN_K, "assessable", "NOT ASSESSABLE (pre-reg rule 4)")))

  # ---- gate E: context only ----
  axs <- vapply(seq_len(nrow(dm)), function(i) {
    a <- contrast_axis(dm, D$mGFR, drop = i); a / sqrt(sum(a^2))
  }, numeric(ncol(dm)))
  cs <- crossprod(axs)
  cat(sprintf("\n  gate E  median pairwise cosine of leave-one-out axes = %.3f  (context only)\n",
              median(cs[upper.tri(cs)])))

  data.frame(arm = tag, primary = primary, n_cells = nrow(sc), k = k,
             A_r = rA, A_pass = abs(rA) < GATE_A_MAX,
             B_rho = B$rho, B_p = B$p, B_frac = B$frac,
             B_pmin = B$pmin, B_pmax = B$pmax, B_pass = B$p < 0.05,
             C_rho = Cc$rho, C_p = Cc$p, C_pass = B$p <= Cc$p,
             D_rho_naive = rD, D_mem_k = km, D_mem_rho = Bm$rho, D_mem_p = Bm$p,
             D_naive_k = kn, E_cos = median(cs[upper.tri(cs)]),
             stringsAsFactors = FALSE)
}

## ---------------- run ----------------

cat("\n>>> F6 precursor gate — PCA embedding, pre-registered design <<<\n")
cat(sprintf("    NPC=%d NHVG=%d NPERM=%d NREP=%d LAM=%.1f SEED=%d\n",
            NPC, NHVG, NPERM, NREP, LAM, SEED))
cat("    measured under the real cell-count configuration:\n")
cat("      null 0.0% | depth-only 0.0% | weak 0.5% | moderate 91% | strong 100%\n")
cat("    the test is conservative and blind to weak effects. See header.\n")

res <- rbind(run_arm("ds",  TRUE),
             run_arm("raw", FALSE))

dir.create(dirname(OUTCSV), recursive = TRUE, showWarnings = FALSE)
write.csv(res, OUTCSV, row.names = FALSE)

p <- res[res$primary, ]
cat("\n================ VERDICT (primary arm = ds) ================\n")
if (!p$A_pass) {
  cat("  Gate A failed: the axis tracks library depth. STOP.\n")
} else if (!p$B_pass) {
  cat("  Gate B failed on the depth-matched arm.\n")
  cat("  Wording: NOT DEMONSTRATED IN THIS COHORT.\n")
  cat("  Not 'absent', not 'no effect'. This test cannot see a weak per-cell\n")
  cat("  effect at all (0.5% power) and is conservative by construction.\n")
  cat("  -> Supplementary Note 2, alongside pAge and hUSI.\n")
  cat("  -> Geneformer is then a speculative spend, not a planned analysis.\n")
} else if (!p$C_pass) {
  cat("  Gate B passed but depth is predicted at least as well. STOP.\n")
} else {
  cat("  Gates A + B + C passed on the depth-matched arm.\n")
  if (!is.na(p$D_mem_p) && p$D_mem_p >= 0.05)
    cat("  Gate D: memory-only did not pass -> write as 'consistent with the\n",
        "         compositional shift', NOT as a cell-intrinsic state.\n", sep = "")
  if (!is.na(p$D_mem_p) && p$D_mem_p <  0.05)
    cat("  Gate D: memory-only also passed -> composition does not explain it.\n")
  cat("  -> the Geneformer run is now worth its 3 h of CPU.\n")
}
cat("\n  Do not adjust a threshold, k, or the pooling and rerun. The stopping\n")
cat("  rule in HIAC-STAT-260928-003 is binding either way.\n")
cat(sprintf("\n  written: %s\n", OUTCSV))
