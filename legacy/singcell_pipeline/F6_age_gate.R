# ============================================================
# F6 gate, target = chronological age
#
# WHY
# ---
# The first gate asked whether the CD8 embedding carries mGFR, because that is
# the paper's exposure. It failed: the embedding's dominant donor-level axis is
# detected-gene count (rho 0.909, P at the permutation floor), not mGFR
# (rho 0.224, P 0.212).
#
# But the phenotype under study is ageing, and age is a second donor-level
# target that was never tested. It is a cleaner target than mGFR here:
#
#   Spearman(age, median genes/cell) = +0.035  (P = 0.91)   <- orthogonal to depth
#   Spearman(mGFR, median genes/cell) = +0.210 (P = 0.51)
#   Spearman(age, Deep batch)        = -0.257  (P = 0.42)
#   Spearman(age, mGFR)              = -0.236  (P = 0.46)
#   age range 70-87 y, s.d. 6.5 y
#
# So if the embedding predicts age, that result CANNOT be explained by the
# sequencing-depth batch - which is exactly what sank the mGFR gate. Written
# down here before running, so it cannot be claimed after the fact.
#
# DECLARED TARGET SET (no fishing): age is the one new test. depth is the
# gate C reference. mGFR is reprinted from the previous run for comparison.
# No further targets will be tried on this embedding.
#
# WHAT A PASS WOULD AND WOULD NOT LICENSE
#   PASS -> the embedding carries chronological age. An in-silico perturbation
#           then has a validated donor-level readout, but the claim it supports
#           is about the ageing programme, NOT about kidney function. Saying
#           "perturbing X rescues the CKD phenotype" still needs the mGFR axis,
#           which failed.
#   FAIL -> the embedding carries no validated donor-level axis at all (neither
#           age nor mGFR) at 27 cells per donor. Perturbation then has no
#           donor-level readout, and the only remaining route is a within-cell
#           programme direction built from the Fig. 3 leading-edge genes.
#
# Statistics identical to HIAC-STAT-260928-003 + amendment A. Measured under
# the real cell-count configuration: null 0.0% | depth-only 0.0% | weak 0.5% |
# moderate 91% | strong 100%. Conservative and blind to weak effects.
# A failed gate means NOT DEMONSTRATED IN THIS COHORT, never "absent".
#
# Self-contained. Paste the whole file into R. Runtime ~3-6 min.
# ============================================================

suppressPackageStartupMessages({ library(Matrix) })

## ---------------- CONFIG (same as the mGFR gate) ----------------
EXPORT <- path.expand("~/brain/HIAC_v2_output/REBUILD/F6/export")
OUTCSV <- path.expand("~/brain/HIAC_v2_output/REBUILD/F6/gate_summary_age.csv")
NPERM <- 499L; NREP <- 25L; LAM <- 1.0; SEED <- 1L; MIN_K <- 20L
NPC <- 30L; NHVG <- 2000L; PC_UNIT_VAR <- TRUE
GATE_A_MAX <- 0.40; GATE_D_FLAG <- 0.70
set.seed(SEED)

# Donor age, from F1/Table1_demographics_corrected.csv (the corrected
# demographics file - graveyard #6; the superseded 0608 copy has wrong BMI but
# the same ages). Table 1's exact permutation P values reproduce from this file
# under the rank-sum statistic declared in the Fig. 1b legend:
#   mGFR 0.0022 | age 0.7879 | BMI 0.9372  -> matches the manuscript.
AGE <- c(HIGH1 = 83, HIGH2 = 70, HIGH3 = 85, HIGH4 = 75, HIGH5 = 71, HIGH6 = 75,
         LOW1  = 84, LOW2  = 72, LOW3  = 70, LOW4  = 87, LOW5  = 83, LOW6  = 74)

## ---------------- statistics (unchanged) ----------------
spear <- function(a, b) suppressWarnings(cor(a, b, method = "spearman"))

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

# Within one draw every donor contributes k cells, so donor means are
# identically distributed and permuting the target is exact. Do NOT pool the
# statistic across draws - amendment A measured that at 9.8% against a nominal
# 5%, because averaging overlapping draws undoes equal-n sampling.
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
    rhos[r] <- o; ps[r] <- (1 + sum(nu >= o - 1e-12)) / (1 + nperm)
  }
  list(rho = median(rhos), p = median(ps), frac = mean(ps < 0.05),
       pmin = min(ps), pmax = max(ps))
}

## ---------------- embedding (unchanged) ----------------
embed <- function(tag) {
  f   <- function(x) file.path(EXPORT, sprintf(x, tag))
  cnt <- as(Matrix::readMM(f("counts_%s.mtx")), "CsparseMatrix")
  rownames(cnt) <- readLines(f("genes_%s.tsv"))
  md <- read.csv(f("meta_%s.csv"), stringsAsFactors = FALSE)
  stopifnot(ncol(cnt) == nrow(md), length(unique(md$donor)) == 12L)
  tot <- Matrix::colSums(cnt); tot[tot == 0] <- 1
  ln  <- cnt; ln@x <- log1p(1e4 * ln@x / rep.int(tot, diff(ln@p)))
  n  <- ncol(ln); mu <- Matrix::rowMeans(ln)
  v  <- (Matrix::rowSums(ln * ln) - n * mu^2) / (n - 1)
  hv <- order(v, decreasing = TRUE)[seq_len(min(NHVG, nrow(ln)))]
  X  <- as.matrix(ln[hv, , drop = FALSE])
  X  <- (X - mu[hv]) / pmax(sqrt(v[hv]), 1e-8)
  X[X > 10] <- 10; X[X < -10] <- -10
  A  <- t(X)
  sc <- if (requireNamespace("irlba", quietly = TRUE)) {
    s <- irlba::irlba(A, nv = NPC, maxit = 2000); s$u %*% diag(s$d)
  } else { s <- svd(A, nu = NPC, nv = 0); s$u %*% diag(s$d[seq_len(NPC)]) }
  if (PC_UNIT_VAR) sc <- sweep(sc, 2L, pmax(apply(sc, 2L, sd), 1e-8), "/")
  dimnames(sc) <- NULL
  cat(sprintf("  %s embedding: %d cells x %d PCs (%d HVG)\n", tag, nrow(sc), NPC, length(hv)))
  list(sc = sc, md = md)
}

## ---------------- donor bookkeeping ----------------
by_donor <- function(sc, md, rows, AD) {
  d <- md$donor[rows]; pr <- AD[AD %in% d]
  list(dn = pr,
       cells = lapply(pr, function(x) sc[rows[d == x], , drop = FALSE]),
       age   = as.numeric(AGE[pr]),
       mGFR  = vapply(pr, function(x) md$mGFR[rows][d == x][1L], numeric(1)),
       depth = vapply(pr, function(x) mean(log10(pmax(md$n_genes[rows][d == x], 1))), numeric(1)),
       naive = vapply(pr, function(x) mean(md$naive[rows][d == x]), numeric(1)))
}
min_k_all <- function(md, rows, AD)
  as.integer(min(table(factor(md$donor[rows], levels = AD))))
donor_means <- function(cells, k, seed = SEED + 99L) {
  set.seed(seed)
  t(vapply(cells, function(C) colMeans(C[sample.int(nrow(C), k), , drop = FALSE]),
           numeric(ncol(cells[[1L]]))))
}
# descriptive direction for gates A / D(i) / E: ridge fit on all 12 donor means.
# Descriptive only - the TEST is gate B, which is leave-one-out plus permutation.
fit_dir <- function(dm, y, lam = LAM, drop = 0L) {
  i  <- seq_len(nrow(dm)); if (drop > 0L) i <- i[-drop]
  X  <- dm[i, , drop = FALSE]; mu <- colMeans(X); Xc <- sweep(X, 2L, mu, "-")
  al <- solve(Xc %*% t(Xc) + lam * diag(length(i)), y[i] - mean(y[i]))
  w  <- as.numeric(crossprod(Xc, al)); w / sqrt(sum(w^2))
}

## ---------------- one arm ----------------
run_arm <- function(tag, primary) {
  cat(sprintf("\n================ arm: %s (%s) ================\n",
              tag, if (primary) "PRIMARY" else "secondary"))
  E <- embed(tag); sc <- E$sc; md <- E$md
  AD <- sort(unique(md$donor))
  stopifnot(all(AD %in% names(AGE)))
  ra <- seq_len(nrow(sc)); rm_ <- which(md$naive == 0L)
  D  <- by_donor(sc, md, ra, AD); k <- min_k_all(md, ra, AD)
  cat(sprintf("  cells %d | smallest donor k = %d\n", nrow(sc), k))
  cat("  age by donor: ", paste(sprintf("%s=%d", D$dn, as.integer(D$age)),
                                collapse = " "), "\n", sep = "")
  cat(sprintf("  sanity: Spearman(age, donor mean log10 genes) = %+.3f",
              spear(D$age, D$depth)))
  cat(sprintf(" | Spearman(age, mGFR) = %+.3f\n", spear(D$age, D$mGFR)))
  stopifnot(length(D$dn) == 12L, k >= MIN_K)

  dm <- donor_means(D$cells, k)
  w  <- fit_dir(dm, D$age)
  proj <- as.numeric(sc %*% w)

  rA <- cor(proj, log10(pmax(md$n_genes, 1)))
  cat(sprintf("\n  gate A  r(age-direction projection, log10 genes) = %+.3f  [|r| < %.2f]  %s\n",
              rA, GATE_A_MAX, ifelse(abs(rA) < GATE_A_MAX, "PASS", "FAIL")))

  B  <- equal_n_test(D$cells, D$age,   k)   # the one new test
  Cc <- equal_n_test(D$cells, D$depth, k)   # gate C reference
  Mg <- equal_n_test(D$cells, D$mGFR,  k)   # printed for comparison
  cat(sprintf("  gate B  AGE    rho = %+.3f  median P = %.4f  [P < 0.05]  %s\n",
              B$rho, B$p, ifelse(B$p < 0.05, "PASS", "FAIL")))
  cat(sprintf("          per-draw P: min %.4f max %.4f, below 0.05 in %.0f%% of %d draws (descriptive)\n",
              B$pmin, B$pmax, 100 * B$frac, NREP))
  cat(sprintf("  gate C  depth  rho = %+.3f  median P = %.4f  [P_age <= P_depth]  %s\n",
              Cc$rho, Cc$p, ifelse(B$p <= Cc$p, "ok", "FAIL")))
  cat(sprintf("          mGFR   rho = %+.3f  median P = %.4f  (comparison, already reported)\n",
              Mg$rho, Mg$p))

  rD <- spear(as.numeric(dm %*% w), D$naive)
  km <- min_k_all(md, rm_, AD)
  cat(sprintf("\n  gate D  rho(donor age-direction, naive fraction) = %+.3f  [flag if |rho| > %.2f]  %s\n",
              rD, GATE_D_FLAG, ifelse(abs(rD) > GATE_D_FLAG, "FLAGGED", "ok")))
  if (km >= MIN_K) {
    Dm <- by_donor(sc, md, rm_, AD)
    Bm <- equal_n_test(Dm$cells, Dm$age, km)
    cat(sprintf("          memory-only (k = %d): rho = %+.3f  median P = %.4f -> %s\n",
                km, Bm$rho, Bm$p, ifelse(Bm$p < 0.05, "PASS", "FAIL")))
  } else {
    Bm <- list(rho = NA_real_, p = NA_real_)
    cat(sprintf("          memory-only: smallest donor %d cells (< %d) -> NOT ASSESSABLE\n", km, MIN_K))
  }

  W  <- vapply(seq_len(12L), function(i) fit_dir(dm, D$age, drop = i), numeric(NPC))
  cs <- crossprod(W)
  cat(sprintf("\n  gate E  median pairwise cosine of leave-one-out age directions = %.3f  (context only)\n",
              median(cs[upper.tri(cs)])))

  data.frame(arm = tag, primary = primary, n_cells = nrow(sc), k = k,
             A_r = rA, A_pass = abs(rA) < GATE_A_MAX,
             age_rho = B$rho, age_p = B$p, age_frac = B$frac,
             age_pmin = B$pmin, age_pass = B$p < 0.05,
             depth_rho = Cc$rho, depth_p = Cc$p, C_pass = B$p <= Cc$p,
             mGFR_rho = Mg$rho, mGFR_p = Mg$p,
             D_rho_naive = rD, D_mem_k = km, D_mem_rho = Bm$rho, D_mem_p = Bm$p,
             E_cos = median(cs[upper.tri(cs)]), stringsAsFactors = FALSE)
}

## ---------------- run ----------------
cat("\n>>> F6 gate, target = chronological age <<<\n")
cat("    age is orthogonal to depth in this cohort (rho = +0.035), so a pass\n")
cat("    here cannot be explained by the sequencing-depth batch.\n")
cat("    same machine: null 0.0% | weak 0.5% | moderate 91% | strong 100%\n")

res <- rbind(run_arm("ds", TRUE), run_arm("raw", FALSE))
dir.create(dirname(OUTCSV), recursive = TRUE, showWarnings = FALSE)
write.csv(res, OUTCSV, row.names = FALSE)

p <- res[res$primary, ]
cat("\n================ VERDICT (primary arm = ds) ================\n")
if (!p$age_pass) {
  cat("  Age is NOT DEMONSTRATED in this embedding either.\n")
  cat("  Combined with the mGFR run: the CD8 embedding carries no validated\n")
  cat("  donor-level axis at 27 cells per donor. In-silico perturbation has no\n")
  cat("  donor-level readout, so it is not run on an embedding axis.\n")
  cat("  Remaining route: a within-cell programme direction from the Fig. 3\n")
  cat("  leading-edge genes, paired design, donor as unit. Needs its own\n")
  cat("  pre-registration before running.\n")
  cat("  Wording: not demonstrated at this cell count. NOT 'absent'.\n")
} else if (!p$A_pass || !p$C_pass) {
  cat("  Age reached P < 0.05 but a depth check failed. Treat as unresolved,\n")
  cat("  not as a pass, and report both rows.\n")
} else {
  cat("  Age PASSES all three depth checks on the depth-matched arm.\n")
  cat("  -> the embedding carries chronological age but not mGFR.\n")
  cat("  -> perturbation gets an ageing readout, NOT a kidney-function one.\n")
  if (!is.na(p$D_mem_p))
    cat(sprintf("  -> memory-only %s: %s\n",
        ifelse(p$D_mem_p < 0.05, "also passes", "does not pass"),
        ifelse(p$D_mem_p < 0.05, "composition does not explain it",
               "write as consistent with the compositional shift")))
  cat("  Next step still needs a new pre-registration page (candidate TF list,\n")
  cat("  null construction, what counts as positive) BEFORE any run.\n")
}
cat("\n  Declared target set was age / depth / mGFR. No other target will be\n")
cat("  tried on this embedding, and no threshold or k will be adjusted.\n")
cat(sprintf("\n  written: %s\n", OUTCSV))
