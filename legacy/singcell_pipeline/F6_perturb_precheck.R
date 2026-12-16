# ============================================================
# Pre-check for the in-silico perturbation readout
#
# WHY THE READOUT CHANGED
# -----------------------
# Both gates so far hung the readout on the EXPOSURE (mGFR, then age). Both
# failed: the CD8 embedding carries detected-gene count (rho 0.909, P at the
# permutation floor) and neither mGFR (0.224 / 0.212) nor age (-0.049 / 0.426).
#
# The readout should hang on the PHENOTYPE this paper has already validated:
# loss of naive CD8 T cells (Fig. 2, donor-level Spearman rho = 0.685,
# P = 0.014, n = 12). The perturbation question becomes
#
#   which of the chromatin-nominated factors, when deleted in silico, moves
#   CD8 cells along the naive -> memory direction?
#
# That needs no group contrast and no age axis. Each cell is its own control,
# so per-cell library depth cancels in the paired difference.
#
# WHAT THIS SCRIPT DECIDES
# ------------------------
# Whether the naive<->memory DIRECTION is usable as that readout, or is itself
# a detection axis. Naive T cells genuinely carry less RNA, so the pooled
# correlation between the direction and detected genes is expected to be large
# and is NOT the test - that would fail the direction for real biology.
# The decisive check is WITHIN each class: if the projection still tracks
# detected genes among memory cells alone, the direction is partly a detection
# axis and a token-removing perturbation would slide cells along it spuriously.
#
# DECISION RULE, fixed before running:
#   pass  = all four checks below -> write the pre-registration, spend the CPU.
#   fail  = any check fails -> the perturbation is reported as a DESCRIPTIVE
#           ranking in Supplementary only, with no P values, and does not enter
#           the main text. Not "the perturbation is wrong", but "its readout
#           cannot be separated from detection in this dataset".
#
#   check 1 (decisive) max(|r| within naive, |r| within memory) < 0.40
#   check 2            |cos(naive direction, depth direction)|  < 0.50
#   check 3            AUC of the direction for naive vs memory  >= 0.75
#   check 4            median leave-one-donor-out cosine         >= 0.80
#
# No permutation needed - these are descriptive properties of the embedding.
# Self-contained. Paste the whole file into R. Runtime ~1-2 min.
# ============================================================

suppressPackageStartupMessages({ library(Matrix) })

EXPORT <- path.expand("~/brain/HIAC_v2_output/REBUILD/F6/export")
OUTCSV <- path.expand("~/brain/HIAC_v2_output/REBUILD/F6/perturb_precheck.csv")
NPC <- 30L; NHVG <- 2000L; SEED <- 1L
R_MAX <- 0.40; COS_MAX <- 0.50; AUC_MIN <- 0.75; LOO_MIN <- 0.80
MIN_NAIVE <- 10L   # donors with fewer naive cells cannot contribute a within-donor difference
set.seed(SEED)

embed <- function(tag) {
  f   <- function(x) file.path(EXPORT, sprintf(x, tag))
  cnt <- as(Matrix::readMM(f("counts_%s.mtx")), "CsparseMatrix")
  rownames(cnt) <- readLines(f("genes_%s.tsv"))
  md <- read.csv(f("meta_%s.csv"), stringsAsFactors = FALSE)
  stopifnot(ncol(cnt) == nrow(md))
  tot <- Matrix::colSums(cnt); tot[tot == 0] <- 1
  ln  <- cnt; ln@x <- log1p(1e4 * ln@x / rep.int(tot, diff(ln@p)))
  n <- ncol(ln); mu <- Matrix::rowMeans(ln)
  v <- (Matrix::rowSums(ln * ln) - n * mu^2) / (n - 1)
  hv <- order(v, decreasing = TRUE)[seq_len(min(NHVG, nrow(ln)))]
  X <- as.matrix(ln[hv, , drop = FALSE])
  X <- (X - mu[hv]) / pmax(sqrt(v[hv]), 1e-8)
  X[X > 10] <- 10; X[X < -10] <- -10
  A <- t(X)
  sc <- if (requireNamespace("irlba", quietly = TRUE)) {
    s <- irlba::irlba(A, nv = NPC, maxit = 2000); s$u %*% diag(s$d)
  } else { s <- svd(A, nu = NPC, nv = 0); s$u %*% diag(s$d[seq_len(NPC)]) }
  sc <- sweep(sc, 2L, pmax(apply(sc, 2L, sd), 1e-8), "/")
  dimnames(sc) <- NULL
  list(sc = sc, md = md)
}

unitise <- function(w) w / sqrt(sum(w^2))

# naive<->memory direction: mean of the WITHIN-donor (naive mean - memory mean),
# so donor composition cannot create the direction. Donors with < MIN_NAIVE
# naive cells cannot contribute and are named.
naive_dir <- function(sc, md, drop_donor = NA_character_) {
  ds <- sort(unique(md$donor))
  # NB: ds[ds != NA] returns a vector of NAs in R, not ds. Guard explicitly.
  if (!is.na(drop_donor)) ds <- ds[ds != drop_donor]
  W <- list(); used <- character(0); skipped <- character(0)
  for (d in ds) {
    i <- which(md$donor == d & md$naive == 1L); j <- which(md$donor == d & md$naive == 0L)
    if (length(i) < MIN_NAIVE || length(j) < MIN_NAIVE) { skipped <- c(skipped, d); next }
    W[[length(W) + 1L]] <- colMeans(sc[i, , drop = FALSE]) - colMeans(sc[j, , drop = FALSE])
    used <- c(used, d)
  }
  if (!length(W)) stop("no donor had >= ", MIN_NAIVE,
                       " cells in BOTH classes; the direction cannot be defined")
  list(w = unitise(Reduce(`+`, W) / length(W)), used = used, skipped = skipped)
}

# cell-level depth direction: ridge of log10 detected genes on the PCs
depth_dir <- function(sc, md, lam = 1) {
  y <- log10(pmax(md$n_genes, 1)); y <- y - mean(y)
  Xc <- sweep(sc, 2L, colMeans(sc), "-")
  unitise(as.numeric(solve(crossprod(Xc) + lam * diag(ncol(sc)), crossprod(Xc, y))))
}

auc <- function(score, lab) {
  r <- rank(score); n1 <- sum(lab == 1L); n0 <- sum(lab == 0L)
  (sum(r[lab == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_arm <- function(tag, primary) {
  cat(sprintf("\n================ arm: %s (%s) ================\n",
              tag, if (primary) "PRIMARY" else "secondary"))
  E <- embed(tag); sc <- E$sc; md <- E$md
  lg <- log10(pmax(md$n_genes, 1))
  cat(sprintf("  %d cells (%d naive / %d memory), %d donors\n",
              nrow(sc), sum(md$naive == 1L), sum(md$naive == 0L),
              length(unique(md$donor))))

  ND <- naive_dir(sc, md); w <- ND$w
  cat(sprintf("  direction from %d donors: %s\n", length(ND$used),
              paste(ND$used, collapse = " ")))
  if (length(ND$skipped))
    cat(sprintf("  excluded (< %d cells in a class): %s\n", MIN_NAIVE,
                paste(ND$skipped, collapse = " ")))
  pr <- as.numeric(sc %*% w)

  # context: the pooled correlation. Expected to be large because naive T cells
  # carry less RNA. NOT the test.
  r_pool <- cor(pr, lg)
  r_nai  <- cor(pr[md$naive == 1L], lg[md$naive == 1L])
  r_mem  <- cor(pr[md$naive == 0L], lg[md$naive == 0L])
  r_dec  <- max(abs(c(r_nai, r_mem)))
  cat(sprintf("\n  pooled  r(projection, log10 genes) = %+.3f   (context only - naive cells\n", r_pool))
  cat("          really do carry less RNA, so this is expected to be large)\n")
  cat(sprintf("  check 1 within naive r = %+.3f | within memory r = %+.3f  -> max |r| = %.3f  [< %.2f]  %s\n",
              r_nai, r_mem, r_dec, R_MAX, ifelse(r_dec < R_MAX, "PASS", "FAIL")))

  wd <- depth_dir(sc, md); cs <- abs(sum(w * wd))
  cat(sprintf("  check 2 |cos(naive direction, depth direction)| = %.3f  [< %.2f]  %s\n",
              cs, COS_MAX, ifelse(cs < COS_MAX, "PASS", "FAIL")))

  a <- auc(pr, md$naive)
  cat(sprintf("  check 3 AUC naive vs memory along the direction = %.3f  [>= %.2f]  %s\n",
              a, AUC_MIN, ifelse(a >= AUC_MIN, "PASS", "FAIL")))

  DS <- sort(unique(md$donor))
  L <- vapply(DS, function(d) naive_dir(sc, md, drop_donor = d)$w, numeric(NPC))
  M <- crossprod(L); lo <- median(M[upper.tri(M)])
  cat(sprintf("  check 4 median leave-one-donor-out cosine = %.3f  [>= %.2f]  %s\n",
              lo, LOO_MIN, ifelse(lo >= LOO_MIN, "PASS", "FAIL")))

  # context for the perturbation design: per-donor spread along the direction,
  # i.e. how much room a displacement has to be detected in.
  pd <- tapply(pr, md$donor, function(z) c(mean(z), sd(z)))
  cat("\n  per-donor mean (sd) projection, for sizing the paired displacement:\n   ")
  cat(paste(sprintf("%s %.2f(%.2f)", names(pd), vapply(pd, `[`, 0, 1),
                    vapply(pd, `[`, 0, 2)), collapse = "  "), "\n")

  data.frame(arm = tag, primary = primary, n_cells = nrow(sc),
             n_donor_dir = length(ND$used),
             r_pooled = r_pool, r_naive = r_nai, r_memory = r_mem,
             c1_pass = r_dec < R_MAX,
             cos_depth = cs, c2_pass = cs < COS_MAX,
             auc = a, c3_pass = a >= AUC_MIN,
             loo_cos = lo, c4_pass = lo >= LOO_MIN,
             sd_within = median(vapply(pd, `[`, 0, 2)), stringsAsFactors = FALSE)
}

cat("\n>>> perturbation readout pre-check: is the naive<->memory direction usable? <<<\n")
res <- rbind(run_arm("ds", TRUE), run_arm("raw", FALSE))
dir.create(dirname(OUTCSV), recursive = TRUE, showWarnings = FALSE)
write.csv(res, OUTCSV, row.names = FALSE)

p <- res[res$primary, ]
ok <- p$c1_pass && p$c2_pass && p$c3_pass && p$c4_pass
cat("\n================ VERDICT (primary arm = ds) ================\n")
if (ok) {
  cat("  The naive<->memory direction is separable from detection.\n")
  cat("  -> Licensed: paired within-cell perturbation, donor as unit of\n")
  cat("     replication, tested against expression-matched control genes.\n")
  cat("  -> Next: the new pre-registration page (candidate TF list, control-gene\n")
  cat("     matching, null construction, cos_OE vs -cos_KO check, what counts as\n")
  cat("     positive) must be written and locked BEFORE the Geneformer run.\n")
} else {
  cat("  The direction cannot be separated from detection in this dataset.\n")
  cat("  -> The perturbation may still be RUN, but is reported as a descriptive\n")
  cat("     ranking in Supplementary with no P values, and does not enter the\n")
  cat("     main text or support any mechanistic claim.\n")
  cat("  -> This is a statement about the readout, not about the biology.\n")
}
cat("\n  Whatever the outcome: this does not revive an mGFR or age claim. Those\n")
cat("  two targets are closed (gate_summary_pca.csv, gate_summary_age.csv).\n")
cat(sprintf("\n  written: %s\n", OUTCSV))
