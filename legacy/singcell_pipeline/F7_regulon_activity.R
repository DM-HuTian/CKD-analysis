# ============================================================
# F7 - TF regulon activity in CD8 T cells, donor level
#
# The question F6 was trying to answer, asked a way that does not need a
# perturbation readout: does the TARGET PROGRAMME of a transcription factor
# change with kidney function?
#
# Why this should work where F6 did not:
#   - the readout is a gene-set score, not a direction in a learned embedding,
#     so there is no axis that can flip sign when you correct for detection
#   - donor is the unit of replication (12), not the cell
#   - the sequencing-depth batch is handled by permuting mGFR WITHIN batch,
#     so the null respects the confound instead of ignoring it
#
# Method: univariate linear model (the same thing decoupleR's run_ulm does),
# implemented directly so no new package is needed - only the network.
# For each TF, regress each donor's z-scored pseudobulk profile on that TF's
# signed target vector; the slope t-statistic is the donor's activity score.
#
# Calibration of the within-batch permutation, measured by simulation on this
# cohort's actual mGFR values and batch assignment (1500 runs each):
#   null                            5.4%   (plain permutation 5.4%)
#   activity driven by BATCH only   4.8%   (plain permutation 14.8%  <- inflated)
#   weak mGFR signal               27.7%   (plain 28.8%)
#   strong mGFR signal             97.7%   (plain 98.4%)
# So it removes the depth-batch false positives at almost no cost in power,
# because mGFR varies widely inside each batch.
#
# Paste into R. ~5-15 min, most of it loading the Seurat object.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

RDS      <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT      <- path.expand("~/brain/HIAC_v2_output/REBUILD/F7")
MIN_TARG <- 10      # TFs need at least this many targets among the tested genes
MIN_DET  <- 0.20    # genes must be detected in at least this fraction of CD8 cells
NPERM    <- 10000
SEED     <- 1
DEEP     <- c("HIGH4", "HIGH5", "HIGH6", "LOW6")   # the deep sequencing batch
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

## ---------------- 1. regulon network ----------------
# CollecTRI (signed, curated) if it can be fetched; MSigDB TFT (unsigned) if not.
net <- NULL
if (requireNamespace("decoupleR", quietly = TRUE)) {
  net <- tryCatch({
    n <- decoupleR::get_collectri(organism = "human", split_complexes = FALSE)
    data.frame(tf = n$source, target = n$target, mor = n$mor, stringsAsFactors = FALSE)
  }, error = function(e) { cat("CollecTRI fetch failed:", conditionMessage(e), "\n"); NULL })
}
if (is.null(net) && requireNamespace("msigdbr", quietly = TRUE)) {
  cat("falling back to MSigDB TFT (unsigned targets)\n")
  # msigdbr renamed its arguments at v10 and made the first positional argument
  # db_species (a 2-letter code), so try each signature with NAMED arguments.
  fetch <- function(...) tryCatch(msigdbr::msigdbr(...), error = function(e) NULL)
  m <- fetch(species = "Homo sapiens", collection = "C3", subcollection = "TFT:GTRD")
  if (is.null(m)) m <- fetch(db_species = "HS", species = "Homo sapiens",
                             collection = "C3", subcollection = "TFT:GTRD")
  if (is.null(m)) m <- fetch(species = "Homo sapiens", category = "C3",
                             subcategory = "TFT:GTRD")
  if (is.null(m)) stop("could not fetch MSigDB C3 TFT:GTRD; run ",
                       "as.data.frame(msigdbr::msigdbr_collections()) to see the names")
  sym <- if ("gene_symbol" %in% names(m)) m$gene_symbol else m$human_gene_symbol
  net <- data.frame(tf = sub("_TARGET_GENES$", "", m$gs_name),
                    target = sym, mor = 1, stringsAsFactors = FALSE)
}
if (is.null(net)) stop("no regulon network available. Install one of:\n",
                       '  BiocManager::install("decoupleR")   # preferred, signed CollecTRI\n',
                       '  install.packages("msigdbr")         # fallback, unsigned')
net <- unique(net[!is.na(net$target) & net$target != "", ])
cat(sprintf("network: %d TFs, %d edges\n", length(unique(net$tf)), nrow(net)))

## ---------------- 2. CD8 pseudobulk per donor ----------------
if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(RDS)
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
is_cd8 <- grepl("CD8 T cells", m$.sr)
cat(sprintf("CD8 cells: %d (naive %d / memory %d)\n", sum(is_cd8),
            sum(m$.sr == "Naive CD8 T cells"), sum(is_cd8 & m$.sr != "Naive CD8 T cells")))

cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
donors <- sort(unique(m$.donor))
mGFR   <- vapply(donors, function(d) as.numeric(m$mGFR[m$.donor == d][1]), numeric(1))
batch  <- ifelse(donors %in% DEEP, "Deep", "Shallow")
cat("donors:", paste(sprintf("%s(%.1f,%s)", donors, mGFR, substr(batch, 1, 1)),
                     collapse = " "), "\n")

pseudobulk <- function(keep) {
  P <- vapply(donors, function(d)
    Matrix::rowSums(cnt[, keep & m$.donor == d, drop = FALSE]), numeric(nrow(cnt)))
  det <- vapply(donors, function(d)
    Matrix::rowMeans(cnt[, keep & m$.donor == d, drop = FALSE] > 0), numeric(nrow(cnt)))
  P <- P[rowMeans(det) >= MIN_DET, , drop = FALSE]
  P <- t(t(P) / colSums(P)) * 1e6           # CPM, removes donor library-size
  L <- log2(P + 1)
  L[rowSums(is.finite(L)) == ncol(L) & apply(L, 1, sd) > 0, , drop = FALSE]
}

## ---------------- 3. activity: ULM, implemented directly ----------------
activity <- function(L) {
  Z <- t(scale(t(L)))                        # z-score each gene across donors
  tfs <- split(net, net$tf)
  res <- lapply(names(tfs), function(tf) {
    e <- tfs[[tf]]; e <- e[e$target %in% rownames(Z), ]
    if (nrow(e) < MIN_TARG) return(NULL)
    w <- setNames(numeric(nrow(Z)), rownames(Z))
    w[e$target] <- e$mor
    # slope t-statistic of lm(z ~ w), per donor, in closed form.
    # Zc centres each DONOR column: Z is z-scored per gene, so column means are
    # not zero and dropping the intercept biases the t-statistic.
    Zc <- sweep(Z, 2L, colMeans(Z), "-")
    wc <- w - mean(w); sxx <- sum(wc^2)
    b  <- as.numeric(crossprod(wc, Zc)) / sxx
    rss <- colSums((Zc - outer(wc, b))^2)
    se <- sqrt(rss / (nrow(Z) - 2) / sxx)
    setNames(b / se, colnames(Z))
  })
  names(res) <- names(tfs)
  do.call(rbind, res[!vapply(res, is.null, TRUE)])
}

## ---------------- 4. test, permuting mGFR WITHIN depth batch ----------------
test <- function(A) {
  r_act <- t(apply(A, 1, rank))
  mk <- function(strat) replicate(NPERM, {
    y <- mGFR
    if (strat) for (b in unique(batch)) {
      i <- which(batch == b); y[i] <- y[i[sample(length(i))]]
    } else y <- y[sample(length(y))]
    rank(y)
  })                                          # 12 x NPERM
  obs <- as.numeric(r_act %*% rank(mGFR))
  n <- ncol(A); cc <- n * (n + 1)^2 / 4; sc <- n * (n^2 - 1) / 12
  pv <- function(perm) (1 + rowSums(abs(r_act %*% perm - cc) >=
                                    abs(obs - cc) - 1e-9)) / (1 + NPERM)
  data.frame(
    TF = rownames(A), n_target = NA_integer_,
    rho = (obs - cc) / sc,
    P        = pv(mk(TRUE)),     # mGFR permuted WITHIN depth batch - the one to read
    P_nobatch = pv(mk(FALSE)),   # plain permutation, for comparison only
    mean_HIGH = rowMeans(A[, mGFR >= 50, drop = FALSE]),
    mean_LOW  = rowMeans(A[, mGFR <  50, drop = FALSE]),
    stringsAsFactors = FALSE)
}

run <- function(keep, tag) {
  cat(sprintf("\n================ %s ================\n", tag))
  L <- pseudobulk(keep)
  cat(sprintf("  %d genes x %d donors after detection filter\n", nrow(L), ncol(L)))
  A <- activity(L)
  cat(sprintf("  %d TFs with >= %d targets\n", nrow(A), MIN_TARG))
  r <- test(A)
  r$n_target <- vapply(r$TF, function(tf) sum(net$target[net$tf == tf] %in% rownames(L)), 0L)
  r$FDR <- p.adjust(r$P, "BH")
  r <- r[order(r$P), ]; r$subset <- tag
  cat(sprintf("  TFs at P < 0.05: %d (plain permutation would say %d) | FDR < 0.10: %d\n",
              sum(r$P < 0.05), sum(r$P_nobatch < 0.05), sum(r$FDR < 0.10)))
  cat(sprintf("\n  %-10s %7s %8s %7s %8s %9s %9s\n",
              "TF", "rho", "P", "FDR", "targets", "HIGH", "LOW"))
  for (i in seq_len(min(20, nrow(r)))) with(r[i, ],
    cat(sprintf("  %-10s %+7.3f %8.4f %7.3f %8d %+9.2f %+9.2f\n",
                TF, rho, P, FDR, n_target, mean_HIGH, mean_LOW)))
  r
}

res <- rbind(run(is_cd8, "CD8 (pooled)"),
             run(is_cd8 & m$.sr != "Naive CD8 T cells", "CD8 memory only"))
write.csv(res, file.path(OUT, "F7_regulon_activity.csv"), row.names = FALSE)

cat("\n---- reading the output ----\n")
cat("rho > 0: the TF's target programme is HIGHER when mGFR is higher,\n")
cat("         i.e. the programme is LOST as kidney function falls.\n")
cat("rho < 0: the programme is GAINED as kidney function falls.\n")
cat("P comes from permuting mGFR within the sequencing-depth batch, so a\n")
cat("significant TF cannot be explained by Deep vs Shallow. The cost is that\n")
cat("only within-batch contrast carries information: 4 deep and 8 shallow.\n")
cat(sprintf("\nwritten: %s\n", file.path(OUT, "F7_regulon_activity.csv")))
