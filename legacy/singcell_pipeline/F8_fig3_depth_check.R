# ============================================================
# F8 - does the Fig. 3 senescence-stress programme survive depth control?
#
# This is the one open risk on the main narrative. Two questions, and the
# second one only became obvious after F7:
#
#   Q1  Is each named gene set related to mGFR beyond the sequencing-depth
#       batch?  -> permute mGFR WITHIN batch (the machine calibrated in F7:
#       4.8% when the signal is batch-only, vs 14.8% for a plain permutation,
#       at almost no cost in power).
#
#   Q2  Is it SPECIFIC?  F7 found that 70% of 351 TF target sets move the same
#       way with mGFR - there is one global donor-level axis in CD8, and any
#       gene set will ride it. So "SASP correlates with mGFR" is not by itself
#       evidence about SASP. Q2 compares each real set against 2000 random sets
#       matched on size AND on mean-expression decile.
#
# Reading the two together:
#   Q1 small, Q2 small   -> the set tracks mGFR specifically. Holds up.
#   Q1 small, Q2 ~0.5    -> the set rides the global axis. The enrichment is
#                           real but says nothing about THAT programme.
#   Q1 large             -> not separable from the depth batch.
#
# No Bioconductor needed: base R + msigdbr. Paste into R, ~5-15 min.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

RDS     <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT     <- path.expand("~/brain/HIAC_v2_output/REBUILD/F8")
MIN_DET <- 0.20
NPERM   <- 10000      # within-batch permutations of mGFR
NRAND   <- 2000       # expression-matched random gene sets
SEED    <- 1
DEEP    <- c("HIGH4", "HIGH5", "HIGH6", "LOW6")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

# the sets named in the manuscript, matched loosely so MSigDB renames don't bite
WANT <- c(
  GCN2_ISR   = "EIF2AK4|GCN2.*AMINO_ACID",
  SASP       = "SENESCENCE_ASSOCIATED_SECRETORY",
  SenMayo    = "SAUL_SEN_MAYO",
  NFKB       = "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  AgeingUp   = "MA_RAT_AGING_UP",
  OxStressSen= "OXIDATIVE_STRESS_INDUCED_SENESCENCE",
  p53_G1     = "P53_DEPENDENT_G1_DNA_DAMAGE",
  ChemStress = "CELLULAR_RESPONSE_TO_CHEMICAL_STRESS",
  Hypoxia    = "HALLMARK_HYPOXIA")

## ---------------- gene sets ----------------
fetch <- function(...) tryCatch(msigdbr::msigdbr(...), error = function(e) NULL)
grab <- function(coll, sub = NULL) {
  a <- list(species = "Homo sapiens", collection = coll)
  if (!is.null(sub)) a$subcollection <- sub
  m <- do.call(fetch, a)
  if (is.null(m)) m <- do.call(fetch, c(list(db_species = "HS"), a))
  if (is.null(m)) {
    b <- list(species = "Homo sapiens", category = coll)
    if (!is.null(sub)) b$subcategory <- sub
    m <- do.call(fetch, b)
  }
  m
}
mm <- do.call(rbind, lapply(list(list("H", NULL), list("C2", "CP:REACTOME"),
                                 list("C2", "CGP")),
                            function(x) { m <- grab(x[[1]], x[[2]])
                              if (is.null(m)) NULL else
                                data.frame(set = m$gs_name,
                                           gene = if ("gene_symbol" %in% names(m))
                                             m$gene_symbol else m$human_gene_symbol,
                                           stringsAsFactors = FALSE) }))
if (is.null(mm)) stop("msigdbr returned nothing; check msigdbr::msigdbr_collections()")
cat(sprintf("MSigDB: %d sets, %d edges\n", length(unique(mm$set)), nrow(mm)))
SETS <- lapply(WANT, function(p) {
  hit <- unique(mm$set[grepl(p, mm$set)])
  if (!length(hit)) return(NULL)
  hit <- hit[order(nchar(hit))][1]
  list(name = hit, genes = unique(mm$gene[mm$set == hit]))
})
for (k in names(SETS))
  cat(sprintf("  %-12s %s\n", k,
              if (is.null(SETS[[k]])) "NOT FOUND"
              else sprintf("%s (%d genes)", SETS[[k]]$name, length(SETS[[k]]$genes))))
SETS <- SETS[!vapply(SETS, is.null, TRUE)]

## ---------------- CD8 pseudobulk ----------------
if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(RDS)
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
is_cd8 <- grepl("CD8 T cells", m$.sr)
cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
donors <- sort(unique(m$.donor))
mGFR   <- vapply(donors, function(d) as.numeric(m$mGFR[m$.donor == d][1]), numeric(1))
grp    <- ifelse(mGFR >= 50, "HIGH", "LOW")
batch  <- ifelse(donors %in% DEEP, "Deep", "Shallow")
cat("\ndonors:", paste(sprintf("%s(%.0f,%s,%s)", donors, mGFR, grp,
                               substr(batch, 1, 1)), collapse = " "), "\n")
cat(sprintf("batch x group: Deep %dH/%dL | Shallow %dH/%dL\n",
            sum(batch == "Deep" & grp == "HIGH"), sum(batch == "Deep" & grp == "LOW"),
            sum(batch == "Shallow" & grp == "HIGH"), sum(batch == "Shallow" & grp == "LOW")))

P <- vapply(donors, function(d)
  Matrix::rowSums(cnt[, is_cd8 & m$.donor == d, drop = FALSE]), numeric(nrow(cnt)))
det <- vapply(donors, function(d)
  Matrix::rowMeans(cnt[, is_cd8 & m$.donor == d, drop = FALSE] > 0), numeric(nrow(cnt)))
P <- P[rowMeans(det) >= MIN_DET, , drop = FALSE]
P <- t(t(P) / colSums(P)) * 1e6
L <- log2(P + 1); L <- L[apply(L, 1, sd) > 0, , drop = FALSE]
Z <- t(scale(t(L)))
cat(sprintf("%d genes x %d donors\n", nrow(Z), ncol(Z)))

## ---------------- machinery ----------------
n <- length(donors); cc <- n * (n + 1)^2 / 4; sc <- n * (n^2 - 1) / 12
rm_ <- rank(mGFR)
score <- function(g) colMeans(Z[rownames(Z) %in% g, , drop = FALSE])
srho  <- function(s) (sum(rank(s) * rm_) - cc) / sc
# Competitive statistic: |t| of the slope of score ~ mGFR. A rank correlation
# saturates at n = 12 (|rho| cannot exceed ~0.93), which destroys the power to
# see a specific signal sitting on top of a strong global axis. Measured on
# simulated data with this cohort's mGFR: detecting a specific signal over a
# strong global axis, 95% with the slope t versus 23% with |rho|; both hold
# their level (6-8%) when only the global axis is present.
gc_ <- mGFR - mean(mGFR); gg_ <- sum(gc_^2)
tslope <- function(s) {
  sc_ <- s - mean(s); b <- sum(gc_ * sc_) / gg_; r <- sc_ - b * gc_
  abs(b / sqrt(sum(r^2) / (n - 2) / gg_))
}

perm_mGFR <- replicate(NPERM, {
  y <- mGFR
  for (b in unique(batch)) { i <- which(batch == b); y[i] <- y[i[sample(length(i))]] }
  rank(y)
})
perm_plain <- replicate(NPERM, rank(mGFR[sample(n)]))

# expression-matched random sets: same size and same mean-expression deciles
dec <- cut(rowMeans(L), quantile(rowMeans(L), 0:10 / 10), include.lowest = TRUE, labels = FALSE)
by_dec <- split(rownames(Z), dec)
rand_like <- function(g) {
  tab <- table(dec[rownames(Z) %in% g])
  unlist(lapply(names(tab), function(d)
    sample(by_dec[[d]], min(tab[[d]], length(by_dec[[d]])))), use.names = FALSE)
}

# exact within-batch permutation of the GROUP labels: C(4,3) x C(8,3) = 224
grid <- do.call(rbind, lapply(
  combn(which(batch == "Deep"), sum(batch == "Deep" & grp == "HIGH"), simplify = FALSE),
  function(a) t(vapply(combn(which(batch == "Shallow"),
                             sum(batch == "Shallow" & grp == "HIGH"), simplify = FALSE),
                       function(b) { v <- rep("LOW", n); v[c(a, b)] <- "HIGH"; v }, character(n)))))
cat(sprintf("exact within-batch group arrangements: %d  (min two-sided P = %.4f)\n",
            nrow(grid), 2 / nrow(grid)))

## ---------------- run ----------------
res <- do.call(rbind, lapply(names(SETS), function(k) {
  g <- SETS[[k]]$genes; present <- sum(rownames(Z) %in% g)
  if (present < 10) return(data.frame(set = k, n_gene = present, rho = NA))
  s <- score(g); o <- srho(s); rs <- rank(s)
  P_batch <- (1 + sum(abs(as.numeric(rs %*% perm_mGFR) - cc) >= abs(o * sc) - 1e-9)) / (1 + NPERM)
  P_plain <- (1 + sum(abs(as.numeric(rs %*% perm_plain) - cc) >= abs(o * sc) - 1e-9)) / (1 + NPERM)
  # specificity: expression-matched random sets of the same size
  t_obs <- tslope(s)
  rnd <- replicate(NRAND, tslope(score(rand_like(g))))
  # group contrast, exact within-batch
  d_obs <- mean(s[grp == "HIGH"]) - mean(s[grp == "LOW"])
  d_null <- apply(grid, 1, function(v) mean(s[v == "HIGH"]) - mean(s[v == "LOW"]))
  data.frame(set = k, msigdb = SETS[[k]]$name, n_gene = present,
             rho = o, P_batch = P_batch, P_plain = P_plain,
             t_slope = t_obs,
             P_specific = (1 + sum(rnd >= t_obs - 1e-9)) / (1 + NRAND),
             rand_median_t = median(rnd),
             d_HIGH_minus_LOW = d_obs,
             P_group_batch = mean(abs(d_null) >= abs(d_obs) - 1e-9),
             stringsAsFactors = FALSE)
}))
write.csv(res, file.path(OUT, "F8_fig3_depth_check.csv"), row.names = FALSE)

cat("\n================ Fig. 3 gene sets, depth-controlled ================\n")
cat(sprintf("%-12s %6s %7s %8s %8s %7s %10s %8s %8s\n", "set", "genes", "rho",
            "P_batch", "P_plain", "t", "P_specific", "rand_t", "P_group"))
for (i in seq_len(nrow(res))) with(res[i, ]
  , cat(sprintf("%-12s %6d %+7.3f %8.4f %8.4f %7.2f %10.4f %8.2f %8.4f\n",
                set, n_gene, rho, P_batch, P_plain, t_slope, P_specific,
                rand_median_t, P_group_batch)))

cat("\nrho > 0: programme LOST as mGFR falls.  rho < 0: programme GAINED.\n")
cat("P_batch    mGFR permuted within the depth batch - is it beyond depth?\n")
cat("P_plain    ordinary permutation, for comparison only (F7: inflates ~2.5x)\n")
cat("P_specific vs 2000 size- and expression-matched random sets - is it THIS\n")
cat("           programme, or the global CD8 axis that F7 found 70% of sets ride?\n")
cat("P_group    exact permutation of HIGH/LOW within batch (224 arrangements)\n")
cat(sprintf("\nwritten: %s\n", file.path(OUT, "F8_fig3_depth_check.csv")))
