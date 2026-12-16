# HIGH-only, donor-blocked in silico perturbation.
# LOW donors are used ONLY to build the target displacement; they never enter GRN fitting.
# HIGH donors are split into fit / test folds; baseline and target are built from held-out HIGH.
# Readouts: cosine, projection, norm. Nulls: donor-label permutation, HIGH->HIGH control,
# degree-matched. Module-level rank enrichment and combined-module KO included.

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(RANN); library(ggplot2)
})

PROJ_ROOT  <- "~/brain"
SEURAT_RDS <- file.path(PROJ_ROOT, "HIGH_vs_LOW_celltypenew_with_meta_singleR.rds")
OUT_ATAC   <- file.path(PROJ_ROOT, "HIAC_v2_output/05_scATAC")
COL_CT     <- "singleR_label"; COL_SAMPLE <- "orig.ident"; FOCUS_CT <- "Naive CD8 T cells"

N_HVG <- 2000; K_NN <- 30; LAMBDA <- 1; MAX_REG <- 40
MAX_CELLS_FIT <- 2000; N_PROP <- 3
N_PERM_DONOR  <- 20        # donor-label permutations (full refit each). raise if runtime allows.
TEST_SIZE     <- 2         # HIGH donors held out per fold

TF_SETS <- list(
  naive_maintenance = c("BACH2","IKZF1","LEF1","TCF7","FOXO1","KLF2","ID3","MYB","FOXP1","BCL11B","SATB1","ZEB1"),
  AP1               = c("FOS","FOSB","JUN","JUNB","JUND","ATF3","BATF","JDP2"),
  effector          = c("TBX21","EOMES","PRDM1","ZEB2","ID2","RUNX3","STAT4"),
  broad_control     = c("SP1","SP2","SP3","SP4","NRF1","ELF1","ELK4","YY1","ZNF148","VEZF1"))

base_GRN <- readRDS(file.path(OUT_ATAC, "13_base_GRN.rds"))

rna <- readRDS(SEURAT_RDS); DefaultAssay(rna) <- "RNA"
cd8 <- grep("CD8", unique(rna@meta.data[[COL_CT]]), value = TRUE)
sub <- subset(rna, cells = rownames(rna@meta.data)[rna@meta.data[[COL_CT]] %in% cd8])
rm(rna); gc()

sub  <- FindVariableFeatures(sub, nfeatures = N_HVG, verbose = FALSE)
HVG  <- VariableFeatures(sub)
keep <- union(HVG, intersect(rownames(base_GRN), rownames(sub)))
Xln  <- if (inherits(sub[["RNA"]], "Assay5"))
  SeuratObject::LayerData(SeuratObject::JoinLayers(sub, assay = "RNA"), assay = "RNA", layer = "data")[keep, ] else
  SeuratObject::GetAssayData(sub, assay = "RNA", layer = "data")[keep, ]
md <- sub@meta.data; md$donor <- md[[COL_SAMPLE]]
rm(sub); gc()

ncd8_cells <- rownames(md)[md[[COL_CT]] == FOCUS_CT]
donors_H <- unique(md$donor[md$group == "HIGH"])
donors_L <- unique(md$donor[md$group == "LOW"])
cat("donors: HIGH", length(donors_H), " LOW", length(donors_L), "\n")

# Donor-level pseudobulk of Naive CD8 (target/baseline are donor-level, equal weight)
pb_donor <- sapply(c(donors_H, donors_L), function(d) {
  cl <- intersect(ncd8_cells, rownames(md)[md$donor == d])
  if (length(cl) < 10) return(rep(NA_real_, length(keep)))
  Matrix::rowMeans(Xln[, cl, drop = FALSE])
})
rownames(pb_donor) <- keep
pb_donor <- pb_donor[, colSums(is.na(pb_donor)) == 0, drop = FALSE]
donors_H <- intersect(donors_H, colnames(pb_donor)); donors_L <- intersect(donors_L, colnames(pb_donor))

tfs_all <- intersect(rownames(base_GRN), keep)

# ---- Fit GRN coefficients on a given set of cells (BLAS-accelerated ridge) ----
fit_W <- function(cells) {
  if (length(cells) > MAX_CELLS_FIT) cells <- sample(cells, MAX_CELLS_FIT)
  E <- as.matrix(Xln[, cells, drop = FALSE])
  hv <- intersect(HVG, rownames(E))
  pc <- prcomp(t(E[hv, , drop = FALSE]), rank. = 20, center = TRUE, scale. = FALSE)$x
  nn <- RANN::nn2(pc, k = min(K_NN, nrow(pc)))$nn.idx
  A  <- sparseMatrix(i = as.vector(nn), j = rep(seq_len(nrow(nn)), ncol(nn)),
                     x = 1 / ncol(nn), dims = c(length(cells), length(cells)))
  Ei <- as.matrix(E %*% A)

  Z <- t(scale(t(Ei))); Z[!is.finite(Z)] <- 0
  tfs <- intersect(tfs_all, rownames(Z))
  Ztf <- Z[tfs, , drop = FALSE]
  G <- tcrossprod(Ztf)                      # TF x TF gram
  C <- tcrossprod(Ztf, Z)                   # TF x gene cross-product
  tf_mean <- Matrix::rowMeans(Ei[tfs, , drop = FALSE])

  targs <- intersect(colnames(base_GRN), rownames(Z))
  ed <- lapply(targs, function(g) {
    regs <- tfs[base_GRN[tfs, g] > 0]; regs <- setdiff(regs, g)
    if (!length(regs)) return(NULL)
    if (length(regs) > MAX_REG) regs <- regs[order(-tf_mean[regs])][seq_len(MAX_REG)]
    b <- tryCatch(solve(G[regs, regs, drop = FALSE] + LAMBDA * diag(length(regs)), C[regs, g]),
                  error = function(e) NULL)
    if (is.null(b)) NULL else data.frame(tf = regs, gene = g, coef = as.numeric(b))
  })
  ed <- do.call(rbind, ed); ed <- ed[is.finite(ed$coef) & abs(ed$coef) > 1e-4, ]
  gu <- union(ed$tf, ed$gene)
  sparseMatrix(i = match(ed$tf, gu), j = match(ed$gene, gu), x = ed$coef,
               dims = c(length(gu), length(gu)), dimnames = list(gu, gu))
}

# ---- Perturbation screen given W, baseline x0, target displacement obs ----
screen_W <- function(W, x0, obs) {
  gw <- intersect(rownames(W), names(x0)); gw <- intersect(gw, names(obs))
  W <- W[gw, gw, drop = FALSE]; x0 <- x0[gw]; obs <- obs[gw]
  tfs <- gw[Matrix::rowSums(W != 0) >= 5]
  ss <- sum(obs^2) + 1e-12
  do.call(rbind, lapply(tfs, function(tf) {
    d <- setNames(rep(0, length(gw)), gw); d[tf] <- -x0[tf]      # KO
    shift <- d; cur <- d
    for (i in seq_len(N_PROP)) { cur <- as.numeric(Matrix::crossprod(W, cur)); names(cur) <- gw
      shift <- shift + cur }
    nrm <- sqrt(sum(shift^2))
    data.frame(TF = tf, n_targets = sum(W[tf, ] != 0), norm = nrm,
               cos = sum(shift * obs) / (nrm * sqrt(ss)),
               proj = sum(shift * obs) / ss)
  }))
}

# ---- One donor-blocked fold ----
run_fold <- function(fitH, testH, lowD) {
  cells_fit <- rownames(md)[md$donor %in% fitH]
  W  <- fit_W(cells_fit)
  x0 <- rowMeans(pb_donor[, testH, drop = FALSE])
  obs <- rowMeans(pb_donor[, lowD, drop = FALSE]) - x0
  r <- screen_W(W, x0, obs)
  r$rank <- rank(-r$cos); r
}

folds <- combn(donors_H, TEST_SIZE, simplify = FALSE)
cat("donor-blocked folds:", length(folds), "\n")
real <- lapply(seq_along(folds), function(i) {
  testH <- folds[[i]]; fitH <- setdiff(donors_H, testH)
  cat("  fold", i, "test:", paste(testH, collapse = ","), "\n")
  r <- run_fold(fitH, testH, donors_L); r$fold <- i; r
})
real <- do.call(rbind, real)
write.csv(real, file.path(OUT_ATAC, "16_folds_raw.csv"), row.names = FALSE)

# Aggregate across folds: median rank, interval, top-10 frequency
agg <- do.call(rbind, lapply(split(real, real$TF), function(s) data.frame(
  TF = s$TF[1], n_targets = median(s$n_targets),
  median_cos = median(s$cos), median_proj = median(s$proj), median_norm = median(s$norm),
  median_rank = median(s$rank), rank_lo = min(s$rank), rank_hi = max(s$rank),
  top10_freq = mean(s$rank <= 10))))
agg <- agg[order(agg$median_rank), ]

# ---- HIGH -> HIGH pseudo-control ----
set.seed(1)
hh <- lapply(1:5, function(i) {
  sp <- sample(donors_H); a <- sp[1:3]; b <- sp[4:length(sp)]
  W <- fit_W(rownames(md)[md$donor %in% a])
  x0 <- rowMeans(pb_donor[, a, drop = FALSE])
  r <- screen_W(W, x0, rowMeans(pb_donor[, b, drop = FALSE]) - x0)
  r$rank <- rank(-r$cos); r$run <- i; r
})
hh <- do.call(rbind, hh)
hh_agg <- do.call(rbind, lapply(split(hh, hh$TF), function(s)
  data.frame(TF = s$TF[1], hh_median_cos = median(s$cos), hh_median_rank = median(s$rank))))
agg <- merge(agg, hh_agg, by = "TF", all.x = TRUE)

# ---- Donor-label permutation (full refit) ----
set.seed(2)
perm <- lapply(seq_len(N_PERM_DONOR), function(b) {
  lab <- sample(c(rep("HIGH", length(donors_H)), rep("LOW", length(donors_L))))
  dH <- c(donors_H, donors_L)[lab == "HIGH"]; dL <- c(donors_H, donors_L)[lab == "LOW"]
  testH <- sample(dH, TEST_SIZE); fitH <- setdiff(dH, testH)
  r <- tryCatch(run_fold(fitH, testH, dL), error = function(e) NULL)
  if (!is.null(r)) { r$perm <- b }; r
})
perm <- do.call(rbind, perm)
write.csv(perm, file.path(OUT_ATAC, "16_donorperm_raw.csv"), row.names = FALSE)
pn <- do.call(rbind, lapply(split(perm, perm$TF), function(s)
  data.frame(TF = s$TF[1], null_mean_cos = mean(s$cos), null_sd_cos = sd(s$cos))))
agg <- merge(agg, pn, by = "TF", all.x = TRUE)
agg$z_donorperm <- (agg$median_cos - agg$null_mean_cos) / (agg$null_sd_cos + 1e-12)
agg$p_donorperm <- sapply(agg$TF, function(t) {
  nl <- perm$cos[perm$TF == t]; o <- agg$median_cos[agg$TF == t]
  (sum(nl >= o) + 1) / (length(nl) + 1) })
agg$FDR_donorperm <- p.adjust(agg$p_donorperm, "BH")

# ---- Degree-matched standardization ----
agg$deg_bin <- cut(agg$n_targets, breaks = quantile(agg$n_targets, seq(0, 1, .2), na.rm = TRUE),
                   include.lowest = TRUE)
agg <- do.call(rbind, lapply(split(agg, agg$deg_bin), function(s) {
  s$z_degmatched <- (s$median_cos - mean(s$median_cos)) / (sd(s$median_cos) + 1e-12); s }))
agg <- agg[order(agg$median_rank), ]
write.csv(agg, file.path(OUT_ATAC, "16_perturb_donorblocked.csv"), row.names = FALSE)

# ---- Module-level rank enrichment ----
if (requireNamespace("fgsea", quietly = TRUE)) {
  stat <- setNames(agg$median_cos, agg$TF)
  fg <- fgsea::fgsea(lapply(TF_SETS, function(s) intersect(s, names(stat))), sort(stat), minSize = 3)
  write.csv(as.data.frame(fg[, c("pathway","size","NES","pval","padj")]),
            file.path(OUT_ATAC, "16_module_enrichment.csv"), row.names = FALSE)
  cat("\n--- module rank enrichment ---\n"); print(fg[, c("pathway","size","NES","pval")])
}

# ---- Combined-module KO vs degree-matched random TF sets ----
combo_score <- function(tfset, W, x0, obs) {
  gw <- intersect(rownames(W), names(x0)); gw <- intersect(gw, names(obs))
  tfset <- intersect(tfset, gw); if (!length(tfset)) return(NA)
  Wl <- W[gw, gw, drop = FALSE]; ob <- obs[gw]
  d <- setNames(rep(0, length(gw)), gw); d[tfset] <- -x0[tfset]
  shift <- d; cur <- d
  for (i in seq_len(N_PROP)) { cur <- as.numeric(Matrix::crossprod(Wl, cur)); names(cur) <- gw
    shift <- shift + cur }
  sum(shift * ob) / (sqrt(sum(shift^2)) * sqrt(sum(ob^2)) + 1e-12)
}
testH <- folds[[1]]; fitH <- setdiff(donors_H, testH)
Wc <- fit_W(rownames(md)[md$donor %in% fitH])
x0c <- rowMeans(pb_donor[, testH, drop = FALSE])
obsc <- rowMeans(pb_donor[, donors_L, drop = FALSE]) - x0c
core <- c("BACH2","IKZF1","LEF1")
combos <- list(BACH2 = "BACH2", IKZF1 = "IKZF1", LEF1 = "LEF1",
               BACH2_IKZF1 = core[1:2], core3 = core, core3_RFX3 = c(core, "RFX3"))
cb <- data.frame(set = names(combos),
                 cos = sapply(combos, combo_score, W = Wc, x0 = x0c, obs = obsc))
set.seed(3)
degs <- setNames(agg$n_targets, agg$TF)
rand3 <- replicate(200, {
  pool <- names(degs)[abs(degs - mean(degs[intersect(core, names(degs))])) < 400]
  combo_score(sample(pool, 3), Wc, x0c, obsc) })
cb$emp_p_vs_random3 <- ifelse(cb$set == "core3", (sum(rand3 >= cb$cos[cb$set == "core3"]) + 1) / 201, NA)
write.csv(cb, file.path(OUT_ATAC, "16_combined_KO.csv"), row.names = FALSE)

cat("\n--- top 20 (donor-blocked, HIGH-only fitting) ---\n")
print(head(agg[, c("TF","n_targets","median_cos","median_proj","median_rank","rank_lo","rank_hi",
                   "top10_freq","hh_median_cos","z_donorperm","FDR_donorperm","z_degmatched")], 20))
cat("\n--- focus TFs ---\n")
FOC <- c("BACH2","IKZF1","LEF1","TCF7","RFX3","RFX1","RFX5","RUNX3","FOS","JUNB","JUN","BATF","SP3")
print(agg[agg$TF %in% FOC, c("TF","n_targets","median_cos","median_rank","rank_lo","rank_hi",
                             "top10_freq","hh_median_cos","z_donorperm","FDR_donorperm","z_degmatched")])
cat("\n--- combined module KO ---\n"); print(cb)
