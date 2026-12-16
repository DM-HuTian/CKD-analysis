# Helpers shared by the scRNA-seq scripts.

# --- Cell names --------------------------------------------------------------
# Barcode sequence without donor prefixes or suffixes (Singleron: 3 x 9 nt joined by "_";
# 10x: 16 nt), so cells can be matched between objects that named them differently.
core_bc <- function(x) {
  m <- regexpr("[ACGTN]{6,}(_[ACGTN]{6,})*", x)
  out <- rep(NA_character_, length(x)); out[m > 0] <- regmatches(x, m); out
}

# --- Monaco fine labels (SingleR) --------------------------------------------
CD8_LABELS <- c("Naive CD8 T cells", "Central memory CD8 T cells", "Effector memory CD8 T cells",
                "Terminal effector CD8 T cells")
CD4_LABELS <- c("Naive CD4 T cells", "T regulatory cells", "Th1 cells", "Th1/Th17 cells", "Th17 cells",
                "Th2 cells", "Follicular helper T cells", "Terminal effector CD4 T cells")
MONO_LABELS <- c("Classical monocytes", "Intermediate monocytes", "Non classical monocytes")
LINEAGES <- list(
  T = c(CD8_LABELS, CD4_LABELS, "MAIT cells", "Vd2 gd T cells", "Non-Vd2 gd T cells"),
  B = c("Naive B cells", "Non-switched memory B cells", "Switched memory B cells", "Exhausted B cells",
        "Plasmablasts"),
  NK = "Natural killer cells",
  Myeloid = c(MONO_LABELS, "Myeloid dendritic cells", "Plasmacytoid dendritic cells",
              "Low-density neutrophils", "Low-density basophils"),
  Progenitor = "Progenitor cells")
ALL_LABELS <- unlist(LINEAGES, use.names = FALSE)   # 29 labels

# 11 populations of the pseudobulk analysis, plus pooled CD8 T cells
POPULATIONS <- list(
  "Naive CD8" = CD8_LABELS[1], "Memory CD8" = CD8_LABELS[2:4],
  "Naive CD4" = CD4_LABELS[1], "Memory CD4" = CD4_LABELS[3:8], "Treg" = CD4_LABELS[2],
  "MAIT/gd T" = LINEAGES$T[13:15], "NK" = LINEAGES$NK, "B" = LINEAGES$B,
  "Classical monocytes" = MONO_LABELS[1], "Non-classical monocytes" = MONO_LABELS[3],
  "DC" = c("Myeloid dendritic cells", "Plasmacytoid dendritic cells"),
  "CD8 pooled" = CD8_LABELS)

monaco_cd8 <- function(lab) lab %in% CD8_LABELS
monaco_naive_cd8 <- function(lab) lab %in% CD8_LABELS[1]

# --- Donor-level statistics ----------------------------------------------------
# Beta-binomial regression of n successes out of N (glmmTMB); returns the estimate of
# `term` on the link (log-odds) scale with a Wald 95% CI and P.
bb <- function(d, rhs, term = "I(mGFR/10)") {
  m <- tryCatch(suppressWarnings(glmmTMB::glmmTMB(as.formula(paste("cbind(n, N - n) ~", rhs)),
                family = glmmTMB::betabinomial(), data = d)), error = function(e) NULL)
  co <- if (is.null(m)) NULL else summary(m)$coefficients$cond
  if (is.null(co) || !term %in% rownames(co)) return(c(est = NA, lo = NA, hi = NA, P = NA))
  c(est = co[term, 1], lo = co[term, 1] - 1.96 * co[term, 2], hi = co[term, 1] + 1.96 * co[term, 2],
    P = co[term, 4])
}

# Spearman correlation with Fisher-z 95% CI and exact P (k = number of covariates
# already removed, for partial correlations)
spearman <- function(x, y, k = 0, r = cor(x, y, method = "spearman")) {
  n <- length(x); se <- 1 / sqrt(n - 3 - k)
  P <- if (k == 0) suppressWarnings(cor.test(x, y, method = "spearman", exact = TRUE)$p.value)
       else 2 * pt(-abs(r * sqrt((n - 2 - k) / (1 - r^2))), n - 2 - k)
  c(rho = r, lo = tanh(atanh(r) - 1.96 * se), hi = tanh(atanh(r) + 1.96 * se), P = P, n = n)
}

# Partial Spearman correlation: Pearson correlation of rank residuals
pspearman <- function(x, y, z) {
  z <- as.data.frame(lapply(as.data.frame(z), rank))
  r <- cor(resid(lm(rank(x) ~ ., data = z)), resid(lm(rank(y) ~ ., data = z)))
  spearman(x, y, k = ncol(z), r = r)
}

# Two-sided exact permutation P over all group assignments (rank-sum or sum of values)
perm_p <- function(x, g, stat = c("rank", "mean")) {
  v <- if (match.arg(stat) == "rank") rank(x) else x
  i <- which(g == levels(factor(g))[2])
  s <- combn(length(v), length(i), function(k) sum(v[k])); e <- mean(s)
  mean(abs(s - e) >= abs(sum(v[i]) - e) - 1e-9)
}

# --- Gene lists ------------------------------------------------------------------
# Pre-specified immediate-early / ex vivo handling genes, removed from every ranking
IEG_GENES <- c("FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "IER2", "IER3", "NR4A1", "NR4A2",
               "NR4A3", "DUSP1", "DUSP2", "DUSP5", "ZFP36", "ZFP36L1", "ZFP36L2", "ATF3", "KLF2", "KLF4", "KLF6",
               "BTG1", "BTG2", "SOCS3", "CD69", "RGS1", "RGS2", "HSPA1A", "HSPA1B", "H3-3A", "H3-3B", "SGK1",
               "TSC22D3", "PER1", "MYC", "CXCR4", "TNFAIP3", "NFKBIA")
# T-cell ageing signature (Aging Atlas), arms as used in v9
AGING_ATLAS <- list(
  ATLAS_DN = c("CCR7", "SELL", "TCF7", "LEF1", "IL7R", "CD27", "CD28", "NELL2", "MAL", "LDHB", "TXNIP", "RPLP1",
               "RPLP2", "BACH2"),
  ATLAS_UP = c("CCL5", "GZMA", "GZMB", "GZMH", "GZMK", "NKG7", "PRF1", "KLRG1", "EOMES", "TBX21", "B2M", "S100A4",
               "GNLY", "CTSW", "CST7"))
# Reference cell types of the PBMC transcriptomic clock (Ping 2026, Table S3) for each population (as in v9)
CLOCK_MAP <- list(
  "Naive CD8" = "Tn_CD8", "Memory CD8" = c("Tcm_CD8", "Tem", "CTL"), "Naive CD4" = "Tn_CD4",
  "Memory CD4" = c("Tcm_CD4", "Th1", "Th2", "Th17"), "Treg" = "Treg", "MAIT/gd T" = "γδT",
  "NK" = c("NK1", "NK2"), "B" = c("Bn", "Bm", "Pla"), "Classical monocytes" = "cMC",
  "Non-classical monocytes" = "nMC", "DC" = c("cDC", "pDC"), "CD8 pooled" = "Tn_CD8")
T_NK_POPULATIONS <- c("Naive CD8", "Memory CD8", "Naive CD4", "Memory CD4", "Treg", "MAIT/gd T", "NK", "CD8 pooled")
# Population names in the v9 source data
V9_POP <- c("Naive CD8" = "Naive CD8", "Memory CD8" = "Memory CD8", "Naive CD4" = "Naive CD4", "Memory CD4" = "Memory CD4",
            "Treg" = "Treg", "MAIT/gd T" = "MAIT/gdT", "NK" = "NK", "B" = "B", "Classical monocytes" = "cMono",
            "Non-classical monocytes" = "ncMono", "DC" = "DC", "CD8 pooled" = "CD8 (all)")
# Lineage markers of Fig. 1e (as in v9)
FIG1_MARKERS <- c("CD3D", "CD3E", "IL7R", "CCR7", "SELL", "TCF7", "LEF1", "CD8A", "CD8B", "GZMB", "NKG7", "GNLY", "CD14",
                  "LYZ", "S100A8", "FCGR3A", "MS4A7", "MS4A1", "CD79A", "IGHM", "PPBP", "FCER1A", "CST3")

# Cell membership of a pseudobulk population. As in v9, SingleR labels define every population
# except the two monocyte populations, which come from final_celltype (cells SingleR calls NK excluded).
in_population <- function(pop, sr, fc) {
  fc_mono <- fc %in% c("Classical monocytes", "Non-classical monocytes") & sr != "Natural killer cells"
  if (pop == "Classical monocytes") return(fc_mono & fc == "Classical monocytes")
  if (pop == "Non-classical monocytes") return(fc_mono & fc == "Non-classical monocytes")
  sr %in% POPULATIONS[[pop]] & !fc_mono
}

# Cell types of the CellChat analysis (as in v9 F5_cellchat.R; first matching rule wins; NA = not used)
cellchat_type <- function(sr, fc) {
  ifelse(sr == "Naive CD8 T cells", "Naive CD8", ifelse(grepl("CD8 T cells", sr), "Memory CD8",
  ifelse(grepl("CD4 T cells|Th1|Th2|Th17|Follicular", sr), "CD4 T", ifelse(grepl("regulatory", sr), "Treg",
  ifelse(grepl("killer", sr), "NK", ifelse(grepl("B cells|Plasmablast", sr), "B",
  ifelse(fc %in% "Classical monocytes", "cMono", ifelse(fc %in% "Non-classical monocytes", "ncMono",
  ifelse(grepl("dendritic", sr, ignore.case = TRUE), "DC", NA_character_)))))))))
}

# Ranking statistic of one population and set (DESeq2 Wald stat), immediate-early genes removed
de_ranks <- function(de, pop, set = "main") {
  x <- de[de$population == pop & de$set == set & !is.na(de$stat) & !de$gene %in% IEG_GENES, ]
  sort(setNames(x$stat, x$gene), decreasing = TRUE)
}

# Mean expression (log of the mean of expm1(log-normalized data), as Seurat DotPlot) and percentage of
# expressing cells per cell type, for a set of genes
marker_summary <- function(obj, genes, by = "final_celltype") {
  x <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")[intersect(genes, rownames(obj)), , drop = FALSE]
  g <- obj@meta.data[[by]]
  do.call(rbind, lapply(split(seq_along(g), g), function(i) data.frame(celltype = g[i[1]], gene = rownames(x),
    avg = log1p(Matrix::rowMeans(expm1(x[, i, drop = FALSE]))), pct = 100 * Matrix::rowMeans(x[, i, drop = FALSE] > 0),
    row.names = NULL)))
}
