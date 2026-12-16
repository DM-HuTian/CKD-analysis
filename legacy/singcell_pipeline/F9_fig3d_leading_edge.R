# ============================================================
# F9 - what is actually driving the Fig. 3d enrichments?
#
# Looking, not changing. The output is a composition table: for each set,
# which genes carry the enrichment, and how many of them are ribosomal
# proteins, immediate-early genes, or mitochondrial.
#
# Two rankings, same machinery, side by side:
#   A   logCPM ~ group            (what Fig. 3d did, modulo DESeq2)
#   B   logCPM ~ batch + group    (sequencing depth in the model)
#
# No Bioconductor. The GSEA enrichment score and the leading edge are
# deterministic given a ranking - no permutation needed for the part we care
# about - so they are computed directly. A gene-label permutation P is included
# for context only; it will not match the manuscript's fgsea padj, and is not
# meant to: the question here is WHICH GENES, not how small the P is.
#
# Also fixes a filter mistake from F8: a per-cell detection cut-off is wrong
# for pseudobulk (it removed 24 of 25 ATF4 effectors). This uses the standard
# pseudobulk filter instead - at least MIN_CNT counts in at least MIN_N donors.
#
# Paste into R. ~3-10 min.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

RDS     <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT     <- path.expand("~/brain/HIAC_v2_output/REBUILD/F9")
MIN_CNT <- 10; MIN_N <- 6        # pseudobulk filter
NPERM   <- 2000
DEEP    <- c("HIGH4", "HIGH5", "HIGH6", "LOW6")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
set.seed(1)

WANT <- c(GCN2_ISR = "EIF2AK4|GCN2.*AMINO_ACID",
          SASP = "SENESCENCE_ASSOCIATED_SECRETORY", SenMayo = "SAUL_SEN_MAYO",
          NFKB = "HALLMARK_TNFA_SIGNALING_VIA_NFKB", AgeingUp = "MA_RAT_AGING_UP",
          OxStressSen = "OXIDATIVE_STRESS_INDUCED_SENESCENCE",
          p53_G1 = "P53_DEPENDENT_G1_DNA_DAMAGE",
          ChemStress = "CELLULAR_RESPONSE_TO_CHEMICAL_STRESS",
          Hypoxia = "HALLMARK_HYPOXIA")

# canonical immediate-early / handling-response genes. Kept deliberately to the
# well-established AP-1 / EGR / NR4A / DUSP / ZFP36 core so the label means
# something; PPP1R15A is NOT included - it is an ATF4 effector and the
# manuscript's top single gene, so it is reported separately.
IEG <- c("FOS","FOSB","JUN","JUNB","JUND","EGR1","EGR2","EGR3","IER2","IER3",
         "NR4A1","NR4A2","NR4A3","DUSP1","DUSP2","DUSP5","ZFP36","ZFP36L1",
         "ZFP36L2","ATF3","KLF2","KLF4","KLF6","BTG1","BTG2","SOCS3","CD69",
         "RGS1","RGS2","HSPA1A","HSPA1B","H3-3A","H3-3B","SGK1","TSC22D3",
         "PER1","MYC","CXCR4","TNFAIP3","NFKBIA")
is_ribo <- function(g) grepl("^RP[LS]|^FAU$|^UBA52$|^RPSA$", g)
is_mt   <- function(g) grepl("^MT-", g)

## ---------------- gene sets ----------------
fetch <- function(...) tryCatch(msigdbr::msigdbr(...), error = function(e) NULL)
grab <- function(coll, sub = NULL) {
  a <- list(species = "Homo sapiens", collection = coll)
  if (!is.null(sub)) a$subcollection <- sub
  m <- do.call(fetch, a)
  if (is.null(m)) m <- do.call(fetch, c(list(db_species = "HS"), a))
  if (is.null(m)) { b <- list(species = "Homo sapiens", category = coll)
    if (!is.null(sub)) b$subcategory <- sub; m <- do.call(fetch, b) }
  if (is.null(m)) return(NULL)
  data.frame(set = m$gs_name,
             gene = if ("gene_symbol" %in% names(m)) m$gene_symbol else m$human_gene_symbol,
             stringsAsFactors = FALSE)
}
mm <- do.call(rbind, lapply(list(list("H", NULL), list("C2", "CP:REACTOME"),
                                 list("C2", "CGP")), function(x) grab(x[[1]], x[[2]])))
SETS <- lapply(WANT, function(p) {
  h <- unique(mm$set[grepl(p, mm$set)]); if (!length(h)) return(NULL)
  h <- h[order(nchar(h))][1]; list(name = h, genes = unique(mm$gene[mm$set == h])) })
SETS <- SETS[!vapply(SETS, is.null, TRUE)]
cat(sprintf("gene sets found: %d / %d\n", length(SETS), length(WANT)))

## ---------------- pseudobulk, pseudobulk-appropriate filter ----------------
if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(RDS)
md <- obj@meta.data
md$.donor <- as.character(md$orig.ident); md$.sr <- as.character(md$singleR_label)
is_cd8 <- grepl("CD8 T cells", md$.sr)
cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
donors <- sort(unique(md$.donor))
mGFR  <- vapply(donors, function(d) as.numeric(md$mGFR[md$.donor == d][1]), numeric(1))
group <- factor(ifelse(mGFR >= 50, "HIGH", "LOW"), levels = c("HIGH", "LOW"))
batch <- factor(ifelse(donors %in% DEEP, "Deep", "Shallow"), levels = c("Shallow", "Deep"))

PB <- vapply(donors, function(d)
  Matrix::rowSums(cnt[, is_cd8 & md$.donor == d, drop = FALSE]), numeric(nrow(cnt)))
keep <- rowSums(PB >= MIN_CNT) >= MIN_N
PB <- PB[keep, , drop = FALSE]
Y <- log2(t(t(PB) / colSums(PB)) * 1e6 + 1)
Y <- Y[apply(Y, 1, sd) > 0, , drop = FALSE]
cat(sprintf("pseudobulk: %d genes x %d donors (filter: >= %d counts in >= %d donors)\n",
            nrow(Y), ncol(Y), MIN_CNT, MIN_N))
atf4 <- c("DDIT3","TRIB3","ASNS","PPP1R15A","SESN2","ATF3","CEBPB","CHAC1","SLC7A11",
          "SLC3A2","SLC7A5","DDIT4","NUPR1","WARS1","MTHFD2","PSAT1","PHGDH","SHMT2",
          "ALDH18A1","EIF4EBP1","ATF4","VEGFA","GARS1","SARS1","CARS1")
cat(sprintf("ATF4 effectors now present: %d / %d  (F8's per-cell filter kept only 1)\n",
            sum(atf4 %in% rownames(Y)), length(atf4)))

## ---------------- per-gene t statistic for group, two models ----------------
tstats <- function(X) {                      # X: design matrix, group last column
  XtXi <- solve(crossprod(X)); B <- Y %*% X %*% XtXi
  R <- Y - tcrossprod(B, X); dfr <- ncol(Y) - ncol(X)
  s2 <- rowSums(R^2) / dfr
  j <- ncol(X)
  setNames(B[, j] / sqrt(s2 * XtXi[j, j]), rownames(Y))
}
RANK <- list(
  A_group        = tstats(model.matrix(~ group)),
  B_batch_group  = tstats(model.matrix(~ batch + group)))
cat(sprintf("\nranking A vs B, Spearman of the two gene-level t statistics: %.3f\n",
            cor(RANK$A_group, RANK$B_batch_group, method = "spearman")))

## ---------------- enrichment score and leading edge ----------------
gsea1 <- function(stat, members) {
  o <- order(stat, decreasing = TRUE); s <- stat[o]; g <- names(s)
  hit <- g %in% members
  if (sum(hit) < 5) return(NULL)
  w <- abs(s); ph <- cumsum(ifelse(hit, w, 0)) / sum(w[hit])
  pm <- cumsum(ifelse(hit, 0, 1)) / sum(!hit)
  run <- ph - pm; i <- which.max(abs(run)); ES <- run[i]
  le <- if (ES > 0) g[seq_len(i)][hit[seq_len(i)]] else g[i:length(g)][hit[i:length(g)]]
  list(ES = ES, le = le, n = sum(hit))
}
res <- do.call(rbind, lapply(names(SETS), function(k) {
  do.call(rbind, lapply(names(RANK), function(rn) {
    st <- RANK[[rn]]; r <- gsea1(st, SETS[[k]]$genes)
    if (is.null(r)) return(NULL)
    nul <- replicate(NPERM, gsea1(st, sample(names(st), r$n))$ES)
    p <- (1 + sum(abs(nul) >= abs(r$ES) - 1e-12)) / (1 + NPERM)
    le <- r$le
    data.frame(set = k, model = rn, n_in_set = r$n, ES = r$ES, P_perm = p,
               le_n = length(le),
               ribo = sum(is_ribo(le)), ieg = sum(le %in% IEG), mt = sum(is_mt(le)),
               other = sum(!is_ribo(le) & !(le %in% IEG) & !is_mt(le)),
               top_le = paste(head(le, 12), collapse = "/"),
               stringsAsFactors = FALSE) })) }))
write.csv(res, file.path(OUT, "F9_leading_edge.csv"), row.names = FALSE)

cat("\n=========== what carries each enrichment ===========\n")
cat(sprintf("%-12s %-14s %5s %7s %7s %6s %6s %5s %5s %6s\n",
            "set", "model", "n", "ES", "P", "LE", "ribo", "IEG", "MT", "other"))
for (i in seq_len(nrow(res))) with(res[i, ],
  cat(sprintf("%-12s %-14s %5d %+7.3f %7.4f %6d %6d %5d %5d %6d\n",
              set, model, n_in_set, ES, P_perm, le_n, ribo, ieg, mt, other)))
cat("\n--- leading-edge genes (first 12) ---\n")
for (i in seq_len(nrow(res))) with(res[i, ]
  , cat(sprintf("%-12s %-14s %s\n", set, model, top_le)))

cat("\n--- the ATF4 axis, now that it survives the filter ---\n")
pres <- intersect(atf4, rownames(Y))
for (rn in names(RANK)) {
  st <- RANK[[rn]]
  cat(sprintf("%-14s mean t of ATF4 effectors = %+.3f (all genes %+.3f) | ",
              rn, mean(st[pres]), mean(st)))
  cat(sprintf("PPP1R15A t = %+.2f\n",
              if ("PPP1R15A" %in% names(st)) st[["PPP1R15A"]] else NA))
}
cat(sprintf("\nES > 0 means the set sits at the LOW-mGFR end of the ranking.\n"))
cat(sprintf("written: %s\n", file.path(OUT, "F9_leading_edge.csv")))
