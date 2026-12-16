# ============================================================
# F10 - Fig. 3d, redone properly: DESeq2 + fgsea, with and without batch
#
# F9 showed the structure with a log-CPM linear model. This is the real thing,
# so the numbers can go into the manuscript.
#
# It does three jobs, in this order, and the FIRST one decides whether the
# other two mean anything:
#
#   1. REPRODUCE. Run `~ group` and check that GCN2/ISR comes back near the
#      manuscript's NES = +2.62, adjusted P = 8.2e-13. If it does, this
#      pipeline matches the one that produced Fig. 3d, and the comparison in
#      step 2 is like for like. If it does not, the difference between the two
#      models cannot be attributed to the batch term, and nothing below should
#      be used until that is resolved.
#
#   2. COMPARE. Same data, same sets, `~ batch + group`. NES, padj and the
#      leading edge side by side.
#
#   3. CLASSIFY. For every leading edge, how many genes are ribosomal proteins,
#      immediate-early genes, or mitochondrial.
#
# Needs DESeq2 and fgsea:
#   options(Ncpus = 2)
#   if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#   BiocManager::install(c("DESeq2", "fgsea"), ask = FALSE, update = FALSE)
#
# Paste into R. The install is the slow part (~20-40 min, source builds);
# this script itself is a few minutes.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(DESeq2); library(fgsea) })

RDS     <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT     <- path.expand("~/brain/HIAC_v2_output/REBUILD/F10")
MIN_CNT <- 10; MIN_N <- 6
DEEP    <- c("HIGH4", "HIGH5", "HIGH6", "LOW6")
set.seed(1); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# what the manuscript reports for Fig. 3d, to check step 1 against
CLAIM <- data.frame(
  key = c("GCN2_ISR","SASP","AgeingUp","NFKB","SenMayo"),
  NES = c(2.62, 2.09, 1.91, 1.52, 1.68),
  padj = c(8.2e-13, 2.6e-4, 0.0017, 0.048, 0.055), stringsAsFactors = FALSE)
WANT <- c(GCN2_ISR = "EIF2AK4|GCN2.*AMINO_ACID", SASP = "SENESCENCE_ASSOCIATED_SECRETORY",
          SenMayo = "SAUL_SEN_MAYO", NFKB = "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
          AgeingUp = "MA_RAT_AGING_UP", OxStressSen = "OXIDATIVE_STRESS_INDUCED_SENESCENCE",
          p53_G1 = "P53_DEPENDENT_G1_DNA_DAMAGE",
          ChemStress = "CELLULAR_RESPONSE_TO_CHEMICAL_STRESS", Hypoxia = "HALLMARK_HYPOXIA")
IEG <- c("FOS","FOSB","JUN","JUNB","JUND","EGR1","EGR2","EGR3","IER2","IER3","NR4A1",
         "NR4A2","NR4A3","DUSP1","DUSP2","DUSP5","ZFP36","ZFP36L1","ZFP36L2","ATF3",
         "KLF2","KLF4","KLF6","BTG1","BTG2","SOCS3","CD69","RGS1","RGS2","HSPA1A",
         "HSPA1B","H3-3A","H3-3B","SGK1","TSC22D3","PER1","MYC","CXCR4","TNFAIP3","NFKBIA")
rib <- function(g) grepl("^RP[LS]|^FAU$|^UBA52$|^RPSA$", g)

## ---------------- gene sets ----------------
fe <- function(...) tryCatch(msigdbr::msigdbr(...), error = function(e) NULL)
grab <- function(co, su = NULL) {
  a <- list(species = "Homo sapiens", collection = co)
  if (!is.null(su)) a$subcollection <- su
  m <- do.call(fe, a)
  if (is.null(m)) m <- do.call(fe, c(list(db_species = "HS"), a))
  if (is.null(m)) { b <- list(species = "Homo sapiens", category = co)
    if (!is.null(su)) b$subcategory <- su; m <- do.call(fe, b) }
  if (is.null(m)) NULL else data.frame(set = m$gs_name,
    gene = if ("gene_symbol" %in% names(m)) m$gene_symbol else m$human_gene_symbol,
    stringsAsFactors = FALSE)
}
mm <- do.call(rbind, lapply(list(list("H", NULL), list("C2", "CP:REACTOME"),
                                 list("C2", "CGP")), function(x) grab(x[[1]], x[[2]])))
PATH <- split(mm$gene, mm$set); PATH <- lapply(PATH, unique)
NAMED <- vapply(WANT, function(p) { h <- names(PATH)[grepl(p, names(PATH))]
  if (!length(h)) NA_character_ else h[order(nchar(h))][1] }, "")
cat(sprintf("MSigDB: %d sets\n", length(PATH)))
print(data.frame(key = names(NAMED), msigdb = unname(NAMED)), row.names = FALSE)

## ---------------- CD8 pseudobulk ----------------
if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(RDS)
md <- obj@meta.data
md$.donor <- as.character(md$orig.ident); md$.sr <- as.character(md$singleR_label)
is_cd8 <- grepl("CD8 T cells", md$.sr)
cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
donors <- sort(unique(md$.donor))
PB <- vapply(donors, function(d)
  Matrix::rowSums(cnt[, is_cd8 & md$.donor == d, drop = FALSE]), numeric(nrow(cnt)))
PB <- round(PB)[rowSums(round(PB) >= MIN_CNT) >= MIN_N, , drop = FALSE]
cd <- data.frame(
  row.names = donors,
  mGFR  = vapply(donors, function(d) as.numeric(md$mGFR[md$.donor == d][1]), numeric(1)))
cd$group <- factor(ifelse(cd$mGFR >= 50, "HIGH", "LOW"), levels = c("HIGH", "LOW"))
cd$batch <- factor(ifelse(donors %in% DEEP, "Deep", "Shallow"), levels = c("Shallow", "Deep"))
cat(sprintf("\npseudobulk %d genes x %d donors | Deep %dH/%dL, Shallow %dH/%dL\n",
            nrow(PB), ncol(PB),
            sum(cd$batch == "Deep" & cd$group == "HIGH"), sum(cd$batch == "Deep" & cd$group == "LOW"),
            sum(cd$batch == "Shallow" & cd$group == "HIGH"), sum(cd$batch == "Shallow" & cd$group == "LOW")))

## ---------------- DESeq2, two designs ----------------
run_de <- function(form) {
  d <- DESeqDataSetFromMatrix(PB, cd, form)
  d <- DESeq(d, quiet = TRUE)
  r <- as.data.frame(results(d, name = "group_LOW_vs_HIGH"))
  r$gene <- rownames(r); r[!is.na(r$stat), ]
}
DE <- list(A_group = run_de(~ group), B_batch_group = run_de(~ batch + group))
for (k in names(DE)) cat(sprintf("%-14s %d genes | padj<0.05: %d | PPP1R15A stat %+.2f padj %.3g\n",
  k, nrow(DE[[k]]), sum(DE[[k]]$padj < 0.05, na.rm = TRUE),
  DE[[k]]$stat[match("PPP1R15A", DE[[k]]$gene)], DE[[k]]$padj[match("PPP1R15A", DE[[k]]$gene)]))

## ---------------- fgsea ----------------
GS <- lapply(DE, function(r) {
  s <- setNames(r$stat, r$gene)
  f <- fgsea(PATH, s, minSize = 10, maxSize = 500, nPermSimple = 20000, eps = 0)
  f[order(f$pval), ] })
for (k in names(GS)) write.csv(apply(GS[[k]], 2, as.character),
  file.path(OUT, sprintf("F10_fgsea_%s.csv", k)), row.names = FALSE)

## ---------------- step 1: does `~ group` reproduce Fig. 3d? ----------------
cat("\n=============== step 1: reproduce the published Fig. 3d ===============\n")
cat(sprintf("%-12s %8s %8s | %8s %10s | %s\n",
            "set", "NES_pub", "padj_pub", "NES_here", "padj_here", "verdict"))
ok <- TRUE
for (i in seq_len(nrow(CLAIM))) {
  k <- CLAIM$key[i]; s <- NAMED[[k]]
  row <- GS$A_group[GS$A_group$pathway == s, ]
  if (!nrow(row)) { cat(sprintf("%-12s %8.2f %8.1g | %s\n", k, CLAIM$NES[i], CLAIM$padj[i],
                                "NOT RETURNED")); ok <- FALSE; next }
  d <- abs(row$NES - CLAIM$NES[i])
  cat(sprintf("%-12s %8.2f %8.1g | %8.2f %10.2g | %s\n", k, CLAIM$NES[i], CLAIM$padj[i],
              row$NES, row$padj, ifelse(d < 0.4, "matches", "DIFFERS")))
  if (d >= 0.4) ok <- FALSE
}
cat(ifelse(ok,
  "\n-> reproduces. The model-A / model-B comparison below is like for like.\n",
  paste("\n-> DOES NOT reproduce. The published Fig. 3d used a different ranking,",
        "gene filter or\n   gene-set version. Resolve that before reading anything below",
        "as a batch effect.\n")))

## ---------------- step 2 + 3: compare, and classify the leading edges ----------------
cat("\n=============== step 2: with and without the batch term ===============\n")
cat(sprintf("%-12s | %18s | %18s | %s\n", "set", "A  ~group", "B  ~batch+group", "leading edge (B)"))
res <- do.call(rbind, lapply(names(NAMED), function(k) {
  s <- NAMED[[k]]; out <- list()
  for (mo in names(GS)) {
    r <- GS[[mo]][GS[[mo]]$pathway == s, ]
    out[[mo]] <- if (nrow(r)) r else NULL
  }
  if (is.null(out$A_group) || is.null(out$B_batch_group)) return(NULL)
  le <- unlist(out$B_batch_group$leadingEdge)
  cat(sprintf("%-12s | NES %+5.2f padj %6.3g | NES %+5.2f padj %6.3g | %d genes: %d ribo, %d IEG\n",
              k, out$A_group$NES, out$A_group$padj,
              out$B_batch_group$NES, out$B_batch_group$padj,
              length(le), sum(rib(le)), sum(le %in% IEG)))
  data.frame(key = k, msigdb = s,
             NES_A = out$A_group$NES, padj_A = out$A_group$padj,
             NES_B = out$B_batch_group$NES, padj_B = out$B_batch_group$padj,
             le_n_A = length(unlist(out$A_group$leadingEdge)),
             le_ribo_A = sum(rib(unlist(out$A_group$leadingEdge))),
             le_n_B = length(le), le_ribo_B = sum(rib(le)), le_ieg_B = sum(le %in% IEG),
             le_top_B = paste(head(le, 15), collapse = "/"), stringsAsFactors = FALSE) }))
write.csv(res, file.path(OUT, "F10_named_sets.csv"), row.names = FALSE)

cat("\n--- leading-edge genes under ~ batch + group ---\n")
for (i in seq_len(nrow(res))) with(res[i, ], cat(sprintf("%-12s %s\n", key, le_top_B)))

cat("\n=============== what else is significant under ~ batch + group ===============\n")
top <- GS$B_batch_group[GS$B_batch_group$padj < 0.05, ]
cat(sprintf("%d sets at padj < 0.05 (model A had %d)\n",
            nrow(top), sum(GS$A_group$padj < 0.05, na.rm = TRUE)))
if (nrow(top)) for (i in seq_len(min(20, nrow(top)))) {
  le <- unlist(top$leadingEdge[i])
  cat(sprintf("  %-58s NES %+5.2f padj %7.1g  LE %3d (ribo %d)\n",
              substr(top$pathway[i], 1, 58), top$NES[i], top$padj[i], length(le), sum(rib(le)))) }
cat(sprintf("\nwritten to %s\n", OUT))
