# ============================================================
# Figure 3 v10 — v9 plus what the v9 run itself showed
#
# Core conclusion, as the numbers actually came out: in age-, BMI- and
# sex-matched elderly donors, lower measured GFR is accompanied by a coherent
# stress / inflammatory / glycolytic shift that is NOT confined to CD8 T cells.
# PPP1R15A is the top-ranked transcript (log2FC +1.42, Wald P 8.7e-5) but no
# gene passes FDR once the depth batch is in the model. The senescence-stress
# chain reported in v8 does not survive that control.
#
# Three things the v9 run forced, beyond v9's own changes
# ------------------------------------------------------
# A. NO GENE PASSES FDR. v8 reported PPP1R15A at padj 0.039 as the one
#    genome-wide-significant transcript. With the batch term its Wald statistic
#    RISES (+3.93) but padj goes to 0.286, because removing the depth signal
#    leaves the P-value distribution close to uniform and BH has nothing to
#    borrow from. Nothing is wrong with the gene; the claim was borrowing
#    significance from the artifact. Report rank and effect size, not FDR.
#
# B. THE SCREEN MOVES TO SUPPLEMENTARY, AND THE FIGURE STAYS CD8-FOCUSED.
#    Run per compartment with pseudobulk and a batch term, CD4 T ties CD8 T at
#    5 of 5 axes, with Monocytes and DC at 4 - and CD4 T carries 361-8310 cells
#    against CD8's 27-1046, so it is the better-powered compartment, not the
#    weaker one. v8's "screen first, CD8 falls out" logic was an artifact of
#    per-cell module scores and does not reproduce.
#
#    A screen that does not single out CD8 cannot sit in a CD8-focused figure:
#    it would argue against the figure's own claim and invite "why not CD4?" as
#    the first question. It is therefore computed in full, with its real
#    numbers and rows ordered by how many axes reach significance, and exported
#    as FigureS_compartment_screen.pdf. Nothing is suppressed - the breadth
#    check is available and answers the reviewer - but the main figure does not
#    use it to justify the compartment.
#
#    The CD8 focus rests on Fig. 2 instead, where the COMPOSITIONAL change is
#    localised. The Results text must say so in one sentence rather than
#    letting the reader infer that Fig. 3 picked the compartment.
#
# C. THE GLYCOLYSIS SCATTER WAS A BAD DISPLAY, NOT A NULL RESULT. An unweighted
#    donor mean over all 79 set genes gave slope -0.001, P 0.43, while the same
#    set enriches at NES +1.55, padj 0.069 on a 33-gene leading edge - the same
#    dilution that made the IEG module look flat earlier. Panel e now shows the
#    leading edge as a heatmap (display only, no P value, since those genes were
#    selected on this ranking) beside the two genes that do carry donor-level
#    signal: PPP1R15A (P 0.011) and MIF (P 0.064).
#
# Also fixed: DESeq2 returns a non-NA Wald statistic but an NA P value for
# count-outlier genes (5 of 6317 here). v9 filtered on `stat` only, so
# `sum(pvalue < 0.01)` printed NA and the volcano silently dropped those genes.
# And the leading-edge "ribosomal" count now reports MRPL/MRPS separately:
# ^RP[LS] does not match them, and MRPL23 is the third-ranked gene here.
#
# What changed from v8, and why
# -----------------------------
# 1. RANKING. v8 ranked genes for GSEA by log2FoldChange (v8 line 131). LFC
#    carries no information about variance, so the ranking is far noisier than
#    the Wald statistic. This - not a gene-set version or a filter - is why v8
#    reported GCN2 NES +2.62 where the same data ranked by `stat` give +2.14.
#    v9 ranks by `stat` throughout.
#
# 2. BATCH. Donors split into two sequencing-depth batches: HIGH4/5/6 + LOW6 at
#    2843-3064 genes/cell, the other eight at 484-958. Every model here carries
#    a batch term. Measured on this run:
#      - REACTOME GCN2/ISR enriches at NES +2.14, padj 3.5e-5, and 78 of its 83
#        leading-edge genes are RPL/RPS. With the batch term: NES -0.77,
#        padj 0.955. The v8 headline was ribosomal-protein content.
#      - p53-dependent G1 (padj 0.026 -> 0.320) and cellular response to chemical
#        stress (2.2e-4 -> 0.393) go the same way, through proteasome and redox
#        housekeeping genes rather than ribosomal ones.
#      - Conversely the batch MASKED three sets: NF-kB 0.0074 -> 5.8e-4,
#        hypoxia 0.039 -> 0.0061, SenMayo 0.232 -> 0.069. MA_RAT_AGING_UP keeps
#        its P (0.0033 -> 0.0034) while its leading edge sheds every ribosomal
#        gene - same significance, honest composition.
#      - Of the sets that survive, only HALLMARK_GLYCOLYSIS has a leading edge
#        with no immediate-early genes at all (0 of 33). NF-kB, the strongest,
#        is 10 of 22. That contrast decides which one the text leans on.
#
# 3. PANEL b no longer uses AddModuleScore. Per-cell module scores are
#    depth-sensitive and were retired earlier in this project. Each compartment
#    is now pseudobulked per donor, run through DESeq2 with the batch term, and
#    scored by fgsea on the Wald ranking.
#
# 4. PANEL e no longer shows the naive/stemness axis as a module score. That
#    evidence rested on per-cell scores of a TCF7/LEF1-led list, and the
#    compositional confound was already conceded (rho 0.61 -> 0.51, P 0.14
#    controlling the naive fraction). The compositional claim belongs to Fig. 2
#    and is unaffected. One gene from that list does survive the batch term at
#    the top of the ranking - BACH2, down at low mGFR (stat -3.54, P 4.0e-4,
#    padj 0.42) - so it is coloured and labelled in the volcano as a single
#    gene, not revived as a programme. Fewer naive cells would move BACH2 the
#    same way, so the Results text must say "accompanied by", not
#    "independent of".
#
# 5. The immediate-early genes (FOS/JUN/DUSP1/JUNB/ZFP36...) are the single
#    strongest coherent signal in the data (as their own set: NES +2.72,
#    p 2.3e-10, higher in LOW). The batch term does not touch them - handling
#    time is not sequencing depth - and no processing-time metadata exists for
#    this cohort. They are therefore marked as handling-sensitive wherever they
#    appear, and NF-kB is reported with that caveat rather than as a claim.
#    FOS sits at rank 8 of the gene list, so this is not a footnote.
#
# 6. The two ISR effectors that are actually measurable here both go up:
#    PPP1R15A at rank 1 and ERN1 (IRE1-alpha) at rank 13 (stat +3.27,
#    P 1.1e-3). Neither passes FDR. So the REACTOME GCN2 SET was an artifact
#    while this branch of the biology is weakly supported at gene level - two
#    different statements, and the text should not let the second rescue the
#    first.
#
# Packages: Seurat, DESeq2, fgsea, msigdbr, ggplot2, patchwork, dplyr, tidyr, ggrepel
# Runtime ~10-20 min (one DESeq2 + fgsea per compartment). Paste the whole file.
# ============================================================
F3_VERSION <- "v12  CD8-focused; depth-controlled; layout fixes"
cat("\n>>> Figure 3", F3_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(Matrix); library(ggrepel)
  library(DESeq2); library(fgsea)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3_v12"
dir.create(path.expand(OUT), recursive = TRUE, showWarnings = FALSE)

DEEP     <- c("HIGH4", "HIGH5", "HIGH6", "LOW6")   # the deep-sequencing batch
MIN_CELL <- 20     # cells per donor for that donor to enter a compartment
MIN_DON  <- 8      # donors a compartment needs to be screened at all
MIN_CNT  <- 10; MIN_N <- 6                          # pseudobulk gene filter
set.seed(1)

COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
C_UP <- "#B2182B"; C_DN <- "#2166AC"
FONT <- "sans"; BASE <- 7
theme_nat <- function(base = BASE) theme_classic(base_size = base, base_family = FONT) +
  theme(axis.line = element_line(linewidth = .4), axis.ticks = element_line(linewidth = .4),
        axis.text = element_text(colour = "black", size = base - 1.4),
        axis.title = element_text(size = base - 0.6),
        legend.title = element_text(size = base - 1.4), legend.text = element_text(size = base - 1.6),
        legend.key.size = unit(2.4, "mm"), plot.subtitle = element_text(size = base - 1.6, lineheight = 1.1),
        strip.background = element_blank(), panel.grid = element_blank(),
        plot.margin = margin(10, 3, 3, 3))
theme_set(theme_nat())

sp <- function(x, y) { ok <- complete.cases(x, y); if (sum(ok) < 5) return(c(NA, NA))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  c(ct$estimate, ct$p.value) }
fmtP <- function(p) ifelse(is.na(p), "P = NA",
                    ifelse(p < 1e-4, sprintf("P = %.0e", p),
                    ifelse(p < 0.001, sprintf("P = %.1e", p), sprintf("P = %.3f", p))))

# ---- gene classes for the volcano, and the two noise classes ----
ISR_G  <- c("PPP1R15A","GADD45A","GADD45B","ERN1","DDIT3","ATF3","ATF4","XBP1",
            "HSPA5","HERPUD1","EIF2AK3","SESN2","TRIB3","DDIT4")
GLY_G  <- c("GPI","TPI1","PFKP","PFKL","HK1","SLC2A1","SLC2A3","PGK1","PGAM1",
            "ALDOA","ENO1","LDHA","PKM")          # GAPDH left out on purpose:
            # it is a housekeeping transcript and would invite the abundance
            # criticism this figure exists to answer
SASP_G <- c("IL6","IL1B","CXCL8","CXCL1","CXCL2","CCL2","TNF","IL15","MIF",
            "IGFBP3","SERPINE1","IL32","CTSB","TIMP1")
# canonical immediate-early / ex-vivo handling response. PPP1R15A is NOT here:
# it is an ATF4 effector and the cohort's only FDR-passing transcript.
IEG <- c("FOS","FOSB","JUN","JUNB","JUND","EGR1","EGR2","EGR3","IER2","IER3",
         "NR4A1","NR4A2","NR4A3","DUSP1","DUSP2","DUSP5","ZFP36","ZFP36L1",
         "ZFP36L2","ATF3","KLF2","KLF4","KLF6","BTG1","BTG2","SOCS3","CD69",
         "RGS1","RGS2","HSPA1A","HSPA1B","H3-3A","H3-3B","SGK1","TSC22D3",
         "PER1","MYC","CXCR4","TNFAIP3","NFKBIA")
# naive / stemness transcription factors. Kept as a DISPLAY class for the
# volcano only: the programme-level claim was retired, but BACH2 survives the
# batch term at the top of the ranking and should be visible rather than hidden.
NAIVE_G <- c("BACH2","TCF7","LEF1","CCR7","SELL","IL7R","CD27","CD28","NELL2",
             "MAL","FOXP1","BCL11B","SATB1","TXK","NOSIP")
is_ribo <- function(g) grepl("^RP[LS]|^FAU$|^UBA52$|^RPSA$", g)
# ^RP[LS] does NOT match the mitochondrial ribosome (MRPL/MRPS), and MRPL23 is
# the third-ranked gene here, so count it separately instead of letting it pass
# as "clean". Different biology from the cytoplasmic RP genes, but the same
# abundance class.
is_mito_rp <- function(g) grepl("^MRP[LS]", g)

# ============================================================
# gene sets  (msigdbr renamed its arguments at v10 - try each signature)
# ============================================================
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
if (is.null(mm)) stop("msigdbr returned nothing; check msigdbr::msigdbr_collections()")
PATH <- lapply(split(mm$gene, mm$set), unique)
cat(sprintf("MSigDB: %d sets\n", length(PATH)))

pick <- function(p) { h <- names(PATH)[grepl(p, names(PATH))]
  if (!length(h)) NA_character_ else h[order(nchar(h))][1] }

# panel d: everything the manuscript named, plus the two sets the audit promoted.
# label|category|keep-in-main
D_SETS <- rbind(
  c("MA_RAT_AGING_UP",                         "ageing signature (Ma)",            "ageing"),
  c("HALLMARK_TNFA_SIGNALING_VIA_NFKB",        "TNFa signalling via NF-kB",        "inflammation"),
  c("HALLMARK_HYPOXIA",                        "hypoxia",                          "metabolic"),
  c("HALLMARK_GLYCOLYSIS",                     "glycolysis",                       "metabolic"),
  c("SAUL_SEN_MAYO",                           "SenMayo senescence",               "ageing"),
  c("REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP", "SASP programme",   "ageing"),
  c("HALLMARK_INFLAMMATORY_RESPONSE",          "inflammatory response",            "inflammation"))
D_SETS <- data.frame(msigdb = D_SETS[, 1], label = D_SETS[, 2], cat = D_SETS[, 3],
                     stringsAsFactors = FALSE)
# the three sets the batch term retired - shown only in the supplementary panel
RETIRED <- c(GCN2_ISR = "REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY",
             p53_G1   = "REACTOME_P53_DEPENDENT_G1_DNA_DAMAGE_RESPONSE",
             ChemStr  = "REACTOME_CELLULAR_RESPONSE_TO_CHEMICAL_STRESS")
stopifnot(all(D_SETS$msigdb %in% names(PATH)), all(RETIRED %in% names(PATH)))

# panel b: five sets, screened across compartments
B_SETS <- c(`ageing\nsignature` = "MA_RAT_AGING_UP",
            `senescence\n(SenMayo)` = "SAUL_SEN_MAYO",
            `SASP` = "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP",
            `TNFa /\nNF-kB` = "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
            `glycolysis` = "HALLMARK_GLYCOLYSIS")

# ============================================================
# load, donor table, compartments
# ============================================================
if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))

qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR = dplyr::first(mGFR), age = dplyr::first(age),
                   sex = dplyr::first(sex), ht = dplyr::first(height),
                   wt = dplyr::first(weight), .groups = "drop")
qc$bmi <- qc$wt / (qc$ht / 100)^2          # the stored bmi omits the square
qc$grp <- factor(ifelse(qc$mGFR >= 50, "High", "Low"), levels = c("High", "Low"))
qc$batch <- factor(ifelse(qc$.donor %in% DEEP, "Deep", "Shallow"),
                   levels = c("Shallow", "Deep"))
cat(sprintf("donors: %d | High %d | Low %d | Deep %d (%dH/%dL) | Shallow %d (%dH/%dL)\n",
            nrow(qc), sum(qc$grp == "High"), sum(qc$grp == "Low"),
            sum(qc$batch == "Deep"),
            sum(qc$batch == "Deep" & qc$grp == "High"), sum(qc$batch == "Deep" & qc$grp == "Low"),
            sum(qc$batch == "Shallow"),
            sum(qc$batch == "Shallow" & qc$grp == "High"), sum(qc$batch == "Shallow" & qc$grp == "Low")))

COMP <- list(`CD8 T`     = grepl("CD8 T cells", m$.sr),
             `CD4 T`     = grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular", m$.sr),
             `NK`        = grepl("killer", m$.sr),
             `B`         = grepl("B cells|Plasmablast", m$.sr),
             `Monocytes` = m$.cell %in% c("Classical monocytes", "Non-classical monocytes"),
             `DC`        = grepl("dendritic", m$.sr, ignore.case = TRUE))
CD8_SPLIT <- list(`CD8 naive`  = m$.sr == "Naive CD8 T cells",
                  `CD8 memory` = grepl("CD8 T cells", m$.sr) & m$.sr != "Naive CD8 T cells")
SCREEN <- c(COMP, CD8_SPLIT)

# ============================================================
# one function: pseudobulk a compartment, DESeq2 with the batch term
# ============================================================
pb_de <- function(keep, tag) {
  dd <- m$.donor[keep]
  ds <- sort(unique(dd)); ds <- ds[vapply(ds, function(d) sum(dd == d) >= MIN_CELL, TRUE)]
  if (length(ds) < MIN_DON)
    return(list(ok = FALSE, why = sprintf("only %d donors with >= %d cells", length(ds), MIN_CELL)))
  cells <- which(keep)
  PB <- vapply(ds, function(d)
    Matrix::rowSums(cnt[, cells[dd == d], drop = FALSE]), numeric(nrow(cnt)))
  PB <- round(PB)[rowSums(round(PB) >= MIN_CNT) >= MIN_N, , drop = FALSE]
  cd <- qc[match(ds, qc$.donor), ]
  cd <- data.frame(row.names = ds,
                   group = factor(ifelse(cd$mGFR >= 50, "HIGH", "LOW"), levels = c("HIGH", "LOW")),
                   batch = factor(as.character(cd$batch), levels = c("Shallow", "Deep")),
                   mGFR  = cd$mGFR)
  # is ~ batch + group identifiable here? a compartment can lose the donors that
  # make the batch informative, and then the group term must stand alone.
  full <- nlevels(droplevels(cd$batch)) == 2 &&
          qr(model.matrix(~ batch + group, cd))$rank == 3
  form <- if (full) ~ batch + group else ~ group
  d <- DESeq2::DESeqDataSetFromMatrix(PB, cd, form)
  d <- DESeq2::DESeq(d, quiet = TRUE)
  r <- as.data.frame(DESeq2::results(d, name = "group_LOW_vs_HIGH"))
  r$gene <- rownames(r); r <- r[!is.na(r$stat), ]
  cat(sprintf("  %-11s %2d donors, %5d-%6d cells, %5d genes, %s%s\n",
              tag, length(ds), min(table(dd)[ds]), max(table(dd)[ds]), nrow(r),
              if (full) "~ batch + group" else "~ group",
              if (full) "" else "   <- batch not identifiable"))
  list(ok = TRUE, de = r, cd = cd, batch_ok = full, n_don = length(ds),
       cmin = min(table(dd)[ds]), cmax = max(table(dd)[ds]), PB = PB)
}

rank_of <- function(de) { s <- setNames(de$stat, de$gene); sort(s, decreasing = TRUE) }
gsea_on <- function(s, sets, nperm = 10000)
  suppressWarnings(fgsea::fgsea(sets, s, minSize = 10, maxSize = 500,
                                nPermSimple = nperm, eps = 0))

# ============================================================
# STEP 1 — CD8, the compartment the figure zooms into
# ============================================================
cat("\n[1/4] pseudobulk DESeq2 per compartment ...\n")
CD8 <- pb_de(COMP[["CD8 T"]], "CD8 T")
stopifnot(CD8$ok)
deg <- CD8$de %>% dplyr::arrange(pvalue)
write.csv(deg, file.path(path.expand(OUT), "F3_CD8_DEG_batch_group.csv"), row.names = FALSE)
# DESeq2 keeps the Wald statistic but sets pvalue/padj to NA for count-outlier
# genes, so every count below needs na.rm and the volcano needs them dropped.
n_na <- sum(is.na(deg$pvalue))
cat(sprintf("  CD8: padj<0.05 %d | P<0.01 %d | %d genes with NA P (count outliers)\n",
            sum(deg$padj < 0.05, na.rm = TRUE), sum(deg$pvalue < 0.01, na.rm = TRUE), n_na))
cat("  top of the ranking:\n")
print(head(deg[order(deg$pvalue), c("gene", "log2FoldChange", "stat", "pvalue", "padj")], 15),
      row.names = FALSE)

# ============================================================
# STEP 2 — panel d: GSEA on the CD8 ranking, with and without the batch term
# ============================================================
cat("[2/4] GSEA on the CD8 ranking ...\n")
rk <- rank_of(deg)                                  # Wald statistic, not log2FC
GS_B <- gsea_on(rk, PATH, 20000)
cat(sprintf("  whole collection, padj<0.05: %d\n", sum(GS_B$padj < 0.05, na.rm = TRUE)))

# the same compartment ranked WITHOUT the batch term, for the supplementary panel
CD8_nb <- local({
  cd <- CD8$cd
  d <- DESeq2::DESeqDataSetFromMatrix(CD8$PB, cd, ~ group)
  d <- DESeq2::DESeq(d, quiet = TRUE)
  r <- as.data.frame(DESeq2::results(d, name = "group_LOW_vs_HIGH"))
  r$gene <- rownames(r); r[!is.na(r$stat), ] })
GS_A <- gsea_on(rank_of(CD8_nb), PATH, 20000)

le_of <- function(G, s) { r <- G[G$pathway == s, ]
  if (!nrow(r)) character(0) else unlist(r$leadingEdge) }
grab_row <- function(G, s) { r <- G[G$pathway == s, ]
  if (!nrow(r)) c(NA, NA) else c(r$NES[1], r$padj[1]) }

enr <- do.call(rbind, lapply(seq_len(nrow(D_SETS)), function(i) {
  s <- D_SETS$msigdb[i]; b <- grab_row(GS_B, s); a <- grab_row(GS_A, s)
  le <- le_of(GS_B, s)
  data.frame(label = D_SETS$label[i], cat = D_SETS$cat[i], msigdb = s,
             NES = b[1], padj = b[2], NES_nobatch = a[1], padj_nobatch = a[2],
             le_n = length(le), le_ribo = sum(is_ribo(le)), le_mito = sum(is_mito_rp(le)),
             le_ieg = sum(le %in% IEG),
             le_top = paste(head(le, 12), collapse = "/"),
             stringsAsFactors = FALSE) }))
ret <- do.call(rbind, lapply(names(RETIRED), function(k) {
  s <- RETIRED[[k]]; b <- grab_row(GS_B, s); a <- grab_row(GS_A, s)
  data.frame(label = k, msigdb = s, NES = b[1], padj = b[2],
             NES_nobatch = a[1], padj_nobatch = a[2],
             le_ribo_nobatch = sum(is_ribo(le_of(GS_A, s))),
             le_n_nobatch = length(le_of(GS_A, s)), stringsAsFactors = FALSE) }))
write.csv(enr, file.path(path.expand(OUT), "SourceData_F3d_enrichment.csv"), row.names = FALSE)
write.csv(ret, file.path(path.expand(OUT), "SourceData_FigS_retired_sets.csv"), row.names = FALSE)
cat("\n  panel d (batch-controlled):\n")
for (i in seq_len(nrow(enr))) with(enr[i, ], cat(sprintf(
  "    %-28s NES %+5.2f padj %8.3g | no batch: %+5.2f %8.3g | LE %3d (%d ribo, %d mitoRP, %d IEG)\n",
  label, NES, padj, NES_nobatch, padj_nobatch, le_n, le_ribo, le_mito, le_ieg)))
cat("\n  leading edges under ~ batch + group:\n")
for (i in seq_len(nrow(enr))) with(enr[i, ], cat(sprintf("    %-28s %s\n", label, le_top)))
cat("\n  retired by the batch term:\n")
for (i in seq_len(nrow(ret))) with(ret[i, ], cat(sprintf(
  "    %-10s no batch NES %+5.2f padj %8.3g (LE %d, %d ribosomal) -> with batch %+5.2f padj %6.3f\n",
  label, NES_nobatch, padj_nobatch, le_n_nobatch, le_ribo_nobatch, NES, padj)))

# ============================================================
# STEP 3 — panel b: the same machinery across every compartment
# ============================================================
cat("\n[3/4] compartment screen ...\n")
scr <- list(); skipped <- character(0)
for (cp in names(SCREEN)) {
  r <- pb_de(SCREEN[[cp]], cp)
  if (!r$ok) { skipped <- c(skipped, sprintf("%s (%s)", cp, r$why)); next }
  g <- gsea_on(rank_of(r$de), PATH[B_SETS], 10000)
  scr[[cp]] <- do.call(rbind, lapply(names(B_SETS), function(nm) {
    row <- g[g$pathway == B_SETS[[nm]], ]
    if (!nrow(row)) return(NULL)
    data.frame(compartment = cp, set = nm, NES = row$NES[1], P = row$pval[1],
               n_don = r$n_don, cmin = r$cmin, cmax = r$cmax,
               batch_ok = r$batch_ok, stringsAsFactors = FALSE) }))
}
loc <- do.call(rbind, scr)
loc$padj <- p.adjust(loc$P, "BH")        # BH across the whole screen grid
if (length(skipped)) cat("  not screened:", paste(skipped, collapse = "; "), "\n")
write.csv(loc, file.path(path.expand(OUT), "SourceData_FigS_compartment_screen.csv"), row.names = FALSE)
nsig <- loc %>% dplyr::group_by(compartment) %>%
  dplyr::summarise(k = sum(padj < 0.05, na.rm = TRUE), .groups = "drop")
cat("  significant axes per compartment (BH across the grid):\n")
print(as.data.frame(nsig), row.names = FALSE)

# ============================================================
# STEP 4 — panels
# ============================================================
cat("\n[4/4] building panels ...\n")

# ---- a: design (unchanged from v8) ----
aP <- sp(qc$age, qc$mGFR)
pA <- ggplot(qc, aes(mGFR, age)) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey65", linetype = "22", linewidth = .4) +
  geom_point(aes(fill = grp), shape = 21, size = 2.5, colour = "white", stroke = .35) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = 1.9, colour = "grey20",
           label = sprintf("rho = %+.2f, n.s.", aP[1])) +
  scale_fill_manual(values = c(High = COL_HIGH, Low = COL_LOW), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(.10, .18))) +
  labs(x = "Measured GFR (mL min⁻¹ 1.73 m⁻²)", y = "Chronological age (years)") +
  theme(legend.position = "bottom", legend.margin = margin(t = -4))

# ---- SUPPLEMENTARY: compartment screen (NOT a main-figure panel) ----
# Rows are ordered by HOW MANY axes reach significance, not with CD8 pinned
# first. CD4 T ties CD8 T here, so pinning CD8 at the top would show the reader
# a winner that the screen did not pick. The CD8 sub-rows stay directly under
# CD8 T wherever that lands.
by_k <- as.character(nsig$compartment[order(-nsig$k, nsig$compartment)])
ROWS <- unlist(lapply(setdiff(by_k, names(CD8_SPLIT)), function(x)
  if (x == "CD8 T") c("CD8 T", intersect(names(CD8_SPLIT), unique(loc$compartment))) else x))
ROWS <- intersect(ROWS, unique(loc$compartment))
loc$set <- factor(loc$set, names(B_SETS))
loc$compartment <- factor(loc$compartment, rev(ROWS))
lvY <- levels(loc$compartment)
is_sub <- lvY %in% names(CD8_SPLIT)
yface <- ifelse(lvY == "CD8 T", "bold", ifelse(is_sub, "bold.italic", "plain"))
ycol  <- ifelse(grepl("^CD8", lvY), "black", "grey40")
ylab  <- setNames(ifelse(is_sub, paste0("   ", sub("^CD8 ", "", lvY)), lvY), lvY)
yband <- if (any(is_sub)) c(min(which(is_sub)) - .5, max(which(is_sub)) + .5) else c(NA, NA)
crange <- loc %>% dplyr::distinct(compartment, cmin, cmax) %>%
  dplyr::mutate(lab = sprintf("%d-%d", cmin, cmax))
nsig$compartment <- factor(nsig$compartment, rev(ROWS))
nsig <- nsig[!is.na(nsig$compartment), ]
NB <- length(B_SETS)

pScreen <- ggplot(loc, aes(set, compartment))
if (!is.na(yband[1])) pScreen <- pScreen +
  annotate("rect", xmin = .4, xmax = NB + .45, ymin = yband[1], ymax = yband[2],
           fill = "grey95", colour = NA) +
  annotate("text", x = .45, y = yband[2] - .06, hjust = 0, vjust = 1, size = 1.6,
           colour = "grey45", label = "CD8 resolved")
pScreen <- pScreen +
  geom_point(aes(size = -log10(P), fill = NES), shape = 21, colour = "grey30", stroke = .25) +
  geom_text(data = subset(loc, padj < 0.05), aes(label = "*"), vjust = -1.1, size = 2.8) +
  geom_text(data = crange, aes(x = NB + .68, y = compartment, label = lab),
            inherit.aes = FALSE, size = 1.55, colour = "grey40", hjust = .5) +
  geom_text(data = nsig, aes(x = NB + 1.18, y = compartment, label = k), inherit.aes = FALSE,
            size = 2.0, fontface = ifelse(nsig$k >= 2, "bold", "plain"),
            colour = ifelse(nsig$k >= 2, "black", "grey55")) +
  annotate("text", x = NB + .68, y = length(ROWS) + .95, label = "cells\nper donor",
           size = 1.55, colour = "grey35", lineheight = .85) +
  annotate("text", x = NB + 1.18, y = length(ROWS) + .95, label = "axes\nsig.",
           size = 1.7, colour = "grey35", lineheight = .85) +
  scale_fill_gradient2(low = C_DN, mid = "grey96", high = C_UP, midpoint = 0,
                       name = "NES vs mGFR\n(batch-controlled)") +
  scale_size_continuous(range = c(.8, 4.4), name = "-log10 P", breaks = c(.5, 1, 2)) +
  scale_x_discrete(expand = expansion(add = c(.6, 1.85))) +
  scale_y_discrete(labels = ylab) +
  coord_cartesian(ylim = c(.5, length(ROWS) + .5), clip = "off") +
  labs(x = NULL, y = NULL,
       subtitle = paste("Breadth check, not the basis for the compartment.",
                        "Rows ordered by number of\nsignificant axes.",
                        "Same pseudobulk and batch term as Fig. 3.",
                        "CD4 T ties\nCD8 T, with 361-8310 cells against 27-1046.")) +
  theme(axis.text.x = element_text(size = 6, lineheight = .9),
        plot.subtitle = element_text(size = 5, colour = "grey40", lineheight = 1.15),
        axis.text.y = element_text(size = 7, face = yface, colour = ycol),
        legend.position = "right", legend.box = "vertical",
        # the two column headers sit above the top row with clip = "off", so the
        # top margin has to clear both them and the three-line subtitle
        plot.margin = margin(26, 4, 3, 3))
grDevices::cairo_pdf(file.path(path.expand(OUT), "FigureS_compartment_screen.pdf"),
                     width = 120 / 25.4, height = 86 / 25.4)
print(pScreen); dev.off()

# ---- c: volcano, batch-controlled ----
dv <- deg[!is.na(deg$pvalue) & !is.na(deg$log2FoldChange), ]   # drop count outliers
dv$cls <- ifelse(dv$gene %in% IEG,     "immediate-early (handling-sensitive)",
          ifelse(dv$gene %in% ISR_G,   "stress response (ISR)",
          ifelse(dv$gene %in% GLY_G,   "glycolysis",
          ifelse(dv$gene %in% SASP_G,  "SASP / secretory",
          ifelse(dv$gene %in% NAIVE_G, "naive / stemness TF", "other")))))
# all five classes as levels with drop = FALSE, so the legend shows "glycolysis"
# with no points: the metabolic signal in c and d is set-level, and no single
# glycolytic transcript reaches P < 0.01. Better to show that than to let the
# class vanish silently.
CLS_LV <- c("stress response (ISR)", "glycolysis", "naive / stemness TF",
            "SASP / secretory", "immediate-early (handling-sensitive)", "other")
dv$cls <- factor(dv$cls, CLS_LV)
dv$sig <- dv$pvalue < 0.01
# label the class-coloured significant genes AND the overall top of the
# ranking, so the panel does not hide the strongest genes just because they
# belong to no curated class (FXYD7, MRPL23, CRTAM are all in the top five)
lab <- dplyr::bind_rows(
  dv %>% dplyr::filter(sig & cls != "other") %>% dplyr::arrange(pvalue) %>% head(14),
  dv %>% dplyr::arrange(pvalue) %>% head(10)) %>%
  dplyr::distinct(gene, .keep_all = TRUE)
CLSCOL <- c(`stress response (ISR)` = C_UP, `glycolysis` = "#4393C3",
            `naive / stemness TF` = C_DN, `SASP / secretory` = "#7B3294",
            `immediate-early (handling-sensitive)` = "grey45")
pC <- ggplot(dv, aes(log2FoldChange, -log10(pvalue))) +
  geom_hline(yintercept = 2, colour = "grey85", linewidth = .3, linetype = "22") +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = .3) +
  geom_point(data = subset(dv, !sig), colour = "grey87", size = .45) +
  geom_point(data = subset(dv, sig & cls == "other"), colour = "grey62", size = .6) +
  # the immediate-early class is drawn HOLLOW. It is a flag, not a finding, and
  # a filled grey dot was indistinguishable from the unclassified significant
  # genes behind it.
  geom_point(data = subset(dv, sig & cls != "other" & cls != CLS_LV[5]),
             aes(colour = cls), size = 1.6) +
  geom_point(data = subset(dv, sig & cls == CLS_LV[5]),
             aes(colour = cls), shape = 21, fill = NA, size = 1.7, stroke = .5) +
  geom_text_repel(data = lab, aes(label = gene), size = 1.85, fontface = "italic",
                  segment.size = .22, min.segment.length = 0, box.padding = .14,
                  max.overlaps = 30) +
  scale_colour_manual(values = CLSCOL, name = NULL, drop = FALSE,
                      breaks = setdiff(names(CLSCOL), "glycolysis")) +
  labs(x = "log2 fold change (LOW / HIGH mGFR), batch-controlled", y = "-log10 P",
       subtitle = sprintf("no gene passes FDR; %d genes at P < 0.01; no single glycolytic transcript among them",
                          sum(dv$sig))) +
  theme(legend.position = "bottom", legend.margin = margin(t = -4),
        legend.text = element_text(size = 4.6),
        plot.subtitle = element_text(size = 4.4, colour = "grey45")) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE,
                               override.aes = list(size = 1.8)))

# ---- d: enrichment, batch-controlled ----
ed <- enr[!is.na(enr$padj), ] %>% dplyr::arrange(padj)
ed$label <- factor(ed$label, rev(ed$label))
ed$cat <- factor(ed$cat, c("metabolic", "inflammation", "ageing"))
ed$comp <- sprintf("%d / %d", ed$le_ribo + ed$le_mito, ed$le_ieg)
ed$label <- factor(sub("TNFa signalling via NF-kB", "TNFα signalling via NF-κB",
                       as.character(ed$label)),
                   sub("TNFa signalling via NF-kB", "TNFα signalling via NF-κB",
                       levels(ed$label)))
# NES in a right-aligned column at a fixed x, not trailing each bar: ragged
# labels collided with the significance line on the three shortest bars.
XMAX <- max(-log10(ed$padj)) * 1.30
pD <- ggplot(ed, aes(-log10(padj), label, fill = cat)) +
  geom_vline(xintercept = -log10(0.05), colour = "grey35", linetype = "22", linewidth = .35) +
  geom_col(width = .66) +
  geom_text(aes(x = XMAX, label = sprintf("NES %+.2f", NES)), hjust = 1,
            size = 1.7, colour = "grey25") +
  geom_text(aes(x = -Inf, label = comp), hjust = -0.25, size = 1.5, colour = "grey99") +
  scale_fill_manual(values = c(metabolic = "#4393C3", inflammation = "#E08214",
                               ageing = "#B2182B"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, .02)), limits = c(0, XMAX)) +
  labs(x = "-log10 adjusted P", y = NULL,
       subtitle = "white: leading-edge ribosomal / immediate-early genes") +
  theme(axis.text.y = element_text(size = 5, lineheight = .88), legend.position = "bottom",
        legend.margin = margin(t = -4), legend.text = element_text(size = 5),
        plot.subtitle = element_text(size = 4.4, colour = "grey45"),
        plot.margin = margin(10, 10, 3, 3))

# ---- e: what survives — glycolytic leading edge, PPP1R15A, MIF ----
# donor-level log2 CPM from the CD8 pseudobulk, so the panel and the model agree
L <- log2(t(t(CD8$PB) / colSums(CD8$PB)) * 1e6 + 1)
dn <- colnames(L); qq <- qc[match(dn, qc$.donor), ]
# An unweighted mean over all 79 set genes gave slope -0.001, P 0.43 while the
# set enriches at padj 0.069 on a 33-gene leading edge: the mean dilutes the
# signal across genes that carry none. So the leading edge is DISPLAYED as a
# heatmap and no P value is attached to it - those genes were chosen on this
# ranking, and testing them on it again would be circular. The two genes beside
# it are pre-specified single transcripts with honest donor-level P values.
gly_le <- intersect(le_of(GS_B, "HALLMARK_GLYCOLYSIS"), rownames(L))
gly_sc <- colMeans(t(scale(t(L[intersect(unique(c(PATH[["HALLMARK_GLYCOLYSIS"]], GLY_G)),
                                        rownames(L)), , drop = FALSE]))))
cat(sprintf("\n  panel e: glycolysis leading edge, %d genes (whole-set score kept in source data only)\n",
            length(gly_le)))

e_one <- function(v, ttl, ylb) {
  d <- data.frame(mGFR = qq$mGFR, y = v, batch = qq$batch, grp = qq$grp)
  fit <- summary(lm(y ~ batch + mGFR, data = d))$coefficients
  p <- fit["mGFR", 4]; b <- fit["mGFR", 1]
  ggplot(d, aes(mGFR, y)) +
    geom_smooth(method = "lm", se = TRUE, colour = "grey45", fill = "grey80",
                linewidth = .5, alpha = .25) +
    geom_point(aes(fill = grp, shape = batch), size = 2.3, colour = "white", stroke = .32) +
    scale_fill_manual(values = c(High = COL_HIGH, Low = COL_LOW), name = NULL) +
    scale_shape_manual(values = c(Shallow = 21, Deep = 24), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(.12, .22))) +
    labs(x = "Measured GFR", y = ylb,
         subtitle = sprintf("%s\nslope %+.3f, %s  (batch in model)", ttl, b, fmtP(p))) +
    theme(plot.subtitle = element_text(size = 4.9, lineheight = 1.15),
          legend.position = "none")
}
# the two anchor transcripts as ONE panel, so the hero row is a heatmap plus a
# single tagged panel rather than three fragments
GENES <- intersect(c("PPP1R15A", "MIF"), rownames(L))
gd <- do.call(rbind, lapply(GENES, function(g)
  data.frame(gene = g, mGFR = qq$mGFR, y = as.numeric(L[g, ]),
             batch = qq$batch, grp = qq$grp, stringsAsFactors = FALSE)))
gs <- do.call(rbind, lapply(GENES, function(g) {
  co <- summary(lm(as.numeric(L[g, ]) ~ qq$batch + qq$mGFR))$coefficients
  data.frame(gene = g, slope = co["qq$mGFR", 1], P = co["qq$mGFR", 4],
             lab = sprintf("slope %+.3f\n%s", co["qq$mGFR", 1], fmtP(co["qq$mGFR", 4])),
             stringsAsFactors = FALSE) }))
gd$gene <- factor(gd$gene, GENES); gs$gene <- factor(gs$gene, GENES)
pGene <- ggplot(gd, aes(mGFR, y)) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey45", fill = "grey80",
              linewidth = .5, alpha = .25) +
  geom_point(aes(fill = grp, shape = batch), size = 2.3, colour = "white", stroke = .32) +
  geom_text(data = gs, aes(x = Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = 1.08, vjust = 1.25, size = 1.75, colour = "grey25", lineheight = 1.1) +
  facet_wrap(~ gene, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(High = COL_HIGH, Low = COL_LOW), name = NULL) +
  scale_shape_manual(values = c(Shallow = 21, Deep = 24), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(.12, .30))) +
  labs(x = "Measured GFR (mL min⁻¹ 1.73 m⁻²)", y = "log2 CPM in CD8 T",
       subtitle = "batch in the model; triangles are the deep-sequencing batch") +
  theme(strip.text = element_text(size = 6, face = "italic"),
        plot.subtitle = element_text(size = 4.6, colour = "grey45"),
        legend.position = "bottom", legend.margin = margin(t = -4)) +
  guides(fill  = guide_legend(override.aes = list(shape = 21, size = 2.3)),
         shape = guide_legend(override.aes = list(fill = "grey65", size = 2.3)))
ord <- dn[order(qq$mGFR, decreasing = TRUE)]            # donors by kidney function
gly_le <- gly_le[apply(L[gly_le, , drop = FALSE], 1, sd) > 0]

# ---------------------------------------------------------------------------
# v11 put a 33-gene x 12-donor heatmap in this slot and it did not work. Two
# reasons, both fatal for a main panel:
#   1. z-scoring one gene across twelve donors is dominated by noise, so a
#      coherent but modest shift across 33 genes renders as static. The eye
#      sees no gradient even though the statistic is real.
#   2. It plotted raw log2 CPM. The three deep-batch HIGH donors sort to the
#      left-hand edge, so the clearest structure in the panel was the batch
#      effect that the rest of the figure exists to remove.
# The running enrichment score has neither problem. It IS the statistic in
# panel c, drawn: nothing re-selected, no second test. The heatmap moves to
# supplementary, residualised on batch so the display matches the model.
# ---------------------------------------------------------------------------
GLY   <- PATH[["HALLMARK_GLYCOLYSIS"]]
rhit  <- names(rk) %in% GLY; rk_n <- length(rk); rk_k <- sum(rhit); rw <- abs(rk)
rrun  <- cumsum(ifelse(rhit, rw, 0)) / sum(rw[rhit]) - cumsum(!rhit) / (rk_n - rk_k)
rpeak <- which.max(abs(rrun))
gnes  <- enr$NES[enr$msigdb == "HALLMARK_GLYCOLYSIS"]
gpadj <- enr$padj[enr$msigdb == "HALLMARK_GLYCOLYSIS"]
yr <- range(c(0, rrun)); pad <- diff(yr)
bar0 <- yr[1] - pad * .30; bar1 <- bar0 + pad * .13
pGSEA <- ggplot() +
  annotate("rect", xmin = 1, xmax = rpeak, ymin = -Inf, ymax = Inf,
           fill = "#4393C3", alpha = .07) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = .3) +
  geom_line(aes(seq_len(rk_n), rrun), colour = "#4393C3", linewidth = .6) +
  geom_segment(aes(x = which(rhit), xend = which(rhit), y = bar0, yend = bar1),
               colour = "grey35", linewidth = .16) +
  geom_point(aes(rpeak, rrun[rpeak]), colour = "#4393C3", size = 1.1) +
  annotate("text", x = rk_n * .98, y = yr[2], hjust = 1, vjust = 1, size = 1.9,
           colour = "grey20", lineheight = 1.25,
           label = sprintf("glycolysis\nNES %+.2f, adj. P = %.3f\nleading edge %d of %d genes\nno ribosomal or immediate-early gene",
                           gnes, gpadj, length(gly_le), rk_k)) +
  scale_y_continuous(limits = c(bar0 - pad * .05, yr[2] + pad * .08)) +
  labs(x = "Gene rank  (left: higher at low mGFR)", y = "Running enrichment score",
       subtitle = "ticks: set members in the ranking; shading: leading edge") +
  theme(plot.subtitle = element_text(size = 4.6, colour = "grey45"))

# supplementary: the same leading edge as a heatmap, residualised on batch so
# the picture and the model agree
Zs <- t(apply(L[gly_le, , drop = FALSE], 1, function(y) residuals(lm(y ~ qq$batch))))
colnames(Zs) <- dn
Zs <- t(scale(t(Zs)))[, ord, drop = FALSE]
gord <- gly_le[order(deg$stat[match(gly_le, deg$gene)])]
hm <- data.frame(gene = factor(rep(gord, length(ord)), levels = gord),
                 donor = factor(rep(ord, each = length(gord)), levels = ord),
                 z = as.numeric(Zs[gord, ord]))
pHeat <- ggplot(hm, aes(donor, gene, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = C_DN, mid = "grey97", high = C_UP, midpoint = 0,
                       name = "z", breaks = c(-1, 0, 1)) +
  scale_x_discrete(labels = setNames(paste0(ord, ifelse(ord %in% DEEP, "•", "")), ord)) +
  labs(x = NULL, y = NULL,
       subtitle = sprintf("Glycolysis leading edge, %d genes, residualised on the depth batch.\nDonors left to right: high to low mGFR; • deep batch. Descriptive only:\nthese genes were selected on this ranking, so no test is attached.",
                          length(gly_le))) +
  theme(axis.text.x = element_text(size = 5, angle = 90, hjust = 1, vjust = .5),
        axis.text.y = element_text(size = 4.4), axis.ticks = element_blank(),
        axis.line = element_blank(), legend.position = "right",
        legend.key.width = unit(2, "mm"), legend.key.height = unit(4, "mm"),
        plot.subtitle = element_text(size = 5, colour = "grey40", lineheight = 1.2))
grDevices::cairo_pdf(file.path(path.expand(OUT), "FigureS_glycolysis_heatmap.pdf"),
                     width = 112 / 25.4, height = 108 / 25.4)
print(pHeat); dev.off()
Z <- Zs
write.csv(data.frame(donor = dn, mGFR = qq$mGFR, group = qq$grp, batch = qq$batch,
                     glycolysis_wholeset = gly_sc,
                     glycolysis_leadingedge = colMeans(t(scale(t(L[gly_le, , drop = FALSE])))),
                     PPP1R15A = as.numeric(L["PPP1R15A", ]),
                     MIF = if ("MIF" %in% rownames(L)) as.numeric(L["MIF", ]) else NA),
          file.path(path.expand(OUT), "SourceData_F3e.csv"), row.names = FALSE)
if (nrow(Z)) write.csv(as.data.frame(Z),
                       file.path(path.expand(OUT), "SourceData_F3e_heatmap.csv"))

# ============================================================
# assemble — five panels, CD8 throughout
#   a design (age decoupled)   b CD8 DEG   c CD8 enrichment
#   d glycolysis running enrichment   e the two anchor transcripts
# The compartment screen is NOT here; it is its own supplementary figure, and
# the Results text justifies the compartment from Fig. 2.
# ============================================================
fig3 <- (pA + pC) / (pD + pGSEA) / pGene +
  plot_layout(heights = c(1, 1, .72)) +
  plot_annotation(tag_levels = "a", theme = theme(plot.margin = margin(3, 2, 2, 2))) &
  theme(plot.tag = element_text(size = 9, face = "bold", family = FONT),
        plot.tag.position = c(0, 1))
W <- 183 / 25.4; H <- 185 / 25.4
grDevices::cairo_pdf(file.path(path.expand(OUT), "Figure3_v12.pdf"), width = W, height = H)
print(fig3); dev.off()
png(file.path(path.expand(OUT), "Figure3_v12.png"), width = W, height = H, units = "in", res = 400)
print(fig3); dev.off()
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(file.path(path.expand(OUT), "Figure3_v12.svg"), width = W, height = H)
  print(fig3); dev.off() }

# ---- supplementary: what the batch term does to every named set ----
sup <- rbind(
  data.frame(label = enr$label, NES_nobatch = enr$NES_nobatch, NES = enr$NES,
             padj = enr$padj, kept = TRUE, stringsAsFactors = FALSE),
  data.frame(label = ret$label, NES_nobatch = ret$NES_nobatch, NES = ret$NES,
             padj = ret$padj, kept = FALSE, stringsAsFactors = FALSE))
sup <- sup[!is.na(sup$NES) & !is.na(sup$NES_nobatch), ]
sup <- sup[order(sup$NES_nobatch), ]; sup$label <- factor(sup$label, sup$label)
pS <- ggplot(sup) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = .3) +
  geom_segment(aes(x = NES_nobatch, xend = NES, y = label, yend = label, colour = kept),
               arrow = arrow(length = unit(1.4, "mm"), type = "closed"), linewidth = .45) +
  geom_point(aes(NES_nobatch, label), colour = "grey55", size = 1.3) +
  scale_colour_manual(values = c(`TRUE` = C_DN, `FALSE` = C_UP), name = NULL,
                      labels = c(`TRUE` = "retained in Fig. 3d",
                                 `FALSE` = "not separable from depth")) +
  labs(x = "NES  (open circle: ~ group;  arrowhead: ~ batch + group)", y = NULL,
       subtitle = paste("Sequencing depth both manufactures and masks enrichment.",
                        "CD8 T cells, same genes and same sets throughout.")) +
  theme(axis.text.y = element_text(size = 5.6), legend.position = "bottom",
        plot.subtitle = element_text(size = 5, colour = "grey35"))
grDevices::cairo_pdf(file.path(path.expand(OUT), "FigureS_depth_effect.pdf"),
                     width = 120 / 25.4, height = 68 / 25.4); print(pS); dev.off()

cat("\n########## key numbers for the Results text ##########\n")
cat(sprintf("  CD8 pseudobulk, ~ batch + group: %d genes, padj<0.05 = %d, P<0.01 = %d (%d NA)\n",
            nrow(deg), sum(deg$padj < 0.05, na.rm = TRUE),
            sum(deg$pvalue < 0.01, na.rm = TRUE), n_na))
for (g in c("PPP1R15A", "ERN1", "BACH2", "MIF", "FOS")) if (g %in% deg$gene)
  with(deg[deg$gene == g, ], cat(sprintf(
    "  %-9s log2FC %+.2f  stat %+.2f  P %.3g  padj %.3g  (rank %d)\n",
    g, log2FoldChange, stat, pvalue, padj, match(g, deg$gene[order(deg$pvalue)]))))
cat("  per-compartment significant axes (panel b row order):\n")
print(as.data.frame(nsig[order(-nsig$k), ]), row.names = FALSE)
cat("  donor-level slopes (log2 CPM or score ~ batch + mGFR):\n")
for (nm in c("glycolysis wholeset", "glycolysis LE", "PPP1R15A", "MIF")) {
  v <- switch(nm, `glycolysis wholeset` = gly_sc,
              `glycolysis LE` = colMeans(t(scale(t(L[gly_le, , drop = FALSE])))),
              PPP1R15A = as.numeric(L["PPP1R15A", ]),
              MIF = if ("MIF" %in% rownames(L)) as.numeric(L["MIF", ]) else NULL)
  if (is.null(v)) next
  co <- summary(lm(v ~ qq$batch + qq$mGFR))$coefficients
  cat(sprintf("    %-20s slope %+.4f  P %.4f%s\n", nm, co["qq$mGFR", 1], co["qq$mGFR", 4],
              if (nm == "glycolysis LE") "   <- circular, display only" else "")) }
cat(sprintf("\nFigure 3 %s -> %s\n", F3_VERSION, OUT))
