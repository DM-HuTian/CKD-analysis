# ============================================================
# Figure 3 v9 — rebuilt after the depth audit (F8-F12)
#
# Core conclusion, revised: in age-, BMI- and sex-matched elderly donors, lower
# measured GFR is accompanied by a glycolytic/metabolic shift in CD8 T cells,
# anchored on PPP1R15A (the only transcript passing FDR) and MIF (which links
# to Fig. 5). The senescence-stress chain reported in v8 does not survive
# control for the sequencing-depth batch.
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
#    a batch term. Without it:
#      - REACTOME GCN2/ISR enriches at NES +2.14, padj 6.5e-5, and 78 of its 83
#        leading-edge genes are RPL/RPS. With the batch term: NES -0.77,
#        padj 0.96. The v8 headline was ribosomal-protein content.
#      - p53-dependent G1 (padj 0.027 -> 0.32) and cellular response to chemical
#        stress (1.4e-4 -> 0.39) go the same way, through proteasome and redox
#        housekeeping genes rather than ribosomal ones.
#      - Conversely the batch MASKED four sets. NF-kB 0.0076 -> 0.0010,
#        hypoxia 0.043 -> 0.0038, SenMayo 0.244 -> 0.064, and MA_RAT_AGING_UP
#        kept its P while its leading edge lost all 12 ribosomal genes.
#
# 3. PANEL b no longer uses AddModuleScore. Per-cell module scores are
#    depth-sensitive and were retired earlier in this project. Each compartment
#    is now pseudobulked per donor, run through DESeq2 with the batch term, and
#    scored by fgsea on the Wald ranking.
#
# 4. PANEL e no longer shows the naive/stemness axis. Its transcriptional
#    evidence rested on per-cell scores of a TCF7/LEF1-led list, and the
#    compositional confound was already conceded (rho 0.61 -> 0.51, P 0.14
#    controlling the naive fraction). The compositional claim belongs to Fig. 2
#    and is unaffected. Panel e now shows what survives both the depth batch and
#    removal of immediate-early genes.
#
# 5. The immediate-early genes (FOS/JUN/DUSP1/JUNB/ZFP36...) are the single
#    strongest coherent signal in the data (as their own set: NES +2.72,
#    p 2.3e-10, higher in LOW). The batch term does not touch them - handling
#    time is not sequencing depth - and no processing-time metadata exists for
#    this cohort. They are therefore marked as handling-sensitive wherever they
#    appear, and NF-kB is reported with that caveat rather than as a claim.
#
# Packages: Seurat, DESeq2, fgsea, msigdbr, ggplot2, patchwork, dplyr, tidyr, ggrepel
# Runtime ~10-20 min (one DESeq2 + fgsea per compartment). Paste the whole file.
# ============================================================
F3_VERSION <- "v9  depth-controlled; metabolic shift"
cat("\n>>> Figure 3", F3_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(Matrix); library(ggrepel)
  library(DESeq2); library(fgsea)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3_v9"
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
is_ribo <- function(g) grepl("^RP[LS]|^FAU$|^UBA52$|^RPSA$", g)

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
cat(sprintf("  CD8: padj<0.05 %d | P<0.01 %d | PPP1R15A stat %+.2f padj %.3g\n",
            sum(deg$padj < 0.05, na.rm = TRUE), sum(deg$pvalue < 0.01),
            deg$stat[match("PPP1R15A", deg$gene)], deg$padj[match("PPP1R15A", deg$gene)]))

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
             le_n = length(le), le_ribo = sum(is_ribo(le)), le_ieg = sum(le %in% IEG),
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
  "    %-28s NES %+5.2f padj %8.3g | no batch: %+5.2f %8.3g | LE %3d (%d ribo, %d IEG)\n",
  label, NES, padj, NES_nobatch, padj_nobatch, le_n, le_ribo, le_ieg)))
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
write.csv(loc, file.path(path.expand(OUT), "SourceData_F3b_screen.csv"), row.names = FALSE)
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

# ---- b: compartment screen ----
ROWS <- intersect(c("CD8 T", names(CD8_SPLIT), setdiff(names(COMP), "CD8 T")),
                  unique(loc$compartment))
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

pB <- ggplot(loc, aes(set, compartment))
if (!is.na(yband[1])) pB <- pB +
  annotate("rect", xmin = .4, xmax = NB + .45, ymin = yband[1], ymax = yband[2],
           fill = "grey95", colour = NA) +
  annotate("text", x = .45, y = yband[2] - .06, hjust = 0, vjust = 1, size = 1.6,
           colour = "grey45", label = "CD8 resolved")
pB <- pB +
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
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(size = 5, lineheight = .9),
        axis.text.y = element_text(size = 6, face = yface, colour = ycol),
        legend.position = "right", legend.box = "vertical",
        plot.margin = margin(14, 4, 3, 3))

# ---- c: volcano, batch-controlled ----
deg$cls <- ifelse(deg$gene %in% IEG,    "immediate-early (handling-sensitive)",
           ifelse(deg$gene %in% ISR_G,  "stress response (ISR)",
           ifelse(deg$gene %in% GLY_G,  "glycolysis",
           ifelse(deg$gene %in% SASP_G, "SASP / secretory", "other"))))
deg$sig <- deg$pvalue < 0.01
lab <- deg %>% dplyr::filter(sig & cls != "other") %>% dplyr::arrange(pvalue) %>% head(16)
if (!"PPP1R15A" %in% lab$gene)
  lab <- dplyr::bind_rows(lab, deg[deg$gene == "PPP1R15A", ])
CLSCOL <- c(`stress response (ISR)` = C_UP, `glycolysis` = "#4393C3",
            `SASP / secretory` = "#7B3294", `immediate-early (handling-sensitive)` = "grey45")
pC <- ggplot(deg, aes(log2FoldChange, -log10(pvalue))) +
  geom_hline(yintercept = 2, colour = "grey85", linewidth = .3, linetype = "22") +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = .3) +
  geom_point(data = subset(deg, !sig), colour = "grey87", size = .45) +
  geom_point(data = subset(deg, sig & cls == "other"), colour = "grey55", size = .6) +
  geom_point(data = subset(deg, sig & cls != "other"), aes(colour = cls), size = 1.6) +
  geom_text_repel(data = lab, aes(label = gene), size = 1.85, fontface = "italic",
                  segment.size = .22, min.segment.length = 0, box.padding = .14,
                  max.overlaps = 30) +
  scale_colour_manual(values = CLSCOL, name = NULL,
                      breaks = names(CLSCOL)) +
  labs(x = "log2 fold change (LOW / HIGH mGFR), batch-controlled", y = "-log10 P") +
  theme(legend.position = "bottom", legend.margin = margin(t = -4),
        legend.text = element_text(size = 4.6)) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE))

# ---- d: enrichment, batch-controlled ----
ed <- enr[!is.na(enr$padj), ] %>% dplyr::arrange(padj)
ed$label <- factor(ed$label, rev(ed$label))
ed$cat <- factor(ed$cat, c("metabolic", "inflammation", "ageing"))
ed$comp <- sprintf("%d / %d", ed$le_ribo, ed$le_ieg)
pD <- ggplot(ed, aes(-log10(padj), label, fill = cat)) +
  geom_col(width = .66) +
  geom_vline(xintercept = -log10(0.05), colour = "grey35", linetype = "22", linewidth = .35) +
  geom_text(aes(label = sprintf("NES %+.2f", NES)), hjust = -0.14, size = 1.7, colour = "grey25") +
  geom_text(aes(x = -Inf, label = comp), hjust = -0.25, size = 1.5, colour = "grey99") +
  scale_fill_manual(values = c(metabolic = "#4393C3", inflammation = "#E08214",
                               ageing = "#B2182B"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, .42))) +
  labs(x = "-log10 adjusted P", y = NULL,
       subtitle = "white: leading-edge ribosomal / immediate-early genes") +
  theme(axis.text.y = element_text(size = 5, lineheight = .88), legend.position = "bottom",
        legend.margin = margin(t = -4), legend.text = element_text(size = 5),
        plot.subtitle = element_text(size = 4.4, colour = "grey45"),
        plot.margin = margin(10, 10, 3, 3))

# ---- e: what survives — glycolysis score, PPP1R15A, MIF ----
# donor-level log2 CPM from the CD8 pseudobulk, so the panel and the model agree
L <- log2(t(t(CD8$PB) / colSums(CD8$PB)) * 1e6 + 1)
dn <- colnames(L); qq <- qc[match(dn, qc$.donor), ]
gly <- intersect(unique(c(PATH[["HALLMARK_GLYCOLYSIS"]], GLY_G)), rownames(L))
gly_sc <- colMeans(t(scale(t(L[gly, , drop = FALSE]))))
cat(sprintf("\n  panel e: glycolysis score from %d genes present in the CD8 pseudobulk\n",
            length(gly)))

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
pE1 <- e_one(gly_sc, "glycolysis programme", "score (z across donors)")
pE2 <- e_one(as.numeric(L["PPP1R15A", ]), "PPP1R15A", "log2 CPM")
pE3 <- if ("MIF" %in% rownames(L)) e_one(as.numeric(L["MIF", ]), "MIF", "log2 CPM") else
  (ggplot() + theme_void() + labs(subtitle = "MIF below the pseudobulk filter"))
pE <- (pE1 | pE2 | pE3) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom",
                                          legend.margin = margin(t = -4))
write.csv(data.frame(donor = dn, mGFR = qq$mGFR, group = qq$grp, batch = qq$batch,
                     glycolysis = gly_sc, PPP1R15A = as.numeric(L["PPP1R15A", ]),
                     MIF = if ("MIF" %in% rownames(L)) as.numeric(L["MIF", ]) else NA),
          file.path(path.expand(OUT), "SourceData_F3e.csv"), row.names = FALSE)

# ============================================================
# assemble
# ============================================================
fig3 <- (pA + pB) / (pC + pD) / pE +
  plot_layout(heights = c(1, 1, .78)) +
  plot_annotation(tag_levels = "a", theme = theme(plot.margin = margin(3, 2, 2, 2))) &
  theme(plot.tag = element_text(size = 9, face = "bold", family = FONT),
        plot.tag.position = c(0, 1))
W <- 183 / 25.4; H <- 185 / 25.4
grDevices::cairo_pdf(file.path(path.expand(OUT), "Figure3_v9.pdf"), width = W, height = H)
print(fig3); dev.off()
png(file.path(path.expand(OUT), "Figure3_v9.png"), width = W, height = H, units = "in", res = 400)
print(fig3); dev.off()
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(file.path(path.expand(OUT), "Figure3_v9.svg"), width = W, height = H)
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
cat(sprintf("  CD8 pseudobulk, ~ batch + group: %d genes, padj<0.05 = %d, P<0.01 = %d\n",
            nrow(deg), sum(deg$padj < 0.05, na.rm = TRUE), sum(deg$pvalue < 0.01)))
cat(sprintf("  PPP1R15A  stat %+.2f  padj %.3g\n",
            deg$stat[match("PPP1R15A", deg$gene)], deg$padj[match("PPP1R15A", deg$gene)]))
if ("MIF" %in% deg$gene) cat(sprintf("  MIF       stat %+.2f  P %.3g  padj %.3g\n",
  deg$stat[match("MIF", deg$gene)], deg$pvalue[match("MIF", deg$gene)],
  deg$padj[match("MIF", deg$gene)]))
cat("  panel e slopes (score or log2 CPM ~ batch + mGFR):\n")
for (nm in c("glycolysis", "PPP1R15A", "MIF")) {
  v <- switch(nm, glycolysis = gly_sc,
              PPP1R15A = as.numeric(L["PPP1R15A", ]),
              MIF = if ("MIF" %in% rownames(L)) as.numeric(L["MIF", ]) else NULL)
  if (is.null(v)) next
  co <- summary(lm(v ~ qq$batch + qq$mGFR))$coefficients
  cat(sprintf("    %-11s slope %+.4f  P %.4f\n", nm, co["qq$mGFR", 1], co["qq$mGFR", 4]))
}
cat(sprintf("\nFigure 3 %s -> %s\n", F3_VERSION, OUT))
