# 7_pseudobulk_de.R - Pseudobulk differential expression, low vs high mGFR (Fig. 3a, d, e; Supplementary Table 3).
# 11 populations plus pooled CD8 T cells (membership as in v9: SingleR labels, monocytes from final_celltype).
# Counts summed per donor and population; donors with < 10 cells excluded; >= 3 donors per group; genes with
# >= 10 counts in >= half of the donors. DESeq2 ~ batch + group (Wald, BH); sensitivity sets: ~ group in all
# donors and within the 8 shallow libraries. Classical monocytes are also fitted with a donor handling score
# (mean z-scored log2 CPM of the immediate-early genes) as a covariate. Expected genes at P < 0.01 per
# direction = 0.5% of genes tested.
# Supplementary Table 9: senescence, terminal-differentiation and naive-quiescence markers in pooled CD8 T cells
# (main design, 95% Wald CI from the DESeq2 standard error). Donor log2 CPM of BACH2 and MIF per population and
# over all cells of a donor (PBMC).
# Supplementary Table 8 (donor level): MIF and its receptors CD74 and CXCR4, pseudobulk log2 CPM over all cells of
# CD8 T cells (the four CD8 labels) or monocytes (final_celltype classical and non-classical), as in v9 F5_figure.R,
# against mGFR (Spearman, exact P), with the DESeq2 estimate of the matching population.
# Panels: Fig. 3a (DEG counts), 3d (volcano plots), 3e (BACH2, MIF and naive / effector markers);
#         Supplementary Fig. 9a (markers, pooled CD8), 9b (BACH2 per donor), 9d (MIF per donor vs mGFR);
#         Supplementary Fig. 2d (deep / shallow expression ratio by expression level), 5a, b (shallow libraries vs main design),
#         7b (MIF and its receptors per donor vs mGFR).
# In : processed/scrna/4_annotate/scrna_annotated.rds; results/scrna/4_annotate/donors.csv
# Out: processed/scrna/7_pseudobulk_de/pseudobulk_counts.rds;
#      results/scrna/7_pseudobulk_de/{de_results.csv.gz, de_summary.csv, senescence_markers_cd8.csv, donor_log2cpm.csv,
#      mif_axis_donor.csv, mif_axis_stats.csv}; results/panels/{Fig3a, Fig3d, Fig3e, FigS2d, FigS5a, FigS5b, FigS7b, FigS9a, FigS9b, FigS9d}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); pp <- cfg$params$pseudobulk
d <- hiac_step(cfg, "7_pseudobulk_de"); res <- hiac_out(cfg, "results", "scrna")
f_de <- file.path(d[["res"]], "de_results.csv.gz"); f_sm <- file.path(d[["res"]], "de_summary.csv")
f_s9 <- file.path(d[["res"]], "senescence_markers_cd8.csv"); f_cpm <- file.path(d[["res"]], "donor_log2cpm.csv")
f_lr <- file.path(d[["res"]], "mif_axis_donor.csv"); f_lrs <- file.path(d[["res"]], "mif_axis_stats.csv")
MIF_AXIS <- data.frame(gene = c("MIF", "CXCR4", "CD74", "CXCR4"), compartment = c("CD8 T", "CD8 T", "Monocytes", "Monocytes"),
                       de_population = c("CD8 pooled", "CD8 pooled", "Classical monocytes", "Classical monocytes"))
MARKERS_S9 <- c(BACH2 = "Naive regulators", FOXP1 = "Naive regulators", CD28 = "Senescence / terminal markers",
                CD27 = "Senescence / terminal markers", KLRG1 = "Senescence / terminal markers", B3GAT1 = "Senescence / terminal markers",
                CX3CR1 = "Senescence / terminal markers", FCGR3A = "Senescence / terminal markers", GZMB = "Senescence / terminal markers")

if (!panels_only()) {
  suppressPackageStartupMessages({ library(SeuratObject); library(Matrix); library(DESeq2) })
  obj <- readRDS(file.path(hiac_out(cfg, "processed", "scrna"), "4_annotate", "scrna_annotated.rds"))
  cnt <- LayerData(obj, assay = "RNA", layer = "counts"); md <- obj@meta.data
  rm(obj); invisible(gc())
  don <- read.csv(file.path(res, "4_annotate", "donors.csv")); rownames(don) <- don$donor
  don$group <- factor(don$group, c("HIGH", "LOW")); don$batch <- factor(don$batch, c("Shallow", "Deep"))

  # Pseudobulk counts: genes x donors per population (donors with >= min cells)
  pb <- lapply(setNames(names(POPULATIONS), names(POPULATIONS)), function(pop) {
    k <- in_population(pop, md$singleR_label, md$final_celltype)
    n <- table(md$donor[k]); keep <- intersect(don$donor, names(n)[n >= pp$min_cells_per_donor])
    k <- k & md$donor %in% keep
    m <- as.matrix(cnt[, k] %*% t(fac2sparse(factor(md$donor[k], keep))))
    storage.mode(m) <- "integer"; m
  })
  saveRDS(pb, file.path(d[["proc"]], "pseudobulk_counts.rds"))

  # Donor log2 CPM of BACH2 and MIF (Supplementary Fig. 9b, d), also over all cells of a donor
  lc <- function(m, g) log2(m[g, ] / colSums(m) * 1e6 + 1)
  lib <- tapply(Matrix::colSums(cnt), md$donor, sum); mif <- tapply(cnt["MIF", ], md$donor, sum)
  write.csv(rbind(do.call(rbind, lapply(c("Naive CD8", "Memory CD8", "Naive CD4", "CD8 pooled"), function(p)
                    data.frame(population = p, donor = colnames(pb[[p]]), BACH2 = lc(pb[[p]], "BACH2"), MIF = lc(pb[[p]], "MIF")))),
                  data.frame(population = "PBMC", donor = names(lib), BACH2 = NA, MIF = log2(mif[names(lib)] / lib * 1e6 + 1))),
            f_cpm, row.names = FALSE)

  # MIF axis per donor (Supplementary Table 8): all cells of the compartment, no minimum (as in v9)
  comp <- list("CD8 T" = md$singleR_label %in% CD8_LABELS,
               Monocytes = md$final_celltype %in% c("Classical monocytes", "Non-classical monocytes"))
  lrd <- do.call(rbind, lapply(names(comp), function(cp) {
    k <- comp[[cp]]; f <- factor(md$donor[k], don$donor); g <- unique(MIF_AXIS$gene[MIF_AXIS$compartment == cp])
    lib <- tapply(Matrix::colSums(cnt[, k]), f, sum)
    s <- as.matrix(cnt[g, k, drop = FALSE] %*% t(fac2sparse(f, drop.unused.levels = FALSE)))
    do.call(rbind, lapply(g, function(x) data.frame(gene = x, compartment = cp, donor = levels(f), n_cells = as.vector(table(f)),
                                                    log2cpm = log2(s[x, ] / as.vector(lib) * 1e6 + 1))))
  }))
  lrd <- cbind(lrd, don[lrd$donor, c("group", "batch", "mGFR")], row.names = NULL)

  run_de <- function(m, design, donors = colnames(m), covar = NULL) {
    cd <- droplevels(don[donors, ]); m <- m[, donors, drop = FALSE]
    if (any(table(cd$group) < pp$min_donors_per_group)) return(NULL)
    m <- m[rowSums(m >= pp$gene_min_counts) >= pp$gene_min_fraction_donors * ncol(m), , drop = FALSE]
    if (!is.null(covar)) cd$handling <- as.numeric(scale(covar[donors]))
    if (grepl("batch", design) && (nlevels(cd$batch) < 2 || qr(model.matrix(~ batch + group, cd))$rank < 3)) design <- sub("batch \\+ ", "", design)
    dds <- suppressMessages(DESeq(DESeqDataSetFromMatrix(m, cd, as.formula(design)), quiet = TRUE))
    r <- as.data.frame(results(dds, name = "group_LOW_vs_HIGH"))
    data.frame(gene = rownames(r), r, design = design, donors = ncol(m), row.names = NULL)
  }
  # Donor handling score: mean z-scored log2 CPM of the immediate-early genes
  handling_score <- function(m) { l <- log2(t(t(m) / colSums(m)) * 1e6 + 1)[intersect(IEG_GENES, rownames(m)), ]
    colMeans(t(scale(t(l))), na.rm = TRUE) }
  SETS <- list(main = function(m) run_de(m, "~ batch + group"), group_only = function(m) run_de(m, "~ group"),
               shallow = function(m) run_de(m, "~ group", intersect(colnames(m), don$donor[don$batch == "Shallow"])))
  de <- do.call(rbind, lapply(names(pb), function(pop) do.call(rbind, lapply(names(SETS), function(s) {
    r <- SETS[[s]](pb[[pop]]); if (is.null(r)) NULL else cbind(population = pop, set = s, r) }))))
  m <- pb[["Classical monocytes"]]
  de <- rbind(de, cbind(population = "Classical monocytes", set = "handling",
                        run_de(m, "~ batch + handling + group", covar = handling_score(m))))
  write.csv(de, gzfile(f_de), row.names = FALSE)
  write.csv(lrd, f_lr, row.names = FALSE)
  lrs <- do.call(rbind, lapply(seq_len(nrow(MIF_AXIS)), function(i) {
    x <- lrd[lrd$gene == MIF_AXIS$gene[i] & lrd$compartment == MIF_AXIS$compartment[i], ]; sp <- spearman(x$mGFR, x$log2cpm)
    r <- de[de$set == "main" & de$population == MIF_AXIS$de_population[i] & de$gene == MIF_AXIS$gene[i], ]
    data.frame(MIF_AXIS[i, ], rho = sp[["rho"]], lo = sp[["lo"]], hi = sp[["hi"]], P = sp[["P"]], n = sp[["n"]],
               de_log2FC = r$log2FoldChange[1], de_P = r$pvalue[1], de_padj = r$padj[1], row.names = NULL)
  }))
  write.csv(lrs, f_lrs, row.names = FALSE)
  cat("\nMIF axis per donor (Supplementary Table 8):\n"); print(lrs, row.names = FALSE, digits = 3)

  sm <- do.call(rbind, lapply(split(de, list(de$set, de$population), drop = TRUE), function(x) data.frame(
    population = x$population[1], set = x$set[1], design = x$design[1], donors = x$donors[1], genes = nrow(x),
    up_p01 = sum(x$pvalue < pp$nominal_p & x$log2FoldChange > 0, na.rm = TRUE),
    down_p01 = sum(x$pvalue < pp$nominal_p & x$log2FoldChange < 0, na.rm = TRUE),
    expected_each = round(nrow(x) * pp$nominal_p / 2, 1), fdr_0.1 = sum(x$padj < 0.1, na.rm = TRUE))))
  sm <- sm[order(sm$set, match(sm$population, names(POPULATIONS))), ]
  write.csv(sm, f_sm, row.names = FALSE)
  s9 <- de[de$population == "CD8 pooled" & de$set == "main" & de$gene %in% names(MARKERS_S9),
           c("gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
  s9 <- transform(s9, class = MARKERS_S9[gene], lo = log2FoldChange - 1.96 * lfcSE, hi = log2FoldChange + 1.96 * lfcSE)
  write.csv(s9[order(match(s9$gene, names(MARKERS_S9))), ], f_s9, row.names = FALSE)

  # Check against the v9 tables (reference/v9_outputs), if present
  v9d <- file.path(cfg$data_root, cfg$layout$reference, "v9_outputs")
  if (file.exists(file.path(v9d, "SuppTable_Fig3_DEG_by_celltype.csv"))) {
    v9 <- read.csv(file.path(v9d, "SuppTable_Fig3_DEG_by_celltype.csv"))
    chk <- do.call(rbind, lapply(names(POPULATIONS), function(pop) {
      a <- de[de$population == pop & de$set == "main", ]; b <- v9[v9$celltype == V9_POP[[pop]], ]; s <- merge(a, b, by = "gene")
      data.frame(population = pop, genes = nrow(a), genes_v9 = nrow(b), shared = nrow(s),
                 up = sum(a$pvalue < 0.01 & a$log2FoldChange > 0, na.rm = TRUE), up_v9 = sum(b$pvalue < 0.01 & b$log2FoldChange > 0, na.rm = TRUE),
                 down = sum(a$pvalue < 0.01 & a$log2FoldChange < 0, na.rm = TRUE), down_v9 = sum(b$pvalue < 0.01 & b$log2FoldChange < 0, na.rm = TRUE),
                 cor_stat = round(cor(s$stat.x, s$stat.y, use = "complete.obs"), 4), max_abs_lfc_diff = signif(max(abs(s$log2FoldChange.x - s$log2FoldChange.y), na.rm = TRUE), 2))
    }))
    cat("\nMain design vs v9 (Supplementary Table 3):\n"); print(chk, row.names = FALSE)
  }
  key <- de[de$set == "main" & de$gene %in% c("BACH2", "MIF", "CXCR4"), c("population", "gene", "log2FoldChange", "pvalue", "padj")]
  cat("\nBACH2 / MIF / CXCR4 (v9: BACH2 naive CD8 -2.37, CD8 pooled -1.91; MIF +0.52 to +1.39, P < 0.05 in 8 of 12; CXCR4 classical monocytes +1.23):\n")
  print(key[key$gene != "CXCR4" | key$population == "Classical monocytes", ], row.names = FALSE, digits = 3)
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
de <- read.csv(f_de); de <- de[de$set == "main", ]; sm <- read.csv(f_sm)
pops <- setdiff(names(POPULATIONS), "CD8 pooled")
COL_DIR <- c("Down in LOW" = "#4DBBD5", "Up in LOW" = "#E64B35", "Immediate-early" = "grey45", ns = "grey85")

# Fig. 3a  Genes at P < 0.01 per population and direction; ticks = number expected by chance (0.5% of genes tested)
a <- sm[sm$set == "main" & sm$population %in% pops, ]; a$pop <- factor(POP_LABEL[a$population], rev(POP_LABEL[pops]))
la <- rbind(data.frame(pop = a$pop, dir = "Down in LOW", n = -a$down_p01), data.frame(pop = a$pop, dir = "Up in LOW", n = a$up_p01))
tk <- rbind(data.frame(pop = a$pop, x = a$expected_each), data.frame(pop = a$pop, x = -a$expected_each))
p3a <- ggplot(la, aes(n, pop, fill = dir)) + geom_col(width = .7) + geom_vline(xintercept = 0, linewidth = .3) +
  geom_segment(data = tk, aes(x = x, xend = x, y = as.numeric(pop) - .42, yend = as.numeric(pop) + .42), inherit.aes = FALSE,
               linewidth = .3, colour = "grey25") +
  scale_fill_manual(values = COL_DIR, name = NULL) + scale_x_continuous(labels = abs) +
  labs(x = sprintf("DEGs (P < %s)", pp$nominal_p), y = NULL) + theme(legend.position = "top")
save_panel(cfg, p3a, "Fig3a", 62, 70, a[, c("population", "donors", "genes", "up_p01", "down_p01", "expected_each", "fdr_0.1")])

# Fig. 3d  Volcano plots, naive CD8 T cells and classical monocytes (labels: 8 smallest P among named genes, BACH2, MIF)
v <- de[de$population %in% c("Naive CD8", "Classical monocytes") & !is.na(de$pvalue), ]
v$cls <- ifelse(v$gene %in% IEG_GENES, "Immediate-early", ifelse(v$pvalue >= pp$nominal_p, "ns",
         ifelse(v$log2FoldChange > 0, "Up in LOW", "Down in LOW")))
v$population <- factor(v$population, c("Naive CD8", "Classical monocytes"))
vl <- do.call(rbind, lapply(split(v, v$population), function(x) { s <- x[x$cls %in% c("Up in LOW", "Down in LOW") & !grepl("^A[CLP][0-9]+\\.[0-9]+$", x$gene), ]
  s <- s[order(s$pvalue), ]; unique(rbind(head(s, 8), s[s$gene %in% c("BACH2", "MIF"), ])) }))
p3d <- ggplot(v[order(v$cls != "ns"), ], aes(log2FoldChange, -log10(pvalue), colour = cls)) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = .3) + geom_hline(yintercept = -log10(pp$nominal_p), linetype = "dashed", linewidth = .3) +
  geom_point(size = .45, stroke = 0) +
  geom_text_repel(data = vl, aes(label = gene), size = 1.9, fontface = "italic", colour = "black", segment.size = .2,
                  min.segment.length = 0, max.overlaps = 30, seed = 1) +
  facet_wrap(~ population, scales = "free") + scale_colour_manual(values = COL_DIR, breaks = c("Up in LOW", "Down in LOW", "Immediate-early"), name = NULL) +
  labs(x = "log2FC, LOW vs HIGH", y = "-log10 P") + guides(colour = guide_legend(override.aes = list(size = 1.5))) + theme(legend.position = "top")
save_panel(cfg, p3d, "Fig3d", 120, 70, v[, c("population", "gene", "log2FoldChange", "pvalue", "padj", "cls")])

# Fig. 3e  BACH2, MIF and naive / effector markers across populations (log2FC, -log10 P)
E_GENES <- list(Regulators = c("BACH2", "MIF"), "Naive / memory" = c("CCR7", "SELL", "TCF7", "LEF1", "IL7R", "CD27", "CD28"),
                Effector = c("GZMB", "GZMK", "PRF1", "NKG7", "KLRG1", "CCL5"))
e <- de[de$gene %in% unlist(E_GENES), c("population", "gene", "log2FoldChange", "pvalue", "padj")]
e$block <- factor(rep(names(E_GENES), lengths(E_GENES))[match(e$gene, unlist(E_GENES))], names(E_GENES))
e$gene <- factor(e$gene, rev(unlist(E_GENES))); e$pop <- factor(POP_LABEL[e$population], POP_LABEL)
e$col <- factor(ifelse(e$population == "CD8 pooled", "pooled", "populations"), c("pooled", "populations"))
p3e <- ggplot(e, aes(pop, gene)) +
  geom_point(aes(size = -log10(pvalue), fill = pmax(pmin(log2FoldChange, 2), -2)), shape = 21, stroke = .2, colour = "grey30") +
  facet_grid(block ~ col, scales = "free", space = "free") +
  scale_fill_gradient2(low = COL_DIV[["low"]], mid = COL_DIV[["mid"]], high = COL_DIV[["high"]], limits = c(-2, 2), name = "log2FC") +
  scale_size(range = c(.3, 3.4), name = "-log10 P") + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(face = "italic"), strip.text = element_blank(),
        panel.border = element_rect(fill = NA, linewidth = .3, colour = "grey60"), axis.line = element_blank())
save_panel(cfg, p3e, "Fig3e", 92, 80, e[, c("population", "gene", "log2FoldChange", "pvalue", "padj")])

# Supplementary Fig. 9a  Markers in pooled CD8 T cells (log2FC, 95% CI)
s9 <- read.csv(f_s9); s9$gene <- factor(s9$gene, rev(s9$gene))
s9a <- ggplot(s9, aes(log2FoldChange, gene, colour = class)) + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = .3) +
  geom_segment(aes(x = lo, xend = hi, yend = gene), linewidth = .5) + geom_point(size = 1.8) +
  scale_colour_manual(values = c("Naive regulators" = "#3C5488", "Senescence / terminal markers" = "grey30"), name = NULL) +
  labs(x = "log2FC, LOW vs HIGH (CD8, 95% CI)", y = NULL) + theme(axis.text.y = element_text(face = "italic"), legend.position = "top", legend.direction = "vertical")
save_panel(cfg, s9a, "FigS9a", 75, 80, s9)

# Supplementary Fig. 9b  BACH2 per donor (log2 CPM; line = group median; donors with >= 10 cells in the population)
dn <- read.csv(file.path(res, "4_annotate", "donors.csv")); cpm <- merge(read.csv(f_cpm), dn[, c("donor", "group", "batch", "mGFR")])
b <- cpm[cpm$population %in% c("Naive CD8", "Memory CD8", "Naive CD4"), ]
b$population <- factor(b$population, c("Naive CD8", "Memory CD8", "Naive CD4"))
s9b <- ggplot(b, aes(group, BACH2)) +
  stat_summary(fun = median, fun.min = median, fun.max = median, geom = "crossbar", width = .45, colour = "grey40", linewidth = .3) +
  geom_point(aes(colour = group, shape = batch), position = position_jitter(width = .08, height = 0, seed = 1), size = 1.6) +
  facet_wrap(~ population, scales = "free_y") +
  scale_colour_manual(values = COL_GROUP, guide = "none") + scale_shape_manual(values = c(Shallow = 16, Deep = 17), name = NULL) +
  labs(x = NULL, y = "BACH2, log2 CPM per donor") + theme(legend.position = "bottom")
save_panel(cfg, s9b, "FigS9b", 85, 75, b[, c("population", "donor", "group", "batch", "BACH2")])

# Supplementary Fig. 9d  MIF in the pooled CD8 pseudobulk vs mGFR (Spearman within the shallow libraries)
m9 <- cpm[cpm$population == "CD8 pooled", ]; sh <- m9[m9$batch == "Shallow", ]; st <- spearman(sh$mGFR, sh$MIF)
s9d <- ggplot(m9, aes(mGFR, MIF, colour = group, shape = batch)) + geom_point(size = 1.9) +
  scale_colour_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) + scale_shape_manual(values = c(Shallow = 16, Deep = 17), name = NULL) +
  labs(x = MGFR_LAB, y = "MIF, log2 CPM (CD8 pseudobulk)",
       subtitle = sprintf("Shallow libraries: Spearman ρ = %.2f, %s (n = %d)", st[["rho"]], fmt_p(st[["P"]]), nrow(sh)))
save_panel(cfg, s9d, "FigS9d", 85, 70, cpm[cpm$population %in% c("CD8 pooled", "PBMC"), c("population", "donor", "group", "batch", "mGFR", "MIF")])

# Supplementary Fig. 2d  Deep vs shallow libraries: expression ratio by expression level (pooled CD8 pseudobulk, all genes)
pb8 <- readRDS(file.path(d[["proc"]], "pseudobulk_counts.rds"))[["CD8 pooled"]]; pb8 <- pb8[rowSums(pb8) > 0, ]
cp8 <- t(t(pb8) / colSums(pb8)) * 1e6; deep <- colnames(pb8) %in% dn$donor[dn$batch == "Deep"]
r2 <- data.frame(gene = rownames(pb8), mean = log2(rowMeans(cp8) + 1),
                 ratio = log2((rowMeans(cp8[, deep, drop = FALSE]) + 1) / (rowMeans(cp8[, !deep, drop = FALSE]) + 1)))
r2$bin <- cut(r2$mean, unique(quantile(r2$mean, seq(0, 1, length.out = 31))), include.lowest = TRUE)
rb <- do.call(rbind, lapply(split(r2, r2$bin, drop = TRUE), function(x)   # median and interquartile range per expression bin
  data.frame(mean = median(x$mean), med = median(x$ratio), q1 = quantile(x$ratio, .25), q3 = quantile(x$ratio, .75))))
s2d <- ggplot(r2, aes(mean, ratio)) + geom_hline(yintercept = 0, colour = "grey50", linewidth = .3) +
  geom_point(size = .2, alpha = .1, colour = "grey30", stroke = 0) +
  geom_ribbon(data = rb, aes(mean, ymin = q1, ymax = q3), inherit.aes = FALSE, fill = "#B2182B", alpha = .2) +
  geom_line(data = rb, aes(mean, med), colour = "#B2182B", linewidth = .6) + coord_cartesian(ylim = c(-4, 4)) +
  labs(x = "Mean expression, log2 (CPM + 1)", y = "log2 ratio, deep / shallow libraries",
       subtitle = sprintf("Pooled CD8 T cells, %s genes; %d deep, %d shallow donors", format(nrow(r2), big.mark = ","), sum(deep), sum(!deep)))
save_panel(cfg, s2d, "FigS2d", 90, 60, r2)

# Supplementary Fig. 5a, b  Shallow libraries only (~ group, 8 donors) vs the main design (all donors, ~ batch + group)
dz <- read.csv(f_de); KEY <- c("BACH2", "MIF", "CXCR4")
mm <- merge(dz[dz$set == "main", c("population", "gene", "log2FoldChange")], dz[dz$set == "shallow", c("population", "gene", "log2FoldChange")],
            by = c("population", "gene"), suffixes = c("", "_shallow"))
cc <- do.call(rbind, lapply(split(mm, mm$population), function(x) data.frame(population = x$population[1], genes = nrow(x),
        rho = cor(x$log2FoldChange, x$log2FoldChange_shallow, method = "spearman"))))
cc$pop <- factor(POP_LABEL[cc$population], rev(POP_LABEL))
s5a <- ggplot(cc, aes(rho, pop)) + geom_col(width = .7, fill = "grey60") + geom_text(aes(label = sprintf("%.2f", rho)), hjust = -.15, size = 1.8) +
  scale_x_continuous(limits = c(0, 1.12), breaks = seq(0, 1, .25)) + labs(x = "Spearman ρ of log2FC, all donors vs shallow libraries", y = NULL)
save_panel(cfg, s5a, "FigS5a", 70, 65, cc[, c("population", "genes", "rho")])
sb <- mm[mm$population %in% c("CD8 pooled", "Classical monocytes"), ]; sb$population <- factor(POP_LABEL[sb$population], POP_LABEL[c("CD8 pooled", "Classical monocytes")])
s5b <- ggplot(sb, aes(log2FoldChange, log2FoldChange_shallow)) + geom_abline(linetype = "dashed", colour = "grey50", linewidth = .3) +
  geom_point(size = .3, alpha = .25, stroke = 0, colour = "grey30") + geom_point(data = sb[sb$gene %in% KEY, ], colour = "#B2182B", size = 1.2) +
  geom_text_repel(data = sb[sb$gene %in% KEY, ], aes(label = gene), size = 1.9, fontface = "italic", seed = 1, min.segment.length = 0) +
  facet_wrap(~ population) + coord_cartesian(xlim = c(-4, 4), ylim = c(-4, 4)) +
  labs(x = "log2FC, all 12 donors (~ batch + group)", y = "log2FC, 8 shallow libraries (~ group)")
save_panel(cfg, s5b, "FigS5b", 110, 60, sb)

# Supplementary Fig. 7b  MIF and its receptors per donor: pseudobulk log2 CPM vs mGFR (Spearman; DESeq2 log2FC of the population)
if (file.exists(f_lrs)) {   # tables written by the analysis above (run the step once without panels_only)
  lrd <- read.csv(f_lr); lrs <- read.csv(f_lrs)
  lrs$panel <- paste0(lrs$gene, " (", lrs$compartment, ")"); lrd$panel <- factor(paste0(lrd$gene, " (", lrd$compartment, ")"), lrs$panel)
  lrs$panel <- factor(lrs$panel, lrs$panel)
  lrs$lab <- sprintf("ρ = %+.2f, %s\nDESeq2 log2FC %+.2f, %s", lrs$rho, fmt_p(lrs$P), lrs$de_log2FC, fmt_p(lrs$de_P))
  s7b <- ggplot(lrd, aes(mGFR, log2cpm)) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "grey55", fill = "grey92", linewidth = .4) +
    geom_point(aes(colour = group, shape = batch), size = 1.5) +
    geom_text(data = lrs, aes(x = -Inf, y = Inf, label = lab), hjust = -.05, vjust = 1.2, size = 1.7, lineheight = .95, colour = "grey20") +
    facet_wrap(~ panel, nrow = 1, scales = "free_y") + scale_y_continuous(expand = expansion(mult = c(.08, .4))) +
    scale_colour_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) + scale_shape_manual(values = c(Shallow = 16, Deep = 17), name = NULL) +
    labs(x = MGFR_LAB, y = "Pseudobulk log2 (CPM + 1)") + theme(legend.position = "top")
  save_panel(cfg, s7b, "FigS7b", 170, 62, lrd)
}
