# 11_cell_models.R - Cell-level negative-binomial mixed models for selected genes and modules
# (Supplementary Table 10; Supplementary Fig. 9c).
# counts ~ group [+ batch] + offset(log(total counts)) + (1 | donor), glmmTMB nbinom2; log2 fold change LOW vs HIGH
# with Wald 95% CI. Strata = pseudobulk populations without a minimum cell number (naive CD8, memory CD8,
# naive CD4; pooled CD8 for Supp. Fig. 9c). Arms: all 12 donors with the batch term, the 8 depth-matched
# libraries, and without the donor with the lowest mGFR (with batch). Modules = summed counts of the set
# genes: cell-type clock genes (step 8), MA_RAT_AGING_UP and four Hallmark metabolic sets. Clock genes are
# also fitted one by one and compared with random background genes (ageing shift).
# Panels: Supplementary Fig. 9c (Aging Atlas genes in pooled, naive and memory CD8 T cells); Supplementary Fig. 4a-c
#         (within-subset analysis: log2FC across CD8 strata, cell-level vs pseudobulk estimator, enrichment within
#         naive and memory CD8; uses the tables of steps 7 and 8).
# In : processed/scrna/4_annotate/scrna_annotated.rds; results/scrna/4_annotate/donors.csv; results/scrna/8_gsea/clock_gene_sets.csv
# Out: results/scrna/11_cell_models/{genes, modules, clock_genes, ageing_shift, atlas_genes}.csv; results/panels/FigS9c
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); res <- hiac_out(cfg, "results", "scrna")
d <- hiac_step(cfg, "11_cell_models"); rf <- function(f) file.path(d[["res"]], f)
GENES <- list(named = c("BACH2", "RUNX1", "LRRN3", "IL7R", "SOX4", "GZMK"),            # Supplementary Table 10 (as v9)
              survival = c("BCL2", "PIM1", "TXNIP", "TOB1", "CCR7", "SELL"))
STRATA <- c("Naive CD8", "Memory CD8", "Naive CD4")
METAB <- c(OXPHOS = "HALLMARK_OXIDATIVE_PHOSPHORYLATION", Glycolysis = "HALLMARK_GLYCOLYSIS", Hypoxia = "HALLMARK_HYPOXIA",
           mTORC1 = "HALLMARK_MTORC1_SIGNALING")

if (!panels_only()) {
  suppressPackageStartupMessages({ library(SeuratObject); library(Matrix); library(glmmTMB) })
  obj <- readRDS(file.path(hiac_out(cfg, "processed", "scrna"), "4_annotate", "scrna_annotated.rds"))
  cnt <- LayerData(obj, assay = "RNA", layer = "counts"); md <- obj@meta.data; rm(obj); invisible(gc())
  don <- read.csv(file.path(res, "4_annotate", "donors.csv")); lowest <- don$donor[which.min(don$mGFR)]
  i <- match(md$donor, don$donor)
  md$group <- factor(don$group[i], c("HIGH", "LOW")); md$batch <- factor(don$batch[i], c("Shallow", "Deep"))
  md$lib <- md$nCount_RNA
  ARMS <- setNames(list(function(x) list(x, "group + batch"), function(x) list(x[x$batch == "Shallow", ], "group"),
                        function(x) list(x[x$donor != lowest, ], "group + batch")),
                   c("All 12 (+batch)", sprintf("Depth-matched (n = %d)", sum(don$batch == "Shallow")), sprintf("Without %s (+batch)", lowest)))

  # One cell-level model; returns log2FC LOW vs HIGH with 95% CI and P (NA if the fit fails)
  nb <- function(y, x, rhs) {
    x$y <- y
    f <- as.formula(paste("y ~", rhs, "+ offset(log(lib)) + (1 | donor)"))
    fit <- function(ctl) { m <- tryCatch(suppressWarnings(glmmTMB(f, family = nbinom2, data = x, control = ctl)), error = function(e) NULL)
      co <- if (is.null(m)) NULL else tryCatch(summary(m)$coefficients$cond, error = function(e) NULL)
      if (is.null(co) || !"groupLOW" %in% rownames(co) || !is.finite(co["groupLOW", 2])) NULL else co }
    co <- fit(glmmTMBControl())   # default optimizer; on failure once more with BFGS
    if (is.null(co)) co <- fit(glmmTMBControl(optimizer = optim, optArgs = list(method = "BFGS")))
    if (is.null(co)) return(c(lfc = NA, lo = NA, hi = NA, p = NA))
    b <- co["groupLOW", 1]; s <- co["groupLOW", 2]
    c(lfc = b, lo = b - 1.96 * s, hi = b + 1.96 * s, p = co["groupLOW", 4]) / c(log(2), log(2), log(2), 1)
  }
  cells_of <- function(s) which(in_population(s, md$singleR_label, md$final_celltype))
  run <- function(s, y, arms = names(ARMS)) { x <- md[cells_of(s), c("donor", "group", "batch", "lib")]
    do.call(rbind, lapply(arms, function(a) { z <- ARMS[[a]](cbind(x, yy = y)); data.frame(arm = a, t(nb(z[[1]]$yy, z[[1]], z[[2]]))) })) }

  # Genes (named regulators, survival / quiescence genes)
  gt <- do.call(rbind, lapply(STRATA, function(s) { k <- cells_of(s)
    do.call(rbind, lapply(names(GENES), function(l) do.call(rbind, lapply(intersect(GENES[[l]], rownames(cnt)), function(g) {
      y <- cnt[g, k]; data.frame(stratum = s, list = l, gene = g, det = mean(y > 0), run(s, y)) })))) }))
  write.csv(gt, rf("genes.csv"), row.names = FALSE)

  # Modules: summed counts of the genes of a set
  msig <- function(coll) { m <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = coll), error = function(e) NULL)
    if (is.null(m)) m <- msigdbr::msigdbr(species = "Homo sapiens", category = coll); lapply(split(m$gene_symbol, m$gs_name), unique) }
  H <- msig("H"); ck <- read.csv(file.path(res, "8_gsea", "clock_gene_sets.csv"))
  ma <- scan(hiac_path(cfg, "inputs", "ma_ageing_set"), what = "", comment.char = "#", quiet = TRUE)
  mt <- do.call(rbind, lapply(STRATA, function(s) {
    sets <- c(list("Down with age" = strsplit(ck$genes[ck$population == s & ck$set == "AGE_DN"], "/")[[1]],
                   "Up with age" = strsplit(ck$genes[ck$population == s & ck$set == "AGE_UP"], "/")[[1]], "MA ageing (Ma 2020)" = ma),
              setNames(H[METAB], names(METAB)))
    k <- cells_of(s)
    do.call(rbind, lapply(names(sets), function(n) { g <- intersect(sets[[n]], rownames(cnt)); y <- colSums(cnt[g, k, drop = FALSE])
      top <- names(sort(rowSums(cnt[g, k, drop = FALSE]), decreasing = TRUE))[1:min(4, length(g))]
      data.frame(stratum = s, set = n, n_genes = length(g), run(s, y), top_genes = paste(top, collapse = ",")) })) }))
  write.csv(mt, rf("modules.csv"), row.names = FALSE)

  # Clock genes one by one, against 200 random background genes (all genes detected in >= 5% of the stratum;
  # all donors with batch). Ageing shift = difference in mean log2FC between a clock set and the background,
  # Welch 95% CI (v9 used the same gene selection; its shift estimator is not recorded, results agree in direction).
  set.seed(cfg$params$seed)
  cg <- do.call(rbind, lapply(STRATA, function(s) { k <- cells_of(s); det <- Matrix::rowMeans(cnt[, k] > 0)
    keep <- names(det)[det >= 0.05]
    cl <- lapply(c("Down with age" = "AGE_DN", "Up with age" = "AGE_UP"), function(a)
      intersect(strsplit(ck$genes[ck$population == s & ck$set == a], "/")[[1]], keep))
    sets <- c(cl, list(Background = sample(setdiff(keep, unlist(cl)), min(200, length(setdiff(keep, unlist(cl)))))))
    do.call(rbind, lapply(names(sets), function(n) do.call(rbind, lapply(sets[[n]], function(g)
      data.frame(stratum = s, set = n, gene = g, det = det[[g]], run(s, cnt[g, k], names(ARMS)[1])))))) }))
  write.csv(cg, rf("clock_genes.csv"), row.names = FALSE)
  shift <- do.call(rbind, lapply(STRATA, function(s) { x <- cg[cg$stratum == s & !is.na(cg$lfc), ]; b <- x$lfc[x$set == "Background"]
    do.call(rbind, lapply(c("Down with age", "Up with age"), function(n) { a <- x$lfc[x$set == n]
      tt <- if (length(a) >= 3) t.test(a, b) else list(estimate = c(NA, NA), conf.int = c(NA, NA), p.value = NA)
      data.frame(stratum = s, set = n, n_genes = length(a), n_background = length(b),
                 est = unname(diff(rev(tt$estimate))), lo = tt$conf.int[1], hi = tt$conf.int[2], p = tt$p.value) })) }))
  write.csv(shift, rf("ageing_shift.csv"), row.names = FALSE)

  # Aging Atlas genes in pooled, naive and memory CD8 T cells, all donors with batch (Supplementary Fig. 9c)
  at <- do.call(rbind, lapply(c("CD8 pooled", "Naive CD8", "Memory CD8"), function(s) { k <- cells_of(s)
    do.call(rbind, lapply(names(AGING_ATLAS), function(h) do.call(rbind, lapply(intersect(AGING_ATLAS[[h]], rownames(cnt)), function(g) {
      y <- cnt[g, k]; data.frame(layer = s, half = h, gene = g, det = mean(y > 0), run(s, y, names(ARMS)[1])) })))) }))
  write.csv(at, rf("atlas_genes.csv"), row.names = FALSE)

  # Check against v9 (Supplementary Table 10 and the source data of Supp. Fig. 9c), if present
  v9d <- file.path(cfg$data_root, cfg$layout$reference, "v9_outputs")
  for (f in c("SuppTable_Fig3e_named_genes.csv", "SuppTable_Fig3_survival_genes.csv")) if (file.exists(file.path(v9d, f))) {
    v9 <- read.csv(file.path(v9d, f)); a <- gt[gt$arm == names(ARMS)[1], ]; m <- merge(a, v9, by = c("stratum", "gene"))
    cat(sprintf("\n%s, all 12 donors (+batch): %d rows; max |log2FC difference| %.3f; cor %.3f\n", f, nrow(m),
                max(abs(m$lfc - m$lfc_all12), na.rm = TRUE), cor(m$lfc, m$lfc_all12, use = "complete.obs")))
    print(head(m[order(-abs(m$lfc - m$lfc_all12)), c("stratum", "gene", "det.x", "det.y", "lfc", "lfc_all12", "p", "p_all12")], 5), row.names = FALSE, digits = 3)
  }
  if (file.exists(file.path(v9d, "SuppTable_Fig3e_modules.csv"))) {
    v9 <- read.csv(file.path(v9d, "SuppTable_Fig3e_modules.csv")); v9$arm <- sub("Without LOW5", sprintf("Without %s", lowest), v9$arm)
    v9$arm <- sub("n = 8", sprintf("n = %d", sum(don$batch == "Shallow")), v9$arm)
    m <- merge(mt, v9, by = c("stratum", "set", "arm"), suffixes = c("", "_v9"))
    cat(sprintf("\nAge modules: %d rows; max |log2FC difference| %.3f\n", nrow(m), max(abs(m$lfc - m$lfc_v9))))
  }
  if (file.exists(file.path(v9d, "SuppTable_Fig3f_ageing_shift.csv"))) {
    v9 <- read.csv(file.path(v9d, "SuppTable_Fig3f_ageing_shift.csv")); m <- merge(shift, v9, by = c("stratum", "set"), suffixes = c("", "_v9"))
    cat("\nAgeing shift, clock genes vs background (v9 in brackets):\n")
    print(data.frame(stratum = m$stratum, set = m$set, genes = m$n_genes,
                     here = sprintf("%.3f (%.3f, %.3f) P %.2g", m$est, m$lo, m$hi, m$p),
                     v9 = sprintf("[%.3f (%.3f, %.3f) P %.2g]", m$est_v9, m$lo_v9, m$hi_v9, m$p_v9)), row.names = FALSE)
  }
  b2 <- gt[gt$gene == "BACH2" & gt$stratum == "Naive CD8", ]
  cat("\nBACH2, naive CD8 (v9: det 0.180; -2.06 (-3.38 to -0.73) P 0.0024; depth-matched -1.83 P 0.028; without lowest -2.32 P 0.0005):\n")
  print(b2[, c("arm", "det", "lfc", "lo", "hi", "p")], row.names = FALSE, digits = 3)
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))

# Supplementary Fig. 9c  Aging Atlas genes (log2FC, 95% CI) in pooled, naive and memory CD8 T cells
at <- read.csv(rf("atlas_genes.csv")); at <- at[!is.na(at$lfc) & at$det >= 0.02, ]
at$layer <- factor(c("CD8 pooled" = "CD8\ncompartment", "Naive CD8" = "Within\nnaive CD8", "Memory CD8" = "Within\nmemory CD8")[at$layer],
                   c("CD8\ncompartment", "Within\nnaive CD8", "Within\nmemory CD8"))
at$half <- factor(c(ATLAS_DN = "Declines with age", ATLAS_UP = "Rises with age")[at$half], c("Declines with age", "Rises with age"))
key <- with(at[at$layer == "CD8\ncompartment", ], setNames(lfc, gene))   # within each half: smallest log2FC in pooled CD8 on top
at$gene <- factor(at$gene, c(setdiff(unique(at$gene), names(key)), names(sort(key, decreasing = TRUE))))
s9c <- ggplot(at, aes(lfc, gene, colour = half)) + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = .3) +
  geom_segment(aes(x = pmax(lo, -3), xend = pmin(hi, 3), yend = gene), linewidth = .4, alpha = .7) + geom_point(size = 1.3) +
  facet_grid(half ~ layer, scales = "free_y", space = "free_y") + coord_cartesian(xlim = c(-3, 3)) +
  scale_colour_manual(values = c("Declines with age" = "#3C5488", "Rises with age" = "#EBB23F"), guide = "none") +
  labs(x = "log2FC, LOW vs HIGH (95% CI)", y = NULL) +
  theme(axis.text.y = element_text(face = "italic", size = 5), strip.text.y = element_text(angle = 0, hjust = 0))
save_panel(cfg, s9c, "FigS9c", 100, 110, at)

# Supplementary Fig. 4  Within-subset analysis of the CD8 programme
de7 <- read.csv(file.path(res, "7_pseudobulk_de", "de_results.csv.gz")); de7 <- de7[de7$set == "main", c("population", "gene", "log2FoldChange")]
lfc_of <- function(p) setNames(de7$log2FoldChange[de7$population == p], de7$gene[de7$population == p])
PAIRS <- list(c("CD8 pooled", "Naive CD8"), c("CD8 pooled", "Memory CD8"), c("Naive CD8", "Memory CD8"))
# 4a  Pseudobulk log2FC between CD8 strata (genes tested in both)
pr <- do.call(rbind, lapply(PAIRS, function(p) { a <- lfc_of(p[1]); b <- lfc_of(p[2]); g <- intersect(names(a), names(b))
  data.frame(pair = sprintf("%s vs %s\nρ = %.2f, %d genes", POP_LABEL[p[1]], POP_LABEL[p[2]], cor(a[g], b[g], method = "spearman"), length(g)),
             gene = g, x = a[g], y = b[g]) })); pr$pair <- factor(pr$pair, unique(pr$pair))
s4a <- ggplot(pr, aes(x, y)) + geom_abline(linetype = "dashed", colour = "grey50", linewidth = .3) +
  geom_point(size = .25, alpha = .2, stroke = 0) + facet_wrap(~ pair) + coord_cartesian(xlim = c(-4, 4), ylim = c(-4, 4)) +
  labs(x = "log2FC, first stratum", y = "log2FC, second stratum")
save_panel(cfg, s4a, "FigS4a", 150, 58, pr)
# 4b  Two estimators: cell-level mixed model vs donor pseudobulk, same genes and strata
cl <- rbind(read.csv(rf("genes.csv")) |> subset(arm == "All 12 (+batch)", c(stratum, gene, lfc)),
            read.csv(rf("atlas_genes.csv"))[, c("layer", "gene", "lfc")] |> setNames(c("stratum", "gene", "lfc")))
es <- merge(unique(cl), de7, by.x = c("stratum", "gene"), by.y = c("population", "gene")); es <- es[!is.na(es$lfc), ]
es$stratum <- factor(POP_LABEL[es$stratum], POP_LABEL)
s4b <- ggplot(es, aes(log2FoldChange, lfc)) + geom_abline(linetype = "dashed", colour = "grey50", linewidth = .3) +
  geom_point(size = 1, colour = "#3C5488", alpha = .8) +
  geom_text_repel(data = es[es$gene %in% c("BACH2", "IL7R", "SELL"), ], aes(label = gene), size = 1.8, fontface = "italic", seed = 1) +
  facet_wrap(~ stratum, nrow = 1) +
  labs(x = "log2FC, donor pseudobulk (DESeq2)", y = "log2FC, cell-level NB mixed model",
       subtitle = sprintf("Spearman ρ = %.2f over %d gene-stratum pairs", cor(es$lfc, es$log2FoldChange, method = "spearman"), nrow(es)))
save_panel(cfg, s4b, "FigS4b", 150, 55, es)
# 4c  Gene-set enrichment within naive and within memory CD8 T cells (labels: padj < 0.05 in either)
gs8 <- read.csv(file.path(res, "8_gsea", "gsea_results.csv")); gs8 <- gs8[gs8$set == "main", ]
nm <- merge(gs8[gs8$population == "Naive CD8", c("pathway", "NES", "padj")], gs8[gs8$population == "Memory CD8", c("pathway", "NES", "padj")],
            by = "pathway", suffixes = c("_naive", "_memory"))
nm$sig <- pmin(nm$padj_naive, nm$padj_memory) < 0.05; nm$label <- sub("^HALLMARK_", "", nm$pathway)
s4c <- ggplot(nm, aes(NES_naive, NES_memory)) + geom_hline(yintercept = 0, colour = "grey85", linewidth = .3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = .3) + geom_point(aes(colour = sig), size = 1.2) +
  geom_text_repel(data = nm[nm$sig, ], aes(label = label), size = 1.6, seed = 1, max.overlaps = 30, segment.size = .2) +
  scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey60"), guide = "none") +
  labs(x = "NES, within naive CD8", y = "NES, within memory CD8")
save_panel(cfg, s4c, "FigS4c", 90, 75, nm)
