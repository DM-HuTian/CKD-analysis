# 8_gsea.R - Gene-set enrichment per population (Fig. 3b, c; Supplementary Table 4).
# Ranking: DESeq2 Wald statistic, immediate-early genes removed. fgsea (nPermSimple 10,000, minSize 10,
# maxSize 2,000, eps 0) against MSigDB Hallmark, MA_RAT_AGING_UP (v9 version), cell-type-matched clock
# genes (Ping 2026 Table S3; coefficient of the same sign in every mapped reference cell type; immediate-
# early, mitochondrial and ribosomal-protein genes removed; AGE_UP / AGE_DN) and, for T and NK cells, the
# Aging Atlas arms (ATLAS_UP / ATLAS_DN). Classical monocytes are repeated on the handling-adjusted ranking.
# The same sets are also tested on the ranking of the 8 shallow libraries (~ group).
# Panels: Fig. 3b (NES heatmap), 3c (enrichment curves); Supplementary Fig. 5c (NES, shallow libraries vs main).
# In : results/scrna/7_pseudobulk_de/de_results.csv.gz; inputs$clock_coefficients; inputs$ma_ageing_set
# Out: results/scrna/8_gsea/{gsea_results.csv, gsea_shallow.csv, gsea_handling.csv, clock_gene_sets.csv};
#      results/panels/{Fig3b, Fig3c, FigS5c}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); ep <- cfg$params$enrichment
d <- hiac_step(cfg, "8_gsea"); res <- hiac_out(cfg, "results", "scrna")
de <- read.csv(file.path(res, "7_pseudobulk_de", "de_results.csv.gz"))
f_gs <- file.path(d[["res"]], "gsea_results.csv"); f_gsh <- file.path(d[["res"]], "gsea_shallow.csv")

# Gene sets
msig <- function(coll) {   # msigdbr >= 10 renamed category to collection
  m <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = coll), error = function(e) NULL)
  if (is.null(m)) m <- msigdbr::msigdbr(species = "Homo sapiens", category = coll)
  lapply(split(m$gene_symbol, m$gs_name), unique)
}
HALLMARK <- msig("H")
MA <- list(MA_RAT_AGING_UP = scan(hiac_path(cfg, "inputs", "ma_ageing_set"), what = "", comment.char = "#", quiet = TRUE))
ck <- as.data.frame(readxl::read_excel(hiac_path(cfg, "inputs", "clock_coefficients"), skip = 1))
ck <- ck[ck$Type == "tAge" & ck$Feature != "(Intercept)" & !ck$Feature %in% IEG_GENES & !grepl("^MT-|^RP[SL]", ck$Feature), ]
ck$Coefficient <- as.numeric(ck$Coefficient)
CLOCK <- lapply(CLOCK_MAP, function(ct) {
  x <- ck[ck$`Cell type` %in% ct, ]
  s <- tapply(x$Coefficient, x$Feature, function(v) if (all(v > 0)) 1 else if (all(v < 0)) -1 else 0)
  list(AGE_UP = names(s)[s == 1], AGE_DN = names(s)[s == -1])
})

if (!panels_only()) {
  suppressPackageStartupMessages(library(fgsea))
  write.csv(do.call(rbind, lapply(names(CLOCK), function(p) data.frame(population = p, set = names(CLOCK[[p]]),
            n_genes = lengths(CLOCK[[p]]), genes = sapply(CLOCK[[p]], paste, collapse = "/")))),
            file.path(d[["res"]], "clock_gene_sets.csv"), row.names = FALSE)
  run_gsea <- function(pop, set = "main") {
    r <- de_ranks(de, pop, set); if (!length(r)) return(NULL)
    sets <- c(HALLMARK, MA, CLOCK[[pop]], if (pop %in% T_NK_POPULATIONS) AGING_ATLAS)
    set.seed(cfg$params$seed)
    f <- fgsea(sets, r, minSize = ep$minSize, maxSize = ep$maxSize, nPermSimple = ep$nPermSimple, eps = ep$eps)
    data.frame(population = pop, set = set, pathway = f$pathway, size = f$size, NES = f$NES, pval = f$pval,
               padj = f$padj, leading_edge = sapply(f$leadingEdge, paste, collapse = "/"))
  }
  gs <- do.call(rbind, lapply(names(POPULATIONS), run_gsea))
  write.csv(gs, f_gs, row.names = FALSE)
  write.csv(do.call(rbind, lapply(names(POPULATIONS), run_gsea, set = "shallow")), f_gsh, row.names = FALSE)   # depth-matched libraries
  H3 <- c("HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INFLAMMATORY_RESPONSE", "MA_RAT_AGING_UP")
  gh <- run_gsea("Classical monocytes", "handling"); gh <- gh[gh$pathway %in% H3, ]
  write.csv(gh, file.path(d[["res"]], "gsea_handling.csv"), row.names = FALSE)

  # Check against v9 (reference/v9_outputs), if present
  v9f <- file.path(hiac_path(cfg, "inputs", "v9_outputs"), "SourceData_Fig3b_GSEA_by_celltype.csv")
  if (file.exists(v9f)) {
    v9 <- read.csv(v9f); v9$population <- names(V9_POP)[match(v9$ct, V9_POP)]
    m <- merge(gs, v9, by = c("population", "pathway"), suffixes = c("", "_v9"))
    cat(sprintf("\nGSEA vs v9: %d of %d v9 rows matched; |NES difference| median %.3f, max %.3f; same direction %.1f%%\n",
                nrow(m), nrow(v9), median(abs(m$NES - m$NES_v9)), max(abs(m$NES - m$NES_v9)), 100 * mean(sign(m$NES) == sign(m$NES_v9))))
    print(head(m[order(-abs(m$NES - m$NES_v9)), c("population", "pathway", "size", "size_v9", "NES", "NES_v9", "padj", "padj_v9")], 10),
          row.names = FALSE, digits = 3)
  }
  cat("\nClassical monocytes, handling-adjusted (v9: TNFA +1.42 P 0.014; INFLAMMATORY -0.89 P 0.73; MA +1.75 P 6.5e-4):\n")
  print(gh[, c("pathway", "NES", "pval")], row.names = FALSE, digits = 3)
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
gs <- read.csv(f_gs); gs <- gs[gs$set == "main", ]

# Fig. 3b  NES of selected sets across populations (* padj < 0.05, ** < 0.01, *** < 0.001)
B_SETS <- c(AGE_UP = "Up with age, cell-type clock", AGE_DN = "Down with age, cell-type clock", MA_RAT_AGING_UP = "Up with age (Ma 2020)",
            HALLMARK_TNFA_SIGNALING_VIA_NFKB = "TNFα via NF-κB", HALLMARK_INFLAMMATORY_RESPONSE = "Inflammatory response",
            HALLMARK_INTERFERON_GAMMA_RESPONSE = "IFN-γ response", HALLMARK_OXIDATIVE_PHOSPHORYLATION = "Oxidative phosphorylation",
            HALLMARK_GLYCOLYSIS = "Glycolysis", HALLMARK_MTORC1_SIGNALING = "mTORC1", HALLMARK_MYC_TARGETS_V1 = "MYC targets",
            HALLMARK_HYPOXIA = "Hypoxia", HALLMARK_P53_PATHWAY = "p53 pathway", HALLMARK_DNA_REPAIR = "DNA repair")
B_GROUP <- setNames(rep(c("Ageing", "Inflamm-\nageing", "Metabolism", "Stress"), c(3, 3, 4, 3)), names(B_SETS))
h <- gs[gs$pathway %in% names(B_SETS), ]
h$set <- factor(B_SETS[h$pathway], rev(B_SETS)); h$grp <- factor(B_GROUP[h$pathway], unique(B_GROUP))
h$pop <- factor(POP_LABEL[h$population], POP_LABEL)
p3b <- ggplot(h, aes(pop, set, fill = pmax(pmin(NES, 2.5), -2.5))) + geom_tile(colour = "white", linewidth = .5) +
  geom_text(aes(label = stars(padj)), size = 1.8, vjust = .75) +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = COL_DIV[["low"]], mid = COL_DIV[["mid"]], high = COL_DIV[["high"]], limits = c(-2.5, 2.5), name = "NES") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        strip.text.y = element_text(angle = 270, size = BASE - 1), panel.spacing = unit(1.2, "mm"))
save_panel(cfg, p3b, "Fig3b", 120, 72, h[, c("population", "pathway", "size", "NES", "pval", "padj")])

# Fig. 3c  Running enrichment score: pooled CD8 (clock genes falling with age, Ma 2020) and classical monocytes
running_es <- function(r, set) { hit <- names(r) %in% set; w <- abs(r) * hit
  data.frame(rank = seq_along(r), es = cumsum(w) / sum(w) - cumsum(!hit) / sum(!hit), hit = hit) }
C_SETS <- list("CD8 pooled" = c(AGE_DN = "Clock genes down with age", MA_RAT_AGING_UP = "Up with age (Ma 2020)"),
               "Classical monocytes" = c(HALLMARK_TNFA_SIGNALING_VIA_NFKB = "TNFα via NF-κB", MA_RAT_AGING_UP = "Up with age (Ma 2020)"))
COL_SET <- c(AGE_DN = "#3C5488", MA_RAT_AGING_UP = "#E7A93B", HALLMARK_TNFA_SIGNALING_VIA_NFKB = "#B2182B")
curve <- function(pop, title) {
  r <- de_ranks(de, pop); sets <- C_SETS[[pop]]; gl <- c(HALLMARK, MA, CLOCK[[pop]])
  x <- do.call(rbind, lapply(names(sets), function(s) cbind(running_es(r, gl[[s]]), set = s)))
  nes <- gs[gs$population == pop & gs$pathway %in% names(sets), ]; nes <- nes[match(names(sets), nes$pathway), ]
  lab <- data.frame(set = names(sets), y = max(x$es) - (seq_along(sets) - 1) * .27 * diff(range(x$es)),
                    label = sprintf("%s\nNES %+.2f%s", sets, nes$NES, stars(nes$padj)))
  rug <- x[x$hit, ]; lo <- min(x$es); step <- .07 * diff(range(x$es))
  rug$y0 <- lo - step * match(rug$set, names(sets)) - step / 2
  ggplot(x, aes(rank, es, colour = set)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = .3) + geom_line(linewidth = .5) +
    geom_segment(data = rug, aes(x = rank, xend = rank, y = y0, yend = y0 + step * .8), linewidth = .15) +
    geom_text(data = lab, aes(x = length(r), y = y, label = label), hjust = 1, vjust = 1, size = 1.8, lineheight = .9) +
    scale_colour_manual(values = COL_SET, guide = "none") + labs(x = "Ranked genes", y = "Enrichment score", subtitle = title) +
    theme(plot.subtitle = element_text(hjust = .5, size = BASE))
}
p3c <- curve("CD8 pooled", "CD8 compartment") + curve("Classical monocytes", "Classical monocytes") + labs(y = NULL)
save_panel(cfg, p3c, "Fig3c", 92, 62, gs[gs$population %in% names(C_SETS) & gs$pathway %in% unlist(lapply(C_SETS, names)), ])

# Supplementary Fig. 5c  NES of the Fig. 3b sets: shallow libraries (~ group) vs main design, all populations
sh <- merge(h[, c("population", "pathway", "NES", "padj", "grp")], read.csv(f_gsh)[, c("population", "pathway", "NES", "padj")],
            by = c("population", "pathway"), suffixes = c("", "_shallow"))
s5c <- ggplot(sh, aes(NES, NES_shallow, colour = grp)) + geom_abline(linetype = "dashed", colour = "grey50", linewidth = .3) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = .3) + geom_vline(xintercept = 0, colour = "grey85", linewidth = .3) +
  geom_point(size = 1.1, alpha = .8) + scale_colour_manual(values = c("#3C5488", "#E64B35", "#00A087", "#7E6148"), name = NULL) +
  labs(x = "NES, all 12 donors (~ batch + group)", y = "NES, 8 shallow libraries (~ group)",
       subtitle = sprintf("Fig. 3b sets in 12 populations; Spearman ρ = %.2f", cor(sh$NES, sh$NES_shallow, method = "spearman")))
save_panel(cfg, s5c, "FigS5c", 85, 65, sh)
