# 14_ranking_depth.R - Supplementary Note 3: ranking metric and sequencing-depth covariate in gene-set enrichment.
# Pooled CD8 T cells, step 7 pseudobulk under ~ batch + group (main design) and ~ group, each ranked by the DESeq2 Wald
# statistic (used throughout v9) and by log2 fold change (manuscript v8). fgsea as in v9 (F3_figure_v12.R): MSigDB
# Hallmark, C2 CP:REACTOME and C2 CGP; minSize 10, maxSize 500, nPermSimple 20,000, eps 0; immediate-early genes stay in
# the ranking here so that their share of each leading edge can be counted. Reported: the sets named in the manuscript and
# the three Reactome sets that the depth covariate removes (GCN2 response to amino-acid deficiency, p53-dependent G1 DNA-
# damage response, cellular response to chemical stress), with leading-edge composition (cytoplasmic ribosomal-protein,
# mitochondrial ribosomal-protein and immediate-early genes), and the number of sets at padj < 0.05 in each analysis.
# Panel: Supplementary Note 3 (NES under ~ group -> ~ batch + group, for both rankings).
# In : results/scrna/7_pseudobulk_de/de_results.csv.gz
# Out: results/scrna/14_ranking_depth/{ranking_depth.csv, ranking_depth_counts.csv}; results/panels/NoteS3
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); rp <- cfg$params$ranking_check
d <- hiac_step(cfg, "14_ranking_depth"); rf <- function(f) file.path(d[["res"]], f)
NAMED <- c(MA_RAT_AGING_UP = "Ageing signature (Ma 2020)", HALLMARK_TNFA_SIGNALING_VIA_NFKB = "TNFα via NF-κB",
           HALLMARK_HYPOXIA = "Hypoxia", HALLMARK_GLYCOLYSIS = "Glycolysis", SAUL_SEN_MAYO = "SenMayo",
           REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP = "SASP (Reactome)",
           HALLMARK_INFLAMMATORY_RESPONSE = "Inflammatory response")
REMOVED <- c(REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY = "GCN2 response to amino-acid deficiency",
             REACTOME_P53_DEPENDENT_G1_DNA_DAMAGE_RESPONSE = "p53-dependent G1 DNA-damage response",
             REACTOME_CELLULAR_RESPONSE_TO_CHEMICAL_STRESS = "Cellular response to chemical stress")
ANALYSES <- expand.grid(design = c("group_only", "main"), metric = c("stat", "log2FoldChange"), stringsAsFactors = FALSE)
METRIC_LAB <- c(stat = "Ranked by Wald statistic", log2FoldChange = "Ranked by log2 fold change")

if (!panels_only()) {
  suppressPackageStartupMessages(library(fgsea))
  de <- read.csv(file.path(hiac_out(cfg, "results", "scrna"), "7_pseudobulk_de", "de_results.csv.gz"))
  de <- de[de$population == rp$population & !is.na(de$stat), ]
  msig <- function(coll, sub = NULL) {   # msigdbr >= 10 renamed category / subcategory to collection / subcollection
    m <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub), error = function(e) NULL)
    if (is.null(m)) m <- msigdbr::msigdbr(species = "Homo sapiens", category = coll, subcategory = sub)
    lapply(split(m$gene_symbol, m$gs_name), unique)
  }
  sets <- c(msig("H"), msig("C2", "CP:REACTOME"), msig("C2", "CGP"))
  miss <- setdiff(c(names(NAMED), names(REMOVED)), names(sets))
  if (length(miss)) warning("not in this MSigDB release: ", paste(miss, collapse = ", "))
  is_ribo <- function(g) grepl("^RP[LS]|^FAU$|^UBA52$|^RPSA$", g); is_mrp <- function(g) grepl("^MRP[LS]", g)

  out <- lapply(seq_len(nrow(ANALYSES)), function(i) {
    a <- ANALYSES[i, ]; x <- de[de$set == a$design, ]
    r <- sort(setNames(x[[a$metric]], x$gene), decreasing = TRUE)
    set.seed(cfg$params$seed)
    f <- suppressWarnings(fgsea(sets, r, minSize = rp$minSize, maxSize = rp$maxSize, nPermSimple = rp$nPermSimple, eps = 0))
    k <- f[f$pathway %in% c(names(NAMED), names(REMOVED)), ]; le <- k$leadingEdge
    list(n = data.frame(design = a$design, design_formula = x$design[1], metric = a$metric, genes = length(r), sets_tested = nrow(f),
                        padj_0.05 = sum(f$padj < 0.05, na.rm = TRUE)),
         sets = data.frame(design = a$design, design_formula = x$design[1], metric = a$metric, pathway = k$pathway,
                           size = k$size, NES = k$NES, pval = k$pval, padj = k$padj, le_n = lengths(le),
                           le_ribo = sapply(le, function(g) sum(is_ribo(g))), le_mito_ribo = sapply(le, function(g) sum(is_mrp(g))),
                           le_ieg = sapply(le, function(g) sum(g %in% IEG_GENES)), leading_edge = sapply(le, paste, collapse = "/")))
  })
  rk <- do.call(rbind, lapply(out, `[[`, "sets"))
  rk$label <- c(NAMED, REMOVED)[rk$pathway]; rk$class <- ifelse(rk$pathway %in% names(NAMED), "named", "removed by depth covariate")
  write.csv(rk, rf("ranking_depth.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(out, `[[`, "n")), rf("ranking_depth_counts.csv"), row.names = FALSE)

  cat("\nNES (padj) by analysis; v9: GCN2 +2.14 (3.5e-5) under ~ group, -0.77 (0.955) with batch; v8 log2FC ranking +2.62\n")
  rk$cell <- sprintf("%+.2f (%.2g)", rk$NES, rk$padj)
  for (m in unique(rk$metric)) { cat("\n", METRIC_LAB[[m]], "(leading edge: ribosomal / immediate-early genes)\n")
    w <- reshape(rk[rk$metric == m, c("label", "design", "cell", "le_ribo", "le_ieg")], idvar = "label", timevar = "design", direction = "wide")
    print(w, row.names = FALSE) }
  print(read.csv(rf("ranking_depth_counts.csv")), row.names = FALSE)
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
rk <- read.csv(rf("ranking_depth.csv"))

# Supplementary Note 3  NES without (circle) and with (arrowhead) the depth covariate, for both ranking metrics
w <- merge(rk[rk$design == "group_only", c("pathway", "label", "class", "metric", "NES")],
           rk[rk$design == "main", c("pathway", "metric", "NES", "padj")], by = c("pathway", "metric"), suffixes = c("_group", "_batch"))
ord <- w[w$metric == "stat", ]; w$label <- factor(w$label, ord$label[order(ord$NES_group)])
w$metric <- factor(METRIC_LAB[w$metric], METRIC_LAB)
n3 <- ggplot(w, aes(y = label)) + geom_vline(xintercept = 0, colour = "grey75", linewidth = .3) +
  geom_segment(aes(x = NES_group, xend = NES_batch, yend = label, colour = class),
               arrow = arrow(length = unit(1.3, "mm"), type = "closed"), linewidth = .45) +
  geom_point(aes(x = NES_group), shape = 21, fill = "white", colour = "grey45", size = 1.3) +
  geom_text(data = w[w$padj < 0.05, ], aes(x = NES_batch, label = "*"), nudge_y = .28, size = 2.4) +
  facet_wrap(~ metric) +
  scale_colour_manual(values = c(named = "#3C5488", "removed by depth covariate" = "#E64B35"), name = NULL,
                      labels = c(named = "named in the manuscript", "removed by depth covariate" = "removed by the depth covariate")) +
  labs(x = "NES in pooled CD8 T cells (circle: ~ group; arrowhead: ~ batch + group; * padj < 0.05)", y = NULL) +
  theme(legend.position = "top", panel.spacing = unit(4, "mm"))
save_panel(cfg, n3, "NoteS3", 160, 72, w)
