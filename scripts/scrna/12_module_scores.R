# 12_module_scores.R - Module-score screen (Supplementary Table 5; not used in the main figures).
# As in v9 (F3_figure_v8_complete.R, step 3): per-cell scores with Seurat AddModuleScore (RNA assay, seed 1, each
# set on its own) for the naive/stemness and effector arms of the T-cell ageing signature, SenMayo, the Reactome
# SASP set and a stress set (integrated stress response plus NF-kB / immediate-early genes). For each of 8
# compartments with >= 50 cells and >= 6 donors: score ~ scale(mGFR) + (1 | donor) (lmerTest, Satterthwaite df),
# all donors kept; Spearman correlation of donor means as the sensitivity estimator.
# In : processed/scrna/4_annotate/scrna_annotated.rds; results/scrna/4_annotate/donors.csv
# Out: results/scrna/12_module_scores/{module_scores.csv.gz, module_screen.csv}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); res <- hiac_out(cfg, "results", "scrna")
d <- hiac_step(cfg, "12_module_scores"); rf <- function(f) file.path(d[["res"]], f)
SETS_V9 <- list(   # gene lists as in v9
  "Naive / stemness" = c("CCR7", "SELL", "TCF7", "LEF1", "IL7R", "CD27", "CD28", "NELL2", "MAL", "BACH2", "FOXP1", "BCL11B",
                         "SATB1", "TXK", "NOSIP"),
  "Effector" = c("CCL5", "GZMA", "GZMB", "GZMH", "GZMK", "NKG7", "PRF1", "KLRG1", "EOMES", "TBX21", "S100A4", "GNLY", "CTSW", "CST7"),
  "Stress (ISR)" = c("PPP1R15A", "GADD45B", "ERN1", "DDIT3", "ATF3", "ATF4", "XBP1", "HSPA5", "HERPUD1", "EIF2AK3",
                     "FOS", "FOSB", "JUN", "JUNB", "EGR1", "DUSP1", "NR4A1", "IER2", "NFKBIA", "KLF6", "ZFP36"))

if (!panels_only()) {
  suppressPackageStartupMessages({ library(Seurat); library(lmerTest) })
  obj <- readRDS(file.path(hiac_out(cfg, "processed", "scrna"), "4_annotate", "scrna_annotated.rds"))
  DefaultAssay(obj) <- "RNA"
  msig <- function(coll, sub) {   # msigdbr >= 10 renamed category / subcategory
    m <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub), error = function(e) NULL)
    if (is.null(m)) m <- msigdbr::msigdbr(species = "Homo sapiens", category = coll, subcategory = sub)
    lapply(split(m$gene_symbol, m$gs_name), unique)
  }
  sets <- c(SETS_V9[1:2], list("Senescence (SenMayo)" = msig("C2", "CGP")[["SAUL_SEN_MAYO"]],
            "SASP (Reactome)" = msig("C2", "CP:REACTOME")[["REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP"]]), SETS_V9[3])
  ng <- sapply(sets, function(g) length(intersect(g, rownames(obj))))
  sc <- sapply(names(sets), function(n) { g <- intersect(sets[[n]], rownames(obj))
    AddModuleScore(obj, features = list(g), name = "s", seed = 1)$s1 })
  write.csv(data.frame(cell = colnames(obj), sc, check.names = FALSE), gzfile(rf("module_scores.csv.gz")), row.names = FALSE)

  # Compartments (as in v9): six lineages from the SingleR labels (monocytes from final_celltype), CD8 split
  md <- obj@meta.data; sr <- md$singleR_label; rm(obj); invisible(gc())
  don <- read.csv(file.path(res, "4_annotate", "donors.csv")); md$mGFR <- don$mGFR[match(md$donor, don$donor)]
  COMP <- list("CD8 T" = grepl("CD8 T cells", sr), "CD8 naive" = sr == "Naive CD8 T cells",
               "CD8 memory" = grepl("CD8 T cells", sr) & sr != "Naive CD8 T cells",
               "CD4 T" = grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular", sr), "NK" = grepl("killer", sr),
               "B" = grepl("B cells|Plasmablast", sr), "Monocytes" = md$final_celltype %in% c("Classical monocytes", "Non-classical monocytes"),
               "DC" = grepl("dendritic", sr, ignore.case = TRUE))
  screen <- do.call(rbind, lapply(colnames(sc), function(n) do.call(rbind, lapply(names(COMP), function(cp) {
    k <- which(COMP[[cp]]); x <- data.frame(y = sc[k, n], donor = md$donor[k], mGFR = md$mGFR[k])
    if (nrow(x) < 50 || length(unique(x$donor)) < 6) return(NULL)
    co <- summary(lmer(y ~ scale(mGFR) + (1 | donor), data = x))$coefficients
    dm <- aggregate(cbind(y, mGFR) ~ donor, x, mean); sp <- spearman(dm$mGFR, dm$y)
    data.frame(set = n, compartment = cp, n_genes = ng[[n]], beta = co[2, 1],
               lo = co[2, 1] - qt(.975, co[2, 3]) * co[2, 2], hi = co[2, 1] + qt(.975, co[2, 3]) * co[2, 2], P = co[2, 5],
               rho_donor_means = sp[["rho"]], P_spearman = sp[["P"]], donors = nrow(dm), cells = nrow(x),
               cells_min = min(table(x$donor)), cells_max = max(table(x$donor)))
  }))))
  screen$P_BH <- p.adjust(screen$P, "BH")
  write.csv(screen, rf("module_screen.csv"), row.names = FALSE)
  print(screen[, c("set", "compartment", "beta", "lo", "hi", "P", "rho_donor_means", "P_spearman")], row.names = FALSE, digits = 3)
  hiac_session(d)
}
