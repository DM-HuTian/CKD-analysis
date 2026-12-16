# 9_tf_activity.R - Transcription-factor activity per population (Fig. 3f; Supplementary Table 12).
# decoupleR univariate linear model (ulm) on the Wald-statistic ranking (immediate-early genes removed),
# CollecTRI network as used in v9 (inputs$tf_network; downloaded if missing), >= 5 targets per factor,
# BH within each population.
# Panels: Fig. 3f (activity of selected factors).
# In : results/scrna/7_pseudobulk_de/de_results.csv.gz; inputs$tf_network
# Out: results/scrna/9_tf_activity/tf_activity.csv; results/panels/Fig3f
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); tp <- cfg$params$tf_activity
d <- hiac_step(cfg, "9_tf_activity"); res <- hiac_out(cfg, "results", "scrna")
f_tf <- file.path(d[["res"]], "tf_activity.csv")

if (!panels_only()) {
  suppressPackageStartupMessages(library(decoupleR))
  de <- read.csv(file.path(res, "7_pseudobulk_de", "de_results.csv.gz"))
  net_file <- hiac_path(cfg, "inputs", "tf_network")
  if (!file.exists(net_file)) saveRDS(get_collectri(organism = "human", split_complexes = FALSE), net_file)
  net <- readRDS(net_file)
  tf <- do.call(rbind, lapply(names(POPULATIONS), function(pop) {
    r <- de_ranks(de, pop); if (!length(r)) return(NULL)
    u <- run_ulm(mat = matrix(r, dimnames = list(names(r), pop)), network = net, .source = "source",
                 .target = "target", .mor = "mor", minsize = tp$min_targets)
    data.frame(population = pop, tf = u$source, t = u$score, P = u$p_value, padj = p.adjust(u$p_value, "BH"))
  }))
  write.csv(tf, f_tf, row.names = FALSE)

  v9f <- file.path(hiac_path(cfg, "inputs", "v9_outputs"), "SourceData_Fig3f_TF_activity.csv")
  if (file.exists(v9f)) {
    v9 <- read.csv(v9f); v9$population <- names(V9_POP)[match(v9$ct, V9_POP)]
    m <- merge(tf, v9, by = c("population", "tf"))
    cat(sprintf("\nTF activity vs v9: %d of %d rows matched; |t difference| median %.3f, max %.3f\n",
                nrow(m), nrow(v9), median(abs(m$t - m$score)), max(abs(m$t - m$score))))
  }
  cat("\nClassical monocytes (v9: NFKB1 4.3, RELA 4.2, REL 3.9, FOS 4.2, JUN 4.8, ATF4 3.5, CEBPB 2.5):\n")
  print(tf[tf$population == "Classical monocytes" & tf$tf %in% c("NFKB1", "RELA", "REL", "FOS", "JUN", "ATF4", "CEBPB"), -1],
        row.names = FALSE, digits = 3)
  hiac_session(d)
}

# ==== Panels (from the table above) ==========================================================
source(file.path(repo, "R", "plot_utils.R"))
tf <- read.csv(f_tf)

# Fig. 3f  Activity (ulm t) of selected factors across populations (* padj < 0.05, ** < 0.01, *** < 0.001)
F_TF <- list("Inflamm-\nageing" = c("NFKB", "NFKB1", "RELA", "REL", "STAT1", "IRF1", "CEBPB"),
             "Stress /\nmetabolism" = c("AP1", "ATF4", "XBP1", "HIF1A", "MYC"), Effector = c("TBX21", "EOMES", "RUNX3"),
             Naive = c("LEF1", "KLF2", "FOXO1"))
f <- tf[tf$tf %in% unlist(F_TF), ]
f$grp <- factor(rep(names(F_TF), lengths(F_TF))[match(f$tf, unlist(F_TF))], names(F_TF))
f$tf <- factor(f$tf, rev(unlist(F_TF))); f$pop <- factor(POP_LABEL[f$population], POP_LABEL)
p3f <- ggplot(f, aes(pop, tf, fill = pmax(pmin(t, 4), -4))) + geom_tile(colour = "white", linewidth = .5) +
  geom_text(aes(label = stars(padj)), size = 1.8, vjust = .75) +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = COL_DIV[["low"]], mid = COL_DIV[["mid"]], high = COL_DIV[["high"]], limits = c(-4, 4), name = "TF\nactivity") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        strip.text.y = element_text(angle = 270, size = BASE - 1), panel.spacing = unit(1.2, "mm"))
save_panel(cfg, p3f, "Fig3f", 92, 80, f[, c("population", "tf", "t", "P", "padj")])
