# Merge ATAC motif enrichment (08), RNA TF activity (02), linked-gene enrichment (10) into a priority table.
source("00_config.R")

rd  <- function(f) { p <- file.path(OUT, f); if (file.exists(p)) read.csv(p) else NULL }
rna  <- rd("02_rna_TFactivity_stats.csv"); if (is.null(rna)) stop("need 02 output")
atac <- rd("08_motif_enrich_closing.csv")
link <- rd("10_linkedgene_enrichment.csv")

tab <- rna[, c("TF","family","effect_LOW_minus_HIGH","p","FDR","loo_dir_stable","mGFR_slope_p")]
names(tab) <- c("TF","family","RNA_act_effect","RNA_act_p","RNA_act_FDR","RNA_loo_stable","RNA_mGFR_p")
if (!is.null(atac)) {
  a <- atac[, c("TF","fold.enrichment","pvalue","p.adjust")]; names(a) <- c("TF","ATAC_enrich_fold","ATAC_enrich_p","ATAC_enrich_FDR")
  tab <- merge(tab, a, by = "TF", all.x = TRUE)
}
if (!is.null(link)) {
  l <- link[, c("family","wilcox_p","median_log2FC")]; names(l) <- c("family","LINK_wilcox_p","LINK_median_log2FC")
  tab <- merge(tab, l, by = "family", all.x = TRUE)
}
tab$ev_ATAC   <- "ATAC_enrich_p" %in% names(tab) & !is.na(tab$ATAC_enrich_p) & tab$ATAC_enrich_p < 0.05 & tab$ATAC_enrich_fold > 1
tab$ev_RNAact <- !is.na(tab$RNA_act_p) & tab$RNA_act_p < 0.05 & tab$RNA_act_effect < 0
tab$ev_LINK   <- "LINK_wilcox_p" %in% names(tab) & !is.na(tab$LINK_wilcox_p) & tab$LINK_wilcox_p < 0.05 & tab$LINK_median_log2FC < 0
tab$n_evidence <- rowSums(tab[, c("ev_ATAC","ev_RNAact","ev_LINK")], na.rm = TRUE)
tab$priority   <- c("none","low","medium","high")[tab$n_evidence + 1]
tab <- tab[order(-tab$n_evidence, tab$RNA_act_p), ]
write.csv(tab, file.path(OUT, "12_TF_driver_priority.csv"), row.names = FALSE)
