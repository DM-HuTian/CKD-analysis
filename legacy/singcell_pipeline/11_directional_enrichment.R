# Rank-based enrichment of closing-peak genes (nearest-gene U Links) in RNA ranking.
source("04_atac_setup.R")

d    <- read.csv(file.path(OUT, "07_DAR_DESeq2.csv"))
cand <- d$region[d$log2FoldChange < 0 & !is.na(d$pvalue) & d$pvalue < 0.05]

match_mat <- tryCatch(GetMotifData(obj, assay = "ATAC", layer = "data"),
                      error = function(e) GetMotifData(obj, assay = "ATAC", slot = "data"))
fam_id  <- intersect(names(id2name)[!is.na(sapply(id2name, fam_of))], colnames(match_mat))
fam_lab <- sapply(id2name[fam_id], fam_of)
peak_fam <- function(pk) if (!pk %in% rownames(match_mat)) character(0) else unique(fam_lab[fam_id[as.numeric(match_mat[pk, fam_id]) > 0]])

near <- setNames(ClosestFeature(obj, regions = cand)$gene_name, cand)
lk   <- as.data.frame(Links(obj[["ATAC"]])); lk <- lk[lk$peak %in% cand, c("peak","gene")]
peak2genes <- function(pk) unique(na.omit(c(near[[pk]], lk$gene[lk$peak == pk])))

fams <- c("AP-1","RFX","RUNX"); sets <- setNames(vector("list", 4), c(fams, "family_any"))
for (pk in cand) { fmh <- peak_fam(pk); g <- peak2genes(pk); if (!length(g)) next
  for (fm in intersect(fmh, fams)) sets[[fm]] <- union(sets[[fm]], g)
  if (length(fmh)) sets[["family_any"]] <- union(sets[["family_any"]], g) }

deg <- read.csv(file.path(OUT, "01_rna_DEG_naiveCD8.csv"))
rank_stat <- setNames(deg$log2FC_LOW_vs_HIGH, deg$gene); rank_stat <- rank_stat[is.finite(rank_stat)]
has_fgsea <- requireNamespace("fgsea", quietly = TRUE)
enr <- do.call(rbind, lapply(names(sets), function(nm) {
  g <- intersect(sets[[nm]], names(rank_stat))
  if (length(g) < 5) return(data.frame(set = nm, n = length(g), median_log2FC = NA, wilcox_p = NA, fgsea_NES = NA, fgsea_p = NA))
  fg <- if (has_fgsea) tryCatch(fgsea::fgsea(list(s = g), sort(rank_stat), minSize = 5, maxSize = 5000), error = function(e) NULL) else NULL
  data.frame(set = nm, n = length(g), median_log2FC = median(rank_stat[g]),
             wilcox_p = suppressWarnings(wilcox.test(rank_stat[g], rank_stat[setdiff(names(rank_stat), g)], alternative = "less")$p.value),
             fgsea_NES = if (!is.null(fg) && nrow(fg)) fg$NES[1] else NA,
             fgsea_p   = if (!is.null(fg) && nrow(fg)) fg$pval[1] else NA)
}))
enr$wilcox_FDR <- p.adjust(enr$wilcox_p, "BH")
write.csv(enr, file.path(OUT, "11_directional_enrichment.csv"), row.names = FALSE)
