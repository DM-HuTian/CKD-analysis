# Closing peaks x family motif x peak-gene Links x RNA DEG concordance.
source("04_atac_setup.R")

d <- read.csv(file.path(OUT, "07_DAR_DESeq2.csv"))
cand <- d$region[d$log2FoldChange < 0 & !is.na(d$pvalue) & d$pvalue < 0.05]

match_mat <- tryCatch(GetMotifData(obj, assay = "ATAC", layer = "data"),
                      error = function(e) GetMotifData(obj, assay = "ATAC", slot = "data"))
fam_id  <- intersect(names(id2name)[!is.na(sapply(id2name, fam_of))], colnames(match_mat))
fam_lab <- sapply(id2name[fam_id], fam_of)
peak_fam <- function(pk) { if (!pk %in% rownames(match_mat)) return(NA_character_)
  h <- fam_id[as.numeric(match_mat[pk, fam_id]) > 0]; if (!length(h)) NA_character_ else paste(sort(unique(fam_lab[h])), collapse = ";") }

lk <- as.data.frame(Links(obj[["ATAC"]])); lk <- lk[lk$peak %in% cand, c("peak","gene","score","pvalue")]
lk$motif_family <- sapply(lk$peak, peak_fam)
deg  <- read.csv(file.path(OUT, "01_rna_DEG_naiveCD8.csv"))
core <- merge(lk, deg, by = "gene", all.x = TRUE)
core$concordant <- core$log2FC_LOW_vs_HIGH < 0
write.csv(core, file.path(OUT, "10_peak_motif_link_RNA.csv"), row.names = FALSE)

withfam   <- subset(core, !is.na(motif_family) & !is.na(log2FC_LOW_vs_HIGH))
rank_stat <- setNames(deg$log2FC_LOW_vs_HIGH, deg$gene); rank_stat <- rank_stat[is.finite(rank_stat)]
enr <- do.call(rbind, lapply(c("AP-1","RFX","RUNX","ANY"), function(fm) {
  g <- if (fm == "ANY") unique(withfam$gene) else unique(withfam$gene[grepl(fm, withfam$motif_family, fixed = TRUE)])
  g <- intersect(g, names(rank_stat))
  if (length(g) < 5) return(data.frame(family = fm, n = length(g), median_log2FC = NA, wilcox_p = NA))
  data.frame(family = fm, n = length(g), median_log2FC = median(rank_stat[g]),
             wilcox_p = suppressWarnings(wilcox.test(rank_stat[g], rank_stat[setdiff(names(rank_stat), g)], alternative = "less")$p.value))
}))
write.csv(enr, file.path(OUT, "10_linkedgene_enrichment.csv"), row.names = FALSE)
