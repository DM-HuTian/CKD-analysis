# Donor-level naive-identity program scores in Naive CD8, LOW vs HIGH.
source("00_config.R")

SIG <- list(
  naive_CD8   = c("TCF7","LEF1","SELL","CCR7","IL7R","BACH2","FOXP1","KLF2","S1PR1","CD27","CD28","NOSIP","ACTN1","TXK","CAMK4","PLAC8","NELL2"),
  stem_memory = c("TCF7","SELL","CCR7","IL7R","CD27","CD28","BCL2","FOXO1","ID3","BACH2","MYB","LEF1"),
  quiescence  = c("KLF2","FOXO1","IL7R","S1PR1","SELL","CCR7","TXNIP","BTG1","BTG2","KLF3","FOXP1","ZEB1"))

rna <- readRDS(SEURAT_RDS); DefaultAssay(rna) <- "RNA"
sub <- subset(rna, cells = rownames(rna@meta.data)[rna@meta.data[[COL_CT]] == FOCUS_CT])

if (requireNamespace("decoupleR", quietly = TRUE)) {
  net <- decoupleR::get_collectri(organism = "human", split_complexes = FALSE)
  tg  <- unique(net$target[toupper(net$source) == "TCF7"])
  if (length(tg) >= 10) SIG$TCF7_targets <- intersect(tg, rownames(sub))
}
SIG <- lapply(SIG, function(g) intersect(g, rownames(sub))); SIG <- SIG[sapply(SIG, length) >= 5]

sub <- AddModuleScore(sub, features = SIG, name = "SIG_", seed = 1)
cols <- setNames(paste0("SIG_", seq_along(SIG)), names(SIG))
md <- sub@meta.data
donors <- unique(md[[COL_SAMPLE]]); donors <- donors[sapply(donors, function(s) sum(md[[COL_SAMPLE]] == s) >= MIN_CELLS)]
dscore <- as.data.frame(sapply(cols, function(c) sapply(donors, function(s) mean(md[md[[COL_SAMPLE]] == s, c]))))
colnames(dscore) <- names(SIG)
dm <- md[match(donors, md[[COL_SAMPLE]]), c("group","mGFR","age","sex")]; rownames(dm) <- donors
dm$group <- factor(dm$group, levels = c("HIGH","LOW"))

gH <- dm$group == "HIGH"; gL <- dm$group == "LOW"
stat <- do.call(rbind, lapply(names(SIG), function(sg) {
  v <- dscore[[sg]]; tt <- tryCatch(t.test(v[gL], v[gH]), error = function(e) NULL)
  f  <- paste("s ~ mGFR", if (length(unique(na.omit(dm$age))) > 1) "+ age", if (length(unique(na.omit(dm$sex))) > 1) "+ sex")
  lmp <- tryCatch(summary(lm(as.formula(f), data.frame(s = v, mGFR = dm$mGFR, age = dm$age, sex = dm$sex)))$coefficients["mGFR","Pr(>|t|)"], error = function(e) NA)
  data.frame(signature = sg, n_genes = length(SIG[[sg]]), effect_LOW_minus_HIGH = mean(v[gL]) - mean(v[gH]),
             p = if (!is.null(tt)) tt$p.value else NA, mGFR_slope_p = lmp)
}))
stat$FDR <- p.adjust(stat$p, "BH")
write.csv(cbind(dscore, dm[donors, ]), file.path(OUT, "03_naive_program_donor.csv"), row.names = FALSE)
write.csv(stat, file.path(OUT, "03_naive_program_stats.csv"), row.names = FALSE)
