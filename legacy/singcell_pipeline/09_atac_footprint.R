# TF footprints (depth-normalized) in Naive CD8, HIGH vs LOW; quantify flanking signal.
source("04_atac_setup.R")

TFS <- c("TCF7","LEF1","FOS"); FLANK <- 200L; CORE <- 50L
if (!requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) stop("need BSgenome hg38")
genome <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38

DefaultAssay(obj) <- "ATAC"
sub <- subset(obj, subset = predicted.id == FOCUS_CT)
sub <- Footprint(sub, motif.name = TFS, genome = genome); Idents(sub) <- "group"
fp  <- GetFootprintData(sub, features = TFS, assay = "ATAC", group.by = "group")
vc  <- intersect(c("norm.value","value"), colnames(fp))[1]

fl <- abs(fp$position) >= CORE & abs(fp$position) <= FLANK
q  <- aggregate(fp[[vc]][fl], list(TF = fp$feature[fl], group = fp$group[fl]), mean, na.rm = TRUE)
colnames(q)[3] <- "flank_mean"
wide <- reshape(q, idvar = "TF", timevar = "group", direction = "wide")
colnames(wide) <- sub("flank_mean\\.", "flank_", colnames(wide))
wide$delta_LOW_minus_HIGH <- wide$flank_LOW - wide$flank_HIGH
write.csv(wide, file.path(OUT, "09_footprint_flank.csv"), row.names = FALSE)

p <- ggplot(subset(fp, abs(position) <= 250), aes(position, .data[[vc]], color = group)) +
  geom_line() + facet_wrap(~ feature, scales = "free_y", nrow = 1) +
  geom_vline(xintercept = c(-CORE, CORE), linetype = 3) + scale_color_manual(values = GROUP_COL) +
  labs(x = "distance from motif (bp)", y = "Tn5 insertion (normalized)") + theme_paper
ggsave_pdf(p, "09_footprint.pdf", w = 2.6 * length(TFS), h = 3.4)
