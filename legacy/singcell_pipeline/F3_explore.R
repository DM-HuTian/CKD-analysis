# ============================================================
# F3 EXPLORATION — multi-clock x cell-type aging scan (UNBIASED; decides Fig 3)
# Apply several MAINSTREAM aging/senescence signatures to EVERY cell type,
# correlate each with measured GFR at donor level, look for CONVERGENCE.
# Gene sets are loaded from MSigDB (msigdbr) — NOT hand-typed. Self-contained.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(tidyr); library(ggplot2)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
SCIMMU_CSV <- "~/brain/HIAC_v2_output/02_clock/F3_scImmuAging_age_acceleration.csv"  # existing; optional
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident); m$.cell <- as.character(m$final_celltype)
qc <- m %>% group_by(.donor) %>%
  summarise(mGFR=first(mGFR), med_nFeat=median(nFeature_RNA), .groups="drop")

sp <- function(x,y){ ct<-suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE)); c(rho=unname(ct$estimate),P=ct$p.value) }

# ---- 1. load mainstream signatures from MSigDB (authoritative, not hand-typed) ----
if (!requireNamespace("msigdbr", quietly=TRUE)) {
  stop("Install msigdbr first: install.packages('msigdbr')  (then rerun)")
}
library(msigdbr)
msig <- msigdbr(species="Homo sapiens")
want <- c(
  SenMayo             = "SAUL_SEN_MAYO",
  Inflammaging        = "HALLMARK_INFLAMMATORY_RESPONSE",
  Senescence_Fridman  = "FRIDMAN_SENESCENCE_UP",
  IFN_response        = "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  Ribosome_biogenesis = "REACTOME_RRNA_PROCESSING"        # rejuvenation axis (down = older)
)
sigs <- lapply(want, function(gs) {
  g <- unique(msig$gene_symbol[msig$gs_name==gs])
  intersect(g, rownames(obj[["RNA"]]))
})
cat("\n-- signature sizes (genes found) --\n")
print(sapply(sigs, length))
sigs <- sigs[sapply(sigs, length) >= 10]                    # keep usable sets

# ---- 2. score every cell for every signature ----
DefaultAssay(obj) <- "RNA"
obj <- AddModuleScore(obj, features=sigs, name="SIG_", seed=1)
score_cols <- paste0("SIG_", seq_along(sigs)); names(score_cols) <- names(sigs)
sc <- obj@meta.data[, score_cols, drop=FALSE]; colnames(sc) <- names(sigs)
sc$.donor <- m$.donor; sc$.cell <- m$.cell

# ---- 3. donor x cell-type pseudobulk mean score (donor = independent unit) ----
cts <- names(which(table(m$.cell) >= 200))                  # cell types with enough cells
grid <- expand.grid(cell=cts, sig=names(sigs), stringsAsFactors=FALSE)
res <- lapply(seq_len(nrow(grid)), function(i){
  ct <- grid$cell[i]; sg <- grid$sig[i]
  pb <- sc %>% filter(.cell==ct) %>% group_by(.donor) %>%
    summarise(score=mean(.data[[sg]]), n=n(), .groups="drop") %>%
    left_join(qc, by=".donor") %>% filter(n>=20)            # >=20 cells/donor for a stable mean
  if (nrow(pb) < 8) return(NULL)
  r <- sp(pb$mGFR, pb$score)
  data.frame(cell=ct, sig=sg, rho=as.numeric(r["rho"]), P=as.numeric(r["P"]), n_donor=nrow(pb))
}) %>% bind_rows() %>% mutate(padj=p.adjust(P,"BH"))

# ---- 4. optional: fold in existing scImmuAging age-acceleration ----
if (file.exists(path.expand(SCIMMU_CSV))) {
  cat("\n-- scImmuAging file found; columns --\n")
  sa <- read.csv(SCIMMU_CSV, check.names=FALSE); print(colnames(sa))
  # structure unknown -> just show head so we can wire it next
  print(head(sa, 4))
} else cat("\n[scImmuAging] not found at", SCIMMU_CSV, "- module-score clocks only for now\n")

# ---- 5. convergence readout ----
res <- res %>% arrange(padj, P)
cat("\n########## MULTI-CLOCK x CELL-TYPE SCAN (donor-level Spearman vs mGFR) ##########\n")
print(as.data.frame(res), digits=3)

conv <- res %>% group_by(cell) %>%
  summarise(n_sig_nominal = sum(P<0.05),
            n_sig_fdr     = sum(padj<0.1),
            mean_absrho   = mean(abs(rho)),
            dirs          = paste(sprintf("%s%+.2f", substr(sig,1,4), rho), collapse="; "),
            .groups="drop") %>% arrange(desc(n_sig_fdr), desc(n_sig_nominal), desc(mean_absrho))
cat("\n########## CONVERGENCE BY CELL TYPE (which cell type lights up across clocks) ##########\n")
print(as.data.frame(conv), digits=3)
write.csv(res,  file.path(OUT,"F3_multiclock_scan.csv"), row.names=FALSE)
write.csv(conv, file.path(OUT,"F3_convergence_by_celltype.csv"), row.names=FALSE)

# ---- 6. quick convergence heatmap (rho; star = FDR<0.1) ----
res$star <- ifelse(res$padj<0.1, "*", "")
res$cell <- factor(res$cell, levels=rev(cts))
pH <- ggplot(res, aes(sig, cell, fill=rho)) +
  geom_tile(colour="white", linewidth=.4) +
  geom_text(aes(label=star), size=3, vjust=.78) +
  scale_fill_gradient2(low="#2166AC", mid="grey95", high="#B2182B", midpoint=0, name="Spearman ρ\n(score ~ mGFR)") +
  labs(x=NULL, y=NULL, title="Aging-signature score vs measured GFR, by cell type",
       subtitle="* BH FDR < 0.1 (grid-wide). Positive ρ = higher aging score at higher GFR.") +
  theme_minimal(base_size=8) +
  theme(axis.text.x=element_text(angle=35, hjust=1), panel.grid=element_blank(),
        plot.title=element_text(size=8, face="bold"), plot.subtitle=element_text(size=6.5))
grDevices::cairo_pdf(file.path(OUT,"F3_convergence_heatmap.pdf"), width=183/25.4, height=120/25.4); print(pH); dev.off()
png(file.path(OUT,"F3_convergence_heatmap.png"), width=183/25.4, height=120/25.4, units="in", res=300); print(pH); dev.off()
cat("\nsaved scan + convergence + heatmap ->", OUT, "\n")
