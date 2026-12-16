# ============================================================
# F5 — cell-cell communication (CellChat), HIGH vs LOW mGFR
#
# Motivation from Fig 3: the CD8 phenotype is a SECRETORY one (SASP,
# padj 2.6e-4; TNFa/NF-kB, padj 0.048). The obvious next question is which
# cells send and receive those signals. This is the standard analysis in the
# field and uses the full 12-donor RNA data.
#
# Guard against the earlier failure: the previous CellChat attempt was driven
# by CD8A dropout (all HLA->CD8A pairs exactly 0 in LOW). Here we
#   - require a minimum cell number per type per group
#   - report ligand/receptor detection rates before interpreting any pair
#   - flag any pathway whose probability is exactly zero in one group
#
#   1. build the two CellChat objects
#   2. global comparison: interaction number and strength
#   3. pathways that differ, ranked
#   4. SASP / inflammatory ligands specifically, with detection QC
#   5. who signals to CD8, and what CD8 signals out
#
# install once:  devtools::install_github("jinworks/CellChat")
#   (needs: BiocManager::install(c("ComplexHeatmap","BiocNeighbors")))
# Runtime ~10-20 min. Self-contained. Paste whole file into R.
# ============================================================
cat("\n>>> F5 CellChat <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(Matrix)
})
if (!requireNamespace("CellChat", quietly=TRUE))
  stop("CellChat not installed:\n  BiocManager::install(c('ComplexHeatmap','BiocNeighbors'))\n  devtools::install_github('jinworks/CellChat')")
suppressPackageStartupMessages({ library(CellChat); library(patchwork) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F5"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)
MIN_CELLS <- 25          # per cell type per group

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
qc <- m %>% dplyr::group_by(.donor) %>% dplyr::summarise(mGFR=dplyr::first(mGFR), .groups="drop")
m$.grp <- ifelse(qc$mGFR[match(m$.donor, qc$.donor)] >= 50, "HIGH", "LOW")

# ---- coarse but interpretable cell types, CD8 split out ----
m$.ct <- dplyr::case_when(
  m$.sr == "Naive CD8 T cells"                                   ~ "CD8 naive",
  grepl("CD8 T cells", m$.sr)                                    ~ "CD8 memory",
  grepl("CD4 T cells|Th1|Th2|Th17|Follicular", m$.sr)            ~ "CD4 T",
  grepl("regulatory", m$.sr)                                     ~ "Treg",
  grepl("killer", m$.sr)                                         ~ "NK",
  grepl("B cells|Plasmablast", m$.sr)                            ~ "B",
  m$.cell == "Classical monocytes"                               ~ "cMono",
  m$.cell == "Non-classical monocytes"                           ~ "ncMono",
  grepl("dendritic", m$.sr, ignore.case=TRUE)                    ~ "DC",
  TRUE                                                            ~ NA_character_)
cat("\n########## cell types x group ##########\n")
print(table(m$.ct, m$.grp))
ok_ct <- names(which(rowSums(table(m$.ct, m$.grp) >= MIN_CELLS) == 2))
cat(sprintf("\n  types with >=%d cells in BOTH groups: %s\n", MIN_CELLS, paste(ok_ct, collapse=", ")))
use <- !is.na(m$.ct) & m$.ct %in% ok_ct

ex <- tryCatch(GetAssayData(obj, assay="RNA", layer="data"),
               error=function(e) GetAssayData(obj, assay="RNA", slot="data"))

# ============================================================
# 1. build one CellChat object per group
# ============================================================
cat("\n########## 1. building CellChat objects ##########\n")
db <- CellChatDB.human
build <- function(g) {
  i <- which(use & m$.grp == g)
  meta <- data.frame(labels = factor(m$.ct[i]), donor = m$.donor[i],
                     row.names = rownames(m)[i])
  cc <- createCellChat(object = ex[, rownames(meta)], meta = meta, group.by = "labels")
  cc@DB <- db
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean")
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  cat(sprintf("  %s: %d cells, %d types, %d pathways\n",
              g, ncol(cc@data), nlevels(meta$labels), length(cc@netP$pathways)))
  cc
}
cc_hi <- build("HIGH"); cc_lo <- build("LOW")
saveRDS(list(HIGH=cc_hi, LOW=cc_lo), file.path(path.expand(OUT),"F5_cellchat_objects.rds"))

# ============================================================
# 2. global comparison
# ============================================================
cat("\n########## 2. global interaction counts ##########\n")
cco <- mergeCellChat(list(HIGH=cc_hi, LOW=cc_lo), add.names=c("HIGH","LOW"))
n_hi <- sum(cc_hi@net$count); n_lo <- sum(cc_lo@net$count)
w_hi <- sum(cc_hi@net$weight); w_lo <- sum(cc_lo@net$weight)
cat(sprintf("  interactions : HIGH %d | LOW %d  (%+.0f%%)\n", n_hi, n_lo, 100*(n_lo-n_hi)/n_hi))
cat(sprintf("  total strength: HIGH %.3f | LOW %.3f  (%+.0f%%)\n", w_hi, w_lo, 100*(w_lo-w_hi)/w_hi))

# ============================================================
# 3. pathways that differ
# ============================================================
cat("\n########## 3. differential pathways ##########\n")
rk <- tryCatch(rankNet(cco, mode="comparison", stacked=FALSE, do.stat=TRUE, return.data=TRUE),
               error=function(e) NULL)
if (!is.null(rk)) {
  d <- rk$signaling.contribution
  d <- d %>% dplyr::group_by(name) %>%
    dplyr::summarise(HIGH=sum(contribution[group=="HIGH"]),
                     LOW=sum(contribution[group=="LOW"]), .groups="drop") %>%
    dplyr::mutate(delta=LOW-HIGH) %>% dplyr::arrange(dplyr::desc(delta))
  cat("\n  -- strongest in LOW mGFR --\n")
  print(as.data.frame(head(d, 15)), row.names=FALSE)
  cat("\n  -- strongest in HIGH mGFR --\n")
  print(as.data.frame(tail(d, 15)), row.names=FALSE)
  write.csv(d, file.path(path.expand(OUT),"F5_pathway_contribution.csv"), row.names=FALSE)
}
p_hi <- cc_hi@netP$pathways; p_lo <- cc_lo@netP$pathways
cat(sprintf("\n  pathways only in LOW : %s\n", paste(setdiff(p_lo, p_hi), collapse=", ")))
cat(sprintf("  pathways only in HIGH: %s\n", paste(setdiff(p_hi, p_lo), collapse=", ")))
cat("  CAUTION a pathway present in one group only is often a detection artefact;\n")
cat("  check the ligand detection rates in section 4 before interpreting it\n")

# ============================================================
# 4. SASP / inflammatory ligands, with detection QC
# ============================================================
cat("\n########## 4. SASP and inflammatory ligands ##########\n")
LIG <- c("IL6","CXCL8","IL1B","TNF","CCL2","CCL3","CCL4","CCL5","MIF","IFNG",
         "TGFB1","IL15","IL7","CXCL2","CXCL1","IL10","IL18","LTA","LTB")
cat(sprintf("  %-8s %10s %10s %10s %10s %s\n","ligand","pctHIGH","pctLOW","meanHIGH","meanLOW","note"))
lig_tab <- dplyr::bind_rows(lapply(LIG, function(g){
  if (!g %in% rownames(ex)) return(NULL)
  iH <- which(use & m$.grp=="HIGH"); iL <- which(use & m$.grp=="LOW")
  pH <- mean(ex[g, rownames(m)[iH]] > 0); pL <- mean(ex[g, rownames(m)[iL]] > 0)
  mH <- mean(ex[g, rownames(m)[iH]]);     mL <- mean(ex[g, rownames(m)[iL]])
  note <- if (pH < 0.005 || pL < 0.005) "LOW DETECTION - do not interpret" else ""
  cat(sprintf("  %-8s %9.2f%% %9.2f%% %10.4f %10.4f %s\n", g, 100*pH, 100*pL, mH, mL, note))
  data.frame(ligand=g, pct_HIGH=pH, pct_LOW=pL, mean_HIGH=mH, mean_LOW=mL, flag=note)
}))
write.csv(lig_tab, file.path(path.expand(OUT),"F5_ligand_detection.csv"), row.names=FALSE)
cat("  -> pairs built on a ligand detected in <0.5% of cells are unreliable\n")

# ============================================================
# 5. CD8-centred signalling
# ============================================================
cat("\n########## 5. signalling into and out of CD8 ##########\n")
net_df <- function(cc, g) {
  d <- subsetCommunication(cc)
  if (!nrow(d)) return(NULL)
  d$group <- g; d
}
nd <- dplyr::bind_rows(net_df(cc_hi,"HIGH"), net_df(cc_lo,"LOW"))
if (nrow(nd)) {
  cd8 <- grep("^CD8", ok_ct, value=TRUE)
  cat(sprintf("\n  -- top signals RECEIVED by CD8 (%s) --\n", paste(cd8, collapse=", ")))
  inn <- nd %>% dplyr::filter(target %in% cd8) %>%
    dplyr::group_by(group, pathway_name) %>% dplyr::summarise(p=sum(prob), .groups="drop") %>%
    tidyr::pivot_wider(names_from=group, values_from=p, values_fill=0) %>%
    dplyr::mutate(delta=LOW-HIGH) %>% dplyr::arrange(dplyr::desc(delta))
  print(as.data.frame(head(inn, 12)), row.names=FALSE)
  cat("\n  -- top signals SENT by CD8 --\n")
  outt <- nd %>% dplyr::filter(source %in% cd8) %>%
    dplyr::group_by(group, pathway_name) %>% dplyr::summarise(p=sum(prob), .groups="drop") %>%
    tidyr::pivot_wider(names_from=group, values_from=p, values_fill=0) %>%
    dplyr::mutate(delta=LOW-HIGH) %>% dplyr::arrange(dplyr::desc(delta))
  print(as.data.frame(head(outt, 12)), row.names=FALSE)
  write.csv(nd, file.path(path.expand(OUT),"F5_communications_all.csv"), row.names=FALSE)
  write.csv(inn, file.path(path.expand(OUT),"F5_into_CD8.csv"), row.names=FALSE)
  write.csv(outt, file.path(path.expand(OUT),"F5_out_of_CD8.csv"), row.names=FALSE)
}

cat("\n########## caveats to carry into the legend ##########\n")
cat("  - CellChat probabilities are computed on pooled cells per group, so the\n")
cat("    donor is NOT the unit; treat differences as descriptive, not tested\n")
cat("  - any pathway present in only one group must be checked against the\n")
cat("    ligand detection table before it is discussed\n")
cat("\nsaved ->", OUT, "\n")
