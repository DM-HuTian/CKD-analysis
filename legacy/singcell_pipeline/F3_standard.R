# ============================================================
# F3 STANDARD ANALYSIS — field-standard pipeline, not a stress test
#
#   A. pseudobulk DEG in CD8 T (HIGH vs LOW, donor-level, DESeq2)
#   B. GO / KEGG enrichment of the DEGs
#   C. GSEA on the ranked gene list (Hallmark + aging/senescence sets)
#   D. AGING LOCALISATION: senescence/aging module scores across every
#      major compartment -> which cell type is the most aged?
#   E. aging score ~ mGFR, donor level, per compartment
#
# Gene sets are pulled from MSigDB (SAUL_SEN_MAYO = SenMayo, GO aging,
# Hallmark) plus the Aging Atlas T-cell arms. Batch caveats go to
# Supplementary and the Limitations, they do not veto the main analysis.
#
# install once if needed:
#   BiocManager::install(c("DESeq2","clusterProfiler","org.Hs.eg.db","fgsea"))
#   install.packages("msigdbr")
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(Matrix); library(tidyr)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3_standard"
dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
cnt <- tryCatch(GetAssayData(obj,assay="RNA",layer="counts"),
                error=function(e) GetAssayData(obj,assay="RNA",slot="counts"))
ex  <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"),
                error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), age=dplyr::first(age),
                   sex=dplyr::first(sex), .groups="drop")
qc$group <- factor(ifelse(qc$mGFR >= 50, "HIGH", "LOW"), levels=c("HIGH","LOW"))
cat("donors:", nrow(qc), "| HIGH", sum(qc$group=="HIGH"), "| LOW", sum(qc$group=="LOW"), "\n")

COMP <- list(
  `CD8 T`     = grepl("CD8 T cells", m$.sr),
  `CD4 T`     = grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular", m$.sr),
  `NK`        = grepl("killer", m$.sr),
  `B`         = grepl("B cells|Plasmablast", m$.sr),
  `Monocytes` = m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
  `DC`        = grepl("dendritic", m$.sr, ignore.case=TRUE))

# ============================================================
# A. pseudobulk DEG in CD8 T — donor is the unit
# ============================================================
cat("\n########## A. pseudobulk DEG, CD8 T (HIGH vs LOW) ##########\n")
cd8 <- rownames(m)[COMP[["CD8 T"]]]; d8 <- m$.donor[match(cd8, rownames(m))]
ds  <- sort(unique(d8)); ds <- ds[sapply(ds, function(d) sum(d8==d) >= 20)]
pb  <- sapply(ds, function(d) Matrix::rowSums(cnt[, cd8[d8==d], drop=FALSE]))
pb  <- pb[Matrix::rowSums(pb > 0) >= length(ds)*0.5, ]      # expressed in >=half the donors
cat(sprintf("  pseudobulk matrix: %d genes x %d donors\n", nrow(pb), ncol(pb)))
coldata <- data.frame(row.names=ds,
                      group=qc$group[match(ds, qc$.donor)],
                      age=qc$age[match(ds, qc$.donor)],
                      sex=factor(qc$sex[match(ds, qc$.donor)]))
print(table(coldata$group))

deg <- NULL
if (requireNamespace("DESeq2", quietly=TRUE)) {
  suppressPackageStartupMessages(library(DESeq2))
  dds <- DESeqDataSetFromMatrix(round(pb), colData=coldata, design=~group)
  dds <- DESeq(dds, quiet=TRUE)
  res <- results(dds, contrast=c("group","LOW","HIGH"))      # LOW vs HIGH
  deg <- as.data.frame(res) %>% dplyr::mutate(gene=rownames(res)) %>%
    dplyr::arrange(pvalue)
  cat(sprintf("  DESeq2: padj<0.05 = %d | padj<0.1 = %d | p<0.01 = %d\n",
              sum(deg$padj<0.05, na.rm=TRUE), sum(deg$padj<0.1, na.rm=TRUE),
              sum(deg$pvalue<0.01, na.rm=TRUE)))
  cat("\n  top 25 by P (positive log2FC = higher in LOW mGFR):\n")
  print(head(deg %>% dplyr::select(gene, baseMean, log2FoldChange, pvalue, padj), 25), row.names=FALSE)
  write.csv(deg, file.path(path.expand(OUT),"A_CD8_DEG_DESeq2.csv"), row.names=FALSE)
} else {
  cat("  DESeq2 not installed -> BiocManager::install('DESeq2')\n")
}

# ============================================================
# B/C. enrichment and GSEA
# ============================================================
cat("\n########## B/C. enrichment + GSEA ##########\n")
have_cp <- requireNamespace("clusterProfiler", quietly=TRUE) &&
           requireNamespace("org.Hs.eg.db", quietly=TRUE)
if (!is.null(deg) && have_cp) {
  suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })
  up <- deg$gene[!is.na(deg$pvalue) & deg$pvalue<0.01 & deg$log2FoldChange>0]
  dn <- deg$gene[!is.na(deg$pvalue) & deg$pvalue<0.01 & deg$log2FoldChange<0]
  cat(sprintf("  genes for enrichment: %d up in LOW, %d down in LOW\n", length(up), length(dn)))
  for (nm in c("up","dn")) {
    g <- get(nm); if (length(g) < 10) { cat("  ", nm, ": too few\n"); next }
    e <- tryCatch(enrichGO(g, OrgDb=org.Hs.eg.db, keyType="SYMBOL", ont="BP",
                           universe=deg$gene, pvalueCutoff=0.05, qvalueCutoff=0.2),
                  error=function(e) NULL)
    if (!is.null(e) && nrow(as.data.frame(e))) {
      cat(sprintf("\n  -- GO:BP enriched, %s in LOW mGFR (top 12) --\n", nm))
      print(head(as.data.frame(e)[,c("Description","GeneRatio","pvalue","p.adjust")], 12), row.names=FALSE)
      write.csv(as.data.frame(e), file.path(path.expand(OUT), sprintf("B_GO_%s.csv", nm)), row.names=FALSE)
    } else cat("  ", nm, ": no GO term passed\n")
  }
  # GSEA on the full ranked list
  if (requireNamespace("msigdbr", quietly=TRUE) && requireNamespace("fgsea", quietly=TRUE)) {
    suppressPackageStartupMessages({ library(msigdbr); library(fgsea) })
    rk <- deg$log2FoldChange; names(rk) <- deg$gene
    rk <- rk[!is.na(rk)]; rk <- sort(rk, decreasing=TRUE)
    hm <- msigdbr(species="Homo sapiens", collection="H")
    cg <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CGP")
    cg <- cg[grepl("SAUL_SEN_MAYO|AGING|SENESCEN", cg$gs_name, ignore.case=TRUE), ]
    sets <- c(split(hm$gene_symbol, hm$gs_name), split(cg$gene_symbol, cg$gs_name))
    sets <- sets[sapply(sets, length) >= 10]
    set.seed(1)
    fg <- fgsea(sets, rk, minSize=10, maxSize=500, nPermSimple=10000)
    fg <- fg %>% dplyr::arrange(pval)
    cat("\n  -- GSEA top 20 (positive NES = enriched in LOW mGFR) --\n")
    print(head(as.data.frame(fg[, c("pathway","NES","pval","padj","size")]), 20), row.names=FALSE)
    fwrite_ok <- tryCatch({ fg$leadingEdge <- sapply(fg$leadingEdge, paste, collapse=";")
      write.csv(fg, file.path(path.expand(OUT),"C_GSEA.csv"), row.names=FALSE); TRUE},
      error=function(e) FALSE)
  } else cat("  msigdbr/fgsea missing -> install.packages(c('msigdbr','fgsea'))\n")
} else if (is.null(deg)) cat("  (needs DESeq2 result)\n") else
  cat("  clusterProfiler/org.Hs.eg.db missing\n")

# ============================================================
# D. AGING LOCALISATION — which compartment is the most aged?
# ============================================================
cat("\n########## D. aging localisation across compartments ##########\n")
AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
AGING_UP <- c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
              "TBX21","S100A4","GNLY","CTSW","CST7")
SETS <- list(`Aging Atlas: naive/stemness loss`=AGING_DN,
             `Aging Atlas: effector gain`=AGING_UP)
if (requireNamespace("msigdbr", quietly=TRUE)) {
  suppressPackageStartupMessages(library(msigdbr))
  cg <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CGP")
  sm <- unique(cg$gene_symbol[cg$gs_name=="SAUL_SEN_MAYO"])
  if (length(sm)) SETS[["SenMayo (senescence)"]] <- sm
  go <- msigdbr(species="Homo sapiens", collection="C5", subcollection="GO:BP")
  for (t in c("GOBP_CELL_AGING","GOBP_CELLULAR_SENESCENCE")) {
    g <- unique(go$gene_symbol[go$gs_name==t]); if (length(g)>=10) SETS[[t]] <- g
  }
}
cat("  gene sets scored:", paste(names(SETS), collapse=" | "), "\n")

# AddModuleScore per set, then donor x compartment means
for (i in seq_along(SETS)) {
  g <- intersect(SETS[[i]], rownames(obj))
  if (length(g) < 5) next
  obj <- AddModuleScore(obj, features=list(g), name=paste0(".score", i), seed=1)
}
sc_cols <- grep("^\\.score", colnames(obj@meta.data), value=TRUE)
names(sc_cols) <- names(SETS)[seq_along(sc_cols)]

res_tab <- list()
for (sn in names(sc_cols)) {
  v <- obj@meta.data[[sc_cols[[sn]]]]
  cat(sprintf("\n  -- %s --\n", sn))
  cat(sprintf("    %-11s %8s %8s %8s | %8s %8s\n","compartment","HIGH","LOW","P(t)","rho_mGFR","P"))
  for (cp in names(COMP)) {
    idx <- which(COMP[[cp]]); if (length(idx) < 100) next
    dd <- m$.donor[idx]; dl <- sort(unique(dd))
    dl <- dl[sapply(dl, function(d) sum(dd==d) >= 20)]
    if (length(dl) < 6) next
    s  <- sapply(dl, function(d) mean(v[idx[dd==d]], na.rm=TRUE))
    gp <- qc$group[match(dl, qc$.donor)]; mgx <- qc$mGFR[match(dl, qc$.donor)]
    tt <- tryCatch(t.test(s[gp=="HIGH"], s[gp=="LOW"])$p.value, error=function(e) NA)
    ct <- suppressWarnings(cor.test(mgx, s, method="spearman", exact=FALSE))
    cat(sprintf("    %-11s %+8.3f %+8.3f %8.3f | %+8.2f %8.3f\n", cp,
                mean(s[gp=="HIGH"]), mean(s[gp=="LOW"]), tt, ct$estimate, ct$p.value))
    res_tab[[length(res_tab)+1]] <- data.frame(set=sn, compartment=cp,
      HIGH=mean(s[gp=="HIGH"]), LOW=mean(s[gp=="LOW"]), t_P=tt,
      rho=as.numeric(ct$estimate), rho_P=ct$p.value, n_donors=length(dl))
  }
}
agg <- dplyr::bind_rows(res_tab)
write.csv(agg, file.path(path.expand(OUT),"D_aging_scores_by_compartment.csv"), row.names=FALSE)
cat("\n  -> the compartment with the largest HIGH-LOW gap and strongest rho is\n")
cat("     where kidney-associated immune aging localises.\n")

# ============================================================
# E. summary of the aging localisation
# ============================================================
cat("\n########## E. localisation summary ##########\n")
for (sn in unique(agg$set)) {
  a <- agg[agg$set==sn, ]
  a$gap <- a$LOW - a$HIGH
  a <- a[order(-abs(a$gap)), ]
  cat(sprintf("  %-34s strongest: %-10s gap %+0.3f, rho %+0.2f (P=%.3f)\n",
              substr(sn,1,34), a$compartment[1], a$gap[1], a$rho[1], a$rho_P[1]))
}
cat("\nsaved ->", OUT, "\n")
