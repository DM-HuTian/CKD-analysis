# ============================================================
# F3 ENRICHMENT — GO over-representation + GSEA, without clusterProfiler
#
# clusterProfiler pulls ggtree/enrichplot, which fail to build against the
# installed ggplot2. Neither is needed: GO over-representation is a
# hypergeometric test, and GSEA is fgsea. Both use msigdbr gene sets, so the
# result is identical in substance and has no fragile dependencies.
#
# Reads the DEG table from F3_standard.R.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(dplyr); library(msigdbr); library(fgsea) })
STD <- "~/brain/HIAC_v2_output/REBUILD/F3_standard"
deg <- read.csv(file.path(path.expand(STD),"A_CD8_DEG_DESeq2.csv"), stringsAsFactors=FALSE)
deg <- deg[!is.na(deg$pvalue) & !is.na(deg$log2FoldChange), ]
cat(sprintf("DEG table: %d genes | P<0.01: %d\n", nrow(deg), sum(deg$pvalue<0.01)))

# ---------- gene set collections ----------
gs <- function(coll, sub=NULL) {
  d <- if (is.null(sub)) msigdbr(species="Homo sapiens", collection=coll)
       else msigdbr(species="Homo sapiens", collection=coll, subcollection=sub)
  split(d$gene_symbol, d$gs_name)
}
GO   <- gs("C5","GO:BP")
HALL <- gs("H")
CGP  <- gs("C2","CGP")
CGP  <- CGP[grepl("SAUL_SEN_MAYO|AGING|SENESCEN|FRIDMAN", names(CGP), ignore.case=TRUE)]
REAC <- gs("C2","CP:REACTOME")
cat(sprintf("gene sets: GO:BP %d | Hallmark %d | aging-CGP %d | Reactome %d\n",
            length(GO), length(HALL), length(CGP), length(REAC)))

# ============================================================
# 1. GO over-representation (hypergeometric), up and down separately
# ============================================================
univ <- deg$gene
ora <- function(sig, sets, tag, minK=10, maxK=500, topn=15) {
  sig <- intersect(sig, univ)
  if (length(sig) < 8) { cat(sprintf("\n-- %s: only %d genes, skipped\n", tag, length(sig))); return(NULL) }
  res <- lapply(names(sets), function(nm){
    S <- intersect(sets[[nm]], univ); K <- length(S)
    if (K < minK || K > maxK) return(NULL)
    k <- length(intersect(S, sig))
    if (k < 3) return(NULL)
    data.frame(term=nm, K=K, k=k,
               expected=round(K*length(sig)/length(univ),2),
               fold=round((k/length(sig))/(K/length(univ)),2),
               P=phyper(k-1, length(sig), length(univ)-length(sig), K, lower.tail=FALSE),
               genes=paste(intersect(S,sig), collapse=";"))
  }) %>% dplyr::bind_rows()
  if (!nrow(res)) { cat(sprintf("\n-- %s: nothing testable\n", tag)); return(NULL) }
  res$padj <- p.adjust(res$P, "BH")
  res <- res %>% dplyr::arrange(P)
  cat(sprintf("\n-- %s (n = %d genes; %d terms tested, %d at padj<0.1) --\n",
              tag, length(sig), nrow(res), sum(res$padj<0.1)))
  print(head(res %>% dplyr::select(term,k,K,fold,P,padj), topn), row.names=FALSE)
  res
}
up <- deg$gene[deg$pvalue<0.01 & deg$log2FoldChange>0]
dn <- deg$gene[deg$pvalue<0.01 & deg$log2FoldChange<0]
cat(sprintf("\n########## 1. GO over-representation ##########\n  %d up in LOW mGFR, %d down\n",
            length(up), length(dn)))
go_up <- ora(up, GO, "GO:BP — UP in LOW mGFR")
go_dn <- ora(dn, GO, "GO:BP — DOWN in LOW mGFR")
hl_up <- ora(up, HALL, "Hallmark — UP in LOW mGFR", minK=10, maxK=800, topn=10)
for (nm in c("go_up","go_dn","hl_up")) {
  r <- get(nm); if (!is.null(r))
    write.csv(r, file.path(path.expand(STD), sprintf("B_ORA_%s.csv", nm)), row.names=FALSE)
}

# ============================================================
# 2. GSEA on the full ranked list
# ============================================================
cat("\n########## 2. GSEA (fgsea) ##########\n")
rk <- deg$log2FoldChange; names(rk) <- deg$gene
rk <- rk[is.finite(rk)]; rk <- sort(rk, decreasing=TRUE)
sets <- c(HALL, CGP, REAC[sapply(REAC,length)>=15], GO[sapply(GO,length)>=25])
sets <- sets[sapply(sets, function(s) length(intersect(s, names(rk))) >= 10)]
cat(sprintf("  ranked genes: %d | sets tested: %d\n", length(rk), length(sets)))
set.seed(1)
fg <- fgsea(sets, rk, minSize=10, maxSize=500, nPermSimple=20000, eps=0)
fg <- fg %>% dplyr::arrange(pval)
cat("\n  -- top 25 by P (positive NES = enriched in LOW mGFR) --\n")
print(head(as.data.frame(fg[, c("pathway","NES","pval","padj","size")]), 25), row.names=FALSE)

cat(sprintf("\n  padj < 0.05: %d sets | padj < 0.25: %d sets\n",
            sum(fg$padj<0.05, na.rm=TRUE), sum(fg$padj<0.25, na.rm=TRUE)))

cat("\n  -- aging / senescence sets specifically --\n")
ag <- fg[grepl("SEN_MAYO|SENESCEN|AGING|INFLAMMATORY|STRESS|UNFOLDED|UV_RESPONSE|TNFA|P53",
               fg$pathway, ignore.case=TRUE), ]
print(head(as.data.frame(ag[, c("pathway","NES","pval","padj","size")]), 20), row.names=FALSE)

fgo <- fg; fgo$leadingEdge <- sapply(fgo$leadingEdge, paste, collapse=";")
write.csv(fgo, file.path(path.expand(STD),"C_GSEA_fgsea.csv"), row.names=FALSE)
cat("\nsaved ->", STD, "\n")
