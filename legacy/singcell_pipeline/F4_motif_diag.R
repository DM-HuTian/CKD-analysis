# ============================================================
# F4 diagnostic — why did the motif name -> id matching return nothing?
# Prints the actual naming convention in this object so we can fix the map.
# Paste whole block into R (aobj already in memory).
# ============================================================
suppressPackageStartupMessages({ library(Signac); library(Seurat) })

cv <- GetAssayData(aobj, assay="chromvar", layer="data")
cat("chromvar rownames, first 12:\n  ", paste(head(rownames(cv),12), collapse=" | "), "\n")
cat("chromvar dims:", paste(dim(cv), collapse=" x "), "\n\n")

mo <- Signac::Motifs(aobj[["ATAC"]])
cat("Motifs slot class:", class(mo)[1], "\n")
mn <- mo@motif.names
cat("motif.names length:", length(mn), " | is list:", is.list(mn), "\n")
cat("first 8 entries (name = value):\n")
for (i in 1:min(8,length(mn))) cat(sprintf("   %-14s -> %s\n", names(mn)[i], mn[[i]]))

cat("\noverlap between chromvar rownames and motif.names names:",
    length(intersect(rownames(cv), names(mn))), "\n")
cat("overlap between chromvar rownames and motif.names VALUES:",
    length(intersect(rownames(cv), toupper(unlist(mn)))), "\n")

TFQ <- c("TCF7","LEF1","TBX21","EOMES","PRDM1","RUNX3","KLF2","FOXO1","BATF","ZEB1")
allnm <- toupper(unlist(mn))
cat("\nsearching for our TFs among motif NAMES:\n")
for (t in TFQ) {
  hits <- unique(c(grep(paste0("^",t,"$"), allnm, value=TRUE),
                   grep(t, allnm, value=TRUE)))
  cat(sprintf("  %-8s %s\n", t, ifelse(length(hits), paste(head(hits,4), collapse=", "), "not found")))
}
cat("\nsearching for our TFs among chromvar ROWNAMES directly:\n")
rn <- toupper(rownames(cv))
for (t in TFQ) {
  hits <- grep(t, rn, value=TRUE)
  cat(sprintf("  %-8s %s\n", t, ifelse(length(hits), paste(head(hits,4), collapse=", "), "not found")))
}
