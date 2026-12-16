# ============================================================
# F5 — the standard CellChat visualisations, fault-tolerant
#
# CellChat's circlize-based plots (circle, chord, diffInteraction) carry state
# between calls and fail with "replacement has length zero" if that state is
# stale or if par(mfrow) is used around them. Every plot here is therefore
# wrapped in tryCatch, circos state is cleared before each one, and circlize
# plots are written one per page rather than laid out with par().
# The script always finishes and reports which panels succeeded.
#
# Requires F5_cellchat.R output. Self-contained. Paste whole file into R.
# ============================================================
cat("\n>>> F5 standard CellChat plots <<<\n")
suppressPackageStartupMessages({
  library(CellChat); library(patchwork); library(ggplot2); library(dplyr); library(tidyr)
})
F5DIR <- "~/brain/HIAC_v2_output/REBUILD/F5"
OUT <- file.path(path.expand(F5DIR), "panels"); dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

cco <- readRDS(file.path(path.expand(F5DIR),"F5_cellchat_objects.rds"))
obj.list <- list(HIGH=cco$HIGH, LOW=cco$LOW)
cm <- mergeCellChat(obj.list, add.names=names(obj.list))
lv <- levels(obj.list$HIGH@idents)
cat(sprintf("cells: HIGH %d, LOW %d | types: %s\n",
            ncol(obj.list$HIGH@data), ncol(obj.list$LOW@data), paste(lv, collapse=", ")))

STATUS <- list()
clear <- function() try(circlize::circos.clear(), silent=TRUE)
# base-graphics plot -> its own PDF page
try_base <- function(id, file, w, h, expr) {
  clear(); ok <- TRUE
  grDevices::cairo_pdf(file.path(OUT, file), width=w, height=h, onefile=TRUE)
  r <- tryCatch(force(expr), error=function(e){ ok <<- FALSE
    cat(sprintf("  [%s] FAILED: %s\n", id, conditionMessage(e))); NULL })
  dev.off(); clear()
  if (ok) cat(sprintf("  [%s] ok -> %s\n", id, file)) else unlink(file.path(OUT, file))
  STATUS[[id]] <<- ok; invisible(r)
}
# ggplot / ComplexHeatmap -> printed into a PDF
try_gg <- function(id, file, w, h, expr) {
  ok <- TRUE
  p <- tryCatch(force(expr), error=function(e){ ok <<- FALSE
    cat(sprintf("  [%s] FAILED: %s\n", id, conditionMessage(e))); NULL })
  if (ok && !is.null(p)) {
    grDevices::cairo_pdf(file.path(OUT, file), width=w, height=h)
    tryCatch(print(p), error=function(e){ ok <<- FALSE
      cat(sprintf("  [%s] print FAILED: %s\n", id, conditionMessage(e))) })
    dev.off()
  }
  if (ok) cat(sprintf("  [%s] ok -> %s\n", id, file))
  STATUS[[id]] <<- ok; invisible(NULL)
}

# ============================================================
# 1. differential interactions
# ============================================================
cat("\n[1] differential interactions\n")
try_base("01a diff circle count", "01a_diff_circle_count.pdf", 5.5, 5.5,
         netVisual_diffInteraction(cm, weight.scale=TRUE))
try_base("01b diff circle weight", "01b_diff_circle_weight.pdf", 5.5, 5.5,
         netVisual_diffInteraction(cm, weight.scale=TRUE, measure="weight"))
try_gg("02a diff heatmap count", "02a_diff_heatmap_count.pdf", 5, 4.2,
       netVisual_heatmap(cm))
try_gg("02b diff heatmap weight", "02b_diff_heatmap_weight.pdf", 5, 4.2,
       netVisual_heatmap(cm, measure="weight"))

wm <- max(sapply(obj.list, function(x) max(x@net$count)))
for (g in names(obj.list))
  try_base(paste("03 circle", g), sprintf("03_circle_%s.pdf", g), 5.5, 5.5,
           netVisual_circle(obj.list[[g]]@net$count, weight.scale=TRUE,
                            label.edge=FALSE, edge.weight.max=wm))

# ============================================================
# 2. information flow
# ============================================================
cat("\n[2] information flow\n")
try_gg("04a flow relative", "04a_flow_relative.pdf", 4.5, 6,
       rankNet(cm, mode="comparison", stacked=TRUE,  do.stat=TRUE))
try_gg("04b flow absolute", "04b_flow_absolute.pdf", 4.5, 6,
       rankNet(cm, mode="comparison", stacked=FALSE, do.stat=TRUE))

# ============================================================
# 3. signalling role
# ============================================================
cat("\n[3] signalling role\n")
nl <- sapply(obj.list, function(x) rowSums(x@net$count) + colSums(x@net$count) - diag(x@net$count))
wr <- c(min(nl), max(nl))
for (g in names(obj.list))
  try_gg(paste("05 role", g), sprintf("05_role_%s.pdf", g), 4.2, 4,
         netAnalysis_signalingRole_scatter(obj.list[[g]], title=g, weight.MinMax=wr))

role <- dplyr::bind_rows(lapply(names(obj.list), function(g){
  x <- obj.list[[g]]
  data.frame(cell=rownames(x@net$weight), group=g,
             outgoing=rowSums(x@net$weight), incoming=colSums(x@net$weight)) }))
rw <- role %>% tidyr::pivot_wider(names_from=group, values_from=c(outgoing, incoming)) %>%
  dplyr::mutate(d_out = outgoing_LOW - outgoing_HIGH,
                d_in  = incoming_LOW - incoming_HIGH) %>%
  dplyr::arrange(d_out)
cat("\n  change in signalling strength, LOW minus HIGH:\n")
print(as.data.frame(rw %>% dplyr::mutate(dplyr::across(where(is.numeric), ~round(.,3)))), row.names=FALSE)
write.csv(rw, file.path(OUT,"05b_role_change.csv"), row.names=FALSE)

# ============================================================
# 4. signalling pattern heat maps
# ============================================================
cat("\n[4] pattern heat maps\n")
allp <- union(obj.list$HIGH@netP$pathways, obj.list$LOW@netP$pathways)
for (dirn in c("outgoing","incoming")) for (g in names(obj.list))
  try_gg(sprintf("06 %s %s", dirn, g), sprintf("06_%s_%s.pdf", dirn, g), 4.5, 7,
         netAnalysis_signalingRole_heatmap(obj.list[[g]], pattern=dirn,
                                           signaling=allp, title=g, width=5, height=8))

# ============================================================
# 5. ligand-receptor bubble plots
# ============================================================
cat("\n[5] L-R bubble plots\n")
cd8 <- grep("^CD8", lv)
if (length(cd8)) {
  try_gg("07 bubble CD8 out", "07_bubble_CD8_out.pdf", 6.5, 8,
         netVisual_bubble(cm, sources.use=cd8, targets.use=seq_along(lv),
                          comparison=c(1,2), angle.x=45, remove.isolate=TRUE))
  try_gg("08 bubble CD8 in", "08_bubble_CD8_in.pdf", 6.5, 8,
         netVisual_bubble(cm, sources.use=seq_along(lv), targets.use=cd8,
                          comparison=c(1,2), angle.x=45, remove.isolate=TRUE))
}

# ============================================================
# 6. MIF pathway in detail
# ============================================================
cat("\n[6] MIF pathway\n")
has_mif <- all(sapply(obj.list, function(x) "MIF" %in% x@netP$pathways))
if (has_mif) {
  for (g in names(obj.list))
    try_gg(paste("09 MIF contribution", g), sprintf("09_MIF_contribution_%s.pdf", g), 4.5, 2.6,
           netAnalysis_contribution(obj.list[[g]], signaling="MIF") + ggtitle(paste("MIF -", g)))
  ew <- max(sapply(obj.list, function(x) max(x@netP$prob[,,"MIF"])))
  for (g in names(obj.list)) {
    try_base(paste("10 MIF chord", g), sprintf("10_MIF_chord_%s.pdf", g), 5.5, 5.5,
             netVisual_aggregate(obj.list[[g]], signaling="MIF", layout="chord",
                                 edge.weight.max=ew, signaling.name=paste("MIF -", g)))
    try_base(paste("11 MIF circle", g), sprintf("11_MIF_circle_%s.pdf", g), 5.5, 5.5,
             netVisual_aggregate(obj.list[[g]], signaling="MIF", layout="circle",
                                 edge.weight.max=ew, signaling.name=paste("MIF -", g)))
    try_base(paste("12 MIF centrality", g), sprintf("12_MIF_centrality_%s.pdf", g), 6, 2.6,
             netAnalysis_signalingRole_network(obj.list[[g]], signaling="MIF",
                                               width=8, height=2.5, font.size=9))
  }
} else cat("  MIF absent in one group; skipped\n")

# ============================================================
# 7. the biggest lost pathway, for contrast
# ============================================================
pf <- file.path(path.expand(F5DIR),"F5_pathway_contribution.csv")
if (file.exists(pf)) {
  d <- read.csv(pf, stringsAsFactors=FALSE)
  lost <- d$name[which.min(d$delta)]
  cat(sprintf("\n[7] biggest lost pathway: %s\n", lost))
  if (all(sapply(obj.list, function(x) lost %in% x@netP$pathways))) {
    ew <- max(sapply(obj.list, function(x) max(x@netP$prob[,,lost])))
    for (g in names(obj.list))
      try_base(sprintf("13 %s chord %s", lost, g), sprintf("13_%s_chord_%s.pdf", lost, g), 5.5, 5.5,
               netVisual_aggregate(obj.list[[g]], signaling=lost, layout="chord",
                                   edge.weight.max=ew, signaling.name=paste(lost, "-", g)))
  } else cat("   present in only one group; skipped\n")
}

# ============================================================
cat("\n########## summary ##########\n")
s <- unlist(STATUS)
cat(sprintf("  panels attempted: %d | succeeded: %d | failed: %d\n",
            length(s), sum(s), sum(!s)))
if (any(!s)) cat("  failed:", paste(names(s)[!s], collapse=" | "), "\n")
cat("\n  files in", OUT, ":\n"); print(list.files(OUT))
