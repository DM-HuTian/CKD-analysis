# 10_cellchat.R - Cell-cell communication (CellChat), low vs high mGFR (Fig. 3g-i; Supplementary Table 8; Supplementary Fig. 7).
# As in v9 (F5_cellchat.R): one CellChat object per group on the log-normalized RNA data; 9 cell types (naive
# and memory CD8, CD4 T, Treg, NK, B and DC from the SingleR labels, classical and non-classical monocytes from
# final_celltype); types with >= 25 cells in both groups; CellChatDB.human; triMean; communications in >= 10 cells.
# Pathway flow and its paired Wilcoxon P from rankNet; signalling roles = row and column sums of net$weight.
# Pathway names and membership depend on the CellChatDB version (v9 and CellChat 2.2.0 differ; see docs).
# Cells are pooled per group, so the donor is not the unit: differences are descriptive.
# Panels: Fig. 3g (pathway flow), 3h (signalling roles), 3i (MIF signalling); Supplementary Fig. 7 (ligand detection).
# In : processed/scrna/4_annotate/scrna_annotated.rds
# Out: processed/scrna/10_cellchat/cellchat_objects.rds;
#      results/scrna/10_cellchat/{totals, pathway_flow, roles, mif_roles, ligand_detection, communications}.csv;
#      results/panels/{Fig3g, Fig3h, Fig3i, FigS7a}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); cp <- cfg$params$cellchat
d <- hiac_step(cfg, "10_cellchat"); rf <- function(f) file.path(d[["res"]], f)
LIGANDS <- c("IL6", "CXCL8", "IL1B", "TNF", "CCL2", "CCL3", "CCL4", "CCL5", "MIF", "IFNG", "TGFB1", "IL15", "IL7", "CXCL2",
             "CXCL1", "IL10", "IL18", "LTA", "LTB", "CD74", "CXCR4", "CD44")   # v9 ligands plus the MIF receptors

if (!panels_only()) {
  suppressPackageStartupMessages({ library(SeuratObject); library(Matrix); library(CellChat) })
  obj <- readRDS(file.path(hiac_out(cfg, "processed", "scrna"), "4_annotate", "scrna_annotated.rds"))
  md <- obj@meta.data; ex <- LayerData(obj, assay = "RNA", layer = "data"); rm(obj); invisible(gc())
  md$cc_type <- cellchat_type(md$singleR_label, md$final_celltype)
  tab <- table(md$cc_type, md$group); print(tab)
  ok <- rownames(tab)[rowSums(tab >= cp$min_cells_per_group) == 2]
  use <- md$cc_type %in% ok

  build <- function(g) {
    i <- which(use & md$group == g)
    meta <- data.frame(labels = factor(md$cc_type[i]), donor = md$donor[i], row.names = rownames(md)[i])
    cc <- createCellChat(object = ex[, rownames(meta)], meta = meta, group.by = "labels")
    cc@DB <- get(cp$database)
    cc <- identifyOverExpressedInteractions(identifyOverExpressedGenes(subsetData(cc)))
    cc <- filterCommunication(computeCommunProb(cc, type = cp$method), min.cells = cp$min_cells_filter)
    netAnalysis_computeCentrality(aggregateNet(computeCommunProbPathway(cc)), slot.name = "netP")
  }
  ccs <- list(HIGH = build("HIGH"), LOW = build("LOW"))
  saveRDS(ccs, file.path(d[["proc"]], "cellchat_objects.rds"))

  # Totals, pathway flow, signalling roles, MIF roles, all communications
  write.csv(data.frame(group = names(ccs), interactions = sapply(ccs, function(x) sum(x@net$count)),
                       strength = sapply(ccs, function(x) sum(x@net$weight))), rf("totals.csv"), row.names = FALSE)
  rk <- rankNet(mergeCellChat(ccs, add.names = names(ccs)), mode = "comparison", stacked = FALSE, do.stat = TRUE,
                return.data = TRUE)$signaling.contribution
  fl <- do.call(rbind, lapply(split(rk, as.character(rk$name)), function(x) data.frame(pathway = as.character(x$name[1]),
          HIGH = sum(x$contribution[x$group == "HIGH"]), LOW = sum(x$contribution[x$group == "LOW"]),
          P = if (is.null(x$pvalues)) NA else x$pvalues[1])))
  fl$delta <- fl$LOW - fl$HIGH; fl <- fl[order(-fl$delta), ]
  write.csv(fl, rf("pathway_flow.csv"), row.names = FALSE)
  role <- do.call(rbind, lapply(names(ccs), function(g) { w <- ccs[[g]]@net$weight
    data.frame(cell = rownames(w), group = g, outgoing = rowSums(w), incoming = colSums(w)) }))
  write.csv(role, rf("roles.csv"), row.names = FALSE)
  mif <- do.call(rbind, lapply(names(ccs), function(g) { p <- ccs[[g]]@netP$prob
    if (!"MIF" %in% dimnames(p)[[3]]) return(NULL); m <- p[, , "MIF"]
    data.frame(cell = rownames(m), group = g, sent = rowSums(m), received = colSums(m)) }))
  write.csv(mif, rf("mif_roles.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(names(ccs), function(g) cbind(group = g, subsetCommunication(ccs[[g]])))),
            gzfile(rf("communications.csv.gz")), row.names = FALSE)

  # Ligand and receptor detection in the cells used (a pair built on a gene detected in < 0.5% of cells is unreliable)
  genes <- intersect(LIGANDS, rownames(ex))
  det <- do.call(rbind, lapply(c("HIGH", "LOW"), function(g) { x <- ex[genes, use & md$group == g, drop = FALSE]
    data.frame(gene = genes, group = g, pct = rowMeans(x > 0), mean = rowMeans(x)) }))
  write.csv(det, rf("ligand_detection.csv"), row.names = FALSE)

  # Check against v9 (reference/v9_outputs), if present
  v9d <- hiac_path(cfg, "inputs", "v9_outputs"); tot <- read.csv(rf("totals.csv"))
  cat(sprintf("\nInteractions %+.0f%%, strength %+.0f%% (v9: -24%%, -19%%)\n",
              100 * (tot$interactions[2] / tot$interactions[1] - 1), 100 * (tot$strength[2] / tot$strength[1] - 1)))
  if (file.exists(file.path(v9d, "SourceData_Fig3g_CellChat_flow.csv"))) {
    v9 <- read.csv(file.path(v9d, "SourceData_Fig3g_CellChat_flow.csv")); m <- merge(fl, v9, by = "pathway", suffixes = c("", "_v9"))
    cat(sprintf("Pathway flow vs v9: %d here, %d in v9, %d shared; max |delta difference| %.3g\n",
                nrow(fl), nrow(v9), nrow(m), max(abs(m$delta - m$delta_v9))))
    print(m[order(-m$delta), c("pathway", "delta", "delta_v9", "P")], row.names = FALSE, digits = 3)
    cat("Only here:", setdiff(fl$pathway, v9$pathway), "| only in v9:", setdiff(v9$pathway, fl$pathway), "\n")
  }
  if (file.exists(file.path(v9d, "SourceData_Fig3h_CellChat_roles.csv"))) {
    v9 <- read.csv(file.path(v9d, "SourceData_Fig3h_CellChat_roles.csv"))
    v9$cell[v9$cell == "CD8 memory"] <- "Memory CD8"; v9$cell[v9$cell == "CD8 naive"] <- "Naive CD8"
    r <- reshape(role, idvar = "cell", timevar = "group", direction = "wide"); m <- merge(r, v9, by = "cell")
    cat("\nSignalling roles, change LOW - HIGH (v9 in brackets):\n")
    print(data.frame(cell = m$cell, d_out = sprintf("%+.3f [%+.3f]", m$outgoing.LOW - m$outgoing.HIGH, m$d_out),
                     d_in = sprintf("%+.3f [%+.3f]", m$incoming.LOW - m$incoming.HIGH, m$d_in)), row.names = FALSE)
  }
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
fl <- read.csv(rf("pathway_flow.csv")); tot <- read.csv(rf("totals.csv"))
role <- read.csv(rf("roles.csv")); mif <- read.csv(rf("mif_roles.csv")); det <- read.csv(rf("ligand_detection.csv"))
COL_DIR <- c("Up in LOW" = "#E64B35", "Down in LOW" = "#4DBBD5")

# Fig. 3g  Information flow per pathway, LOW - HIGH: the 15 pathways with the largest total flow (as in v9)
g <- head(fl[order(-(fl$HIGH + fl$LOW)), ], 15); g <- g[order(-g$delta), ]
g$pathway <- factor(g$pathway, rev(g$pathway)); g$dir <- ifelse(g$delta > 0, "Up in LOW", "Down in LOW")
hl <- which(levels(g$pathway) == "MIF")
p3g <- ggplot(g, aes(delta, pathway, fill = dir)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = hl - .5, ymax = hl + .5, fill = "#FBE3DC") +
  geom_col(width = .7) + geom_vline(xintercept = 0, linewidth = .3) +
  geom_text(data = g[g$pathway == "MIF", ], aes(label = sprintf("%+.2f", delta)), hjust = -.15, size = 1.9, fontface = "bold") +
  scale_fill_manual(values = COL_DIR, guide = "none") + scale_x_continuous(expand = expansion(mult = c(.05, .3))) +
  labs(x = "Δ flow (LOW - HIGH)", y = NULL,
       subtitle = sprintf("Interactions %+.0f%%\nStrength %+.0f%%", 100 * (tot$interactions[2] / tot$interactions[1] - 1),
                          100 * (tot$strength[2] / tot$strength[1] - 1)))
save_panel(cfg, p3g, "Fig3g", 60, 70, fl)

# Fig. 3h  Change in outgoing and incoming signalling strength per cell type (CD8 T cells in red)
rw <- reshape(role, idvar = "cell", timevar = "group", direction = "wide")
rw$d_out <- rw$outgoing.LOW - rw$outgoing.HIGH; rw$d_in <- rw$incoming.LOW - rw$incoming.HIGH; rw$cd8 <- grepl("CD8", rw$cell)
p3h <- ggplot(rw, aes(d_out, d_in, colour = cd8)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = .3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = .3) + geom_point(size = 2) +
  geom_text_repel(aes(label = cell), size = 1.9, segment.size = .2, min.segment.length = 0, seed = 1) +
  scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey55"), guide = "none") +
  labs(x = "Δ outgoing strength", y = "Δ incoming strength")
save_panel(cfg, p3h, "Fig3h", 62, 62, rw)

# Fig. 3i  Change in MIF signalling sent and received per cell type
mw <- reshape(mif, idvar = "cell", timevar = "group", direction = "wide")
mw[is.na(mw)] <- 0   # MIF absent for a cell type in one group
ml <- rbind(data.frame(cell = mw$cell, direction = "Sent", delta = mw$sent.LOW - mw$sent.HIGH),
            data.frame(cell = mw$cell, direction = "Received", delta = mw$received.LOW - mw$received.HIGH))
ml$cell <- factor(ml$cell, mw$cell[order(mw$received.LOW - mw$received.HIGH)]); ml$direction <- factor(ml$direction, c("Sent", "Received"))
p3i <- ggplot(ml, aes(delta, cell, fill = ifelse(delta > 0, "Up in LOW", "Down in LOW"))) + geom_col(width = .7) +
  geom_vline(xintercept = 0, linewidth = .3) + facet_wrap(~ direction) + scale_fill_manual(values = COL_DIR, guide = "none") +
  scale_x_continuous(n.breaks = 4) + labs(x = "Δ MIF signalling", y = NULL) + theme(panel.spacing = unit(3, "mm"))
save_panel(cfg, p3i, "Fig3i", 62, 62, ml)

# Supplementary Fig. 7a  Detection of the ligands and MIF receptors (lower of the two groups)
dl <- aggregate(pct ~ gene, det, min); dl <- dl[order(dl$pct), ]; dl$gene <- factor(dl$gene, dl$gene)
dl$ok <- ifelse(dl$pct >= 0.005, "usable", "too sparse")
s7a <- ggplot(dl, aes(100 * pmax(pct, 1e-4), gene, colour = ok)) +
  geom_vline(xintercept = 0.5, linetype = "22", colour = "grey40", linewidth = .35) +
  geom_segment(aes(x = 0.01, xend = 100 * pmax(pct, 1e-4), yend = gene), colour = "grey85", linewidth = .35) + geom_point(size = 1.6) +
  scale_colour_manual(values = c(usable = "grey25", "too sparse" = "#B2182B"), name = NULL) + scale_x_log10() +
  labs(x = "% of cells detecting the gene (lower group)", y = NULL) + theme(axis.text.y = element_text(face = "italic"))
save_panel(cfg, s7a, "FigS7a", 70, 75, det)
