# integration/1_figure5.R - Integration across layers and donors (Fig. 5; Supplementary Table 13).
# a  Evidence for 16 transcription factors in six motif families, in CD8 T cells and classical monocytes, in three layers:
#    RNA, pseudobulk log2FC of the factor's transcript (scrna step 7: pooled CD8, classical monocytes; main design);
#    Activity, decoupleR t (scrna step 9); Chromatin, log2 fold enrichment of its motif in opening (+) or closing (-) peaks,
#    whichever is more significant (scatac step 6, figure label set). Colour: value / cap, capped at +-1 (caps: log2FC 2,
#    t 4, log2 fold enrichment 1.2); size: -log10 P capped at 4.
# b  CellChat communication probability per pathway (sum over ligand-receptor pairs) between classical monocytes and
#    naive or memory CD8 T cells, each direction; pathways present in these pairs (at most the 11 with the largest change).
# c  Age vs mGFR (Spearman, exact P).
# d  Six donor-level features: naive CD8 / CD8 T cells; BACH2 and MIF log2 CPM in pooled CD8 T cells; classical
#    monocytes / all cells except platelets and neutrophils (as in v9); TNF-alpha/NF-kB score in classical monocytes
#    (mean of donor-standardized log2 CPM of Hallmark TNF-alpha/NF-kB genes, immediate-early genes removed, >= 10 counts
#    in >= 6 donors); IL1B log2 CPM in classical monocytes. Colour: z score across donors of the residual on the depth
#    batch (v9's display z was not recorded; r 0.91-0.99 with it).
# e  Partial Spearman correlation of each feature with lower mGFR (adjusted for age and batch) and with older age
#    (adjusted for mGFR and batch): Pearson correlation of rank residuals; t test with n - 2 - k df; Fisher z CI (k = 2).
# In : results/scrna/{4_annotate/{donors.csv, cells.csv.gz}, 6_composition/counts_per_donor.csv,
#      7_pseudobulk_de/{de_results.csv.gz, donor_log2cpm.csv}, 9_tf_activity/tf_activity.csv, 10_cellchat/communications.csv.gz};
#      processed/scrna/7_pseudobulk_de/pseudobulk_counts.rds; results/scatac/6_da_peaks/motifs.csv; inputs$v9_outputs (checks)
# Out: results/integration/1_figure5/{regulators.csv, hub_signalling.csv, donor_features.csv, partial_rho.csv};
#      results/tables/SuppTable13{a-d}_*.csv; results/panels/Fig5a-e
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R")); source(file.path(repo, "R", "scatac_utils.R"))
cfg <- hiac_config(repo)
d <- hiac_step(cfg, "1_figure5", "integration"); rf <- function(f) file.path(d[["res"]], f)
rs <- function(...) file.path(hiac_out(cfg, "results", "scrna"), ...)
POPS <- c("CD8 T cells" = "CD8 pooled", "Classical monocytes" = "Classical monocytes")
CAPS <- c(RNA = 2, Activity = 4, Chromatin = 1.2)
FEAT <- c(N8 = "Naive CD8 fraction", BACH2 = "BACH2, CD8 T", MIF = "MIF, CD8 T", MO = "Classical monocytes",
          TNF = "TNF-α/NF-κB score, cMono", IL1B = "IL1B, cMono")
HUB <- c(N8 = "CD8 T cells", BACH2 = "CD8 T cells", MIF = "CD8 T cells", MO = "Classical monocytes",
         TNF = "Classical monocytes", IL1B = "Classical monocytes")
EXP <- c("Lower\nmGFR", "Older\nage")

if (!panels_only()) {
  don <- read.csv(rs("4_annotate", "donors.csv")); rownames(don) <- don$donor
  don$deep <- as.numeric(don$batch == "Deep"); dn <- don$donor

  # a  Regulators in three layers
  de <- read.csv(rs("7_pseudobulk_de", "de_results.csv.gz")); de <- de[de$set == "main", ]
  tfa <- read.csv(rs("9_tf_activity", "tf_activity.csv"))
  mo <- read.csv(file.path(hiac_out(cfg, "results", "scatac"), "6_da_peaks", "motifs.csv"))
  mo <- mo[mo$labels == cfg$params$scatac$figure_labels, ]
  tfs <- unlist(MOTIF_FAMILIES, use.names = FALSE); fam <- rep(names(MOTIF_FAMILIES), lengths(MOTIF_FAMILIES))
  one <- function(x, col) if (nrow(x)) x[[col]][1] else NA
  rg <- do.call(rbind, lapply(names(POPS), function(pop) do.call(rbind, lapply(seq_along(tfs), function(i) {
    tf <- tfs[i]; r <- de[de$population == POPS[[pop]] & de$gene == tf, ]
    a <- tfa[tfa$population == POPS[[pop]] & tfa$tf == tf, ]
    m <- mo[mo$pop == pop & mo$motif.name == tf, ]; m <- m[order(m$pvalue), ]
    data.frame(pop = pop, tf = tf, layer = c("RNA", "Activity", "Chromatin"),
               v = c(one(r, "log2FoldChange"), one(a, "t"),
                     if (nrow(m)) ifelse(m$set[1] == "Opening", 1, -1) * log2(m$fold.enrichment[1]) else NA),
               p = c(one(r, "pvalue"), one(a, "P"), one(m, "pvalue")), fam = fam[i])
  }))))
  rg$s <- pmax(pmin(rg$v / CAPS[rg$layer], 1), -1); rg$sz <- pmin(-log10(rg$p), 4)
  rg <- rg[, c("pop", "tf", "layer", "v", "p", "s", "sz", "fam")]
  write.csv(rg, rf("regulators.csv"), row.names = FALSE)

  # b  Signalling between classical monocytes and naive or memory CD8 T cells, per pathway
  cc <- read.csv(rs("10_cellchat", "communications.csv.gz"))
  cc <- aggregate(prob ~ group + source + target + pathway_name, cc, sum)
  combos <- data.frame(side = rep(c("cMono → CD8", "CD8 → cMono"), each = 2), sub = c("Naive", "Memory"),
                       source = c("cMono", "cMono", "Naive CD8", "Memory CD8"), target = c("Naive CD8", "Memory CD8", "cMono", "cMono"))
  hb <- do.call(rbind, lapply(seq_len(nrow(combos)), function(i) {
    x <- cc[cc$source == combos$source[i] & cc$target == combos$target[i], ]
    pw <- unique(x$pathway_name); if (!length(pw)) return(NULL)
    g <- function(gr) sapply(pw, function(p) sum(x$prob[x$group == gr & x$pathway_name == p]))
    data.frame(side = combos$side[i], sub = combos$sub[i], pathway = pw, HIGH = g("HIGH"), LOW = g("LOW"), row.names = NULL)
  }))
  hb$delta <- hb$LOW - hb$HIGH; hb$prob <- pmax(hb$HIGH, hb$LOW); hb <- hb[hb$prob > 0, ]
  keep <- names(sort(tapply(abs(hb$delta), hb$pathway, max), decreasing = TRUE))
  hb <- hb[hb$pathway %in% keep[seq_len(min(11, length(keep)))], ]
  write.csv(hb, rf("hub_signalling.csv"), row.names = FALSE)
  cat(sprintf("Signalling: %d pathways in these pairs, %d shown\n", length(keep), length(unique(hb$pathway))))

  # d  Donor-level features
  cp <- read.csv(rs("6_composition", "counts_per_donor.csv"), row.names = 1, check.names = FALSE)
  cpm <- read.csv(rs("7_pseudobulk_de", "donor_log2cpm.csv")); cpm <- cpm[cpm$population == "CD8 pooled", ]
  cells <- read.csv(rs("4_annotate", "cells.csv.gz"))
  mono <- in_population("Classical monocytes", cells$singleR_label, cells$final_celltype)
  pbmc <- !cells$final_celltype %in% c("Platelets", "Neutrophils")   # denominator of the monocyte fraction
  pb <- readRDS(file.path(hiac_out(cfg, "processed", "scrna"), "7_pseudobulk_de", "pseudobulk_counts.rds"))[["Classical monocytes"]]
  lc <- log2(t(t(pb) / colSums(pb)) * 1e6 + 1)
  msig <- function(coll, sub = NULL) {   # msigdbr >= 10 renamed category / subcategory to collection / subcollection
    m <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub), error = function(e) NULL)
    if (is.null(m)) m <- msigdbr::msigdbr(species = "Homo sapiens", category = coll, subcategory = sub)
    lapply(split(m$gene_symbol, m$gs_name), unique)
  }
  tg <- setdiff(msig("H")[["HALLMARK_TNFA_SIGNALING_VIA_NFKB"]], IEG_GENES)
  tg <- intersect(tg, rownames(pb)[rowSums(pb >= 10) >= 6])
  tnf <- colMeans(t(scale(t(lc[tg, , drop = FALSE]))), na.rm = TRUE)
  ft <- data.frame(donor = dn, mGFR = don$mGFR, age = don$age, group = don$group, deep = don$deep,
                   N8 = cp[dn, CD8_LABELS[1]] / rowSums(cp[dn, CD8_LABELS]),
                   BACH2 = cpm$BACH2[match(dn, cpm$donor)], MIF = cpm$MIF[match(dn, cpm$donor)],
                   MO = as.vector(tapply(mono[pbmc], factor(cells$donor[pbmc], dn), mean)),
                   TNF = unname(tnf[dn]), IL1B = unname(lc["IL1B", ][dn]))
  for (k in names(FEAT)) ft[[paste0("z_", k)]] <- as.numeric(scale(resid(lm(ft[[k]] ~ ft$deep))))
  write.csv(ft, rf("donor_features.csv"), row.names = FALSE)
  cat(sprintf("TNF-α/NF-κB score: %d genes\n", length(tg)))

  # e  Partial Spearman correlations
  pr <- do.call(rbind, lapply(names(FEAT), function(k) {
    a <- pspearman(ft[[k]], -ft$mGFR, ft[, c("age", "deep")]); b <- pspearman(ft[[k]], ft$age, ft[, c("mGFR", "deep")])
    data.frame(feat = k, label = FEAT[[k]], hub = HUB[[k]], exp = EXP, rho = c(a[["rho"]], b[["rho"]]),
               lo = c(a[["lo"]], b[["lo"]]), hi = c(a[["hi"]], b[["hi"]]), P = c(a[["P"]], b[["P"]]))
  }))
  write.csv(pr, rf("partial_rho.csv"), row.names = FALSE)
  sa <- spearman(ft$age, ft$mGFR)
  cat(sprintf("Age vs mGFR: rho %.2f, P %.2f (v9: -0.24, 0.46)\n", sa[["rho"]], sa[["P"]]))

  # Supplementary Table 13
  nl <- function(x) { x$exp <- sub("\n", " ", x$exp); x }
  save_table(cfg, ft, "SuppTable13a_donor_features")
  save_table(cfg, nl(pr), "SuppTable13b_partial_correlations")
  save_table(cfg, rg[, c("pop", "fam", "tf", "layer", "v", "p")], "SuppTable13c_regulators")
  save_table(cfg, hb, "SuppTable13d_signalling")

  # Checks against v9 (Fig. 5 source data in reference/v9_outputs)
  v9d <- hiac_path(cfg, "inputs", "v9_outputs"); f9 <- function(x) file.path(v9d, paste0("SourceData_Fig5", x, ".csv"))
  if (file.exists(f9("d_donor_features"))) {
    v9 <- read.csv(f9("d_donor_features")); v9 <- v9[match(dn, v9$donor), ]
    cat("\nDonor features vs v9 (Pearson r of values and of z; largest absolute difference of values):\n")
    print(data.frame(feature = names(FEAT), r = sapply(names(FEAT), function(k) cor(ft[[k]], v9[[k]], use = "complete")),
                     r_z = sapply(names(FEAT), function(k) cor(ft[[paste0("z_", k)]], v9[[paste0("z_", k)]], use = "complete")),
                     max_abs_diff = sapply(names(FEAT), function(k) max(abs(ft[[k]] - v9[[k]]), na.rm = TRUE))),
          row.names = FALSE, digits = 3)
  }
  if (file.exists(f9("e_partial_rho"))) {
    v9 <- nl(read.csv(f9("e_partial_rho")))
    m <- merge(nl(pr)[, c("feat", "exp", "rho", "P")], v9[, c("feat", "exp", "rho", "P")], by = c("feat", "exp"), suffixes = c("", "_v9"))
    cat("\nPartial correlations vs v9:\n"); print(m[order(match(m$feat, names(FEAT)), m$exp), ], row.names = FALSE, digits = 3)
  }
  if (file.exists(f9("a_regulators"))) {
    v9 <- read.csv(f9("a_regulators"))
    m <- merge(rg[, c("pop", "tf", "layer", "v")], v9[, c("pop", "tf", "layer", "v")], by = c("pop", "tf", "layer"), suffixes = c("", "_v9"))
    m <- m[!is.na(m$v) & !is.na(m$v_v9), ]
    cat(sprintf("\nRegulators vs v9: %d of %d values present in both; largest absolute difference by layer: %s\n", nrow(m), nrow(rg),
                paste(sapply(split(m, m$layer), function(x) sprintf("%s %.3f", x$layer[1], max(abs(x$v - x$v_v9)))), collapse = ", ")))
    print(m[abs(m$v - m$v_v9) > 0.01, ], row.names = FALSE, digits = 3)
  }
  if (file.exists(f9("b_hub_signalling"))) {
    v9 <- read.csv(f9("b_hub_signalling")); v9$pathway[v9$pathway == "ADGRE5"] <- "ADGRE"   # renamed in CellChat 2, which also lists CD55 as ligand (v9: ADGRE5), so these rows swap direction
    m <- merge(hb[, c("side", "sub", "pathway", "delta")], v9[, c("side", "sub", "pathway", "delta")],
               by = c("side", "sub", "pathway"), all = TRUE, suffixes = c("", "_v9"))
    cat(sprintf("\nSignalling vs v9 (CellChat %s): %d rows here, %d in v9, %d in both; same sign of change in %d of these\n",
                tryCatch(as.character(packageVersion("CellChat")), error = function(e) "?"), nrow(hb), nrow(v9), sum(!is.na(m$delta) & !is.na(m$delta_v9)),
                sum(sign(m$delta) == sign(m$delta_v9), na.rm = TRUE)))
    print(m, row.names = FALSE, digits = 2)
  }
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
rg <- read.csv(rf("regulators.csv")); hb <- read.csv(rf("hub_signalling.csv")); ft <- read.csv(rf("donor_features.csv"))
pr <- read.csv(rf("partial_rho.csv"))
div <- function(...) scale_colour_gradient2(low = COL_DIV[["low"]], mid = "grey90", high = COL_DIV[["high"]], ...)

# Fig. 5a  Regulators: RNA, activity, chromatin (colour: direction at low mGFR, scaled; size: -log10 P)
rg$layer <- factor(rg$layer, c("RNA", "Activity", "Chromatin"))
rg$tf <- factor(rg$tf, rev(unlist(MOTIF_FAMILIES, use.names = FALSE))); rg$fam <- factor(rg$fam, names(MOTIF_FAMILIES))
p5a <- ggplot(rg[!is.na(rg$v), ], aes(layer, tf)) + geom_point(aes(colour = s, size = sz)) +
  facet_grid(fam ~ pop, scales = "free_y", space = "free_y") +
  div(limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("Lower", "0", "Higher"), name = "Low vs high\nmGFR") +
  scale_size(range = c(.3, 3.4), limits = c(0, 4), breaks = c(1, 2, 4), name = "-log10 P") + labs(x = NULL, y = NULL) +
  theme(strip.text.y = element_text(angle = 0, hjust = 0), axis.text.x = element_text(angle = 45, hjust = 1),
        panel.spacing.y = unit(.6, "mm"))
save_panel(cfg, p5a, "Fig5a", 95, 105, rg)

# Fig. 5b  Signalling between classical monocytes and CD8 T cells (colour: change, low - high, capped at +-0.05;
# size: probability). Facet labels without arrows (the arrow glyph is missing from some PDF fonts).
hb$dir <- factor(ifelse(grepl("^cMono", hb$side), "cMono to CD8", "CD8 to cMono"), c("cMono to CD8", "CD8 to cMono"))
hb$sub <- factor(hb$sub, c("Naive", "Memory"))
hb$pathway <- factor(hb$pathway, names(sort(tapply(hb$delta, hb$pathway, function(v) v[which.max(abs(v))]))))
p5b <- ggplot(hb, aes(sub, pathway)) + geom_point(aes(colour = delta, size = prob)) + facet_grid(. ~ dir) +
  div(limits = c(-.05, .05), oob = scales::squish, breaks = c(-.05, 0, .05), labels = c("≤ -0.05", "0", "≥ 0.05"),
      name = "Δ probability\n(low - high)") +
  scale_size(range = c(.6, 4), name = "Probability") + scale_x_discrete(drop = FALSE) + labs(x = "CD8 T cells", y = NULL)
save_panel(cfg, p5b, "Fig5b", 85, 70, hb)

# Fig. 5c  Age vs mGFR
sa <- spearman(ft$age, ft$mGFR)
p5c <- ggplot(ft, aes(mGFR, age)) + geom_point(aes(colour = group), size = 1.8) +
  scale_colour_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) +
  labs(x = MGFR_LAB, y = "Age (years)", subtitle = sprintf("Spearman ρ = %.2f, %s, n = %d", sa[["rho"]], fmt_p(sa[["P"]]), nrow(ft))) +
  theme(legend.position = "top")
save_panel(cfg, p5c, "Fig5c", 60, 58, ft[, c("donor", "group", "mGFR", "age")])

# Fig. 5d  Donor-level features, donors ordered by mGFR (bars: mGFR; points: age); colour: batch-adjusted z
ft <- ft[order(ft$mGFR), ]; ft$lab <- factor(ft$donor, ft$donor)
p_top <- ggplot(ft, aes(lab)) + geom_col(aes(y = mGFR, fill = group), width = .7) +
  geom_point(aes(y = age), size = 1.2, shape = 21, fill = "white") +
  scale_fill_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) + labs(x = NULL, y = "mGFR (bars)\nAge (points)") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "top")
zl <- do.call(rbind, lapply(names(FEAT), function(k) data.frame(lab = ft$lab, feat = FEAT[[k]], z = ft[[paste0("z_", k)]])))
zl$feat <- factor(zl$feat, rev(FEAT))
p_bot <- ggplot(zl, aes(lab, feat, fill = pmax(pmin(z, 2), -2))) + geom_tile(colour = "white", linewidth = .3) +
  scale_fill_gradient2(low = COL_DIV[["low"]], mid = "white", high = COL_DIV[["high"]], limits = c(-2, 2), name = "z") +
  labs(x = NULL, y = NULL) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_panel(cfg, p_top / p_bot + plot_layout(heights = c(1, 1.6)), "Fig5d", 110, 75, zl)

# Fig. 5e  Partial Spearman correlations with lower mGFR and older age (95% CI)
pr$label <- factor(pr$label, rev(FEAT)); pr$exp <- factor(pr$exp, EXP)
pd <- position_dodge(width = .6)
p5e <- ggplot(pr, aes(rho, label, colour = exp)) + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = .3) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = .4, position = pd) + geom_point(size = 1.6, position = pd) +
  scale_colour_manual(values = setNames(c("#B2182B", "grey40"), EXP), labels = sub("\n", " ", EXP), name = NULL) +
  scale_x_continuous(limits = c(-1, 1), breaks = c(-1, -.5, 0, .5, 1)) + labs(x = "Partial Spearman ρ (95% CI)", y = NULL) +
  theme(legend.position = "top")
save_panel(cfg, p5e, "Fig5e", 75, 65, pr)
