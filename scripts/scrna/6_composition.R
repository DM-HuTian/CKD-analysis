# 6_composition.R - Cell-type composition versus measured GFR (Fig. 2; Supplementary Tables 2, 11).
# Primary test (pre-specified): naive CD8 / CD8 T cells against mGFR, beta-binomial (glmmTMB),
# odds ratio per 10 mL/min/1.73 m2, with the depth batch. Each subset ratio is modelled against its
# own denominator in all 12 donors (with and without batch), the 8 shallow libraries and without
# the donor with the lowest mGFR. Rank-based sensitivity, CD4 control with a compartment x mGFR
# interaction, centred log-ratios of the CD8 subsets and a scan of all subsets with >= 50 cells.
# Panels: Fig. 1f (composition of each donor); Fig. 2a-f; Supplementary Fig. 3a-c (scan, leave-one-out, sensitivity).
# In : results/scrna/4_annotate/{cells.csv.gz, donors.csv}
# Out: results/scrna/6_composition/*.csv; results/panels/{Fig1f, Fig2a-f, FigS3a-c}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); set.seed(cfg$params$seed)
d <- hiac_step(cfg, "6_composition"); res <- hiac_out(cfg, "results", "scrna")
cells <- read.csv(file.path(res, "4_annotate", "cells.csv.gz"))
don <- read.csv(file.path(res, "4_annotate", "donors.csv"))
don$group <- factor(don$group, c("HIGH", "LOW")); don$batch <- factor(don$batch, c("Shallow", "Deep"))
lowest <- don$donor[which.min(don$mGFR)]
out_csv <- function(x, f) write.csv(x, file.path(d[["res"]], f), row.names = FALSE)

if (!panels_only()) {
  # Counts per donor and label
  count_tab <- function(lab) as.data.frame.matrix(table(factor(cells$donor, don$donor), factor(lab, ALL_LABELS)))
  cnt <- count_tab(cells$singleR_label); cntp <- count_tab(cells$singleR_pruned)
  write.csv(cnt, file.path(d[["res"]], "counts_per_donor.csv")); write.csv(cntp, file.path(d[["res"]], "counts_per_donor_pruned.csv"))
  n_of <- function(labs, ct = cnt) rowSums(ct[, labs, drop = FALSE])

  # Lineages (Fig. 2a, b): fraction of all cells, exact permutation rank-sum test between groups
  lin <- sapply(LINEAGES, n_of) / don$n_cells
  out_csv(data.frame(donor = don$donor, mGFR = don$mGFR, lin), "lineage_fractions.csv")
  out_csv(do.call(rbind, lapply(colnames(lin), function(l) data.frame(lineage = l,
       mean_high = mean(lin[don$group == "HIGH", l]), mean_low = mean(lin[don$group == "LOW", l]),
       P_perm = perm_p(lin[, l], don$group)))), "lineage_by_group.csv")

  # Beta-binomial odds ratios per 10 mL/min/1.73 m2 (Fig. 2c-f; Supplementary Table 11)
  RATIOS <- list(
    "Naive CD8 / CD8" = list(CD8_LABELS[1], CD8_LABELS), "Central memory CD8 / CD8" = list(CD8_LABELS[2], CD8_LABELS),
    "Effector memory CD8 / CD8" = list(CD8_LABELS[3], CD8_LABELS), "Terminal effector CD8 / CD8" = list(CD8_LABELS[4], CD8_LABELS),
    "CD8 / T" = list(CD8_LABELS, LINEAGES$T), "CD4 / T" = list(CD4_LABELS, LINEAGES$T),
    "Naive CD4 / CD4" = list(CD4_LABELS[1], CD4_LABELS),
    "Naive B / B" = list("Naive B cells", LINEAGES$B), "Switched memory B / B" = list("Switched memory B cells", LINEAGES$B),
    "Classical / monocytes" = list(MONO_LABELS[1], MONO_LABELS), "Non-classical / monocytes" = list(MONO_LABELS[3], MONO_LABELS))
  ratio_data <- function(r, ct = cnt) { x <- cbind(don, n = n_of(r[[1]], ct), N = n_of(r[[2]], ct)); x[x$N > 0, ] }
  MODELS <- list("all, batch" = function(x) list(x, "I(mGFR/10) + batch"), "all" = function(x) list(x, "I(mGFR/10)"),
                 "shallow" = function(x) list(x[x$batch == "Shallow", ], "I(mGFR/10)"),
                 "without lowest mGFR, batch" = function(x) list(x[x$donor != lowest, ], "I(mGFR/10) + batch"))
  bbt <- do.call(rbind, lapply(names(RATIOS), function(r) do.call(rbind, lapply(names(MODELS), function(k) {
    a <- MODELS[[k]](ratio_data(RATIOS[[r]])); e <- bb(a[[1]], a[[2]])
    data.frame(ratio = r, model = k, donors = nrow(a[[1]]), OR = exp(e[["est"]]), lo = exp(e[["lo"]]), hi = exp(e[["hi"]]), P = e[["P"]])
  }))))
  out_csv(bbt, "betabinomial_odds_ratios.csv")

  # Primary ratio: group comparison and within-batch permutation of mGFR (Wald P is optimistic with n = 12)
  d8 <- ratio_data(RATIOS[["Naive CD8 / CD8"]]); p8 <- d8$n / d8$N
  grp <- bb(d8, "group + batch", "groupLOW")
  obs <- bb(d8, "I(mGFR/10) + batch")[["est"]]
  null <- replicate(cfg$params$composition$n_permutations, {
    x <- d8; x$mGFR <- ave(x$mGFR, x$batch, FUN = function(v) v[sample.int(length(v))])
    bb(x, "I(mGFR/10) + batch")[["est"]] })
  out_csv(data.frame(analysis = c("group (LOW vs HIGH), log odds, batch", "exact permutation, donor proportions",
                               "within-batch permutation of mGFR, beta-binomial"),
                  estimate = c(grp[["est"]], mean(p8[d8$group == "LOW"]) - mean(p8[d8$group == "HIGH"]), exp(obs)),
                  lo = c(grp[["lo"]], NA, NA), hi = c(grp[["hi"]], NA, NA),
                  P = c(grp[["P"]], perm_p(p8, d8$group), mean(abs(null) >= abs(obs), na.rm = TRUE))), "naive_cd8_group_tests.csv")

  # Rank-based sensitivity of the primary ratio (Supplementary Fig. 3)
  srow <- function(a, s) data.frame(analysis = a, t(s))
  sens <- rbind(
    srow("naive CD8 / CD8", spearman(d8$mGFR, p8)),
    srow("naive CD8 / all T", spearman(don$mGFR, n_of(CD8_LABELS[1]) / n_of(LINEAGES$T))),
    srow("naive CD8 / all cells", spearman(don$mGFR, n_of(CD8_LABELS[1]) / don$n_cells)),
    srow("naive CD8, count", spearman(don$mGFR, n_of(CD8_LABELS[1]))),
    srow("shallow libraries", spearman(d8$mGFR[d8$batch == "Shallow"], p8[d8$batch == "Shallow"])),
    srow("partial, depth", pspearman(d8$mGFR, p8, d8$median_genes)),
    srow("partial, age", pspearman(d8$mGFR, p8, d8$age)),
    srow("pruned labels", with(ratio_data(RATIOS[["Naive CD8 / CD8"]], cntp), spearman(mGFR, n / N))),
    srow("naive CD8 / CD8 vs depth", spearman(d8$median_genes, p8)))
  loo <- sapply(seq_len(nrow(d8)), function(i) cor(d8$mGFR[-i], p8[-i], method = "spearman"))
  out_csv(data.frame(dropped = d8$donor, rho = loo), "naive_cd8_leave_one_out.csv")
  sens <- rbind(sens, data.frame(analysis = "leave-one-out, min to max", rho = min(loo), lo = NA, hi = max(loo), P = NA, n = nrow(d8) - 1))
  out_csv(sens, "naive_cd8_rank_sensitivity.csv")

  # CD4 control: compartment x mGFR interaction in a joint model (with and without donor intercept)
  d4 <- ratio_data(RATIOS[["Naive CD4 / CD4"]])
  joint <- rbind(cbind(d4, comp = "CD4"), cbind(d8, comp = "CD8")); joint$comp <- factor(joint$comp, c("CD4", "CD8"))
  inter <- expand.grid(donors = c("all", "without lowest mGFR"), donor_intercept = c(TRUE, FALSE), stringsAsFactors = FALSE)
  inter$P <- mapply(function(w, re) bb(if (w == "all") joint else joint[joint$donor != lowest, ],
    paste("comp * I(mGFR/10) + batch", if (re) "+ (1 | donor)" else ""), "compCD8:I(mGFR/10)")[["P"]], inter$donors, inter$donor_intercept)
  out_csv(inter, "cd4_cd8_interaction.csv")

  # Centred log-ratios of the four CD8 subsets (pseudocount 0.5; complete permutation)
  clr <- log(cnt[, CD8_LABELS] + 0.5); clr <- clr - rowMeans(clr)
  out_csv(data.frame(subset = CD8_LABELS, low_minus_high = colMeans(clr[don$group == "LOW", ]) - colMeans(clr[don$group == "HIGH", ]),
                  P_perm = sapply(clr, perm_p, g = don$group, stat = "mean"),
                  rho_mGFR = sapply(clr, cor, y = don$mGFR, method = "spearman")), "cd8_subsets_clr.csv")

  # Exploratory scan: every label with >= 50 cells as a fraction of all T cells (Supplementary Table 2)
  scan <- do.call(rbind, lapply(names(which(colSums(cnt) >= 50)), function(l)
    srow(l, spearman(don$mGFR, cnt[, l] / n_of(LINEAGES$T)))))
  scan$P_BH <- p.adjust(scan$P, "BH"); scan <- scan[order(scan$P), ]
  out_csv(scan, "subset_scan.csv")

  # Per-donor counts and a check against manuscript v9
  out_csv(data.frame(donor = don$donor, group = don$group, mGFR = don$mGFR, batch = don$batch,
                  sapply(RATIOS, function(r) n_of(r[[1]])), CD8 = n_of(CD8_LABELS), CD4 = n_of(CD4_LABELS), check.names = FALSE),
       "source_data_fig2.csv")
  v9 <- data.frame(ratio = c("Naive CD8 / CD8", "Naive CD8 / CD8", "Naive CD8 / CD8", "Naive CD8 / CD8", "Naive CD4 / CD4", "Naive CD4 / CD4"),
                   model = c("all, batch", "all", "shallow", "without lowest mGFR, batch", "all, batch", "without lowest mGFR, batch"),
                   v9 = c("1.27 (1.09-1.47) P 0.0019", "1.25 (1.10-1.43) P 5e-04", "1.28 (1.06-1.53) P 0.0087",
                          "1.18 (1.01-1.36) P 0.032", "1.15 (1.02-1.29) P 0.020", "1.03 (0.98-1.09) P 0.23"))
  chk <- merge(v9, bbt, by = c("ratio", "model"), sort = FALSE)
  chk$here <- sprintf("%.2f (%.2f-%.2f) P %.2g", chk$OR, chk$lo, chk$hi, chk$P)
  cat("\nBeta-binomial, odds ratio per 10 mL/min/1.73 m2:\n"); print(chk[, c("ratio", "model", "v9", "here")], row.names = FALSE)
  cat("\nOther checks (v9 in brackets):\n")
  print(data.frame(test = c("Spearman naive CD8/CD8 [0.69 (0.14-0.91) P 0.017]", "group log odds [-0.97 (-1.92 to -0.02) P 0.046]",
                            "exact permutation [P 0.093]", "interaction, all / without lowest [P 0.29 / 0.078]"),
                   here = c(sprintf("%.2f (%.2f-%.2f) P %.3f", sens$rho[1], sens$lo[1], sens$hi[1], sens$P[1]),
                            sprintf("%.2f (%.2f to %.2f) P %.3f", grp[["est"]], grp[["lo"]], grp[["hi"]], grp[["P"]]),
                            sprintf("P %.3f", perm_p(p8, d8$group)),
                            paste(sprintf("%s%s: %.3f", inter$donors, ifelse(inter$donor_intercept, " (donor intercept)", ""), inter$P), collapse = "; "))),
        row.names = FALSE)
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
rd <- function(f) read.csv(file.path(d[["res"]], f), check.names = FALSE)
short <- function(x) sub("^HIGH", "H", sub("^LOW", "L", x))

# Fig. 1f  Composition of each donor (12 major populations)
lev <- don$donor[order(don$group, don$donor)]
comp <- as.data.frame(table(donor = factor(cells$donor, lev), celltype = cells$final_celltype))
comp$frac <- comp$Freq / ave(comp$Freq, comp$donor, FUN = sum); comp$group <- don$group[match(comp$donor, don$donor)]
p1f <- ggplot(comp, aes(donor, frac, fill = celltype)) + geom_col(width = .82) +
  scale_fill_manual(values = PAL_CT, name = NULL) + scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
  facet_grid(~ group, scales = "free_x", space = "free_x", labeller = as_labeller(GROUP_LAB)) +
  labs(x = NULL, y = "Fraction of cells") + guides(fill = guide_legend(ncol = 2, keyheight = unit(2, "mm"))) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 5.5), legend.text = element_text(size = 5))
save_panel(cfg, p1f, "Fig1f", 183, 52, comp)

# Fig. 2a  Lineage composition of each donor, ordered by mGFR
LIN <- c(T = "T cells", B = "B cells", Myeloid = "Myeloid", NK = "NK cells", Progenitor = "Progenitor")
lf <- merge(rd("lineage_fractions.csv"), don[, c("donor", "group")]); lf <- lf[order(lf$mGFR), ]
lf$x <- factor(lf$donor, lf$donor)
ll <- do.call(rbind, lapply(names(LIN), function(l) data.frame(x = lf$x, group = lf$group, lineage = factor(LIN[[l]], LIN), frac = lf[[l]])))
p2a <- ggplot(ll, aes(x, frac, fill = lineage)) +
  geom_col(width = .8, position = position_stack(reverse = TRUE), colour = "white", linewidth = .2) +
  geom_point(data = lf, aes(x, -.03, colour = group), shape = 15, size = 1.5, inherit.aes = FALSE) +
  scale_fill_manual(values = PAL_LINEAGE, name = NULL) + scale_colour_manual(values = COL_GROUP, guide = "none") +
  scale_x_discrete(labels = sprintf("%s\n%.0f", short(lf$donor), lf$mGFR)) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) + coord_cartesian(ylim = c(0, 1), clip = "off") +
  labs(x = "Donor (mGFR, mL min⁻¹ 1.73 m⁻²)", y = "Fraction of all cells") +
  theme(legend.position = "top", axis.ticks.x = element_blank(), axis.text.x = element_text(margin = margin(t = 9), lineheight = .9))
save_panel(cfg, p2a, "Fig2a", 100, 70, ll)

# Fig. 2b  Lineage fractions by group (mean, 95% CI; exact permutation P)
ci <- function(v) { m <- mean(v); h <- sd(v) / sqrt(length(v)) * qt(.975, length(v) - 1); 100 * c(m = m, lo = max(m - h, 0), hi = m + h) }
lb <- do.call(rbind, lapply(split(ll, list(ll$lineage, ll$group)), function(x) data.frame(lineage = x$lineage[1], group = x$group[1], t(ci(x$frac)))))
lb$y <- length(LIN) + 1 - as.integer(lb$lineage) + ifelse(lb$group == "LOW", .14, -.14)
pg <- rd("lineage_by_group.csv"); pg$y <- length(LIN) + 1 - match(pg$lineage, names(LIN))
p2b <- ggplot(lb, aes(m, y, colour = group)) + geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = .5) + geom_point(size = 1.8) +
  geom_text(data = pg, aes(x = Inf, y = y, label = sprintf(ifelse(P_perm < .01, "P = %.3f", "P = %.2f"), P_perm)), inherit.aes = FALSE, hjust = 1, size = 1.8, colour = "grey35") +
  scale_colour_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) +
  scale_y_continuous(breaks = length(LIN):1, labels = LIN) + scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(.01, .2))) +
  labs(x = "% of all cells (mean, 95% CI)", y = NULL) + theme(legend.position = "top")
save_panel(cfg, p2b, "Fig2b", 83, 70, lb)

# Fig. 2c, d  Beta-binomial odds ratios per 10 mL/min/1.73 m2: all donors (with batch), shallow libraries,
# without the donor with the lowest mGFR; red = P < 0.05
bbt <- rd("betabinomial_odds_ratios.csv")
MOD <- c("all, batch" = sprintf("All %d donors", nrow(don)),
         "shallow" = sprintf("Depth-matched (n = %d)", sum(don$batch == "Shallow")),
         "without lowest mGFR, batch" = sprintf("Without %s (n = %d)", lowest, nrow(don) - 1))
forest <- function(sel) {
  b <- as.integer(factor(sel$block, unique(sel$block))); sel$y <- -(seq_len(nrow(sel)) + .7 * (b - 1))
  x <- merge(bbt[bbt$model %in% names(MOD), ], sel, by = "ratio")
  x$yy <- x$y + c(-.25, 0, .25)[match(x$model, names(MOD))]
  x$model <- factor(MOD[x$model], MOD); x$sig <- ifelse(x$P < .05, "sig", "ns")
  bl <- do.call(rbind, lapply(split(sel, sel$block), function(s) data.frame(block = s$block[1], y = mean(s$y), y0 = min(s$y) - .45, y1 = max(s$y) + .45)))
  ggplot(x) + geom_segment(data = bl, aes(x = 1, xend = 1, y = y0, yend = y1), linewidth = .35, colour = "grey30") +
    geom_segment(aes(x = lo, xend = hi, y = yy, yend = yy, colour = sig), linewidth = .45) +
    geom_point(aes(OR, yy, colour = sig, shape = model), size = 1.5) +
    geom_text(data = bl, aes(x = Inf, y = y, label = block), hjust = -.08, size = 2.1, family = FONT) +
    scale_x_log10(breaks = c(.8, .9, 1, 1.1, 1.25, 1.5)) + scale_y_continuous(breaks = sel$y, labels = sel$label, expand = expansion(add = .5)) +
    scale_colour_manual(values = COL_SIG, guide = "none") + scale_shape_manual(values = c(16, 15, 17), name = NULL, drop = FALSE) +
    coord_cartesian(clip = "off") + labs(x = "OR per 10 mL min⁻¹ 1.73 m⁻² higher mGFR", y = NULL) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom", plot.margin = margin(3, 42, 3, 3))
}
sel_c <- data.frame(ratio = c("Naive CD8 / CD8", "Naive CD4 / CD4", "Naive B / B", "Switched memory B / B", "Classical / monocytes", "Non-classical / monocytes"),
                    label = c("Naive CD8 / CD8", "Naive CD4 / CD4", "Naive / B", "Switched memory / B", "Classical / monocytes", "Non-classical / monocytes"),
                    block = rep(c("T cells", "B cells", "Monocytes"), each = 2))
sel_d <- data.frame(ratio = c("CD4 / T", "CD8 / T", "Naive CD8 / CD8", "Central memory CD8 / CD8", "Effector memory CD8 / CD8", "Terminal effector CD8 / CD8"),
                    label = c("CD4 T cells", "CD8 T cells", "Naive", "Central memory", "Effector memory", "Terminal effector"),
                    block = rep(c("Share of\nT cells", "Within\nCD8"), c(2, 4)))
save_panel(cfg, forest(sel_c), "Fig2c", 92, 82, merge(bbt, sel_c[, 1:2]))
save_panel(cfg, forest(sel_d), "Fig2d", 92, 82, merge(bbt, sel_d[, 1:2]))

# Fig. 2e  Naive CD8 / CD8 T cells vs mGFR; point size = CD8 T cells; beta-binomial fit (no batch term), 95% CI
sd2 <- rd("source_data_fig2.csv"); sd2$group <- factor(sd2$group, c("HIGH", "LOW"))
f8 <- data.frame(donor = sd2$donor, group = sd2$group, mGFR = sd2$mGFR, n = sd2[["Naive CD8 / CD8"]], N = sd2$CD8)
fit <- glmmTMB::glmmTMB(cbind(n, N - n) ~ I(mGFR / 10), family = glmmTMB::betabinomial(), data = f8)
nd <- data.frame(mGFR = seq(min(f8$mGFR), max(f8$mGFR), length.out = 100), n = 0, N = 1)
pr <- predict(fit, nd, se.fit = TRUE, type = "link")
nd <- transform(nd, fit = plogis(pr$fit), lo = plogis(pr$fit - 1.96 * pr$se.fit), hi = plogis(pr$fit + 1.96 * pr$se.fit))
p2e <- ggplot(f8, aes(mGFR, n / N)) + geom_ribbon(data = nd, aes(mGFR, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey90") +
  geom_line(data = nd, aes(mGFR, fit), linewidth = .5, colour = "grey20") +
  geom_point(aes(size = N, fill = group), shape = 21, colour = "white", stroke = .3) +
  scale_fill_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) + scale_size_area(max_size = 5, name = "CD8 T cells") +
  scale_y_continuous(labels = scales::percent) + labs(x = MGFR_LAB, y = "Naive CD8 / CD8 T cells") +
  guides(fill = guide_legend(override.aes = list(size = 2), order = 1), size = guide_legend(override.aes = list(fill = "grey60")))
save_panel(cfg, p2e, "Fig2e", 92, 68, f8)

# Fig. 2f  Naive CD8 / CD8 and naive CD4 / CD4 vs mGFR (linear fit for display; OR from the beta-binomial model with batch)
RF <- c("Naive CD8 / CD8", "Naive CD4 / CD4")
nf <- rbind(data.frame(ratio = RF[1], donor = sd2$donor, group = sd2$group, mGFR = sd2$mGFR, frac = sd2[[RF[1]]] / sd2$CD8),
            data.frame(ratio = RF[2], donor = sd2$donor, group = sd2$group, mGFR = sd2$mGFR, frac = sd2[[RF[2]]] / sd2$CD4))
or <- bbt[bbt$model == "all, batch" & bbt$ratio %in% RF, ]
or$lab <- sprintf("OR %.2f (%.2f–%.2f)\n%s", or$OR, or$lo, or$hi, fmt_p(or$P))
nf$ratio <- factor(nf$ratio, RF); or$ratio <- factor(or$ratio, RF)
p2f <- ggplot(nf, aes(mGFR, frac)) + geom_smooth(method = "lm", formula = y ~ x, colour = "grey20", fill = "grey90", linewidth = .5) +
  geom_point(aes(fill = group), shape = 21, colour = "white", size = 1.9, stroke = .3) +
  geom_text(data = or, aes(-Inf, Inf, label = lab), hjust = -.04, vjust = 1.4, size = 1.7, colour = "grey30") +
  facet_wrap(~ ratio, scales = "free_y") + scale_fill_manual(values = COL_GROUP, guide = "none") +
  scale_y_continuous(labels = scales::percent) + labs(x = MGFR_LAB, y = "Naive fraction")
save_panel(cfg, p2f, "Fig2f", 92, 68, nf)

# Supplementary Fig. 3a  Every label with >= 50 cells: fraction of T cells vs mGFR (Spearman)
sc <- rd("subset_scan.csv")
sc$cat <- ifelse(grepl("^Naive", sc$analysis), "Naive",
          ifelse(grepl("memory|effector|Th1|Th2|Th17|regulatory|Follicular|MAIT|gd T|Exhausted|Plasmablast", sc$analysis), "Effector / memory", "Other"))
sc <- sc[order(sc$rho), ]; sc$analysis <- factor(sc$analysis, sc$analysis)
s3a <- ggplot(sc, aes(rho, analysis, colour = cat)) + geom_vline(xintercept = 0, colour = "grey80", linewidth = .3) +
  geom_segment(aes(x = 0, xend = rho, yend = analysis), colour = "grey80", linewidth = .4) +
  geom_point(aes(size = analysis == "Naive CD8 T cells")) +
  scale_colour_manual(values = c(Naive = "#B2182B", "Effector / memory" = "#2166AC", Other = "grey65"), name = NULL) +
  scale_size_manual(values = c(`FALSE` = 1.4, `TRUE` = 2.6), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(.05, .08))) +
  labs(x = "Spearman ρ (fraction of T cells vs mGFR)", y = NULL) + theme(axis.text.y = element_text(size = 5), legend.position = "bottom")
save_panel(cfg, s3a, "FigS3a", 90, 95, sc)

# Supplementary Fig. 3b  Leave one donor out (naive CD8 / CD8 vs mGFR)
sens <- rd("naive_cd8_rank_sensitivity.csv"); loo <- rd("naive_cd8_leave_one_out.csv")
loo <- loo[order(loo$rho), ]; loo$dropped <- factor(loo$dropped, loo$dropped)
s3b <- ggplot(loo, aes(rho, dropped)) + geom_vline(xintercept = sens$rho[1], linetype = "dashed", colour = "grey45", linewidth = .35) +
  geom_segment(aes(x = 0, xend = rho, yend = dropped), colour = "grey70", linewidth = .4) + geom_point(colour = "#B2182B", size = 1.5) +
  scale_x_continuous(limits = c(0, 1)) + labs(x = "Spearman ρ without the donor", y = "Donor removed") + theme(axis.text.y = element_text(size = 5))
save_panel(cfg, s3b, "FigS3b", 60, 60, loo)

# Supplementary Fig. 3c  Rank-based sensitivity analyses (Spearman, Fisher-z 95% CI)
se <- sens[!grepl("leave-one-out", sens$analysis), ]; se$analysis <- factor(se$analysis, rev(se$analysis))
s3c <- ggplot(se, aes(rho, analysis)) + geom_vline(xintercept = 0, colour = "grey80", linewidth = .3) +
  geom_segment(aes(x = lo, xend = hi, yend = analysis), colour = "grey55", linewidth = .4) + geom_point(colour = "#B2182B", size = 1.6) +
  geom_text(aes(x = Inf, label = sprintf("%.2f", rho)), hjust = 1, size = 1.7, colour = "grey30") +
  scale_x_continuous(limits = c(-1, 1.15), breaks = seq(-1, 1, .5)) + labs(x = "Spearman ρ (vs mGFR)", y = NULL)
save_panel(cfg, s3c, "FigS3c", 90, 60, se)
