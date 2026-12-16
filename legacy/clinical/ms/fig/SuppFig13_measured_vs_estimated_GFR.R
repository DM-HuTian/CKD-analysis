# ============================================================
# Supplementary Fig. 13 - measured versus creatinine-based estimated GFR, and the naive CD8 fraction against each
# (a) eGFR against mGFR; (b) difference eGFR - mGFR; (c) naive fraction of CD8 T cells against mGFR and against eGFR
# Input : SuppFig13_source_data.csv  (one row per donor; eGFR is missing for the donor without serum creatinine)
# Output: SuppFig13_measured_vs_estimated_GFR.pdf / .svg / .png  and  SuppFig13_statistics.csv
# Packages: glmmTMB, ggplot2, ggrepel, patchwork (svglite optional)
# ============================================================
suppressPackageStartupMessages({library(glmmTMB); library(ggplot2); library(ggrepel); library(patchwork)})
IN   <- Sys.getenv("FIG_IN",   "SuppFig13_source_data.csv")
OUT  <- Sys.getenv("FIG_OUT",  "SuppFig13_measured_vs_estimated_GFR")
FONT <- Sys.getenv("FIG_FONT", "sans"); BASE <- 7
COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
theme_nat <- function(base = BASE) theme_classic(base_size = base, base_family = FONT) +
  theme(axis.line = element_line(linewidth = .4), axis.ticks = element_line(linewidth = .4),
        axis.text = element_text(colour = "black", size = base - 1.4), axis.title = element_text(size = base - 0.6),
        strip.background = element_blank(), panel.grid = element_blank(), plot.margin = margin(8, 4, 3, 3))

d <- read.csv(IN); d$lab <- sub("HIGH", "H", sub("LOW", "L", d$donor)); d$grp <- factor(ifelse(d$group == "HIGH", "High mGFR", "Low mGFR"))
e <- d[!is.na(d$eGFR_ckdepi2009), ]; e$frac <- 100 * e$naive_CD8 / e$CD8_T
CUT <- c(15, 30, 45, 60, 90)                                                  # KDIGO GFR category boundaries
kd <- function(g) as.character(cut(g, c(0, CUT, Inf), c("G5", "G4", "G3b", "G3a", "G2", "G1"), right = FALSE))

# ---------------------------------------------------------------- statistics
agree <- function(x, lab) { df <- x - e$mGFR; r <- x / e$mGFR
  data.frame(analysis = paste("Agreement with measured GFR:", lab), n_donors = nrow(e), spearman_rho = cor(x, e$mGFR, method = "spearman"), bias_mean = mean(df), bias_sd = sd(df),
             loa_low = mean(df) - 1.96 * sd(df), loa_high = mean(df) + 1.96 * sd(df), n_within_30pct = sum(abs(r - 1) <= .30), n_same_kdigo_category = sum(kd(x) == kd(e$mGFR)),
             n_estimated_above_measured = sum(df > 0), bias_mean_high_mGFR = mean(df[e$group == "HIGH"]), bias_mean_low_mGFR = mean(df[e$group == "LOW"]),
             odds_ratio = NA, ci95_low = NA, ci95_high = NA, p = NA) }
bb <- function(v, lab) { m <- glmmTMB(as.formula(sprintf("cbind(naive_CD8, CD8_T - naive_CD8) ~ I(%s / 10) + depth_batch", v)), family = betabinomial(), data = e)
  co <- summary(m)$coefficients$cond[2, ]
  data.frame(analysis = paste("Naive CD8 / CD8 per 10 mL/min/1.73 m2 higher", lab), n_donors = nrow(e), spearman_rho = cor(e$frac, e[[v]], method = "spearman"), bias_mean = NA, bias_sd = NA, loa_low = NA, loa_high = NA,
             n_within_30pct = NA, n_same_kdigo_category = NA, n_estimated_above_measured = NA, bias_mean_high_mGFR = NA, bias_mean_low_mGFR = NA,
             odds_ratio = exp(co[[1]]), ci95_low = exp(co[[1]] - 1.96 * co[[2]]), ci95_high = exp(co[[1]] + 1.96 * co[[2]]), p = co[[4]]) }
R <- rbind(agree(e$eGFR_ckdepi2009, "CKD-EPI 2009 creatinine equation"), agree(e$eGFR_ckdepi2021, "CKD-EPI 2021 creatinine equation"),
           bb("mGFR", "measured GFR"), bb("eGFR_ckdepi2009", "estimated GFR (CKD-EPI 2009)"), bb("eGFR_ckdepi2021", "estimated GFR (CKD-EPI 2021)"))
write.csv(R, file.path(dirname(OUT), "SuppFig13_statistics.csv"), row.names = FALSE)
fp <- function(p) formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")
sg <- function(v, d = 1) paste0(ifelse(v < 0, "\u2212", "+"), formatC(abs(v), format = "f", digits = d))

# ---------------------------------------------------------------- panel a: eGFR against mGFR
LIM <- c(0, 108); band <- data.frame(x = seq(0, 108, 1)); band$lo <- .7 * band$x; band$hi <- pmin(1.3 * band$x, LIM[2])
fills <- scale_fill_manual(values = c("High mGFR" = COL_HIGH, "Low mGFR" = COL_LOW), name = NULL)
p_a <- ggplot(e, aes(mGFR, eGFR_ckdepi2009)) +
  geom_ribbon(data = band, aes(x, ymin = lo, ymax = hi), fill = "grey93", inherit.aes = FALSE) +
  geom_vline(xintercept = CUT, colour = "grey85", linewidth = .25) + geom_hline(yintercept = CUT, colour = "grey85", linewidth = .25) +
  annotate("segment", x = 0, y = 0, xend = LIM[2], yend = LIM[2], colour = "grey45", linewidth = .35, linetype = "22") +
  geom_point(aes(fill = grp), shape = 21, size = 2, colour = "white", stroke = .3) +
  geom_text_repel(aes(label = lab), size = 1.75, family = FONT, colour = "grey20", segment.size = .2, segment.colour = "grey55", min.segment.length = .15, box.padding = .22, point.padding = .12, seed = 4,
                  nudge_x = ifelse(e$eGFR_ckdepi2009 >= e$mGFR, -5, 5), nudge_y = ifelse(e$eGFR_ckdepi2009 >= e$mGFR, 4, -4)) +   # labels away from the line of identity
  annotate("label", x = 1, y = 107, hjust = 0, vjust = 1, size = 1.85, family = FONT, colour = "grey20", lineheight = 1.05, fill = "white", label.size = 0, label.padding = unit(.6, "mm"),
           label = sprintf("n = %d; Spearman \u03c1 = %.2f\nwithin \u00b130%%: %d of %d\nsame KDIGO category: %d of %d", nrow(e), R$spearman_rho[1], R$n_within_30pct[1], nrow(e), R$n_same_kdigo_category[1], nrow(e))) +
  fills + scale_x_continuous(breaks = c(0, CUT), expand = c(0, 0)) + scale_y_continuous(breaks = c(0, CUT), expand = c(0, 0)) + coord_cartesian(xlim = LIM, ylim = LIM, clip = "off") +
  labs(x = "Measured GFR (mL/min/1.73 m\u00b2)", y = "Estimated GFR, CKD-EPI 2009\n(mL/min/1.73 m\u00b2)") + theme_nat() +
  theme(legend.position = c(.995, .15), legend.justification = c(1, 0), legend.margin = margin(0, 0, 0, 0), legend.spacing.x = unit(.5, "mm"), legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = BASE - 1.4), legend.background = element_blank(),
        axis.title.y = element_text(lineheight = .95))

# ---------------------------------------------------------------- panel b: difference
e$diff <- e$eGFR_ckdepi2009 - e$mGFR; lines <- data.frame(y = c(R$loa_low[1], R$bias_mean[1], R$loa_high[1]), lt = c("22", "solid", "22"))
p_b <- ggplot(e, aes(mGFR, diff)) + geom_hline(yintercept = 0, colour = "grey75", linewidth = .3) +
  geom_hline(data = lines, aes(yintercept = y, linetype = lt), colour = "grey30", linewidth = .35) + scale_linetype_identity() +
  geom_point(aes(fill = grp), shape = 21, size = 2, colour = "white", stroke = .3) +
  geom_text_repel(aes(label = lab), size = 1.75, family = FONT, colour = "grey20", segment.size = .2, segment.colour = "grey55", min.segment.length = .15, box.padding = .22, point.padding = .12, seed = 4) +
  annotate("text", x = LIM[2] + 1.5, y = lines$y, hjust = 0, vjust = .5, size = 1.75, family = FONT, colour = "grey20", label = sg(lines$y)) +
  fills + guides(fill = "none") + scale_x_continuous(breaks = c(0, CUT), expand = c(0, 0)) + coord_cartesian(xlim = LIM, ylim = c(-19, 29), clip = "off") +
  scale_y_continuous(labels = function(v) sub("-", "\u2212", v, fixed = TRUE)) +
  labs(x = "Measured GFR (mL/min/1.73 m\u00b2)", y = "Estimated minus measured GFR\n(mL/min/1.73 m\u00b2)") + theme_nat() +
  theme(axis.title.y = element_text(lineheight = .95), plot.margin = margin(8, 14, 3, 3))

# ---------------------------------------------------------------- panel c: naive CD8 fraction against each
facs <- c("Measured GFR", "Estimated GFR, CKD-EPI 2009")
l <- rbind(data.frame(e[, c("lab", "grp", "frac", "CD8_T")], gfr = e$mGFR, which = facs[1]), data.frame(e[, c("lab", "grp", "frac", "CD8_T")], gfr = e$eGFR_ckdepi2009, which = facs[2]))
l$which <- factor(l$which, facs)
txt <- data.frame(which = factor(facs, facs), label = sprintf("Spearman \u03c1 = %.2f\nOdds ratio per 10 mL/min/1.73 m\u00b2: %.2f\n(95%% CI %.2f to %.2f), P = %s", R$spearman_rho[3:4], R$odds_ratio[3:4], R$ci95_low[3:4], R$ci95_high[3:4],
                                                             sapply(R$p[3:4], fp)))
p_c <- ggplot(l, aes(gfr, frac)) + geom_point(aes(fill = grp, size = CD8_T), shape = 21, colour = "white", stroke = .3, alpha = .95) +
  geom_text_repel(aes(label = lab), size = 1.75, family = FONT, colour = "grey20", segment.size = .2, segment.colour = "grey55", min.segment.length = .2, box.padding = .2, point.padding = .15, seed = 4) +
  geom_text(data = txt, aes(x = 2, y = 66, label = label), hjust = 0, vjust = 1, size = 1.85, family = FONT, colour = "grey20", lineheight = 1.05, inherit.aes = FALSE) +
  facet_wrap(~ which, nrow = 1) + fills + guides(fill = "none") + scale_size_area(max_size = 3.8, breaks = c(50, 250, 1000), name = "CD8 T cells",
                                                                                 guide = guide_legend(override.aes = list(fill = "grey60", colour = "white"))) +
  scale_x_continuous(breaks = c(0, CUT), expand = c(0, 0)) + coord_cartesian(xlim = LIM, ylim = c(0, 66), clip = "off") + scale_y_continuous(expand = c(0, 0), breaks = seq(0, 60, 20)) +
  labs(x = "GFR (mL/min/1.73 m\u00b2)", y = "Naive CD8 T cells (% of CD8 T cells)") + theme_nat() +
  theme(strip.text = element_text(size = BASE - 0.6), panel.spacing.x = unit(5, "mm"), legend.position = "right", legend.key.size = unit(3, "mm"),
        legend.title = element_text(size = BASE - 1.4), legend.text = element_text(size = BASE - 1.4), legend.margin = margin(0, 0, 0, 0))

W <- 140 / 25.4; H <- 118 / 25.4
fig <- (p_a + p_b) / p_c + plot_layout(heights = c(1.12, 1)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 9, face = "bold", family = FONT), plot.tag.position = c(0, 1))
grDevices::cairo_pdf(paste0(OUT, ".pdf"), width = W, height = H, family = FONT); print(fig); invisible(dev.off())
png(paste0(OUT, ".png"), width = W, height = H, units = "in", res = 400); print(fig); invisible(dev.off())
if (requireNamespace("svglite", quietly = TRUE)) { svglite::svglite(paste0(OUT, ".svg"), width = W, height = H); print(fig); invisible(dev.off()) }
cat("written:", OUT, "\n")
