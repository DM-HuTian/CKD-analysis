# ============================================================
# Supplementary Fig. 12 - clinical characteristics of the 12 donors
# (a) donors ordered by measured GFR; each clinical measure as a z score across donors
# (b) difference between groups (Cliff's delta) with a two-sided exact permutation rank-sum test
# Input : SuppFig12_source_data.csv  (one row per donor)
# Output: SuppFig12_clinical_characteristics.pdf / .svg / .png  and  SuppFig12_statistics.csv
# Packages: ggplot2, patchwork (svglite optional)
# ============================================================
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
IN   <- Sys.getenv("FIG_IN",   "SuppFig12_source_data.csv")
OUT  <- Sys.getenv("FIG_OUT",  "SuppFig12_clinical_characteristics")
FONT <- Sys.getenv("FIG_FONT", "sans"); BASE <- 7
COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"; Z_LOW <- "#3C5488"; Z_HIGH <- "#B2182B"
theme_nat <- function(base = BASE) theme_classic(base_size = base, base_family = FONT) +
  theme(axis.line = element_line(linewidth = .4), axis.ticks = element_line(linewidth = .4),
        axis.text = element_text(colour = "black", size = base - 1.4), axis.title = element_text(size = base - 0.6),
        strip.background = element_blank(), panel.grid = element_blank(), plot.margin = margin(8, 4, 3, 3))

d <- read.csv(IN)
d <- d[order(-d$mGFR), ]
d$lab <- factor(paste0(sub("HIGH", "H", sub("LOW", "L", d$donor)), "\n", d$sex), paste0(sub("HIGH", "H", sub("LOW", "L", d$donor)), "\n", d$sex))
d$grp <- factor(ifelse(d$group == "HIGH", "High mGFR", "Low mGFR"), c("High mGFR", "Low mGFR"))

# ---------------------------------------------------------------- measures shown: column, label, domain, scale
spec <- list(
  c("mGFR", "Measured GFR", "Kidney", "raw"), c("eGFR_ckdepi2009", "Estimated GFR (creatinine)", "Kidney", "raw"), c("creatinine_umol_l", "Serum creatinine", "Kidney", "raw"),
  c("urea_mmol_l", "Serum urea", "Kidney", "raw"), c("uric_acid_umol_l", "Serum uric acid", "Kidney", "raw"), c("uacr_mg_g", "Urinary albumin-to-creatinine ratio", "Kidney", "log"),
  c("haemoglobin_g_dl", "Haemoglobin", "Blood count", "raw"), c("leukocytes_gpt_l", "Leukocytes", "Blood count", "raw"), c("neutrophils_gpt_l", "Neutrophils", "Blood count", "raw"),
  c("lymphocytes_gpt_l", "Lymphocytes", "Blood count", "raw"), c("monocytes_gpt_l", "Monocytes", "Blood count", "raw"), c("platelets_gpt_l", "Platelets", "Blood count", "raw"),
  c("hba1c_pct", "HbA1c", "Metabolic", "raw"), c("ldl_mmol_l", "LDL cholesterol", "Metabolic", "raw"), c("hdl_mmol_l", "HDL cholesterol", "Metabolic", "raw"),
  c("triglycerides_mmol_l", "Triglycerides", "Metabolic", "raw"),
  c("age", "Age", "Body", "raw"), c("bmi", "Body-mass index", "Body", "raw"), c("waist_cm", "Waist circumference", "Body", "raw"), c("body_fat_pct", "Body fat", "Body", "raw"),
  c("lean_mass_kg", "Lean mass*", "Body", "sex"),
  c("sbp_mmhg", "Systolic blood pressure", "Vascular", "raw"), c("dbp_mmhg", "Diastolic blood pressure", "Vascular", "raw"), c("heart_rate_per_min", "Heart rate", "Vascular", "raw"),
  c("pwv_m_s", "Pulse-wave velocity", "Vascular", "raw"),
  c("gait_speed_m_s", "Usual gait speed", "Function", "raw"), c("tug_s", "Timed up-and-go", "Function", "raw"), c("chair_rise_5x_s", "Five-times chair rise", "Function", "raw"),
  c("grip_kg", "Grip strength*", "Function", "sex"), c("tinetti", "Tinetti score", "Function", "raw"), c("mmse", "Mini-Mental State Examination", "Function", "raw"))
S <- as.data.frame(do.call(rbind, spec), stringsAsFactors = FALSE); names(S) <- c("column", "label", "domain", "scale")
dom <- unique(S$domain)
zs <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
val <- function(col, scale) { v <- d[[col]]; if (scale == "log") zs(log10(v)) else if (scale == "sex") ave(v, d$sex, FUN = zs) else zs(v) }

# ---------------------------------------------------------------- group comparison (exact permutation rank-sum test, mid-ranks)
perm_p <- function(x, y) { n1 <- length(x); N <- n1 + length(y); r <- rank(c(x, y)); mu <- n1 * (N + 1) / 2
  obs <- abs(sum(r[1:n1]) - mu); cmb <- combn(N, n1); s <- abs(colSums(matrix(r[cmb], nrow = n1)) - mu); c(p = mean(s >= obs - 1e-9), p_min = 2 / ncol(cmb)) }
cliff <- function(lo, hi) mean(sign(outer(lo, hi, "-")))                      # P(low > high) - P(low < high)
long <- do.call(rbind, lapply(seq_len(nrow(S)), function(i) data.frame(lab = d$lab, grp = d$grp, label = S$label[i], domain = S$domain[i], z = val(S$column[i], S$scale[i]))))
st <- do.call(rbind, lapply(seq_len(nrow(S)), function(i) { z <- val(S$column[i], S$scale[i]); raw <- d[[S$column[i]]]; hi <- z[d$group == "HIGH"]; lo <- z[d$group == "LOW"]; hi <- hi[!is.na(hi)]; lo <- lo[!is.na(lo)]
  p <- perm_p(hi, lo); data.frame(domain = S$domain[i], measure = sub("*", "", S$label[i], fixed = TRUE), column = S$column[i], scale = S$scale[i], n_high = length(hi), n_low = length(lo),
    mean_high = mean(raw[d$group == "HIGH"], na.rm = TRUE), mean_low = mean(raw[d$group == "LOW"], na.rm = TRUE), cliff_delta_low_vs_high = cliff(lo, hi), p_exact = p[["p"]], p_min_attainable = p[["p_min"]], label = S$label[i]) }))
stopifnot(abs(st$p_exact[st$column == "mGFR"] - 2 / 924) < 1e-12)              # reproduces P = 0.0022 for measured GFR
write.csv(st[, setdiff(names(st), "label")], file.path(dirname(OUT), "SuppFig12_statistics.csv"), row.names = FALSE)

long <- long[long$label != "Measured GFR", ]; st <- st[st$label != "Measured GFR", ]   # measured GFR is drawn as bars above the heat map
lev <- rev(setdiff(S$label, "Measured GFR")); long$label <- factor(long$label, lev); long$domain <- factor(long$domain, dom); st$label <- factor(st$label, lev); st$domain <- factor(st$domain, dom)
fp <- function(p) formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")

# ---------------------------------------------------------------- panel a: measured GFR (top) and z scores (heat map)
top_lab <- data.frame(lab = d$lab[1], grp = d$grp[1], mGFR = max(d$mGFR) / 2, text = "Measured GFR\n(mL/min/1.73 m\u00b2)")
p_top <- ggplot(d, aes(lab, mGFR)) + geom_col(aes(fill = grp), width = .72) +
  geom_text(aes(label = formatC(mGFR, format = "f", digits = 1)), vjust = -0.45, size = 1.75, family = FONT, colour = "grey15") +
  geom_text(data = top_lab, aes(x = -Inf, label = text), hjust = 1.06, size = (BASE - 1.4) / .pt, family = FONT, lineheight = .95) +
  facet_grid(. ~ grp, scales = "free_x", space = "free_x") + coord_cartesian(clip = "off") +
  scale_fill_manual(values = c("High mGFR" = COL_HIGH, "Low mGFR" = COL_LOW), guide = "none") +
  scale_x_discrete(expand = expansion(add = .5)) +                               # same x range as the tiles below, so that bars sit above their columns
  scale_y_continuous(expand = expansion(mult = c(0, .22))) + labs(x = NULL, y = NULL, tag = "a") + theme_nat() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(), strip.text = element_text(size = BASE - 0.6),
        panel.spacing.x = unit(2.2, "mm"), plot.margin = margin(8, 2, 0, 3))
p_heat <- ggplot(long, aes(lab, label, fill = z)) + geom_tile(colour = "white", linewidth = .35) +
  facet_grid(domain ~ grp, scales = "free", space = "free", switch = "y") +
  scale_fill_gradient2(low = Z_LOW, mid = "white", high = Z_HIGH, midpoint = 0, limits = c(-2.5, 2.5), oob = scales::squish, na.value = "grey82", breaks = c(-2, 0, 2), labels = c("\u22122", "0", "2"),
                       name = "z score across donors\n(grey, not available)", guide = guide_colourbar(barwidth = unit(22, "mm"), barheight = unit(1.6, "mm"), title.position = "left", title.vjust = 1)) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + theme_nat() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), strip.text.x = element_blank(), strip.placement = "outside",
        strip.text.y.left = element_text(angle = 90, size = BASE - 1.2, colour = "grey25"), axis.text.x = element_text(lineheight = .95),
        panel.spacing.x = unit(2.2, "mm"), panel.spacing.y = unit(1.3, "mm"), legend.position = "bottom", legend.title = element_text(size = BASE - 1.4, lineheight = .95),
        legend.text = element_text(size = BASE - 1.4), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0), plot.margin = margin(1, 2, 3, 3))

# ---------------------------------------------------------------- panel b: difference between groups
st$sig <- st$p_exact < 0.05
p_delta <- ggplot(st, aes(cliff_delta_low_vs_high, label)) + geom_vline(xintercept = 0, colour = "grey70", linewidth = .3) +
  geom_segment(aes(x = 0, xend = cliff_delta_low_vs_high, yend = label), colour = "grey55", linewidth = .35) +
  geom_point(aes(fill = sig), shape = 21, size = 1.5, stroke = .35, colour = "grey15") +
  geom_text(data = st[st$sig, ], aes(x = ifelse(cliff_delta_low_vs_high > 0, -.1, .1), label = fp(p_exact), hjust = ifelse(cliff_delta_low_vs_high > 0, 1, 0)),
            size = 1.75, family = FONT, colour = "grey15") +
  facet_grid(domain ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c(`TRUE` = "grey15", `FALSE` = "white"), guide = "none") +
  scale_x_continuous(limits = c(-1.08, 1.08), breaks = c(-1, 0, 1), labels = c("\u22121", "0", "1")) +
  labs(x = "Cliff's \u03b4, low versus\nhigh mGFR", y = NULL) + theme_nat() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), strip.text = element_blank(), panel.spacing.y = unit(1.3, "mm"),
        axis.title.x = element_text(lineheight = .95), plot.margin = margin(1, 4, 3, 2))

W <- 140 / 25.4; H <- 150 / 25.4
p_tag <- ggplot() + theme_void() + labs(tag = "b") + theme(plot.margin = margin(8, 4, 0, 2))
fig <- p_top + p_tag + p_heat + p_delta + plot_layout(ncol = 2, widths = c(3.1, 1), heights = c(1, 10.5)) &
  theme(plot.tag = element_text(size = 9, face = "bold", family = FONT), plot.tag.position = c(0, 1))
grDevices::cairo_pdf(paste0(OUT, ".pdf"), width = W, height = H, family = FONT); print(fig); invisible(dev.off())
png(paste0(OUT, ".png"), width = W, height = H, units = "in", res = 400); print(fig); invisible(dev.off())
if (requireNamespace("svglite", quietly = TRUE)) { svglite::svglite(paste0(OUT, ".svg"), width = W, height = H); print(fig); invisible(dev.off()) }
cat("written:", OUT, "\n")
