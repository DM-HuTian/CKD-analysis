# Figure: immune-cell composition and clinical characteristics of the 12 participants.
# (a) Spearman correlation of every immune feature with every clinical variable; (b-e) the four strongest pairs of the map.
# Input : immune_clinical_donor_table.csv, immune_clinical_correlations.csv   Output: Immune_cells_vs_clinical_data.pdf / .png / .svg
suppressPackageStartupMessages({library(ggplot2); library(ggrepel); library(patchwork)})
FONT <- Sys.getenv("FIG_FONT", "sans"); BASE <- 7; COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"; OUT <- "Immune_cells_vs_clinical_data"
D <- read.csv("immune_clinical_donor_table.csv", stringsAsFactors = FALSE); R <- read.csv("immune_clinical_correlations.csv", stringsAsFactors = FALSE)
D$lab <- sub("HIGH", "H", sub("LOW", "L", D$donor)); D$grp <- factor(ifelse(D$group == "HIGH", "High mGFR", "Low mGFR"))
tab <- function(...) { m <- matrix(c(...), ncol = 3, byrow = TRUE); data.frame(key = m[, 1], label = m[, 2], block = m[, 3], stringsAsFactors = FALSE) }
IMM <- tab("T_cells", "T cells", "Lineages\n% of all cells", "B_cells", "B cells", "Lineages\n% of all cells", "NK_cells", "NK cells", "Lineages\n% of all cells", "Monocytes", "Monocytes", "Lineages\n% of all cells",
  "Dendritic_cells", "Dendritic cells", "Lineages\n% of all cells",
  "naive_CD8", "Naive", "CD8 T cells\n% of CD8 T", "CM_CD8", "Central memory", "CD8 T cells\n% of CD8 T", "EM_CD8", "Effector memory", "CD8 T cells\n% of CD8 T", "TE_CD8", "Terminal effector", "CD8 T cells\n% of CD8 T",
  "naive_CD4", "Naive", "CD4 T cells\n% of CD4 T", "Treg_CD4", "Regulatory", "CD4 T cells\n% of CD4 T", "Tfh_CD4", "Follicular helper", "CD4 T cells\n% of CD4 T", "Th1_CD4", "Th1", "CD4 T cells\n% of CD4 T",
  "Th2_CD4", "Th2", "CD4 T cells\n% of CD4 T", "Th17_CD4", "Th17", "CD4 T cells\n% of CD4 T", "TE_CD4", "Terminal effector", "CD4 T cells\n% of CD4 T",
  "CD4_CD8_ratio", "CD4:CD8 ratio", "Other subsets\n ", "MAIT_of_T", "MAIT, % of T", "Other subsets\n ", "gd_T_of_T", "γδ T, % of T", "Other subsets\n ", "naive_B", "Naive B, % of B", "Other subsets\n ",
  "CD16_mono", "CD16+, % of monocytes", "Other subsets\n ",
  "lymphocytes_blood", "Lymphocytes", "Blood count\nroutine laboratory", "monocytes_blood", "Monocytes", "Blood count\nroutine laboratory", "MLR", "Monocyte:lymphocyte", "Blood count\nroutine laboratory",
  "NLR", "Neutrophil:lymphocyte", "Blood count\nroutine laboratory", "naive_CD8_per_uL", "Naive CD8 T per µL", "Blood count\nroutine laboratory")
CLI <- tab("mGFR", "Measured GFR", "Kidney", "eGFR", "Estimated GFR", "Kidney", "UACR_log", "Albumin:creatinine ratio", "Kidney", "age", "Age", "Demography", "female", "Female sex", "Demography",
  "BMI", "Body-mass index", "Body, bone", "body_fat", "Body fat", "Body, bone", "lean_mass_z", "Lean mass", "Body, bone", "hip_T", "Hip T-score", "Body, bone",
  "SBP", "Systolic blood pressure", "Vascular", "DBP", "Diastolic blood pressure", "Vascular", "PWV", "Pulse-wave velocity", "Vascular",
  "gait_speed", "Gait speed", "Function", "TUG", "Timed up-and-go (s)", "Function", "chair_rise", "Five chair rises (s)", "Function", "grip_z", "Grip strength", "Function", "jump_height", "Jump height", "Function",
  "Tinetti", "Tinetti score", "Function", "performance_score", "Performance score", "Function",
  "haemoglobin", "Haemoglobin", "Laboratory", "HbA1c", "HbA1c", "Laboratory", "LDL", "LDL cholesterol", "Laboratory",
  "cardiometabolic_n", "Cardiometabolic diagnoses (n)", "Diagnoses", "hypertension", "Hypertension", "Diagnoses", "atrial_fibrillation", "Atrial fibrillation", "Diagnoses", "cardiovascular_disease", "Cardiovascular disease", "Diagnoses",
  "GDS15", "Depressive symptoms (GDS-15)", "Mood,\ncognition", "MMSE", "Cognition (MMSE)", "Mood,\ncognition")
stopifnot(setequal(IMM$key, R$immune), setequal(CLI$key, R$clinical), nrow(R) == nrow(IMM) * nrow(CLI))
R$x <- factor(R$immune, IMM$key); R$y <- factor(R$clinical, rev(CLI$key))
R$xb <- factor(IMM$block[match(R$immune, IMM$key)], unique(IMM$block)); R$yb <- factor(CLI$block[match(R$clinical, CLI$key)], unique(CLI$block))
theme_nat <- function(base = BASE) theme_classic(base_size = base, base_family = FONT) +
  theme(axis.line = element_line(linewidth = .4), axis.ticks = element_line(linewidth = .4), axis.text = element_text(colour = "black", size = base - 1.4), axis.title = element_text(size = base - 0.6),
        strip.background = element_blank(), panel.grid = element_blank(), plot.margin = margin(8, 4, 3, 3))
tg <- theme(plot.tag = element_text(size = 9, face = "bold", family = FONT), plot.tag.position = c(0, 1))

# ---------------------------------------------------------------- panel a: the whole map
nsig <- sum(R$P < 0.05)
p_a <- ggplot(R, aes(x, y)) + geom_tile(aes(fill = rho), colour = "white", linewidth = .3) +
  geom_point(data = R[R$P < 0.05, ], size = .6, colour = "black") +
  geom_tile(data = R[R$immune == "naive_CD8" & R$clinical == "mGFR", ], fill = NA, colour = "black", linewidth = .5) +
  facet_grid(yb ~ xb, scales = "free", space = "free") +
  scale_fill_gradient2(low = "#762A83", mid = "#F7F7F7", high = "#1B7837", midpoint = 0, limits = c(-1, 1), breaks = c(-1, -.5, 0, .5, 1), labels = c("−1", "−0.5", "0", "0.5", "1"), name = "Spearman ρ",
                       guide = guide_colourbar(barwidth = unit(30, "mm"), barheight = unit(1.8, "mm"), title.position = "left", title.vjust = 1, ticks.colour = "grey30", frame.colour = "grey30", frame.linewidth = .25)) +
  scale_x_discrete(labels = setNames(IMM$label, IMM$key), expand = c(0, 0)) + scale_y_discrete(labels = setNames(CLI$label, CLI$key), expand = c(0, 0)) +
  labs(x = NULL, y = NULL, caption = sprintf("Dot: P < 0.05 without correction for multiple testing (%d of %d pairs; about %d expected by chance).\nFrame: the pre-specified pair of the manuscript. 12 participants (10 or 11 where values are missing).",
                                             nsig, nrow(R), round(0.05 * nrow(R)))) +
  theme_nat() + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5), panel.spacing = unit(1.1, "mm"),
        strip.text.x = element_text(size = BASE - 1.2, colour = "grey15", lineheight = .95, margin = margin(0, 0, 1.5, 0)), strip.text.y = element_text(angle = 0, hjust = 0, size = BASE - 1.2, colour = "grey15", lineheight = .95, margin = margin(0, 0, 0, 1.5)),
        strip.clip = "off", legend.position = "bottom", legend.justification = c(0, 0), legend.title = element_text(size = BASE - 1), legend.text = element_text(size = BASE - 1.4), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-2, 0, 0, 0), plot.caption = element_text(hjust = 0, size = BASE - 1.4, colour = "grey20", lineheight = 1.05, margin = margin(2, 0, 0, 0)), plot.caption.position = "plot",
        plot.margin = margin(8, 2, 2, 3))

# ---------------------------------------------------------------- panels b-e: the four strongest pairs (smallest permutation P)
top <- R[order(R$P), ][1:4, ]; top <- top[order(!(top$immune == "naive_CD8" & top$clinical == "mGFR")), ]      # the pre-specified pair first
AX <- c(mGFR = "Measured GFR (mL/min/1.73 m²)", PWV = "Pulse-wave velocity (m/s)", BMI = "Body-mass index (kg/m²)", naive_CD8 = "Naive CD8 T cells\n(% of CD8 T cells)",
        MLR = "Monocyte:lymphocyte\nratio (blood count)", T_cells = "T cells\n(% of all cells)", gd_T_of_T = "γδ T cells\n(% of T cells)")
stopifnot(all(c(top$immune, top$clinical) %in% names(AX)))
fp <- function(p) formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")
sc <- function(i, legend = FALSE) { xv <- top$clinical[i]; yv <- top$immune[i]; d <- D[!is.na(D[[xv]]) & !is.na(D[[yv]]), ]; stopifnot(nrow(d) == top$n[i])
  ggplot(d, aes(.data[[xv]], .data[[yv]])) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey70", linewidth = .35) +
    geom_point(aes(fill = grp), shape = 21, size = 1.7, colour = "white", stroke = .3) +
    geom_text_repel(aes(label = lab), size = 1.6, family = FONT, colour = "grey20", segment.size = .2, segment.colour = "grey55", min.segment.length = .2, box.padding = .15, point.padding = .1, seed = 3, max.overlaps = Inf) +
    scale_fill_manual(values = c("High mGFR" = COL_HIGH, "Low mGFR" = COL_LOW), name = NULL) + scale_y_continuous(expand = expansion(mult = c(.08, .12))) + scale_x_continuous(expand = expansion(mult = c(.13, .08))) +
    labs(x = AX[[xv]], y = AX[[yv]], subtitle = sub("-", "−", sprintf("ρ = %.2f, P = %s, n = %d", top$rho[i], fp(top$P[i]), top$n[i]), fixed = TRUE)) + theme_nat() +
    theme(plot.subtitle = element_text(size = BASE - 1.4, colour = "grey20", hjust = 1, margin = margin(0, 0, 1, 0)), axis.title.y = element_text(lineheight = .95), legend.position = if (legend) c(.99, .01) else "none", legend.justification = c(1, 0),
          legend.key.size = unit(2.4, "mm"), legend.text = element_text(size = BASE - 1.6), legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0), legend.spacing.x = unit(.4, "mm"), plot.margin = margin(8, 3, 2, 8)) }
right <- wrap_elements(full = sc(1, TRUE) + labs(tag = "b") + tg) / wrap_elements(full = sc(2) + labs(tag = "c") + tg) / wrap_elements(full = sc(3) + labs(tag = "d") + tg) / wrap_elements(full = sc(4) + labs(tag = "e") + tg)
fig <- wrap_elements(full = p_a + labs(tag = "a") + tg) + right + plot_layout(widths = c(131, 52))

W <- 183 / 25.4; H <- 138 / 25.4
grDevices::cairo_pdf(paste0(OUT, ".pdf"), width = W, height = H, family = FONT); print(fig); invisible(dev.off())
png(paste0(OUT, ".png"), width = W, height = H, units = "in", res = 400); print(fig); invisible(dev.off())
if (requireNamespace("svglite", quietly = TRUE)) { svglite::svglite(paste0(OUT, ".svg"), width = W, height = H); print(fig); invisible(dev.off()) }
cat("written:", OUT, "| pairs shown in b-e:", paste(top$immune, top$clinical, sep = " ~ ", collapse = "; "), "\n")
