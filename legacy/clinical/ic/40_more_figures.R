# More figures for the immune-cell x clinical-data analysis (12 participants; exploratory).
# Fig2: naive fraction of CD8 T cells against each clinical parameter; Fig3: kidney function and the naive T-cell compartment;
# Fig4: arterial stiffness, balance and the monocyte-lymphocyte balance; Fig5: how much of the map is chance; Fig6: the map after accounting for measured GFR.
# Input : immune_clinical_donor_table.csv, immune_clinical_correlations.csv (written by the statistics script)
# Output: Fig2 ... Fig6 as .pdf and .png, and immune_clinical_per_variable_test.csv
suppressPackageStartupMessages({library(ggplot2); library(ggrepel); library(patchwork)})
FONT <- Sys.getenv("FIG_FONT", "sans"); BASE <- 7; COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
D <- read.csv("immune_clinical_donor_table.csv", stringsAsFactors = FALSE); R <- read.csv("immune_clinical_correlations.csv", stringsAsFactors = FALSE)
D$lab <- sub("HIGH", "H", sub("LOW", "L", D$donor)); D$grp <- factor(ifelse(D$group == "HIGH", "High mGFR", "Low mGFR"))
D$MLR_scRNA <- D$n_mono / (D$n_T + D$n_B + D$n_NK)                                   # monocyte-to-lymphocyte ratio in the single-cell data
tab <- function(...) { m <- matrix(c(...), ncol = 4, byrow = TRUE); data.frame(key = m[, 1], label = m[, 2], block = m[, 3], full = m[, 4], stringsAsFactors = FALSE) }
B1 <- "Lineages\n% of all cells"; B2 <- "CD8 T cells\n% of CD8 T"; B3 <- "CD4 T cells\n% of CD4 T"; B4 <- "Other subsets\n "; B5 <- "Blood count\nroutine laboratory"
IMM <- tab("T_cells", "T cells", B1, "T cells", "B_cells", "B cells", B1, "B cells", "NK_cells", "NK cells", B1, "NK cells", "Monocytes", "Monocytes", B1, "Monocytes", "Dendritic_cells", "Dendritic cells", B1, "Dendritic cells",
  "naive_CD8", "Naive", B2, "Naive CD8", "CM_CD8", "Central memory", B2, "Central memory CD8", "EM_CD8", "Effector memory", B2, "Effector memory CD8", "TE_CD8", "Terminal effector", B2, "Terminal effector CD8",
  "naive_CD4", "Naive", B3, "Naive CD4", "Treg_CD4", "Regulatory", B3, "Regulatory CD4", "Tfh_CD4", "Follicular helper", B3, "Follicular helper CD4", "Th1_CD4", "Th1", B3, "Th1", "Th2_CD4", "Th2", B3, "Th2",
  "Th17_CD4", "Th17", B3, "Th17", "TE_CD4", "Terminal effector", B3, "Terminal effector CD4",
  "CD4_CD8_ratio", "CD4:CD8 ratio", B4, "CD4:CD8 ratio", "MAIT_of_T", "MAIT, % of T", B4, "MAIT", "gd_T_of_T", "γδ T, % of T", B4, "γδ T", "naive_B", "Naive B, % of B", B4, "Naive B",
  "CD16_mono", "CD16+, % of monocytes", B4, "CD16+ monocytes",
  "lymphocytes_blood", "Lymphocytes", B5, "Lymphocyte count", "monocytes_blood", "Monocytes", B5, "Monocyte count", "MLR", "Monocyte:lymphocyte", B5, "Monocyte:lymphocyte ratio",
  "NLR", "Neutrophil:lymphocyte", B5, "Neutrophil:lymphocyte ratio", "naive_CD8_per_uL", "Naive CD8 T per µL", B5, "Naive CD8 per µL")
CLI <- tab("mGFR", "Measured GFR", "Kidney", "", "eGFR", "Estimated GFR", "Kidney", "", "UACR_log", "Albumin:creatinine ratio", "Kidney", "", "age", "Age", "Demography", "", "female", "Female sex", "Demography", "",
  "BMI", "Body-mass index", "Body, bone", "", "body_fat", "Body fat", "Body, bone", "", "lean_mass_z", "Lean mass", "Body, bone", "", "hip_T", "Hip T-score", "Body, bone", "",
  "SBP", "Systolic blood pressure", "Vascular", "", "DBP", "Diastolic blood pressure", "Vascular", "", "PWV", "Pulse-wave velocity", "Vascular", "",
  "gait_speed", "Gait speed", "Function", "", "TUG", "Timed up-and-go (s)", "Function", "", "chair_rise", "Five chair rises (s)", "Function", "", "grip_z", "Grip strength", "Function", "", "jump_height", "Jump height", "Function", "",
  "Tinetti", "Tinetti score", "Function", "", "performance_score", "Performance score", "Function", "",
  "haemoglobin", "Haemoglobin", "Laboratory", "", "HbA1c", "HbA1c", "Laboratory", "", "LDL", "LDL cholesterol", "Laboratory", "",
  "cardiometabolic_n", "Cardiometabolic diagnoses (n)", "Diagnoses", "", "hypertension", "Hypertension", "Diagnoses", "", "atrial_fibrillation", "Atrial fibrillation", "Diagnoses", "", "cardiovascular_disease", "Cardiovascular disease", "Diagnoses", "",
  "GDS15", "Depressive symptoms (GDS-15)", "Mood,\ncognition", "", "MMSE", "Cognition (MMSE)", "Mood,\ncognition", "")
stopifnot(setequal(IMM$key, R$immune), setequal(CLI$key, R$clinical), nrow(R) == nrow(IMM) * nrow(CLI))
AX <- c(mGFR = "Measured GFR (mL/min/1.73 m²)", SBP = "Systolic blood pressure (mmHg)", BMI = "Body-mass index (kg/m²)", gait_speed = "Gait speed (m/s)", TUG = "Timed up-and-go (s)", chair_rise = "Five chair rises (s)",
  grip_z = "Grip strength (SD within sex)", jump_height = "Jump height (cm)", Tinetti = "Tinetti score", body_fat = "Body fat (%)", lean_mass_z = "Lean mass (SD within sex)", hip_T = "Hip T-score", PWV = "Pulse-wave velocity (m/s)",
  naive_CD8 = "Naive CD8 T cells\n(% of CD8 T cells)", naive_CD4 = "Naive CD4 T cells\n(% of CD4 T cells)", naive_CD8_per_uL = "Naive CD8 T cells\nper µL of blood", MLR = "Monocyte:lymphocyte\nratio (blood count)",
  T_cells = "T cells\n(% of all cells)", Monocytes = "Monocytes\n(% of all cells)", NLR = "Neutrophil:lymphocyte\nratio (blood count)", MLR_scRNA = "Monocyte:lymphocyte\nratio (scRNA-seq)")
theme_nat <- function(base = BASE) theme_classic(base_size = base, base_family = FONT) +
  theme(axis.line = element_line(linewidth = .4), axis.ticks = element_line(linewidth = .4), axis.text = element_text(colour = "black", size = base - 1.4), axis.title = element_text(size = base - 0.6),
        strip.background = element_blank(), panel.grid = element_blank(), plot.margin = margin(8, 4, 3, 3))
tg <- theme(plot.tag = element_text(size = 9, face = "bold", family = FONT), plot.tag.position = c(0, 1))
fp <- function(p) formatC(signif(p, 2), format = "fg", digits = 2, flag = "#"); mn <- function(s) gsub("-", "−", s, fixed = TRUE)
save_fig <- function(fig, name, w, h) { grDevices::cairo_pdf(paste0(name, ".pdf"), width = w / 25.4, height = h / 25.4, family = FONT); print(fig); invisible(dev.off())
  png(paste0(name, ".png"), width = w / 25.4, height = h / 25.4, units = "in", res = 400); print(fig); invisible(dev.off()); cat("written:", name, "\n") }
# one scatter panel: clinical variable k on x, immune feature i on y; statistics from the correlation table
sc <- function(k, i, legend = FALSE, partial = FALSE, logy = FALSE, ylim = NULL, note = NULL, identity = FALSE) {
  d <- D[!is.na(D[[k]]) & !is.na(D[[i]]), ]; s <- R[R$immune == i & R$clinical == k, ]
  txt <- if (!is.null(note)) note else { stopifnot(nrow(s) == 1, s$n == nrow(d)); sprintf("ρ = %.2f, P = %s%s", s$rho, fp(s$P), if (nrow(d) < 12) sprintf(", n = %d", nrow(d)) else "") }
  if (partial && is.null(note) && !is.na(s$rho_given_mGFR)) txt <- paste0(txt, sprintf("\ngiven mGFR: ρ = %.2f", s$rho_given_mGFR))
  p <- ggplot(d, aes(.data[[k]], .data[[i]])) +
    (if (identity) geom_abline(slope = 1, intercept = 0, colour = "grey70", linewidth = .35, linetype = "22") else geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey70", linewidth = .35)) +
    geom_point(aes(fill = grp), shape = 21, size = 1.7, colour = "white", stroke = .3) +
    geom_text_repel(aes(label = lab), size = 1.6, family = FONT, colour = "grey20", segment.size = .2, segment.colour = "grey55", min.segment.length = .2, box.padding = .15, point.padding = .1, seed = 3, max.overlaps = Inf) +
    scale_fill_manual(values = c("High mGFR" = COL_HIGH, "Low mGFR" = COL_LOW), name = NULL) + scale_x_continuous(expand = expansion(mult = c(.13, .08)), labels = function(v) ifelse(is.na(v), "", mn(format(v, trim = TRUE)))) +
    labs(x = AX[[k]], y = AX[[i]], subtitle = mn(txt)) + theme_nat() +
    theme(plot.subtitle = element_text(size = BASE - 1.4, colour = "grey20", hjust = 1, lineheight = 1, margin = margin(0, 0, 1, 0)), axis.title.y = element_text(lineheight = .95), legend.position = if (legend) c(.99, .01) else "none",
          legend.justification = c(1, 0), legend.key.size = unit(2.4, "mm"), legend.text = element_text(size = BASE - 1.6), legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0), legend.spacing.x = unit(.4, "mm"), plot.margin = margin(8, 6, 2, 8))
  p + if (logy) scale_y_log10(expand = expansion(mult = c(.08, .12))) else scale_y_continuous(limits = ylim, expand = expansion(mult = c(.08, .12))) }

# ---------------------------------------------------------------- Fig2: the naive fraction of CD8 T cells against each clinical parameter
PAR <- c("mGFR", "SBP", "BMI", "gait_speed", "TUG", "chair_rise", "grip_z", "jump_height", "Tinetti", "body_fat", "lean_mass_z", "hip_T")
f2 <- wrap_plots(lapply(seq_along(PAR), function(j) { p <- sc(PAR[j], "naive_CD8", legend = j == 1, partial = TRUE, ylim = c(0, 50)); if ((j - 1) %% 4 == 0) p else p + labs(y = NULL) }), ncol = 4)
save_fig(f2, "Fig2_naive_CD8_vs_clinical_parameters", 183, 132)

# ---------------------------------------------------------------- Fig3: kidney function and the naive T-cell compartment
L <- R[R$immune == "naive_CD8", ]; L$lab <- CLI$label[match(L$clinical, CLI$key)]; L$lab <- factor(L$lab, L$lab[order(L$rho)])
p3d <- ggplot(L, aes(y = lab)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) + geom_segment(aes(x = 0, xend = rho, yend = lab), colour = "grey78", linewidth = .35) +
  geom_point(aes(x = rho_given_mGFR, shape = "After accounting for measured GFR"), colour = "grey35", size = 1.35, stroke = .4, na.rm = TRUE) + geom_point(aes(x = rho, shape = "Spearman ρ"), colour = "grey10", size = 1.5) +
  geom_text(data = L[L$P < 0.05, ], aes(x = rho, label = "*"), nudge_x = .045, vjust = .78, size = 2.6, family = FONT) +
  scale_shape_manual(values = c("Spearman ρ" = 16, "After accounting for measured GFR" = 1), breaks = c("Spearman ρ", "After accounting for measured GFR"), name = NULL) +
  scale_x_continuous(limits = c(-.75, .75), breaks = seq(-.5, .5, .25), labels = function(v) mn(format(v))) +
  labs(x = "Spearman ρ with the naive fraction of CD8 T cells", y = NULL, caption = "* P < 0.05 without correction for multiple testing") + theme_nat() +
  theme(legend.position = "top", legend.justification = c(0, 0), legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = BASE - 1.4), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -6, 0),
        plot.caption = element_text(hjust = 0, size = BASE - 1.4, colour = "grey20"), plot.margin = margin(8, 4, 2, 6))
f3 <- (wrap_elements(full = sc("mGFR", "naive_CD8", legend = TRUE) + labs(tag = "a") + tg) / wrap_elements(full = sc("mGFR", "naive_CD4") + labs(tag = "b") + tg) /
       wrap_elements(full = sc("mGFR", "naive_CD8_per_uL", logy = TRUE) + labs(tag = "c") + tg)) | wrap_elements(full = p3d + labs(tag = "d") + tg)
save_fig(f3 + plot_layout(widths = c(1, 1.5)), "Fig3_kidney_function_and_naive_T_cells", 183, 122)

# ---------------------------------------------------------------- Fig4: arterial stiffness, balance and the monocyte-lymphocyte balance
k <- D[!is.na(D$MLR), ]; agree <- cor(k$MLR, k$MLR_scRNA, method = "spearman")
D$MLR_x <- D$MLR; AX[["MLR_x"]] <- "Monocyte:lymphocyte ratio (blood count)"
P4 <- list(sc("PWV", "MLR", legend = TRUE, partial = TRUE), sc("PWV", "T_cells", partial = TRUE), sc("PWV", "Monocytes", partial = TRUE), sc("Tinetti", "NLR", partial = TRUE), sc("Tinetti", "Monocytes", partial = TRUE),
           sc("MLR_x", "MLR_scRNA", note = sprintf("Same quantity, two measurements\nρ = %.2f, n = %d", agree, nrow(k)), identity = TRUE))
f4 <- wrap_plots(lapply(seq_along(P4), function(j) wrap_elements(full = P4[[j]] + labs(tag = letters[j]) + tg)), ncol = 3)
save_fig(f4, "Fig4_arterial_stiffness_balance_and_monocytes", 183, 104)

# ---------------------------------------------------------------- Fig5: how much of the map is chance
# clinical records are permuted across donors as a block (10,000 times; same permutations as in the statistics script)
I <- as.matrix(D[, IMM$key]); C <- as.matrix(D[, CLI$key])
stat <- function(Cm) { r <- suppressWarnings(cor(I, Cm, method = "spearman", use = "pairwise.complete.obs")); n <- crossprod(!is.na(I), !is.na(Cm)); p <- 2 * pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2); c(sum(p < 0.05), apply(abs(r), 2, max)) }
obs <- stat(C); set.seed(20261124); NP <- 1e4; nul <- t(replicate(NP, stat(C[sample.int(12), , drop = FALSE])))
H <- data.frame(n = nul[, 1]); q <- quantile(H$n, c(.025, .5, .975)); pg <- (1 + sum(H$n >= obs[1])) / (NP + 1)
p5a <- ggplot(H, aes(n)) + geom_histogram(binwidth = 2, boundary = 0, fill = "grey80", colour = "white", linewidth = .2) + geom_vline(xintercept = obs[1], colour = COL_LOW, linewidth = .6) +
  annotate("text", x = 55, y = Inf, vjust = 1.3, hjust = 0, size = 2.1, family = FONT, colour = "grey15", lineheight = 1.05,
           label = sprintf("Observed: %d pairs\nBy chance: median %d\n(95%% range %d to %d)\nP = %.2f", obs[1], q[2], q[1], q[3], pg)) +
  scale_y_continuous(expand = expansion(mult = c(0, .06))) + labs(x = sprintf("Pairs passing the nominal 5%% threshold\n(of %d; clinical records shuffled %s times)", nrow(R), format(NP, big.mark = ",")), y = "Number of shuffles") + theme_nat()
# per clinical variable: the strongest of the 26 immune correlations against the strongest correlation obtained by chance
V <- data.frame(clinical = CLI$key, label = CLI$label, strongest_abs_rho = obs[-1], chance_95th_percentile = apply(nul[, -1], 2, quantile, .95), P_strongest_of_26 = (1 + colSums(sweep(nul[, -1], 2, obs[-1] - 1e-12, ">="))) / (NP + 1))
best <- do.call(rbind, lapply(CLI$key, function(kk) { s <- R[R$clinical == kk, ]; s[which.max(abs(s$rho)), c("immune", "rho", "n")] })); V$strongest_immune_feature <- IMM$full[match(best$immune, IMM$key)]; V$rho <- best$rho; V$n <- best$n
stopifnot(all(abs(abs(V$rho) - V$strongest_abs_rho) < 1e-9)); write.csv(V[, c("clinical", "strongest_immune_feature", "n", "rho", "chance_95th_percentile", "P_strongest_of_26")], "immune_clinical_per_variable_test.csv", row.names = FALSE)
V$y <- factor(V$label, rev(V$label)); V$txt <- mn(sprintf("%s (%+.2f), P = %s", V$strongest_immune_feature, V$rho, fp(V$P_strongest_of_26)))
p5b <- ggplot(V, aes(y = y)) + geom_segment(aes(x = 0, xend = chance_95th_percentile, yend = y), colour = "grey88", linewidth = 2.1) +
  geom_point(aes(x = strongest_abs_rho, colour = P_strongest_of_26 < 0.05), size = 1.5) + geom_text(aes(x = 1.04, label = txt), hjust = 0, size = 1.95, family = FONT, colour = "grey15") +
  annotate("text", x = 1.04, y = nrow(V) + 1.1, hjust = 0, size = 1.95, family = FONT, fontface = "bold", colour = "grey15", label = "Strongest immune feature (ρ), P for the strongest of 26") +
  scale_colour_manual(values = c(`TRUE` = COL_LOW, `FALSE` = "grey20"), guide = "none") + scale_x_continuous(breaks = seq(0, 1, .25), expand = c(0, 0)) + coord_cartesian(xlim = c(0, 1), ylim = c(1, nrow(V)), clip = "off") +
  labs(x = "Strongest |ρ| among the 26 immune features\n(grey bar: what chance alone reaches in 95% of shuffles)", y = NULL) + theme_nat() + theme(plot.margin = unit(c(6, 62, 1, 1), "mm"))
save_fig(wrap_elements(full = p5a + labs(tag = "a") + tg) + wrap_elements(full = p5b + labs(tag = "b") + tg) + plot_layout(widths = c(1, 2.35)), "Fig5_how_much_is_chance", 183, 108)

# ---------------------------------------------------------------- Fig6: the map after accounting for measured GFR (partial Spearman correlation)
Q <- R[!R$clinical %in% c("mGFR", "eGFR"), ]; Q$x <- factor(Q$immune, IMM$key); Q$y <- factor(Q$clinical, rev(CLI$key))
Q$xb <- factor(IMM$block[match(Q$immune, IMM$key)], unique(IMM$block)); Q$yb <- factor(CLI$block[match(Q$clinical, CLI$key)], unique(CLI$block))
f6 <- ggplot(Q, aes(x, y)) + geom_tile(aes(fill = rho_given_mGFR), colour = "white", linewidth = .3) + geom_point(data = Q[Q$P_given_mGFR < 0.05, ], size = .6, colour = "black") +
  facet_grid(yb ~ xb, scales = "free", space = "free") +
  scale_fill_gradient2(low = "#762A83", mid = "#F7F7F7", high = "#1B7837", midpoint = 0, limits = c(-1, 1), breaks = c(-1, -.5, 0, .5, 1), labels = c("−1", "−0.5", "0", "0.5", "1"), name = "Spearman ρ given measured GFR",
                       guide = guide_colourbar(barwidth = unit(30, "mm"), barheight = unit(1.8, "mm"), title.position = "left", title.vjust = 1, ticks.colour = "grey30", frame.colour = "grey30", frame.linewidth = .25)) +
  scale_x_discrete(labels = setNames(IMM$label, IMM$key), expand = c(0, 0)) + scale_y_discrete(labels = setNames(CLI$label, CLI$key), expand = c(0, 0)) +
  labs(x = NULL, y = NULL, caption = sprintf("Dot: P < 0.05 without correction for multiple testing (%d of %d pairs; about %d expected by chance).\n12 participants (10 or 11 where values are missing).",
                                             sum(Q$P_given_mGFR < 0.05), nrow(Q), round(0.05 * nrow(Q)))) +
  theme_nat() + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5), panel.spacing = unit(1.1, "mm"),
        strip.text.x = element_text(size = BASE - 1.2, colour = "grey15", lineheight = .95, margin = margin(0, 0, 1.5, 0)), strip.text.y = element_text(angle = 0, hjust = 0, size = BASE - 1.2, colour = "grey15", lineheight = .95, margin = margin(0, 0, 0, 1.5)),
        strip.clip = "off", legend.position = "bottom", legend.justification = c(0, 0), legend.title = element_text(size = BASE - 1), legend.text = element_text(size = BASE - 1.4), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-2, 0, 0, 0), plot.caption = element_text(hjust = 0, size = BASE - 1.4, colour = "grey20", lineheight = 1.05, margin = margin(2, 0, 0, 0)), plot.caption.position = "plot", plot.margin = margin(4, 5, 2, 3))
save_fig(f6, "Fig6_map_after_accounting_for_mGFR", 136, 128)
cat(sprintf("whole map: observed %d, chance median %d (%d to %d), P = %.3f | partial map: %d of %d pairs with P < 0.05 | blood count vs scRNA monocyte:lymphocyte ratio: rho = %.3f\n", obs[1], q[2], q[1], q[3], pg, sum(Q$P_given_mGFR < 0.05), nrow(Q), agree))
print(V[, c("label", "strongest_immune_feature", "rho", "chance_95th_percentile", "P_strongest_of_26")], row.names = FALSE, digits = 3)
