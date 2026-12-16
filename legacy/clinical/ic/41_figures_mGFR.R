# More figures for the immune-cell x clinical-data analysis (12 participants; exploratory).
# Fig2: naive fraction of CD8 T cells against each clinical parameter; Fig3: kidney function and the naive T-cell compartment;
# Fig4: arterial stiffness, balance and the monocyte-lymphocyte balance; Fig5: how much of the map is chance;
# Fig6: clinical parameters against measured GFR; Fig7: immune-cell features against measured GFR.
# Input : immune_clinical_donor_table.csv, immune_clinical_correlations.csv (written by the statistics script)
# Output: Fig2 ... Fig7 as .pdf and .png, immune_clinical_per_variable_test.csv and clinical_vs_mGFR.csv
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
sc <- function(k, i, legend = FALSE, logy = FALSE, ylim = NULL, note = NULL, identity = FALSE) {
  d <- D[!is.na(D[[k]]) & !is.na(D[[i]]), ]; s <- R[R$immune == i & R$clinical == k, ]
  txt <- if (!is.null(note)) note else { stopifnot(nrow(s) == 1, s$n == nrow(d)); sprintf("ρ = %.2f, P = %s%s", s$rho, fp(s$P), if (nrow(d) < 12) sprintf(", n = %d", nrow(d)) else "") }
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
f2 <- wrap_plots(lapply(seq_along(PAR), function(j) { p <- sc(PAR[j], "naive_CD8", legend = j == 1, ylim = c(0, 50)); if ((j - 1) %% 4 == 0) p else p + labs(y = NULL) }), ncol = 4)
save_fig(f2, "Fig2_naive_CD8_vs_clinical_parameters", 183, 132)

# ---------------------------------------------------------------- Fig3: kidney function and the naive T-cell compartment
L <- R[R$immune == "naive_CD8", ]; L$lab <- CLI$label[match(L$clinical, CLI$key)]; L$lab <- factor(L$lab, L$lab[order(L$rho)])
p3d <- ggplot(L, aes(y = lab)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) + geom_segment(aes(x = 0, xend = rho, yend = lab), colour = "grey78", linewidth = .35) +
  geom_point(aes(x = rho), colour = "grey10", size = 1.5) + geom_text(data = L[L$P < 0.05, ], aes(x = rho, label = "*"), nudge_x = .045, vjust = .78, size = 2.6, family = FONT) +
  scale_x_continuous(limits = c(-.75, .75), breaks = seq(-.5, .5, .25), labels = function(v) mn(format(v))) +
  labs(x = "Spearman ρ with the naive fraction of CD8 T cells", y = NULL, caption = "* P < 0.05 without correction for multiple testing") + theme_nat() +
  theme(plot.caption = element_text(hjust = 0, size = BASE - 1.4, colour = "grey20"), plot.margin = margin(8, 4, 2, 6))
f3 <- (wrap_elements(full = sc("mGFR", "naive_CD8", legend = TRUE) + labs(tag = "a") + tg) / wrap_elements(full = sc("mGFR", "naive_CD4") + labs(tag = "b") + tg) /
       wrap_elements(full = sc("mGFR", "naive_CD8_per_uL", logy = TRUE) + labs(tag = "c") + tg)) | wrap_elements(full = p3d + labs(tag = "d") + tg)
save_fig(f3 + plot_layout(widths = c(1, 1.5)), "Fig3_kidney_function_and_naive_T_cells", 183, 122)

# ---------------------------------------------------------------- Fig4: arterial stiffness, balance and the monocyte-lymphocyte balance
k <- D[!is.na(D$MLR), ]; agree <- cor(k$MLR, k$MLR_scRNA, method = "spearman")
D$MLR_x <- D$MLR; AX[["MLR_x"]] <- "Monocyte:lymphocyte ratio (blood count)"
P4 <- list(sc("PWV", "MLR", legend = TRUE), sc("PWV", "T_cells"), sc("PWV", "Monocytes"), sc("Tinetti", "NLR"), sc("Tinetti", "Monocytes"),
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

# ---------------------------------------------------------------- Fig6 and Fig7: everything against measured GFR (x axis: mGFR in every panel)
# small panel: measured GFR on x, variable v on y; title = variable, subtitle = Spearman rho, permutation P and n
OVR <- c("Cardiometabolic diagnoses (n)" = "Cardiometabolic\ndiagnoses (n)", "Monocyte:lymphocyte ratio (blood count)" = "Monocyte:lymphocyte\nratio (blood count)",
         "Neutrophil:lymphocyte ratio (blood count)" = "Neutrophil:lymphocyte\nratio (blood count)")   # titles too long for one line
two <- function(t) { if (t %in% names(OVR)) return(OVR[[t]]); m <- regmatches(t, regexec("^(.*?) (\\(.*\\))$", t))[[1]]; if (length(m) == 3) paste0(m[2], "\n", m[3]) else paste0(t, "\n ") }
gp <- function(v, title, rho, P, n, legend = FALSE, logy = FALSE) {
  d <- D[!is.na(D[[v]]) & !is.na(D$mGFR), ]; stopifnot(nrow(d) == n)
  p <- ggplot(d, aes(mGFR, .data[[v]])) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey72", linewidth = .3) +
    geom_point(aes(fill = grp), shape = 21, size = 1.25, colour = "white", stroke = .25) +
    geom_text_repel(aes(label = lab), size = 1.25, family = FONT, colour = "grey30", segment.size = .15, segment.colour = "grey60", min.segment.length = .3, box.padding = .1, point.padding = .06, seed = 3, max.overlaps = Inf) +
    scale_fill_manual(values = c("High mGFR" = COL_HIGH, "Low mGFR" = COL_LOW), name = NULL) + scale_x_continuous(breaks = c(0, 50, 100), limits = c(0, 100), expand = expansion(mult = .04)) +
    labs(x = NULL, y = NULL, title = two(title), subtitle = mn(sprintf("ρ = %.2f, P = %s%s", rho, fp(P), if (n < 12) sprintf(", n = %d", n) else ""))) + theme_nat(6.4) +
    theme(plot.title = element_text(size = 5.6, face = "bold", colour = "grey10", lineheight = .95, margin = margin(0, 0, .6, 0)), plot.subtitle = element_text(size = 4.9, colour = if (P < 0.05) COL_LOW else "grey30", margin = margin(0, 0, 1, 0)),
          axis.text = element_text(size = 4.8), axis.title.x = element_text(size = 5.8), legend.position = if (legend) "bottom" else "none", legend.key.size = unit(2.4, "mm"), legend.text = element_text(size = 5.6),
          legend.margin = margin(0, 0, 0, 0), plot.margin = margin(4, 4, 2, 3))
  p + if (logy) scale_y_log10(expand = expansion(mult = c(.08, .12))) else scale_y_continuous(expand = expansion(mult = c(.08, .12))) }
grid <- function(panels, ncol, name, w, h, note) {
  xl <- wrap_elements(full = grid::textGrob("Measured GFR (mL/min/1.73 m²), x axis of every panel", gp = grid::gpar(fontsize = 6.4, fontfamily = FONT)))
  fig <- (wrap_plots(panels, ncol = ncol) / xl) + plot_layout(heights = c(1, .022), guides = "collect") +
    plot_annotation(caption = note, theme = theme(plot.caption = element_text(size = 5.6, colour = "grey20", hjust = 0, family = FONT, lineheight = 1.05)))
  save_fig(fig & theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0)), name, w, h) }

# Fig6: clinical parameters against measured GFR (Spearman correlation, permutation P with 100,000 permutations; the four yes/no diagnoses are not drawn)
CV <- c("eGFR", "UACR_log", "age", "BMI", "body_fat", "lean_mass_z", "hip_T", "SBP", "DBP", "PWV", "gait_speed", "TUG", "chair_rise", "grip_z", "jump_height", "Tinetti", "performance_score",
        "haemoglobin", "HbA1c", "LDL", "cardiometabolic_n", "GDS15", "MMSE")
UNIT <- c(eGFR = "Estimated GFR (mL/min/1.73 m²)", UACR_log = "Albumin:creatinine ratio (log10 mg/g)", age = "Age (years)", BMI = "Body-mass index (kg/m²)", body_fat = "Body fat (%)", lean_mass_z = "Lean mass (SD within sex)",
  hip_T = "Hip T-score", SBP = "Systolic blood pressure (mmHg)", DBP = "Diastolic blood pressure (mmHg)", PWV = "Pulse-wave velocity (m/s)", gait_speed = "Gait speed (m/s)", TUG = "Timed up-and-go (s)",
  chair_rise = "Five chair rises (s)", grip_z = "Grip strength (SD within sex)", jump_height = "Jump height (cm)", Tinetti = "Tinetti score", performance_score = "Performance score",
  haemoglobin = "Haemoglobin (g/dL)", HbA1c = "HbA1c (%)", LDL = "LDL cholesterol (mmol/L)", cardiometabolic_n = "Cardiometabolic diagnoses (n)", GDS15 = "Depressive symptoms (GDS-15)", MMSE = "Cognition (MMSE)")
stopifnot(all(CV %in% names(UNIT)), all(CV %in% names(D)))
B <- 1e5; set.seed(20261129); PERMS <- lapply(1:12, function(n) if (n >= 8) t(replicate(B, sample.int(n))) else NULL)
spm <- function(x, y) { ok <- !is.na(x) & !is.na(y); n <- sum(ok); rx <- rank(x[ok]); ry <- rank(y[ok]); rho <- cor(rx, ry)
  zx <- (rx - mean(rx)) / sqrt(sum((rx - mean(rx))^2)); m <- matrix(ry[PERMS[[n]]], nrow = B); m <- (m - mean(ry)) / sqrt(sum((ry - mean(ry))^2))
  c(n = n, rho = rho, P = (1 + sum(abs(as.vector(m %*% zx)) >= abs(rho) - 1e-12)) / (B + 1)) }
M6 <- do.call(rbind, lapply(CV, function(v) data.frame(clinical = v, label = UNIT[[v]], t(spm(D$mGFR, D[[v]])))))
write.csv(M6, "clinical_vs_mGFR.csv", row.names = FALSE)
P6 <- lapply(seq_len(nrow(M6)), function(j) gp(M6$clinical[j], M6$label[j], M6$rho[j], M6$P[j], M6$n[j], legend = j == 1))
grid(P6, 6, "Fig6_clinical_parameters_vs_mGFR", 183, 150,
     sprintf("Each panel: one clinical parameter against measured GFR in the 12 participants (fewer where values are missing). Spearman ρ with a permutation P value;\nred: P < 0.05 without correction for multiple testing (%d of %d). The four yes/no diagnoses (female sex, hypertension,\natrial fibrillation, cardiovascular disease) are not drawn; their counts by group are in Table 1.",
             sum(M6$P < 0.05), nrow(M6)))

# Fig7: immune-cell features against measured GFR (statistics from the correlation table)
TT <- c(T_cells = "T cells (% of all cells)", B_cells = "B cells (% of all cells)", NK_cells = "NK cells (% of all cells)", Monocytes = "Monocytes (% of all cells)", Dendritic_cells = "Dendritic cells (% of all cells)",
  naive_CD8 = "Naive CD8 (% of CD8 T)", CM_CD8 = "Central memory CD8 (% of CD8 T)", EM_CD8 = "Effector memory CD8 (% of CD8 T)", TE_CD8 = "Terminal effector CD8 (% of CD8 T)",
  naive_CD4 = "Naive CD4 (% of CD4 T)", Treg_CD4 = "Regulatory CD4 (% of CD4 T)", Tfh_CD4 = "Follicular helper (% of CD4 T)", Th1_CD4 = "Th1 (% of CD4 T)", Th2_CD4 = "Th2 (% of CD4 T)", Th17_CD4 = "Th17 (% of CD4 T)",
  TE_CD4 = "Terminal effector CD4 (% of CD4 T)", CD4_CD8_ratio = "CD4:CD8 ratio", MAIT_of_T = "MAIT (% of T cells)", gd_T_of_T = "γδ T (% of T cells)", naive_B = "Naive B (% of B cells)", CD16_mono = "CD16+ monocytes (% of monocytes)",
  lymphocytes_blood = "Lymphocytes (10⁹/L, blood count)", monocytes_blood = "Monocytes (10⁹/L, blood count)", MLR = "Monocyte:lymphocyte ratio (blood count)",
  NLR = "Neutrophil:lymphocyte ratio (blood count)", naive_CD8_per_uL = "Naive CD8 per µL (log scale)")
stopifnot(setequal(names(TT), IMM$key))
M7 <- R[R$clinical == "mGFR", ]; M7 <- M7[match(IMM$key, M7$immune), ]
P7 <- lapply(seq_len(nrow(M7)), function(j) gp(M7$immune[j], TT[[M7$immune[j]]], M7$rho[j], M7$P[j], M7$n[j], legend = j == 1, logy = M7$immune[j] == "naive_CD8_per_uL"))
grid(P7, 6, "Fig7_immune_cells_vs_mGFR", 183, 180,
     sprintf("Each panel: one immune-cell feature against measured GFR in the 12 participants (11 for blood-count features). Spearman ρ with a permutation P value;\nred: P < 0.05 without correction for multiple testing (%d of %d; about %.1f expected by chance).",
             sum(M7$P < 0.05), nrow(M7), 0.05 * nrow(M7)))
print(M6[order(M6$P), c("clinical", "n", "rho", "P")], row.names = FALSE, digits = 3)
cat(sprintf("whole map: observed %d, chance median %d (%d to %d), P = %.3f | blood count vs scRNA monocyte:lymphocyte ratio: rho = %.3f\n", obs[1], q[2], q[1], q[3], pg, agree))
print(V[, c("label", "strongest_immune_feature", "rho", "chance_95th_percentile", "P_strongest_of_26")], row.names = FALSE, digits = 3)
