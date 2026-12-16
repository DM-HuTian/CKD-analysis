# ============================================================
# Supplementary Fig. 14 - robustness of the association between the naive fraction of CD8 T cells and measured GFR
# (a) one clinical covariate added at a time (measurements and items of the study interview); (b) donors with clinical flags left out;
# (c) absolute naive CD8 T-cell count
# Model: beta-binomial regression of naive counts on CD8 totals, cbind(naive, CD8 - naive) ~ mGFR/10 + depth batch [+ covariate]
# Input : SuppFig14_source_data.csv  (one row per donor)
# Output: SuppFig14_robustness_naive_CD8.pdf / .svg / .png  and  SuppFig14_statistics.csv
# Packages: glmmTMB, ggplot2, ggrepel, patchwork (svglite optional)
# ============================================================
suppressPackageStartupMessages({library(glmmTMB); library(ggplot2); library(ggrepel); library(patchwork)})
IN   <- Sys.getenv("FIG_IN",   "SuppFig14_source_data.csv")
OUT  <- Sys.getenv("FIG_OUT",  "SuppFig14_robustness_naive_CD8")
FONT <- Sys.getenv("FIG_FONT", "sans"); BASE <- 7
COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
theme_nat <- function(base = BASE) theme_classic(base_size = base, base_family = FONT) +
  theme(axis.line = element_line(linewidth = .4), axis.ticks = element_line(linewidth = .4),
        axis.text = element_text(colour = "black", size = base - 1.4), axis.title = element_text(size = base - 0.6),
        strip.background = element_blank(), panel.grid = element_blank(), plot.margin = margin(8, 4, 3, 3))

d <- read.csv(IN); zs <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
d$lab <- sub("HIGH", "H", sub("LOW", "L", d$donor)); d$grp <- factor(ifelse(d$group == "HIGH", "High mGFR", "Low mGFR"))
d$male <- as.numeric(d$sex == "M"); d$late <- as.numeric(d$examination_period == "late"); d$log_uacr <- log10(d$uacr_mg_g); d$grip_z <- ave(d$grip_kg, d$sex, FUN = zs)
d$performance <- rowMeans(cbind(zs(d$gait_speed_m_s), -zs(d$tug_s), -zs(d$chair_rise_5x_s), d$grip_z), na.rm = TRUE)   # higher = better
d$frac <- 100 * d$naive_CD8 / d$CD8_T

# ---------------------------------------------------------------- model
fit <- function(dat, cov = NULL) {
  rhs <- "I(mGFR / 10) + depth_batch"
  if (!is.null(cov)) { dat$cv <- if (length(unique(dat[[cov]])) == 2) dat[[cov]] else zs(dat[[cov]]); rhs <- paste(rhs, "+ cv") }   # continuous covariates per SD
  wm <- NULL
  m <- withCallingHandlers(glmmTMB(as.formula(paste("cbind(naive_CD8, CD8_T - naive_CD8) ~", rhs)), family = betabinomial(), data = dat),
                           warning = function(w) { wm <<- c(wm, conditionMessage(w)); invokeRestart("muffleWarning") })
  stopifnot(isTRUE(m$sdr$pdHess), is.null(wm))                                 # every model must converge without warnings
  co <- summary(m)$coefficients$cond; g <- co[2, ]
  o <- data.frame(n_donors = nrow(dat), odds_ratio = exp(g[[1]]), ci95_low = exp(g[[1]] - 1.96 * g[[2]]), ci95_high = exp(g[[1]] + 1.96 * g[[2]]), p = g[[4]])
  if (!is.null(cov)) { k <- co["cv", ]; o <- cbind(o, covariate_odds_ratio = exp(k[[1]]), covariate_ci95_low = exp(k[[1]] - 1.96 * k[[2]]), covariate_ci95_high = exp(k[[1]] + 1.96 * k[[2]]), covariate_p = k[[4]]) }
  o }
primary <- fit(d)
stopifnot(abs(primary$odds_ratio - 1.27) < .006, abs(primary$ci95_low - 1.09) < .006, abs(primary$ci95_high - 1.47) < .006)   # the manuscript's primary estimate

covs <- list(   # column, label, domain
  c("age", "Age", "Body"), c("male", "Sex", "Body"), c("bmi", "Body-mass index", "Body"), c("waist_cm", "Waist circumference", "Body"),
  c("body_fat_pct", "Body fat", "Body"), c("lean_mass_kg", "Lean mass", "Body"),
  c("sbp_mmhg", "Systolic blood pressure", "Vascular"), c("dbp_mmhg", "Diastolic blood pressure", "Vascular"), c("heart_rate_per_min", "Heart rate", "Vascular"),
  c("hba1c_pct", "HbA1c", "Metabolic"), c("ldl_mmol_l", "LDL cholesterol", "Metabolic"), c("log_uacr", "Albumin-to-creatinine ratio", "Metabolic"),
  c("haemoglobin_g_dl", "Haemoglobin", "Blood count"), c("lymphocytes_gpt_l", "Lymphocyte count", "Blood count"), c("monocytes_gpt_l", "Monocyte count", "Blood count"),
  c("nlr", "Neutrophil-to-lymphocyte ratio", "Blood count"),
  c("gait_speed_m_s", "Usual gait speed", "Function"), c("tug_s", "Timed up-and-go", "Function"), c("chair_rise_5x_s", "Five-times chair rise", "Function"),
  c("grip_z", "Grip strength", "Function"), c("tinetti", "Tinetti score", "Function"), c("performance", "Physical performance score", "Function"),
  c("clock_time_blood_h", "Clock time of blood sampling", "Sampling"), c("hours_since_meal", "Time since last meal", "Sampling"),
  c("days_since_vaccination", "Time since last vaccination", "Sampling"), c("late", "Examination period\u2021", "Sampling"),
  # items of the study interview, decoded with the data dictionary of the parent study (1 = yes, 0 = no unless stated)
  c("hypertension_treated", "Hypertension, treated", "History"), c("diabetes", "Diabetes", "History"), c("cardiovascular_disease", "Cardiovascular disease", "History"),
  c("atrial_fibrillation", "Atrial fibrillation", "History"), c("cardiac_catheterisation", "Cardiac catheterisation\u2021", "History"),
  c("cardiometabolic_diagnoses", "Cardiometabolic diagnoses, number", "History"), c("four_or_more_drugs", "Four or more drugs", "History"),
  c("ever_smoker", "Ever smoker", "History"), c("alcohol_4_per_week", "Alcohol \u2265 4 times a week", "History"), c("covid19_reported", "COVID-19 reported", "History"),
  c("gds15", "Depressive symptoms (GDS-15)", "History"))
A <- do.call(rbind, lapply(covs, function(s) { dd <- d[!is.na(d[[s[1]]]), ]; u <- fit(dd); a <- fit(dd, s[1])
  cbind(panel = "a", domain = s[3], analysis = s[2], variable = s[1], donors_left_out = paste(setdiff(d$lab, dd$lab), collapse = ", "), a,
        unadjusted_same_donors_odds_ratio = u$odds_ratio, unadjusted_same_donors_ci95_low = u$ci95_low, unadjusted_same_donors_ci95_high = u$ci95_high) }))

excl <- list(   # donors left out, reason; a dagger marks information from the study interview
  c("H6,L6", "acute illness within 6 weeks\u2020"), c("H1", "cancer\u2020"), c("H1,L4", "rheumatoid arthritis\u2020"), c("H5,H6", "current smokers\u2020"),
  c("L2,L5", "diabetes\u2020"), c("H6,L2", "HbA1c \u2265 6.5%"), c("H5", "examined 57 days earlier"), c("L1", "lowest performance"), c("L5", "lowest mGFR"),
  c("H1,H2,H4,H5,H6", "early examination period"))
flag <- function(col) paste(sort(d$lab[!is.na(d[[col]]) & d[[col]] == 1]), collapse = ",")   # the donors named above are the ones flagged in the source data
stopifnot(flag("acute_illness_6_weeks") == "H6,L6", flag("cancer") == "H1", flag("rheumatoid_arthritis") == "H1,L4", flag("current_smoker") == "H5,H6", flag("diabetes") == "L2,L5", flag("hba1c_ge_6.5") == "H6,L2")
B <- do.call(rbind, lapply(excl, function(s) { ex <- strsplit(s[1], ",")[[1]]; a <- fit(d[!d$lab %in% ex, ])
  cbind(panel = "b", domain = "Donors left out", analysis = sprintf("%s (%s)", if (length(ex) > 3) sprintf("%d donors", length(ex)) else paste(ex, collapse = ", "), s[2]), variable = NA, donors_left_out = paste(ex, collapse = ", "), a,
        covariate_odds_ratio = NA, covariate_ci95_low = NA, covariate_ci95_high = NA, covariate_p = NA,
        unadjusted_same_donors_odds_ratio = NA, unadjusted_same_donors_ci95_low = NA, unadjusted_same_donors_ci95_high = NA) }))
P0 <- cbind(panel = "primary", domain = "Primary model", analysis = "mGFR and depth batch", variable = NA, donors_left_out = "", primary, covariate_odds_ratio = NA, covariate_ci95_low = NA,
            covariate_ci95_high = NA, covariate_p = NA, unadjusted_same_donors_odds_ratio = NA, unadjusted_same_donors_ci95_low = NA, unadjusted_same_donors_ci95_high = NA)
# group added to the model: the association within the groups (reported in the statistics file and the table, not drawn)
d$low_group <- as.numeric(d$group == "LOW")
G0 <- cbind(panel = "design", domain = "Group in the model", analysis = "Group (low vs high mGFR)", variable = "low_group", donors_left_out = "", fit(d, "low_group"),
            unadjusted_same_donors_odds_ratio = primary$odds_ratio, unadjusted_same_donors_ci95_low = primary$ci95_low, unadjusted_same_donors_ci95_high = primary$ci95_high)

# ---------------------------------------------------------------- absolute counts: lymphocyte count x fraction of lymphocytes in the single-cell data
d$abs_naive_cd8 <- 1000 * d$lymphocytes_gpt_l * d$naive_CD8 / d$lymphocytes_sc   # cells per microlitre
k <- d[!is.na(d$abs_naive_cd8), ]; ct <- cor.test(k$abs_naive_cd8, k$mGFR, method = "spearman", exact = TRUE)
C <- data.frame(panel = "c", domain = "Absolute count", analysis = c("Naive CD8 T cells per microlitre vs mGFR, Spearman", "Naive fraction of CD8 T cells vs mGFR in the same donors, Spearman"),
                variable = c("abs_naive_cd8", "frac"), donors_left_out = paste(setdiff(d$lab, k$lab), collapse = ", "), n_donors = nrow(k),
                spearman_rho = c(unname(ct$estimate), cor(k$frac, k$mGFR, method = "spearman")), spearman_p = c(ct$p.value, cor.test(k$frac, k$mGFR, method = "spearman", exact = TRUE)$p.value))
ST <- merge(rbind(P0, A, G0, B), C, all = TRUE, sort = FALSE)
ST <- ST[order(match(ST$panel, c("primary", "a", "design", "b", "c"))), c("panel", "domain", "analysis", "variable", "donors_left_out", "n_donors", "odds_ratio", "ci95_low", "ci95_high", "p",
            "unadjusted_same_donors_odds_ratio", "unadjusted_same_donors_ci95_low", "unadjusted_same_donors_ci95_high", "covariate_odds_ratio", "covariate_ci95_low", "covariate_ci95_high", "covariate_p",
            "spearman_rho", "spearman_p")]
write.csv(ST, file.path(dirname(OUT), "SuppFig14_statistics.csv"), row.names = FALSE, na = "")

# ---------------------------------------------------------------- panels a and b: forest plots
forest <- function(f, xlab) {
  f$lab <- ifelse(f$n_donors < nrow(d) & f$panel == "a", sprintf("%s (n = %d)", f$analysis, f$n_donors), f$analysis); f$lab <- factor(f$lab, rev(f$lab))
  f$sig <- f$ci95_low > 1 | f$ci95_high < 1; f$domain <- factor(f$domain, unique(f$domain)); u <- f[f$panel == "a" & f$n_donors < nrow(d), ]
  ggplot(f, aes(odds_ratio, lab)) + geom_blank() +                             # first layer on the full data, so that rows keep their order
    annotate("rect", xmin = primary$ci95_low, xmax = primary$ci95_high, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_vline(xintercept = 1, colour = "grey60", linewidth = .3) + geom_vline(xintercept = primary$odds_ratio, colour = "grey45", linewidth = .3, linetype = "22") +
    geom_segment(data = u, aes(x = unadjusted_same_donors_ci95_low, xend = unadjusted_same_donors_ci95_high, yend = lab), colour = "grey55", linewidth = .3, position = position_nudge(y = .27)) +
    geom_point(data = u, aes(x = unadjusted_same_donors_odds_ratio), shape = 21, fill = "white", colour = "grey35", size = 1.15, stroke = .35, position = position_nudge(y = .27)) +
    geom_segment(aes(x = ci95_low, xend = ci95_high, yend = lab, colour = sig), linewidth = .45) + geom_point(aes(colour = sig), size = 1.45) +
    facet_grid(domain ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_colour_manual(values = c(`TRUE` = COL_LOW, `FALSE` = "grey35"), guide = "none") + scale_x_log10(breaks = c(1, 1.25, 1.5, 2, 2.5), labels = c("1", "1.25", "1.5", "2", "2.5")) +
    coord_cartesian(xlim = c(.9, 2.75)) + labs(x = xlab, y = NULL) + theme_nat() +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, size = BASE - 1.2, colour = "grey25"), panel.spacing.y = unit(1.3, "mm"))
}
XL <- "Odds ratio per 10 mL/min/1.73 m\u00b2\nhigher mGFR (95% CI)"
p_a <- forest(A, XL) + theme(axis.title.x = element_text(lineheight = .95, hjust = 1))
p_b <- forest(B, XL) + theme(axis.title.x = element_text(lineheight = .95, hjust = 1), strip.text.y.left = element_blank())

# ---------------------------------------------------------------- panel c: absolute naive CD8 T-cell count
fp <- function(p) formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")
p_c <- ggplot(k, aes(mGFR, abs_naive_cd8)) + geom_point(aes(fill = grp), shape = 21, size = 2, colour = "white", stroke = .3) +
  geom_text_repel(aes(label = lab), size = 1.75, family = FONT, colour = "grey20", segment.size = .2, segment.colour = "grey55", min.segment.length = .2, box.padding = .2, point.padding = .12, seed = 3) +
  annotate("text", x = 2, y = 330, hjust = 0, vjust = 1, size = 1.85, family = FONT, colour = "grey20", lineheight = 1.05,
           label = sprintf("n = %d; Spearman \u03c1 = %.2f, P = %s", nrow(k), C$spearman_rho[1], fp(C$spearman_p[1]))) +
  scale_fill_manual(values = c("High mGFR" = COL_HIGH, "Low mGFR" = COL_LOW), name = NULL) + scale_y_log10(breaks = c(3, 10, 30, 100, 300)) +
  scale_x_continuous(breaks = c(0, 15, 30, 45, 60, 90), expand = c(0, 0)) + coord_cartesian(xlim = c(0, 108), ylim = c(2.5, 330), clip = "off") +
  labs(x = "Measured GFR (mL/min/1.73 m\u00b2)", y = "Naive CD8 T cells per \u00b5L of blood") + theme_nat() +
  theme(legend.position = c(.99, .02), legend.justification = c(1, 0), legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = BASE - 1.4), legend.background = element_blank(),
        legend.margin = margin(0, 0, 0, 0), legend.spacing.x = unit(.5, "mm"))

W <- 140 / 25.4; H <- 162 / 25.4
tg <- theme(plot.tag = element_text(size = 9, face = "bold", family = FONT), plot.tag.position = c(0, 1))
fig <- wrap_elements(full = p_a + labs(tag = "a") + tg) +                      # panels are laid out independently: their axis labels differ too much in width to share alignment
  (wrap_elements(full = p_b + labs(tag = "b") + tg) / wrap_elements(full = p_c + labs(tag = "c") + tg) + plot_layout(heights = c(1, 1.45))) + plot_layout(widths = c(1.12, 1))
grDevices::cairo_pdf(paste0(OUT, ".pdf"), width = W, height = H, family = FONT); print(fig); invisible(dev.off())
png(paste0(OUT, ".png"), width = W, height = H, units = "in", res = 400); print(fig); invisible(dev.off())
if (requireNamespace("svglite", quietly = TRUE)) { svglite::svglite(paste0(OUT, ".svg"), width = W, height = H); print(fig); invisible(dev.off()) }
cat("written:", OUT, "\n")
