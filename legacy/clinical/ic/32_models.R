# Count-based sensitivity models for the four main lineages and the two naive T-cell fractions (the estimator of the manuscript):
# beta-binomial regression (glmmTMB) of cell counts on their denominator with the sequencing-depth batch in the model.
# Odds ratio per SD of each continuous clinical variable (yes versus no for the four yes/no variables), alone and with measured GFR in the model.
# With 12 donors the Wald P values of these models tend to be too small; they are descriptive.
suppressPackageStartupMessages(library(glmmTMB))
D <- read.csv("immune_clinical_donor_table.csv", stringsAsFactors = FALSE)
CLI <- c("mGFR", "eGFR", "UACR_log", "age", "female", "BMI", "body_fat", "lean_mass_z", "SBP", "DBP", "PWV", "gait_speed", "TUG", "chair_rise", "grip_z", "jump_height", "Tinetti", "performance_score",
         "hip_T", "haemoglobin", "HbA1c", "LDL", "cardiometabolic_n", "hypertension", "atrial_fibrillation", "cardiovascular_disease", "GDS15", "MMSE")
BIN <- c("female", "hypertension", "atrial_fibrillation", "cardiovascular_disease")
FEAT <- list(T_cells = c("n_T", "n_cells"), B_cells = c("n_B", "n_cells"), NK_cells = c("n_NK", "n_cells"), Monocytes = c("n_mono", "n_cells"), naive_CD8 = c("n_naiveCD8", "n_CD8"), naive_CD4 = c("n_naiveCD4", "n_CD4"))
fit <- function(k, tot, x, adj, d) { d$k <- d[[k]]; d$tot <- d[[tot]]; d$x <- if (x %in% BIN) d[[x]] else as.numeric(scale(d[[x]])); d$a <- d$mGFR / 10
  f <- if (adj) cbind(k, tot - k) ~ x + a + batch else cbind(k, tot - k) ~ x + batch
  m <- tryCatch(suppressWarnings(glmmTMB(f, family = betabinomial(), data = d)), error = function(e) NULL); if (is.null(m)) return(rep(NA_real_, 4))
  s <- summary(m)$coefficients$cond["x", ]; if (!is.finite(s[["Std. Error"]])) return(rep(NA_real_, 4)); unname(c(exp(s[["Estimate"]] + c(0, -1.96, 1.96) * s[["Std. Error"]]), s[["Pr(>|z|)"]])) }
R <- do.call(rbind, lapply(names(FEAT), function(fn) do.call(rbind, lapply(CLI, function(x) { d <- D[!is.na(D[[x]]), ]
  a <- fit(FEAT[[fn]][1], FEAT[[fn]][2], x, FALSE, d); b <- if (x %in% c("mGFR", "eGFR")) rep(NA_real_, 4) else fit(FEAT[[fn]][1], FEAT[[fn]][2], x, TRUE, d)
  data.frame(feature = fn, clinical = x, odds_ratio_scale = if (x %in% BIN) "yes vs no" else "per SD", n = nrow(d), OR = a[1], CI_low = a[2], CI_high = a[3], P_wald = a[4],
             OR_with_mGFR = b[1], CI_low_with_mGFR = b[2], CI_high_with_mGFR = b[3], P_wald_with_mGFR = b[4]) }))))
rownames(R) <- NULL; stopifnot(!anyNA(R$OR)); write.csv(R, "composition_models_beta_binomial.csv", row.names = FALSE)
cat("models:", nrow(R), "| Wald P < 0.05:", sum(R$P_wald < 0.05), "\n"); op <- options(width = 220); R2 <- R; R2[, 5:12] <- signif(R2[, 5:12], 3)
print(R2[R2$P_wald < 0.05 | (!is.na(R2$P_wald_with_mGFR) & R2$P_wald_with_mGFR < 0.05), ], row.names = FALSE); options(op)
m <- glmmTMB(cbind(n_naiveCD8, n_CD8 - n_naiveCD8) ~ I(mGFR / 10) + batch, family = betabinomial(), data = D); s <- summary(m)$coefficients$cond[2, ]
cat(sprintf("\nprimary model of the manuscript: OR per 10 = %.2f (%.2f to %.2f), P = %.4f\n", exp(s[1]), exp(s[1] - 1.96 * s[2]), exp(s[1] + 1.96 * s[2]), s[4]))
