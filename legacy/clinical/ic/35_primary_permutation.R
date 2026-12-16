# Permutation P value for the count model of the naive CD8 fraction against measured GFR (the estimator of the manuscript), with mGFR permuted within the sequencing-depth batch.
suppressPackageStartupMessages(library(glmmTMB))
D <- read.csv("immune_clinical_donor_table.csv", stringsAsFactors = FALSE)
zfit <- function(x) { D$x <- x / 10; m <- tryCatch(suppressWarnings(glmmTMB(cbind(n_naiveCD8, n_CD8 - n_naiveCD8) ~ x + batch, family = betabinomial(), data = D)), error = function(e) NULL); if (is.null(m)) return(c(NA, NA))
  s <- summary(m)$coefficients$cond["x", ]; if (!is.finite(s[["Std. Error"]])) c(NA, NA) else c(s[["z value"]], s[["Estimate"]]) }
permute <- function(x, batch) { for (b in unique(batch)) { i <- which(batch == b); x[i] <- x[i][sample.int(length(i))] }; x }
z0 <- zfit(D$mGFR); set.seed(20261127); NP <- 5000; Z <- t(replicate(NP, zfit(permute(D$mGFR, D$batch)))); ok <- !is.na(Z[, 1]); z <- Z[ok, 1]
R <- data.frame(model = "naive CD8 of CD8 ~ mGFR + depth batch (beta-binomial)", odds_ratio_per_10 = exp(z0[2]), z_observed = z0[1], P_wald = 2 * pnorm(-abs(z0[1])), permutations = length(z),
  P_permutation = (1 + sum(abs(z) >= abs(z0[1]))) / (length(z) + 1), P_permutation_estimate = (1 + sum(abs(Z[ok, 2]) >= abs(z0[2]))) / (length(z) + 1),
  share_wald_below_0.05 = mean(2 * pnorm(-abs(z)) < 0.05), share_wald_below_0.01 = mean(2 * pnorm(-abs(z)) < 0.01), z_needed_for_5_percent = unname(quantile(abs(z), 0.95)))
write.csv(R, "primary_model_permutation.csv", row.names = FALSE); print(t(R))
