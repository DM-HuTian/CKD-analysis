# False-positive rate of the Wald test of the count model with 12 donors when the model is correct and measured GFR has no effect:
# counts are simulated from the beta-binomial model fitted without mGFR (depth batch only; observed CD8 totals), and the model with mGFR is fitted to each simulated data set.
suppressPackageStartupMessages(library(glmmTMB))
D <- read.csv("immune_clinical_donor_table.csv", stringsAsFactors = FALSE); D$x <- D$mGFR / 10
m0 <- glmmTMB(cbind(n_naiveCD8, n_CD8 - n_naiveCD8) ~ batch, family = betabinomial(), data = D); mu <- predict(m0, type = "response"); phi <- sigma(m0)
set.seed(20261128); NS <- 1000; z <- replicate(NS, { p <- rbeta(12, mu * phi, (1 - mu) * phi); D$k <- rbinom(12, D$n_CD8, p)
  m <- tryCatch(suppressWarnings(glmmTMB(cbind(k, n_CD8 - k) ~ x + batch, family = betabinomial(), data = D)), error = function(e) NULL)
  if (is.null(m)) NA else { s <- summary(m)$coefficients$cond["x", ]; if (is.finite(s[["Std. Error"]])) s[["z value"]] else NA } }); z <- z[!is.na(z)]
R <- data.frame(simulated_data_sets = length(z), share_wald_P_below_0.05 = mean(2 * pnorm(-abs(z)) < 0.05), share_wald_P_below_0.01 = mean(2 * pnorm(-abs(z)) < 0.01),
                share_P_below_0.05_with_t9_reference = mean(2 * pt(-abs(z), 9) < 0.05), share_P_below_0.01_with_t9_reference = mean(2 * pt(-abs(z), 9) < 0.01), z_needed_for_5_percent = unname(quantile(abs(z), 0.95)))
write.csv(R, "count_model_null_simulation.csv", row.names = FALSE); print(t(R))
