# Inputs for planning the follow-up study: sample size for correlations, precision of the naive fraction by number of CD8 T cells, and how the functional tests behaved in these 12 donors.
OUT <- "/home/claude/clin/ms/out"; M <- read.csv(file.path(OUT, "donor_master.csv")); W <- read.csv("/home/claude/clin/out/MVFIT_clinical_function_wide.csv", check.names = FALSE)
n_rho <- function(r, power, alpha = .05, k = 0) ceiling(((qnorm(1 - alpha / 2) + qnorm(power)) / atanh(r))^2 + 3 + k)     # Fisher z; k = number of covariates in a partial correlation
SS <- expand.grid(rho = c(.3, .4, .5, .6), covariates = c(0, 2, 5)); SS$n_power80 <- mapply(n_rho, SS$rho, .8, .05, SS$covariates); SS$n_power90 <- mapply(n_rho, SS$rho, .9, .05, SS$covariates)
write.csv(SS, file.path(OUT, "followup_sample_size_correlation.csv"), row.names = FALSE); print(SS, row.names = FALSE)
cd8share <- 100 * M$nCD8 / M$n_cells
cat(sprintf("\nCD8 T cells as %% of all cells per donor: median %.1f (range %.1f to %.1f); CD8 T cells per donor: median %.0f (range %.0f to %.0f); donors with < 100 CD8 T cells: %.0f\n",
            median(cd8share), min(cd8share), max(cd8share), median(M$nCD8), min(M$nCD8), max(M$nCD8), sum(M$nCD8 < 100)))
PR <- data.frame(cd8_cells = c(50, 100, 300, 500, 1000)); PR$se_points_at_25pct <- round(100 * sqrt(.25 * .75 / PR$cd8_cells), 1); PR$ci95_halfwidth_points <- round(1.96 * PR$se_points_at_25pct, 1)
PR$pbmc_needed_at_median_share <- ceiling(PR$cd8_cells / (median(cd8share) / 100) / 100) * 100
write.csv(PR, file.path(OUT, "followup_precision_by_cd8_cells.csv"), row.names = FALSE); print(PR, row.names = FALSE)
tests <- list(c("gait", "Usual gait speed (m/s)"), c("tug", "Timed up-and-go (s)"), c("chair5", "Five-times chair rise (s)"), c("grip", "Grip strength (kg)"), c("tinetti", "Tinetti score (0-28)"), c("mmse", "MMSE (0-30)"),
              c("pwv", "Pulse-wave velocity (m/s)"), c("fat_pct", "Body fat, DXA (%)"), c("lean_kg", "Lean mass, DXA (kg)"), c("phase_angle", "Phase angle, BIA"))
FT <- do.call(rbind, lapply(tests, function(s) { v <- M[[s[1]]]; ok <- !is.na(v)
  data.frame(test = s[2], n_available = sum(ok), distinct_values = length(unique(v[ok])), at_best_possible = if (s[1] == "tinetti") sum(v == 28, na.rm = TRUE) else if (s[1] == "mmse") sum(v == 30, na.rm = TRUE) else NA,
             rho_age = round(cor(v[ok], M$age[ok], method = "spearman"), 2), rho_mGFR = round(cor(v[ok], M$mGFR[ok], method = "spearman"), 2)) }))
jh <- W$jump_s2lj_height_max_cm; FT <- rbind(FT, data.frame(test = "Jump height (cm)", n_available = sum(!is.na(jh)), distinct_values = length(unique(jh[!is.na(jh)])), at_best_possible = NA,
  rho_age = round(cor(jh, M$age[match(W$donor, M$donor)], method = "spearman", use = "complete.obs"), 2), rho_mGFR = round(cor(jh, M$mGFR[match(W$donor, M$donor)], method = "spearman", use = "complete.obs"), 2)))
write.csv(FT, file.path(OUT, "followup_functional_tests_behaviour.csv"), row.names = FALSE); print(FT, row.names = FALSE)
cat("\nEWGSOP2 flags (low grip / slow chair rise / slow gait):\n"); print(W[, c("donor", "low_grip_ewgsop2", "slow_chair_rise_ewgsop2", "slow_gait_ewgsop2")], row.names = FALSE)
