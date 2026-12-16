suppressPackageStartupMessages(library(glmmTMB))
args <- commandArgs(trailingOnly = TRUE)
W <- read.csv(args[1]); imm <- read.csv(args[2]); names(imm)[1] <- "donor"; stopifnot(identical(W$donor, imm$donor))
x <- data.frame(donor = W$donor, batch = imm$batch, mGFR = imm$mGFR, nCD8 = imm$nCD8, nN8 = imm$nN8, age = imm$age, bmi = W$bmi, sbp = W$sbp_mean_1to3, dbp = W$dbp_mean_1to3,
                gait_usual = W$gait_usual_m_s, gait_max = W$gait_max_m_s, tug = W$tug_best_s, grip_max = W$grip_max_kg, chair5 = W$chair_rise_5x_s, tinetti = W$tinetti_total,
                jump_height = W$jump_s2lj_height_max_cm, jump_efi = W$jump_s2lj_efi_max_pct, dxa_fat_pct = W$dxa_fat_pct, dxa_lean_kg = W$dxa_lean_kg, dxa_hip_l_t = W$dxa_hip_left_t)
fit <- function(dat, cov = NULL) {
  f <- if (is.null(cov)) cbind(nN8, nCD8 - nN8) ~ I(mGFR / 10) + batch else as.formula(sprintf("cbind(nN8, nCD8 - nN8) ~ I(mGFR / 10) + batch + scale(%s)", cov))
  m <- tryCatch(glmmTMB(f, family = betabinomial(), data = dat), error = function(e) NULL, warning = function(w) structure(list(w = conditionMessage(w)), class = "warn"))
  if (is.null(m) || inherits(m, "warn")) return(c(OR = NA, lo = NA, hi = NA, p = NA, conv = 0, or_cov = NA, p_cov = NA))
  co <- summary(m)$coefficients$cond
  b <- co["I(mGFR/10)", ]
  oc <- if (is.null(cov)) c(NA, NA) else c(exp(co[4, 1]), co[4, 4])
  c(OR = exp(b[[1]]), lo = exp(b[[1]] - 1.96 * b[[2]]), hi = exp(b[[1]] + 1.96 * b[[2]]), p = b[[4]], conv = as.numeric(m$sdr$pdHess), or_cov = oc[1], p_cov = oc[2])
}
base <- fit(x)
cat(sprintf("base model (n = 12): OR per 10 mL/min = %.2f (%.2f-%.2f), p = %.4f, pdHess = %d\n", base["OR"], base["lo"], base["hi"], base["p"], base["conv"]))
vars <- setdiff(names(x), c("donor", "batch", "mGFR", "nCD8", "nN8"))
res <- do.call(rbind, lapply(vars, function(v) { dat <- x[complete.cases(x[, c("mGFR", v)]), ]; b0 <- fit(dat); a <- fit(dat, v)
  data.frame(covariate = v, n = nrow(dat), OR_unadj_same_n = round(b0[["OR"]], 2), OR_adj = round(a[["OR"]], 2), lo = round(a[["lo"]], 2), hi = round(a[["hi"]], 2), p = signif(a[["p"]], 2),
             pdHess = a[["conv"]], OR_cov_per_SD = round(a[["or_cov"]], 2), p_cov = signif(a[["p_cov"]], 2)) }))
print(res, row.names = FALSE)
cat("range of adjusted OR:", range(res$OR_adj, na.rm = TRUE), "\n")
