suppressPackageStartupMessages(library(glmmTMB))
W <- read.csv("out/MVFIT_clinical_function_wide.csv"); imm <- read.csv("/mnt/user-data/uploads/singcell/F2/SourceData_F2.csv"); names(imm)[1] <- "donor"; stopifnot(identical(W$donor, imm$donor))
x <- data.frame(donor = W$donor, batch = imm$batch, mGFR = imm$mGFR, nCD8 = imm$nCD8, nN8 = imm$nN8, gait_usual = W$gait_usual_m_s, jump_height = W$jump_s2lj_height_max_cm, dxa_hip_l_t = W$dxa_hip_left_t)
for (v in c("gait_usual", "jump_height", "dxa_hip_l_t")) {
  dat <- x[!is.na(x[[v]]), ]
  co <- summary(glmmTMB(cbind(nN8, nCD8 - nN8) ~ I(mGFR / 10) + batch, family = betabinomial(), data = dat))$coefficients$cond["I(mGFR/10)", ]
  cat(sprintf("%-12s n = %d, excluded: %s | unadjusted OR = %.2f (%.2f-%.2f), P = %.3f\n", v, nrow(dat), paste(setdiff(x$donor, dat$donor), collapse = ", "), exp(co[[1]]), exp(co[[1]] - 1.96 * co[[2]]), exp(co[[1]] + 1.96 * co[[2]]), co[[4]]))
}
