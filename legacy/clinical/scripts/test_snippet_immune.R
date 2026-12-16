out <- commandArgs(trailingOnly = TRUE)[1]
invisible(capture.output(source("/home/claude/clin/scripts/snippet_v4.R", encoding = "UTF-8")))     # creates d and key, as in the user's session
png(file.path(out, "naiveCD8_vs_clinical.png"), width = 2400, height = 1560, res = 260)
source("/home/claude/clin/scripts/snippet_immune.R", encoding = "UTF-8", echo = FALSE)
dev.off()
write.csv(cbind(res[1:2], round(res[-(1:2)], 4)), file.path(out, "naiveCD8_vs_clinical_spearman.csv"), row.names = FALSE)
cat("rho naive CD8 ~ mGFR (n = 12):", round(sp(x$naive_cd8, x$mGFR)[["rho"]], 3), "| range of mGFR partial rho:", round(range(res$feat_mGFR_adj), 2), "\n")
source("/home/claude/clin/scripts/snippet_immune_bb.R", encoding = "UTF-8", echo = FALSE)
write.csv(cbind(res_bb[1:2], round(res_bb[3:5], 4), P = signif(res_bb$P, 4)), file.path(out, "naiveCD8_betabinomial_adjusted.csv"), row.names = FALSE)
# same-n unadjusted OR for each covariate subset, to quantify the change on adjustment
bb0 <- function(v) { dat <- x[!is.na(x[[v]]), ]; co <- summary(glmmTMB(cbind(nN8, nCD8 - nN8) ~ I(mGFR / 10) + batch, family = betabinomial(), data = dat))$coefficients$cond["I(mGFR/10)", ]; exp(co[[1]]) }
pcov <- function(v) { dat <- x[!is.na(x[[v]]), ]; f <- as.formula(paste0("cbind(nN8, nCD8 - nN8) ~ I(mGFR / 10) + batch + scale(", v, ")")); summary(glmmTMB(f, family = betabinomial(), data = dat))$coefficients$cond[4, 4] }
chg <- data.frame(variable = vars, OR_same_n = sapply(vars, bb0), OR_adj = res_bb$OR[-1], p_cov = sapply(vars, pcov)); chg$diff <- chg$OR_adj - chg$OR_same_n
write.csv(chg, file.path(out, "_or_change.csv"), row.names = FALSE)
print(cbind(chg[1], round(chg[-1], 3)), row.names = FALSE)
