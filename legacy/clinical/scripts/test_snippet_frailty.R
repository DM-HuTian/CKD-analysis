out <- commandArgs(trailingOnly = TRUE)[1]
invisible(capture.output(source("/home/claude/clin/scripts/snippet_v4.R", encoding = "UTF-8")))            # d, key
pdf(NULL); invisible(capture.output(source("/home/claude/clin/scripts/snippet_immune.R", encoding = "UTF-8"))); dev.off()   # x, sp, pc, look, vars
png(file.path(out, "performance_vs_immune_ageing.png"), width = 2400, height = 1560, res = 260)
source("/home/claude/clin/scripts/snippet_frailty.R", encoding = "UTF-8", echo = FALSE)
dev.off()
ref <- read.csv("/home/claude/clin/frailty/_correlations_full.csv")
cat("matches the first analysis: age", isTRUE(all.equal(res2$age, ref$rho_age)), "| mGFR", isTRUE(all.equal(res2$mGFR, ref$rho_mGFR)), "| perf", isTRUE(all.equal(res2$perf, ref$rho_perf)),
    "| adj mGFR", isTRUE(all.equal(res2$perf_adj_mGFR, ref$perf_adj_mGFR)), "| no LOW1", isTRUE(all.equal(res2$perf_no_LOW1, ref$rho_perf_noLOW1)), "\n")
write.csv(cbind(res2[1:2], round(res2[-(1:2)], 4)), file.path(out, "performance_vs_immune_ageing_correlations.csv"), row.names = FALSE)
write.csv(cbind(x[, c("donor", "group", "sex", "age", "mGFR", "batch", "gait_usual", "tug", "chair5", "grip_max")], perf = round(x$perf, 4), round(imm2, 4)), file.path(out, "performance_vs_immune_ageing_donor_table.csv"), row.names = FALSE)
