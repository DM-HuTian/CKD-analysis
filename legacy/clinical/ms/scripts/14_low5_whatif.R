# What the primary estimate would be if the measured GFR of the donor with the lowest value (LOW5, 9.4) were different.
# The parent study's protocol states that iohexol clearance is measured when a known eGFR is above 25 mL/min/1.73 m2, so 9.4 is unexpected.
# This is not a correction of the data: it shows how much the estimate depends on this one value.
suppressPackageStartupMessages(library(glmmTMB))
OUT <- "/home/claude/clin/ms/out"; M <- read.csv(file.path(OUT, "donor_master.csv"))
fit <- function(dat) { wm <- NULL
  m <- withCallingHandlers(glmmTMB(cbind(nN8, nCD8 - nN8) ~ I(mGFR / 10) + batch, family = betabinomial(), data = dat), warning = function(w) { wm <<- c(wm, conditionMessage(w)); invokeRestart("muffleWarning") })
  stopifnot(isTRUE(m$sdr$pdHess), is.null(wm)); g <- summary(m)$coefficients$cond[2, ]
  c(OR = exp(g[[1]]), lo = exp(g[[1]] - 1.96 * g[[2]]), hi = exp(g[[1]] + 1.96 * g[[2]]), P = g[[4]]) }
row <- function(label, dat) { r <- fit(dat); f <- dat$nN8 / dat$nCD8
  data.frame(scenario = label, n = nrow(dat), mGFR_LOW5 = if ("LOW5" %in% dat$donor) dat$mGFR[dat$donor == "LOW5"] else NA, OR = r[["OR"]], lo = r[["lo"]], hi = r[["hi"]], P = r[["P"]],
             spearman_rho = cor(f, dat$mGFR, method = "spearman"), spearman_P = cor.test(f, dat$mGFR, method = "spearman", exact = TRUE)$p.value) }
R <- row("as recorded (9.4)", M)
for (g in c(15, 20, 25, 30, 35)) { d <- M; d$mGFR[d$donor == "LOW5"] <- g; R <- rbind(R, row(sprintf("LOW5 set to %d", g), d)) }
R <- rbind(R, row("LOW5 left out", M[M$donor != "LOW5", ]))
stopifnot(abs(R$OR[1] - 1.27) < .006)
write.csv(R, file.path(OUT, "low5_mgfr_whatif.csv"), row.names = FALSE)
P <- R; P[, 4:9] <- round(P[, 4:9], 3); print(P, row.names = FALSE)
