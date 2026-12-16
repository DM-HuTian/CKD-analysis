# Examination period and sample-label batch: can either explain the association of the naive CD8 fraction with mGFR?
# (The meaning of the sample-label prefix as a processing batch is an assumption to be confirmed with laboratory records.)
suppressPackageStartupMessages(library(glmmTMB))
OUT <- "/home/claude/clin/ms/out"; M <- read.csv(file.path(OUT, "donor_master.csv")); W <- read.csv("/home/claude/clin/out/MVFIT_clinical_function_wide.csv", check.names = FALSE)
sid <- W$sample_id[match(M$donor, W$donor)]; M$label_batch <- ifelse(grepl("^Nh", sid), "D", c(C240912 = "A", C240920 = "B", C250407 = "C")[substr(sid, 1, 7)])
print(table(M$label_batch, M$group)); print(table(M$label_batch, M$exam_period)); print(table(M$label_batch, M$batch))
fit <- function(dat, rhs) { wm <- NULL
  m <- withCallingHandlers(glmmTMB(as.formula(paste("cbind(nN8, nCD8 - nN8) ~", rhs)), family = betabinomial(), data = dat), warning = function(w) { wm <<- c(wm, conditionMessage(w)); invokeRestart("muffleWarning") })
  co <- summary(m)$coefficients$cond[2, ]; data.frame(model = rhs, n = nrow(dat), OR = exp(co[[1]]), lo = exp(co[[1]] - 1.96 * co[[2]]), hi = exp(co[[1]] + 1.96 * co[[2]]), P = co[[4]], ok = isTRUE(m$sdr$pdHess) && is.null(wm)) }
late <- M[M$exam_period == "late", ]; cat("late-period donors:", late$donor, "| mGFR range", range(late$mGFR), "\n")
R <- rbind(fit(M, "I(mGFR / 10) + batch"), fit(M, "I(mGFR / 10) + label_batch"), fit(late, "I(mGFR / 10)"), fit(late, "I(mGFR / 10) + batch"),
           fit(M[M$group == "LOW", ], "I(mGFR / 10)"), fit(M[M$batch == "Shallow", ], "I(mGFR / 10) + label_batch"))
R$subset <- c("all", "all", "late period", "late period", "low-mGFR group", "shallow libraries"); num <- sapply(R, is.numeric); R[num] <- round(R[num], 4); print(R, row.names = FALSE)
write.csv(R, file.path(OUT, "period_and_label_batch_models.csv"), row.names = FALSE)
cat("\nwithin label batches (naive % of CD8; H = high mGFR, L = low mGFR):\n")
for (b in sort(unique(M$label_batch))) { d <- M[M$label_batch == b, ]; cat(sprintf("  batch %s: %s\n", b, paste(sprintf("%s %.1f", sub("HIGH", "H", sub("LOW", "L", d$donor)), d$naive_cd8_pct), collapse = "; "))) }
pairs <- do.call(rbind, lapply(unique(M$label_batch), function(b) { d <- M[M$label_batch == b, ]; h <- d[d$group == "HIGH", ]; l <- d[d$group == "LOW", ]; if (!nrow(h) || !nrow(l)) return(NULL)
  expand.grid(h = h$naive_cd8_pct, l = l$naive_cd8_pct) }))
cat(sprintf("within-batch high-low pairs: %d; high > low in %d\n", nrow(pairs), sum(pairs$h > pairs$l)))
cat(sprintf("late period: Spearman rho naive %% ~ mGFR = %.2f (n = %d)\n", cor(late$naive_cd8_pct, late$mGFR, method = "spearman"), nrow(late)))
