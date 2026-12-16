# How far can the Wald P values of the count-based models be trusted with 12 donors?
# The clinical variable is permuted across donors within the sequencing-depth batch (counts and batch kept fixed) and the model is refitted.
# Output: the share of permuted data sets with Wald P < 0.05 (should be 5% if the test were exact) and a permutation P value for selected models.
suppressPackageStartupMessages(library(glmmTMB))
D <- read.csv("immune_clinical_donor_table.csv", stringsAsFactors = FALSE)
FEAT <- list(T_cells = c("n_T", "n_cells"), B_cells = c("n_B", "n_cells"), NK_cells = c("n_NK", "n_cells"), Monocytes = c("n_mono", "n_cells"), naive_CD8 = c("n_naiveCD8", "n_CD8"), naive_CD4 = c("n_naiveCD4", "n_CD4"))
zfit <- function(k, tot, x, d) { d$k <- d[[k]]; d$tot <- d[[tot]]; d$x <- as.numeric(scale(x))
  m <- tryCatch(suppressWarnings(glmmTMB(cbind(k, tot - k) ~ x + batch, family = betabinomial(), data = d)), error = function(e) NULL); if (is.null(m)) return(NA_real_)
  s <- summary(m)$coefficients$cond["x", ]; if (!is.finite(s[["Std. Error"]])) NA_real_ else s[["z value"]] }
permute <- function(x, batch) { for (b in unique(batch)) { i <- which(batch == b); x[i] <- x[i][sample.int(length(i))] }; x }
run <- function(fn, var, NP) { d <- D[!is.na(D[[var]]), ]; z0 <- zfit(FEAT[[fn]][1], FEAT[[fn]][2], d[[var]], d); z <- replicate(NP, zfit(FEAT[[fn]][1], FEAT[[fn]][2], permute(d[[var]], d$batch), d)); z <- z[!is.na(z)]
  data.frame(feature = fn, clinical = var, n = nrow(d), permutations = length(z), z_observed = z0, P_wald = 2 * pnorm(-abs(z0)), P_permutation = (1 + sum(abs(z) >= abs(z0))) / (length(z) + 1),
             share_wald_below_0.05 = mean(2 * pnorm(-abs(z)) < 0.05), share_wald_below_0.01 = mean(2 * pnorm(-abs(z)) < 0.01)) }
set.seed(20261125); NP <- 400
R <- do.call(rbind, c(lapply(names(FEAT), run, var = "mGFR", NP = NP), list(run("Monocytes", "Tinetti", NP), run("Monocytes", "age", NP), run("T_cells", "PWV", NP))))
write.csv(R, "composition_models_wald_calibration.csv", row.names = FALSE); op <- options(width = 220); R[, 5:9] <- signif(R[, 5:9], 3); print(R, row.names = FALSE)
cat("all permuted fits pooled: share with Wald P < 0.05 =", round(weighted.mean(R$share_wald_below_0.05, R$permutations), 3), "\n")
