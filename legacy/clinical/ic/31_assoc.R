# Associations between immune-cell composition and clinical variables at the donor level (12 donors; exploratory).
# Per pair: Spearman correlation with a permutation P value (100,000 permutations, 1,000,000 for pairs near the 5% threshold; mid-ranks for ties), Benjamini-Hochberg adjustment over all pairs,
# partial Spearman correlation given measured GFR and given the sequencing-depth batch (Pearson correlation of rank residuals; t distribution with n - 3 df),
# and the weakest correlation obtained when one donor is left out.
# Whole map: clinical records are permuted across donors as a block (10,000 times), which keeps the correlations among clinical variables and among immune features,
# to obtain the number of pairs expected to pass the nominal 5% threshold by chance and the family-wise P value of the strongest pair.
D <- read.csv("immune_clinical_donor_table.csv", stringsAsFactors = FALSE)
IMM <- c("T_cells", "B_cells", "NK_cells", "Monocytes", "Dendritic_cells", "CD4_CD8_ratio", "MAIT_of_T", "gd_T_of_T", "naive_CD8", "CM_CD8", "EM_CD8", "TE_CD8",
         "naive_CD4", "Treg_CD4", "Tfh_CD4", "Th1_CD4", "Th2_CD4", "Th17_CD4", "TE_CD4", "naive_B", "CD16_mono",
         "lymphocytes_blood", "monocytes_blood", "MLR", "NLR", "naive_CD8_per_uL")
CLI <- c("mGFR", "eGFR", "UACR_log", "age", "female", "BMI", "body_fat", "lean_mass_z", "SBP", "DBP", "PWV", "gait_speed", "TUG", "chair_rise", "grip_z", "jump_height", "Tinetti", "performance_score",
         "hip_T", "haemoglobin", "HbA1c", "LDL", "cardiometabolic_n", "hypertension", "atrial_fibrillation", "cardiovascular_disease", "GDS15", "MMSE")
stopifnot(all(c(IMM, CLI) %in% names(D)), !anyDuplicated(c(IMM, CLI)))
B <- 1e5; set.seed(20261123); PERM <- lapply(1:12, function(n) if (n >= 8) t(replicate(B, sample.int(n))) else NULL)
sp <- function(x, y) { ok <- !is.na(x) & !is.na(y); n <- sum(ok); rx <- rank(x[ok]); ry <- rank(y[ok]); rho <- cor(rx, ry)
  zx <- (rx - mean(rx)) / sqrt(sum((rx - mean(rx))^2)); m <- matrix(ry[PERM[[n]]], nrow = B); m <- (m - mean(ry)) / sqrt(sum((ry - mean(ry))^2))
  null <- as.vector(m %*% zx); c(n = n, rho = rho, P = (1 + sum(abs(null) >= abs(rho) - 1e-12)) / (B + 1)) }
part <- function(x, y, z) { ok <- !is.na(x) & !is.na(y) & !is.na(z); n <- sum(ok); rx <- rank(x[ok]); ry <- rank(y[ok]); rz <- rank(z[ok])
  r <- cor(resid(lm(rx ~ rz)), resid(lm(ry ~ rz))); t <- r * sqrt((n - 3) / (1 - r^2)); c(r, 2 * pt(-abs(t), n - 3)) }
loo <- function(x, y) { ok <- which(!is.na(x) & !is.na(y)); full <- cor(x[ok], y[ok], method = "spearman"); v <- sapply(ok, function(j) cor(x[setdiff(ok, j)], y[setdiff(ok, j)], method = "spearman"))
  k <- which.min(sign(full) * v); list(v[k], D$donor[ok[k]]) }
deep <- as.numeric(D$batch == "Deep")
R <- do.call(rbind, lapply(IMM, function(i) do.call(rbind, lapply(CLI, function(k) {
  a <- sp(D[[i]], D[[k]]); g <- if (k %in% c("mGFR", "eGFR")) c(NA, NA) else part(D[[i]], D[[k]], D$mGFR); b <- part(D[[i]], D[[k]], deep); l <- loo(D[[i]], D[[k]])
  data.frame(immune = i, clinical = k, n = a[["n"]], rho = a[["rho"]], P = a[["P"]], rho_given_mGFR = g[1], P_given_mGFR = g[2], rho_given_batch = b[1], P_given_batch = b[2],
             rho_leave_one_out_weakest = l[[1]], donor_left_out = l[[2]]) }))))
# pairs close to the 5% threshold: 1,000,000 further permutations, so that the Monte Carlo error (about 0.0002) does not decide on which side they fall
near <- which(R$P > 0.03 & R$P < 0.08); set.seed(20261126); exc <- numeric(length(near)); NB <- 10
for (b in seq_len(NB)) { PERM <- lapply(1:12, function(n) if (n >= 8) t(replicate(B, sample.int(n))) else NULL)
  exc <- exc + sapply(near, function(j) { x <- D[[R$immune[j]]]; y <- D[[R$clinical[j]]]; ok <- !is.na(x) & !is.na(y); n <- sum(ok); rx <- rank(x[ok]); ry <- rank(y[ok])
    zx <- (rx - mean(rx)) / sqrt(sum((rx - mean(rx))^2)); m <- matrix(ry[PERM[[n]]], nrow = B); m <- (m - mean(ry)) / sqrt(sum((ry - mean(ry))^2)); sum(abs(as.vector(m %*% zx)) >= abs(R$rho[j]) - 1e-12) }) }
R$permutations <- B; R$permutations[near] <- NB * B; R$P[near] <- (1 + exc) / (NB * B + 1); cat("pairs refined with 1,000,000 permutations:", length(near), "\n")
R$FDR <- p.adjust(R$P, "BH"); R <- R[, c("immune", "clinical", "n", "rho", "P", "FDR", "rho_given_mGFR", "P_given_mGFR", "rho_given_batch", "P_given_batch", "rho_leave_one_out_weakest", "donor_left_out", "permutations")]
write.csv(R, "immune_clinical_correlations.csv", row.names = FALSE)

# whole-map permutation
I <- as.matrix(D[, IMM]); C <- as.matrix(D[, CLI])
stat <- function(Cm) { r <- suppressWarnings(cor(I, Cm, method = "spearman", use = "pairwise.complete.obs")); n <- crossprod(!is.na(I), !is.na(Cm)); p <- 2 * pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2); c(sum(p < 0.05), sum(p < 0.01), min(p)) }
obs <- stat(C); set.seed(20261124); NP <- 1e4; nul <- t(replicate(NP, stat(C[sample.int(12), , drop = FALSE])))
G <- data.frame(quantity = c("pairs", "pairs with nominal P < 0.05 (t approximation)", "expected by chance: median of permutations", "expected by chance: 2.5th to 97.5th percentile", "permutation P for the number of pairs with P < 0.05",
  "pairs with nominal P < 0.01 (t approximation)", "expected by chance: median of permutations (P < 0.01)", "permutation P for the number of pairs with P < 0.01", "smallest nominal P in the map", "family-wise P of the strongest pair"),
  value = c(nrow(R), obs[1], median(nul[, 1]), paste(quantile(nul[, 1], c(0.025, 0.975)), collapse = " to "), signif((1 + sum(nul[, 1] >= obs[1])) / (NP + 1), 3),
            obs[2], median(nul[, 2]), signif((1 + sum(nul[, 2] >= obs[2])) / (NP + 1), 3), signif(obs[3], 3), signif((1 + sum(nul[, 3] <= obs[3])) / (NP + 1), 3)))
write.csv(G, "immune_clinical_whole_map_test.csv", row.names = FALSE); print(G, row.names = FALSE, right = FALSE)

cat("pairs:", nrow(R), "| permutation P < 0.05:", sum(R$P < 0.05), "| P < 0.01:", sum(R$P < 0.01), "| smallest FDR:", signif(min(R$FDR), 2), "\n"); print(head(R[order(R$P), 1:7], 12), row.names = FALSE, digits = 3)
