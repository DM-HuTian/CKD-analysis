# Adds the comparison of the two groups below the per-participant table:
# number of participants with each condition (Fisher's exact test) and median (range) of the scores (exact permutation rank-sum test, all 924 splits).
C <- read.csv("charlson_per_participant.csv", check.names = FALSE)
items <- setdiff(names(C), c("donor", "CCI", "age_points", "CCI_age_adjusted")); scores <- c("CCI", "age_points", "CCI_age_adjusted")
C[items] <- lapply(C[items], function(x) as.integer(as.logical(x) | x %in% c(1, "1")))          # TRUE/FALSE or 1/0 -> 1/0
hi <- grepl("^HIGH", C$donor); splits <- combn(12, 6)
perm_p <- function(x) { r <- rank(x); obs <- sum(r[hi]); null <- apply(splits, 2, function(i) sum(r[i])); mean(abs(null - 39) >= abs(obs - 39) - 1e-9) }
mr <- function(x) sprintf("%g (%g-%g)", median(x), min(x), max(x))
high <- c(sapply(items, function(k) as.character(sum(C[[k]][hi]))), sapply(scores, function(k) mr(C[[k]][hi])))
low  <- c(sapply(items, function(k) as.character(sum(C[[k]][!hi]))), sapply(scores, function(k) mr(C[[k]][!hi])))
p    <- c(sapply(items, function(k) fisher.test(table(factor(C[[k]], 0:1), hi))$p.value), sapply(scores, function(k) perm_p(C[[k]])))
test <- c(rep("Fisher exact", length(items)), rep("exact rank-sum", length(scores)))
out <- rbind(as.data.frame(lapply(C, as.character), check.names = FALSE),
             setNames(data.frame(t(c("High mGFR (n = 6): n or median (range)", high[names(C)[-1]]))), names(C)),
             setNames(data.frame(t(c("Low mGFR (n = 6): n or median (range)", low[names(C)[-1]]))), names(C)),
             setNames(data.frame(t(c("P", formatC(p[names(C)[-1]], format = "f", digits = 3)))), names(C)),
             setNames(data.frame(t(c("Test", test[match(names(C)[-1], c(items, scores))]))), names(C)))
write.csv(out, "charlson_with_group_statistics.csv", row.names = FALSE)
s <- data.frame(item = c(items, scores), high = high[c(items, scores)], low = low[c(items, scores)], P = round(p[c(items, scores)], 3), test = test); print(s, row.names = FALSE)
cat("\nWritten:", file.path(getwd(), "charlson_with_group_statistics.csv"), "\n")
