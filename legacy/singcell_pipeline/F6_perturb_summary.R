# ============================================================
# F6 perturbation summary - exploratory ranking
#
# Reads perturb_displacement_ds.csv and produces, for each of the four
# readouts, a ranked table of the candidate genes with:
#   - mean control-centred displacement across donors
#   - how many of the 12 donors agree in sign
#   - where the candidate sits in the distribution of the 60 control genes
#
# That last number is a percentile, not a calibrated P value: the pre-check
# showed the naive<->memory direction is entangled with detected-gene count
# within each class, so a gene that removes more information will move further
# for reasons that are not about identity. Report it as a ranking.
#
# Positive = toward naive. Negative = toward memory.
# Prior directions: BACH2/TCF7/LEF1 -> memory (negative)
#                   TBX21/PRDM1     -> naive  (positive)
#
# Paste into R. Seconds.
# ============================================================

F   <- path.expand("~/brain/HIAC_v2_output/REBUILD/F6/perturb_displacement_ds.csv")
OUT <- path.expand("~/brain/HIAC_v2_output/REBUILD/F6/perturb_summary_ds.csv")
PRIOR <- c(BACH2 = -1, TCF7 = -1, LEF1 = -1, TBX21 = +1, PRDM1 = +1)

d <- read.csv(F, stringsAsFactors = FALSE)
METRICS <- grep("^d_", names(d), value = TRUE)
cat(sprintf("%d rows | %d genes | %d donors | metrics: %s\n",
            nrow(d), length(unique(d$gene)), length(unique(d$donor)),
            paste(METRICS, collapse = ", ")))
cat("cells per gene (median):", median(table(paste(d$gene, d$kind))), "\n\n")

summarise <- function(metric) {
  a <- aggregate(d[[metric]], list(gene = d$gene, kind = d$kind, donor = d$donor), mean)
  names(a)[4] <- "v"
  ko <- a[a$kind != "overexpress", ]
  # per-donor control baseline: deleting any gene moves the cell a little
  base <- tapply(ko$v[ko$kind == "control"], ko$donor[ko$kind == "control"], mean)
  ko$A <- ko$v - base[ko$donor]
  # per-gene summary across donors
  g <- do.call(rbind, lapply(split(ko, ko$gene), function(s) data.frame(
    gene = s$gene[1], kind = s$kind[1], n_donor = nrow(s),
    effect = mean(s$A), sd = sd(s$A),
    same_sign = max(sum(s$A > 0), sum(s$A < 0)),
    stringsAsFactors = FALSE)))
  ctl <- g$effect[g$kind == "control"]
  g$pct_of_controls <- vapply(g$effect, function(e) mean(abs(ctl) < abs(e)), 0)
  g$metric <- metric
  g[order(g$kind != "candidate", -abs(g$effect)), ]
}

res <- do.call(rbind, lapply(METRICS, summarise))
write.csv(res, OUT, row.names = FALSE)

for (m in METRICS) {
  r <- res[res$metric == m, ]
  cand <- r[r$kind == "candidate", ]
  ctl  <- r[r$kind == "control", ]
  cat(sprintf("\n=== %s ===  control genes: mean %+.4f, sd %.4f (n = %d)\n",
              m, mean(ctl$effect), sd(ctl$effect), nrow(ctl)))
  cat(sprintf("%-8s %9s %8s %9s %10s %8s  %s\n",
              "gene", "effect", "sd", "donors", "vs ctrl", "prior", "direction"))
  for (i in seq_len(nrow(cand))) {
    x <- cand[i, ]; p <- PRIOR[[x$gene]]
    hit <- if (is.null(p)) "" else if (sign(x$effect) == p) "as predicted" else "OPPOSITE"
    cat(sprintf("%-8s %+9.4f %8.4f %5d/%-3d %9.0f%% %8s  %s\n",
                x$gene, x$effect, x$sd, x$same_sign, x$n_donor,
                100 * x$pct_of_controls,
                ifelse(is.null(p), "-", ifelse(p > 0, "naive", "memory")), hit))
  }
}

# ---- artefact check 1: is overexpression just minus deletion? (graveyard #4) ----
cat("\n=== OE vs KO, per cell (r near -1 means OE carries no independent info) ===\n")
for (g in unique(d$gene[d$kind == "overexpress"])) {
  a <- d[d$gene == g & d$kind == "overexpress", ]
  b <- d[d$gene == g & d$kind == "candidate", ]
  m <- merge(a, b, by = "cell", suffixes = c(".oe", ".ko"))
  if (nrow(m) < 10) { cat(sprintf("  %-8s too few shared cells (%d)\n", g, nrow(m))); next }
  r <- cor(m[[paste0(METRICS[1], ".oe")]], m[[paste0(METRICS[1], ".ko")]])
  cat(sprintf("  %-8s n = %4d   r = %+.3f   %s\n", g, nrow(m), r,
              ifelse(r < -0.95, "<- NOT independent; do not report OE as separate evidence", "ok")))
}

# ---- artefact check 2: does displacement size track detection? ----
cat("\n=== |displacement| vs detected genes per cell ===\n")
for (m in METRICS) {
  s <- d[d$kind == "candidate", ]
  cat(sprintf("  %-18s r = %+.3f%s\n", m,
              cor(abs(s[[m]]), log10(pmax(s$n_genes, 1))),
              ifelse(abs(cor(abs(s[[m]]), log10(pmax(s$n_genes, 1)))) > 0.4,
                     "   <- size is partly a function of depth", "")))
}

# ---- artefact check 3: do all candidates move the same way? ----
cat("\n=== direction spread across candidates (all one way = a baseline, not an axis) ===\n")
for (m in METRICS) {
  cand <- res[res$metric == m & res$kind == "candidate", ]
  cat(sprintf("  %-18s %d positive / %d negative\n", m,
              sum(cand$effect > 0), sum(cand$effect < 0)))
}
cat(sprintf("\nwritten: %s\n", OUT))
