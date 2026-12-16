# ============================================================
# F12 - is the IEG signal an in vivo state or a handling artifact?
#
# F11 showed NFKB's significance rides on 29 IEG. That leaves one question:
# are those 29 genes elevated in LOW donors because LOW donors are inflamed,
# or because their tubes sat longer? Three readouts, seconds to run:
#
#   1. the IEG module as its own gene set (the line F11 printed and scrolled off)
#   2. the donor-level IEG score against mGFR, against the depth batch, and
#      against %MT - the classic dissociation / handling stress marker
#   3. IEG score ~ batch + mGFR, so mGFR is asked beyond depth
#
# If IEG tracks %MT and not mGFR -> handling. If it tracks mGFR beyond batch
# and %MT -> the AP-1 programme is part of the phenotype, and F11's collapse
# was power loss from pulling 29 genes out of a 200-gene set.
#
# Reuses the F10/F11 session (fi, PB, cd, cnt, md, is_cd8, IEG).
# Paste into R.
# ============================================================
if (!all(vapply(c("fi", "PB", "cd", "cnt", "md", "is_cd8", "IEG"), exists, TRUE)))
  stop("run F10 then F11 first - this reuses their objects")

cat(sprintf("IEG module as a set: %d genes, NES %+.2f, p %.4g   (NES > 0 = higher in LOW)\n",
            fi$size, fi$NES, fi$pval))
cat(sprintf("  leading edge: %s\n\n", paste(unlist(fi$leadingEdge), collapse = "/")))

L <- log2(t(t(PB) / colSums(PB)) * 1e6 + 1)
inset <- rownames(L) %in% IEG
ieg <- colMeans(t(scale(t(L[inset, , drop = FALSE]))))
cat(sprintf("donor IEG score from %d of the %d IEG present in the pseudobulk\n\n",
            sum(inset), length(IEG)))

mtrow <- grep("^MT-", rownames(cnt))
pmt <- vapply(rownames(cd), function(d) {
  j <- is_cd8 & md$.donor == d
  100 * sum(cnt[mtrow, j]) / sum(cnt[, j]) }, numeric(1))
ncell <- vapply(rownames(cd), function(d) sum(is_cd8 & md$.donor == d), 0L)

print(data.frame(donor = rownames(cd), mGFR = round(cd$mGFR, 1),
                 group = as.character(cd$group), batch = as.character(cd$batch),
                 IEG = round(ieg, 2), pctMT = round(pmt, 2), nCD8 = ncell),
      row.names = FALSE)

cat(sprintf("\nIEG vs mGFR  r = %+.3f\nIEG vs %%MT   r = %+.3f\nIEG vs nCD8  r = %+.3f\n",
            cor(ieg, cd$mGFR), cor(ieg, pmt), cor(ieg, ncell)))
cat(sprintf("%%MT vs mGFR  r = %+.3f   (if this is large, %%MT cannot adjudicate)\n",
            cor(pmt, cd$mGFR)))

cat("\n--- IEG ~ batch + mGFR ---\n")
print(round(summary(lm(ieg ~ cd$batch + cd$mGFR))$coefficients, 4))
cat("\n--- IEG ~ batch + pctMT + mGFR ---\n")
print(round(summary(lm(ieg ~ cd$batch + pmt + cd$mGFR))$coefficients, 4))
