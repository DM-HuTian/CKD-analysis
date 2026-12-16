# ============================================================
# F11 - do NF-kB and Hypoxia survive without the immediate-early genes?
#
# F10 left two sets standing under ~ batch + group:
#   NFKB     NES +1.99  padj 0.0010   leading edge 22 genes, 10 of them IEG
#   Hypoxia  NES +1.87  padj 0.0038   leading edge 31 genes,  6 of them IEG
#
# Both leading edges are headed by FOS / JUN / DUSP1 / JUNB / ZFP36 - the AP-1
# core that rises in whichever sample sat longest before it was loaded. The
# batch term cannot touch that: handling time is not sequencing depth. So the
# question is just whether anything is left when those genes are taken out of
# the ranking altogether.
#
# Also measures the handling signal instead of assuming it: the 40-gene IEG
# module is run as its own set.
#
# Reuses what F10 left in the session (DE, PATH, NAMED, IEG). If R was
# restarted, run F10 again first.
#
# Paste into R. ~5 min - two fgsea passes over the whole collection, so that
# padj in both columns is computed the same way.
# ============================================================
suppressPackageStartupMessages(library(fgsea))
if (!all(vapply(c("DE", "PATH", "NAMED", "IEG"), exists, TRUE)))
  stop("run F10 first - this reuses its DE / PATH / NAMED / IEG objects")
OUT <- path.expand("~/brain/HIAC_v2_output/REBUILD/F10")
set.seed(1)

s_full  <- setNames(DE$B_batch_group$stat, DE$B_batch_group$gene)
s_noieg <- s_full[!(names(s_full) %in% IEG)]
cat(sprintf("ranking: %d genes -> %d after dropping %d IEG\n",
            length(s_full), length(s_noieg), sum(names(s_full) %in% IEG)))

# the IEG module as its own set: how big is the handling signal, measured
ieg_set <- list(IEG_MODULE = intersect(IEG, names(s_full)))
fi <- fgsea(ieg_set, s_full, minSize = 5, maxSize = 500, nPermSimple = 20000, eps = 0)
cat(sprintf("IEG module itself: %d genes, NES %+.2f, p %.3g   (NES > 0 = higher in LOW)\n",
            fi$size, fi$NES, fi$pval))
cat(sprintf("  leading edge: %s\n", paste(unlist(fi$leadingEdge), collapse = "/")))

go <- function(s) fgsea(PATH, s, minSize = 10, maxSize = 500, nPermSimple = 20000, eps = 0)
Gf <- go(s_full); Gn <- go(s_noieg)

cat("\n=============== ~ batch + group, with and without the IEG ===============\n")
cat(sprintf("%-12s | %19s | %19s | %s\n",
            "set", "all genes", "IEG dropped", "leading edge (IEG dropped)"))
res <- do.call(rbind, lapply(names(NAMED), function(k) {
  s <- NAMED[[k]]
  a <- Gf[Gf$pathway == s, ]; b <- Gn[Gn$pathway == s, ]
  if (!nrow(a) || !nrow(b)) return(NULL)
  le <- unlist(b$leadingEdge)
  cat(sprintf("%-12s | NES %+5.2f padj %7.3g | NES %+5.2f padj %7.3g | %2d: %s\n",
              k, a$NES, a$padj, b$NES, b$padj, length(le),
              paste(head(le, 10), collapse = "/")))
  data.frame(key = k, msigdb = s, n_ieg_in_set = sum(PATH[[s]] %in% IEG),
             NES_all = a$NES, padj_all = a$padj,
             NES_noIEG = b$NES, padj_noIEG = b$padj,
             le_n_all = length(unlist(a$leadingEdge)), le_n_noIEG = length(le),
             le_top_noIEG = paste(head(le, 15), collapse = "/"),
             stringsAsFactors = FALSE) }))
write.csv(res, file.path(OUT, "F11_no_ieg.csv"), row.names = FALSE)

cat(sprintf("\nwhole collection at padj < 0.05: %d with all genes, %d with IEG dropped\n",
            sum(Gf$padj < 0.05, na.rm = TRUE), sum(Gn$padj < 0.05, na.rm = TRUE)))
cat("\nreading it: padj stays small -> the set is more than the handling response.\n")
cat("            padj collapses    -> what survived depth control was AP-1, and\n")
cat("                                 the depth-matched arm is the only honest route.\n")
cat(sprintf("written: %s\n", file.path(OUT, "F11_no_ieg.csv")))
