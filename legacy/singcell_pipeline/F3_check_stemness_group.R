# ============================================================
# F3 follow-up — do naive/stemness genes fall as a GROUP in all CD8?
# Uses the batch-concordant gene table from F3_unbiased_pathway.R (All_CD8).
# Question: is LEF1 alone, or is the whole stemness programme coordinately down
# while effector/differentiation genes go up? Group-level = far stronger evidence.
# Self-contained (reads the saved csv). Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(dplyr) })

OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"
r <- read.csv(file.path(OUT, "F3_unbiased_All_CD8.csv"))   # from previous script

# pre-specified marker groups (literature-standard)
STEM <- c("LEF1","TCF7","SELL","CCR7","IL7R","BACH2","KLF2","FOXP1","NELL2","MAL",
          "ACTN1","PASK","TXK","NOSIP","CD27","CD28","FOXO1","SATB1","BCL11B","ID3")
EFF  <- c("GZMA","GZMB","GZMH","GZMK","PRF1","NKG7","GNLY","KLRG1","EOMES","TBX21",
          "CX3CR1","FGFBP2","S100A4","CCL5","KLRD1","ADGRG1","ZEB2","CST7","CTSW","FCGR3A")

look <- function(genes, tag) {
  d <- r %>% filter(gene %in% genes) %>%
    select(gene, meanExpr, rho_all, P_all, rho_shallow, padj, concordant) %>%
    arrange(desc(rho_all))
  cat(sprintf("\n########## %s (found %d / %d tested) ##########\n", tag, nrow(d), length(genes)))
  if (nrow(d)==0) { cat("  none passed the expression filter\n"); return(invisible(NULL)) }
  print(d %>% mutate(across(where(is.numeric), ~round(.,3))) %>% as.data.frame(), row.names=FALSE)
  # group summary
  pos <- sum(d$rho_all>0); neg <- sum(d$rho_all<0)
  sig_conc <- sum(d$P_all<0.05 & d$concordant, na.rm=TRUE)
  cat(sprintf("\n  direction: %d positive (higher at HIGH mGFR) | %d negative\n", pos, neg))
  cat(sprintf("  P<0.05 & batch-concordant: %d / %d\n", sig_conc, nrow(d)))
  # binomial sign test vs 50/50
  bt <- binom.test(max(pos,neg), nrow(d), 0.5)
  cat(sprintf("  sign test (is the group coordinated?): P = %.4f\n", bt$p.value))
  invisible(d)
}

cat("=== Question: does the STEMNESS programme drop as a GROUP with lower mGFR? ===\n")
cat("(positive rho = gene higher when mGFR is higher = lower when kidney is worse)\n")
st <- look(STEM, "NAIVE / STEMNESS genes")
ef <- look(EFF,  "EFFECTOR / DIFFERENTIATION genes")

# ---- direct comparison: are the two groups oppositely directed? ----
if (!is.null(st) && !is.null(ef) && nrow(st)>2 && nrow(ef)>2) {
  cat("\n########## STEMNESS vs EFFECTOR: opposite directions? ##########\n")
  cat(sprintf("  stemness  mean rho = %+.3f (n=%d)\n", mean(st$rho_all), nrow(st)))
  cat(sprintf("  effector  mean rho = %+.3f (n=%d)\n", mean(ef$rho_all), nrow(ef)))
  w <- wilcox.test(st$rho_all, ef$rho_all)
  cat(sprintf("  Wilcoxon (stemness vs effector rho): P = %.4f\n", w$p.value))
  cat("\n  -> stemness positive AND effector negative = coordinated shift away from\n")
  cat("     the naive/stem state as kidney function declines (a real mechanism lead).\n")
}

cat("\n########## VERDICT ##########\n")
cat("STRONG if: stemness genes mostly POSITIVE rho, effector mostly NEGATIVE,\n")
cat("           sign tests significant, and most are batch-concordant.\n")
cat("WEAK if : mixed directions -> LEF1 was an isolated hit, not a programme.\n")
