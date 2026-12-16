# In silico perturbation: virtual KO, overexpression, TF screen.
# Readout = cosine(simulated shift, observed HIGH->LOW shift) in Naive CD8.
# KO reproducing LOW -> cos_KO > 0 ; OE rescuing toward HIGH -> cos_OE < 0.
suppressPackageStartupMessages({ library(Matrix); library(ggplot2); library(ggrepel) })

PROJ_ROOT <- "~/brain"
OUT_ATAC  <- file.path(PROJ_ROOT, "HIAC_v2_output/05_scATAC")
COL_CT    <- "singleR_label"
FOCUS_CT  <- "Naive CD8 T cells"
N_PROP    <- 3
FOCUS_TFS <- c("TCF7","LEF1","FOS","FOSB","JUN","JUNB","JUND","ATF3","BATF","KLF2","STAT1",
               "RFX1","RFX2","RFX3","RFX5","RUNX1","RUNX2","RUNX3")
fam_of <- function(tf) { tf <- toupper(tf)
  if (grepl("^FOS|^JUN|^ATF3$|^BATF|^JDP2", tf)) "AP-1"
  else if (grepl("^RFX[0-9]", tf)) "RFX"
  else if (grepl("^RUNX[0-9]", tf)) "RUNX"
  else if (tf %in% c("TCF7","LEF1")) "TCF/LEF" else "other" }

fit  <- readRDS(file.path(OUT_ATAC, "14_grn_fit.rds"))
W    <- fit$W; Eimp <- fit$Eimp; meta <- fit$meta
gw   <- intersect(rownames(W), rownames(Eimp))
W    <- W[gw, gw, drop = FALSE]
Eg   <- Eimp[gw, , drop = FALSE]

ncd8 <- rownames(meta)[meta[[COL_CT]] == FOCUS_CT]
hi <- intersect(ncd8, rownames(meta)[meta$group == "HIGH"])
lo <- intersect(ncd8, rownames(meta)[meta$group == "LOW"])
cat("Naive CD8: HIGH", length(hi), " LOW", length(lo), "\n")

x_high <- rowMeans(Eg[, hi, drop = FALSE])
x_low  <- rowMeans(Eg[, lo, drop = FALSE])
obs    <- x_low - x_high
hi_q   <- apply(Eg, 1, quantile, 0.95)

cosine <- function(a, b) sum(a * b) / (sqrt(sum(a^2)) * sqrt(sum(b^2)) + 1e-12)

simulate <- function(tf, baseline, target_value) {
  d <- setNames(rep(0, length(gw)), gw)
  d[tf] <- target_value - baseline[tf]
  shift <- d; cur <- d
  for (i in seq_len(N_PROP)) {
    cur <- as.numeric(Matrix::crossprod(W, cur)); names(cur) <- gw
    shift <- shift + cur
  }
  shift
}

TFS <- gw[Matrix::rowSums(W != 0) >= 5]
cat("TFs screened:", length(TFS), "\n")

scr <- data.frame(
  TF     = TFS,
  cos_KO = sapply(TFS, function(t) cosine(simulate(t, x_high, 0), obs)),
  cos_OE = sapply(TFS, function(t) cosine(simulate(t, x_low, hi_q[t]), obs)))
scr$family            <- sapply(scr$TF, fam_of)
scr$KO_reproduces_LOW <- scr$cos_KO > 0
scr$OE_rescues        <- scr$cos_OE < 0
scr <- scr[order(-scr$cos_KO), ]
write.csv(scr, file.path(OUT_ATAC, "15_insilico_screen.csv"), row.names = FALSE)
print(head(scr, 20))

lab <- union(head(scr$TF, 15), intersect(FOCUS_TFS, scr$TF))
scr$lab <- ifelse(scr$TF %in% lab, scr$TF, NA)
p <- ggplot(scr, aes(cos_KO, cos_OE)) +
  geom_hline(yintercept = 0, linetype = 2) + geom_vline(xintercept = 0, linetype = 2) +
  geom_point(aes(color = family), size = 2, alpha = .85) +
  geom_text_repel(aes(label = lab), size = 2.8, max.overlaps = 30) +
  labs(x = "cos(KO shift, observed HIGH->LOW)", y = "cos(OE shift, observed HIGH->LOW)") +
  theme_classic(base_size = 11)
ggsave(file.path(OUT_ATAC, "15_insilico_screen.pdf"), p, width = 7.5, height = 6, useDingbats = FALSE)
