# ============================================================
# Server: per-donor features for the clinical robustness checks (BACH2, MIF, IL1B, monocyte TNF-a/NF-kB score, OXPHOS score)
# Output: ~/brain/HIAC_v2_output/REBUILD/CLIN/donor_features_for_clinical_checks.csv  (12 rows; no clinical data)
# ============================================================
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
RDS  <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT  <- path.expand("~/brain/HIAC_v2_output/REBUILD/CLIN"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DEEP <- c("HIGH4", "HIGH5", "HIGH6", "LOW6"); MIN_CELLS <- 10; MIN_CNT <- 10; MIN_N <- 6
IEG <- c("FOS","FOSB","JUN","JUNB","JUND","EGR1","EGR2","EGR3","IER2","IER3","NR4A1","NR4A2","NR4A3","DUSP1","DUSP2","DUSP5","ZFP36","ZFP36L1","ZFP36L2","ATF3",
         "KLF2","KLF4","KLF6","BTG1","BTG2","SOCS3","CD69","RGS1","RGS2","HSPA1A","HSPA1B","H3-3A","H3-3B","SGK1","TSC22D3","PER1","MYC","CXCR4","TNFAIP3","NFKBIA")
GENES <- c("BACH2", "FOXP1", "MIF", "IL1B", "CXCR4", "CD74")
AGE <- c(HIGH1 = 83, HIGH2 = 70, HIGH3 = 85, HIGH4 = 75, HIGH5 = 71, HIGH6 = 75, LOW1 = 84, LOW2 = 72, LOW3 = 70, LOW4 = 87, LOW5 = 83, LOW6 = 74)   # manuscript Table 1

## Hallmark gene sets (same helper as in F10)
fe <- function(...) tryCatch(msigdbr::msigdbr(...), error = function(e) NULL)
grab <- function(co) { m <- fe(species = "Homo sapiens", collection = co)
  if (is.null(m)) m <- fe(db_species = "HS", species = "Homo sapiens", collection = co)
  if (is.null(m)) m <- fe(species = "Homo sapiens", category = co)
  data.frame(set = m$gs_name, gene = if ("gene_symbol" %in% names(m)) m$gene_symbol else m$human_gene_symbol, stringsAsFactors = FALSE) }
H <- grab("H"); NFKB <- unique(H$gene[H$set == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"]); OXPHOS <- unique(H$gene[H$set == "HALLMARK_OXIDATIVE_PHOSPHORYLATION"])
stopifnot(length(NFKB) > 100, length(OXPHOS) > 100)

## counts and metadata
if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(RDS)
md <- obj@meta.data; md$.donor <- as.character(md$orig.ident); md$.sr <- as.character(md$singleR_label); md$.cell <- as.character(md$final_celltype)
cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"), error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
stopifnot(identical(colnames(cnt), rownames(md)), all(GENES %in% rownames(cnt)))

## ---- from here on: base R and Matrix only ----
donors <- sort(unique(md$.donor))
POP <- list(naiveCD8 = md$.sr == "Naive CD8 T cells",
            memCD8   = grepl("CD8 T cells", md$.sr) & md$.sr != "Naive CD8 T cells",
            CD8      = grepl("CD8 T cells", md$.sr),
            cMono    = md$.cell == "Classical monocytes",          # final_celltype, as in F3 and F5
            cMonoSR  = md$.sr == "Classical monocytes")            # SingleR label, for comparison
cat("classical monocytes: final_celltype", sum(POP$cMono), "| SingleR", sum(POP$cMonoSR), "| both", sum(POP$cMono & POP$cMonoSR), "\n")
ncell <- function(sel) vapply(donors, function(d) sum(sel & md$.donor == d), numeric(1))
pb    <- function(sel) vapply(donors, function(d) Matrix::rowSums(cnt[, sel & md$.donor == d, drop = FALSE]), numeric(nrow(cnt)))
lcpm  <- function(P, lib) log2(sweep(P, 2, lib, "/") * 1e6 + 1)
# score = mean over genes of donor-standardized log2(CPM + 1); genes need >= MIN_CNT counts in >= MIN_N donors; donors need >= MIN_CELLS cells
score <- function(P, lib, ok, set, drop_ieg) { g <- intersect(set, rownames(P)); if (drop_ieg) g <- setdiff(g, IEG)
  g <- g[rowSums(P[g, ok, drop = FALSE] >= MIN_CNT) >= MIN_N]; L <- lcpm(P[g, ok, drop = FALSE], lib[ok]); z <- t(scale(t(L)))
  s <- rep(NA_real_, ncol(P)); s[ok] <- colMeans(z, na.rm = TRUE); attr(s, "n_genes") <- length(g); s }

FT <- data.frame(donor = donors, mGFR = vapply(donors, function(d) as.numeric(md$mGFR[md$.donor == d][1]), numeric(1)),
                batch = ifelse(donors %in% DEEP, "Deep", "Shallow"), n_cells = ncell(rep(TRUE, nrow(md))), stringsAsFactors = FALSE)
for (p in names(POP)) { P <- pb(POP[[p]]); n <- ncell(POP[[p]]); lib <- colSums(P); ok <- n >= MIN_CELLS; L <- lcpm(P[GENES, , drop = FALSE], lib)
  FT[[paste0("n_", p)]] <- n; FT[[paste0("lib_", p)]] <- lib
  for (g in GENES) { FT[[sprintf("%s_%s_count", g, p)]] <- P[g, ]; FT[[sprintf("%s_%s_log2cpm", g, p)]] <- ifelse(ok, L[g, ], NA) }
  if (p %in% c("cMono", "cMonoSR")) { s1 <- score(P, lib, ok, NFKB, TRUE); s2 <- score(P, lib, ok, NFKB, FALSE); FT[[paste0("nfkb_", p)]] <- as.numeric(s1); FT[[paste0("nfkb_", p, "_withIEG")]] <- as.numeric(s2)
    cat(sprintf("TNF-a/NF-kB score, %s: %d genes without IEG, %d genes with IEG; %d donors\n", p, attr(s1, "n_genes"), attr(s2, "n_genes"), sum(ok))) }
  if (p == "CD8")   { s3 <- score(P, lib, ok, OXPHOS, TRUE); FT$oxphos_CD8 <- as.numeric(s3); cat(sprintf("OXPHOS score, CD8 T cells: %d genes; %d donors\n", attr(s3, "n_genes"), sum(ok))) }
  rm(P); gc(verbose = FALSE) }
FT$naiveCD8_pct_of_CD8 <- 100 * FT$n_naiveCD8 / FT$n_CD8; FT$cMono_pct_of_cells <- 100 * FT$n_cMono / FT$n_cells; FT$cMonoSR_pct_of_cells <- 100 * FT$n_cMonoSR / FT$n_cells

## reproduction check against Fig. 5e (partial Spearman with LOWER mGFR, adjusted for age and batch)
pcor <- function(x, y, Z) { ok <- complete.cases(x, y, Z); R <- as.data.frame(lapply(Z[ok, , drop = FALSE], rank)); cor(resid(lm(rank(x[ok]) ~ ., data = R)), resid(lm(rank(y[ok]) ~ ., data = R))) }
Z <- data.frame(age = AGE[FT$donor], deep = as.numeric(FT$batch == "Deep"))
chk <- data.frame(feature = c("naiveCD8_pct_of_CD8", "BACH2_CD8_log2cpm", "MIF_CD8_log2cpm", "cMono_pct_of_cells", "nfkb_cMono", "IL1B_cMono_log2cpm", "cMonoSR_pct_of_cells", "nfkb_cMonoSR", "IL1B_cMonoSR_log2cpm"),
                  manuscript = c(-0.65, -0.51, 0.60, -0.12, 0.52, 0.64, -0.12, 0.52, 0.64))
chk$n <- sapply(chk$feature, function(f) sum(!is.na(FT[[f]]))); chk$this_export <- round(sapply(chk$feature, function(f) pcor(FT[[f]], -FT$mGFR, Z)), 2)
cat("\nReproduction check (Fig. 5e, partial rho with lower mGFR | age, batch):\n"); print(chk, row.names = FALSE)

write.csv(FT, file.path(OUT, "donor_features_for_clinical_checks.csv"), row.names = FALSE)
cat("\nwritten:", file.path(OUT, "donor_features_for_clinical_checks.csv"), "\n")
print(FT[, c("donor", "mGFR", "batch", "n_naiveCD8", "n_CD8", "n_cMono", "n_cMonoSR", "BACH2_naiveCD8_count", "nfkb_cMono", "oxphos_CD8")], row.names = FALSE, digits = 3)
