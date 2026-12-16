# ============================================================
# F4 DETECTION — what scATAC material exists, and is the F3-mirroring
# design feasible on it?
#
# F4 plan (mirrors F3 so the two figures interlock):
#   F3 tested aging-down vs aging-up GENES in RNA -> separation +0.76
#   F4 tests naive-maintaining vs effector-driving MOTIFS in chromatin
#   Sign tests run ACROSS MOTIFS, not across donors: with 2v2 the minimum
#   donor-level permutation P is 1/6, so donor-level P values are meaningless
#   and are never reported. Direction and coherence only.
#
# This script only inspects. It writes nothing except a summary.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject) })
ok_signac <- requireNamespace("Signac", quietly=TRUE)
cat("Signac installed:", ok_signac, "\n")
if (ok_signac) suppressPackageStartupMessages(library(Signac))

OUT_ATAC <- "~/brain/HIAC_v2_output/05_scATAC"
cands <- file.path(OUT_ATAC, c("atac_labeled_chromvar_links.rds","atac_chromvar.rds",
                               "atac_labeled.rds","atac_final.rds"))

cat("\n########## 1. processed object ##########\n")
for (p in cands) cat(sprintf("  %-58s %s\n", basename(p),
                             ifelse(file.exists(path.expand(p)), "FOUND", "-")))
extra <- list.files(path.expand(OUT_ATAC), pattern="\\.rds$", full.names=TRUE)
if (length(extra)) {
  cat("  all .rds in 05_scATAC:\n")
  for (f in extra) cat(sprintf("    %-46s %6.0f MB\n", basename(f), file.size(f)/1e6))
} else cat("  (no .rds found in", OUT_ATAC, ")\n")

hit <- cands[file.exists(path.expand(cands))]
if (!length(hit) && length(extra)) hit <- extra[which.max(file.size(extra))]
if (!length(hit)) {
  cat("\n  *** no processed ATAC object. Raw data is in ~/brain/scATAC_data/ ***\n")
  cat("  -> F4 needs the upstream pipeline (40_-48_) rerun first. Stop here and tell me.\n")
} else {
  a <- readRDS(path.expand(hit[1]))
  cat("\n  loaded:", basename(hit[1]), "\n")

  cat("\n########## 2. object contents ##########\n")
  cat("  assays      :", paste(names(a@assays), collapse=" | "), "\n")
  cat("  cells       :", ncol(a), "\n")
  cat("  meta columns:", paste(colnames(a@meta.data), collapse=" | "), "\n")
  if ("chromvar" %in% names(a@assays))
    cat("  chromvar    : ", nrow(a[["chromvar"]]), " motifs\n", sep="")
  da <- intersect(c("ATAC","peaks"), names(a@assays))
  if (length(da) && ok_signac) {
    mo <- tryCatch(Signac::Motifs(a[[da[1]]]), error=function(e) NULL)
    cat("  Motifs slot :", ifelse(is.null(mo), "absent", paste(ncol(mo), "motifs")), "\n")
    lk <- tryCatch(Signac::Links(a[[da[1]]]), error=function(e) NULL)
    cat("  Links slot  :", ifelse(is.null(lk) || !length(lk), "absent", paste(length(lk), "links")), "\n")
  }

  cat("\n########## 3. donors and groups ##########\n")
  dcol <- intersect(c("donor","orig.ident","sample","Sample"), colnames(a@meta.data))
  gcol <- intersect(c("group","Group","condition"), colnames(a@meta.data))
  cat("  donor column:", ifelse(length(dcol), dcol[1], "NOT FOUND"), "\n")
  cat("  group column:", ifelse(length(gcol), gcol[1], "NOT FOUND"), "\n")
  if (length(dcol)) {
    dd <- as.character(a@meta.data[[dcol[1]]])
    print(table(dd))
    if (length(gcol)) print(table(dd, as.character(a@meta.data[[gcol[1]]])))
  }
  cat("  -> mGFR for these 4 donors must be supplied manually; paste the mapping\n")

  cat("\n########## 4. cell-type labels ##########\n")
  lcol <- intersect(c("predicted.id","predicted_id","celltype","final_celltype"),
                    colnames(a@meta.data))
  if (length(lcol)) {
    lab <- as.character(a@meta.data[[lcol[1]]])
    cat("  label column:", lcol[1], "\n")
    cd8 <- grep("CD8", unique(lab), value=TRUE)
    cat("  CD8 labels  :", paste(cd8, collapse=" | "), "\n")
    if (length(dcol)) {
      cat("\n  CD8 cells per donor (this is the F4 feasibility number):\n")
      print(table(as.character(a@meta.data[[dcol[1]]])[grepl("CD8", lab)]))
      cat("\n  naive CD8 per donor:\n")
      print(table(as.character(a@meta.data[[dcol[1]]])[lab == "Naive CD8 T cells"]))
    }
    if ("prediction.score.max" %in% colnames(a@meta.data))
      cat(sprintf("\n  label-transfer score: median %.2f, %% > 0.5 = %.0f%%\n",
          median(a$prediction.score.max), 100*mean(a$prediction.score.max > 0.5)))
  } else cat("  no label column -> label transfer from RNA still needed\n")

  cat("\n########## 5. F4 feasibility verdict ##########\n")
  cat("  GOOD if: chromvar assay present AND >=200 CD8 cells per donor.\n")
  cat("  Then F4 = motif-level separation (naive-maintaining vs effector-driving),\n")
  cat("  sign test across motifs, direction only, no donor-level P values.\n")
  cat("  If chromvar is absent we can compute it, but need the Motifs slot first.\n")
}
cat("\n########## 6. raw data present? ##########\n")
raw <- list.dirs(path.expand("~/brain/scATAC_data"), recursive=FALSE)
if (length(raw)) {
  for (d in raw) cat(sprintf("  %-12s %s\n", basename(d),
    paste(list.files(d, pattern="h5$|tsv.gz$"), collapse=", ")))
} else {
  cat("  ~/brain/scATAC_data not found on this server - tell me the actual path\n")
}
