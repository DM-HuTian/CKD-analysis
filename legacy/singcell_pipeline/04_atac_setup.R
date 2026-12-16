# Load processed scATAC object and build motif <-> TF maps. Run before 05-11.
source("00_config.R")

obj <- readRDS(ATAC_RDS)
if (!"predicted.id" %in% colnames(obj@meta.data) && "predicted_id" %in% colnames(obj@meta.data)) obj$predicted.id <- obj$predicted_id
dc  <- intersect(c("sample","donor","orig.ident","Sample"), colnames(obj@meta.data))
dc  <- dc[sapply(dc, function(c) length(unique(obj@meta.data[[c]])) > 1)][1]
obj$donor <- obj@meta.data[[dc]]
obj$group <- factor(obj$group, levels = c("HIGH","LOW"))

mm      <- Signac::Motifs(obj[["ATAC"]])@motif.names
id2name <- setNames(unlist(mm), names(mm))
cv_rows <- rownames(obj[["chromvar"]])
cv_tf   <- ifelse(cv_rows %in% names(id2name), unname(id2name[cv_rows]), cv_rows)
names(cv_tf) <- cv_rows
tf_row  <- function(tf) cv_rows[match(toupper(tf), toupper(cv_tf))]

# Per-donor mean of chromVAR rows within Naive CD8
atac_donor_mean <- function(rows) {
  cells <- rownames(obj@meta.data)[obj$predicted.id == FOCUS_CT]
  m <- SeuratObject::GetAssayData(obj, assay = "chromvar", layer = "data")[intersect(rows, cv_rows), cells, drop = FALSE]
  meta <- obj@meta.data[cells, ]; donors <- unique(meta$donor)
  agg <- vapply(donors, function(d) Matrix::rowMeans(m[, rownames(meta)[meta$donor == d], drop = FALSE]), numeric(nrow(m)))
  agg <- matrix(agg, nrow = nrow(m), dimnames = list(rownames(m), donors))
  list(mat = agg, group = setNames(meta$group[match(donors, meta$donor)], donors))
}
