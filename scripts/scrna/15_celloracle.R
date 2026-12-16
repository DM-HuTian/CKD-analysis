# 15_celloracle.R - Supplementary Note 2: in silico transcription-factor knockout in CD8 T cells (CellOracle).
# Exports the counts of CD8 T cells (four SingleR CD8 labels; genes detected in >= 10 CD8 cells), as the v9 script
# V1_export_cd8_for_celloracle.R did, and runs 15_celloracle.py (rebuilt from v9 V5_clean_perturb.py; method in its header)
# with the Python of a CellOracle environment: HIAC_CELLORACLE_PYTHON, else celloracle_python in config/local.yaml.
# Without one, the script prints the command, and the panels are drawn once the results exist.
# Panels: Supplementary Note 2 (a cosine of each TF knockout with the observed low - high shift, real assignment and all 56;
#         b largest |cosine| over TFs for each of the 56 assignments, global P).
# In : processed/scrna/4_annotate/scrna_annotated.rds; results/scrna/4_annotate/donors.csv; inputs$celloracle_base_grn;
#      inputs$v9_celloracle_dir (checks)
# Out: processed/scrna/15_celloracle/export/; results/scrna/15_celloracle/{driver_screen.csv, assignments.csv,
#      max_null.csv, summary.json}; results/panels/NoteS2a, NoteS2b
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); pp <- cfg$params$perturbation
d <- hiac_step(cfg, "15_celloracle"); rf <- function(f) file.path(d[["res"]], f)
exp_dir <- file.path(d[["proc"]], "export")

if (!panels_only()) {
  suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
  don <- read.csv(file.path(hiac_out(cfg, "results", "scrna"), "4_annotate", "donors.csv"))
  obj <- readRDS(file.path(hiac_out(cfg, "processed", "scrna"), "4_annotate", "scrna_annotated.rds"))
  md <- obj@meta.data; cd8 <- md$singleR_label %in% CD8_LABELS
  cnt <- LayerData(JoinLayers(obj[["RNA"]]), layer = "counts")[, cd8, drop = FALSE]; rm(obj); gc()
  cnt <- as(cnt[Matrix::rowSums(cnt > 0) >= pp$min_cells_gene, , drop = FALSE], "dgCMatrix")
  mm <- md[cd8, ]
  meta <- data.frame(cell = colnames(cnt), donor = mm$donor, singleR = mm$singleR_label,
                     group = don$group[match(mm$donor, don$donor)], batch = don$batch[match(mm$donor, don$donor)])
  unlink(file.path(d[["proc"]], "checkpoint"), recursive = TRUE)   # a new export invalidates the CellOracle checkpoint
  dir.create(exp_dir, showWarnings = FALSE, recursive = TRUE)
  Matrix::writeMM(cnt, file.path(exp_dir, "cd8_counts.mtx"))
  writeLines(rownames(cnt), file.path(exp_dir, "cd8_genes.txt")); writeLines(colnames(cnt), file.path(exp_dir, "cd8_cells.txt"))
  write.csv(meta, file.path(exp_dir, "cd8_meta.csv"), row.names = FALSE)
  writeLines(jsonlite::toJSON(pp[c("ieg", "n_hvg", "base_grn", "alpha", "link_p", "min_detect", "n_tf_max", "n_prop", "seed")],
                              auto_unbox = TRUE, pretty = TRUE), file.path(exp_dir, "params.json"))
  cat(sprintf("Exported %d CD8 T cells (%d in shallow libraries; v9: 3529) and %d genes (v9: 12571)\n",
              ncol(cnt), sum(meta$batch != "Deep"), nrow(cnt)))

  py <- Sys.getenv("HIAC_CELLORACLE_PYTHON", "")
  lf <- file.path(repo, "config", "local.yaml")
  if (py == "" && file.exists(lf)) { py <- yaml::read_yaml(lf)$celloracle_python; if (is.null(py)) py <- "" }
  args <- c(file.path(repo, "scripts", "scrna", "15_celloracle.py"), exp_dir, d[["res"]],
            hiac_path(cfg, "inputs", "celloracle_base_grn"), file.path(hiac_path(cfg, "inputs", "v9_celloracle_dir"), "outputs", "REBUILD", "V5", "V5_driver_screen.csv"))
  if (py != "" && file.exists(path.expand(py))) {
    st <- system2(path.expand(py), shQuote(args))
    if (st != 0) stop("15_celloracle.py failed (exit ", st, ")")
  } else {
    cat("\nNo CellOracle Python set (HIAC_CELLORACLE_PYTHON or celloracle_python in config/local.yaml). Run:\n  ",
        paste(c("<python>", shQuote(args)), collapse = " "), "\nthen run_step(\"15_celloracle.R\", panels_only = TRUE).\n")
  }
  hiac_session(d)
}

# ==== Panels (from the results above) ========================================================
if (file.exists(rf("assignments.csv"))) {
  source(file.path(repo, "R", "plot_utils.R"))
  sm <- jsonlite::read_json(rf("summary.json")); asg <- read.csv(rf("assignments.csv")); mx <- read.csv(rf("max_null.csv"))
  tf <- function(x) toupper(as.character(x)) == "TRUE"   # pandas writes True / False
  asg$real <- tf(asg$real); mx$real <- tf(mx$real)
  scr <- read.csv(rf("driver_screen.csv"))
  asg$TF <- factor(asg$TF, rev(scr$TF))
  pa <- ggplot(asg, aes(cosine, TF)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
    geom_point(data = asg[!asg$real, ], colour = "grey70", size = .5, alpha = .7, position = position_jitter(height = .15, seed = 1)) +
    geom_point(data = asg[asg$real, ], colour = "#B2182B", size = 1.6) +
    scale_x_continuous(limits = c(-1, 1)) +
    labs(x = "Cosine of simulated knockout shift\nwith low - high shift", y = NULL,
         subtitle = sprintf("Red: real assignment; grey: all %d assignments of 3 of 8 donors to high", sm$assignments))
  save_panel(cfg, pa, "NoteS2a", 85, 105, asg)
  pb <- ggplot(mx, aes(max_abs_cos)) + geom_histogram(binwidth = .025, fill = "grey75", colour = "white", boundary = 0) +
    geom_vline(xintercept = mx$max_abs_cos[mx$real], colour = "#B2182B", linewidth = .6) +
    labs(x = "Largest |cosine| over transcription factors", y = "Assignments",
         subtitle = sprintf("Real assignment (red) %.2f; global P = %.2f", sm$max_abs_cos_real, sm$p_global))
  save_panel(cfg, pb, "NoteS2b", 75, 55, mx)
}
