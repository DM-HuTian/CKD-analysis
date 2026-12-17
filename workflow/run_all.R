# run_all.R - Run the whole analysis in order, then assemble the figures (each with its Source Data workbook) and
# compile the supplementary tables (one script per figure and per table).
#   Rscript workflow/run_all.R [part] [first step]
#   part: all (default) | preflight | scrna | scatac | integration | figures | tables
#   first step (scrna, scatac): start there instead of at step 2, e.g. Rscript workflow/run_all.R scatac 5_motifs.R
# workflow/preflight.R runs first (except for figures and tables): inputs, memory, CellOracle and the references
# downloaded on first use, so that problems show within minutes (HIAC_SKIP_PREFLIGHT=1 skips it).
# "all" runs each part in its own R process, as when the parts are run one by one: packages attached in one part would
# otherwise mask functions in the next (SummarizedExperiment, attached through SingleR and DESeq2 in the scRNA-seq
# steps, masks SeuratObject's Assays()).
# Environment: HIAC_REPO (repository folder; default "."), HIAC_DATA_ROOT (data folder; default from
# config/local.yaml), HIAC_CELLORACLE_PYTHON (Python of the CellOracle environment, for scrna/15; set in the container).
# Steps 1 of scRNA-seq and scATAC-seq freeze the v9 cell sets and labels from the v9 objects into metadata/ and are
# run once; they are skipped unless HIAC_WITH_V9_REFERENCE=1 (the v9 objects are not distributed).
# Each step stops the run at its first error; rerun from that step with "first step" above, or with the functions in
# run_scrna.R / run_scatac.R.
repo <- Sys.getenv("HIAC_REPO", "."); Sys.setenv(HIAC_REPO = normalizePath(repo))
source(file.path(repo, "workflow", "run_scatac.R"))   # also defines run_step(), run_from() (scRNA-seq)
args <- commandArgs(trailingOnly = TRUE)
part <- if (length(args)) args[1] else "all"; from <- if (length(args) > 1) args[2] else NA
first <- identical(Sys.getenv("HIAC_WITH_V9_REFERENCE"), "1")
start <- if (!is.na(from)) from else if (first) "1_v9_reference.R" else "2_qc.R"
preflight <- function() if (!identical(Sys.getenv("HIAC_SKIP_PREFLIGHT"), "1")) source(file.path(repo, "workflow", "preflight.R"), local = new.env())
figure_scripts <- paste0(c(paste0("figure", 1:5), paste0("supp_figure", 1:9), paste0("supp_note", 1:3)), ".R")
table_scripts <- paste0(c(paste0("supp_table", 1:13), paste0("supp_note", 1:3, "_data")), ".R")
t0 <- Sys.time()
if (part == "all") {
  preflight()
  self <- file.path(repo, "workflow", "run_all.R")
  for (p in c("scrna", "scatac", "integration", "figures", "tables")) {
    st <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(self), p), env = "HIAC_SKIP_PREFLIGHT=1")
    if (!identical(as.integer(st), 0L)) stop("part ", p, " stopped with an error (see above); rerun it with: Rscript workflow/run_all.R ", p, " <step>")
  }
} else {
  if (part %in% c("preflight", "scrna", "scatac")) preflight()
  if (part == "scrna") run_from(start)
  if (part == "scatac") run_atac_from(start)
  if (part == "integration") run_step("integration/1_figure5.R")
  if (part == "figures") for (f in figure_scripts) run_step(file.path("figures", f))
  if (part == "tables") for (f in table_scripts) run_step(file.path("tables", f))
  if (!part %in% c("preflight", "scrna", "scatac", "integration", "figures", "tables")) stop("unknown part: ", part)
}
message(sprintf("\nrun_all.R (%s) finished in %.1f h", part, as.numeric(difftime(Sys.time(), t0, units = "hours"))))
