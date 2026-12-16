# run_all.R - Run the whole analysis in order, then assemble the figures (each with its Source Data workbook) and
# compile the supplementary tables (one script per figure and per table).
#   Rscript workflow/run_all.R [part]
#   part: all (default) | preflight | scrna | scatac | integration | figures | tables
# workflow/preflight.R runs first (except for figures and tables): inputs, memory, CellOracle and the references
# downloaded on first use, so that problems show within minutes.
# Environment: HIAC_REPO (repository folder; default "."), HIAC_DATA_ROOT (data folder; default from
# config/local.yaml), HIAC_CELLORACLE_PYTHON (Python of the CellOracle environment, for scrna/15; set in the container).
# Steps 1 of scRNA-seq and scATAC-seq freeze the v9 cell sets and labels from the v9 objects into metadata/ and are
# run once; they are skipped unless HIAC_WITH_V9_REFERENCE=1 (the v9 objects are not distributed).
# Each step stops the run at its first error; rerun from that step with the functions in run_scrna.R / run_scatac.R.
repo <- Sys.getenv("HIAC_REPO", "."); Sys.setenv(HIAC_REPO = normalizePath(repo))
source(file.path(repo, "workflow", "run_scatac.R"))   # also defines run_step(), run_from() (scRNA-seq)
part <- commandArgs(trailingOnly = TRUE); part <- if (length(part)) part[1] else "all"
first <- identical(Sys.getenv("HIAC_WITH_V9_REFERENCE"), "1")
t0 <- Sys.time()
if (part %in% c("all", "preflight", "scrna", "scatac")) source(file.path(repo, "workflow", "preflight.R"), local = new.env())
if (part %in% c("all", "scrna")) run_from(if (first) "1_v9_reference.R" else "2_qc.R")
if (part %in% c("all", "scatac")) run_atac_from(if (first) "1_v9_reference.R" else "2_qc.R")
if (part %in% c("all", "integration")) run_step("integration/1_figure5.R")
figure_scripts <- paste0(c(paste0("figure", 1:5), paste0("supp_figure", 1:9), paste0("supp_note", 1:3)), ".R")
table_scripts <- paste0(c(paste0("supp_table", 1:13), paste0("supp_note", 1:3, "_data")), ".R")
if (part %in% c("all", "figures")) for (f in figure_scripts) run_step(file.path("figures", f))
if (part %in% c("all", "tables")) for (f in table_scripts) run_step(file.path("tables", f))
message(sprintf("\nrun_all.R (%s) finished in %.1f h", part, as.numeric(difftime(Sys.time(), t0, units = "hours"))))
