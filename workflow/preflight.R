# preflight.R - Checks before a full run (a few minutes), so that a run does not fail hours in: the input files, a
# writable data folder, memory, the CellOracle Python, and the two references that are downloaded on first use and
# cached below the home folder (~/.cache/R; R_USER_CACHE_DIR selects another folder): the Monaco immune reference
# (celldex 1.18, through gypsum) and MSigDB 2026.1 (msigdbr 26.1.0, from Zenodo). Stops at the first problem.
#   Rscript workflow/preflight.R        (run_all.R runs it before the analysis steps)
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)
ok <- function(...) message("OK    ", ...)
fail <- function(...) stop("preflight: ", ..., call. = FALSE)

# 1. Inputs of steps 2 onwards (the v9 object of step 1 and the clinical exports are not needed)
need <- setdiff(names(cfg$inputs), c("v9_scrna_object", "clinical_export", "clinical_short_table", "data_dictionary_dir"))
miss <- need[!file.exists(vapply(need, function(k) hiac_path(cfg, "inputs", k), ""))]
if (length(miss)) fail("missing inputs: ", paste(miss, collapse = ", "), " (data folder ", cfg$data_root, ")")
ok(length(need), " inputs present in ", cfg$data_root)
f9 <- file.path(cfg$data_root, cfg$layout$results, "scrna", "1_v9_reference", "v9_cells.csv.gz")
if (file.exists(f9)) ok("output of scRNA step 1 present (comparison with v9 in step 5)") else
  message("NOTE  results/scrna/1_v9_reference/v9_cells.csv.gz missing: step 5 (comparison with v9) will be skipped")

# 2. Writable data folder; memory
t <- file.path(cfg$data_root, ".preflight_write_test")
if (!isTRUE(suppressWarnings(file.create(t)))) fail("cannot write to ", cfg$data_root)
unlink(t); ok("data folder writable")
mem <- tryCatch(as.numeric(sub("\\D+(\\d+).*", "\\1", grep("^MemAvailable", readLines("/proc/meminfo"), value = TRUE))) / 1024^2,
                error = function(e) NA)
if (!is.na(mem)) { if (mem < 24) message("NOTE  ", round(mem), " GB memory available; the full run needs about 24 GB")
                   else ok(round(mem), " GB memory available") }

# 3. CellOracle Python (scrna/15_celloracle.py)
py <- Sys.getenv("HIAC_CELLORACLE_PYTHON")
if (py == "") message("NOTE  HIAC_CELLORACLE_PYTHON not set: scrna/15 exports its input and prints the Python command") else {
  v <- suppressWarnings(system2(py, c("-c", shQuote("import celloracle; print(celloracle.__version__)")), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(v, "status")) || !any(grepl("^0\\.", v))) fail("CellOracle cannot be imported with ", py, ": ", paste(tail(v, 3), collapse = " "))
  ok("CellOracle ", tail(v, 1))
}

# 4. References downloaded on first use
ref <- tryCatch(suppressMessages(celldex::MonacoImmuneData()), error = function(e) fail("Monaco reference (celldex, gypsum): ", conditionMessage(e)))
ok("Monaco immune reference: ", ncol(ref), " samples, ", length(unique(ref$label.fine)), " fine labels")
m <- tryCatch(suppressMessages(msigdbr::msigdbr(species = "Homo sapiens", collection = "H")),
              error = function(e) fail("MSigDB (msigdbr, Zenodo): ", conditionMessage(e)))
ok("MSigDB through msigdbr ", as.character(packageVersion("msigdbr")), ": ", length(unique(m$gs_name)), " Hallmark sets")
message("preflight passed")
