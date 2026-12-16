# Run the scATAC-seq steps from an interactive R session (e.g. RStudio) on this computer.
#
#   setwd("<path>/HIAC_project/hiac-analysis")       # the repository folder
#   source("workflow/run_scatac.R")
#   run_atac_from("1_v9_reference.R")               # this step and all later ones; stops at the first error
#   run_atac("3_integrate.R")                       # one step: analysis, then its panels
#   run_atac("4_annotate.R", panels_only = TRUE)    # redraw a step's panels from its saved tables
#
# Needs the scRNA-seq steps up to scrna/7 (reference object for the label transfer; pseudobulk results for step 6).
# Outputs go to processed/scatac/<step> and results/scatac/<step>; panels to results/panels.
source(file.path(Sys.getenv("HIAC_REPO", "."), "workflow", "run_scrna.R"))   # run_step()
scatac_steps <- c("1_v9_reference.R", "2_qc.R", "3_integrate.R", "4_annotate.R", "5_motifs.R", "6_da_peaks.R", "7_coverage.R")

run_atac <- function(script, panels_only = FALSE) run_step(file.path("scatac", script), panels_only = panels_only)
run_atac_from <- function(first = scatac_steps[1], last = scatac_steps[length(scatac_steps)]) {
  i <- match(c(first, last), scatac_steps)
  if (anyNA(i)) stop("unknown step; choose from: ", paste(scatac_steps, collapse = ", "))
  for (s in scatac_steps[i[1]:i[2]]) run_atac(s)
  invisible(TRUE)
}
run_atac_panels <- function(steps = scatac_steps[-1]) { for (s in steps) run_atac(s, panels_only = TRUE); invisible(TRUE) }
