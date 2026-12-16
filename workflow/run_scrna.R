# Run the scRNA-seq steps from an interactive R session (e.g. RStudio) on this computer.
#
#   setwd("<path>/HIAC_project/hiac-analysis")       # the repository folder
#   source("workflow/run_scrna.R")
#   run_from("2_qc.R")                              # this step and all later ones; stops at the first error
#   run_step("6_composition.R")                     # one step: analysis, then its panels
#   run_step("4_annotate.R", panels_only = TRUE)    # redraw a step's panels from its saved tables
#   run_panels()                                    # redraw the panels of every step
#   run_step("figures/figure1.R")                   # assemble a figure from the saved panels (last)
#
# Each step runs in its own environment and memory is released afterwards, so the large
# objects of one step do not stay in the session. Outputs go below hiac-data (see config):
# tables to results/scrna/<step>, panels to results/panels, source data to results/source_data.
run_step <- function(script, panels_only = FALSE) {
  repo <- Sys.getenv("HIAC_REPO", ".")
  f <- file.path(repo, "scripts", if (grepl("/", script)) script else file.path("scrna", script))
  if (!file.exists(f)) stop("not found: ", f, " - setwd() to the repository folder first")
  Sys.setenv(HIAC_PANELS_ONLY = if (panels_only) "1" else ""); on.exit(Sys.unsetenv("HIAC_PANELS_ONLY"))
  message("\n==== ", script, if (panels_only) " (panels only)", " ====")
  t0 <- Sys.time()
  source(f, local = new.env())
  invisible(gc())
  message("==== ", script, " done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
}
scrna_steps <- c("1_v9_reference.R", "2_qc.R", "3_integrate.R", "4_annotate.R", "5_compare_v9.R",
                 "6_composition.R", "7_pseudobulk_de.R", "8_gsea.R", "9_tf_activity.R", "10_cellchat.R", "11_cell_models.R",
                 "12_module_scores.R", "13_clock_check.R", "14_ranking_depth.R", "15_celloracle.R")
panel_steps <- c("4_annotate.R", "6_composition.R", "7_pseudobulk_de.R", "8_gsea.R", "9_tf_activity.R", "10_cellchat.R",
                 "11_cell_models.R", "13_clock_check.R", "14_ranking_depth.R", "15_celloracle.R")

run_from <- function(first = scrna_steps[1], last = scrna_steps[length(scrna_steps)]) {
  i <- match(c(first, last), scrna_steps)
  if (anyNA(i)) stop("unknown step; choose from: ", paste(scrna_steps, collapse = ", "))
  for (s in scrna_steps[i[1]:i[2]]) run_step(s)
  invisible(TRUE)
}
run_panels <- function(steps = panel_steps) { for (s in steps) run_step(s, panels_only = TRUE); invisible(TRUE) }
