# Load the project configuration and build absolute paths below data_root.
# Usage in a script:
#   source(file.path(Sys.getenv("HIAC_REPO", "."), "R", "config.R"))
#   cfg <- hiac_config()
#   f   <- hiac_path(cfg, "inputs", "clinical_export")
hiac_config <- function(repo = Sys.getenv("HIAC_REPO", ".")) {
  if (!requireNamespace("yaml", quietly = TRUE)) stop("package 'yaml' is required")
  cfg <- yaml::read_yaml(file.path(repo, "config", "config.yaml"))
  local <- file.path(repo, "config", "local.yaml")
  root <- Sys.getenv("HIAC_DATA_ROOT", "")
  if (root == "" && file.exists(local)) root <- yaml::read_yaml(local)$data_root
  if (is.null(root) || root == "") root <- file.path(repo, "..", "hiac-data")
  if (!grepl("^(/|~)", root)) root <- file.path(repo, root)
  cfg$data_root <- normalizePath(path.expand(root), mustWork = TRUE)
  cfg
}

hiac_path <- function(cfg, section, key) {
  rel <- cfg[[section]][[key]]
  if (is.null(rel)) stop(sprintf("config entry %s$%s not found", section, key))
  file.path(cfg$data_root, rel)
}

# Folder for a step's outputs, e.g. hiac_out(cfg, "processed", "scatac")
hiac_out <- function(cfg, stage = c("processed", "results"), modality) {
  stage <- match.arg(stage)
  d <- file.path(cfg$data_root, cfg$layout[[stage]], modality)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

# Output folders of one workflow step: processed/<modality>/<step> and results/<modality>/<step>
hiac_step <- function(cfg, step, modality = "scrna") {
  d <- c(proc = file.path(hiac_out(cfg, "processed", modality), step),
         res = file.path(hiac_out(cfg, "results", modality), step))
  for (x in d) dir.create(x, showWarnings = FALSE, recursive = TRUE)
  d
}

# Record the R session of a step next to its results
hiac_session <- function(d) writeLines(capture.output(sessionInfo()), file.path(d[["res"]], "sessionInfo.txt"))

# A supplementary table (or a block of one) as CSV in results/tables
save_table <- function(cfg, x, name) {
  d <- file.path(cfg$data_root, cfg$layout$tables); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  write.csv(x, file.path(d, paste0(name, ".csv")), row.names = FALSE)
  invisible(x)
}

# TRUE in run_step(..., panels_only = TRUE): the step skips its analysis and redraws its panels
# from the tables it wrote before
panels_only <- function() identical(Sys.getenv("HIAC_PANELS_ONLY"), "1")

# ---- Workbooks (scripts/tables) ----------------------------------------------------------------------------
# Several tables as one .xlsx (sheet per table, first sheet "About" with one line per sheet). Uses openxlsx, else
# writexl; without either, the sheets are written as CSV files into a folder of the same name.
write_workbook <- function(path, sheets, about, title) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  names(sheets) <- substr(names(sheets), 1, 31)
  info <- data.frame(Sheet = c(title, names(sheets)), Contents = c("", unname(about[seq_along(sheets)])))
  all <- c(list(About = info), sheets)
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    wb <- openxlsx::createWorkbook(); hs <- openxlsx::createStyle(textDecoration = "bold")
    for (n in names(all)) {
      openxlsx::addWorksheet(wb, n); openxlsx::writeData(wb, n, all[[n]], headerStyle = hs)
      openxlsx::freezePane(wb, n, firstRow = TRUE)
    }
    openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  } else if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(all, path)
  } else {
    path <- sub("\\.xlsx$", "", path); dir.create(path, showWarnings = FALSE)
    for (n in names(all)) write.csv(all[[n]], file.path(path, paste0(n, ".csv")), row.names = FALSE)
  }
  invisible(path)
}

# Stop if any value in the tables matches an identifier listed in metadata/sensitive_ids.txt
check_no_ids <- function(cfg, tables) {
  f <- hiac_path(cfg, "inputs", "sensitive_ids"); if (!file.exists(f)) return(invisible(TRUE))
  ids <- trimws(readLines(f)); ids <- ids[nzchar(ids) & !startsWith(ids, "#")]
  norm <- function(x) tolower(gsub("[^A-Za-z0-9]", "", x)); ids <- unique(norm(ids)); ids <- ids[nchar(ids) >= 5]
  for (n in names(tables)) {
    v <- unique(norm(c(names(tables[[n]]), unlist(lapply(tables[[n]], function(x) if (is.character(x) || is.factor(x)) unique(as.character(x)))))))
    hit <- vapply(ids, function(i) any(grepl(i, v, fixed = TRUE)), logical(1))
    if (any(hit)) stop("identifier found in table ", n, "; not written")
  }
  invisible(TRUE)
}

# A result table of a step, below results/: read_result(cfg, "scrna", "6_composition", "subset_scan.csv"); also .csv.gz
read_result <- function(cfg, ...) {
  f <- file.path(cfg$data_root, cfg$layout$results, ...)
  read.csv(if (grepl("gz$", f)) gzfile(f) else f, check.names = FALSE)
}

# One supplementary workbook (scripts/tables): identifier check, then results/tables/supplementary/<name>.xlsx
write_supp_workbook <- function(cfg, name, title, sheets, about) {
  check_no_ids(cfg, sheets)
  f <- write_workbook(file.path(cfg$data_root, cfg$layout$tables, "supplementary", paste0(name, ".xlsx")), sheets, about, title)
  cat(sprintf("%-12s %s sheets, %s rows -> %s\n", name, length(sheets), format(sum(sapply(sheets, nrow)), big.mark = ","), basename(f)))
  invisible(f)
}
