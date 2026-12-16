# record_r_packages.R - Write containers/r-packages.tsv: every R package loaded by the analysis steps (read from the
# sessionInfo.txt that each step saves) with its version and source, for the container build. Run on the computer whose
# R installation produced the results, after a full run:  Rscript tools/record_r_packages.R
repo <- Sys.getenv("HIAC_REPO", "."); source(file.path(repo, "R", "config.R")); cfg <- hiac_config(repo)
si <- list.files(file.path(cfg$data_root, cfg$layout$results), "^sessionInfo\\.txt$", recursive = TRUE, full.names = TRUE)
txt <- unlist(lapply(si, readLines))
txt <- txt[cumsum(grepl("attached|loaded via a namespace", txt)) > 0]
pk <- unique(sub("_[0-9][0-9.-]*$", "", unlist(regmatches(txt, gregexpr("[A-Za-z][A-Za-z0-9.]*_[0-9][0-9.-]*", txt)))))
base <- rownames(installed.packages(priority = "base"))
# openxlsx writes the workbooks of the figure and table scripts, which save no sessionInfo
pk <- sort(union(setdiff(pk, base), "openxlsx"))
f <- c("Package", "Version", "Repository", "biocViews", "RemoteType", "RemoteUsername", "RemoteRepo", "RemoteRef", "RemoteSha")
d <- do.call(rbind, lapply(pk, function(p) {
  x <- tryCatch(packageDescription(p, fields = f), error = function(e) NULL)
  if (is.null(x) || all(is.na(unlist(x)))) return(NULL)
  x <- unlist(lapply(x, function(v) if (is.null(v)) NA else v)); names(x) <- f; as.data.frame(t(x))
}))
repo_f <- ifelse(is.na(d$Repository), "", d$Repository)
d$source <- ifelse(!is.na(d$RemoteType) & d$RemoteType == "github", "github",
            ifelse(grepl("r-universe", repo_f), "runiverse",
            ifelse(!is.na(d$biocViews) | grepl("Bioconductor", repo_f), "bioc", "cran")))
d$github <- ifelse(d$source == "runiverse", repo_f, "")
d$github <- ifelse(d$source == "github", paste0(d$RemoteUsername, "/", d$RemoteRepo, "@", d$RemoteSha), d$github)
out <- file.path(repo, "containers", "r-packages.tsv")
write.table(d[, c("Package", "Version", "source", "github")], out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("%d packages (%s) -> %s\nR %s, Bioconductor %s\n", nrow(d), paste(names(table(d$source)), table(d$source), collapse = ", "),
            out, R.version$version.string, as.character(tryCatch(BiocManager::version(), error = function(e) NA))))
