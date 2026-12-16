# install_r_packages.R - Install the R packages of r-packages.tsv at the recorded versions (used by hiac.def).
#   Rscript install_r_packages.R r-packages.tsv installed.tsv
# Order: Bioconductor 3.21 packages, CRAN packages (Posit Package Manager snapshot, then the exact version from the CRAN
# archive where the snapshot differs), r-universe and GitHub packages at the recorded source. Writes the installed
# versions next to the recorded ones and stops if a package is missing.
args <- commandArgs(trailingOnly = TRUE); tsv <- args[1]; out <- args[2]
SNAPSHOT <- Sys.getenv("HIAC_CRAN_SNAPSHOT", "2026-12-10")
cran <- sprintf("https://packagemanager.posit.co/cran/__linux__/noble/%s", SNAPSHOT)
options(repos = c(CRAN = cran), Ncpus = max(1L, parallel::detectCores() - 1L),
        HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(), paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))
install.packages(c("remotes", "BiocManager"))
BiocManager::install(version = "3.21", ask = FALSE, update = FALSE)
p <- read.delim(tsv, colClasses = "character"); p$github[is.na(p$github)] <- ""
have <- function(x) vapply(x, function(n) tryCatch(as.character(packageVersion(n)), error = function(e) NA_character_), "")

bioc <- p$Package[p$source == "bioc"]
BiocManager::install(bioc, ask = FALSE, update = FALSE, version = "3.21")
cr <- p[p$source == "cran", ]
install.packages(setdiff(cr$Package, rownames(installed.packages())))
for (i in which(have(cr$Package) != cr$Version | is.na(have(cr$Package))))
  remotes::install_version(cr$Package[i], cr$Version[i], repos = "https://cloud.r-project.org", upgrade = "never", dependencies = FALSE)
for (i in which(p$source == "runiverse")) install.packages(p$Package[i], repos = c(p$github[i], cran))
# GitHub packages at the recorded commit, from the source archive of that commit. remotes::install_github would call
# the GitHub API, whose anonymous limit (60 requests per hour) is often used up on shared servers. Dependencies were
# recorded and installed above; any that are missing come from CRAN or Bioconductor.
for (i in which(p$source == "github")) {
  repo <- sub("@.*$", "", p$github[i]); ref <- sub("^.*@", "", p$github[i])
  tgz <- tempfile(fileext = ".tar.gz"); dir <- tempfile()
  download.file(sprintf("https://github.com/%s/archive/%s.tar.gz", repo, ref), tgz, mode = "wb")
  untar(tgz, exdir = dir); src <- list.dirs(dir, recursive = FALSE)[1]
  d <- read.dcf(file.path(src, "DESCRIPTION"), fields = c("Depends", "Imports", "LinkingTo"))
  dep <- unlist(strsplit(gsub("\\([^)]*\\)", "", paste(d[!is.na(d)], collapse = ",")), "[,[:space:]]+"))
  dep <- setdiff(dep[nzchar(dep)], c("R", rownames(installed.packages())))
  if (length(dep)) BiocManager::install(dep, ask = FALSE, update = FALSE, version = "3.21")
  install.packages(src, repos = NULL, type = "source")
}
# msigdbr >= 10 keeps the collections other than Hallmark in msigdbdf (r-universe); install it if it is not listed
if ("msigdbr" %in% p$Package && !requireNamespace("msigdbdf", quietly = TRUE))
  install.packages("msigdbdf", repos = c("https://igordot.r-universe.dev", cran))

p$installed <- have(p$Package)
write.table(p, out, sep = "\t", quote = FALSE, row.names = FALSE)
miss <- p$Package[is.na(p$installed)]; diff <- p[!is.na(p$installed) & p$installed != p$Version, ]
cat(sprintf("%d packages recorded, %d installed at the recorded version, %d at another version, %d missing\n",
            nrow(p), sum(p$installed == p$Version, na.rm = TRUE), nrow(diff), length(miss)))
if (nrow(diff)) print(diff[, c("Package", "Version", "installed")], row.names = FALSE)
if (length(miss)) stop("not installed: ", paste(miss, collapse = ", "))
