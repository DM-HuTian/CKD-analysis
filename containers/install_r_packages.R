# install_r_packages.R - Install the R packages of r-packages.tsv at the recorded versions (used by hiac.def).
#   Rscript install_r_packages.R r-packages.tsv installed.tsv
# Order: Bioconductor 3.21 packages, CRAN packages (Posit Package Manager snapshot, then the exact version from the CRAN
# archive where the snapshot differs), r-universe and GitHub packages at the recorded source. Writes the installed
# versions next to the recorded ones and stops if a package is missing.
# The snapshot is the date whose CRAN versions are closest to the recorded ones: on 2026-05-06, 13 of the 218 recorded
# CRAN packages differ and all of them are newer on the analysis computer, so they are only upgraded. A later snapshot
# installs newer versions that then have to be downgraded after the packages depending on them were built (with the
# 2026-12-10 snapshot, 82 downgrades, among them S7 1.0.1 to 0.2.2 after ggplot2 had been built). The packages that
# differ are installed in dependency order (a package after the packages it needs).
args <- commandArgs(trailingOnly = TRUE); tsv <- args[1]; out <- args[2]
SNAPSHOT <- Sys.getenv("HIAC_CRAN_SNAPSHOT", "2026-05-06")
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
fix <- cr$Package[is.na(have(cr$Package)) | have(cr$Package) != cr$Version]
if (length(fix)) {
  dep <- tools::package_dependencies(fix, db = available.packages(repos = "https://cloud.r-project.org"),
                                     which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)
  ord <- character()
  while (length(ord) < length(fix)) {
    left <- setdiff(fix, ord)
    nxt <- left[vapply(left, function(f) all(intersect(dep[[f]], fix) %in% ord), TRUE)]
    if (!length(nxt)) stop("dependency cycle among: ", paste(left, collapse = ", "))
    ord <- c(ord, nxt)
  }
  cat("installing at the recorded version, in dependency order:", ord, "\n")
  # dependencies that are not installed yet come from CRAN; installed ones are left as they are
  for (f in ord) remotes::install_version(f, cr$Version[match(f, cr$Package)], repos = "https://cloud.r-project.org",
                                          upgrade = "never", dependencies = c("Depends", "Imports", "LinkingTo"))
}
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
