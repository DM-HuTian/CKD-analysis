# install_r_packages.R - Install the R packages of r-packages.tsv at the recorded versions (used by hiac.def).
#   Rscript install_r_packages.R r-packages.tsv installed.tsv
# Order: Bioconductor 3.21 packages, CRAN packages (Posit Package Manager snapshot, then the exact version from the CRAN
# archive where the snapshot differs), r-universe and GitHub packages at the recorded source. Writes the installed
# versions next to the recorded ones and stops if any package is missing or at another version. Versions are compared
# as versions, not as text: "1.0-9" in r-packages.tsv is installed as 1.0.9.
# The snapshot is the date whose CRAN versions are closest to the recorded ones: on 2026-05-06, 13 of the 218 recorded
# CRAN packages differ and all of them are newer on the analysis computer, so they are only upgraded. A later snapshot
# installs newer versions that then have to be downgraded after the packages depending on them were built (with the
# 2026-12-10 snapshot, 82 downgrades, among them S7 1.0.1 to 0.2.2 after ggplot2 had been built). The packages that
# differ are installed in dependency order (a package after the packages it needs), each from its CRAN source after
# checking the minimum versions it requires. A required package that is not recorded is needed only to compile (e.g.
# cpp11, RcppArmadillo) and comes from CRAN at its current version; readxl 1.5.0.1, for instance, needs cpp11 >= 0.5.5,
# which is newer than the snapshot's.
args <- commandArgs(trailingOnly = TRUE); tsv <- args[1]; out <- args[2]
SNAPSHOT <- Sys.getenv("HIAC_CRAN_SNAPSHOT", "2026-05-06")
cran <- sprintf("https://packagemanager.posit.co/cran/__linux__/noble/%s", SNAPSHOT)
options(repos = c(CRAN = cran), Ncpus = max(1L, parallel::detectCores() - 1L),
        HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(), paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))
CRAN_ALL <- "https://cloud.r-project.org"   # current releases and the archive of earlier versions
install.packages("BiocManager")
BiocManager::install(version = "3.21", ask = FALSE, update = FALSE)
p <- read.delim(tsv, colClasses = "character"); p$github[is.na(p$github)] <- ""
have <- function(x) vapply(x, function(n) tryCatch(as.character(packageVersion(n)), error = function(e) NA_character_), "")
same <- function(inst, rec) !is.na(inst) & package_version(ifelse(is.na(inst), "0.0", inst)) == package_version(rec)
# Source package of a recorded CRAN version (current release or archive) and the packages it requires
cran_source <- function(pkg, v) {
  f <- file.path(tempdir(), sprintf("%s_%s.tar.gz", pkg, v))
  for (u in c(sprintf("%s/src/contrib/%s_%s.tar.gz", CRAN_ALL, pkg, v), sprintf("%s/src/contrib/Archive/%s/%s_%s.tar.gz", CRAN_ALL, pkg, pkg, v)))
    if (!inherits(try(suppressWarnings(download.file(u, f, quiet = TRUE, mode = "wb")), silent = TRUE), "try-error")) return(f)
  stop("source of ", pkg, " ", v, " not found on CRAN")
}
requirements <- function(tgz, pkg) {
  dir <- tempfile(); untar(tgz, files = file.path(pkg, "DESCRIPTION"), exdir = dir)
  d <- read.dcf(file.path(dir, pkg, "DESCRIPTION"), fields = c("Depends", "Imports", "LinkingTo"))
  x <- trimws(unlist(strsplit(gsub("\\s+", " ", paste(d[!is.na(d)], collapse = ",")), ","))); x <- x[nzchar(x)]
  r <- data.frame(pkg = sub("\\s*\\(.*$", "", x), min = ifelse(grepl("\\(\\s*>=", x), sub(".*>=\\s*([^) ]+).*", "\\1", x), NA))
  r[r$pkg != "R", ]
}

bioc <- p$Package[p$source == "bioc"]
BiocManager::install(bioc, ask = FALSE, update = FALSE, version = "3.21")
cr <- p[p$source == "cran", ]
install.packages(setdiff(cr$Package, rownames(installed.packages())))
fix <- cr$Package[!same(have(cr$Package), cr$Version)]
if (length(fix)) {
  dep <- tools::package_dependencies(fix, db = available.packages(repos = CRAN_ALL),
                                     which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)
  ord <- character()
  while (length(ord) < length(fix)) {
    left <- setdiff(fix, ord)
    nxt <- left[vapply(left, function(f) all(intersect(dep[[f]], fix) %in% ord), TRUE)]
    if (!length(nxt)) stop("dependency cycle among: ", paste(left, collapse = ", "))
    ord <- c(ord, nxt)
  }
  cat("installing at the recorded version, in dependency order:", ord, "\n")
  for (f in ord) {
    v <- cr$Version[match(f, cr$Package)]; tgz <- cran_source(f, v); r <- requirements(tgz, f)
    for (k in seq_len(nrow(r))) {
      h <- have(r$pkg[k])
      if (!is.na(h) && (is.na(r$min[k]) || package_version(h) >= package_version(r$min[k]))) next
      if (r$pkg[k] %in% p$Package)
        stop(f, " ", v, " needs ", r$pkg[k], if (!is.na(r$min[k])) paste(" >=", r$min[k]), " (installed: ", h, ")")
      install.packages(r$pkg[k], repos = CRAN_ALL)
    }
    install.packages(tgz, repos = NULL, type = "source")
    if (!same(have(f), v)) stop(f, " ", v, " was not installed (see the messages above)")
  }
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
ok <- same(p$installed, p$Version)
cat(sprintf("%d packages recorded, %d installed at the recorded version, %d at another version, %d missing\n",
            nrow(p), sum(ok), sum(!ok & !is.na(p$installed)), sum(is.na(p$installed))))
if (any(!ok)) {
  print(p[!ok, c("Package", "Version", "installed")], row.names = FALSE)
  stop("installed versions differ from r-packages.tsv")
}
