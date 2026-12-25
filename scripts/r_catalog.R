# Run Rscript --vanilla from the repository root. Never write into a user library.
lib <- Sys.getenv("OMICSFLOW_R_LIB")
if (!identical(lib, file.path(Sys.getenv("OMICS_VOLUME"), "omicsflow", "Rlibrary")) || !dir.exists(lib) ||
    !identical(normalizePath(lib),lib) || !file.exists(".cache"))
  stop("Use python3 -B scripts/omics_volume.py with the approved mounted bundle")
.libPaths(c(lib, file.path(getwd(), ".cache/Rlib"), .libPaths()))
log_root <- Sys.getenv("OMICSFLOW_CACHE")
stopifnot(nzchar(log_root),dir.exists(log_root))
options(omnipathr.logdir=file.path(log_root,"omnipathr-log"),
        omnipathr.cachedir=file.path(log_root,"omnipathr-cache"))
modules <- file.path(Sys.getenv("CONDA_ENVS_PATH"),"native-extra-jags/lib/JAGS/modules-5")
if (dir.exists(modules)) options(jags.moddir=modules)
catalog <- read.csv("scripts/r_sources.csv", colClasses = "character", na.strings = NULL)
stopifnot(!anyDuplicated(catalog$package), all(catalog$source %in% c("GitHub","Bioconductor","CRAN")))
git <- catalog$source == "GitHub"
stopifnot(all(grepl("^[0-9a-f]{40}$", catalog$commit[git])))
sc_hash <- c("sctype_score_.R" = "8df238b663f51d41e9db838861a5f4978635ad33bb68ad58d22b74b726455a27",
             "gene_sets_prepare.R" = "f1f6fc04b0edf88b8a17f8cc997eda129bfc84a5e71b1c9f074bd6aebd3749cc")
script_dir <- function(row) file.path(Sys.getenv("OMICSFLOW_ROOT"),"tools",row$package,row$commit)
checked_scripts <- function(row) {
  for (f in names(sc_hash)) {
    file <- file.path(script_dir(row), f)
    if (!file.exists(file) || digest::digest(file=file,algo="sha256") != sc_hash[[f]]) return(FALSE)
    parse(file=file)
  }
  TRUE
}
present <- function(row) {
  if (row$kind == "scripts") return(checked_scripts(row))
  path <- find.package(row$package, quiet=TRUE)
  if (!length(path)) return(FALSE)
  if (row$source != "GitHub") return(packageVersion(row$package) == package_version(row$version))
  sha <- utils::packageDescription(row$package, fields="RemoteSha")
  identical(sha,row$commit)
}
