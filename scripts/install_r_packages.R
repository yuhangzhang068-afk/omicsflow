# Optional positional arguments select a subset. With no arguments inspect/install all.
source("scripts/r_catalog.R")
args <- commandArgs(trailingOnly=TRUE)
if (length(setdiff(args,catalog$package))) stop("Unknown R dependency")
if (length(args)) catalog <- catalog[match(args,catalog$package),]
options(timeout=300, repos=c(CRAN="https://cloud.r-project.org"))
install_one <- function(row) {
  p <- row$package
  if (present(row)) return("present")
  if (startsWith(row$license,"UNRESOLVED")) stop("license unresolved")
  if (row$kind=="archive") stop("unofficial archive, provenance not established")
  if (row$kind=="scripts") {
    dir.create(script_dir(row), recursive=TRUE, showWarnings=FALSE)
    for (f in names(sc_hash)) {
      url <- sprintf("https://raw.githubusercontent.com/%s/%s/R/%s",row$repo,row$commit,f)
      tmp <- tempfile()
      download.file(url,tmp,mode="wb",quiet=TRUE)
      if (digest::digest(file=tmp,algo="sha256") != sc_hash[[f]]) stop("checksum mismatch")
      file.copy(tmp,file.path(script_dir(row),f),overwrite=TRUE)
    }
  } else if (row$source=="GitHub") {
    remotes::install_github(row$repo,ref=row$commit,
      subdir=if (nzchar(row$subdir)) row$subdir else NULL,
      lib=lib, auth_token=NULL, upgrade="never", dependencies=FALSE, build_vignettes=FALSE, build=FALSE,
      INSTALL_opts=c("--preclean","--clean"))
  } else if (row$source=="Bioconductor") {
    if (as.character(BiocManager::version()) != "3.23") stop("expected Bioconductor 3.23")
    BiocManager::install(p, lib=lib, ask=FALSE, update=FALSE, dependencies=NA, Ncpus=1)
  } else {
    install.packages(p,lib=lib,dependencies=NA,Ncpus=1)
  }
  if (!present(row)) stop("not installed or wrong commit")
  "installed"
}
priority <- match(catalog$package, c("BiocManager","digest","remotes","renv"))
fail <- character()
for (i in order(priority,match(catalog$source,c("CRAN","Bioconductor","GitHub")))) {
  status <- tryCatch(install_one(catalog[i,]),error=function(e) paste("FAIL",conditionMessage(e)))
  cat(catalog$package[i],status,"\n")
  if (startsWith(status,"FAIL")) fail <- c(fail,catalog$package[i])
}
quit(status=as.integer(length(fail)>0))
