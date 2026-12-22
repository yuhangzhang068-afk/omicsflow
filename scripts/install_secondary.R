source("scripts/r_catalog.R")
pins <- jsonlite::read_json("environments/r-secondary.json",simplifyVector=FALSE)
stopifnot(identical(pins$EPIC$enabled,FALSE))
opts <- commandArgs(trailingOnly=TRUE)
if (length(opts)) stopifnot(all(opts %in% names(pins)))
options(timeout=240,repos=c(CRAN="https://cloud.r-project.org"))
for (p in names(pins)) {
  row <- pins[[p]]
  if (!isTRUE(row$enabled) || (length(opts) && !p %in% opts)) next
  stopifnot(p==row$package,grepl("^[a-f0-9]{40}$",row$commit))
  ready <- function() length(find.package(p,quiet=TRUE))>0 &&
    packageVersion(p)==package_version(row$version) &&
    identical(utils::packageDescription(p,fields="RemoteSha"),row$commit)
  result <- tryCatch({
    if (!ready()) remotes::install_github(row$repo,ref=row$commit,lib=lib,
        subdir=if (nzchar(row$subdir)) row$subdir else NULL,
        auth_token=NULL,dependencies=FALSE,upgrade="never",build=FALSE,
        build_vignettes=FALSE,INSTALL_opts=c("--preclean","--clean"))
    stopifnot(ready())
    loadNamespace(p)
    "loaded"
  },error=function(e) "failed")
  cat("PROBE",p,result,"\n")
  if (result=="failed") assign("failed",TRUE)
}
quit(status=as.integer(exists("failed",inherits=FALSE)))
