# Verify pinned indirect repositories before calculating their registry requirements.
source("scripts/r_catalog.R")
store <- file.path(Sys.getenv("OMICSFLOW_ROOT"),"Rarchives")
pins <- jsonlite::read_json("environments/r-secondary.json",simplifyVector=FALSE)
stopifnot(length(pins)==8L, identical(pins$EPIC$enabled,FALSE))
db <- unique(unlist(lapply(c("cran","bioc","annotation","experiment"),function(k)
  rownames(readRDS(file.path(store,paste0(k,".rds")))))))
installed <- rownames(installed.packages())
read_source <- function(url,sha) {
  path <- file.path(".cache/qv",digest::digest(url,serialize=FALSE,algo="sha256"))
  if (!file.exists(path)) download.file(url,path,quiet=TRUE,mode="wb")
  stopifnot(identical(digest::digest(file=path,algo="sha256"),sha))
  path
}
requirements <- list()
for (p in names(pins)) {
  entry <- pins[[p]]
  stopifnot(grepl("^[a-f0-9]{40}$",entry$commit),p==entry$package)
  prefix <- paste0("https://raw.githubusercontent.com/",entry$repo,"/",entry$commit,"/",
                   if(nzchar(entry$subdir)) paste0(entry$subdir,"/") else "")
  stopifnot(entry$url==paste0(prefix,"DESCRIPTION"))
  d <- read.dcf(read_source(entry$url,entry$sha256))
  stopifnot(d[1,"Package"]==p,d[1,"Version"]==entry$version,d[1,"License"]==entry$license)
  if (!is.null(entry$license_url)) {
    stopifnot(entry$license_url==paste0(prefix,"LICENSE"))
    read_source(entry$license_url,entry$license_sha256)
  }
  if (!isTRUE(entry$enabled)) next
  deps <- paste(d[,intersect(c("Depends","Imports","LinkingTo"),colnames(d))],collapse=",")
  missing <- setdiff(trimws(gsub("\\s*\\([^)]*\\)","",unlist(strsplit(deps,",")))),c("","R",installed))
  requirements[[p]] <- list(registry=intersect(missing,db),other=setdiff(missing,db))
  cat(p,"requires",missing,"\n")
}
jsonlite::write_json(requirements,file.path(store,"secondary-requirements.json"),pretty=TRUE)
