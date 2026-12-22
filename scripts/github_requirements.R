# Parse repository DESCRIPTION files without executing GitHub code.
source("scripts/r_catalog.R")
store <- file.path(Sys.getenv("OMICSFLOW_ROOT"),"Rarchives")
db <- do.call(rbind,lapply(c('cran','bioc','annotation','experiment'),function(k)
  readRDS(file.path(store,paste0(k,'.rds')))[,c('Package','Version','License')]))
installed <- rownames(installed.packages())
rows <- list()
for (i in which(git & catalog$kind=="package" & !startsWith(catalog$license,"UNRESOLVED"))) {
  r <- catalog[i,]
  url <- sprintf("https://raw.githubusercontent.com/%s/%s/%sDESCRIPTION",r$repo,r$commit,
                 if (nzchar(r$subdir)) paste0(r$subdir,"/") else "")
  path <- file.path(".cache/qv",digest::digest(url,serialize=FALSE,algo="sha256"))
  if (!file.exists(path)) download.file(url,path,quiet=TRUE,mode="wb")
  d <- read.dcf(path)
  stopifnot(d[1,"Package"]==r$package,d[1,"Version"]==r$version)
  text <- paste(d[,intersect(c("Imports","Depends","LinkingTo"),colnames(d))],collapse=",")
  req <- trimws(gsub("\\s*\\([^)]*\\)","",unlist(strsplit(text,","))))
  missing <- sort(setdiff(req,c("", "R",installed)))
  rows[[r$package]] <- list(url=url,sha256=digest::digest(file=path,algo="sha256"),
                            registry=intersect(missing,rownames(db)), other=setdiff(missing,rownames(db)))
}
jsonlite::write_json(rows,file.path(store,"github-requirements.json"),pretty=TRUE)
cat(length(rows),"pinned repository DESCRIPTION files verified\n")
