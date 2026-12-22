# Derive a topological install plan using only hard dependencies.
source("scripts/r_catalog.R")
stopifnot(getRversion()>="4.6.0",getRversion()<"4.7.0",Sys.info()[["machine"]]=="arm64")
base <- "https://bioconductor.org/packages/3.23"
urls <- c(cran="https://cloud.r-project.org",bioc=paste0(base,"/bioc"),
          annotation=paste0(base,"/data/annotation"),experiment=paste0(base,"/data/experiment"))
store <- file.path(Sys.getenv("OMICSFLOW_ROOT"),"Rarchives")
batch <- Sys.getenv("OMICSFLOW_R_BATCH","initial")
stopifnot(batch %in% c("initial","github","secondary"))
prefix <- if(batch=="initial") "" else paste0(batch,"-")
dir.create(store,showWarnings=FALSE)
indices <- lapply(names(urls), function(group) {
  dir <- contrib.url(urls[[group]],type=if (group %in% c("annotation","experiment")) "source" else "binary")
  index <- file.path(store,paste0(group,".rds"))
  if (!file.exists(index)) {
    tmp <- tempfile()
    download.file(paste0(dir,"/PACKAGES.rds"),tmp,quiet=TRUE,mode="wb",method="libcurl")
    stopifnot(file.copy(tmp,index))
  }
  db <- readRDS(index)
  ext <- if (group %in% c("annotation","experiment")) ".tar.gz" else ".tgz"
  db <- db[,c("Package","Version","Depends","Imports","LinkingTo","License","MD5sum")]
  cbind(db,URL=sprintf("%s/%s_%s%s",dir,db[,"Package"],db[,"Version"],ext))
})
db <- do.call(rbind,indices)
db <- db[!duplicated(db[,"Package"]),]
installed <- rownames(installed.packages())
omit <- c("Banksy")
requested <- setdiff(catalog$package[catalog$source!="GitHub"],omit)
if (batch!="initial") {
  github <- jsonlite::read_json(file.path(store,paste0(prefix,"requirements.json")))
  requested <- unique(unlist(lapply(github, function(x) x$registry)))
}
needed <- setdiff(requested,installed)
parents <- list()
for (i in seq_len(30)) {
  avail <- intersect(needed,rownames(db))
  parents <- tools::package_dependencies(avail,db=db,recursive=FALSE)
  change <- setdiff(unlist(parents),c(installed,needed))
  if(!length(change)) break
  needed <- union(needed,change)
}
ordered <- character()
while (length(parents)>0) {
  ready <- names(parents)[vapply(parents,function(x)all(x %in% c(installed,ordered)),logical(1))]
  if (!length(ready)) break
  ordered <- c(ordered,ready)
  parents[ready] <- NULL
}
for (k in intersect(ordered,intersect(requested,catalog$package))) {
  if(package_version(db[k,"Version"]) != package_version(catalog$version[match(k,catalog$package)])) stop(k," version drift")
}
plan <- data.frame(db[ordered,c("Package","Version","License","URL","MD5sum"),drop=FALSE],
                   requires=vapply(ordered,function(k)paste(intersect(tools::package_dependencies(k,db=db)[[1]],ordered),collapse=" "),character(1)))
write.csv(plan,file.path(store,paste0(prefix,"plan.csv")),row.names=FALSE)
cat("Requested",length(intersect(ordered,requested)),"Installable closure",nrow(plan),"Unavailable",setdiff(needed,ordered),"\n")
