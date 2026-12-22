# Apply a verified, precomputed hard-dependency closure in topological order.
source("scripts/r_catalog.R")
store <- file.path(Sys.getenv("OMICSFLOW_ROOT"),"Rarchives")
batch <- Sys.getenv("OMICSFLOW_R_BATCH","initial")
stopifnot(batch %in% c("initial","github","secondary"))
prefix <- if(batch=="initial") "" else paste0(batch,"-")
plan <- read.csv(file.path(store,paste0(prefix,"plan.csv")), colClasses="character",na.strings=NULL)
sources <- jsonlite::read_json(file.path(store,paste0(prefix,"sources.json")))
stopifnot(nrow(plan)>0L,length(sources)==nrow(plan))
result <- list()
for(i in seq_len(nrow(plan))) {
  item <- sources[[i]]
  p <- item$Package
  stopifnot(identical(p,plan$Package[i]),identical(item$URL,plan$URL[i]),
            identical(item$MD5sum,plan$MD5sum[i]), identical(item$Version,plan$Version[i]))
  path <- file.path(store,basename(item$URL))
  kind <- if (endsWith(path,".tgz")) "binary" else "source"
  ready <- function() length(find.package(p,quiet=TRUE))>0 && packageVersion(p)==package_version(item$Version)
  install <- function() {
    if (item$status!="verified") return(item$status)
    if (!file.exists(path) || as.character(tools::md5sum(path))!=item$MD5sum ||
        digest::digest(file=path,algo="sha256")!=item$sha256) return("checksum mismatch")
    if (ready()) return("present")
    missing <- setdiff(strsplit(plan$requires[i]," ",fixed=TRUE)[[1]],names(result)[unlist(result) %in% c("installed","present")])
    if (length(missing)) return(paste("missing dependency",paste(missing,collapse=",")))
    install.packages(path,lib=lib,type=kind,repos=NULL,dependencies=FALSE,Ncpus=1)
    if (ready()) "installed" else "install failed"
  }
  result[[p]] <- tryCatch(install(),error=function(e) paste("error",conditionMessage(e)))
  cat(i,p,result[[p]],"\n")
  jsonlite::write_json(result,file.path(store,paste0(prefix,"results.json")),auto_unbox=TRUE,pretty=TRUE)
}
print(table(unlist(result)))
quit(status=as.integer(any(!unlist(result)%in%c("installed","present"))))
