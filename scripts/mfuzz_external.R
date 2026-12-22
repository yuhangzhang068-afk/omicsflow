# Run only under the external conda R so no host XQuartz or system package changes are needed.
root <- Sys.getenv("OMICSFLOW_ROOT")
prefix <- file.path(root,"conda","envs","native-core")
lib <- file.path(root,"R-mfuzz")
stopifnot(normalizePath(R.home()) == normalizePath(file.path(prefix,"lib","R")))
dir.create(lib,showWarnings=FALSE)
.libPaths(c(lib,.Library),include.site=FALSE)
suppressWarnings(loadNamespace("tcltk"))
if ("--install" %in% commandArgs(TRUE)) {
  store <- file.path(root,"Rarchives","mfuzz")
  dir.create(store,showWarnings=FALSE)
  options(timeout=180)
  cran <- "https://cloud.r-project.org/src/contrib"
  bioc <- "https://bioconductor.org/packages/3.23/bioc/src/contrib"
  urls <- c(cran,bioc)
  indices <- lapply(urls,function(url) {
    path <- file.path(store,if(url==cran) "cran.rds" else "bioc.rds")
    if (!file.exists(path)) download.file(paste0(url,"/PACKAGES.rds"),path,quiet=TRUE,mode="wb")
    readRDS(path)
  })
  manifest <- list()
  for (p in c("generics","proxy","e1071","BiocGenerics","Biobase","DynDoc","widgetTools","tkWidgets","Mfuzz")) {
    k <- if (p %in% rownames(indices[[1]])) 1L else 2L
    db <- indices[[k]]
    v <- db[p,"Version"]
    if (p=="Mfuzz") stopifnot(v=="2.72.0")
    file <- file.path(store,paste0(p,"_",v,".tar.gz"))
    url <- paste0(urls[k],"/",basename(file))
    if(!file.exists(file) || tools::md5sum(file)!=db[p,"MD5sum"])
      download.file(url,file,quiet=TRUE,mode="wb")
    stopifnot(tools::md5sum(file)==db[p,"MD5sum"])
    if (!length(find.package(p,lib.loc=lib,quiet=TRUE)) || packageVersion(p)!=package_version(v))
      install.packages(file,lib=lib,type="source",repos=NULL,dependencies=FALSE,Ncpus=1)
    stopifnot(packageVersion(p,lib.loc=lib)==package_version(v))
    manifest[[p]]<-data.frame(package=p,version=v,url=url,checksum=db[p,"MD5sum"])
  }
  write.csv(do.call(rbind,manifest),"environments/r-mfuzz.csv",row.names=FALSE)
}
suppressPackageStartupMessages(ns<-loadNamespace("Mfuzz"))
stopifnot(packageVersion("Mfuzz")==package_version("2.72.0"),"mfuzz" %in% getNamespaceExports(ns))
cat("OK Mfuzz loaded 2.72.0 via external R",as.character(getRversion()),"\n")
