source("scripts/r_catalog.R")
dir <- file.path(Sys.getenv("OMICSFLOW_ROOT"),"Rarchives")
checks <- c("UCSC.utils"="dd0c6c3e0db772995886e0cc65debb9f","txdbmaker"="8b1ebe7900ef3a68d130bc2e85ac2339")
pins <- c("UCSC.utils"="1e215d70540880793065b90d513ee37ef44a29983802e4487eb5d8b6851b8a8a",
          "txdbmaker"="87482fdb69f5fe0c12a9bdde0f1a64bfeb7421679b96c5bccf84eb96851b23a4")
for (pkg in names(checks)) {
  dest <- file.path(dir,paste0(pkg,"_1.8.0.tar.gz"))
  url <- paste0("https://bioconductor.org/packages/3.23/bioc/src/contrib/",basename(dest))
  if (!file.exists(dest) || tools::md5sum(dest)!=checks[[pkg]])
    download.file(url,dest,mode="wb",quiet=TRUE)
  stopifnot(tools::md5sum(dest)==checks[[pkg]],digest::digest(file=dest,algo="sha256")==pins[[pkg]])
  if (packageVersion(pkg)!=package_version("1.8.0"))
    install.packages(dest,lib=lib,repos=NULL,type="source")
  stopifnot(packageVersion(pkg)==package_version("1.8.0"))
  cat(pkg,as.character(packageVersion(pkg)),digest::digest(file=dest,algo="sha256"),"\n")
}
