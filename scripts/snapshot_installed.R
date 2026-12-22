# Capture only installed dependencies. The coverage file separately records every missing input.
source("scripts/r_catalog.R")
options(repos=c(CRAN="https://cloud.r-project.org"), timeout=15)
direct <- catalog$package[vapply(seq_len(nrow(catalog)), function(i)
  catalog$kind[i]=="package" && length(find.package(catalog$package[i],quiet=TRUE))>0, logical(1))]
stopifnot(length(direct)>0, "renv" %in% direct)
tmp <- tempfile(fileext=".lock")
renv::snapshot(project=getwd(),library=.libPaths(),lockfile=tmp,packages=direct,prompt=FALSE)
lock <- renv::lockfile_read(tmp)
stopifnot(all(direct %in% names(lock$Packages)), lock$Bioconductor$Version=="3.23")
coverage <- list()
for (i in seq_len(nrow(catalog))) {
  row <- catalog[i,]
  name <- row$package
  actual <- ""
  status <- "missing"
  if (name %in% direct) {
    actual <- lock$Packages[[name]]$Version
    stopifnot(package_version(actual)==packageVersion(name))
    status <- if (!present(row)) {
      if (row$source=="GitHub") "revision mismatch" else "version mismatch"
    } else "pinned"
  } else if (row$kind=="scripts" && checked_scripts(row)) {
    actual <- row$commit
    status <- "scripts"
  }
  coverage[[name]] <- list(status=status,expected=row$version,actual=actual)
}
# Keep package identity and source, omit descriptive metadata and maintainer contact fields.
for (name in names(lock$Packages)) {
  entry <- lock$Packages[[name]]
  keep <- grep("^(Package$|Version$|License$|Source$|Repository$|Remote|Hash$|Requirements$|biocViews$)",names(entry))
  lock$Packages[[name]] <- entry[keep]
}
path <- "environments/renv-installed.lock"
renv::lockfile_write(lock,path)
loaded <- renv::lockfile_read(path)
stopifnot(identical(names(loaded$Packages),names(lock$Packages)))
jsonlite::write_json(coverage,"docs/evidence/r-coverage.json",auto_unbox=TRUE,pretty=TRUE)
print(table(vapply(coverage, function(r) r$status, character(1))))
cat("Total lock entries",length(loaded$Packages),"\n")
