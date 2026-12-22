source("scripts/r_catalog.R")
check <- function(row) {
  if (row$package=="Mfuzz" && file.exists("environments/r-mfuzz.csv")) {
    result <- suppressWarnings(system2("bash","scripts/mfuzz_external.sh",stdout=TRUE,stderr=TRUE))
    match <- startsWith(result,paste("OK Mfuzz loaded",row$version,"via external R "))
    if (!is.null(attr(result,"status")) || sum(match)!=1) return("external R probe failed")
    return(sub("^OK Mfuzz ","",result[match]))
  }
  if (!present(row)) {
    if (row$kind == "package" && row$source != "GitHub" && length(find.package(row$package, quiet=TRUE)))
      return(paste("version mismatch, expected",row$version,"found",as.character(packageVersion(row$package))))
    return("missing or wrong revision")
  }
  if (row$kind=="scripts") {
    env <- new.env(parent=baseenv())
    for (f in names(sc_hash)) sys.source(file.path(script_dir(row),f),env)
    stopifnot(is.function(env$sctype_score),is.function(env$gene_sets_prepare))
    return("scripts loaded")
  }
  ns <- loadNamespace(row$package)
  if (row$package=="mia" && !"getRPCA" %in% getNamespaceExports(ns)) stop("missing getRPCA")
  paste("loaded",as.character(packageVersion(row$package)))
}
cat("R",as.character(getRversion()),"\n")
passed <- logical(nrow(catalog))
for (i in seq_len(nrow(catalog))) {
  status <- tryCatch(check(catalog[i,]),error=function(e) {
    # Packages can print their entire environment in a nested exception.
    # Never serialize raw exception text to logs or a public receipt.
    msg <- conditionMessage(e)
    if (grepl("No module named 'matchms'",msg,fixed=TRUE)) return("error missing Python module matchms")
    if (grepl("X11 library is missing",msg,fixed=TRUE)) return("error missing X11 backend")
    paste("error namespace probe failed for",catalog$package[i])
  })
  passed[i] <- grepl("^(scripts )?loaded",status)
  cat(if (passed[i]) "OK" else "FAIL",catalog$package[i],status,"\n")
}
cat("R smoke",sum(passed),"/",nrow(catalog),"\n")
quit(status=as.integer(!all(passed)))
