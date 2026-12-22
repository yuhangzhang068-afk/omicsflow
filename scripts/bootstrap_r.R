# 按 renv.lock 把 R 依赖还原到外置项目库（不写系统库、不写用户库）。
# 由 scripts/bootstrap.sh 调用，也可以单独运行：Rscript scripts/bootstrap_r.R

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else "scripts/bootstrap_r.R"
root <- dirname(dirname(normalizePath(script)))
setwd(root)

source("scripts/r_catalog.R")
lock <- file.path(root, "renv.lock")
if (!file.exists(lock)) stop("找不到 renv.lock：", lock)

has_renv <- nzchar(system.file(package = "renv", lib.loc = lib))
if (!has_renv) {
  message("[bootstrap_r] 安装 renv 到 .Rlibrary ...")
  install.packages("renv", lib = lib, repos = "https://cloud.r-project.org", quiet = TRUE)
  if (!nzchar(system.file(package = "renv", lib.loc = lib))) stop("renv 安装失败")
}

.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(renv, lib.loc = lib))
renv::restore(project = root, library = lib, lockfile = lock, prompt = FALSE)
cat("[bootstrap_r] R 库已还原到", lib, "（R", as.character(getRversion()),
    "，包数", length(renv::lockfile_read(lock)$Packages), "）\n")