#!/usr/bin/env Rscript
# Install what xTMB needs into the pixi environment. Runs before `pixi run predict`,
# `example` and `compare-io`, and skips everything already installed, so it is instant
# after the first run.
#
#   1. R packages that are not on conda (everything else is in pixi.toml)
#   2. The xtmb package itself

options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = max(1, parallel::detectCores() - 1))
lib <- .libPaths()[1]
have <- function(p) requireNamespace(p, quietly = TRUE)


# 1. R packages not on conda
# Only needed for PredictIO signature scores (step 3). A failure here warns but does
# not stop: steps 1 and 2 still run.

# PredictioR: GitHub only, pinned to a tested commit.
predictior_commit <- "d29803c85601793c4400531af9e58576ba2c8dec"
if (!have("PredictioR")) {
  message("Installing PredictioR (once) ...")
  try(install.packages(
    sprintf("https://github.com/bhklab/PredictioR/archive/%s.tar.gz", predictior_commit),
    repos = NULL, type = "source", quiet = TRUE
  ), silent = TRUE)
  if (have("PredictioR")) {
    message("✔ PredictioR installed")
  } else {
    message("! PredictioR could not be installed (no internet?). Signature scores will be skipped.")
  }
}

# GSVA: on Linux it comes from conda (pixi.toml). Elsewhere, try BiocManager once; if
# it fails (it often cannot compile on Apple Silicon), remember that and do not retry.
gsva_failed <- file.path(lib, ".xtmb_gsva_install_failed")
if (!have("GSVA") && !file.exists(gsva_failed)) {
  message("Installing GSVA (once, can take a few minutes) ...")
  try({
    if (!have("BiocManager")) install.packages("BiocManager", quiet = TRUE)
    BiocManager::install("GSVA", ask = FALSE, update = FALSE, quiet = TRUE)
  }, silent = TRUE)
  if (have("GSVA")) message("✔ GSVA installed") else {
    file.create(gsva_failed)
    message("! GSVA could not be installed here. GSVA-based signatures will be skipped;",
            " run step 3 on Linux for the full set. To retry, delete ", gsva_failed)
  }
}


# 2. The xtmb package
# Reinstalled only when its source changed: a fingerprint (MD5 of DESCRIPTION,
# NAMESPACE, R/, man/, inst/) is stored inside the installed package.
files <- c("DESCRIPTION", "NAMESPACE",
           list.files(c("R", "man", "inst"), recursive = TRUE, full.names = TRUE))
fp  <- paste(tools::md5sum(sort(files)), collapse = "")
stamp <- file.path(lib, "xtmb", "SOURCE_FINGERPRINT")
if (file.exists(stamp) && identical(readLines(stamp, warn = FALSE), fp)) quit(status = 0)

log <- tempfile(fileext = ".log")
st  <- system2(file.path(R.home("bin"), "R"),
               c("CMD", "INSTALL", "--no-multiarch", "--no-test-load", "."),
               stdout = log, stderr = log)
if (st != 0) {
  cat(readLines(log), sep = "\n")
  message("✖ Installing the xtmb package failed (log above).")
  quit(status = 1)
}
writeLines(fp, stamp)
message("✔ xtmb ", read.dcf("DESCRIPTION", "Version"), " installed")
