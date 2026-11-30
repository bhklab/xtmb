#!/usr/bin/env Rscript
# Install the xtmb package into the pixi environment, only when its source changed.
# A fingerprint (MD5 of DESCRIPTION, NAMESPACE, R/, man/, inst/) is stored inside the
# installed package; if it matches, the install is skipped, so `pixi run predict`
# starts instantly.
files <- c("DESCRIPTION", "NAMESPACE",
           list.files(c("R", "man", "inst"), recursive = TRUE, full.names = TRUE))
fp  <- paste(tools::md5sum(sort(files)), collapse = "")
lib <- .libPaths()[1]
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
