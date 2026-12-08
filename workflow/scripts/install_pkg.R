#!/usr/bin/env Rscript
# Install the R components that are not available from conda.
#
# Invoked by pixi before every user task (predict, xtmb_analysis,
# check-install, compare-io). Each step is skipped when already satisfied,
# so repeated runs complete immediately.
#
#   1. PredictioR and GSVA, required only for IO signature scoring (step 3).
#      Failures are reported but do not stop the run.
#   2. The xtmb package, reinstalled only when its source has changed.

# Configuration

# PredictioR is pinned so that every installation scores signatures with the
# same code.
predictior_commit <- "d29803c85601793c4400531af9e58576ba2c8dec"
predictior_url <- sprintf(
  "https://github.com/bhklab/PredictioR/archive/%s.tar.gz", predictior_commit
)

lib <- .libPaths()[1]

# Created after a failed GSVA build so that the slow attempt is not repeated.
# The version suffix invalidates markers left by earlier setups.
gsva_failed_marker <- file.path(lib, ".xtmb_gsva_install_failed_v2")

# Holds an MD5 fingerprint of the package source at install time.
xtmb_stamp <- file.path(lib, "xtmb", "SOURCE_FINGERPRINT")


# Helpers

has_pkg <- function(pkg) requireNamespace(pkg, quietly = TRUE)

# Run an installation step and return the error message, or NULL on success.
attempt <- function(expr) {
  tryCatch({
    expr
    NULL
  }, error = function(e) conditionMessage(e))
}


# 1. Optional packages for signature scoring

install_predictior <- function() {
  if (has_pkg("PredictioR")) return(invisible(TRUE))

  message("Installing PredictioR from GitHub (commit ",
          substr(predictior_commit, 1, 7), ").")
  err <- attempt(install.packages(predictior_url, repos = NULL,
                                  type = "source", quiet = TRUE))

  if (has_pkg("PredictioR")) {
    message("✔ PredictioR installed.")
  } else {
    message("! PredictioR could not be installed; signature scoring is ",
            "unavailable. Check the network connection and rerun.",
            if (!is.null(err)) paste0("\n  Reason: ", err))
  }
  invisible(has_pkg("PredictioR"))
}

# GSVA is provided by conda on Linux. On Apple Silicon, pixi.toml provides the
# dependencies that do not compile there, so only GSVA itself is built. On
# other platforms the source build may fail; the failure is then recorded and
# the attempt is not repeated.
install_gsva <- function() {
  if (has_pkg("GSVA")) return(invisible(TRUE))
  if (file.exists(gsva_failed_marker)) return(invisible(FALSE))

  message("Installing GSVA from Bioconductor; this can take several minutes.")
  err <- attempt({
    if (!has_pkg("BiocManager")) install.packages("BiocManager", quiet = TRUE)
    BiocManager::install("GSVA", ask = FALSE, update = FALSE, quiet = TRUE)
  })

  if (has_pkg("GSVA")) {
    message("✔ GSVA installed.")
  } else {
    file.create(gsva_failed_marker)
    message("! GSVA could not be installed on this platform; GSVA-based ",
            "signatures will be skipped. Run step 3 on Linux or an Apple ",
            "Silicon Mac for the full set. To retry, delete ",
            gsva_failed_marker, ".",
            if (!is.null(err)) paste0("\n  Reason: ", err))
  }
  invisible(has_pkg("GSVA"))
}


# 2. The xtmb package

source_fingerprint <- function() {
  files <- c(
    "DESCRIPTION", "NAMESPACE",
    list.files(c("R", "man", "inst"), recursive = TRUE, full.names = TRUE)
  )
  paste(tools::md5sum(sort(files)), collapse = "")
}

install_xtmb <- function() {
  fingerprint <- source_fingerprint()
  installed <- if (file.exists(xtmb_stamp)) readLines(xtmb_stamp, warn = FALSE)
  if (identical(installed, fingerprint)) return(invisible(TRUE))

  log <- tempfile(fileext = ".log")
  status <- system2(
    file.path(R.home("bin"), "R"),
    c("CMD", "INSTALL", "--no-multiarch", "--no-test-load", "."),
    stdout = log, stderr = log
  )
  if (status != 0) {
    cat(readLines(log), sep = "\n")
    message("✖ Installation of the xtmb package failed; see the log above.")
    quit(status = 1)
  }

  writeLines(fingerprint, xtmb_stamp)
  message("✔ xtmb ", read.dcf("DESCRIPTION", "Version"), " installed.")
  invisible(TRUE)
}


# Main

main <- function() {
  options(
    repos = c(CRAN = "https://cloud.r-project.org"),
    Ncpus = max(1L, parallel::detectCores() - 1L)
  )
  install_predictior()
  install_gsva()
  install_xtmb()
}

main()
