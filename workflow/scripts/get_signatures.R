#!/usr/bin/env Rscript
# Download the PredictIO signature set used by `pixi run xtmb_analysis` into
# data/procdata/. Runs before `xtmb_analysis` and skips what is already there, so
# users only have to provide the ICB cohorts.
#
#   data/procdata/signatures/                one .rda per signature
#   data/procdata/signature_information.csv  signature name and scoring method
#
# Source: https://github.com/bhklab/SignatureSets, pinned to the commit the
# validation was run with, so every user scores the same signatures.

signaturesets_commit <- "58c2a1f6a7632f3387c4eab2cabd6556585dff05"

data_dir <- file.path("data", "procdata")
sig_dir <- file.path(data_dir, "signatures")
sig_info <- file.path(data_dir, "signature_information.csv")

need_dir <- !dir.exists(sig_dir)
need_info <- !file.exists(sig_info)
if (!need_dir && !need_info) quit(save = "no")

message("Downloading the PredictIO signature set (once) ...")
tmp <- tempfile("signaturesets")
dir.create(tmp)
tarball <- file.path(tmp, "SignatureSets.tar.gz")
ok <- tryCatch({
  utils::download.file(
    sprintf("https://github.com/bhklab/SignatureSets/archive/%s.tar.gz", signaturesets_commit),
    tarball, quiet = TRUE, mode = "wb"
  )
  utils::untar(tarball, exdir = tmp)
  TRUE
}, error = function(e) FALSE)

if (!ok) {
  message("! Signatures could not be downloaded (no internet?). The signature step will be skipped.")
  quit(save = "no")
}

src <- file.path(tmp, paste0("SignatureSets-", signaturesets_commit))
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
if (need_dir) {
  dir.create(sig_dir)
  invisible(file.copy(list.files(file.path(src, "data"), full.names = TRUE), sig_dir))
}
if (need_info) {
  invisible(file.copy(file.path(src, "data-raw", "signature_information.csv"), sig_info))
}
unlink(tmp, recursive = TRUE)
message(sprintf("✔ %d signatures saved to %s", length(list.files(sig_dir)), sig_dir))
