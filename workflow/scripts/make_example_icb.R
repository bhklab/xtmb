#!/usr/bin/env Rscript
# Build the example ICB cohorts in inst/extdata/icb_example/.
#
# Two small public cohorts, copied without changing any value, so that xTMB,
# the PredictIO signatures and the combination analysis give the same results
# as on the full files:
#
#   ICB_Damrauer   MultiAssayExperiment (.rds)  bladder: DNA TMB, response,
#                                               OS, PFS
#   ICB_Cloughesy  CSV pair                     brain: response, OS, PFS
#
# Values are not rounded: GSVA and ssGSEA rank all genes within each sample,
# and rounding reorders the many lowly expressed genes. Ensembl IDs without a
# gene symbol in the model's GENCODE v26 table are left out, as the pipeline
# drops them on reading anyway. Files are compressed to keep them small.
#
#   pixi run Rscript workflow/scripts/make_example_icb.R [<cohort folder>]
#
# The full cohorts (ORCESTRA clinical ICB) are read from data/procdata/icb/ by
# default.

suppressPackageStartupMessages(library(MultiAssayExperiment))
options(xtmb.quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
src_dir <- if (length(args)) args[1] else file.path("data", "procdata", "icb")
out_dir <- file.path("inst", "extdata", "icb_example")

as_mae <- "ICB_Damrauer"
as_csv <- "ICB_Cloughesy"

# Ensembl IDs (without version) that the pipeline maps to a gene symbol
model_genes <- xtmb::xtmb_load_model()$genes
mapped_ids <- sub("\\..*$", "", model_genes$gene_id[
  !is.na(model_genes$gene_name) & model_genes$gene_name != ""
])

# Rows kept: Ensembl IDs the pipeline can map, or every row for gene symbols
keep_rows <- function(ids) {
  if (mean(grepl("^ENSG[0-9]+", ids)) <= 0.5) return(rep(TRUE, length(ids)))
  sub("\\..*$", "", ids) %in% mapped_ids
}

source_file <- function(cohort) {
  f <- file.path(src_dir, paste0(cohort, ".rds"))
  if (!file.exists(f)) stop("Cohort not found: ", f, call. = FALSE)
  f
}

# Store each experiment as a plain SummarizedExperiment with a numeric matrix:
# gene annotations (rowData), sample data and values are kept unchanged;
# genomic coordinates are dropped, as xTMB does not use them.
simplify_mae <- function(mae) {
  experiments <- lapply(MultiAssayExperiment::experiments(mae), function(se) {
    se <- se[keep_rows(rownames(se)), ]
    assays <- lapply(SummarizedExperiment::assays(se), function(x) {
      x <- as.matrix(x)
      storage.mode(x) <- "double"
      x
    })
    SummarizedExperiment::SummarizedExperiment(
      assays = assays,
      rowData = SummarizedExperiment::rowData(se),
      colData = SummarizedExperiment::colData(se),
      metadata = S4Vectors::metadata(se)
    )
  })
  MultiAssayExperiment::MultiAssayExperiment(
    experiments = experiments,
    colData = MultiAssayExperiment::colData(mae),
    sampleMap = MultiAssayExperiment::sampleMap(mae),
    metadata = S4Vectors::metadata(mae)
  )
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

for (cohort in as_mae) {
  mae <- simplify_mae(readRDS(source_file(cohort)))
  saveRDS(mae, file.path(out_dir, paste0(cohort, ".rds")), compress = "xz")
  message("✔ ", cohort, ".rds")
}

for (cohort in as_csv) {
  x <- xtmb::xtmb_read_input(source_file(cohort))
  e <- x$expr[keep_rows(rownames(x$expr)), , drop = FALSE]
  expr <- data.frame(gene = rownames(e), e, check.names = FALSE)
  data.table::fwrite(expr, file.path(out_dir, paste0(cohort, "_expr.csv.gz")))
  data.table::fwrite(x$clin, file.path(out_dir, paste0(cohort, "_clin.csv")))
  message("✔ ", cohort, "_expr.csv.gz + ", cohort, "_clin.csv")
}
