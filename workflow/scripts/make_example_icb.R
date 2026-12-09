#!/usr/bin/env Rscript
# Make the example ICB cohorts in inst/extdata/icb_example/
#
# ICB_Riaz: melanoma, PD-1/PD-L1 and IO+combo, saved as one .rds file
#           (MultiAssayExperiment)
# ICB_Jung: lung, PD-1/PD-L1, saved as two CSV files
#
# Both are saved in the format xTMB asks for: gene symbols, log2(TPM + 1),
# and the 11 standard clinical columns.
#
# Usage:
#   pixi run Rscript workflow/scripts/make_example_icb.R [<cohort folder>]
# The cohort folder is data/procdata/icb/ if not given.

library(MultiAssayExperiment)

args <- commandArgs(trailingOnly = TRUE)
in_dir <- if (length(args) > 0) args[1] else "data/procdata/icb"
out_dir <- "inst/extdata/icb_example"

clin_cols <- c("sampleid", "patientid", "sample_timing", "cancer_type",
               "treatment", "dna_tmb", "response",
               "survival_time_os", "event_occurred_os",
               "survival_time_pfs", "event_occurred_pfs")

model <- xtmb::xtmb_load_model()


# Read one cohort and return its expression and clinical data
read_cohort <- function(name) {
  mae <- readRDS(file.path(in_dir, paste0(name, ".rds")))

  # 1. Expression (the experiment is called "expr" or "expr_gene_tpm")
  exp_name <- intersect(c("expr", "expr_gene_tpm"), names(experiments(mae)))[1]
  mat <- as.matrix(assay(experiments(mae)[[exp_name]]))
  storage.mode(mat) <- "double"

  # 2. Ensembl IDs to gene symbols, then log2(TPM + 1),
  #    the same way xtmb_predict() does it
  scale <- xtmb:::detect_value_scale(mat)
  mapped <- xtmb:::map_gene_ids(mat, model, linear = FALSE)
  expr <- xtmb:::scale_converters()[[scale]](mapped$mat, model)
  expr <- as.matrix(expr)

  # 3. Clinical data, one row per RNA-seq sample
  clin <- as.data.frame(colData(mae))[colnames(expr), ]
  clin$sampleid <- colnames(expr)
  clin$dna_tmb <- clin$TMB_perMb

  # Use the standard treatment category
  clin$treatment[clin$treatment %in% "Combo"] <- "IO+combo"

  # Keep only the standard columns; add missing ones as NA
  for (col in clin_cols) {
    if (!col %in% names(clin)) clin[[col]] <- NA
  }
  clin <- clin[, clin_cols]
  rownames(clin) <- NULL

  list(expr = expr, clin = clin)
}


dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(out_dir, full.names = TRUE))

# ICB_Riaz: one .rds file
x <- read_cohort("ICB_Riaz")
se <- SummarizedExperiment(assays = list(expr = x$expr))
col_data <- DataFrame(x$clin, row.names = x$clin$sampleid)
mae <- MultiAssayExperiment(experiments = list(expr = se),
                            colData = col_data)
saveRDS(mae, file.path(out_dir, "ICB_Riaz.rds"), compress = "xz")
cat("Saved ICB_Riaz.rds\n")

# ICB_Jung: two CSV files
x <- read_cohort("ICB_Jung")
expr <- data.frame(gene = rownames(x$expr), x$expr, check.names = FALSE)
data.table::fwrite(expr, file.path(out_dir, "ICB_Jung_expr.csv.gz"))
data.table::fwrite(x$clin, file.path(out_dir, "ICB_Jung_clin.csv"))
cat("Saved ICB_Jung_expr.csv.gz and ICB_Jung_clin.csv\n")
