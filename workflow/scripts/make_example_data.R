#!/usr/bin/env Rscript
# Build the bundled example data and reference scores (inst/extdata/).
#
# Picks 20 public TCGA primary tumours (10 SKCM, 10 BLCA) from the training-pipeline
# SummarizedExperiments in tmb-predictor, and writes them in every input format
# xTMB accepts. The reference scores come from the ORIGINAL glmnet fits (not from
# this package), so xtmb_check_install() checks the package against the source model.
#
# Expression is TPM (2^log2(TPM+1) - 1), computed over the full transcriptome, then
# restricted to the 4,051 model genes to keep the files small. Genes outside the model
# have zero weight, so scores are identical to scoring the full transcriptome.
#
# Usage (from the xtmb repo root, needs the tmb-predictor data):
#   pixi run Rscript workflow/scripts/make_example_data.R <path/to/tmb-predictor>

suppressPackageStartupMessages({
  library(SummarizedExperiment); library(MultiAssayExperiment); library(glmnet)
})

args <- commandArgs(trailingOnly = TRUE)
tp   <- if (length(args)) args[1] else "../tmb-predictor"
se_dir  <- file.path(tp, "data/procdata/TCGA/expression_tmb_log2tpm")
fit_rds <- file.path(tp, "outputs/model/Lasso/TCGA/xtmb_pipeline_rank_log2tpm_no_LAML/pooled/lasso_results_prcoding.rds")
out <- "inst/extdata"
stopifnot(dir.exists(se_dir), file.exists(fit_rds), dir.exists(out))

model_genes <- sort(unique(subset(
  data.table::fread("inst/model/xtmb_v1.0/coefficients.tsv.gz"), gene != "(Intercept)")$gene))

set.seed(2026)
pick <- function(ct, n = 10) {
  se <- readRDS(file.path(se_dir, sprintf("TCGA_%s.rds", ct)))
  se <- se[, !is.na(se$tmb_mut_per_mb)]
  se[, sort(sample(ncol(se), n))]
}
ses <- lapply(c("SKCM", "BLCA"), pick)

log2tpm <- do.call(cbind, lapply(ses, function(s) as.matrix(assay(s, "expr_log2tpm"))))
cd      <- do.call(rbind, lapply(ses, function(s)
  data.frame(cancer_type = s$cancer_type, dna_tmb = s$tmb_mut_per_mb)))

# de-identified IDs; the TCGA barcodes are not needed for the example
ids <- sprintf("S%02d", seq_len(ncol(log2tpm)))
colnames(log2tpm) <- ids

# ---- reference scores from the original glmnet ensemble ----------------------
obj  <- readRDS(fit_rds)
reps <- Filter(function(m) !is.null(m$fit) && !is.null(m$selected_hvgs), obj$metadata)
X_t  <- t(log2tpm)
per  <- sapply(reps, function(m) {
  g <- m$selected_hvgs
  X <- matrix(0, nrow(X_t), length(g), dimnames = list(rownames(X_t), g))
  cm <- intersect(g, colnames(X_t)); X[, cm] <- X_t[, cm]
  as.numeric(predict(m$fit, newx = X, s = "lambda.min")[, 1])
})
reference <- data.frame(sample_id = ids, xtmb_score = rowMeans(per),
                        xtmb_sd = apply(per, 1, sd))
cat(sprintf("reference: %d repeats, %d samples\n", ncol(per), nrow(per)))

# ---- write every input format -------------------------------------------------
tpm <- 2^log2tpm[intersect(model_genes, rownames(log2tpm)), ] - 1
tpm[tpm < 0] <- 0
clin <- data.frame(sample_id = ids, cancer_type = cd$cancer_type,
                   dna_tmb = round(cd$dna_tmb, 4), tmb_assay = "WES (TCGA MC3)",
                   specimen_type = "primary, fresh-frozen")

expr_df <- data.frame(gene = rownames(tpm), tpm, check.names = FALSE)
data.table::fwrite(expr_df, file.path(out, "xtmb_example_expr.csv.gz"))
data.table::fwrite(clin, file.path(out, "xtmb_example_clin.csv"))

# SE / MAE follow the PredictIO convention (PredictioR ICB_* objects): one assay called
# "gene_expression" holding log2(TPM + 0.001). The CSV stays TPM, so the example
# data cover two value scales and xTMB's scale detection.
se <- SummarizedExperiment(assays = list(gene_expression = log2(tpm + 0.001)),
                           colData = S4Vectors::DataFrame(clin, row.names = ids))
saveRDS(se, file.path(out, "xtmb_example_se.rds"), compress = "xz")

mae <- MultiAssayExperiment(experiments = ExperimentList(gene_expression = se),
                            colData = S4Vectors::DataFrame(clin, row.names = ids))
saveRDS(mae, file.path(out, "xtmb_example_mae.rds"), compress = "xz")

data.table::fwrite(reference, file.path(out, "xtmb_example_reference.csv"))

# empty sample-sheet template for partners
template <- data.frame(sample_id = "S01", cancer_type = "Melanoma", dna_tmb = 12.3,
                       tmb_assay = "FoundationOne CDx", specimen_type = "primary, FFPE",
                       treatment = "anti-PD-1", line_of_therapy = 1,
                       biopsy_timing = "before treatment", response = "PR",
                       os_months = 24.1, os_event = 0, pfs_months = 11.5, pfs_event = 1,
                       age = 64, sex = "F", stage = "IV", msi_status = "MSS")
data.table::fwrite(template, file.path(out, "clin_template.csv"))
print(file.info(list.files(out, full.names = TRUE))[, "size", drop = FALSE])
