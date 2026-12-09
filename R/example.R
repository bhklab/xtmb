#' Get example data files
#'
#' Returns the file path for bundled example data from 20 TCGA tumour
#' samples (10 melanoma and 10 bladder), including gene expression
#' and DNA-based TMB.
#'
#' @param which Example file to use:
#'   - "expr": Gene expression in TPM (CSV).
#'   - "clin": Sample metadata (CSV).
#'   - "se": SummarizedExperiment with assay "expr", log2(TPM + 1).
#'   - "mae": MultiAssayExperiment with experiment "expr", assay "expr".
#'   - "reference": Expected xTMB scores for installation checks.
#'   - "template": Example sample sheet with the standard columns (ICB_Jung).
#' @return Path to the selected file.
#' @examples
#' xtmb_example("expr")
#' xtmb_example("clin")
#' @export
xtmb_example <- function(which = c("expr", "clin", "se", "mae", "reference", "template")) {
  which <- match.arg(which)

  files <- c(
    expr = "xtmb_example_expr.csv.gz",
    clin = "xtmb_example_clin.csv",
    se = "xtmb_example_se.rds",
    mae = "xtmb_example_mae.rds",
    reference = "xtmb_example_reference.csv",
    template = "icb_example/ICB_Jung_clin.csv"
  )

  # Find the example file
  file <- files[[which]]
  path <- system.file("extdata", file, package = "xtmb")

  if (!nzchar(path)) {
    ui_abort("Example file {.file {file}} is missing from the installation.")
  }

  path
}