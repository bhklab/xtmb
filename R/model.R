# Load pretrained xTMB models from inst/model/.
# Each model includes coefficients, gene panels, gene annotation,
# and a manifest with model information and checksums.

DEFAULT_MODEL <- "xtmb_v1.0"

# Get the model directory
#' @noRd
model_root <- function() {
  system.file("model", package = "xtmb")
}

#' List available xTMB models
#'
#' @return Character vector of available model versions.
#' @examples
#' xtmb_list_models()
#' @export
xtmb_list_models <- function() {
  sort(list.dirs(model_root(), full.names = FALSE, recursive = FALSE))
}

#' Load an xTMB model
#'
#' Loads the pretrained model coefficients, gene panels, and gene annotation.
#' Checks model file integrity using MD5 checksums.
#'
#' @param version Model version. Default is "xtmb_v1.0".
#' @param path Optional path to a custom model directory. Overrides version.
#' @param verify If TRUE, check model file integrity.
#' @return An xtmb_model object.
#' @examples
#' model <- xtmb_load_model()
#' model
#' @export
xtmb_load_model <- function(version = DEFAULT_MODEL, path = NULL, verify = TRUE) {

  # Find the model directory
  dir <- if (!is.null(path)) path else file.path(model_root(), version)

  if (!dir.exists(dir)) {
    stop(
      "Model '", version, "' not found. Available models: ",
      paste(xtmb_list_models(), collapse = ", "),
      call. = FALSE
    )
  }

  manifest <- jsonlite::read_json(file.path(dir, "MANIFEST.json"))

  # Check model files
  if (verify) {
    for (file in names(manifest$files)) {
      checksum <- unname(tools::md5sum(file.path(dir, file)))

      if (!identical(checksum, manifest$files[[file]])) {
        stop(
          "Checksum failed for ", file,
          ". The model file may be missing, damaged, or modified.",
          call. = FALSE
        )
      }
    }
  }

  # Read model tables
  read_table <- function(file) {
    as.data.frame(data.table::fread(
      file.path(dir, file),
      sep = "\t",
      quote = "",
      na.strings = c("NA", "")
    ))
  }

  coefs <- read_table("coefficients.tsv.gz")
  panels <- read_table("panels.tsv.gz")
  genes <- read_table("genes.tsv.gz")

  # Extract model repeats and intercepts
  reps <- unique(coefs[["repeat"]])
  intercepts <- coefs[coefs$gene == "(Intercept)", ]

  intercept <- stats::setNames(
    intercepts$coef, intercepts[["repeat"]]
  )[reps]

  # Build the gene-by-model weight matrix
  # Unselected genes have a weight of zero
  weights <- coefs[coefs$gene != "(Intercept)", ]
  model_genes <- sort(unique(weights$gene))

  W <- matrix(
    0,
    nrow = length(model_genes),
    ncol = length(reps),
    dimnames = list(model_genes, reps)
  )

  W[cbind(
    match(weights$gene, model_genes),
    match(weights[["repeat"]], reps)
  )] <- weights$coef

  # Fraction of models selecting each gene
  sel_frac <- rowMeans(W != 0)

  # Return the model
  structure(
    list(
      version = manifest$model_version,
      manifest = manifest,
      intercept = intercept,
      W = W,
      sel_frac = sel_frac,
      panels = split(panels$gene, panels[["repeat"]])[reps],
      genes = genes,
      dir = dir
    ),
    class = "xtmb_model"
  )
}

# Display model information
#' @export
print.xtmb_model <- function(x, ...) {
  cat("xTMB model:", x$version, "\n")
  cat("  Number of models:", length(x$intercept), "\n")
  cat("  Number of genes:", nrow(x$W), "\n")
  cat("  Genes selected in at least 50% of models:",
      sum(x$sel_frac >= 0.5), "\n")
  cat("  Input scale:", x$manifest$input_scale, "\n")

  invisible(x)
}