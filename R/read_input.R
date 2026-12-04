# Read expression data and sample metadata for xTMB prediction.

#' Read RNA-seq input for xTMB
#'
#' Reads and checks expression data and optional sample metadata.
#' This function is called automatically by xtmb_predict().
#'
#' @param input Expression data as a CSV/TSV file, RDS/RDA file,
#'   matrix, data frame, SummarizedExperiment, or MultiAssayExperiment.
#'   Genes should be rows and samples should be columns.
#' @param clin Optional sample sheet with a sampleid column
#'   column.
#'   Uses colData for SE/MAE input if not provided.
#' @param assay Assay name for SE/MAE input. Automatically selected
#'   when possible.
#' @param experiment Experiment name for MAE input.
#' @return An xtmb_input object containing expression data,
#'   sample metadata, and input information.
#' @examples
#' x <- xtmb_read_input(xtmb_example("expr"), clin = xtmb_example("clin"))
#' x
#' @export
xtmb_read_input <- function(input, clin = NULL, assay = NULL, experiment = NULL) {

  source <- list(
    file = if (is.character(input)) input else NA_character_,
    assay = assay,
    experiment = experiment
  )

  # Read input data
  obj <- if (is.character(input)) read_input_file(input) else input

  # Extract expression data
  if (inherits(obj, "MultiAssayExperiment")) {
    need_bioc("MultiAssayExperiment")
    res <- from_mae(obj, experiment, assay)
    source$format <- "MultiAssayExperiment"

  } else if (inherits(obj, "SummarizedExperiment")) {
    need_bioc("SummarizedExperiment")
    res <- from_se(obj, assay)
    source$format <- "SummarizedExperiment"

  } else if (is.matrix(obj) || is.data.frame(obj) ||
             methods::is(obj, "Matrix")) {
    res <- list(expr = as_numeric_matrix(obj), clin = NULL)
    source$format <- if (is.character(input)) "table" else "matrix"

  } else {
    ui_abort(
      "Unsupported input class: {.cls {class(obj)[1]}}.",
      hint = "Use a CSV/TSV file, SE/MAE object, or genes-by-samples matrix."
    )
  }

  source$assay <- res$assay %||% assay
  source$experiment <- res$experiment %||% experiment

  # Check expression data
  expr <- check_expr(res$expr)

  # Read sample metadata
  if (!is.null(clin)) {
    source$clin_file <- if (is.character(clin)) clin else NA_character_
    clin <- read_clin(clin)
  } else {
    clin <- res$clin
  }

  if (!is.null(clin)) {
    clin <- match_clin(clin, colnames(expr))
  }

  structure(
    list(expr = expr, clin = clin, source = source),
    class = "xtmb_input"
  )
}


# Display input information
#' @export
print.xtmb_input <- function(x, ...) {
  cat("xTMB input:", x$source$format, "\n")
  cat("  Number of genes:", format(nrow(x$expr), big.mark = ","), "\n")
  cat("  Number of samples:", ncol(x$expr), "\n")

  if (!is.null(x$clin)) {
    cat("  Sample metadata columns:", ncol(x$clin), "\n")
  }

  invisible(x)
}


# File readers

# Read expression files
#' @noRd
read_input_file <- function(path) {
  if (!file.exists(path)) {
    ui_abort(
      "Input file not found: {.file {path}}",
      hint = "Check the input file path."
    )
  }

  if (dir.exists(path)) {
    ui_abort(
      "{.file {path}} is a folder, not a file.",
      hint = "Provide a CSV, TSV, RDS, or RDA file."
    )
  }

  ext <- tolower(sub("\\.gz$", "", basename(path)))

  # Read RDS files
  if (grepl("\\.rds$", ext)) {
    return(suppressMessages(readRDS(path)))
  }

  # Read RDA or RData files
  if (grepl("\\.rda$|\\.rdata$", ext)) {
    env <- new.env()
    objects <- load(path, envir = env)

    supported <- Filter(function(name) {
      inherits(env[[name]], c(
        "SummarizedExperiment", "MultiAssayExperiment",
        "matrix", "data.frame"
      ))
    }, objects)

    if (!length(supported)) {
      ui_abort("No supported expression object found in {.file {path}}.")
    }

    if (length(supported) > 1) {
      ui_warn("Multiple objects found. Using {.val {supported[1]}}.")
    }

    return(env[[supported[1]]])
  }

  # Read expression tables
  if (grepl("\\.(csv|tsv|txt)$", ext)) {
    return(read_expression(path))
  }

  ui_abort(
    "Unsupported file type: {.file {basename(path)}}",
    hint = "Use CSV, TSV, RDS, or RDA files."
  )
}


# Check optional Bioconductor dependencies
#' @noRd
need_bioc <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    ui_abort(
      "Package {.pkg {pkg}} is required for this input.",
      hint = "Install it using BiocManager::install(), or provide a CSV/TSV file."
    )
  }
}


# Select an assay or experiment
#' @noRd
pick_assay <- function(available, assay, what = "assay") {
  if (!length(available)) {
    ui_abort("The object has no {what}s.")
  }

  # Use the requested assay
  if (!is.null(assay)) {
    if (!assay %in% available) {
      ui_abort(
        "No {what} named {.val {assay}}.",
        details = "Available: {.val {available}}",
        hint = "Select one of the available {what}s."
      )
    }

    return(assay)
  }

  if (length(available) == 1) {
    return(available)
  }

  # Prefer "expr", then TPM, then counts
  preferred <- intersect("expr", available)

  if (!length(preferred)) {
    preferred <- grep("tpm", available, ignore.case = TRUE, value = TRUE)
  }

  if (!length(preferred)) {
    preferred <- grep("count", available, ignore.case = TRUE, value = TRUE)
  }

  if (length(preferred)) {
    ui_info("Multiple {what}s found. Using {.val {preferred[1]}}.")
    return(preferred[1])
  }

  ui_abort(
    "Could not automatically select a {what}.",
    details = "Available: {.val {available}}",
    hint = "Specify the {what} to use."
  )
}


# Extract expression and metadata from SummarizedExperiment
#' @noRd
from_se <- function(se, assay = NULL) {
  available <- SummarizedExperiment::assayNames(se)

  if (is.null(available)) {
    available <- paste0(
      "assay", seq_along(SummarizedExperiment::assays(se))
    )
  }

  selected <- pick_assay(available, assay)

  mat <- SummarizedExperiment::assays(se)[[match(selected, available)]]
  mat <- as_numeric_matrix(mat)

  # Get gene IDs from rowData if needed
  if (is.null(rownames(mat)) ||
      all(grepl("^[0-9]+$", rownames(mat)))) {

    row_data <- as.data.frame(SummarizedExperiment::rowData(se))

    id_cols <- intersect(
      c("gene_name", "symbol", "gene_symbol", "gene_id"),
      names(row_data)
    )

    if (length(id_cols)) {
      rownames(mat) <- as.character(row_data[[id_cols[1]]])
    }
  }

  # Get sample metadata
  col_data <- as.data.frame(SummarizedExperiment::colData(se))
  clin <- NULL

  if (ncol(col_data)) {
    col_data <- standard_clin_names(col_data)

    if (!"sampleid" %in% names(col_data)) {
      col_data <- cbind(sampleid = colnames(mat), col_data)
    }

    col_data$sampleid <- as.character(col_data$sampleid)
    rownames(col_data) <- NULL
    clin <- col_data
  }

  list(expr = mat, clin = clin, assay = selected)
}


# Extract expression and metadata from MultiAssayExperiment
#' @noRd
from_mae <- function(mae, experiment = NULL, assay = NULL) {
  available <- names(MultiAssayExperiment::experiments(mae))
  selected <- pick_assay(available, experiment, what = "experiment")

  obj <- MultiAssayExperiment::experiments(mae)[[selected]]

  if (inherits(obj, "SummarizedExperiment")) {
    res <- from_se(obj, assay)
  } else {
    res <- list(expr = as_numeric_matrix(obj), clin = NULL)
  }

  # Match sample metadata using sampleMap
  col_data <- standard_clin_names(
    as.data.frame(MultiAssayExperiment::colData(mae))
  )

  if (ncol(col_data)) {
    sample_map <- as.data.frame(MultiAssayExperiment::sampleMap(mae))
    sample_map <- sample_map[sample_map$assay == selected, , drop = FALSE]

    primary <- sample_map$primary[
      match(colnames(res$expr), sample_map$colname)
    ]

    clin <- col_data[match(primary, rownames(col_data)), , drop = FALSE]
    clin$sampleid <- colnames(res$expr)

    clin <- clin[, c("sampleid", setdiff(names(clin), "sampleid")), drop = FALSE]
    rownames(clin) <- NULL

    res$clin <- clin
  }

  res$experiment <- selected

  res
}


# Input checks

# Convert expression data to a numeric matrix
#' @noRd
as_numeric_matrix <- function(x) {
  if (methods::is(x, "Matrix")) {
    x <- as.matrix(x)
  }

  if (is.data.frame(x)) {
    numeric_cols <- vapply(x, is.numeric, logical(1))

    if (!all(numeric_cols)) {
      ui_abort(
        "Expression data must be numeric.",
        details = "Non-numeric columns: {.val {utils::head(names(x)[!numeric_cols], 5)}}",
        hint = "Use genes as rows and samples as columns."
      )
    }

    x <- as.matrix(x)
  }

  storage.mode(x) <- "double"

  x
}


# Check expression data
#' @noRd
check_expr <- function(mat) {
  if (is.null(rownames(mat))) {
    ui_abort("Expression matrix has no gene IDs (row names).")
  }

  if (is.null(colnames(mat))) {
    ui_abort("Expression matrix has no sample IDs (column names).")
  }

  if (!ncol(mat)) {
    ui_abort("Expression matrix has no samples.")
  }

  # Check duplicate sample IDs
  duplicates <- unique(colnames(mat)[duplicated(colnames(mat))])

  if (length(duplicates)) {
    ui_abort(
      "Sample IDs must be unique.",
      details = "Duplicates: {.val {utils::head(duplicates, 5)}}"
    )
  }

  # Check missing and non-finite values
  finite <- is.finite(mat)

  if (!any(finite)) {
    ui_abort("Expression matrix has no finite values.")
  }

  missing_pct <- 100 * mean(!finite)

  if (missing_pct > 10) {
    ui_warn("{round(missing_pct, 1)}% of expression values are missing or non-finite.")
  }

  if (nrow(mat) < 1000) {
    ui_warn("Only {nrow(mat)} genes found. Provide all genes for better model coverage and accurate TPM conversion.")
  }

  mat
}


# Read and check sample metadata
#' @noRd
read_clin <- function(clin) {
  if (is.character(clin)) {
    if (!file.exists(clin)) {
      ui_abort("Sample sheet not found: {.file {clin}}")
    }

    clin <- data.table::fread(
      clin, data.table = FALSE, check.names = FALSE
    )
  }

  if (!is.data.frame(clin)) {
    ui_abort("Sample sheet must be a CSV/TSV file or data frame.")
  }

  names(clin) <- trimws(names(clin))
  clin <- standard_clin_names(clin)

  # Check the sample ID column
  if (!"sampleid" %in% names(clin)) {
    similar <- names(clin)[
      gsub("[^a-z]", "", tolower(names(clin))) %in%
        c("sampleid", "sample", "id")
    ]

    ui_abort(
      "Sample sheet must contain a {.field sampleid} column.",
      details = if (length(similar)) {
        "Found {.val {similar}}. Rename it to {.field sampleid}."
      } else NULL,
      hint = "See the template: {.file {xtmb_example('template')}}"
    )
  }

  clin$sampleid <- as.character(clin$sampleid)

  # Check duplicate sample IDs
  duplicates <- unique(clin$sampleid[duplicated(clin$sampleid)])

  if (length(duplicates)) {
    ui_abort(
      "Sample IDs must be unique in the sample sheet.",
      details = "Duplicates: {.val {utils::head(duplicates, 5)}}"
    )
  }

  clin
}


# Match metadata to expression samples
#' @noRd
match_clin <- function(clin, samples) {
  missing <- setdiff(samples, clin$sampleid)

  if (length(missing) == length(samples)) {
    ui_abort(
      "No sample IDs match between expression data and the sample sheet.",
      details = c(
        "Expression: {.val {utils::head(samples, 3)}}",
        "Sample sheet: {.val {utils::head(clin$sampleid, 3)}}"
      ),
      hint = "Make expression column names and {.field sampleid} identical."
    )
  }

  if (length(missing)) {
    ui_abort(
      "Some expression samples are missing from the sample sheet.",
      details = "Missing: {.val {utils::head(missing, 5)}}",
      hint = "Check that all expression samples have matching sample IDs."
    )
  }

  extra <- setdiff(clin$sampleid, samples)

  if (length(extra)) {
    ui_info("Ignoring {length(extra)} sample-sheet rows without expression data.")
  }

  clin[match(samples, clin$sampleid), , drop = FALSE]
}


# Rename other common column names to the standard ones. Names follow
# https://github.com/bhklab/mar40-data-harmonization. The others are the
# names used in PredictIO / ORCESTRA ICB data; the first match wins.
#' @noRd
standard_clin_names <- function(clin) {
  aliases <- c(
    sample_id = "sampleid",
    TMB_perMb = "dna_tmb", tmb.ch1 = "dna_tmb", TMB = "dna_tmb",
    treatment_timepoint = "sample_timing"
  )

  has_values <- function(v) any(!is.na(v) & nzchar(trimws(as.character(v))))

  for (old in names(aliases)) {
    new <- aliases[[old]]

    # Skip a column with no values, so the next name can be used
    if (old %in% names(clin) && !new %in% names(clin) && has_values(clin[[old]])) {
      names(clin)[names(clin) == old] <- new
    }
  }

  clin
}


# Use a default value when an object is NULL
#' @noRd
`%||%` <- function(a, b) {
  if (is.null(a)) b else a
}