# Read expression data, map gene IDs, and convert values to log2(TPM + 1).

# Read expression data from CSV or TSV files
#' @noRd
read_expression <- function(file) {
  if (!file.exists(file)) {
    stop("Input file not found: ", file, call. = FALSE)
  }

  dt <- data.table::fread(file, data.table = FALSE, check.names = FALSE)

  if (ncol(dt) < 2) {
    stop("Input must contain gene IDs and at least one sample.", call. = FALSE)
  }

  ids <- as.character(dt[[1]])
  mat <- as.matrix(dt[, -1, drop = FALSE])

  if (!is.numeric(mat)) {
    bad <- names(dt)[-1][!vapply(dt[, -1, drop = FALSE], is.numeric, logical(1))]

    stop(
      "Non-numeric sample columns: ",
      paste(utils::head(bad, 5), collapse = ", "),
      ". Expected genes as rows and samples as columns.",
      call. = FALSE
    )
  }

  rownames(mat) <- ids

  if (anyDuplicated(colnames(mat))) {
    stop("Duplicate sample IDs in input.", call. = FALSE)
  }

  mat
}

# Read a 10x folder into a sparse genes-by-cells matrix
#' @noRd
read_10x <- function(dir) {

  # Find compressed or uncompressed files
  find_file <- function(...) {
    for (name in c(...)) {
      for (ext in c("", ".gz")) {
        path <- file.path(dir, paste0(name, ext))

        if (file.exists(path)) return(path)
      }
    }

    stop("Missing ", paste(c(...), collapse = " / "), 
         " in ", dir, call. = FALSE)
  }

  mat <- Matrix::readMM(find_file("matrix.mtx"))

  features <- data.table::fread(
    find_file("features.tsv", "genes.tsv"),
    header = FALSE, data.table = FALSE
  )

  barcodes <- data.table::fread(
    find_file("barcodes.tsv"),
    header = FALSE, data.table = FALSE
  )[[1]]

  # Use Ensembl IDs from the first feature column
  rownames(mat) <- as.character(features[[1]])
  colnames(mat) <- as.character(barcodes)

  methods::as(mat, "CsparseMatrix")
}

# Estimate the expression scale from the input values
#' @noRd
detect_value_scale <- function(mat) {
  values <- as.numeric(mat[is.finite(mat)])

  if (!length(values)) {
    stop("Input has no finite values.", call. = FALSE)
  }

  # Negative values suggest log transformation with a small pseudocount
  if (min(values) < 0) {
    return("log2tpm_pseudo0.001")
  }

  is_integer <- all(abs(values - round(values)) < 1e-8)

  if (is_integer && max(values) > 100) {
    return("counts")
  }

  if (max(values) <= 30) {
    return("log2tpm")
  }

  "tpm"
}

# Convert supported expression scales to log2(TPM + 1)
#' @noRd
scale_converters <- function() {
  list(
    counts = function(mat, model) {
      to_log2tpm(counts_to_tpm(mat, model))
    },
    tpm = function(mat, model) {
      to_log2tpm(mat)
    },
    log2tpm = function(mat, model) {
      mat
    },
    ln_tpm = function(mat, model) {
      mat / log(2)
    },
    log2tpm_pseudo0.001 = function(mat, model) {
      log2(pmax(2^mat - 0.001, 0) + 1)
    }
  )
}

# Log-transform TPM values
#' @noRd
to_log2tpm <- function(tpm) {
  log2(tpm + 1)
}

# Convert raw counts to TPM using reference gene lengths
#' @noRd
counts_to_tpm <- function(counts, model) {
  lengths <- model$genes$bp_length[
    match(rownames(counts), model$genes$gene_name)
  ]

  # Keep genes with valid reference lengths
  keep <- !is.na(lengths) & lengths > 0

  if (sum(keep) < 0.5 * nrow(counts)) {
    warning(
      sprintf(
        "Only %d of %d genes have reference lengths. TPM is calculated using these genes.",
        sum(keep), nrow(counts)
      ),
      call. = FALSE
    )
  }

  rpk <- as.matrix(counts[keep, , drop = FALSE]) / lengths[keep]

  sweep(rpk, 2, colSums(rpk, na.rm = TRUE), "/") * 1e6
}

# Map gene IDs to the model's gene symbols
#' @noRd
map_gene_ids <- function(mat, model, linear = TRUE) {
  ids <- rownames(mat)

  if (is.null(ids)) {
    stop("Input has no gene IDs.", call. = FALSE)
  }

  # Detect Ensembl IDs and remove version suffixes
  is_ensembl <- mean(grepl("^ENSG[0-9]+", ids)) > 0.5

  if (is_ensembl) {
    ref <- sub("\\..*$", "", model$genes$gene_id)
    symbols <- model$genes$gene_name[
      match(sub("\\..*$", "", ids), ref)
    ]
    id_type <- "ensembl"
  } else {
    symbols <- ids
    id_type <- "symbol"
  }

  # Remove unmapped genes
  keep <- !is.na(symbols) & symbols != ""
  mat <- mat[keep, , drop = FALSE]
  symbols <- symbols[keep]

  n_duplicate <- sum(duplicated(symbols))

  # Handle duplicate gene symbols
  if (n_duplicate) {
    if (linear) {

      # Sum duplicate genes for counts and TPM
      groups <- Matrix::fac2sparse(
        factor(symbols, levels = unique(symbols))
      )

      mat <- groups %*% mat

      if (!methods::is(mat, "sparseMatrix")) {
        mat <- as.matrix(mat)
      }

      symbols <- rownames(groups)

    } else {

      # Keep the gene with the highest mean expression on log scales
      idx <- order(-rowMeans(as.matrix(mat), na.rm = TRUE))
      idx <- sort(idx[!duplicated(symbols[idx])])

      mat <- mat[idx, , drop = FALSE]
      symbols <- symbols[idx]
    }
  }

  rownames(mat) <- symbols

  list(
    mat = mat,
    id_type = id_type,
    n_unmapped = sum(!keep),
    n_duplicate = n_duplicate
  )
}