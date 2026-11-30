# Convert single-cell counts to pseudobulk for xTMB prediction.
# Cells are grouped by sample using the provided cell map.

#' Single-cell counts to pseudobulk
#'
#' Sums raw counts across cells within each sample. The resulting
#' pseudobulk matrix can be used for xTMB prediction.
#'
#' @param counts Sparse or dense matrix of raw counts (genes x cells).
#' @param cell_map Data frame with cell and sample columns.
#' @param min_cells Minimum number of cells per sample. Default is 20.
#' @return A genes-by-samples count matrix with the number of cells
#'   per sample stored in the n_cells attribute.
#' @export
xtmb_pseudobulk <- function(counts, cell_map, min_cells = 20) {

  # Check the cell map
  if (!all(c("cell", "sample") %in% names(cell_map))) {
    stop("Cell map must contain 'cell' and 'sample' columns.", call. = FALSE)
  }

  # Keep cells found in the count matrix
  cell_map <- cell_map[cell_map$cell %in% colnames(counts), , drop = FALSE]

  if (!nrow(cell_map)) {
    stop("No cell IDs match the count matrix.", call. = FALSE)
  }

  if (anyDuplicated(cell_map$cell)) {
    stop("Duplicate cell IDs in the cell map.", call. = FALSE)
  }

  # Remove samples with too few cells
  n_cells <- table(cell_map$sample)
  small <- names(n_cells)[n_cells < min_cells]

  if (length(small)) {
    warning(
      sprintf(
        "Removing %d sample(s) with fewer than %d cells: %s",
        length(small), min_cells,
        paste(utils::head(small, 10), collapse = ", ")
      ),
      call. = FALSE
    )

    cell_map <- cell_map[!cell_map$sample %in% small, , drop = FALSE]
  }

  if (!nrow(cell_map)) {
    stop("No samples have enough cells.", call. = FALSE)
  }

  # Sum raw counts by sample
  groups <- Matrix::fac2sparse(factor(cell_map$sample))
  pb <- counts[, cell_map$cell, drop = FALSE] %*% Matrix::t(groups)
  pb <- as.matrix(pb)

  # Store the number of cells per sample
  n_cells <- table(factor(cell_map$sample))
  attr(pb, "n_cells") <- as.integer(n_cells[colnames(pb)])

  pb
}