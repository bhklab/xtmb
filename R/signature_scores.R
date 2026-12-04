# Step 3: score immunotherapy signatures with the PredictioR package,
# so they can be tested next to xTMB in xtmb_io_association().

#' Compute PredictIO signature scores
#'
#' Scores immunotherapy gene signatures with PredictioR
#' (https://github.com/bhklab/PredictioR), so they can be tested next to xTMB
#' with [xtmb_io_association()]. Needs PredictioR (and GSVA for signatures scored with
#' GSVA or ssGSEA).
#'
#' Signatures are in PredictioR format: one `.rda` file per signature holding
#' a data frame `sig` (`signature_name`, `gene_name`, `weight`), and a table
#' giving each signature's scoring method. The curated signature set is
#' linked from the PredictioR README.
#'
#' @param expr Expression matrix, genes (symbols) x samples, as used by
#'   PredictIO (log2 TPM). An [xtmb_read_input()] object is also accepted.
#' @param sig_dir Folder with one `.rda` file per signature, each holding a
#'   data frame `sig`.
#' @param sig_info Path to `signature_information.csv` (columns `signature`,
#'   `method`).
#' @param sigs Optional signature names to score (default: all in `sig_dir`).
#' @param study Study name (passed to PredictioR).
#' @return Matrix of scores, one row per signature and one column per sample.
#'   Signatures that could not be scored are dropped.
#' @export
xtmb_signature_scores <- function(expr, sig_dir, sig_info, sigs = NULL,
                            study = "study") {
  if (!requireNamespace("PredictioR", quietly = TRUE)) {
    ui_abort(
      "Package {.pkg PredictioR} is required for signature scores.",
      hint = "Run {.code pixi run install-io}, or see docs/usage.md (Part 2. IO analysis)."
    )
  }

  if (inherits(expr, "xtmb_input")) expr <- expr$expr
  expr <- as.matrix(expr)

  # PredictIO scores signatures on log2 TPM
  scale <- detect_value_scale(expr)

  if (scale == "tpm") {
    ui_info("Signature scores: TPM values log2(TPM + 1)-transformed first.")
    expr <- log2(expr + 1)
  } else if (scale == "counts") {
    ui_abort(
      "Signature scores need TPM or log TPM, not raw counts.",
      hint = "Give TPM / log2(TPM + 1) expression to score signatures."
    )
  }

  if (!dir.exists(sig_dir)) ui_abort("Signature folder not found: {.file {sig_dir}}")
  if (!file.exists(sig_info)) ui_abort("Signature information not found: {.file {sig_info}}")

  info <- utils::read.csv(sig_info, check.names = FALSE)
  methods <- stats::setNames(
    as.character(info$method), trimws(as.character(info$signature))
  )

  files <- list.files(sig_dir, pattern = "\\.rda$", full.names = TRUE,
                      ignore.case = TRUE)
  names(files) <- sub("\\.rda$", "", basename(files), ignore.case = TRUE)

  if (!is.null(sigs)) files <- files[names(files) %in% sigs]
  if (!length(files)) ui_abort("No signature files found in {.file {sig_dir}}.")

  # Signatures scored with GSVA (PredictioR calls GSVA without a namespace)
  gsva_based <- methods[names(files)] %in% c("GSVA", "ssGSEA") |
    names(files) %in% c("IPRES_Hugo", "IPSOV_Shen", "PassON_Du", "PredictIO_Bareche")

  if (any(gsva_based)) {
    if (!requireNamespace("GSVA", quietly = TRUE)) {
      ui_warn("Package {.pkg GSVA} is not installed: {sum(gsva_based)} GSVA-based signature{?s} skipped.")
      files <- files[!gsva_based]
      if (!length(files)) ui_abort("No signatures left to score without GSVA.")
    } else {
      suppressPackageStartupMessages(attachNamespace_if_needed("GSVA"))
    }
  }

  specific <- c(
    "COX-IS_Bonavita" = "geneSigCOX_IS", "IPS_Charoentong" = "geneSigIPS",
    "PredictIO_Bareche" = "geneSigPredictIO", "IPRES_Hugo" = "geneSigIPRES",
    "PassON_Du" = "geneSigPassON", "IPSOV_Shen" = "geneSigIPSOV"
  )

  scores <- lapply(names(files), function(name) {
    env <- new.env()
    objs <- load(files[[name]], envir = env)
    sig <- env$sig

    # Fall back to the first data frame with gene names
    if (is.null(sig)) {
      for (o in objs) {
        if (is.data.frame(env[[o]]) && "gene_name" %in% names(env[[o]])) {
          sig <- env[[o]]
          break
        }
      }
    }

    if (is.null(sig)) return(rep(NA_real_, ncol(expr)))
    method <- methods[name]

    fun <- switch(
      as.character(method),
      "GSVA" = "geneSigGSVA",
      "Weighted Mean" = "geneSigMean",
      "ssGSEA" = "geneSigssGSEA",
      "Specific Algorithm" = specific[name],
      NA
    )

    if (is.na(fun)) return(rep(NA_real_, ncol(expr)))

    # PredictioR settings; only the arguments each function takes.
    # Expression as a data frame: PredictioR's class check fails on a matrix.
    f <- getExportedValue("PredictioR", fun)
    args <- list(
      dat.icb = as.data.frame(expr), sig = sig, sig.name = name,
      missing.perc = 0.5, const.int = 0.001, n.cutoff = 15, sig.perc = 0.8,
      study = study
    )
    args <- args[names(args) %in% names(formals(f))]

    s <- tryCatch(
      suppressMessages(suppressWarnings(do.call(f, args))),
      error = function(e) NA
    )

    if (is.matrix(s)) s <- s[1, ]
    s <- as.numeric(s)
    if (length(s) != ncol(expr)) s <- rep(NA_real_, ncol(expr))
    s
  })

  scores <- do.call(rbind, scores)
  dimnames(scores) <- list(names(files), colnames(expr))

  keep <- rowSums(is.finite(scores)) > 0
  ui_ok("Signature scores: {sum(keep)}/{length(keep)} signatures scored.")

  scores[keep, , drop = FALSE]
}


# Attach a package so functions that call it without a namespace work
#' @noRd
attachNamespace_if_needed <- function(pkg) {
  if (!paste0("package:", pkg) %in% search()) {
    attachNamespace(pkg)
  }
}
