# Association of xTMB with immunotherapy outcomes (OS, PFS, and response).
#
# Uses the same models and settings as PredictioR
# (https://github.com/bhklab/PredictioR):
# - geneSigSurvCont(): survival analysis
# - geneSigLogReg(): response analysis
#
# Results follow the PredictIO format to allow comparison of xTMB
# with other signatures.
#
# Output columns: Outcome, Gene, Study, Coef, SE, N, Pval,
# Cancer_type, Treatment, FDR.

#' Associate xTMB with immunotherapy outcomes
#'
#' Tests the association of xTMB with overall survival (OS),
#' progression-free survival (PFS), and response (R vs NR) in each study,
#' using the same models and settings as PredictIO.
#'
#' - OS / PFS: Cox regression on the score, with follow-up censored at
#'   `os_censor` / `pfs_censor` months. Requires at least `min_surv`
#'   samples with known event status.
#' - Response: Logistic regression with NR = 1 and R = 0. Requires
#'   at least `min_resp` samples, including at least 3 R and 3 NR.
#'
#' `Coef` is the log hazard ratio (OS, PFS) or log odds ratio of
#' non-response per 1 unit increase in the feature. xTMB and DNA TMB are
#' both ranked from 0 (lowest patient) to 1 (highest) within each study,
#' so their coefficients are on the same scale.
#'
#' Each combination of `cancer_type` and `treatment` is analysed as a
#' separate study, as in PredictIO. If a patient has multiple samples,
#' one is kept, prioritizing the pre-treatment sample
#' (`sample_timing` = "Pre", any capitalisation) when available.
#' Samples with `coverage_flag` = "FAIL" are left out of the xTMB tests,
#' since their score is not a reliable estimate; they still count for
#' DNA TMB and the signatures.
#'
#' @param scores Output of [xtmb_predict()], with sample sheet columns
#'   provided through `colData` or `clin`.
#' @param clin Optional sample sheet (file or data frame) with `sampleid`,
#'   `cancer_type`, `treatment`, and the outcome columns `response` and/or
#'   `recist`, `survival_time_os`, `event_occurred_os`, `survival_time_pfs`,
#'   `event_occurred_pfs`. Optional: `dna_tmb`, `patientid`, `sample_timing`.
#' @param study Cohort name. Each study is named
#'   `<cohort>__<cancer type>__<treatment>` in the `Study` column.
#' @param sig_scores Optional signature scores to test alongside xTMB:
#'   a matrix with one row per signature and one column per sample, such
#'   as the output of [xtmb_signature_scores()].
#' @param os_censor,pfs_censor Follow-up censoring times in months
#'   (PredictIO: 36 for OS and 24 for PFS).
#' @param min_surv Minimum samples with known OS / PFS event status
#'   (PredictIO: 15).
#' @param min_resp Minimum samples for response analysis (PredictIO: 10).
#' @param keep_fail Keep coverage-FAIL samples in the xTMB tests
#'   (default `FALSE`).
#' @param quiet Suppress progress messages.
#' @return A list containing:
#'   - `os`, `pfs`, `response`: Results in PredictIO format, with one
#'     row per feature and study.
#'   - `data`: Samples used in the analysis.
#'   - `features`: One row per sample, with study, outcomes, and all
#'     tested features. Input for [xtmb_compare_studies()].
#'
#'   If DNA TMB is only available for a subset of samples, xTMB is also
#'   tested on the same subset (`xTMB_DNA_samples`) for a direct comparison.
#' @examples
#' \dontrun{
#' res <- xtmb_predict("ICB_myStudy.rds")
#' io <- xtmb_io_association(res, study = "ICB_myStudy")
#' io$response
#' }
#' @export
xtmb_io_association <- function(scores, clin = NULL, study = "study", sig_scores = NULL,
                    os_censor = 36, pfs_censor = 24, min_surv = 15,
                    min_resp = 10, keep_fail = FALSE, quiet = FALSE) {
  old <- options(xtmb.quiet = isTRUE(quiet) || ui_quiet())
  on.exit(options(old))

  if (!all(c("sampleid", "xtmb_score") %in% names(scores))) {
    ui_abort("{.arg scores} must be the output of {.fn xtmb_predict}.")
  }

  d <- as.data.frame(scores)

  # Add the sample sheet if provided
  if (!is.null(clin)) {
    cl <- read_clin(clin)
    d <- d[, setdiff(names(d), setdiff(names(cl), "sampleid")), drop = FALSE]
    d <- merge(d, cl, by = "sampleid", all.x = TRUE, sort = FALSE)
  }

  d <- standard_clin_names(d)

  # Check outcome columns
  has_os <- all(c("survival_time_os", "event_occurred_os") %in% names(d))
  has_pfs <- all(c("survival_time_pfs", "event_occurred_pfs") %in% names(d))
  has_resp <- any(c("response", "recist") %in% names(d))

  if (!has_os && !has_pfs && !has_resp) {
    ui_abort(
      "No immunotherapy outcome columns found.",
      hint = paste(
        "Add {.field response} (R/NR) or {.field recist}, and/or",
        "{.field survival_time_os} + {.field event_occurred_os},",
        "{.field survival_time_pfs} + {.field event_occurred_pfs}."
      )
    )
  }

  for (col in c("cancer_type", "treatment")) {
    if (!col %in% names(d)) d[[col]] <- NA_character_
    d[[col]] <- as.character(d[[col]])
  }

  # Use R/NR if available; otherwise derive response from RECIST and PFS
  d$response <- io_response(d)

  # One sample per patient
  d <- one_sample_per_patient(d)

  # Coverage-FAIL scores are not reliable: leave them out of the xTMB tests
  x_score <- d$xtmb_score
  if (!keep_fail && "coverage_flag" %in% names(d)) {
    fail <- d$coverage_flag %in% "FAIL"
    if (any(fail)) {
      x_score[fail] <- NA
      ui_info("{sum(fail)} sample{?s} with coverage FAIL left out of the xTMB tests (use {.arg keep_fail} to keep them).")
    }
  }

  # Features to test
  features <- list(xTMB = stats::setNames(x_score, d$sampleid))

  if (!is.null(sig_scores)) {
    sig_scores <- as.matrix(sig_scores)
    common <- intersect(d$sampleid, colnames(sig_scores))

    if (length(common) < 5) {
      ui_warn("Fewer than 5 samples match the signature scores; signatures skipped.")
    } else {
      for (s in rownames(sig_scores)) {
        features[[s]] <- sig_scores[s, common]
      }
    }
  }

  # Analyse each cancer type x treatment as its own study, as PredictIO does
  groups <- unique(d[, c("cancer_type", "treatment")])
  multi <- nrow(groups) > 1

  if (multi) {
    ui_info("{nrow(groups)} cancer type {cli::symbol$times} treatment groups: each is analysed as its own study.")
  }

  out <- list(os = list(), pfs = list(), response = list(), features = list())

  for (i in seq_len(nrow(groups))) {
    ct <- groups$cancer_type[i]
    tr <- groups$treatment[i]
    g <- d[d$cancer_type %in% ct & d$treatment %in% tr, , drop = FALSE]
    # Study name as in PredictIO: <cohort>__<cancer type>__<treatment>
    name_or_unknown <- function(v) if (is.na(v) || !nzchar(v)) "unknown" else v
    label <- paste(study, name_or_unknown(ct), name_or_unknown(tr), sep = "__")

    feats <- lapply(features, function(f) unname(f[g$sampleid]))

    # xTMB ranked 0-1 within the study, the same scale as DNA TMB
    x_raw <- feats$xTMB
    feats$xTMB <- rank01(x_raw)

    # DNA TMB, ranked 0-1 within the study. A study holds one cancer type,
    # so this is the rank within cancer type that xTMB was trained to predict.
    if ("dna_tmb" %in% names(g)) {
      tmb <- suppressWarnings(as.numeric(as.character(g$dna_tmb)))
      ok <- is.finite(tmb)

      if (sum(ok) >= 5) {
        extra <- list(DNA_TMB = rank01(tmb))

        # If only some samples have DNA TMB, also test xTMB on those same
        # samples, for a fair xTMB vs DNA TMB comparison
        if (any(!ok & is.finite(feats$xTMB))) {
          x_dna <- x_raw
          x_dna[!ok] <- NA
          extra <- c(list(xTMB_DNA_samples = rank01(x_dna)), extra)
        }

        feats <- c(feats[1], extra, feats[-1])
      }
    }

    # Per-sample values, for comparing features across studies
    keep_cols <- intersect(
      c("sampleid", "patientid", "cancer_type", "treatment", "response",
        "survival_time_os", "event_occurred_os",
        "survival_time_pfs", "event_occurred_pfs"),
      names(g)
    )
    fv <- data.frame(Study = label, g[, keep_cols, drop = FALSE],
                     check.names = FALSE)
    fv <- cbind(fv, as.data.frame(feats, check.names = FALSE))
    out$features[[length(out$features) + 1]] <- fv

    for (f in names(feats)) {
      if (has_os) {
        out$os[[length(out$os) + 1]] <- io_surv(
          g, feats[[f]], "OS", os_censor, min_surv, label, f, ct, tr
        )
      }

      if (has_pfs) {
        out$pfs[[length(out$pfs) + 1]] <- io_surv(
          g, feats[[f]], "PFS", pfs_censor, min_surv, label, f, ct, tr
        )
      }

      if (has_resp) {
        out$response[[length(out$response) + 1]] <- io_logreg(
          g, feats[[f]], min_resp, label, f, ct, tr
        )
      }
    }
  }

  features_df <- bind_rows_fill(out$features)
  out$features <- NULL

  out <- lapply(out, function(rows) {
    if (!length(rows)) return(NULL)
    res <- do.call(rbind, rows)

    # FDR within each study, as in PredictIO
    res$FDR <- stats::ave(
      res$Pval, res$Study,
      FUN = function(p) stats::p.adjust(p, method = "BH")
    )

    rownames(res) <- NULL
    res
  })

  out$data <- d
  out$features <- features_df

  io_report(out)

  out
}


# Row-bind data frames whose columns differ, filling missing columns with NA
#' @noRd
bind_rows_fill <- function(dfs) {
  dfs <- Filter(Negate(is.null), dfs)
  if (!length(dfs)) return(NULL)

  cols <- unique(unlist(lapply(dfs, names)))
  dfs <- lapply(dfs, function(x) {
    for (c in setdiff(cols, names(x))) x[[c]] <- NA
    x[, cols, drop = FALSE]
  })

  res <- do.call(rbind, dfs)
  rownames(res) <- NULL
  res
}


# Models (copies of PredictioR)

# Cox model on a continuous feature, censored at time_censor months.
# Same as PredictioR::geneSigSurvCont() + survCont().
#' @noRd
io_surv <- function(d, x, outcome, time_censor, min_n, study, feature,
                    cancer_type, treatment) {
  status <- d[[paste0("event_occurred_", tolower(outcome))]]
  time <- d[[paste0("survival_time_", tolower(outcome))]]

  na_row <- io_row(outcome, feature, study)

  if (sum(!is.na(status)) < min_n || sum(is.finite(x)) < 2) {
    return(na_row)
  }

  data <- data.frame(
    status = suppressWarnings(as.numeric(as.character(status))),
    time = suppressWarnings(as.numeric(as.character(time))),
    variable = x
  )
  data <- data[!is.na(data$variable), , drop = FALSE]

  # Censor follow-up after time_censor months
  late <- !is.na(data$time) & data$time > time_censor
  data$time[late] <- time_censor
  data$status[late] <- 0

  fit <- tryCatch(
    survival::coxph(survival::Surv(time, status) ~ variable, data = data),
    error = function(e) NULL
  )

  if (is.null(fit)) return(na_row)

  cf <- summary(fit)$coefficients

  data.frame(
    Outcome = outcome,
    Gene = feature,
    Study = study,
    Coef = round(cf[1, "coef"], 3),
    SE = round(cf[1, "se(coef)"], 3),
    N = round(summary(fit)$n),
    Pval = cf[1, "Pr(>|z|)"],
    Cancer_type = cancer_type,
    Treatment = treatment
  )
}


# Logistic regression of non-response (NR = 1, R = 0) on a feature.
# Same as PredictioR::geneSigLogReg() (n0.cutoff = n1.cutoff = 3).
#' @noRd
io_logreg <- function(d, x, min_n, study, feature, cancer_type, treatment,
                      min_each = 3) {
  resp <- d$response
  na_row <- io_row("R vs NR", feature, study)

  if (length(resp) < min_n ||
      sum(resp == "NR", na.rm = TRUE) < min_each ||
      sum(resp == "R", na.rm = TRUE) < min_each ||
      sum(is.finite(x)) < 2) {
    return(na_row)
  }

  y <- ifelse(resp %in% "R", 0, ifelse(resp %in% "NR", 1, NA))

  fit <- tryCatch(
    suppressWarnings(stats::glm(y ~ x, family = stats::binomial(link = "logit"))),
    error = function(e) NULL
  )

  if (is.null(fit) || !"x" %in% rownames(summary(fit)$coefficients)) {
    return(na_row)
  }

  cf <- summary(fit)$coefficients

  data.frame(
    Outcome = "R vs NR",
    Gene = feature,
    Study = study,
    Coef = round(cf["x", "Estimate"], 3),
    SE = round(cf["x", "Std. Error"], 3),
    N = sum(!is.na(y) & is.finite(x)),
    Pval = cf["x", "Pr(>|z|)"],
    Cancer_type = cancer_type,
    Treatment = treatment
  )
}


# Empty result row (not enough samples), as PredictioR returns it
#' @noRd
io_row <- function(outcome, feature, study) {
  data.frame(
    Outcome = outcome, Gene = feature, Study = study,
    Coef = NA_real_, SE = NA_real_, N = NA_real_, Pval = NA_real_,
    Cancer_type = NA_character_, Treatment = NA_character_
  )
}


# Response and samples

# Binary response (R / NR). A given `response` is kept; where it is missing,
# it is derived from RECIST and PFS with the PredictIO rule: CR/PR -> R; PD -> NR; SD -> NR if progression within 6
# months, R if progression-free for at least 6 months; otherwise NA.
#' @noRd
io_response <- function(d) {
  n <- nrow(d)
  resp <- if ("response" %in% names(d)) as.character(d$response) else rep(NA, n)
  resp[!resp %in% c("R", "NR")] <- NA

  if (!"recist" %in% names(d)) return(resp)

  recist <- toupper(as.character(d$recist))
  t_pfs <- suppressWarnings(as.numeric(as.character(d[["survival_time_pfs"]] %||% rep(NA, n))))
  pfs <- suppressWarnings(as.numeric(as.character(d[["event_occurred_pfs"]] %||% rep(NA, n))))

  derived <- rep(NA_character_, n)
  derived[recist %in% c("CR", "PR")] <- "R"
  derived[recist %in% "PD"] <- "NR"

  sd <- recist %in% "SD" & !is.na(t_pfs)
  derived[sd & t_pfs <= 6 & pfs %in% 1] <- "NR"
  derived[sd & t_pfs >= 6 & pfs %in% 0] <- "R"

  fill <- is.na(resp) & !is.na(derived)

  if (any(fill)) {
    ui_info("Response derived from RECIST for {sum(fill)} sample{?s} (CR/PR {cli::symbol$arrow_right} R, PD {cli::symbol$arrow_right} NR, SD by 6-month PFS).")
  }

  resp[fill] <- derived[fill]
  resp
}


# Keep one sample per patient: the pre-treatment one if there is one
#' @noRd
one_sample_per_patient <- function(d) {
  pid_col <- patient_column(d)
  if (is.null(pid_col)) return(d)

  pid <- as.character(d[[pid_col]])
  dup <- !is.na(pid) & (duplicated(pid) | duplicated(pid, fromLast = TRUE))

  if (!any(dup)) return(d)

  pre <- if ("sample_timing" %in% names(d)) tolower(d$sample_timing) %in% "pre" else FALSE
  ord <- order(pid, !pre)
  keep <- ord[!duplicated(pid[ord]) | is.na(pid[ord])]
  keep <- sort(keep)

  ui_info("{length(unique(pid[dup]))} patient{?s} with several samples: kept one each (pre-treatment if available); {nrow(d) - length(keep)} sample{?s} dropped.")

  d[keep, , drop = FALSE]
}


# The column that identifies patients. Some cohorts store the sample ID in
# patientid; if another patient column groups samples, use that one instead.
#' @noRd
patient_column <- function(d) {
  others <- intersect(c("Patient.no.", "patient", "Patient", "patient_id", "subject_id"), names(d))
  groups <- function(col) {
    v <- as.character(d[[col]])
    any(duplicated(v[!is.na(v)]))
  }

  if ("patientid" %in% names(d) && groups("patientid")) return("patientid")

  for (col in others) {
    if (groups(col)) {
      ui_info("Patients identified by column {.field {col}} ({.field patientid} holds one ID per sample).")
      return(col)
    }
  }

  if ("patientid" %in% names(d)) "patientid" else NULL
}


# Rank values from 0 (lowest) to 1 (highest); NA stays NA
#' @noRd
rank01 <- function(x) {
  ok <- is.finite(x)
  r <- rep(NA_real_, length(x))
  if (sum(ok) >= 2) r[ok] <- (rank(x[ok]) - 1) / (sum(ok) - 1)
  r
}


# Print the xTMB rows
#' @noRd
io_report <- function(out) {
  for (o in c("os", "pfs", "response")) {
    res <- out[[o]]
    if (is.null(res)) next

    for (i in which(res$Gene == "xTMB")) {
      r <- res[i, ]
      name <- c(os = "OS", pfs = "PFS", response = "Response (NR vs R)")[[o]]
      what <- if (o == "response") "log OR" else "log HR"

      if (is.na(r$Coef)) {
        ui_info("{name} ({r$Study}): not enough samples or events")
      } else {
        ui_ok("{name} ({r$Study}): n = {r$N}, {what} = {r$Coef} (SE {r$SE}), p = {signif(r$Pval, 2)}")
      }
    }
  }
}
