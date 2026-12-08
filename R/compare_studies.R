# Compare xTMB with DNA TMB and the PredictIO signatures across studies:
# ranking, head-to-head (does xTMB add information?), and correlation.

#' Compare xTMB with DNA TMB and other signatures across studies
#'
#' Takes the per-sample features of one or more [xtmb_io_association()] runs and builds
#' three tables:
#'
#' - `ranking`: each feature's association with OS, PFS and response,
#'   pooled across studies (random-effects meta-analysis), ranked by p-value.
#' - `head_to_head`: xTMB and one other feature in the same model, per study
#'   and pooled. If xTMB stays significant, it adds information the other
#'   feature does not have.
#' - `correlation`: Spearman correlation of xTMB with each feature, per study.
#' - `combination` (needs `sig_info`): does adding xTMB to a signature improve
#'   response prediction? See Combination below.
#'
#' Every feature is z-scored within each study first, so `Coef` is the log
#' hazard ratio (OS, PFS) or log odds ratio of non-response (R vs NR) per
#' 1 standard deviation, comparable across features. Models, censoring and
#' minimum sample sizes are the same as in [xtmb_io_association()] (PredictIO settings).
#' Response also gets a scale-free AUC: the probability that a responder has
#' a higher value than a non-responder (0.5 = no information).
#'
#' Studies are pooled with a DerSimonian-Laird random-effects model. With
#' one study, the pooled value is that study's value.
#'
#' @section Combination:
#' For each study and signature, three scores are compared for response
#' (R vs NR) on the same patients: the signature alone, xTMB alone, and their
#' combination, defined as the sum of the two within-study z-scores (equal
#' weights). Signatures are oriented by their published direction
#' (`association` in `sig_info`): resistance signatures are negated, so that
#' for every score a higher value means response. Nothing is fitted, so the
#' AUCs carry no in-sample optimism. A paired DeLong test compares the
#' combination with the signature alone. This is the analysis of the xTMB
#' development project (tmb-predictor).
#'
#' @param features The `features` table of [xtmb_io_association()], a list of them,
#'   or paths to `IO_features.csv` files written by `pixi run predict`.
#' @param reference Feature compared with all others (default `"xTMB"`).
#' @param os_censor,pfs_censor,min_surv,min_resp As in [xtmb_io_association()].
#' @param sig_info Optional: path to `signature_information.csv`, or a data
#'   frame with columns `signature` and `association` (`sensitive` or
#'   `resistance`). Needed for the combination tables.
#' @return A list of data frames: `ranking`, `head_to_head`, `correlation`,
#'   `per_study` (the standardized per-study results behind `ranking`) and,
#'   with `sig_info`, `combination` (per study and signature),
#'   `combination_by_study` and `combination_by_signature`.
#' @export
xtmb_compare_studies <- function(features, reference = "xTMB",
                                  os_censor = 36, pfs_censor = 24,
                                  min_surv = 15, min_resp = 10,
                                  sig_info = NULL) {
  d <- io_read_features(features)

  base_cols <- c("Study", "sampleid", "patientid", "cancer_type", "treatment",
                 "response", "survival_time_os", "event_occurred_os",
                 "survival_time_pfs", "event_occurred_pfs")
  feats <- setdiff(names(d), base_cols)
  feats <- feats[vapply(d[feats], function(x) any(is.finite(as.numeric(x))), logical(1))]

  if (!reference %in% feats) {
    ui_abort("Feature {.val {reference}} not found in the features table.")
  }

  feats <- c(reference, setdiff(feats, reference))
  has <- function(cols) all(cols %in% names(d))
  outcomes <- c(
    OS = has(c("survival_time_os", "event_occurred_os")),
    PFS = has(c("survival_time_pfs", "event_occurred_pfs")),
    Response = has("response")
  )
  outcomes <- names(outcomes)[outcomes]

  per_study <- list()
  h2h <- list()
  cors <- list()

  for (s in unique(d$Study)) {
    g <- d[d$Study == s, , drop = FALSE]
    ct <- g$cancer_type[1]
    tr <- g$treatment[1]
    z <- lapply(g[feats], function(x) as.numeric(scale(as.numeric(x))))

    for (o in outcomes) {
      for (f in feats) {
        r <- io_fit_std(g, list(z[[f]]), o, os_censor, pfs_censor,
                        min_surv, min_resp)
        auc <- if (o == "Response") io_auc(g$response, z[[f]]) else NA_real_

        per_study[[length(per_study) + 1]] <- data.frame(
          Outcome = o, Feature = f, Study = s, Cancer_type = ct,
          Treatment = tr, N = r$N[1], Coef = r$Coef[1], SE = r$SE[1],
          Pval = r$Pval[1], AUC = round(auc, 3)
        )

        # xTMB + the other feature in one model
        if (f != reference) {
          r2 <- io_fit_std(g, list(z[[reference]], z[[f]]), o, os_censor,
                           pfs_censor, min_surv, min_resp)

          h2h[[length(h2h) + 1]] <- data.frame(
            Outcome = o, Other = f, Study = s, N = r2$N[1],
            Ref_Coef = r2$Coef[1], Ref_SE = r2$SE[1], Ref_Pval = r2$Pval[1],
            Other_Coef = r2$Coef[2], Other_SE = r2$SE[2],
            Other_Pval = r2$Pval[2]
          )
        }
      }
    }

    for (f in setdiff(feats, reference)) {
      x <- z[[reference]]
      y <- z[[f]]
      ok <- is.finite(x) & is.finite(y)

      ct_res <- if (sum(ok) >= 5) {
        suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman"))
      } else NULL

      cors[[length(cors) + 1]] <- data.frame(
        Feature = f, Study = s, N = sum(ok),
        Spearman_rho = if (is.null(ct_res)) NA_real_ else unname(ct_res$estimate),
        Pval = if (is.null(ct_res)) NA_real_ else ct_res$p.value
      )
    }
  }

  per_study <- do.call(rbind, per_study)
  h2h <- do.call(rbind, h2h)
  cors <- do.call(rbind, cors)

  # Table 1: ranking (pooled across studies)
  ranking <- do.call(rbind, lapply(split(per_study, list(per_study$Outcome, per_study$Feature), drop = TRUE), function(x) {
    m <- meta_dl(x$Coef, x$SE)
    data.frame(
      Outcome = x$Outcome[1], Feature = x$Feature[1],
      n_studies = m$k, N = sum(x$N[is.finite(x$Coef)]),
      Coef = round(m$coef, 3), SE = round(m$se, 3),
      CI_lower = round(m$lower, 3), CI_upper = round(m$upper, 3),
      Pval = m$pval, I2 = round(m$i2, 3),
      AUC_median = if (all(is.na(x$AUC))) NA_real_ else round(stats::median(x$AUC, na.rm = TRUE), 3)
    )
  }))
  ranking <- do.call(rbind, lapply(split(ranking, ranking$Outcome), function(x) {
    x$FDR <- stats::p.adjust(x$Pval, method = "BH")
    x <- x[order(x$Pval, na.last = TRUE), , drop = FALSE]
    x$Rank <- ifelse(is.na(x$Pval), NA, seq_len(nrow(x)))
    x
  }))
  ranking <- ranking[order(match(ranking$Outcome, outcomes), ranking$Rank), ]
  rownames(ranking) <- NULL

  # Table 2: head-to-head, per study + pooled
  pooled <- do.call(rbind, lapply(split(h2h, list(h2h$Outcome, h2h$Other), drop = TRUE), function(x) {
    a <- meta_dl(x$Ref_Coef, x$Ref_SE)
    b <- meta_dl(x$Other_Coef, x$Other_SE)
    data.frame(
      Outcome = x$Outcome[1], Other = x$Other[1], Study = "Pooled",
      N = sum(x$N, na.rm = TRUE), Ref_Coef = round(a$coef, 3), Ref_SE = round(a$se, 3),
      Ref_Pval = a$pval, Other_Coef = round(b$coef, 3), Other_SE = round(b$se, 3),
      Other_Pval = b$pval
    )
  }))
  h2h <- rbind(h2h, pooled)
  h2h <- h2h[order(match(h2h$Outcome, outcomes), h2h$Other, h2h$Study == "Pooled"), ]
  names(h2h) <- sub("^Ref_", paste0(reference, "_"), names(h2h))
  rownames(h2h) <- NULL

  # Table 3: correlation, per study + median
  med <- do.call(rbind, lapply(split(cors, cors$Feature), function(x) {
    data.frame(Feature = x$Feature[1], Study = "Median of studies",
               N = sum(x$N), Spearman_rho = stats::median(x$Spearman_rho, na.rm = TRUE),
               Pval = NA_real_)
  }))
  cors <- rbind(cors, med)
  cors <- cors[order(cors$Feature, cors$Study == "Median of studies"), ]
  rownames(cors) <- NULL

  out <- list(ranking = ranking, head_to_head = h2h, correlation = cors,
              per_study = per_study)
  if (!is.null(sig_info) && "Response" %in% outcomes) {
    out <- c(out, io_combination(d, reference, sig_info, min_resp))
  }
  out
}


# Combination: signature alone vs signature + xTMB, for response
#' @noRd
io_combination <- function(d, reference, sig_info, min_resp) {
  if (is.character(sig_info)) {
    if (!file.exists(sig_info)) {
      ui_abort("Signature information not found: {.file {sig_info}}")
    }
    sig_info <- utils::read.csv(sig_info, check.names = FALSE)
  }
  if (!all(c("signature", "association") %in% names(sig_info))) {
    ui_abort("{.arg sig_info} needs the columns {.field signature} and {.field association}.")
  }
  direction <- stats::setNames(
    ifelse(tolower(sig_info$association) == "resistance", -1, 1),
    sig_info$signature
  )
  sigs <- intersect(names(direction), names(d))

  rows <- list()
  for (s in unique(d$Study)) {
    g <- d[d$Study == s, , drop = FALSE]
    x <- as.numeric(g[[reference]])

    for (sig in sigs) {
      v <- as.numeric(g[[sig]])
      ok <- g$response %in% c("R", "NR") & is.finite(x) & is.finite(v)
      resp <- g$response[ok]
      n_r <- sum(resp == "R")
      n_nr <- sum(resp == "NR")
      if (sum(ok) < min_resp || n_r < 3 || n_nr < 3 ||
          stats::sd(v[ok]) == 0 || stats::sd(x[ok]) == 0) {
        next
      }

      z_sig <- as.numeric(scale(v[ok])) * direction[[sig]]
      z_x <- as.numeric(scale(x[ok]))
      auc_sig <- io_auc(resp, z_sig)
      auc_comb <- io_auc(resp, z_sig + z_x)

      rows[[length(rows) + 1]] <- data.frame(
        Study = s, Cancer_type = g$cancer_type[1], Treatment = g$treatment[1],
        Signature = sig,
        Direction = if (direction[[sig]] < 0) "resistance" else "sensitive",
        N = sum(ok), N_R = n_r, N_NR = n_nr,
        AUC_xTMB = io_auc(resp, z_x), AUC_signature = auc_sig,
        AUC_combined = auc_comb, AUC_gain = auc_comb - auc_sig,
        DeLong_Pval = io_delong(resp, z_sig + z_x, z_sig)
      )
    }
  }

  if (!length(rows)) {
    return(list(combination = NULL, combination_by_study = NULL,
                combination_by_signature = NULL))
  }
  comb <- do.call(rbind, rows)
  names(comb) <- sub("xTMB", reference, names(comb), fixed = TRUE)
  auc_ref <- paste0("AUC_", reference)

  sig_up <- function(x) mean(x$DeLong_Pval < 0.05 & x$AUC_gain > 0, na.rm = TRUE)
  sig_down <- function(x) mean(x$DeLong_Pval < 0.05 & x$AUC_gain < 0, na.rm = TRUE)

  by_study <- do.call(rbind, lapply(split(comb, comb$Study), function(x) {
    data.frame(
      Study = x$Study[1], Cancer_type = x$Cancer_type[1],
      Treatment = x$Treatment[1], N = x$N[1],
      n_signatures = nrow(x),
      AUC_ref = x[[auc_ref]][1],
      Rank_ref = 1 + sum(x$AUC_signature > x[[auc_ref]][1], na.rm = TRUE),
      Median_gain = stats::median(x$AUC_gain, na.rm = TRUE),
      Frac_improved = mean(x$AUC_gain > 0, na.rm = TRUE),
      Frac_sig_improved = sig_up(x), Frac_sig_worse = sig_down(x)
    )
  }))
  names(by_study) <- sub("_ref$", paste0("_", reference), names(by_study))

  by_sig <- do.call(rbind, lapply(split(comb, comb$Signature), function(x) {
    q <- stats::quantile(x$AUC_gain, c(0.25, 0.75), na.rm = TRUE, names = FALSE)
    data.frame(
      Signature = x$Signature[1], Direction = x$Direction[1],
      n_studies = nrow(x),
      Median_gain = stats::median(x$AUC_gain, na.rm = TRUE),
      Gain_Q1 = q[1], Gain_Q3 = q[2],
      Frac_improved = mean(x$AUC_gain > 0, na.rm = TRUE),
      Frac_sig_improved = sig_up(x), Frac_sig_worse = sig_down(x)
    )
  }))
  by_sig <- by_sig[order(-by_sig$Median_gain), , drop = FALSE]

  for (nm in c("comb", "by_study", "by_sig")) {
    x <- get(nm)
    num <- vapply(x, is.numeric, logical(1)) &
      !grepl("^(N|N_R|N_NR|n_signatures|n_studies|Rank_.*)$", names(x)) &
      !grepl("Pval$", names(x))
    x[num] <- lapply(x[num], round, 3)
    rownames(x) <- NULL
    assign(nm, x)
  }
  list(combination = comb, combination_by_study = by_study,
       combination_by_signature = by_sig)
}


# Paired DeLong test: are the AUCs of two scores on the same patients equal?
# (DeLong et al. 1988, Biometrics 44:837-845). Returns the two-sided p-value.
#' @noRd
io_delong <- function(response, s1, s2) {
  pos <- response %in% "R"
  neg <- response %in% "NR"
  if (sum(pos) < 2 || sum(neg) < 2) return(NA_real_)

  components <- function(s) {
    psi <- outer(s[pos], s[neg], function(a, b) (a > b) + 0.5 * (a == b))
    list(v10 = rowMeans(psi), v01 = colMeans(psi), auc = mean(psi))
  }
  a <- components(s1)
  b <- components(s2)

  s10 <- stats::cov(cbind(a$v10, b$v10))
  s01 <- stats::cov(cbind(a$v01, b$v01))
  s <- s10 / sum(pos) + s01 / sum(neg)
  v <- s[1, 1] + s[2, 2] - 2 * s[1, 2]
  if (!is.finite(v) || v <= 0) return(NA_real_)

  2 * stats::pnorm(-abs(a$auc - b$auc) / sqrt(v))
}


# Read features: a data frame, a list of them, or CSV paths
#' @noRd
io_read_features <- function(features) {
  if (is.character(features)) {
    missing <- features[!file.exists(features)]
    if (length(missing)) ui_abort("Features file not found: {.file {missing}}")
    features <- lapply(features, function(f) {
      data.table::fread(f, data.table = FALSE, check.names = FALSE)
    })
  }

  if (is.data.frame(features)) features <- list(features)

  d <- bind_rows_fill(features)

  if (is.null(d) || !"Study" %in% names(d)) {
    ui_abort("{.arg features} must be the {.field features} table of {.fn xtmb_io_association}.")
  }

  d$Study <- as.character(d$Study)
  d
}


# Cox / logistic model on one or more standardized features. Same censoring
# and minimum sizes as xtmb_io_association(); returns one row per feature.
#' @noRd
io_fit_std <- function(g, xs, outcome, os_censor, pfs_censor, min_surv,
                       min_resp) {
  k <- length(xs)
  empty <- data.frame(N = rep(NA_real_, k), Coef = NA_real_, SE = NA_real_,
                      Pval = NA_real_)
  X <- as.data.frame(stats::setNames(xs, paste0("x", seq_len(k))))
  ok <- stats::complete.cases(X)

  if (sum(ok) < 3) return(empty)

  fit <- tryCatch({
    if (outcome == "Response") {
      resp <- g$response
      if (length(resp) < min_resp || sum(resp == "NR", na.rm = TRUE) < 3 ||
          sum(resp == "R", na.rm = TRUE) < 3) return(empty)

      y <- ifelse(resp %in% "R", 0, ifelse(resp %in% "NR", 1, NA))
      m <- suppressWarnings(stats::glm(y ~ ., data = cbind(y = y, X),
                                       family = stats::binomial()))
      cf <- summary(m)$coefficients
      n <- sum(!is.na(y) & ok)
      list(cf = cf[-1, c(1, 2, 4), drop = FALSE], n = n)
    } else {
      o <- tolower(outcome)
      cut <- if (outcome == "OS") os_censor else pfs_censor
      status <- suppressWarnings(as.numeric(as.character(g[[paste0("event_occurred_", o)]])))
      time <- suppressWarnings(as.numeric(as.character(g[[paste0("survival_time_", o)]])))
      if (sum(!is.na(status)) < min_surv) return(empty)

      late <- !is.na(time) & time > cut
      time[late] <- cut
      status[late] <- 0

      m <- survival::coxph(survival::Surv(time, status) ~ .,
                           data = cbind(time = time, status = status, X))
      cf <- summary(m)$coefficients
      list(cf = cf[, c(1, 3, 5), drop = FALSE], n = m$n)
    }
  }, error = function(e) NULL)

  if (is.null(fit) || is.data.frame(fit)) return(if (is.data.frame(fit)) fit else empty)
  if (nrow(fit$cf) != k) return(empty)

  data.frame(N = fit$n, Coef = round(fit$cf[, 1], 3), SE = round(fit$cf[, 2], 3),
             Pval = fit$cf[, 3])
}


# AUC of a feature for response: P(responder > non-responder)
#' @noRd
io_auc <- function(response, x) {
  r <- x[response %in% "R" & is.finite(x)]
  nr <- x[response %in% "NR" & is.finite(x)]
  if (length(r) < 3 || length(nr) < 3) return(NA_real_)

  ranks <- rank(c(r, nr))
  (sum(ranks[seq_along(r)]) - length(r) * (length(r) + 1) / 2) /
    (length(r) * length(nr))
}


# DerSimonian-Laird random-effects meta-analysis
#' @noRd
meta_dl <- function(coef, se) {
  ok <- is.finite(coef) & is.finite(se) & se > 0
  y <- coef[ok]
  s <- se[ok]
  k <- length(y)

  if (k == 0) {
    return(list(k = 0, coef = NA_real_, se = NA_real_, lower = NA_real_,
                upper = NA_real_, pval = NA_real_, i2 = NA_real_))
  }

  w <- 1 / s^2
  fixed <- sum(w * y) / sum(w)
  q <- sum(w * (y - fixed)^2)
  tau2 <- if (k > 1) max(0, (q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  ws <- 1 / (s^2 + tau2)
  est <- sum(ws * y) / sum(ws)
  se_est <- sqrt(1 / sum(ws))

  list(
    k = k, coef = est, se = se_est,
    lower = est - 1.96 * se_est, upper = est + 1.96 * se_est,
    pval = 2 * stats::pnorm(-abs(est / se_est)),
    i2 = if (k > 1 && q > 0) max(0, (q - (k - 1)) / q) else NA_real_
  )
}
