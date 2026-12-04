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
#' @param features The `features` table of [xtmb_io_association()], a list of them,
#'   or paths to `IO_features.csv` files written by `pixi run predict`.
#' @param reference Feature compared with all others (default `"xTMB"`).
#' @param os_censor,pfs_censor,min_surv,min_resp As in [xtmb_io_association()].
#' @return A list of data frames: `ranking`, `head_to_head`, `correlation`,
#'   and `per_study` (the standardized per-study results behind `ranking`).
#' @export
xtmb_compare_studies <- function(features, reference = "xTMB",
                                  os_censor = 36, pfs_censor = 24,
                                  min_surv = 15, min_resp = 10) {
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

  list(ranking = ranking, head_to_head = h2h, correlation = cors,
       per_study = per_study)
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
