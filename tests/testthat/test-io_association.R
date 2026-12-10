options(xtmb.quiet = TRUE)

# A small made-up cohort: 40 patients, one cancer type and treatment
make_io <- function(n = 40, seed = 1) {
  set.seed(seed)
  score <- runif(n)
  data.frame(
    sampleid = sprintf("S%02d", seq_len(n)),
    xtmb_score = score,
    cancer_type = "Melanoma",
    treatment = "PD-1/PD-L1",
    response = ifelse(runif(n) < plogis(2 * score - 1), "R", "NR"),
    survival_time_os = rexp(n, 1 / 30),
    event_occurred_os = rbinom(n, 1, 0.6),
    survival_time_pfs = rexp(n, 1 / 10),
    event_occurred_pfs = rbinom(n, 1, 0.7),
    dna_tmb = rexp(n, 1 / 8)
  )
}

test_that("OS / PFS match a Cox model with PredictIO censoring", {
  d <- make_io()
  io <- xtmb_io_association(d, study = "toy")

  for (o in c("os", "pfs")) {
    cut <- c(os = 36, pfs = 24)[[o]]
    time <- d[[paste0("survival_time_", o)]]
    status <- d[[paste0("event_occurred_", o)]]
    status[time > cut] <- 0
    time[time > cut] <- cut
    fit <- survival::coxph(survival::Surv(time, status) ~ rank01(d$xtmb_score))

    r <- io[[o]][io[[o]]$Gene == "xTMB", ]
    expect_equal(r$Coef, round(unname(coef(fit)), 3))
    expect_equal(r$N, 40)
  }
})

test_that("response: NR = 1 in a logistic model; DNA TMB is ranked 0-1", {
  d <- make_io()
  io <- xtmb_io_association(d, study = "toy")

  y <- as.numeric(d$response == "NR")
  fit <- glm(y ~ rank01(d$xtmb_score), family = binomial)
  r <- io$response[io$response$Gene == "xTMB", ]
  expect_equal(r$Coef, round(unname(coef(fit)[2]), 3))
  expect_equal(r$Outcome, "R vs NR")

  expect_setequal(io$os$Gene, c("xTMB", "DNA_TMB"))
  expect_equal(range(io$data$dna_tmb), range(d$dna_tmb))
  expect_named(io$os, c("Outcome", "Gene", "Study", "Coef", "SE", "N", "Pval",
                        "Cancer_type", "Treatment", "FDR"))
})

test_that("too few samples gives NA rows, as in PredictIO", {
  d <- make_io(n = 12)
  io <- xtmb_io_association(d, study = "toy")
  expect_true(all(is.na(io$os$Coef)))
  expect_false(all(is.na(io$response$Coef)))   # 12 >= 10 samples
})

test_that("response is derived from RECIST and PFS where missing", {
  d <- data.frame(
    recist = c("CR", "PR", "PD", "SD", "SD", "SD", NA),
    survival_time_pfs = c(1, 1, 1, 3, 9, 9, 2),
    event_occurred_pfs = c(1, 1, 1, 1, 0, 1, 1)
  )
  expect_equal(io_response(d), c("R", "R", "NR", "NR", "R", NA, NA))

  d$response <- c("NR", NA, NA, NA, NA, NA, NA)   # a given response is kept
  expect_equal(io_response(d)[1], "NR")
})

test_that("one sample per patient, pre-treatment preferred", {
  d <- data.frame(sampleid = c("a", "b", "c", "d"),
                  patientid = c("P1", "P1", "P2", NA),
                  sample_timing = c("On", "Pre", "Pre", "Pre"))
  expect_equal(one_sample_per_patient(d)$sampleid, c("b", "c", "d"))
})

test_that("signature scores are tested next to xTMB", {
  d <- make_io()
  sig <- rbind(SigA = rnorm(40), SigB = rank01(d$xtmb_score))
  colnames(sig) <- d$sampleid
  io <- xtmb_io_association(d, study = "toy", sig_scores = sig)
  expect_setequal(io$os$Gene, c("xTMB", "DNA_TMB", "SigA", "SigB"))
  expect_equal(io$os$Coef[io$os$Gene == "SigB"], io$os$Coef[io$os$Gene == "xTMB"])
})

test_that("no outcome columns gives a clear error", {
  d <- make_io()[, c("sampleid", "xtmb_score", "cancer_type")]
  expect_error(xtmb_io_association(d), "outcome")
})

test_that("results match PredictioR", {
  skip_if_not_installed("PredictioR")
  suppressPackageStartupMessages(library(survival))
  d <- make_io()
  io <- xtmb_io_association(d, study = "toy")
  x <- stats::setNames(rank01(d$xtmb_score), d$sampleid)

  os <- PredictioR::geneSigSurvCont(
    dat.icb = data.frame(matrix(0, 1, 40)), clin = d, geneSig = x, time.censor = 36,
    n.cutoff = 15, study = "toy", surv.outcome = "OS", sig.name = "xTMB",
    cancer.type = "Melanoma", treatment = "PD-1/PD-L1"
  )
  resp <- suppressMessages(PredictioR::geneSigLogReg(
    dat.icb = data.frame(matrix(0, 1, 40)), clin = d, geneSig = x, n.cutoff = 10,
    study = "toy", sig.name = "xTMB", n0.cutoff = 3, n1.cutoff = 3,
    cancer.type = "Melanoma", treatment = "PD-1/PD-L1"
  ))

  mine_os <- io$os[io$os$Gene == "xTMB", ]
  mine_resp <- io$response[io$response$Gene == "xTMB", ]
  expect_equal(mine_os[, c("Coef", "SE", "N")], os[, c("Coef", "SE", "N")],
               ignore_attr = TRUE)
  expect_equal(mine_os$Pval, unname(os$Pval))
  expect_equal(mine_resp[, c("Coef", "SE", "N")], resp[, c("Coef", "SE", "N")],
               ignore_attr = TRUE)
  expect_equal(mine_resp$Pval, unname(resp$Pval))
})

test_that("xTMB is also tested on the DNA TMB samples when DNA TMB is partial", {
  d <- make_io()
  d$dna_tmb[1:10] <- NA
  io <- xtmb_io_association(d, study = "toy")
  expect_true("xTMB_DNA_samples" %in% io$os$Gene)
  n <- io$os$N[io$os$Gene %in% c("xTMB_DNA_samples", "DNA_TMB")]
  expect_equal(n[1], n[2])
  expect_true(all(c("Study", "xTMB", "DNA_TMB", "xTMB_DNA_samples") %in% names(io$features)))
})

test_that("compare_features: standardized ranking, head-to-head, correlation", {
  a <- xtmb_io_association(make_io(seed = 1), study = "A")$features
  b <- xtmb_io_association(make_io(seed = 2), study = "B")$features
  a$SigA <- a$xTMB + rnorm(nrow(a), sd = 0.1)
  b$SigA <- b$xTMB + rnorm(nrow(b), sd = 0.1)
  cmp <- xtmb_compare_studies(list(a, b))

  expect_named(cmp, c("ranking", "head_to_head", "correlation", "per_study"))
  expect_setequal(unique(cmp$ranking$Feature), c("xTMB", "DNA_TMB", "SigA"))
  expect_true(all(cmp$ranking$n_studies == 2))

  # per-study Coef is per SD: equals a Cox model on the z-scored feature
  g <- a
  t <- pmin(g$survival_time_os, 36); s <- ifelse(g$survival_time_os > 36, 0, g$event_occurred_os)
  fit <- survival::coxph(survival::Surv(t, s) ~ as.numeric(scale(g$xTMB)))
  ps <- cmp$per_study
  expect_equal(ps$Coef[ps$Study %in% unique(a$Study) & ps$Outcome == "OS" & ps$Feature == "xTMB"],
               round(unname(coef(fit)), 3))

  expect_true(any(cmp$head_to_head$Study == "Pooled"))
  expect_true("xTMB_Coef" %in% names(cmp$head_to_head))
  r <- cmp$correlation$Spearman_rho[cmp$correlation$Feature == "SigA" & cmp$correlation$Study %in% unique(a$Study)]
  expect_gt(r, 0.8)
  auc <- ps$AUC[ps$Outcome == "Response" & ps$Feature == "xTMB" & ps$Study %in% unique(a$Study)]
  expect_true(auc >= 0 && auc <= 1)
})

test_that("random-effects pooling: one study returns that study", {
  m <- meta_dl(0.5, 0.2)
  expect_equal(m$coef, 0.5)
  expect_equal(m$se, 0.2)
  m2 <- meta_dl(c(0.2, 0.4), c(0.1, 0.1))
  expect_equal(m2$coef, 0.3)
})

test_that("xTMB is ranked 0-1 within the study", {
  io <- xtmb_io_association(make_io(), study = "toy")
  expect_equal(range(io$features$xTMB), c(0, 1))
})

test_that("coverage-FAIL samples are left out of the xTMB tests unless kept", {
  d <- make_io()
  d$coverage_flag <- "OK"
  d$coverage_flag[1:5] <- "FAIL"
  io <- xtmb_io_association(d, study = "toy")
  expect_equal(io$os$N[io$os$Gene == "xTMB"], 35)
  expect_equal(io$os$N[io$os$Gene == "DNA_TMB"], 40)
  kept <- xtmb_io_association(d, study = "toy", keep_fail = TRUE)
  expect_equal(kept$os$N[kept$os$Gene == "xTMB"], 40)
})

test_that("patients are found when patientid holds one ID per sample", {
  d <- data.frame(sampleid = c("a", "b", "c", "d"), patientid = c("a", "b", "c", "d"),
                  Patient.no. = c("p1", "p1", "p2", "p3"),
                  sample_timing = c("POST", "PRE", "PRE", "PRE"))
  expect_equal(one_sample_per_patient(d)$sampleid, c("b", "c", "d"))
})

test_that("response N counts only patients with the feature", {
  d <- make_io()
  d$dna_tmb[1:10] <- NA
  io <- xtmb_io_association(d, study = "toy")
  r <- io$response
  expect_equal(r$N[r$Gene == "DNA_TMB"], sum(!is.na(d$response[11:40])))
})

test_that("combination: signature + xTMB as the sum of z-scores, signatures oriented", {
  a <- xtmb_io_association(make_io(seed = 1), study = "A")$features
  b <- xtmb_io_association(make_io(seed = 2), study = "B")$features
  set.seed(3)
  for (nm in c("a", "b")) {
    x <- get(nm)
    x$SigUp <- rnorm(nrow(x)) + (x$response %in% "R")
    x$SigDown <- rnorm(nrow(x)) - (x$response %in% "R")
    assign(nm, x)
  }
  info <- data.frame(signature = c("SigUp", "SigDown"),
                     association = c("sensitive", "resistance"))

  # no sig_info: no combination tables
  expect_null(xtmb_compare_studies(list(a, b))$combination)

  cmp <- xtmb_compare_studies(list(a, b), sig_info = info)
  cb <- cmp$combination
  expect_setequal(cb$Signature, c("SigUp", "SigDown"))
  expect_true(all(c("AUC_xTMB", "AUC_signature", "AUC_xTMB_plus_signature", "AUC_gain",
                    "DeLong_Pval") %in% names(cb)))

  # by hand, study A, resistance signature: negated, then summed with xTMB
  ok <- a$response %in% c("R", "NR") & is.finite(a$xTMB) & is.finite(a$SigDown)
  z_sig <- -as.numeric(scale(a$SigDown[ok]))
  z_x <- as.numeric(scale(a$xTMB[ok]))
  row <- cb[cb$Study == unique(a$Study) & cb$Signature == "SigDown", ]
  expect_equal(row$AUC_signature, round(xtmb:::io_auc(a$response[ok], z_sig), 3))
  expect_equal(row$AUC_xTMB_plus_signature, round(xtmb:::io_auc(a$response[ok], z_sig + z_x), 3))
  expect_gt(row$AUC_signature, 0.5)  # oriented: higher = response

  expect_setequal(cmp$combination_by_signature$Signature, c("SigUp", "SigDown"))
  expect_true(all(cmp$combination_by_study$n_signatures == 2))
  expect_true("Rank_xTMB" %in% names(cmp$combination_by_study))
})

test_that("paired DeLong test matches pROC", {
  skip_if_not_installed("pROC")
  set.seed(7)
  y <- sample(c("R", "NR"), 60, TRUE)
  s2 <- rnorm(60) + (y == "R")
  s1 <- round(s2 + rnorm(60, sd = 0.7), 1)
  f <- factor(y, c("NR", "R"))
  ref <- pROC::roc.test(pROC::roc(f, s1, direction = "<", quiet = TRUE),
                        pROC::roc(f, s2, direction = "<", quiet = TRUE),
                        method = "delong", paired = TRUE)$p.value
  expect_equal(xtmb:::io_delong(y, s1, s2), ref, tolerance = 1e-10)
})
