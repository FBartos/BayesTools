# Model probabilities require one explicit status per candidate. Losing a
# positive-weight model during fitting changes every other model's odds.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior model probabilities from log evidence
#'
#' Computes the model masses used to form a posterior ensemble.
#'
#' @section Model and estimand of posterior model mass:
#' For candidate models with relative prior weights \eqn{a_m} and
#' \eqn{Z_m=p(y\mid M_m)} on a common observation measure, Bayes' rule gives
#' \deqn{P(M_m\mid y)=a_m Z_m/\sum_k a_k Z_k.}
#'
#' @section Derivation:
#' 1. Restrict to positive prior weights. Subtract the largest active
#'    `logml` before adding \eqn{\log a_m}. `.draw_normalize()` removes
#'    the common shift and normalizes. Exponentiate into `weight`.
#'
#' @section What must not change:
#' Every positive-weight candidate needs valid evidence. Failed models
#' cannot silently disappear from the denominator.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-backend-portability.R`
#' * `tests/testthat/test-maths-evidence.R`
#'
#' @param logml Natural log evidences.
#' @param prior_weight Nonnegative prior masses.
#' @param status Per-model evidence status.
#' @return Posterior probabilities in input order, including structural zeros.
#' @name bt_model_weights
#' @noRd
NULL

#' @rdname bt_bridge_draws
#' @order 2
bt_model_weights <- function(logml, prior_weight, status) {
  n <- length(logml)
  fields <- list(logml, prior_weight, status)
  if (!n || !is.numeric(logml) || !is.numeric(prior_weight) || !is.character(status) ||
      any(lengths(fields) != n) || any(vapply(fields, function(x) !is.null(dim(x)), logical(1))) ||
      any(!is.finite(prior_weight) | prior_weight < 0) || !any(prior_weight > 0) ||
      !all(status %in% c("exact", "sampled", "failed", "excluded"))) {
    .draw_error("Supply one log evidence, nonnegative prior weight and model status per candidate.")
  }
  labels <- Filter(Negate(is.null), lapply(fields, names))
  if (length(labels)) {
    .draw_names(labels[[1L]], n, "Models")
    if (!all(vapply(labels, identical, logical(1), labels[[1L]]))) {
      .draw_error("Named model inputs must have identical model order.")
    }
  }
  active <- prior_weight > 0
  if (any(active & (!status %in% c("exact","sampled") | !is.finite(logml)))) {
    .draw_error("Every positive-weight model needs a successful finite log evidence.", "bt_missing_evidence")
  }
  weight <- numeric(n)
  score <- logml[active]
  weight[active] <- exp(.draw_normalize(score - max(score) + log(prior_weight[active]), sum(active)))
  if (length(labels)) names(weight) <- labels[[1L]]
  weight
}

# Pair adjacent weights at each level, then recover the odd prefixes.
# On systems where long double equals double, a sequential running sum
# can put an exact half of the population on the wrong side of a spike.
# See `weighted_summaries()` for the model and derivation.
.weight_prefix <- function(w) {
  n <- length(w)
  if (n < 2L) return(w)
  even <- seq.int(2L,n,by=2L)
  pairs <- .weight_prefix(w[even-1L]+w[even])
  w[even] <- pairs
  odd <- even[even<n]+1L
  w[odd] <- pairs[seq_along(odd)] + w[odd]
  w
}

.summary_prob_labels <- function(probs) {
  vapply(probs, format, "", trim = TRUE, digits = 15L, scientific = 0L, decimal.mark = ".")
}

.check_probs <- function(probs) {
  if (!is.numeric(probs) || !is.null(dim(probs)) || any(!is.finite(probs) | probs < 0 | probs > 1) ||
      anyDuplicated(.summary_prob_labels(probs))) {
    .draw_error("Supply distinct probabilities between zero and one.")
  }
}

# Mean, SD and quantiles of every column. A column with missing values describes
# the draws that define it. The draws of one fit have the statistics of R. A
# weighted population can hold the point of one model and the slab of another,
# and its quantiles are draws, which never fall between the two.
# See `bt_summary()` for the model and derivation.
.summarize_columns <- function(values, probs, log_weight = NULL) {
  if (!is.double(values)) storage.mode(values) <- "double"
  summarize <- function(rows, columns) {
    x <- values[rows, columns, drop = FALSE]
    if (!is.null(log_weight)) return(.Call(C_bt_weighted_summary_cpp, x, log_weight[rows], as.numeric(probs)))
    t(apply(x, 2L, function(x) c(mean(x), stats::sd(x), stats::quantile(x, probs, names = FALSE))))
  }
  out <- matrix(NA_real_, ncol(values), 2L + length(probs))
  missing <- apply(values, 2L, anyNA)
  if (any(!missing)) out[!missing, ] <- summarize(seq_len(nrow(values)), !missing)
  for (j in which(missing)) {
    rows <- which(!is.na(values[, j]))
    if (length(rows)) out[j, ] <- summarize(rows, j)
  }
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Interpolated quantiles of unweighted draws
#'
#' Uses the matrix path of `.summarize_columns()` for vectors and matrices.
#'
#' @section Model and estimand of unweighted quantiles:
#' Estimate the posterior quantile at probability \eqn{p} from the \eqn{n}
#' defined values of a column, using the default type 7 sample quantile.
#'
#' @section Derivation:
#' 1. Sort the values. Assign order statistic \eqn{x_{(i)}} probability
#'    \eqn{(i-1)/(n-1)} and interpolate. For \eqn{h=1+(n-1)p},
#'    \eqn{j=\lfloor h\rfloor} and \eqn{r=h-j}, this gives
#'    \deqn{Q(p)=(1-r)x_{(j)}+r x_{(\min(j+1,n))}.}
#'    A single value is its own quantile.
#'
#' @section What must not change:
#' Use the weighted inverse CDF in `bt_summary()` for population objects.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-backend-portability.R`
#' * `tests/testthat/test-maths-evidence.R`
#'
#' @param draws Numeric or logical vector or matrix.
#' @param probs Requested probabilities.
#' @return Matrix with a row per quantity and column per probability.
#' @name bt_quantiles
#' @noRd
NULL

#' @rdname bt_bridge_draws
#' @order 4
bt_quantiles <- function(draws, probs = c(.025, .5, .975)) {
  .check_probs(probs)
  if (is.null(dim(draws))) draws <- matrix(draws, ncol = 1L)
  if (!is.matrix(draws) || !(is.numeric(draws) || is.logical(draws))) .draw_error("Supply a numeric matrix of draws.")
  out <- .summarize_columns(draws, probs)[, -(1:2), drop = FALSE]
  dimnames(out) <- list(colnames(draws), .summary_prob_labels(probs))
  out
}

# 'tails' gives the order below which the moments of a column exist, for a
# parameter whose posterior keeps the tail of its prior. The chains of such a
# column are compared on the logarithmic scale.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior moments and quantiles by column
#'
#' Dispatches `.summarize_columns()` to matrix statistics or `weighted_summaries()`.
#'
#' @section Model and estimand of posterior summaries:
#' For a posterior quantity \eqn{X}, estimate \eqn{E[X]}, its SD and
#' quantiles. With `na.rm` each column conditions on its own defined event
#' \eqn{D}. For a supplied population the distribution is exactly
#' \deqn{F_D(t)=\frac{\sum_{i\in D}w_i I(x_i\le t)}{\sum_{i\in D}w_i}.}
#'
#' @section Derivation:
#' 1. Select the defined rows for each column. Leave empty columns missing.
#'    A matrix uses the ordinary mean, sample SD
#'    \eqn{\sqrt{\sum_i(x_i-\bar x)^2/(n-1)}} and the interpolation of `bt_quantiles()`.
#' 2. A population uses the mean and SD under \eqn{F_D} and its generalized
#'    inverse, even for equal weights. See `weighted_summaries()`.
#' 3. For supplied moment threshold \eqn{\alpha}, suppress the mean when
#'    \eqn{\alpha\le1} and SD when \eqn{\alpha\le2}. In the latter case,
#'    with chains supplied, `bt_chain_stats()` estimates ESS and
#'    \eqn{\widehat R} for \eqn{\log X}. Both mean errors are suppressed.
#'    All original rows must be finite and strictly positive for these
#'    diagnostics, even with `na.rm`. Negative values also cause a warning.
#'
#' @section What must not change:
#' A display sample does not recover the complete weighted law. Diagnostics
#' require equal-weight chains in their original order. The weight check
#' also accepts resampled rows, whose order cannot support chain diagnostics.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-backend-portability.R`
#' * `tests/testthat/test-numerical-ownership.R`
#' * `tests/testthat/test-maths-evidence.R`
#'
#' @param draws Matrix, source, ensemble or sample projection.
#' @param probs Requested probabilities.
#' @param chain Optional chain membership.
#' @param tails Named upper bounds on orders of existing moments.
#' @param na.rm Whether to condition separately on defined values.
#' @return Data frame of summaries and optional chain diagnostics.
#' @name bt_summary
#' @noRd
NULL

#' @rdname bt_bridge_draws
#' @order 3
bt_summary <- function(draws, probs = c(.025, .5, .975), chain = NULL, tails = numeric(), na.rm = FALSE) {
  .check_probs(probs)
  if (!isTRUE(na.rm) && !isFALSE(na.rm)) .draw_error("Use TRUE or FALSE for na.rm.")
  log_weight <- NULL
  if (is.matrix(draws)) {
    if (!(is.numeric(draws) || is.logical(draws)) || !nrow(draws)) .draw_error("Supply a numeric matrix with at least one row.")
    .draw_names(colnames(draws), ncol(draws), "Columns")
    values <- draws
  } else {
    if (!inherits(draws, "bt_samples")) draws <- bt_samples(draws)
    values <- as.matrix(draws)
    log_weight <- as.numeric(bt_sample_info(draws)$log_weight)
    if (!is.null(chain) && any(log_weight != log_weight[1L])) .draw_error("The statistics of the chains need draws with equal weights.")
  }
  if (!na.rm && anyNA(values)) .draw_error("Condition on rows where every requested quantity is defined.")
  if (length(tails) && (!is.numeric(tails) || !.valid_ids(names(tails)) || anyNA(tails))) .draw_error("Name the tail index of each column.")
  out <- .summarize_columns(values, probs, log_weight)
  colnames(out) <- c("mean", "sd", if (length(probs)) paste0("q", .summary_prob_labels(probs)))
  out <- data.frame(parameter = as.character(colnames(values)), out, row.names = NULL, check.names = FALSE)
  heavy <- intersect(names(tails)[tails <= 2], colnames(values))
  if (!is.null(chain)) {
    values[, heavy] <- log(values[, heavy])
    out <- cbind(out, bt_chain_stats(values, chain)[-1L])
    out[out$parameter %in% heavy, c("MCMC_error", "MCMC_SD_error")] <- NA_real_
  }
  out$sd[out$parameter %in% heavy] <- NA_real_
  out$mean[out$parameter %in% names(tails)[tails <= 1]] <- NA_real_
  out
}
