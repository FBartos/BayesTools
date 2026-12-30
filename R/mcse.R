# Initial monotone positive sequence of adjacent covariance pairs. The
# posterior variance calculation stays within each original chain and
# never joins the final draw of one chain to the first of the next.
.long_run_variance <- function(x) {
  n <- length(x)
  variance <- stats::var(x)
  if (variance <= (.Machine$double.eps * mean(x))^2 || n < 4L) return(variance)
  lag <- min(n - 1L, ceiling(8 * sqrt(n)))
  rho <- as.numeric(stats::acf(x, lag.max = lag, plot = FALSE, type = "correlation")$acf)
  pairs <- seq.int(1L, length(rho) - 1L, by = 2L)
  sums <- rho[pairs] + rho[pairs + 1L]
  stop_at <- match(TRUE, sums <= 0, nomatch = length(sums) + 1L)
  retained <- sums[seq_len(stop_at - 1L)]
  # Use independent-sample variance as a conservative floor.
  variance * max(1, 2 * sum(cummin(retained)) - 1)
}

# For independent chains with a common long-run variance, weighting by
# chain size estimates that variance from the dispersion of chain means.
# The same floor applies to the batch estimator for posterior ordinates.
.between_mean_variance <- function(traces, average) {
  k <- length(traces)
  if (k < 2L) return(0)
  sizes <- lengths(traces)
  weights <- sizes / sum(sizes)
  sum(weights * (vapply(traces, mean, 0) - average)^2) / (k - 1L)
}

.chain_labels <- function(chain, n) {
  if (is.null(chain)) return(rep.int(1L, n))
  if (!is.null(dim(chain)) || length(chain) != n || anyNA(chain) ||
      !(is.numeric(chain) && all(is.finite(chain)) ||
        (is.factor(chain) || is.character(chain)) && all(nzchar(as.character(chain))))) {
    .draw_error("Supply one chain identifier for each draw.")
  }
  chain
}

#' Monte Carlo error of a posterior mean
#'
#' Estimate the standard error of the pooled mean across independent stationary
#' chains. Within each chain use the initial monotone positive sequence of
#' paired autocorrelations with an independent-draw variance floor. Compare
#' the resulting error with the dispersion of the chain means, weighted by
#' chain length, and report the larger estimate.
#'
#' @param x Finite numeric scores, in draw order within each chain.
#' @param chain One numeric, character or factor identifier per score. With
#'   `NULL`, the scores form a single chain.
#' @param draws Numeric or logical matrix with one column per quantity.
#'   The chain lengths must be equal for `bt_chain_stats()`.
#'
#' @details
#' When estimating a conditional mean, include all rows. Use the centered score
#' divided by the observed event frequency inside the event and zero elsewhere.
#' Constant draws have zero empirical variation. This cannot establish that
#' all states have been visited or that the chains have converged.
#'
#' @returns `bt_mean_mcse` returns an estimated standard error, or `NA` if a
#' chain has fewer than two draws. `bt_chain_stats` returns a data frame with the
#' time-series error of the mean, also relative to the standard deviation, the
#' effective sample size of \code{\link[coda]{effectiveSize}}, and the R-hat of
#' \code{\link[coda]{gelman.diag}} for chains of equal length. They are `NA` for a
#' quantity with nonfinite or constant values or fewer than four draws
#' per chain. The columns are `parameter`, `MCMC_error`, `MCMC_SD_error`
#' (error divided by the pooled SD), `ESS` and `R_hat`. A single chain
#' has no R-hat. R-hat and both errors are infinite when no chain moves
#' and their values differ. For a quantity with two values, such as an indicator, it has
#' no correction for the degrees of freedom, which raises false alarms for rare events.
#'
#' @examples
#' bt_mean_mcse(c(1, 0, 0, 1, 1, 1), rep(1:2, each = 3))
#' @rdname bt_mean_mcse
bt_mean_mcse <- function(x, chain = NULL) {
  if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x))) {
    .draw_error("Supply finite numeric scores in draw order.")
  }
  chain <- .chain_labels(chain, length(x))
  scale <- max(abs(x))
  if (scale > 0) x <- x / scale
  traces <- split(x, match(chain, unique(chain)))
  if (any(lengths(traces) < 2L)) return(NA_real_)
  within <- sum(lengths(traces) * vapply(traces, .long_run_variance, 0)) / length(x)^2
  scale * sqrt(max(within, .between_mean_variance(traces, mean(x))))
}

# Monte Carlo diagnostics of every column of a matrix of draws, as defined by
# coda: the time-series error of the mean and the effective size, both from the
# spectral density at zero, and the corrected R-hat of Brooks and Gelman. A
# column with missing or constant values, or with few draws per chain, has none.
# The correction for the degrees of freedom assumes normal draws. An indicator
# has none, as a rare state would raise its R-hat in chains that agree.
#' @rdname bt_mean_mcse
bt_chain_stats <- function(draws, chain = NULL) {
  if (!is.matrix(draws) || !is.numeric(draws) && !is.logical(draws)) .draw_error("Supply a numeric matrix of draws.")
  chain <- .chain_labels(chain, nrow(draws))
  rows <- unname(split(seq_len(nrow(draws)), match(chain, unique(chain))))
  if (length(unique(lengths(rows))) > 1L) .draw_error("Supply chains of the same length.")
  n <- if (length(rows)) length(rows[[1L]]) else 0L
  storage.mode(draws) <- "double"
  out <- matrix(NA_real_, ncol(draws), 4L, dimnames = list(NULL, c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat")))
  use <- if (n >= 4L) which(apply(draws, 2L, function(x) all(is.finite(x)) && any(x != x[1L])))
  for (j in use) {
    parts <- lapply(rows, function(i) draws[i, j])
    variance <- vapply(parts, stats::var, 0)
    spectrum <- tryCatch(vapply(parts, function(x) coda::spectrum0.ar(x)$spec, 0), error = function(e) NA_real_)
    out[j, 1L] <- sqrt(mean(spectrum) / nrow(draws))
    out[j, 2L] <- out[j, 1L] / stats::sd(draws[, j])
    out[j, 3L] <- sum(ifelse(spectrum == 0, 0, n * variance / spectrum))
    # Chains that never move at different values have not converged.
    if (length(rows) > 1L && all(variance == 0)) {
      out[j, c(1L, 2L, 4L)] <- Inf
    } else if (length(rows) > 1L && length(unique(draws[, j])) == 2L) {
      between <- stats::var(vapply(parts, mean, 0))
      out[j, 4L] <- sqrt((n - 1) / n + (1 + 1 / length(rows)) * between / mean(variance))
    }
  }
  moving <- use[is.na(out[use, 4L])]
  if (length(rows) > 1L && length(moving)) {
    series <- coda::mcmc.list(lapply(rows, function(i) coda::mcmc(draws[i, moving, drop = FALSE])))
    out[moving, 4L] <- coda::gelman.diag(series, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1L]
  }
  out[is.nan(out)] <- NA_real_
  data.frame(parameter = if (is.null(colnames(draws))) as.character(seq_len(ncol(draws))) else colnames(draws), out)
}
