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

bt_mean_mcse <- function(x, chain = NULL) {
  if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x))) {
    .draw_error("Supply finite numeric scores in draw order.")
  }
  if (is.null(chain)) chain <- rep.int(1L, length(x))
  if (!is.null(dim(chain)) || length(chain) != length(x) || anyNA(chain) ||
      !(is.numeric(chain) && all(is.finite(chain)) ||
        (is.factor(chain) || is.character(chain)) && all(nzchar(as.character(chain))))) {
    .draw_error("Supply one chain identifier for each score.")
  }
  scale <- max(abs(x))
  if (scale > 0) x <- x / scale
  traces <- split(x, match(chain, unique(chain)))
  if (any(lengths(traces) < 2L)) return(NA_real_)
  within <- sum(lengths(traces) * vapply(traces, .long_run_variance, 0)) / length(x)^2
  scale * sqrt(max(within, .between_mean_variance(traces, mean(x))))
}

# Monte Carlo diagnostics of every column of a matrix of draws. A column with
# missing or constant values, or with few draws per chain, has none.
bt_chain_stats <- function(draws, chain = NULL) {
  if (!is.matrix(draws) || !is.numeric(draws) && !is.logical(draws)) .draw_error("Supply a numeric matrix of draws.")
  if (is.null(chain)) chain <- rep.int(1L, nrow(draws))
  if (length(chain) != nrow(draws) || anyNA(chain)) .draw_error("Supply one chain identifier for each draw.")
  rows <- split(seq_len(nrow(draws)), match(chain, unique(chain)))
  if (length(unique(lengths(rows))) > 1L) .draw_error("Supply chains of the same length.")
  n <- if (length(rows)) length(rows[[1L]]) else 0L
  out <- vapply(seq_len(ncol(draws)), function(j) {
    x <- as.numeric(draws[, j])
    s <- if (length(x) > 1L) stats::sd(x) else NA_real_
    if (n < 4L || !isTRUE(s > 0) || !is.finite(s)) return(rep(NA_real_, 4L))
    parts <- lapply(rows, function(i) x[i])
    size <- unname(coda::effectiveSize(coda::mcmc.list(lapply(parts, coda::mcmc))))
    between <- if (length(rows) > 1L) stats::var(vapply(parts, mean, 0)) else NA_real_
    c(s / sqrt(size), 1 / sqrt(size), size, sqrt(1 - 1 / n + between / mean(vapply(parts, stats::var, 0))))
  }, numeric(4))
  out <- data.frame(t(out))
  names(out) <- c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat")
  cbind(data.frame(parameter = if (is.null(colnames(draws))) as.character(seq_len(ncol(draws))) else colnames(draws)), out)
}
