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
