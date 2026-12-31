# Initial monotone positive sequence of adjacent covariance pairs. The
# posterior variance calculation stays within each original chain and
# never joins the final draw of one chain to the first of the next.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Long-run variance of a chain average
#'
#' Estimates the variance coefficient used by `bt_mean_mcse()` and `chain_mean_mcse()`.
#'
#' @section Model and estimand of the autocorrelation correction:
#' Let a stationary scalar chain have autocovariances \eqn{\gamma_k} with
#' summable absolute values. The target is
#' \deqn{L=\lim_{n\to\infty} n\,\mathrm{Var}(\bar X_n)=\gamma_0+2\sum_{k\ge1}\gamma_k.}
#'
#' @section Derivation:
#' 1. Counting pairs at distance \eqn{k} gives
#'    \eqn{n\,\mathrm{Var}(\bar X_n)=\gamma_0+2\sum_{k=1}^{n-1}(1-k/n)\gamma_k}.
#'    Group consecutive correlations starting at zero. For
#'    \eqn{P_j=\rho_{2j}+\rho_{2j+1}}, this gives \eqn{L=\gamma_0(2\sum_j P_j-1)}.
#' 2. With \eqn{d_i=x_i-\bar x}, `acf` estimates \eqn{\rho_k} by
#'    \eqn{\sum_{i=1}^{n-k}d_i d_{i+k}/\sum_i d_i^2}. Use complete pairs
#'    through lag \eqn{\min(n-1,\lceil 8\sqrt n\rceil)}. Stop before the
#'    first nonpositive pair and enforce monotonicity by running minima.
#' 3. For sample variance \eqn{s^2}, return
#'    \deqn{s^2\max\left(1,2\sum_{j\ \mathrm{retained}}\min_{0\le i\le j}\widehat P_i-1\right).}
#'    Use just \eqn{s^2} for fewer than four scores or variance no larger
#'    than \eqn{(\epsilon\bar x)^2} for machine precision \eqn{\epsilon}.
#'
#' @section What must not change:
#' The independent-draw floor can exceed the long-run variance of an
#' anticorrelated chain. Never form pairs across chain boundaries.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-mcse.R`
#' * `tests/testthat/test-maths-evidence.R`
#'
#' @param x Ordered scores from one chain.
#' @return An estimate of the variance coefficient, before division by chain length.
#' @noRd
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
# See `bt_mean_mcse()` for the model and derivation.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Monte Carlo standard error of the pooled mean
#'
#' Combines `.long_run_variance()` and `.between_mean_variance()` for posterior
#' summaries, state occupancies and bridge scores.
#'
#' @section Model and estimand of the pooled mean error:
#' For independent stationary chains targeting the same expectation, let
#' \eqn{n_j} be their lengths, \eqn{N=\sum_j n_j} and \eqn{u_j} their means.
#' Estimate the sampling SD of \eqn{u=\sum_j n_j u_j/N}. For a conditional
#' mean \eqn{\mu=E[X\mid E]}, the ratio of event totals to counts has
#' first-order score \eqn{I_E(X-\mu)/P(E)}. Insert the sample estimates
#' and keep zero scores outside the event.
#'
#' @section Derivation:
#' 1. Independence gives `within` by substituting \eqn{L_j/n_j} for
#'    \eqn{\mathrm{Var}(u_j)} in \eqn{\sum_j(n_j/N)^2\mathrm{Var}(u_j)}.
#' 2. If all \eqn{L_j=L}, then \eqn{E[\sum_j n_j(u_j-u)^2]\simeq(k-1)L}
#'    for \eqn{k} chains. Centering subtracts \eqn{N\mathrm{Var}(u)\simeq L}
#'    from the sum of \eqn{k} contributions. Thus the two variance estimates are
#'    \deqn{W=\sum_j n_j\widehat L_j/N^2,\qquad B=\frac{\sum_j n_j(u_j-u)^2}{N(k-1)}.}
#' 3. Set \eqn{B=0} for one chain. Compute on scores divided by `scale`
#'    (largest absolute value when positive), then return
#'    \eqn{\mathrm{scale}\sqrt{\max(W,B)}}.
#'
#' @section What must not change:
#' Use chain lengths even for unequal chains. A constant trace gives no
#' information about unvisited states. Bridge scores use the same calculation
#' in `chain_mean_mcse()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-mcse.R`
#' * `tests/testthat/test-maths-evidence.R`
#'
#' @param x Finite scores in draw order.
#' @param chain Chain identifiers, defaulting to one chain.
#' @return Standard error, or `NA` if any chain has fewer than two draws.
#' @name bt_mean_mcse
#' @noRd
NULL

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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Spectral error, effective sample size and potential scale reduction
#'
#' Computes column diagnostics for `bt_summary()` using the definitions in coda.
#'
#' @section Model and estimand of chain diagnostics:
#' For \eqn{k} independent stationary chains of length \eqn{n} targeting
#' a scalar posterior, estimate the pooled mean's sampling SD, its ratio
#' to the marginal SD and the sum of chainwise independent sample sizes
#' with equivalent precision. Potential scale reduction compares the
#' estimated marginal scale to the within-chain scale.
#'
#' @section Derivation:
#' 1. For each chain fit an autoregression as in `spectrum0.ar()`. Its
#'    zero-frequency variance is \eqn{L_j=\sigma_{\epsilon,j}^2/(1-\sum_l a_{jl})^2}
#'    from the innovation variance and the squared gain at frequency zero.
#'    If `all.equal()` treats the residual SD about a fitted line as zero,
#'    coda sets the spectrum to zero. A change of units can therefore
#'    reduce both estimated error and ESS to zero for a varying trace.
#' 2. Independence gives `MCMC_error` \eqn{=\sqrt{\bar L/(kn)}}. Divide
#'    by the pooled sample SD for `MCMC_SD_error`. Equating
#'    \eqn{s_j^2/N_j=L_j/n} gives `ESS` \eqn{=\sum_j n s_j^2/L_j}
#'    for within-chain sample variances \eqn{s_j^2}. A zero spectrum
#'    contributes zero by convention.
#' 3. For multiple chains let \eqn{W} average \eqn{s_j^2} and let
#'    \eqn{B=n\,\mathrm{var}(\bar x_j)}. Pool within and between variation
#'    and allow for estimating the mean.
#'    \deqn{V=(1-1/n)W+(1+1/k)B/n,\qquad R_0=\sqrt{V/W}.}
#' 4. Two-valued draws use \eqn{R_0}. Otherwise `gelman.diag()` uses all
#'    retained draws and the univariate correction
#'    \eqn{R_0\sqrt{(\nu+3)/(\nu+1)}} with
#'    \eqn{\nu=2V^2/\widehat{\mathrm{Var}}(V)} from its variance estimate.
#' 5. For the correction let \eqn{u_j} denote chain means and \eqn{\bar u}
#'    their average. With sample variances and covariances across chains,
#'    the estimates for \eqn{W}, \eqn{B} and their covariance are
#'    \deqn{v_W=\mathrm{var}(s_j^2)/k,\quad v_B=2B^2/(k-1),\quad c_{WB}=(n/k)\mathrm{cov}(s_j^2,(u_j-\bar u)^2).}
#'    Applying the variance of a linear combination with \eqn{a=1-1/n}
#'    and \eqn{b=(1+1/k)/n} gives
#'    \deqn{\widehat{\mathrm{Var}}(V)=a^2v_W+b^2v_B+2ab c_{WB}.}
#'    If the variance estimate is zero with positive \eqn{V}, the correction
#'    is undefined in coda and the ratio is missing. Chains frozen at
#'    distinct values give infinite errors and scale ratio.
#'
#' @section What must not change:
#' Use the full chains without a second burn-in. These spectral errors
#' do not use the conservative floors of `bt_mean_mcse()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-mcse.R`
#'
#' @param draws Matrix of ordered scores.
#' @param chain Equal-length chain membership, defaulting to one chain.
#' @return One row per column. Missing or constant columns and chains shorter
#' than four give missing diagnostics. One chain has no scale ratio.
#' @name bt_chain_stats
#' @noRd
NULL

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
