# Rows of the Gaussian reference live in whitened unconstrained coordinates.
# The same chart maps retained posterior rows and independently generated
# proposals. A finite interval uses log distances to both endpoints.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Unconstrained bridge coordinates
#'
#' Maps posterior draws for `.bridge_space()` and supplies the inverse map and volume
#' factor used by `.bridge_scores()`.
#'
#' @section Model and estimand of the transformed joint density:
#' Let \eqn{f(x)=p(y\mid x)\pi(x)} be the joint density on open coordinate
#' intervals \eqn{(l_j,u_j)}. We need the same marginal likelihood in real
#' coordinates \eqn{z=T(x)}. Its integrand is
#' \deqn{f_z(z)=f(T^{-1}(z))\prod_j |dx_j/dz_j|.}
#'
#' @section Derivation:
#' 1. With no finite bound use \eqn{z=x}, derivative one. With one finite
#'    endpoint \eqn{a}, put \eqn{z=\log|x-a|}. Then \eqn{x=a\pm e^z},
#'    plus for a lower bound and minus for an upper bound. Both give log
#'    absolute derivative \eqn{z}.
#' 2. With two finite bounds solve \eqn{e^z=(x-l)/(u-x)} for \eqn{x}.
#'    For \eqn{S(z)=1/(1+e^{-z})}, `.bridge_inverse()` uses the nearer bound.
#'    \deqn{x=l+(u-l)S(z)=u-(u-l)S(-z),\qquad dx/dz=(u-l)S(z)S(-z).}
#' 3. The derivative matrix is diagonal. `.bridge_log_jacobian()` adds the
#'    log absolute derivatives across columns, including \eqn{\log(u-l)}.
#'
#' @section What must not change:
#' Use the derivative of the inverse. Already unbounded logits pass through unchanged.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `maths/checks/bridge-identities.wl`
#' * `tests/testthat/test-bridge-native.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param x Matrix of free coordinates, one draw per row.
#' @param lower,upper Coordinate endpoints in column order.
#' @return The matrix of real coordinates `z`.
#' @noRd
.bridge_forward <- function(x, lower, upper) {
  z <- x
  for (j in seq_len(ncol(x))) {
    lo <- lower[j]
    hi <- upper[j]
    if (is.finite(lo) && is.finite(hi)) {
      z[, j] <- log(x[, j] - lo) - log(hi - x[, j])
    } else if (is.finite(lo)) {
      z[, j] <- log(x[, j] - lo)
    } else if (is.finite(hi)) {
      z[, j] <- log(hi - x[, j])
    }
    if (any(!is.finite(z[, j]))) .bridge_error(paste("Cannot transform the bridge coordinate", colnames(x)[j]))
  }
  z
}

# See `.bridge_forward()` for the model and derivation.
.bridge_inverse <- function(z, lower, upper) {
  x <- z
  for (j in seq_len(ncol(z))) {
    lo <- lower[j]
    hi <- upper[j]
    v <- z[, j]
    if (is.finite(lo) && is.finite(hi)) {
      x[, j] <- ifelse(v < 0, lo + (hi - lo) * stats::plogis(v),
                      hi - (hi - lo) * stats::plogis(-v))
    } else if (is.finite(lo)) {
      x[, j] <- lo + exp(v)
    } else if (is.finite(hi)) {
      x[, j] <- hi - exp(v)
    }
    if (any(!is.finite(x[, j]) | x[, j] <= lo | x[, j] >= hi)) {
      stop(errorCondition(
        paste("The bridge proposal cannot be represented inside the support of", colnames(z)[j]),
        class = c("BayesTools_bridge_boundary_representation", "bt_bridge_error", "bt_error"),
        coordinate = colnames(z)[j], call = NULL))
    }
  }
  x
}

# See `.bridge_forward()` for the model and derivation.
.bridge_log_jacobian <- function(z, lower, upper) {
  result <- numeric(nrow(z))
  for (j in which(is.finite(lower) | is.finite(upper))) {
    v <- z[, j]
    if (is.finite(lower[j]) && is.finite(upper[j])) {
      v <- log(upper[j] - lower[j]) + stats::plogis(v, log.p = TRUE) + stats::plogis(-v, log.p = TRUE)
    }
    result <- result + v
  }
  if (any(!is.finite(result))) .bridge_error("A bridge log Jacobian exceeds numerical range.")
  result
}

# Standardize before checking rank and forming the Cholesky factor.
# Scaling each column first avoids squaring numbers in the original units.
# See `.bridge_space()` for the model and derivation.
.bridge_standardize <- function(x) {
  center <- colMeans(x)
  scaled <- sweep(x, 2L, center, "-")
  spread <- numeric(ncol(x))
  for (j in seq_len(ncol(x))) {
    v <- scaled[, j]
    magnitude <- max(abs(v))
    if (magnitude == 0) next
    unit <- magnitude * sqrt(sum((v / magnitude)^2) / (nrow(x) - 1L))
    if (!is.finite(unit) || unit <= 0) .bridge_error(paste("Cannot standardize", colnames(x)[j]))
    spread[j] <- unit
    scaled[, j] <- v / unit
  }
  list(values = scaled, center = center, spread = spread)
}

# See `.bridge_space()` for the model and derivation.
.bridge_check_rank <- function(x, space) {
  decomposition <- qr(x, tol = 1e-10)
  rank <- min(decomposition$rank, nrow(x) - 1L)
  if (rank == ncol(x)) return(invisible(NULL))
  indices <- decomposition$pivot[seq.int(rank + 1L, ncol(x))]
  dependent <- colnames(x)[indices]
  short <- nrow(x) <= ncol(x)
  advice <- if (short) "Fit more draws with a larger 'sample'." else {
    paste0("Check posterior variation and dependence among ",
           paste(dependent[seq_len(min(length(dependent), 3L))], collapse = ", "), ".")
  }
  stop(errorCondition(
    sprintf("The bridge proposal has rank %d of %d across %d draws in %s coordinates. %s",
            rank, ncol(x), nrow(x), space, advice),
    class = c("BayesTools_marglik_rank_deficiency", "BayesTools_marglik_input", "bt_bridge_error", "bt_error"),
    call = NULL, reason = if (short) "insufficient_draws" else "dependent_coordinates",
    rank = rank, n_coordinates = ncol(x), n_draws = nrow(x), dependent_coordinates = dependent))
}

# See `.bridge_space()` for the model and derivation.
.bridge_rank <- function(x, lower, upper) {
  .bridge_check_rank(.bridge_standardize(x)$values, "physical")
  z <- .bridge_forward(x, lower, upper)
  scale <- .bridge_standardize(z)
  .bridge_check_rank(scale$values, "transformed")
  invisible(scale)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Gaussian proposal from the training draws
#'
#' Fits the map between standard normal draws and the coordinates of `.bridge_forward()`.
#'
#' @section Model and estimand of the Gaussian reference:
#' For transformed training draws \eqn{z_i} from a posterior, approximate their
#' law by \eqn{N_d(\mu,\Sigma)} matching the sample mean and covariance.
#' For row vectors, find \eqn{A} such that \eqn{z=\mu+wA} for \eqn{w\sim N_d(0,I)}.
#'
#' @section Derivation:
#' 1. `.bridge_standardize()` subtracts column means (`center`). For a centered
#'    column \eqn{v}, with \eqn{a=\max_i|v_i|>0}, its SD is
#'    \eqn{s=a\sqrt{\sum_i(v_i/a)^2/(n-1)}}. Divide by these SDs (`spread`)
#'    to get `scale$values`, denoted by \eqn{U}. `.bridge_rank()` checks both
#'    original and transformed centered columns by QR, with rank at most \eqn{n-1}.
#' 2. Let \eqn{D=\mathrm{diag}(s_j)}. The upper Cholesky factor `factor` is \eqn{R}.
#'    \deqn{R^\top R=U^\top U/(n-1),\qquad \Sigma=D R^\top R D=(RD)^\top(RD).}
#' 3. `.bridge_unwhiten()` uses \eqn{A=RD}. `.bridge_whiten()` solves
#'    \eqn{R^\top w^\top=D^{-1}(z-\mu)^\top}. By triangularity,
#'    \deqn{\log|\det A|=\sum_j(\log s_j+\log R_{jj}).}
#'
#' @section What must not change:
#' Fit only on training rows. Both populations use the same center, factor and `log_det`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-bridge-native.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param x Training matrix in the original coordinates.
#' @param lower,upper Coordinate endpoints.
#' @return The fitted affine map, bounds and log volume factor.
#' @noRd
.bridge_space <- function(x, lower, upper) {
  scale <- .bridge_rank(x, lower, upper)
  factor <- tryCatch(chol(crossprod(scale$values) / (nrow(x) - 1L)),
                     error = function(e) .bridge_error("The fitted Gaussian proposal is numerically singular."))
  list(center = scale$center, spread = scale$spread, factor = factor,
       lower = lower, upper = upper,
       log_det = sum(log(scale$spread)) + sum(log(diag(factor))))
}

# See `.bridge_space()` for the model and derivation.
.bridge_whiten <- function(z, space) {
  scaled <- sweep(sweep(z, 2L, space$center, "-"), 2L, space$spread, "/")
  t(forwardsolve(t(space$factor), t(scaled)))
}

# See `.bridge_space()` for the model and derivation.
.bridge_unwhiten <- function(w, space) {
  z <- sweep(sweep(w %*% space$factor, 2L, space$spread, "*"), 2L, space$center, "+")
  colnames(z) <- names(space$center)
  z
}
