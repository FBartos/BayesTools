# Rows of the Gaussian reference live in whitened unconstrained coordinates.
# The same chart maps retained posterior rows and independently generated
# proposals. A finite interval uses log distances to both endpoints.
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

.bridge_rank <- function(x, lower, upper) {
  .bridge_check_rank(.bridge_standardize(x)$values, "physical")
  z <- .bridge_forward(x, lower, upper)
  scale <- .bridge_standardize(z)
  .bridge_check_rank(scale$values, "transformed")
  invisible(scale)
}

.bridge_space <- function(x, lower, upper) {
  scale <- .bridge_rank(x, lower, upper)
  factor <- tryCatch(chol(crossprod(scale$values) / (nrow(x) - 1L)),
                     error = function(e) .bridge_error("The fitted Gaussian proposal is numerically singular."))
  list(center = scale$center, spread = scale$spread, factor = factor,
       lower = lower, upper = upper,
       log_det = sum(log(scale$spread)) + sum(log(diag(factor))))
}

.bridge_whiten <- function(z, space) {
  scaled <- sweep(sweep(z, 2L, space$center, "-"), 2L, space$spread, "/")
  t(forwardsolve(t(space$factor), t(scaled)))
}

.bridge_unwhiten <- function(w, space) {
  z <- sweep(sweep(w %*% space$factor, 2L, space$spread, "*"), 2L, space$center, "+")
  colnames(z) <- names(space$center)
  z
}
