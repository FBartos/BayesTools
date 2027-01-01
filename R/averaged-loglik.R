# Averages of a likelihood over shared normal effects. The caller supplies the
# likelihood at values of the effects, so that the density of a row can be any law.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Integration over shared normal effects
#'
#' Averages a likelihood supplied by a package at values of the effects.
#'
#' @section Model and estimand of the averages:
#' At each draw let \eqn{z\sim N(0,I_r)} and let \eqn{l_s(z)} be the log likelihoods of `log_lik`. The target is
#' \deqn{I_s=\log\int\varphi_r(z)\,e^{l_s(z)}\,dz.}
#'
#' @section Derivation:
#' 1. The Gaussian working model \eqn{r_i=w_i^\top z+\epsilon_i} with \eqn{\epsilon_i\sim N(0,1)} and powers \eqn{p_i} gives
#'    \deqn{P=I+\sum_i p_iw_iw_i^\top,\qquad c=P^{-1}\sum_i p_iw_ir_i.}
#'    It only places the nodes.
#' 2. One effect: the trapezoidal rule with nodes \eqn{c+kh}. For an integrand analytic in a strip of half width \eqn{d} its
#'    error is of order \eqn{e^{-2\pi d/h}}, and for a normal factor of SD \eqn{\sigma} of order
#'    \eqn{e^{-2\pi^2\sigma^2/h^2}}. Normal probabilities of row \eqn{i} change on the scale \eqn{1/|w_i|}. Therefore
#'    \deqn{h=\min\{.84P^{-1/2},.7/\max_i|w_i|\}.}
#'    `.line_average()` adds nodes on each side until every integrand decreases and is below
#'    \eqn{e^{-20}} of its maximum.
#' 3. Several effects: \eqn{w_i^\top z} depends on the projection of \eqn{z} on the span of the rows. `.effect_basis()` has its
#'    orthonormal basis \eqn{B}, and the other directions integrate to one. With nodes \eqn{u_t} of the standard normal and
#'    \eqn{z=c+Lu}, \eqn{LL^\top=P^{-1}}, `.lattice_average()` averages the importance ratios
#'    \deqn{e^{l_s(z_t)}|L|\,\varphi(z_t)/\varphi(u_t).}
#'    The probabilities of \eqn{u_t} are the fractional parts of \eqn{t\sqrt{p_j}} with primes \eqn{p_j}, shifted by draw. After
#'    the first 64 nodes \eqn{c} and \eqn{LL^\top} are the weighted moments of the nodes, unless more than half of them
#'    are effective. Four interleaved parts of the nodes
#'    give the standard error, and draws with an error above .05 double their nodes up to 4096.
#'
#' @section What must not change:
#' All columns of `log_lik` use the same nodes. The nodes never use or change the random number generator of the session.
#'
#' @section Decisions:
#' `2027-01-01-loo-averages-over-effects`
#'
#' @section Checks:
#' `tests/testthat/test-averaged-loglik.R`
#'
#' @param log_lik,residual,loadings,weights Arguments of `bt_averaged_loglik()`.
#' @return Log averages and standard errors.
#' @name bt_averaged_loglik
#' @noRd
NULL

#' Average a likelihood over normal effects
#'
#' Integrate shared standard normal effects out of a likelihood at each posterior draw.
#' Leave-one-out scores of models with random effects use these averages.
#'
#' @param log_lik A function of `z` and `draw` that returns log-likelihoods: a vector, or a matrix with
#'   one column per likelihood. Row `k` has the likelihood of draw `draw[k]` if its effects are `z[k, ]`.
#' @param residual Draws by rows: outcomes minus their means without the effects, divided by their SDs.
#' @param loadings An array of draws by rows by effects, or a matrix for one effect: the change of the mean
#'   of a row with an effect, divided by the SD of the row.
#' @param weights Likelihood powers of the rows, one by default.
#'
#' @details
#' `residual`, `loadings` and `weights` describe a normal approximation to the likelihood. They only place the nodes of the
#' numerical integration, so the likelihood can have any form. The approximation should have the location and width of the
#' likelihood as a function of the effects. Likelihoods in several columns share the nodes, for example with and
#' without one of the rows.
#'
#' One effect uses the trapezoidal rule. Its step resolves normal densities and probabilities of every row, and the nodes
#' extend until the integrand is negligible. Several effects use a lattice of 512 to 4096 points,
#' and `error` is the standard error of each log average. Only effects that change the mean of a row are integrated.
#'
#' @returns A list with `values`, a matrix of log averages with one row per draw and one column per
#' likelihood, and `error`, a matrix of their standard errors, or zeros for one effect.
#'
#' @seealso [bt_group_loglik()] for generalized linear models.
#'
#' @examples
#' # Three outcomes share a normal effect with an SD of .5 or 1.
#' y <- c(.2, .8, .5)
#' sd <- c(.5, 1)
#' log_lik <- function(z, draw) {
#'   rowSums(sapply(y, function(value) dnorm(value, sd[draw] * z[, 1], .3, log = TRUE)))
#' }
#' bt_averaged_loglik(log_lik, matrix(y / .3, 2, 3, byrow = TRUE), matrix(sd / .3, 2, 3))$values
bt_averaged_loglik <- function(log_lik, residual, loadings, weights = NULL) {
  if (!is.function(log_lik)) .model_stop("Supply the likelihood as a function of the effects and the draws.")
  if (!is.matrix(residual) || !is.numeric(residual) || !nrow(residual) || any(!is.finite(residual))) {
    .model_stop("Supply 'residual' as a matrix of draws by rows.")
  }
  if (is.matrix(loadings)) dim(loadings) <- c(dim(loadings), 1L)
  if (!is.numeric(loadings) || length(dim(loadings)) != 3L || !identical(dim(loadings)[1:2], dim(residual)) || any(!is.finite(loadings))) {
    .model_stop("Supply 'loadings' as an array of draws by rows by effects.")
  }
  n <- nrow(residual)
  if (is.null(weights)) weights <- rep(1, ncol(residual))
  if (!is.numeric(weights) || length(weights) != ncol(residual) || any(!is.finite(weights) | weights < 0)) {
    .model_stop("Supply one nonnegative weight per row.")
  }
  evaluate <- function(z, draw) {
    value <- log_lik(z, draw)
    if (!is.matrix(value)) value <- matrix(value, length(draw))
    if (!is.numeric(value) || nrow(value) != length(draw) || anyNA(value) || any(value == Inf)) {
      .model_stop("The likelihood needs one row of values per draw, without missing or infinite ones.")
    }
    value
  }
  basis <- if (dim(loadings)[3L] == 1L) list(matrix(1, n, 1L)) else .effect_basis(loadings)
  if (!length(basis)) {
    value <- evaluate(matrix(0, n, dim(loadings)[3L]), seq_len(n))
    return(list(values = value, error = 0 * value))
  }
  r <- length(basis)
  W <- lapply(basis, function(b) {
    out <- 0
    for (j in seq_len(ncol(b))) out <- out + loadings[, , j] * b[, j]
    matrix(out, n)
  })
  product <- function(x, y) drop((x * y) %*% weights)
  if (r == 1L) {
    precision <- 1 + product(W[[1L]], W[[1L]])
    largest <- do.call(pmax, c(list(0), lapply(seq_len(ncol(residual)), function(i) abs(W[[1L]][, i]))))
    value <- .line_average(function(z, draw) evaluate(basis[[1L]][draw, , drop = FALSE] * z, draw),
                           product(W[[1L]], residual) / precision, pmin(.84 / sqrt(precision), .7 / largest))
    return(list(values = value, error = 0 * value))
  }
  P <- array(0, c(n, r, r))
  b <- matrix(0, n, r)
  for (i in seq_len(r)) {
    b[, i] <- product(W[[i]], residual)
    for (j in seq_len(i)) P[, i, j] <- P[, j, i] <- product(W[[i]], W[[j]]) + (i == j)
  }
  # P = CC' gives the root L = C'^-1 of its inverse.
  root <- aperm(.inverse_lower(.row_cholesky(P)), c(1L, 3L, 2L))
  center <- matrix(0, n, r)
  for (k in seq_len(r)) {
    half <- rowSums(matrix(root[, , k], n) * b)
    center <- center + matrix(root[, , k], n) * half
  }
  .lattice_average(function(u, draw) {
    z <- 0
    for (i in seq_len(r)) z <- z + basis[[i]][draw, , drop = FALSE] * u[, i]
    evaluate(z, draw)
  }, center, root)
}

# See `bt_averaged_loglik()` for the model and derivation.
.log_add <- function(x, y) {
  largest <- pmax(x, y)
  use <- is.finite(largest)
  largest[use] <- largest[use] + log1p(exp(-abs(x[use] - y[use])))
  largest
}

.line_average <- function(log_lik, center, step) {
  term <- function(z, draw) log_lik(z, draw) - .5 * z^2
  sum <- best <- start <- term(center, seq_along(center))
  for (side in c(-1, 1)) {
    draw <- seq_along(center)
    last <- start
    k <- 0
    while (length(draw)) {
      k <- k + 1
      if (k > 50000) .model_stop("The likelihood is too narrow for its average over an effect.", "bt_quadrature_unavailable")
      now <- term(center[draw] + side * k * step[draw], draw)
      sum[draw, ] <- .log_add(sum[draw, , drop = FALSE], now)
      best[draw, ] <- pmax(best[draw, , drop = FALSE], now)
      more <- rowSums(now > best[draw, , drop = FALSE] - 20 | now > last) > 0
      last <- now[more, , drop = FALSE]
      draw <- draw[more]
    }
  }
  sum + log(step) - .5 * log(2 * pi)
}

# Orthonormal directions of the effects that change the mean of a row, by draw. Zero if a draw lacks the direction.
.effect_basis <- function(loadings) {
  d <- dim(loadings)
  basis <- list()
  for (i in seq_len(d[2L])) {
    v <- matrix(loadings[, i, ], d[1L], d[3L])
    size <- rowSums(v^2)
    for (pass in 1:2) for (b in basis) v <- v - rowSums(v * b) * b
    left <- rowSums(v^2)
    use <- left > 1e-12 * size
    if (!any(use)) next
    v <- v / sqrt(left)
    v[!use, ] <- 0
    basis[[length(basis) + 1L]] <- v
    if (length(basis) == d[3L]) break
  }
  basis
}

# Cholesky factors of an array of matrices, and their inverses
.row_cholesky <- function(S) {
  L <- array(0, dim(S))
  for (j in seq_len(dim(S)[2L])) for (i in j:dim(S)[2L]) {
    v <- S[, i, j]
    for (k in seq_len(j - 1L)) v <- v - L[, i, k] * L[, j, k]
    L[, i, j] <- if (i == j) sqrt(pmax(v, .Machine$double.xmin)) else v / L[, j, j]
  }
  L
}

.inverse_lower <- function(L) {
  X <- array(0, dim(L))
  for (j in seq_len(dim(L)[2L])) for (i in j:dim(L)[2L]) {
    v <- as.numeric(i == j)
    for (k in seq_len(i - 1L)) v <- v - L[, i, k] * X[, k, j]
    X[, i, j] <- v / L[, i, i]
  }
  X
}

.first_primes <- function(n) {
  out <- 2L
  x <- 3L
  while (length(out) < n) {
    if (all(x %% out != 0L)) out <- c(out, x)
    x <- x + 2L
  }
  out
}

.lattice_average <- function(log_lik, center, root, tolerance = .05, nodes = c(64L, 512L, 1024L, 2048L, 4096L)) {
  r <- ncol(center)
  slope <- sqrt(.first_primes(2L * r))
  draw <- seq_len(nrow(center))
  values <- error <- NULL
  for (size in nodes) {
    n <- length(draw)
    log_det <- 0
    for (i in seq_len(r)) log_det <- log_det + log(root[, i, i])
    Z <- array(0, c(n, r, size))
    terms <- NULL
    for (k in seq_len(size)) {
      # Shifts by draw and by the four parts
      x <- outer(draw, slope[r + seq_len(r)]) + rep(k * slope[seq_len(r)], each = n)
      u <- stats::qnorm(pmin(pmax(x - floor(x), 1e-12), 1 - 1e-12))
      z <- center
      for (j in seq_len(r)) z <- z + matrix(root[, , j], n) * u[, j]
      now <- log_lik(z, draw) + log_det + .5 * rowSums(u^2 - z^2)
      if (is.null(terms)) terms <- array(0, c(n, ncol(now), size))
      terms[, , k] <- now
      Z[, , k] <- z
    }
    if (is.null(values)) values <- error <- matrix(0, n, dim(terms)[2L])
    poor <- logical(n)
    for (s in seq_len(dim(terms)[2L])) {
      x <- matrix(terms[, s, ], n)
      largest <- do.call(pmax, lapply(seq_len(size), function(k) x[, k]))
      if (any(largest == -Inf)) .model_stop("The average of a likelihood over the effects is not representable.")
      weight <- exp(x - largest)
      parts <- vapply(0:3, function(p) rowMeans(weight[, seq_len(size) %% 4L == p, drop = FALSE]), numeric(n))
      dim(parts) <- c(n, 4L)
      mean <- rowMeans(parts)
      values[draw, s] <- largest + log(mean)
      error[draw, s] <- sqrt(rowSums((parts - mean)^2) / 12) / mean
      poor <- poor | error[draw, s] > tolerance
      if (s == 1L) first <- weight / (size * mean)
    }
    if (size > nodes[1L] && !any(poor) || size == nodes[length(nodes)]) break
    if (size == nodes[1L]) poor[] <- TRUE
    # The next nodes follow the moments of the first likelihood, unless the last ones did well.
    # Few effective nodes keep more of the last covariance.
    moment <- function(i) rowSums(first * matrix(Z[, i, ], n))
    last <- center
    center <- matrix(vapply(seq_len(r), moment, numeric(n)), n)
    effective <- 1 / rowSums(first^2)
    share <- ifelse(effective > size / 2, 0, effective / (effective + 10 * r))
    S <- array(0, dim(root))
    for (i in seq_len(r)) for (j in seq_len(i)) {
      old <- rowSums(matrix(root[, i, ], n) * matrix(root[, j, ], n))
      new <- rowSums(first * matrix(Z[, i, ], n) * matrix(Z[, j, ], n)) - center[, i] * center[, j]
      S[, i, j] <- S[, j, i] <- share * new + (1 - share) * old
    }
    center[share == 0, ] <- last[share == 0, ]
    root <- .row_cholesky(S)[poor, , , drop = FALSE]
    center <- center[poor, , drop = FALSE]
    draw <- draw[poor]
  }
  list(values = values, error = error)
}
