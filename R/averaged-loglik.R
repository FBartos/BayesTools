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
#'    \eqn{z=c+Lu}, where \eqn{LL^\top=P^{-1}} at first, `.lattice_average()` averages importance ratios.
#'    The nodes come from a mixture of \eqn{M} normal laws \eqn{q_m=N(c_m,L_mL_m^\top)}, and the ratios use its density,
#'    \deqn{e^{l_s(z_t)}\varphi(z_t)\Big/\frac1M\sum_mq_m(z_t).}
#'    One law is the distribution \eqn{N(0,I)} of the effects, so that the ratios stay bounded for a bounded likelihood. The others
#'    are first the working model of each column of `weights`, with 64 nodes each, and then have the weighted moments of the nodes for each
#'    likelihood, once with their covariance and once with three times this covariance. Without the wider laws the tails of a likelihood
#'    with publication weights are rarely sampled, and the averages are too small by more than their standard error shows. The probabilities of \eqn{u_t} are the fractional parts of \eqn{t\sqrt{p_j}} with primes \eqn{p_j}, with an irregular shift for each draw, law
#'    and number of nodes (`.lattice_shift()`), so that the errors average out over draws.
#'    The densities \eqn{q_m} have integral one. `.lattice_controls()` regresses the ratios on \eqn{q_m(z_t)/\frac1M\sum_mq_m(z_t)-1}, which have
#'    mean zero, so that the average of a normal likelihood with the law \eqn{q_m} is exact.
#'    Four interleaved parts of the nodes give the standard error, and draws with an error above .01 get 512 nodes, which double up to 4096 while the error is above .02.
#'
#' @section What must not change:
#' All columns of `log_lik` use the same nodes. Each column has its own law in the mixture, because the likelihood without some rows can be
#' much wider. The nodes never use or change the random number generator of the session.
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
#' @param weights Likelihood powers of the rows, one by default. A matrix has one column of powers per likelihood, for example
#'   with zeros for the rows that a likelihood lacks. Supply it if the likelihoods have different rows and there are several effects,
#'   because the first nodes follow these powers.
#'
#' @details
#' `residual`, `loadings` and `weights` describe a normal approximation to the likelihood. They only place the nodes of the
#' numerical integration, so the likelihood can have any form. The approximation should have the location and width of the
#' likelihood as a function of the effects. Multiply correlated rows by the inverse of a Cholesky factor of their covariance first.
#' Likelihoods in several columns share the nodes, for example with and without some of the rows.
#'
#' One effect uses the trapezoidal rule. Its step resolves normal densities and probabilities of every row, and the nodes
#' extend until the integrand is negligible. Several effects use a lattice of up to 4096 points,
#' and `error` is the standard error of each log average. Only effects that change the mean of a row are integrated.
#'
#' @returns A list with `values`, a matrix of log averages with one row per draw and one column per
#' likelihood, and `error`, a matrix of their standard errors, or zeros for one effect. A likelihood that is zero at all
#' nodes has the log average `-Inf`, as the positive part of a mean that is always negative. The approximation has to
#' place nodes where the likelihood is positive.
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
  columns <- if (is.matrix(weights)) ncol(weights)
  weights <- as.matrix(weights)
  if (!is.numeric(weights) || nrow(weights) != ncol(residual) || !ncol(weights) || any(!is.finite(weights) | weights < 0)) {
    .model_stop("Supply one nonnegative weight per row, or a matrix of weights with one column per likelihood.")
  }
  evaluate <- function(z, draw) {
    value <- log_lik(z, draw)
    if (!is.matrix(value) && length(value) == length(draw)) value <- matrix(value, length(draw))
    if (!is.matrix(value) || !is.numeric(value) || nrow(value) != length(draw) || !ncol(value) || anyNA(value) || any(value == Inf)) {
      .model_stop("The likelihood needs one row of values per draw, without missing or infinite ones.")
    }
    if (is.null(columns)) columns <<- ncol(value)
    if (ncol(value) != columns) .model_stop("The likelihood needs the same number of columns at all effects, one per column of 'weights'.")
    value
  }
  basis <- if (dim(loadings)[3L] == 1L) list(matrix(1, n, 1L)) else .effect_basis(loadings)
  if (!length(basis)) {
    value <- evaluate(matrix(0, n, dim(loadings)[3L]), seq_len(n))
    return(list(values = value, error = matrix(0, n, ncol(value))))
  }
  r <- length(basis)
  W <- lapply(basis, function(b) {
    out <- 0
    for (j in seq_len(ncol(b))) out <- out + loadings[, , j] * b[, j]
    matrix(out, n)
  })
  # one working model per column of weights
  product <- function(x, y) (x * y) %*% weights
  if (r == 1L) {
    precision <- 1 + product(W[[1L]], W[[1L]])
    largest <- do.call(pmax, c(list(0), lapply(seq_len(ncol(residual)), function(i) abs(W[[1L]][, i]))))
    value <- .line_average(function(z, draw) evaluate(basis[[1L]][draw, , drop = FALSE] * z, draw),
                           product(W[[1L]], residual)[, 1L] / precision[, 1L], pmin(.84 / sqrt(do.call(pmax, as.data.frame(precision))), .7 / largest))
    return(list(values = value, error = matrix(0, n, ncol(value))))
  }
  P <- lapply(seq_len(r), function(i) lapply(seq_len(i), function(j) product(W[[i]], W[[j]]) + (i == j)))
  b <- lapply(W, product, residual)
  working <- lapply(seq_len(ncol(weights)), function(s) {
    own <- array(0, c(n, r, r))
    for (i in seq_len(r)) for (j in seq_len(i)) own[, i, j] <- own[, j, i] <- P[[i]][[j]][, s]
    # P = CC' gives the root L = C'^-1 of its inverse.
    factor <- .row_cholesky(own)
    root <- aperm(.inverse_lower(factor), c(1L, 3L, 2L))
    .normal_law(.row_product(root, .row_product(aperm(root, c(1L, 3L, 2L)), matrix(vapply(b, function(x) x[, s], numeric(n)), n))), root, aperm(factor, c(1L, 3L, 2L)))
  })
  # Parts of the draws limit the memory for the nodes.
  parts <- lapply(split(seq_len(n), (seq_len(n) - 1L) %/% 5000L), function(at) {
    take <- function(law) .normal_law(law$center[at, , drop = FALSE], law$root[at, , , drop = FALSE], law$inverse[at, , , drop = FALSE])
    .lattice_average(function(u, draw) {
      z <- 0
      for (i in seq_len(r)) z <- z + basis[[i]][at[draw], , drop = FALSE] * u[, i]
      evaluate(z, at[draw])
    }, lapply(working, take))
  })
  list(values = do.call(rbind, lapply(parts, `[[`, "values")), error = do.call(rbind, lapply(parts, `[[`, "error")))
}

# See `bt_averaged_loglik()` for the model and derivation.
.log_pair <- function(x, y) {
  largest <- pmax(x, y)
  use <- is.finite(largest)
  largest[use] <- largest[use] + log1p(exp(-abs(x[use] - y[use])))
  largest
}

.line_average <- function(log_lik, center, step) {
  term <- function(z, draw) log_lik(z, draw) - .5 * z^2
  best <- start <- term(center, seq_along(center))
  # The sum is exp(level) * total, with a new level if an integrand rises far above it.
  level <- pmax(start, -.Machine$double.xmax)
  total <- (start > -Inf) + 0
  for (side in c(-1, 1)) {
    draw <- seq_along(center)
    last <- start
    k <- 0
    while (length(draw)) {
      k <- k + 1
      if (k > 50000) .model_stop("The likelihood is too narrow for its average over an effect.", "bt_quadrature_unavailable")
      now <- term(center[draw] + side * k * step[draw], draw)
      part <- now - level[draw, , drop = FALSE]
      if (any(part > 100)) {
        high <- part > 100
        total[draw, ][high] <- total[draw, ][high] * exp(-part[high])
        level[draw, ][high] <- now[high]
        part[high] <- 0
      }
      total[draw, ] <- total[draw, , drop = FALSE] + exp(part)
      best[draw, ] <- pmax(best[draw, , drop = FALSE], now)
      more <- rowSums(now > best[draw, , drop = FALSE] - 20 | now > last) > 0
      last <- now[more, , drop = FALSE]
      draw <- draw[more]
    }
  }
  log(total) + level + log(step) - .5 * log(2 * pi)
}

# Orthonormal directions of the effects that change the mean of a row, by draw. Draws with fewer directions have zeros in the last ones.
.effect_basis <- function(loadings) {
  d <- dim(loadings)
  basis <- list()
  rank <- integer(d[1L])
  for (i in seq_len(d[2L])) {
    v <- matrix(loadings[, i, ], d[1L], d[3L])
    size <- rowSums(v^2)
    for (pass in 1:2) for (b in basis) v <- v - rowSums(v * b) * b
    left <- rowSums(v^2)
    use <- left > 1e-12 * size & rank < d[3L]
    rank[use] <- rank[use] + 1L
    for (k in unique(rank[use])) {
      at <- which(use & rank == k)
      if (k > length(basis)) basis[[k]] <- matrix(0, d[1L], d[3L])
      basis[[k]][at, ] <- v[at, , drop = FALSE] / sqrt(left[at])
    }
    if (all(rank == d[3L])) break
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

# Products of matrices and vectors by draw
.row_product <- function(M, x) {
  out <- matrix(0, nrow(x), ncol(x))
  for (j in seq_len(ncol(x))) out <- out + matrix(M[, , j], nrow(x)) * x[, j]
  out
}

# Normal laws by draw: the mean, a root of the covariance and its inverse
.normal_law <- function(center, root, inverse) {
  log_det <- 0
  for (i in seq_len(ncol(center))) log_det <- log_det + log(root[, i, i])
  list(center = center, root = root, inverse = inverse, log_det = log_det)
}

# Mean over the nodes by draw, and its standard error from four interleaved parts
.lattice_mean <- function(x) {
  parts <- vapply(0:3, function(p) rowMeans(x[, seq_len(ncol(x)) %% 4L == p, drop = FALSE]), numeric(nrow(x)))
  dim(parts) <- c(nrow(x), 4L)
  mean <- rowMeans(parts)
  list(mean = mean, error = sqrt(rowSums((parts - mean)^2) / 12))
}

# The regression of values at the nodes on variables with mean zero, by draw
.lattice_controls <- function(x) {
  n <- dim(x)[1L]
  size <- dim(x)[2L]
  m <- dim(x)[3L]
  at <- lapply(seq_len(m), function(i) matrix(x[, , i], n))
  centered <- lapply(at, function(y) y - rowMeans(y))
  S <- array(0, c(n, m, m))
  for (i in seq_len(m)) for (j in seq_len(i)) S[, i, j] <- S[, j, i] <- rowMeans(centered[[i]] * centered[[j]]) + (i == j) * 1e-8
  inverse <- .inverse_lower(.row_cholesky(S))
  function(y) {
    b <- .row_product(inverse, matrix(vapply(centered, function(z) rowMeans(z * y), numeric(n)), n))
    b <- .row_product(aperm(inverse, c(1L, 3L, 2L)), b)
    out <- 0
    for (i in seq_len(m)) out <- out + b[, i] * at[[i]]
    out
  }
}

# Irregular shifts of the nodes by draw, law and number of nodes. Errors with regular shifts do not average out over draws.
.lattice_shift <- function(draw, law, size, r) {
  x <- sin(outer(draw * 12.9898 + law * 37.719 + size * 4.1414, seq_len(r) * 78.233, `+`)) * 43758.5453
  x - floor(x)
}

.lattice_average <- function(log_lik, laws, tolerance = .02, nodes = c(64L, 512L, 1024L, 2048L, 4096L)) {
  n <- nrow(laws[[1L]]$center)
  r <- ncol(laws[[1L]]$center)
  slope <- sqrt(.first_primes(r))
  draw <- seq_len(n)
  identity <- array(rep(diag(r), each = n), c(n, r, r))
  prior <- .normal_law(matrix(0, n, r), identity, identity)
  working <- laws
  values <- error <- NULL
  for (size in nodes) {
    n <- length(draw)
    # Nodes of a mixture of normal laws, with the prior for likelihoods that are wider than their law
    mixture <- c(laws, list(prior))
    each <- if (size == nodes[1L]) size else max(64L, 4L * ceiling(size / length(mixture) / 4))
    size <- each * length(mixture)
    Z <- array(0, c(n, r, size))
    controls <- array(0, c(n, size, length(laws)))
    terms <- NULL
    for (k in seq_len(size)) {
      t <- (k - 1L) %% each + 1L
      law <- mixture[[(k - 1L) %/% each + 1L]]
      if (t == 1L) shift <- .lattice_shift(draw, (k - 1L) %/% each, size, r)
      x <- shift + rep(t * slope[seq_len(r)], each = n)
      z <- law$center + .row_product(law$root, stats::qnorm(pmin(pmax(x - floor(x), 1e-12), 1 - 1e-12)))
      density <- lapply(mixture, function(law) -law$log_det - .5 * rowSums(.row_product(law$inverse, z - law$center)^2))
      total <- Reduce(.log_pair, density) - log(length(mixture))
      for (m in seq_along(laws)) controls[, k, m] <- exp(density[[m]] - total) - 1
      now <- log_lik(z, draw) - .5 * rowSums(z^2) - total
      if (is.null(terms)) terms <- array(0, c(n, ncol(now), size))
      terms[, , k] <- now
      Z[, , k] <- z
    }
    controls <- .lattice_controls(controls)
    columns <- dim(terms)[2L]
    if (is.null(values)) values <- error <- matrix(0, n, columns)
    poor <- logical(n)
    shares <- vector("list", columns)
    for (s in seq_len(columns)) {
      x <- matrix(terms[, s, ], n)
      largest <- do.call(pmax, lapply(seq_len(size), function(k) x[, k]))
      # A column can be zero at all nodes, as a part of a moment. Its average is zero.
      zero <- largest == -Inf
      x[zero, ] <- largest[zero] <- 0
      weight <- exp(x - largest)
      mean <- rowMeans(weight)
      plain <- .lattice_mean(weight)
      # The laws of the nodes have known integrals. Their regression makes the average of a normal likelihood exact.
      fitted <- .lattice_mean(weight - controls(weight - mean))
      use <- fitted$error < plain$error & fitted$mean > .1 * mean
      value <- ifelse(use, fitted$mean, plain$mean)
      values[draw, s] <- ifelse(zero, -Inf, largest + log(value))
      error[draw, s] <- ifelse(use, fitted$error, plain$error) / value
      # The errors of the first nodes are less certain.
      poor <- poor | error[draw, s] > if (is.null(working)) tolerance else tolerance / 2
      shares[[s]] <- weight / (size * mean)
    }
    if (!any(poor) || size >= nodes[length(nodes)]) break
    # The next laws have the moments of each likelihood. Few effective nodes keep more of the last covariance,
    # and a law that did well stays.
    laws <- lapply(seq_len(columns), function(s) {
      last <- laws[[min(s, length(laws))]]
      share <- shares[[s]][poor, , drop = FALSE]
      at <- function(i) matrix(Z[poor, i, ], sum(poor))
      effective <- 1 / rowSums(share^2)
      good <- error[draw[poor], s] < tolerance / 4
      new <- ifelse(good, 0, effective / (effective + 10 * r))
      center <- vapply(seq_len(r), function(i) rowSums(share * at(i)), numeric(sum(poor)))
      dim(center) <- c(sum(poor), r)
      S <- array(0, c(sum(poor), r, r))
      for (i in seq_len(r)) for (j in seq_len(i)) {
        old <- rowSums(matrix(last$root[poor, i, ], sum(poor)) * matrix(last$root[poor, j, ], sum(poor)))
        S[, i, j] <- S[, j, i] <- new * (rowSums(share * at(i) * at(j)) - center[, i] * center[, j]) + (1 - new) * old
      }
      center[good, ] <- last$center[poor, , drop = FALSE][good, ]
      root <- .row_cholesky(S)
      .normal_law(center, root, .inverse_lower(root))
    })
    # A wider copy of each law covers likelihoods with heavier tails than a normal one.
    laws <- c(laws, lapply(laws, function(law) .normal_law(law$center, sqrt(3) * law$root, law$inverse / sqrt(3))))
    working <- NULL
    prior <- lapply(list(center = prior$center, root = prior$root, inverse = prior$inverse), function(x) if (length(dim(x)) == 3L) x[poor, , , drop = FALSE] else x[poor, , drop = FALSE])
    prior$log_det <- 0
    draw <- draw[poor]
  }
  list(values = values, error = error)
}
