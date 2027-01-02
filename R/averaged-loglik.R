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
#'    `.line_sums()` adds nodes on each side until every integrand decreases and is below \eqn{e^{-20}} of its maximum. Further peaks beyond a deeper
#'    valley would be missed. More columns of `weights` than likelihoods announce them, and `.line_average()` then also looks at 150 points within 6.5 SDs of each
#'    further working law. If one is not negligible the nodes extend to it.
#'    The even and the odd nodes are two rules with the step \eqn{2h}. `.line_average()` halves \eqn{h} while the logarithms of the two sums
#'    differ by more than .01, at most 12 times, and half of this difference is the returned error. The two rules can agree by chance if the step is
#'    wider than the peaks of the likelihood. Therefore the rows have to contain the scale of the narrowest observation, and with further laws the rules have to
#'    agree for two steps in a row.
#' 3. Several effects: \eqn{w_i^\top z} depends on the projection of \eqn{z} on the span of the rows. `.effect_basis()` has its
#'    orthonormal basis \eqn{B} at each draw, and the other directions integrate to one. It eliminates the rows with the largest remaining entry as the pivot and a bound of the
#'    rounding error of every entry (`bt::echelon_rows()` in C++). Only an entry within its bound is zero, so that no direction is lost because it is small. Draws with one
#'    direction use step 2 also if others have more. With nodes \eqn{u_t} of the standard normal and
#'    \eqn{z=c+Lu}, where \eqn{LL^\top=P^{-1}} at first, `.lattice_average()` averages importance ratios.
#'    The nodes come from a mixture of normal laws \eqn{q_m=N(c_m,s_m^2L_mL_m^\top)} with shares \eqn{\pi_m} of the nodes, and the ratios use its density,
#'    \deqn{e^{l_s(z_t)}\varphi(z_t)\Big/\sum_m\pi_mq_m(z_t).}
#'    The working model of each column of `weights` has \eqn{n} nodes, at first 64 for one column. Its copy with \eqn{s^2=1+3/\sqrt r} has \eqn{n/4}, because
#'    likelihoods with publication weights can have wider tails, and the averages would then be too small by more than their standard error shows.
#'    The variance of the log ratio of these two laws does not grow with \eqn{r}. The distribution \eqn{N(0,I)} of the effects also has \eqn{n/4} nodes, so
#'    that the ratios stay bounded for a bounded likelihood. The probabilities of \eqn{u_t} are the fractional parts of \eqn{t\sqrt{p_j}} with primes \eqn{p_j},
#'    with an irregular shift for each draw, law and number of nodes (`.lattice_shift()`), so that the errors average out over draws. Every node
#'    \eqn{c+sLu} comes with \eqn{c-sLu}, which cancels the odd terms around the center of a law.
#'    The densities \eqn{q_m} have integral one. `.lattice_controls()` regresses the ratios on \eqn{q_m(z_t)/\sum_l\pi_lq_l(z_t)-1}, which have
#'    mean zero, so that the average of a normal likelihood with the law \eqn{q_m} is exact up to the ridge \eqn{10^{-8}} of the regression. The values without the regression are used if their error is smaller
#'    or if the regression removes more than 90 percent of the average.
#'    Eight interleaved parts of the nodes give the standard error. Draws with an error above .03 get 256, 1024, 2048 and 4096 nodes.
#'    The parts cannot show a region that all nodes miss. If the trace of \eqn{P^{-1}} is above 1.5, the working model leaves several effects
#'    near their distribution, and the first nodes are 512. They are 1024 if it leaves the location of a row without a power more than 1.5 of its units wide.
#'    Such a row stands for a deleted estimate that is published with others, and its publication probability can change within a small part of this width.
#'    Before that, a law with few effective nodes gets the weighted moments of the nodes for its likelihood.
#'    Many nodes do not replace a law in a rare region that holds a relevant part of the average. Columns of `weights` beyond the likelihoods add such laws
#'    \eqn{q_m}, which `bt_effect_law()` finds from its `starts`. Laws of a draw that are nearly equal (`.same_law()`) count once.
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
#'   because the first nodes follow these powers. Columns after the ones of the likelihoods describe further regions in which a likelihood can be large.
#'
#' @details
#' `residual`, `loadings` and `weights` describe a normal approximation to the likelihood. They only place the nodes of the
#' numerical integration, so the likelihood can have any form. The rows must include every effect that the likelihood depends on, if needed
#' with the weight zero. The approximation should have the location and width of the
#' likelihood as a function of the effects. Multiply correlated rows by the inverse of a Cholesky factor of their covariance first.
#' Likelihoods in several columns share the nodes, for example with and without some of the rows.
#'
#' One effect uses the trapezoidal rule. Its step resolves normal densities and probabilities of every row, and the nodes
#' extend until the integrand is negligible. Rows with the weight zero count for the step. The step is halved, up to 12 times, while the even and the odd nodes
#' give averages that differ by more than one percent. The result is accurate if the step at first is not much wider than the peaks of the likelihood.
#' Supply rows with the scale of the narrowest observations, with the weight zero if they are not normal. Any number of effects is possible. Several effects use a lattice of points, more of them
#' while the error is above .03, and `error` is the standard error of each log average. It cannot show a region that all nodes miss.
#' [bt_effect_law()] improves the approximation for likelihoods that are not normal, and adds the regions in its `starts`. Use it for publication probabilities of several results.
#'
#' @returns A list with `values`, a matrix of log averages with one row per draw and one column per
#' likelihood, and `error`, a matrix of their standard errors, or for one effect half of the difference between
#' the averages over the even and the odd nodes. A likelihood that is zero at all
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
  columns <- NULL
  most <- if (is.matrix(weights)) ncol(weights) else Inf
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
    if (ncol(value) != columns || columns > most) .model_stop("The likelihood needs the same number of columns at all effects, and a column of 'weights' for each.")
    value
  }
  basis <- if (dim(loadings)[3L] == 1L) list(matrix(1, n, 1L)) else .effect_basis(list(loadings))
  if (!length(basis)) {
    value <- evaluate(matrix(0, n, dim(loadings)[3L]), seq_len(n))
    return(list(values = value, error = matrix(0, n, ncol(value))))
  }
  # Each draw has the method for its own number of directions.
  several <- .basis_rank(basis, n) > 1L
  if (any(several) && !all(several)) {
    parts <- lapply(split(seq_len(n), several), function(at) {
      c(list(at = at), bt_averaged_loglik(function(z, draw) evaluate(z, at[draw]), residual[at, , drop = FALSE], loadings[at, , , drop = FALSE],
                                          if (is.finite(most)) weights else weights[, 1L]))
    })
    order <- order(unlist(lapply(parts, `[[`, "at")))
    return(lapply(c(values = "values", error = "error"), function(x) do.call(rbind, lapply(unname(parts), `[[`, x))[order, , drop = FALSE]))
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
    return(.line_average(function(z, draw) evaluate(basis[[1L]][draw, , drop = FALSE] * z, draw),
                           product(W[[1L]], residual) / precision, 1 / sqrt(precision), .7 / largest))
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
  # A likelihood that leaves several effects near their distribution can differ in a region that few nodes do not show.
  nodes <- ifelse(do.call(pmax, lapply(working, function(law) rowSums(law$root^2))) > 1.5, 512L, 64L)
  # The same holds for rows that the law leaves much wider than their scale, as deleted estimates of a publication.
  for (s in seq_len(ncol(weights))) for (i in which(weights[, s] == 0)) {
    wide <- 0
    for (k in seq_len(r)) {
      projected <- 0
      for (j in seq_len(r)) projected <- projected + W[[j]][, i] * working[[s]]$root[, j, k]
      wide <- wide + projected^2
    }
    nodes[wide > 1.5^2] <- 1024L
  }
  # Equal laws of a draw share their nodes. The number of the law of each column:
  own <- matrix(seq_len(ncol(weights)), n, ncol(weights), byrow = TRUE)
  for (s in seq_len(ncol(weights))[-1L]) for (j in rev(seq_len(s - 1L))) own[.same_law(working[[j]], working[[s]]) & own[, j] == j, s] <- j
  # Parts of the draws limit the memory.
  sets  <- unlist(lapply(split(seq_len(n), c(list(nodes), as.data.frame(own)), drop = TRUE), function(at) split(at, (seq_along(at) - 1L) %/% max(500L, 50000L %/% max(10L, r)))), FALSE)
  parts <- lapply(sets, function(at) {
    take <- function(law) .normal_law(law$center[at, , drop = FALSE], law$root[at, , , drop = FALSE], law$inverse[at, , , drop = FALSE])
    .lattice_average(function(u, draw) {
      z <- 0
      for (i in seq_len(r)) z <- z + basis[[i]][at[draw], , drop = FALSE] * u[, i]
      evaluate(z, at[draw])
    }, lapply(working, take)[unique(own[at[1L], ])], match(own[at[1L], ], unique(own[at[1L], ])), if (nodes[at[1L]] > 64L) nodes[at[1L]] else c(64L, 256L))
  })
  order <- order(unlist(sets))
  list(values = do.call(rbind, lapply(parts, `[[`, "values"))[order, , drop = FALSE], error = do.call(rbind, lapply(parts, `[[`, "error"))[order, , drop = FALSE])
}

# See `bt_averaged_loglik()` for the model and derivation.
.log_pair <- function(x, y) {
  largest <- pmax(x, y)
  use <- is.finite(largest)
  largest[use] <- largest[use] + log1p(exp(-abs(x[use] - y[use])))
  largest
}

# Logarithms of the sums of exp(term) over the even and the odd multiples of `step` from `center`, by draw and column, and the numbers of steps
# to each side until every integrand is negligible and at least `reach` steps
.line_sums <- function(term, center, step, reach = matrix(0, length(center), 2L)) {
  best <- start <- term(center, seq_along(center))
  # A sum is exp(level) * total, with a new level if an integrand rises far above it.
  level <- pmax(start, -.Machine$double.xmax)
  total <- list((start > -Inf) + 0, 0 * level)
  size  <- matrix(0, length(center), 2L)
  for (side in 1:2) {
    draw <- seq_along(center)
    last <- start
    k <- 0
    while (length(draw)) {
      k <- k + 1
      if (k > 50000) .model_stop("The likelihood is too narrow for its average over an effect.", "bt_quadrature_unavailable")
      now <- term(center[draw] + c(-1, 1)[side] * k * step[draw], draw)
      part <- now - level[draw, , drop = FALSE]
      if (any(part > 100)) {
        high <- part > 100
        for (j in 1:2) total[[j]][draw, ][high] <- total[[j]][draw, ][high] * exp(-part[high])
        level[draw, ][high] <- now[high]
        part[high] <- 0
      }
      own <- k %% 2L + 1L
      total[[own]][draw, ] <- total[[own]][draw, , drop = FALSE] + exp(part)
      best[draw, ] <- pmax(best[draw, , drop = FALSE], now)
      size[draw, side] <- k
      more <- k < reach[draw, side] | rowSums(now > best[draw, , drop = FALSE] - 20 | now > last) > 0
      last <- now[more, , drop = FALSE]
      draw <- draw[more]
    }
  }
  list(even = log(total[[1L]]) + level, odd = log(total[[2L]]) + level, size = size, best = best)
}

# `centers` and `sds` have the working laws in columns, first the ones of the likelihoods. `resolution` is the largest step for the rows.
.line_average <- function(log_lik, centers, sds, resolution, tolerance = .01) {
  term   <- function(z, draw) log_lik(z, draw) - .5 * z^2
  center <- centers[, 1L]
  step   <- pmin(.84 * do.call(pmin, as.data.frame(sds)), resolution)
  draw   <- seq_along(center)
  sums   <- .line_sums(term, center, step)
  # More laws than likelihoods show that the likelihood can have several peaks. Look for values outside the nodes that are not negligible.
  more <- seq_len(ncol(centers))[-seq_len(max(1L, if (ncol(centers) > 1L) ncol(sums$even)))]
  if (length(more)) {
    reach <- 0 * sums$size
    for (s in more) for (x in seq(-6.5, 6.5, length.out = 150L)) {
      steps <- (centers[, s] + x * sds[, s] - center) / step
      at    <- which(steps < -sums$size[, 1L] | steps > sums$size[, 2L])
      if (!length(at)) next
      now   <- term((centers[, s] + x * sds[, s])[at], at)
      found <- at[rowSums(now > sums$best[at, , drop = FALSE] - 20) > 0]
      side  <- cbind(found, ifelse(steps[found] < 0, 1L, 2L))
      reach[side] <- pmax(reach[side], ceiling(abs(steps[found])))
    }
    again <- which(rowSums(reach) > 0)
    if (length(again)) {
      new <- .line_sums(function(z, draw) term(z, again[draw]), center[again], step[again], reach[again, , drop = FALSE])
      for (x in names(new)) sums[[x]][again, ] <- new[[x]]
    }
  }
  even  <- sums$even
  odd   <- sums$odd
  lower <- center - sums$size[, 1L] * step
  steps <- rowSums(sums$size)
  # The two rules can agree by chance if the step is wider than a peak. Without the scale of every peak they have to agree twice.
  agree <- numeric(length(center))
  need  <- if (length(more)) 2 else 1
  values <- error <- matrix(0, length(center), ncol(even))
  for (halving in 0:12) {
    # Two averages with twice the step. Their mean has a much smaller error than their difference for a smooth integrand.
    both <- .log_pair(even, odd)
    difference <- abs(even - odd)
    difference[both == -Inf] <- 0
    values[draw, ] <- both + log(step) - .5 * log(2 * pi)
    error[draw, ]  <- difference / 2
    agree[draw] <- ifelse(rowSums(difference > tolerance) > 0, 0, agree[draw] + 1)
    poor <- which(agree[draw] < need)
    if (!length(poor) || halving == 12L) break
    draw  <- draw[poor]
    lower <- lower[poor]
    steps <- steps[poor]
    step  <- step[poor]
    # The new nodes are between the old ones.
    even <- both[poor, , drop = FALSE]
    odd  <- even - Inf
    for (k in seq_len(max(steps))) {
      at <- which(steps >= k)
      odd[at, ] <- .log_pair(odd[at, , drop = FALSE], term(lower[at] + (k - .5) * step[at], draw[at]))
    }
    step  <- step / 2
    steps <- 2 * steps
  }
  list(values = values, error = error)
}

# Orthonormal directions of the effects that change the mean of a row, as matrices of draws by effects. Draws with fewer directions have zeros
# in the last ones. `loadings` is a list of arrays of draws by rows by effects.
.effect_basis <- function(loadings) {
  for (i in seq_along(loadings)) storage.mode(loadings[[i]]) <- "double"
  directions <- .Call(C_bt_effect_basis, loadings)
  size <- dim(directions)
  basis <- lapply(seq_len(size[3L]), function(k) matrix(directions[, , k], size[1L]))
  basis[vapply(basis, function(b) any(b != 0), TRUE)]
}

# The number of directions of each draw
.basis_rank <- function(basis, n) Reduce(`+`, lapply(basis, function(b) rowSums(b != 0) > 0), integer(n))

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
.row_product <- function(M, x) .Call(C_bt_row_product, M, x)

# Normal laws by draw: the mean, a root of the covariance and its inverse
.normal_law <- function(center, root, inverse) {
  log_det <- 0
  for (i in seq_len(ncol(center))) log_det <- log_det + log(root[, i, i])
  list(center = center, root = root, inverse = inverse, log_det = log_det)
}

# Draws for which two normal laws are nearly equal
.same_law <- function(x, y) {
  r <- ncol(x$center)
  distance <- rowSums(.row_product(x$inverse, y$center - x$center)^2)
  for (i in seq_len(r)) distance <- distance + rowSums((.row_product(x$inverse, matrix(y$root[, , i], ncol = r)) - rep(seq_len(r) == i, each = nrow(x$center)))^2)
  distance < .1
}

# Mean over the nodes by draw, and its standard error from interleaved parts
.lattice_mean <- function(x, part) {
  m <- max(part)
  parts <- vapply(seq_len(m), function(p) rowMeans(x[, part == p, drop = FALSE]), numeric(nrow(x)))
  dim(parts) <- c(nrow(x), m)
  mean <- rowMeans(parts)
  list(mean = mean, error = sqrt(rowSums((parts - mean)^2) / (m * (m - 1))))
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

# `own` has the number of the law of each likelihood. Other laws only add nodes.
.lattice_average <- function(log_lik, laws, own, first, tolerance = .03) {
  n <- nrow(laws[[1L]]$center)
  r <- ncol(laws[[1L]]$center)
  nodes <- c(first, setdiff(c(1024L, 2048L, 4096L), first))
  slope <- sqrt(.first_primes(r))
  wide <- sqrt(1 + 3 / sqrt(r))
  draw <- seq_len(n)
  values <- error <- NULL
  for (stage in seq_along(nodes)) {
    n <- length(draw)
    m <- length(laws)
    # Each law has nodes, and fewer nodes of a wider copy and of the distribution of the effects (law 0).
    each <- 64L * ceiling(nodes[stage] / m / 64)
    component <- data.frame(law = c(rep(seq_len(m), 2L), 0L), scale = c(rep(c(1, wide), each = m), 1), size = c(rep(each, m), rep(each / 4, m + 1L)))
    size <- sum(component$size)
    # Nodes come in pairs c + sLu and c - sLu.
    pairs <- do.call(rbind, lapply(seq_len(nrow(component)), function(k) cbind(component = k, pair = seq_len(component$size[k] / 2L))))
    part <- rep((pairs[, "pair"] - 1L) %% 8L + 1L, each = 2L)
    visit <- function(use, f) {
      for (k in seq_len(nrow(component))) {
        law <- component$law[k]
        shift <- .lattice_shift(draw[use], k, size, r)
        center <- if (law) laws[[law]]$center[use, , drop = FALSE] else 0
        root <- if (law) laws[[law]]$root[use, , , drop = FALSE]
        for (row in which(pairs[, "component"] == k)) {
          x <- shift + rep(pairs[row, "pair"] * slope, each = length(use))
          u <- component$scale[k] * stats::qnorm(pmin(pmax(x - floor(x), 1e-12), 1 - 1e-12))
          step <- if (law) .row_product(root, u) else u
          for (side in 1:2) f(2L * (row - 1L) + side, center + if (side == 1L) step else -step, law, rowSums(u^2))
        }
      }
    }
    # 'relative' has the densities of the laws divided by the one of the mixture.
    terms <- NULL
    relative <- array(0, c(n, size, m))
    visit(seq_len(n), function(at, z, law, own) {
      prior <- .5 * rowSums(z^2)
      square <- lapply(seq_len(m), function(j) if (j == law) own else rowSums(.row_product(laws[[j]]$inverse, z - laws[[j]]$center)^2))
      density <- lapply(seq_len(nrow(component)), function(k) {
        j <- component$law[k]
        log(component$size[k] / size) - if (j) laws[[j]]$log_det + r * log(component$scale[k]) + .5 * square[[j]] / component$scale[k]^2 else prior
      })
      total <- Reduce(.log_pair, density)
      for (j in seq_len(m)) relative[, at, j] <<- exp(density[[j]] - total) * size / each
      now <- log_lik(z, draw) - prior - total
      if (is.null(terms)) terms <<- array(0, c(n, ncol(now), size))
      terms[, , at] <<- now
    })
    controls <- .lattice_controls(relative - 1)
    columns <- dim(terms)[2L]
    if (is.null(values)) {
      values <- error <- matrix(0, n, columns)
      own <- if (length(own) == 1L) rep(1L, columns) else own[seq_len(columns)]
    }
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
      plain <- .lattice_mean(weight, part)
      # The laws of the nodes have known integrals. Their regression makes the average of a normal likelihood exact.
      fitted <- .lattice_mean(weight - controls(weight - mean), part)
      use <- fitted$error < plain$error & fitted$mean > .1 * mean
      value <- ifelse(use, fitted$mean, plain$mean)
      values[draw, s] <- ifelse(zero, -Inf, largest + log(value))
      error[draw, s] <- ifelse(use, fitted$error, plain$error) / value
      poor <- poor | error[draw, s] > tolerance
      shares[[s]] <- weight / (size * mean)
    }
    if (!any(poor) || stage == length(nodes)) break
    # A law with many effective nodes stays. Others get the moments of their likelihood, and keep more of the last covariance
    # if there are few effective nodes.
    use <- which(poor)
    last <- laws
    take <- function(law) .normal_law(law$center[use, , drop = FALSE], law$root[use, , , drop = FALSE], law$inverse[use, , , drop = FALSE])
    laws <- lapply(seq_len(columns), function(s) {
      law <- take(last[[own[s]]])
      effective <- 1 / rowSums(shares[[s]][use, , drop = FALSE]^2)
      bad <- which(effective * m < .2 * size & error[draw[use], s] > tolerance / 2)
      if (!length(bad)) return(law)
      share <- shares[[s]][use[bad], , drop = FALSE]
      first <- matrix(0, length(bad), r)
      second <- array(0, c(length(bad), r, r))
      visit(use[bad], function(at, z, law, own) {
        w <- share[, at]
        first <<- first + w * z
        for (i in seq_len(r)) second[, , i] <<- second[, , i] + w * z[, i] * z
      })
      new <- effective[bad] / (effective[bad] + 10 * r)
      for (i in seq_len(r)) for (j in seq_len(r)) {
        old <- rowSums(matrix(law$root[bad, i, ], length(bad)) * matrix(law$root[bad, j, ], length(bad)))
        second[, i, j] <- new * (second[, i, j] - first[, i] * first[, j]) + (1 - new) * old
      }
      root <- .row_cholesky(second)
      law$center[bad, ] <- first
      law$root[bad, , ] <- root
      law$inverse[bad, , ] <- .inverse_lower(root)
      .normal_law(law$center, law$root, law$inverse)
    })
    laws <- c(laws, lapply(last[setdiff(seq_len(m), own)], take))
    own  <- seq_len(columns)
    draw <- draw[use]
  }
  list(values = values, error = error)
}
