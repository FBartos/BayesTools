# Normal approximations to the law of effects given the likelihood of their rows.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Normal law of shared effects given a likelihood
#'
#' Places the nodes of `bt_averaged_loglik()` for several effects.
#'
#' @section Model and estimand of the normal law:
#' At each draw let \eqn{z\sim N(0,I_r)}. The rows have the locations \eqn{x_j=m_j^\top z} and the joint log likelihood
#' \eqn{l(x)=l_0(x)+f(x)}. The normal part \eqn{l_0} has independent rows \eqn{r_i\sim N(w_i^\top z,1)} with powers \eqn{p_i}, and can be
#' empty. The result is a normal law \eqn{N(c,P^{-1})} near the law of \eqn{z} with density proportional to \eqn{\varphi(z)e^{l(x)}}.
#' It only places nodes and is not an estimate.
#'
#' @section Derivation:
#' 1. Approximate \eqn{f} by \eqn{\sum_j(\nu_jx_j-\lambda_jx_j^2/2)}. Then
#'    \deqn{P=I+\sum_ip_iw_iw_i^\top+\sum_j\lambda_jm_jm_j^\top,\qquad Pc=\sum_ip_iw_ir_i+\sum_j\nu_jm_j,}
#'    and \eqn{x_j} has the mean \eqn{t_j=m_j^\top c} and variance \eqn{v_j=m_j^\top P^{-1}m_j} (`bt_effect_law` in C++).
#' 2. Expectation propagation: replace the term of row \eqn{j} by \eqn{f} along \eqn{x_j}, with the other locations at their means, which is
#'    `ratio(mean, step)`. Five Gauss-Hermite nodes of \eqn{N(t_j,v_j)} give the mean \eqn{t_j'} and variance \eqn{v_j'} of this law. The new
#'    term has the same moments,
#'    \deqn{\lambda_j\leftarrow\lambda_j+1/v_j'-1/v_j,\qquad\nu_j\leftarrow\nu_j+t_j'/v_j'-t_j/v_j.}
#'    The five nodes have no moments of a law far from \eqn{t_j}. If \eqn{|t_j'-t_j|>1.5\sqrt{v_j}} the term gets the slope and curvature of \eqn{f} at \eqn{t_j} instead,
#'    which is a Newton step. All rows are updated at once until no mean \eqn{t_j} moves by more than a tenth of its SD, at most `passes` times.
#'    An update that moves a mean by more than \eqn{1.5\max(2\sqrt{v_j},|m_j|)} is shortened by a common factor of all terms of the draw, at most 20 times, because the curvature of
#'    counts far above the mean is much larger than at the mean.
#' 3. If \eqn{P} is not positive definite the terms are halved, and dropped after three times.
#' 4. \eqn{P-I=LL^\top} gives \eqn{r} rows with the loadings \eqn{L^\top} and the residuals \eqn{L^{-1}Pc}, for which
#'    `bt_averaged_loglik()` has the same \eqn{P} and \eqn{c}. Pivots below \eqn{10^{-4}} are replaced by that value, or by zero if the slope is zero too. \eqn{v_j'/v_j} is at least .01, and
#'    terms with \eqn{v_j\le10^{-24}|m_j|^2} stay.
#'    A replaced pivot has no exact meaning. All rows are projected on the directions that change a location at their draw (`.effect_basis()`).
#' 5. A likelihood can be flat along every \eqn{x_j} at the means and still depend on them jointly, as a publication probability of the best of
#'    several results. \eqn{L} then lacks a direction. Therefore \eqn{r} more rows with the power zero span all \eqn{w_i} and \eqn{m_j}. If several effects
#'    change a location, each has the length of the largest projection of a \eqn{w_i} with the power zero, or one without such rows. For a single effect
#'    it has the length of the largest projection of any \eqn{w_i}, and at least eight without rows with the power zero, which is a step of less than .09 SDs of the effect.
#' 6. The updates find one region. Further functions in `ratio` replace \eqn{f} by others that are large only in another region, and each gives a law with its own rows and
#'    column of powers.
#' 7. The law of \eqn{z} has one peak if \eqn{l(z)-|z|^2/2} is concave. Let \eqn{d_j\ge0} be the largest second derivative of \eqn{f} in \eqn{x_j} that the slopes between neighboring nodes of any update show, less a margin of
#'    \eqn{10^{-6}(1+|f|)} for the rounding of \eqn{f}. With
#'    the curvature of the normal part this is so if
#'    \deqn{I+\sum_ip_iw_iw_i^\top-\sum_jd_jm_jm_j^\top}
#'    is positive definite. If it is not at any draw, or if a draw has a single effect, the result has `search = TRUE` for
#'    `bt_averaged_loglik()`. A larger second derivative between the nodes, and mixed ones of two rows, are missed.
#'
#' @section What must not change:
#' An average over the effects must not depend on this law apart from its numerical error. The law must not decide which effects are averaged.
#'
#' @section Decisions:
#' `2027-01-01-loo-averages-over-effects`
#'
#' @section Checks:
#' `tests/testthat/test-averaged-loglik.R`
#'
#' @param ratio,loadings,residual,rows,weights,passes Arguments of `bt_effect_law()`.
#' @return Residuals and loadings of the rows.
#' @name bt_effect_law
#' @noRd
NULL

#' Normal law of effects given a likelihood
#'
#' Approximate the likelihood of rows with shared normal effects by a normal one, to place the nodes of
#' [bt_averaged_loglik()]. Use it for several effects if the likelihood is not normal.
#'
#' @param ratio A function of `mean` and `step`, both matrices of draws by rows. It returns such a matrix with the log-likelihood
#'   of all rows if the location of this row is `mean + step` and the locations of the others are `mean`. Leave out the
#'   normal part in `residual` and `rows`. Terms that do not depend on `step` can be omitted. If each location has its own observations, a function
#'   `log_lik` from [bt_effect_loglik()] gives it as `function(mean, step) log_lik(mean + step)`. Its `design` is then the identity matrix in the rows of
#'   each location (see the examples), not the design of the shared effects.
#'   A list of functions gives one normal law for each. The first has the likelihood. Use others for regions that the likelihood favors only if several rows are in them, for example where
#'   no result of a study is published: functions that are large in this region and decrease smoothly outside of it.
#' @param loadings An array of draws by rows by effects: the change of the location of a row with an effect.
#' @param residual,rows,weights The normal part of the likelihood as independent rows with unit variance: matrix of
#'   outcomes minus their means without the effects, an array with their loadings, and their powers. They can have another number of rows.
#'   Rows with the power zero only set the resolution of the average. `NULL` if there is no normal part. Supply rows with the power zero
#'   for observations whose law is narrower than the effects, such as Student-t ones with a small scale: their loadings divided by this scale. Without such rows, a
#'   single effect has first nodes less than .09 SDs of the effect apart, which miss much narrower peaks.
#' @param passes The largest number of updates. They stop earlier if the approximation is stable.
#'
#' @returns A list with `residual`, `loadings`, `weights` and `search` for [bt_averaged_loglik()]. `weights` is a vector for one normal law, and has one column per law
#'   for several. `search` is `TRUE` for a single effect and if the values of the first `ratio` at five points per row show that the likelihood is not log-concave. The rows with the weight zero keep every effect that changes a location, also if the normal approximation does not depend on it, and the smallest scale of the normal part.
#' @seealso [bt_averaged_loglik()]
#' @examples
#' # Counts of six rows that share three effects. Each row has its own location.
#' y <- c(2, 0, 4, 1, 3, 2)
#' loadings <- array(.5 * diag(3)[rep(1:3, 2), ], c(1, 6, 3))
#' each <- bt_effect_loglik(y, "poisson", matrix(0, 6, 1), design = diag(6), part = 1:6)
#' law <- bt_effect_law(function(mean, step) each(mean + step), loadings)
#' bt_averaged_loglik(function(z, draw) {
#'   rate <- exp(z %*% t(loadings[1, , ]))
#'   rowSums(matrix(dpois(rep(y, each = nrow(z)), rate, log = TRUE), nrow(z)))
#' }, law$residual, law$loadings, law$weights, law$search)$values
bt_effect_law <- function(ratio, loadings, residual = NULL, rows = NULL, weights = NULL, passes = 20L) {
  if (is.function(ratio)) ratio <- list(ratio)
  if (!is.list(ratio) || !length(ratio) || !all(vapply(ratio, is.function, TRUE))) .model_stop("Supply 'ratio' as a function of the means and steps, or a list of them.")
  size <- dim(loadings)
  if (!is.numeric(loadings) || length(size) != 3L || any(size == 0L) || any(!is.finite(loadings))) {
    .model_stop("Supply 'loadings' as an array of draws by rows by effects.")
  }
  if (is.null(residual) != is.null(rows)) .model_stop("Supply 'residual' and 'rows' together.")
  if (is.null(residual)) {
    residual <- matrix(0, size[1L], 0L)
    rows <- array(0, c(size[1L], 0L, size[3L]))
  }
  if (!is.matrix(residual) || !is.numeric(residual) || nrow(residual) != size[1L] || !is.numeric(rows) || !identical(dim(rows), c(dim(residual), size[3L])) || any(!is.finite(residual)) ||
      any(!is.finite(rows))) {
    .model_stop("Supply 'residual' as a matrix of draws by rows and 'rows' as an array of their loadings.")
  }
  if (is.null(weights)) weights <- rep(1, ncol(residual))
  if (!is.numeric(weights) || length(weights) != ncol(residual) || any(!is.finite(weights) | weights < 0)) .model_stop("Supply one nonnegative weight per row.")
  if (!is.numeric(passes) || length(passes) != 1L || !is.finite(passes) || passes < 1 || passes != floor(passes)) .model_stop("Supply a positive whole number of 'passes'.")
  storage.mode(loadings) <- storage.mode(residual) <- storage.mode(rows) <- storage.mode(weights) <- "double"
  # Gauss-Hermite nodes of the standard normal and the logarithms of their weights
  nodes <- c(0, sqrt(5 - sqrt(10)) * c(-1, 1), sqrt(5 + sqrt(10)) * c(-1, 1))
  log_weight <- log(c(8 / 15, rep((7 + 2 * sqrt(10)) / 60, 2L), rep((7 - 2 * sqrt(10)) / 60, 2L)))
  laws <- lapply(ratio, .effect_sites, loadings = loadings, residual = residual, rows = rows, weights = weights, passes = passes,
                 nodes = nodes, log_weight = log_weight)
  r <- size[3L]
  basis  <- .effect_basis(list(rows, loadings))
  single <- .basis_rank(basis, size[1L]) == 1L
  out <- array(0, c(size[1L], r * (length(laws) + 1L), r))
  for (s in seq_along(laws)) for (i in seq_len(r)) {
    row <- matrix(laws[[s]][[2L]][, i, ], size[1L])
    # A replaced pivot must not add a direction that changes no location.
    out[, (s - 1L) * r + i, ] <- Reduce(`+`, lapply(basis, function(b) rowSums(row * b) * b), 0)
  }
  # Rows without a power keep all directions of the likelihood and the scale of its rows.
  for (k in seq_along(basis)) {
    largest <- scale <- numeric(size[1L])
    for (i in seq_len(ncol(residual))) {
      own <- abs(rowSums(matrix(rows[, i, ], size[1L]) * basis[[k]]))
      largest <- pmax(largest, own)
      if (weights[i] == 0) scale <- pmax(scale, own)
    }
    # One effect has steps that resolve all rows. Without a given scale the first step is less than a tenth of the SD of the effect.
    largest <- ifelse(single, ifelse(scale > 0, largest, pmax(largest, 8)), ifelse(scale > 0, scale, 1))
    out[, r * length(laws) + k, ] <- basis[[k]] * largest
  }
  law_of <- rep(seq_len(length(laws) + 1L), each = r)
  powers <- outer(law_of, seq_along(laws), `==`) + 0
  list(residual = cbind(do.call(cbind, lapply(laws, `[[`, 1L)), matrix(0, size[1L], r)), loadings = out, weights = if (ncol(powers) > 1L) powers else powers[, 1L],
       search = any(single) || laws[[1L]][[4L]])
}

# Updates of one normal law. The last element of the result shows a likelihood that is not log-concave.
# See `bt_effect_law()` for the model and derivation.
.effect_sites <- function(ratio, loadings, residual, rows, weights, passes, nodes, log_weight) {
  size <- dim(loadings)
  lambda <- nu <- matrix(0, size[1L], size[2L])
  size_of_sites <- rowSums(loadings^2, dims = 2L)
  law <- function(summary) .Call(C_bt_effect_law, rows, residual, weights, loadings, lambda, nu, summary)
  # The largest second derivative of each row that the nodes show
  convex <- 0 * lambda
  state <- law(FALSE)
  for (pass in seq_len(passes)) {
    mean <- state[[1L]]
    variance <- state[[2L]]
    sd <- sqrt(variance)
    lambda <- lambda * state[[3L]]
    nu <- nu * state[[3L]]
    before <- list(lambda, nu)
    values <- lapply(nodes, function(node) {
      value <- ratio(mean, node * sd)
      if (!is.numeric(value) || !identical(dim(value), dim(sd))) .model_stop("'ratio' needs a matrix of draws by rows, like 'mean' and 'step'.")
      value
    })
    terms <- lapply(seq_along(nodes), function(k) {
      step <- nodes[k] * sd
      values[[k]] - nu * step + lambda * (mean * step + .5 * step^2) + log_weight[k]
    })
    for (k in list(c(4L, 2L, 1L), c(2L, 1L, 3L), c(1L, 3L, 5L))) {
      left  <- (values[[k[2L]]] - values[[k[1L]]]) / (nodes[k[2L]] - nodes[k[1L]])
      right <- (values[[k[3L]]] - values[[k[2L]]]) / (nodes[k[3L]] - nodes[k[2L]])
      # a part of the rise can be rounding
      rise  <- (right - left - 1e-6 * (1 + abs(values[[1L]]))) / (.5 * (nodes[k[3L]] - nodes[k[1L]]) * variance)
      use   <- which(variance > 1e-24 * size_of_sites & is.finite(rise) & rise > convex)
      convex[use] <- rise[use]
    }
    largest <- do.call(pmax, terms)
    total <- first <- second <- 0
    for (k in seq_along(nodes)) {
      weight <- exp(terms[[k]] - largest)
      total <- total + weight
      first <- first + weight * nodes[k]
      second <- second + weight * nodes[k]^2
    }
    first <- first / total
    # relative to the variance
    spread <- pmax(second / total - first^2, .01)
    use <- variance > 1e-24 * size_of_sites & is.finite(first) & is.finite(spread)
    lambda[use] <- lambda[use] + ((1 / spread - 1) / variance)[use]
    nu[use] <- nu[use] + ((mean + sd * first) / (spread * variance) - mean / variance)[use]
    # Five nodes have no moments of a likelihood far from the mean. Such a row gets its slope and curvature at the mean.
    far   <- use & abs(first) > 1.5
    slope <- (values[[3L]] - values[[2L]]) / (2 * nodes[3L] * sd)
    bend  <- pmax(2 * values[[1L]] - values[[2L]] - values[[3L]], 0) / (nodes[3L] * sd)^2
    far   <- far & is.finite(slope) & is.finite(bend)
    lambda[far] <- bend[far]
    nu[far]     <- (slope + bend * mean)[far]
    # The slope and curvature at the mean do not hold far away. Shorten an update that moves a mean by more than its range.
    range <- pmax(2 * sd, sqrt(size_of_sites))
    after <- list(lambda, nu)
    part  <- rep(1, size[1L])
    for (try in 0:20) {
      state <- law(FALSE)
      move  <- do.call(pmax, as.data.frame(ifelse(range > 0, abs(state[[1L]] - mean) / range, 0)))
      long  <- which(move > 1.5)
      if (!length(long) || try == 20L) break
      part[long] <- part[long] / move[long]
      lambda[long, ] <- (before[[1L]] + part * (after[[1L]] - before[[1L]]))[long, ]
      nu[long, ]     <- (before[[2L]] + part * (after[[2L]] - before[[2L]]))[long, ]
    }
    if (pass > 1L && all(abs(state[[1L]] - mean) <= .1 * sqrt(state[[2L]]))) break
  }
  c(law(TRUE), !.concave_rows(rows, weights, loadings, convex))
}

# Whether I + sum_i v_i w_i w_i' - sum_j d_j m_j m_j' is positive definite at all draws
.concave_rows <- function(rows, weights, loadings, convex) {
  if (all(convex == 0)) return(TRUE)
  n <- dim(loadings)[1L]
  r <- dim(loadings)[3L]
  precision <- array(0, c(n, r, r))
  column <- function(x, k) matrix(x[, , k], n)
  for (i in seq_len(r)) for (j in seq_len(i)) {
    precision[, i, j] <- precision[, j, i] <- (i == j) + drop((column(rows, i) * column(rows, j)) %*% weights) - rowSums(column(loadings, i) * column(loadings, j) * convex)
  }
  all(vapply(seq_len(n), function(s) min(eigen(matrix(precision[s, , ], r), symmetric = TRUE, only.values = TRUE)$values) > 0, TRUE))
}

# Normal rows with shared effects.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Likelihood of normal rows and the law of their effects
#'
#' Evaluates normal rows at many SDs, for `bt_averaged_loglik()` over effects on these SDs.
#'
#' @section Model and estimand of normal rows:
#' At each evaluation the rows have the residuals \eqn{e_j=m_j^\top z+\epsilon_j} with \eqn{z\sim N(0,I_r)} and independent
#' \eqn{\epsilon_j\sim N(0,s_j^2)}. The results are \eqn{\log p(e)} without \eqn{z}, and the mean and variance of \eqn{x_j=m_j^\top z} given \eqn{e}.
#'
#' @section Derivation:
#' 1. \eqn{M=I+\sum_js_j^{-2}m_jm_j^\top=LL^\top} is the precision of \eqn{z} given \eqn{e} and \eqn{b=\sum_js_j^{-2}m_je_j} its linear term.
#' 2. The integral over \eqn{z} is
#'    \deqn{\log p(e)=\sum_j\log N(e_j;m_j^\top c,s_j^2)-\tfrac12|c|^2-\log|L|,\qquad c=M^{-1}b.}
#'    The sums of squares are taken at the mean \eqn{c} of \eqn{z}. Those at \eqn{z=0} can be much larger than the result and cancel.
#'    If a pivot of \eqn{M} loses more than six digits, as for two effects with proportional loadings in many precise rows, `rotate()` computes \eqn{L^\top} and \eqn{L^{-1}b}
#'    by rotations of the rows \eqn{(m_j,e_j)/s_j} into those of \eqn{(I,0)}, without forming \eqn{M}. The rotated residuals have the sum of squares \eqn{\sum_j(e_j-m_j^\top c)^2/s_j^2+|c|^2}.
#' 3. \eqn{x_j} has the mean \eqn{(L^{-1}m_j)^\top L^{-1}b} and the variance \eqn{|L^{-1}m_j|^2}.
#'
#' @section What must not change:
#' The density has all constants.
#'
#' @section Decisions:
#' `2027-01-01-loo-averages-over-effects`
#'
#' @section Checks:
#' `tests/testthat/test-averaged-loglik.R` compares the results with the covariance matrix of the rows.
#'
#' @param residual,loadings,rows Arguments of `bt_normal_effects()`.
#' @return A function that gives the log densities, means and variances.
#' @name bt_normal_effects
#' @noRd
NULL

#' Normal rows with shared effects
#'
#' Give the likelihood of normal rows, averaged over the effects on their means, as a function of their SDs. Use it in
#' [bt_averaged_loglik()] to average over effects on the SDs.
#'
#' @param residual A matrix of draws by rows: the outcomes minus their means without the effects.
#' @param loadings An array of draws by rows by effects: the change of the mean of a row with a standard normal effect.
#' @param rows The rows whose effects are summarized.
#'
#' @returns A function of `sd`, a matrix of evaluations by rows, and `draw`, the draw of each evaluation. It returns a list with the
#'   log-likelihood of all rows by evaluation (`log_lik`), and the `mean` and `variance` of the total effect on each of `rows` given all rows,
#'   both matrices of evaluations by `rows`. The SDs have to be positive and finite.
#' @seealso [bt_averaged_loglik()]
#' @export
#' @examples
#' # Three rows with one effect at two SDs
#' f <- bt_normal_effects(matrix(c(.2, .5, -.1), 1), array(.4, c(1, 3, 1)))
#' f(rbind(rep(.3, 3), rep(.6, 3)), c(1, 1))
bt_normal_effects <- function(residual, loadings, rows = seq_len(ncol(residual))) {
  if (!is.matrix(residual) || !is.numeric(residual) || !length(residual) || any(!is.finite(residual))) .model_stop("Supply 'residual' as a matrix of draws by rows.")
  if (!is.numeric(loadings) || length(dim(loadings)) != 3L || !identical(dim(loadings)[1:2], dim(residual)) || any(!is.finite(loadings))) {
    .model_stop("Supply 'loadings' as an array of draws by rows by effects.")
  }
  if (!is.numeric(rows) || any(!rows %in% seq_len(ncol(residual)))) .model_stop("Supply 'rows' as columns of 'residual'.")
  size <- dim(residual)
  residual <- t(residual) + 0
  loadings <- aperm(loadings, 3:1) + 0
  rows <- as.integer(rows)
  function(sd, draw = seq_len(size[1L])) {
    if (!is.numeric(draw) || any(!draw %in% seq_len(size[1L]))) .model_stop("Supply 'draw' as rows of 'residual'.")
    if (!is.matrix(sd) || !is.numeric(sd) || !identical(dim(sd), c(length(draw), size[2L])) || any(!is.finite(sd)) || any(sd <= 0)) {
      .model_stop("Supply 'sd' as a matrix of positive finite SDs, evaluations by rows.")
    }
    out <- .Call(C_bt_normal_effects, residual, loadings, sd + 0, as.integer(draw), rows)
    if (anyNA(out[[1L]])) .model_stop("The SDs are too small relative to the effects for the likelihood of the rows.", "bt_quadrature_unavailable")
    list(log_lik = out[[1L]], mean = out[[2L]], variance = out[[3L]])
  }
}
