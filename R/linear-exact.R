# Compensated sum of coordinate products (Knuth TwoSum on wi * xi) sorted by
# canonical coordinate name when named so prior and posterior structural-atom
# projections agree identically across architectures, BLAS builds, and term
# orders.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Projection of structural atoms
#'
#' Projects constant rows in `bt_project()` and prior locations in `bt_linear_partition()`.
#'
#' @section Model and estimand of point locations:
#' For a branch with fixed coordinates \eqn{M_{ij}}, its atom in
#' contrast \eqn{w} is at \eqn{t_i=\sum_j M_{ij}w_j}.
#'
#' @section Derivation:
#' 1. Order by coordinate name. For each rounded product `p` and running
#'    sum `s` compute `t_s` and `v` by floating addition and subtraction.
#'    The TwoSum residual recovers the part lost in that addition.
#'    \deqn{v=t_s-s,\qquad e_s=(s-(t_s-v))+(p-v)}
#' 2. Accumulate `err` from these residuals and return `s + err`.
#'    `.exact_dot_vec()` uses a single row.
#'
#' @section What must not change:
#' Use the same order for prior and posterior atoms. This path compensates sums of rounded products.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-ordinates.R`
#' * `tests/testthat/test-phase-ab-contracts.R`
#'
#' @param M Coordinate rows.
#' @param w Aligned weights.
#' @return One projected location per row.
#' @noRd
.exact_dot_matrix <- function(M, w) {
  n <- nrow(M)
  k <- length(w)
  if (n == 0L || k == 0L) return(numeric(n))
  if (!is.null(names(w))) {
    ord <- order(names(w))
    M <- M[, ord, drop = FALSE]
    w <- w[ord]
  }
  s <- numeric(n)
  err <- numeric(n)
  for (i in seq_len(k)) {
    wi <- unname(w[i])
    if (wi == 0) next
    p <- wi * M[, i]
    t_s <- s + p
    v <- t_s - s
    es <- (s - (t_s - v)) + (p - v)
    es[!is.finite(es)] <- 0
    s <- t_s
    err <- err + es
  }
  s + err
}

# See .exact_dot_matrix() for the model and derivation.
.exact_dot_vec <- function(w, x) {
  if (!length(w)) return(0)
  .exact_dot_matrix(matrix(as.numeric(x), nrow = 1L), w)[1L]
}

# Exact floating-point expansion sum of products sum(ws * xs) using
# Veltkamp-Dekker TwoProd and Shewchuk Grow-Expansion + Compress. Preserves
# exact sign and leading double even under complete multi-term cancellation.
# See bt_exact_sum_prods() for the model and derivation.
.exact_sum_prods <- function(ws, xs) {
  split_c <- 134217729
  grow <- function(exp_vec, b) {
    if (b == 0) return(exp_vec)
    n_e <- length(exp_vec)
    if (n_e == 0L) return(b)
    q <- b
    out <- numeric(n_e + 1L)
    k <- 0L
    for (i in seq_len(n_e)) {
      a <- exp_vec[i]
      s <- q + a
      bv <- s - q
      err <- (q - (s - bv)) + (a - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        k <- k + 1L
        out[k] <- err
      }
      q <- s
    }
    if (q != 0 || k == 0L) {
      k <- k + 1L
      out[k] <- q
    }
    out[seq_len(k)]
  }
  e <- numeric(0)
  ws <- as.double(ws)
  xs <- as.double(xs)
  for (i in seq_along(ws)) {
    wi <- unname(ws[i])
    xi <- unname(xs[i])
    if (wi == 0 || xi == 0) next
    p <- wi * xi
    if (!is.finite(p)) .ordinate_error("Exact inner product overflowed double precision.")
    cw <- split_c * wi
    cx <- split_c * xi
    if (!is.finite(cw) || !is.finite(cx)) {
      .ordinate_error("Exact inner product split overflowed double precision.")
    }
    wh <- cw - (cw - wi)
    wl <- wi - wh
    xh <- cx - (cx - xi)
    xl <- xi - xh
    ep <- ((wh * xh - p) + wh * xl + wl * xh) + wl * xl
    if (!is.finite(ep)) {
      .ordinate_error("Exact inner product split overflowed double precision.")
    }
    e <- grow(e, ep)
    e <- grow(e, p)
  }
  if (!length(e)) return(0)
  if (length(e) > 1L) {
    q <- e[length(e)]
    top <- numeric(length(e))
    b_idx <- length(e)
    for (i in seq.int(length(e) - 1L, 1L, by = -1L)) {
      s <- q + e[i]
      bv <- s - q
      err <- (q - (s - bv)) + (e[i] - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        top[b_idx] <- s
        b_idx <- b_idx - 1L
        q <- err
      } else {
        q <- s
      }
    }
    top[b_idx] <- q
    e2 <- top[b_idx:length(e)]
    k <- 0L
    out <- numeric(length(e2))
    q <- e2[1L]
    if (length(e2) > 1L) {
      for (i in 2L:length(e2)) {
        s <- q + e2[i]
        bv <- s - q
        err <- (q - (s - bv)) + (e2[i] - bv)
        if (!is.finite(err)) err <- 0
        if (err != 0) {
          k <- k + 1L
          out[k] <- err
        }
        q <- s
      }
    }
    k <- k + 1L
    out[k] <- q
    e <- out[seq_len(k)]
  }
  res <- e[length(e)]
  if (!is.finite(res)) .ordinate_error("Exact inner product overflowed double precision.")
  res
}

# See bt_law_end_asymp() for the model and derivation.
.conv_end_asymp <- function(law, ctx, side) {
  end <- if (identical(side, "lower")) law$lower else law$upper
  if (!is.finite(end)) return(list(order = Inf, log_c = -Inf))
  if (identical(law$distribution, "beta")) {
    a <- law$parameters$alpha
    b <- law$parameters$beta
    if (identical(side, "lower") && end == 0) {
      return(list(order = a, log_c = -lbeta(a, b) - ctx$log_mass))
    }
    if (identical(side, "upper") && end == 1) {
      return(list(order = b, log_c = -lbeta(a, b) - ctx$log_mass))
    }
  }
  if (identical(law$distribution, "gamma") && identical(side, "lower") && end == 0) {
    a <- law$parameters$shape
    rate <- law$parameters$rate
    return(list(order = a, log_c = a * log(rate) - lgamma(a) - ctx$log_mass))
  }
  if (identical(law$distribution, "moment") && end == law$parameters$location) {
    r <- law$parameters$order
    tau <- law$parameters$tau
    shape <- r + 0.5
    return(list(order = 2 * r + 1,
                log_c = -shape * (log(2) + log(tau)) - lgamma(shape) - ctx$log_mass))
  }
  ld <- .law_log_density(ctx, end)
  if (is.finite(ld)) return(list(order = 1, log_c = ld))
  list(order = Inf, log_c = -Inf)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Signed sums of products at support boundaries
#'
#' Evaluates the residual used to position a threshold in `.convolve_pair()`.
#'
#' @section Model and estimand of the signed inner product:
#' For supplied coordinates `xs` and weights `ws`, target
#' \eqn{r=\sum_i w_i x_i}. At a support corner include the threshold
#' with weight minus one so the sign determines which side contains it.
#'
#' @section Derivation:
#' 1. Split each factor with `split_c` \eqn{=2^{27}+1}. For example,
#'    rounding after each operation gives \eqn{c=\mathrm{fl}((2^{27}+1)w)},
#'    \eqn{w_h=c-(c-w)} and \eqn{w_l=w-w_h}.
#' 2. For rounded product `p` the residual `ep` follows by expansion.
#'    \deqn{wx-p=(w_h x_h-p)+w_h x_l+w_l x_h+w_l x_l}
#' 3. `.exact_sum_prods()` inserts both terms into `e` with `grow`,
#'    retaining TwoSum residuals at every addition. Compress from both
#'    directions and return the leading double.
#'
#' @section What must not change:
#' Keep product residuals through cancellation. The expansion assumes representable intermediates.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-phase-ab-contracts.R`
#' * `tests/testthat/test-ordinates.R`
#'
#' @param ws,xs Finite vectors of equal length.
#' @return Leading component of the compressed expansion.
#' @name bt_exact_sum_prods
#' @noRd
NULL

#' @rdname bt_quadrature
#' @order 3
bt_exact_sum_prods <- function(ws, xs) {
  if (!is.numeric(ws) || !is.numeric(xs) || !is.null(dim(ws)) || !is.null(dim(xs)) ||
      length(ws) != length(xs) || any(!is.finite(ws)) || any(!is.finite(xs))) {
    .ordinate_error("Supply equal-length finite numeric vectors.")
  }
  .exact_sum_prods(ws, xs)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Leading density at a support end
#'
#' Supplies one-sided coefficients to `.convolve_pair()`.
#'
#' @section Model and estimand of the boundary power:
#' At a finite end \eqn{e} approach from inside by distance \eqn{d}.
#' Find `order` \eqn{a} and `log_c` \eqn{\log C} such that the
#' normalized density is asymptotic to \eqn{Cd^{a-1}}.
#'
#' @section Derivation:
#' 1. Write \eqn{M} (log stored in `ctx$log_mass`) for retained probability.
#'    At zero, a beta density with shapes \eqn{a,b} loses the factor
#'    \eqn{(1-d)^{b-1}\to1}, leaving \eqn{C=1/[M B(a,b)]}.
#'    Exchange shapes at one. For gamma shape \eqn{a}, rate \eqn{r},
#'    \eqn{e^{-rd}\to1} leaves \eqn{C=r^a/[M\Gamma(a)]}.
#' 2. At the location of a moment prior put \eqn{k=r+1/2} for moment
#'    order \eqn{r}. Removing the Gaussian exponential leaves
#'    \deqn{a=2r+1,\qquad C=[M(2\tau)^k\Gamma(k)]^{-1}.}
#' 3. At a positive finite regular height use order one and that height.
#'    `.conv_end_asymp()` returns infinite order and negative infinite
#'    log coefficient for an infinite end or an unhandled nonfinite log height.
#'
#' @section What must not change:
#' Keep the truncation probability and distinguish the two ends.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-phase-ab-contracts.R`
#'
#' @param law Continuous scalar prior.
#' @param side End to approach.
#' @return Power order and log leading coefficient.
#' @name bt_law_end_asymp
#' @noRd
NULL

#' @rdname bt_quadrature
#' @order 4
bt_law_end_asymp <- function(law, side = c("lower", "upper")) {
  if (!inherits(law, "bt_law") || identical(law$distribution, "point")) {
    .ordinate_error("Boundary asymptotics require a continuous bt_law prior.")
  }
  side <- match.arg(side)
  .conv_end_asymp(law, .law_context(law), side)
}

