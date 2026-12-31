# Exact prior probabilities, densities, and partitions for linear contrasts
# involving random-share ordered factors (prior_ordered with Dirichlet alpha).
# Constant-weight and fixed-share ordered contrasts stay on the scalar path in
# bt_linear_coordinates().

.ordered_gl_cache <- new.env(parent = emptyenv())

# Cached rule for bt_gl_rule(). See its derivation below.
.ordered_gl_rule <- function(n) {
  key <- as.character(n)
  rule <- .ordered_gl_cache[[key]]
  if (is.null(rule)) {
    rule <- .conv_gl_rule(n)
    .ordered_gl_cache[[key]] <- rule
  }
  rule
}

# Stable B-spline evaluation of the Irwin-Hall density of sum_{j=1}^n U_j
# (n iid Uniform(0,1)) on [0, n]. Strictly convex combinations -> no cancellation.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Density, nodes and tails for equally spaced weights
#'
#' `.ordered_simplex_nodes()` and `.ordered_irwin_hall_product_prob()` use
#' this law for the projection of a flat simplex.
#'
#' @section Model and estimand of the uniform sum:
#' Let \eqn{X_n=\sum_{j=1}^n U_j} for independent standard uniforms. Find
#' its density \eqn{f_n(x)}, its CDF and a rule for \eqn{E[g(X_n)]}.
#'
#' @section Derivation:
#' 1. Start with unit density on the unit interval. Convolution gives
#'    \eqn{f_k(t)=\int_{t-1}^t f_{k-1}(s)\,ds}. Repeated integration
#'    differences yield truncated powers for \eqn{k\ge2},
#'    \deqn{f_k(t)=\frac{1}{(k-1)!}\sum_{i=0}^k(-1)^i {k\choose i}(t-i)_+^{k-1}.}
#' 2. Split the binomial coefficient by Pascal's identity. Since
#'    \eqn{i{k-1\choose i}=(k-i){k-1\choose i-1}}, collecting equal
#'    powers in the two shifted sums gives
#'    \deqn{f_k(t)=\frac{t f_{k-1}(t)+(k-t) f_{k-1}(t-1)}{k-1}.}
#'    Initialize the shifted columns of `B` at \eqn{t=x-j+1} with
#'    \eqn{1_{[0,1)}(t)} so each internal knot counts once. At \eqn{x=n}
#'    the extra rightmost entry receives zero weight. The standalone
#'    density for \eqn{n=1} includes both endpoints.
#' 3. `.irwin_hall_nodes()` multiplies unit-panel quadrature weights by
#'    \eqn{f_n}. `.irwin_hall_cdf()` integrates to `z`, scaling the nodes
#'    and weights to the length of the last partial interval. The density
#'    has degree at most \eqn{n-1} between integers.
#'
#' @section What must not change:
#' Use the knots at every integer. The upper tail follows by reflection
#' \eqn{P(X_n>z)=P(X_n<n-z)}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-t9.R` and `tests/testthat/test-ordinates.R`.
#'
#' @param x Points at which to evaluate the density.
#' @param n Number of independent uniforms.
#' @return Density at each point.
#' @noRd
.irwin_hall_density <- function(x, n) {
  if (n == 1L) return(as.numeric(x >= 0 & x <= 1))
  m <- length(x)
  B <- matrix(0, m, n)
  for (j in seq_len(n)) {
    xj <- x - (j - 1L)
    B[, j] <- as.numeric(xj >= 0 & xj < 1)
  }
  B[x == n, n] <- 1
  if (n >= 2L) {
    for (k in 2L:n) {
      cols <- n - k + 1L
      B_next <- matrix(0, m, cols)
      for (j in seq_len(cols)) {
        t <- x - (j - 1L)
        B_next[, j] <- (t / (k - 1)) * B[, j] + ((k - t) / (k - 1)) * B[, j + 1L]
      }
      B <- B_next
    }
  }
  as.numeric(B[, 1L])
}

# Integrates against the law derived at .irwin_hall_density().
.irwin_hall_nodes <- function(n, n_gl = 24L) {
  rule <- .ordered_gl_rule(n_gl)
  x <- unlist(lapply(seq_len(n), function(k) (k - 1) + rule$x), use.names = FALSE)
  w_base <- rep(rule$w, n)
  w <- w_base * .irwin_hall_density(x, n)
  list(x = x, w = w)
}

# Integrates the density up to z as derived at .irwin_hall_density().
.irwin_hall_cdf <- function(z, n, n_gl = 24L) {
  rule <- .ordered_gl_rule(n_gl)
  vapply(z, function(zv) {
    if (!is.finite(zv)) return(as.numeric(zv > 0))
    if (zv <= 0) return(0)
    if (zv >= n) return(1)
    k_max <- as.integer(floor(zv)) + 1L
    acc <- 0
    for (k in seq_len(min(k_max, n))) {
      a0 <- k - 1
      b0 <- min(k, zv)
      if (b0 > a0) {
        xk <- a0 + (b0 - a0) * rule$x
        acc <- acc + (b0 - a0) * sum(rule$w * .irwin_hall_density(xk, n))
      }
    }
    min(1, max(0, acc))
  }, numeric(1))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Gauss-Legendre integration on the unit interval
#'
#' `.ordered_gl_rule()` caches these rules for ordered contrast integrals.
#'
#' @section Model and estimand of the uniform integral:
#' For \eqn{U\sim\mathrm{Uniform}(0,1)}, approximate
#' \eqn{E[g(U)]=\int_0^1 g(u)\,du} by \eqn{\sum_i w_i g(x_i)}.
#'
#' @section Derivation:
#' 1. On \eqn{[-1,1]} under density \eqn{1/2}, the orthonormal Legendre
#'    polynomials are \eqn{\sqrt{2j+1}P_j}. Their three-term recurrence
#'    gives multiplication by the argument a symmetric matrix with zero
#'    diagonal and off-diagonal \eqn{j/\sqrt{4j^2-1}}, as in `.conv_gl_rule()`.
#' 2. The first diagonal entry of its \eqn{k}th power integrates the
#'    monomial of degree \eqn{k}. Truncating to order \eqn{n} preserves it
#'    through \eqn{2n-1} since reaching degree \eqn{n} and returning to zero
#'    takes at least \eqn{2n} steps. Diagonalizing and mapping to the unit
#'    interval gives, for eigenvalues and unit eigenvectors,
#'    \deqn{x_i=(1+\lambda_i)/2,\qquad w_i=Q_{1i}^2.}
#'
#' @section What must not change:
#' The weights already sum to one. A panel of length \eqn{h} needs
#' weights \eqn{h w_i}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-phase-ab-contracts.R`.
#'
#' @param n Rule order.
#' @return Nodes `x` and integration weights `w`.
#' @name bt_gl_rule
#' @noRd
NULL
#' Shared quadrature and exact-arithmetic primitives
#'
#' Reusable numerical primitives shared by downstream packages for
#' Gauss-Legendre rules on `[0, 1]`, endpoint-warped Beta quadrature nodes,
#' Shewchuk exact inner products, and univariate law endpoint asymptotics.
#'
#' @param n,n_gl Positive integer Gauss-Legendre rule order.
#' @param A,B Positive Beta shape parameters.
#' @param extra Optional extra interior knot locations in `(0, 1)`.
#' @param lo,hi Integration sub-interval endpoints in `[0, 1]`.
#' @param probs Quantile probabilities used to anchor quadrature panels.
#' @param compact Logical; if `TRUE`, omit fine endpoint sub-panels.
#' @param ws,xs Finite numeric vectors of equal length.
#' @param law A single continuous scalar `bt_law` prior.
#' @param side Boundary side, `"lower"` or `"upper"`.
#'
#' @returns `bt_gl_rule()` gives nodes `x` and weights `w`.
#' `bt_beta_quad_nodes()` gives `u`, `w`, `log_u` and `log_1mu` (with `mass_error` reporting the absolute
#' error `|sum(w) - P(lo <= U <= hi)|` for a Beta variable `U`).
#' `bt_exact_sum_prods()` returns one inner product using expansion
#' arithmetic. `bt_law_end_asymp()` returns `order` and `log_c` for a
#' leading density `exp(log_c) * distance^(order - 1)` at a finite
#' endpoint. Infinite endpoints and unrecognized nonfinite log densities
#' return `Inf` and `-Inf` respectively as the two fields. In particular,
#' this pair does not describe the power at zero of a beta prime law
#' with first shape different from one.
#' @name bt_quadrature
#' @aliases bt_gl_rule
#' @rdname bt_quadrature
#' @order 1
bt_gl_rule <- function(n) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) ||
      n < 1 || n > .Machine$integer.max || n != floor(n)) {
    .ordinate_error("Supply a positive integer Gauss-Legendre rule order.")
  }
  .ordered_gl_rule(as.integer(n))
}

# Build exact Gauss-Legendre quadrature nodes on (lo, hi) subset of (0, 1) for
# U ~ Beta(A, B). On [0, 0.5] when A < 1, integrate in s = u^A space so u^(A-1) du
# = ds / A is completely smooth; on [0.5, 1] when B < 1, integrate in s = (1-u)^B
# space so (1-u)^(B-1) du = -ds / B is completely smooth across all panels.
# Implements the changes of variable derived at bt_beta_quad_nodes().
.beta_quad_nodes <- function(A, B, extra = numeric(0), lo = 0, hi = 1, n_gl = 32L,
                             probs = c(1e-4, 1e-2, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1 - 1e-4),
                             compact = FALSE) {
  if (!(hi > lo)) {
    return(list(u = numeric(0), w = numeric(0), log_u = numeric(0), log_1mu = numeric(0),
                mass_error = 1))
  }
  qs <- if (min(A, B) >= 0.02) suppressWarnings(stats::qbeta(probs, A, B)) else numeric(0)
  rule <- .ordered_gl_rule(n_gl)
  log_norm <- -lbeta(A, B)

  run_half <- function(h_lo, h_hi, side) {
    if (!(h_hi > h_lo)) {
      return(list(u = numeric(0), w = numeric(0), log_u = numeric(0), log_1mu = numeric(0)))
    }
    use_left_warp <- (side == "left" && A < 1)
    use_right_warp <- (side == "right" && B < 1)
    ex_in <- extra[is.finite(extra) & extra > h_lo & extra < h_hi]
    u_ex_lo <- if (length(ex_in)) min(ex_in) else Inf
    u_ex_hi <- if (length(ex_in)) max(ex_in) else -Inf
    geom_lo <- if (!compact && h_lo > 0 && h_lo < 1e-3 * h_hi) {
      10^seq(log10(h_lo) + 0.5, log10(h_hi) - 0.25, by = 0.5)
    } else if (!compact && h_lo == 0 && is.finite(u_ex_lo) && u_ex_lo > 0 && u_ex_lo < 1e-3 * h_hi) {
      10^seq(max(-300, log10(u_ex_lo) - 1), log10(h_hi) - 0.25, by = 0.5)
    } else numeric(0)
    geom_hi <- if (!compact && h_hi < 1 && (1 - h_hi) < 1e-3 * (1 - h_lo)) {
      1 - 10^seq(log10(1 - h_hi) + 0.5, log10(1 - h_lo) - 0.25, by = 0.5)
    } else if (!compact && h_hi == 1 && is.finite(u_ex_hi) && (1 - u_ex_hi) > 0 && (1 - u_ex_hi) < 1e-3 * (1 - h_lo)) {
      1 - 10^seq(max(-300, log10(1 - u_ex_hi) - 1), log10(1 - h_lo) - 0.25, by = 0.5)
    } else numeric(0)
    base_k <- if (compact) numeric(0) else c(1e-6, 1e-3, 1e-2, 0.05, 0.15, 0.3)
    s_fracs <- if (compact) c(0, 0.5, 1) else c(0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1)
    if (use_left_warp) {
      # Map u in [h_lo, h_hi] subset [0, 0.5] to s = u^A in [h_lo^A, h_hi^A].
      u_pts <- c(h_lo, h_hi, base_k, qs, geom_lo, geom_hi, extra)
      u_pts <- u_pts[is.finite(u_pts) & u_pts >= h_lo & u_pts <= h_hi]
      s_lo <- h_lo^A
      s_hi <- h_hi^A
      s_grid <- s_lo + (s_hi - s_lo) * s_fracs
      s_pts <- sort(unique(c(s_lo, s_hi, s_grid, u_pts^A)))
      s_pts <- s_pts[is.finite(s_pts) & s_pts >= s_lo & s_pts <= s_hi]
      s_pts <- s_pts[c(TRUE, diff(s_pts) > 1e-13 * pmax(s_pts[-1L], .Machine$double.xmin))]
      if (s_pts[length(s_pts)] < s_hi) s_pts[length(s_pts)] <- s_hi
      u_l <- w_l <- lu_l <- l1_l <- vector("list", length(s_pts) - 1L)
      for (p in seq_len(length(s_pts) - 1L)) {
        sa <- s_pts[p]; sb <- s_pts[p + 1L]
        s <- sa + (sb - sa) * rule$x
        lu <- (1 / A) * log(s)
        u <- exp(lu)
        l1 <- log1p(-u)
        lw <- log_norm - log(A) + (B - 1) * l1
        u_l[[p]] <- u
        w_l[[p]] <- (sb - sa) * rule$w * exp(lw)
        lu_l[[p]] <- lu
        l1_l[[p]] <- l1
      }
    } else if (use_right_warp) {
      # Map u in [h_lo, h_hi] subset [0.5, 1] to s = (1 - u)^B in [(1-h_hi)^B, (1-h_lo)^B].
      u_pts <- c(h_lo, h_hi, 1 - base_k, qs, geom_lo, geom_hi, extra)
      u_pts <- u_pts[is.finite(u_pts) & u_pts >= h_lo & u_pts <= h_hi]
      s_lo <- (1 - h_hi)^B
      s_hi <- (1 - h_lo)^B
      s_grid <- s_lo + (s_hi - s_lo) * s_fracs
      s_pts <- sort(unique(c(s_lo, s_hi, s_grid, (1 - u_pts)^B)))
      s_pts <- s_pts[is.finite(s_pts) & s_pts >= s_lo & s_pts <= s_hi]
      s_pts <- s_pts[c(TRUE, diff(s_pts) > 1e-13 * pmax(s_pts[-1L], .Machine$double.xmin))]
      if (s_pts[length(s_pts)] < s_hi) s_pts[length(s_pts)] <- s_hi
      u_l <- w_l <- lu_l <- l1_l <- vector("list", length(s_pts) - 1L)
      for (p in seq_len(length(s_pts) - 1L)) {
        sa <- s_pts[p]; sb <- s_pts[p + 1L]
        s <- sa + (sb - sa) * rule$x
        l1 <- (1 / B) * log(s)
        om_u <- exp(l1)
        u <- 1 - om_u
        lu <- log(u)
        lw <- log_norm - log(B) + (A - 1) * lu
        u_l[[p]] <- u
        w_l[[p]] <- (sb - sa) * rule$w * exp(lw)
        lu_l[[p]] <- lu
        l1_l[[p]] <- l1
      }
    } else {
      u_pts <- c(h_lo, h_hi, qs, geom_lo, geom_hi, extra)
      u_pts <- sort(unique(u_pts[is.finite(u_pts) & u_pts >= h_lo & u_pts <= h_hi]))
      u_scale <- pmin(pmax(abs(u_pts[-1L]), .Machine$double.xmin),
                      pmax(abs(1 - u_pts[-length(u_pts)]), .Machine$double.xmin))
      u_pts <- u_pts[c(TRUE, diff(u_pts) > 1e-13 * u_scale)]
      if (u_pts[length(u_pts)] < h_hi) u_pts[length(u_pts)] <- h_hi
      u_l <- w_l <- lu_l <- l1_l <- vector("list", length(u_pts) - 1L)
      for (p in seq_len(length(u_pts) - 1L)) {
        a0 <- u_pts[p]; b0 <- u_pts[p + 1L]
        u <- a0 + (b0 - a0) * rule$x
        lu <- log(u)
        l1 <- log1p(-u)
        lw <- log_norm + (A - 1) * lu + (B - 1) * l1
        u_l[[p]] <- u
        w_l[[p]] <- (b0 - a0) * rule$w * exp(lw)
        lu_l[[p]] <- lu
        l1_l[[p]] <- l1
      }
    }
    list(u = unlist(u_l, use.names = FALSE), w = unlist(w_l, use.names = FALSE),
         log_u = unlist(lu_l, use.names = FALSE), log_1mu = unlist(l1_l, use.names = FALSE))
  }

  left <- run_half(lo, min(hi, 0.5), "left")
  right <- run_half(max(lo, 0.5), hi, "right")
  u <- c(left$u, right$u)
  w <- c(left$w, right$w)
  lu <- c(left$log_u, right$log_u)
  l1 <- c(left$log_1mu, right$log_1mu)
  ok <- is.finite(u) & is.finite(w) & u >= 0 & u <= 1 & w > 0
  w_ok <- w[ok]
  target_mass <- if (lo <= 0 && hi >= 1) {
    1
  } else {
    p_lo <- stats::pbeta(lo, A, B)
    if (p_lo >= 0.5) {
      lp_lo <- stats::pbeta(lo, A, B, lower.tail = FALSE, log.p = TRUE)
      lp_hi <- stats::pbeta(hi, A, B, lower.tail = FALSE, log.p = TRUE)
      if (!is.finite(lp_lo)) 0 else if (!is.finite(lp_hi)) exp(lp_lo) else exp(lp_lo) * (-expm1(lp_hi - lp_lo))
    } else {
      p_hi <- stats::pbeta(hi, A, B)
      if (p_hi <= 0.5) {
        lp_lo <- stats::pbeta(lo, A, B, log.p = TRUE)
        lp_hi <- stats::pbeta(hi, A, B, log.p = TRUE)
        if (!is.finite(lp_hi)) 0 else if (!is.finite(lp_lo)) exp(lp_hi) else exp(lp_hi) * (-expm1(lp_lo - lp_hi))
      } else {
        1 - p_lo - stats::pbeta(hi, A, B, lower.tail = FALSE)
      }
    }
  }
  list(u = u[ok], w = w_ok, log_u = lu[ok], log_1mu = l1[ok],
       mass_error = abs(sum(w_ok) - target_mass))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Integration with respect to a Beta share
#'
#' `.ordered_simplex_nodes()` and the product integrals use this rule
#' through `.beta_quad_nodes()`.
#'
#' @section Model and estimand of the Beta integral:
#' For \eqn{U\sim\mathrm{Beta}(A,B)} with positive shapes integrate
#' \deqn{E[g(U)1_{\ell\le U\le h}]=\int_\ell^h g(u)\frac{u^{A-1}(1-u)^{B-1}}{B(A,B)}\,du.}
#' The subinterval retains its prior mass.
#'
#' @section Derivation:
#' 1. Split at one half, extra knots and available quantiles. On an
#'    ordinary panel multiply the `bt_gl_rule()` weights by panel length
#'    and the Beta density, with `log_norm` equal to \eqn{-\log B(A,B)}.
#' 2. On the left if \eqn{A<1}, set \eqn{s=u^A}. On the right if
#'    \eqn{B<1}, set \eqn{s=(1-u)^B} and reverse the bounds. The two
#'    transformed measures, respectively, are
#'    \deqn{\frac{(1-u)^{B-1}}{A B(A,B)}\,ds,\qquad \frac{u^{A-1}}{B B(A,B)}\,ds.}
#'    Apply the rule on `s_pts`, using `lu` or `l1` from the inverse
#'    transformation to retain small endpoint distances.
#' 3. Compare the weight sum with `target_mass` from Beta tails. For
#'    two small probabilities \eqn{p\ge q} on one side evaluate
#'    \eqn{p-q=-p\,\mathrm{expm1}(\log q-\log p)}. An empty interval
#'    has zero mass and the public rule returns zero error.
#'
#' @section What must not change:
#' Each substitution removes just one endpoint power. The mass diagnostic
#' checks the constant integrand only.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-phase-ab-contracts.R` and `tests/testthat/test-maths-t9.R`.
#'
#' @param A,B Beta shapes.
#' @param extra Additional interior knots.
#' @param lo,hi Subinterval endpoints.
#' @param n_gl Rule order per panel.
#' @param probs Probabilities for quantile knots.
#' @param compact Omit fine endpoint subdivisions.
#' @return `u`, `w`, the two log distances `log_u` and `log_1mu`,
#' and the absolute mass discrepancy `mass_error`.
#' @name bt_beta_quad_nodes
#' @noRd
NULL
#' @rdname bt_quadrature
#' @order 2
bt_beta_quad_nodes <- function(A, B, extra = numeric(0), lo = 0, hi = 1, n_gl = 32L,
                               probs = c(1e-4, 1e-2, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1 - 1e-4),
                               compact = FALSE) {
  if (!is.numeric(A) || length(A) != 1L || !is.finite(A) || A <= 0 ||
      !is.numeric(B) || length(B) != 1L || !is.finite(B) || B <= 0) {
    .ordinate_error("Supply positive finite Beta shape parameters.")
  }
  if (!is.numeric(lo) || length(lo) != 1L || !is.finite(lo) ||
      !is.numeric(hi) || length(hi) != 1L || !is.finite(hi) ||
      lo < 0 || hi > 1 || lo > hi) {
    .ordinate_error("Supply valid sub-interval bounds 0 <= lo <= hi <= 1.")
  }
  if (!is.numeric(n_gl) || length(n_gl) != 1L || !is.finite(n_gl) ||
      n_gl < 1 || n_gl > .Machine$integer.max || n_gl != floor(n_gl)) {
    .ordinate_error("Supply a positive integer Gauss-Legendre rule order.")
  }
  if (!is.numeric(extra) || !is.null(dim(extra)) || any(!is.finite(extra))) {
    .ordinate_error("Supply finite numeric extra knot locations.")
  }
  if (!is.numeric(probs) || !is.null(dim(probs)) || any(!is.finite(probs)) ||
      any(probs <= 0 | probs >= 1)) {
    .ordinate_error("Supply quantile probabilities strictly inside (0, 1).")
  }
  if (!is.logical(compact) || length(compact) != 1L || is.na(compact)) {
    .ordinate_error("Supply a logical compact flag.")
  }
  if (lo == hi) {
    return(list(u = numeric(0), w = numeric(0), log_u = numeric(0),
                log_1mu = numeric(0), mass_error = 0))
  }
  .beta_quad_nodes(A, B, extra = extra, lo = lo, hi = hi, n_gl = as.integer(n_gl),
                   probs = probs, compact = compact)
}

