# One-sided orders at zero. Product limits use coeff only for order one.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' One-sided orders of a continuous total at zero
#'
#' The product integrals use these orders to classify the density at the offset.
#'
#' @section Model and estimand of the zero order:
#' For a total with normalized density \eqn{f_T}, identify which sides of
#' zero the support reaches and how the density behaves as \eqn{x\downarrow0}
#' on each active side \eqn{\epsilon=\pm1}. For power behavior write
#' \deqn{f_T(\epsilon x)\sim C_\epsilon x^{r_\epsilon-1}.}
#' The product limit needs the coefficient when \eqn{r_\epsilon=1}.
#'
#' @section Derivation:
#' 1. Check `lower` and `upper` separately. An absent side contributes
#'    nothing. At a regular interior point \eqn{r=1} and \eqn{C=f_T(0)}.
#'    A centered moment law of order \eqn{k} contains \eqn{x^{2k}},
#'    hence \eqn{r=2k+1}. Its `coeff` field is a zero placeholder.
#' 2. At a support endpoint use `.conv_end_asymp()`. For retained probability
#'    \eqn{Z}, a Beta law with shapes \eqn{a,b} at its natural lower end
#'    has \eqn{r=a,C=1/[Z B(a,b)]}. For gamma shape \eqn{a} and rate
#'    \eqn{\lambda}, \eqn{C=\lambda^a/[Z\Gamma(a)]}. A beta-prime law
#'    with shapes \eqn{a,b} and scale \eqn{s} has the same order \eqn{a}
#'    and \eqn{C=1/[Zs^a B(a,b)]} since \eqn{(1+x/s)^{-a-b}\to1}.
#'    For beta-prime \eqn{a\ne1} the helper returns infinite order at zero,
#'    which can give a wrong product limit or reciprocal moment.
#'
#' @section What must not change:
#' A side outside the support differs from a vanishing density on an
#' active side. The reciprocal moment near zero requires order above one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R`.
#'
#' @param law Continuous scalar total.
#' @return `left` and `right` records with `active`, `order` and `coeff`.
#' @noRd
.ordered_law_zero_asymp <- function(law) {
  ctx <- .law_context(law)
  empty <- list(order = Inf, coeff = 0, active = FALSE)
  right_active <- law$upper > 0 && law$lower <= 0
  left_active <- law$lower < 0 && law$upper >= 0
  side_info <- function(side_dir) {
    if (side_dir == "right" && !right_active) return(empty)
    if (side_dir == "left" && !left_active) return(empty)
    if (identical(law$distribution, "moment") && law$parameters$location == 0) {
      return(list(order = 2 * law$parameters$order + 1, coeff = 0, active = TRUE))
    }
    if (side_dir == "right" && law$lower == 0) {
      a <- .conv_end_asymp(law, ctx, "lower")
      return(list(order = a$order, coeff = if (is.finite(a$log_c)) exp(a$log_c) else 0, active = TRUE))
    }
    if (side_dir == "left" && law$upper == 0) {
      a <- .conv_end_asymp(law, ctx, "upper")
      return(list(order = a$order, coeff = if (is.finite(a$log_c)) exp(a$log_c) else 0, active = TRUE))
    }
    ld0 <- .law_log_density(ctx, 0)
    if (is.finite(ld0)) return(list(order = 1, coeff = exp(ld0), active = TRUE))
    if (ld0 == -Inf) return(list(order = Inf, coeff = 0, active = TRUE))
    list(order = 0.5, coeff = Inf, active = TRUE)
  }
  list(left = side_info("left"), right = side_info("right"))
}

# Compute E[|T|^{-1} * 1_{T > 0}] (sign_dir = 1) or E[|T|^{-1} * 1_{T < 0}] (sign_dir = -1).
# Uses exact closed forms for Gamma, Inverse-Gamma, and Beta (including truncated),
# and a power-warped boundary transform x = u^(1/(r-1)) when density order r in (1, 2).
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Reciprocal moment on one side of zero
#'
#' Used in product densities when the total has a finite reciprocal moment.
#'
#' @section Model and estimand of a signed reciprocal integral:
#' For the declared continuous total \eqn{T} and `sign_dir`
#' \eqn{\epsilon=\pm1}, compute
#' \deqn{M_\epsilon=E[1_{\epsilon T>0}/|T|]=\int_{\mathrm{lo}}^{\mathrm{hi}} f_T(\epsilon x)\,\frac{dx}{x}.}
#' The limits are the positive part of the reflected or original support.
#'
#' @section Derivation:
#' 1. For a gamma density of shape \eqn{r>1} and rate \eqn{\lambda},
#'    division by \eqn{x} lowers its shape by one. For a Beta density
#'    it lowers the first shape \eqn{a>1}. With \eqn{Z} denoting the mass
#'    of the integration interval under each indicated untruncated law,
#'    `num` and `den` give the ratios in
#'    \deqn{M_+^{\mathrm{gamma}}=\frac{\lambda}{r-1}\frac{Z_{r-1}}{Z_r},\qquad M_+^{\mathrm{beta}}=\frac{a+b-1}{a-1}\frac{Z_{a-1,b}}{Z_{a,b}}.}
#' 2. For inverse gamma shape \eqn{a} and scale \eqn{b}, the reciprocal
#'    has gamma density with rate \eqn{b} by the Jacobian \eqn{1/u^2}
#'    of \eqn{x=1/u}. Multiplication by \eqn{u} raises its shape by one.
#'    On the reciprocal interval the result is \eqn{(a/b) Z_{a+1}/Z_a}.
#' 3. Otherwise split at `q_raw`. Near zero with order \eqn{1<r<2},
#'    \eqn{u=x^{r-1}} gives \eqn{dx/x=du/[(r-1)u]}. In an infinite
#'    tail substitute \eqn{x=\mathrm{cap}/t} and reverse the limits,
#'    giving \eqn{dt/t}. Compare 32 and 64 nodes per panel, using 96
#'    if they disagree beyond \eqn{10^{-6}\max(1,|M_{64}|)}.
#'
#' @section What must not change:
#' Retain the probability of the side. Only the original prior truncation
#' enters the denominator.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-t9.R`.
#'
#' @param law Normalized total law with a finite integral on this side.
#' @param sign_dir Select positive or negative values.
#' @return The contribution of that side to the absolute reciprocal moment.
#' @noRd
.ordered_inv_abs_moment <- function(law, sign_dir = 1) {
  lo <- if (sign_dir > 0) max(0, law$lower) else max(0, -law$upper)
  hi <- if (sign_dir > 0) max(0, law$upper) else max(0, -law$lower)
  if (!(hi > lo)) return(0)
  p_lo <- if (sign_dir > 0) bt_law_probability(law, lo)$below else bt_law_probability(law, -lo)$above
  p_hi <- if (sign_dir > 0) bt_law_probability(law, hi)$below else bt_law_probability(law, -hi)$above
  if (p_hi <= p_lo) return(0)

  # Exact analytic inverse moments for common positive-support laws.
  if (sign_dir > 0) {
    dist <- law$distribution
    par <- law$parameters
    if (identical(dist, "gamma") && par$shape > 1) {
      r <- par$shape
      lam <- par$rate
      num <- if (is.finite(hi)) {
        stats::pgamma(hi, r - 1, rate = lam) - stats::pgamma(lo, r - 1, rate = lam)
      } else {
        stats::pgamma(lo, r - 1, rate = lam, lower.tail = FALSE)
      }
      den <- if (is.finite(hi)) {
        stats::pgamma(hi, r, rate = lam) - stats::pgamma(lo, r, rate = lam)
      } else {
        stats::pgamma(lo, r, rate = lam, lower.tail = FALSE)
      }
      if (is.finite(num) && is.finite(den) && den > 0) return((lam / (r - 1)) * (num / den))
    } else if (identical(dist, "invgamma")) {
      a <- par$shape
      b <- par$scale
      if (lo == 0 && !is.finite(hi)) return(a / b)
      u_lo <- if (is.finite(hi)) 1 / hi else 0
      u_hi <- if (lo > 0) 1 / lo else Inf
      num <- if (is.finite(u_hi)) {
        stats::pgamma(u_hi, a + 1, rate = b) - stats::pgamma(u_lo, a + 1, rate = b)
      } else {
        stats::pgamma(u_lo, a + 1, rate = b, lower.tail = FALSE)
      }
      den <- if (is.finite(u_hi)) {
        stats::pgamma(u_hi, a, rate = b) - stats::pgamma(u_lo, a, rate = b)
      } else {
        stats::pgamma(u_lo, a, rate = b, lower.tail = FALSE)
      }
      if (is.finite(num) && is.finite(den) && den > 0) return((a / b) * (num / den))
    } else if (identical(dist, "beta") && par$alpha > 1) {
      a <- par$alpha
      b <- par$beta
      num <- stats::pbeta(min(1, hi), a - 1, b) - stats::pbeta(max(0, lo), a - 1, b)
      den <- stats::pbeta(min(1, hi), a, b) - stats::pbeta(max(0, lo), a, b)
      if (is.finite(num) && is.finite(den) && den > 0) return(((a + b - 1) / (a - 1)) * (num / den))
    }
  }

  ctx <- .law_context(law)
  as_T <- .ordered_law_zero_asymp(law)
  side <- if (sign_dir > 0) as_T$right else as_T$left
  r_ord <- if (lo == 0 && isTRUE(side$active)) side$order else Inf

  probs <- p_lo + (p_hi - p_lo) * c(1e-4, 1e-2, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1 - 1e-4)
  q_raw <- if (sign_dir > 0) bt_quantile(law, probs) else -bt_quantile(law, 1 - probs)
  q_raw <- sort(unique(q_raw[is.finite(q_raw) & q_raw > lo & q_raw < hi]))

  eval_quad <- function(n_gl) {
    rule <- .ordered_gl_rule(n_gl)
    total <- 0
    cap <- if (is.finite(hi)) hi else if (length(q_raw)) max(q_raw) else max(1, lo + 1)
    pts <- unique(c(lo, q_raw, cap))
    # Power-warp [0, b0] via x = u^(1/(r-1)) whenever r in (1, 2) so x^(r-2) dx = du/(r-1) is smooth.
    start_p <- 1L
    if (lo == 0 && is.finite(r_ord) && r_ord > 1 && r_ord < 2 && length(pts) >= 2L) {
      alpha_w <- r_ord - 1
      # Warp all panels up to the first median/unit split point for uniform smoothness.
      b_warp <- pts[min(length(pts), 4L)]
      u_pts <- unique(c(0, pts[pts > 0 & pts <= b_warp]^alpha_w))
      for (k in seq_len(length(u_pts) - 1L)) {
        ua <- u_pts[k]; ub <- u_pts[k + 1L]
        if (!(ub > ua)) next
        u <- ua + (ub - ua) * rule$x
        x <- u^(1 / alpha_w)
        val <- if (sign_dir > 0) x else -x
        ld <- .law_log_density(ctx, val)
        ok <- is.finite(ld) & u > 0
        if (any(ok)) {
          total <- total + (ub - ua) * sum(rule$w[ok] * exp(ld[ok] - log(alpha_w) - log(u[ok])))
        }
      }
      start_p <- match(b_warp, pts)
    }
    if (start_p < length(pts)) {
      for (p in seq.int(start_p, length(pts) - 1L)) {
        a0 <- pts[p]; b0 <- pts[p + 1L]
        if (!(b0 > a0)) next
        x <- a0 + (b0 - a0) * rule$x
        val <- if (sign_dir > 0) x else -x
        ld <- .law_log_density(ctx, val)
        ok <- is.finite(ld)
        if (any(ok)) total <- total + (b0 - a0) * sum(rule$w[ok] * exp(ld[ok]) / x[ok])
      }
    }
    if (!is.finite(hi)) {
      # Tail [cap, Inf) via x = cap / t, t in (0, 1), dx / x = dt / t
      t <- rule$x
      x <- cap / t
      val <- if (sign_dir > 0) x else -x
      ld <- .law_log_density(ctx, val)
      ok <- is.finite(ld)
      if (any(ok)) total <- total + sum(rule$w[ok] * exp(ld[ok]) / t[ok])
    }
    total
  }

  v32 <- eval_quad(32L)
  v64 <- eval_quad(64L)
  if (is.finite(v32) && is.finite(v64) && abs(v64 - v32) <= 1e-6 * max(1, abs(v64))) {
    return(v64)
  }
  eval_quad(96L)
}

# Exact density of Y = s_sign * U * S_tilde * T at y = 0, where:
# - U ~ Beta(A_eff, B_eff) if has_zero_share is TRUE, else U == 1 (A_eff = Inf)
# - S_tilde > 0 is bounded away from 0 with finite E[1 / S_tilde] = inv_s_tilde
# - s_sign in {-1, +1} is the fixed sign of S.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Product density at zero for shares of one sign
#'
#' Used by the affine Beta, three-weight and uniform-sum product integrals.
#'
#' @section Model and estimand of the product limit:
#' Let \eqn{Y=\epsilon HUT}, where \eqn{\epsilon=\pm1}, \eqn{H} is positive
#' and bounded away from zero, \eqn{U\sim\mathrm{Beta}(A,B)} or identically
#' one, and the continuous total \eqn{T}, \eqn{H} and \eqn{U} are independent.
#' Find the density limit from inside the support at zero. If both sides
#' occur, a common limit is required.
#'
#' @section Derivation:
#' 1. Factor out `inv_s_tilde` \eqn{=E[1/H]}. For a side of the total
#'    with order \eqn{r}, conditioning on \eqn{U=u} introduces \eqn{1/u}.
#'    Near zero the part with both factors small is proportional to
#'    \deqn{|y|^{r-1}\int_{|y|/\delta}^{\delta} u^{A-r-1}\,du}
#'    for fixed small \eqn{\delta}. This gives order \eqn{\min(A,r)}
#'    with a log multiplier at equality. A smaller order than one or
#'    two unit orders gives infinity. Two orders above one give zero.
#' 2. For \eqn{r=1<A}, multiply the total's limit `c_eff` by
#'    \eqn{B(A-1,B)/B(A,B)=(A+B-1)/(A-1)} and `inv_s_tilde`.
#'    For constant \eqn{U} use factor one and order infinity.
#' 3. For \eqn{A=1<r}, condition on the total instead. The Beta density
#'    at zero is \eqn{B}, so each supported side gives
#'    \eqn{B M_\pm E[1/H]} from `.ordered_inv_abs_moment()`.
#'    `s_sign` only exchanges the two limits. The code checks agreement
#'    to \eqn{10^{-6}} times the larger of one and the two compared values.
#'
#' @section What must not change:
#' Compare the two sides when both exist. Adding two equal limits would
#' double the density. A divergent density does not create an atom.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R`.
#'
#' @param law_T Continuous total law.
#' @param s_sign Fixed sign of the projected allocation.
#' @param inv_s_tilde Mean reciprocal of the positive factor.
#' @param has_zero_share Whether there is a Beta mass on nonzero weights.
#' @param A_eff,B_eff Concentrations on nonzero and zero weights.
#' @return Density at zero, possibly infinite.
#' @noRd
.ordered_zero_density_onesign <- function(law_T, s_sign, inv_s_tilde, has_zero_share = FALSE,
                                          A_eff = Inf, B_eff = 0) {
  as_T <- .ordered_law_zero_asymp(law_T)
  orders <- c(if (as_T$left$active) as_T$left$order, if (as_T$right$active) as_T$right$order)
  r <- if (length(orders)) min(orders) else Inf
  A <- if (has_zero_share) A_eff else Inf
  if (min(r, A) < 1 - 1e-12 || (abs(r - 1) <= 1e-12 && abs(A - 1) <= 1e-12)) {
    return(Inf)
  }
  if (min(r, A) > 1 + 1e-12) {
    return(0)
  }
  if (abs(r - 1) <= 1e-12 && A > 1) {
    c_l <- if (as_T$left$active) {
      if (abs(as_T$left$order - 1) <= 1e-12) as_T$left$coeff else 0
    } else NA_real_
    c_r <- if (as_T$right$active) {
      if (abs(as_T$right$order - 1) <= 1e-12) as_T$right$coeff else 0
    } else NA_real_
    if (!is.na(c_l) && !is.na(c_r)) {
      if (abs(c_l - c_r) > 1e-6 * max(1, c_l, c_r)) {
        .model_stop("The ordered product density has unequal left and right limits at zero.",
                    "BayesTools_linear_target_unavailable")
      }
      c_eff <- 0.5 * (c_l + c_r)
    } else {
      c_eff <- if (!is.na(c_r)) c_r else c_l
    }
    u_factor <- if (has_zero_share) (A + B_eff - 1) / (A - 1) else 1
    return(c_eff * u_factor * inv_s_tilde)
  }
  # Remaining case: has_zero_share && A == 1 && r > 1.
  has_pos <- law_T$upper > 0
  has_neg <- law_T$lower < 0
  m_pos <- if (has_pos) .ordered_inv_abs_moment(law_T, 1) else 0
  m_neg <- if (has_neg) .ordered_inv_abs_moment(law_T, -1) else 0
  if (has_pos && has_neg) {
    if (abs(m_pos - m_neg) > 1e-6 * max(1, m_pos, m_neg)) {
      .model_stop("The ordered product density has unequal left and right limits at zero.",
                  "BayesTools_linear_target_unavailable")
    }
    return(B_eff * m_pos * inv_s_tilde)
  }
  B_eff * (m_pos + m_neg) * inv_s_tilde
}

# Active s-intervals inside [s_min, s_max] where y / s in [t_lo, t_hi] (y != 0).
# Sign-specific product bounds are derived at .ordered_product_s_density().
.ordered_active_s_intervals <- function(y, t_lo, t_hi, s_min, s_max) {
  out <- list()
  if (s_max > 0) {
    p_lo <- max(0, s_min)
    p_hi <- s_max
    if (y > 0 && t_hi > 0) {
      a0 <- max(p_lo, if (is.finite(t_hi)) y / t_hi else 0)
      b0 <- min(p_hi, if (t_lo > 0) y / t_lo else Inf)
      if (b0 > a0) out[[length(out) + 1L]] <- c(a0, b0)
    } else if (y < 0 && t_lo < 0) {
      a0 <- max(p_lo, if (is.finite(t_lo)) y / t_lo else 0)
      b0 <- min(p_hi, if (t_hi < 0) y / t_hi else Inf)
      if (b0 > a0) out[[length(out) + 1L]] <- c(a0, b0)
    }
  }
  if (s_min < 0) {
    n_lo <- s_min
    n_hi <- min(0, s_max)
    if (y > 0 && t_lo < 0) {
      a0 <- max(n_lo, if (t_hi < 0) y / t_hi else -Inf)
      b0 <- min(n_hi, if (is.finite(t_lo)) y / t_lo else 0)
      if (b0 > a0) out[[length(out) + 1L]] <- c(a0, b0)
    } else if (y < 0 && t_hi > 0) {
      a0 <- max(n_lo, if (t_lo > 0) y / t_lo else -Inf)
      b0 <- min(n_hi, if (is.finite(t_hi)) y / t_hi else 0)
      if (b0 > a0) out[[length(out) + 1L]] <- c(a0, b0)
    }
  }
  out
}

