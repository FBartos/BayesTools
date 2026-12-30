# Integrate the two-coordinate convolution S = w[1]*X1 + w[2]*X2 + sum(fixed_w*fixed_x)
# directly on the z-coordinate of one factor, anchoring panels at BOTH laws' quantiles,
# support edges, and singular endpoints while determining exact signed endpoint residuals
# directly against the unrounded threshold and fixed coordinates.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Convolution of two weighted prior coordinates
#'
#' Integrates the two continuous terms left by `bt_linear_probability()` and `bt_linear_partition()`.
#'
#' @section Model and estimand of the two-term prior:
#' Within one prior branch take independent continuous \eqn{Y,Z}
#' with normalized densities \eqn{f,g} (`selected`, `mixture`). For
#' \eqn{T=c+aY+bZ}, with weights `w_l`, `w_s` and fixed sum
#' \eqn{c=\sum_j w_j x_j}, find its density and strict tails at `at`.
#' The atom probability is zero.
#'
#' @section Derivation:
#' 1. Condition on \eqn{Z=z}. The inverse and its slope are
#'    \eqn{y(z)=(t-c-bz)/a} (`y_sel`) and \eqn{\partial y/\partial t=1/a}.
#'    Write \eqn{F_a=F_Y} if \eqn{a>0}, and \eqn{F_a=1-F_Y} otherwise.
#'    Then `eval_points` integrates
#'    \deqn{(f_T(t),P(T<t),P(T>t))=\int g(z)\left[\frac{f(y(z))}{|a|},F_a(y(z)),1-F_a(y(z))\right]dz.}
#' 2. Intersect the support of \eqn{Z} with the inverse images of the ends
#'    of \eqn{Y} to get `z_a`, `z_b`. Outside this intersection the entire
#'    lower strip contributes to `base_bel` if \eqn{b>0} and to `base_abv`
#'    otherwise. Reverse for the upper strip. `corner_res` sums
#'    \eqn{ay+bz+c-t} before rounding to retain signed distances.
#' 3. At outer contact, let the two inward densities be asymptotic to
#'    \eqn{C_1 d^{r-1}} and \eqn{C_2 d^{s-1}} for \eqn{Z,Y} respectively
#'    as in `bt_law_end_asymp()`. At distance \eqn{h} into the sum, split
#'    it into \eqn{hu,h(1-u)}. The substitution contributes \eqn{h\,du}.
#'    \deqn{f_T(t)\sim\frac{C_1 C_2 h^{r+s-1}}{|b|^r |a|^s}\int_0^1 u^{r-1}(1-u)^{s-1}\,du}
#'    `touch_density` uses the beta integral when the power is zero, zero
#'    for positive power and infinity for negative power. At a shared end
#'    of a nonempty overlap the integrand behaves as \eqn{d^{r+s-2}},
#'    so `dens_inf` includes equality at \eqn{r+s=1}.
#' 4. Split at quantiles of both laws. `.conv_gl_rule()` maps Legendre
#'    eigenvalues to the unit interval with squared first eigenvector
#'    entries as weights. For panel width \eqn{D}, use distance
#'    \eqn{Du^q} and derivative \eqn{Dqu^{q-1}}. `.conv_end_order()`
#'    supplies beta and gamma powers for `q_l`, `q_r`. A narrow overlap
#'    uses two half-width panels. Infinite tails use \eqn{Lu/(1-u)}
#'    and derivative \eqn{L/(1-u)^2}, with `tail_sc` \eqn{L}.
#' 5. Compare successive rules and integrated `mix_mass` against `active_mass`.
#'    Fall back to adaptive integration if needed. Divide the two tails by
#'    their checked sum `tot_f`.
#'
#' @section What must not change:
#' Keep both scale factors at contact. A density pole can coexist with finite probabilities.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `maths/checks/contrast-identities.wl`
#' * `tests/testthat/test-maths-t8.R`
#' * `tests/testthat/test-ordinates.R`
#'
#' @param laws Two independent continuous laws.
#' @param w Signed nonzero weights.
#' @param at Threshold.
#' @param need Requested density, probabilities or both.
#' @param fixed_w,fixed_x Fixed product terms.
#' @return Density, strict tails and zero atom, with unused fields set to zero.
#' @noRd
.convolve_pair <- function(laws, w, at, need = "all", fixed_w = numeric(0), fixed_x = numeric(0)) {
  span <- vapply(laws, function(law) diff(bt_quantile(law, c(0.1, 0.9))), 0)
  sing <- vapply(laws, function(law) {
    min(.conv_end_order(law, "lower"), .conv_end_order(law, "upper")) < 1
  }, logical(1))
  if (sing[1L] && !sing[2L]) {
    large <- 1L; small <- 2L
  } else if (sing[2L] && !sing[1L]) {
    large <- 2L; small <- 1L
  } else {
    large <- which.max(abs(w) * span)
    small <- 3L - large
  }
  selected <- laws[[large]]
  mixture <- laws[[small]]
  w_l <- unname(w[large])
  w_s <- unname(w[small])
  ctx_mix <- .law_context(mixture)
  ctx_sel <- .law_context(selected)

  offset <- .exact_dot_vec(fixed_w, fixed_x)
  at_adj <- at - offset
  ratio_w <- abs(w_s / w_l)
  same_sign <- w_s * w_l > 0
  sel_side_a <- if (same_sign) "upper" else "lower"
  sel_side_b <- if (same_sign) "lower" else "upper"
  sel_end_a <- if (same_sign) selected$upper else selected$lower
  sel_end_b <- if (same_sign) selected$lower else selected$upper

  corner_res <- function(y_val, z_val) {
    .exact_sum_prods(c(w_l, w_s, unname(fixed_w), -1), c(y_val, z_val, unname(fixed_x), at))
  }

  touch_density <- function(mix_side, sel_side) {
    if (identical(need, "probability")) return(0)
    a1 <- .conv_end_asymp(mixture, ctx_mix, mix_side)
    a2 <- .conv_end_asymp(selected, ctx_sel, sel_side)
    if (!is.finite(a1$log_c) || !is.finite(a2$log_c)) return(0)
    ord_diff <- .exact_sum_prods(c(1, 1, -1), c(a1$order, a2$order, 1))
    if (ord_diff < 0) return(Inf)
    if (ord_diff == 0) {
      return(exp(a1$log_c + a2$log_c + lbeta(a1$order, a2$order) -
                   a1$order * log(abs(w_s)) - a2$order * log(abs(w_l))))
    }
    0
  }

  z_lo <- mixture$lower
  z_hi <- mixture$upper
  z_sel_raw <- (at_adj - w_l * c(selected$lower, selected$upper)) / w_s
  if (any(is.nan(z_sel_raw))) .ordinate_error("Invalid integration boundary.")
  z_sel_ends <- sort(z_sel_raw)

  # Exact disjointness and outer touching-boundary checks using unrounded corner residuals.
  diff_hi_a <- Inf
  if (is.finite(z_hi) && is.finite(sel_end_a)) {
    diff_hi_a <- corner_res(sel_end_a, z_hi) / w_s
    if (diff_hi_a <= 0) {
      bel <- as.numeric(w_s > 0)
      dens_touch <- if (diff_hi_a == 0) touch_density("upper", sel_side_a) else 0
      return(c(density = dens_touch, below = bel, above = 1 - bel, atom = 0))
    }
  }
  diff_b_lo <- Inf
  if (is.finite(z_lo) && is.finite(sel_end_b)) {
    diff_b_lo <- -corner_res(sel_end_b, z_lo) / w_s
    if (diff_b_lo <= 0) {
      bel <- as.numeric(w_s < 0)
      dens_touch <- if (diff_b_lo == 0) touch_density("lower", sel_side_b) else 0
      return(c(density = dens_touch, below = bel, above = 1 - bel, atom = 0))
    }
  }

  z_a <- max(z_lo, z_sel_ends[1L])
  z_b <- min(z_hi, z_sel_ends[2L])

  # Determine which coordinate clips each integration endpoint from exact signed residuals.
  if (!is.finite(z_a)) {
    gap_z_mix_a <- Inf; gap_z_sel_a <- Inf; gap_sel_a <- Inf
  } else if (is.finite(z_lo) && is.finite(sel_end_a)) {
    delta_a <- corner_res(sel_end_a, z_lo) / w_s
    if (delta_a > 0) {
      z_a <- z_lo
      gap_z_mix_a <- 0
      gap_z_sel_a <- delta_a
      gap_sel_a <- ratio_w * delta_a
    } else if (delta_a < 0) {
      gap_sel_a <- 0
      gap_z_sel_a <- 0
      gap_z_mix_a <- -delta_a
    } else {
      z_a <- z_lo
      gap_sel_a <- 0
      gap_z_sel_a <- 0
      gap_z_mix_a <- 0
    }
  } else if (is.finite(z_lo)) {
    z_a <- z_lo
    gap_z_mix_a <- 0; gap_z_sel_a <- Inf; gap_sel_a <- Inf
  } else {
    gap_z_mix_a <- Inf; gap_z_sel_a <- 0; gap_sel_a <- 0
  }

  if (!is.finite(z_b)) {
    gap_z_mix_b <- Inf; gap_z_sel_b <- Inf; gap_sel_b <- Inf
  } else if (is.finite(z_hi) && is.finite(sel_end_b)) {
    delta_b <- -corner_res(sel_end_b, z_hi) / w_s
    if (delta_b > 0) {
      z_b <- z_hi
      gap_z_mix_b <- 0
      gap_z_sel_b <- delta_b
      gap_sel_b <- ratio_w * delta_b
    } else if (delta_b < 0) {
      gap_sel_b <- 0
      gap_z_sel_b <- 0
      gap_z_mix_b <- -delta_b
    } else {
      z_b <- z_hi
      gap_sel_b <- 0
      gap_z_sel_b <- 0
      gap_z_mix_b <- 0
    }
  } else if (is.finite(z_hi)) {
    z_b <- z_hi
    gap_z_mix_b <- 0; gap_z_sel_b <- Inf; gap_sel_b <- Inf
  } else {
    gap_z_mix_b <- Inf; gap_z_sel_b <- 0; gap_sel_b <- 0
  }

  mix_sc <- abs(span[small])
  sel_sc <- abs(w_l * span[large] / w_s)
  is_outer_hi <- gap_sel_a == 0 && gap_z_mix_b == 0 && is.finite(diff_hi_a) && diff_hi_a > 0
  is_outer_lo <- gap_z_mix_a == 0 && gap_sel_b == 0 && is.finite(diff_b_lo) && diff_b_lo > 0
  sp_exact <- if (is_outer_hi) diff_hi_a else if (is_outer_lo) diff_b_lo else Inf
  outer_ref_sc <- max(1, abs(if (is_outer_hi) z_hi else if (is_outer_lo) z_lo else 0), mix_sc, sel_sc)
  narrow_outer <- (is_outer_hi || is_outer_lo) && is.finite(sp_exact) && sp_exact > 0 &&
    sp_exact < 1e-6 * outer_ref_sc

  if (!narrow_outer && z_a >= z_b) {
    ratio_str <- format(max(ratio_w, 1 / ratio_w), digits = 3L)
    .ordinate_error(paste0(
      "The prior convolution could not be resolved (component weight ratio ", ratio_str,
      "). Rescale the terms to a comparable magnitude."
    ))
  }

  if (narrow_outer) {
    if (is_outer_hi) {
      p_hi_out <- 0
      active_mass <- .conv_law_tails(mixture, ctx_mix, z_hi - sp_exact, 1,
                                     if (is.finite(z_lo)) max(0, (z_hi - z_lo) - sp_exact) else Inf,
                                     sp_exact)$above
      p_lo_out <- max(0, 1 - active_mass)
    } else {
      p_lo_out <- 0
      active_mass <- .conv_law_tails(mixture, ctx_mix, z_lo + sp_exact, 1,
                                     sp_exact,
                                     if (is.finite(z_hi)) max(0, (z_hi - z_lo) - sp_exact) else Inf)$below
      p_hi_out <- max(0, 1 - active_mass)
    }
    base_bel <- if (w_s > 0) p_lo_out else p_hi_out
    base_abv <- if (w_s > 0) p_hi_out else p_lo_out
    dens_inf <- FALSE
    need_dens <- !identical(need, "probability")
    ord_lo <- if (is_outer_hi) .conv_end_order(selected, sel_side_a) else .conv_end_order(mixture, "lower")
    ord_hi <- if (is_outer_hi) .conv_end_order(mixture, "upper") else .conv_end_order(selected, sel_side_b)
    q_l <- if (ord_lo < 1) {
      min(64, max(2, ceiling(2 / max(0.05, ord_lo))))
    } else if (is.finite(ord_lo) && ord_lo != floor(ord_lo)) 2 else 1
    q_r <- if (ord_hi < 1) {
      min(64, max(2, ceiling(2 / max(0.05, ord_hi))))
    } else if (is.finite(ord_hi) && ord_hi != floor(ord_hi)) 2 else 1
    has_left_inf <- FALSE
    has_right_inf <- FALSE
    nb <- 0L
    raw_br <- numeric(0)
    u_br_l <- c(0, 1)
    u_br_r <- c(0, 1)
    tail_sc <- max(1e-6, mix_sc, sel_sc)
    cap_lo <- if (is_outer_hi) z_hi - sp_exact else z_lo
    cap_hi <- if (is_outer_hi) z_hi else z_lo + sp_exact
  } else {
    p_lo_out <- if (is.finite(z_a) && gap_z_mix_a > 0) {
      if (is.finite(z_lo)) {
        .conv_law_tails(mixture, ctx_mix, z_a, 1, gap_z_mix_a,
                        if (is.finite(z_hi)) max(0, z_hi - z_a) else Inf)$below
      } else {
        bt_law_probability(mixture, z_a)$below
      }
    } else 0
    p_hi_out <- if (is.finite(z_b) && gap_z_mix_b > 0) {
      if (is.finite(z_hi)) {
        .conv_law_tails(mixture, ctx_mix, z_b, 1,
                        if (is.finite(z_lo)) max(0, z_b - z_lo) else Inf,
                        gap_z_mix_b)$above
      } else {
        bt_law_probability(mixture, z_b)$above
      }
    } else 0
    base_bel <- if (w_s > 0) p_lo_out else p_hi_out
    base_abv <- if (w_s > 0) p_hi_out else p_lo_out
    active_mass <- if (gap_z_mix_a == 0 && gap_z_mix_b == 0) {
      1
    } else if (p_lo_out + p_hi_out <= 0.5) {
      max(0, 1 - p_lo_out - p_hi_out)
    } else if (gap_z_mix_a == 0) {
      if (is.finite(z_hi)) {
        .conv_law_tails(mixture, ctx_mix, z_b, 1,
                        if (is.finite(z_lo)) max(0, z_b - z_lo) else Inf,
                        gap_z_mix_b)$below
      } else {
        bt_law_probability(mixture, z_b)$below
      }
    } else if (gap_z_mix_b == 0) {
      if (is.finite(z_lo)) {
        .conv_law_tails(mixture, ctx_mix, z_a, 1, gap_z_mix_a,
                        if (is.finite(z_hi)) max(0, z_hi - z_a) else Inf)$above
      } else {
        bt_law_probability(mixture, z_a)$above
      }
    } else {
      pl <- bt_law_probability(mixture, z_a)
      ph <- bt_law_probability(mixture, z_b)
      if (pl$above < ph$below) max(0, pl$above - ph$above) else max(0, ph$below - pl$below)
    }

    q_grid <- c(1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99,
                1 - 1e-4, 1 - 1e-6, 1 - 1e-9, 1 - 1e-12)
    z_mix_q <- bt_quantile(mixture, q_grid)
    z_sel_q <- (at_adj - w_l * bt_quantile(selected, q_grid)) / w_s
    z_med_mix <- bt_quantile(mixture, 0.5)
    z_med_sel <- (at_adj - w_l * bt_quantile(selected, 0.5)) / w_s
    z_raw <- c(z_mix_q, z_sel_q, 0.5 * (z_med_mix + z_med_sel))
    z_in <- z_raw[is.finite(z_raw) & z_raw > z_a & z_raw < z_b]

    tail_sc <- max(1e-6, mix_sc, sel_sc)
    cap_lo <- if (is.finite(z_a)) z_a else if (length(z_in)) min(z_in) else min(0, if (is.finite(z_b)) z_b - tail_sc else -tail_sc)
    cap_hi <- if (is.finite(z_b)) z_b else if (length(z_in)) max(z_in) else max(0, if (is.finite(z_a)) z_a + tail_sc else tail_sc)
    if (cap_hi <= cap_lo) {
      if (!is.finite(z_a)) cap_lo <- cap_hi - tail_sc
      if (!is.finite(z_b)) cap_hi <- cap_lo + tail_sc
    }

    span_fin <- cap_hi - cap_lo

    ord_mix_lo_ex <- if (is.finite(z_a) && gap_z_mix_a == 0) .conv_end_order(mixture, "lower") else 1
    ord_mix_hi_ex <- if (is.finite(z_b) && gap_z_mix_b == 0) .conv_end_order(mixture, "upper") else 1
    ord_sel_a_ex <- if (is.finite(z_a) && gap_sel_a == 0) .conv_end_order(selected, sel_side_a) else 1
    ord_sel_b_ex <- if (is.finite(z_b) && gap_sel_b == 0) .conv_end_order(selected, sel_side_b) else 1
    dens_inf <- !identical(need, "probability") && (
      (is.finite(z_a) && gap_z_mix_a == 0 && gap_sel_a == 0 &&
         .exact_sum_prods(c(1, 1, -1), c(ord_mix_lo_ex, ord_sel_a_ex, 1)) <= 0) ||
      (is.finite(z_b) && gap_z_mix_b == 0 && gap_sel_b == 0 &&
         .exact_sum_prods(c(1, 1, -1), c(ord_mix_hi_ex, ord_sel_b_ex, 1)) <= 0)
    )
    need_dens <- !identical(need, "probability") && !dens_inf
    if (identical(need, "density") && dens_inf) {
      return(c(density = Inf, below = 0, above = 0, atom = 0))
    }

    # Activate power warps for both exact and near-boundary singularities (no endpoint snapping).
    near_lim <- 0.05 * span_fin
    ord_mix_lo <- if (is.finite(z_a) && gap_z_mix_a < near_lim) .conv_end_order(mixture, "lower") else 1
    ord_mix_hi <- if (is.finite(z_b) && gap_z_mix_b < near_lim) .conv_end_order(mixture, "upper") else 1
    ord_sel_a <- if (is.finite(z_a) && gap_z_sel_a < near_lim) .conv_end_order(selected, sel_side_a) else 1
    ord_sel_b <- if (is.finite(z_b) && gap_z_sel_b < near_lim) .conv_end_order(selected, sel_side_b) else 1
    ord_lo <- if (need_dens) min(ord_mix_lo + ord_sel_a - 1, ord_mix_lo, ord_sel_a) else min(ord_mix_lo, ord_sel_a)
    ord_hi <- if (need_dens) min(ord_mix_hi + ord_sel_b - 1, ord_mix_hi, ord_sel_b) else min(ord_mix_hi, ord_sel_b)
    q_l <- if (ord_lo < 1) {
      min(64, max(2, ceiling(2 / max(0.05, ord_lo))))
    } else if (is.finite(ord_lo) && ord_lo != floor(ord_lo)) 2 else 1
    q_r <- if (ord_hi < 1) {
      min(64, max(2, ceiling(2 / max(0.05, ord_hi))))
    } else if (is.finite(ord_hi) && ord_hi != floor(ord_hi)) 2 else 1

    tol_b <- 1e-12 * max(1, span_fin)
    min_sc <- min(max(1e-12, mix_sc), max(1e-12, sel_sc))
    guard_sc <- min(0.15 * min(1, span_fin), 0.1 * min_sc)
    lo_g <- if (q_l > 1) cap_lo + guard_sc else cap_lo + tol_b
    hi_g <- if (q_r > 1) cap_hi - guard_sc else cap_hi - tol_b
    z_mid <- sort(unique(z_in[z_in > lo_g & z_in < hi_g]))
    raw_br <- c(cap_lo, z_mid, cap_hi)
    if (length(raw_br) > 2L) {
      keep_br <- rep(TRUE, length(raw_br))
      last_k <- raw_br[1L]
      for (idx in 2L:(length(raw_br) - 1L)) {
        step_tol <- max(1e-14 * max(1, abs(raw_br[idx])),
                        min(1e-12 * max(1, abs(raw_br[idx])), 0.05 * min_sc))
        if (raw_br[idx] - last_k <= step_tol) {
          keep_br[idx] <- FALSE
        } else {
          last_k <- raw_br[idx]
        }
      }
      raw_br <- raw_br[keep_br]
    }
    if (length(raw_br) == 2L && is.finite(z_a) && is.finite(z_b)) {
      raw_br <- c(cap_lo, 0.5 * (cap_lo + cap_hi), cap_hi)
    }
    nb <- length(raw_br) - 1L
    has_left_inf <- !is.finite(z_a)
    has_right_inf <- !is.finite(z_b)
  }

  eval_points <- function(z_pts, d_a, d_b) {
    n_z <- length(z_pts)
    dens <- bel <- abv <- mix_d <- numeric(n_z)
    ok <- is.finite(z_pts) & d_a > 0 & d_b > 0
    if (!any(ok)) return(list(density = dens, below = bel, above = abv, mix = mix_d))
    idx <- which(ok)
    zv <- z_pts[idx]
    da <- d_a[idx]
    db <- d_b[idx]
    mix_d_lo <- if (is.finite(z_lo)) gap_z_mix_a + da else rep(Inf, length(idx))
    mix_d_hi <- if (is.finite(z_hi)) gap_z_mix_b + db else rep(Inf, length(idx))
    lm <- .conv_log_density(mixture, ctx_mix, zv, mix_d_lo, mix_d_hi)
    fin_m <- is.finite(lm)
    if (!any(fin_m)) return(list(density = dens, below = bel, above = abv, mix = mix_d))
    idx <- idx[fin_m]; zv <- zv[fin_m]; da <- da[fin_m]; db <- db[fin_m]; lm <- lm[fin_m]
    mix_d[idx] <- exp(lm)
    if (same_sign) {
      sel_d_hi <- if (is.finite(selected$upper)) gap_sel_a + ratio_w * da else rep(Inf, length(idx))
      sel_d_lo <- if (is.finite(selected$lower)) gap_sel_b + ratio_w * db else rep(Inf, length(idx))
    } else {
      sel_d_lo <- if (is.finite(selected$lower)) gap_sel_a + ratio_w * da else rep(Inf, length(idx))
      sel_d_hi <- if (is.finite(selected$upper)) gap_sel_b + ratio_w * db else rep(Inf, length(idx))
    }
    y_sel <- if (narrow_outer) {
      if (is_outer_hi) {
        if (same_sign) selected$upper - ratio_w * da else selected$lower + ratio_w * da
      } else {
        if (same_sign) selected$lower + ratio_w * db else selected$upper - ratio_w * db
      }
    } else {
      (at_adj - w_s * zv) / w_l
    }
    if (need_dens) {
      ls <- .conv_log_density(selected, ctx_sel, y_sel, sel_d_lo, sel_d_hi) - log(abs(w_l))
      ld <- lm + ls
      ok_d <- is.finite(ld)
      if (any(ok_d)) dens[idx[ok_d]] <- exp(ld[ok_d])
    }
    if (!identical(need, "density")) {
      ps <- .conv_law_tails(selected, ctx_sel, y_sel, w_l, sel_d_lo, sel_d_hi)
      lb <- lm + ifelse(ps$below > 0, log(ps$below), -Inf)
      la <- lm + ifelse(ps$above > 0, log(ps$above), -Inf)
      ok_b <- is.finite(lb); ok_a <- is.finite(la)
      if (any(ok_b)) bel[idx[ok_b]] <- exp(lb[ok_b])
      if (any(ok_a)) abv[idx[ok_a]] <- exp(la[ok_a])
    }
    list(density = dens, below = bel, above = abv, mix = mix_d)
  }

  # Split warped u-panels at geometric crossover knees d = gap * 100^k so
  # near-endpoint singularities remain analytic on every sub-panel without moving the boundary.
  u_subbreaks <- function(gaps, sp_k, q_p) {
    pts <- c(0, 1)
    for (gz in gaps) {
      if (is.finite(gz) && gz > 0 && gz < sp_k) {
        d_cur <- gz
        while (d_cur < 0.5 * sp_k) {
          uk <- (d_cur / sp_k)^(1 / q_p)
          if (uk > 1e-14 && uk < 0.98) pts <- c(pts, uk)
          d_cur <- d_cur * 100
        }
      }
    }
    pts <- sort(unique(pts))
    keep <- c(TRUE, diff(pts) > 1e-9)
    pts <- pts[keep]
    if (pts[length(pts)] < 1) pts <- c(pts, 1)
    pts
  }

  if (!narrow_outer) {
    u_br_l <- if (is.finite(z_a) && q_l > 1 && nb >= 1L) {
      u_subbreaks(c(gap_z_sel_a, gap_z_mix_a), raw_br[2L] - raw_br[1L], q_l)
    } else c(0, 1)
    u_br_r <- if (is.finite(z_b) && q_r > 1 && nb >= 1L) {
      u_subbreaks(c(gap_z_sel_b, gap_z_mix_b), raw_br[nb + 1L] - raw_br[nb], q_r)
    } else c(0, 1)
  }

  eval_gl <- function(n_half) {
    gl <- .conv_gl_rule(n_half)
    if (narrow_outer) {
      u <- gl$x
      da_1 <- 0.5 * sp_exact * u^q_l
      db_1 <- sp_exact - da_1
      z_1 <- if (is_outer_hi) z_hi - db_1 else z_lo + da_1
      w_1 <- 0.5 * sp_exact * q_l * u^(q_l - 1) * gl$w
      db_2 <- 0.5 * sp_exact * u^q_r
      da_2 <- sp_exact - db_2
      z_2 <- if (is_outer_hi) z_hi - db_2 else z_lo + da_2
      w_2 <- 0.5 * sp_exact * q_r * u^(q_r - 1) * gl$w
      vals <- eval_points(c(z_1, z_2), c(da_1, da_2), c(db_1, db_2))
      w_all <- c(w_1, w_2)
      add_d <- sum(vals$density * w_all)
      add_bel <- sum(vals$below * w_all)
      add_abv <- sum(vals$above * w_all)
      mix_mass <- sum(vals$mix * w_all)
      return(c(density = add_d, below = base_bel + add_bel, above = base_abv + add_abv,
               add_sum = add_bel + add_abv, mix_mass = mix_mass))
    }
    n_tot <- nb + as.integer(has_left_inf) + as.integer(has_right_inf) +
      (length(u_br_l) - 2L) + (length(u_br_r) - 2L)
    z_list <- da_list <- db_list <- w_list <- vector("list", n_tot)
    pos <- 0L
    if (has_left_inf) {
      pos <- pos + 1L
      u <- gl$x
      sh <- tail_sc * u / (1 - u)
      z_list[[pos]] <- cap_lo - sh
      da_list[[pos]] <- rep(Inf, length(u))
      db_list[[pos]] <- if (is.finite(z_b)) (z_b - cap_lo) + sh else rep(Inf, length(u))
      w_list[[pos]] <- (tail_sc / (1 - u)^2) * gl$w
    }
    for (k in seq_len(nb)) {
      a_p <- raw_br[k]; b_p <- raw_br[k + 1L]; sp_k <- b_p - a_p
      if (sp_k <= 0) next
      if (k == 1L && is.finite(z_a) && q_l > 1) {
        for (j in seq_len(length(u_br_l) - 1L)) {
          u0 <- u_br_l[j]; u1 <- u_br_l[j + 1L]; du <- u1 - u0
          u <- u0 + du * gl$x
          pos <- pos + 1L
          da_k <- sp_k * u^q_l
          z_list[[pos]] <- a_p + da_k
          da_list[[pos]] <- da_k
          db_list[[pos]] <- if (is.finite(z_b)) (z_b - a_p) - da_k else rep(Inf, length(da_k))
          w_list[[pos]] <- sp_k * q_l * u^(q_l - 1) * du * gl$w
        }
      } else if (k == nb && is.finite(z_b) && q_r > 1) {
        for (j in seq_len(length(u_br_r) - 1L)) {
          u0 <- u_br_r[j]; u1 <- u_br_r[j + 1L]; du <- u1 - u0
          u <- u0 + du * gl$x
          pos <- pos + 1L
          db_k <- sp_k * u^q_r
          z_list[[pos]] <- b_p - db_k
          da_list[[pos]] <- if (is.finite(z_a)) (b_p - z_a) - db_k else rep(Inf, length(db_k))
          db_list[[pos]] <- db_k
          w_list[[pos]] <- sp_k * q_r * u^(q_r - 1) * du * gl$w
        }
      } else {
        pos <- pos + 1L
        u <- gl$x
        z_list[[pos]] <- a_p + sp_k * u
        da_list[[pos]] <- if (is.finite(z_a)) (a_p - z_a) + sp_k * u else rep(Inf, length(u))
        db_list[[pos]] <- if (is.finite(z_b)) (z_b - b_p) + sp_k * (1 - u) else rep(Inf, length(u))
        w_list[[pos]] <- sp_k * gl$w
      }
    }
    if (has_right_inf) {
      pos <- pos + 1L
      u <- gl$x
      sh <- tail_sc * u / (1 - u)
      z_list[[pos]] <- cap_hi + sh
      da_list[[pos]] <- if (is.finite(z_a)) (cap_hi - z_a) + sh else rep(Inf, length(u))
      db_list[[pos]] <- rep(Inf, length(u))
      w_list[[pos]] <- (tail_sc / (1 - u)^2) * gl$w
    }
    z_all <- unlist(z_list[seq_len(pos)], use.names = FALSE)
    da_all <- unlist(da_list[seq_len(pos)], use.names = FALSE)
    db_all <- unlist(db_list[seq_len(pos)], use.names = FALSE)
    w_all <- unlist(w_list[seq_len(pos)], use.names = FALSE)
    vals <- eval_points(z_all, da_all, db_all)
    add_d <- sum(vals$density * w_all)
    add_bel <- sum(vals$below * w_all)
    add_abv <- sum(vals$above * w_all)
    mix_mass <- sum(vals$mix * w_all)
    c(density = add_d, below = base_bel + add_bel, above = base_abv + add_abv,
      add_sum = add_bel + add_abv, mix_mass = mix_mass)
  }

  eval_adaptive <- function() {
    eval_panel <- function(fn, lo, hi) {
      mid <- 0.5 * (lo + hi)
      v_whole <- stats::integrate(fn, lo, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      v_split <- stats::integrate(fn, lo, mid, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value +
        stats::integrate(fn, mid, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      if (!is.finite(v_whole) || !is.finite(v_split) || v_whole < 0 || v_split < 0) stop("panel_invalid")
      c(whole = unname(v_whole), split = unname(v_split))
    }
    integrate_field <- function(field) {
      tot_split <- 0
      tot_err <- 0
      add_p <- function(res) {
        tot_split <<- tot_split + res[["split"]]
        tot_err <<- tot_err + abs(res[["whole"]] - res[["split"]])
      }
      if (narrow_outer) {
        add_p(eval_panel(function(u) {
          da_u <- 0.5 * sp_exact * u^q_l
          db_u <- sp_exact - da_u
          zv <- if (is_outer_hi) z_hi - db_u else z_lo + da_u
          eval_points(zv, da_u, db_u)[[field]] * 0.5 * sp_exact * q_l * u^(q_l - 1)
        }, 0, 1))
        add_p(eval_panel(function(u) {
          db_u <- 0.5 * sp_exact * u^q_r
          da_u <- sp_exact - db_u
          zv <- if (is_outer_hi) z_hi - db_u else z_lo + da_u
          eval_points(zv, da_u, db_u)[[field]] * 0.5 * sp_exact * q_r * u^(q_r - 1)
        }, 0, 1))
      }
      if (has_left_inf) {
        add_p(eval_panel(function(u) {
          sh <- tail_sc * u / (1 - u)
          da_u <- rep(Inf, length(u))
          db_u <- if (is.finite(z_b)) (z_b - cap_lo) + sh else rep(Inf, length(u))
          eval_points(cap_lo - sh, da_u, db_u)[[field]] * tail_sc / (1 - u)^2
        }, 0, 1))
      }
      for (k in seq_len(nb)) {
        a_p <- raw_br[k]; b_p <- raw_br[k + 1L]; sp_k <- b_p - a_p
        if (sp_k <= 0) next
        if (k == 1L && is.finite(z_a) && q_l > 1) {
          fn_l <- function(u) {
            da_u <- sp_k * u^q_l
            db_u <- if (is.finite(z_b)) (z_b - a_p) - da_u else rep(Inf, length(u))
            eval_points(a_p + da_u, da_u, db_u)[[field]] * sp_k * q_l * u^(q_l - 1)
          }
          for (j in seq_len(length(u_br_l) - 1L)) add_p(eval_panel(fn_l, u_br_l[j], u_br_l[j + 1L]))
        } else if (k == nb && is.finite(z_b) && q_r > 1) {
          fn_r <- function(u) {
            db_u <- sp_k * u^q_r
            da_u <- if (is.finite(z_a)) (b_p - z_a) - db_u else rep(Inf, length(u))
            eval_points(b_p - db_u, da_u, db_u)[[field]] * sp_k * q_r * u^(q_r - 1)
          }
          for (j in seq_len(length(u_br_r) - 1L)) add_p(eval_panel(fn_r, u_br_r[j], u_br_r[j + 1L]))
        } else {
          add_p(eval_panel(function(u) {
            da_u <- if (is.finite(z_a)) (a_p - z_a) + sp_k * u else rep(Inf, length(u))
            db_u <- if (is.finite(z_b)) (z_b - b_p) + sp_k * (1 - u) else rep(Inf, length(u))
            eval_points(a_p + sp_k * u, da_u, db_u)[[field]] * sp_k
          }, 0, 1))
        }
      }
      if (has_right_inf) {
        add_p(eval_panel(function(u) {
          sh <- tail_sc * u / (1 - u)
          da_u <- if (is.finite(z_a)) (cap_hi - z_a) + sh else rep(Inf, length(u))
          db_u <- rep(Inf, length(u))
          eval_points(cap_hi + sh, da_u, db_u)[[field]] * tail_sc / (1 - u)^2
        }, 0, 1))
      }
      if (!is.finite(tot_split) || tot_err > 1e-5 * max(1e-290, abs(tot_split))) stop("panel_mismatch")
      unname(tot_split)
    }
    tryCatch({
      d_val <- if (!need_dens) 0 else integrate_field("density")
      bel_add <- if (identical(need, "density")) 0 else integrate_field("below")
      abv_add <- if (identical(need, "density")) 0 else integrate_field("above")
      mix_m <- if (identical(need, "density") && active_mass > 1e-280) integrate_field("mix") else bel_add + abv_add
      c(density = d_val, below = base_bel + bel_add, above = base_abv + abv_add,
        add_sum = bel_add + abv_add, mix_mass = mix_m)
    }, error = function(e) c(density = NA_real_, below = NA_real_, above = NA_real_,
                             add_sum = NA_real_, mix_mass = NA_real_))
  }

  conv_ok <- function(old, new, tol) {
    if (active_mass > 1e-280 &&
        (!is.finite(new[["mix_mass"]]) || abs(new[["mix_mass"]] - active_mass) > max(10 * tol, 1e-4) * active_mass)) {
      return(FALSE)
    }
    if (need_dens) {
      d_new <- new[["density"]]; d_old <- old[["density"]]
      if (!is.finite(d_new) || abs(d_new - d_old) > tol * max(1e-290, abs(d_new))) return(FALSE)
    }
    if (!identical(need, "density")) {
      p_new <- c(new[["below"]], new[["above"]])
      p_old <- c(old[["below"]], old[["above"]])
      if (any(!is.finite(p_new))) return(FALSE)
      tot <- sum(p_new)
      if (!is.finite(tot) || abs(tot - 1) > max(10 * tol, 1e-5)) return(FALSE)
      if (active_mass > 1e-280 &&
          (!is.finite(new[["add_sum"]]) || abs(new[["add_sum"]] - active_mass) > max(10 * tol, 1e-4) * active_mass)) {
        return(FALSE)
      }
      if (any(abs(p_new - p_old) > tol * pmax(1e-290, abs(p_new)))) return(FALSE)
    }
    TRUE
  }

  c_c <- eval_gl(48L); c_f <- eval_gl(96L)
  settled <- conv_ok(c_c, c_f, 1e-6)
  if (!settled) {
    c_c <- c_f; c_f <- eval_gl(192L)
    settled <- conv_ok(c_c, c_f, 1e-5)
  }
  if (!settled) {
    c_ad <- eval_adaptive()
    mass_ok <- active_mass <= 1e-280 || (is.finite(c_ad[["mix_mass"]]) &&
      abs(c_ad[["mix_mass"]] - active_mass) <= 1e-4 * active_mass)
    dens_ok <- !need_dens || (is.finite(c_ad[["density"]]) && mass_ok)
    prob_ok <- identical(need, "density") ||
      (is.finite(c_ad[["below"]]) && is.finite(c_ad[["above"]]) &&
       abs(c_ad[["below"]] + c_ad[["above"]] - 1) <= 1e-4 &&
       (active_mass <= 1e-280 || (is.finite(c_ad[["add_sum"]]) &&
         abs(c_ad[["add_sum"]] - active_mass) <= 1e-4 * active_mass)))
    if (dens_ok && prob_ok) {
      c_f <- c_ad
      settled <- TRUE
    }
  }
  if (!settled) .ordinate_error("The prior convolution could not be resolved.")
  d_out <- if (dens_inf) Inf else unname(c_f[["density"]])
  if (identical(need, "density")) {
    return(c(density = d_out, below = 0, above = 0, atom = 0))
  }
  tot_f <- unname(c_f[["below"]] + c_f[["above"]])
  c(density = d_out, below = unname(c_f[["below"]]) / tot_f,
    above = unname(c_f[["above"]]) / tot_f, atom = 0)
}

