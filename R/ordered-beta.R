# Exact density & tails of L = offset + a * T * U where U ~ Beta(A, B) independent of T.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' A total multiplied by an allocation subset
#'
#' `.ordered_eval_component()` uses this integral when all nonzero
#' increment weights are equal.
#'
#' @section Model and estimand of a scaled Beta product:
#' Let \eqn{L=b+aTU}, where \eqn{b} is fixed, \eqn{a\ne0} and the
#' continuous total \eqn{T} is independent of the mass \eqn{U} on nonzero
#' weights. Aggregating Dirichlet concentrations gives
#' \eqn{U\sim\mathrm{Beta}(A,B)}. Find the continuous density and both
#' strict tails at \eqn{x}.
#'
#' @section Derivation:
#' 1. Set `y_raw` to \eqn{x-b} using the offset dot product, then
#'    \eqn{y=(x-b)/a}. For \eqn{y\ne0} the conditional transformation
#'    \eqn{t=y/u} gives
#'    \deqn{f_L(x)=\int_{u_{\rm lo}}^{u_{\rm hi}}\frac{f_T(y/u)}{|a|u}\frac{u^{A-1}(1-u)^{B-1}}{B(A,B)}\,du.}
#'    Intersect \eqn{0<u<1} with \eqn{t_{\rm lo}\le y/u\le t_{\rm hi}}.
#'    For positive \eqn{y}, start at \eqn{y/t_{\rm hi}} if the upper
#'    bound is positive and stop at \eqn{y/t_{\rm lo}} if the lower
#'    bound is positive. Reflect both \eqn{y,T} for negative \eqn{y}.
#' 2. For positive \eqn{a}, integrate \eqn{F_T(y/u)} for the lower tail
#'    and its complement for the upper tail. Swap for negative \eqn{a}.
#'    `mass_lo` and `mass_hi` add the Beta masses outside the active
#'    interval to the tails whose conditional probability there is one.
#'    `.beta_quad_nodes()` splits at images of total quantiles.
#' 3. At a singular total end \eqn{e}, change from \eqn{u} to \eqn{t}
#'    using \eqn{|du|/u=|dt|/|t|}. Write \eqn{f_T(t)\sim C|t-e|^{q-1}}.
#'    `eval_t_end_panel` sets \eqn{|t-e|=\Delta z^{1/p}}, with Jacobian
#'    \eqn{\Delta z^{1/p-1}/p}. Use \eqn{p=q}, or \eqn{p=B+q-1} if
#'    \eqn{u=1} coincides with an inner total boundary, since
#'    \eqn{1-u=|t-e|/|t|} there. A nonpositive combined order diverges.
#' 4. Near a nonzero outer end \eqn{e} put `delta_e`
#'    \eqn{\delta=|ae-(x-b)|/|ae|} and \eqn{u=1-\delta w}.
#'    Then \eqn{|du|=\delta\,dw} and
#'    \eqn{|y/u-e|=|e|\delta(1-w)/u}. `eval_w_half` removes singular
#'    powers by integrating in \eqn{w^B} or \eqn{(1-w)^q}. For small
#'    distances \eqn{d} the end tail is \eqn{Cd^q/q}. Integrating the
#'    leading density in \eqn{w} gives
#'    \deqn{f_L(x)\sim\frac{C B(B,q)|e|^{q-1}}{|a|B(A,B)}\delta^{B+q-1}.}
#'    At the boundary this is infinite, finite or zero as \eqn{B+q}
#'    is below, equal to or above one.
#' 5. At `y_raw` zero use the sign of \eqn{aT} for tails and the cases
#'    of `.ordered_zero_density_onesign()` with \eqn{H=|a|} for density.
#'
#' @section What must not change:
#' Keep the absolute scale Jacobian and distinguish a shrinking outer
#' interval from an inner singularity at the same Beta endpoint.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/ordered-contrast.wl`, `tests/testthat/test-maths-t9.R`
#' and `tests/testthat/test-ordinates.R`.
#'
#' @param law_T Continuous total law.
#' @param a Common nonzero increment weight.
#' @param A,B Concentrations on nonzero and zero weights.
#' @param at Evaluation points.
#' @param fixed_w,fixed_x Factors in the offset dot product.
#' @param need Select density, probability or all fields.
#' @return Density, strict tails and zero atom.
#' @noRd
.ordered_scaled_beta_prob <- function(law_T, a, A, B, at, fixed_w = numeric(0),
                                      fixed_x = numeric(0), need = "all") {
  ctx <- .law_context(law_T)
  n <- length(at)
  dens <- left <- right <- numeric(n)
  fw_u <- unname(fixed_w)
  fx_u <- unname(fixed_x)
  log_abs_a <- log(abs(a))
  t_lo <- law_T$lower
  t_hi <- law_T$upper
  t_qs <- bt_quantile(law_T, c(1e-3, 0.02, 0.1, 0.25, 0.5, 0.75, 0.9, 0.98, 1 - 1e-3))
  t_qs <- t_qs[is.finite(t_qs) & t_qs != 0]

  for (i in seq_len(n)) {
    t_i <- at[i]
    if (!is.finite(t_i)) {
      dens[i] <- 0
      left[i] <- as.numeric(t_i > 0)
      right[i] <- 1 - left[i]
      next
    }
    y_raw <- if (length(fw_u)) {
      -.exact_sum_prods(c(fw_u, -1), c(fx_u, t_i))
    } else t_i

    if (y_raw == 0) {
      # Since U > 0 a.s., sign(a * T * U) == sign(a * T).
      p0 <- bt_law_probability(law_T, 0, scale = a, offset = 0)
      left[i] <- p0$below
      right[i] <- p0$above
      if (!identical(need, "probability")) {
        as_T <- .ordered_law_zero_asymp(law_T)
        orders <- c(if (as_T$left$active) as_T$left$order, if (as_T$right$active) as_T$right$order)
        r <- if (length(orders)) min(orders) else Inf
        if (min(r, A) < 1 - 1e-12 || (abs(r - 1) <= 1e-12 && abs(A - 1) <= 1e-12)) {
          dens[i] <- Inf
        } else if (min(r, A) > 1 + 1e-12) {
          dens[i] <- 0
        } else if (abs(r - 1) <= 1e-12 && A > 1) {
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
          dens[i] <- c_eff * (A + B - 1) / ((A - 1) * abs(a))
        } else if (abs(A - 1) <= 1e-12 && r > 1) {
          has_pos <- t_hi > 0
          has_neg <- t_lo < 0
          m_pos <- if (has_pos) .ordered_inv_abs_moment(law_T, 1) else 0
          m_neg <- if (has_neg) .ordered_inv_abs_moment(law_T, -1) else 0
          if (has_pos && has_neg) {
            if (abs(m_pos - m_neg) > 1e-6 * max(1, m_pos, m_neg)) {
              .model_stop("The ordered product density has unequal left and right limits at zero.",
                          "BayesTools_linear_target_unavailable")
            }
            dens[i] <- B * m_pos / abs(a)
          } else {
            dens[i] <- B * (m_pos + m_neg) / abs(a)
          }
        }
      }
      next
    }

    y <- y_raw / a
    # Exact compensated endpoint checks against finite outer support boundaries of a * T * U.
    r_hi_end <- if (y > 0 && is.finite(t_hi) && t_hi > 0) {
      .exact_sum_prods(c(fw_u, a, -1), c(fx_u, t_hi, t_i))
    } else NA_real_
    r_lo_end <- if (y < 0 && is.finite(t_lo) && t_lo < 0) {
      .exact_sum_prods(c(fw_u, a, -1), c(fx_u, t_lo, t_i))
    } else NA_real_
    # Strictly outside finite outer support boundary: zero density, exact tail probabilities.
    if ((!is.na(r_hi_end) && ((a > 0 && r_hi_end < 0) || (a < 0 && r_hi_end > 0))) ||
        (!is.na(r_lo_end) && ((a > 0 && r_lo_end > 0) || (a < 0 && r_lo_end < 0)))) {
      dens[i] <- 0
      if (!is.na(r_hi_end)) {
        left[i] <- as.numeric(a > 0)
      } else {
        left[i] <- as.numeric(a < 0)
      }
      right[i] <- 1 - left[i]
      next
    }
    at_hi_end <- !is.na(r_hi_end) && r_hi_end == 0
    at_lo_end <- !is.na(r_lo_end) && r_lo_end == 0

    # Determine subinterval [u_lo, u_hi] of (0, 1) where y / u in [t_lo, t_hi].
    if (y > 0) {
      if (t_hi <= 0) {
        dens[i] <- 0
        left[i] <- as.numeric(a > 0)
        right[i] <- 1 - left[i]
        next
      }
      u_lo <- if (is.finite(t_hi)) min(1, y / t_hi) else 0
      u_hi <- if (t_lo > 0) min(1, y / t_lo) else 1
    } else {
      if (t_lo >= 0) {
        dens[i] <- 0
        left[i] <- as.numeric(a < 0)
        right[i] <- 1 - left[i]
        next
      }
      u_lo <- if (is.finite(t_lo)) min(1, y / t_lo) else 0
      u_hi <- if (t_hi < 0) min(1, y / t_hi) else 1
    }
    # Strictly interior point close to finite outer endpoint (including 1-ULP or sub-ULP gaps):
    # evaluate with exact distance-from-endpoint substitution u = 1 - delta * w (zero cancellation).
    delta_hi <- if (!at_hi_end && !is.na(r_hi_end) && is.finite(t_hi) && t_hi > 0) {
      abs(r_hi_end) / (abs(a) * t_hi)
    } else Inf
    delta_lo <- if (!at_lo_end && !is.na(r_lo_end) && is.finite(t_lo) && t_lo < 0) {
      abs(r_lo_end) / (abs(a) * abs(t_lo))
    } else Inf
    a_hi <- if (is.finite(t_hi)) .conv_end_asymp(law_T, ctx, "upper") else NULL
    a_lo <- if (is.finite(t_lo)) .conv_end_asymp(law_T, ctx, "lower") else NULL
    rule_end <- .ordered_gl_rule(32L)

    far_from_opp <- if (y > 0 && t_lo > 0) y > t_lo * (1 + 1e-9) else if (y < 0 && t_hi < 0) y < t_hi * (1 + 1e-9) else TRUE
    if ((!at_hi_end && is.finite(delta_hi) && delta_hi > 0 && delta_hi <= 1e-6 && u_hi >= 1 && far_from_opp) ||
        (!at_lo_end && is.finite(delta_lo) && delta_lo > 0 && delta_lo <= 1e-6 && u_hi >= 1 && far_from_opp)) {
      use_hi <- !at_hi_end && is.finite(delta_hi) && delta_hi > 0 && delta_hi <= 1e-6
      delta_e <- if (use_hi) delta_hi else delta_lo
      t_end <- if (use_hi) t_hi else t_lo
      as_end <- if (use_hi) a_hi else a_lo
      sgn_t <- if (use_hi) -1 else 1
      q_t <- if (!is.null(as_end) && is.finite(as_end$order)) as_end$order else 1
      log_c_t <- if (!is.null(as_end) && is.finite(as_end$log_c)) as_end$log_c else -Inf
      lb_ab <- lbeta(A, B)
      log_de <- log(delta_e)
      log_te <- log(abs(t_end))
      eval_w_half <- function(side) {
        if (side == "left") {
          if (B < 1) {
            s_hi <- 0.5^B
            s_v <- s_hi * rule_end$x
            log_w <- (1 / B) * log(s_v)
            w_v <- exp(log_w)
            log_om_w <- log1p(-w_v)
            log_dw <- log(s_hi) - log(B) + (1 / B - 1) * log(s_v)
          } else {
            w_v <- 0.5 * rule_end$x
            log_w <- log(w_v)
            log_om_w <- log1p(-w_v)
            log_dw <- rep(log(0.5), length(w_v))
          }
        } else {
          if (q_t < 1) {
            s_hi <- 0.5^q_t
            s_v <- s_hi * rule_end$x
            log_om_w <- (1 / q_t) * log(s_v)
            om_w <- exp(log_om_w)
            w_v <- 1 - om_w
            log_w <- log1p(-om_w)
            log_dw <- log(s_hi) - log(q_t) + (1 / q_t - 1) * log(s_v)
          } else {
            om_w <- 0.5 * rule_end$x
            w_v <- 1 - om_w
            log_om_w <- log(om_w)
            log_w <- log1p(-om_w)
            log_dw <- rep(log(0.5), length(w_v))
          }
        }
        log_1mu <- log_de + log_w
        log_u <- log1p(-delta_e * w_v)
        log_fu <- -lb_ab + (A - 1) * log_u + (B - 1) * log_1mu
        log_dt <- log_te + log_de + log_om_w - log_u
        small_t <- log_dt < log(1e-12 * max(1, abs(t_end)))
        d_acc <- 0; p_acc <- 0
        if (!identical(need, "probability")) {
          log_ft <- rep(-Inf, length(w_v))
          if (any(small_t) && is.finite(log_c_t)) {
            log_ft[small_t] <- log_c_t + (q_t - 1) * log_dt[small_t]
          }
          if (any(!small_t)) {
            log_ft[!small_t] <- .law_log_density(ctx, t_end + sgn_t * exp(log_dt[!small_t]))
          }
          lt <- log(rule_end$w) + log_dw + log_de + log_fu + log_ft - log_u - log_abs_a
          ok <- is.finite(lt)
          if (any(ok)) d_acc <- sum(exp(lt[ok]))
        }
        if (!identical(need, "density")) {
          log_tail <- rep(-Inf, length(w_v))
          if (any(small_t) && is.finite(log_c_t)) {
            log_tail[small_t] <- log_c_t - log(q_t) + q_t * log_dt[small_t]
          }
          if (any(!small_t)) {
            pr_t <- bt_law_probability(law_T, t_end + sgn_t * exp(log_dt[!small_t]))
            tv <- if (use_hi) pr_t$above else pr_t$below
            log_tail[!small_t] <- ifelse(is.finite(tv) & tv > 0, log(tv), -Inf)
          }
          lp <- log(rule_end$w) + log_dw + log_de + log_fu + log_tail
          ok <- is.finite(lp)
          if (any(ok)) p_acc <- sum(exp(lp[ok]))
        }
        c(d = d_acc, p = p_acc)
      }
      r_l <- eval_w_half("left")
      r_r <- eval_w_half("right")
      if (!identical(need, "probability")) dens[i] <- r_l[["d"]] + r_r[["d"]]
      if (!identical(need, "density")) {
        tail_p <- min(1, max(0, r_l[["p"]] + r_r[["p"]]))
        if ((use_hi && a > 0) || (!use_hi && a < 0)) {
          right[i] <- tail_p; left[i] <- 1 - tail_p
        } else {
          left[i] <- tail_p; right[i] <- 1 - tail_p
        }
      }
      next
    }

    extra_u <- y / t_qs
    extra_u <- extra_u[is.finite(extra_u) & extra_u > 0 & extra_u < 1]
    nodes <- if (!at_hi_end && !at_lo_end && u_hi > u_lo) {
      .beta_quad_nodes(A, B, extra = extra_u, lo = u_lo, hi = u_hi, n_gl = 32L)
    } else list(u = numeric(0), w = numeric(0))

    if (!identical(need, "probability")) {
      if (at_hi_end) {
        q_ord <- a_hi$order
        if (B + q_ord < 1 - 1e-12) {
          dens[i] <- Inf
        } else if (abs(B + q_ord - 1) <= 1e-12 && is.finite(a_hi$log_c)) {
          dens[i] <- exp(a_hi$log_c + lbeta(B, q_ord) - lbeta(A, B) - B * log(t_hi) - log_abs_a)
        } else {
          dens[i] <- 0
        }
      } else if (at_lo_end) {
        q_ord <- a_lo$order
        if (B + q_ord < 1 - 1e-12) {
          dens[i] <- Inf
        } else if (abs(B + q_ord - 1) <= 1e-12 && is.finite(a_lo$log_c)) {
          dens[i] <- exp(a_lo$log_c + lbeta(B, q_ord) - lbeta(A, B) - B * log(abs(t_lo)) - log_abs_a)
        } else {
          dens[i] <- 0
        }
      } else if (u_hi > u_lo) {
        # Check for integrable endpoint singularities of f_T(y/u) at moving u_lo or u_hi.
        left_sing <- if (u_lo > 0) {
          as_l <- if (y > 0) a_hi else a_lo
          if (!is.null(as_l) && is.finite(as_l$order) && as_l$order < 1 - 1e-12) {
            list(order = as_l$order, log_c = as_l$log_c,
                 t_end = if (y > 0) t_hi else t_lo, sgn = if (y > 0) -1 else 1)
          } else NULL
        } else NULL
        at_inner_t_bound <- (y > 0 && t_lo > 0 && .exact_sum_prods(c(fw_u, a, -1), c(fx_u, t_lo, t_i)) == 0) ||
          (y < 0 && t_hi < 0 && .exact_sum_prods(c(fw_u, a, -1), c(fx_u, t_hi, t_i)) == 0)
        right_sing <- if (u_hi < 1) {
          as_r <- if (y > 0) a_lo else a_hi
          if (!is.null(as_r) && is.finite(as_r$order) && as_r$order < 1 - 1e-12) {
            list(order = as_r$order, log_c = as_r$log_c,
                 t_end = if (y > 0) t_lo else t_hi, sgn = if (y > 0) 1 else -1)
          } else NULL
        } else if (at_inner_t_bound) {
          as_r <- if (y > 0) a_lo else a_hi
          if (!is.null(as_r) && is.finite(as_r$order) && B + as_r$order <= 1 + 1e-12) {
            list(inf = TRUE)
          } else if (!is.null(as_r) && is.finite(as_r$order) && B + as_r$order - 1 < 1 - 1e-12) {
            list(order = B + as_r$order - 1, log_c = as_r$log_c,
                 t_end = if (y > 0) t_lo else t_hi, sgn = if (y > 0) 1 else -1,
                 coincident_B = TRUE, q_t = as_r$order)
          } else NULL
        } else NULL

        if (isTRUE(right_sing$inf)) {
          dens[i] <- Inf
        } else if (is.null(left_sing) && is.null(right_sing)) {
          if (length(nodes$u)) {
            x_t <- y / nodes$u
            ld <- .law_log_density(ctx, x_t)
            ok <- is.finite(ld)
            if (any(ok)) {
              dens[i] <- sum(nodes$w[ok] * exp(ld[ok] - log_abs_a) / nodes$u[ok])
            }
          }
        } else {
          u_qs_ab <- stats::qbeta(c(1e-4, 1e-2, 0.05, 0.15, 0.35, 0.5, 0.65, 0.85, 0.95, 0.99, 1 - 1e-4), A, B)
          u_in_pts <- sort(unique(c(u_qs_ab, extra_u)))
          u_in_pts <- u_in_pts[is.finite(u_in_pts) & u_in_pts > u_lo & u_in_pts < u_hi]
          eval_t_end_panel <- function(u_end, u_inner, sing) {
            # Transform t = t_end + sgn * s with s = Delta * z^(1/q) in log-space,
            # subdividing z at all mapped prior/total breakpoints inside (u_end, u_inner).
            t_in <- y / u_inner
            delta <- abs(t_in - sing$t_end)
            if (!(delta > 0)) return(0)
            q_s <- sing$order
            u_sub <- u_in_pts[u_in_pts > min(u_end, u_inner) & u_in_pts < max(u_end, u_inner)]
            z_sub <- if (length(u_sub)) (abs(y / u_sub - sing$t_end) / delta)^q_s else numeric(0)
            z_pts <- sort(unique(c(0, z_sub[is.finite(z_sub) & z_sub > 0 & z_sub < 1], 1)))
            z_pts <- z_pts[c(TRUE, diff(z_pts) > 1e-13)]
            if (z_pts[length(z_pts)] < 1) z_pts[length(z_pts)] <- 1
            total_p <- 0
            for (zp in seq_len(length(z_pts) - 1L)) {
              za <- z_pts[zp]; zb <- z_pts[zp + 1L]
              if (!(zb > za)) next
              z <- za + (zb - za) * rule_end$x
              wz <- (zb - za) * rule_end$w
              log_s <- log(delta) + (1 / q_s) * log(z)
              small <- log_s < log(1e-12 * max(1, abs(sing$t_end)))
              t_v <- ifelse(small, sing$t_end, sing$t_end + sing$sgn * exp(log_s))
              u_v <- y / t_v
              lt <- rep(-Inf, length(z))
              if (any(small) && is.finite(sing$log_c)) {
                if (isTRUE(sing$coincident_B)) {
                  lt[small] <- sing$log_c - lbeta(A, B) - B * log(abs(sing$t_end)) +
                    q_s * log(delta) - log(q_s) - log_abs_a
                } else {
                  lt[small] <- sing$log_c + q_s * log(delta) - log(q_s) +
                    stats::dbeta(u_v[small], A, B, log = TRUE) - log(abs(sing$t_end)) - log_abs_a
                }
              }
              if (any(!small)) {
                lt[!small] <- .law_log_density(ctx, t_v[!small]) +
                  log(delta) - log(q_s) + (1 / q_s - 1) * log(z[!small]) +
                  stats::dbeta(u_v[!small], A, B, log = TRUE) - log(abs(t_v[!small])) - log_abs_a
              }
              ok <- is.finite(lt)
              if (any(ok)) total_p <- total_p + sum(wz[ok] * exp(lt[ok]))
            }
            total_p
          }
          u_mid_l <- if (!is.null(left_sing)) {
            if (u_lo > 0 && u_lo < 1e-3 * u_hi) min(u_lo + 0.25 * (u_hi - u_lo), 10 * u_lo) else u_lo + 0.25 * (u_hi - u_lo)
          } else u_lo
          u_mid_r <- if (!is.null(right_sing)) u_hi - 0.25 * (u_hi - u_lo) else u_hi
          if (u_mid_l > u_mid_r) {
            u_m <- 0.5 * (u_lo + u_hi)
            u_mid_l <- u_m; u_mid_r <- u_m
          }
          acc_d <- 0
          if (!is.null(left_sing)) acc_d <- acc_d + eval_t_end_panel(u_lo, u_mid_l, left_sing)
          if (!is.null(right_sing)) acc_d <- acc_d + eval_t_end_panel(u_hi, u_mid_r, right_sing)
          if (u_mid_r > u_mid_l) {
            mid_n <- .beta_quad_nodes(A, B, extra = extra_u, lo = u_mid_l, hi = u_mid_r, n_gl = 32L)
            if (length(mid_n$u)) {
              x_t <- y / mid_n$u
              ld <- .law_log_density(ctx, x_t)
              ok <- is.finite(ld)
              if (any(ok)) acc_d <- acc_d + sum(mid_n$w[ok] * exp(ld[ok] - log_abs_a) / mid_n$u[ok])
            }
          }
          dens[i] <- acc_d
        }
      } else {
        dens[i] <- 0
      }
    }

    if (!identical(need, "density")) {
      # P(a * T * U < y_raw) = int_0^1 P(T < y/u) f_U(u) du if a > 0, else P(T > y/u).
      p_below <- 0
      p_above <- 0
      if (u_lo > 0) {
        # For u < u_lo: |y/u| > |t_bound| -> T is strictly on one side of y/u.
        mass_lo <- stats::pbeta(u_lo, A, B, lower.tail = TRUE)
        if (y > 0) {
          # y/u > t_hi >= T => T < y/u always
          if (a > 0) p_below <- p_below + mass_lo else p_above <- p_above + mass_lo
        } else {
          # y/u < t_lo <= T => T > y/u always
          if (a > 0) p_above <- p_above + mass_lo else p_below <- p_below + mass_lo
        }
      }
      if (u_hi < 1) {
        mass_hi <- stats::pbeta(u_hi, A, B, lower.tail = FALSE)
        if (y > 0) {
          # y/u < t_lo <= T => T > y/u always
          if (a > 0) p_above <- p_above + mass_hi else p_below <- p_below + mass_hi
        } else {
          # y/u > t_hi >= T => T < y/u always
          if (a > 0) p_below <- p_below + mass_hi else p_above <- p_above + mass_hi
        }
      }
      if (length(nodes$u)) {
        pr <- bt_law_probability(law_T, y / nodes$u)
        if (a > 0) {
          p_below <- p_below + sum(nodes$w * pr$below)
          p_above <- p_above + sum(nodes$w * pr$above)
        } else {
          p_below <- p_below + sum(nodes$w * pr$above)
          p_above <- p_above + sum(nodes$w * pr$below)
        }
      }
      tot <- p_below + p_above
      if (is.finite(tot) && tot > 0 && abs(tot - 1) <= 1e-6) {
        p_below <- p_below / tot
        p_above <- p_above / tot
      }
      left[i] <- p_below
      right[i] <- p_above
    }
  }
  list(density = dens, below = left, above = right, atom = numeric(n))
}

# Integrate int_{s_lo}^{s_hi} f_S(s) * f_T(y_raw / s) / |s| ds over one active
# sign-constant interval [s_lo, s_hi] (0 not in (s_lo, s_hi)), classifying and
# power-warping any moving boundary where y_raw / s hits a finite endpoint of law_T,
# including coincident share-density singularities (p_s + q_t <= 1 -> Inf).
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Density integral on one side of zero
#'
#' Used for affine Beta, uniform-sum and three-weight projections.
#'
#' @section Model and estimand of a product panel:
#' For independent continuous \eqn{S,T} and nonzero \eqn{y}, find the
#' contribution to the density of \eqn{ST} at \eqn{y} from an interval
#' \eqn{I} of projection values with one sign.
#'
#' @section Derivation:
#' 1. For fixed \eqn{s}, \eqn{t=y/s} has absolute derivative \eqn{1/|s|}
#'    with respect to \eqn{y}. Thus the contribution is
#'    \deqn{\int_I f_S(s) f_T(y/s)\,\frac{ds}{|s|}.}
#'    `.ordered_active_s_intervals()` intersects each sign of the projection
#'    support with the image \eqn{s=y/t} of the part of the total support
#'    with the required sign. A zero total bound maps to infinity in
#'    magnitude and an infinite bound to zero.
#' 2. `mid_eval_fn` integrates the ordinary panels. For a wide range of
#'    magnitudes near zero, `eval_log_s_band` uses
#'    \eqn{s=\mathrm{sign}(s)\exp(w)}. In increasing log magnitude
#'    \eqn{|ds|/|s|=dw}. Subdivide at transformed knots.
#' 3. At a moving endpoint \eqn{s_e} with \eqn{t_e=y/s_e}, let
#'    \eqn{d=|s-s_e|}, \eqn{f_S(s)\sim C_s d^{p-1}} and
#'    \eqn{f_T(t)\sim C_t |t-t_e|^{q-1}}. Since
#'    \eqn{|t-t_e|\sim |y|d/s_e^2}, the integrand is asymptotic to
#'    \deqn{\frac{C_s C_t}{|s_e|}\left(\frac{|y|}{s_e^2}\right)^{q-1}d^{p_c-1},\qquad p_c=p+q-1.}
#'    For `p_comb_lo` or `p_comb_hi` at most zero the integral diverges.
#'    For \eqn{0<p_c<1}, `eval_end` sets \eqn{d=\Delta z^{1/p_c}}.
#'    Then \eqn{d^{p_c-1}|ds|=(\Delta^{p_c}/p_c)dz}. Multiplying
#'    the leading constant by this factor gives `exp(log_small_const)`.
#'
#' @section What must not change:
#' Only a genuine total boundary adds its power. A fixed extrapolation
#' of a density at the endpoint cannot replace this integrable limit.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-t9.R`.
#'
#' @param y_raw Evaluation point minus fixed offset.
#' @param s_lo,s_hi Active interval.
#' @param f_s_fn,s_knots Projection density and panel breaks.
#' @param law_T,ctx Total law and density context.
#' @param a_lo,a_hi Total endpoint expansions.
#' @param mid_eval_fn Interior integration function.
#' @param rule_end Quadrature for transformed panels.
#' @param s_lo_asymp,s_hi_asymp Optional projection endpoint expansions.
#' @param log_f_s_eps_fn Optional log density from a boundary distance.
#' @param allow_t_lo,allow_t_hi Which interval ends can coincide with total bounds.
#' @param s_small_scale,eps_lo_extra Local distance scale and extra lower-end splits.
#' @return Density contribution, possibly infinite.
#' @noRd
.ordered_product_s_density <- function(y_raw, s_lo, s_hi, f_s_fn, s_knots,
                                       law_T, ctx, a_lo, a_hi, mid_eval_fn,
                                       rule_end = .ordered_gl_rule(32L),
                                       s_lo_asymp = NULL, s_hi_asymp = NULL,
                                       log_f_s_eps_fn = NULL,
                                       allow_t_lo = TRUE, allow_t_hi = TRUE,
                                       s_small_scale = NULL,
                                       eps_lo_extra = numeric(0)) {
  if (!(s_hi > s_lo) || y_raw == 0) return(0)
  t_lo <- law_T$lower; t_hi <- law_T$upper
  # d/ds (y_raw / s) = -y_raw / s^2 has sign -sign(y_raw).
  t_at_lo <- if (y_raw > 0) t_hi else t_lo
  as_at_lo <- if (y_raw > 0) a_hi else a_lo
  s_t_lo <- if (is.finite(t_at_lo) && t_at_lo != 0) y_raw / t_at_lo else NA_real_
  hit_t_lo <- isTRUE(allow_t_lo) && is.finite(s_t_lo) &&
    abs(s_lo - s_t_lo) <= 1e-12 * max(abs(s_lo), abs(s_t_lo), .Machine$double.xmin)
  q_t_lo <- if (hit_t_lo && !is.null(as_at_lo) && is.finite(as_at_lo$order)) as_at_lo$order else 1
  p_s_lo <- if (!is.null(s_lo_asymp) && is.finite(s_lo_asymp$order)) s_lo_asymp$order else 1
  p_comb_lo <- p_s_lo + q_t_lo - 1
  if (hit_t_lo && p_comb_lo <= 1e-12) return(Inf)
  left_sing <- if (hit_t_lo && p_comb_lo < 1 - 1e-12) {
    list(side = "lo", s_end = s_lo, sgn_s = 1, p_comb = p_comb_lo,
         q_t = q_t_lo, log_c_t = as_at_lo$log_c, t_end = t_at_lo,
         s_asymp = s_lo_asymp)
  } else NULL

  t_at_hi <- if (y_raw > 0) t_lo else t_hi
  as_at_hi <- if (y_raw > 0) a_lo else a_hi
  s_t_hi <- if (is.finite(t_at_hi) && t_at_hi != 0) y_raw / t_at_hi else NA_real_
  hit_t_hi <- isTRUE(allow_t_hi) && is.finite(s_t_hi) &&
    abs(s_hi - s_t_hi) <= 1e-12 * max(abs(s_hi), abs(s_t_hi), .Machine$double.xmin)
  q_t_hi <- if (hit_t_hi && !is.null(as_at_hi) && is.finite(as_at_hi$order)) as_at_hi$order else 1
  p_s_hi <- if (!is.null(s_hi_asymp) && is.finite(s_hi_asymp$order)) s_hi_asymp$order else 1
  p_comb_hi <- p_s_hi + q_t_hi - 1
  if (hit_t_hi && p_comb_hi <= 1e-12) return(Inf)
  right_sing <- if (hit_t_hi && p_comb_hi < 1 - 1e-12) {
    list(side = "hi", s_end = s_hi, sgn_s = -1, p_comb = p_comb_hi,
         q_t = q_t_hi, log_c_t = as_at_hi$log_c, t_end = t_at_hi,
         s_asymp = s_hi_asymp)
  } else NULL

  eval_log_s_band <- function(sa, sb) {
    # Exact log-space integral int_{sa}^{sb} f_S(s) * f_T(y_raw / s) / |s| ds
    # for sign-constant [sa, sb] spanning orders of magnitude near 0 (ds / |s| = dw).
    sgn_b <- if (sa >= 0 && sb > 0) 1 else -1
    w_lo <- log(min(abs(sa), abs(sb)))
    w_hi <- log(max(abs(sa), abs(sb)))
    if (!is.finite(w_lo) || !is.finite(w_hi) || !(w_hi > w_lo)) return(0)
    k_in <- s_knots[is.finite(s_knots) & s_knots > sa & s_knots < sb & s_knots != 0]
    w_grid <- seq(w_lo, w_hi, length.out = max(4L, as.integer(ceiling((w_hi - w_lo) / 3)) + 1L))
    w_pts <- sort(unique(c(w_lo, w_hi, w_grid, log(abs(k_in)))))
    w_pts <- w_pts[c(TRUE, diff(w_pts) > 1e-12 * max(1, w_hi - w_lo))]
    if (w_pts[length(w_pts)] < w_hi) w_pts[length(w_pts)] <- w_hi
    acc <- 0
    for (wp in seq_len(length(w_pts) - 1L)) {
      wa <- w_pts[wp]; wb <- w_pts[wp + 1L]
      if (!(wb > wa)) next
      wv <- wa + (wb - wa) * rule_end$x
      sv <- sgn_b * exp(wv)
      fv <- f_s_fn(sv)
      lt <- .law_log_density(ctx, y_raw / sv)
      ok <- is.finite(fv) & fv > 0 & is.finite(lt)
      if (any(ok)) acc <- acc + (wb - wa) * sum(rule_end$w[ok] * fv[ok] * exp(lt[ok]))
    }
    acc
  }

  eval_mid_safe <- function(sa, sb) {
    if (!(sb > sa)) return(0)
    if (sa == 0 && sb > 0 && abs(y_raw) > 0 && abs(y_raw) < 1e-2 * sb) {
      s_cut <- min(0.5 * sb, max(abs(y_raw) * 1e3, 1e-2 * sb))
      s_eps <- max(.Machine$double.xmin * 1e6, min(s_cut * 0.5, abs(y_raw) * 1e-6))
      acc_0 <- if (s_eps > 0) mid_eval_fn(0, s_eps) else 0
      acc_1 <- if (s_cut > s_eps) eval_log_s_band(s_eps, s_cut) else 0
      acc_2 <- if (sb > s_cut) mid_eval_fn(s_cut, sb) else 0
      return(acc_0 + acc_1 + acc_2)
    }
    if (sb == 0 && sa < 0 && abs(y_raw) > 0 && abs(y_raw) < 1e-2 * abs(sa)) {
      s_cut <- max(0.5 * sa, -max(abs(y_raw) * 1e3, 1e-2 * abs(sa)))
      s_eps <- -max(.Machine$double.xmin * 1e6, min(abs(s_cut) * 0.5, abs(y_raw) * 1e-6))
      acc_0 <- if (s_eps < 0) mid_eval_fn(s_eps, 0) else 0
      acc_1 <- if (s_cut < s_eps) eval_log_s_band(s_cut, s_eps) else 0
      acc_2 <- if (sa < s_cut) mid_eval_fn(sa, s_cut) else 0
      return(acc_0 + acc_1 + acc_2)
    }
    if (sa > 0 && sa < 1e-2 * sb) {
      sc <- min(0.5 * sb, max(sa * 1e4, 1e-2 * sb))
      if (sc < sb) return(eval_log_s_band(sa, sc) + mid_eval_fn(sc, sb))
      return(eval_log_s_band(sa, sb))
    }
    if (sb < 0 && abs(sb) < 1e-2 * abs(sa)) {
      sc <- max(0.5 * sa, -max(abs(sb) * 1e4, 1e-2 * abs(sa)))
      if (sc > sa) return(mid_eval_fn(sa, sc) + eval_log_s_band(sc, sb))
      return(eval_log_s_band(sa, sb))
    }
    mid_eval_fn(sa, sb)
  }

  if (is.null(left_sing) && is.null(right_sing)) {
    return(eval_mid_safe(s_lo, s_hi))
  }

  eval_end <- function(s_end, s_inner, sing) {
    delta_s <- abs(s_inner - s_end)
    if (!(delta_s > 0)) return(0)
    p_c <- sing$p_comb
    s_sub <- s_knots[is.finite(s_knots) & s_knots > min(s_end, s_inner) & s_knots < max(s_end, s_inner)]
    z_sub <- if (length(s_sub)) (abs(s_sub - s_end) / delta_s)^p_c else numeric(0)
    if (sing$side == "lo" && length(eps_lo_extra)) {
      ep_ok <- eps_lo_extra[is.finite(eps_lo_extra) & eps_lo_extra > 0 & eps_lo_extra < delta_s]
      if (length(ep_ok)) z_sub <- c(z_sub, (ep_ok / delta_s)^p_c)
    }
    z_pts <- sort(unique(c(0, 1e-3, 1e-2, 0.05, 0.2, 0.5, z_sub[is.finite(z_sub) & z_sub > 0 & z_sub < 1], 1)))
    z_pts <- z_pts[c(TRUE, diff(z_pts) > 1e-13 * pmax(z_pts[-1L], .Machine$double.xmin))]
    if (z_pts[length(z_pts)] < 1) z_pts[length(z_pts)] <- 1
    log_c_s <- if (!is.null(sing$s_asymp) && is.finite(sing$s_asymp$log_c)) {
      sing$s_asymp$log_c
    } else if (!is.null(log_f_s_eps_fn)) {
      log_f_s_eps_fn(0, sing$side, s_end)[1L]
    } else {
      fs0 <- f_s_fn(s_end)
      if (is.finite(fs0) && fs0 > 0) log(fs0) else -Inf
    }
    log_small_const <- if (is.finite(log_c_s) && is.finite(sing$log_c_t) && s_end != 0) {
      log_c_s + sing$log_c_t + (sing$q_t - 1) * (log(abs(y_raw)) - 2 * log(abs(s_end))) -
        log(abs(s_end)) + p_c * log(delta_s) - log(p_c)
    } else -Inf
    t_sm_thresh <- if (s_end != 0) log(1e-12 * abs(s_end)) else -Inf
    s_sm_thresh <- log(1e-12 * if (!is.null(s_small_scale)) s_small_scale else max(1, abs(s_end)))
    sm_thresh <- min(s_sm_thresh, t_sm_thresh)
    acc <- 0
    for (zp in seq_len(length(z_pts) - 1L)) {
      za <- z_pts[zp]; zb <- z_pts[zp + 1L]
      if (!(zb > za)) next
      z <- za + (zb - za) * rule_end$x
      wz <- (zb - za) * rule_end$w
      log_eps <- log(delta_s) + (1 / p_c) * log(z)
      small <- log_eps < sm_thresh
      lt <- rep(-Inf, length(z))
      if (any(small) && is.finite(log_small_const)) {
        lt[small] <- log_small_const
      }
      if (any(!small)) {
        idx_ns <- which(!small)
        eps <- exp(log_eps[idx_ns])
        s_v <- s_end + sing$sgn_s * eps
        log_fs <- if (!is.null(log_f_s_eps_fn)) {
          log_f_s_eps_fn(eps, sing$side, s_v)
        } else {
          fv <- f_s_fn(s_v)
          ifelse(is.finite(fv) & fv > 0, log(fv), -Inf)
        }
        t_small <- log_eps[idx_ns] < t_sm_thresh
        log_ft <- rep(-Inf, length(idx_ns))
        if (any(t_small) && is.finite(sing$log_c_t) && s_end != 0) {
          log_ft[t_small] <- sing$log_c_t + (sing$q_t - 1) * (log(abs(y_raw)) - 2 * log(abs(s_end)) + log_eps[idx_ns[t_small]])
        }
        if (any(!t_small)) {
          log_ft[!t_small] <- .law_log_density(ctx, y_raw / s_v[!t_small])
        }
        log_jac <- log(delta_s) - log(p_c) + (1 / p_c - 1) * log(z[idx_ns])
        lt[idx_ns] <- log_fs + log_ft - log(abs(s_v)) + log_jac
      }
      ok <- is.finite(lt)
      if (any(ok)) acc <- acc + sum(wz[ok] * exp(lt[ok]))
    }
    acc
  }

  s_mid_l <- if (!is.null(left_sing)) s_lo + 0.25 * (s_hi - s_lo) else s_lo
  s_mid_r <- if (!is.null(right_sing)) s_hi - 0.25 * (s_hi - s_lo) else s_hi
  if (s_mid_l > s_mid_r) {
    sm <- 0.5 * (s_lo + s_hi)
    s_mid_l <- sm; s_mid_r <- sm
  }
  total <- 0
  if (!is.null(left_sing)) total <- total + eval_end(s_lo, s_mid_l, left_sing)
  if (!is.null(right_sing)) total <- total + eval_end(s_hi, s_mid_r, right_sing)
  if (s_mid_r > s_mid_l) total <- total + eval_mid_safe(s_mid_l, s_mid_r)
  total
}

# Exact density & tails of L = offset + S * T where S = d0 + a * U (d0 != 0, d0 + a != 0),
# U ~ Beta(A, B) independent of T.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Product of a total and a shifted Beta share
#'
#' `.ordered_eval_component()` uses this law for two nonzero weight values.
#'
#' @section Model and estimand of an affine Beta product:
#' Let \eqn{L=b+ST} with a fixed offset, a continuous total independent of
#' \eqn{S=d_0+aU}, \eqn{U\sim\mathrm{Beta}(A,B)}, and distinct nonzero
#' ends \eqn{d_0,d_1=d_0+a}. Find the density and strict tails at \eqn{x}.
#'
#' @section Derivation:
#' 1. Set \eqn{y=x-b}. The density `f_s_beta` is
#'    \eqn{f_U((s-d_0)/a)/|a|}. For \eqn{y\ne0} use
#'    `.ordered_product_s_density()`. `mid_fn` integrates in \eqn{u}
#'    or directly in \eqn{s} on narrow interior panels. Split at zero,
#'    total bounds, quantiles and the Laplace kink mapped by \eqn{s=y/t}.
#' 2. Integrate both tails over the full Beta rule. For instance
#'    \deqn{P(L<x)=E[1_{S>0}F_T(y/S)+1_{S<0}(1-F_T(y/S))].}
#' 3. At a nonzero outer corner \eqn{s_e t_e}, the inward distance
#'    \eqn{D=|y-s_e t_e|} is to first order
#'    \eqn{|t_e|\,|s-s_e|+|s_e|\,|t-t_e|}. The projection order \eqn{p}
#'    is \eqn{A} at \eqn{d_0} or \eqn{B} at \eqn{d_1}, with coefficient
#'    \eqn{1/[|a|^p B(A,B)]}. For total coefficient \eqn{C_t} and order
#'    \eqn{q}, convolving the two scaled powers gives
#'    \deqn{\frac{C_t\int_0^D z^{p-1}(D-z)^{q-1}\,dz}{B(A,B)|a t_e|^p |s_e|^q}=\frac{C_t B(p,q)D^{p+q-1}}{B(A,B)|a t_e|^p |s_e|^q}.}
#'    Sum the inward limits from all attaining `corner_specs`.
#' 4. For \eqn{y=0} and a crossing, `u_zero` is \eqn{-d_0/a}. Opposite
#'    signs give the lower tail. Conditioning on the total gives
#'    \eqn{f_S(0)E[1/|T|]}, infinite for active total order at most one.
#'    Otherwise the projection stays away from zero. Integrate
#'    \eqn{1/|S|} and use `.ordered_zero_density_onesign()`.
#'
#' @section What must not change:
#' Reverse tails for a negative projection. Outer corner limits use
#' the sum of orders, while an interior collision can diverge at equality.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R` checks two nonzero endpoints,
#' including a projection that crosses zero.
#'
#' @param law_T Continuous total law.
#' @param d0,a Intercept and slope of the Beta projection.
#' @param A,B Beta shapes.
#' @param at Evaluation points.
#' @param fixed_w,fixed_x Factors in the offset dot product.
#' @param need Select density, probability or all fields.
#' @return Density, strict tails and zero atom.
#' @noRd
.ordered_affine_beta_prob <- function(law_T, d0, a, A, B, at, fixed_w = numeric(0),
                                      fixed_x = numeric(0), need = "all") {
  ctx <- .law_context(law_T)
  n <- length(at)
  dens <- left <- right <- numeric(n)
  fw_u <- unname(fixed_w)
  fx_u <- unname(fixed_x)
  d1 <- d0 + a
  s_min <- min(d0, d1); s_max <- max(d0, d1)
  t_lo <- law_T$lower; t_hi <- law_T$upper
  crosses_zero <- d0 * d1 < 0
  u_zero <- if (crosses_zero) -d0 / a else numeric(0)
  lap_loc <- if (identical(law_T$distribution, "laplace")) law_T$parameters$location else NA_real_
  t_qs <- c(bt_quantile(law_T, c(1e-4, 1e-3, 0.02, 0.1, 0.25, 0.5, 0.75, 0.9, 0.98, 1 - 1e-3, 1 - 1e-4)),
            if (is.finite(lap_loc) && lap_loc > t_lo && lap_loc < t_hi) lap_loc)
  t_qs <- sort(unique(t_qs[is.finite(t_qs) & t_qs != 0]))
  a_lo <- if (is.finite(t_lo)) .conv_end_asymp(law_T, ctx, "lower") else NULL
  a_hi <- if (is.finite(t_hi)) .conv_end_asymp(law_T, ctx, "upper") else NULL
  u_qs_ab <- if (min(A, B) >= 0.02) {
    suppressWarnings(stats::qbeta(c(1e-4, 1e-2, 0.05, 0.15, 0.35, 0.5, 0.65, 0.85, 0.95, 0.99, 1 - 1e-4), A, B))
  } else numeric(0)
  s_qs_ab <- d0 + a * u_qs_ab
  rule_end <- .ordered_gl_rule(32L)
  # Global support range of Y = S * T over [s_min, s_max] x [t_lo, t_hi].
  prod_b <- function(t_b, s_b) {
    if (t_b == 0 || s_b == 0) 0 else t_b * s_b
  }
  corners_prod <- c(prod_b(t_lo, d0), prod_b(t_lo, d1), prod_b(t_hi, d0), prod_b(t_hi, d1))
  y_min_sup <- min(corners_prod)
  y_max_sup <- max(corners_prod)
  corner_specs <- list(
    list(t_end = t_lo, as_t = a_lo, u_end = 0, s_end = d0, p_u = A),
    list(t_end = t_lo, as_t = a_lo, u_end = 1, s_end = d1, p_u = B),
    list(t_end = t_hi, as_t = a_hi, u_end = 0, s_end = d0, p_u = A),
    list(t_end = t_hi, as_t = a_hi, u_end = 1, s_end = d1, p_u = B)
  )
  f_s_beta <- function(sv) {
    uv <- (sv - d0) / a
    ok <- is.finite(uv) & uv > 0 & uv < 1
    out <- numeric(length(sv))
    if (any(ok)) out[ok] <- stats::dbeta(uv[ok], A, B) / abs(a)
    out
  }
  lb_ab <- lbeta(A, B)
  log_abs_a <- log(abs(a))
  asymp_d0 <- list(order = A, log_c = -lb_ab - A * log_abs_a)
  asymp_d1 <- list(order = B, log_c = -lb_ab - B * log_abs_a)
  asymp_s_min <- if (a > 0) asymp_d0 else asymp_d1
  asymp_s_max <- if (a > 0) asymp_d1 else asymp_d0
  log_f_s_eps_beta <- function(eps, side, s_v) {
    if (side == "lo" && abs(s_v[1L] - eps[1L] - s_min) <= 1e-12 * max(1, abs(s_min))) {
      u_d <- eps / abs(a)
      if (a > 0) {
        return(-lb_ab - log_abs_a + (A - 1) * log(u_d) + (B - 1) * log1p(-u_d))
      } else {
        return(-lb_ab - log_abs_a + (B - 1) * log(u_d) + (A - 1) * log1p(-u_d))
      }
    }
    if (side == "hi" && abs(s_v[1L] + eps[1L] - s_max) <= 1e-12 * max(1, abs(s_max))) {
      u_d <- eps / abs(a)
      if (a > 0) {
        return(-lb_ab - log_abs_a + (B - 1) * log(u_d) + (A - 1) * log1p(-u_d))
      } else {
        return(-lb_ab - log_abs_a + (A - 1) * log(u_d) + (B - 1) * log1p(-u_d))
      }
    }
    uv <- (s_v - d0) / a
    ok <- is.finite(uv) & uv > 0 & uv < 1
    out <- rep(-Inf, length(s_v))
    if (any(ok)) out[ok] <- stats::dbeta(uv[ok], A, B, log = TRUE) - log_abs_a
    out
  }

  for (i in seq_len(n)) {
    t_i <- at[i]
    if (!is.finite(t_i)) {
      dens[i] <- 0
      left[i] <- as.numeric(t_i > 0)
      right[i] <- 1 - left[i]
      next
    }
    y_raw <- if (length(fw_u)) {
      -.exact_sum_prods(c(fw_u, -1), c(fx_u, t_i))
    } else t_i

    if (y_raw == 0) {
      if (crosses_zero) {
        # At y_raw = 0 with S crossing 0 inside (0, 1): f_S(0) > 0.
        as_T <- .ordered_law_zero_asymp(law_T)
        orders <- c(if (as_T$left$active) as_T$left$order, if (as_T$right$active) as_T$right$order)
        r <- if (length(orders)) min(orders) else Inf
        if (!identical(need, "probability")) {
          if (r <= 1 + 1e-12) {
            dens[i] <- Inf
          } else {
            f_S0 <- stats::dbeta(u_zero, A, B) / abs(a)
            m_pos <- if (law_T$upper > 0) .ordered_inv_abs_moment(law_T, 1) else 0
            m_neg <- if (law_T$lower < 0) .ordered_inv_abs_moment(law_T, -1) else 0
            dens[i] <- f_S0 * (m_pos + m_neg)
          }
        }
        if (!identical(need, "density")) {
          p_S_pos <- if (a > 0) stats::pbeta(u_zero, A, B, lower.tail = FALSE) else stats::pbeta(u_zero, A, B, lower.tail = TRUE)
          p_S_neg <- 1 - p_S_pos
          pT <- bt_law_probability(law_T, 0)
          left[i] <- p_S_pos * pT$below + p_S_neg * pT$above
          right[i] <- p_S_pos * pT$above + p_S_neg * pT$below
        }
      } else {
        # S stays strictly away from 0 with constant sign(d0).
        s_sign <- if (d0 > 0) 1 else -1
        if (!identical(need, "probability")) {
          nodes0 <- .beta_quad_nodes(A, B, lo = 0, hi = 1, n_gl = 32L)
          inv_s <- sum(nodes0$w / abs(d0 + a * nodes0$u))
          dens[i] <- .ordered_zero_density_onesign(law_T, s_sign, inv_s, has_zero_share = FALSE)
        }
        if (!identical(need, "density")) {
          p0 <- bt_law_probability(law_T, 0, scale = s_sign, offset = 0)
          left[i] <- p0$below
          right[i] <- p0$above
        }
      }
      next
    }

    # Exact outer support boundary checks (strict exterior -> 0; exact hit -> corner limit).
    out_above <- is.finite(y_max_sup) && y_max_sup != 0 &&
      any(vapply(corner_specs, function(cs) {
        is.finite(cs$t_end) && cs$t_end != 0 && cs$s_end != 0 &&
          abs(cs$t_end * cs$s_end - y_max_sup) <= 1e-14 * max(1, abs(y_max_sup)) &&
          .exact_sum_prods(c(fw_u, cs$s_end, -1), c(fx_u, cs$t_end, t_i)) < 0
      }, logical(1)))
    out_below <- is.finite(y_min_sup) && y_min_sup != 0 &&
      any(vapply(corner_specs, function(cs) {
        is.finite(cs$t_end) && cs$t_end != 0 && cs$s_end != 0 &&
          abs(cs$t_end * cs$s_end - y_min_sup) <= 1e-14 * max(1, abs(y_min_sup)) &&
          .exact_sum_prods(c(fw_u, cs$s_end, -1), c(fx_u, cs$t_end, t_i)) > 0
      }, logical(1)))
    if (out_above || out_below) {
      dens[i] <- 0
      left[i] <- if (out_above) 1 else 0
      right[i] <- 1 - left[i]
      next
    }
    at_max <- is.finite(y_max_sup) && y_max_sup != 0 &&
      any(vapply(corner_specs, function(cs) {
        if (!is.finite(cs$t_end) || cs$t_end == 0 || cs$s_end == 0) return(FALSE)
        if (abs(cs$t_end * cs$s_end - y_max_sup) > 1e-14 * max(1, abs(y_max_sup))) return(FALSE)
        rc <- .exact_sum_prods(c(fw_u, cs$s_end, -1), c(fx_u, cs$t_end, t_i))
        rc == 0 || (rc > 0 && rc <= 1e-14 * max(1, abs(y_max_sup)))
      }, logical(1)))
    at_min <- is.finite(y_min_sup) && y_min_sup != 0 &&
      any(vapply(corner_specs, function(cs) {
        if (!is.finite(cs$t_end) || cs$t_end == 0 || cs$s_end == 0) return(FALSE)
        if (abs(cs$t_end * cs$s_end - y_min_sup) > 1e-14 * max(1, abs(y_min_sup))) return(FALSE)
        rc <- .exact_sum_prods(c(fw_u, cs$s_end, -1), c(fx_u, cs$t_end, t_i))
        rc == 0 || (rc < 0 && -rc <= 1e-14 * max(1, abs(y_min_sup)))
      }, logical(1)))
    if (at_max || at_min) {
      target_sup <- if (at_max) y_max_sup else y_min_sup
      left[i] <- if (at_max) 1 else 0
      right[i] <- 1 - left[i]
      if (!identical(need, "probability")) {
        d_acc <- 0
        for (cs in corner_specs) {
          if (!is.finite(cs$t_end) || cs$t_end == 0 || cs$s_end == 0) next
          if (abs(cs$t_end * cs$s_end - target_sup) > 1e-14 * max(1, abs(target_sup))) next
          rc <- .exact_sum_prods(c(fw_u, cs$s_end, -1), c(fx_u, cs$t_end, t_i))
          if (abs(rc) > 1e-14 * max(1, abs(target_sup))) next
          if (is.null(cs$as_t) || !is.finite(cs$as_t$order)) next
          q_t <- cs$as_t$order
          p_u <- cs$p_u
          if (p_u + q_t < 1 - 1e-12) {
            d_acc <- Inf
            break
          } else if (abs(p_u + q_t - 1) <= 1e-12 && is.finite(cs$as_t$log_c)) {
            d_acc <- d_acc + exp(cs$as_t$log_c + lbeta(p_u, q_t) - lbeta(A, B) -
                                 q_t * log(abs(cs$s_end)) - p_u * log(abs(cs$t_end) * abs(a)))
          }
        }
        dens[i] <- d_acc
      }
      next
    }

    # Extra split points at y_raw / T_quantiles and support endpoints.
    extra_s <- c(y_raw / t_qs,
                 if (is.finite(t_lo) && t_lo != 0) y_raw / t_lo,
                 if (is.finite(t_hi) && t_hi != 0) y_raw / t_hi)
    extra_u <- c(u_zero, (extra_s - d0) / a)
    extra_u <- extra_u[is.finite(extra_u) & extra_u > 0 & extra_u < 1]

    if (!identical(need, "probability")) {
      ivs <- .ordered_active_s_intervals(y_raw, t_lo, t_hi, s_min, s_max)
      s_knots <- sort(unique(c(s_qs_ab, extra_s)))
      acc <- 0
      for (iv in ivs) {
        s_lo_iv <- iv[1L]; s_hi_iv <- iv[2L]
        if (!(s_hi_iv > s_lo_iv)) next
        lo_as <- if (abs(s_lo_iv - s_min) <= 1e-12 * max(1, abs(s_min))) asymp_s_min else NULL
        hi_as <- if (abs(s_hi_iv - s_max) <= 1e-12 * max(1, abs(s_max))) asymp_s_max else NULL
        mid_fn <- function(sa, sb) {
          if (!(sb > sa)) return(0)
          ub <- sort((c(sa, sb) - d0) / a)
          ul <- max(0, ub[1L]); uh <- min(1, ub[2L])
          if (ul > 1e-4 && uh < 1 - 1e-4 && (uh - ul) <= 1e-8) {
            # Narrow interior s-interval: avoid catastrophic cancellation in u = (s - d0) / a
            # while subdividing at total quantiles and other s-knots.
            pts <- sort(unique(c(sa, sb, s_knots[is.finite(s_knots) & s_knots > sa & s_knots < sb])))
            pts <- pts[c(TRUE, diff(pts) > 1e-14 * pmax(abs(pts[-1L]), sb - sa, .Machine$double.xmin))]
            if (length(pts) == 1L) pts <- c(sa, sb) else if (pts[length(pts)] < sb) pts[length(pts)] <- sb
            sub_acc <- 0
            for (p in seq_len(length(pts) - 1L)) {
              pa <- pts[p]; pb <- pts[p + 1L]
              if (!(pb > pa)) next
              sv <- pa + (pb - pa) * rule_end$x
              sw <- (pb - pa) * rule_end$w
              ld <- .law_log_density(ctx, y_raw / sv)
              fs <- f_s_beta(sv)
              ok <- is.finite(ld) & is.finite(fs) & fs > 0 & sv != 0
              if (any(ok)) sub_acc <- sub_acc + sum(sw[ok] * fs[ok] * exp(ld[ok]) / abs(sv[ok]))
            }
            return(sub_acc)
          }
          if (!(uh > ul)) return(0)
          nd <- .beta_quad_nodes(A, B, extra = extra_u, lo = ul, hi = uh, n_gl = 32L)
          if (!length(nd$u)) return(0)
          sv <- d0 + a * nd$u
          ld <- .law_log_density(ctx, y_raw / sv)
          ok <- is.finite(ld) & sv != 0
          if (any(ok)) sum(nd$w[ok] * exp(ld[ok]) / abs(sv[ok])) else 0
        }
        iv_d <- .ordered_product_s_density(y_raw, s_lo_iv, s_hi_iv, f_s_beta, s_knots,
                                           law_T, ctx, a_lo, a_hi, mid_fn, rule_end,
                                           s_lo_asymp = lo_as, s_hi_asymp = hi_as,
                                           log_f_s_eps_fn = log_f_s_eps_beta)
        if (is.infinite(iv_d)) {
          acc <- Inf
          break
        }
        acc <- acc + iv_d
      }
      dens[i] <- acc
    }
    if (!identical(need, "density")) {
      nodes <- .beta_quad_nodes(A, B, extra = extra_u, lo = 0, hi = 1, n_gl = 32L)
      s_val <- d0 + a * nodes$u
      ok_s <- s_val != 0
      s_val <- s_val[ok_s]
      w_val <- nodes$w[ok_s]
      if (length(s_val)) {
        pr <- bt_law_probability(law_T, y_raw / s_val)
        pos <- s_val > 0
        left[i] <- sum(w_val * ifelse(pos, pr$below, pr$above))
        right[i] <- sum(w_val * ifelse(pos, pr$above, pr$below))
        tot <- left[i] + right[i]
        if (is.finite(tot) && tot > 0 && abs(tot - 1) <= 1e-6) {
          left[i] <- left[i] / tot
          right[i] <- right[i] / tot
        }
      }
    }
  }
  list(density = dens, below = left, above = right, atom = numeric(n))
}

