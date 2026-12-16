# Exact prior probabilities, densities, and partitions for linear contrasts
# involving random-share ordered factors (prior_ordered with Dirichlet alpha).
# Constant-weight and fixed-share ordered contrasts stay on the scalar path in
# bt_linear_coordinates().

.ordered_gl_cache <- new.env(parent = emptyenv())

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

.irwin_hall_nodes <- function(n, n_gl = 24L) {
  rule <- .ordered_gl_rule(n_gl)
  x <- unlist(lapply(seq_len(n), function(k) (k - 1) + rule$x), use.names = FALSE)
  w_base <- rep(rule$w, n)
  w <- w_base * .irwin_hall_density(x, n)
  list(x = x, w = w)
}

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

# Build exact Gauss-Legendre quadrature nodes on (lo, hi) subset of (0, 1) for
# U ~ Beta(A, B). On [0, 0.5] when A < 1, integrate in s = u^A space so u^(A-1) du
# = ds / A is completely smooth; on [0.5, 1] when B < 1, integrate in s = (1-u)^B
# space so (1-u)^(B-1) du = -ds / B is completely smooth across all panels.
.beta_quad_nodes <- function(A, B, extra = numeric(0), lo = 0, hi = 1, n_gl = 32L) {
  if (!(hi > lo)) return(list(u = numeric(0), w = numeric(0), log_u = numeric(0), log_1mu = numeric(0)))
  probs <- c(1e-4, 1e-2, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1 - 1e-4)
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
    geom_lo <- if (h_lo > 0 && h_lo < 1e-3 * h_hi) {
      10^seq(log10(h_lo) + 0.5, log10(h_hi) - 0.25, by = 0.5)
    } else if (h_lo == 0 && is.finite(u_ex_lo) && u_ex_lo > 0 && u_ex_lo < 1e-3 * h_hi) {
      10^seq(max(-300, log10(u_ex_lo) - 1), log10(h_hi) - 0.25, by = 0.5)
    } else numeric(0)
    geom_hi <- if (h_hi < 1 && (1 - h_hi) < 1e-3 * (1 - h_lo)) {
      1 - 10^seq(log10(1 - h_hi) + 0.5, log10(1 - h_lo) - 0.25, by = 0.5)
    } else if (h_hi == 1 && is.finite(u_ex_hi) && (1 - u_ex_hi) > 0 && (1 - u_ex_hi) < 1e-3 * (1 - h_lo)) {
      1 - 10^seq(max(-300, log10(1 - u_ex_hi) - 1), log10(1 - h_lo) - 0.25, by = 0.5)
    } else numeric(0)
    if (use_left_warp) {
      # Map u in [h_lo, h_hi] subset [0, 0.5] to s = u^A in [h_lo^A, h_hi^A].
      u_pts <- c(h_lo, h_hi, 1e-6, 1e-3, 1e-2, 0.05, 0.15, 0.3, qs, geom_lo, geom_hi, extra)
      u_pts <- u_pts[is.finite(u_pts) & u_pts >= h_lo & u_pts <= h_hi]
      s_lo <- h_lo^A
      s_hi <- h_hi^A
      s_grid <- s_lo + (s_hi - s_lo) * c(0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1)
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
      u_pts <- c(h_lo, h_hi, 1 - c(1e-6, 1e-3, 1e-2, 0.05, 0.15, 0.3), qs, geom_lo, geom_hi, extra)
      u_pts <- u_pts[is.finite(u_pts) & u_pts >= h_lo & u_pts <= h_hi]
      s_lo <- (1 - h_hi)^B
      s_hi <- (1 - h_lo)^B
      s_grid <- s_lo + (s_hi - s_lo) * c(0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1)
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
  list(u = u[ok], w = w[ok], log_u = lu[ok], log_1mu = l1[ok])
}

# Leading density asymptotic f_T(t) ~ coeff * |t|^(order - 1) at t = 0 on left
# (0^-) and right (0^+) sides. Support bounded away from 0 yields order = Inf.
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

# Exact density & tails of L = offset + a * T * U where U ~ Beta(A, B) independent of T.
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

# Exact density & tails of L = offset + M + sum_k T_k * s_k(S) where M and all
# T_k are independent untruncated Normals, evaluated over discrete/quadrature
# nodes (mu_k, sd_k, w_k).
.ordered_normal_mixture_prob <- function(mu_k, sd_k, w_k, at, need = "all") {
  n <- length(at)
  dens <- left <- right <- numeric(n)
  for (i in seq_len(n)) {
    t_i <- at[i]
    if (!is.finite(t_i)) {
      dens[i] <- 0
      left[i] <- as.numeric(t_i > 0)
      right[i] <- 1 - left[i]
      next
    }
    if (!identical(need, "probability")) {
      dens[i] <- sum(w_k * stats::dnorm(t_i, mu_k, sd_k))
    }
    if (!identical(need, "density")) {
      left[i] <- sum(w_k * stats::pnorm(t_i, mu_k, sd_k, lower.tail = TRUE))
      right[i] <- sum(w_k * stats::pnorm(t_i, mu_k, sd_k, lower.tail = FALSE))
    }
  }
  list(density = dens, below = left, above = right, atom = numeric(n))
}

# Build quadrature nodes (s_vec, w_vec) for a 1D or 2D simplex linear combination
# S = sum_j c_j w_j, w ~ Dirichlet(alpha). Returns NULL if unsupported.
.ordered_simplex_nodes <- function(c_vec, alpha, n_gl = 32L) {
  vals <- sort(unique(c_vec))
  A <- vapply(vals, function(v) sum(alpha[c_vec == v]), numeric(1))
  m <- length(vals)
  if (m == 1L) return(list(kind = "constant", s = vals[1L], w = 1))
  if (m == 2L) {
    nodes <- .beta_quad_nodes(A[2L], A[1L], lo = 0, hi = 1, n_gl = n_gl)
    return(list(kind = "beta", s = vals[1L] + (vals[2L] - vals[1L]) * nodes$u, w = nodes$w,
                d0 = vals[1L], a = vals[2L] - vals[1L], A = A[2L], B = A[1L]))
  }
  # Flat equally spaced Dirichlet (covers marginal_means intercept for any K).
  diffs <- diff(vals)
  if (all(abs(alpha - 1) <= 1e-12) && length(c_vec) == m &&
      all(abs(diffs - diffs[1L]) <= 1e-12 * max(1, abs(vals)))) {
    ih <- .irwin_hall_nodes(m - 1L, n_gl = 24L)
    # Sum of K-1 order statistics of Uniform(0,1) maps onto [vals[1], vals[m]] via
    # S = sum_{j=1}^m vals[j] w_j = vals[1] + diffs[1] * sum_{k=1}^{m-1} (w_{k+1}+...+w_m)
    # where the cumulative sums have the distribution of m-1 iid Uniform(0,1) order stats.
    return(list(kind = "irwin_hall", s = vals[1L] + diffs[1L] * ih$x, w = ih$w))
  }
  if (m == 3L) {
    # Exact 2D stick-breaking Beta quadrature: V1 ~ Beta(A1, A2+A3), V2 = (1-V1)*Z, Z ~ Beta(A2, A3).
    n1 <- .beta_quad_nodes(A[1L], A[2L] + A[3L], lo = 0, hi = 1, n_gl = 24L)
    n2 <- .beta_quad_nodes(A[2L], A[3L], lo = 0, hi = 1, n_gl = 24L)
    v1 <- rep(n1$u, each = length(n2$u))
    z2 <- rep(n2$u, times = length(n1$u))
    v2 <- (1 - v1) * z2
    v3 <- 1 - v1 - v2
    w <- rep(n1$w, each = length(n2$w)) * rep(n2$w, times = length(n1$w))
    return(list(kind = "dirichlet_3", s = vals[1L] * v1 + vals[2L] * v2 + vals[3L] * v3, w = w))
  }
  NULL
}

# Build structured projection plan when a linear contrast touches at least one
# random-share ordered unit. Returns NULL if no random-share ordered units participate.
.linear_projection_plan <- function(model, weights) {
  if (!inherits(model, "bt_model") || !is.numeric(weights) || !.valid_ids(names(weights)) ||
      !all(names(weights) %in% names(model$priors)) || any(!is.finite(weights))) {
    .model_stop("Use one weight per declared coefficient.")
  }
  w <- .fold_aliases(model, weights)
  w <- w[w != 0]
  if (!length(w)) .model_stop("The contrast is constant.", "BayesTools_linear_target_unavailable")
  units <- model$structured$units
  if (!length(units)) return(NULL)

  rand_units <- list()
  split_counts <- table(vapply(units, function(u) {
    if (u$law$distribution == "ordered") u$split else ""
  }, ""))
  for (u in units) {
    if (u$law$distribution != "ordered") next
    use <- intersect(u$ids, names(w))
    if (!length(use)) next
    mult <- .ordered_weights(u, w)
    if (length(mult) > 1L) {
      rand_units[[length(rand_units) + 1L]] <- list(
        unit = u,
        c_vec = mult,
        shared_in_model = as.integer(split_counts[[u$split]]) > 1L
      )
    }
  }
  if (!length(rand_units)) return(NULL)

  # Separate scalar/fixed-share coordinates from random-ordered increments.
  rand_inc_ids <- unlist(lapply(rand_units, function(x) x$unit$ids), use.names = FALSE)
  scalar_w <- w[!names(w) %in% rand_inc_ids]
  scalar_chart <- if (length(scalar_w)) {
    bt_linear_coordinates(model, scalar_w)
  } else {
    list(weights = numeric(0), groups = character(0), priors = list(), nulls = list(),
         ordered = list(), scale_ids = character(0), multipliers = numeric(0),
         null_scale_ids = character(0), null_multipliers = numeric(0))
  }

  # Group random-ordered units by their simplex split owner.
  splits <- vapply(rand_units, function(x) x$unit$split, "")
  ordered_groups <- lapply(split(rand_units, splits), function(grp) {
    sp <- grp[[1L]]$unit$split
    list(
      split = sp,
      alpha = model$structured$allocations[[sp]]$alpha,
      shared_in_model = grp[[1L]]$shared_in_model,
      entries = grp
    )
  })

  # Unified coordinate metadata for gate/mixture expansion.
  ord_ids <- vapply(rand_units, function(x) x$unit$total, "")
  ord_groups <- setNames(vapply(rand_units, function(x) x$unit$term, ""), ord_ids)
  ord_priors <- setNames(lapply(rand_units, function(x) x$unit$law$total), ord_ids)
  ord_nulls <- list()
  for (x in rand_units) {
    first_id <- x$unit$ids[1L]
    if (first_id %in% names(model$nulls)) ord_nulls[[x$unit$total]] <- model$nulls[[first_id]]
  }

  list(
    scalar = scalar_chart,
    ordered_groups = ordered_groups,
    rand_units = rand_units,
    ids = c(names(scalar_chart$weights), ord_ids),
    groups = c(scalar_chart$groups, ord_groups),
    priors = c(scalar_chart$priors, ord_priors),
    nulls = c(scalar_chart$nulls, ord_nulls)
  )
}

# Smooth interior evaluation of L = offset + S * T by direct quantile-space
# integration u = F_T(t) in [0, 1] whenever T is bounded strictly away from 0,
# 0 is strictly interior to W (min(vals) < 0 < max(vals), !any(vals == 0)), and
# |y_raw| < 0.9 * t_near * min(|vals|). Because f_T(t) dt = du, endpoint
# singularities (e.g. Beta(2, 0.5)) and concentrated peaks (e.g. Normal(2, 0.05))
# are resolved directly without mapping into a narrow s-interval.
.ordered_smooth_t_prob <- function(law_T, vals, A, c_vec, alpha, at,
                                   fixed_w = numeric(0), fixed_x = numeric(0),
                                   need = "all") {
  t_lo <- law_T$lower; t_hi <- law_T$upper
  t_near <- if (t_lo > 0) t_lo else if (t_hi < 0) -t_hi else 0
  if (!(t_near > 0)) return(NULL)
  t_pos <- t_lo > 0
  n <- length(at)
  fw_u <- unname(fixed_w); fx_u <- unname(fixed_x)

  u_base <- c(0, 1e-6, 1e-4, 1e-2, 0.05, 0.15, 0.3, 0.5, 0.7, 0.85, 0.95, 0.99, 1 - 1e-4, 1 - 1e-6, 1)
  u_extra <- numeric(0)
  if (identical(law_T$distribution, "laplace")) {
    lap_loc <- law_T$parameters$location
    if (is.finite(lap_loc) && lap_loc > t_lo && lap_loc < t_hi) {
      u_lap <- tryCatch(bt_cdf(law_T, lap_loc), error = function(e) NA_real_)
      if (is.finite(u_lap) && u_lap > 0 && u_lap < 1) u_extra <- c(u_extra, u_lap)
    }
  }
  t_med <- tryCatch(bt_quantile(law_T, 0.5), error = function(e) NA_real_)
  if (is.finite(t_med) && abs(t_med) > 4 * t_near) {
    ratio <- abs(t_med) / t_near
    k_max <- min(30L, as.integer(floor(log2(ratio))))
    if (k_max >= 1L) {
      t_geom <- (if (t_pos) 1 else -1) * t_near * 2^seq.int(1L, k_max)
      t_geom <- t_geom[t_geom > t_lo & t_geom < t_hi]
      if (length(t_geom)) {
        u_g <- tryCatch(bt_cdf(law_T, t_geom), error = function(e) numeric(0))
        u_extra <- c(u_extra, u_g[is.finite(u_g) & u_g > 1e-14 & u_g < 1 - 1e-9])
      }
    }
  }
  u_pts <- sort(unique(c(u_base, u_extra)))
  u_pts <- u_pts[c(TRUE, diff(u_pts) > 1e-13 * pmin(u_pts[-1L], 1 - u_pts[-length(u_pts)]))]
  if (u_pts[length(u_pts)] < 1) u_pts[length(u_pts)] <- 1

  rule <- .ordered_gl_rule(32L)
  m_sub <- length(u_pts) - 1L
  nr <- length(rule$x)
  u_nodes <- numeric(m_sub * nr)
  w_nodes <- numeric(m_sub * nr)
  off <- 0L
  for (p in seq_len(m_sub)) {
    ua <- u_pts[p]; ub <- u_pts[p + 1L]
    idx <- (off + 1L):(off + nr)
    u_nodes[idx] <- ua + (ub - ua) * rule$x
    w_nodes[idx] <- (ub - ua) * rule$w
    off <- off + nr
  }
  t_nodes <- tryCatch(bt_quantile(law_T, u_nodes), error = function(e) NULL)
  if (is.null(t_nodes) || any(!is.finite(t_nodes)) || any(t_nodes == 0)) return(NULL)
  inv_abs_t <- 1 / abs(t_nodes)

  diffs <- diff(vals)
  is_beta2 <- length(vals) == 2L
  is_ih <- !is_beta2 && all(abs(alpha - 1) <= 1e-12) && length(c_vec) == length(vals) &&
    all(abs(diffs - diffs[1L]) <= 1e-12 * max(1, abs(vals)))
  if (is_beta2) {
    d0 <- vals[1L]; sp <- vals[2L] - vals[1L]; A_u <- A[2L]; B_u <- A[1L]
    eval_w <- function(w_vec) {
      uv <- (w_vec - d0) / sp
      list(
        f = if (!identical(need, "probability")) stats::dbeta(uv, A_u, B_u) / sp else NULL,
        F_lo = if (!identical(need, "density")) stats::pbeta(uv, A_u, B_u, lower.tail = TRUE) else NULL,
        F_hi = if (!identical(need, "density")) stats::pbeta(uv, A_u, B_u, lower.tail = FALSE) else NULL
      )
    }
  } else if (is_ih) {
    v1 <- vals[1L]; h <- diffs[1L]; n_ih <- length(vals) - 1L
    eval_w <- function(w_vec) {
      zv <- (w_vec - v1) / h
      list(
        f = if (!identical(need, "probability")) .irwin_hall_density(zv, n_ih) / h else NULL,
        F_lo = if (!identical(need, "density")) .irwin_hall_cdf(zv, n_ih) else NULL,
        F_hi = if (!identical(need, "density")) .irwin_hall_cdf(n_ih - zv, n_ih) else NULL
      )
    }
  } else if (length(vals) == 3L) {
    v1 <- vals[1L]; v2 <- vals[2L]; v3 <- vals[3L]
    A1 <- A[1L]; A2 <- A[2L]; A3 <- A[3L]
    if (v2 > 0) {
      A_pos <- A2 + A3; A_neg <- A1
      a_z1 <- A3; a_z2 <- A2
      ex_z <- if (v2 < 1e-2 * (v3 - v2)) v2 / (v3 - v2) else numeric(0)
    } else {
      A_pos <- A3; A_neg <- A1 + A2
      a_z1 <- A2; a_z2 <- A1
      ex_z <- if (-v2 < 1e-2 * (v2 - v1)) (-v2) / (v2 - v1) else numeric(0)
    }
    if (min(a_z1, a_z2) >= 0.02) {
      q_z <- suppressWarnings(stats::qbeta(c(1e-4, 1e-2, 0.05, 0.15, 0.35, 0.5, 0.65, 0.85, 0.95, 0.99, 1 - 1e-4), a_z1, a_z2))
      ex_z <- c(ex_z, q_z[is.finite(q_z) & q_z > 0 & q_z < 1])
    }
    nz <- .beta_quad_nodes(a_z1, a_z2, extra = ex_z, lo = 0, hi = 1, n_gl = 32L)
    if (v2 > 0) {
      s_pos <- v2 + (v3 - v2) * nz$u
      s_neg <- rep(-v1, length(nz$u))
    } else {
      s_pos <- rep(v3, length(nz$u))
      s_neg <- (-v1) + (v1 - v2) * nz$u
    }
    s_tot <- s_pos + s_neg
    nz_w <- nz$w
    eval_w <- function(w_vec) {
      V_mat <- outer(w_vec, s_neg, "+") / rep(s_tot, each = length(w_vec))
      list(
        f = if (!identical(need, "probability")) {
          F_d <- matrix(stats::dbeta(V_mat, A_pos, A_neg), nrow = length(w_vec))
          drop(F_d %*% (nz_w / s_tot))
        } else NULL,
        F_lo = if (!identical(need, "density")) {
          F_p <- matrix(stats::pbeta(V_mat, A_pos, A_neg, lower.tail = TRUE), nrow = length(w_vec))
          drop(F_p %*% nz_w)
        } else NULL,
        F_hi = if (!identical(need, "density")) {
          F_q <- matrix(stats::pbeta(V_mat, A_pos, A_neg, lower.tail = FALSE), nrow = length(w_vec))
          drop(F_q %*% nz_w)
        } else NULL
      )
    }
  } else {
    return(NULL)
  }

  dens <- left <- right <- numeric(n)
  for (i in seq_len(n)) {
    y_raw <- if (length(fw_u)) -.exact_sum_prods(c(fw_u, -1), c(fx_u, at[i])) else at[i]
    w_vec <- y_raw / t_nodes
    ew <- eval_w(w_vec)
    if (!identical(need, "probability")) {
      dens[i] <- sum(w_nodes * inv_abs_t * ew$f)
    }
    if (!identical(need, "density")) {
      p_lo <- sum(w_nodes * (if (t_pos) ew$F_lo else ew$F_hi))
      p_hi <- sum(w_nodes * (if (t_pos) ew$F_hi else ew$F_lo))
      tot <- p_lo + p_hi
      if (is.finite(tot) && tot > 0 && abs(tot - 1) <= 1e-6) {
        p_lo <- p_lo / tot
        p_hi <- p_hi / tot
      }
      left[i] <- max(0, min(1, p_lo))
      right[i] <- max(0, min(1, p_hi))
    }
  }
  list(density = dens, below = left, above = right, atom = numeric(n))
}

# Exact density & tails of L = offset + S * T where S = v1 + h * X, X ~ Irwin-Hall(n_ih).
.ordered_irwin_hall_product_prob <- function(law_T, v1, h, n_ih, at, fixed_w = numeric(0),
                                             fixed_x = numeric(0), need = "all") {
  ctx <- .law_context(law_T)
  n <- length(at)
  dens <- left <- right <- numeric(n)
  fw_u <- unname(fixed_w)
  fx_u <- unname(fixed_x)
  s_min <- v1
  s_max <- v1 + n_ih * h
  knots <- v1 + seq.int(0L, n_ih) * h
  lap_loc <- if (identical(law_T$distribution, "laplace")) law_T$parameters$location else NA_real_
  t_qs <- c(bt_quantile(law_T, c(1e-4, 1e-3, 0.02, 0.1, 0.25, 0.5, 0.75, 0.9, 0.98, 1 - 1e-3, 1 - 1e-4)),
            if (is.finite(lap_loc) && lap_loc > law_T$lower && lap_loc < law_T$upper) lap_loc)
  t_qs <- sort(unique(t_qs[is.finite(t_qs) & t_qs != 0]))
  a_lo <- if (is.finite(law_T$lower)) .conv_end_asymp(law_T, ctx, "lower") else NULL
  a_hi <- if (is.finite(law_T$upper)) .conv_end_asymp(law_T, ctx, "upper") else NULL
  rule <- .ordered_gl_rule(24L)
  rule_end <- .ordered_gl_rule(32L)
  ih_fs <- function(sv) .irwin_hall_density((sv - v1) / h, n_ih) / h

  for (i in seq_len(n)) {
    t_i <- at[i]
    if (!is.finite(t_i)) {
      dens[i] <- 0
      left[i] <- as.numeric(t_i > 0)
      right[i] <- 1 - left[i]
      next
    }
    y_raw <- if (length(fw_u)) -.exact_sum_prods(c(fw_u, -1), c(fx_u, t_i)) else t_i

    if (y_raw == 0) {
      if (s_min > 0 || s_max < 0) {
        s_sign <- if (s_min > 0) 1 else -1
        if (!identical(need, "probability")) {
          ih <- .irwin_hall_nodes(n_ih, n_gl = 24L)
          inv_s <- sum(ih$w / abs(v1 + h * ih$x))
          dens[i] <- .ordered_zero_density_onesign(law_T, s_sign, inv_s, has_zero_share = FALSE)
        }
        if (!identical(need, "density")) {
          p0 <- bt_law_probability(law_T, 0, scale = s_sign, offset = 0)
          left[i] <- p0$below; right[i] <- p0$above
        }
      } else if (abs(s_min) <= 1e-15 || abs(s_max) <= 1e-15) {
        s_sign <- if (abs(s_min) <= 1e-15) 1 else -1
        if (!identical(need, "probability")) {
          inv_s_tilde <- if (n_ih == 1L) 1 / h else {
            ih2 <- .irwin_hall_nodes(n_ih - 1L, n_gl = 24L)
            sum(ih2$w / (h + h * ih2$x))
          }
          dens[i] <- .ordered_zero_density_onesign(law_T, s_sign, inv_s_tilde,
                                                   has_zero_share = TRUE, A_eff = n_ih, B_eff = 1)
        }
        if (!identical(need, "density")) {
          p0 <- bt_law_probability(law_T, 0, scale = s_sign, offset = 0)
          left[i] <- p0$below; right[i] <- p0$above
        }
      } else {
        # S crosses 0 in the interior of (s_min, s_max).
        as_T <- .ordered_law_zero_asymp(law_T)
        orders <- c(if (as_T$left$active) as_T$left$order, if (as_T$right$active) as_T$right$order)
        r <- if (length(orders)) min(orders) else Inf
        if (!identical(need, "probability")) {
          if (r <= 1 + 1e-12) {
            dens[i] <- Inf
          } else {
            f_S0 <- .irwin_hall_density(-v1 / h, n_ih) / h
            m_pos <- if (law_T$upper > 0) .ordered_inv_abs_moment(law_T, 1) else 0
            m_neg <- if (law_T$lower < 0) .ordered_inv_abs_moment(law_T, -1) else 0
            dens[i] <- f_S0 * (m_pos + m_neg)
          }
        }
        if (!identical(need, "density")) {
          p_S_neg <- .irwin_hall_cdf(-v1 / h, n_ih)
          p_S_pos <- 1 - p_S_neg
          pT <- bt_law_probability(law_T, 0)
          left[i] <- p_S_pos * pT$below + p_S_neg * pT$above
          right[i] <- p_S_pos * pT$above + p_S_neg * pT$below
        }
      }
      next
    }

    q_pts <- y_raw / t_qs
    q_pts <- q_pts[is.finite(q_pts) & q_pts > s_min & q_pts < s_max]

    if (!identical(need, "probability")) {
      ivs <- .ordered_active_s_intervals(y_raw, law_T$lower, law_T$upper, s_min, s_max)
      s_knots <- sort(unique(c(knots, q_pts)))
      acc <- 0
      for (iv in ivs) {
        a0 <- iv[1L]; b0 <- iv[2L]
        mid_fn <- function(sa, sb) {
          pts <- sort(unique(c(sa, sb, s_knots[s_knots > sa & s_knots < sb])))
          pts <- pts[c(TRUE, diff(pts) > 1e-14 * pmax(abs(pts[-1L]), sb - sa, .Machine$double.xmin))]
          if (length(pts) == 1L) pts <- c(sa, sb) else if (pts[length(pts)] < sb) pts[length(pts)] <- sb
          sub_acc <- 0
          for (p in seq_len(length(pts) - 1L)) {
            pa <- pts[p]; pb <- pts[p + 1L]
            if (!(pb > pa)) next
            sv <- pa + (pb - pa) * rule$x
            fs <- ih_fs(sv)
            ld <- .law_log_density(ctx, y_raw / sv)
            ok <- is.finite(ld) & sv != 0 & fs > 0
            if (any(ok)) sub_acc <- sub_acc + (pb - pa) * sum(rule$w[ok] * fs[ok] * exp(ld[ok]) / abs(sv[ok]))
          }
          sub_acc
        }
        acc <- acc + .ordered_product_s_density(y_raw, a0, b0, ih_fs, s_knots,
                                                law_T, ctx, a_lo, a_hi, mid_fn, rule_end)
      }
      dens[i] <- acc
    }

    if (!identical(need, "density")) {
      b_extra <- c(if (s_min < 0 && s_max > 0) 0,
                   if (is.finite(law_T$lower) && law_T$lower != 0) y_raw / law_T$lower,
                   if (is.finite(law_T$upper) && law_T$upper != 0) y_raw / law_T$upper,
                   q_pts)
      pts <- sort(unique(c(knots, b_extra[is.finite(b_extra) & b_extra > s_min & b_extra < s_max])))
      pts <- pts[c(TRUE, diff(pts) > 1e-14 * pmax(abs(pts[-1L]), abs(pts[-length(pts)]), .Machine$double.xmin))]
      if (length(pts) == 1L) pts <- c(s_min, s_max) else if (pts[length(pts)] < s_max) pts[length(pts)] <- s_max
      p_l <- p_r <- 0
      for (p in seq_len(length(pts) - 1L)) {
        pa <- pts[p]; pb <- pts[p + 1L]
        if (!(pb > pa)) next
        sv <- pa + (pb - pa) * rule$x
        fs <- .irwin_hall_density((sv - v1) / h, n_ih) / h
        wt <- (pb - pa) * rule$w * fs
        pr <- bt_law_probability(law_T, y_raw / sv)
        pos <- sv > 0
        p_l <- p_l + sum(wt * ifelse(pos, pr$below, pr$above))
        p_r <- p_r + sum(wt * ifelse(pos, pr$above, pr$below))
      }
      tot <- p_l + p_r
      if (is.finite(tot) && tot > 0 && abs(tot - 1) <= 1e-6) {
        p_l <- p_l / tot; p_r <- p_r / tot
      }
      left[i] <- p_l; right[i] <- p_r
    }
  }
  list(density = dens, below = left, above = right, atom = numeric(n))
}

# Exact density & tails of L = offset + S * T for 3-distinct-value Dirichlet(A1, A2, A3),
# S = v1 * pi1 + v2 * pi2 + v3 * pi3 (v1 < v2 < v3), partitioning exactly at moving
# support boundaries [s_L, s_U] so bounded totals (e.g. Uniform(1, 1.05)) are smooth.
.ordered_dirichlet3_product_prob <- function(law_T, vals, A_vals, at, fixed_w = numeric(0),
                                             fixed_x = numeric(0), need = "all") {
  v1 <- vals[1L]; v2 <- vals[2L]; v3 <- vals[3L]
  # Exact mutually exclusive sign canonicalization guarantees bit-for-bit negation
  # symmetry f_{T(-S)}(-y) == f_{TS}(y) without cycling on tiny decimal residuals.
  if (v3 <= 0 || (v1 < 0 && v3 > 0 && (v2 < 0 || (v2 == 0 && (-v1 > v3 || (-v1 == v3 && A_vals[1L] > A_vals[3L])))))) {
    res <- .ordered_dirichlet3_product_prob(law_T, -rev(vals), rev(A_vals), -at,
                                            -fixed_w, fixed_x, need)
    return(list(density = res$density, below = res$above, above = res$below, atom = res$atom))
  }
  ctx <- .law_context(law_T)
  n <- length(at)
  dens <- left <- right <- numeric(n)
  fw_u <- unname(fixed_w)
  fx_u <- unname(fixed_x)
  A1 <- A_vals[1L]; A2 <- A_vals[2L]; A3 <- A_vals[3L]
  t_lo <- law_T$lower; t_hi <- law_T$upper
  lap_loc <- if (identical(law_T$distribution, "laplace")) law_T$parameters$location else NA_real_
  t_qs <- c(bt_quantile(law_T, c(1e-4, 1e-3, 0.02, 0.1, 0.25, 0.5, 0.75, 0.9, 0.98, 1 - 1e-3, 1 - 1e-4)),
            if (is.finite(lap_loc) && lap_loc > t_lo && lap_loc < t_hi) lap_loc)
  t_qs <- sort(unique(t_qs[is.finite(t_qs) & t_qs != 0]))
  a_lo <- if (is.finite(t_lo)) .conv_end_asymp(law_T, ctx, "lower") else NULL
  a_hi <- if (is.finite(t_hi)) .conv_end_asymp(law_T, ctx, "upper") else NULL
  rule_end <- .ordered_gl_rule(32L)
  u2_qs_ab <- if (min(A2, A3) >= 0.02) {
    suppressWarnings(stats::qbeta(c(1e-3, 0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 0.98, 1 - 1e-3), A2, A3))
  } else numeric(0)
  prod_b <- function(t_b, s_b) if (t_b == 0 || s_b == 0) 0 else t_b * s_b
  cp3 <- c(prod_b(t_lo, v1), prod_b(t_lo, v3), prod_b(t_hi, v1), prod_b(t_hi, v3))
  y_min_sup <- min(cp3); y_max_sup <- max(cp3)
  corner3_specs <- list(
    list(t_end = t_lo, as_t = a_lo, s_end = v1, is_hi = FALSE, A_end = A1, p_u = A2 + A3, A_other = A3),
    list(t_end = t_lo, as_t = a_lo, s_end = v3, is_hi = TRUE,  A_end = A3, p_u = A1 + A2, A_other = A1),
    list(t_end = t_hi, as_t = a_hi, s_end = v1, is_hi = FALSE, A_end = A1, p_u = A2 + A3, A_other = A3),
    list(t_end = t_hi, as_t = a_hi, s_end = v3, is_hi = TRUE,  A_end = A3, p_u = A1 + A2, A_other = A1)
  )

  eval_2d_density <- function(y_raw, ivs, n_gl) {
    acc <- 0
    s_t_qs <- y_raw / t_qs
    s_t_qs <- s_t_qs[is.finite(s_t_qs)]
    lb_a23 <- lbeta(A2, A3)
    for (iv in ivs) {
      s_L <- iv[1L]; s_U <- iv[2L]
      u1_cut_lo <- (v2 - s_L) / (v2 - v1)
      u1_cut_hi <- (v3 - s_U) / (v3 - v1)
      u1_lo <- max(0, (v2 - s_U) / (v2 - v1))
      u1_hi <- min(1, (v3 - s_L) / (v3 - v1))
      if (!(u1_hi > u1_lo)) next
      u1_breaks <- c(u1_cut_lo, (v2 - s_U) / (v2 - v1),
                     (v3 - s_L) / (v3 - v1), u1_cut_hi)
      u1_breaks <- u1_breaks[is.finite(u1_breaks) & u1_breaks > u1_lo & u1_breaks < u1_hi]
      t_at_lo_iv <- if (y_raw > 0) t_hi else t_lo
      as_at_lo_iv <- if (y_raw > 0) a_hi else a_lo
      q_lo_iv <- if (!is.null(as_at_lo_iv) && is.finite(as_at_lo_iv$order)) as_at_lo_iv$order else 1
      hit_v2_knot <- u1_lo == 0 && abs(s_L - v2) <= 1e-12 * max(1, abs(v2)) &&
        is.finite(t_at_lo_iv) && t_at_lo_iv != 0 &&
        abs(s_L - y_raw / t_at_lo_iv) <= 1e-12 * max(1, abs(s_L))
      hit_v1_knot <- u1_hi == 1 && abs(s_L - v1) <= 1e-12 * max(1, abs(v1)) &&
        is.finite(t_at_lo_iv) && t_at_lo_iv != 0 &&
        abs(s_L - y_raw / t_at_lo_iv) <= 1e-12 * max(1, abs(s_L))
      p_u1_warp <- if (hit_v2_knot && (A3 + q_lo_iv < 1 - 1e-12) && (A1 + A3 + q_lo_iv > 1 + 1e-12)) {
        A1 + A3 + q_lo_iv - 1
      } else NA_real_
      p_u1_hi_warp <- if (hit_v1_knot && (A2 + A3 + q_lo_iv > 1 + 1e-12) && (A2 + A3 + q_lo_iv - 1 < A2 + A3 - 1e-12)) {
        A2 + A3 + q_lo_iv - 1
      } else NA_real_
      a_use <- if (is.finite(p_u1_warp)) p_u1_warp else A1
      b_use <- if (is.finite(p_u1_hi_warp)) p_u1_hi_warp else A2 + A3
      n1 <- .beta_quad_nodes(a_use, b_use, extra = u1_breaks, lo = u1_lo, hi = u1_hi, n_gl = n_gl)
      if (is.finite(p_u1_warp) || is.finite(p_u1_hi_warp)) {
        w1_vec <- n1$w * exp(lbeta(a_use, b_use) - lbeta(A1, A2 + A3) +
                             (A1 - a_use) * n1$log_u + (A2 + A3 - b_use) * n1$log_1mu)
      } else {
        w1_vec <- n1$w
      }
      for (k in seq_along(n1$u)) {
        u1 <- n1$u[k]
        if (u1 >= 1) next
        om_u1 <- exp(n1$log_1mu[k])
        s_lo_u <- v1 + (v2 - v1) * om_u1
        s_hi_u <- v1 + (v3 - v1) * om_u1
        span_u <- (v3 - v2) * om_u1
        if (!(span_u > 0)) next
        lo_from_share <- u1 < u1_cut_lo
        hi_from_share <- u1 > u1_cut_hi
        s_in_lo <- if (lo_from_share) s_lo_u else s_L
        s_in_hi <- if (hi_from_share) s_hi_u else s_U
        if (!(s_in_hi > s_in_lo)) next
        log_span_u <- log(span_u)
        f_s_u <- function(sv) {
          u2 <- (s_hi_u - sv) / span_u
          om_u2 <- ((sv - v2) + (v2 - v1) * u1) / span_u
          ok <- is.finite(u2) & is.finite(om_u2) & u2 > 0 & om_u2 > 0
          out <- numeric(length(sv))
          if (any(ok)) {
            u2o <- u2[ok]; omo <- om_u2[ok]
            out[ok] <- exp(-lb_a23 +
              (A2 - 1) * ifelse(omo < 0.5, log1p(-omo), log(u2o)) +
              (A3 - 1) * ifelse(u2o < 0.5, log1p(-u2o), log(omo)) - log_span_u)
          }
          out
        }
        log_fs_eps_u <- function(eps, side, s_v) {
          if (side == "lo") {
            om_u2 <- ((s_in_lo - v2) + (v2 - v1) * u1 + eps) / span_u
            u2 <- (s_hi_u - s_v) / span_u
          } else {
            u2 <- ((v3 - s_in_hi) - (v3 - v1) * u1 + eps) / span_u
            om_u2 <- ((s_v - v2) + (v2 - v1) * u1) / span_u
          }
          ok <- is.finite(u2) & is.finite(om_u2) & u2 > 0 & om_u2 > 0
          out <- rep(-Inf, length(s_v))
          if (any(ok)) {
            u2o <- u2[ok]; omo <- om_u2[ok]
            out[ok] <- -lb_a23 +
              (A2 - 1) * ifelse(omo < 0.5, log1p(-omo), log(u2o)) +
              (A3 - 1) * ifelse(u2o < 0.5, log1p(-u2o), log(omo)) - log_span_u
          }
          out
        }
        gap_lo_u <- if (!lo_from_share && hit_v2_knot) (v2 - v1) * u1 else 0
        eps_lo_u <- if (gap_lo_u > 0) gap_lo_u * c(1e-2, 0.1, 1, 10, 100, 1e3) else numeric(0)
        s_knots_u <- sort(unique(c(s_t_qs, s_hi_u - span_u * u2_qs_ab)))
        mid_fn <- function(sa, sb) {
          u2_l <- max(0, (s_hi_u - sb) / span_u)
          u2_h <- min(1, (s_hi_u - sa) / span_u)
          if (!(u2_h > u2_l)) return(0)
          u2_q <- (s_hi_u - s_t_qs) / span_u
          u2_q <- u2_q[is.finite(u2_q) & u2_q > u2_l & u2_q < u2_h]
          n2 <- .beta_quad_nodes(A2, A3, extra = u2_q, lo = u2_l, hi = u2_h, n_gl = n_gl)
          if (!length(n2$u)) return(0)
          sv <- s_hi_u - span_u * n2$u
          ld <- .law_log_density(ctx, y_raw / sv)
          ok <- is.finite(ld) & sv != 0
          if (any(ok)) sum(n2$w[ok] * exp(ld[ok]) / abs(sv[ok])) else 0
        }
        lo_as_u <- if (lo_from_share) {
          list(order = A3, log_c = -lb_a23 - A3 * log_span_u)
        } else NULL
        hi_as_u <- if (hi_from_share) {
          list(order = A2, log_c = -lb_a23 - A2 * log_span_u)
        } else NULL
        sm_sc_u <- if (gap_lo_u > 0) min(max(1, abs(s_in_lo)), gap_lo_u) else NULL
        iv_d <- .ordered_product_s_density(y_raw, s_in_lo, s_in_hi, f_s_u, s_knots_u,
                                           law_T, ctx, a_lo, a_hi, mid_fn, rule_end,
                                           s_lo_asymp = lo_as_u, s_hi_asymp = hi_as_u,
                                           log_f_s_eps_fn = log_fs_eps_u,
                                           allow_t_lo = !lo_from_share,
                                           allow_t_hi = !hi_from_share,
                                           s_small_scale = sm_sc_u,
                                           eps_lo_extra = eps_lo_u)
        if (is.infinite(iv_d)) return(Inf)
        acc <- acc + w1_vec[k] * iv_d
      }
    }
    acc
  }

  for (i in seq_len(n)) {
    t_i <- at[i]
    if (!is.finite(t_i)) {
      dens[i] <- 0
      left[i] <- as.numeric(t_i > 0)
      right[i] <- 1 - left[i]
      next
    }
    y_raw <- if (length(fw_u)) -.exact_sum_prods(c(fw_u, -1), c(fx_u, t_i)) else t_i

    if (y_raw == 0) {
      if (v1 > 0 || v3 < 0) {
        s_sign <- if (v1 > 0) 1 else -1
        if (!identical(need, "probability")) {
          n1 <- .beta_quad_nodes(A1, A2 + A3, n_gl = 24L)
          n2 <- .beta_quad_nodes(A2, A3, n_gl = 24L)
          u1 <- rep(n1$u, each = length(n2$u))
          u2 <- rep(n2$u, times = length(n1$u))
          sv <- v1 * u1 + (1 - u1) * (v2 * u2 + v3 * (1 - u2))
          wv <- rep(n1$w, each = length(n2$w)) * rep(n2$w, times = length(n1$w))
          inv_s <- sum(wv / abs(sv))
          dens[i] <- .ordered_zero_density_onesign(law_T, s_sign, inv_s, has_zero_share = FALSE)
        }
        if (!identical(need, "density")) {
          p0 <- bt_law_probability(law_T, 0, scale = s_sign, offset = 0)
          left[i] <- p0$below; right[i] <- p0$above
        }
      } else if (abs(v1) <= 1e-15 || abs(v3) <= 1e-15) {
        if (abs(v1) <= 1e-15) {
          s_sign <- 1; A_P <- A2 + A3; B_Z <- A1; vp1 <- v2; vp2 <- v3; ap1 <- A2; ap2 <- A3
        } else {
          s_sign <- -1; A_P <- A1 + A2; B_Z <- A3; vp1 <- -v2; vp2 <- -v1; ap1 <- A2; ap2 <- A1
        }
        if (!identical(need, "probability")) {
          nd <- .beta_quad_nodes(ap2, ap1, lo = 0, hi = 1, n_gl = 32L)
          inv_s_tilde <- sum(nd$w / (vp1 + (vp2 - vp1) * nd$u))
          dens[i] <- .ordered_zero_density_onesign(law_T, s_sign, inv_s_tilde,
                                                   has_zero_share = TRUE, A_eff = A_P, B_eff = B_Z)
        }
        if (!identical(need, "density")) {
          p0 <- bt_law_probability(law_T, 0, scale = s_sign, offset = 0)
          left[i] <- p0$below; right[i] <- p0$above
        }
      } else if (v2 == 0) {
        # Mixed signs with zero middle weight: S = U * (v1 + (v3 - v1) * V),
        # U = pi1 + pi3 ~ Beta(A1 + A3, A2) independent of V = pi3 / U ~ Beta(A3, A1).
        A_nz <- A1 + A3
        v0 <- -v1 / (v3 - v1)
        as_T <- .ordered_law_zero_asymp(law_T)
        orders <- c(if (as_T$left$active) as_T$left$order, if (as_T$right$active) as_T$right$order)
        r <- if (length(orders)) min(orders) else Inf
        if (!identical(need, "probability")) {
          if (r <= 1 + 1e-12 || A_nz <= 1 + 1e-12) {
            dens[i] <- Inf
          } else {
            f_S0 <- (stats::dbeta(v0, A3, A1) / (v3 - v1)) * ((A_nz + A2 - 1) / (A_nz - 1))
            m_pos <- if (law_T$upper > 0) .ordered_inv_abs_moment(law_T, 1) else 0
            m_neg <- if (law_T$lower < 0) .ordered_inv_abs_moment(law_T, -1) else 0
            dens[i] <- f_S0 * (m_pos + m_neg)
          }
        }
        if (!identical(need, "density")) {
          p_S_neg <- stats::pbeta(v0, A3, A1)
          p_S_pos <- 1 - p_S_neg
          pT <- bt_law_probability(law_T, 0)
          left[i] <- p_S_pos * pT$below + p_S_neg * pT$above
          right[i] <- p_S_pos * pT$above + p_S_neg * pT$below
        }
      } else {
        # Mixed signs with nonzero middle weight: v1 < 0 < v3, v2 != 0.
        # Sign-invariant positive/negative Dirichlet decomposition:
        # S = (s_pos + s_neg) * V - s_neg, V ~ Beta(A_pos, A_neg) independent of
        # relative shares within the 2-element sign group, so v0 = s_neg / (s_pos + s_neg)
        # stays strictly inside (0, 1) with zero moving-root endpoint singularity.
        if (v2 > 0) {
          A_pos <- A2 + A3; A_neg <- A1
          ex_w <- if (v2 < 1e-2 * (v3 - v2)) v2 / (v3 - v2) else numeric(0)
          nw <- .beta_quad_nodes(A3, A2, extra = ex_w, lo = 0, hi = 1, n_gl = 32L)
          s_pos <- v2 + (v3 - v2) * nw$u
          s_neg <- rep(-v1, length(nw$u))
        } else {
          A_pos <- A3; A_neg <- A1 + A2
          ex_w <- if (-v2 < 1e-2 * (v2 - v1)) (-v2) / (v2 - v1) else numeric(0)
          nw <- .beta_quad_nodes(A2, A1, extra = ex_w, lo = 0, hi = 1, n_gl = 32L)
          s_pos <- rep(v3, length(nw$u))
          s_neg <- (-v1) + (v1 - v2) * nw$u
        }
        v0_vec <- s_neg / (s_pos + s_neg)
        as_T <- .ordered_law_zero_asymp(law_T)
        orders <- c(if (as_T$left$active) as_T$left$order, if (as_T$right$active) as_T$right$order)
        r <- if (length(orders)) min(orders) else Inf
        if (!identical(need, "probability")) {
          if (r <= 1 + 1e-12) {
            dens[i] <- Inf
          } else {
            s_tot <- s_pos + s_neg
            log_fv0 <- -lbeta(A_pos, A_neg) + (A_pos - 1) * (log(s_neg) - log(s_tot)) +
              (A_neg - 1) * (log(s_pos) - log(s_tot)) - log(s_tot)
            f_S0 <- sum(nw$w * exp(log_fv0))
            m_pos <- if (law_T$upper > 0) .ordered_inv_abs_moment(law_T, 1) else 0
            m_neg <- if (law_T$lower < 0) .ordered_inv_abs_moment(law_T, -1) else 0
            dens[i] <- f_S0 * (m_pos + m_neg)
          }
        }
        if (!identical(need, "density")) {
          s_tot <- s_pos + s_neg
          p_S_neg <- sum(nw$w * ifelse(v0_vec > 0.5,
            stats::pbeta(s_pos / s_tot, A_neg, A_pos, lower.tail = FALSE),
            stats::pbeta(v0_vec, A_pos, A_neg, lower.tail = TRUE)))
          p_S_pos <- sum(nw$w * ifelse(v0_vec > 0.5,
            stats::pbeta(s_pos / s_tot, A_neg, A_pos, lower.tail = TRUE),
            stats::pbeta(v0_vec, A_pos, A_neg, lower.tail = FALSE)))
          pT <- bt_law_probability(law_T, 0)
          left[i] <- p_S_pos * pT$below + p_S_neg * pT$above
          right[i] <- p_S_pos * pT$above + p_S_neg * pT$below
        }
      }
      next
    }

    # Exact outer support boundary checks for 3-value product Y = T * S.
    out_above <- is.finite(y_max_sup) && y_max_sup != 0 &&
      any(vapply(corner3_specs, function(cs) {
        is.finite(cs$t_end) && cs$t_end != 0 && cs$s_end != 0 &&
          abs(cs$t_end * cs$s_end - y_max_sup) <= 1e-14 * max(1, abs(y_max_sup)) &&
          .exact_sum_prods(c(fw_u, cs$s_end, -1), c(fx_u, cs$t_end, t_i)) < 0
      }, logical(1)))
    out_below <- is.finite(y_min_sup) && y_min_sup != 0 &&
      any(vapply(corner3_specs, function(cs) {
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
      any(vapply(corner3_specs, function(cs) {
        if (!is.finite(cs$t_end) || cs$t_end == 0 || cs$s_end == 0) return(FALSE)
        if (abs(cs$t_end * cs$s_end - y_max_sup) > 1e-14 * max(1, abs(y_max_sup))) return(FALSE)
        rc <- .exact_sum_prods(c(fw_u, cs$s_end, -1), c(fx_u, cs$t_end, t_i))
        rc == 0 || (rc > 0 && rc <= 1e-14 * max(1, abs(y_max_sup)))
      }, logical(1)))
    at_min <- is.finite(y_min_sup) && y_min_sup != 0 &&
      any(vapply(corner3_specs, function(cs) {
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
        for (cs in corner3_specs) {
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
            nz <- .beta_quad_nodes(A2, cs$A_other, lo = 0, hi = 1, n_gl = 32L)
            h_z <- if (cs$is_hi) (v3 - v1) - (v2 - v1) * nz$u else (v3 - v1) - (v3 - v2) * nz$u
            E_h <- sum(nz$w * h_z^(-p_u))
            d_acc <- d_acc + exp(cs$as_t$log_c + lbeta(p_u, q_t) - lbeta(cs$A_end, p_u) -
                                 q_t * log(abs(cs$s_end)) - p_u * log(abs(cs$t_end))) * E_h
          }
        }
        dens[i] <- d_acc
      }
      next
    }

    # Mixed-sign 3-share contrast (v1 < 0 < v3, v2 > 0 after sign canonicalization):
    # positive/negative Dirichlet decomposition S | W = w ~ v1 + (s_pos(w) - v1) * P,
    # P ~ Beta(A2 + A3, A1), W ~ Beta(A3, A2) keeps s = 0 strictly away from P in {0, 1}.
    if (v1 < 0 && v3 > 0 && v2 > 0) {
      A_pos <- A2 + A3; A_neg <- A1
      lb_pn <- lbeta(A_pos, A_neg)
      p_qs_pn <- if (min(A_pos, A_neg) >= 0.02) {
        suppressWarnings(stats::qbeta(c(1e-4, 1e-2, 0.05, 0.15, 0.35, 0.5, 0.65, 0.85, 0.95, 0.99, 1 - 1e-4), A_pos, A_neg))
      } else numeric(0)
      s_t_hits <- c(y_raw / t_qs,
                    if (is.finite(t_lo) && t_lo != 0) y_raw / t_lo,
                    if (is.finite(t_hi) && t_hi != 0) y_raw / t_hi)
      w_br <- (s_t_hits - v2) / (v3 - v2)
      w_br <- w_br[is.finite(w_br) & w_br > 0 & w_br < 1]
      nw <- .beta_quad_nodes(A3, A2, extra = w_br, lo = 0, hi = 1, n_gl = 32L)
      acc_d <- 0; acc_l <- 0; acc_r <- 0
      for (k in seq_along(nw$u)) {
        wk <- nw$u[k]
        s_hi_k <- v2 + (v3 - v2) * wk
        d0_k <- v1
        a_k <- s_hi_k - v1
        log_ak <- log(a_k)
        p_zero_k <- -d0_k / a_k
        ex_p <- c(p_zero_k, (s_t_hits - d0_k) / a_k)
        ex_p <- ex_p[is.finite(ex_p) & ex_p > 0 & ex_p < 1]
        if (!identical(need, "probability")) {
          ivs_k <- .ordered_active_s_intervals(y_raw, t_lo, t_hi, d0_k, s_hi_k)
          if (length(ivs_k)) {
            f_s_k <- function(sv) {
              pv <- (sv - d0_k) / a_k
              ok <- is.finite(pv) & pv > 0 & pv < 1
              out <- numeric(length(sv))
              if (any(ok)) out[ok] <- stats::dbeta(pv[ok], A_pos, A_neg) / a_k
              out
            }
            as_min_k <- list(order = A_pos, log_c = -lb_pn - A_pos * log_ak)
            as_max_k <- list(order = A_neg, log_c = -lb_pn - A_neg * log_ak)
            s_knots_k <- sort(unique(c(d0_k + a_k * p_qs_pn, s_t_hits)))
            dk <- 0
            for (iv in ivs_k) {
              sa0 <- iv[1L]; sb0 <- iv[2L]
              if (!(sb0 > sa0)) next
              lo_as <- if (sa0 <= d0_k) as_min_k else NULL
              hi_as <- if (sb0 >= s_hi_k) as_max_k else NULL
              mid_k <- function(sa, sb) {
                if (!(sb > sa)) return(0)
                pl <- max(0, (sa - d0_k) / a_k); ph <- min(1, (sb - d0_k) / a_k)
                if (pl > 1e-4 && ph < 1 - 1e-4 && (ph - pl) <= 1e-8) {
                  pts <- sort(unique(c(sa, sb, s_knots_k[is.finite(s_knots_k) & s_knots_k > sa & s_knots_k < sb])))
                  pts <- pts[c(TRUE, diff(pts) > 1e-14 * pmax(abs(pts[-1L]), sb - sa, .Machine$double.xmin))]
                  if (length(pts) == 1L) pts <- c(sa, sb) else if (pts[length(pts)] < sb) pts[length(pts)] <- sb
                  sub_acc <- 0
                  for (p in seq_len(length(pts) - 1L)) {
                    pa <- pts[p]; pb <- pts[p + 1L]
                    if (!(pb > pa)) next
                    sv <- pa + (pb - pa) * rule_end$x
                    sw <- (pb - pa) * rule_end$w
                    ld <- .law_log_density(ctx, y_raw / sv)
                    fs <- f_s_k(sv)
                    ok <- is.finite(ld) & is.finite(fs) & fs > 0 & sv != 0
                    if (any(ok)) sub_acc <- sub_acc + sum(sw[ok] * fs[ok] * exp(ld[ok]) / abs(sv[ok]))
                  }
                  return(sub_acc)
                }
                if (!(ph > pl)) return(0)
                np <- .beta_quad_nodes(A_pos, A_neg, extra = ex_p, lo = pl, hi = ph, n_gl = 24L)
                if (!length(np$u)) return(0)
                sv <- d0_k + a_k * np$u
                ld <- .law_log_density(ctx, y_raw / sv)
                ok <- is.finite(ld) & sv != 0
                if (any(ok)) sum(np$w[ok] * exp(ld[ok]) / abs(sv[ok])) else 0
              }
              iv_dk <- .ordered_product_s_density(y_raw, sa0, sb0, f_s_k, s_knots_k,
                                                  law_T, ctx, a_lo, a_hi, mid_k, rule_end,
                                                  s_lo_asymp = lo_as, s_hi_asymp = hi_as)
              if (is.infinite(iv_dk)) { dk <- Inf; break }
              dk <- dk + iv_dk
            }
            acc_d <- acc_d + nw$w[k] * dk
          }
        }
        if (!identical(need, "density")) {
          np <- .beta_quad_nodes(A_pos, A_neg, extra = ex_p, lo = 0, hi = 1, n_gl = 24L)
          sv <- d0_k + a_k * np$u
          ok_s <- sv != 0
          if (any(ok_s)) {
            pr <- bt_law_probability(law_T, y_raw / sv[ok_s])
            pos <- sv[ok_s] > 0
            acc_l <- acc_l + nw$w[k] * sum(np$w[ok_s] * ifelse(pos, pr$below, pr$above))
            acc_r <- acc_r + nw$w[k] * sum(np$w[ok_s] * ifelse(pos, pr$above, pr$below))
          }
        }
      }
      if (!identical(need, "probability")) dens[i] <- acc_d
      if (!identical(need, "density")) {
        tot <- acc_l + acc_r
        if (is.finite(tot) && tot > 0 && abs(tot - 1) <= 1e-6) {
          acc_l <- acc_l / tot; acc_r <- acc_r / tot
        }
        left[i] <- acc_l; right[i] <- acc_r
      }
      next
    }

    # One-sign 3-share contrast with zero lower weight (v1 == 0 < v2 < v3):
    # exact radial decomposition S = U * H(V), U ~ Beta(A2 + A3, A1) independent of
    # V ~ Beta(A3, A2), H(V) = v2 + (v3 - v2) * V in [v2, v3], resolving arbitrarily
    # small positive residuals and exact interior knot exponents A1 + A3 + q_t - 1.
    if (v1 == 0 && v2 > 0 && v3 > v2) {
      if ((y_raw > 0 && t_hi <= 0) || (y_raw < 0 && t_lo >= 0)) {
        dens[i] <- 0
        left[i] <- as.numeric(y_raw > 0)
        right[i] <- 1 - left[i]
        next
      }
      t_end <- if (y_raw > 0) t_hi else t_lo
      a_end <- if (y_raw > 0) a_hi else a_lo
      has_fin_end <- is.finite(t_end) && t_end != 0
      r_v2 <- if (has_fin_end) .exact_sum_prods(c(fw_u, v2, -1), c(fx_u, t_end, t_i)) else NA_real_
      at_v2 <- !is.na(r_v2) && r_v2 == 0
      v_cut <- if (has_fin_end && !at_v2) {
        max(0, (y_raw / t_end - v2) / (v3 - v2))
      } else 0
      q_t <- if (has_fin_end && !is.null(a_end) && is.finite(a_end$order)) a_end$order else 1
      log_c_t <- if (has_fin_end && !is.null(a_end) && is.finite(a_end$log_c)) a_end$log_c else -Inf
      z_sub_pts <- c(0, 1e-3, 1e-2, 0.05, 0.2, 0.5, 1)

      if (!identical(need, "probability")) {
        if (v_cut >= 1) {
          dens[i] <- 0
        } else if (at_v2 && (A1 + A3 + q_t <= 1 + 1e-12)) {
          dens[i] <- Inf
        } else if (at_v2 && (A1 + q_t < 1 - 1e-12)) {
          p_v <- A1 + A3 + q_t - 1
          dv <- 0.25
          log_small_v <- if (is.finite(log_c_t)) {
            log_c_t + lbeta(A1, q_t) - lbeta(A2 + A3, A1) - lbeta(A3, A2) +
              (q_t - 1) * log(abs(t_end)) - log(v2) +
              (A1 + q_t - 1) * log((v3 - v2) / v2) + p_v * log(dv) - log(p_v)
          } else -Inf
          acc_d <- 0
          for (zp in seq_len(length(z_sub_pts) - 1L)) {
            za <- z_sub_pts[zp]; zb <- z_sub_pts[zp + 1L]
            zv <- za + (zb - za) * rule_end$x
            wz <- (zb - za) * rule_end$w
            log_v <- log(dv) + (1 / p_v) * log(zv)
            small_v <- log_v < log(1e-12)
            lt <- rep(-Inf, length(zv))
            if (any(small_v) && is.finite(log_small_v)) {
              lt[small_v] <- log_small_v
            }
            if (any(!small_v)) {
              idx_ns <- which(!small_v)
              vk <- exp(log_v[idx_ns])
              for (jj in seq_along(idx_ns)) {
                j0 <- idx_ns[jj]
                Hk <- v2 + (v3 - v2) * vk[jj]
                dk <- .ordered_scaled_beta_prob(law_T, Hk, A2 + A3, A1, at = t_i,
                                                fixed_w = fw_u, fixed_x = fx_u, need = "density")$density
                if (is.finite(dk) && dk > 0) {
                  lt[j0] <- log(dk) - lbeta(A3, A2) + (A3 - 1) * log_v[j0] +
                    (A2 - 1) * log1p(-vk[jj]) + log(dv) - log(p_v) + (1 / p_v - 1) * log(zv[j0])
                }
              }
            }
            ok <- is.finite(lt)
            if (any(ok)) acc_d <- acc_d + sum(wz[ok] * exp(lt[ok]))
          }
          nv_hi <- .beta_quad_nodes(A3, A2, lo = dv, hi = 1, n_gl = 24L)
          for (k in seq_along(nv_hi$u)) {
            Hk <- v2 + (v3 - v2) * nv_hi$u[k]
            dk <- .ordered_scaled_beta_prob(law_T, Hk, A2 + A3, A1, at = t_i,
                                            fixed_w = fw_u, fixed_x = fx_u, need = "density")$density
            if (is.finite(dk)) acc_d <- acc_d + nv_hi$w[k] * dk
          }
          dens[i] <- acc_d
        } else if (v_cut > 0 && has_fin_end && (A1 + q_t < 1 - 1e-12)) {
          p_cut <- A1 + q_t
          dv <- 0.25 * (1 - v_cut)
          H_cut <- y_raw / t_end
          log_small_cut <- if (is.finite(log_c_t)) {
            log_c_t + lbeta(A1, q_t) - lbeta(A2 + A3, A1) +
              stats::dbeta(v_cut, A3, A2, log = TRUE) + (q_t - 1) * log(abs(t_end)) -
              log(abs(H_cut)) + (p_cut - 1) * log((v3 - v2) / abs(H_cut)) +
              p_cut * log(dv) - log(p_cut)
          } else -Inf
          z_cut_pts <- sort(unique(c(z_sub_pts,
            if (v_cut < 1e-2) ((v_cut * c(0.1, 1, 10, 100)) / dv)^p_cut else numeric(0))))
          z_cut_pts <- z_cut_pts[is.finite(z_cut_pts) & z_cut_pts >= 0 & z_cut_pts <= 1]
          z_cut_pts <- z_cut_pts[c(TRUE, diff(z_cut_pts) > 1e-13 * pmax(z_cut_pts[-1L], .Machine$double.xmin))]
          if (z_cut_pts[length(z_cut_pts)] < 1) z_cut_pts[length(z_cut_pts)] <- 1
          acc_d <- 0
          sm_v_thresh <- log(1e-12 * min(v_cut, 1 - v_cut))
          for (zp in seq_len(length(z_cut_pts) - 1L)) {
            za <- z_cut_pts[zp]; zb <- z_cut_pts[zp + 1L]
            zv <- za + (zb - za) * rule_end$x
            wz <- (zb - za) * rule_end$w
            log_ev <- log(dv) + (1 / p_cut) * log(zv)
            small_v <- log_ev < sm_v_thresh
            lt <- rep(-Inf, length(zv))
            if (any(small_v) && is.finite(log_small_cut)) {
              lt[small_v] <- log_small_cut
            }
            if (any(!small_v)) {
              idx_ns <- which(!small_v)
              vk <- v_cut + exp(log_ev[idx_ns])
              for (jj in seq_along(idx_ns)) {
                j0 <- idx_ns[jj]
                Hk <- v2 + (v3 - v2) * vk[jj]
                dk <- .ordered_scaled_beta_prob(law_T, Hk, A2 + A3, A1, at = t_i,
                                                fixed_w = fw_u, fixed_x = fx_u, need = "density")$density
                if (is.finite(dk) && dk > 0) {
                  lt[j0] <- log(dk) + stats::dbeta(vk[jj], A3, A2, log = TRUE) +
                    log(dv) - log(p_cut) + (1 / p_cut - 1) * log(zv[j0])
                }
              }
            }
            ok <- is.finite(lt)
            if (any(ok)) acc_d <- acc_d + sum(wz[ok] * exp(lt[ok]))
          }
          nv_hi <- .beta_quad_nodes(A3, A2, lo = v_cut + dv, hi = 1, n_gl = 24L)
          for (k in seq_along(nv_hi$u)) {
            Hk <- v2 + (v3 - v2) * nv_hi$u[k]
            dk <- .ordered_scaled_beta_prob(law_T, Hk, A2 + A3, A1, at = t_i,
                                            fixed_w = fw_u, fixed_x = fx_u, need = "density")$density
            if (is.finite(dk)) acc_d <- acc_d + nv_hi$w[k] * dk
          }
          dens[i] <- acc_d
        } else {
          nv <- .beta_quad_nodes(A3, A2, lo = v_cut, hi = 1, n_gl = 24L)
          acc_d <- 0
          for (k in seq_along(nv$u)) {
            Hk <- v2 + (v3 - v2) * nv$u[k]
            dk <- .ordered_scaled_beta_prob(law_T, Hk, A2 + A3, A1, at = t_i,
                                            fixed_w = fw_u, fixed_x = fx_u, need = "density")$density
            if (is.infinite(dk)) { acc_d <- Inf; break }
            if (is.finite(dk)) acc_d <- acc_d + nv$w[k] * dk
          }
          dens[i] <- acc_d
        }
      }

      if (!identical(need, "density")) {
        p_l <- 0; p_r <- 0
        if (v_cut > 0) {
          m_cut <- stats::pbeta(min(1, v_cut), A3, A2)
          if (y_raw > 0) p_l <- p_l + m_cut else p_r <- p_r + m_cut
        }
        if (v_cut < 1) {
          nv_p <- .beta_quad_nodes(A3, A2, lo = v_cut, hi = 1, n_gl = 24L)
          for (k in seq_along(nv_p$u)) {
            Hk <- v2 + (v3 - v2) * nv_p$u[k]
            pk <- .ordered_scaled_beta_prob(law_T, Hk, A2 + A3, A1, at = t_i,
                                            fixed_w = fw_u, fixed_x = fx_u, need = "probability")
            p_l <- p_l + nv_p$w[k] * pk$below
            p_r <- p_r + nv_p$w[k] * pk$above
          }
        }
        tot <- p_l + p_r
        if (is.finite(tot) && tot > 0 && abs(tot - 1) <= 1e-6) {
          p_l <- p_l / tot; p_r <- p_r / tot
        }
        left[i] <- p_l; right[i] <- p_r
      }
      next
    }

    # Exact 3D interior knot infinity check for all-positive 3-share contrast (0 < v1 < v2 < v3)
    # when y_raw hits v2 * t_end with combined exponent A1 + A3 + q_t <= 1.
    if (!identical(need, "probability") && v1 > 0 && v2 > 0) {
      hit_k_hi <- is.finite(t_hi) && t_hi != 0 &&
        .exact_sum_prods(c(fw_u, v2, -1), c(fx_u, t_hi, t_i)) == 0 &&
        !is.null(a_hi) && is.finite(a_hi$order) && (A1 + A3 + a_hi$order <= 1 + 1e-12)
      hit_k_lo <- is.finite(t_lo) && t_lo != 0 &&
        .exact_sum_prods(c(fw_u, v2, -1), c(fx_u, t_lo, t_i)) == 0 &&
        !is.null(a_lo) && is.finite(a_lo$order) && (A1 + A3 + a_lo$order <= 1 + 1e-12)
      if (hit_k_hi || hit_k_lo) {
        dens[i] <- Inf
        if (identical(need, "density")) next
      }
    }

    ivs <- .ordered_active_s_intervals(y_raw, law_T$lower, law_T$upper, v1, v3)
    if (!identical(need, "probability") && !is.infinite(dens[i])) {
      if (!length(ivs)) {
        dens[i] <- 0
      } else {
        d16 <- eval_2d_density(y_raw, ivs, 16L)
        d24 <- eval_2d_density(y_raw, ivs, 24L)
        if (is.finite(d16) && is.finite(d24) && abs(d24 - d16) <= 1e-5 * max(1, abs(d24))) {
          dens[i] <- d24
        } else {
          dens[i] <- eval_2d_density(y_raw, ivs, 32L)
        }
      }
    }

    if (!identical(need, "density")) {
      s_crit <- c(if (v1 < 0 && v3 > 0) 0,
                  if (is.finite(law_T$lower) && law_T$lower != 0) y_raw / law_T$lower,
                  if (is.finite(law_T$upper) && law_T$upper != 0) y_raw / law_T$upper)
      s_crit <- s_crit[is.finite(s_crit) & s_crit > v1 & s_crit < v3]
      u1_b <- c((v2 - s_crit) / (v2 - v1), (v3 - s_crit) / (v3 - v1))
      u1_b <- u1_b[is.finite(u1_b) & u1_b > 0 & u1_b < 1]
      n1 <- .beta_quad_nodes(A1, A2 + A3, extra = u1_b, lo = 0, hi = 1, n_gl = 24L)
      p_l <- p_r <- 0
      for (k in seq_along(n1$u)) {
        u1 <- n1$u[k]
        if (u1 >= 1) next
        s_hi_u <- v3 - (v3 - v1) * u1
        span_u <- (v3 - v2) * (1 - u1)
        if (!(span_u > 0)) next
        u2_b <- (s_hi_u - c(s_crit, y_raw / t_qs)) / span_u
        u2_b <- u2_b[is.finite(u2_b) & u2_b > 0 & u2_b < 1]
        n2 <- .beta_quad_nodes(A2, A3, extra = u2_b, lo = 0, hi = 1, n_gl = 24L)
        sv <- s_hi_u - span_u * n2$u
        pr <- bt_law_probability(law_T, y_raw / sv)
        pos <- sv > 0
        p_l <- p_l + n1$w[k] * sum(n2$w * ifelse(pos, pr$below, pr$above))
        p_r <- p_r + n1$w[k] * sum(n2$w * ifelse(pos, pr$above, pr$below))
      }
      tot <- p_l + p_r
      if (is.finite(tot) && tot > 0 && abs(tot - 1) <= 1e-6) {
        p_l <- p_l / tot; p_r <- p_r / tot
      }
      left[i] <- p_l; right[i] <- p_r
    }
  }
  list(density = dens, below = left, above = right, atom = numeric(n))
}

# Evaluate one atomic gate/mixture component of a random-ordered contrast at
# vector `at`. Returns list(point = logical, offset = numeric, prob = list(density, below, above, atom)).
.ordered_eval_component <- function(plan, scalar_laws, ord_laws, scalar_on, at, need = "all") {
  sc <- plan$scalar
  n_sc <- length(sc$weights)
  # 1. Reduce scalar coordinates (exact offset + continuous scalar laws).
  if (n_sc > 0L) {
    sc_red <- .reduce_linear_component(scalar_laws, sc$weights, scalar_on, sc)
    fixed_w <- if (sc_red$point) sc$weights else sc_red$fixed_w
    fixed_x <- if (sc_red$point) vapply(scalar_laws, function(l) l$parameters$location, 0) else sc_red$fixed_x
    sc_cont_laws <- if (sc_red$point) list() else sc_red$laws
    sc_cont_w <- if (sc_red$point) numeric(0) else sc_red$active
  } else {
    fixed_w <- numeric(0)
    fixed_x <- numeric(0)
    sc_cont_laws <- list()
    sc_cont_w <- numeric(0)
  }

  # 2. Collapse active ordered units per simplex group, resolving each unit by total ID.
  active_groups <- list()
  for (grp in plan$ordered_groups) {
    k_inc <- length(grp$alpha)
    c_fixed <- numeric(k_inc)
    cont_entries <- list()
    for (entry in grp$entries) {
      law <- ord_laws[[entry$unit$total]]
      if (law$distribution == "point") {
        loc <- law$parameters$location
        if (loc != 0) c_fixed <- c_fixed + loc * entry$c_vec
      } else {
        cont_entries[[length(cont_entries) + 1L]] <- list(law = law, c_vec = entry$c_vec)
      }
    }
    # Check exact cancellation of c_fixed into a constant offset.
    has_fixed_var <- FALSE
    if (any(c_fixed != 0)) {
      if (all(c_fixed == c_fixed[1L])) {
        fixed_w <- c(fixed_w, 1)
        fixed_x <- c(fixed_x, c_fixed[1L])
        c_fixed[] <- 0
      } else {
        has_fixed_var <- TRUE
      }
    }
    if (has_fixed_var || length(cont_entries)) {
      active_groups[[length(active_groups) + 1L]] <- list(
        alpha = grp$alpha,
        c_fixed = c_fixed,
        has_fixed_var = has_fixed_var,
        cont = cont_entries
      )
    }
  }

  offset <- .exact_dot_vec(fixed_w, fixed_x)
  n <- length(at)
  if (n == 0L) {
    is_point <- !length(active_groups) && !length(sc_cont_laws)
    return(list(point = is_point, offset = offset,
                prob = list(density = numeric(0), below = numeric(0),
                            above = numeric(0), atom = numeric(0))))
  }

  # Case 0: No active random-share ordered units left -> pure scalar path!
  if (!length(active_groups)) {
    if (!length(sc_cont_laws)) {
      return(list(point = TRUE, offset = offset,
                  prob = list(density = numeric(n),
                              below = as.numeric(offset < at),
                              above = as.numeric(offset > at),
                              atom = as.numeric(offset == at))))
    }
    if (length(sc_cont_laws) == 1L) {
      p <- .single_law_probability(sc_cont_laws[[1L]], unname(sc_cont_w), at, fixed_w, fixed_x)
      return(list(point = FALSE, offset = offset, prob = p))
    }
    if (length(sc_cont_laws) == 2L) {
      res <- vapply(at, function(t_i) {
        .convolve_pair(sc_cont_laws, sc_cont_w, t_i, need = need, fixed_w = fixed_w, fixed_x = fixed_x)
      }, numeric(4))
      return(list(point = FALSE, offset = offset,
                  prob = list(density = unname(res["density", ]), below = unname(res["below", ]),
                              above = unname(res["above", ]), atom = numeric(n))))
    }
    .model_stop("This combination requires a higher-dimensional prior integral.",
                "BayesTools_linear_target_unavailable")
  }

  if (length(active_groups) > 1L) {
    .model_stop("This contrast combines multiple independent random allocations.",
                "BayesTools_linear_target_unavailable")
  }
  grp <- active_groups[[1L]]
  alpha <- grp$alpha
  is_untrunc_normal <- function(l) identical(l$distribution, "normal") && l$lower == -Inf && l$upper == Inf

  # Analytically combine proportional untruncated Normal totals on the same simplex:
  # sum_k T_k (lambda_k c_0^T pi) = (sum_k lambda_k T_k) (c_0^T pi).
  if (length(grp$cont) > 1L && all(vapply(grp$cont, function(e) is_untrunc_normal(e$law), logical(1)))) {
    collapsed <- list()
    for (e in grp$cont) {
      cv <- e$c_vec
      nz <- which(cv != 0)
      if (!length(nz)) next
      merged <- FALSE
      for (ci in seq_along(collapsed)) {
        base_c <- collapsed[[ci]]$c_vec
        nz_b <- which(base_c != 0)
        if (identical(nz, nz_b)) {
          ratios <- cv[nz] / base_c[nz]
          r0 <- ratios[1L]
          if (max(abs(ratios - r0)) <= 1e-12 * max(1, abs(r0))) {
            l1 <- collapsed[[ci]]$law
            l2 <- e$law
            m_new <- l1$parameters$mean + r0 * l2$parameters$mean
            s_new <- sqrt(l1$parameters$sd^2 + (r0 * l2$parameters$sd)^2)
            collapsed[[ci]]$law <- prior("normal", list(mean = m_new, sd = s_new))
            merged <- TRUE
            break
          }
        }
      }
      if (!merged) collapsed[[length(collapsed) + 1L]] <- e
    }
    grp$cont <- collapsed
  }

  # Case 1: Pure fixed-total simplex contrast (no random T_k, no continuous scalars).
  if (!length(grp$cont) && !length(sc_cont_laws)) {
    vals <- sort(unique(grp$c_fixed))
    A <- vapply(vals, function(v) sum(alpha[grp$c_fixed == v]), numeric(1))
    if (length(vals) == 2L) {
      p <- .single_law_probability(prior("beta", list(A[2L], A[1L])), vals[2L] - vals[1L],
                                   at, c(fixed_w, 1), c(fixed_x, vals[1L]))
      return(list(point = FALSE, offset = offset, prob = p))
    }
    # Flat equally spaced fixed-total -> exact Irwin-Hall density/CDF.
    diffs <- diff(vals)
    if (all(abs(alpha - 1) <= 1e-12) && length(grp$c_fixed) == length(vals) &&
        all(abs(diffs - diffs[1L]) <= 1e-12 * max(1, abs(vals)))) {
      n_ih <- length(vals) - 1L
      h <- diffs[1L]
      x_s <- (at - offset - vals[1L]) / h
      dens <- .irwin_hall_density(x_s, n_ih) / h
      left <- .irwin_hall_cdf(x_s, n_ih)
      return(list(point = FALSE, offset = offset,
                  prob = list(density = dens, below = left, above = 1 - left, atom = numeric(n))))
    }
    .model_stop("This fixed-total contrast requires a higher-dimensional Dirichlet integral.",
                "BayesTools_linear_target_unavailable")
  }

  # Case 2: All continuous coordinates (both scalar M and ordered totals T_k) are
  # untruncated Normal (covers marginal_means(fit, parameter = "g"),
  # fixed-total + Normal intercept, and shared-allocation g + g:x!).
  sc_all_normal <- !length(sc_cont_laws) || (length(sc_cont_laws) == 1L && is_untrunc_normal(sc_cont_laws[[1L]]))
  ord_all_normal <- all(vapply(grp$cont, function(e) is_untrunc_normal(e$law), logical(1)))

  if (length(sc_cont_laws) > 0L && (!sc_all_normal || !ord_all_normal)) {
    # Non-Gaussian scalar + fixed-total random share (exact bounded-support convolution).
    if (length(sc_cont_laws) == 1L && !length(grp$cont) && grp$has_fixed_var) {
      vals <- sort(unique(grp$c_fixed))
      A_v <- vapply(vals, function(v) sum(alpha[grp$c_fixed == v]), numeric(1))
      if (length(vals) == 2L) {
        beta_law <- prior("beta", list(A_v[2L], A_v[1L]))
        res <- vapply(at, function(t_i) {
          .convolve_pair(list(sc_cont_laws[[1L]], beta_law),
                         c(unname(sc_cont_w), vals[2L] - vals[1L]), t_i, need = need,
                         fixed_w = c(fixed_w, 1), fixed_x = c(fixed_x, vals[1L]))
        }, numeric(4))
        return(list(point = FALSE, offset = offset,
                    prob = list(density = unname(res["density", ]), below = unname(res["below", ]),
                                above = unname(res["above", ]), atom = numeric(n))))
      }
      sc_w1 <- unname(sc_cont_w[1L])
      sc_l <- sc_cont_laws[[1L]]
      sc_ctx <- .law_context(sc_l)
      sc_b <- sort(sc_w1 * c(sc_l$lower, sc_l$upper))
      as_sc_lo <- if (is.finite(sc_l$lower)) .conv_end_asymp(sc_l, sc_ctx, "lower") else NULL
      as_sc_hi <- if (is.finite(sc_l$upper)) .conv_end_asymp(sc_l, sc_ctx, "upper") else NULL
      # Helper: integrate scalar law M against a density weight over s in [pa, pb],
      # power-warping any endpoint that touches a finite singular boundary of w1 * M.
      eval_sc_panel <- function(pa, pb, s_dens_fn, at_i, y_i, rule) {
        if (!(pb > pa)) return(c(0, 0, 0))
        s_in_lo <- y_i - sc_b[2L]
        s_in_hi <- y_i - sc_b[1L]
        tol_s <- 1e-12 * max(1, abs(pa), abs(pb))
        # Outside active scalar support: density is 0, below/above are constant 0/1.
        if (pb <= s_in_lo + tol_s || pa >= s_in_hi - tol_s) {
          sv <- pa + (pb - pa) * rule$x
          wt <- (pb - pa) * rule$w * s_dens_fn(sv)
          pk <- .single_law_probability(sc_l, sc_w1, at_i - sv, fixed_w, fixed_x)
          return(c(sum(wt * pk$density), sum(wt * pk$below), sum(wt * pk$above)))
        }
        # Identify endpoint singularities touching pa (from above) or pb (from below).
        as_at_s_lo <- if (sc_w1 > 0) as_sc_hi else as_sc_lo
        as_at_s_hi <- if (sc_w1 > 0) as_sc_lo else as_sc_hi
        sing_pa <- is.finite(s_in_lo) && abs(pa - s_in_lo) <= tol_s &&
          !is.null(as_at_s_lo) && is.finite(as_at_s_lo$order) && as_at_s_lo$order < 1 - 1e-12
        sing_pb <- is.finite(s_in_hi) && abs(pb - s_in_hi) <= tol_s &&
          !is.null(as_at_s_hi) && is.finite(as_at_s_hi$order) && as_at_s_hi$order < 1 - 1e-12
        if (sing_pa && sing_pb) {
          pm <- 0.5 * (pa + pb)
          return(eval_sc_panel(pa, pm, s_dens_fn, at_i, y_i, rule) +
                 eval_sc_panel(pm, pb, s_dens_fn, at_i, y_i, rule))
        }
        if (sing_pa || sing_pb) {
          sing <- if (sing_pa) as_at_s_lo else as_at_s_hi
          q_s <- sing$order
          delta <- pb - pa
          z <- rule$x
          log_ds <- log(delta) + (1 / q_s) * log(z)
          small <- log_ds < log(1e-12 * max(1, abs(pa), abs(pb)))
          ds <- ifelse(small, 0, exp(log_ds))
          sv <- if (sing_pa) pa + ds else pb - ds
          sd_s <- s_dens_fn(sv)
          # Density contribution: log_c - q*log|w1| + q*log(delta) - log(q) cancels log(z).
          dens_v <- numeric(length(z))
          below_v <- numeric(length(z))
          above_v <- numeric(length(z))
          if (any(small)) {
            dens_v[small] <- if (is.finite(sing$log_c)) {
              exp(sing$log_c - q_s * log(abs(sc_w1)) + q_s * log(delta) - log(q_s))
            } else 0
            # At s = s_in_lo: y_i - s = sc_b[2] => below = 1; at s = s_in_hi: y_i - s = sc_b[1] => above = 1.
            jac_s <- exp(log(delta) - log(q_s) + (1 / q_s - 1) * log(z[small]))
            if (sing_pa) {
              below_v[small] <- jac_s
            } else {
              above_v[small] <- jac_s
            }
          }
          if (any(!small)) {
            pk <- .single_law_probability(sc_l, sc_w1, at_i - sv[!small], fixed_w, fixed_x)
            jac_ns <- exp(log(delta) - log(q_s) + (1 / q_s - 1) * log(z[!small]))
            dens_v[!small] <- pk$density * jac_ns
            below_v[!small] <- pk$below * jac_ns
            above_v[!small] <- pk$above * jac_ns
          }
          return(c(sum(rule$w * sd_s * dens_v),
                   sum(rule$w * sd_s * below_v),
                   sum(rule$w * sd_s * above_v)))
        }
        sv <- pa + (pb - pa) * rule$x
        wt <- (pb - pa) * rule$w * s_dens_fn(sv)
        pk <- .single_law_probability(sc_l, sc_w1, at_i - sv, fixed_w, fixed_x)
        c(sum(wt * pk$density), sum(wt * pk$below), sum(wt * pk$above))
      }

      diffs <- diff(vals)
      if (all(abs(alpha - 1) <= 1e-12) && length(grp$c_fixed) == length(vals) &&
          all(abs(diffs - diffs[1L]) <= 1e-12 * max(1, abs(vals)))) {
        n_ih <- length(vals) - 1L
        h <- diffs[1L]
        s_min <- vals[1L]; s_max <- vals[length(vals)]
        knots <- vals
        rule <- .ordered_gl_rule(24L)
        ih_dens <- function(sv) .irwin_hall_density((sv - s_min) / h, n_ih) / h
        dens <- left <- right <- numeric(n)
        for (i in seq_len(n)) {
          y_i <- at[i] - offset
          s_b <- y_i - sc_b
          pts <- sort(unique(c(knots, s_b[is.finite(s_b) & s_b > s_min & s_b < s_max])))
          pts <- pts[c(TRUE, diff(pts) > 1e-14 * max(1, s_max - s_min))]
          if (pts[length(pts)] < s_max) pts[length(pts)] <- s_max
          acc <- c(0, 0, 0)
          for (p_idx in seq_len(length(pts) - 1L)) {
            acc <- acc + eval_sc_panel(pts[p_idx], pts[p_idx + 1L], ih_dens, at[i], y_i, rule)
          }
          dens[i] <- acc[1L]; left[i] <- acc[2L]; right[i] <- acc[3L]
        }
        return(list(point = FALSE, offset = offset,
                    prob = list(density = dens, below = left, above = right, atom = numeric(n))))
      }
      if (length(vals) == 3L) {
        s_min <- vals[1L]; s_max <- vals[3L]
        sn_full <- NULL
        as_at_s_lo <- if (sc_w1 > 0) as_sc_hi else as_sc_lo
        as_at_s_hi <- if (sc_w1 > 0) as_sc_lo else as_sc_hi
        q_at_s_lo <- if (!is.null(as_at_s_lo) && is.finite(as_at_s_lo$order)) as_at_s_lo$order else 1
        q_at_s_hi <- if (!is.null(as_at_s_hi) && is.finite(as_at_s_hi$order)) as_at_s_hi$order else 1
        lc_at_s_lo <- if (!is.null(as_at_s_lo)) as_at_s_lo$log_c else -Inf
        lc_at_s_hi <- if (!is.null(as_at_s_hi)) as_at_s_hi$log_c else -Inf
        log_abs_w1 <- log(abs(sc_w1))
        sing_lo_sc <- is.finite(sc_b[1L]) && q_at_s_hi < 1 - 1e-12
        sing_hi_sc <- is.finite(sc_b[2L]) && q_at_s_lo < 1 - 1e-12

        eval_3s_one <- function(vals_u, A_u, y_u, sc_b_u, sc_w1_u, q_lo_u, lc_lo_u, q_hi_u, lc_hi_u,
                                at_u, fw_u, fx_u) {
          s_in_lo <- y_u - sc_b_u[2L]
          s_in_hi <- y_u - sc_b_u[1L]
          tol_v <- 1e-12 * max(1, abs(vals_u[1L]), abs(vals_u[3L]))
          # Touching outer support boundaries (exact analytic limiting density).
          if (is.finite(s_in_hi) && s_in_hi <= vals_u[1L] + tol_v) {
            d_end <- 0
            if (!identical(need, "probability") && abs(s_in_hi - vals_u[1L]) <= tol_v) {
              ex <- A_u[2L] + A_u[3L] + q_hi_u - 1
              if (ex < -1e-12) {
                d_end <- Inf
              } else if (abs(ex) <= 1e-12 && is.finite(lc_hi_u)) {
                z2_n <- .beta_quad_nodes(A_u[2L], A_u[3L], lo = 0, hi = 1, n_gl = 32L)
                h_z <- (vals_u[3L] - vals_u[1L]) - (vals_u[3L] - vals_u[2L]) * z2_n$u
                d_end <- exp(lc_hi_u - q_hi_u * log_abs_w1 + lbeta(A_u[2L] + A_u[3L], q_hi_u) -
                             lbeta(A_u[1L], A_u[2L] + A_u[3L])) * sum(z2_n$w * h_z^(-(A_u[2L] + A_u[3L])))
              }
            }
            return(c(d_end, 0, 1))
          }
          if (is.finite(s_in_lo) && s_in_lo >= vals_u[3L] - tol_v) {
            d_end <- 0
            if (!identical(need, "probability") && abs(s_in_lo - vals_u[3L]) <= tol_v) {
              ex <- A_u[1L] + A_u[2L] + q_lo_u - 1
              if (ex < -1e-12) {
                d_end <- Inf
              } else if (abs(ex) <= 1e-12 && is.finite(lc_lo_u)) {
                z2_n <- .beta_quad_nodes(A_u[2L], A_u[1L], lo = 0, hi = 1, n_gl = 32L)
                h_z <- (vals_u[3L] - vals_u[1L]) - (vals_u[2L] - vals_u[1L]) * z2_n$u
                d_end <- exp(lc_lo_u - q_lo_u * log_abs_w1 + lbeta(A_u[1L] + A_u[2L], q_lo_u) -
                             lbeta(A_u[3L], A_u[1L] + A_u[2L])) * sum(z2_n$w * h_z^(-(A_u[1L] + A_u[2L])))
              }
            }
            return(c(d_end, 1, 0))
          }

          d21 <- vals_u[2L] - vals_u[1L]
          d32 <- vals_u[3L] - vals_u[2L]
          d31 <- vals_u[3L] - vals_u[1L]
          lb_a23 <- lbeta(A_u[2L], A_u[3L])
          vc_specs <- list()
          add_vc <- function(vc, pw, kind, sides) {
            if (is.finite(vc) && vc > 0 && vc < 1) {
              vc_specs[[length(vc_specs) + 1L]] <<- list(vc = vc, pw = pw, kind = kind, sides = sides)
            }
          }
          if (is.finite(s_in_hi)) {
            add_vc((vals_u[2L] - s_in_hi) / d21, A_u[3L] + q_hi_u, "c2_hi", "R")
            add_vc((vals_u[3L] - s_in_hi) / d31, A_u[2L] + q_hi_u, "c3_hi", c("L", "R"))
          }
          if (is.finite(s_in_lo)) {
            add_vc((vals_u[2L] - s_in_lo) / d21, A_u[3L] + q_lo_u, "c2_lo", c("L", "R"))
            add_vc((vals_u[3L] - s_in_lo) / d31, A_u[2L] + q_lo_u, "c3_lo", "L")
          }
          v1_cross <- if (length(vc_specs)) sort(unique(vapply(vc_specs, `[[`, numeric(1), "vc"))) else numeric(0)
          any_v1_sing <- length(vc_specs) > 0L && any(vapply(vc_specs, function(s) s$pw < 1 - 1e-12, logical(1)))

          p_v1_lo <- A_u[1L]
          p_v1_hi <- A_u[2L] + A_u[3L]
          dens_inf <- FALSE
          hit_v0_c2 <- is.finite(s_in_hi) && abs(s_in_hi - vals_u[2L]) <= tol_v
          hit_v0_c3 <- is.finite(s_in_hi) && abs(s_in_hi - vals_u[3L]) <= tol_v
          hit_v1_c1 <- is.finite(s_in_lo) && abs(s_in_lo - vals_u[1L]) <= tol_v
          if (hit_v0_c2) {
            ex <- A_u[1L] + A_u[3L] + q_hi_u - 1
            if (ex <= 1e-12) dens_inf <- TRUE else p_v1_lo <- min(p_v1_lo, ex)
          }
          if (hit_v0_c3) {
            ex <- A_u[1L] + A_u[2L] + q_hi_u - 1
            if (ex <= 1e-12) dens_inf <- TRUE else p_v1_lo <- min(p_v1_lo, ex)
          }
          if (hit_v1_c1) {
            ex <- A_u[2L] + A_u[3L] + q_lo_u - 1
            if (ex <= 1e-12) dens_inf <- TRUE else p_v1_hi <- min(p_v1_hi, ex)
          }

          n1_cdf <- .beta_quad_nodes(A_u[1L], A_u[2L] + A_u[3L], extra = v1_cross, lo = 0, hi = 1, n_gl = 28L)
          reweighted_v1 <- abs(p_v1_lo - A_u[1L]) > 1e-12 || abs(p_v1_hi - (A_u[2L] + A_u[3L])) > 1e-12
          acc_d_small <- 0
          if (!reweighted_v1 && !any_v1_sing) {
            n1_den <- n1_cdf
            log_rw_const <- 0
          } else if (!any_v1_sing) {
            n1_den <- .beta_quad_nodes(p_v1_lo, p_v1_hi, extra = v1_cross, lo = 0, hi = 1, n_gl = 32L)
            log_rw_const <- lbeta(p_v1_lo, p_v1_hi) - lbeta(A_u[1L], A_u[2L] + A_u[3L])
          } else {
            # Power-warp every half-panel adjacent to an interior singular crossing vc (p_c < 1).
            log_rw_const <- lbeta(p_v1_lo, p_v1_hi) - lbeta(A_u[1L], A_u[2L] + A_u[3L])
            rule_v1 <- .ordered_gl_rule(32L)
            base_k <- sort(unique(c(0, v1_cross, 1)))
            half_lo <- numeric(0); half_hi <- numeric(0)
            for (jj in seq_len(length(base_k) - 1L)) {
              a_j <- base_k[jj]; b_j <- base_k[jj + 1L]
              if (!(b_j > a_j)) next
              m_j <- 0.5 * (a_j + b_j)
              half_lo <- c(half_lo, a_j, m_j)
              half_hi <- c(half_hi, m_j, b_j)
            }
            u_l <- w_l <- lu_l <- l1_l <- list()
            find_sing_at <- function(v_pt, side_char) {
              Filter(function(sp) abs(sp$vc - v_pt) <= 1e-14 && (side_char %in% sp$sides) && sp$pw < 1 - 1e-12, vc_specs)
            }
            eval_vc_small <- function(sp, side_char, h_p, p_c, z_sm, w_sm) {
              vc <- sp$vc; p_loc <- sp$pw
              span_vc <- (1 - vc) * d32
              if (!(span_vc > 0)) return(0)
              log_bv <- stats::dbeta(vc, A_u[1L], A_u[2L] + A_u[3L], log = TRUE)
              log_f <- -Inf
              if (sp$kind == "c2_hi" && side_char == "R" && is.finite(lc_hi_u)) {
                log_f <- log_bv + lbeta(q_hi_u, A_u[3L]) - lb_a23 + lc_hi_u - q_hi_u * log_abs_w1 +
                  (p_loc - 1) * log(d21) - A_u[3L] * log(span_vc)
              } else if (sp$kind == "c3_hi" && is.finite(lc_hi_u)) {
                lb_side <- if (side_char == "R") lbeta(A_u[2L], 1 - p_loc) else lbeta(q_hi_u, 1 - p_loc)
                log_f <- log_bv + lb_side - lb_a23 + lc_hi_u - q_hi_u * log_abs_w1 +
                  (p_loc - 1) * log(d31) - A_u[2L] * log(span_vc)
              } else if (sp$kind == "c2_lo" && is.finite(lc_lo_u)) {
                lb_side <- if (side_char == "R") lbeta(q_lo_u, 1 - p_loc) else lbeta(A_u[3L], 1 - p_loc)
                log_f <- log_bv + lb_side - lb_a23 + lc_lo_u - q_lo_u * log_abs_w1 +
                  (p_loc - 1) * log(d21) - A_u[3L] * log(span_vc)
              } else if (sp$kind == "c3_lo" && side_char == "L" && is.finite(lc_lo_u)) {
                log_f <- log_bv + lbeta(q_lo_u, A_u[2L]) - lb_a23 + lc_lo_u - q_lo_u * log_abs_w1 +
                  (p_loc - 1) * log(d31) - A_u[2L] * log(span_vc)
              }
              if (!is.finite(log_f)) return(0)
              log_int <- log_f + p_loc * log(h_p) - log(p_c) + (p_loc / p_c - 1) * log(z_sm)
              sum(w_sm * exp(log_int))
            }
            for (hp in seq_along(half_lo)) {
              pa <- half_lo[hp]; pb <- half_hi[hp]
              if (!(pb > pa)) next
              sp_a <- if (pa > 0) find_sing_at(pa, "R") else list()
              sp_b <- if (pb < 1) find_sing_at(pb, "L") else list()
              if (length(sp_a)) {
                p_c <- min(vapply(sp_a, `[[`, numeric(1), "pw"))
                h_p <- pb - pa
                z <- rule_v1$x
                log_d <- log(h_p) + (1 / p_c) * log(z)
                sm <- log_d < log(1e-11 * max(1, abs(pa), h_p))
                if (any(sm) && !identical(need, "probability") && !dens_inf) {
                  for (sp in sp_a) acc_d_small <- acc_d_small + eval_vc_small(sp, "R", h_p, p_c, z[sm], rule_v1$w[sm])
                }
                if (any(!sm)) {
                  v1_ns <- pa + exp(log_d[!sm])
                  ok_ns <- v1_ns > 0 & v1_ns < 1
                  if (any(ok_ns)) {
                    v1_ns <- v1_ns[ok_ns]; z_ns <- z[!sm][ok_ns]; w_ns <- rule_v1$w[!sm][ok_ns]
                    log_dv <- log(h_p) - log(p_c) + (1 / p_c - 1) * log(z_ns)
                    u_l[[length(u_l) + 1L]] <- v1_ns
                    w_l[[length(w_l) + 1L]] <- w_ns * exp(stats::dbeta(v1_ns, p_v1_lo, p_v1_hi, log = TRUE) + log_dv)
                    lu_l[[length(lu_l) + 1L]] <- log(v1_ns)
                    l1_l[[length(l1_l) + 1L]] <- log1p(-v1_ns)
                  }
                }
              } else if (length(sp_b)) {
                p_c <- min(vapply(sp_b, `[[`, numeric(1), "pw"))
                h_p <- pb - pa
                z <- rule_v1$x
                log_d <- log(h_p) + (1 / p_c) * log(z)
                sm <- log_d < log(1e-11 * max(1, abs(pb), h_p))
                if (any(sm) && !identical(need, "probability") && !dens_inf) {
                  for (sp in sp_b) acc_d_small <- acc_d_small + eval_vc_small(sp, "L", h_p, p_c, z[sm], rule_v1$w[sm])
                }
                if (any(!sm)) {
                  v1_ns <- pb - exp(log_d[!sm])
                  ok_ns <- v1_ns > 0 & v1_ns < 1
                  if (any(ok_ns)) {
                    v1_ns <- v1_ns[ok_ns]; z_ns <- z[!sm][ok_ns]; w_ns <- rule_v1$w[!sm][ok_ns]
                    log_dv <- log(h_p) - log(p_c) + (1 / p_c - 1) * log(z_ns)
                    u_l[[length(u_l) + 1L]] <- v1_ns
                    w_l[[length(w_l) + 1L]] <- w_ns * exp(stats::dbeta(v1_ns, p_v1_lo, p_v1_hi, log = TRUE) + log_dv)
                    lu_l[[length(lu_l) + 1L]] <- log(v1_ns)
                    l1_l[[length(l1_l) + 1L]] <- log1p(-v1_ns)
                  }
                }
              } else {
                nb <- .beta_quad_nodes(p_v1_lo, p_v1_hi, lo = pa, hi = pb, n_gl = 32L)
                if (length(nb$u)) {
                  u_l[[length(u_l) + 1L]] <- nb$u
                  w_l[[length(w_l) + 1L]] <- nb$w
                  lu_l[[length(lu_l) + 1L]] <- nb$log_u
                  l1_l[[length(l1_l) + 1L]] <- nb$log_1mu
                }
              }
            }
            n1_den <- list(u = unlist(u_l, use.names = FALSE), w = unlist(w_l, use.names = FALSE),
                           log_u = unlist(lu_l, use.names = FALSE), log_1mu = unlist(l1_l, use.names = FALSE))
          }

          acc_l <- 0; acc_r <- 0; acc_d <- acc_d_small
          if (!identical(need, "density")) {
            for (k in seq_along(n1_cdf$u)) {
              v1k <- n1_cdf$u[k]
              s_lo_k <- v1k * vals_u[1L] + (1 - v1k) * vals_u[2L]
              s_hi_k <- v1k * vals_u[1L] + (1 - v1k) * vals_u[3L]
              span_k <- s_hi_k - s_lo_k
              if (!(span_k > 0)) {
                pk <- .single_law_probability(sc_l, sc_w1_u, at_u - s_lo_k, fw_u, fx_u)
                acc_l <- acc_l + n1_cdf$w[k] * pk$below
                acc_r <- acc_r + n1_cdf$w[k] * pk$above
                next
              }
              z_in_lo <- if (is.finite(s_in_hi)) min(1, max(0, (s_hi_k - s_in_hi) / span_k)) else 0
              z_in_hi <- if (is.finite(s_in_lo)) min(1, max(0, (s_hi_k - s_in_lo) / span_k)) else 1
              p_r_k <- if (z_in_lo > 0) stats::pbeta(z_in_lo, A_u[2L], A_u[3L], lower.tail = TRUE) else 0
              p_l_k <- if (z_in_hi < 1) stats::pbeta(z_in_hi, A_u[2L], A_u[3L], lower.tail = FALSE) else 0
              if (z_in_hi > z_in_lo) {
                n2 <- .beta_quad_nodes(A_u[2L], A_u[3L], lo = z_in_lo, hi = z_in_hi, n_gl = 24L)
                if (length(n2$u)) {
                  sv <- s_hi_k - span_k * n2$u
                  pk <- .single_law_probability(sc_l, sc_w1_u, at_u - sv, fw_u, fx_u)
                  p_l_k <- p_l_k + sum(n2$w * pk$below)
                  p_r_k <- p_r_k + sum(n2$w * pk$above)
                }
              }
              acc_l <- acc_l + n1_cdf$w[k] * p_l_k
              acc_r <- acc_r + n1_cdf$w[k] * p_r_k
            }
          }

          if (!identical(need, "probability")) {
            if (dens_inf) {
              acc_d <- Inf
            } else {
              lb_a23 <- lbeta(A_u[2L], A_u[3L])
              d21 <- vals_u[2L] - vals_u[1L]
              d32 <- vals_u[3L] - vals_u[2L]
              d31 <- vals_u[3L] - vals_u[1L]
              z2_v1_lim <- NULL
              for (k in seq_along(n1_den$u)) {
                v1k <- n1_den$u[k]
                lu_v1 <- n1_den$log_u[k]
                l1_v1 <- n1_den$log_1mu[k]
                om_v1 <- 1 - v1k
                if (hit_v0_c2 && v1k < 1e-11 && is.finite(lc_hi_u)) {
                  pow_v1 <- (A_u[1L] - p_v1_lo) + (A_u[3L] + q_hi_u - 1)
                  log_lim <- lbeta(q_hi_u, A_u[3L]) - lb_a23 + lc_hi_u -
                    q_hi_u * log_abs_w1 + (A_u[3L] + q_hi_u - 1) * log(d21) -
                    A_u[3L] * log(d32)
                  if (abs(pow_v1) > 1e-12) log_lim <- log_lim + pow_v1 * lu_v1
                  if (is.finite(log_lim)) acc_d <- acc_d + n1_den$w[k] * exp(log_rw_const + log_lim)
                  next
                }
                if (hit_v0_c3 && v1k < 1e-11 && A_u[2L] + q_hi_u < 1 - 1e-12 && is.finite(lc_hi_u)) {
                  pow_v1 <- (A_u[1L] - p_v1_lo) + (A_u[2L] + q_hi_u - 1)
                  log_lim <- lbeta(A_u[2L], 1 - A_u[2L] - q_hi_u) - lb_a23 + lc_hi_u -
                    q_hi_u * log_abs_w1 + (A_u[2L] + q_hi_u - 1) * log(d31) -
                    A_u[2L] * log(d32)
                  if (abs(pow_v1) > 1e-12) log_lim <- log_lim + pow_v1 * lu_v1
                  if (is.finite(log_lim)) acc_d <- acc_d + n1_den$w[k] * exp(log_rw_const + log_lim)
                  next
                }
                if (hit_v1_c1 && om_v1 < 1e-11 && q_lo_u < 1 - 1e-12 && is.finite(lc_lo_u)) {
                  if (is.null(z2_v1_lim)) {
                    z2_n <- .beta_quad_nodes(A_u[2L], A_u[3L], lo = 0, hi = 1, n_gl = 24L)
                    z2_v1_lim <- log(sum(z2_n$w * (d31 - d32 * z2_n$u)^(q_lo_u - 1)))
                  }
                  pow_om <- (A_u[2L] + A_u[3L] - p_v1_hi) + (q_lo_u - 1)
                  log_lim <- lc_lo_u - q_lo_u * log_abs_w1 + z2_v1_lim
                  if (abs(pow_om) > 1e-12) log_lim <- log_lim + pow_om * l1_v1
                  if (is.finite(log_lim)) acc_d <- acc_d + n1_den$w[k] * exp(log_rw_const + log_lim)
                  next
                }
                if (om_v1 <= 0) {
                  if (abs(A_u[2L] + A_u[3L] - p_v1_hi) <= 1e-12) {
                    p_end <- .single_law_probability(sc_l, sc_w1_u, at_u - vals_u[1L], fw_u, fx_u)$density
                    if (is.finite(p_end) && p_end > 0) acc_d <- acc_d + n1_den$w[k] * exp(log_rw_const) * p_end
                  }
                  next
                }
                rw_lo_pow <- A_u[1L] - p_v1_lo
                rw_hi_pow <- A_u[2L] + A_u[3L] - p_v1_hi
                if (v1k <= 0 && abs(rw_lo_pow) > 1e-12) next
                log_rw_k <- log_rw_const +
                  (if (abs(rw_lo_pow) > 1e-12) rw_lo_pow * lu_v1 else 0) +
                  (if (abs(rw_hi_pow) > 1e-12) rw_hi_pow * l1_v1 else 0)
                s_lo_k <- v1k * vals_u[1L] + om_v1 * vals_u[2L]
                s_hi_k <- v1k * vals_u[1L] + om_v1 * vals_u[3L]
                span_k <- om_v1 * d32
                if (!(span_k > 0)) next
                om_z_raw_lo <- if (is.finite(s_in_hi)) {
                  if (v1k > 0.5) {
                    ((s_in_hi - vals_u[1L]) - om_v1 * d21) / span_k
                  } else {
                    ((s_in_hi - vals_u[2L]) + v1k * d21) / span_k
                  }
                } else Inf
                z_raw_lo <- if (is.finite(s_in_hi)) 1 - om_z_raw_lo else -Inf
                z_raw_hi <- if (is.finite(s_in_lo)) (s_hi_k - s_in_lo) / span_k else Inf
                z_in_lo <- max(0, z_raw_lo)
                z_in_hi <- min(1, z_raw_hi)
                dz <- if (z_in_hi == 1 && is.finite(s_in_hi) && z_raw_lo > 0) {
                  om_z_raw_lo
                } else {
                  z_in_hi - z_in_lo
                }
                if (!(dz > 0)) next
                hit_b0 <- z_in_lo == 0
                hit_s0 <- is.finite(s_in_hi) && z_raw_lo >= -1e-14
                p0 <- (if (hit_b0) A_u[2L] else 1) + (if (hit_s0) q_hi_u else 1) - 1
                hit_b1 <- z_in_hi == 1
                hit_s1 <- is.finite(s_in_lo) && z_raw_hi <= 1 + 1e-14
                p1 <- (if (hit_b1) A_u[3L] else 1) + (if (hit_s1) q_lo_u else 1) - 1
                if (p0 <= 1e-12 || p1 <= 1e-12) next
                ex_t <- numeric(0)
                t_mult <- c(0.01, 0.1, 0.5, 1, 2, 10, 100)
                if (hit_b0 && !hit_s0 && is.finite(s_in_hi) && (s_in_hi - s_hi_k) > 0) {
                  c_k <- (s_in_hi - s_hi_k) / (span_k * dz)
                  if (is.finite(c_k) && c_k > 0 && c_k < 1) ex_t <- c(ex_t, c_k * t_mult)
                }
                if (!hit_b0 && hit_s0 && z_in_lo > 0) {
                  c_k <- z_in_lo / dz
                  if (is.finite(c_k) && c_k > 0 && c_k < 1) ex_t <- c(ex_t, c_k * t_mult)
                }
                if (hit_b1 && !hit_s1 && is.finite(s_in_lo) && (s_lo_k - s_in_lo) > 0) {
                  c_k <- (s_lo_k - s_in_lo) / (span_k * dz)
                  if (is.finite(c_k) && c_k > 0 && c_k < 1) ex_t <- c(ex_t, 1 - c_k * t_mult)
                }
                if (!hit_b1 && hit_s1 && (1 - z_in_hi) > 0) {
                  c_k <- (1 - z_in_hi) / dz
                  if (is.finite(c_k) && c_k > 0 && c_k < 1) ex_t <- c(ex_t, 1 - c_k * t_mult)
                }
                ex_t <- ex_t[is.finite(ex_t) & ex_t > 0 & ex_t < 1]
                nt <- .beta_quad_nodes(p0, p1, extra = ex_t, lo = 0, hi = 1, n_gl = 24L)
                tv <- nt$u
                om_t <- 1 - tv
                wt <- nt$w
                ok_t <- is.finite(tv) & is.finite(wt) & wt > 0
                if (!any(ok_t)) next
                tv <- tv[ok_t]; om_t <- om_t[ok_t]; wt <- wt[ok_t]
                ltv <- nt$log_u[ok_t]; l1tv <- nt$log_1mu[ok_t]
                om_z2 <- (1 - z_in_hi) + dz * om_t
                z2 <- if (z_in_hi == 1 && dz < 0.5) 1 - om_z2 else z_in_lo + dz * tv
                sv <- if (hit_s0 && z_in_hi == 1 && dz < 0.5) {
                  s_in_hi - span_k * dz * tv
                } else {
                  s_hi_k - span_k * z2
                }
                log_b0 <- if (hit_b0) (A_u[2L] - 1) * log(dz) else (A_u[2L] - 1) * log(z2)
                log_b1 <- if (hit_b1) (A_u[3L] - 1) * log(dz) else (A_u[3L] - 1) * log(om_z2)
                sc_end_0 <- if (sc_w1_u > 0) sc_l$lower else sc_l$upper
                sc_end_1 <- if (sc_w1_u > 0) sc_l$upper else sc_l$lower
                near_c3_hi <- hit_b0 && !hit_s0 && is.finite(sc_b_u[1L]) && (s_in_hi - s_hi_k) > 0
                near_c2_lo <- hit_b1 && !hit_s1 && is.finite(sc_b_u[2L]) && (s_lo_k - s_in_lo) > 0
                delta_s_0 <- if (near_c3_hi) {
                  (s_in_hi - s_hi_k) + span_k * z2
                } else if (hit_s0 && is.finite(sc_b_u[1L])) {
                  span_k * dz * tv
                } else NULL
                delta_s_1 <- if (near_c2_lo) {
                  (s_lo_k - s_in_lo) + span_k * om_z2
                } else if (hit_s1 && is.finite(sc_b_u[2L])) {
                  span_k * dz * om_t
                } else NULL
                x_sc <- if (!is.null(delta_s_0)) {
                  sc_end_0 + delta_s_0 / sc_w1_u
                } else if (!is.null(delta_s_1)) {
                  sc_end_1 - delta_s_1 / sc_w1_u
                } else {
                  (y_u - sv) / sc_w1_u
                }
                log_fm <- rep(-Inf, length(tv))
                sm0_c3 <- if (near_c3_hi && is.finite(sc_end_0) && is.finite(lc_hi_u)) {
                  abs(delta_s_0 / sc_w1_u) < 1e-12 * max(1, abs(sc_end_0))
                } else {
                  rep(FALSE, length(tv))
                }
                sm1_c2 <- if (near_c2_lo && is.finite(sc_end_1) && is.finite(lc_lo_u)) {
                  (abs(delta_s_1 / sc_w1_u) < 1e-12 * max(1, abs(sc_end_1))) & !sm0_c3
                } else {
                  rep(FALSE, length(tv))
                }
                sm0 <- if (hit_s0) {
                  ((tv < 1e-12) | (if (is.finite(sc_end_0) && !is.null(delta_s_0)) {
                    abs(delta_s_0 / sc_w1_u) < 1e-12 * max(1, abs(sc_end_0))
                  } else FALSE)) & !sm0_c3 & !sm1_c2
                } else {
                  rep(FALSE, length(tv))
                }
                sm1 <- if (hit_s1) {
                  ((om_t < 1e-12) | (if (is.finite(sc_end_1) && !is.null(delta_s_1)) {
                    abs(delta_s_1 / sc_w1_u) < 1e-12 * max(1, abs(sc_end_1))
                  } else FALSE)) & !sm0 & !sm0_c3 & !sm1_c2
                } else {
                  rep(FALSE, length(tv))
                }
                reg <- !sm0 & !sm1 & !sm0_c3 & !sm1_c2
                if (any(reg)) {
                  ld_r <- .law_log_density(sc_ctx, x_sc[reg]) - log_abs_w1
                  if (hit_s0) ld_r <- ld_r - (q_hi_u - 1) * ltv[reg]
                  if (hit_s1) ld_r <- ld_r - (q_lo_u - 1) * l1tv[reg]
                  log_fm[reg] <- ld_r
                }
                if (any(sm0_c3)) {
                  log_fm[sm0_c3] <- lc_hi_u - q_hi_u * log_abs_w1 +
                    (q_hi_u - 1) * log(delta_s_0[sm0_c3]) -
                    (if (hit_s1) (q_lo_u - 1) * l1tv[sm0_c3] else 0)
                }
                if (any(sm1_c2)) {
                  log_fm[sm1_c2] <- lc_lo_u - q_lo_u * log_abs_w1 +
                    (q_lo_u - 1) * log(delta_s_1[sm1_c2]) -
                    (if (hit_s0) (q_hi_u - 1) * ltv[sm1_c2] else 0)
                }
                if (any(sm0) && is.finite(lc_hi_u)) {
                  log_fm[sm0] <- lc_hi_u - q_hi_u * log_abs_w1 +
                    (q_hi_u - 1) * log(span_k * dz) -
                    (if (hit_s1) (q_lo_u - 1) * l1tv[sm0] else 0)
                }
                if (any(sm1) && is.finite(lc_lo_u)) {
                  log_fm[sm1] <- lc_lo_u - q_lo_u * log_abs_w1 +
                    (q_lo_u - 1) * log(span_k * dz) -
                    (if (hit_s0) (q_hi_u - 1) * ltv[sm1] else 0)
                }
                lt <- log_rw_k + log(dz) + lbeta(p0, p1) - lb_a23 + log_b0 + log_b1 + log_fm
                ok_l <- is.finite(lt)
                if (any(ok_l)) acc_d <- acc_d + n1_den$w[k] * sum(wt[ok_l] * exp(lt[ok_l]))
              }
            }
          }
          c(acc_d, acc_l, acc_r)
        }

        dens <- left <- right <- numeric(n)
        for (i in seq_len(n)) {
          y_i <- if (length(fixed_w)) {
            -.exact_sum_prods(c(unname(fixed_w), -1), c(unname(fixed_x), at[i]))
          } else at[i]
          tol_in <- 1e-12 * max(1, abs(y_i), abs(s_min), abs(s_max))
          inside_all <- (!is.finite(sc_b[1L]) || (if (sing_lo_sc) sc_b[1L] < y_i - s_max - tol_in else sc_b[1L] <= y_i - s_max)) &&
            (!is.finite(sc_b[2L]) || (if (sing_hi_sc) y_i - s_min < sc_b[2L] - tol_in else y_i - s_min <= sc_b[2L]))
          if (inside_all) {
            if (is.null(sn_full)) sn_full <- .ordered_simplex_nodes(grp$c_fixed, alpha, n_gl = 32L)
            p_k <- .single_law_probability(sc_l, sc_w1, at[i] - sn_full$s, fixed_w, fixed_x)
            dens[i] <- sum(sn_full$w * p_k$density)
            left[i] <- sum(sn_full$w * p_k$below)
            right[i] <- sum(sn_full$w * p_k$above)
          } else {
            s_in_lo_i <- y_i - sc_b[2L]
            tol_ref <- 1e-12 * max(1, abs(vals[1L]), abs(vals[3L]))
            if (is.finite(s_in_lo_i) && abs(s_in_lo_i - vals[2L]) <= tol_ref) {
              # Exact reflection symmetry S' = -S maps s_in_lo == vals[2] to s_in_hi' == vals'[2].
              res_r <- eval_3s_one(-rev(vals), rev(A_v), -y_i, -rev(sc_b), -sc_w1,
                                   q_at_s_hi, lc_at_s_hi, q_at_s_lo, lc_at_s_lo,
                                   -at[i], -fixed_w, fixed_x)
              dens[i] <- res_r[1L]; left[i] <- res_r[3L]; right[i] <- res_r[2L]
            } else {
              res_f <- eval_3s_one(vals, A_v, y_i, sc_b, sc_w1,
                                   q_at_s_lo, lc_at_s_lo, q_at_s_hi, lc_at_s_hi,
                                   at[i], fixed_w, fixed_x)
              dens[i] <- res_f[1L]; left[i] <- res_f[2L]; right[i] <- res_f[3L]
            }
          }
        }
        return(list(point = FALSE, offset = offset,
                    prob = list(density = dens, below = left, above = right, atom = numeric(n))))
      }
    }
    # Non-Gaussian scalar + single ordered total (optional fallback for 1D Beta/Irwin-Hall).
    if (length(sc_cont_laws) == 1L && length(grp$cont) == 1L && !grp$has_fixed_var) {
      sn <- .ordered_simplex_nodes(grp$cont[[1L]]$c_vec, alpha, n_gl = 24L)
      if (!is.null(sn) && sn$kind %in% c("beta", "irwin_hall")) {
        dens <- left <- right <- numeric(n)
        for (i in seq_len(n)) {
          vals_k <- vapply(seq_along(sn$s), function(k) {
            if (sn$s[k] == 0) {
              unlist(.single_law_probability(sc_cont_laws[[1L]], unname(sc_cont_w), at[i], fixed_w, fixed_x))
            } else {
              .convolve_pair(list(sc_cont_laws[[1L]], grp$cont[[1L]]$law),
                             c(unname(sc_cont_w), sn$s[k]), at[i], need = need,
                             fixed_w = fixed_w, fixed_x = fixed_x)
            }
          }, numeric(4))
          agg <- drop(vals_k %*% sn$w)
          dens[i] <- agg[["density"]]
          left[i] <- agg[["below"]]
          right[i] <- agg[["above"]]
        }
        return(list(point = FALSE, offset = offset,
                    prob = list(density = dens, below = left, above = right, atom = numeric(n))))
      }
    }
    .model_stop("This ordered combination requires a higher-dimensional prior integral.",
                "BayesTools_linear_target_unavailable")
  }

  # Case 2A: Pure single ordered total (no scalar M, no unproportional fixed-total),
  # arbitrary bt_law for T (Normal, t, Cauchy, Laplace, Gamma, Beta, truncated, etc.).
  if (!length(sc_cont_laws) && length(grp$cont) == 1L && !grp$has_fixed_var) {
    law_T <- grp$cont[[1L]]$law
    c_vec <- grp$cont[[1L]]$c_vec
    vals <- sort(unique(c_vec))
    A <- vapply(vals, function(v) sum(alpha[c_vec == v]), numeric(1))
    if (!identical(need, "probability")) {
      t_lo <- law_T$lower; t_hi <- law_T$upper
      t_qs <- bt_quantile(law_T, c(0.1, 0.5, 0.9))
      t_sc <- max(c(0, abs(t_qs[is.finite(t_qs)]), if (is.finite(t_lo)) abs(t_lo) else 0,
                    if (is.finite(t_hi)) abs(t_hi) else 0))
      v_sc <- max(abs(vals))
      y_sc <- if (t_sc > 0 && v_sc > 0) v_sc * t_sc else max(1, v_sc)
      fw_u <- unname(fixed_w); fx_u <- unname(fixed_x)
      lap_loc <- if (identical(law_T$distribution, "laplace")) law_T$parameters$location else NA_real_
      lap_in <- is.finite(lap_loc) && lap_loc > t_lo && lap_loc < t_hi
      t_ends <- unique(c(
        if (is.finite(t_lo) && t_lo != 0) t_lo,
        if (is.finite(t_hi) && t_hi != 0) t_hi,
        if (lap_in && lap_loc != 0) lap_loc
      ))
      zero_in_t <- (t_lo <= 0 && t_hi >= 0)
      zero_in_w <- (min(vals) <= 0 && max(vals) >= 0)
      has_zero_crit <- (t_lo == 0) || (t_hi == 0) || any(vals == 0) ||
        (zero_in_t && zero_in_w) ||
        (lap_in && lap_loc == 0)
      for (t_i in at) {
        if (!is.finite(t_i)) next
        if (has_zero_crit) {
          y_raw <- if (length(fw_u)) -.exact_sum_prods(c(fw_u, -1), c(fx_u, t_i)) else t_i
          if (y_raw != 0 && abs(y_raw) <= 1e-12 * y_sc) {
            .model_stop(
              "The requested ordered-contrast ordinate lies within floating-point rounding of a support boundary or interior knot. Evaluate the exact boundary or a distinct interior point.",
              "BayesTools_linear_target_unavailable"
            )
          }
        }
        for (te in t_ends) {
          for (vv in vals) {
            if (vv == 0) next
            d_kp <- abs(if (length(fw_u)) {
              .exact_sum_prods(c(fw_u, vv, -1), c(fx_u, te, t_i))
            } else {
              .exact_sum_prods(c(vv, -1), c(te, t_i))
            })
            if (d_kp > 0 && d_kp <= 1e-12 * max(abs(te * vv), y_sc)) {
              .model_stop(
                "The requested ordered-contrast ordinate lies within floating-point rounding of a support boundary or interior knot. Evaluate the exact boundary or a distinct interior point.",
                "BayesTools_linear_target_unavailable"
              )
            }
          }
        }
      }
    }
    t_lo_2a <- law_T$lower; t_hi_2a <- law_T$upper
    t_near_2a <- if (t_lo_2a > 0) t_lo_2a else if (t_hi_2a < 0) -t_hi_2a else 0
    diffs <- diff(vals)
    is_ih_2a <- length(vals) > 2L && all(abs(alpha - 1) <= 1e-12) &&
      length(c_vec) == length(vals) &&
      all(abs(diffs - diffs[1L]) <= 1e-12 * max(1, abs(vals)))
    if (t_near_2a > 0 && min(vals) < 0 && max(vals) > 0 && !any(vals == 0) &&
        (length(vals) == 2L || is_ih_2a || length(vals) == 3L)) {
      fw_u2 <- unname(fixed_w); fx_u2 <- unname(fixed_x)
      y_raw_2a <- vapply(at, function(ti) {
        if (!is.finite(ti)) return(NA_real_)
        if (length(fw_u2)) -.exact_sum_prods(c(fw_u2, -1), c(fx_u2, ti)) else ti
      }, numeric(1))
      smooth_lim <- 0.9 * t_near_2a * min(abs(vals))
      sm_idx <- which(is.finite(y_raw_2a) & abs(y_raw_2a) < smooth_lim)
      if (length(sm_idx)) {
        p_sm <- .ordered_smooth_t_prob(law_T, vals, A, c_vec, alpha, at[sm_idx],
                                       fixed_w, fixed_x, need)
        if (!is.null(p_sm)) {
          if (length(sm_idx) == length(at)) {
            return(list(point = FALSE, offset = offset, prob = p_sm))
          }
          rest_idx <- setdiff(seq_along(at), sm_idx)
          p_rest <- if (length(vals) == 2L) {
            .ordered_affine_beta_prob(law_T, vals[1L], vals[2L] - vals[1L], A[2L], A[1L],
                                      at[rest_idx], fixed_w, fixed_x, need)
          } else if (is_ih_2a) {
            .ordered_irwin_hall_product_prob(law_T, vals[1L], diffs[1L], length(vals) - 1L,
                                             at[rest_idx], fixed_w, fixed_x, need)
          } else {
            .ordered_dirichlet3_product_prob(law_T, vals, A, at[rest_idx], fixed_w, fixed_x, need)
          }
          n_at <- length(at)
          p_out <- list(density = numeric(n_at), below = numeric(n_at),
                        above = numeric(n_at), atom = numeric(n_at))
          for (nm in c("density", "below", "above", "atom")) {
            p_out[[nm]][sm_idx] <- p_sm[[nm]]
            p_out[[nm]][rest_idx] <- p_rest[[nm]]
          }
          return(list(point = FALSE, offset = offset, prob = p_out))
        }
      }
    }
    if (length(vals) == 2L) {
      if (vals[1L] == 0) {
        p <- .ordered_scaled_beta_prob(law_T, vals[2L], A[2L], A[1L], at, fixed_w, fixed_x, need)
        return(list(point = FALSE, offset = offset, prob = p))
      }
      if (vals[2L] == 0) {
        p <- .ordered_scaled_beta_prob(law_T, vals[1L], A[1L], A[2L], at, fixed_w, fixed_x, need)
        return(list(point = FALSE, offset = offset, prob = p))
      }
      p <- .ordered_affine_beta_prob(law_T, vals[1L], vals[2L] - vals[1L], A[2L], A[1L], at, fixed_w, fixed_x, need)
      return(list(point = FALSE, offset = offset, prob = p))
    }
    if (is_ih_2a) {
      p <- .ordered_irwin_hall_product_prob(law_T, vals[1L], diffs[1L], length(vals) - 1L,
                                            at, fixed_w, fixed_x, need)
      return(list(point = FALSE, offset = offset, prob = p))
    }
    if (length(vals) == 3L) {
      p <- .ordered_dirichlet3_product_prob(law_T, vals, A, at, fixed_w, fixed_x, need)
      return(list(point = FALSE, offset = offset, prob = p))
    }
    .model_stop("This ordered contrast requires a higher-dimensional prior integral.",
                "BayesTools_linear_target_unavailable")
  }

  # Case 2B: All continuous components are untruncated Normal (with M and/or multiple
  # shared-simplex Normal totals and/or c_fixed). Conditional on the simplex vector w,
  # L | w ~ Normal(m(w), v(w))!
  if (sc_all_normal && ord_all_normal) {
    m0 <- offset
    v0 <- 0
    if (length(sc_cont_laws) == 1L) {
      w_m <- unname(sc_cont_w[1L])
      m0 <- m0 + w_m * sc_cont_laws[[1L]]$parameters$mean
      v0 <- (w_m * sc_cont_laws[[1L]]$parameters$sd)^2
    }
    # Build joint weight matrix across increments (rows = increments, cols = fixed + totals).
    C_mat <- do.call(cbind, c(
      if (grp$has_fixed_var) list(grp$c_fixed),
      lapply(grp$cont, `[[`, "c_vec")
    ))
    keys <- apply(C_mat, 1L, function(r) paste(sprintf("%.17g", r), collapse = "|"))
    ukeys <- unique(keys)
    m_dist <- length(ukeys)
    A_grp <- vapply(ukeys, function(k) sum(alpha[keys == k]), numeric(1))
    C_rep <- C_mat[match(ukeys, keys), , drop = FALSE]

    # Single-column simplex (either fixed-total + Normal scalar or single Normal total + optional Normal scalar):
    if (ncol(C_mat) == 1L && (v0 > 0 || !grp$has_fixed_var)) {
      c_col <- C_mat[, 1L]
      m_t <- if (grp$has_fixed_var) 1 else grp$cont[[1L]]$law$parameters$mean
      s_t <- if (grp$has_fixed_var) 0 else grp$cont[[1L]]$law$parameters$sd
      # Evaluation-aware knots in s-space covering BOTH mean crossings (m0 + m_t*s == t_i)
      # and variance minima (s == 0 when s_t > 0, with geometric doubling from sqrt(v0)/s_t).
      gauss_s_knots <- function(t_i, s_lo_b, s_hi_b) {
        span_b <- max(1e-12, s_hi_b - s_lo_b)
        ks <- numeric(0)
        add_doubling <- function(center, w_loc) {
          if (!is.finite(center) || !is.finite(w_loc) || !(w_loc > 0)) return()
          w_use <- max(w_loc, 1e-12 * span_b)
          ks <<- c(ks, center, center + w_use * c(-0.5, -0.25, 0.25, 0.5))
          k_max <- as.integer(ceiling(log2(max(1, span_b / w_use)))) + 1L
          if (k_max > 0L) {
            offs <- w_use * 2^seq.int(0L, min(k_max, 45L))
            ks <<- c(ks, center - offs, center + offs)
          }
        }
        if (s_t > 0) {
          w_v <- if (v0 > 0) sqrt(v0) / s_t else 1e-6 * span_b
          if (0 >= s_lo_b - 10 * w_v && 0 <= s_hi_b + 10 * w_v) add_doubling(0, w_v)
        }
        if (abs(m_t) > 0) {
          s_m <- (t_i - m0) / m_t
          sd_m <- sqrt(v0 + (s_m * s_t)^2)
          w_m <- sd_m / abs(m_t)
          if (s_m >= s_lo_b - 12 * w_m && s_m <= s_hi_b + 12 * w_m) add_doubling(s_m, w_m)
        }
        ks <- sort(unique(ks[is.finite(ks) & ks > s_lo_b & ks < s_hi_b]))
        ks
      }
      vals_g <- sort(unique(c_col))
      A_g <- vapply(vals_g, function(v) sum(alpha[c_col == v]), numeric(1))
      n_at <- length(at)
      dens_g <- left_g <- right_g <- numeric(n_at)
      if (length(vals_g) == 2L) {
        c0 <- vals_g[1L]; c1 <- vals_g[2L]; sp_g <- c1 - c0
        A_u <- A_g[2L]; B_u <- A_g[1L]
        is_unif <- abs(A_u - 1) <= 1e-12 && abs(B_u - 1) <= 1e-12
        for (i in seq_len(n_at)) {
          t_i <- at[i]
          if (!is.finite(t_i)) {
            left_g[i] <- as.numeric(t_i > 0); right_g[i] <- 1 - left_g[i]; next
          }
          if (grp$has_fixed_var && v0 > 0 && is_unif) {
            sig_m <- sqrt(v0)
            z0 <- (t_i - m0 - c0) / sig_m
            z1 <- (t_i - m0 - c1) / sig_m
            if (!identical(need, "probability")) {
              dens_g[i] <- (if (z0 > 0 && z1 > 0) {
                stats::pnorm(-z1) - stats::pnorm(-z0)
              } else {
                stats::pnorm(z0) - stats::pnorm(z1)
              }) / sp_g
            }
            if (!identical(need, "density")) {
              g_cdf <- function(z) z * stats::pnorm(z) + stats::dnorm(z)
              g_sf <- function(z) (-z) * stats::pnorm(-z) + stats::dnorm(z)
              if (z0 + z1 <= 0) {
                pl <- max(0, min(1, (g_cdf(z0) - g_cdf(z1)) * sig_m / sp_g))
                pr <- 1 - pl
              } else {
                pr <- max(0, min(1, (g_sf(z1) - g_sf(z0)) * sig_m / sp_g))
                pl <- 1 - pr
              }
              left_g[i] <- pl; right_g[i] <- pr
            }
          } else {
            if (s_t == 0 && v0 > 0) {
              sig_u <- sqrt(v0) / sp_g
              u_c <- (t_i - m0 - c0) / sp_g
              u_lo <- max(0, u_c - 10 * sig_u)
              u_hi <- min(1, u_c + 10 * sig_u)
            } else {
              u_lo <- 0; u_hi <- 1
            }
            if (u_hi > u_lo) {
              ex_s <- gauss_s_knots(t_i, c0 + sp_g * u_lo, c0 + sp_g * u_hi)
              ex_u <- (ex_s - c0) / sp_g
              ex_u <- ex_u[is.finite(ex_u) & ex_u > u_lo & ex_u < u_hi]
              nu <- .beta_quad_nodes(A_u, B_u, extra = ex_u, lo = u_lo, hi = u_hi, n_gl = 32L)
              sv <- c0 + sp_g * nu$u
              mu_v <- m0 + sv * m_t
              sd_v <- sqrt(v0 + (sv * s_t)^2)
              if (!identical(need, "probability")) {
                dens_g[i] <- sum(nu$w * stats::dnorm(t_i, mu_v, sd_v))
              }
              if (!identical(need, "density")) {
                pl <- (if (u_lo > 0) stats::pbeta(u_lo, A_u, B_u, lower.tail = TRUE) else 0) +
                  sum(nu$w * stats::pnorm(t_i, mu_v, sd_v, lower.tail = TRUE))
                pr <- (if (u_hi < 1) stats::pbeta(u_hi, A_u, B_u, lower.tail = FALSE) else 0) +
                  sum(nu$w * stats::pnorm(t_i, mu_v, sd_v, lower.tail = FALSE))
                left_g[i] <- pl; right_g[i] <- pr
              }
            } else {
              dens_g[i] <- 0
              left_g[i] <- as.numeric((t_i - m0 - c0) / sp_g >= 1)
              right_g[i] <- 1 - left_g[i]
            }
          }
        }
        return(list(point = FALSE, offset = offset,
                    prob = list(density = dens_g, below = left_g, above = right_g, atom = numeric(n_at))))
      }
      diffs_g <- diff(vals_g)
      if (all(abs(alpha - 1) <= 1e-12) && length(c_col) == length(vals_g) &&
          all(abs(diffs_g - diffs_g[1L]) <= 1e-12 * max(1, abs(vals_g)))) {
        n_ih <- length(vals_g) - 1L; h_g <- diffs_g[1L]
        s_min_g <- vals_g[1L]; s_max_g <- vals_g[length(vals_g)]
        rule_g <- .ordered_gl_rule(24L)
        for (i in seq_len(n_at)) {
          t_i <- at[i]
          if (!is.finite(t_i)) {
            left_g[i] <- as.numeric(t_i > 0); right_g[i] <- 1 - left_g[i]; next
          }
          if (s_t == 0 && v0 > 0) {
            sig_m <- sqrt(v0); s_c <- t_i - m0
            s_lo <- max(s_min_g, s_c - 10 * sig_m)
            s_hi <- min(s_max_g, s_c + 10 * sig_m)
          } else {
            s_lo <- s_min_g; s_hi <- s_max_g
          }
          if (s_hi > s_lo) {
            ex_s <- gauss_s_knots(t_i, s_lo, s_hi)
            pts <- sort(unique(c(s_lo, s_hi, vals_g[vals_g > s_lo & vals_g < s_hi], ex_s)))
            pts <- pts[c(TRUE, diff(pts) > 1e-14 * pmax(abs(pts[-1L]), s_hi - s_lo, .Machine$double.xmin))]
            if (pts[length(pts)] < s_hi) pts[length(pts)] <- s_hi
            ad <- 0; al <- if (s_lo > s_min_g) .irwin_hall_cdf((s_lo - s_min_g) / h_g, n_ih) else 0
            ar <- if (s_hi < s_max_g) 1 - .irwin_hall_cdf((s_hi - s_min_g) / h_g, n_ih) else 0
            for (p in seq_len(length(pts) - 1L)) {
              pa <- pts[p]; pb <- pts[p + 1L]
              sv <- pa + (pb - pa) * rule_g$x
              wt <- (pb - pa) * rule_g$w * (.irwin_hall_density((sv - s_min_g) / h_g, n_ih) / h_g)
              mu_v <- m0 + sv * m_t
              sd_v <- sqrt(v0 + (sv * s_t)^2)
              if (!identical(need, "probability")) ad <- ad + sum(wt * stats::dnorm(t_i, mu_v, sd_v))
              if (!identical(need, "density")) {
                al <- al + sum(wt * stats::pnorm(t_i, mu_v, sd_v, lower.tail = TRUE))
                ar <- ar + sum(wt * stats::pnorm(t_i, mu_v, sd_v, lower.tail = FALSE))
              }
            }
            dens_g[i] <- ad; left_g[i] <- al; right_g[i] <- ar
          } else {
            left_g[i] <- as.numeric((t_i - m0) >= s_max_g); right_g[i] <- 1 - left_g[i]
          }
        }
        return(list(point = FALSE, offset = offset,
                    prob = list(density = dens_g, below = left_g, above = right_g, atom = numeric(n_at))))
      }
      if (length(vals_g) == 3L) {
        for (i in seq_len(n_at)) {
          t_i <- at[i]
          if (!is.finite(t_i)) {
            left_g[i] <- as.numeric(t_i > 0); right_g[i] <- 1 - left_g[i]; next
          }
          s_cr <- gauss_s_knots(t_i, vals_g[1L], vals_g[3L])
          if (s_t == 0 && v0 > 0) {
            sig_m <- sqrt(v0); s_c <- t_i - m0
            s_w_lo <- s_c - 10 * sig_m; s_w_hi <- s_c + 10 * sig_m
            s_cr <- sort(unique(c(s_cr, s_w_lo, s_w_hi)))
          } else {
            s_w_lo <- vals_g[1L]; s_w_hi <- vals_g[3L]
          }
          v1_ex <- c((vals_g[2L] - s_cr) / (vals_g[2L] - vals_g[1L]),
                     (vals_g[3L] - s_cr) / (vals_g[3L] - vals_g[1L]))
          v1_ex <- v1_ex[is.finite(v1_ex) & v1_ex > 0 & v1_ex < 1]
          n1 <- .beta_quad_nodes(A_g[1L], A_g[2L] + A_g[3L], extra = v1_ex, lo = 0, hi = 1, n_gl = 24L)
          ad <- al <- ar <- 0
          for (k in seq_along(n1$u)) {
            v1k <- n1$u[k]
            s_lo_k <- v1k * vals_g[1L] + (1 - v1k) * vals_g[2L]
            s_hi_k <- v1k * vals_g[1L] + (1 - v1k) * vals_g[3L]
            sp_k <- s_hi_k - s_lo_k
            if (!(sp_k > 0)) {
              mu_s <- m0 + s_lo_k * m_t; sd_s <- sqrt(v0 + (s_lo_k * s_t)^2)
              ad <- ad + n1$w[k] * stats::dnorm(t_i, mu_s, sd_s)
              al <- al + n1$w[k] * stats::pnorm(t_i, mu_s, sd_s, lower.tail = TRUE)
              ar <- ar + n1$w[k] * stats::pnorm(t_i, mu_s, sd_s, lower.tail = FALSE)
              next
            }
            z_lo <- if (s_t == 0 && v0 > 0) max(0, (s_hi_k - s_w_hi) / sp_k) else 0
            z_hi <- if (s_t == 0 && v0 > 0) min(1, (s_hi_k - s_w_lo) / sp_k) else 1
            if (z_lo > 0) ar <- ar + n1$w[k] * stats::pbeta(z_lo, A_g[2L], A_g[3L], lower.tail = TRUE)
            if (z_hi < 1) al <- al + n1$w[k] * stats::pbeta(z_hi, A_g[2L], A_g[3L], lower.tail = FALSE)
            if (z_hi > z_lo) {
              z_ex <- (s_hi_k - s_cr) / sp_k
              z_ex <- z_ex[is.finite(z_ex) & z_ex > z_lo & z_ex < z_hi]
              n2 <- .beta_quad_nodes(A_g[2L], A_g[3L], extra = z_ex, lo = z_lo, hi = z_hi, n_gl = 24L)
              if (length(n2$u)) {
                sv <- s_hi_k - sp_k * n2$u
                mu_v <- m0 + sv * m_t
                sd_v <- sqrt(v0 + (sv * s_t)^2)
                if (!identical(need, "probability")) ad <- ad + n1$w[k] * sum(n2$w * stats::dnorm(t_i, mu_v, sd_v))
                if (!identical(need, "density")) {
                  al <- al + n1$w[k] * sum(n2$w * stats::pnorm(t_i, mu_v, sd_v, lower.tail = TRUE))
                  ar <- ar + n1$w[k] * sum(n2$w * stats::pnorm(t_i, mu_v, sd_v, lower.tail = FALSE))
                }
              }
            }
          }
          dens_g[i] <- ad; left_g[i] <- al; right_g[i] <- ar
        }
        return(list(point = FALSE, offset = offset,
                    prob = list(density = dens_g, below = left_g, above = right_g, atom = numeric(n_at))))
      }
      sn <- .ordered_simplex_nodes(c_col, alpha, n_gl = 32L)
      if (!is.null(sn)) {
        mu_k <- m0 + sn$s * m_t
        sd_k <- sqrt(v0 + (sn$s * s_t)^2)
        return(list(point = FALSE, offset = offset,
                    prob = .ordered_normal_mixture_prob(mu_k, sd_k, sn$w, at, need)))
      }
    }

    # Check shared zero-variance rows when v0 == 0 && !grp$has_fixed_var:
    # if row(s) of C_rep are identically 0, factor out U = sum_{j in P} pi_j ~ Beta(A_P, B_Z)
    # so Y = U * Y_tilde(pi_P) gives exact endpoint asymptotics and power-warped quadrature.
    if (v0 == 0 && !grp$has_fixed_var) {
      zero_rows <- apply(C_rep, 1L, function(r) all(r == 0))
      if (any(zero_rows)) {
        P_idx <- which(!zero_rows)
        A_P <- sum(A_grp[P_idx])
        B_Z <- sum(A_grp[zero_rows])
        C_P <- C_rep[P_idx, , drop = FALSE]
        A_P_vec <- A_grp[P_idx]
        if (length(P_idx) == 1L) {
          # All active weights sit on one simplex aggregate -> single Normal * Beta(A_P, B_Z)!
          m_comb <- sum(vapply(seq_along(grp$cont), function(k) C_P[1L, k] * grp$cont[[k]]$law$parameters$mean, 0))
          s_comb <- sqrt(sum(vapply(seq_along(grp$cont), function(k) (C_P[1L, k] * grp$cont[[k]]$law$parameters$sd)^2, 0)))
          law_comb <- prior("normal", list(mean = m_comb, sd = s_comb))
          p <- .ordered_scaled_beta_prob(law_comb, 1, A_P, B_Z, at, fixed_w, fixed_x, need)
          return(list(point = FALSE, offset = offset, prob = p))
        }
        if (length(P_idx) == 2L) {
          n_pt <- .beta_quad_nodes(A_P_vec[2L], A_P_vec[1L], lo = 0, hi = 1, n_gl = 32L)
          W_P <- cbind(1 - n_pt$u, n_pt$u)
          w_P <- n_pt$w
          S_P <- W_P %*% C_P
          mu_P <- numeric(nrow(S_P))
          var_P <- numeric(nrow(S_P))
          for (k in seq_along(grp$cont)) {
            mu_P <- mu_P + S_P[, k] * grp$cont[[k]]$law$parameters$mean
            var_P <- var_P + (S_P[, k] * grp$cont[[k]]$law$parameters$sd)^2
          }
          sd_P <- sqrt(var_P)
          # Verify Y_tilde variance stays strictly bounded away from 0 across the reduced simplex.
          v_verts <- vapply(seq_len(nrow(C_P)), function(r) {
            sum(vapply(seq_along(grp$cont), function(k) (C_P[r, k] * grp$cont[[k]]$law$parameters$sd)^2, 0))
          }, 0)
          if (min(var_P) <= 1e-18 || min(v_verts) <= 1e-18) {
            .model_stop("This shared-allocation contrast hits a zero-variance boundary.",
                        "BayesTools_linear_target_unavailable")
          }
          n_at <- length(at)
          dens <- left <- right <- numeric(n_at)
          for (i in seq_len(n_at)) {
            y_raw <- if (length(fixed_w)) -.exact_sum_prods(c(unname(fixed_w), -1), c(unname(fixed_x), at[i])) else at[i]
            if (y_raw == 0) {
              if (!identical(need, "probability")) {
                if (A_P <= 1 + 1e-12) {
                  dens[i] <- Inf
                } else {
                  f_yt0 <- sum(w_P * stats::dnorm(0, mu_P, sd_P))
                  dens[i] <- ((A_P + B_Z - 1) / (A_P - 1)) * f_yt0
                }
              }
              if (!identical(need, "density")) {
                left[i] <- sum(w_P * stats::pnorm(0, mu_P, sd_P, lower.tail = TRUE))
                right[i] <- sum(w_P * stats::pnorm(0, mu_P, sd_P, lower.tail = FALSE))
              }
            } else {
              sd_ref <- stats::median(sd_P)
              extra_u <- abs(y_raw) / (sd_ref * c(0.25, 1, 2, 4))
              extra_u <- extra_u[is.finite(extra_u) & extra_u > 0 & extra_u < 1]
              n_u <- .beta_quad_nodes(A_P, B_Z, extra = extra_u, lo = 0, hi = 1, n_gl = 32L)
              acc_d <- acc_l <- acc_r <- 0
              for (iu in seq_along(n_u$u)) {
                u_val <- n_u$u[iu]
                wu <- n_u$w[iu]
                if (!identical(need, "probability")) {
                  acc_d <- acc_d + wu * sum(w_P * stats::dnorm(y_raw, u_val * mu_P, u_val * sd_P))
                }
                if (!identical(need, "density")) {
                  acc_l <- acc_l + wu * sum(w_P * stats::pnorm(y_raw, u_val * mu_P, u_val * sd_P, lower.tail = TRUE))
                  acc_r <- acc_r + wu * sum(w_P * stats::pnorm(y_raw, u_val * mu_P, u_val * sd_P, lower.tail = FALSE))
                }
              }
              dens[i] <- acc_d; left[i] <- acc_l; right[i] <- acc_r
            }
          }
          return(list(point = FALSE, offset = offset,
                      prob = list(density = dens, below = left, above = right, atom = numeric(n_at))))
        }
        .model_stop("This shared-allocation contrast requires a higher-dimensional prior integral.",
                    "BayesTools_linear_target_unavailable")
      }
    }

    if (m_dist == 2L) {
      # Exact 1D Beta U ~ Beta(A_grp[2], A_grp[1]), V1 = 1 - U, V2 = U.
      nodes <- .beta_quad_nodes(A_grp[2L], A_grp[1L], lo = 0, hi = 1, n_gl = 32L)
      W_eval <- cbind(1 - nodes$u, nodes$u)
      w_quad <- nodes$w
    } else if (m_dist == 3L) {
      n1 <- .beta_quad_nodes(A_grp[1L], A_grp[2L] + A_grp[3L], lo = 0, hi = 1, n_gl = 24L)
      n2 <- .beta_quad_nodes(A_grp[2L], A_grp[3L], lo = 0, hi = 1, n_gl = 24L)
      v1 <- rep(n1$u, each = length(n2$u))
      v2 <- (1 - v1) * rep(n2$u, times = length(n1$u))
      W_eval <- cbind(v1, v2, 1 - v1 - v2)
      w_quad <- rep(n1$w, each = length(n2$w)) * rep(n2$w, times = length(n1$w))
    } else {
      .model_stop("This shared-allocation contrast requires a higher-dimensional prior integral.",
                  "BayesTools_linear_target_unavailable")
    }
    S_mat <- W_eval %*% C_rep
    col_i <- 1L
    mu_k <- rep(m0, nrow(S_mat))
    var_k <- rep(v0, nrow(S_mat))
    if (grp$has_fixed_var) {
      mu_k <- mu_k + S_mat[, col_i]
      col_i <- col_i + 1L
    }
    for (e in grp$cont) {
      mu_k <- mu_k + S_mat[, col_i] * e$law$parameters$mean
      var_k <- var_k + (S_mat[, col_i] * e$law$parameters$sd)^2
      col_i <- col_i + 1L
    }
    # Check vertices, edges, and interior of the simplex for zero-variance degeneracy when v0 == 0.
    if (v0 == 0) {
      c_cont <- if (grp$has_fixed_var) C_rep[, -1L, drop = FALSE] else C_rep
      sds <- vapply(grp$cont, function(e) e$law$parameters$sd, numeric(1))
      M <- sweep(c_cont, 2L, sds, "*")
      nr <- nrow(M)
      row_norms <- rowSums(M^2)
      scale_sq <- max(1, row_norms)
      hits_zero <- any(var_k <= 1e-18) || any(row_norms <= 1e-16 * scale_sq)
      if (!hits_zero && nr >= 2L) {
        for (a_i in seq_len(nr - 1L)) {
          for (b_i in seq.int(a_i + 1L, nr)) {
            d_ab <- M[b_i, ] - M[a_i, ]
            denom <- sum(d_ab^2)
            if (denom > 0) {
              t_star <- -sum(M[a_i, ] * d_ab) / denom
              if (t_star >= 0 && t_star <= 1) {
                if (sum((M[a_i, ] + t_star * d_ab)^2) <= 1e-16 * scale_sq) {
                  hits_zero <- TRUE; break
                }
              }
            }
          }
          if (hits_zero) break
        }
      }
      if (!hits_zero && nr == 3L) {
        G_tri <- rbind(M[1L, ] - M[3L, ], M[2L, ] - M[3L, ])
        A_tri <- tcrossprod(G_tri)
        if (abs(det(A_tri)) > 1e-18 * scale_sq^2) {
          rhs <- -drop(G_tri %*% M[3L, ])
          w12 <- solve(A_tri, rhs)
          w_tri <- c(w12, 1 - sum(w12))
          if (all(w_tri >= -1e-12) && sum((drop(w_tri %*% M))^2) <= 1e-16 * scale_sq) {
            hits_zero <- TRUE
          }
        }
      }
      if (hits_zero) {
        .model_stop("This shared-allocation contrast hits a zero-variance boundary.",
                    "BayesTools_linear_target_unavailable")
      }
    }
    p <- .ordered_normal_mixture_prob(mu_k, sqrt(var_k), w_quad, at, need)
    return(list(point = FALSE, offset = offset, prob = p))
  }

  .model_stop("This ordered contrast requires a higher-dimensional prior integral.",
              "BayesTools_linear_target_unavailable")
}

.ordered_linear_probability <- function(model, states, plan, at, need = "all") {
  n_sc <- length(plan$scalar$weights)
  ids <- plan$ids
  ord_ids <- ids[seq.int(n_sc + 1L, length(ids))]
  component <- function(j) {
    on <- states$open[j, plan$groups[ids]]
    laws <- lapply(seq_along(ids), function(k) {
      if (on[k]) plan$priors[[ids[k]]] else plan$nulls[[ids[k]]]
    })
    sc_on <- if (n_sc > 0L) on[seq_len(n_sc)] else logical(0)
    eval_case <- function(case_laws) {
      sc_laws <- if (n_sc > 0L) case_laws[seq_len(n_sc)] else list()
      ord_laws <- setNames(case_laws[seq.int(n_sc + 1L, length(case_laws))], ord_ids)
      res <- .ordered_eval_component(plan, sc_laws, ord_laws, sc_on, at, need = need)$prob
      rbind(density = res$density, below = res$below, above = res$above, atom = res$atom)
    }
    Reduce(`+`, lapply(bt_components(laws), function(case) case$probability * eval_case(case$laws)))
  }
  out <- matrix(0, 4L, length(at), dimnames = list(c("density", "below", "above", "atom"), NULL))
  for (j in seq_len(nrow(states$open))) {
    out <- out + states$probability[j] * component(j)
  }
  if (length(at) == 1L) {
    as.list(out[, 1L])
  } else {
    list(density = unname(out["density", ]), below = unname(out["below", ]),
         above = unname(out["above", ]), atom = unname(out["atom", ]))
  }
}

.ordered_linear_partition <- function(model, states, plan, thresholds, separate_atoms = FALSE,
                                      eval_weights = NULL) {
  m <- length(thresholds)
  n_sc <- length(plan$scalar$weights)
  ids <- plan$ids
  ord_ids <- ids[seq.int(n_sc + 1L, length(ids))]
  mass <- numeric(2L * m + 1L)
  atoms <- list()
  leaf_plans <- if (!is.null(eval_weights)) {
    lapply(eval_weights, function(ew) {
      lp <- .linear_projection_plan(model, ew)
      if (!is.null(lp)) list(ordered = TRUE, plan = lp) else list(ordered = FALSE, chart = bt_linear_coordinates(model, ew))
    })
  }
  resolve_scalar_det <- function(cid, groups, priors, nulls, open_row, locs) {
    if (cid %in% names(locs)) return(locs[[cid]])
    g_id <- groups[[cid]]
    loc_c <- if (g_id %in% names(open_row)) {
      .deterministic_law_location(if (open_row[[g_id]]) priors[[cid]] else nulls[[cid]])
    } else if (!(g_id %in% names(model$gates))) {
      .deterministic_law_location(priors[[cid]])
    } else {
      l_on <- .deterministic_law_location(priors[[cid]])
      l_off <- .deterministic_law_location(nulls[[cid]])
      if (!is.null(l_on) && !is.null(l_off) && l_on == l_off) l_on else NULL
    }
    if (is.null(loc_c)) .ordinate_error("An eval_weights contrast is not deterministic at a reference atom.")
    loc_c
  }
  resolve_leaf_val <- function(lp, open_row, locs) {
    if (!lp$ordered) {
      lc <- lp$chart
      wi <- lc$weights
      active_wi <- wi[wi != 0]
      if (!length(active_wi)) return(0)
      vals <- vapply(names(active_wi), function(cid) {
        resolve_scalar_det(cid, lc$groups, lc$priors, lc$nulls, open_row, locs)
      }, numeric(1))
      return(.exact_dot_vec(active_wi, vals))
    }
    # Ordered leaf: deterministic only if every active ordered unit cancels or is zero.
    p2 <- lp$plan
    sc2 <- p2$scalar
    fixed_w <- numeric(0)
    fixed_x <- numeric(0)
    for (cid in names(sc2$weights)) {
      val <- resolve_scalar_det(cid, sc2$groups, sc2$priors, sc2$nulls, open_row, locs)
      fixed_w <- c(fixed_w, sc2$weights[[cid]])
      fixed_x <- c(fixed_x, val)
    }
    for (grp in p2$ordered_groups) {
      c_fix <- numeric(length(grp$alpha))
      for (e in grp$entries) {
        tid <- e$unit$total
        val <- if (tid %in% names(locs)) locs[[tid]] else {
          g_id <- e$unit$term
          loc_c <- if (g_id %in% names(open_row)) {
            .deterministic_law_location(if (open_row[[g_id]]) e$unit$law$total else model$nulls[[e$unit$ids[1L]]])
          } else if (!(g_id %in% names(model$gates))) {
            .deterministic_law_location(e$unit$law$total)
          } else {
            l_on <- .deterministic_law_location(e$unit$law$total)
            l_off <- .deterministic_law_location(model$nulls[[e$unit$ids[1L]]])
            if (!is.null(l_on) && !is.null(l_off) && l_on == l_off) l_on else NULL
          }
          if (is.null(loc_c)) .ordinate_error("An eval_weights contrast is not deterministic at a reference atom.")
          loc_c
        }
        if (val != 0) c_fix <- c_fix + val * e$c_vec
      }
      if (any(c_fix != c_fix[1L])) {
        .ordinate_error("An eval_weights contrast is not deterministic at a reference atom.")
      }
      if (c_fix[1L] != 0) {
        fixed_w <- c(fixed_w, 1)
        fixed_x <- c(fixed_x, c_fix[1L])
      }
    }
    .exact_dot_vec(fixed_w, fixed_x)
  }

  for (j in seq_len(nrow(states$open))) {
    open_row <- setNames(as.logical(states$open[j, ]), colnames(states$open))
    on <- open_row[plan$groups[ids]]
    sc_on <- if (n_sc > 0L) on[seq_len(n_sc)] else logical(0)
    laws <- lapply(seq_along(ids), function(k) {
      if (on[k]) plan$priors[[ids[k]]] else plan$nulls[[ids[k]]]
    })
    for (case in bt_components(laws)) {
      wt <- states$probability[j] * case$probability
      if (wt <= 0) next
      sc_laws <- if (n_sc > 0L) case$laws[seq_len(n_sc)] else list()
      ord_laws <- setNames(case$laws[seq.int(n_sc + 1L, length(case$laws))], ord_ids)
      res <- .ordered_eval_component(plan, sc_laws, ord_laws, sc_on, thresholds, need = "probability")
      if (res$point) {
        if (separate_atoms) {
          locs <- setNames(vapply(case$laws, function(l) l$parameters$location, numeric(1)), ids)
          entry <- list(probability = wt, locations = locs)
          if (!is.null(leaf_plans)) {
            entry$values <- vapply(leaf_plans, resolve_leaf_val, numeric(1),
                                   open_row = open_row, locs = locs)
          }
          atoms[[length(atoms) + 1L]] <- entry
        } else {
          mass <- mass + wt * .partition_cells(
            as.numeric(res$offset < thresholds),
            as.numeric(res$offset > thresholds),
            as.numeric(res$offset == thresholds)
          )
        }
      } else if (m == 0L) {
        mass[1L] <- mass[1L] + wt
      } else {
        p <- res$prob
        mass <- mass + wt * .partition_cells(p$below, p$above, p$atom)
      }
    }
  }
  if (separate_atoms) return(list(continuous = mass, atoms = atoms))
  mass
}

# Public vectorized density/probability evaluator for plotting & diagnostics.
bt_linear_density <- function(model, weights, at, conditional = TRUE, event = NULL) {
  if (!is.numeric(at) || !length(at) || anyNA(at)) .ordinate_error("Expected finite numeric evaluation points.")
  states <- .linear_states(model, weights, conditional, event)
  plan <- .linear_projection_plan(model, states$weights)
  if (!is.null(plan)) {
    return(.ordered_linear_probability(model, states, plan, at, need = "all"))
  }
  if (length(at) == 1L) return(bt_linear_probability(model, weights, at, conditional, event))
  res <- vapply(at, function(x) unlist(bt_linear_probability(model, weights, x, conditional, event)), numeric(4))
  list(density = unname(res["density", ]), below = unname(res["below", ]),
       above = unname(res["above", ]), atom = unname(res["atom", ]))
}
