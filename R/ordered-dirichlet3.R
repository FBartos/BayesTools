# Exact density & tails of L = offset + S * T for 3-distinct-value Dirichlet(A1, A2, A3),
# S = v1 * pi1 + v2 * pi2 + v3 * pi3 (v1 < v2 < v3), partitioning exactly at moving
# support boundaries [s_L, s_U] so bounded totals (e.g. Uniform(1, 1.05)) are smooth.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' A total times a Dirichlet contrast with three distinct weights
#'
#' `.ordered_eval_component()` uses this integral for unequal spacings
#' or nonuniform allocations.
#'
#' @section Model and estimand of a three-weight product:
#' Let \eqn{W\sim\mathrm{Dirichlet}(A_1,A_2,A_3)} after grouping equal
#' weights, \eqn{v_1<v_2<v_3}, \eqn{S=\sum_j v_j W_j}, and let \eqn{T}
#' be an independent continuous total. For \eqn{L=b+TS} with fixed offset,
#' find the density and strict tails at \eqn{x}. In particular for
#' \eqn{y=x-b\ne0} the density is \eqn{E[f_T(y/S)/|S|]}.
#'
#' @section Derivation:
#' 1. Reflect the weights, offset and observation together when needed,
#'    reversing the sorted concentrations and exchanging tails. With
#'    \eqn{U=W_1} and \eqn{Z=W_2/(1-U)} the Jacobian in
#'    `.ordered_simplex_nodes()` gives independent Beta laws with shapes
#'    \eqn{(A_1,A_2+A_3)} and \eqn{(A_2,A_3)}. Given `u1` \eqn{=u},
#'    \deqn{l=v_2-(v_2-v_1)u,\qquad h=v_3-(v_3-v_1)u,\qquad S=h-(h-l)Z.}
#'    Thus `f_s_u` is \eqn{f_Z((h-s)/(h-l))/(h-l)}.
#' 2. For each active interval \eqn{[s_L,s_U]} from
#'    `.ordered_active_s_intervals()` require \eqn{l<s_U,h>s_L}.
#'    `eval_2d_density` clips the following range to the unit interval,
#'    \deqn{\frac{v_2-s_U}{v_2-v_1}<u<\frac{v_3-s_L}{v_3-v_1}.}
#'    Split also where \eqn{l=s_L} or \eqn{h=s_U}. Integrate over
#'    \eqn{[\max(l,s_L),\min(h,s_U)]} by `.ordered_product_s_density()`,
#'    reversing the Beta limits. For the lower tail integrate over both
#'    full sticks, using \eqn{F_T(y/s)} for positive \eqn{s} and the upper
#'    tail of \eqn{T} for negative \eqn{s}. Small
#'    \eqn{A_2+A_3} give much mass to \eqn{u} near one. The tails use the
#'    complement \eqn{1-u}, and the density uses its limit
#'    \eqn{f_T(y/v_1)/|v_1|} for \eqn{1-u<10^{-10}}. Close to a bound \eqn{e} of
#'    \eqn{T}, that limit instead averages over \eqn{Z'=W_3/(W_2+W_3)} the density at
#'    \deqn{T=\frac y{v_1}-\frac y{v_1^2}(1-u)\{(v_2-v_1)+(v_3-v_2)Z'\},}
#'    zero outside the bounds and by its power of \eqn{|T-e|} inside. For a density
#'    of order \eqn{q} at the bound, the limit at \eqn{y=v_1e} is infinite when
#'    \eqn{A_2+A_3+q\le1}.
#' 3. For \eqn{v_1<0<v_2}, aggregate the positive shares instead. Put
#'    \eqn{P=W_2+W_3}, \eqn{V=W_3/P}. These are independent with Beta
#'    shapes \eqn{(A_2+A_3,A_1)} and \eqn{(A_3,A_2)}. Then
#'    \deqn{H(v)=v_2+(v_3-v_2)v,\qquad S=v_1+[H(V)-v_1]P.}
#'    Use `nw` for \eqn{V} with knots where \eqn{H(v)=y/t}. At each
#'    node `a_k` is \eqn{H(v)-v_1}. The inner density uses
#'    \eqn{f_P((s-v_1)/a_k)/a_k} and the sign changes at `p_zero_k`.
#' 4. For \eqn{v_1=0<v_2} the same decomposition gives \eqn{S=P H(V)}.
#'    At the far total bound \eqn{e} in the direction of \eqn{y},
#'    density starts at `v_cut` \eqn{=\max(0,(y/e-v_2)/(v_3-v_2))}
#'    for a finite bound. Add the excluded Beta mass to the appropriate
#'    tail. Integrate `.ordered_scaled_beta_prob()` over the rest.
#' 5. For total order \eqn{q} at \eqn{e}, the conditional outer corner
#'    in step 4 contributes a power \eqn{A_1+q-1} of distance from the
#'    cut since \eqn{H(v)-H(v_c)=(v_3-v_2)(v-v_c)}. At \eqn{y=v_2e}
#'    the outer Beta density adds power \eqn{A_3-1}. Thus `p_cut` is
#'    \eqn{A_1+q} at an interior cut and `p_v` is \eqn{A_1+A_3+q-1}
#'    at the middle knot. For a positive order \eqn{p<1} use
#'    \eqn{v-v_c=\Delta z^{1/p}}, giving the multiplier \eqn{\Delta^p/p}
#'    on the leading coefficient from step 4 of `.ordered_scaled_beta_prob()`
#'    times the outer Beta coefficient.
#' 6. More generally near vertex two write \eqn{W_1=r z,W_3=r(1-z)}.
#'    The Jacobian \eqn{r} gives radial power \eqn{A_1+A_3-1}.
#'    At \eqn{y=v_2 e\ne0}, \eqn{|y/S-e|=|e|\,|v_2-S|/|S|}
#'    adds power \eqn{q-1} on the active side. The integral diverges
#'    when \eqn{A_1+A_3+q\le1}, including logarithmic equality.
#'    At an interior contact with vertex one the corresponding condition
#'    is \eqn{A_2+A_3+q\le1}. Step 2 checks it only if a quadrature node is
#'    close to that vertex, and step 3 bypasses the middle-knot check, so both
#'    can give finite sums at a divergent knot.
#'    When replacing the outer shapes \eqn{a,b} by `a_use` and `b_use`
#'    denoted \eqn{a',b'}, `w1_vec` restores the original law by
#'    \deqn{\frac{B(a',b')}{B(a,b)}u^{a-a'}(1-u)^{b-b'}.}
#' 7. At an outer vertex \eqn{j=1,3}, set \eqn{p=\sum_{i\ne j}A_i}.
#'    The distance from \eqn{v_j} is a \eqn{\mathrm{Beta}(p,A_j)}
#'    mass times an independent average `h_z` of the other two distances,
#'    weighted by their normalized shares. Hence its leading coefficient
#'    is \eqn{E[h_z^{-p}]/B(p,A_j)}. As in `.ordered_affine_beta_prob()`,
#'    for inward product distance \eqn{D} and total coefficient \eqn{C_t}
#'    each attaining nonzero corner contributes the limit of
#'    \deqn{\frac{C_t B(p,q) E[h_z^{-p}]}{B(p,A_j)|e|^p |v_j|^q}D^{p+q-1}.}
#' 8. At \eqn{y=0}, use `.ordered_zero_density_onesign()` for one sign,
#'    separating the nonzero mass as in step 4 if necessary. For a crossing,
#'    opposite signs give the lower tail and the density is
#'    \eqn{f_S(0)E[1/|T|]}. Step 3 gives \eqn{f_S(0)} by averaging
#'    at `p_zero_k`. If \eqn{v_2=0}, instead factor out
#'    \eqn{W_1+W_3\sim\mathrm{Beta}(A_1+A_3,A_2)}. Multiply the
#'    affine Beta density at zero by its mean reciprocal, infinite for
#'    \eqn{A_1+A_3\le1}.
#'
#' @section What must not change:
#' A knot may lie inside the support. Its divergence criterion differs
#' from the inward limit at an outer corner. Retain the joint simplex
#' law in all decompositions.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/ordered-contrast.wl`, `tests/testthat/test-maths-contrasts.R`
#' and `tests/testthat/test-ordinates.R`.
#'
#' @param law_T Continuous total law.
#' @param vals,A_vals Sorted weights and corresponding concentrations.
#' @param at Evaluation points.
#' @param fixed_w,fixed_x Factors in the offset dot product.
#' @param need Select density, probability or all fields.
#' @return Density, strict tails and zero atom.
#' @noRd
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
      if (abs(s_L - v1) <= 1e-12 * max(1, abs(v1))) u1_hi <- 1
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
      # The whole share goes to the first weight when the rest of the stick is
      # negligible. Near an endpoint of T, its distance to T depends on the rest.
      t_v1 <- if (v1 != 0) y_raw / v1 else Inf
      clear <- function(bound) !is.finite(bound) || abs(t_v1 - bound) > 1e-6 * max(abs(t_v1), abs(bound))
      far <- if (is.finite(t_v1)) n1$log_1mu < log(1e-10) else n1$u >= 1
      if (is.finite(t_v1) && any(far)) {
        if (clear(t_lo) && clear(t_hi)) {
          at_v1 <- .law_log_density(ctx, t_v1)
          if (is.finite(at_v1)) acc <- acc + sum(w1_vec[far]) * exp(at_v1) / abs(v1)
        } else {
          # T = y / S with S = v1 + (1 - u1) * (v2 - v1 + (v3 - v2) * share)
          share <- .beta_quad_nodes(A3, A2, n_gl = n_gl)
          step <- outer(-t_v1 / v1 * exp(n1$log_1mu[far]), (v2 - v1) + (v3 - v2) * share$u)
          log_f <- .law_log_density(ctx, t_v1 + step)
          dim(log_f) <- dim(step)
          for (side in c("lower", "upper")) {
            end <- if (side == "lower") t_lo else t_hi
            if (!is.finite(end)) next
            towards <- if (side == "lower") step else -step
            gap <- if (side == "lower") t_v1 - end else end - t_v1
            if (abs(gap) <= 1e-12 * max(1, abs(end))) gap <- 0
            distance <- gap + towards
            if (!clear(end)) {
              own <- if (side == "lower") a_lo else a_hi
              if (gap == 0 && y_raw * (if (side == "upper") 1 else -1) > 0 && A2 + A3 + own$order <= 1 + 1e-12) return(Inf)
              log_f <- own$log_c + if (own$order == 1) 0 * distance else (own$order - 1) * log(pmax(distance, 0))
            }
            log_f[distance <= 0] <- -Inf
          }
          acc <- acc + sum(w1_vec[far] * drop(exp(log_f) %*% share$w)) / abs(v1)
        }
      }
      for (k in which(!far)) {
        u1 <- n1$u[k]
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
          # A rounded end of the stick would lose mass for small concentrations.
          u2_h <- if (sa <= s_lo_u) 1 else min(1, (s_hi_u - sa) / span_u)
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
        # The complement stays positive where u rounds to one.
        om_u1 <- max(exp(n1$log_1mu[k]), 1e-300)
        s_hi_u <- v1 + (v3 - v1) * om_u1
        span_u <- (v3 - v2) * om_u1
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

