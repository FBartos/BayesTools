# Evaluate one atomic gate/mixture component of a random-ordered contrast at
# vector `at`. Returns list(point = logical, offset = numeric, prob = list(density, below, above, atom)).
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior law within one ordered gate and mixture case
#'
#' `.ordered_linear_probability()` and `.ordered_linear_partition()` call
#' this before averaging over the discrete states.
#'
#' @section Model and estimand of an ordered component:
#' Fix the gate configuration and mixture choices. Let \eqn{b} contain
#' the constants, \eqn{M} the remaining scalar sum, and \eqn{T_j} the
#' independent continuous ordered totals. For one remaining Dirichlet
#' allocation \eqn{W\sim\mathrm{Dirichlet}(\alpha)} independent of those
#' variables the contrast is
#' \deqn{L=b+M+c_f^\top W+\sum_j T_j c_j^\top W.}
#' Here \eqn{c_f} combines point totals. Find the continuous density of
#' \eqn{L} at \eqn{x}, its probabilities strictly below and above \eqn{x}
#' and its mass there. A deterministic case also supplies the atom location.
#'
#' @section Derivation:
#' 1. `.reduce_linear_component()` supplies scalar constants and active
#'    laws. For each allocation sum point totals times their weight
#'    vectors in `c_fixed`. Equal entries add their common value to
#'    \eqn{b} because \eqn{\sum W_i=1}. A deterministic case compares
#'    \eqn{b} directly with \eqn{x}, so rounding can move a decimal atom
#'    into a tail where `.ordered_linear_partition()` aligns it to the bound.
#'    With only scalar laws use an affine law or a convolution.
#'    More than one active independent allocation is unsupported.
#' 2. For independent normal totals with proportional vectors
#'    \eqn{c_2=r c_1}, replace the pair by \eqn{T_1+rT_2}. Its mean is
#'    \eqn{\mu_1+r\mu_2} and variance \eqn{\sigma_1^2+r^2\sigma_2^2}.
#'    This uses the same allocation in both terms.
#' 3. With only point totals, two distinct weights give an affine Beta
#'    law and equally spaced distinct weights on a flat simplex give a
#'    shifted and scaled Irwin-Hall law by `.ordered_simplex_nodes()`.
#'    For spacing `h` divide the density by \eqn{h} and evaluate the
#'    tails at `x_s` \eqn{=(x-b-v_1)/h}. Other pure point-total
#'    projections still requiring integration are refused.
#' 4. For one continuous total alone, condition on \eqn{S=c^\top W}.
#'    With \eqn{y=x-b} the density integral is \eqn{E[f_T(y/S)/|S|]}
#'    away from zero. Use `.ordered_scaled_beta_prob()` if one of two
#'    weights is zero, `.ordered_affine_beta_prob()` for two nonzero
#'    weights, `.ordered_irwin_hall_product_prob()` for flat equal spacing
#'    or `.ordered_dirichlet3_product_prob()` for three weights.
#'    `.ordered_smooth_t_prob()` conditions on the total near an interior
#'    zero for totals separated from zero. At knots the target is a
#'    limit, and unresolved proximity can cause a density refusal.
#' 5. For a scalar \eqn{M=wX} and a fixed-total projection \eqn{S=c_f^\top W}
#'    the convolution is
#'    \deqn{f_L(x)=\int f_S(s) f_X((y-s)/w)\,\frac{ds}{|w|},\qquad P(L<x)=E[F_M(y-S)].}
#'    `.convolve_pair()` handles an affine Beta projection. For a uniform
#'    sum the splits at knots and reflected scalar bounds can miss a
#'    narrow interior peak of \eqn{f_X}.
#'    If \eqn{f_X} behaves as \eqn{C d^{q-1}} in distance to a bound,
#'    scaling gives coefficient \eqn{C/|w|^q}. In `eval_sc_panel` set
#'    the distance in projection units to \eqn{\Delta z^{1/q}}.
#'    The power times the Jacobian gives \eqn{C\Delta^q/(q|w|^q)}.
#'    Tails retain the Jacobian \eqn{\Delta z^{1/q-1}/q}.
#' 6. For three weights \eqn{v_1<v_2<v_3} with concentrations \eqn{A_i},
#'    use `sn_full` if the residual interval \eqn{[y-v_3,y-v_1]} lies
#'    in the support of \eqn{M}, with clearance greater than `tol_in` at
#'    singular ends. Otherwise use the sticks \eqn{u,z} of
#'    `.ordered_dirichlet3_product_prob()` and intersect the range of
#'    \eqn{s=h(u)-D(u)z} with \eqn{[y-\sup M,y-\inf M]}, where
#'    \deqn{h(u)=v_3-(v_3-v_1)u,\qquad D(u)=(v_3-v_2)(1-u).}
#'    Add excluded Beta masses to the respective tails. Map the retained
#'    interval to \eqn{z=z_{\rm lo}+\Delta z\,t}. At each end the Beta
#'    and scalar orders \eqn{a,q} combine to \eqn{a+q-1}, with order one
#'    for an absent power. Let \eqn{g} be the Beta density with those two
#'    orders and \eqn{f_Z} the original Beta density with shapes \eqn{A_2,A_3}.
#'    For outer density ratio \eqn{R_k} (`exp(log_rw_k)`), `exp(lt)` is
#'    \deqn{R_k\,\Delta z\,\frac{f_Z(z)}{g(t)}\frac{f_X((y-s)/w)}{|w|}.}
#'    Sum with the inner and outer quadrature weights.
#' 7. For the outer rule split where either endpoint of the moving
#'    interval meets a scalar bound. At such a `vc` let \eqn{d} be
#'    the gap in projection units. A shrinking overlap contributes
#'    \deqn{\int_0^d r^{a-1}(d-r)^{q-1}\,dr=d^{a+q-1}B(a,q).}
#'    For an overlap extending away from the contact and \eqn{a+q<1},
#'    substituting \eqn{r=d t/(1-t)} gives
#'    \deqn{\int_0^\infty r^{a-1}(d+r)^{q-1}\,dr=d^{a+q-1}B(a,1-a-q).}
#'    Exchange \eqn{a,q} for the other orientation. Multiply by the
#'    outer density and \eqn{C/[|w|^q D(u)^a B(A_2,A_3)]}. Since the gap
#'    is proportional to \eqn{|u-v_c|}, the outer order is \eqn{a+q}
#'    at an interior split. At a stick end include its own power.
#'    For changed outer shapes \eqn{R_k} is the original density divided
#'    by the rule density. At a vertex of concentration \eqn{A_j} let
#'    \eqn{p=\sum_{i\ne j}A_i}. An interior collision diverges for
#'    \eqn{p+q\le1}. An outer touch instead contributes the limit of
#'    \deqn{\frac{C B(p,q) E[H^{-p}]}{|w|^q B(A_j,p)}d^{p+q-1},}
#'    with `h_z` \eqn{=H} the average distance to the other vertices
#'    using their normalized shares. Reflection at the middle knot
#'    exchanges the tails.
#' 8. With one scalar and one random ordered total and no variable
#'    fixed-total part, the nonnormal route averages the convolution
#'    of \eqn{wX+sT} over Beta or uniform-sum nodes `sn`. At \eqn{s=0}
#'    only the scalar remains. Fixed nodes can miss a narrow overlap
#'    or give zero when a shrinking overlap has a nonzero density limit.
#' 9. For independent untruncated normals put \eqn{s_j=c_j^\top W}.
#'    Conditional on the common allocation the contrast is normal with
#'    \deqn{m(W)=m_0+c_f^\top W+\sum_j s_j\mu_j,\qquad v(W)=v_0+\sum_j s_j^2\sigma_j^2.}
#'    Here `m0` and `v0` are the moments of \eqn{b+M}. Sum concentrations
#'    only for identical rows of `C_mat`. `S_mat` projects all columns
#'    together with two or three distinct rows. Pass `mu_k` and the square
#'    root of `var_k` to `.ordered_normal_mixture_prob()` using the
#'    conditional normal density and tails at each node. The joint rule
#'    uses fixed nodes that can miss narrow peaks even for positive variance.
#'    A contrast with several independent allocations, as the effect of a middle level of
#'    an ordered factor and its interaction in other units, is integrated by `.ordered_sum_law()`.
#' 10. For one column split near the mean crossing and variance minimum
#'    with `gauss_s_knots`. For fixed totals the numerical window extends
#'    ten scalar SDs either side of the crossing, assigning the outside
#'    masses to the corresponding tails. A uniform shift on
#'    \eqn{[c_0,c_1]} instead integrates analytically. With
#'    \eqn{z_j=(x-m_0-c_j)/\sqrt{v_0}} and \eqn{G(z)=z\Phi(z)+\phi(z)},
#'    differentiation gives \eqn{G'=\Phi}, hence
#'    \deqn{f_L(x)=\frac{\Phi(z_0)-\Phi(z_1)}{c_1-c_0},\qquad F_L(x)=\sqrt{v_0}\frac{G(z_0)-G(z_1)}{c_1-c_0}.}
#'    Use \eqn{G(-z)} for the reflected tail.
#' 11. Without scalar variance or variable fixed part, common zero rows
#'    give \eqn{L-b=U\tilde Y} where \eqn{U\sim\mathrm{Beta}(A_P,B_Z)}
#'    is the independent mass on nonzero rows. With one such row use
#'    a scaled Beta product. With two, integrate the normal mixture
#'    over their relative share, scaling mean and SD by \eqn{U}.
#'    At zero use \eqn{f_{\tilde Y}(0)(A_P+B_Z-1)/(A_P-1)} if
#'    \eqn{A_P>1} and infinity otherwise. For the general joint rule
#'    with `v0` zero, variance is \eqn{\|W^\top M_c\|^2} where `M`
#'    contains rows of continuous weights scaled by total SDs. Check
#'    vertices, minimize on edges by projection and solve the triangle
#'    normal equations `A_tri` times `w12` equal to `rhs`. Refuse a
#'    detected zero variance outside the special reductions.
#'
#' @section What must not change:
#' Treat a fixed total with varying shares as random. Preserve cancellation
#' within each owner, strict tails and support limits. A finite quadrature
#' sum alone cannot establish that the defining density is finite.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/ordered-contrast.wl`, `tests/testthat/test-maths-contrasts.R`
#' and `tests/testthat/test-ordinates.R`.
#'
#' @param plan Ordered projection and scalar chart.
#' @param scalar_laws,ord_laws Selected scalar and total laws.
#' @param scalar_on Gate indicators for scalar coordinates.
#' @param at Evaluation points.
#' @param need Select density, probability or all fields.
#' @return Point indicator, fixed offset and a list of density, strict tails and atom.
#' @noRd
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
    law <- .ordered_sum_law(active_groups, sc_cont_laws, unname(sc_cont_w), offset)
    return(list(point = FALSE, offset = offset, prob = law(at)))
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Infinite densities and jumps of a sum over allocations
#'
#' Finds the values at which the density of a sum of independent parts is infinite, has a narrow peak or jumps.
#'
#' @section Model and estimand of the ends of a sum:
#' The sum is \eqn{Y=o+\sum_g Y_g}. A part is a scalar law or an allocation
#' \eqn{Y_g=\sum_k s_k(f_k+\sum_t c_{kt}T_t)} with \eqn{s\sim\mathrm{Dirichlet}(\alpha)}. The target is the set of
#' values at which the density of \eqn{Y} has no finite, continuous value, and the order of the density there.
#'
#' @section Derivation:
#' 1. An end of an allocation is a value \eqn{y_g} that the amount \eqn{f_k+\sum_t c_{kt}T_t} of a set \eqn{K} of levels takes while
#'    some totals \eqn{V} are at an end of their own law, if no other total has a coefficient in \eqn{K}. An end of a total is a bound
#'    of its support, or zero. All shares outside of \eqn{K} are then close to zero.
#' 2. \eqn{P(|Y_g-y_g|<\epsilon)} for such a corner is of the order \eqn{\epsilon^{a}}, \eqn{a=\sum_{k\notin K}\alpha_k+\sum_{t\in V}a_t}, where
#'    \eqn{a_t} is the order of the prior of \eqn{T_t} at its end. The smallest of these orders counts. In logarithms of the distances
#'    the corners with a common level and the same ends of their common totals are vertices of one linear program. If two of them
#'    have the smallest order, a whole edge has it, which adds a factor \eqn{\log(1/\epsilon)}.
#' 3. For independent parts the orders add up at \eqn{o+\sum_g y_g}, \eqn{a=\sum_g a_g}, and the density there is of the order
#'    \eqn{\epsilon^{a-1}} with the logarithms of all parts. It is infinite for \eqn{a<1}.
#' 4. For \eqn{a=1} it is infinite, too, with a logarithm, or if parts move to both sides, which adds one. Otherwise
#'    it jumps, and the density has no single value.
#' 5. For \eqn{a>1} the density is finite, and zero at the lowest or highest value of the sum.
#'
#' @section What must not change:
#' An infinite density is reported as `Inf`, never as the value of a numerical integral. One that jumps has an infinite error,
#' as its value next to the jump is only good enough for a curve.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-contrasts.R`
#'
#' @param groups Independent allocations with their concentrations, fixed amounts and totals.
#' @param scalars,weights Laws of the other parts and their weights.
#' @param offset Constant part of the sum.
#' @return Data frame with the values `at`, the `side` on which the sum has values (1 or -1 at its lowest and highest value)
#'   and the `density`: `Inf`, `NA` for a jump, 0, or `NaN` for a finite value from the integral.
#' @noRd
.sum_ends <- function(groups, scalars, weights, offset) {
  parts <- c(lapply(groups, .allocation_ends), lapply(seq_along(scalars), function(i) {
    lapply(.total_ends(scalars[[i]], weights[i]), function(end) {
      list(at = weights[i] * end$at, order = end$order, log = FALSE, up = end$up, down = end$down)
    })
  }))
  sums <- list(list(at = offset, order = 0, log = FALSE, up = FALSE, down = FALSE))
  for (part in parts) {
    sums <- unlist(lapply(sums, function(sum) lapply(part, function(own) {
      list(at = sum$at + own$at, order = sum$order + own$order, log = sum$log || own$log, up = sum$up || own$up, down = sum$down || own$down)
    })), recursive = FALSE)
    sums <- Filter(function(sum) sum$order < 4, sums)
  }
  if (!length(sums)) return(data.frame(at = numeric(), side = numeric(), density = numeric()))
  field <- function(name, type) vapply(sums, `[[`, type, name)
  at <- field("at", 0)
  order <- field("order", 0)
  one <- abs(order - 1) < 1e-12
  density <- ifelse(order < 1 & !one | one & (field("log", NA) | field("up", NA) & field("down", NA)), Inf, ifelse(one, NA_real_, NaN))
  scalar <- lapply(seq_along(scalars), function(i) sort(weights[i] * c(scalars[[i]]$lower, scalars[[i]]$upper)))
  range <- offset + Reduce(`+`, c(lapply(groups, function(group) .amount_range(group)), scalar), c(0, 0))
  same <- function(x, y) abs(x - y) <= 1e-12 * max(abs(at))
  # Several corners can have one value.
  out <- lapply(at[!duplicated(signif(at, 12L))], function(value) {
    own <- density[same(at, value)]
    edge <- any(same(range[is.finite(range)], value))
    data.frame(at = value, side = same(range[1L], value) - same(range[2L], value),
               density = if (any(own %in% Inf)) Inf else if (any(is.na(own) & !is.nan(own))) NA_real_ else if (edge) 0 else NaN)
  })
  do.call(rbind, out)
}

# The ends of a law: its bounds and zero, where the prior of a total can be infinite. 'up' and 'down' are the
# directions in which the law times 'weight' goes from there.
# See `.sum_ends()` for the model and derivation.
.total_ends <- function(law, weight = 1) {
  end <- function(at, order, above, below) list(at = at, order = order, up = if (weight > 0) above else below, down = if (weight > 0) below else above)
  order <- function(bound, side) if (bound == 0) bt_zero_order(law) else .conv_end_order(law, side)
  ends <- c(if (is.finite(law$lower)) list(end(law$lower, order(law$lower, "lower"), TRUE, FALSE)),
            if (is.finite(law$upper)) list(end(law$upper, order(law$upper, "upper"), FALSE, TRUE)),
            if (law$lower < 0 && law$upper > 0) list(end(0, bt_zero_order(law), TRUE, TRUE)))
  Filter(function(end) is.finite(end$order), ends)
}

# The lowest and highest amount of a level of an allocation, or of each of its 'levels' with some totals 'at' a value
# See `.sum_ends()` for the model and derivation.
.amount_range <- function(group, at = rep(NA_real_, length(group$cont)), levels = FALSE) {
  low <- high <- group$c_fixed
  for (t in seq_along(group$cont)) {
    weight <- group$cont[[t]]$c_vec
    law <- group$cont[[t]]$law
    bounds <- outer(weight, if (is.na(at[t])) c(law$lower, law$upper) else rep(at[t], 2L))
    bounds[weight == 0, ] <- 0
    low <- low + pmin(bounds[, 1L], bounds[, 2L])
    high <- high + pmax(bounds[, 1L], bounds[, 2L])
  }
  if (levels) cbind(low, high) else c(min(low), max(high))
}

# The values with the smallest orders at which the amounts of an allocation end
# See `.sum_ends()` for the model and derivation.
.allocation_ends <- function(group) {
  ends <- lapply(group$cont, function(total) .total_ends(total$law))
  choices <- as.matrix(expand.grid(c(list(0L), lapply(ends, function(own) 0:length(own)))))[, -1L, drop = FALSE]
  corners <- list()
  for (row in seq_len(nrow(choices))) {
    choice <- choices[row, ]
    used <- which(choice > 0L)
    bounds <- rep(NA_real_, length(ends))
    bounds[used] <- vapply(used, function(t) ends[[t]][[choice[t]]]$at, 0)
    range <- .amount_range(group, bounds, levels = TRUE)
    settled <- Reduce(`&`, lapply(group$cont[choice == 0L], function(total) total$c_vec == 0), rep(TRUE, length(group$alpha)))
    for (amount in unique(signif(range[settled, 1L], 12L))) {
      level <- settled & abs(range[, 1L] - amount) <= 1e-11 * max(abs(amount), 1e-300)
      # A total without a coefficient in these levels can take any value.
      if (!all(vapply(used, function(t) any(group$cont[[t]]$c_vec[level] != 0), NA))) next
      up <- any(range[!level, 2L] > amount)
      down <- any(range[!level, 1L] < amount)
      for (t in used) {
        weight <- group$cont[[t]]$c_vec[level]
        end <- ends[[t]][[choice[t]]]
        up <- up || end$up && any(weight > 0) || end$down && any(weight < 0)
        down <- down || end$down && any(weight > 0) || end$up && any(weight < 0)
      }
      corners[[length(corners) + 1L]] <- list(at = amount, order = sum(group$alpha[!level]) + sum(vapply(used, function(t) ends[[t]][[choice[t]]]$order, 0)),
                                              up = up, down = down, level = level, bounds = bounds)
    }
  }
  at <- vapply(corners, `[[`, 0, "at")
  lapply(unique(at), function(value) {
    own <- corners[at == value]
    order <- vapply(own, `[[`, 0, "order")
    own <- own[order <= min(order) + 1e-12]
    joined <- function(a, b) any(a$level & b$level) && all(a$bounds == b$bounds, na.rm = TRUE)
    pairs <- if (length(own) > 1L) utils::combn(length(own), 2L, function(k) joined(own[[k[1L]]], own[[k[2L]]])) else FALSE
    list(at = value, order = min(order), log = any(pairs), up = any(vapply(own, `[[`, NA, "up")), down = any(vapply(own, `[[`, NA, "down")))
  })
}

# The law of a sum over independent allocations. Each has shares from a Dirichlet law, as sticks
# with beta laws, and totals. Repeated calls for one contrast use the last law.
# See `bt_derived_law()` for the integral and its error.
# See `.sum_ends()` for the values at which its density is infinite, jumps or is zero.
.ordered_sums <- new.env(parent = emptyenv())
.ordered_sum_law <- function(groups, scalars, weights, offset) {
  key <- list(groups, scalars, weights, offset)
  for (old in .ordered_sums$last) if (identical(old$key, key)) return(old$law)
  laws <- stats::setNames(scalars, sprintf("x%d", seq_along(scalars)))
  for (g in seq_along(groups)) {
    alpha <- groups[[g]]$alpha
    for (j in seq_len(length(alpha) - 1L)) laws[[sprintf("s%d.%d", g, j)]] <- prior("beta", list(alpha[j], sum(alpha[-seq_len(j)])))
    for (k in seq_along(groups[[g]]$cont)) laws[[sprintf("t%d.%d", g, k)]] <- groups[[g]]$cont[[k]]$law
  }
  value <- function(x) {
    out <- rep(offset, nrow(x))
    for (i in seq_along(scalars)) out <- out + weights[i] * x[, sprintf("x%d", i)]
    for (g in seq_along(groups)) {
      group <- groups[[g]]
      totals <- lapply(seq_along(group$cont), function(k) x[, sprintf("t%d.%d", g, k)])
      rest <- 1
      for (j in seq_along(group$alpha)) {
        share <- if (j < length(group$alpha)) rest * x[, sprintf("s%d.%d", g, j)] else rest
        rest <- rest - share
        amount <- group$c_fixed[j]
        for (k in seq_along(totals)) amount <- amount + group$cont[[k]]$c_vec[j] * totals[[k]]
        out <- out + share * amount
      }
    }
    out
  }
  sized <- function(draws) bt_with_seed(1L, bt_derived_law(value, laws, draws = draws))
  first <- sized(8192L)
  ends <- .sum_ends(groups, scalars, weights, offset)
  # A test at a peak needs more points than the smooth density around it.
  peaks <- c(offset, ends$at)
  refined <- vector("list", length(peaks))
  law <- function(at) {
    peak <- if (length(at) == 1L) which(at == peaks)[1L] else NA
    end <- vapply(at, function(x) which(abs(x - ends$at) <= 1e-12 * max(abs(ends$at)))[1L], 0L)
    known <- !is.na(end) & !is.nan(ends$density[end])
    if (is.na(peak) || known) {
      out <- first(at)
    } else if (is.null(refined[[peak]])) {
      out <- first(at)
      for (size in c(32768L, 131072L)) if (out$error > .01 * out$density) out <- sized(size)(at)
      refined[[peak]] <<- out
    } else out <- refined[[peak]]
    out$density[known] <- ends$density[end[known]]
    out$error[known] <- 0
    jump <- which(known & is.na(out$density))
    if (length(jump)) {
      width <- diff(stats::quantile(attr(first, "nodes")$value, c(.25, .75), names = FALSE))
      out$density[jump] <- first(at[jump] + 1e-3 * width * ends$side[end[jump]])$density
      out$error[jump] <- Inf
    }
    out
  }
  .ordered_sums$last <- utils::tail(c(.ordered_sums$last, list(list(key = key, law = law))), 4L)
  law
}
