# Exact density & tails of L = offset + M + sum_k T_k * s_k(S) where M and all
# T_k are independent untruncated Normals, evaluated over discrete/quadrature
# nodes (mu_k, sd_k, w_k).
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Conditional normal integrals for ordered contrasts
#'
#' `.ordered_eval_component()` averages over one common allocation.
#'
#' @section Model and estimand of a normal mixture:
#' Given shares \eqn{W}, independent untruncated normal totals \eqn{T_j} and
#' a normal scalar sum give a normal contrast with mean \eqn{m(W)} and
#' variance \eqn{v(W)>0}. Its density at \eqn{x} is
#' \deqn{E_W[\phi((x-m(W))/\sqrt{v(W)})/\sqrt{v(W)}].}
#' Conditioning on each node gives the weighted sum of normal densities,
#' or of the two normal tails with the same arguments and weights.
#'
#' @section What must not change:
#' Use the conditional SD and the original integration weights.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R`.
#'
#' @param mu_k,sd_k,w_k Node means, standard deviations and masses.
#' @param at Evaluation points.
#' @param need Select density, probability or all fields.
#' @return Density, strict tails and zero atom.
#' @noRd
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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Distribution of a linear combination of simplex shares
#'
#' Builds integration rules for `.ordered_eval_component()`.
#'
#' @section Model and estimand of a projected allocation:
#' For an ordered prior with random fractions \eqn{W} and positive
#' concentrations \eqn{\alpha}, the density in the first \eqn{K-1} fractions is
#' \deqn{p(w)=\frac{\Gamma(\sum_j\alpha_j)}{\prod_j\Gamma(\alpha_j)}\prod_{j=1}^K w_j^{\alpha_j-1},\qquad w_K=1-\sum_{j<K}w_j,\quad w_j>0.}
#' The default has every \eqn{\alpha_j=1}. For increment weights \eqn{c},
#' integrate \eqn{E[g(S)]} with \eqn{S=c^\top W}, for example a conditional
#' density or a tail probability given the shares.
#'
#' @section Derivation:
#' 1. Independent unit-rate gamma variables of shapes \eqn{\alpha_j} divided
#'    by their sum give this density. The transformation from sum \eqn{r}
#'    and shares to gamma variables has Jacobian \eqn{r^{K-1}} and integrates
#'    out \eqn{r} with factor \eqn{\Gamma(\sum_j\alpha_j)}. Add gammas with
#'    equal weights. For distinct sorted `vals` \eqn{v_i} their shapes are
#'    \deqn{A_i=\sum_{j:c_j=v_i}\alpha_j,\qquad S=\sum_{i=1}^m v_i V_i,\qquad V\sim\mathrm{Dirichlet}(A).}
#' 2. One value gives a constant. With two, the upper share is
#'    \eqn{U\sim\mathrm{Beta}(A_2,A_1)}. Map `.beta_quad_nodes()` to
#'    \eqn{v_1+(v_2-v_1)U}, retaining the probability weights.
#' 3. For unit shapes and distinct equally spaced values with step \eqn{h},
#'    the decreasing tail sums \eqn{D_k=\sum_{j>k}W_j} have triangular
#'    Jacobian of absolute value one. Their density is \eqn{(m-1)!} on the
#'    ordered unit cube, that of sorted independent uniforms. Sorting
#'    preserves the sum, so `.irwin_hall_density()` supplies the rule for
#'    \deqn{S=v_1+h\sum_{k=1}^{m-1}D_k.}
#' 4. Otherwise for three values set \eqn{V_1=u,V_2=(1-u)z,V_3=(1-u)(1-z)}.
#'    The Jacobian \eqn{1-u} gives the product density
#'    \deqn{\frac{u^{A_1-1}(1-u)^{A_2+A_3-1}}{B(A_1,A_2+A_3)}\frac{z^{A_2-1}(1-z)^{A_3-1}}{B(A_2,A_3)}.}
#'    Cross `n1` and `n2`, multiply their weights and evaluate the dot product.
#'
#' @section What must not change:
#' Repeated values add concentrations. Only uniform spacings of a flat
#' simplex give the stated sum of independent uniforms.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/ordered-contrast.wl` checks the stick Jacobian and projected
#' moment. `tests/testthat/test-maths-t9.R` checks the projection laws
#' through specialized product integrals that bypass this helper.
#'
#' @param c_vec,alpha Increment weights and matching concentrations.
#' @param n_gl Rule order for two values.
#' @return The rule kind, nodes `s` and masses `w`, or `NULL` if unsupported.
#' @noRd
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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Ordered contributions to a prior contrast
#'
#' Used by `bt_linear_density()` and the probability and partition functions.
#'
#' @section Model and estimand of an ordered contrast:
#' Under `prior_ordered()` each slice has a signed total \eqn{T_j}.
#' Its increments are \eqn{T_j W_{ji}} with fixed or Dirichlet fractions
#' summing to one. A level adds the increments through that level, starting
#' at zero for cumulative coding or including the first increment for
#' cumulative-levels coding. Across ordered factors an increment uses the
#' product of the corresponding fractions. The target is the prior law
#' of the weighted sum of fitted coordinates, conditional on the requested
#' inclusion event. A closed gate sets its ordered effect to zero.
#'
#' @section Derivation:
#' 1. Fold aliases and drop zero weights. For level weights \eqn{b_l},
#'    exchanging the sums gives increment weights \eqn{c_i=\sum_{l\ge i}b_l}
#'    when increment \eqn{i} reaches level \eqn{i}. The plan receives
#'    weights already expressed on fitted coordinates.
#' 2. `bt_ordered_contrast()` sums each fixed axis against its fractions.
#'    A constant coefficient along an axis factors out since the shares sum
#'    to one. With at most one random axis left per slice the result is
#'    \deqn{L=M+\sum_j T_j c_j^\top W_{g(j)},}
#'    where `scalar` represents \eqn{M}, including totals with no remaining
#'    axis. `rand_units` stores each remaining `c_vec` and total.
#' 3. Group by allocation owner `split` in `ordered_groups`. Independent
#'    allocations have distinct owners. Gates and mixture laws are indexed
#'    by scalar and total IDs for `.ordered_linear_probability()`.
#'
#' @section What must not change:
#' All slices of one owner use the same draw. A second unresolved axis
#' within a slice causes a refusal.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-t9.R`.
#'
#' @param model Declared model.
#' @param weights Named coefficients of the contrast.
#' @return Scalar chart, groups, laws and IDs, or `NULL` for a scalar reduction.
#' @noRd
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
  split_counts <- table(unlist(lapply(units, function(u) vapply(u$factors, `[[`, "", "split"))))
  for (u in units) {
    if (u$law$distribution != "ordered") next
    use <- intersect(u$ids, names(w))
    if (!length(use)) next
    reduced <- bt_ordered_contrast(u, w)
    if (length(reduced$unit$factors) > 1L) {
      .model_stop("The prior of this contrast depends on the random allocations of several ordered factors. Test the total or specify fixed shares.",
                  "BayesTools_linear_target_unavailable")
    }
    if (length(reduced$unit$factors)) {
      rand_units[[length(rand_units) + 1L]] <- list(
        unit = reduced$unit,
        c_vec = reduced$weights,
        shared_in_model = as.integer(split_counts[[reduced$unit$split]]) > 1L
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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Product integral near zero for a total separated from zero
#'
#' `.ordered_eval_component()` uses this rule between knots of the share law.
#'
#' @section Model and estimand of the interior product:
#' Let \eqn{L=b+TS} for a fixed offset, a continuous total independent of
#' the Dirichlet projection \eqn{S=c^\top W}, and \eqn{|T|\ge d>0}.
#' The weights straddle zero with no zero knot. For \eqn{y=x-b} with
#' \eqn{|y|<0.9d\min_j|c_j|}, find the density and strict tails at \eqn{x}.
#'
#' @section Derivation:
#' 1. Condition on \eqn{T=t}. Set \eqn{u=F_T(t)} so \eqn{du=f_T(t)dt}.
#'    With \eqn{t(u)=F_T^{-1}(u)} the density is
#'    \deqn{f_L(x)=\int_0^1 f_S(y/t(u))\,\frac{du}{|t(u)|}.}
#'    The lower tail integrates \eqn{F_S(y/t(u))} for positive totals
#'    and its complement for negative totals. Reverse for the upper tail.
#' 2. `eval_w` uses the affine Beta or uniform-sum law of
#'    `.ordered_simplex_nodes()`, dividing densities by the span or step.
#'    For three general values let \eqn{P} be the mass on positive weights.
#'    By gamma aggregation, \eqn{P\sim\mathrm{Beta}(A_+,A_-)} independently
#'    of the within-sign fractions. The side with two weights has upper
#'    fraction `nz$u` with the corresponding two Beta shapes, upper first.
#'    Write `s_pos` and `s_neg` for absolute within-sign averages. Then
#'    \deqn{S=P(s_++s_-)-s_-,\qquad f_S(w)=E\left[\frac{f_P((w+s_-)/(s_++s_-))}{s_++s_-}\right].}
#'    Average the two Beta tails at the same argument without the divisor.
#' 3. Integrate with 32-point rules on `u_pts`, splitting also at a Laplace
#'    location and geometric distances from zero when needed. `inv_abs_t`
#'    supplies the density Jacobian.
#'
#' @section What must not change:
#' The interior condition keeps every `w_vec` between the knots around zero.
#' Keep the sign reversal even though the density uses an absolute value.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R`.
#'
#' @param law_T Continuous total law.
#' @param vals,A Sorted weights and aggregated concentrations.
#' @param c_vec,alpha Original weights and concentrations.
#' @param at Evaluation points.
#' @param fixed_w,fixed_x Factors in the offset dot product.
#' @param need Select density, probability or all fields.
#' @return Density, strict tails and zero atom, or `NULL` if unavailable.
#' @noRd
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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Product integral for equally spaced weights
#'
#' Used by `.ordered_eval_component()` with a flat allocation.
#'
#' @section Model and estimand of the uniform-sum product:
#' For an independent continuous total \eqn{T} and \eqn{n+1} flat Dirichlet
#' shares with weights \eqn{v_1,v_1+h,\ldots,v_1+nh}, \eqn{h>0}, find the
#' density and strict tails of \eqn{L=b+TS} at \eqn{x}, where \eqn{S} is the
#' weighted share sum and \eqn{b} is fixed.
#'
#' @section Derivation:
#' 1. By `.ordered_simplex_nodes()`, \eqn{S=v_1+hX} for an Irwin-Hall
#'    variate of order \eqn{n}. Thus `ih_fs` is \eqn{f_X((s-v_1)/h)/h}.
#'    For `y_raw` \eqn{y=x-b\ne0} use `.ordered_product_s_density()` on
#'    the active intervals and the conditional tails on the whole support.
#'    Split at the integer images `knots`, at \eqn{y/t} for total quantiles,
#'    kinks and bounds, and at zero for sign changes. Interior panels use
#'    24-point rules and singular total ends use 32 points.
#' 2. At zero, a fixed sign of \eqn{S} selects the corresponding tails of
#'    \eqn{T}. Use `.ordered_zero_density_onesign()`. If a terminal weight
#'    is zero, the mass on the others is \eqn{U\sim\mathrm{Beta}(n,1)}.
#'    After reflection if needed, their normalized projection is
#'    \eqn{h(1+X_{n-1})}, with \eqn{X_0=0}. Integrate its reciprocal.
#' 3. For a crossing, opposite signs give the lower tail by independence.
#'    Since \eqn{f_S(0)>0}, conditioning on the total gives
#'    \deqn{f_L(b)=f_S(0)E[1/|T|].}
#'    This diverges if either active side of the total has order at most one.
#'    Otherwise sum the two `.ordered_inv_abs_moment()` integrals.
#'
#' @section What must not change:
#' Integrate tails outside the density intervals too. The scale factor
#' \eqn{1/h} belongs only to the density of the projection.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-t9.R`.
#'
#' @param law_T Continuous total law.
#' @param v1,h,n_ih Lowest weight, spacing and number of spacings.
#' @param at Evaluation points.
#' @param fixed_w,fixed_x Factors in the offset dot product.
#' @param need Select density, probability or all fields.
#' @return Density, strict tails and zero atom.
#' @noRd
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

