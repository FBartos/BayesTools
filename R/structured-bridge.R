# Work in the independent variables of the generative model. Shrinkage
# coefficients are standardized Gaussian draws. A K-part simplex is K-1
# independent beta draws of the fraction of the remaining mass. Thus all
# bridge dimensions have normalized scalar priors, with no density on the
# redundant last coordinate or additional Jacobian in the likelihood.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Independent prior coordinates for a structured bridge
#'
#' `bt_bridge()` and its model-specific branches integrate in the coordinates
#' of the prior generators. `.bridge_coefficients()` reverses the map.
#'
#' @section Model and estimand of the structured evidence:
#' Given the active units, write \eqn{u} for their independent sources and
#' \eqn{h(u)} for the coefficients passed to the joint likelihood. The target is
#' \deqn{Z=\int L(y\mid h(u))\prod_j p_j(u_j)\,du.}
#' Each distinct total, allocation and scale occurs once. A fixed source has
#' unit point mass. Unused sources integrate to one.
#'
#' @section Derivation:
#' 1. For a Dirichlet allocation \eqn{p} of length \eqn{K}, set
#'    \eqn{r_j=\sum_{i=j}^K p_i}, \eqn{v_j=p_j/r_j} for \eqn{j<K}.
#'    Thus \eqn{p_j=v_j\prod_{i<j}(1-v_i)} and \eqn{p_K=r_K}.
#'    The derivative of the first \eqn{K-1} shares in the fractions is triangular
#'    with diagonal \eqn{r_j}. In the Dirichlet density of `prior_ordered()`,
#'    each \eqn{1-v_j} occurs in all later shares and all later diagonal entries.
#'    With \eqn{a_j=\alpha_j}, \eqn{b_j=\sum_{i>j}\alpha_i}, this gives
#'    \deqn{p(v)=\prod_{j<K}\frac{v_j^{a_j-1}(1-v_j)^{b_j-1}}{B(a_j,b_j)}.}
#'    The beta constants telescope since \eqn{b_j=a_{j+1}+b_{j+1}} for \eqn{j<K-1}.
#' 2. `values` stores `stored_logits` or \eqn{t_j=\log p_j-\log r_{j+1}}.
#'    Since \eqn{dv_j/dt_j=v_j(1-v_j)}, `.bridge_log_target()` adds
#'    \deqn{a_j\log v_j+b_j\log(1-v_j)-\log B(a_j,b_j).}
#'    `mapping` keeps the `sticks` once per shared allocation. The inverse uses
#'    both logistic tails, then multiplies the indexed shares by the total.
#'    A fixed zero total needs no sticks of its own.
#' 3. For an active Gaussian unit of dimension \eqn{d}, let \eqn{s} be `scale`
#'    including the multiplier from `prior_regularized()`. Set \eqn{R=I},
#'    or for `prior_g()` take \eqn{R^\top R=G} on `open` and
#'    \eqn{s=\sqrt{g}\,m} for multiplier \eqn{m}. The change of variables is
#'    \deqn{z=R\beta/s,\qquad \beta=sR^{-1}z,\qquad |\det D_z\beta|=s^d/\det R.}
#'    This cancels the scale and determinant in the coefficient density,
#'    leaving \eqn{(2\pi)^{-d/2}\exp(-z^\top z/2)}. Squaring the monitored
#'    root recovers `shared_g`. The prior is assigned directly to \eqn{g}.
#' 4. `free` retains the declared scale, slab variance, local and total laws.
#'    The inverse multiplies by the conditional SD or uses `.gram_whiten()`,
#'    then selects `mapping$output` in likelihood order.
#'
#' @section What must not change:
#' Use the active Gram submatrix before inversion. Never score a redundant
#' share or add a physical coefficient Jacobian to the likelihood.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/factor-maps-structured.wl`, `maths/checks/factor-maps.wl`,
#' `tests/testthat/test-maths-factor-maps.R`, `tests/testthat/test-maths-factor-maps-basis.R`
#' and `tests/testthat/test-structured-bridge.R`.
#'
#' @param plan Bound structured prior.
#' @param laws Active laws in output order.
#' @param block Draw matrix including other bridge coordinates.
#' @param physical Draws with the structured monitors.
#' @param active_units Indices retained in this model, by default all units.
#' @return Scalar laws, source draws, the inverse map and the logit identifiers.
#' @noRd
.structured_bridge <- function(plan, laws, block, physical, active_units = NULL) {
  ids <- names(laws)
  if (any(names(plan$monitor) %in% ids)) {
    .bridge_error("A structured monitor overlaps an additional bridge dimension.")
  }
  if (is.null(active_units)) active_units <- seq_along(plan$units)
  active_struct_ids <- unique(unlist(lapply(plan$units[active_units], function(u) u$ids), use.names = FALSE))
  keep <- setdiff(ids, active_struct_ids)
  free <- laws[keep]
  values <- setNames(lapply(keep, function(id) block[, id]), keep)
  mapping <- list(output = ids, ordered = list(), regularized = list(), shared = list())
  active_owners <- unique(unlist(lapply(plan$units[active_units], function(u) {
    if (u$law$distribution != "ordered") as.character(u$owner) else character()
  }), use.names = FALSE))
  for (k in intersect(names(plan$globals), active_owners)) {
    owner <- plan$globals[[k]]
    global <- paste0("regularization_scale[", k, "]")
    if (owner$family == "g") {
      # Independent coordinates of the coefficients that are present
      shared <- paste0("shared_g[", k, "]")
      free[[shared]] <- if (is.numeric(owner$g)) prior("point", list(owner$g)) else owner$g
      values[[shared]] <- if (is.numeric(owner$g)) rep(owner$g, nrow(physical)) else physical[, global]^2
      open <- intersect(rownames(plan$grams[[k]]), active_struct_ids)
      G <- plan$grams[[k]][open, open, drop = FALSE]
      scale <- physical[, global] * owner$multiplier
      if (any(!is.finite(scale) | scale <= 0)) .bridge_error("A shrinkage scale is not representable.")
      z <- .gram_color(physical[, open, drop = FALSE] / scale, G)
      free[open] <- rep(list(prior("normal", list(0, 1))), length(open))
      for (j in seq_along(open)) values[[open[j]]] <- z[, j]
      mapping$shared[[shared]] <- list(ids = open, g = shared, multiplier = owner$multiplier, gram = G)
      next
    }
    free[[global]] <- if (is.numeric(owner$scale)) prior("point", list(owner$scale)) else owner$scale
    values[[global]] <- physical[, global]
    if (!is.null(owner$slab_scale)) {
      slab <- paste0("regularization_slab[", k, "]")
      free[[slab]] <- prior("invgamma", list(owner$slab_df / 2, owner$slab_df * owner$slab_scale^2 / 2))
      values[[slab]] <- physical[, slab]
    }
  }
  for (i in active_units) {
    u <- plan$units[[i]]
    law <- u$law
    if (identical(law$family, "g")) next
    if (law$distribution == "ordered") {
      free[[u$total]] <- law$total
      values[[u$total]] <- physical[, u$total]
      factors <- if (law$total$distribution == "point" && law$total$lower == 0) {
        list(list(at = rep(1L, length(u$ids)), fixed = 0))
      } else u$factors
      for (k in seq_along(factors)) {
        own <- factors[[k]]
        if (!is.null(own$fixed)) next
        sticks <- factors[[k]]$sticks <- own$shares[-length(own$shares)]
        if (!sticks[1L] %in% names(free)) {
          alpha <- plan$allocations[[own$split]]$alpha
          stored_logits <- own$logits
          if (!is.null(stored_logits) && all(stored_logits %in% colnames(physical))) {
            for (j in seq_along(sticks)) {
              tail <- (j + 1L):length(alpha)
              free[[sticks[j]]] <- prior("beta", list(alpha[j], sum(alpha[tail])))
              values[[sticks[j]]] <- physical[, stored_logits[j]]
              mapping$sticks <- c(mapping$sticks, sticks[j])
            }
          } else {
            parts <- physical[, own$shares, drop = FALSE]
            if (any(!is.finite(parts) | parts <= 0) || any(abs(rowSums(parts) - 1) > 1e-10)) {
              .bridge_error("Ordered shares need to be strictly inside the simplex.")
            }
            for (j in seq_along(sticks)) {
              tail <- (j + 1L):length(alpha)
              free[[sticks[j]]] <- prior("beta", list(alpha[j], sum(alpha[tail])))
              values[[sticks[j]]] <- log(parts[, j]) - log(rowSums(parts[, tail, drop = FALSE]))
              mapping$sticks <- c(mapping$sticks, sticks[j])
            }
          }
        }
      }
      mapping$ordered[[u$total]] <- list(ids = u$ids, total = u$total, factors = factors)
    } else {
      global <- sprintf("regularization_scale[%d]", u$owner)
      local <- slab <- NULL
      scale <- values[[global]]
      if (law$family != "ridge") {
        local <- sprintf("regularization_local[%d]", i)
        free[[local]] <- if (law$family == "lasso") {
          prior("gamma", list((length(u$ids) + 1) / 2, .5))
        } else prior("cauchy", list(0, 1), list(0, Inf))
        values[[local]] <- physical[, local]
        scale <- scale * if (law$family == "lasso") sqrt(values[[local]]) else values[[local]]
        if (!is.null(law$slab_scale)) {
          slab <- sprintf("regularization_slab[%d]", u$owner)
          scale <- 1 / sqrt(1 / values[[slab]] + scale^-2)
        }
      }
      scale <- scale * law$multiplier
      if (any(!is.finite(scale) | scale <= 0)) .bridge_error("A shrinkage scale is not representable.")
      for (id in u$ids) {
        free[[id]] <- prior("normal", list(0, 1))
        values[[id]] <- physical[, id] / scale
      }
      mapping$regularized[[u$ids[1L]]] <- list(ids = u$ids, global = global, local = local, multiplier = law$multiplier,
                                               lasso = law$family == "lasso", slab = slab)
    }
  }
  result <- do.call(cbind, unname(values[names(free)]))
  colnames(result) <- names(free)
  list(laws = free, block = result, mapping = mapping, logits=mapping$sticks)
}

# See `.structured_bridge()` for the inverse map from independent sources.
.bridge_coefficients <- function(x, mapping) {
  for (unit in mapping$ordered) {
    value <- x[[unit$total]]
    for (own in unit$factors) {
      shares <- own$fixed
      if (is.null(shares)) {
        fractions <- x[own$sticks]
        shares <- c(stats::plogis(fractions), 1) * cumprod(c(1, stats::plogis(-fractions)))
      }
      value <- value * shares[own$at]
    }
    x[unit$ids] <- value
  }
  for (unit in mapping$regularized) {
    scale <- x[[unit$global]]
    if (!is.null(unit$local)) {
      local <- x[[unit$local]]
      scale <- scale * if (unit$lasso) sqrt(local) else local
      if (!is.null(unit$slab)) scale <- 1 / sqrt(1 / x[[unit$slab]] + scale^-2)
    }
    x[unit$ids] <- x[unit$ids] * (scale * unit$multiplier)
  }
  for (unit in mapping$shared) {
    x[unit$ids] <- .gram_whiten(t(x[unit$ids]), unit$gram) * (sqrt(x[[unit$g]]) * unit$multiplier)
  }
  x[mapping$output]
}
