# Work in the independent variables of the generative model. Shrinkage
# coefficients are standardized Gaussian draws. A K-part simplex is K-1
# independent beta draws of the fraction of the remaining mass. Thus all
# bridge dimensions have normalized scalar priors, with no density on the
# redundant last coordinate or additional Jacobian in the likelihood.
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
