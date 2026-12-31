# Resolve the independent scalar coordinates of a functional without
# splitting an ordered total into fictitious independent increments.
bt_linear_coordinates <- function(model, weights) {
  if (!inherits(model, "bt_model") || !is.numeric(weights) || !.valid_ids(names(weights)) ||
      !all(names(weights) %in% names(model$priors)) || any(!is.finite(weights))) {
    .model_stop("Use one weight per declared coefficient.")
  }
  weights <- .fold_aliases(model,weights)
  w <- weights[weights != 0]
  if (!length(w)) .model_stop("The contrast is constant.", "BayesTools_linear_target_unavailable")
  ids <- names(w)
  groups <- model$groups[ids]
  priors <- model$priors[ids]
  nulls <- model$nulls[intersect(ids, names(model$nulls))]
  ordered <- list()
  scale_ids <- null_scale_ids <- character()
  multipliers <- null_multipliers <- numeric()
  for (unit in model$structured$units) {
    use <- intersect(unit$ids, ids)
    if (!length(use)) next
    law <- unit$law
    null <- isTRUE(unit$null)
    if (identical(law$family, "g")) {
      # The marginal prior of one coefficient given the included ones
      G <- model$structured$grams[[as.character(unit$owner)]]
      others <- setdiff(unname(model$groups[rownames(G)]), unit$term)
      if (length(intersect(rownames(G), names(w))) > 1L || any(others %in% names(model$gates))) {
        .model_stop("The prior of this contrast depends on the inclusion of correlated terms.",
                    "BayesTools_linear_target_unavailable")
      }
      scale <- law$multiplier * sqrt(chol2inv(chol(G))[match(unit$ids, rownames(G)), match(unit$ids, rownames(G))])
      if (is.numeric(law$g)) {
        priors[[unit$ids]] <- prior("normal", list(0, sqrt(law$g) * scale))
      } else if (law$g$distribution == "invgamma" && law$g$lower == 0 && law$g$upper == Inf) {
        p <- law$g$parameters
        priors[[unit$ids]] <- prior("t", list(0, sqrt(p$scale / p$shape) * scale, 2 * p$shape))
        scale_ids[unit$ids] <- sprintf("regularization_scale[%d]", unit$owner)
        multipliers[unit$ids] <- scale
      } else {
        .model_stop("The marginal prior of a coefficient needs a fixed g or an untruncated inverse gamma prior.",
                    "BayesTools_linear_target_unavailable")
      }
      next
    }
    if (law$distribution == "regularized" && law$family == "ridge") {
      multiplier <- if (is.null(law$multiplier)) 1 else law$multiplier
      if (is.numeric(law$scale)) {
        reduced <- prior("normal", list(0, law$scale * multiplier))
        if (null) nulls[use] <- list(reduced) else priors[use] <- list(reduced)
        next
      }
      if (law$scale$distribution == "invchi" && law$scale$lower == 0 && law$scale$upper == Inf) {
        p <- law$scale$parameters
        reduced <- prior("t", list(0, p$scale * multiplier, p$df))
        monitor <- sprintf("regularization_scale[%d]", unit$owner)
        if (null) {
          nulls[use] <- list(reduced)
          null_scale_ids[use] <- monitor
          null_multipliers[use] <- multiplier
        } else {
          priors[use] <- list(reduced)
          scale_ids[use] <- monitor
          multipliers[use] <- multiplier
        }
        next
      }
    }
    if (law$distribution != "ordered") {
      if (null) next
      .model_stop("A shared or local random scale needs a joint prior calculation.",
                  "BayesTools_linear_target_unavailable")
    }
    reduced <- bt_ordered_contrast(unit, w)
    multiplier <- reduced$weights
    if (length(reduced$unit$factors)) {
      .model_stop("This ordered contrast depends on the random allocation. Test the total or specify fixed shares.",
                  "BayesTools_linear_target_unavailable")
    }
    id <- unit$total
    ordered[[id]] <- unit
    # Keep the original term's inclusion event even at a fixed zero share.
    # The null in an ordered block is structurally zero when it exists.
    w <- w[!names(w) %in% use]
    w[id] <- multiplier
    groups[id] <- groups[[use[1L]]]
    priors[[id]] <- if (multiplier == 0) prior("point", list(0)) else law$total
    nulls[[id]] <- nulls[[use[1L]]]
  }
  ids <- names(w)
  list(weights = w, groups = groups[ids], priors = priors[ids],
       nulls = nulls[intersect(ids, names(nulls))], ordered = ordered,
       scale_ids = scale_ids, multipliers = multipliers,
       null_scale_ids = null_scale_ids, null_multipliers = null_multipliers)
}

# Uniform interface to density, both strict tails and the point mass.
# Thresholds may be vectorized for integration over another coordinate.
bt_law_probability <- function(law, at, scale = 1, offset = 0) {
  if (inherits(law,"bt_mixture")) {
    components <- lapply(law$laws,bt_law_probability,at=at,scale=scale,offset=offset)
    return(setNames(lapply(names(components[[1L]]),function(field) {
      Reduce(`+`,Map(function(part,w) w*part[[field]],components,law$probability))
    }),names(components[[1L]])))
  }
  if (inherits(law, "budget_law")) {
    if (!.law_scalar(scale) || !.law_scalar(offset) || scale == 0) .ordinate_error("Provide a finite multiplier besides zero and a finite offset.")
    p <- .budget_law_evaluate(law, (at - offset) / scale)
    sides <- if (scale > 0) c("below", "above") else c("above", "below")
    return(list(density = unname(p["density", ]) / abs(scale), below = unname(p[sides[1L], ]), above = unname(p[sides[2L], ]), atom = numeric(length(at))))
  }
  .require_proper(law, "used for a probability")
  context <- .law_context(law)
  if (!is.numeric(at) || !length(at) || anyNA(at) || !.law_scalar(scale) || !.law_scalar(offset)) {
    .ordinate_error("Provide numeric thresholds, a finite multiplier and a finite offset.")
  }
  if (context$point || scale == 0) {
    value <- if (scale == 0) offset else offset + scale * law$lower
    # A point that misses a threshold by the rounding of its terms is on it, as
    # in bt_on_bounds().
    size <- pmax(abs(offset), abs(value), abs(at))
    on <- value == at | is.finite(size) & abs(value - at) <= 1e-12 * size
    return(list(density = numeric(length(at)), below = as.numeric(value < at & !on),
                above = as.numeric(value > at & !on), atom = as.numeric(on)))
  }
  from <- (at - offset) / scale
  density <- exp(.law_log_density(context, from) - log(abs(scale)))
  left <- as.numeric(from >= law$upper)
  right <- as.numeric(from <= law$lower)
  inside <- from > law$lower & from < law$upper
  if (any(inside)) {
    tails <- .law_log_tails(law, from[inside])
    left[inside] <- exp(tails$log_lower)
    right[inside] <- exp(tails$log_upper)
    if (any(!is.finite(left + right) | abs(left + right - 1) > 1e-8)) {
      .ordinate_error("The prior tail probabilities cannot be resolved.")
    }
  }
  list(density = density, below = if (scale > 0) left else right,
       above = if (scale > 0) right else left, atom = numeric(length(at)))
}

.conv_gl_rule <- function(n) {
  j <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(j, j + 1L)] <- j / sqrt(4 * j^2 - 1)
  eig <- eigen(J + t(J), symmetric = TRUE)
  list(x = (eig$values + 1) / 2, w = eig$vectors[1L, ]^2)
}

.conv_end_order <- function(law, side) {
  if (identical(law$distribution, "beta")) {
    if (identical(side, "lower") && law$lower == 0) return(law$parameters$alpha)
    if (identical(side, "upper") && law$upper == 1) return(law$parameters$beta)
  }
  if (identical(law$distribution, "gamma") && identical(side, "lower") && law$lower == 0) {
    return(law$parameters$shape)
  }
  1
}

.conv_log_density <- function(law, ctx, x, d_lo, d_hi) {
  x_clamped <- pmin(law$upper, pmax(law$lower, x))
  ld <- .law_log_density(ctx, x_clamped)
  if (identical(law$distribution, "beta")) {
    a <- law$parameters$alpha
    b <- law$parameters$beta
    c0 <- -lbeta(a, b) - ctx$log_mass
    if (law$lower == 0) {
      use <- is.finite(d_lo) & d_lo > 0 & d_lo < 1e-3
      if (any(use)) ld[use] <- c0 + (a - 1) * log(d_lo[use]) + (b - 1) * log1p(-d_lo[use])
    }
    if (law$upper == 1) {
      use <- is.finite(d_hi) & d_hi > 0 & d_hi < 1e-3
      if (any(use)) ld[use] <- c0 + (a - 1) * log1p(-d_hi[use]) + (b - 1) * log(d_hi[use])
    }
  } else if (identical(law$distribution, "gamma") && law$lower == 0) {
    a <- law$parameters$shape
    rate <- law$parameters$rate
    c0 <- a * log(rate) - lgamma(a) - ctx$log_mass
    use <- is.finite(d_lo) & d_lo > 0 & d_lo < 1e-3
    if (any(use)) ld[use] <- c0 + (a - 1) * log(d_lo[use]) - rate * d_lo[use]
  }
  ld
}

.conv_law_tails <- function(law, ctx, x, scale, d_lo, d_hi) {
  x_clamped <- pmin(law$upper, pmax(law$lower, x))
  p0 <- bt_law_probability(law, x_clamped)
  left <- p0$below
  right <- p0$above
  span_l <- law$upper - law$lower
  if (identical(law$distribution, "beta")) {
    a <- law$parameters$alpha
    b <- law$parameters$beta
    if (law$lower == 0) {
      use <- is.finite(d_lo) & d_lo > 0 & (d_lo < 1e-6 * span_l | x <= 0)
      if (any(use)) {
        lp <- stats::pbeta(d_lo[use], a, b, lower.tail = TRUE, log.p = TRUE) - ctx$log_mass
        left[use] <- pmin(1, exp(lp))
        right[use] <- pmax(0, -expm1(pmin(0, lp)))
      }
    }
    if (law$upper == 1) {
      use <- is.finite(d_hi) & d_hi > 0 & (d_hi < 1e-6 * span_l | x >= 1)
      if (any(use)) {
        lp <- stats::pbeta(d_hi[use], b, a, lower.tail = TRUE, log.p = TRUE) - ctx$log_mass
        right[use] <- pmin(1, exp(lp))
        left[use] <- pmax(0, -expm1(pmin(0, lp)))
      }
    }
  } else if (identical(law$distribution, "gamma") && law$lower == 0) {
    a <- law$parameters$shape
    rate <- law$parameters$rate
    use <- is.finite(d_lo) & d_lo > 0 & (d_lo < 1e-6 * min(1, law$upper) | x <= 0)
    if (any(use)) {
      lp <- stats::pgamma(d_lo[use], a, rate = rate, lower.tail = TRUE, log.p = TRUE) - ctx$log_mass
      left[use] <- pmin(1, exp(lp))
      right[use] <- pmax(0, -expm1(pmin(0, lp)))
    }
  } else if (identical(law$distribution, "uniform")) {
    use_lo <- is.finite(d_lo) & d_lo > 0 & (d_lo < 1e-6 * span_l | x <= law$lower)
    if (any(use_lo)) {
      left[use_lo] <- pmin(1, d_lo[use_lo] / span_l)
      right[use_lo] <- pmax(0, 1 - left[use_lo])
    }
    use_hi <- is.finite(d_hi) & d_hi > 0 & (d_hi < 1e-6 * span_l | x >= law$upper)
    if (any(use_hi)) {
      right[use_hi] <- pmin(1, d_hi[use_hi] / span_l)
      left[use_hi] <- pmax(0, 1 - right[use_hi])
    }
  }
  # Smooth non-singular finite endpoints: preserve tail probabilities at sub-ULP distances.
  handled_lo <- (identical(law$distribution, "beta") && law$lower == 0) ||
    (identical(law$distribution, "gamma") && law$lower == 0) ||
    identical(law$distribution, "uniform")
  handled_hi <- (identical(law$distribution, "beta") && law$upper == 1) ||
    identical(law$distribution, "uniform")
  if (!handled_lo && is.finite(law$lower)) {
    ld_lo <- .law_log_density(ctx, law$lower)
    if (is.finite(ld_lo)) {
      use_lo <- is.finite(d_lo) & d_lo > 0 & (d_lo < 1e-12 * max(1, abs(law$lower)) | x <= law$lower)
      if (any(use_lo)) {
        left[use_lo] <- pmin(1, exp(ld_lo + log(d_lo[use_lo])))
        right[use_lo] <- pmax(0, 1 - left[use_lo])
      }
    }
  }
  if (!handled_hi && is.finite(law$upper)) {
    ld_hi <- .law_log_density(ctx, law$upper)
    if (is.finite(ld_hi)) {
      use_hi <- is.finite(d_hi) & d_hi > 0 & (d_hi < 1e-12 * max(1, abs(law$upper)) | x >= law$upper)
      if (any(use_hi)) {
        right[use_hi] <- pmin(1, exp(ld_hi + log(d_hi[use_hi])))
        left[use_hi] <- pmax(0, 1 - right[use_hi])
      }
    }
  }
  list(below = if (scale > 0) left else right, above = if (scale > 0) right else left)
}

