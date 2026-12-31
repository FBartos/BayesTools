# An ungated constant shifts a projection without opening its population.
# A gated point alternative still carries information about inclusion.
.linear_contributors <- function(model, weights) {
  ids <- names(weights)[weights != 0]
  keys <- unname(model$groups[ids])
  variable <- vapply(ids, function(id) {
    if (id %in% model$structured$ids) return(!model$structured$atom[[id]])
    model$priors[[id]]$distribution != "point"
  }, logical(1))
  unique(.deciding_gates(model, keys[variable | keys %in% names(model$gates)]))
}

# A term of a divided total without a gate is included with the total.
.deciding_gates <- function(model, keys) {
  budget <- model$structured$budget
  if (!is.null(budget) && budget$id %in% names(model$gates)) {
    keys[keys %in% setdiff(names(budget$terms), names(model$gates))] <- budget$id
  }
  keys
}

# Reduce a contrast to its nonzero coordinates before enumerating any gates.
# The resulting law is an exact mixture of affine Normal or constant terms.
# The inclusion of a term that divides a total needs an open total. With
# 'range', the states include every gate that changes the range of a part
# of a divided total. This only matters if the total stays away from zero.
.linear_states <- function(model, weights, conditional = TRUE, event = NULL, range = FALSE) {
  if (!inherits(model, "bt_model") || !is.numeric(weights) || !.valid_ids(names(weights)) ||
      !all(names(weights) %in% names(model$priors)) || any(!is.finite(weights))) {
    .model_stop("Use one weight per declared coefficient.")
  }
  opens <- .event_groups(model, weights, event)
  weights <- .fold_aliases(model,weights)
  weights <- weights[weights != 0]
  if (!length(weights)) .model_stop("The contrast is constant.", "BayesTools_linear_target_unavailable")
  groups <- model$groups[names(weights)]
  active <- unique(c(unname(groups), if (conditional) opens))
  budget <- model$structured$budget
  if (any(active %in% names(budget$terms))) active <- union(active, intersect(budget$id, names(model$gates)))
  if (range && any(names(weights) %in% budget$ids) && budget$total$lower > 0) {
    # Without the states of all terms, the range is that of all states together. It is
    # the same as long as another term can take a part of the total.
    all <- union(active, intersect(c(names(budget$terms), budget$id), names(model$gates)))
    if (length(setdiff(intersect(all, names(model$gates)), budget$id)) <= 14L) active <- all
  }
  gated <- intersect(active, names(model$gates))
  # The total closes its terms and thus adds one state.
  if (length(setdiff(gated, budget$id)) > 14L) .model_stop("This request requires more than 16384 component laws.")
  components <- seq_len(2^length(gated))
  open <- matrix(TRUE, length(components), length(active), dimnames = list(NULL, active))
  for (i in seq_along(gated)) open[, gated[i]] <- bitwAnd(components - 1L, bitwShiftL(1L, i - 1L)) != 0L
  probability <- exp(.gate_log_mass(model, open[, gated, drop = FALSE]))
  if (!is.null(budget)) open <- .budget_events(budget, open)
  keep <- if (!conditional || !length(opens)) rep(TRUE, nrow(open)) else rowSums(open[, opens, drop = FALSE]) > 0
  keep <- keep & probability > 0
  if (!any(keep)) .model_stop("The contrast has no eligible prior population.")
  open <- open[keep, , drop = FALSE]
  probability <- probability[keep] / sum(probability[keep])
  if (!is.null(budget) && budget$id %in% gated) {
    # All states with a closed total are alike. The gated terms identify a state.
    key <- drop(open[, gated, drop = FALSE] %*% 2^(seq_along(gated) - 1))
    first <- !duplicated(key)
    probability <- as.vector(rowsum(probability, match(key, key[first])))
    open <- open[first, , drop = FALSE]
  }
  list(weights = weights, groups = groups, open = open, probability = probability)
}

# The support of the continuous part of a contrast, or with 'at' the connected
# part of it around a point. Without 'connected', the outer range of all parts.
# With 'effects', the weights are those of the
# effects of the coefficients, as in bt_effect_probability().
bt_continuous_support <- function(model, weights, conditional = FALSE, event = NULL, at = NULL, effects = FALSE, connected = TRUE) {
  if (effects) {
    effect <- .effect_parts(model, weights, conditional, event)
    if (isTRUE(effect$constant)) .model_stop("There is no continuous component.")
    weights <- effect$weights
    conditional <- effect$conditional
  }
  if (!effects || is.null(effect$source)) {
    limits <- .linear_limits(model, .linear_states(model, weights, conditional, event, range = connected || !is.null(at)))
  } else {
    whole <- effect$parts[1L, ] + effect$probe * effect$parts[2L, ]
    states <- if (length(whole)) .linear_states(model, whole, conditional, event, range = connected || !is.null(at))
    ends <- function(weights, shift) bt_add_constants(if (length(whole)) .linear_limits(model, states, weights) else matrix(0, 1L, 2L), shift)
    # Every end is an extreme of linear functions of the multiplier, and thus
    # at one of its bounds. Without a bound, only the sign of a slope matters.
    scales <- c(effect$law$lower, effect$law$upper)
    limits <- lapply(unique(c(scales, min(max(0, scales[1L]), scales[2L]))), function(scale) {
      if (is.finite(scale)) return(ends(bt_add_constants(effect$parts[1L, ], scale * effect$parts[2L, ]), scale * effect$direct))
      slope <- ends(sign(scale) * effect$parts[2L, ], sign(scale) * effect$direct)
      cbind(ifelse(slope[, 1L] < 0, -Inf, Inf), ifelse(slope[, 2L] > 0, Inf, -Inf))
    })
    limits <- cbind(do.call(pmin, lapply(limits, function(x) x[, 1L])), do.call(pmax, lapply(limits, function(x) x[, 2L])))
  }
  .connected_support(limits, at, connected)
}

# The union of intervals, which must be one interval, or the part of it around a point
.connected_support <- function(limits, at = NULL, connected = TRUE) {
  limits <- limits[limits[, 1L] < limits[, 2L], , drop = FALSE]
  if (!nrow(limits)) .model_stop("There is no continuous component.")
  limits <- limits[order(limits[, 1L]), , drop = FALSE]
  # Intervals that meet can miss each other by rounding: 0.1 + 0.2 is not 0.3.
  least <- 1e-12 * max(0, abs(limits[is.finite(limits)]))
  part  <- cumsum(c(TRUE, limits[-1L, 1L] - cummax(limits[, 2L])[-nrow(limits)] > least))
  parts <- cbind(tapply(limits[, 1L], part, min), tapply(limits[, 2L], part, max))
  if (is.null(at)) {
    if (!connected) return(range(parts))
    if (nrow(parts) > 1L) .model_stop("A single kernel cannot represent this disconnected continuous support.")
    return(as.vector(parts))
  }
  on <- bt_on_bounds(at, parts)
  parts <- parts[parts[, 1L] <= on & parts[, 2L] >= on, , drop = FALSE]
  if (!nrow(parts)) .model_stop("The point is outside of the continuous support.")
  # A rounded bound does not exclude the point.
  c(min(parts[1L, 1L], at), max(parts[1L, 2L], at))
}

# Terms that cancel can leave a rounding error: 3 * 0.1 - 0.3 is not 0.
bt_add_constants <- function(x, y) {
  sum <- x + y
  sum[is.finite(sum) & abs(sum) <= 1e-12 * abs(y)] <- 0
  sum
}

# The ends of every component of a contrast. Other weights of the same
# coefficients give the ends of a part of it.
.linear_limits <- function(model, parts, weights = parts$weights) {
  weights <- weights[names(parts$weights)]
  ordered <- .structured_limits(model, replace(parts, "weights", list(weights[weights != 0])))
  # A point separated from a continuous component cannot extend its
  # support. Expand only active laws after applying the inclusion event.
  budget <- model$structured$budget
  shared <- intersect(names(weights)[weights != 0], budget$ids)
  ids <- setdiff(names(parts$weights), c(ordered$ids, budget$ids))
  intervals <- lapply(seq_len(nrow(parts$open)),function(row) {
    origin <- rbind(c(ordered$lower[row],ordered$upper[row]))
    if (length(shared)) {
      ranges <- .budget_range(budget, weights[shared], parts$open[row, ])
      origin <- bt_add_constants(origin[rep(1L, nrow(ranges)), , drop = FALSE], ranges)
    }
    if (!length(ids)) return(origin)
    active <- lapply(ids,function(id) {
      if (parts$open[row,parts$groups[[id]]]) model$priors[[id]] else model$nulls[[id]]
    })
    do.call(rbind,lapply(bt_components(active),function(case) {
      bounds <- origin
      for (j in seq_along(ids)) {
        id <- ids[j]
        if (weights[[id]] == 0) next
        law <- case$laws[[j]]
        support <- if (inherits(law,"structured_law")) model$structured$bounds[id,] else c(law$lower,law$upper)
        bounds <- bt_add_constants(bounds, matrix(range(weights[[id]] * support), nrow(bounds), 2L, byrow = TRUE))
      }
      bounds
    }))
  })
  do.call(rbind,intervals)
}

bt_linear_law <- function(model, weights, conditional = TRUE, event = NULL) {
  parts <- .linear_states(model, weights, conditional, event)
  weights <- parts$weights
  groups <- parts$groups
  open <- parts$open
  probability <- parts$probability
  if (any(names(weights) %in% model$structured$budget$ids)) {
    .model_stop("This linear law requires point or untruncated Normal coefficients.", "BayesTools_linear_target_unavailable")
  }
  pieces <- lapply(seq_len(nrow(open)),function(row) {
    laws <- lapply(names(weights),function(id) {
      if (open[row,groups[[id]]]) model$priors[[id]] else model$nulls[[id]]
    })
    do.call(rbind,lapply(bt_components(laws),function(case) {
      locs <- numeric(length(weights))
      variance <- 0
      for (j in seq_along(weights)) {
        law <- case$laws[[j]]
        p <- law$parameters
        if (law$distribution=="point") {
          locs[j] <- p$location
        } else if (law$distribution=="normal" && law$lower == -Inf && law$upper == Inf) {
          locs[j] <- p$mean
          variance <- variance + (weights[[j]]*p$sd)^2
        } else {
          .model_stop("This linear law requires point or untruncated Normal coefficients.",
                      "BayesTools_linear_target_unavailable")
        }
      }
      center <- .exact_dot_vec(weights, locs)
      c(probability=probability[row]*case$probability,mean=center,sd=sqrt(variance))
    }))
  })
  as.data.frame(do.call(rbind,pieces))
}

bt_test <- function(fit, weights, relation, threshold = 0, conditional = TRUE, event = NULL) {
  .require_fit(fit)
  if (!relation %in% c("=", ">", "<") || !is.numeric(threshold) ||
      length(threshold) != 1L || !is.finite(threshold)) .model_stop("Invalid linear test.")
  law <- bt_linear_law(fit$model, weights, conditional, event)
  projection <- bt_project(fit, matrix(weights, nrow = 1L, dimnames = list(NULL, names(weights))),
                           conditional = conditional, event = event)
  x <- as.numeric(projection$values)
  if (relation == "=") {
    if (any(law$sd == 0)) {
      .model_stop("A point-null density comparison requires an atom-free contrast. Resolve its inclusion first.",
                  "BayesTools_linear_target_unavailable")
    }
    if (!isTRUE(stats::sd(x) > 0)) .model_stop("Constant draws cannot estimate a continuous density.")
    prior <- sum(law$probability * stats::dnorm(threshold, law$mean, law$sd))
    posterior <- exp(bt_draws_log_density(x, threshold))
    if (min(prior, posterior) <= 0) .model_stop("Insufficient density at the requested null.")
    log_bf <- log(prior) - log(posterior)
  } else {
    in_region <- if (relation == ">") function(x) x > threshold else function(x) x < threshold
    probability <- as.numeric(in_region(law$mean))
    continuous <- law$sd > 0
    probability[continuous] <- stats::pnorm(threshold, law$mean[continuous], law$sd[continuous],
                                            lower.tail = relation == "<")
    prior <- sum(law$probability * probability)
    posterior <- mean(in_region(x))
    if (any(c(prior, posterior) %in% c(0, 1))) .model_stop("Both regions need prior and posterior support.")
    log_bf <- stats::qlogis(posterior) - stats::qlogis(prior)
  }
  list(log_bf = log_bf, prior = prior, posterior = posterior, rows = projection$rows,
       event = projection$event, groups = if (is.null(event)) .linear_contributors(fit$model, weights) else .event_groups(fit$model, weights, event))
}

# Coefficients sharing a source describe one random variable. Combine
# their weights before classifying cancellation or propagating variance.
.fold_aliases <- function(model, weights) {
  if (!length(model$aliases)) return(weights)
  vector <- is.null(dim(weights))
  if (vector) weights <- matrix(weights,nrow=1L,dimnames=list(NULL,names(weights)))
  for (key in intersect(colnames(weights), names(model$aliases))) {
    owner <- model$aliases[[key]]
    if (owner %in% colnames(weights)) {
      weights[,owner] <- weights[,owner] + weights[,key]
      weights[,key] <- 0
    } else colnames(weights)[match(key,colnames(weights))] <- owner
  }
  if (!all(is.finite(weights))) .model_stop("The combined weight cannot be represented.")
  if (vector) setNames(as.numeric(weights),colnames(weights)) else weights
}

# The groups that open a contrast: the contributing ones, or those of 'event'.
# An ungated constant does not open anything. Without a group, every model counts.
.event_groups <- function(model, weights, event = NULL) {
  if (is.null(event)) return(.linear_contributors(model, .fold_aliases(model, weights)))
  if (!is.character(event) || !length(event) || anyNA(event)) .model_stop("Unknown inclusion event.")
  shared <- event %in% names(model$aliases)
  event[shared] <- vapply(model$aliases[event[shared]], function(id) unname(model$groups[[id]]), "")
  if (!all(event %in% c(model$groups, names(model$inclusion)))) .model_stop("Unknown inclusion event.")
  own <- setdiff(names(model$groups)[model$groups %in% event], names(model$aliases))
  event <- .deciding_gates(model, event)
  unique(event[event %in% c(names(model$gates), .linear_contributors(model, setNames(rep(1, length(own)), own)))])
}
