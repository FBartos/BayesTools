.reduce_linear_component <- function(laws, w, on, chart) {
  if (any(vapply(laws, inherits, logical(1), "structured_law"))) {
    .model_stop("The null shrinkage law needs a joint prior calculation.",
                "BayesTools_linear_target_unavailable")
  }
  fixed <- vapply(laws, function(law) law$distribution == "point", logical(1))
  fixed_w <- w[fixed]
  fixed_x <- vapply(laws[fixed], function(law) law$parameters$location, numeric(1))
  offset <- .exact_dot_vec(fixed_w, fixed_x)
  if (all(fixed)) return(list(point = TRUE, offset = offset))
  laws <- laws[!fixed]
  active <- w[!fixed]
  # A single random scale shared by several normal coefficients yields
  # one Student t projection. Combining independent t draws here would
  # destroy the induced dependence.
  keys <- names(active)
  owners <- chart$scale_ids[keys]
  null <- !on[!fixed]
  owners[null] <- chart$null_scale_ids[keys[null]]
  gaussian <- vapply(laws, function(law) law$distribution == "normal" &&
    law$lower == -Inf && law$upper == Inf, logical(1))
  owners[gaussian] <- "gaussian"
  for (owner in unique(owners[!is.na(owners)])) {
    group <- which(owners == owner)
    if (length(group) == 1L) next
    index <- group[1L]
    if (owner == "gaussian") {
      mu <- vapply(laws[group], function(law) law$parameters$mean, 0)
      sd <- vapply(laws[group], function(law) law$parameters$sd, 0)
      reduced <- prior("normal", list(sum(active[group] * mu), sqrt(sum((active[group] * sd)^2))))
    } else {
      sd <- vapply(laws[group], function(law) law$parameters$scale, 0)
      reduced <- prior("t", list(0, sqrt(sum((active[group] * sd)^2)), laws[[index]]$parameters$df))
    }
    laws[[index]] <- reduced
    active[index] <- 1
    active[group[-1L]] <- 0
  }
  laws <- laws[active != 0]
  active <- active[active != 0]
  list(point = FALSE, offset = offset, fixed_w = fixed_w, fixed_x = fixed_x,
       laws = laws, active = active)
}

# Evaluate a single continuous law plus exact fixed coordinates without
# losing sub-ULP endpoint distances to rounded at - offset subtraction.
.single_law_probability <- function(law, scale, at, fixed_w = numeric(0), fixed_x = numeric(0)) {
  if (inherits(law, "bt_mixture")) {
    components <- lapply(law$laws, .single_law_probability, scale = scale, at = at,
                         fixed_w = fixed_w, fixed_x = fixed_x)
    return(setNames(lapply(names(components[[1L]]), function(field) {
      Reduce(`+`, Map(function(part, w) w * part[[field]], components, law$probability))
    }), names(components[[1L]])))
  }
  if (!length(fixed_w)) {
    return(bt_law_probability(law, at, scale, 0))
  }
  ctx <- .law_context(law)
  offset <- .exact_dot_vec(fixed_w, fixed_x)
  if (ctx$point || scale == 0) {
    return(bt_law_probability(law, at, scale, offset))
  }
  n <- length(at)
  dens <- left <- right <- numeric(n)
  fw_u <- unname(fixed_w)
  fx_u <- unname(fixed_x)
  log_abs_s <- log(abs(scale))
  for (i in seq_len(n)) {
    t_i <- at[i]
    if (!is.finite(t_i)) {
      dens[i] <- 0
      left[i] <- as.numeric(if (scale > 0) t_i > 0 else t_i < 0)
      right[i] <- 1 - left[i]
      next
    }
    d_lo <- if (is.finite(law$lower)) {
      -.exact_sum_prods(c(scale, fw_u, -1), c(law$lower, fx_u, t_i)) / scale
    } else Inf
    d_hi <- if (is.finite(law$upper)) {
      .exact_sum_prods(c(scale, fw_u, -1), c(law$upper, fx_u, t_i)) / scale
    } else Inf
    if (is.finite(law$lower) && d_lo <= 0) {
      dens[i] <- if (d_lo == 0) exp(.law_log_density(ctx, law$lower) - log_abs_s) else 0
      left[i] <- 0
      right[i] <- 1
    } else if (is.finite(law$upper) && d_hi <= 0) {
      dens[i] <- if (d_hi == 0) exp(.law_log_density(ctx, law$upper) - log_abs_s) else 0
      left[i] <- 1
      right[i] <- 0
    } else {
      from_i <- (t_i - offset) / scale
      dens[i] <- exp(.conv_log_density(law, ctx, from_i, d_lo, d_hi) - log_abs_s)
      tails_i <- .conv_law_tails(law, ctx, from_i, 1, d_lo, d_hi)
      left[i] <- tails_i$below
      right[i] <- tails_i$above
    }
  }
  list(density = dens, below = if (scale > 0) left else right,
       above = if (scale > 0) right else left, atom = numeric(n))
}

.deterministic_law_location <- function(law) {
  if (identical(law$distribution, "point")) return(law$parameters$location)
  if (inherits(law, "bt_mixture")) {
    active <- law$laws[law$probability > 0]
    if (!length(active)) return(NULL)
    locs <- lapply(active, .deterministic_law_location)
    if (any(vapply(locs, is.null, logical(1)))) return(NULL)
    first <- locs[[1L]]
    if (all(vapply(locs, identical, logical(1), first))) return(first)
  }
  NULL
}

# Evaluate the mixed prior on its actual support. A sign reversal changes
# the tail, a scale change changes the density, and neither changes atom mass.
bt_linear_probability <- function(model, weights, at, conditional = TRUE, event = NULL) {
  if (!is.numeric(at) || length(at) != 1L || !is.finite(at)) .ordinate_error("Expected a finite threshold.")
  states <- .linear_states(model, weights, conditional, event)
  plan <- .linear_projection_plan(model, states$weights)
  if (!is.null(plan)) return(.ordered_linear_probability(model, states, plan, at))
  chart <- bt_linear_coordinates(model, states$weights)
  w <- chart$weights
  ids <- names(w)
  component <- function(j) {
    on <- states$open[j, chart$groups[ids]]
    laws <- lapply(seq_along(w), function(k) {
      if (on[k]) chart$priors[[ids[k]]] else chart$nulls[[ids[k]]]
    })
    evaluate <- function(laws) {
      red <- .reduce_linear_component(laws, w, on, chart)
      if (red$point) {
        return(c(density = 0, below = as.numeric(red$offset < at), above = as.numeric(red$offset > at),
                 atom = as.numeric(red$offset == at)))
      }
      if (length(red$laws) == 1L) {
        return(unlist(.single_law_probability(red$laws[[1L]], unname(red$active), at,
                                              red$fixed_w, red$fixed_x), use.names = TRUE))
      }
      if (length(red$laws) == 2L) {
        return(.convolve_pair(red$laws, red$active, at, fixed_w = red$fixed_w, fixed_x = red$fixed_x))
      }
      .model_stop("This combination requires a higher-dimensional prior integral.",
                  "BayesTools_linear_target_unavailable")
    }
    Reduce(`+`, lapply(bt_components(laws), function(case) case$probability * evaluate(case$laws)))
  }
  values <- vapply(seq_len(nrow(states$open)), component, numeric(4))
  as.list(drop(values %*% states$probability))
}

.partition_cells <- function(bel_v, abv_v, atm_v) {
  m <- length(bel_v)
  if (m == 0L) return(1)
  if (any(!is.finite(bel_v)) || any(!is.finite(abv_v)) || any(!is.finite(atm_v)) ||
      any(bel_v < -1e-9 | bel_v > 1 + 1e-9) ||
      any(abv_v < -1e-9 | abv_v > 1 + 1e-9) ||
      any(atm_v < -1e-9 | atm_v > 1 + 1e-9) ||
      any(abs(bel_v + abv_v + atm_v - 1) > 1e-5)) {
    .ordinate_error("The prior partition probabilities could not be resolved consistently.")
  }
  mass <- numeric(2L * m + 1L)
  mass[1L] <- max(0, bel_v[1L])
  for (i in seq_len(m)) {
    mass[2L * i] <- max(0, atm_v[i])
    if (i < m) {
      left_diff <- bel_v[i + 1L] - (bel_v[i] + atm_v[i])
      right_diff <- abv_v[i] - (abv_v[i + 1L] + atm_v[i + 1L])
      if (left_diff < -1e-5 || right_diff < -1e-5) {
        .ordinate_error("The prior partition probabilities are not monotone across thresholds.")
      }
      cell <- if (abv_v[i] < bel_v[i + 1L]) right_diff else left_diff
      mass[2L * i + 1L] <- max(0, cell)
    }
  }
  mass[2L * m + 1L] <- max(0, abv_v[m])
  if (abs(sum(mass) - 1) > 1e-5) {
    .ordinate_error("The prior partition probabilities do not sum to one.")
  }
  mass
}

# Compute exact 2*m + 1 disjoint cell probabilities (-Inf, t_1), {t_1}, ..., (t_m, Inf)
# inside each atomic gate/mixture component before applying mixture weights.
# When separate_atoms = TRUE, return continuous cell masses and discrete point-mass
# states separately so callers combining differently scaled leaves can evaluate each
# structural atom in each leaf's original coordinates.
bt_linear_partition <- function(model, weights, thresholds, conditional = TRUE, event = NULL,
                                separate_atoms = FALSE, eval_weights = NULL) {
  if (!is.numeric(thresholds) || any(!is.finite(thresholds))) {
    .ordinate_error("Expected finite numeric thresholds.")
  }
  if (!is.logical(separate_atoms) || length(separate_atoms) != 1L || is.na(separate_atoms)) {
    .ordinate_error("Expected a logical flag for separate_atoms.")
  }
  if (!is.null(eval_weights) && !is.list(eval_weights)) {
    .ordinate_error("Expected a list of named weight vectors for eval_weights.")
  }
  m <- length(thresholds)
  if (m == 0L && !separate_atoms) return(1)
  if (m > 1L && any(diff(thresholds) <= 0)) {
    .ordinate_error("Expected strictly increasing thresholds.")
  }
  states <- .linear_states(model, weights, conditional, event)
  plan <- .linear_projection_plan(model, states$weights)
  if (!is.null(plan)) {
    return(.ordered_linear_partition(model, states, plan, thresholds,
                                     separate_atoms = separate_atoms,
                                     eval_weights = eval_weights))
  }
  chart <- bt_linear_coordinates(model, states$weights)
  w <- chart$weights
  ids <- names(w)
  leaf_charts <- if (!is.null(eval_weights)) {
    lapply(eval_weights, function(ew) bt_linear_coordinates(model, ew))
  }
  resolve_eval_coord <- function(lc, cid, open_row, locs) {
    if (cid %in% ids && !(cid %in% names(chart$ordered) && w[[cid]] == 0)) {
      return(locs[[cid]])
    }
    g_id <- lc$groups[[cid]]
    if (g_id %in% names(open_row)) {
      loc_c <- .deterministic_law_location(if (open_row[[g_id]]) lc$priors[[cid]] else lc$nulls[[cid]])
      if (!is.null(loc_c)) return(loc_c)
    } else if (!(g_id %in% names(model$gates))) {
      loc_c <- .deterministic_law_location(lc$priors[[cid]])
      if (!is.null(loc_c)) return(loc_c)
    } else {
      loc_on <- .deterministic_law_location(lc$priors[[cid]])
      loc_off <- .deterministic_law_location(lc$nulls[[cid]])
      if (!is.null(loc_on) && !is.null(loc_off) && identical(loc_on, loc_off)) {
        return(loc_on)
      }
    }
    .ordinate_error("An eval_weights contrast is not deterministic at a reference atom.")
  }
  mass <- numeric(2L * m + 1L)
  atoms <- list()
  for (j in seq_len(nrow(states$open))) {
    open_row <- setNames(as.logical(states$open[j, ]), colnames(states$open))
    on <- open_row[chart$groups[ids]]
    laws <- lapply(seq_along(w), function(k) {
      if (on[k]) chart$priors[[ids[k]]] else chart$nulls[[ids[k]]]
    })
    for (case in bt_components(laws)) {
      wt <- states$probability[j] * case$probability
      if (wt <= 0) next
      red <- .reduce_linear_component(case$laws, w, on, chart)
      if (red$point) {
        if (separate_atoms) {
          locs <- setNames(vapply(case$laws, function(law) law$parameters$location, numeric(1)), ids)
          entry <- list(probability = wt, locations = locs)
          if (!is.null(leaf_charts)) {
            entry$values <- vapply(leaf_charts, function(lc) {
              wi <- lc$weights
              active_wi <- wi[wi != 0]
              if (!length(active_wi)) return(0)
              coord_vals <- vapply(names(active_wi), resolve_eval_coord, numeric(1),
                                   lc = lc, open_row = open_row, locs = locs)
              .exact_dot_vec(active_wi, coord_vals)
            }, numeric(1))
          }
          atoms[[length(atoms) + 1L]] <- entry
        } else {
          mass <- mass + wt * .partition_cells(
            as.numeric(red$offset < thresholds),
            as.numeric(red$offset > thresholds),
            as.numeric(red$offset == thresholds)
          )
        }
      } else if (m == 0L) {
        mass[1L] <- mass[1L] + wt
      } else if (length(red$laws) > 2L) {
        .model_stop("This combination requires a higher-dimensional prior integral.",
                    "BayesTools_linear_target_unavailable")
      } else if (length(red$laws) == 1L) {
        p <- .single_law_probability(red$laws[[1L]], unname(red$active), thresholds,
                                     red$fixed_w, red$fixed_x)
        mass <- mass + wt * .partition_cells(p$below, p$above, p$atom)
      } else {
        bel_v <- abv_v <- numeric(m)
        for (i in seq_len(m)) {
          p <- .convolve_pair(red$laws, red$active, thresholds[i], need = "probability",
                              fixed_w = red$fixed_w, fixed_x = red$fixed_x)
          bel_v[i] <- p[["below"]]
          abv_v[i] <- p[["above"]]
        }
        mass <- mass + wt * .partition_cells(bel_v, abv_v, numeric(m))
      }
    }
  }
  if (separate_atoms) return(list(continuous = mass, atoms = atoms))
  mass
}

# The same for the effects of the coefficients, which are multiples of their
# coordinates. One parameter, such as a residual SD, may multiply some of them
# and be a part of the contrast itself.
bt_effect_probability <- function(model, weights, at, conditional = TRUE, nodes = 10L) {
  if (!inherits(model, "bt_model")) .model_stop("Expected a compiled model.")
  if (!is.numeric(weights) || !.valid_ids(names(weights))) .ordinate_error("Supply weights named by coefficients.")
  if (!.draw_integer(nodes, 4L)) .ordinate_error("Use at least four quadrature nodes per panel.")
  weights <- weights[weights != 0]
  modifiers <- model$modifiers[intersect(names(weights), names(model$modifiers))]
  scaled <- vapply(modifiers, is.character, NA)
  fixed <- names(modifiers)[!scaled]
  weights[fixed] <- weights[fixed] * unlist(modifiers[fixed])
  scaled <- names(modifiers)[scaled]
  if (!length(scaled)) return(bt_linear_probability(model, weights, at, conditional))
  source <- unique(vapply(modifiers[scaled], function(id) if (id %in% names(model$aliases)) model$aliases[[id]] else id, ""))
  law <- if (length(source) == 1L && !source %in% names(model$gates)) model$priors[[source]]
  if (!inherits(law, "bt_law") || inherits(law, "bt_mixture")) {
    .model_stop("The effects need one multiplier with a prior of its own.", "BayesTools_linear_target_unavailable")
  }
  # The contrast is a sum of a part without and a part with the multiplier.
  own <- names(weights) %in% scaled
  parts <- rbind(ifelse(own, 0, weights), ifelse(own, weights, 0))
  dimnames(parts) <- list(NULL, names(weights))
  parts <- .fold_aliases(model, parts)
  direct <- if (source %in% colnames(parts)) parts[1L, source] else 0
  parts <- parts[, colnames(parts) != source & colSums(parts != 0) > 0, drop = FALSE]
  if (direct != 0) conditional <- FALSE   # The multiplier is in every model.
  constant <- function(gap) c(density = 0, below = gap > 0, above = gap < 0, atom = gap == 0)
  given <- function(scale) {
    now <- parts[1L, ] + scale * parts[2L, ]
    unit <- max(abs(now))
    if (unit == 0) return(constant(at - direct * scale))
    far <- (at - direct * scale) / unit
    # Convolutions do not resolve millions of units away, where nothing is left.
    tryCatch(unlist(bt_linear_probability(model, now / unit, far, conditional)) * c(1 / unit, 1, 1, 1),
             bt_ordinate_error = function(e) if (abs(far) < 1e6) stop(e) else constant(far))
  }
  if (law$distribution == "point") return(as.list(given(law$lower)))
  # A value of the multiplier at which no coefficient cancels shows which
  # components are constant.
  probe <- Find(function(scale) all(parts[1L, ] + scale * parts[2L, ] != 0), seq_len(ncol(parts) + 1L))
  whole <- parts[1L, ] + probe * parts[2L, ]
  # Constants move with the multiplier and have its density.
  atoms <- bt_linear_partition(model, whole, numeric(0), conditional, separate_atoms = TRUE)$atoms
  chance <- vapply(atoms, `[[`, 0, "probability")
  place <- vapply(atoms, function(atom) drop(parts[, names(atom$locations), drop = FALSE] %*% atom$locations), numeric(2))
  place <- matrix(place, 2L) + c(0, direct)
  out <- c(density = 0, below = 0, above = 0, atom = 0)
  for (k in seq_along(chance)) out <- out + chance[k] * unlist(bt_law_probability(law, at, place[2L, k], place[1L, k]))
  if (sum(chance) > 1 - 1e-12) return(as.list(out))
  tail <- c(0, 1e-10, 1e-8, 1e-6, 1e-4, 1e-3, .01, .05, .2)
  spread <- diff(bt_quantile(law, c(.16, .84))) / 2
  crossings <- .effect_crossings(model, parts, direct, at, conditional, whole, spread)
  # The densities of the effects change quickly where the multiplier is near zero.
  if (law$lower < 0 && law$upper > 0) crossings <- c(crossings, 0, outer(c(-1, 1), spread * c(.01, .05, .2, .5)))
  edges <- sort(unique(c(tail, .5, 1 - tail, if (length(crossings)) bt_law_probability(law, crossings)$below)))
  average <- function(nodes) {
    rule <- bt_gl_rule(nodes)
    u <- as.vector(edges[-length(edges)] + outer(diff(edges), rule$x))
    values <- vapply(bt_quantile(law, u), function(scale) {
      points <- place[1L, ] + scale * place[2L, ]
      given(scale) - c(0, sum(chance[points < at]), sum(chance[points > at]), sum(chance[points == at]))
    }, numeric(4))
    drop(values %*% as.vector(outer(diff(edges), rule$w)))
  }
  fine <- average(nodes)
  # The error is relative, so that it does not depend on the units.
  if (any(!is.finite(fine)) || any(abs(fine - average(nodes %/% 2L)) > 1e-3 * abs(out + fine))) {
    .model_stop("The average over the prior of the multiplier did not resolve. The density can be infinite at this point.",
                "BayesTools_linear_target_unavailable")
  }
  as.list(out + fine)
}

# The values of the multiplier at which a component of the contrast has a bound
# at the threshold, or its middle when it is much narrower than the prior of
# the multiplier. The rows of 'parts' are the weights without and with it.
.effect_crossings <- function(model, parts, direct, at, conditional, whole, spread) {
  states <- .linear_states(model, whole, conditional)
  ids <- names(states$weights)
  times <- function(row, x) ifelse(parts[row, ids] == 0, 0, parts[row, ids] * x)
  out <- lapply(seq_len(nrow(states$open)), function(j) {
    laws <- lapply(ids, function(id) if (states$open[j, states$groups[[id]]]) model$priors[[id]] else model$nulls[[id]])
    lapply(bt_components(laws), function(case) {
      shape <- vapply(case$laws, function(law) {
        if (inherits(law, "structured_law")) return(c(-Inf, Inf, 0, Inf))
        if (law$distribution == "point") return(c(law$lower, law$lower, law$lower, 0))
        q <- bt_quantile(law, c(.16, .5, .84))
        c(law$lower, law$upper, q[2L], (q[3L] - q[1L]) / 2)
      }, numeric(4))
      ends <- lapply(1:2, function(row) {
        c(sum(pmin(times(row, shape[1L, ]), times(row, shape[2L, ]))), sum(pmax(times(row, shape[1L, ]), times(row, shape[2L, ]))))
      })
      slope <- sum(times(2L, shape[3L, ])) + direct
      middle <- (at - sum(times(1L, shape[3L, ]))) / slope
      width <- sqrt(sum(times(1L, shape[4L, ])^2) + middle^2 * sum(times(2L, shape[4L, ])^2)) / abs(slope)
      c(outer(at - ends[[1L]], ends[[2L]] + direct, "/"),
        if (isTRUE(width < .2 * spread)) middle + c(-8, -3, -1, 0, 1, 3, 8) * width)
    })
  })
  out <- unique(unlist(out))
  out[is.finite(out)]
}
