# See bt_linear_probability() for the model and derivation.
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
# See bt_law_probability() for the model and derivation.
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

# See bt_linear_partition() for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Mixed prior law at a contrast threshold
#'
#' Evaluates a coefficient contrast before effect multipliers.
#'
#' @section Model and estimand of the prior contrast:
#' Let \eqn{G} be the joint gates, \eqn{K} the mixture choices, and
#' \eqn{X} the coefficients under the selected open and null laws.
#' For \eqn{T=w^\top X} given inclusion event \eqn{E}, return the
#' continuous density, both strict tail probabilities and the point mass at \eqn{t}.
#'
#' @section Derivation:
#' 1. `.linear_states()` conditions the gates. For surviving random ordered
#'    increments, `.linear_projection_plan()` groups terms by shared simplex.
#'    Otherwise `bt_linear_coordinates()` supplies scalar laws and scale owners.
#' 2. `.reduce_linear_component()` sets `offset` to the sum of fixed terms.
#'    Combine unrestricted normals as in `bt_linear_law()`. For terms
#'    \eqn{s_j Z_j/\sqrt{V/\nu}} with independent standard normals and
#'    the same independent \eqn{V\sim\chi^2_\nu}, condition on \eqn{V}.
#'    The weighted numerator has variance \eqn{\sum_j(w_js_j)^2}, giving
#'    one Student variable with its square root as scale.
#' 3. A fixed branch contributes three indicators after `bt_on_bounds()`
#'    and no density. Use `.single_law_probability()` for one independent
#'    term and `.convolve_pair()` for two. The scalar route refuses more
#'    than two independent continuous terms after reduction. For each
#'    field average first over `case` and then over `states`.
#'    \eqn{H(t\mid E)=\sum_g P(g\mid E)\sum_k P(k\mid g)H_{gk}(t)}.
#'
#' @section What must not change:
#' Shared scales induce dependence. Keep probability at the threshold separate from both strict tails.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-hypotheses.R`
#' * `tests/testthat/test-ordinates.R`
#' * `tests/testthat/test-shared-g.R`
#'
#' @param model Compiled model.
#' @param weights Named contrast weights.
#' @param at Threshold.
#' @param conditional Restrict to inclusion.
#' @param event Optional group names.
#' @return Density, below, above and atom.
#' @name bt_linear_probability
#' @noRd
NULL

#' @rdname ordinates
#' @order 4
bt_linear_probability <- function(model, weights, at, conditional = TRUE, event = NULL) {
  if (!is.numeric(at) || length(at) != 1L || !is.finite(at)) .ordinate_error("Expected a finite threshold.")
  if (length(.budget_ids(model, weights))) return(.budget_probability(model, weights, at, conditional, event))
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
        offset <- bt_on_bounds(red$offset, at)
        return(c(density = 0, below = as.numeric(offset < at), above = as.numeric(offset > at),
                 atom = as.numeric(offset == at)))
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Disjoint cells of a scalar law
#'
#' Converts the tail and atom probabilities for `bt_linear_partition()` to interval masses.
#'
#' @section Model and estimand of interval and singleton probabilities:
#' For increasing \eqn{t_i}, partition the real line into singleton
#' thresholds and the open intervals between and outside them.
#' Write \eqn{L_i=P(T<t_i),R_i=P(T>t_i),A_i=P(T=t_i)}.
#'
#' @section Derivation:
#' 1. The outside masses are \eqn{L_1,R_m} and even cells have mass \eqn{A_i}.
#'    Subtract nested events for each interior interval.
#'    \eqn{P(t_i<T<t_{i+1})=L_{i+1}-L_i-A_i=R_i-R_{i+1}-A_{i+1}}.
#' 2. Use `right_diff` if \eqn{R_i<L_{i+1}} and `left_diff` otherwise.
#'    Allow \eqn{10^{-5}} discrepancies in monotonicity and total mass.
#'    Replace accepted negative cell masses by zero without renormalizing.
#'    Without thresholds return one.
#'
#' @section What must not change:
#' Each boundary mass enters exactly one cell.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis.R`
#' * `tests/testthat/test-maths-hypotheses.R`
#'
#' @param below,above,atom Strict tails and equality mass at increasing thresholds.
#' @return Ordered vector of cell probabilities.
#' @name bt_partition_cells
#' @noRd
NULL

#' @rdname bt_hypothesis
#' @order 5
bt_partition_cells <- function(below, above, atom) {
  m <- length(below)
  if (length(above) != m || length(atom) != m) .ordinate_error("Supply one probability below, above and at each threshold.")
  if (m == 0L) return(1)
  if (any(!is.finite(below)) || any(!is.finite(above)) || any(!is.finite(atom)) ||
      any(below < -1e-9 | below > 1 + 1e-9) ||
      any(above < -1e-9 | above > 1 + 1e-9) ||
      any(atom < -1e-9 | atom > 1 + 1e-9) ||
      any(abs(below + above + atom - 1) > 1e-5)) {
    .ordinate_error("The prior partition probabilities could not be resolved consistently.")
  }
  mass <- numeric(2L * m + 1L)
  mass[1L] <- max(0, below[1L])
  for (i in seq_len(m)) {
    mass[2L * i] <- max(0, atom[i])
    if (i < m) {
      left_diff <- below[i + 1L] - (below[i] + atom[i])
      right_diff <- above[i] - (above[i + 1L] + atom[i + 1L])
      if (left_diff < -1e-5 || right_diff < -1e-5) {
        .ordinate_error("The prior partition probabilities are not monotone across thresholds.")
      }
      cell <- if (above[i] < below[i + 1L]) right_diff else left_diff
      mass[2L * i + 1L] <- max(0, cell)
    }
  }
  mass[2L * m + 1L] <- max(0, above[m])
  if (abs(sum(mass) - 1) > 1e-5) {
    .ordinate_error("The prior partition probabilities do not sum to one.")
  }
  mass
}

# Compute the 2*m + 1 disjoint cell masses within each branch before mixing.
# When separate_atoms = TRUE, return continuous cell masses and discrete point-mass
# states separately so callers combining differently scaled leaves can evaluate each
# structural atom in each leaf's original coordinates.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior cells and separated structural atoms
#'
#' Supplies the prior of scalar regions and the fixed branches of effect contrasts.
#'
#' @section Model and estimand of contrast cells:
#' For \eqn{T=w^\top X} under the selected prior of `bt_linear_probability()`,
#' compute \eqn{P(T\in C\mid E)} for each open interval and singleton
#' defined by `thresholds`. Optionally keep the discrete part as a list of states.
#'
#' @section Derivation:
#' 1. For gate row \eqn{g} and mixture choice \eqn{k}, `wt` is
#'    \eqn{P(g\mid E)P(k\mid g)}. Reduce each branch before differencing
#'    tails via `bt_partition_cells()`. Add `wt` times its cell vector
#'    to `mass`. For two remaining independent terms use numerical
#'    convolution. Without thresholds a continuous branch contributes
#'    its weight directly. Ordered projections partition the joint law.
#' 2. For a fixed branch at \eqn{x_{gk}}, assign its whole weight to the
#'    cell of \eqn{w^\top x_{gk}} or save the state separately.
#'    For each `eval_weights` vector \eqn{v}, return \eqn{v^\top x_{gk}}.
#'    `.deterministic_law_location()` requires agreement across remaining
#'    positive-mass choices when another coordinate is needed.
#'
#' @section What must not change:
#' Separated continuous cells retain their original mass. Do not normalize them to one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-ordinates.R`
#' * `tests/testthat/test-maths-hypotheses.R`
#'
#' @param model Compiled model.
#' @param weights Named contrast weights.
#' @param thresholds Increasing cut points.
#' @param conditional Restrict to inclusion.
#' @param event Optional group names.
#' @param separate_atoms Return discrete states separately.
#' @param eval_weights Optional further contrasts at these states.
#' @return Cell masses or continuous cells and weighted atoms.
#' @name bt_linear_partition
#' @noRd
NULL

#' @rdname ordinates
#' @order 7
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
  if (length(.budget_ids(model, weights))) {
    return(.budget_partition(model, weights, thresholds, conditional, event, separate_atoms, eval_weights))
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
          offset <- bt_on_bounds(red$offset, thresholds)
          mass <- mass + wt * bt_partition_cells(
            as.numeric(offset < thresholds),
            as.numeric(offset > thresholds),
            as.numeric(offset == thresholds)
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
        mass <- mass + wt * bt_partition_cells(p$below, p$above, p$atom)
      } else {
        bel_v <- abv_v <- numeric(m)
        for (i in seq_len(m)) {
          p <- .convolve_pair(red$laws, red$active, thresholds[i], need = "probability",
                              fixed_w = red$fixed_w, fixed_x = red$fixed_x)
          bel_v[i] <- p[["below"]]
          abv_v[i] <- p[["above"]]
        }
        mass <- mass + wt * bt_partition_cells(bel_v, abv_v, numeric(m))
      }
    }
  }
  if (separate_atoms) return(list(continuous = mass, atoms = atoms))
  mass
}

# The weights of coordinates for weights of the effects of coefficients. With a
# multiplier that varies, 'parts' has those without and with it, and 'direct' the
# weight of the multiplier itself.
# See bt_effect_probability() for the model and derivation.
.effect_parts <- function(model, weights, conditional, event) {
  if (!inherits(model, "bt_model")) .model_stop("Expected a compiled model.")
  if (!is.numeric(weights) || !.valid_ids(names(weights)) || any(!is.finite(weights))) .ordinate_error("Supply weights named by coefficients.")
  weights <- weights[weights != 0]
  modifiers <- model$modifiers[intersect(names(weights), names(model$modifiers))]
  scaled <- vapply(modifiers, is.character, NA)
  fixed <- names(modifiers)[!scaled]
  weights[fixed] <- weights[fixed] * unlist(modifiers[fixed])
  scaled <- names(modifiers)[scaled]
  if (length(scaled)) {
    source <- unique(vapply(modifiers[scaled], function(id) if (id %in% names(model$aliases)) model$aliases[[id]] else id, ""))
    law <- if (length(source) == 1L && !source %in% names(model$gates)) model$priors[[source]]
    if (!inherits(law, "bt_law") || inherits(law, "bt_mixture")) {
      .model_stop("The effects need one multiplier with a prior of its own.", "BayesTools_linear_target_unavailable")
    }
    if (law$distribution == "point") {
      weights[scaled] <- weights[scaled] * law$lower
      scaled <- character()
      if (all(weights == 0)) return(list(constant = TRUE))
    }
  }
  if (!length(scaled)) return(list(weights = weights, conditional = conditional))
  own <- names(weights) %in% scaled
  parts <- rbind(ifelse(own, 0, weights), ifelse(own, weights, 0))
  dimnames(parts) <- list(NULL, names(weights))
  parts <- .fold_aliases(model, parts)
  direct <- if (source %in% colnames(parts)) parts[1L, source] else 0
  parts <- parts[, colnames(parts) != source & colSums(parts != 0) > 0, drop = FALSE]
  # The multiplier is in every model.
  if (direct != 0 && (is.null(event) || any(c(source, model$groups[[source]]) %in% event))) conditional <- FALSE
  # A value of the multiplier at which no coefficient cancels shows which
  # components are constant. They move with it and have its density.
  probe <- Find(function(scale) all(parts[1L, ] + scale * parts[2L, ] != 0), seq_len(ncol(parts) + 1L))
  list(weights = weights, conditional = conditional, source = source, law = law, parts = parts, direct = direct, probe = probe)
}

# The same for the effects of the coefficients, which are multiples of their
# coordinates. One parameter, such as a residual SD, may multiply some of them
# and be a part of the contrast itself. A density that does not resolve, because
# it can be infinite, is missing.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Contrast prior with a shared multiplier
#'
#' Averages coefficient laws to obtain the applied effect law.
#'
#' @section Model and estimand of a contrast of effects:
#' After fixed multipliers, let \eqn{S} be the common continuous multiplier
#' independent of the other prior coordinates \eqn{X} under the inclusion event.
#' For \eqn{T=a^\top X+S(b^\top X+d)}, return density, strict tails and
#' atom probabilities. The multiplier can itself enter with weight \eqn{d}.
#'
#' @section Derivation:
#' 1. `.effect_parts()` applies fixed multipliers before selecting the
#'    default event, so a zero multiplier can remove a gate retained by
#'    `bt_effect_draws()`. If all weights vanish, a named point multiplier
#'    yields a point at zero while numeric scaling alone can raise a
#'    constant-contrast error. With random scaling form rows \eqn{a,b}
#'    and direct weight \eqn{d}. A direct, always included source opens its event.
#' 2. Use `probe` avoiding coordinate cancellation and `bt_linear_partition()`
#'    to isolate fixed branches. At `place` \eqn{(A,B)} the law is
#'    \eqn{A+BS}. Add its `chance` times `bt_law_probability()`.
#'    Only \eqn{B=0} leaves an atom.
#' 3. For the remaining branches, at `scale` \eqn{s} put
#'    \eqn{u=\max_j|a_j+sb_j|} (`unit`). With
#'    \eqn{V_s=(a+sb)^\top X/u} and \eqn{z=(t-ds)/u}, `given` returns
#'    \eqn{H(s)=[f_{V_s}(z)/u,P(V_s<z),P(V_s>z)]}, excluding fixed branches.
#' 4. `.multiplier_average()` adds \eqn{\int_0^1 H(F_S^{-1}(p))\,dp}
#'    since \eqn{dp=f_S(s)\,ds}. Small scales probe for a divergent
#'    height proportional to \eqn{1/s}. A suspected pole gives a missing density.
#'    For \eqn{T=SX} with \eqn{S>0}, conditioning on \eqn{X}
#'    instead gives the right limit \eqn{f_S(0+)\int_{x>0}dP_X(x)/x} when
#'    dominated convergence applies. Averaging at zero can miss this
#'    limit because every conditional height there may vanish.
#'
#' @section What must not change:
#' Keep the joint multiplier in all terms. A moving point contributes a density. A missing density need not invalidate a tail.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-ordinates.R`
#'
#' @param model Compiled model.
#' @param weights Named effect weights.
#' @param at Thresholds.
#' @param conditional Restrict to inclusion.
#' @param nodes Initial rule order per panel.
#' @param event Optional group names.
#' @return Vectors of density, strict tails and mass at each threshold.
#' @name bt_effect_probability
#' @noRd
NULL

#' @rdname ordinates
#' @order 6
bt_effect_probability <- function(model, weights, at, conditional = TRUE, nodes = 10L, event = NULL) {
  if (!is.numeric(at) || !length(at) || any(!is.finite(at))) .ordinate_error("Expected finite thresholds.")
  if (!.draw_integer(nodes, 4L)) .ordinate_error("Use at least four quadrature nodes per panel.")
  constant <- function(gap) list(density = 0 * gap, below = as.numeric(gap > 0), above = as.numeric(gap < 0), atom = as.numeric(gap == 0))
  effect <- .effect_parts(model, weights, conditional, event)
  if (isTRUE(effect$constant)) return(constant(at))
  weights <- effect$weights
  if (is.null(effect$source)) return(bt_linear_density(model, weights, at, conditional, event))
  law <- effect$law
  parts <- effect$parts
  direct <- effect$direct
  conditional <- effect$conditional
  whole <- parts[1L, ] + effect$probe * parts[2L, ]
  used <- rowSums(parts != 0) > 0
  rows <- lapply(which(used), function(row) parts[row, parts[row, ] != 0])
  atoms <- if (!length(whole)) list(list(probability = 1, values = numeric())) else
    bt_linear_partition(model, whole, numeric(0), conditional, event, separate_atoms = TRUE, eval_weights = rows)$atoms
  chance <- vapply(atoms, `[[`, 0, "probability")
  place <- matrix(0, 2L, length(atoms))
  place[used, ] <- vapply(atoms, function(atom) unname(atom$values), numeric(sum(used)))
  place[2L, ] <- place[2L, ] + direct
  # Constants that cancel can leave a rounding error.
  size <- outer(rowSums(abs(parts)), vapply(atoms, function(atom) max(0, abs(unlist(atom$locations))), 0)) + c(0, abs(direct))
  place[abs(place) <= 1e-12 * size] <- 0
  # The density and both tails of the other components given the multiplier
  given <- function(scale, at) {
    now <- parts[1L, ] + scale * parts[2L, ]
    unit <- max(abs(now))
    far <- at - direct * scale
    outside <- (1 - sum(chance)) * c(0, (far >= 0) - (far == 0) / 2, (far <= 0) - (far == 0) / 2)
    if (unit == 0) return(outside)
    far <- far / unit
    # Convolutions do not resolve millions of units away, where nothing is left.
    tryCatch({
      out <- unlist(bt_linear_probability(model, now / unit, far, conditional, event), use.names = FALSE)[1:3]
      if (length(chance)) out[2:3] <- bt_linear_partition(model, now / unit, far, conditional, event, separate_atoms = TRUE)$continuous[c(1L, 3L)]
      out * c(1 / unit, 1, 1)
    }, bt_ordinate_error = function(e) if (abs(far) < 1e6) stop(e) else outside)
  }
  # Probe for a 1/scale divergence of the conditional height at small scales.
  small <- if (bt_log_density(law, 0) > -Inf) c(1e-6, 1e-8) * max(abs(bt_quantile(law, c(.25, .75))))
  out <- vapply(at, function(x) {
    total <- numeric(4L)
    for (k in seq_along(chance)) total <- total + chance[k] * unlist(bt_law_probability(law, x, place[2L, k], place[1L, k]), use.names = FALSE)
    if (sum(chance) > 1 - 1e-12) return(total)
    height <- small * vapply(small, function(scale) given(scale, x)[1L], 0)
    pole <- length(small) && !isTRUE(height[2L] <= height[1L] / 2)
    # The probabilities do not need the density.
    total[1:3] <- .multiplier_average(law, function(scale) if (pole) replace(given(scale, x), 1L, 0) else given(scale, x), total[1:3], nodes)
    if (pole) total[1L] <- NA_real_
    total
  }, numeric(4L))
  list(density = out[1L, ], below = out[2L, ], above = out[3L, ], atom = out[4L, ])
}

# The average of a density and both tail probabilities over the prior of a
# multiplier, added to 'total'. Panels of prior probability are halved until
# rules with all and half the nodes agree. A narrow component passes the
# threshold in a step of the tails, which its nodes have to resolve.
# See bt_effect_probability() for the model and derivation.
.multiplier_average <- function(law, integrand, total, nodes) {
  tail <- c(0, 1e-10, 1e-8, 1e-6, 1e-4, 1e-3, .01, .05, .2)
  edges <- sort(unique(c(tail, .5, 1 - tail, if (law$lower < 0 && law$upper > 0) bt_law_probability(law, 0)$below)))
  rules <- lapply(c(nodes, nodes %/% 2L), bt_gl_rule)
  points <- c(rules[[1L]]$x, rules[[2L]]$x, 0, 1)
  steps <- order(points)
  panels <- function(from, size) {
    vapply(seq_along(from), function(j) {
      p <- pmin(pmax(from[j] + size[j] * points, 1e-15), 1 - 1e-15)
      x <- vapply(bt_quantile(law, p), integrand, numeric(3L))
      own <- seq_len(nodes)
      c(size[j] * c(x[, own] %*% rules[[1L]]$w, x[, nodes + seq_len(nodes %/% 2L)] %*% rules[[2L]]$w), max(abs(diff(x[2L, steps]))))
    }, numeric(7L))
  }
  from <- edges[-length(edges)]
  size <- diff(edges)
  now <- panels(from, size)
  finite <- TRUE
  for (round in 0:40) {
    # An infinite density does not affect the probabilities.
    if (any(!is.finite(now[c(1L, 4L), ]))) {
      finite <- FALSE
      now[c(1L, 4L), ] <- 0
    }
    gap <- abs(now[1:3, , drop = FALSE] - now[4:6, , drop = FALSE])
    # The error is relative, so that it does not depend on the units.
    limit <- 1e-4 * abs(total + rowSums(now[1:3, , drop = FALSE])) + c(0, 1e-15, 1e-15)
    open <- !(rowSums(gap) <= limit)
    step <- now[7L, ] > .03
    if (!any(open, step) || round == 40L) break
    split <- which(step | colSums(gap[open, , drop = FALSE] > limit[open] / (2 * length(from))) > 0)
    size[split] <- size[split] / 2
    added <- from[split] + size[split]
    now <- cbind(now[, -split, drop = FALSE], panels(c(from[split], added), rep(size[split], 2L)))
    from <- c(from[-split], from[split], added)
    size <- c(size[-split], size[split], size[split])
  }
  if (any(open[-1L])) {
    .model_stop("The average over the prior of the multiplier did not resolve.", "BayesTools_linear_target_unavailable")
  }
  out <- total + rowSums(now[1:3, , drop = FALSE])
  if (!finite || open[1L] || any(step)) out[1L] <- NA_real_
  out
}
