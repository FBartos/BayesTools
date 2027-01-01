# Draws from the prior of a compiled model, draws of a contrast of effects, and
# the prior law of a derived quantity that is a multiple of one coordinate.

# One draw in each of 'n' intervals of equal prior probability, in random
# order. Averages over such draws have small errors. The components of a
# mixture have intervals of their own. 'point' marks draws of a point prior.
# See bt_prior_draws() for the model and derivation.
.stratified_rng <- function(law, n) {
  if (inherits(law, "bt_mixture")) {
    out <- list(value = numeric(n), point = logical(n))
    component <- sample.int(length(law$laws), n, replace = TRUE, prob = law$probability)
    for (k in unique(component)) {
      own <- .stratified_rng(law$laws[[k]], sum(component == k))
      for (field in names(out)) out[[field]][component == k] <- own[[field]]
    }
    return(out)
  }
  point <- law$distribution == "point"
  list(value = if (point) rep(law$lower, n) else bt_quantile(law, (sample.int(n) - stats::runif(n)) / n), point = rep(point, n))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint prior draws with stratified scalar coordinates
#'
#' Supplies gates and coordinates to `bt_program_law()` and joint simulations.
#'
#' @section Model and estimand of the simulated prior:
#' Draw a row with distribution \eqn{P(G)\,P(dX\mid G)} from the
#' compiled model. Each gate selects its open or null prior. Include the
#' structural point indicator of each coordinate.
#'
#' @section Derivation:
#' 1. Draw independent Bernoulli gates with their inclusion probabilities.
#'    Replace joint blocks by `bt_gate_draws()` in sampler states, retaining
#'    the other gates even when their total closes.
#' 2. Use `.structured_simulation()` for joint terms, preserving common
#'    scales and shares. For a scalar mixture draw its component by its
#'    weights within the open or closed rows.
#' 3. For each scalar branch of size \eqn{n}, `.stratified_rng()` uses
#'    a uniform permutation \eqn{\pi} and independent unit uniforms \eqn{U_i}
#'    to form \eqn{X_i=F^{-1}((\pi(i)-U_i)/n)}.
#'    Each row mixes all equal-probability strata uniformly, while the
#'    sample visits each once. For a point return its location and mark `points`.
#' 4. `.budget_simulation()` draws the coordinates of `bt_total_budget()` jointly from
#'    the total, the share, its division and the directions. Divide the residual
#'    SD by the root of the unit variance of the same row.
#' 5. Copy each owner's values and indicators to all its aliases.
#'
#' @section What must not change:
#' Keep dependence within a row. Stratification also makes rows dependent.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-draws.R`
#'
#' @param model Compiled model.
#' @param draws Number of rows.
#' @param ids Requested coordinate names.
#' @return Matrices of values, gates and point membership.
#' @name bt_prior_draws
#' @noRd
NULL

#' Prior draws of a model and the prior of a derived quantity
#'
#' Draw the coordinates and gates of a compiled model from their priors, compute the posterior
#' draws of a contrast of effects, and compute the prior of a quantity that is a nonnegative
#' multiple of one coordinate, such as a random-effect SD that is a share of a common SD.
#'
#' @param model a compiled model.
#' @param draws an integer of at least two. `bt_program_law()` draws the coordinates that
#'   determine the multiple.
#' @param ids names of coordinates. Aliases reuse their owner's draws.
#' @param fit a fit of a compiled model.
#' @param weights weights of the contrast, named by coefficients. Every coefficient is
#'   multiplied by its multiplier, such as the residual SD.
#' @param conditional `TRUE` for the draws that include at least one contributing
#'   term after combining aliases. An ungated constant shifts the
#'   contrast without opening its event. An ungated continuous term or
#'   a contrast without contributors selects every row. `FALSE` keeps
#'   every row.
#' @param event Optional group names. With `conditional = TRUE`, keep
#'   draws including at least one of these groups in place of the
#'   default inclusion event.
#' @param program the [bt_program()] of the model, or a list with its
#'   `expressions`.
#' @param node name of the derived quantity. It has to be a multiple of `source`, which
#'   is checked at several values of `source`.
#' @param source name of the coordinate, which needs a proper continuous prior on
#'   nonnegative values. Use a single law and a point null at zero if gated.
#' @param open names of gates that must all be open. At least two draws
#'   must remain after this selection.
#' @param scale a positive constant that multiplies the quantity.
#'
#' @details
#' For each independent scalar coordinate, sampling is stratified within
#' each law. For the active prior, the null prior and each component of a
#' mixture, the draws include one value per interval of equal probability
#' in random order. This can reduce sampling error in averages.
#' Component choices and individual gate states are sampled without
#' stratification. Gates with a joint prior follow that prior together. A coordinate with a closed gate comes from its
#' null prior. Gates have the states that a sampler visits. A closed total of a
#' [bt_gate_prior()] leaves the others as they are. Coefficients with a joint prior,
#' such as [prior_g()] or [prior_ordered()], are independent draws of
#' that prior, with the scale or shares that they have in common.
#' Constraints imposed through a likelihood are outside this simulation.
#' In particular the individual threshold priors in an ordinal [bt_rows()]
#' model are sampled without conditioning on their order.
#'
#' `bt_program_law()` is for shares of an SD or a variance. The other coordinates of the
#' quantity need point priors, mixtures of points or one continuous law on
#' nonnegative values on each side of their gate.
#' It refuses others, coefficients with a joint prior, and a quantity that is not a multiple of
#' `source`, with a `BayesTools_linear_target_unavailable` error.
#'
#' @returns `bt_prior_draws()` returns a list with the matrix `values` of the coordinates,
#' the logical matrix `gates` of the relevant gates (including their joint
#' partners), and the logical matrix `points` marking structurally fixed
#' values. Rows are draws. Columns of `values` and `points` follow `ids`.
#' The values are coordinates before applying effect multipliers.
#'
#' `bt_effect_draws()` returns a list with the `values` of the contrast in the selected
#' draws, whether each one belongs to an `atom` of its law, and the selected draws of the fit,
#' `event`, a logical vector over all rows. A nonzero constant in units
#' of a varying parameter varies with it. Terms with a common multiplier
#' are combined before checking for cancellation.
#'
#' `bt_program_law()` returns a function of thresholds. Its result is a list with the
#' `density` of the continuous part, the probability `below` and `above`, the
#' discrete probability `atom` at the threshold, and the Monte Carlo `error` of the
#' density. For source density `f`, threshold `x` and positive
#' multiple `m` the contribution is `f(x / m) / m`. A zero multiple contributes mass at zero. The average
#' uses all retained draws. `below` and `above` are strict probabilities.
#'
#' When a multiple varies with continuous coordinates, the estimate at zero
#' can be unstable. It is missing when the source density there is zero or
#' infinite, a positive multiple rounds to zero, or a check near the ends
#' of the coordinate distributions suggests excessive variation of the
#' reciprocal. This can occur for square roots of shares with concentration
#' below one. The check is approximate. When the sampled multiples differ,
#' `draws` gives the number of retained rows, including zeros.
#'
#' @seealso [bt_r2_law()] for parts of a variance budget.
#'
#' @examples
#' program <- bt_program()
#' program$primitive("tau", prior("normal", list(0, 1), list(0, Inf)))
#' share <- program$partition(c("study", "lab"), c(1, 1), "part")
#' study <- program$define(paste("tau * sqrt(", share[["study"]], ")"))
#' model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(0, 1 / (1 + ", study, "^2)) }")),
#'   collapse = "\n"), list(y = 1), program$priors)
#' law <- bt_with_seed(1, bt_program_law(model, program, study, "tau"))
#' law(c(.5, 1))$density
#' @rdname bt_prior_draws
#' @order 1
bt_prior_draws <- function(model, draws, ids = names(model$priors)) .prior_draws(model, draws, ids)[c("values", "gates", "points")]

.prior_draws <- function(model, draws, ids) {
  if (!inherits(model, "bt_model")) .model_stop("Expected a compiled model.")
  if (!.draw_integer(draws, 2L)) .model_stop("Supply the number of draws.")
  if (!is.character(ids) || !all(ids %in% names(model$priors))) .model_stop("Name coordinates of the model.")
  # An alias has the draws of its owner.
  owners <- ifelse(ids %in% names(model$aliases), unname(model$aliases[ids]), ids)
  own <- unique(owners)
  unit <- model$structured$budget$unit_variance
  if (!any(model$structured$budget$id %in% own)) unit <- NULL
  own <- union(own, unit$ids)
  laws <- c(model$priors[own], model$nulls[intersect(own, names(model$nulls))])
  budget <- model$structured$budget
  if (!any(own %in% budget$ids)) budget <- NULL
  joint_ids <- if (any(vapply(laws, inherits, NA, "structured_law"))) setdiff(intersect(own, model$structured$ids), budget$ids)
  names <- intersect(names(model$gates), c(model$groups[own], if (length(joint_ids)) model$groups[model$structured$ids], model$groups[budget$ids]))
  joints <- Filter(function(joint) any(names %in% joint$gates), .gate_priors(model))
  for (joint in joints) names <- union(names, joint$gates)
  gates <- matrix(TRUE, draws, length(names), dimnames = list(NULL, names))
  for (gate in names) gates[, gate] <- stats::runif(draws) < model$inclusion[[gate]]
  for (joint in joints) gates[, joint$gates] <- bt_gate_draws(joint, draws, effective = FALSE)[, joint$gates]
  values <- matrix(0, draws, length(own), dimnames = list(NULL, own))
  points <- matrix(TRUE, draws, length(own), dimnames = list(NULL, own))
  if (length(joint_ids)) {
    x <- .structured_simulation(model$structured, model$groups, draws, gates)
    values[, joint_ids] <- x$values[, joint_ids]
    points[, joint_ids] <- x$atoms[, joint_ids]
  }
  if (!is.null(budget)) {
    budget <- .budget_simulation(budget, draws, gates)
    parts <- intersect(own, colnames(budget$values))
    values[, parts] <- budget$values[, parts]
    points[, parts] <- budget$points[, parts]
  }
  for (id in setdiff(own, c(joint_ids, colnames(budget$values)))) {
    gate <- model$groups[[id]]
    open <- if (gate %in% names) gates[, gate] else rep(TRUE, draws)
    for (side in list(list(rows = open, law = model$priors[[id]]), list(rows = !open, law = model$nulls[[id]]))) {
      if (!any(side$rows) || is.null(side$law)) next
      x <- .stratified_rng(side$law, sum(side$rows))
      values[side$rows, id] <- x$value
      points[side$rows, id] <- x$point
    }
  }
  if (!is.null(unit)) {
    id <- model$structured$budget$id
    size <- .log_unit(model$structured$budget, values)
    values[, id] <- .rescale(values[, id], -size)
    budget$multiple[, id] <- .rescale(budget$multiple[, id], -size)
  }
  take <- function(x) matrix(x[, owners], draws, dimnames = list(NULL, ids))
  list(values = take(values), gates = gates, points = take(points), budget = budget)
}

# The posterior draws of a contrast of effects, which are the coefficients times
# their multipliers. Coefficients with the same multiplier are added first,
# because constants can cancel. The others move with a random multiplier and do
# not belong to an atom.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior draws of an applied contrast
#'
#' Projects fitted draws in the effect units of `bt_effect_probability()`.
#'
#' @section Model and estimand of the posterior effect contrast:
#' Given data \eqn{y} and inclusion event \eqn{E}, take the joint
#' posterior of coordinates and multipliers. Project it to
#' \eqn{T=\sum_j w_j m_j X_j} and retain structural atom membership.
#'
#' @section Derivation:
#' 1. `bt_project()` selects rows using coefficient weights before scaling.
#'    A zero multiplier can therefore leave a gate in the default event
#'    that `bt_effect_probability()` drops. Combine aliases, absorb numeric
#'    multipliers into `weights` and group the others by source.
#' 2. If a multiplier \eqn{S_k} also enters with weight \eqn{d_k},
#'    collect that term inside the same product. In aligned row \eqn{i} use
#'    \eqn{T_i=A_i+\sum_k S_{ik}\left(d_k+\sum_{j\in J_k}w_j X_{ij}\right)}.
#'    Here \eqn{A_i} collects unmultiplied terms. Evaluate each bracket
#'    with `bt_project()` and `own` before multiplying, allowing for
#'    rounding when fixed terms cancel.
#' 3. A fixed multiplier gives a fixed product if zero or if the bracket
#'    is fixed. With a varying multiplier only a fixed zero bracket stays
#'    fixed. Intersect these masks with that of \eqn{A_i} and subset by `event`.
#'
#' @section What must not change:
#' Use the multiplier draw from the same row. A nonzero constant times a continuous multiplier moves.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-draws.R`
#'
#' @param fit Fitted model.
#' @param weights Named contrast weights.
#' @param conditional Restrict to inclusion.
#' @param event Optional group names.
#' @return Selected values and atom mask with full event mask.
#' @name bt_effect_draws
#' @noRd
NULL

#' @rdname bt_prior_draws
#' @order 2
bt_effect_draws <- function(fit, weights, conditional = TRUE, event = NULL) {
  .require_fit(fit)
  model <- fit$model
  if (!is.numeric(weights) || !.valid_ids(names(weights))) .model_stop("Use one weight per declared coefficient.")
  row <- function(w) matrix(w, 1L, dimnames = list(NULL, names(weights)))
  event <- bt_project(fit, row(weights), conditional, event)$event
  weights <- .fold_aliases(model, weights)
  modifiers <- unname(model$modifiers[names(weights)])
  numbers <- vapply(modifiers, is.numeric, NA)
  weights[numbers] <- weights[numbers] * unlist(modifiers[numbers])
  by <- vapply(modifiers, function(x) if (is.character(x)) if (x %in% names(model$aliases)) model$aliases[[x]] else x else "", "")
  by[weights == 0] <- ""
  keys <- setdiff(unique(by), "")
  direct <- weights[intersect(keys, names(weights)[by == ""])]
  weights[names(direct)] <- 0
  n <- nrow(fit$events)
  size <- abs(as.matrix(bt_samples(fit$population, names(weights))))
  value <- numeric(n)
  atom <- rep(TRUE, n)
  for (key in c("", keys)) {
    part <- ifelse(by == key, weights, 0)
    own <- if (key %in% names(direct)) direct[[key]] else 0
    used <- bt_project(fit, row(part))
    x <- used$values[, 1L] + own
    point <- used$atom[, 1L]
    # Constants that cancel can leave a rounding error.
    x[point & abs(x) <= 1e-12 * (drop(size %*% abs(part)) + abs(own))] <- 0
    if (key != "") {
      block <- bt_samples(fit$population, key)
      times <- as.matrix(block)[, 1L]
      x <- x * times
      point <- ifelse(bt_sample_masks(block)$atom[, 1L], point | times == 0, point & x == 0)
    }
    value <- value + x
    atom <- atom & point
  }
  list(values = value[event], atom = atom[event], event = event)
}

# Draws with every continuous coordinate at one quantile of its prior
# See bt_program_law() for the model and derivation.
.hold_draws <- function(prior, model, p) {
  for (j in seq_len(ncol(prior$values))) {
    id <- colnames(prior$values)[j]
    free <- !prior$points[, j]
    gate <- model$groups[[id]]
    open <- if (gate %in% colnames(prior$gates)) prior$gates[, gate] else rep(TRUE, length(free))
    if (any(free & open)) prior$values[free & open, j] <- bt_quantile(model$priors[[id]], p[j])
    if (any(free & !open)) prior$values[free & !open, j] <- bt_quantile(model$nulls[[id]], p[j])
  }
  prior$values
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior of a derived multiple of a positive coordinate
#'
#' Computes densities and probabilities for shares of a scale in a model program.
#'
#' @section Model and estimand of a scaled prior coordinate:
#' Condition on all `open` gates. Let \eqn{X} have the continuous positive
#' source law, independent of the remaining inputs on its open branch.
#' Write the quantity as \eqn{T=MX} with nonnegative \eqn{M} including
#' `scale` and the source gate. A closed source gives \eqn{M=0}.
#' Estimate the continuous density, strict tails and mass at \eqn{t}.
#'
#' @section Derivation:
#' 1. Evaluate the program on `bt_prior_draws()` with the source and its
#'    aliases set to one. Check three more values for proportionality. On the \eqn{n}
#'    selected rows let \eqn{m_i} be the resulting scaled multiples.
#'    Substitute fixed prior quantiles with `.hold_draws()`. Let \eqn{z}
#'    be the fraction zero at the first probe and \eqn{r} the fraction
#'    zero in the sample but positive at that probe.
#' 2. For \eqn{m_i>0}, `bt_law_probability()` gives the conditional tails
#'    at \eqn{t/m_i} and the inverse derivative gives height
#'    \eqn{h_i=f_X(t/m_i)/m_i}. Sum each over positive rows and divide
#'    by \eqn{n}. Add \eqn{(z+r)1_{t>0}} below and
#'    \eqn{z1_{t<0}+r1_{t\leq 0}} above. The atom is \eqn{z1_{t=0}}.
#'    When a share vanishes on part of a continuous input range, the
#'    probe can miss zeros or count positive rows twice.
#' 3. Pad heights with zeros. Report their sample SD divided by
#'    \eqn{\sqrt n}, an independent-row approximation despite stratification.
#'    At zero with \eqn{0<f_X(0)<\infty}, finite variance requires
#'    \eqn{E[M^{-2}1_{M>0}]<\infty}. For \eqn{M} proportional to
#'    \eqn{p^\gamma} near tail probability zero, integrating
#'    \eqn{p^{-2\gamma}} requires \eqn{\gamma<1/2}.
#' 4. For varying shares the zero screen requires \eqn{r=0}, finite
#'    log source height and tail powers estimated at two quantiles no
#'    greater than 0.51, so it can report finite errors at infinite variance.
#'    Agreement of both fixed probes in every row bypasses the screen,
#'    retaining even zero or infinite heights (undefined error for infinity).
#'
#' @section What must not change:
#' Retain the full conditional denominator, the inverse multiplier and the zero atom. A tail probe cannot prove finite variance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-draws.R`
#'
#' @param model Compiled model.
#' @param program Derived expressions.
#' @param node Quantity to evaluate.
#' @param source Positive coordinate.
#' @param open Gates required open together.
#' @param scale Positive conversion factor.
#' @param draws Number of prior rows before conditioning.
#' @return Function returning density, tails, atom, density error and, for varying multiples, retained count.
#' @name bt_program_law
#' @noRd
NULL

#' @rdname bt_prior_draws
#' @order 3
bt_program_law <- function(model, program, node, source, open = character(), scale = 1, draws = 50000L) {
  unavailable <- function(...) .model_stop(paste0(...), "BayesTools_linear_target_unavailable")
  if (!inherits(model, "bt_model") || !is.list(program$expressions)) .model_stop("Supply a compiled model and its program.")
  if (!is.character(node) || length(node) != 1L || !is.character(source) || length(source) != 1L ||
      !source %in% names(model$priors)) .model_stop("Name one derived quantity and one coordinate of the model.")
  if (!.law_scalar(scale) || scale <= 0) .model_stop("Supply a positive scale.")
  law <- model$priors[[source]]
  if (inherits(law, "structured_law") || inherits(law, "bt_mixture") || law$distribution == "point" || law$lower < 0) {
    unavailable("The coordinate '", source, "' needs a continuous prior on positive values.")
  }
  # The expressions and coordinates behind the node
  used <- node
  repeat {
    more <- unlist(lapply(program$expressions[intersect(used, names(program$expressions))], all.vars), use.names = FALSE)
    if (all(more %in% used)) break
    used <- union(used, more)
  }
  program <- list(expressions = program$expressions[names(program$expressions) %in% used])
  others <- setdiff(used, c(names(program$expressions), source))
  if (!source %in% used || !all(others %in% names(model$priors))) unavailable("The quantity is not a multiple of '", source, "'.")
  if (any(others %in% model$structured$ids)) unavailable("The quantity depends on a joint prior of several coefficients.")
  # A coordinate that can be zero between its bounds, or in some of its
  # components, would hide zeros of the quantity.
  share <- function(law) {
    if (inherits(law, "bt_mixture")) return(all(vapply(law$laws, function(x) x$distribution == "point", NA)))
    is.null(law) || law$distribution == "point" || law$lower >= 0
  }
  for (id in others) if (!share(model$priors[[id]]) || !share(model$nulls[[id]])) {
    unavailable("The coordinate '", id, "' needs point priors or one continuous prior on positive values.")
  }
  gate <- intersect(model$groups[[source]], names(model$gates))
  null <- model$nulls[[source]]
  if (length(gate) && !is.null(null) && !(null$distribution == "point" && null$lower == 0)) {
    unavailable("The coordinate '", source, "' needs a null of zero.")
  }
  prior <- bt_prior_draws(model, draws, c(others, source))
  gates <- intersect(model$groups[c(others, source)], names(model$gates))
  if (!all(open %in% colnames(prior$gates))) .model_stop("The quantity does not depend on all of these gates.")
  rows <- rowSums(!prior$gates[, open, drop = FALSE]) == 0
  if (sum(rows) < 2L) .model_stop("The gates are open together in fewer than two draws.")
  owner <- function(ids) ifelse(ids %in% names(model$aliases), unname(model$aliases[ids]), ids)
  same <- owner(colnames(prior$values)) == owner(source)
  at_source <- function(x, values = prior$values) {
    values[, same] <- x
    if (node == source) return(values[, source])
    tryCatch(bt_program_values(program, values)[[node]],
             BayesTools_program_error = function(e) unavailable("The shares of '", source, "' are too small for double precision."))
  }
  multiple <- at_source(1)
  if (any(multiple < 0) || !all(vapply(c(1e-3, 2, 1e3), function(x) {
    isTRUE(all.equal(at_source(x) / x, multiple, tolerance = 1e-10))
  }, NA))) unavailable("The quantity is not a multiple of '", source, "'.")
  # The multiples when every continuous coordinate has one value show which
  # ones depend only on gates and points. The coordinates are at different
  # quantiles, because equal ones could give equal shares, and not at opposite
  # ones, because a power of a symmetric coordinate could be equal there.
  spread <- .2 + .6 * (seq_along(prior$values[1L, ]) * .618) %% 1
  typical <- vapply(list(spread, rev(.95 - spread)), function(p) at_source(1, .hold_draws(prior, model, p)), multiple)
  # For a pure power of tail probability, the inverse has finite variance
  # only below power 1/2. The numerical screen allows a margin.
  used <- rows & (if (length(gate)) prior$gates[, gate] else TRUE)
  free <- colnames(prior$values)[colSums(!prior$points & used) > 0]
  power <- vapply(intersect(others, free), function(id) {
    max(vapply(c(1, -1), function(side) {
      near <- vapply(c(1e-4, 1e-6), function(p) {
        at <- replace(spread, colnames(prior$values) == id, if (side == 1) p else 1 - p)
        at_source(1, .hold_draws(prior, model, at))
      }, multiple)
      slope <- log(near[used, 1L] / near[used, 2L]) / log(100)
      max(0, slope, na.rm = TRUE)
    }, 0))
  }, 0)
  if (length(gate)) {
    multiple <- multiple * prior$gates[, gate]
    typical <- typical * prior$gates[, gate]
  }
  multiple <- scale * multiple[rows]
  typical <- typical[rows, , drop = FALSE]
  still <- abs(typical[, 1L] - typical[, 2L]) <= 1e-12 * typical[, 1L]
  # Without the coordinate, the quantity is zero. A share can round to it.
  zero <- mean(typical[, 1L] == 0)
  tiny <- mean(multiple == 0 & typical[, 1L] > 0)
  constant <- all(still)
  multiple <- multiple[multiple > 0]
  n <- sum(rows)
  varies <- length(unique(c(multiple, if (n > length(multiple)) 0))) > 1L
  # The density at zero is an average of inverse multiples. Where that of the
  # coordinate is zero or infinite, it depends on the smallest shares.
  resolved <- constant || (tiny == 0 && is.finite(bt_log_density(law, 0)) && all(power <= .51))
  function(at) {
    parts <- vapply(at, function(x) {
      out <- if (length(multiple)) bt_law_probability(law, x / multiple) else list(density = 0, below = 0, above = 0)
      height <- out$density / multiple
      density <- if (x == 0 && !resolved) NA_real_ else sum(height) / n
      c(density, sum(out$below) / n + (zero + tiny) * (x > 0), sum(out$above) / n + zero * (x < 0) + tiny * (x <= 0), zero * (x == 0),
        if (is.na(density)) NA_real_ else stats::sd(c(height, numeric(n - length(multiple)))) / sqrt(n))
    }, numeric(5))
    c(list(density = parts[1L, ], below = parts[2L, ], above = parts[3L, ], atom = parts[4L, ], error = parts[5L, ]),
      if (varies) list(draws = n))
  }
}
