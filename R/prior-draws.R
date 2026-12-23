# Draws from the prior of a compiled model, draws of a contrast of effects, and
# the prior law of a derived quantity that is a multiple of one coordinate.

# One draw in each of 'n' intervals of equal prior probability, in random
# order. Averages over such draws have small errors. The components of a
# mixture have intervals of their own. 'point' marks draws of a point prior.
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

bt_prior_draws <- function(model, draws, ids = names(model$priors)) {
  if (!inherits(model, "bt_model")) .model_stop("Expected a compiled model.")
  if (!.draw_integer(draws, 2L)) .model_stop("Supply the number of draws.")
  if (!is.character(ids) || !all(ids %in% names(model$priors))) .model_stop("Name coordinates of the model.")
  # An alias has the draws of its owner.
  owners <- ifelse(ids %in% names(model$aliases), unname(model$aliases[ids]), ids)
  own <- unique(owners)
  laws <- c(model$priors[own], model$nulls[intersect(own, names(model$nulls))])
  if (any(vapply(laws, inherits, NA, "structured_law"))) {
    .model_stop("Draw the coefficients of a joint prior with bt_structured_rng().", "BayesTools_linear_target_unavailable")
  }
  names <- intersect(names(model$gates), model$groups[own])
  joint <- model$gate_prior
  if (any(names %in% joint$gates)) names <- union(names, joint$gates)
  gates <- matrix(TRUE, draws, length(names), dimnames = list(NULL, names))
  for (gate in names) gates[, gate] <- stats::runif(draws) < model$inclusion[[gate]]
  if (any(names %in% joint$gates)) gates[, joint$gates] <- bt_gate_draws(joint, draws, effective = FALSE)[, joint$gates]
  values <- matrix(0, draws, length(own), dimnames = list(NULL, own))
  points <- matrix(TRUE, draws, length(own), dimnames = list(NULL, own))
  for (id in own) {
    gate <- model$groups[[id]]
    open <- if (gate %in% names) gates[, gate] else rep(TRUE, draws)
    for (side in list(list(rows = open, law = model$priors[[id]]), list(rows = !open, law = model$nulls[[id]]))) {
      if (!any(side$rows) || is.null(side$law)) next
      x <- .stratified_rng(side$law, sum(side$rows))
      values[side$rows, id] <- x$value
      points[side$rows, id] <- x$point
    }
  }
  take <- function(x) matrix(x[, owners], draws, dimnames = list(NULL, ids))
  list(values = take(values), gates = gates, points = take(points))
}

# A contrast of effects, the coefficients times their multipliers, in the draws
# of a fit or in draws from the prior of a model. A constant in units of a
# parameter varies with it, so that it does not belong to an atom.
bt_effect_draws <- function(object, weights, conditional = TRUE, draws = 50000L) {
  prior <- inherits(object, "bt_model")
  if (!prior) .require_fit(object)
  model <- if (prior) object else object$model
  if (!is.numeric(weights) || !.valid_ids(names(weights)) || !all(names(weights) %in% names(model$priors)) ||
      any(!is.finite(weights))) .model_stop("Use one weight per declared coefficient.")
  if (!isTRUE(conditional) && !isFALSE(conditional)) .model_stop("Set 'conditional' to TRUE or FALSE.")
  weights <- .fold_aliases(model, weights)
  weights <- weights[weights != 0]
  if (!length(weights)) .model_stop("The contrast is constant.", "BayesTools_linear_target_unavailable")
  ids <- names(weights)
  by <- lapply(ids, function(id) if (is.null(model$modifiers[[id]])) 1 else model$modifiers[[id]])
  named <- vapply(by, is.character, NA)
  used <- unique(c(ids, unlist(by[named])))
  if (prior) {
    sample <- bt_prior_draws(model, draws, used)
    values <- sample$values
    points <- sample$points
    events <- sample$gates
  } else {
    block <- bt_samples(object$population, used)
    values <- as.matrix(block)
    points <- bt_sample_masks(block)$atom
    events <- object$events
  }
  n <- nrow(values)
  terms <- vapply(seq_along(ids), function(j) weights[[j]] * values[, ids[j]] * (if (named[j]) values[, by[[j]]] else by[[j]]), numeric(n))
  terms <- matrix(terms, n)
  moving <- terms * vapply(seq_along(ids), function(j) if (named[j]) !points[, by[[j]]] else logical(n), logical(n))
  atom <- rowSums(!points[, ids, drop = FALSE]) == 0 & abs(rowSums(moving)) <= 1e-12 * rowSums(abs(moving))
  contributors <- .linear_contributors(model, weights)
  event <- if (conditional && length(contributors) && all(contributors %in% names(model$gates))) {
    rowSums(events[, contributors, drop = FALSE]) > 0
  } else rep(TRUE, n)
  list(values = rowSums(terms), atom = atom, event = event)
}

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
  at_source <- function(x) {
    prior$values[, source] <- x
    if (node == source) prior$values[, source] else bt_program_values(program, prior$values)[[node]]
  }
  multiple <- at_source(1)
  if (any(multiple < 0) || !all(vapply(c(1e-3, 2, 1e3), function(x) {
    isTRUE(all.equal(at_source(x) / x, multiple, tolerance = 1e-10))
  }, NA))) unavailable("The quantity is not a multiple of '", source, "'.")
  if (length(gate)) multiple <- multiple * prior$gates[, gate]
  multiple <- scale * multiple[rows]
  # A closed gate makes the quantity zero. An open share can round to it.
  closed <- multiple == 0 & rowSums(!prior$gates[rows, gates, drop = FALSE]) > 0
  zero <- mean(closed)
  tiny <- mean(multiple == 0 & !closed)
  multiple <- multiple[multiple > 0]
  n <- sum(rows)
  # Multiples that do not vary among the draws of some gates
  still <- unique(multiple[duplicated(multiple)])
  # Where the density of the coordinate is zero or infinite at zero, that of its
  # products depends on how close to zero the shares get.
  resolved <- tiny == 0 && (is.finite(bt_log_density(law, 0)) || all(multiple %in% still))
  structure(function(at) {
    parts <- vapply(at, function(x) {
      out <- if (length(multiple)) bt_law_probability(law, x / multiple) else list(density = 0, below = 0, above = 0)
      height <- out$density / multiple
      density <- if (x == 0 && !resolved) NA_real_ else sum(height) / n
      c(density, sum(out$below) / n + (zero + tiny) * (x > 0), sum(out$above) / n + zero * (x < 0) + tiny * (x <= 0), zero * (x == 0),
        if (is.na(density)) NA_real_ else stats::sd(c(height, numeric(n - length(multiple)))) / sqrt(n))
    }, numeric(5))
    list(density = parts[1L, ], below = parts[2L, ], above = parts[3L, ], atom = parts[4L, ], error = parts[5L, ])
  }, breaks = unique(c(0, outer(still, Filter(is.finite, c(law$lower, law$upper))))))
}
