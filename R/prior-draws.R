# Draws from the prior of a compiled model, and the prior law of a derived
# quantity that is a multiple of one coordinate.

# Every coordinate has one draw in each of 'draws' intervals of equal prior
# probability, in random order. Averages over such draws have small errors.
.stratified_rng <- function(law, n) {
  if (inherits(law, "bt_mixture") || law$distribution == "point") return(bt_rng(law, n))
  bt_quantile(law, (sample.int(n) - stats::runif(n)) / n)
}

bt_prior_draws <- function(model, draws, ids = names(model$priors)) {
  if (!inherits(model, "bt_model")) .model_stop("Expected a compiled model.")
  if (!.draw_integer(draws, 2L)) .model_stop("Supply the number of draws.")
  if (!is.character(ids) || !all(ids %in% names(model$priors))) .model_stop("Name coordinates of the model.")
  laws <- c(model$priors[ids], model$nulls[intersect(ids, names(model$nulls))])
  if (any(vapply(laws, inherits, NA, "structured_law"))) {
    .model_stop("Draw the coefficients of a joint prior with bt_structured_rng().", "BayesTools_linear_target_unavailable")
  }
  names <- intersect(names(model$gates), model$groups[ids])
  joint <- model$gate_prior
  if (any(names %in% joint$gates)) names <- union(names, joint$gates)
  gates <- matrix(TRUE, draws, length(names), dimnames = list(NULL, names))
  for (gate in names) gates[, gate] <- stats::runif(draws) < model$inclusion[[gate]]
  if (any(names %in% joint$gates)) gates[, joint$gates] <- bt_gate_draws(joint, draws)[, joint$gates]
  values <- vapply(ids, function(id) {
    x <- .stratified_rng(model$priors[[id]], draws)
    gate <- model$groups[[id]]
    if (!gate %in% names) return(x)
    ifelse(gates[, gate], x, if (is.null(model$nulls[[id]])) 0 else .stratified_rng(model$nulls[[id]], draws))
  }, numeric(draws))
  list(values = values, gates = gates)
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
  prior <- bt_prior_draws(model, draws, c(others, source))
  if (!all(open %in% colnames(prior$gates))) .model_stop("The quantity does not depend on all of these gates.")
  rows <- rowSums(!prior$gates[, open, drop = FALSE]) == 0
  if (!any(rows)) .model_stop("The gates are never open together.")
  at_source <- function(x) {
    prior$values[, source] <- x
    if (node == source) prior$values[, source] else bt_program_values(program, prior$values)[[node]]
  }
  multiple <- at_source(1)
  if (any(multiple < 0) || !isTRUE(all.equal(at_source(2), 2 * multiple, tolerance = 1e-10))) {
    unavailable("The quantity is not a multiple of '", source, "'.")
  }
  if (length(gate)) multiple <- multiple * prior$gates[, gate]
  multiple <- scale * multiple[rows]
  zero <- mean(multiple == 0)
  multiple <- multiple[multiple > 0]
  n <- sum(rows)
  structure(function(at) {
    parts <- vapply(at, function(x) {
      out <- if (length(multiple)) bt_law_probability(law, x / multiple) else list(density = 0, below = 0, above = 0)
      height <- out$density / multiple
      c(sum(height) / n, sum(out$below) / n + zero * (x > 0), sum(out$above) / n + zero * (x < 0), zero * (x == 0),
        stats::sd(c(height, numeric(n - length(multiple)))) / sqrt(n))
    }, numeric(5))
    list(density = parts[1L, ], below = parts[2L, ], above = parts[3L, ], atom = parts[4L, ], error = parts[5L, ])
  }, breaks = 0)
}
