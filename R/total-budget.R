# One SD for everything that varies between studies.
#
# The total SD T has a prior of its own. A share R of its variance belongs to
# the terms of the regression and is divided by a Dirichlet law, with the
# concentrations of a prior_R2() declaration. The rest is the residual SD:
#
#   V_j = T^2 R phi_j,   residual^2 = T^2 (1 - R).
#
# V_j is the variance of the contribution of term j, and the coefficients of a
# term have a uniform direction on the ellipsoid with this variance, as in
# bt_r2_budget() with the exact kernel. A closed gate returns the share of its
# term to the residual, or divides it among the open terms when the declaration
# redistributes. A total of zero leaves neither effects nor heterogeneity.
#
# Without gates, the map between (T, R, phi, directions) and the coefficients
# with the residual SD is one to one. The coefficients and the residual are thus
# the coordinates of the model, and all other quantities follow from them.
.total_stop <- function(...) .model_stop(paste0(...), "BayesTools_total_budget_error")
.total_unavailable <- function(...) .model_stop(paste0(...), "BayesTools_total_budget_unavailable")

# 'terms' states the inclusion probability of every term of the budget, by
# default all terms besides the intercept, and 'total_inclusion' that of the total.
# 'id' names the residual SD.
bt_total_budget <- function(design, r2, total, terms = NULL, total_inclusion = 1, weights = NULL, id = "tau") {
  .design_check(design)
  if (!inherits(r2, "bt_r2")) .total_stop("Supply a prior_R2() declaration.")
  own <- setdiff(unique(design$terms), "intercept")
  if (is.null(terms)) terms <- stats::setNames(rep(1, length(own)), own)
  if (!length(own) || !is.numeric(terms) || !setequal(names(terms), own) || anyNA(terms) || any(terms <= 0 | terms > 1)) {
    .total_stop("State the positive inclusion probability of each term of the design.")
  }
  terms <- terms[own]
  if (!.law_scalar(total_inclusion) || total_inclusion <= 0 || total_inclusion > 1) .total_stop("Use a positive inclusion probability of the total.")
  if (!is.character(id) || length(id) != 1L || !.valid_ids(id) || id %in% c(design$ids, design$terms)) .total_stop("Name the residual SD.")
  if (!inherits(total, "bt_law") || inherits(total, c("structured_law", "bt_mixture", "bt_correlation", "bt_dirichlet")) ||
      total$distribution == "point" || total$lower < 0) {
    .total_stop("The total SD needs one continuous prior on positive values.")
  }
  .law_context(total)
  .require_proper(total, "the prior of a total SD that is divided")
  if (r2$kernel != "exact") .total_unavailable("The division of a total SD needs the 'exact' kernel of prior_R2().")
  if (r2$dilution > 0 || !is.null(r2$weights) || !identical(r2$share, prior("beta", list(1, 1)))) {
    .total_unavailable("The division of a total SD has no 'share', 'weights' or 'dilution'.")
  }
  if (!is.null(r2$total_inclusion)) .total_unavailable("State the inclusion of the total SD by its own prior, not by 'total_inclusion'.")
  alpha <- r2$concentration
  if (is.null(names(alpha))) alpha <- stats::setNames(rep(alpha, length(own)), own)
  if (!setequal(names(alpha), own)) .total_stop("Name concentrations by every term: ", paste(own, collapse = ", "), ".")
  weights <- .r2_weights(weights, nrow(design$matrix))
  columns <- lapply(stats::setNames(nm = own), function(term) design$ids[design$terms == term])
  basis <- lapply(columns, function(ids) .r2_basis(design$terms[match(ids[1L], design$ids)], design$matrix[, ids, drop = FALSE], weights, "exact"))
  budget <- structure(list(id = id, total = total, share = r2$total, alpha = alpha[own], terms = terms, total_inclusion = total_inclusion,
                 redistribute = r2$gate_action == "redistribute" && any(terms < 1), columns = columns, basis = basis,
                 ids = c(unlist(columns, use.names = FALSE), id)), class = "bt_total_budget")
  budget$priors <- .budget_laws(budget)
  gated <- terms[terms < 1]
  if (total_inclusion < 1 && length(gated)) budget$gate_prior <- bt_gate_prior(c(gated, stats::setNames(total_inclusion, id)), total = id)
  excluded <- Filter(function(law) law$weight < 1, budget$priors)
  budget$nulls <- lapply(excluded, function(law) prior("point", list(0), prior_weights = 1 - law$weight))
  budget
}

# The priors of the coordinates of a budget. They have no law of their own.
.budget_laws <- function(budget) {
  limit <- function(size) if (is.finite(budget$total$upper)) budget$total$upper * size else Inf
  law <- function(part, bounds, probability) {
    structure(list(distribution = "budget", part = part, budget = budget, lower = bounds[1L], upper = bounds[2L], weight = probability),
              class = c("budget_law", "structured_law", "bt_law"))
  }
  out <- list()
  for (term in names(budget$columns)) for (j in seq_along(budget$columns[[term]])) {
    bound <- limit(sqrt(sum(budget$basis[[term]]$map[j, ]^2)))
    out[[budget$columns[[term]][j]]] <- law(term, c(-bound, bound), budget$terms[[term]])
  }
  out[[budget$id]] <- law(budget$id, c(0, limit(1)), budget$total_inclusion)
  out
}

# The part of the graph with the coordinates 'nodes' of a budget, in the form of
# a structured plan
.budget_plan <- function(plan, budget, nodes) {
  p <- bt_program(prefix = "btSplitValue")
  total <- p$primitive("btSplitTotal", budget$total)
  share <- p$primitive("btSplitShare", budget$share)
  gated <- c(budget$terms, stats::setNames(budget$total_inclusion, budget$id))
  inclusion <- gated
  gated <- names(gated)[gated < 1]
  gates <- stats::setNames(paste0("btSplitGate", seq_along(gated), recycle0 = TRUE), gated)
  code <- sprintf("%s ~ dbern(%s)", gates, vapply(inclusion[gated], .law_number, ""))
  open <- stats::setNames(ifelse(names(budget$terms) %in% gated, gates[names(budget$terms)], "1"), names(budget$terms))
  parts <- p$partition(names(budget$alpha), unname(budget$alpha), "btSplitPart")
  scale <- if (budget$id %in% gated) p$define(paste(total, "*", gates[[budget$id]])) else total
  kept <- p$define(paste(parts, "*", open, collapse = " + "))
  if (budget$redistribute) {
    empty <- if (all(budget$terms < 1)) p$define(sprintf("equals(%s, 0)", paste(open, collapse = " + "))) else "0"
    fraction <- sprintf("%s * %s / (%s + %s)", parts, open, kept, empty)
    rest <- sprintf("(1 - %s) + %s * %s", share, share, empty)
  } else {
    fraction <- paste(parts, "*", open)
    closed <- if (any(budget$terms < 1)) paste(parts, "* (1 -", open, ")", collapse = " + ") else "0"
    rest <- sprintf("(1 - %s) + %s * (%s)", share, share, closed)
  }
  names(fraction) <- names(open)
  value <- c(stats::setNames(p$define(sprintf("%s * sqrt(%s)", scale, rest)), budget$id))
  directions <- character()
  for (term in names(budget$columns)) {
    ids <- budget$columns[[term]]
    size <- p$define(sprintf("%s * sqrt(%s * %s)", scale, share, fraction[[term]]))
    map <- budget$basis[[term]]$map
    z <- paste0("btSplitDirection", match(term, names(budget$columns)), "x", seq_along(ids))
    if (length(ids) == 1L) {
      directions <- c(directions, sprintf("%s ~ dbern(0.5)", z))
      value[ids] <- p$define(sprintf("%s * (%.17g) * (2 * %s - 1)", size, map[1L], z))
    } else {
      directions <- c(directions, sprintf("%s ~ dnorm(0, 1)", z))
      norm <- p$define(sprintf("sqrt(%s + %s)", paste0(z, "^2", collapse = " + "), .r2_zero(z)))
      for (i in seq_along(ids)) {
        value[ids[i]] <- p$define(sprintf("%s * (%s) / %s", size, paste(sprintf("(%.17g) * %s", map[i, ], z), collapse = " + "), norm))
      }
    }
  }
  laws <- budget$priors
  plan$code <- c(plan$code, code, vapply(names(p$priors), function(node) paste(bt_law_jags(p$priors[[node]], node), collapse = "\n"), ""),
                 directions, bt_program_code(p), sprintf("%s <- %s", nodes[names(value)], value))
  plan$gates <- c(plan$gates, gates)
  plan$inclusion <- c(plan$inclusion, inclusion)
  plan$ids <- c(plan$ids, budget$ids)
  plan$atom <- c(plan$atom, stats::setNames(rep(FALSE, length(budget$ids)), budget$ids))
  plan$bounds <- rbind(plan$bounds, matrix(vapply(laws[budget$ids], function(law) c(law$lower, law$upper), numeric(2)), ncol = 2L, byrow = TRUE,
                                           dimnames = list(budget$ids, c("lower", "upper"))))
  plan$budget <- budget
  plan
}

# Prior draws of the total and of the multiples of it that give the coordinates.
# 'gates' has states of the gates, where a closed total does not close the others.
.budget_simulation <- function(budget, n, gates = NULL) {
  state <- function(id) if (id %in% colnames(gates)) gates[, id] else rep(TRUE, n)
  on <- state(budget$id)
  k <- length(budget$terms)
  open <- vapply(names(budget$terms), state, logical(n))
  parts <- matrix(1, n, k)
  rest <- rep(1, n)
  for (j in seq_len(k - 1L)) {
    ratio <- .stratified_rng(prior("beta", list(budget$alpha[[j]], sum(budget$alpha[(j + 1L):k]))), n)$value
    parts[, j] <- rest * ratio
    rest <- rest * (1 - ratio)
  }
  parts[, k] <- rest
  parts <- parts * open
  if (budget$redistribute) parts <- parts / pmax(rowSums(parts), .Machine$double.xmin)
  parts <- parts * .stratified_rng(budget$share, n)$value
  multiple <- atom <- matrix(0, n, length(budget$ids), dimnames = list(NULL, budget$ids))
  multiple[, budget$id] <- sqrt(pmax(0, 1 - rowSums(parts)))
  atom[, budget$id] <- !on
  for (j in seq_len(k)) {
    ids <- budget$columns[[j]]
    z <- matrix(stats::rnorm(n * length(ids)), n)
    z <- if (length(ids) == 1L) sign(z) else z / sqrt(rowSums(z^2))
    multiple[, ids] <- sqrt(parts[, j]) * tcrossprod(z, budget$basis[[j]]$map)
    atom[, ids] <- !(on & open[, j])
  }
  total <- .stratified_rng(budget$total, n)$value * on
  list(total = total, multiple = multiple, values = multiple * total, points = atom == 1)
}

.budget_ids <- function(model, weights) intersect(names(weights)[weights != 0], model$structured$budget$ids)

# The prior of a contrast with coordinates of a budget. Given the shares, the
# directions and the gates, it is a multiple of the total plus the other
# coordinates. The law of one continuous coordinate outside of the budget, or
# of the total, is integrated exactly and the rest by draws, which do not
# depend on the state of the random number generator. The density of a multiple
# of the total at its own origin is missing: it averages inverse multiples, and
# the ratio of densities there compares models without a total, not without the
# effect.
.budget_contrast <- function(model, weights, conditional, event, draws = 40000L) {
  budget <- model$structured$budget
  opens <- .event_groups(model, weights, event)
  weights <- .fold_aliases(model, weights)
  weights <- weights[weights != 0]
  ids <- names(weights)
  own <- intersect(ids, budget$ids)
  others <- setdiff(ids, own)
  prior <- bt_with_seed(1L, .prior_draws(model, draws, ids))
  gates <- .budget_events(budget, prior$gates)
  keep <- rep(TRUE, draws)
  if (conditional && length(opens) && all(opens %in% names(model$gates))) {
    missing <- setdiff(opens, colnames(gates))
    if (length(missing)) .total_unavailable("The prior of a part of the total does not depend on the inclusion of ", paste(missing, collapse = ", "), ".")
    keep <- rowSums(gates[, opens, drop = FALSE]) > 0
  }
  if (sum(keep) < 2L) .total_unavailable("The prior has no draws of this event.")
  smooth <- Find(function(id) {
    law <- model$priors[[id]]
    !inherits(law, c("structured_law", "bt_mixture", "bt_correlation")) && law$distribution != "point"
  }, others)
  value <- prior$values
  offset <- drop(value[, setdiff(others, smooth), drop = FALSE] %*% weights[setdiff(others, smooth)])
  size <- drop(prior$budget$multiple[, own, drop = FALSE] %*% weights[own])
  scaled <- if (length(own)) prior$budget$total * size else numeric(draws)
  parts <- list()
  left <- keep
  if (length(smooth)) {
    # A null of this coordinate is a point or has the closed rows of its own.
    open <- if (model$groups[[smooth]] %in% colnames(gates)) prior$gates[, model$groups[[smooth]]] else rep(TRUE, draws)
    use <- keep & open
    parts[[1L]] <- list(law = model$priors[[smooth]], scale = rep(weights[[smooth]], sum(use)), offset = (offset + scaled)[use])
    left <- keep & !open
    offset <- offset + ifelse(open, 0, value[, smooth] * weights[[smooth]])
  }
  use <- left & scaled != 0
  if (any(use)) parts[[length(parts) + 1L]] <- list(law = budget$total, scale = size[use], offset = offset[use], own = TRUE)
  list(parts = parts, atoms = offset[left & !use], n = sum(keep))
}

.budget_probability <- function(model, weights, at, conditional = TRUE, event = NULL) {
  contrast <- .budget_contrast(model, weights, conditional, event)
  out <- vapply(at, function(x) {
    total <- c(density = 0, below = sum(contrast$atoms < x), above = sum(contrast$atoms > x), atom = sum(contrast$atoms == x))
    for (part in contrast$parts) {
      p <- bt_law_probability(part$law, (x - part$offset) / part$scale)
      up <- part$scale > 0
      total <- total + c(if (isTRUE(part$own) && any(part$offset == x)) NA_real_ else sum(p$density / abs(part$scale)),
                         sum(ifelse(up, p$below, p$above)), sum(ifelse(up, p$above, p$below)), 0)
    }
    total / contrast$n
  }, numeric(4))
  dimnames(out) <- NULL
  list(density = out[1L, ], below = out[2L, ], above = out[3L, ], atom = out[4L, ])
}

# The partition of bt_linear_partition(). The only atoms of a contrast that
# belongs to the budget are zeros.
.budget_partition <- function(model, weights, thresholds, conditional, event, separate_atoms, eval_weights) {
  contrast <- .budget_contrast(model, weights, conditional, event)
  continuous <- 1 - length(contrast$atoms) / contrast$n
  m <- length(thresholds)
  mass <- if (!m) continuous else {
    p <- vapply(thresholds, function(x) rowSums(vapply(contrast$parts, function(part) {
      p <- bt_law_probability(part$law, (x - part$offset) / part$scale)
      c(sum(ifelse(part$scale > 0, p$below, p$above)), sum(ifelse(part$scale > 0, p$above, p$below)))
    }, numeric(2))) / contrast$n, numeric(2))
    if (!length(contrast$parts)) p <- matrix(0, 2L, m)
    cells <- numeric(2L * m + 1L)
    cells[seq(1L, 2L * m + 1L, 2L)] <- pmax(0, c(p[1L, ], continuous) - c(0, p[1L, ]))
    cells
  }
  if (!separate_atoms) {
    for (x in unique(contrast$atoms)) {
      on <- bt_on_bounds(x, thresholds)
      mass <- mass + mean(contrast$atoms == x) * (1 - continuous) *
        bt_partition_cells(as.numeric(on < thresholds), as.numeric(on > thresholds), as.numeric(on == thresholds))
    }
    return(mass)
  }
  points <- unique(contrast$atoms)
  if (length(points) > 1L || any(points != 0)) .total_unavailable("The points of this contrast have different values.")
  list(continuous = mass, atoms = lapply(points, function(x) {
    list(probability = 1 - continuous, locations = stats::setNames(numeric(length(weights)), names(weights)),
         values = if (!is.null(eval_weights)) numeric(length(eval_weights)))
  }))
}

# The states of the gates with an effect
.budget_events <- function(budget, events) {
  if (budget$id %in% colnames(events)) {
    own <- intersect(names(budget$terms), colnames(events))
    events[, own] <- events[, own] & events[, budget$id]
  }
  events
}

# The total SD, the SD that the terms explain, the residual SD and the shares of
# the terms and of the residual, from draws of the coordinates
bt_total_budget_draws <- function(budget, draws) {
  if (!inherits(budget, "bt_total_budget")) .total_stop("Supply a bt_total_budget() declaration.")
  if (!is.matrix(draws) || !is.numeric(draws) || !all(budget$ids %in% colnames(draws))) .total_stop("Supply draws of all coordinates of the budget.")
  explained <- vapply(names(budget$columns), function(term) .budget_variance(budget, term, draws), numeric(nrow(draws)))
  dim(explained) <- c(nrow(draws), length(budget$columns))
  colnames(explained) <- names(budget$columns)
  sum <- rowSums(explained)
  total <- sum + draws[, budget$id]^2
  list(total = sqrt(total), explained = sqrt(sum), residual = draws[, budget$id], R2 = ifelse(total > 0, sum / total, 0),
       shares = explained / ifelse(total > 0, total, 1))
}

.budget_variance <- function(budget, term, draws) {
  x <- draws[, budget$columns[[term]], drop = FALSE]
  rowSums((x %*% budget$basis[[term]]$moment) * x)
}

# Which terms and whether the residual are present, given the states of gates by
# name. A closed total leaves nothing.
.budget_open <- function(budget, gates) {
  open <- stats::setNames(rep(TRUE, length(budget$terms) + 1L), c(names(budget$terms), budget$id))
  known <- intersect(names(open), names(gates))
  open[known] <- as.logical(gates[known])
  open & open[[budget$id]]
}

# The joint log density of the coefficients of the open terms and the residual
# SD. 'open' names the open terms for all draws, or has one row for each draw
# and one column for each term and the residual. A closed total has no
# continuous coordinates.
#
# With U the explained variance, the density of (T, R, phi) has the Jacobian
# sqrt(1 - R) / (T^2 U^(k-1)), and a uniform direction in d dimensions has the
# density gamma(d/2) V^(1-d/2) / pi^(d/2) given the variance V.
bt_total_budget_density <- function(budget, draws, open = names(budget$terms)) {
  if (is.matrix(open)) {
    out <- numeric(nrow(draws))
    key <- drop(open %*% 2^(seq_len(ncol(open)) - 1))
    for (state in unique(key)) {
      rows <- which(key == state)
      now <- colnames(open)[open[rows[1L], ]]
      if (budget$id %in% now) out[rows] <- bt_total_budget_density(budget, draws[rows, , drop = FALSE], setdiff(now, budget$id))
    }
    return(out)
  }
  tau <- draws[, budget$id]
  if (!length(open)) return(bt_log_density(budget$total, tau))
  open <- intersect(names(budget$terms), open)
  variance <- vapply(open, function(term) .budget_variance(budget, term, draws), numeric(nrow(draws)))
  dim(variance) <- c(nrow(draws), length(open))
  size <- lengths(budget$columns[open])
  alpha <- budget$alpha[open]
  explained <- rowSums(variance)
  total <- explained + tau^2
  # A power of zero is one, also of a coefficient of zero.
  power <- function(log_value, by) if (all(by == 0)) 0 else drop(log_value[, by != 0, drop = FALSE] %*% by[by != 0])
  dirichlet <- lgamma(sum(alpha)) - sum(lgamma(alpha)) + power(cbind(log(variance), log(explained)), c(alpha - 1, 1 - sum(alpha)))
  direction <- sum(lgamma(size / 2) - size / 2 * log(pi)) + power(log(variance), 1 - size / 2) +
    sum(vapply(budget$basis[open], function(x) as.numeric(determinant(x$moment)$modulus), 0)) / 2
  bt_log_density(budget$total, sqrt(total)) + .budget_share_density(budget, open)(explained / total) + dirichlet + direction +
    log(tau) - 1.5 * log(total)
}

# The log density of the share of the variance that belongs to the open terms.
# When the residual receives the shares of the closed ones, it is the share of
# all terms times a beta variable, by double exponential quadrature over the
# latter. Its logarithm is smooth in the logit, linear at both ends.
.budget_share_density <- function(budget, open) {
  closed <- setdiff(names(budget$terms), open)
  share <- budget$share
  if (budget$redistribute || !length(closed)) return(function(r) bt_log_density(share, r))
  a <- sum(budget$alpha[open])
  b <- sum(budget$alpha[closed])
  step <- .04
  node <- pi * sinh(seq(-4.2, 4.2, by = step))
  weight <- pi * cosh(asinh(node / pi)) * stats::plogis(node) * stats::plogis(-node) * step
  exact <- function(r) {
    lower <- pmin(1, r / share$upper)
    width <- (if (share$lower > 0) pmin(1, r / share$lower) else 1) - lower
    x <- lower + outer(width, stats::plogis(node))
    rest <- (1 - lower - width) + outer(width, stats::plogis(-node))
    ratio <- pmin(r / x, 1 - .Machine$double.neg.eps)
    log_value <- matrix(bt_log_density(share, as.vector(ratio)), length(r)) + (a - 2) * log(x) + (b - 1) * log(rest) - lbeta(a, b)
    log(width) + log(drop(exp(log_value) %*% weight))
  }
  if (share$lower > 0 || share$upper < 1) {
    return(function(r) unlist(lapply(split(r, ceiling(seq_along(r) / 5000)), exact), use.names = FALSE))
  }
  grid <- seq(-40, 30, by = .1)
  smooth <- stats::splinefun(grid, exact(stats::plogis(grid)), method = "natural")
  function(r) ifelse(r > 0 & r < 1, smooth(stats::qlogis(r)), -Inf)
}
