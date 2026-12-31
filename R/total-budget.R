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

# 'inclusion' is the inclusion probability of the terms for which the
# declaration states none, and 'total_inclusion' that of the total. 'id' names the
# residual SD. The residual variance is the square of this SD times the unit
# variance, which can depend on other parameters of the model.
bt_total_budget <- function(design, r2, total, inclusion = 1, total_inclusion = 1, weights = NULL, id = "tau", unit_variance = NULL) {
  .design_check(design)
  if (!inherits(r2, "bt_r2")) .total_stop("Supply a prior_R2() declaration.")
  own <- setdiff(unique(design$terms), "intercept")
  if (!length(own)) .total_stop("The design has no terms that could divide the total SD.")
  terms <- .budget_inclusion(r2$inclusion, own, inclusion)
  if (any(terms == 0)) .total_stop("Remove a term from the formula instead of an inclusion probability of zero.")
  if (!.law_scalar(total_inclusion) || total_inclusion <= 0 || total_inclusion > 1) .total_stop("Use a positive inclusion probability of the total.")
  if (!is.character(id) || length(id) != 1L || !.valid_ids(id) || id %in% c(design$ids, design$terms)) .total_stop("Name the residual SD.")
  if (!inherits(total, "bt_law") || inherits(total, c("structured_law", "bt_correlation", "bt_dirichlet")) || total$lower < 0 ||
      any(vapply(.mixture_laws(total), function(law) law$distribution == "point", NA))) {
    .total_stop("The total SD needs a continuous prior on positive values.")
  }
  if (inherits(r2$total, c("structured_law", "bt_mixture")) || r2$total$distribution == "point") {
    .total_unavailable("The share of the terms needs one continuous prior in prior_R2(). With a fixed share, the coefficients determine the residual SD.")
  }
  lapply(.mixture_laws(total), .law_context)
  .require_proper(total, "the prior of a total SD that is divided")
  if (r2$kernel != "exact") .total_unavailable("The division of a total SD needs the 'exact' kernel of prior_R2().")
  if (!is.null(r2$weights) || !identical(r2$share, prior("beta", list(1, 1)))) {
    .total_unavailable("The division of a total SD has no 'share' or 'weights'.")
  }
  if (!is.null(r2$total_inclusion)) .total_unavailable("State the inclusion of the total SD by its own prior, not by 'total_inclusion'.")
  alpha <- r2$concentration
  if (is.null(names(alpha))) alpha <- stats::setNames(rep(alpha, length(own)), own)
  if (!setequal(names(alpha), own)) .total_stop("Name concentrations by every term: ", paste(own, collapse = ", "), ".")
  weights <- .r2_weights(weights, nrow(design$matrix))
  columns <- lapply(stats::setNames(nm = own), function(term) design$ids[design$terms == term])
  basis <- lapply(columns, function(ids) .r2_basis(design$terms[match(ids[1L], design$ids)], design$matrix[, ids, drop = FALSE], weights, "exact"))
  budget <- structure(list(id = id, total = total, share = r2$total, alpha = alpha[own], terms = terms, total_inclusion = total_inclusion,
                 weights = weights,
                 redistribute = r2$gate_action == "redistribute" && any(terms < 1), columns = columns, basis = basis,
                 ids = c(unlist(columns, use.names = FALSE), id)), class = "bt_total_budget")
  if (!is.null(unit_variance)) {
    fields <- c("ids", "node", "log_value")
    if (!is.list(unit_variance) || !setequal(names(unit_variance), fields) || !is.function(unit_variance$log_value) || !is.character(unit_variance$ids) ||
        !is.character(unit_variance$node) || length(unit_variance$node) != 1L || any(unit_variance$ids %in% budget$ids)) {
      .total_stop("Supply 'unit_variance' as a list of 'ids', 'node' and 'log_value'.")
    }
    budget$unit_variance <- unit_variance
  }
  budget$gate_prior <- .budget_gate_prior(budget, design, r2)
  budget$priors <- .budget_laws(budget)
  excluded <- Filter(function(law) law$weight < 1, budget$priors)
  budget$nulls <- lapply(excluded, function(law) prior("point", list(0), prior_weights = 1 - law$weight))
  budget
}

.mixture_laws <- function(law) if (inherits(law, "bt_mixture")) law$laws else list(law)

# The prior inclusion probability of every term. Only the mean of a law of its
# own matters.
.budget_inclusion <- function(inclusion, own, default) {
  if (!.law_scalar(default) || default <= 0 || default > 1) .total_stop("Use a positive inclusion probability of the terms.")
  out <- stats::setNames(rep(default, length(own)), own)
  if (is.list(inclusion) && !inherits(inclusion, "bt_law")) {
    unknown <- setdiff(names(inclusion), own)
    if (length(unknown)) .total_stop("The declaration names unknown terms: ", paste(unknown, collapse = ", "), ".")
    out[names(inclusion)] <- vapply(inclusion, bt_gate_mean, 0)
  } else if (!is.null(inclusion)) out[] <- bt_gate_mean(inclusion)
  out
}

# The joint prior of the gates. A single law of the inclusion probability is a
# rate that all terms share. A closed total closes all terms.
.budget_gate_prior <- function(budget, design, r2) {
  gated <- names(budget$terms)[budget$terms < 1]
  if (!length(gated)) return(NULL)
  total <- if (budget$total_inclusion < 1) budget$id
  rate <- if (inherits(r2$inclusion, "bt_law") && r2$inclusion$distribution != "point") r2$inclusion
  weight <- if (r2$dilution > 0) .dilution_weight(design, budget$weights, r2$dilution, gated, if (!is.null(total)) setdiff(names(budget$terms), gated))
  if (is.null(total) && is.null(rate) && is.null(weight)) return(NULL)
  bt_gate_prior(c(budget$terms[gated], if (!is.null(total)) stats::setNames(budget$total_inclusion, total)), rate = rate, total = total, weight = weight)
}

# Whether the budget describes the terms of this design
.budget_matches <- function(budget, design) {
  if (length(budget$weights) && length(budget$weights) != nrow(design$matrix)) return(FALSE)
  all(vapply(names(budget$columns), function(term) {
    ids <- design$ids[design$terms == term]
    identical(ids, budget$columns[[term]]) &&
      isTRUE(all.equal(.r2_basis(term, design$matrix[, ids, drop = FALSE], budget$weights, "exact")$moment, budget$basis[[term]]$moment,
                       check.attributes = FALSE))
  }, NA)) && setequal(names(budget$columns), setdiff(design$terms, "intercept"))
}

# The range of a contrast of coordinates of the budget. 'open' has the known
# states of gates by name. For terms with the common size s and the realized
# share r of all terms, the multiple of the total is between
# -s sqrt(r) + w sqrt(1 - r) and s sqrt(r) + w sqrt(1 - r).
# These are one or two intervals, the rows of the result.
.budget_range <- function(budget, weights, open = logical()) {
  state <- c(budget$terms, stats::setNames(budget$total_inclusion, budget$id)) == 1
  known <- names(state)[state | names(state) %in% names(open)]
  state[names(state) %in% names(open)] <- open[intersect(names(state), names(open))]
  if (budget$id %in% known && !state[[budget$id]]) return(rbind(c(0, 0)))
  terms <- names(budget$terms)
  present <- setdiff(terms, known[!state[known]])
  size <- sqrt(sum(vapply(present, function(term) {
    w <- weights[budget$columns[[term]]]
    w[is.na(w)] <- 0
    sum(crossprod(budget$basis[[term]]$map, w)^2)
  }, 0)))
  residual <- if (budget$id %in% names(weights)) weights[[budget$id]] else 0
  # The residual SD has no finite bound if its unit depends on other parameters.
  unbounded <- if (is.null(budget$unit_variance)) 0 else sign(residual)
  if (unbounded != 0) residual <- 0
  certain <- intersect(terms, known[state[known]])
  share <- if (!length(present)) c(0, 0) else {
    c(if (length(certain) == length(terms) || (budget$redistribute && length(certain))) budget$share$lower else 0, budget$share$upper)
  }
  value <- function(r, s) s * sqrt(r) + residual * sqrt(1 - r)
  best <- if (size > 0 || residual != 0) size^2 / (size^2 + residual^2) else 0
  inside <- min(max(best, share[1L]), share[2L])
  ends <- function(size) {
    multiple <- range(vapply(size, function(s) value(c(share, inside), s), numeric(3)))
    range(ifelse(multiple == 0, 0, multiple * budget$total$lower), ifelse(multiple == 0, 0, multiple * budget$total$upper))
  }
  # A single coefficient has one of two values, and other terms all between them.
  if (length(present) == 1L && present %in% certain && length(budget$columns[[present]]) == 1L && !unbounded) return(rbind(ends(size), ends(-size)))
  range <- ends(c(size, -size))
  if (unbounded > 0) range[2L] <- Inf
  if (unbounded < 0) range[1L] <- -Inf
  rbind(range, deparse.level = 0L)
}

.budget_law <- function(budget, part, id, bounds, probability) {
  bounds <- range(bounds)
  structure(list(distribution = "budget", part = part, id = id, budget = budget, lower = bounds[1L], upper = bounds[2L], weight = probability),
            class = c("budget_law", "structured_law", "bt_law"))
}

# The priors of the coordinates of a budget, each given that its own gate and
# the total are open and averaged over the other gates.
.budget_laws <- function(budget) {
  law <- function(part, bounds, probability, id = part) .budget_law(budget, part, id, bounds, probability)
  out <- list()
  for (term in names(budget$columns)) for (j in seq_along(budget$columns[[term]])) {
    id <- budget$columns[[term]][j]
    out[[id]] <- law(term, .budget_range(budget, stats::setNames(1, id), stats::setNames(c(TRUE, TRUE), c(term, budget$id))), budget$terms[[term]], id)
  }
  out[[budget$id]] <- law(budget$id, .budget_range(budget, stats::setNames(1, budget$id), stats::setNames(TRUE, budget$id)), budget$total_inclusion)
  out
}

# The logarithm of the root of the unit variance, from draws of all parameters
.log_unit <- function(budget, draws) {
  if (is.null(budget$unit_variance)) return(numeric(nrow(draws)))
  if (!all(budget$unit_variance$ids %in% colnames(draws))) .total_stop("Supply draws of the parameters of the unit variance.")
  out <- budget$unit_variance$log_value(draws) / 2
  if (!is.numeric(out) || length(out) != nrow(draws) || !all(is.finite(out))) .total_stop("The unit variance has to be positive.")
  out
}

# The same budget and coordinates with a unit variance of one
# x * exp(log_factor) without an intermediate overflow
.rescale <- function(x, log_factor) sign(x) * exp(log(abs(x)) + log_factor)

.unit_budget <- function(budget, draws, unit = .log_unit(budget, draws)) {
  force(unit)
  budget$unit_variance <- NULL
  draws[, budget$id] <- .rescale(draws[, budget$id], unit)
  list(budget = budget, draws = draws)
}

# The prior of the residual SD of a compiled model, or of this SD times a factor,
# averages over the prior of the unit variance and the factor. 'multiple' is a function
# of prior draws of the coordinates 'ids' that may replace them, so that the
# factor and the unit variance use the same values.
bt_total_budget_part <- function(model, multiple = NULL, ids = character()) {
  budget <- if (inherits(model, "bt_model")) model$structured$budget
  if (!inherits(budget, "bt_total_budget")) .total_stop("Supply a model with a bt_total_budget().")
  used <- union(budget$unit_variance$ids, ids)
  log_scale <- bt_with_seed(1L, {
    draws <- if (length(used)) bt_prior_draws(model, 40000L, used)$values else matrix(0, 40000L, 0L)
    factor <- if (is.null(multiple)) list(draws = draws, log_factor = 0) else multiple(draws)
    if (!is.list(factor) || !is.numeric(factor$draws) || !identical(dim(factor$draws), dim(draws)) || !is.numeric(factor$log_factor) ||
        !length(factor$log_factor) %in% c(1L, nrow(draws)) || NROW(factor$log_factor) != length(factor$log_factor) || anyNA(factor$log_factor) || any(factor$log_factor == Inf)) {
      .total_stop("Return the matrix of draws and the logarithm of a factor for each of them.")
    }
    as.vector(factor$log_factor) - .log_unit(budget, factor$draws)
  })
  # A heavy tail can exceed the largest number.
  .multiply_law(budget$priors[[budget$id]], list(.group_multiples(exp(pmin(log_scale, log(.Machine$double.xmax) / 2)))))
}

# The prior of the realized share of all terms, given that the total and at least
# one term are open. Its weight is the probability of an open term given an open
# total. Without one the share is zero.
bt_total_budget_share <- function(budget) {
  if (!inherits(budget, "bt_total_budget")) .total_stop("Supply a bt_total_budget() declaration.")
  joint <- budget$gate_prior
  none <- if (any(budget$terms == 1)) 0 else if (is.null(joint)) prod(1 - budget$terms) else {
    closed <- matrix(joint$gates == budget$id, 1L, dimnames = list(NULL, joint$gates))
    bt_gate_probability(joint, closed) / budget$total_inclusion
  }
  whole <- budget$redistribute || all(budget$terms == 1)
  .budget_law(budget, "R2", "R2", c(if (whole) budget$share$lower else 0, budget$share$upper), 1 - none)
}

# The law of a part of a standard deviation, the standard deviation times the
# roots of independent shares
bt_total_budget_fraction <- function(law, shares) {
  if (!inherits(law, "budget_law") || law$lower < 0) .total_stop("Supply the prior of a standard deviation in a bt_total_budget().")
  valid <- vapply(shares, function(share) {
    if (is.numeric(share)) return(length(share) > 1L && all(is.finite(share)) && all(share > 0))
    inherits(share, "bt_law") && !inherits(share, c("structured_law", "bt_mixture")) && share$lower >= 0 && share$upper <= 1
  }, NA)
  if (!all(valid)) .total_stop("Supply laws between zero and one or draws for the shares.")
  .multiply_law(law, lapply(shares, function(share) if (is.numeric(share)) .group_multiples(sqrt(share)) else share))
}

# Groups of multiples have the range of all SDs.
.multiply_law <- function(law, shares) {
  shares <- lapply(shares, function(share) if (inherits(share, "bt_law")) share else c(share, list(lower = 0, upper = Inf)))
  law$fractions <- c(law$fractions, shares)
  for (side in c("lower", "upper")) law[[side]] <- law[[side]] * prod(sqrt(vapply(shares, `[[`, 0, side)))
  law
}

# A law of the budget is the law of the total, or of the share, times an
# independent multiple. The draws of the multiple do not depend on the state of
# the random number generator.
.budget_factors <- new.env(parent = emptyenv())
.budget_factor <- function(law, draws = 40000L) {
  budget <- law$budget
  key <- digest::digest(list(law$id, law$fractions, budget[c("terms", "total_inclusion", "alpha", "share", "redistribute", "columns", "basis", "gate_prior", "id")]),
                        algo = "xxhash64", serializeVersion = 2L)
  if (!identical(key, .budget_factors$key)) {
    .budget_factors$value <- bt_with_seed(1L, {
      states <- if (is.null(budget$gate_prior)) {
        matrix(stats::runif(draws * length(budget$terms)) < rep(budget$terms, each = draws), draws, dimnames = list(NULL, names(budget$terms)))
      } else bt_gate_draws(budget$gate_prior, draws)
      own <- intersect(c(law$part, budget$id), colnames(states))
      keep <- rowSums(!states[, own, drop = FALSE]) == 0
      if (law$part == "R2") {
        terms <- names(budget$terms)
        if (all(terms %in% colnames(states))) keep <- keep & rowSums(states[, terms, drop = FALSE]) > 0
      }
      if (!any(keep)) .total_unavailable("The prior has no draws of this event.")
      if (!all(keep)) states <- states[which(keep)[sample.int(sum(keep), draws, replace = TRUE)], , drop = FALSE]
      simulation <- .budget_simulation(budget, draws, states)
      multiple <- if (law$part == "R2") simulation$part else simulation$multiple[, law$id]
      for (share in law$fractions) {
        multiple <- multiple * if (inherits(share, "bt_law")) sqrt(.stratified_rng(share, draws)$value) else {
          share$multiple[sample.int(length(share$multiple), draws, replace = TRUE, prob = share$weight)]
        }
      }
      c(.group_multiples(multiple), if (law$part == "R2") list(density = .realized_share_density(budget, states)))
    })
    .budget_factors$key <- key
  }
  c(list(base = if (law$part == "R2") budget$share else budget$total), .budget_factors$value)
}

# The density of the realized share averages over the sets of open terms, which
# matter by the sum of their concentrations.
.realized_share_density <- function(budget, states) {
  terms <- names(budget$terms)
  joint <- budget$gate_prior
  if (length(terms) <= 12L) {
    states <- as.matrix(expand.grid(stats::setNames(rep(list(c(FALSE, TRUE)), length(terms)), terms)))[-1L, , drop = FALSE]
    states <- states[rowSums(!states[, budget$terms == 1, drop = FALSE]) == 0, , drop = FALSE]
    weight <- if (is.null(joint)) apply(states, 1L, function(open) prod(ifelse(open, budget$terms, 1 - budget$terms))) else {
      bt_gate_probability(joint, cbind(states, matrix(TRUE, nrow(states), 1L, dimnames = list(NULL, budget$id))))
    }
  } else {
    states <- vapply(terms, function(term) if (term %in% colnames(states)) states[, term] else rep(TRUE, nrow(states)), logical(nrow(states)))
    weight <- rep(1, nrow(states))
  }
  sums <- if (budget$redistribute) rep(1, nrow(states)) else signif(drop(states %*% budget$alpha), 12L)
  states <- states[weight > 0, , drop = FALSE]
  sums <- sums[weight > 0]
  weight <- weight[weight > 0]
  first <- which(!duplicated(sums))
  probability <- vapply(first, function(i) sum(weight[sums == sums[i]]), 0) / sum(weight)
  parts <- lapply(first, function(i) .budget_share_density(budget, terms[states[i, ]]))
  function(r) {
    out <- 0
    for (j in seq_along(parts)) out <- out + probability[j] * exp(parts[[j]](log(r), log1p(-r)))
    out
  }
}

# A few groups of similar multiples replace the draws, with the smallest groups
# at the ends.
.group_multiples <- function(x, groups = 800L) {
  least <- .Machine$double.xmin
  parts <- lapply(split(x, x < 0), function(x) {
    x <- sort(x)
    p <- (seq_along(x) - .5) / length(x)
    group <- floor(groups * asin(sqrt(p)) * 2 / pi)
    if (x[1L] == x[length(x)]) group[] <- 0
    cbind(tapply(x, group, mean), tapply(x, group, length))
  })
  parts <- do.call(rbind, parts)
  list(multiple = unname(ifelse(abs(parts[, 1L]) < least, least, parts[, 1L])), weight = unname(parts[, 2L]) / length(x))
}

.budget_law_evaluate <- function(law, x, what = c("density", "below", "above")) {
  .law_values(x)
  factor <- .budget_factor(law)
  up <- factor$multiple > 0
  out <- vapply(x, function(at) {
    if (at < law$lower || at > law$upper) return(c(density = 0, below = as.numeric(at > law$upper), above = as.numeric(at < law$lower))[what])
    z <- at / factor$multiple
    density <- function() {
      if (at == 0) return(.budget_density_at_zero(law, factor))
      if (!is.null(factor$density)) return(factor$density(at))
      sum(factor$weight * exp(bt_log_density(factor$base, z)) / abs(factor$multiple))
    }
    if (identical(what, "density")) return(density())
    p <- bt_law_probability(factor$base, z)
    c(density = density(),
      below = sum(factor$weight * ifelse(up, p$below, p$above)), above = sum(factor$weight * ifelse(up, p$above, p$below)))[what]
  }, numeric(length(what)))
  matrix(out, length(what), dimnames = list(what, NULL))
}

# Only a single factor of the order one leaves a finite density at zero.
# Multiples of both signs meet at zero, and the density is the mean of its limits.
.budget_density_at_zero <- function(law, factor) {
  orders <- unlist(.budget_zero_orders(law))
  least <- min(orders)
  if (least > 1) return(0)
  if (least < 1 || sum(orders == 1) > 1L) return(Inf)
  if (!is.null(factor$density)) return(factor$density(0))
  if (orders[1L] != 1) return(NA_real_)
  both <- any(factor$multiple < 0) && any(factor$multiple > 0)
  sum(factor$weight * exp(bt_log_density(factor$base, 0)) / abs(factor$multiple)) / (1 + both)
}

.budget_law_quantile <- function(law, p) {
  .law_values(p)
  if (any(p < 0 | p > 1)) .law_error("Quantile probabilities must be in [0, 1].")
  factor <- .budget_factor(law)
  if (length(factor$multiple) == 1L) return(factor$multiple * bt_quantile(factor$base, p))
  start <- bt_with_seed(1L, sort(sample(factor$multiple, 4000L, replace = TRUE, prob = factor$weight) * .stratified_rng(factor$base, 4000L)$value))
  below <- function(x) .budget_law_evaluate(law, x, "below")
  # The multiples of an SD can differ by many orders of magnitude.
  if (law$lower >= 0) {
    limits <- log(c(max(law$lower, .Machine$double.xmin), min(law$upper, .Machine$double.xmax)))
    return(vapply(p, function(p) {
      if (p == 0) return(law$lower)
      if (p == 1) return(law$upper)
      ends <- pmin(limits[2L], pmax(limits[1L], log(start[pmin(4000, pmax(1, round(4000 * (p + c(-.02, .02)))))])))
      while (below(exp(ends[1L])) > p && ends[1L] > limits[1L]) ends[1L] <- max(limits[1L], ends[1L] - 1)
      while (below(exp(ends[2L])) < p && ends[2L] < limits[2L]) ends[2L] <- min(limits[2L], ends[2L] + 1)
      if (below(exp(ends[1L])) >= p) return(exp(ends[1L]))
      exp(stats::uniroot(function(x) below(exp(x)) - p, ends, tol = 1e-8)$root)
    }, 0))
  }
  vapply(p, function(p) {
    if (p == 0) return(law$lower)
    if (p == 1) return(law$upper)
    ends <- start[pmin(4000, pmax(1, round(4000 * (p + c(-.02, .02)))))]
    width <- max(diff(ends), 1e-8 * abs(ends))
    while (below(ends[1L]) > p && ends[1L] > law$lower) ends[1L] <- max(law$lower, ends[1L] - (width <- 2 * width))
    while (below(ends[2L]) < p && ends[2L] < law$upper) ends[2L] <- min(law$upper, ends[2L] + (width <- 2 * width))
    stats::uniroot(function(x) below(x) - p, ends, tol = 1e-7 * max(abs(ends)))$root
  }, 0)
}

# A coordinate is the total times the roots of its shares and, for a coefficient
# of several, a direction. The smallest order of a factor decides.
.budget_zero_order <- function(law) min(unlist(.budget_zero_orders(law)))

.budget_zero_orders <- function(law) {
  c(.budget_factor_orders(law), 2 * vapply(Filter(function(share) inherits(share, "bt_law"), law$fractions), bt_zero_order, 0))
}

.budget_factor_orders <- function(law) {
  budget <- law$budget
  share <- budget$share
  end <- function(parameter, bound) if (bound) Inf else if (share$distribution == "beta") 2 * share$parameters[[parameter]] else 2
  if (law$part == "R2") {
    # Excluded terms leave a part of the share, whose order is the sum of the
    # concentrations of the fewest open terms.
    sure <- budget$terms == 1
    part <- if (!budget$redistribute && !all(sure) && length(sure) > 1L) if (any(sure)) sum(budget$alpha[sure]) else min(budget$alpha)
    return(c(bt_zero_order(share), part))
  }
  if (law$part == budget$id) return(c(bt_zero_order(budget$total), end("beta", share$upper < 1)))
  c(bt_zero_order(budget$total), end("alpha", share$lower > 0), if (length(budget$alpha) > 1L) 2 * budget$alpha[[law$part]],
    if (length(budget$columns[[law$part]]) > 1L) 1)
}

# The part of the graph with the coordinates 'nodes' of a budget, in the form of
# a structured plan
.budget_plan <- function(plan, budget, nodes) {
  p <- bt_program(prefix = "btSplitValue")
  total <- "btSplitTotal"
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
  unit <- if (is.null(budget$unit_variance)) "" else sprintf(" / sqrt(%s)", budget$unit_variance$node)
  value <- c(stats::setNames(p$define(sprintf("%s * sqrt(%s)%s", scale, rest, unit)), budget$id))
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
  mixture <- if (inherits(budget$total, "bt_mixture")) .mixture_code(budget$total, total, total)
  plan$choice <- mixture$node
  code <- c(code, if (is.null(mixture)) bt_law_jags(budget$total, total) else mixture$code)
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
  if (.sparse_partition(budget$alpha)) {
    # Logarithms of gamma amounts, which do not round to zero
    for (j in seq_len(k)) {
      parts[, j] <- log(.stratified_rng(prior("gamma", list(budget$alpha[[j]] + 1, 1)), n)$value) + log(stats::runif(n)) / budget$alpha[[j]]
    }
    if (budget$redistribute) parts[!open] <- -Inf
    parts <- exp(parts - pmax(apply(parts, 1L, max), -.Machine$double.xmax))
    parts <- parts / pmax(rowSums(parts), .Machine$double.xmin)
  } else {
    rest <- rep(1, n)
    for (j in seq_len(k - 1L)) {
      ratio <- .stratified_rng(prior("beta", list(budget$alpha[[j]], sum(budget$alpha[(j + 1L):k]))), n)$value
      parts[, j] <- rest * ratio
      rest <- rest * (1 - ratio)
    }
    parts[, k] <- rest
  }
  parts <- parts * open
  if (budget$redistribute) parts <- parts / pmax(rowSums(parts), .Machine$double.xmin)
  part <- rowSums(parts)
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
  list(total = total, multiple = multiple, values = multiple * total, points = atom == 1, part = part)
}

.budget_ids <- function(model, weights) intersect(names(weights)[weights != 0], model$structured$budget$ids)

# The prior of a contrast with coordinates of a budget. Given the shares, the
# directions and the gates, it is a multiple of the total plus the other
# coordinates. The law of one continuous coordinate outside of the budget, or
# of the total, is integrated exactly and the rest by draws, which do not
# depend on the state of the random number generator. A draw is a point when all
# its coordinates have point priors or closed gates. The density of a multiple
# of the total at its own origin is missing: it averages inverse multiples, and
# the ratio of densities there compares models without a total, not without the
# effect.
# 'also' names further coordinates to simulate.
# The last contrast is kept, because the ends and the density of a curve
# need the same draws many times.
.last_budget_contrast <- new.env(parent = emptyenv())
.budget_contrast <- function(model, weights, conditional, event, also = character()) {
  key <- digest::digest(list(model$priors, model$nulls, model$inclusion, model$groups, model$aliases, model$gates, model$gate_prior, weights, conditional, event, also),
                        algo = "xxhash64", serializeVersion = 2L)
  if (!identical(key, .last_budget_contrast$key)) {
    .last_budget_contrast$value <- .simulate_budget_contrast(model, weights, conditional, event, also)
    .last_budget_contrast$key <- key
  }
  .last_budget_contrast$value
}

.simulate_budget_contrast <- function(model, weights, conditional, event, also, draws = 40000L) {
  budget <- model$structured$budget
  opens <- .event_groups(model, weights, event)
  weights <- .fold_aliases(model, weights)
  weights <- weights[weights != 0]
  ids <- names(weights)
  own <- intersect(ids, budget$ids)
  others <- setdiff(ids, own)
  # One coordinate of each gate of the event gives the draws of the gate.
  deciding <- names(model$groups)[match(intersect(opens, names(model$gates)), model$groups)]
  prior <- bt_with_seed(1L, .prior_draws(model, draws, unique(c(ids, also, if (conditional) deciding))))
  gates <- .budget_events(budget, prior$gates)
  keep <- rep(TRUE, draws)
  if (conditional && length(opens) && all(opens %in% names(model$gates))) {
    missing <- setdiff(opens, colnames(gates))
    if (length(missing)) .total_unavailable("The prior of a part of the total does not depend on the inclusion of ", paste(missing, collapse = ", "), ".")
    keep <- rowSums(gates[, opens, drop = FALSE]) > 0
  }
  if (sum(keep) < 2L) .total_unavailable("The prior has no draws of this event.")
  value <- prior$values
  offset <- drop(value[, others, drop = FALSE] %*% weights[others])
  # Terms that cancel can leave a rounding error: 3 * 0.1 - 0.3 is not 0.
  offset[abs(offset) <= 1e-12 * drop(abs(value[, others, drop = FALSE]) %*% abs(weights[others]))] <- 0
  size <- if (length(own)) drop(prior$budget$multiple[, own, drop = FALSE] %*% weights[own]) else numeric(draws)
  scaled <- if (length(own)) prior$budget$total * size else numeric(draws)
  parts <- list()
  left <- keep
  for (id in others) {
    open <- if (model$groups[[id]] %in% colnames(gates)) prior$gates[, model$groups[[id]]] else rep(TRUE, draws)
    for (side in list(list(rows = open, law = model$priors[[id]]), list(rows = !open, law = model$nulls[[id]]))) {
      use <- left & side$rows & !prior$points[, id]
      if (!any(use) || inherits(side$law, c("structured_law", "bt_correlation"))) next
      laws <- if (inherits(side$law, "bt_mixture")) side$law$laws else list(side$law)
      share <- if (inherits(side$law, "bt_mixture")) side$law$probability else 1
      smooth <- vapply(laws, function(law) law$distribution != "point", NA)
      for (k in which(smooth)) {
        parts[[length(parts) + 1L]] <- list(law = laws[[k]], scale = rep(weights[[id]], sum(use)), weight = share[k] / sum(share[smooth]),
                                            offset = (offset + scaled - value[, id] * weights[[id]])[use])
      }
      left <- left & !use
    }
  }
  if (length(own)) {
    use <- left & rowSums(!prior$budget$points[, own, drop = FALSE]) > 0
    if (any(use)) {
      least <- .Machine$double.xmin
      scale <- ifelse(abs(size[use]) < least, least, size[use])
      parts[[length(parts) + 1L]] <- list(law = budget$total, scale = scale, weight = 1, offset = offset[use], own = TRUE)
      left <- left & !use
    }
  }
  if (any(!prior$points[left, others])) .total_unavailable("The prior of this contrast has no density with a closed form.")
  list(parts = parts, atoms = offset[left], n = sum(keep), values = value[left, , drop = FALSE], points = prior$points[left, , drop = FALSE])
}

# The values of other contrasts at an atom
.budget_atom_values <- function(contrast, rows, weights) {
  vapply(weights, function(w) {
    w <- w[w != 0]
    ids <- names(w)
    if (!all(contrast$points[rows, ids])) .ordinate_error("An eval_weights contrast is not deterministic at a reference atom.")
    value <- unique(drop(contrast$values[rows, ids, drop = FALSE] %*% w))
    if (diff(range(value)) > 1e-12 * max(1, abs(value))) .ordinate_error("An eval_weights contrast is not deterministic at a reference atom.")
    value[1L]
  }, 0)
}

.budget_probability <- function(model, weights, at, conditional = TRUE, event = NULL, tails = TRUE) {
  contrast <- .budget_contrast(model, weights, conditional, event)
  out <- vapply(at, function(x) {
    atoms <- bt_on_bounds(contrast$atoms, x)
    total <- c(density = 0, below = sum(atoms < x), above = sum(atoms > x), atom = sum(atoms == x))
    for (part in contrast$parts) {
      z <- (x - part$offset) / part$scale
      p <- if (tails) bt_law_probability(part$law, z) else list(density = exp(bt_log_density(part$law, z)), below = NA_real_, above = NA_real_)
      up <- part$scale > 0
      total <- total + part$weight * c(if (isTRUE(part$own) && any(bt_on_bounds(part$offset, x) == x)) NA_real_ else sum(p$density / abs(part$scale)),
                                       sum(ifelse(up, p$below, p$above)), sum(ifelse(up, p$above, p$below)), 0)
    }
    total / contrast$n
  }, numeric(4))
  dimnames(out) <- NULL
  list(density = out[1L, ], below = out[2L, ], above = out[3L, ], atom = out[4L, ])
}

# The partition of bt_linear_partition()
.budget_partition <- function(model, weights, thresholds, conditional, event, separate_atoms, eval_weights) {
  eval_weights <- lapply(eval_weights, function(w) .fold_aliases(model, w))
  also <- unique(unlist(lapply(eval_weights, function(w) names(w)[w != 0])))
  contrast <- .budget_contrast(model, weights, conditional, event, if (separate_atoms) also)
  continuous <- 1 - length(contrast$atoms) / contrast$n
  m <- length(thresholds)
  mass <- if (!m) continuous else {
    p <- vapply(thresholds, function(x) rowSums(vapply(contrast$parts, function(part) {
      p <- bt_law_probability(part$law, (x - part$offset) / part$scale)
      part$weight * c(sum(ifelse(part$scale > 0, p$below, p$above)), sum(ifelse(part$scale > 0, p$above, p$below)))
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
  ids <- names(weights)[weights != 0 & names(weights) %in% colnames(contrast$values)]
  list(continuous = mass, atoms = lapply(unique(contrast$atoms), function(x) {
    rows <- which(contrast$atoms == x)
    list(probability = length(rows) / contrast$n, locations = contrast$values[rows[1L], ids],
         values = if (length(eval_weights)) .budget_atom_values(contrast, rows, eval_weights))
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
  draws <- .unit_budget(budget, draws)$draws
  explained <- vapply(names(budget$columns), function(term) .budget_variance(budget, term, draws), numeric(nrow(draws)))
  dim(explained) <- c(nrow(draws), length(budget$columns))
  colnames(explained) <- names(budget$columns)
  sum <- rowSums(explained)
  total <- sum + draws[, budget$id]^2
  list(total = sqrt(total), explained = sqrt(sum), residual = draws[, budget$id], R2 = ifelse(total > 0, sum / total, NA_real_),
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
  if (!inherits(budget, "bt_total_budget")) .total_stop("Supply a bt_total_budget() declaration.")
  .check_open(budget, draws, open)
  if (!is.null(budget$unit_variance)) {
    unit <- .log_unit(budget, draws)
    scaled <- .unit_budget(budget, draws, unit)
    if (is.matrix(open)) unit[!open[, budget$id]] <- 0
    return(bt_total_budget_density(scaled$budget, scaled$draws, open) + unit)
  }
  if (is.matrix(open)) {
    out <- numeric(nrow(draws))
    key <- do.call(paste0, unname(as.data.frame(open + 0L)))
    for (state in unique(key)) {
      rows <- which(key == state)
      now <- colnames(open)[open[rows[1L], ]]
      if (budget$id %in% now) out[rows] <- bt_total_budget_density(budget, draws[rows, , drop = FALSE], setdiff(now, budget$id))
    }
    return(out)
  }
  tau <- draws[, budget$id]
  open <- intersect(names(budget$terms), open)
  if (!length(open)) {
    if (anyNA(tau)) .total_stop("Supply coordinates without missing values.")
    return(bt_log_density(budget$total, tau))
  }
  if (!all(unlist(budget$columns[open]) %in% colnames(draws))) .total_stop("Supply draws of the coordinates of the open terms.")
  variance <- vapply(open, function(term) .budget_variance(budget, term, draws), numeric(nrow(draws)))
  dim(variance) <- c(nrow(draws), length(open))
  if (anyNA(tau) || anyNA(variance)) .total_stop("Supply coordinates without missing values.")
  size <- lengths(budget$columns[open])
  alpha <- budget$alpha[open]
  direction <- sum(lgamma(size / 2) - size / 2 * log(pi)) +
    sum(vapply(budget$basis[open], function(x) as.numeric(determinant(x$moment)$modulus), 0)) / 2
  # At coefficients of zero the density can be zero or infinite, or its limit can
  # depend on the path. It is constant below this negligible size.
  variance <- pmax(variance, 1e-16 * tau^2)
  out <- rep(-Inf, length(tau))
  use <- tau > 0
  if (!any(use)) return(out)
  variance <- variance[use, , drop = FALSE]
  tau <- tau[use]
  share <- .budget_share_density(budget, open)
  explained <- rowSums(variance)
  total <- explained + tau^2
  dirichlet <- if (length(open) == 1L) (1 - size / 2) * log(explained) else {
    lgamma(sum(alpha)) - sum(lgamma(alpha)) + log(variance) %*% (alpha - size / 2) + (1 - sum(alpha)) * log(explained)
  }
  out[use] <- drop(bt_log_density(budget$total, sqrt(total)) + share(log(explained) - log(total), 2 * log(tau) - log(total)) + dirichlet +
    direction + log(tau) - 1.5 * log(total))
  out
}

.check_open <- function(budget, draws, open) {
  if (!is.matrix(draws) || !is.numeric(draws) || !budget$id %in% colnames(draws)) .total_stop("Supply draws of the coordinates of the budget.")
  parts <- c(names(budget$terms), budget$id)
  valid <- if (is.matrix(open)) is.logical(open) && !anyNA(open) && nrow(open) == nrow(draws) && identical(sort(colnames(open)), sort(parts)) else {
    is.character(open) && all(open %in% parts)
  }
  if (!valid) .total_stop("Name the open terms, or supply one logical column for each term and the residual.")
}

# Where the coordinates 'draws' can move along 'direction'. The total variance
# T^2 and its part explained by the terms are quadratic functions of the step.
# 'center' is the minimum of the one that varies faster there, and 'scale' the step
# that doubles this minimum. The density varies on this scale near the center and
# on the scale of the prior far from it, so that it is smooth in
# asinh((step - center) / scale). 'lower' and 'upper' are the nearest steps at
# which the residual SD, the total or the share leaves its range. Both the center
# and the scale are missing without a minimum above zero.
bt_total_budget_line <- function(budget, draws, direction, open = names(budget$terms)) {
  if (!inherits(budget, "bt_total_budget")) .total_stop("Supply a bt_total_budget() declaration.")
  ids <- budget$ids
  valid <- function(x) is.matrix(x) && is.numeric(x) && all(ids %in% colnames(x)) && !anyDuplicated(colnames(x)) && !anyNA(x[, ids])
  if (!valid(draws) || !valid(direction) || nrow(draws) != nrow(direction)) {
    .total_stop("Supply draws and directions of all coordinates of the budget without missing values.")
  }
  if (!is.null(budget$unit_variance)) {
    unit <- .log_unit(budget, draws)
    direction[, budget$id] <- .rescale(direction[, budget$id], unit)
    scaled <- .unit_budget(budget, draws, unit)
    return(bt_total_budget_line(scaled$budget, scaled$draws, direction, open))
  }
  draws <- draws[, ids, drop = FALSE]
  direction <- direction[, ids, drop = FALSE]
  .check_open(budget, draws, open)
  terms <- names(budget$terms)
  parts <- c(terms, budget$id)
  if (!is.matrix(open)) open <- matrix(parts %in% c(open, budget$id), nrow(draws), length(parts), byrow = TRUE, dimnames = list(NULL, parts))
  # Coefficients of the quadratic functions, one row per draw
  explained <- matrix(0, nrow(draws), 3L)
  for (term in terms) {
    x <- draws[, budget$columns[[term]], drop = FALSE]
    d <- direction[, budget$columns[[term]], drop = FALSE]
    moment <- budget$basis[[term]]$moment
    explained <- explained + open[, term] * cbind(rowSums((x %*% moment) * x), 2 * rowSums((x %*% moment) * d), rowSums((d %*% moment) * d))
  }
  tau <- draws[, budget$id]
  move <- direction[, budget$id]
  total <- explained + cbind(tau^2, 2 * tau * move, move^2)
  limits <- list(cbind(tau, move, 0))
  if (budget$total$lower > 0) limits <- c(limits, list(total - cbind(rep(budget$total$lower^2, nrow(draws)), 0, 0)))
  if (budget$total$upper < Inf) limits <- c(limits, list(cbind(rep(budget$total$upper^2, nrow(draws)), 0, 0) - total))
  if (budget$share$upper < 1) limits <- c(limits, list(budget$share$upper * total - explained))
  if (budget$share$lower > 0) {
    # Without a term that leaves its part to the residual
    known <- if (budget$redistribute) rowSums(open[, terms, drop = FALSE]) > 0 else rowSums(!open[, terms, drop = FALSE]) == 0
    limits <- c(limits, list(known * (explained - budget$share$lower * total)))
  }
  sides <- vapply(limits, .quadratic_limits, matrix(0, nrow(draws), 2L))
  dim(sides) <- c(nrow(draws), 2L, length(limits))
  turning <- function(quadratic, residual) {
    center <- ifelse(quadratic[, 3L] > 0, -quadratic[, 2L] / (2 * quadratic[, 3L]), NA_real_)
    # The minimum comes from the coordinates at the center, without cancellation.
    lowest <- draws + ifelse(is.na(center), 0, center) * direction
    least <- if (residual) lowest[, budget$id]^2 else numeric(nrow(draws))
    for (term in terms) least <- least + open[, term] * .budget_variance(budget, term, lowest)
    scale <- sqrt(least / quadratic[, 3L])
    usable <- is.finite(center) & is.finite(scale) & least > 1e-24 * total[, 1L]
    cbind(center = ifelse(usable, center, NA_real_), scale = ifelse(usable, scale, NA_real_))
  }
  turn <- turning(total, TRUE)
  effects <- turning(explained, FALSE)
  faster <- which(effects[, "scale"] < turn[, "scale"])
  turn[faster, ] <- effects[faster, ]
  cbind(turn,
        lower = apply(sides[, 1L, , drop = FALSE], 1L, max), upper = apply(sides[, 2L, , drop = FALSE], 1L, min),
        speed = sqrt(total[, 3L]))
}

# The coordinate of the proposal of IWMDE for draws 'x' between limits. It is
# nearly linear for draws with normal tails and logarithmic in heavy tails, which
# would dominate a normal proposal. 'log_slope' is that of x in the plan.
.tail_chart <- function(x, lower, upper, log_slope) {
  center <- stats::median(x)
  scale <- 3 * stats::mad(x)
  if (scale <= 0) scale <- stats::sd(x)
  if (!is.finite(scale) || scale <= 0) scale <- 1
  to <- function(value) asinh((value - center) / scale)
  list(x = to(x), lower = to(lower), upper = to(upper), log_slope = log_slope - log(scale) - .5 * log1p(((x - center) / scale)^2))
}

# The bt_ordinate_plan() of a quantity 'x' of every draw that moves coordinates of
# the budget by 'direction' per unit. 'log_kernel' has all factors of the
# posterior besides the prior of the budget. The density is smooth in
# u = asinh((x - center) / scale) of each draw, see bt_total_budget_line().
bt_total_budget_plan <- function(budget, x, draws, direction, open, log_kernel, gaussian = NULL, nuisance = NULL, lower = -Inf, upper = Inf) {
  if (!is.null(budget$unit_variance)) {
    unit <- .log_unit(budget, draws)
    direction[, budget$id] <- .rescale(direction[, budget$id], unit)
    scaled <- .unit_budget(budget, draws, unit)
    return(bt_total_budget_plan(scaled$budget, x, scaled$draws, direction, open, log_kernel, gaussian, nuisance, lower, upper))
  }
  line <- bt_total_budget_line(budget, draws, direction, open)
  n <- length(x)
  if (nrow(line) != n) .total_stop("Supply one draw of the coordinates for every value.")
  draws <- draws[, budget$ids, drop = FALSE]
  direction <- direction[, budget$ids, drop = FALSE]
  lower <- pmin(pmax(rep_len(lower, n), x + line[, "lower"]), x)
  upper <- pmax(pmin(rep_len(upper, n), x + line[, "upper"]), x)
  # One density needs one scale, and a normal row law none.
  smooth <- !is.na(line[, "scale"])
  if (!is.null(gaussian)) smooth <- smooth & is.na(gaussian[, 1L])
  center <- ifelse(smooth, x + line[, "center"], 0)
  scale <- ifelse(smooth, line[, "scale"], 1)
  to <- function(i, value) {
    z <- (value - center[i]) / scale[i]
    ifelse(smooth[i], asinh(z), z)
  }
  log_slope <- function(i, u) ifelse(smooth[i], log(scale[i]) + abs(u) + log1p(exp(-2 * abs(u))) - log(2), 0)
  # Values this far from the draw and the prior have no density. The search for
  # the tails would reach them on the stretched scale.
  far <- 1e5 * pmax(scale, abs(x), max(vapply(.mixture_laws(budget$total), bt_quantile, 0, .5)) / line[, "speed"])
  all <- seq_len(n)
  plan <- bt_ordinate_plan(
    proposal = .tail_chart(x, lower, upper, log_slope(all, to(all, x))),
    x = to(all, x), gaussian = gaussian, nuisance = nuisance, lower = to(all, lower), upper = to(all, upper),
    # The two coordinates have scales of their own.
    stratum = if (length(unique(smooth)) == 2L) as.integer(smooth),
    log_kernel = function(i, u) {
      value <- pmin(pmax(ifelse(smooth[i], center[i] + scale[i] * sinh(u), u), lower[i]), upper[i])
      out <- rep(-Inf, length(i))
      use <- !smooth[i] | abs(value) <= far[i]
      if (!any(use)) return(out)
      i <- i[use]
      value <- value[use]
      states <- if (is.matrix(open)) open[i, , drop = FALSE] else open
      prior <- bt_total_budget_density(budget, draws[i, , drop = FALSE] + (value - x[i]) * direction[i, , drop = FALSE], states)
      out[use] <- prior + log_kernel(i, value) + log_slope(i, u[use])
      out
    },
    inverse = function(i, at) {
      inside <- at >= lower[i] & at <= upper[i]
      u <- to(i, pmin(pmax(at, lower[i]), upper[i]))
      list(value = u, log_jacobian = ifelse(inside, -log_slope(i, u), -Inf))
    }
  )
  plan$display <- x
  plan$limits <- list(lower = lower, upper = upper)
  plan
}

# The bt_ordinate_plan() of the total SD, which scales all coordinates, or of
# the share 'R2', which turns them from the residual to the effects while the total
# and the division between the terms stay. The prior is a product of these
# parts, so that only one of them moves. 'log_likelihood' is a function of
# the numbers of draws and their new coordinates.
bt_total_budget_polar <- function(budget, part = c("total", "R2"), draws, open, log_likelihood, nuisance = NULL) {
  part <- match.arg(part)
  .check_open(budget, draws, open)
  if (!is.null(budget$unit_variance)) {
    unit <- .log_unit(budget, draws)
    scaled <- .unit_budget(budget, draws, unit)
    return(bt_total_budget_polar(scaled$budget, part, scaled$draws, open, nuisance = nuisance, log_likelihood = function(i, moved) {
      moved[, budget$id] <- .rescale(moved[, budget$id], -unit[i])
      log_likelihood(i, moved)
    }))
  }
  draws <- draws[, budget$ids, drop = FALSE]
  now <- bt_total_budget_draws(budget, draws)
  if (any(now$total <= 0)) .total_stop("Supply draws with a positive total.")
  if (part == "total") {
    return(bt_ordinate_plan(
      x = now$total, lower = budget$total$lower, upper = budget$total$upper, nuisance = nuisance,
      log_kernel = function(i, value) bt_log_density(budget$total, value) + log_likelihood(i, draws[i, , drop = FALSE] * (value / now$total[i]))
    ))
  }
  terms <- names(budget$terms)
  states <- if (is.matrix(open)) open[, terms, drop = FALSE] else matrix(terms %in% open, nrow(draws), length(terms), byrow = TRUE, dimnames = list(NULL, terms))
  if (any(rowSums(states) == 0) || any(now$R2 <= 0)) .total_stop("Supply draws with an effect of a term.")
  key <- do.call(paste0, unname(as.data.frame(states + 0L)))
  first <- match(unique(key), key)
  density <- lapply(first, function(i) .budget_share_density(budget, terms[states[i, ]]))
  state <- match(key, key[first])
  lower <- ifelse(budget$redistribute | rowSums(!states) == 0, budget$share$lower, 0)
  # The angle with R2 = sin(u)^2 has a bounded density for shapes above 1/2.
  angle <- function(share) asin(sqrt(pmin(1, pmax(0, share))))
  log_kernel <- function(i, u, log_share = pmax(2 * log(sin(u)), -700), log_rest = pmax(2 * log(cos(u)), -700)) {
    prior <- numeric(length(i))
    for (s in unique(state[i])) {
      use <- state[i] == s
      prior[use] <- density[[s]](log_share[use], log_rest[use])
    }
    moved <- draws[i, , drop = FALSE] * (sin(u) / sqrt(now$R2[i]))
    moved[, budget$id] <- now$total[i] * cos(u)
    prior + log_likelihood(i, moved)
  }
  plan <- bt_ordinate_plan(
    x = angle(now$R2), lower = angle(lower), upper = angle(budget$share$upper), nuisance = nuisance,
    # The prior of the share depends on the concentration of the open terms.
    stratum = if (!budget$redistribute) signif(drop(states %*% budget$alpha), 12L),
    log_kernel = function(i, u) log_kernel(i, u) + log(pmax(sin(2 * u), .Machine$double.xmin)),
    inverse = function(i, at) {
      inside <- at >= lower[i] & at <= budget$share$upper
      u <- angle(at)
      # The density has its limit at both ends.
      at <- pmin(1, pmax(0, at))
      list(value = u, log_jacobian = ifelse(inside, 0, -Inf), log_kernel = log_kernel(i, u, log(at), log1p(-at)))
    }
  )
  plan$display <- now$R2
  plan$limits <- list(lower = lower, upper = rep(budget$share$upper, length(lower)))
  plan
}

# The interval around zero in which a + b x + c x^2 is not negative, for rows
# (a, b, c) that are not negative at zero
.quadratic_limits <- function(q) {
  a <- pmax(q[, 1L], 0)
  b <- q[, 2L]
  c <- q[, 3L]
  root <- sqrt(pmax(b^2 - 4 * a * c, 0))
  crosses <- b^2 > 4 * a * c
  # Two forms of the roots without cancellation
  s <- -(b + ifelse(b >= 0, 1, -1) * root) / 2
  roots <- cbind(ifelse(c != 0, s / c, NA_real_), ifelse(s != 0, a / s, NA_real_))
  # The function falls below zero at the root on this side
  falls <- cbind(b + 2 * c * roots[, 1L], b + 2 * c * roots[, 2L])
  left <- ifelse(crosses & !is.na(roots) & roots <= 0 & falls > 0, roots, -Inf)
  right <- ifelse(crosses & !is.na(roots) & roots >= 0 & falls < 0, roots, Inf)
  cbind(pmax(left[, 1L], left[, 2L]), pmin(right[, 1L], right[, 2L]))
}

# The log density of the share of the variance that belongs to the open terms,
# as a function of the logarithms of the share and of the rest.
# When the residual receives the shares of the closed ones, it is the share of
# all terms times a beta variable x, by quadrature over the latter. Both factors
# and their complements have logarithms without rounding. For a small product
# the integrand has its mass at one end of the range of log(x), at the other, or
# between them, so that the nodes have almost equal steps in the logit up to 40,
# which resolve the narrower factor, and reach far enough for the powers at both ends.
.budget_share_density <- function(budget, open) {
  closed <- setdiff(names(budget$terms), open)
  share <- budget$share
  if (budget$redistribute || !length(closed)) {
    return(function(log_r, log_rest) {
      r <- exp(log_r)
      inside <- r >= share$lower & r <= share$upper
      ifelse(inside, .share_log_density(share, cbind(log_r), cbind(log_rest)), -Inf)
    })
  }
  a <- sum(budget$alpha[open])
  b <- sum(budget$alpha[closed])
  slowest <- min(1, b, if (share$distribution == "beta") unlist(share$parameters))
  spread <- diff(stats::qlogis(bt_quantile(share, c(.25, .75)))) / 1.35
  step <- min(.3, .4 / sqrt(1 / spread^2 + (a + b) / 4)) / 40
  ends <- asinh(max(105, 40 + 40 / slowest) / 40)
  t <- seq(-ends, ends + step, by = step)
  node <- 40 * sinh(t)
  log_p <- stats::plogis(node, log.p = TRUE)
  log_q <- stats::plogis(-node, log.p = TRUE)
  log_weight <- log(40 * step * cosh(t)) + log_p + log_q
  # Logarithms of c + width * exp(end), by row and node
  add <- function(c, width, end) {
    x <- outer(log(width), end, "+")
    y <- matrix(log(c), length(c), length(end))
    pmax(x, y) + log1p(exp(-abs(x - y)))
  }
  # The density of a small share is a sum of two powers, one for each factor. Two
  # values, at the logarithms -40 and -30, determine their coefficients.
  orders <- c(a, if (share$lower > 0) Inf else bt_zero_order(share))
  order <- min(orders)
  gap <- min(10, abs(diff(orders)))
  relative <- function(log_r) if (gap > 0) expm1(gap * (log_r + 40)) / gap else log_r + 40
  tail <- function(density) {
    known <- density(c(-40, -30), c(0, 0))
    change <- 1 - exp(known[2L] - known[1L] - (order - 1) * 10)
    function(log_r, log_rest) {
      out <- numeric(length(log_r))
      zero <- log_r == -Inf
      small <- log_r < -40 & !(zero & order != 1)
      if (any(zero & order != 1)) out[zero] <- if (order > 1) -Inf else Inf
      if (any(small)) {
        x <- log_r[small]
        out[small] <- known[1L] + (if (order == 1) 0 else (order - 1) * (x + 40)) + log1p(-change * relative(x) / relative(-30))
      }
      # The other end has the sum of the orders of the complements.
      one <- log_rest == -Inf
      if (any(one)) out[one] <- if (share$upper < 1) -Inf else c(Inf, density(-1e-13, log(1e-13)), -Inf)[2 + sign(b + last - 1)]
      rest <- !small & !zero & !one
      if (any(rest)) out[rest] <- density(log_r[rest], log_rest[rest])
      out
    }
  }
  last <- if (share$distribution == "beta") share$parameters$beta else 1
  exact <- function(r) {
    out <- rep(-Inf, length(r))
    use <- which(r > 0 & r < share$upper)
    if (!length(use)) return(out)
    r <- r[use]
    lower <- r / share$upper
    upper <- if (share$lower > 0) pmin(1, r / share$lower) else rep(1, length(r))
    width <- upper - lower
    log_x <- add(lower, width, log_p)
    log_rest <- add(1 - upper, width, log_q)
    log_less <- add(r * (1 / share$upper - 1), width, log_p) - log_x
    value <- .share_log_density(share, log(r) - log_x, log_less) + (a - 2) * log_x + (b - 1) * log_rest - lbeta(a, b)
    value <- sweep(value, 2L, log_weight, "+")
    peak <- apply(value, 1L, max)
    out[use] <- log(width) + peak + log(rowSums(exp(value - peak)))
    out
  }
  if (share$lower > 0 || share$upper < 1) {
    return(tail(function(log_r, log_rest) unlist(lapply(split(exp(log_r), ceiling(seq_along(log_r) * length(node) / 1e6)), exact), use.names = FALSE)))
  }
  grid <- seq(-40, 30, by = .1)
  value <- unlist(lapply(split(stats::plogis(grid), ceiling(seq_along(grid) * length(node) / 1e6)), exact), use.names = FALSE)
  smooth <- stats::splinefun(grid, value, method = "natural")
  tail(function(log_r, log_rest) smooth(log_r - log_rest))
}

# The log density of a share from the logarithms of the share and the rest
.share_log_density <- function(law, log_r, log_rest) {
  if (law$distribution != "beta") return(matrix(bt_log_density(law, pmin(law$upper, pmax(law$lower, as.vector(exp(log_r))))), nrow(log_r)))
  power <- unlist(law$parameters[c("alpha", "beta")]) - 1
  middle <- bt_quantile(law, .5)
  # A power of zero is constant up to the end of the range.
  part <- function(power, x) if (power == 0) 0 * is.finite(x) else power * x
  bt_log_density(law, middle) + part(power[[1L]], log_r - log(middle)) + part(power[[2L]], log_rest - log1p(-middle))
}
