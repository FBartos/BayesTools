# Joint prior of the inclusion gates of a model.
#
# The gates of a compiled model are independent Bernoulli variables. A joint
# prior replaces their law through the ratio of the two, a constant for each
# cell of configurations with the same probability. Configuration z is in
# cell 1 + sum(stride*z). With a shared inclusion rate the cells count the
# open gates, so their number grows linearly with the gates. A weight that
# depends on the configuration needs one cell for each of them.
#
# A 'total' gate closes all others. Their own gates then have no effect, and
# the events and probabilities below describe the effective configuration.
bt_gate_prior <- function(probability, rate = NULL, total = NULL, required = FALSE, weight = NULL) {
  fail <- function(message, class = "BayesTools_gate_prior_error") .model_stop(message, class)
  gates <- names(probability)
  if (!is.numeric(probability) || !length(probability) || !.valid_ids(gates) ||
      any(!is.finite(probability) | probability <= 0 | probability >= 1)) {
    fail("Name an inclusion probability between zero and one for every gate.")
  }
  if (!is.null(total) && (!is.character(total) || length(total) != 1L || !total %in% gates)) {
    fail("The total must be one of the gates.")
  }
  if (!isTRUE(required) && !isFALSE(required)) fail("Supply TRUE or FALSE for 'required'.")
  if (!is.null(weight) && !is.function(weight)) fail("Supply a function that returns log weights.")
  terms <- setdiff(gates, total)
  gates <- c(terms, total)
  probability <- probability[gates]
  n <- length(terms)
  if (!n && (required || !is.null(rate) || !is.null(weight))) fail("A joint prior needs a gate besides the total.")
  if (!is.null(rate)) {
    if (!inherits(rate, "bt_law") || !identical(rate$distribution, "beta") || rate$lower > 0 || rate$upper < 1) {
      fail("Use an untruncated Beta prior for a shared inclusion rate.")
    }
    if (diff(range(probability[terms])) > 1e-10) fail("Gates with a shared rate need equal probabilities.")
  }
  out <- list(gates = gates, terms = terms, total = total, reference = probability,
              configurations = 2^n + !is.null(total), mode = stats::setNames(as.integer(probability >= .5), gates))
  if (is.null(rate) && is.null(weight) && !required) return(structure(out, class = "bt_gate_prior"))

  counts <- is.null(weight) && diff(range(probability[terms])) <= 1e-10
  if (!counts && n > 12L) {
    fail("A joint prior with unequal or weighted gates supports at most twelve of them.", "BayesTools_gate_prior_unavailable")
  }
  states <- if (counts) matrix(0:n, dimnames = list(NULL, "open")) else {
    as.matrix(expand.grid(stats::setNames(rep(list(0:1), n), terms), KEEP.OUT.ATTRS = FALSE))
  }
  open <- rowSums(states)
  reference <- if (counts) n*log1p(-probability[[1L]]) + open*stats::qlogis(probability[[1L]]) else {
    drop(states %*% stats::qlogis(probability[terms])) + sum(log1p(-probability[terms]))
  }
  mass <- if (is.null(rate)) reference else {
    a <- rate$parameters$alpha
    b <- rate$parameters$beta
    lbeta(a + open, b + n - open) - lbeta(a, b)
  }
  if (required) mass[open == 0] <- -Inf
  size <- if (counts) choose(n, open) else rep(1, length(open))
  normalize <- function(mass) {
    peak <- max(mass + log(size))
    if (!is.finite(peak)) fail("No configuration is admissible under the joint prior.")
    p <- exp(mass - peak)
    p/sum(p*size)
  }
  # Weights apply to the open total. A closed one leaves the others unused.
  weighted <- mass
  if (!is.null(weight)) {
    value <- weight(states == 1)
    if (!is.numeric(value) || length(value) != length(mass) || anyNA(value) || any(value == Inf)) {
      fail("Return one log weight for every configuration.")
    }
    weighted <- mass + value
  }
  p <- normalize(weighted)
  stride <- if (counts) rep(1, n) else 2^(seq_len(n) - 1)
  cells <- length(p)
  # Samplers change one gate at a time. A gated total connects all states.
  if (!counts && is.null(total)) {
    reached <- seq_along(p) == which.max(p)
    repeat {
      more <- reached
      for (step in stride) {
        at <- which(reached) - 1
        more[1 + ifelse(at %/% step %% 2 == 1, at - step, at + step)] <- TRUE
      }
      more <- more & p > 0
      if (all(more == reached)) break
      reached <- more
    }
    if (any(p > 0 & !reached)) {
      fail("Admissible configurations of a joint prior must be connected by changes of one gate.", "BayesTools_gate_prior_unavailable")
    }
  }
  if (!is.null(total)) {
    p <- c((1 - probability[[total]])*normalize(mass), probability[[total]]*p)
    reference <- c(reference + log1p(-probability[[total]]), reference + log(probability[[total]]))
    stride <- c(stride, cells)
  }
  log_ratio <- log(p) - reference
  ratio <- exp(log_ratio - max(log_ratio))
  if (any(p > 0 & ratio == 0)) fail("The joint prior odds of the gates exceed the numerical range.")
  out$stride <- stats::setNames(stride, gates)
  out$probability <- p
  out$ratio <- ratio
  out$states <- states
  out$size <- size
  out$exchangeable <- counts
  best <- which.max(p) - 1
  state <- states[1 + best %% cells, ]
  out$mode <- stats::setNames(as.integer(c(if (counts) seq_len(n) <= state else state, if (!is.null(total)) best >= cells)), gates)
  out$configurations <- sum(size[.gate_open_cells(out) > 0]) + !is.null(total)
  structure(out, class = "bt_gate_prior")
}

# Cells of the configurations with an open total, and their probabilities
.gate_open_cells <- function(prior) {
  cells <- nrow(prior$states)
  if (is.null(prior$total)) prior$probability else prior$probability[cells + seq_len(cells)]
}

.gate_check <- function(prior) {
  if (!inherits(prior, "bt_gate_prior")) .model_stop("Supply a joint prior from bt_gate_prior().", "BayesTools_gate_prior_error")
}

# The prior probability that exactly the given gates have an effect. 'open'
# has one row per configuration and one column per gate.
bt_gate_probability <- function(prior, open) {
  .gate_check(prior)
  if (is.null(dim(open)) || !all(prior$gates %in% colnames(open))) {
    .model_stop("Supply one column for every gate.", "BayesTools_gate_prior_error")
  }
  open <- open[, prior$gates, drop = FALSE] == 1
  terms <- open[, prior$terms, drop = FALSE]
  on <- if (is.null(prior$total)) rep(TRUE, nrow(open)) else open[, prior$total]
  p <- if (is.null(prior$stride)) {
    p <- prior$reference[prior$terms]
    exp(drop(terms %*% stats::qlogis(p)) + sum(log1p(-p)))*(if (is.null(prior$total)) 1 else prior$reference[[prior$total]])
  } else .gate_open_cells(prior)[1 + drop(terms %*% prior$stride[prior$terms])]
  closed <- if (is.null(prior$total)) 0 else 1 - prior$reference[[prior$total]]
  unname(ifelse(on, p, ifelse(rowSums(terms) == 0, closed, 0)))
}

# Prior log probabilities of gate states in a model. 'open' may name some of
# its gates. The others are summed out. A closed total does not close the
# gates here: these are the states that the sampler visits.
.gate_log_mass <- function(model, open) {
  prior <- model$gate_prior
  joint <- if (!is.null(prior$stride)) intersect(colnames(open), prior$gates)
  out <- numeric(nrow(open))
  for (key in setdiff(colnames(open), joint)) {
    p <- model$inclusion[[key]]
    out <- out + ifelse(open[, key] == 1, log(p), log1p(-p))
  }
  if (!length(joint)) return(out)
  terms <- intersect(prior$terms, joint)
  cells <- nrow(prior$states)
  mass <- matrix(prior$probability, cells)
  if (length(prior$total)) {
    if (prior$total %in% joint) mass <- mass[, 1 + (open[, prior$total] == 1), drop = FALSE] else mass <- matrix(rowSums(mass), cells)
  }
  if (ncol(mass) == 1L) mass <- mass[, rep(1L, nrow(open)), drop = FALSE]
  free <- length(prior$terms) - length(terms)
  out + log(vapply(seq_len(nrow(open)), function(i) {
    on <- open[i, terms] == 1
    if (prior$exchangeable) return(sum(choose(free, 0:free)*mass[1 + sum(on) + 0:free, i]))
    sum(mass[colSums(t(prior$states[, terms, drop = FALSE]) != on) == 0, i])
  }, 0))
}

# The prior of the sum of values over the open gates, given that the gates
# 'given' are open. The offset is part of the sum unless the total is closed.
# With more than 'cells' different sums, similar ones are averaged.
bt_gate_sum <- function(prior, values, given = character(), offset = 0, cells = Inf) {
  .gate_check(prior)
  if (!is.numeric(values) || !all(prior$terms %in% names(values)) || any(!is.finite(values[prior$terms])) ||
      !is.character(given) || !all(given %in% prior$gates)) {
    .model_stop("Supply one finite value for every gate besides the total.", "BayesTools_gate_prior_error")
  }
  if (!.law_scalar(offset)) .model_stop("Supply one finite offset.", "BayesTools_gate_prior_error")
  if (!identical(cells, Inf) && !.draw_integer(cells, 2L)) .model_stop("Use at least two cells.", "BayesTools_gate_prior_error")
  values <- values[prior$terms]
  condition <- setdiff(given, prior$total)
  counts <- isTRUE(prior$exchangeable)
  merge <- function(value, open, mass) {
    keep <- mass > 0
    value <- signif(value[keep], 12)
    key <- paste(format(value, digits = 15), open[keep])
    first <- !duplicated(key)
    list(value = value[first], open = open[keep][first],
         mass = as.vector(rowsum(mass[keep], match(key, key[first]), reorder = TRUE)))
  }
  if (is.null(prior$stride) || counts) {
    # Independent gates carry their probabilities, exchangeable ones the
    # number of configurations.
    out <- list(value = 0, open = 0, mass = 1)
    for (id in prior$terms) {
      p <- if (counts) c(1, 1) else c(1 - prior$reference[[id]], prior$reference[[id]])
      if (id %in% condition) p[1L] <- 0
      out <- merge(c(out$value, out$value + values[[id]]), c(out$open, out$open + counts), c(p[1L]*out$mass, p[2L]*out$mass))
      if (length(out$mass) > 65536L) .model_stop("The gates have too many different values.", "BayesTools_gate_prior_unavailable")
    }
    if (counts) out$mass <- out$mass*.gate_open_cells(prior)[1 + out$open]
    else if (!is.null(prior$total)) out$mass <- out$mass*prior$reference[[prior$total]]
  } else {
    mass <- .gate_open_cells(prior)*(rowSums(prior$states[, condition, drop = FALSE]) == length(condition))
    out <- list(value = drop(prior$states %*% values), open = 0*mass, mass = mass)
  }
  out$value <- out$value + offset
  if (!is.null(prior$total) && !length(given)) {
    out$value <- c(out$value, 0)
    out$mass <- c(out$mass, 1 - prior$reference[[prior$total]])
  }
  out <- merge(out$value, 0*out$value, out$mass)
  if (!length(out$mass)) .model_stop("No configuration opens these gates.", "BayesTools_gate_prior_error")
  order <- order(out$value)
  value <- out$value[order]
  probability <- out$mass[order]/sum(out$mass)
  if (length(value) > cells) {
    # Average within bins, but keep the state without any contribution.
    from <- min(value[value != 0])
    group <- ifelse(value == 0, 0, 1 + pmin(floor((cells - 1)*(value - from)/(max(value) - from)), cells - 2))
    mass <- as.vector(rowsum(probability, group))
    value <- as.vector(rowsum(value*probability, group))/mass
    probability <- mass
  }
  data.frame(value = value, probability = probability)
}

# The prior probability that each gate has an effect
bt_gate_inclusion <- function(prior) {
  .gate_check(prior)
  total <- if (is.null(prior$total)) 1 else prior$reference[[prior$total]]
  p <- if (is.null(prior$stride)) prior$reference[prior$terms]*total else {
    mass <- .gate_open_cells(prior)
    if (prior$exchangeable) {
      rep(sum(mass*prior$size*prior$states)/length(prior$terms), length(prior$terms))
    } else drop(crossprod(prior$states, mass))
  }
  c(stats::setNames(p, prior$terms), if (!is.null(prior$total)) prior$reference[prior$total])
}

# Independent configurations from the joint prior
bt_gate_draws <- function(prior, n) {
  .gate_check(prior)
  if (!.draw_integer(n, 1L)) .model_stop("Use a positive number of draws.", "BayesTools_gate_prior_error")
  terms <- prior$terms
  k <- length(terms)
  uniform <- matrix(stats::runif(n*k), n)
  open <- if (is.null(prior$stride)) sweep(uniform, 2L, prior$reference[terms], "<") else {
    cell <- sample.int(length(prior$size), n, replace = TRUE, prob = .gate_open_cells(prior)*prior$size)
    if (prior$exchangeable) {
      # A uniform subset with the drawn number of open gates
      ranks <- matrix(0, n, k)
      ranks[order(row(uniform), uniform)] <- rep(seq_len(k), n)
      ranks <= prior$states[cell, 1L]
    } else prior$states[cell, , drop = FALSE] == 1
  }
  colnames(open) <- terms
  if (is.null(prior$total)) return(open)
  on <- stats::runif(n) < prior$reference[[prior$total]]
  open <- open & on
  out <- cbind(open, on)
  colnames(out) <- prior$gates
  out
}

# Log weights that dilute the prior of redundant terms: the determinant of
# the correlation matrix of the included columns to a power. 'groups' assigns
# the columns of X to terms, 'terms' has the term of every gate, 'always' has
# terms that the prior always includes, and 'base' has the terms that every
# model includes, whose columns are projected out.
bt_gate_dilution <- function(X, groups, terms, power, always = character(), base = character()) {
  fail <- function(message, class = "BayesTools_gate_prior_error") .model_stop(message, class)
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) || length(groups) != ncol(X) ||
      !all(c(terms, always, base) %in% groups) || anyDuplicated(c(terms, always, base))) {
    fail("Assign the columns of a finite matrix to distinct terms.")
  }
  if (!.law_scalar(power) || power < 0) fail("Use a nonnegative power.")
  project <- qr(X[, groups %in% base, drop = FALSE])
  basis <- lapply(c(terms, always), function(term) {
    part <- X[, groups == term, drop = FALSE]
    projected <- qr(qr.resid(project, part), tol = 1e-10)
    if (projected$rank < ncol(part)) {
      fail(paste0("The terms of every model span the columns of ", term, "."), "BayesTools_gate_prior_unavailable")
    }
    qr.Q(projected)
  })
  function(states) apply(states, 1L, function(open) {
    active <- c(open == 1, rep(TRUE, length(always)))
    if (sum(active) < 2L) return(0)
    Q <- do.call(cbind, basis[active])
    singular <- svd(Q, nu = 0, nv = 0)$d
    # Terms with linearly dependent columns have no joint model.
    if (length(singular) < ncol(Q) || min(singular) <= max(dim(Q))*.Machine$double.eps*max(singular)) return(-Inf)
    power*2*sum(log(singular))
  })
}
