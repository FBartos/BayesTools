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
# has one row per configuration and one column per gate. Missing states are
# summed out.
bt_gate_probability <- function(prior, open) {
  .gate_check(prior)
  if (is.null(dim(open)) || !all(prior$gates %in% colnames(open))) {
    .model_stop("Supply one column for every gate.", "BayesTools_gate_prior_error")
  }
  open <- as.matrix(open[, prior$gates, drop = FALSE])
  if (!all(open %in% c(0, 1, NA))) .model_stop("Use the states zero, one and NA.", "BayesTools_gate_prior_error")
  terms <- open[, prior$terms, drop = FALSE]
  p <- if (is.null(prior$stride)) {
    reference <- prior$reference[prior$terms]
    factor <- ifelse(is.na(terms), 1, sweep(terms, 2L, reference, "*") + sweep(1 - terms, 2L, 1 - reference, "*"))
    apply(factor, 1L, prod) * (if (is.null(prior$total)) 1 else prior$reference[[prior$total]])
  } else {
    mass <- .gate_open_cells(prior)
    vapply(seq_len(nrow(terms)), function(i) .gate_pattern_mass(prior, terms[i, ], mass), 0)
  }
  if (is.null(prior$total)) return(unname(p))
  on <- open[, prior$total]
  closed <- (1 - prior$reference[[prior$total]]) * (rowSums(terms, na.rm = TRUE) == 0)
  unname(ifelse(is.na(on), p + closed, ifelse(on == 1, p, closed)))
}

# The sum of the masses of all cells that agree with the states of the terms
.gate_pattern_mass <- function(prior, state, mass) {
  known <- !is.na(state)
  if (prior$exchangeable) {
    free <- 0:sum(!known)
    return(sum(choose(length(free) - 1, free) * mass[1 + sum(state[known]) + free]))
  }
  sum(mass[colSums(t(prior$states[, known, drop = FALSE]) != state[known]) == 0])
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
  state <- matrix(NA_real_, nrow(open), length(prior$terms), dimnames = list(NULL, prior$terms))
  state[, terms] <- open[, terms]
  out + log(vapply(seq_len(nrow(open)), function(i) .gate_pattern_mass(prior, state[i, ], mass[, i]), 0))
}

# The prior of the sum of values over the open gates, given that the gates
# 'given' are open. The offset is part of the sum unless the total is closed.
# With more than 'nodes' sums between the smallest and the largest one, a
# Gauss rule replaces them. It has the same expectation of polynomials of
# degree 2*nodes - 1 in the logarithm of the sum.
bt_gate_sum <- function(prior, values, given = character(), offset = 0, nodes = Inf) {
  .gate_check(prior)
  if (!is.numeric(values) || !all(prior$terms %in% names(values)) || any(!is.finite(values[prior$terms])) ||
      !is.character(given) || !all(given %in% prior$gates)) {
    .model_stop("Supply one finite value for every gate besides the total.", "BayesTools_gate_prior_error")
  }
  if (!.law_scalar(offset)) .model_stop("Supply one finite offset.", "BayesTools_gate_prior_error")
  if (!identical(nodes, Inf) && !.draw_integer(nodes, 2L)) .model_stop("Use at least two nodes.", "BayesTools_gate_prior_error")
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
  inside <- value != 0 & value > min(value[value != 0], Inf) & value < max(value)
  if (sum(inside) > nodes) {
    positive <- all(value >= 0)
    rule <- .gauss_rule(if (positive) log(value[inside]) else value[inside], probability[inside], nodes)
    value <- c(value[!inside], if (positive) exp(rule$x) else rule$x)
    probability <- c(probability[!inside], rule$w)
    order <- order(value)
    value <- value[order]
    probability <- probability[order]
  }
  data.frame(value = value, probability = probability)
}

# The Gauss rule with n points of a discrete distribution (Lanczos)
.gauss_rule <- function(x, w, n) {
  center <- mean(range(x))
  half <- diff(range(x))/2
  z <- (x - center)/half
  Q <- matrix(0, length(x), n)
  a <- numeric(n)
  b <- numeric(n - 1L)
  q <- sqrt(w/sum(w))
  for (j in seq_len(n)) {
    Q[, j] <- q
    r <- z*q
    a[j] <- sum(q*r)
    if (j == n) break
    for (pass in 1:2) r <- r - Q[, seq_len(j)] %*% crossprod(Q[, seq_len(j), drop = FALSE], r)
    b[j] <- sqrt(sum(r^2))
    q <- drop(r)/b[j]
  }
  J <- diag(a, n)
  J[cbind(seq_len(n - 1L), 2:n)] <- J[cbind(2:n, seq_len(n - 1L))] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = center + half*e$values, w = sum(w)*e$vectors[1L, ]^2)
}

# The prior probability that each gate has an effect
bt_gate_inclusion <- function(prior) {
  .gate_check(prior)
  total <- if (is.null(prior$total)) 1 else prior$reference[[prior$total]]
  k <- length(prior$terms)
  p <- if (is.null(prior$stride)) prior$reference[prior$terms]*total else {
    mass <- .gate_open_cells(prior)*prior$size
    # The share of the open terms, or the state of every term
    open <- if (prior$exchangeable) prior$states[, 1L, drop = FALSE]/k else prior$states
    # A gate that every configuration requires has probability one without rounding.
    rep_len(ifelse(colSums(open < 1 & mass > 0) == 0, total, colSums(open*mass)), k)
  }
  c(stats::setNames(p, prior$terms), if (!is.null(prior$total)) prior$reference[prior$total])
}

# Independent configurations from the joint prior. A closed total closes the
# other gates, or they keep the states that a sampler visits.
bt_gate_draws <- function(prior, n, effective = TRUE) {
  .gate_check(prior)
  if (!.draw_integer(n, 1L)) .model_stop("Use a positive number of draws.", "BayesTools_gate_prior_error")
  if (!isTRUE(effective) && !isFALSE(effective)) .model_stop("Set 'effective' to TRUE or FALSE.", "BayesTools_gate_prior_error")
  terms <- prior$terms
  k <- length(terms)
  uniform <- matrix(stats::runif(n*k), n)
  if (!is.null(prior$total)) on <- stats::runif(n) < prior$reference[[prior$total]]
  open <- if (is.null(prior$stride)) sweep(uniform, 2L, prior$reference[terms], "<") else {
    cells <- length(prior$size)
    cell <- sample.int(cells, n, replace = TRUE, prob = .gate_open_cells(prior)*prior$size)
    if (!is.null(prior$total) && !effective) {
      cell[!on] <- sample.int(cells, sum(!on), replace = TRUE, prob = prior$probability[seq_len(cells)]*prior$size)
    }
    if (prior$exchangeable) {
      # A uniform subset with the drawn number of open gates
      ranks <- matrix(0, n, k)
      ranks[order(row(uniform), uniform)] <- rep(seq_len(k), n)
      ranks <= prior$states[cell, 1L]
    } else prior$states[cell, , drop = FALSE] == 1
  }
  colnames(open) <- terms
  if (is.null(prior$total)) return(open)
  if (effective) open <- open & on
  out <- cbind(open, on)
  colnames(out) <- prior$gates
  out
}

# Log weights that dilute the prior of redundant predictors: the determinant
# of the cross-product of the orthonormal columns of the included groups to a
# power.
# 'groups' assigns the columns of X to terms, 'sources' names the predictors
# that each term reads, 'terms' has the term of every gate, 'always' has terms
# that the prior always includes, and 'base' has the terms that every model
# includes, whose columns are projected out. The included terms of the same
# predictors form one group, without the columns of the included terms that
# read only some of these predictors. 'changed' has the matrices that replace X
# after changes by rounding errors.
bt_gate_dilution <- function(X, groups, sources, terms, power, always = character(), base = character(), changed = NULL) {
  fail <- function(message, class = "BayesTools_gate_prior_error") .model_stop(message, class)
  # Factors and numbers are names of terms.
  groups <- as.character(groups)
  terms <- as.character(terms)
  always <- as.character(always)
  base <- as.character(base)
  valid <- function(X) is.matrix(X) && is.numeric(X) && nrow(X) > 0L && all(is.finite(X))
  if (!valid(X) || length(groups) != ncol(X) || anyNA(groups) || !length(terms) ||
      !all(c(terms, always, base) %in% groups) || anyDuplicated(c(terms, always, base))) {
    fail("Assign the columns of a finite matrix to distinct terms.")
  }
  if (!.law_scalar(power) || power < 0) fail("Use a nonnegative power.")
  # Without other information, each number has its own rounding error.
  if (is.null(changed)) changed <- lapply(1:4, function(k) X*(1 + .Machine$double.eps*(2*.scattered(length(X), k) - 1)))
  if (!is.list(changed) || !length(changed) || !all(vapply(changed, function(D) valid(D) && identical(dim(D), dim(X)), NA))) {
    fail("Supply the changed matrices as a list of finite matrices with the dimensions of X.")
  }
  gated <- c(terms, always)
  if (!is.list(sources) || !all(gated %in% names(sources)) || anyDuplicated(names(sources)) ||
      !all(vapply(sources[gated], function(s) is.character(s) && length(s) > 0L && !anyNA(s) && all(nzchar(s)), NA))) {
    fail("Name the source predictors of every term.")
  }
  # Without the first column of every model, usually the intercept, powers of
  # values far from zero are less collinear. The changed matrices take the same
  # steps, so that the changes include the rounding errors of these steps.
  first <- which(groups %in% base & colSums(X != 0) > 0)[1L]
  project <- function(X) {
    if (is.na(first)) return(X)
    q <- X[, first]/sqrt(sum(X[, first]^2))
    for (pass in 1:2) X[, -first] <- X[, -first] - q %*% crossprod(q, X[, -first, drop = FALSE])
    X
  }
  size <- sqrt(colSums(X^2))
  X <- project(X)
  changes <- lapply(changed, function(D) project(D) - X)
  norm <- sqrt(colSums(X^2))
  # Residuals that are rounding errors stay small.
  spanned <- norm <= 1024*.Machine$double.eps*size
  norm[spanned] <- pmax(size[spanned], .Machine$double.xmin)
  reduce <- function(X) .triangular_factor(sweep(X, 2L, norm, "/"))
  X <- reduce(X)
  changes <- lapply(changes, reduce)
  common <- which(groups %in% base)
  known <- .dependent_directions(X, changes, common, fail)
  spanned <- function(columns) sum(.dependent_directions(X, changes, c(common, columns), fail)) > sum(known)
  for (term in gated) if (spanned(which(groups == term))) {
    fail(paste0("The terms of every model span the columns of ", term, "."), "BayesTools_gate_prior_unavailable")
  }
  position <- which(groups %in% gated)
  owner <- match(groups[position], gated)
  columns <- X[, position, drop = FALSE]
  if (length(common)) {
    span <- svd(X[, common, drop = FALSE], nv = 0)$u[, which(!known), drop = FALSE]
    # The second pass removes the rounding error of the first.
    for (pass in 1:2) columns <- columns - span %*% crossprod(span, columns)
  }
  # Row i, column j: term j reads all predictors of term i.
  within <- outer(sources[gated], sources[gated], Vectorize(function(a, b) all(a %in% b)))
  group <- max.col(within & t(within), "first")
  strict <- within & !t(within)
  function(states) apply(states, 1L, function(open) {
    active <- c(open == 1, rep(TRUE, length(always)))
    if (sum(active) < 2L) return(0)
    on <- active[owner]
    # Terms with linearly dependent columns have no joint model.
    if (spanned(position[on])) return(-Inf)
    present <- unique(group[active])
    if (length(present) == 1L) return(0)
    blocks <- lapply(present, function(g) {
      own <- which(on & group[owner] == g)
      lower <- which(on & strict[owner, g])
      # A zero tolerance keeps the order of the columns.
      qr.Q(qr(columns[, c(lower, own), drop = FALSE], tol = 0))[, length(lower) + seq_along(own), drop = FALSE]
    })
    power*2*sum(log(svd(do.call(cbind, blocks), nu = 0, nv = 0)$d))
  })
}

# Whether the combination of the columns in each singular direction is zero.
# Rounding errors give dependent columns a small combination, which changes
# completely with the rounding errors of the predictors. A combination that
# keeps its values is one of independent columns, however small it is.
.dependent_directions <- function(X, changes, columns, fail) {
  if (!length(columns)) return(logical())
  decomposition <- svd(X[, columns, drop = FALSE], nu = 0, nv = length(columns))
  size <- c(decomposition$d, numeric(length(columns) - length(decomposition$d)))
  change <- do.call(pmax, lapply(changes, function(D) sqrt(colSums((D[, columns, drop = FALSE] %*% decomposition$v)^2))))
  # The first limit is the error of the calculations with X itself.
  zero <- size <= 1024*.Machine$double.eps | change >= .7*size
  if (any(!zero & change > .5*size)) {
    fail(paste("Rounding errors hide whether terms are linearly dependent.",
               "Subtract a constant from predictors with values far from zero relative to their SD, such as the first year from years."),
         "BayesTools_gate_prior_unavailable")
  }
  zero
}

# Numbers between zero and one that do not use the random number generator
.scattered <- function(n, seed) {
  x <- sin(seq_len(n)*12.9898 + seed*78.233)*43758.5453
  x - floor(x)
}

# A matrix with few rows and the inner products of the columns of X. Blocks
# of rows keep the rounding errors independent of the number of rows.
.triangular_factor <- function(X) {
  factor <- function(X) {
    decomposition <- qr(X, LAPACK = TRUE)
    qr.R(decomposition)[, order(decomposition$pivot), drop = FALSE]
  }
  rows <- ceiling(sqrt(nrow(X)*ncol(X)))
  blocks <- split(seq_len(nrow(X)), (seq_len(nrow(X)) - 1L) %/% rows)
  factor(do.call(rbind, lapply(blocks, function(i) factor(X[i, , drop = FALSE]))))
}
