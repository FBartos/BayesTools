# Joint prior of the inclusion gates of a model.
#
# The gates of a compiled model are independent Bernoulli variables. A joint
# prior replaces their law through the ratio of the two, a constant for each
# cell of configurations with the same probability. Configuration z is in
# cell 1 + sum(stride*z). With a shared inclusion rate the cells count the
# open gates, so their number grows linearly with the gates. A weight that
# depends on the configuration needs one cell for each of them, in which the
# state of gate j is bit j - 1 of the number of the cell.
#
# A 'total' gate closes all others. Their own gates then have no effect, and
# the events and probabilities below describe the effective configuration.
#
# A model can have several joint priors of different gates, one for each of its
# linear predictors. They are independent.
.gate_priors <- function(model) {
  prior <- model$gate_prior
  if (is.null(prior)) list() else if (inherits(prior, "bt_gate_prior")) list(prior) else prior
}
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
  if (!counts && n > 20L) {
    fail("A joint prior with unequal or weighted gates supports at most twenty of them.", "BayesTools_gate_prior_unavailable")
  }
  open <- if (counts) 0:n else .gate_sums(rep(1, n))
  reference <- if (counts) n*log1p(-probability[[1L]]) + open*stats::qlogis(probability[[1L]]) else {
    .gate_sums(stats::qlogis(probability[terms])) + sum(log1p(-probability[terms]))
  }
  mass <- if (is.null(rate)) reference else {
    a <- rate$parameters$alpha
    b <- rate$parameters$beta
    lbeta(a + open, b + n - open) - lbeta(a, b)
  }
  if (required) mass[open == 0] <- -Inf
  size <- if (counts) choose(n, open) else 1
  normalize <- function(mass) {
    peak <- max(mass + log(size))
    if (!is.finite(peak)) fail("No configuration is admissible under the joint prior.")
    p <- exp(mass - peak)
    p/sum(p*size)
  }
  # Weights apply to the open total. A closed one leaves the others unused.
  weighted <- mass
  if (!is.null(weight)) {
    value <- weight(matrix(.gate_bits(seq_along(open) - 1, n), ncol = n, dimnames = list(NULL, terms)))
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
      before <- sum(reached)
      for (step in stride) reached <- (reached | reached[1L + bitwXor(seq_along(p) - 1L, as.integer(step))]) & p > 0
      if (sum(reached) == before) break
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
  out$cells <- cells
  out$size <- size
  out$exchangeable <- counts
  best <- which.max(p) - 1
  state <- if (counts) seq_len(n) <= best %% cells else .gate_bits(best %% cells, n)
  out$mode <- stats::setNames(as.integer(c(state, if (!is.null(total)) best >= cells)), gates)
  out$configurations <- sum((.gate_open_cells(out) > 0)*size) + !is.null(total)
  structure(out, class = "bt_gate_prior")
}

# The sum of the values of the open gates in every cell
.gate_sums <- function(values) {
  out <- 0
  for (value in values) out <- c(out, out + value)
  out
}

# Whether each of n gates is open in these cells, numbered from zero
.gate_bits <- function(cell, n) vapply(2^(seq_len(n) - 1), function(step) cell %/% step %% 2 == 1, logical(length(cell)))

# Cells of the configurations with an open total, and their probabilities
.gate_open_cells <- function(prior) {
  if (is.null(prior$total)) prior$probability else prior$probability[prior$cells + seq_len(prior$cells)]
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

# The sum of the masses of all cells that agree with the states of the terms.
# The cells start after 'offset'.
.gate_pattern_mass <- function(prior, state, mass, offset = 0) {
  known <- !is.na(state)
  if (prior$exchangeable) {
    free <- 0:sum(!known)
    return(sum(choose(length(free) - 1, free) * mass[1 + offset + sum(state[known]) + free]))
  }
  stride <- unname(prior$stride[seq_along(state)])
  sum(mass[1 + offset + sum((stride*state)[known]) + .gate_sums(stride[!known])])
}

# Prior log probabilities of gate states in a model. 'open' may name some of
# its gates. The others are summed out. A closed total does not close the
# gates here: these are the states that the sampler visits.
.gate_log_mass <- function(model, open) {
  priors <- Filter(function(prior) !is.null(prior$stride) && any(prior$gates %in% colnames(open)), .gate_priors(model))
  out <- numeric(nrow(open))
  for (key in setdiff(colnames(open), unlist(lapply(priors, `[[`, "gates")))) {
    p <- model$inclusion[[key]]
    out <- out + ifelse(open[, key] == 1, log(p), log1p(-p))
  }
  for (prior in priors) out <- out + .gate_table_mass(prior, open)
  out
}

.gate_table_mass <- function(prior, open) {
  joint <- intersect(colnames(open), prior$gates)
  terms <- intersect(prior$terms, joint)
  mass <- prior$probability
  offset <- numeric(nrow(open))
  if (length(prior$total)) {
    if (prior$total %in% joint) offset <- prior$cells * (open[, prior$total] == 1) else mass <- rowSums(matrix(mass, prior$cells))
  }
  state <- matrix(NA_real_, nrow(open), length(prior$terms), dimnames = list(NULL, prior$terms))
  state[, terms] <- open[, terms]
  log(vapply(seq_len(nrow(open)), function(i) .gate_pattern_mass(prior, state[i, ], mass, offset[i]), 0))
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
    key <- match(value, value) + length(value)*open[keep]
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
    mass <- .gate_open_cells(prior)*(.gate_sums(prior$terms %in% condition) == length(condition))
    out <- list(value = .gate_sums(values), open = 0*mass, mass = mass)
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
    # The share of the open terms, or the state of every term. A gate that every
    # configuration requires has probability one without rounding.
    part <- function(open) if (any(open < 1 & mass > 0)) sum(open*mass) else total
    if (prior$exchangeable) rep(part(0:k/k), k) else vapply(seq_len(k), function(j) part(.gate_sums(seq_len(k) == j)), 0)
  }
  c(stats::setNames(p, prior$terms), if (!is.null(prior$total)) prior$reference[prior$total])
}

# The prior probability that each gate of a model has an effect. With 'given', the
# probability of a gate that a total can close, given that it is open
bt_model_inclusion <- function(model, given = FALSE) {
  inclusion <- model$inclusion
  for (joint in .gate_priors(model)) {
    p <- bt_gate_inclusion(joint)
    if (given && !is.null(joint$total)) p[joint$terms] <- p[joint$terms] / p[[joint$total]]
    inclusion[joint$gates] <- p[joint$gates]
  }
  # A closed total also closes the terms without a gate.
  budget <- model$structured$budget
  if (inherits(budget, "bt_total_budget") && !given) {
    sure <- setdiff(names(budget$terms), budget$gate_prior$gates)
    inclusion[sure] <- budget$terms[sure] * budget$total_inclusion
  }
  inclusion
}

# The prior probability that exactly these gates of a model have an effect.
# 'open' has one row for each configuration. Joint priors need a column for
# each of their gates.
bt_gate_mass <- function(model, open) {
  joints <- Filter(function(joint) any(joint$gates %in% colnames(open)), .gate_priors(model))
  p <- Reduce(`*`, lapply(joints, bt_gate_probability, open), rep(1, nrow(open)))
  for (gate in setdiff(colnames(open), unlist(lapply(joints, `[[`, "gates")))) {
    p <- p * ifelse(open[, gate] == 1, model$inclusion[[gate]], 1 - model$inclusion[[gate]])
  }
  p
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
    cells <- prior$cells
    cell <- sample.int(cells, n, replace = TRUE, prob = .gate_open_cells(prior)*prior$size)
    if (!is.null(prior$total) && !effective) {
      cell[!on] <- sample.int(cells, sum(!on), replace = TRUE, prob = prior$probability[seq_len(cells)]*prior$size)
    }
    if (prior$exchangeable) {
      # A uniform subset with the drawn number of open gates
      ranks <- matrix(0, n, k)
      ranks[order(row(uniform), uniform)] <- rep(seq_len(k), n)
      ranks <= cell - 1
    } else matrix(.gate_bits(cell - 1, k), n)
  }
  colnames(open) <- terms
  if (is.null(prior$total)) return(open)
  if (effective) open <- open & on
  out <- cbind(open, on)
  colnames(out) <- prior$gates
  out
}

# Log weights that exclude interactions without their lower-order terms. 'lower'
# lists the gates that a gate, the name of the element, needs. The name is empty
# for a term of every model, and "" among the needed gates is such a term.
bt_gate_heredity <- function(lower, type = "strong") {
  if (!is.list(lower) || !length(lower) || is.null(names(lower)) || !all(vapply(lower, function(x) is.character(x) && length(x) && !anyNA(x), NA))) {
    .model_stop("List the gates that every gate needs.", "BayesTools_gate_prior_error")
  }
  if (!is.character(type) || length(type) != 1L || !type %in% c("strong", "weak")) {
    .model_stop("Use \"strong\" or \"weak\" heredity.", "BayesTools_gate_prior_error")
  }
  gates <- setdiff(c(names(lower), unlist(lower)), "")
  structure(gates = gates, function(states) {
    if (!all(gates %in% colnames(states))) {
      .model_stop("The joint prior needs all gates of the heredity.", "BayesTools_gate_prior_error")
    }
    state <- function(gate) if (nzchar(gate)) states[, gate] else rep(TRUE, nrow(states))
    allowed <- rep(TRUE, nrow(states))
    for (i in seq_along(lower)) {
      needed <- Reduce(if (type == "strong") `&` else `|`, lapply(lower[[i]], state))
      allowed <- allowed & (needed | !state(names(lower)[i]))
    }
    ifelse(allowed, 0, -Inf)
  })
}

# Log weights that dilute the prior of redundant predictors: the determinant
# of the cross-product of the orthonormal columns of the included groups to a
# power.
# 'groups' assigns the columns of X to terms, 'sources' names the predictors
# that each term reads, 'terms' has the term of every gate, 'always' has terms
# that the prior always includes, and 'base' has the terms that every model
# includes, whose columns are projected out. The included terms of the same
# predictors form one group, without the columns of the included terms that
# read only some of these predictors.
bt_gate_dilution <- function(X, groups, sources, terms, power, always = character(), base = character()) {
  fail <- function(message, class = "BayesTools_gate_prior_error") .model_stop(message, class)
  # Factors and numbers are names of terms.
  groups <- as.character(groups)
  terms <- as.character(terms)
  always <- as.character(always)
  base <- as.character(base)
  if (!is.matrix(X) || !is.numeric(X) || !nrow(X) || any(!is.finite(X)) || length(groups) != ncol(X) || anyNA(groups) || !length(terms) ||
      !all(c(terms, always, base) %in% groups) || anyDuplicated(c(terms, always, base))) {
    fail("Assign the columns of a finite matrix to distinct terms.")
  }
  if (!.law_scalar(power) || power < 0) fail("Use a nonnegative power.")
  gated <- c(terms, always)
  if (!is.list(sources) || !all(gated %in% names(sources)) || anyDuplicated(names(sources)) ||
      !all(vapply(sources[gated], function(s) is.character(s) && length(s) > 0L && !anyNA(s) && all(nzchar(s)), NA))) {
    fail("Name the source predictors of every term.")
  }
  # Project out the first column of every model, usually the intercept, and
  # scale the others.
  base <- which(groups %in% base)
  size <- sqrt(colSums(X^2))
  if (length(base)) {
    first <- X[, base[1L]]/max(size[base[1L]], .Machine$double.xmin)
    for (pass in 1:2) X <- X - tcrossprod(first, crossprod(X, first))
  }
  norm <- sqrt(colSums(X^2))
  spanned <- norm <= 1e-13*size
  hidden <- !spanned & norm < 1e-9*size
  X <- sweep(X, 2L, ifelse(spanned, Inf, norm), "/")
  # A matrix with few rows and the inner products of the columns
  reduce <- function(X) {
    decomposition <- svd(X, nu = 0)
    decomposition$d*t(decomposition$v)
  }
  scaled <- reduce(X)
  # Dependent columns have a singular value of zero besides rounding errors.
  # Between the limits, they can also be higher powers of, for example, years.
  dependent <- function(columns) {
    if (length(columns) > nrow(X)) return(TRUE)
    singular <- min(svd(scaled[, columns, drop = FALSE], nu = 0, nv = 0)$d)
    if (any(hidden[columns]) || singular > 1e-13 && singular < 1e-9) {
      fail(paste("Rounding errors hide whether terms are linearly dependent. Subtract an origin, such as the first year,",
                 "from predictors with values far from zero, or remove one of the terms."), "BayesTools_gate_prior_unavailable")
    }
    singular <= 1e-13
  }
  # Columns of the base without those that the preceding ones span
  common <- integer()
  for (j in base) if (!dependent(c(common, j))) common <- c(common, j)
  span <- qr.Q(qr(X[, common, drop = FALSE], tol = 0))
  basis <- lapply(gated, function(term) {
    own <- which(groups == term)
    if (dependent(c(common, own))) {
      fail(paste0("The terms of every model span the columns of ", term, "."), "BayesTools_gate_prior_unavailable")
    }
    part <- X[, own, drop = FALSE]
    # The second pass removes the rounding error of the first.
    for (pass in 1:2) part <- part - span %*% crossprod(span, part)
    qr.Q(qr(part, tol = 0))
  })
  columns <- unlist(lapply(gated, function(term) which(groups == term)))
  # No model has dependent columns when those of all terms are independent.
  independent <- length(c(common, columns)) <= nrow(X) && !any(hidden[columns]) &&
    min(svd(scaled[, c(common, columns), drop = FALSE], nu = 0, nv = 0)$d) >= 1e-9
  owner <- rep(seq_along(gated), vapply(basis, ncol, 0L))
  basis <- reduce(do.call(cbind, basis))
  # Row i, column j: term j reads all predictors of term i.
  within <- outer(sources[gated], sources[gated], Vectorize(function(a, b) all(a %in% b)))
  group <- max.col(within & t(within), "first")
  strict <- within & !t(within)
  function(states) {
    active <- cbind(unname(states) == 1, matrix(TRUE, nrow(states), length(always)))
    out <- numeric(nrow(active))
    several <- which(rowSums(active) > 1L)
    # Terms with linearly dependent columns have no joint model.
    if (!independent) {
      if (ncol(states) > 12L) {
        fail(paste("Dilution of more than twelve terms needs terms that are not linearly dependent.",
                   "Remove those that the other terms determine."), "BayesTools_gate_prior_unavailable")
      }
      alias <- vapply(several, function(i) dependent(c(common, columns[active[i, owner]])), NA)
      out[several[alias]] <- -Inf
      several <- several[!alias]
    }
    out[several] <- power*.Call(C_bt_gate_dilution, active[several, , drop = FALSE], basis, owner, group, strict)
    out
  }
}
