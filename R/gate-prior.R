# Joint prior of the inclusion gates of a model.
#
# The reference gates are independent Bernoulli variables. A joint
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint prior on inclusion configurations
#'
#' Reweights the reference gates of `bt_regression()` and supplies `bt_gate_draws()`.
#'
#' @section Model and estimand of a configuration before and after the total gate:
#' Let \eqn{Z} be the \eqn{n} term switches and \eqn{T} the total switch with probability
#' \eqn{q} (one if absent). Start with independent Bernoulli probabilities \eqn{p_j}
#' or draw one common \eqn{\theta\sim\mathrm{Beta}(a,b)} and use independent
#' Bernoulli draws given \eqn{\theta}. Condition on at least one open term if
#' `required`. Apply log `weight` \eqn{h(Z)} only when \eqn{T=1}, preserving \eqn{q}.
#' The effective terms are \eqn{TZ}. A sampler retains \eqn{Z} on both branches.
#'
#' @section Derivation:
#' 1. For \eqn{k=\sum z_j}, the independent reference has log mass
#'    \eqn{\sum_j\log(1-p_j)+\sum_j z_j\mathrm{logit}(p_j)}.
#'    Use that mass or integrate the common rate for one pattern:
#'    \deqn{m(z)=\int_0^1\frac{\theta^{a+k-1}(1-\theta)^{b+n-k-1}}{\mathrm B(a,b)}d\theta=\frac{\mathrm B(a+k,b+n-k)}{\mathrm B(a,b)}.}
#'    Zero the forbidden empty pattern. `bt_gate_heredity()` adds zero
#'    if each active interaction has all (strong) or any (weak) required
#'    parents active and \eqn{-\infty} otherwise. An empty name is always on.
#' 2. With \eqn{w_0=1,w_1=\exp h}, `normalize` gives per-pattern probabilities
#'    \deqn{P(T=t,Z=z)=P(T=t)\frac{m(z)w_t(z)}{\sum_u m(u)w_t(u)}.}
#'    Count cells have `stride` one and `size` \eqn{\binom nk} in the sum.
#'    Pattern cells use binary strides \eqn{2^{j-1}} and size one. The total
#'    shifts by `cells`. `mode` maximizes raw pattern probability, whereas
#'    `configurations` counts positive effective patterns including one
#'    state for a closed total. A pattern table allows at most 20 term
#'    gates. Without a total its positive patterns must be connected by
#'    single-gate changes.
#' 3. Divide the joint probability by the independent reference including
#'    the total. `ratio` divides again by the largest such ratio, so the
#'    observed Bernoulli success added by `.compile_model()` replaces the
#'    reference prior up to one common constant. Use \eqn{P(Z_j=1)} for
#'    a raw primitive and \eqn{P(TZ_j=1)} for its masked effect.
#' 4. `bt_gate_draws()` draws the total and the appropriate cell with
#'    probability proportional to mass times size. Ranking independent
#'    uniforms selects a uniform subset of size \eqn{k} in a count cell.
#'    Independent gates can use the uniforms directly. For effective draws
#'    all terms are set to zero under a closed total.
#'
#' @section What must not change:
#' Normalize separately for each total state. The required condition
#' holds for raw terms even on the closed branch. Keep multiplicity out
#' of individual pattern masses and the prior correction out of the data likelihood.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-gate-prior.R`
#' * `tests/testthat/test-maths-allocation.R`
#' * `tests/testthat/test-maths-allocation-gates.R`
#' * `maths/checks/gate-retained.wl`
#'
#' @param probability Named reference probabilities.
#' @param rate,total Optional common Beta law and total gate key.
#' @param required,weight Empty-pattern restriction and log-weight function.
#' @return A joint law with starting state and number of possible models.
#' @name bt_gate_prior
#' @noRd
NULL

#' Joint prior of inclusion gates
#'
#' Declares a prior under which inclusion gates depend on each other: a shared
#' inclusion rate, a gate that closes all others, or weights of configurations.
#'
#' @param probability reference probabilities strictly between zero and one, named by the
#'   inclusion keys of the model. They must equal the `inclusion` of the
#'   model that uses the prior.
#' @param rate an untruncated Beta prior of one inclusion rate that all gates
#'   except the total share. It replaces their probabilities, which must be equal.
#' @param total name of a gate that closes all others. The model must multiply the
#'   effects of the other gates by the coordinate of the total, as
#'   [bt_r2_budget()] does. The total cannot be a regression term.
#' @param required `TRUE` to exclude the configuration in which all gates
#'   besides the total are closed.
#' @param weight function of a logical matrix with one row per configuration of
#'   the gates besides the total. It returns the log weights that multiply their
#'   prior probabilities, such as `bt_gate_dilution()`.
#' @param lower list with the gates of the lower-order terms of an interaction, in
#'   elements named by the gate of the interaction. An empty name is a term
#'   that every model includes.
#' @param type `"strong"` for interactions that need all of these gates, or
#'   `"weak"` for one of them.
#' @param prior a joint prior from `bt_gate_prior()`.
#' @param open matrix with one row per configuration and a column of zeros and
#'   ones named by each gate. Gates with a missing state are summed out.
#' @param model a [bt_model()] with inclusion gates.
#' @param values finite numbers named by all gates except the total.
#' @param given condition the sum on all named gates being open. For
#'   `bt_model_inclusion()`, `TRUE` for the probabilities of gates that a total
#'   closes, given that the total is open.
#' @param offset number added to the sum when the total is open.
#' @param nodes `Inf` to keep the discrete distribution, or an integer of
#'   at least two limiting the interior sums. Sums are rounded to 12
#'   significant digits when they are merged, including intermediate sums, so
#'   contributions that cancel, such as 1/3 and -1/3, can give a value next to
#'   zero instead of zero. Zero, the lowest nonzero
#'   sum and the maximum are retained. For more interior values a Gauss
#'   rule approximates expectations of smooth functions on the log scale
#'   for nonnegative sums and on the original scale otherwise.
#' @param n number of draws.
#' @param effective `FALSE` for the states that a sampler visits, in which a closed total
#'   leaves the other gates as they are.
#' @param X matrix of predictors, multiplied by the square roots of any
#'   observation weights.
#' @param groups term of each column of `X`.
#' @param sources list named by the terms with the names of the predictors that each
#'   term reads, in any order, such as the `sources` of a \code{\link{bt_design}}.
#' @param terms terms of the gates, in their order.
#' @param power nonnegative power of the determinant.
#' @param always terms that are included whenever the total is open.
#' @param base terms of every model, which are projected out of the others.
#'
#' @details
#' Without configuration weights a shared rate needs only the number
#' of open gates. Independent gates without restrictions need no
#' enumeration, even with unequal probabilities. Configuration weights
#' or `required = TRUE` with unequal probabilities require enumeration
#' and allow at most twenty gates besides the total. Without a total,
#' admissible configurations must be connected by single gate changes.
#' Dilution that requires rank checks allows up to twelve gated terms.
#'
#' `bt_gate_heredity()` excludes models with an interaction but without the
#' gates in `lower`. The other models keep the ratios of their probabilities.
#'
#' `bt_gate_dilution()` multiplies the prior probability of a model by a
#' determinant to the given power, which reduces the prior of models with
#' redundant predictors. The included terms that read the same predictors form
#' one group, such as `x` and `I(x^2)`, or `x:z` and `I(x^2):z`. The columns of the base terms are projected out of
#' all groups, and those of the included terms that read only some of the
#' predictors of a group out of this group, so that `x:z` loses `x` and
#' `z`. The columns of each group are orthonormalized, and the weight is the
#' determinant of the cross-product of all these columns. It penalizes the overlap between predictors, but not
#' between the terms of one predictor. A term without rank beyond the base is an
#' error. Models with linearly dependent terms, such as `x` and `poly(x, 2)`
#' next to an intercept, have probability zero, even at power zero.
#' The smallest singular value of the columns, without the first base column and
#' scaled to unit length, decides: up to 1e-13 they are dependent, and from there to
#' 1e-9 rounding errors can hide a dependence, which is an error. The same limits
#' hold for the part of a column that the first base column does not span. This concerns
#' higher powers of values that are far from zero relative to their SD, such as
#' `x` to `I(x^4)` for the years 2000 to 2007, and the same quantity
#' in two forms with different rounding errors, such as `sin(2 * pi * x)` and
#' `sin(2 * pi * (x - 2020))`. Subtract an origin, for example with a column of
#' elapsed years, or remove one of the terms. Dependent terms can also give this error
#' in data with many thousands of rows.
#'
#' Three kinds of rounding errors stay unnoticed, so that dependent terms count as
#' independent. Values more than about 1e7 SDs from zero, such as seconds since 1970
#' within three minutes, have too few digits left: use elapsed time. Periodic terms many
#' periods from zero, such as `sin(2 * pi * x / 86400)` for seconds since 1970, can
#' hide a linear dependence in windows of any length: use the position within the
#' period, such as the time of day. A term that would be constant in exact arithmetic,
#' such as `sin(2 * pi * x)` for whole and half years, varies by its rounding
#' errors: remove it.
#'
#' @returns `bt_gate_prior()` returns the prior for \code{\link{bt_regression}}. Its
#' elements `mode` and `configurations` are the states of the gates with
#' the highest probability, from which a sampler can start, and the number of
#' configurations with a positive probability. The gates that a closed total
#' closes have states of their own in `mode`.
#'
#' `bt_gate_probability()` returns the probability of each row of
#' `open`, `bt_gate_mass()` the same for all gates of a model with several
#' joint priors or independent gates, `bt_gate_inclusion()` and
#' `bt_model_inclusion()` the probability that each gate has an effect, `bt_gate_sum()` a data frame with the distribution of the sum of
#' `values` over the open gates (columns `value` and `probability`), and `bt_gate_draws()` a logical matrix
#' of configurations. In all of them a closed total closes the other gates, unless
#' `effective` is `FALSE`.
#' `bt_gate_dilution()` and `bt_gate_heredity()` return functions for `weight`.
#'
#' @examples
#' p <- c(x = .5, z = .5, w = .5)
#' shared <- bt_gate_prior(p, rate = prior("beta", list(1, 1)))
#' bt_gate_probability(shared, rbind(c(x = 0, z = 0, w = 0), c(1, 1, 1)))
#' bt_gate_sum(shared, c(x = 1, z = 1, w = 1))
#' @rdname bt_gate_prior
#' @order 1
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
# See bt_gate_prior() for the model and derivation.
.gate_sums <- function(values) {
  out <- 0
  for (value in values) out <- c(out, out + value)
  out
}

# Whether each of n gates is open in these cells, numbered from zero
# See bt_gate_prior() for the model and derivation.
.gate_bits <- function(cell, n) vapply(2^(seq_len(n) - 1), function(step) cell %/% step %% 2 == 1, logical(length(cell)))

# Cells of the configurations with an open total, and their probabilities
# See bt_gate_prior() for the model and derivation.
.gate_open_cells <- function(prior) {
  if (is.null(prior$total)) prior$probability else prior$probability[prior$cells + seq_len(prior$cells)]
}

.gate_check <- function(prior) {
  if (!inherits(prior, "bt_gate_prior")) .model_stop("Supply a joint prior from bt_gate_prior().", "BayesTools_gate_prior_error")
}

# The prior probability that exactly the given gates have an effect. 'open'
# has one row per configuration and one column per gate. Missing states are
# summed out.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Marginal probabilities of effective switches
#'
#' Sums compatible states for `.model_space()` and `bt_r2_law()`.
#'
#' @section Model and estimand of a partially observed gate pattern:
#' Under `bt_gate_prior()` let \eqn{Z} be the raw term states and \eqn{T} the
#' total, one if absent. For each row the target is the probability that
#' \eqn{(TZ,T)} agrees with every specified entry of `open`.
#'
#' @section Derivation:
#' 1. For the open branch sum the joint masses \eqn{P(Z=z,T=1)} over
#'    completions. With independent terms an unknown contributes one.
#'    In a count table with \eqn{k} known successes and \eqn{m} unknowns,
#'    `.gate_pattern_mass()` returns
#'    \deqn{\sum_{j=0}^m\binom mj p_{k+j},\qquad p_i=P(Z=z,T=1)\ \text{for any }z\text{ of size }i.}
#'    For a pattern table add each subset sum of the missing strides
#'    to the known index instead.
#' 2. Include that branch unless \eqn{T=0} is specified. Add \eqn{P(T=0)}
#'    if allowed and no term requires one.
#' 3. `bt_gate_inclusion()` takes one open term at a time. Sum the
#'    cell masses including multiplicity times its indicator, or \eqn{i/n}
#'    in an exchangeable cell of size index \eqn{i}. If it is always on given
#'    \eqn{T=1}, return the total probability exactly.
#'
#' @section What must not change:
#' A missing total allows both branches. A known open term forces the total open.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-gate-prior.R`
#' * `tests/testthat/test-maths-allocation.R`
#'
#' @param prior Joint law.
#' @param open Matrix of zeros, ones and missing states.
#' @return One probability per row.
#' @name bt_gate_probability
#' @noRd
NULL

#' @rdname bt_gate_prior
#' @order 2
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
# See bt_gate_probability() for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior log mass on sampler states
#'
#' Supplies the gate contribution to bridge scores and prior projections.
#'
#' @section Model and estimand of the raw gate marginal:
#' Let \eqn{A} be the gates supplied by a caller and \eqn{Z} all raw switches,
#' including any totals. The score for row \eqn{z_A} is
#' \deqn{\log P(Z_A=z_A)=\log\sum_{z_{-A}}P(Z_A=z_A,Z_{-A}=z_{-A}).}
#'
#' @section Derivation:
#' 1. Independent prior groups factor, so add their log probabilities.
#'    An isolated Bernoulli gate adds \eqn{\log p} or \eqn{\log(1-p)}.
#' 2. For each table `.gate_table_mass()` selects the total's half by
#'    `offset`, or adds both halves if absent. `.gate_pattern_mass()`
#'    sums compatible raw term patterns before taking the logarithm.
#'
#' @section What must not change:
#' A closed total leaves raw states distinct. Collapsing them as in
#' `bt_gate_probability()` would change a joint score.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-gate-prior.R`
#'
#' @param model Model with inclusion weights and optional joint tables.
#' @param open Matrix of raw states of the named gates.
#' @return Marginal log probabilities by row.
#' @noRd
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

# See .gate_log_mass() for the model and derivation.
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
# A Gauss rule compresses excess interior sums on the log scale for
# nonnegative support and on the original scale if any sum is negative.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Distribution of a sum over open gates
#'
#' Computes the concentration mixtures used by `.r2_open_shapes()`.
#'
#' @section Model and estimand of a conditional sum of gate values:
#' For the law of `bt_gate_prior()`, condition on the effective switches
#' in `given` being open (event \eqn{A}). With total \eqn{T} (one if absent),
#' term states \eqn{Z}, `values` \eqn{v} and `offset` \eqn{b}, the target is
#' \deqn{P(Y=y\mid A),\qquad Y=T(b+\sum_j v_j Z_j).}
#'
#' @section Derivation:
#' 1. Start at zero and branch on each term, suppressing the closed
#'    branch if required by \eqn{A}. `merge` combines equal sums to twelve
#'    significant digits. Carry Bernoulli masses or counts by number
#'    open. Multiply counts by their open-total per-pattern mass.
#'    For unequal table weights enumerate allowed subset sums directly.
#' 2. Add \eqn{b} on this branch. Add a zero of mass \eqn{P(T=0)} only without
#'    conditioning, merge again and normalize by the surviving mass.
#' 3. Preserve zero and the nonzero extremes of a positive sum. For too
#'    many interior values `.gauss_rule()` works on their logs (on values
#'    when negatives occur). Center and scale to \eqn{z} in \eqn{[-1,1]}.
#'    Starting with \eqn{q_1=\sqrt{w/\sum w}}, project multiplication by
#'    \eqn{z} onto the first \eqn{m} orthonormal polynomial vectors. `a` gives
#'    the diagonal inner products and `b` the residual norms of `J`.
#' 4. A path from coordinate one out of this tridiagonal matrix and back
#'    needs at least \eqn{2m} steps. Thus for \eqn{k<2m} the moment is
#'    \deqn{(\sum_i w_i)e_1^\top J^k e_1=(\sum_i w_i)\sum_j U_{1j}^2\lambda_j^k,\qquad J=U\mathrm{diag}(\lambda)U^\top.}
#'    Undo the scaling and any log transform of the nodes.
#'
#' @section What must not change:
#' Keep the total's zero separate until the offset is applied.
#' Compression preserves polynomial moments on the chosen scale, not every event.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-gate-prior.R`
#' * `tests/testthat/test-r2-budget.R`
#'
#' @param prior,values Gate law and term contributions.
#' @param given,offset Required open gates and open-total shift.
#' @param nodes Maximum interior rule size.
#' @return Support values and normalized probabilities.
#' @name bt_gate_sum
#' @noRd
NULL

#' @rdname bt_gate_prior
#' @order 4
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
  # 'size' is the sum of the magnitudes. A smaller rest of opposite values is zero.
  merge <- function(value, open, mass, size) {
    keep <- mass > 0
    value <- ifelse(abs(value[keep]) <= 1e-12*size[keep], 0, value[keep])
    near <- signif(value, 12)
    key <- match(near, near) + length(value)*open[keep]
    first <- !duplicated(key)
    list(value = value[first], open = open[keep][first], size = size[keep][first],
         mass = as.vector(rowsum(mass[keep], match(key, key[first]), reorder = TRUE)))
  }
  if (is.null(prior$stride) || counts) {
    # Independent gates carry their probabilities, exchangeable ones the
    # number of configurations.
    out <- list(value = 0, open = 0, mass = 1, size = 0)
    for (id in prior$terms) {
      p <- if (counts) c(1, 1) else c(1 - prior$reference[[id]], prior$reference[[id]])
      if (id %in% condition) p[1L] <- 0
      out <- merge(c(out$value, out$value + values[[id]]), c(out$open, out$open + counts), c(p[1L]*out$mass, p[2L]*out$mass),
                   c(out$size, out$size + abs(values[[id]])))
      if (length(out$mass) > 65536L) .model_stop("The gates have too many different values.", "BayesTools_gate_prior_unavailable")
    }
    if (counts) out$mass <- out$mass*.gate_open_cells(prior)[1 + out$open]
    else if (!is.null(prior$total)) out$mass <- out$mass*prior$reference[[prior$total]]
  } else {
    mass <- .gate_open_cells(prior)*(.gate_sums(prior$terms %in% condition) == length(condition))
    out <- list(value = .gate_sums(values), open = 0*mass, mass = mass, size = .gate_sums(abs(values)))
  }
  out$value <- out$value + offset
  out$size <- out$size + abs(offset)
  if (!is.null(prior$total) && !length(given)) {
    out$value <- c(out$value, 0)
    out$size <- c(out$size, 0)
    out$mass <- c(out$mass, 1 - prior$reference[[prior$total]])
  }
  out <- merge(out$value, 0*out$value, out$mass, out$size)
  out$value <- signif(out$value, 12)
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
# See bt_gate_sum() for the model and derivation.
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
# See bt_gate_probability() for the model and derivation.
#' @rdname bt_gate_prior
#' @order 3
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior inclusion of the gates of a model
#'
#' @section Model and estimand of prior inclusion in a model:
#' A gate \eqn{g} has an effect if it is open and, for a term of a joint prior with
#' a total \eqn{t}, the total is open as well. `bt_model_inclusion()` returns
#' \eqn{P(g\text{ has an effect})}, or given an open total with `given`.
#' `bt_gate_mass()` returns the probability that exactly the stated gates have an effect.
#'
#' @section Derivation:
#' 1. Joint priors are independent of each other and of the other gates.
#'    `bt_gate_inclusion()` gives the margins of a joint prior. A term has an effect only
#'    with an open total, so that \eqn{P(g\mid t)=P(g)/P(t)}.
#' 2. A term of `bt_total_budget()` without a gate has an effect whenever the total has.
#' 3. The mass of a configuration is the product of `bt_gate_probability()` of every
#'    joint prior and of \eqn{p_g} or \eqn{1-p_g} for the other gates. With a closed total
#'    it is the probability of the closed total if no term is open, and zero otherwise.
#'
#' @section What must not change:
#' States of the sampler with a closed total and open terms are one model.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gate-prior.R` and `tests/testthat/test-total-budget.R`
#'
#' @param model A compiled model.
#' @param given Condition the terms on an open total.
#' @param open Configurations of the gates, one row each.
#' @return Probabilities of gates or of configurations.
#' @name bt_model_inclusion
#' @noRd
NULL

#' @rdname bt_gate_prior
#' @order 8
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

# Joint priors need a column for each of their gates.
# See bt_model_inclusion() for the model and derivation.
#' @rdname bt_gate_prior
#' @order 9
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
# See bt_gate_prior() for the model and derivation.
#' @rdname bt_gate_prior
#' @order 5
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
# See bt_gate_prior() for the model and derivation.
#' @rdname bt_gate_prior
#' @order 7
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Determinant dilution by predictor group
#'
#' Supplies log weights of open models to `bt_gate_prior()`.
#'
#' @section Model and estimand of overlap between included predictor groups:
#' For a model, retain active and `always` terms of the weighted design
#' `X`. Remove the span of `base`. Group terms by identical predictor
#' sets. In each group \eqn{g} project out all included strict subsets of its
#' predictors and take an orthonormal basis \eqn{Q_g} of the residual columns.
#' With \eqn{Q} their concatenation the log weight is
#' \deqn{h=\mathrm{power}\,\log\det(Q^\top Q).}
#' An empty basis has determinant one. A term deficient after projection
#' off the base prevents construction. If the full design needs rank
#' checks, at most twelve gated terms are allowed and dependent
#' combinations have log weight \eqn{-\infty} even at power zero.
#'
#' @section Derivation:
#' 1. Project out the first base column, normalize columns and check
#'    rank. A residual relative length or smallest singular value at most
#'    \eqn{10^{-13}} indicates dependence. Ambiguous values below \eqn{10^{-9}}
#'    can trigger an error. Remove remaining independent base directions.
#'    Per-term QR preserves the spans. `reduce` drops the left singular
#'    vectors because \eqn{(DV^\top)^\top(DV^\top)=X^\top X} for an SVD.
#' 2. Write \eqn{d(A)=\det(A^\top A)}, \eqn{X_g} for group columns in `basis`,
#'    \eqn{H_g} for included strict subsets and \eqn{X_*} for all included columns.
#'    In subset order the subtractions are triangular with unit diagonal.
#'    By the Schur complement the residual Gram determinant of group \eqn{g}
#'    is \eqn{d([H_g,X_g])/d(H_g)}. Orthonormalizing divides by this factor:
#'    \deqn{\log d(Q)=\log d(X_*)-\sum_g[\log d([H_g,X_g])-\log d(H_g)].}
#' 3. The native routine uses successive orthogonal residuals \eqn{v_j}.
#'    QR gives \eqn{\log d(A)=\sum_j\log\|v_j\|^2}. Subtract `part.sum(below)`
#'    for each present group from `all.sum(0)`, then apply `power` in R.
#'
#' @section What must not change:
#' Only included subsets enter a projection. Dependence within a group
#' can invalidate a model, but high correlation within it alone incurs no penalty.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-gate-prior.R`
#' * `tests/testthat/test-maths-allocation.R`
#' * `tests/testthat/test-maths-allocation-gates.R`
#' * `maths/checks/gate-retained.wl`
#'
#' @param X,groups Weighted design and term of each column.
#' @param sources,terms Predictor sets by term and gated terms in switch order.
#' @param power,always,base Exponent, compulsory terms and common projection terms.
#' @return A function of configuration rows returning log weights.
#' @name bt_gate_dilution
#' @noRd
NULL

#' @rdname bt_gate_prior
#' @order 6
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
