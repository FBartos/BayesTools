# The compiled form of a prior_R2() declaration.
#
# The leaves of a budget are the fixed part of each term, and its random
# slopes (or the random intercepts) in each random-effect block. A closed
# gate removes the variance of its leaf and leaves every other leaf at the
# prior of the full model. When the declaration redistributes, every
# configuration of the gates has the prior of the model with its open leaves
# only: the units with an open leaf divide the whole budget, and the open
# leaves of a unit divide its share. In the table of leaves, 'amount' is the
# variance of an open leaf in units of the residual variance, and 'variance'
# is zero when the leaf is closed.
#
# One Dirichlet law allocates the budget to units. With the exact kernel, a
# unit is a term with all its leaves, which divide its share. With the normal
# and Laplace kernels every leaf is a unit, and the law has one cell for each
# coefficient and for each SD of random effects (R2D2M2).
#
# The coefficients of a term in 'smooths' are a normal sample with one SD, as
# those of the penalized part of a spline. With every kernel, such a term has one
# cell, and its share is the expected variance of its contribution given the SD,
# as for random effects.
#
# Both parts of a spline, linear(s(x)) and smooth(s(x)), describe one predictor.
# With the exact kernel they are the halves of one unit, s(x), and a uniform law
# divides its share. The fixed part of any other term and its random slopes are
# such halves too, with the law 'share' of the declaration.
.r2_stop <- function(...) .model_stop(paste0(...), "BayesTools_r2_error")
.r2_unavailable <- function(...) .model_stop(paste0(...), "BayesTools_r2_unavailable")

# 'terms' states the inclusion probability of every term with a fixed part.
# 'blocks' lists the terms with random coefficients in each block, where
# "random_intercept" denotes the intercepts, or the numbers of their SDs named
# by these terms. 'weights' are the observation weights of the predictors'
# variances. A model with several linear predictors can have a budget for each
# of them. 'prefix' is then the name of the parameter, which starts the names
# of all quantities and gates of the budget, and 'before' the number of
# coefficients of the preceding predictors.
#' Compile an R-squared budget
#'
#' A [prior_R2()] declaration divides the explained variance among the
#' terms of a model. `bt_r2_budget()` binds it to a design. The parts of the
#' budget are its leaves: the fixed effect of each term, and its random slopes in
#' each random-effect block. The other functions use the compiled budget to declare
#' the coefficients, the joint prior of the gates and the joint sampler, and to
#' calculate prior laws.
#'
#' @param program a [bt_program()] that receives the coordinates.
#' @param r2 a [prior_R2()] declaration.
#' @param design the [bt_design()] of the regression.
#' @param terms inclusion probabilities of the terms with a fixed effect, named
#'   by the terms of the design. These override `r2$inclusion`
#'   for fixed effects. A zero probability keeps the allocation under
#'   `"remove"` and releases it under `"redistribute"`.
#' @param blocks named list with the terms that have random slopes in each
#'   random-effect block. `"random_intercept"` denotes random intercepts. A
#'   vector named by the terms gives the number of their SDs, one by default.
#' @param weights nonnegative observation weights with positive sum for
#'   `bt_r2_budget()` and `bt_r2_gate_prior()`. Use the same weights in
#'   both calls. Omit for equal row weights. For
#'   `bt_r2_law()` and `bt_r2_atoms()`, the weights of a contrast of the
#'   coefficients, named by the design. The law needs the coefficients of one term.
#' @param prefix the name of the parameter whose linear predictor the budget
#'   belongs to, for all predictors of [bt_rows()] but the first one.
#' @param before the number of coefficients in the designs of the preceding
#'   predictors. A budget with a `prefix` has to state it.
#' @param smooths the terms whose coefficients are a normal sample with one SD, such as
#'   `smooth(s(x))`. Their share is that of the SD, as for random effects.
#' @param gates the gates of the formula of the budget, by default all gates of the model.
#'   A `dilution` needs all of them in the budget.
#' @param weight optional function of further log weights of the configurations, as in
#'   [bt_gate_prior()], such as `bt_gate_heredity()`. Without a total gate or
#'   a shared inclusion rate it can depend on gates outside of the budget, which its
#'   attribute `gates` names. The probability of a total gate does not change.
#' @param rate optional Beta prior of one inclusion rate that all `gates` share, those of
#'   terms outside of the budget too. It takes the place of a rate that the declaration states.
#' @param budget the result of `bt_r2_budget()`.
#' @param term name of a term with a fixed effect. For `bt_r2_sds()`, of a term
#'   with random effects.
#' @param block name of a random-effect block.
#' @param moments mean square of each column of the term in the design of the block.
#' @param owner the SD that each column has. Columns with equal entries share one.
#' @param stem optional beginning of the names of the shares of several SDs.
#' @param scale the residual SD as a number or the name of a node. For
#'   `bt_r2_law()`, a multiplier of the quantity.
#' @param model the [bt_regression()] model with the coordinates of the
#'   budget.
#' @param rows for every leaf, the rows of the matrix of loadings of its block
#'   that its SD scales. By default, all rows, which is an error for several terms that
#'   share a block.
#' @param values the quantities of the program in every draw, from
#'   [bt_program_values()].
#' @param events logical matrix with the draws of the gates.
#' @param leaves rows of `budget$leaves`: one leaf, all leaves or the random
#'   leaves of one term, or the whole budget.
#' @param quantity `"r2"` for the realized R-squared of the leaves,
#'   `"sd"` for the SD of one leaf, or `"coefficient"` for the contrast in
#'   `weights`.
#' @param conditional whether to condition on at least one selected leaf
#'   being included. Otherwise the law includes the probability of exclusion
#'   as mass at zero.
#' @param shares further independent laws of shares within a leaf.
#' @param draws number of prior draws of the shares where they have no joint law in
#'   closed form. This is the case when the leaves of one term have separate gates.
#'
#' @details
#' `budget$leaves` is a data frame with one row per leaf. `label`,
#' `term` and `block` identify it, and `id` names its gate. The
#' derived quantity `amount` is the variance of the leaf when it is included,
#' and `variance` applies the gate of a random leaf. Both are in units
#' of residual variance. For fixed effects the gate acts through the
#' coefficients. Use `bt_r2_draws()` for amounts with all gates applied.
#' An SD squared is its allocated variance divided by the sum of the
#' mean squares of the columns sharing that SD.
#'
#' With the exact kernel, a Dirichlet law divides the budget among the terms, and
#' `share` divides the part of a term between its fixed and random effects. With
#' the normal and Laplace kernels, the Dirichlet law has one cell for each
#' coefficient and for each SD of random effects, as in the R2D2M2 prior (Aguilar
#' and \enc{Bürkner}{Buerkner}, 2023), and the concentrations of random effects are
#' named by the labels of their leaves, for example `"sd(x | g)"`. With the exact
#' kernel, a term and its random slopes have one concentration with the name of the term,
#' and several SDs of one leaf divide its variance uniformly on the simplex.
#' The random blocks of a term divide its random part according to a
#' Dirichlet law with concentrations `r2$weights` (one per block by
#' default). These concentrations apply only to blocks containing the term.
#'
#' The two parts of a spline `s(x)`, `linear(s(x))` and `smooth(s(x))`, count as
#' one term `s(x)` of the Dirichlet law with the exact kernel. They divide its share uniformly and
#' keep their own gates. Its concentration is named `"s(x)"`.
#'
#' The coefficients of a term in `smooths` are normal with one SD under every kernel. The
#' share of the term is the expected variance of its contribution given this SD: the squared SD
#' times the sum of the variances of its columns, which is `budget$basis[[term]]$size`.
#'
#' A `share` fixed at zero or one leaves one part of a term without variance.
#' This part is excluded from the model.
#'
#' A declaration with `gate_action = "redistribute"` divides the whole budget
#' among the terms with an included leaf in proportion to their shares. The included leaves of a term
#' divide its share, so that each configuration of the gates has the prior of the model with its included leaves only.
#'
#' `dilution` multiplies the prior probability of each model by a weight to this
#' power, and its default of zero leaves the probabilities as they are. The weight
#' uses the columns of the regression. A model includes a term with its fixed effect,
#' its random effects, or both, and the columns of the term count once. Terms of the
#' same predictors form a group: `x`, `I(x^2)` and `(x | g)`, or
#' `x:z` and `I(x^2):z`. A group loses the columns of included terms with only
#' some of its predictors, as `x:z` those of `x` and `z`. The weight is the
#' determinant of the cross-product of the orthonormalized groups
#' (\code{\link{bt_gate_dilution}}).
#' Every term keeps its own gate, and all gates must belong to the budget. Terms of
#' every model with priors of their own are projected out. Only transformations written in the formula are
#' recognized: a column `x_sq` of the data is another predictor than `x`. Random
#' effects of terms outside of the regression do not change the weight of a model.
#'
#' A likelihood with several linear predictors can have one budget for each. The
#' names of the quantities and gates of the budget start with its `prefix`, as in
#' `sigma_budgetTotal` and `sigma_x`, as do those of its random-effect blocks in the
#' likelihood. The names in `blocks` and the labels in `budget$leaves` remain
#' those of its formula. Pass the joint priors of the gates of all budgets as a list to
#' [bt_regression()].
#'
#' To fit a model, call `bt_r2_budget()`, `bt_r2_coefficients()` for
#' every term and `bt_r2_sds()` for every random leaf, bind the program with [bt_regression()], and bind it again
#' with the `gate_prior` from `bt_r2_gate_prior()` unless this is
#' `NULL`. `bt_r2_sampler()` returns the `budget` argument of
#' [bt_gaussian_sampler()].
#'
#' @returns `bt_r2_budget()` returns the compiled budget, `bt_r2_coefficients()` the
#' names of the coefficients, `bt_r2_sds()` a list with the `leaf`, the
#' names of the `sd` of each column and of its value `relative` to
#' `scale`, and the arguments `scale` and `shares` of
#' `bt_r2_law()` for each SD, `bt_r2_gate_prior()` a
#' [bt_gate_prior()] or `NULL` without gates,
#' `bt_r2_sampler()` a sampler declaration or `NULL` for a budget that the
#' joint sampler does not cover, and `bt_r2_states()` a logical matrix that
#' states which leaves each draw includes. `bt_r2_atoms()` states for each draw
#' whether its gates fix the quantity, at zero or, with a fixed total, at another
#' value.
#'
#' `bt_r2_draws()` returns the realized R-squared of every draw as a list:
#' the `total`, the part of the `fixed` effects, the `variance` of
#' every leaf in units of the residual variance, the `shares` of the terms in
#' the explained variance and whether the draw has `included` them, the
#' `fixed_share` of terms with both parts, and the `weights` of the
#' blocks in the random variance of a term. The total divides summed
#' included variance by one plus that sum. The fixed part uses the same
#' denominator and is `NULL` without fixed leaves. Term shares are zero
#' when nothing is explained. Within-term fractions are `NA` for a zero
#' denominator. The `fixed_share` and `weights` matrices are `NULL`
#' when no term needs that split. See [prior_R2()] for the distinction
#' between this sum and the variance of a fitted predictor.
#'
#' `bt_r2_law()` returns a function of thresholds with the value of
#' [bt_r2_probability()], and, for simulated shares, `draws`
#' when evaluating finite nonzero thresholds other than one for R-squared. The attribute `gap` tells whether a lower
#' bound of the R-squared can leave a gap around zero in the values of a coefficient, so
#' that [bt_density_ratio()] should not smooth its draws. Coefficients and SDs are in units of
#' the residual SD.
#'
#' Invalid declarations raise a `BayesTools_r2_error`, and valid ones without
#' an implementation a `BayesTools_r2_unavailable`.
#'
#' @references
#' Aguilar, J. E., & \enc{Bürkner}{Buerkner}, P.-C. (2023). Intuitive joint priors
#' for Bayesian linear multilevel models: The R2D2M2 prior. \emph{Electronic Journal
#' of Statistics, 17}(1), 1711--1767.
#'
#' @seealso [bt_r2_probability()], [bt_gate_prior()].
#'
#' @examples
#' design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, -1, 1, 0)))
#' p <- bt_program()
#' budget <- bt_r2_budget(p, prior_R2(), design, terms = c(x = 1, z = 1))
#' p$primitive("intercept", prior("normal", list(0, 1)))
#' beta <- c("coefficient1", bt_r2_coefficients(p, budget, "x"),
#'           bt_r2_coefficients(p, budget, "z"))
#' model <- bt_regression(design, bt_program_code(p), list(), p$priors,
#'   gaussian = list(likelihood = bt_gaussian(design, c(0, 1, 1, 2)), sd = "1",
#'                   coefficients = beta))
#' # The probability that x explains less than a tenth of the variance
#' bt_r2_law(model, budget, leaves = 1)(.1)$below
#' @rdname bt_r2_budget
#' @order 1
bt_r2_budget <- function(program, r2, design, terms = numeric(), blocks = list(), weights = NULL, prefix = NULL,
                         before = if (is.null(prefix)) 0L, smooths = character()) {
  if (!inherits(program, "bt_program") || !inherits(r2, "bt_r2")) .r2_stop("Supply a program and a prior_R2() declaration.")
  if (!is.numeric(terms) || (length(terms) && !.valid_ids(names(terms))) || anyNA(terms) || any(terms < 0 | terms > 1) ||
      !all(names(terms)[terms > 0] %in% design$terms)) {
    .r2_stop("State the inclusion probability of each term of the design.")
  }
  if (!is.null(prefix) && (length(prefix) != 1L || !.valid_ids(prefix))) .r2_stop("Use the name of one parameter as the prefix of a budget.")
  if (is.null(before) || !.draw_integer(before, 0L)) {
    .r2_stop("State in 'before' the number of coefficients of the predictors before that of the budget, 0 for the first one.")
  }
  if (!is.character(smooths) || !all(smooths %in% names(terms))) .r2_stop("Name smooth terms of the regression.")
  if (any(smooths %in% unlist(if (is.list(blocks)) lapply(blocks, function(x) if (is.numeric(x)) names(x) else x)))) {
    .r2_unavailable("A smooth term cannot have random slopes.")
  }
  named_by <- function(x) if (is.null(prefix) || !length(x)) x else paste0(prefix, "_", x)
  weights <- .r2_weights(weights, nrow(design$matrix))
  sizes <- if (is.list(blocks)) lapply(blocks, function(x) if (is.numeric(x)) x else stats::setNames(rep(1, length(x)), x))
  if (length(blocks) && (!is.list(blocks) || !.valid_ids(names(blocks)) || !all(vapply(sizes, function(x) {
    .valid_ids(names(x)) && all(is.finite(x)) && all(x >= 1 & x == floor(x))
  }, NA)))) .r2_stop("Name the units of each random-effect block.")
  blocks <- lapply(sizes, names)
  if ("random_intercept" %in% names(terms) && length(blocks)) .r2_stop("Reserved term random_intercept.")
  exact <- r2$kernel == "exact"
  unit_of <- stats::setNames(nm = names(terms))
  splines <- if (exact) .r2_splines(names(terms), smooths) else character()
  unit_of[names(splines)] <- splines
  if (any(names(splines) %in% unlist(blocks))) .r2_unavailable("The linear part of a spline cannot have random slopes.")
  units <- unique(unname(c(unit_of, if (exact) unlist(blocks, use.names = FALSE) else .r2_random_labels(blocks))))
  # A term that only the concentrations name is absent from the formula. It
  # has a share like a term that is excluded in every model.
  absent <- setdiff(names(r2$concentration), units)
  named <- !is.null(names(r2$concentration))
  if (named && !all(units %in% names(r2$concentration))) .r2_stop("Name concentrations by every variance unit: ", paste(units, collapse = ", "), ".")
  # Such terms have one share. No part of the model depends on its split.
  if (exact && length(absent) > 1L) {
    r2$concentration <- c(r2$concentration[units], stats::setNames(sum(r2$concentration[absent]), absent[1L]))
    absent <- absent[1L]
  }
  if (!exact && !all(c(names(terms), absent) %in% design$terms)) .r2_unavailable("Terms absent from the formula require the exact term kernel.")
  units <- c(units, absent)
  if (!length(units)) .r2_stop("No terms remain for the variance budget.")
  terms <- c(terms, stats::setNames(numeric(length(absent)), absent))
  leaves <- .r2_leaves(r2, terms, blocks)
  # The two halves of a unit
  leaves$half <- ifelse(is.na(leaves$block) & !(leaves$term %in% smooths & leaves$term %in% names(splines)), 1L, 2L)
  own <- leaves$term %in% names(splines)
  leaves$unit[own] <- splines[leaves$term[own]]
  leaves$id <- named_by(leaves$id)
  leaves$sds <- c(rep(0L, length(terms)), as.integer(unlist(sizes, use.names = FALSE)))
  # A share fixed at zero or one leaves one part of a term without variance.
  # This part is excluded and the other one has no split.
  split <- intersect(leaves$unit[leaves$half == 1L], leaves$unit[leaves$half == 2L])
  own_shares <- if (!inherits(r2$share, "bt_law")) r2$share
  unknown <- setdiff(names(own_shares), setdiff(split, splines))
  if (length(unknown)) {
    .r2_stop("'share' names ", paste(unknown, collapse = ", "), ", which is not a term with both a fixed effect and random slopes.")
  }
  laws <- lapply(stats::setNames(nm = split), function(unit) {
    if (unit %in% names(own_shares)) own_shares[[unit]] else
      if (unit %in% splines || !is.null(own_shares)) prior("beta", list(1, 1)) else r2$share
  })
  # The Dirichlet weights of the blocks within the random part of a term
  block_weights <- .r2_block_weights(r2$weights, names(blocks))
  leaves$empty <- vapply(seq_len(nrow(leaves)), function(i) {
    law <- laws[[leaves$unit[i]]]
    !is.null(law) && law$distribution == "point" && law$lower == leaves$half[i] - 1L
  }, NA)
  leaves$probability[leaves$empty] <- 0
  terms <- stats::setNames(leaves$probability[is.na(leaves$block)], names(terms))
  # Without a part that can be included, the total has no effect and no gate.
  if (all(leaves$probability == 0)) r2["total_inclusion"] <- list(NULL)
  gated <- leaves$probability > 0 & leaves$probability < 1
  redistribute <- identical(r2$gate_action, "redistribute") && any(leaves$probability < 1)
  columns <- lapply(stats::setNames(nm = names(terms)), function(unit) which(design$terms == unit))
  coordinates <- lapply(columns, function(j) if (length(j)) paste0("coefficient", before + j))

  # The sum over the cells of a unit has the concentration of all of them.
  # Those of several SDs of one leaf join here, and the caller divides them.
  by_term <- stats::setNames(if (named) r2$concentration[units] else rep(r2$concentration, length(units)), units)
  cells <- stats::setNames(rep(1L, length(units)), units)
  alpha <- by_term
  if (!exact) {
    cells[names(terms)] <- ifelse(names(terms) %in% smooths, 1L, lengths(columns))
    alpha <- alpha * cells
    random <- !is.na(leaves$block)
    alpha[leaves$unit[random]] <- alpha[leaves$unit[random]] * leaves$sds[random]
  }
  owner <- rep(units, cells)
  total <- program$primitive(named_by("budgetTotal"), r2$total, if (is.null(r2$total_inclusion)) 1 else bt_gate_mean(r2$total_inclusion),
                             named_by(if ("R2" %in% units) "R2{total}" else "R2"))
  concentration <- unname(rep(alpha / cells, cells))
  amounts <- any(gated) || .sparse_partition(concentration)
  fractions <- split(unname(program$partition(seq_along(owner), concentration, named_by("amount"), amounts)), factor(owner, units))
  parts <- vapply(fractions, function(x) if (length(x) == 1L) x else program$define(paste(x, collapse = " + ")), "")
  # The independent shares of every leaf within its unit, for its prior law
  shares <- vector("list", nrow(leaves))
  splits <- character()
  for (j in seq_along(units)) {
    unit <- units[j]
    keys <- leaves$block[leaves$unit == unit & !is.na(leaves$block)]
    first <- which(leaves$unit == unit & leaves$half == 1L)
    lambda <- if (!length(first) || leaves$empty[first]) "0" else "1"
    law <- if (!any(leaves$empty & leaves$unit == unit)) laws[[unit]]
    split <- !is.null(law)
    if (split) lambda <- splits[[unit]] <- program$primitive(named_by(paste0("fixedShare", j)), law)
    if (length(first)) {
      if (split) shares[first] <- list(list(law))
      leaves$share[first] <- program$define(paste(parts[j], "*", lambda))
    }
    if (unit %in% splines) {
      i <- which(leaves$unit == unit & leaves$half == 2L)
      shares[i] <- list(list(.complement_law(law)))
      leaves$share[i] <- program$define(sprintf("%s * (1-%s)", parts[j], lambda))
    }
    if (!length(keys)) next
    if (any(leaves$empty & leaves$unit == unit & leaves$half == 2L)) lambda <- "1"
    within <- program$partition(keys, unname(block_weights[keys]), named_by(paste0("weight", j, "x")))
    for (key in keys) {
      i <- which(leaves$unit == unit & leaves$block %in% key)
      shares[i] <- list(c(if (split) list(.complement_law(law)), .share_law(block_weights[[key]], sum(block_weights[setdiff(keys, key)]))))
      leaves$part[i] <- program$define(sprintf("%s * (1-%s)", parts[j], lambda))
      leaves$fraction[i] <- within[[key]]
      leaves$share[i] <- program$define(paste(leaves$part[i], "*", within[[key]]))
      # A random leaf has a separate switch. A fixed one is switched through
      # its coefficients, which are zero when it is closed.
      if (leaves$probability[i] < 1) {
        leaves$open[i] <- program$primitive(leaves$id[i], prior("point", list(1)), leaves$probability[i], named_by(leaves$label[i]))
      }
    }
  }
  for (i in which(is.na(leaves$block) & leaves$probability < 1)) {
    leaves$open[i] <- if (gated[i]) program$define(paste("1 -", .r2_zero(coordinates[[leaves$term[i]]]))) else "0"
  }

  # The variance of an open leaf is its share of the total, or of the total
  # that the units with open leaves divide.
  variance <- program$define(sprintf("%s / (1 - %s)", total, total))
  share <- leaves$share
  if (redistribute) {
    # Whether all of these leaves are closed
    closed <- function(i) if (any(leaves$open[i] == "1")) "0" else sprintf("equals(%s, 0)", paste(leaves$open[i], collapse = " + "))
    retained <- character()
    for (unit in unique(leaves$unit)) {
      own <- which(leaves$unit == unit)
      retained[[unit]] <- sprintf("%s * (1 - %s)", parts[[match(unit, units)]], closed(own))
      fixed <- own[leaves$half[own] == 1L]
      random <- own[leaves$half[own] == 2L]
      if (unit %in% names(splits)) {
        lambda <- splits[[unit]]
        share[fixed] <- program$define(sprintf("%s * (%s + (1 - %s) * %s)", parts[[match(unit, units)]], lambda, lambda, closed(random)))
        share[random] <- program$define(sprintf("%s * (1 - %s + %s * %s)", parts[[match(unit, units)]], lambda, lambda, closed(fixed)))
      } else share[random] <- leaves$part[random]
      if (length(random) > 1L) {
        use <- program$define(sprintf("%s + %s", paste(leaves$fraction[random], "*", leaves$open[random], collapse = " + "), closed(random)))
        share[random] <- paste(share[random], "*", leaves$fraction[random], "/", use)
      }
    }
    retained <- program$define(paste(retained, collapse = " + "))
    # The sum can be tiny. Count the open leaves to find an empty model.
    variance <- program$define(sprintf("%s / (%s + equals(%s, 0))", variance, retained, paste(leaves$open, collapse = " + ")))
  }
  for (i in seq_len(nrow(leaves))) {
    leaves$amount[i] <- leaves$variance[i] <- program$define(paste(variance, "*", share[i]))
    if (!is.na(leaves$block[i]) && leaves$open[i] != "1") {
      leaves$variance[i] <- program$define(paste(leaves$amount[i], "*", leaves$open[i]))
    }
  }
  basis <- lapply(stats::setNames(nm = names(terms)[terms > 0]), function(term) {
    .r2_basis(term, design$matrix[, columns[[term]], drop = FALSE], weights, if (term %in% smooths) "smooth" else r2$kernel)
  })
  structure(list(declaration = r2, total = total, units = units, by_term = by_term, alpha = stats::setNames(alpha, units),
                 leaves = leaves, shares = shares, splits = splits, laws = laws, amounts = if (amounts) named_by(paste0("amount", seq_along(owner))), owner = owner,
                 parts = if (length(owner) > 1L) named_by(paste0("amount", seq_len(length(owner) - !amounts))) else character(),
                 variance = variance, fractions = fractions, weights = block_weights, redistribute = redistribute, kernel = r2$kernel, columns = columns,
                 coordinates = coordinates, ids = design$ids, basis = basis, smooths = smooths, absent = absent, prefix = prefix),
            class = "bt_r2_budget")
}

# The units of both parts of the splines in a budget, named by these terms
.r2_splines <- function(terms, smooths) {
  source <- sub("^smooth\\((s\\(.*\\))\\)$", "\\1", smooths)
  linear <- paste0("linear(", source, ")", recycle0 = TRUE)
  both <- source != smooths & linear %in% terms
  stats::setNames(rep(source[both], 2L), c(linear[both], smooths[both]))
}

.r2_random_labels <- function(blocks) {
  term <- as.character(unlist(blocks, use.names = FALSE))
  paste0("sd(", ifelse(term == "random_intercept", "1", term), " | ", rep(as.character(names(blocks)), lengths(blocks)), ")", recycle0 = TRUE)
}

.r2_leaves <- function(r2, terms, blocks) {
  term <- as.character(unlist(blocks, use.names = FALSE))
  block <- rep(as.character(names(blocks)), lengths(blocks))
  fixed <- names(terms)
  random <- .r2_random_labels(blocks)
  leaves <- data.frame(label = c(fixed, random), term = c(fixed, term), unit = c(fixed, if (r2$kernel == "exact") term else random),
                       block = c(rep(NA_character_, length(fixed)), block),
                       id = c(fixed, paste0("randomGate", seq_along(term), recycle0 = TRUE)),
                       probability = 1, share = "", part = "", fraction = "", open = "1", amount = "", variance = "")
  if (anyDuplicated(leaves$label)) .r2_stop("Ambiguous names of the budget's terms.")
  inclusion <- r2$inclusion
  if (is.list(inclusion) && !inherits(inclusion, "bt_law")) {
    unknown <- setdiff(names(inclusion), leaves$label)
    if (length(unknown)) {
      .r2_stop("Unknown gate in the R2 budget: ", paste(unknown, collapse = ", "), ". Its terms are ",
               paste(leaves$label, collapse = ", "), ".")
    }
    leaves$probability[match(names(inclusion), leaves$label)] <- vapply(inclusion, bt_gate_mean, 0)
  } else if (!is.null(inclusion)) leaves$probability <- bt_gate_mean(inclusion)
  leaves$probability[seq_along(fixed)] <- terms
  leaves
}

.r2_block_weights <- function(weights, blocks) {
  if (is.null(names(weights))) return(stats::setNames(rep(if (is.null(weights)) 1 else weights, length(blocks)), blocks))
  if (!length(blocks)) .r2_stop("The model has no random effects that the weights could favor.")
  if (!setequal(names(weights), blocks)) {
    .r2_stop("Name the weights by every random-effect block: ", paste(blocks, collapse = ", "), ".")
  }
  weights[blocks]
}

.r2_weights <- function(weights, n) {
  if (is.null(weights)) return(NULL)
  if (!.valid_weights(weights, n)) .r2_stop("Supply a nonnegative weight for every row of the design with a finite positive sum.")
  as.numeric(weights)
}

# The variance matrix of a term's columns, and for the exact kernel the map
# of its standardized directions to the coefficients
.r2_basis <- function(term, X, weights, kernel) {
  w <- if (is.null(weights)) rep(1, nrow(X)) else weights
  w <- w / sum(w)
  moment <- crossprod(sweep(X, 2L, drop(crossprod(w, X)), "-") * sqrt(w))
  if (any(!is.finite(moment)) || any(diag(moment) <= 0) || any(apply(X, 2L, function(x) all(x == x[1L])))) {
    .r2_stop("The variance budget needs varying predictors for ", term, ".")
  }
  # The expected variance of a normal sample of coefficients is the squared SD
  # times this 'size'.
  if (kernel == "smooth") return(list(moment = moment, size = sum(diag(moment))))
  if (kernel != "exact") return(list(moment = moment))
  size <- sqrt(diag(moment))
  if (qr(sweep(moment, 2L, size, "/") / size, tol = 1e-12)$rank < ncol(X)) {
    .r2_stop("The columns of ", term, " and the intercept are linearly dependent, so that they have no variance of their own.")
  }
  list(moment = moment, map = solve(chol(moment)))
}

# Whether all coordinates of a term are zero, as an expression. JAGS compares
# numbers with an absolute tolerance of about 4e-15, which ordinary draws of a
# coordinate and small shares of a total can reach.
.r2_zero <- function(coordinates) sprintf("equals(1e150 * (%s), 0)", paste0("abs(", coordinates, ")", collapse = " + "))

# The coordinates of one term of a budget. Returns the coefficients of its
# design columns, in units of 'scale', a number or the name of a node.
#' @rdname bt_r2_budget
#' @order 2
bt_r2_coefficients <- function(program, budget, term, scale = 1) {
  j <- budget$columns[[term]]
  leaf <- which(budget$leaves$term == term & is.na(budget$leaves$block))
  if (!length(leaf)) .r2_stop("The budget has no fixed part of ", term, ".")
  probability <- budget$leaves$probability[leaf]
  smooth <- term %in% budget$smooths
  program$primitive(budget$leaves$id[leaf], if (budget$kernel == "laplace" && !smooth) prior("laplace", list(0, 1 / sqrt(2))) else prior("normal", list(0, 1)),
                    probability)
  amount <- budget$leaves$amount[leaf]
  # The joint sampler of a budget needs an effect of each of its coordinates
  # on the likelihood in the graph, also when their terms are excluded.
  if (probability == 0) return(rep(program$define(paste("0 *", amount)), length(j)))
  z <- budget$coordinates[[term]]
  scale <- .program_scalar(scale)
  basis <- budget$basis[[term]]
  if (smooth) {
    sd <- program$define(sprintf("%s * sqrt(%s / %.17g)", scale, amount, basis$size))
    return(vapply(z, function(at) program$define(paste(sd, "*", at)), "", USE.NAMES = FALSE))
  }
  if (budget$kernel == "exact") {
    # A closed term has a zero vector. Define its contribution as zero,
    # without dividing by zero or changing any nonzero direction.
    square <- program$define(paste0(z, "^2", collapse = "+"))
    norm <- program$define(sprintf("sqrt(%s + %s)", square, .r2_zero(z)))
    return(vapply(seq_along(j), function(i) {
      raw <- paste(sprintf("(%.17g)*%s", basis$map[i, ], z), collapse = "+")
      program$define(sprintf("%s * sqrt(%s) * (%s) / %s", scale, amount, raw, norm))
    }, ""))
  }
  vapply(seq_along(j), function(i) {
    program$define(sprintf("%s * %s * sqrt(%s * %s / %.17g)", scale, z[i], budget$variance, budget$fractions[[term]][i], basis$moment[i, i]))
  }, "")
}

# The SDs of the random slopes of one term in one block, in units of 'scale'.
# 'moments' are the mean squares of its columns, and 'owner' names the SD of
# each column. Several SDs divide the variance of the leaf by a Dirichlet law.
#' @rdname bt_r2_budget
#' @order 3
bt_r2_sds <- function(program, budget, term, block, moments, owner = rep("sd", length(moments)), scale = 1, stem = NULL) {
  leaf <- which(budget$leaves$term == term & budget$leaves$block %in% block)
  if (length(leaf) != 1L) .r2_stop("The budget has no random effects of ", term, " in ", block, ".")
  if (!is.numeric(moments) || !length(moments) || !all(is.finite(moments) & moments > 0) || length(owner) != length(moments) || anyNA(owner)) {
    .r2_stop("Supply the positive mean square and the SD of every column.")
  }
  owner <- match(owner, unique(owner))
  size <- max(owner)
  if (size != budget$leaves$sds[leaf]) .r2_stop("The budget has ", budget$leaves$sds[leaf], " SDs of ", term, " in ", block, ".")
  each <- if (budget$kernel == "exact") 1 else budget$by_term[[budget$leaves$unit[leaf]]]
  if (is.null(stem)) stem <- paste0(c(budget$prefix, paste0("leaf", leaf, "x")), collapse = "_")
  fraction <- if (size > 1L) program$partition(seq_len(size), rep(each, size), stem)
  moment <- as.vector(rowsum(moments, owner))
  variance <- budget$leaves$variance[leaf]
  relative <- vapply(seq_len(size), function(j) {
    program$define(sprintf("sqrt(%s / %.17g)", if (size > 1L) paste(variance, "*", fraction[j]) else variance, moment[j]))
  }, "")
  sd <- vapply(relative, function(x) program$define(paste(.program_scalar(scale), "*", x)), "")
  list(leaf = leaf, sd = unname(sd[owner]), relative = relative[owner], scale = 1 / sqrt(moment[owner]),
       shares = if (size > 1L) list(prior("beta", list(each, each * (size - 1L)))))
}

# The joint prior of the gates of a budget. A single Beta law denotes an
# inclusion rate that all leaves share. A named list declares independent
# rates. 'weight' has further log weights of the configurations. Its attribute
# 'gates' names those that it depends on, which can have priors of their own.
# 'gates' are those of the formula of the budget.
# A 'rate' is shared by all gates of the formula instead, those of terms outside
# of the budget too.
#' @rdname bt_r2_budget
#' @order 4
bt_r2_gate_prior <- function(model, budget, weights = NULL, weight = NULL, gates = names(model$gates), rate = NULL) {
  # Terms that only the concentrations name can have priors of their own.
  leaves <- budget$leaves[!budget$leaves$unit %in% budget$absent, ]
  r2 <- budget$declaration
  if (!is.null(gates) && (!is.character(gates) || !all(gates %in% names(model$gates)))) .r2_stop("Name gates of the model.")
  terms <- intersect(leaves$id, gates)
  total <- intersect(budget$total, gates)
  dilution <- isTRUE(r2$dilution > 0)
  outside <- setdiff(gates, c(terms, total))
  if (dilution && length(outside)) .r2_unavailable("Dilution needs all terms with an inclusion probability in the R-squared prior.")
  own_weight <- if (!is.null(rate)) outside else if (!is.null(weight)) if (is.null(attr(weight, "gates"))) outside else intersect(outside, attr(weight, "gates"))
  if (!length(c(terms, total, own_weight))) return(NULL)
  shared <- length(terms) && inherits(r2$inclusion, "bt_law") && r2$inclusion$distribution != "point"
  if (is.null(rate) && shared) rate <- r2$inclusion else shared <- FALSE
  if (length(own_weight) && (shared || length(total))) {
    .r2_unavailable("With a shared or a total inclusion of the R-squared prior, a weight of the models or an inclusion rate cannot include terms outside of this prior.")
  }
  compulsory <- setdiff(leaves$id[leaves$probability > 0], terms)
  declared <- weight
  if (dilution) {
    # The columns of the regression describe a term, which a model includes
    # with its fixed effect, its random effects, or both. Random effects of
    # terms outside of the regression have no weight.
    design <- .design_part(model$design, budget$ids)
    included <- vapply(split(leaves$probability, leaves$term), max, 0)
    # A fixed effect outside of the budget makes its term compulsory.
    included <- included[names(included) %in% intersect(design$terms, leaves$term[is.na(leaves$block)])]
    fixed <- names(included)[included == 1]
    always <- if (length(total)) fixed else character()
    own <- split(leaves$id, leaves$term)[intersect(unique(design$terms), names(included)[included > 0 & included < 1])]
    base <- setdiff(unique(design$terms), c(names(own), always, names(included)[included == 0]))
    X <- design$matrix
    weights <- .r2_weights(weights, nrow(X))
    if (!is.null(weights)) {
      # Weights round values far from zero differently in every row.
      if ("intercept" %in% base) {
        columns <- design$terms != "intercept"
        X[, columns] <- sweep(X[, columns, drop = FALSE], 2L, X[which(weights > 0)[1L], columns])
      }
      X <- X * sqrt(weights / sum(weights))
    }
    dilute <- function(terms, always) bt_gate_dilution(X, design$terms, design$sources, terms, r2$dilution, always, base)
    if (length(own)) {
      by_term <- dilute(names(own), always)
      weight <- function(states) by_term(do.call(cbind, lapply(own, function(id) {
        rowSums(states[, colnames(states) %in% id, drop = FALSE]) > 0
      }))) + (if (is.null(declared)) 0 else declared(states))
    } else if (length(always) && dilute(always[1L], always[-1L])(matrix(TRUE)) == -Inf) {
      # The only configuration with an open total
      .model_stop("No configuration is admissible under the joint prior.", "BayesTools_gate_prior_error")
    }
  }
  bt_gate_prior(model$inclusion[c(terms, own_weight, total)], rate = rate, total = if (length(total)) total,
                required = length(total) && length(terms) && !length(compulsory), weight = weight)
}

# The 'budget' argument of bt_gaussian_sampler(), or NULL when the joint
# sampler does not cover this budget. 'rows' lists for every random leaf the
# rows of its block's covariance factor that its SD scales, all rows by
# default, and 'scale' is the numerical scale of the coefficients.
#' @rdname bt_r2_budget
#' @order 5
bt_r2_sampler <- function(model, budget, rows = NULL, scale = 1) {
  direct <- function(id) {
    law <- model$priors[[id]]
    identical(law$distribution, "beta") && law$lower == 0 && law$upper == 1 && is.null(model$nulls[[id]]) &&
      (id %in% names(model$logit_nodes) || any(vapply(model$sites, function(s) identical(s$id, id), NA)))
  }
  if (!all(vapply(c(budget$total, unname(budget$splits)), direct, NA))) return(NULL)
  leaves <- budget$leaves
  if (is.null(rows) && anyDuplicated(leaves$block[!is.na(leaves$block) & !leaves$empty])) {
    .model_stop("State the rows of a covariance factor that several terms share.", "BayesTools_sampler_declaration_error")
  }
  units <- lapply(seq_along(budget$owner), function(part) {
    unit <- budget$owner[part]
    fixed <- which(leaves$unit == unit & leaves$half == 1L & !leaves$empty)
    curve <- which(leaves$unit == unit & leaves$half == 2L & is.na(leaves$block))
    random <- which(leaves$unit == unit & !is.na(leaves$block) & !leaves$empty)
    coefficients <- function(leaf) {
      out <- list()
      term <- leaves$term[leaf]
      out$columns <- budget$columns[[term]]
      out$map <- scale * budget$basis[[term]]$map
      if (term %in% budget$smooths) {
        out$map <- diag(scale / sqrt(budget$basis[[term]]$size), length(out$columns))
      } else if (budget$kernel != "exact") {
        # Every coefficient has a part of its own.
        i <- part - match(unit, budget$owner) + 1L
        out$columns <- out$columns[i]
        out$map <- matrix(scale / sqrt(budget$basis[[term]]$moment[i, i]))
      }
      if (term %in% budget$smooths || budget$kernel != "exact") out$kernel <- TRUE
      out$coefficients <- budget$ids[out$columns]
      if (leaves$probability[leaf] < 1) out$gate <- leaves$id[leaf]
      out
    }
    out <- if (length(fixed)) if (leaves$probability[fixed] == 0) list(fixed = TRUE) else coefficients(fixed) else list()
    if (unit %in% names(budget$splits)) out$share <- budget$splits[[unit]]
    if (length(curve)) if (leaves$probability[curve] == 0) out$random <- FALSE else out$curve <- coefficients(curve)
    if (length(random)) {
      p <- leaves$probability[random]
      gates <- leaves$id[random][p > 0 & p < 1]
      out$random <- if (any(p == 1)) TRUE else if (length(gates)) gates else FALSE
      blocks <- leaves$block[random]
      # The random terms of the likelihood have the prefix of their predictor.
      if (!is.null(budget$prefix)) blocks <- paste0(budget$prefix, "_", blocks)
      out$rows <- stats::setNames(if (is.null(rows)) lapply(model$reduced$size[blocks], seq_len) else rows[random], blocks)
    }
    out
  })
  list(r2 = budget$total, parts = budget$parts, units = units, redistribute = budget$redistribute)
}

# Whether every draw of the gates includes each leaf
#' @rdname bt_r2_budget
#' @order 6
bt_r2_states <- function(budget, events) {
  leaves <- budget$leaves
  out <- matrix(rep(leaves$probability > 0, each = nrow(events)), nrow(events), dimnames = list(NULL, leaves$label))
  gated <- leaves$probability > 0 & leaves$probability < 1
  if (any(gated)) out[, gated] <- events[, leaves$id[gated]]
  if (budget$total %in% colnames(events)) out[!events[, budget$total], ] <- FALSE
  out
}

# The realized R-squared of every draw and the parts of it. 'values' are the
# quantities of the program and 'events' the gates in every draw. The leaves
# that a draw includes explain their variances, in units of the residual one.
#' @rdname bt_r2_budget
#' @order 7
bt_r2_draws <- function(budget, values, events) {
  leaves <- budget$leaves
  states <- bt_r2_states(budget, events)
  variance <- states * do.call(cbind, mget(leaves$amount, envir = values, inherits = FALSE))
  explained <- rowSums(variance)
  fixed <- is.na(leaves$block)
  ratio <- function(part, whole) {
    out <- part / whole
    out[whole == 0] <- NA
    out
  }
  by_name <- function(terms, value) {
    matrix(unlist(c(list(logical()), lapply(terms, value))), nrow(states), length(terms), dimnames = list(NULL, terms))
  }
  sums <- function(terms, index = TRUE) {
    by_name(terms, function(term) rowSums(variance[, index & leaves$term == term, drop = FALSE]))
  }
  possible <- leaves$probability > 0
  terms <- unique(leaves$term[possible])
  by_term <- sums(terms)
  # Terms with a fixed and a random part, and leaves that share a random part
  split <- intersect(leaves$term[possible & fixed], leaves$term[possible & !fixed])
  random <- leaves$term[possible & !fixed]
  several <- possible & !fixed & leaves$term %in% random[duplicated(random)]
  weights <- if (any(several)) ratio(variance[, several, drop = FALSE], sums(leaves$term[several], !fixed))
  if (any(several)) colnames(weights) <- paste0(leaves$term, ": ", leaves$block)[several]
  list(total = explained / (1 + explained),
       fixed = if (any(fixed)) rowSums(variance[, fixed, drop = FALSE]) / (1 + explained),
       variance = variance,
       shares = by_term / ifelse(explained > 0, explained, 1),
       included = by_name(terms, function(term) rowSums(states[, leaves$term == term, drop = FALSE]) > 0),
       fixed_share = if (length(split)) ratio(sums(split, fixed), by_term[, split, drop = FALSE]),
       weights = weights)
}

# The share of one part of a Dirichlet allocation, unless it is the only one
.share_law <- function(shape, rest) if (rest > 0) list(prior("beta", list(shape, rest)))

# The law of one minus a share
.complement_law <- function(law) {
  if (law$distribution == "point") return(prior("point", list(1 - law$lower)))
  bounds <- list(1 - law$upper, 1 - law$lower)
  switch(law$distribution,
         beta = prior("beta", list(law$parameters$beta, law$parameters$alpha), bounds),
         uniform = prior("uniform", bounds),
         normal = prior("normal", list(1 - law$parameters$mean, law$parameters$sd), bounds))
}

# The prior law of a quantity that some leaves determine, as a function of
# thresholds: an SD or a coefficient of one leaf, or the realized R-squared
# of one leaf, of a part of a unit, or of all leaves. With total r, the
# leaves divide r/(1-r) by their shares. Closed leaves either remove their
# variance, so that the open ones retain the share S of it and their
# R-squared is r*S/(1-r+r*S), or the open units divide the whole and the open
# leaves of a unit divide its share. The concentrations of the open units add
# up, so S and the share of a unit within S are independent Betas given their
# sum.
#
# 'weights' of the coefficients of one term, named by the design, select a
# contrast in units of the residual SD. 'shares' are further independent
# shares within a leaf, and 'draws' is the size of the average when the
# leaves of one unit have separate gates.
#' @rdname bt_r2_budget
#' @order 9
bt_r2_law <- function(model, budget, leaves = seq_len(nrow(budget$leaves)), quantity = "r2", conditional = FALSE,
                      weights = NULL, scale = 1, shares = list(), draws = 50000L) {
  if (!is.character(quantity) || length(quantity) != 1L || !quantity %in% c("sd", "coefficient", "r2")) {
    .r2_stop("Choose 'sd', 'coefficient' or 'r2' for the quantity.")
  }
  dimension <- 1L
  if (quantity == "coefficient") {
    contrast <- .r2_contrast(budget, weights)
    leaves <- contrast$leaf
    scale <- scale * contrast$scale
    shares <- c(shares, contrast$shares)
    dimension <- contrast$dimension
    kernel <- contrast$kernel
  } else kernel <- budget$kernel
  table <- budget$leaves
  if (!length(leaves) || !all(leaves %in% seq_len(nrow(table)))) .r2_stop("Select leaves of the budget.")
  if (all(table$probability[leaves] == 0)) .r2_unavailable(paste(table$label[leaves], collapse = ", "), " is excluded from the model.")
  leaves <- leaves[!table$empty[leaves]]
  law <- model$priors[[budget$total]]
  # Only the shares of included parts are simulated, not the probability of zero
  # or that of the whole range.
  simulated <- function(law, n) function(at) {
    out <- law(at)
    if (any(at != 0 & is.finite(at) & !(quantity == "r2" & at == 1))) out$draws <- n
    out
  }
  ids <- intersect(c(table$id, budget$total), names(model$gates))
  joint <- Filter(function(prior) any(ids %in% prior$gates), .gate_priors(model))
  joint <- if (length(joint)) joint[[1L]]
  gated <- intersect(c(table$id[table$probability > 0 & table$probability < 1], budget$total), names(model$gates))
  if (!is.null(joint) && !all(gated %in% joint$gates)) .r2_unavailable("The gates of a budget need one joint prior.")
  if (is.null(joint) && length(ids)) joint <- bt_gate_prior(model$inclusion[ids], total = if (budget$total %in% ids) budget$total)
  realized <- quantity == "r2" && !budget$redistribute
  unit <- unique(table$unit[leaves])
  whole <- all(which(table$probability > 0) %in% leaves)
  # Units that are selected in full add their concentrations.
  several <- length(unit) > 1L && !whole
  if (several && !all(which(table$unit %in% unit & !table$empty) %in% leaves)) .r2_unavailable("Select one term or the whole budget.")
  if (whole && quantity == "r2" && budget$redistribute) {
    # The included leaves divide the whole, whatever their shares are.
    return(.atom_mixture(function(at) bt_law_probability(law, at), if (conditional) 1 else .r2_included(budget, joint, leaves)))
  }
  whole <- whole && length(unit) > 1L
  varies <- realized || budget$redistribute
  # Leaves of one unit that are not all included together have separate gates.
  own <- split(table$probability[!table$empty], table$unit[!table$empty])
  partial <- varies && (any(vapply(own, function(q) length(q) > 1L && !(all(q == 1) || all(q == 0)), NA)) ||
                          (several && any(table$probability[!table$empty] < 1)))
  alpha <- if (whole) 0 else sum(budget$alpha[unit])
  total <- signif(sum(budget$alpha), 12)
  # With a lower bound of R-squared, the values of a coefficient have a gap around
  # zero, unless some other share is always there and leaves any part of the
  # variance to the coefficient. Then a kernel estimate has no single bandwidth.
  gap <- quantity == "coefficient" && kernel == "exact" && dimension == 1L && law$lower > 0
  if (gap) {
    always <- !table$empty & (!budget$redistribute | table$probability == 1)
    other <- any(always & table$unit != unit) || (!budget$redistribute && length(budget$alpha) > 1L)
    own <- any(always & table$unit == unit & seq_len(nrow(table)) != leaves) && isTRUE(budget$shares[[leaves]][[1L]]$lower == 0)
    gap <- !other && !own
  }
  if (partial) {
    if (quantity == "coefficient" && kernel != "exact") .r2_unavailable("The law of a coefficient of ", unit, " has no closed form when the parts of a term have separate gates.")
    share <- .r2_share_draws(budget, joint, draws)
    retained <- rowSums(share)
    within <- c(shares, if (dimension > 1L && kernel == "exact") .share_law(1/2, (dimension - 1)/2))
    share <- rowSums(share[, leaves, drop = FALSE]) * Reduce(`*`, lapply(within, bt_rng, n = draws), 1)
    if (!realized) share <- share / ifelse(retained > 0, retained, 1)
    keep <- share > 0
    if (sum(keep) < 2L) .r2_unavailable("No prior draws satisfy the conditioning event.")
    mass <- if (conditional) 1 else .r2_included(budget, joint, leaves)
    if (quantity != "coefficient") {
      return(simulated(.atom_mixture(function(at) {
        bt_r2_average(law, at, share[keep], if (realized) retained[keep], quantity = quantity, scale = scale)
      }, mass), sum(keep)))
    }
    return(structure(simulated(.atom_mixture(function(at) {
      out <- bt_r2_average(law, abs(at), share[keep], quantity = "sd", scale = scale)
      tail <- out$above / 2
      atom <- ifelse(at == 0, out$atom, out$atom / 2)
      density <- ifelse(at == 0 & dimension > 1L, NA, out$density / 2)
      list(density = density, below = ifelse(at > 0, 1 - tail - atom, tail), above = ifelse(at < 0, 1 - tail - atom, tail),
           atom = atom, error = out$error / 2)
    }, mass), sum(keep)), gap = gap))
  }
  open <- if (varies) .r2_open_shapes(budget, joint, if (!whole) leaves) else
    data.frame(value = sum(budget$alpha[whole | !names(budget$alpha) %in% unit]), probability = 1)
  # Several leaves of a unit are all of them, or its random part.
  if (!whole && length(leaves) < sum(table$unit %in% unit & !table$empty)) {
    own <- budget$shares[[leaves[1L]]]
    shares <- c(if (length(leaves) == 1L) own else own[seq_len(unit %in% names(budget$splits))], shares)
  }
  if (any(vapply(shares, is.null, NA))) .r2_unavailable("The share of the fixed effects needs a point, beta, uniform or normal prior.")
  gates <- if (!whole) intersect(c(table$id[leaves[1L]], budget$total), names(model$gates))
  # The probability of a leaf's gate accounts for a closed total.
  mass <- if (whole) sum(open$probability[open$value > 0]) else if (length(gates)) bt_gate_inclusion(joint)[[gates[1L]]] else 1
  if (whole) open <- open[open$value > 0, ]
  if (!nrow(open)) .r2_unavailable("No prior component includes the budget.")
  structure(.atom_mixture(function(at) {
    parts <- lapply(open$value, function(rest) {
      sum <- signif(alpha + rest, 12)
      bt_r2_probability(law, at, c(if (!whole) .share_law(alpha, signif(rest, 12)), shares), quantity = quantity, scale = scale,
                        dimension = dimension, kernel = kernel,
                        retained = if (realized && sum < total) prior("beta", list(sum, total - sum)))
    })
    lapply(stats::setNames(nm = names(parts[[1L]])), function(field) {
      Reduce(`+`, Map(function(part, p) p * part[[field]], parts, open$probability)) / sum(open$probability)
    })
  }, if (conditional) 1 else mass), gap = gap)
}

.r2_check_weights <- function(weights) {
  if (!is.numeric(weights) || !.valid_ids(names(weights)) || any(!is.finite(weights)) || !any(weights != 0)) {
    .r2_stop("Name the weights of a contrast by the coefficients of the design.")
  }
}

# A contrast of the coefficients of one term: its leaf, its scale given the
# variance of the leaf, and the law of its direction
.r2_contrast <- function(budget, weights) {
  .r2_check_weights(weights)
  at <- match(names(weights), budget$ids)
  term <- names(budget$columns)[vapply(budget$columns, function(j) all(at %in% j), NA)]
  if (length(term) != 1L) .r2_unavailable("The coefficients of several terms have no common share.")
  leaf <- which(budget$leaves$term == term & is.na(budget$leaves$block))
  if (budget$leaves$probability[leaf] == 0) .r2_unavailable(term, " is excluded from the model.")
  moment <- budget$basis[[term]]$moment
  w <- numeric(ncol(moment))
  w[match(at, budget$columns[[term]])] <- weights
  k <- length(w)
  if (term %in% budget$smooths) return(list(leaf = leaf, scale = sqrt(sum(w^2) / budget$basis[[term]]$size), shares = list(), dimension = 1L, kernel = "normal"))
  if (budget$kernel == "exact") return(list(leaf = leaf, scale = sqrt(drop(w %*% solve(moment, w))), shares = list(), dimension = k, kernel = "exact"))
  j <- which(w != 0)
  if (length(j) != 1L) .r2_unavailable("A contrast of several coefficients needs the exact term kernel.")
  shape <- budget$by_term[[budget$leaves$unit[leaf]]]
  list(leaf = leaf, scale = abs(w[j]) / sqrt(moment[j, j]), shares = .share_law(shape, shape * (k - 1)), dimension = k, kernel = budget$kernel)
}

# The prior of the summed concentration of the included units. With 'selected'
# leaves this is the sum over the other units given the inclusion of theirs.
.r2_open_shapes <- function(budget, joint, selected = NULL) {
  own <- budget$leaves[selected, ]
  leaves <- budget$leaves[!budget$leaves$empty, ]
  alpha <- stats::setNames(budget$alpha[leaves$unit], leaves$id)
  # A term outside of the budget can have a named concentration and a gate.
  alpha[duplicated(leaves$unit) | leaves$unit %in% own$unit | leaves$probability == 0] <- 0
  always <- sum(alpha[leaves$probability == 1])
  if (is.null(joint)) return(data.frame(value = always, probability = 1))
  alpha[setdiff(joint$terms, names(alpha))] <- 0
  given <- if (length(selected)) intersect(c(own$id[1L], budget$total), joint$gates)
  # The laws are smooth in the sum, so that few of its values suffice.
  bt_gate_sum(joint, alpha, as.character(given), offset = always, nodes = 20L)
}

# Prior draws of the shares of the leaves, zero where a leaf is closed. Under
# redistribution they are relative to the sum of the shares of the draw, and
# the open leaves of a unit divide its whole share: first its open fixed and
# random part, then the open blocks of the random part.
.r2_share_draws <- function(budget, joint, n) {
  leaves <- budget$leaves
  states <- if (is.null(joint)) matrix(rep(leaves$probability > 0, each = n), n) else bt_r2_states(budget, bt_gate_draws(joint, n))
  amount <- matrix(stats::rgamma(n * length(budget$alpha), rep(budget$alpha, each = n)), n)
  unit <- (amount / rowSums(amount))[, match(leaves$unit, budget$units), drop = FALSE]
  share <- unit * states
  for (name in unique(leaves$unit)) {
    fixed <- which(leaves$unit == name & leaves$half == 1L)
    random <- which(leaves$unit == name & leaves$half == 2L)
    closed <- function(i) if (budget$redistribute) rowSums(states[, i, drop = FALSE]) == 0 else 0
    if (length(fixed) && length(random)) {
      split <- bt_rng(budget$laws[[name]], n)
      share[, fixed] <- share[, fixed] * (split + (1 - split) * closed(random))
      share[, random] <- share[, random] * (1 - split + split * closed(fixed))
    }
    if (length(random) > 1L) {
      shape <- budget$weights[leaves$block[random]]
      part <- matrix(stats::rgamma(n * length(random), rep(shape, each = n)), n)
      # The open blocks divide the random part.
      whole <- rowSums(if (budget$redistribute) part * states[, random] else part)
      share[, random] <- share[, random] * part / ifelse(whole > 0, whole, 1)
    }
  }
  share
}

# Whether each configuration of the gates fixes a quantity of the budget. A
# closed quantity is zero. A fixed total also fixes the quantity when the
# included leaves have fixed shares of it, for example when the only included
# term has the whole total. 'shares' are further shares within a leaf, as in
# bt_r2_law().
#' @rdname bt_r2_budget
#' @order 8
bt_r2_atoms <- function(model, budget, events, leaves = seq_len(nrow(budget$leaves)), quantity = "r2", weights = NULL,
                        shares = list()) {
  exact <- TRUE
  if (quantity == "coefficient") {
    # A contrast of several terms is fixed when the part of each term is.
    .r2_check_weights(weights)
    at <- match(names(weights)[weights != 0], budget$ids)
    terms <- names(budget$columns)[vapply(budget$columns, function(j) any(at %in% j), NA)]
    if (anyNA(at)) .r2_stop("Name the weights of a contrast by the coefficients of the design.")
    if (!all(at %in% unlist(budget$columns))) .r2_unavailable("The contrast has coefficients that are not in the budget.")
    if (length(terms) > 1L) {
      parts <- lapply(terms, function(term) {
        bt_r2_atoms(model, budget, events, quantity = "coefficient", weights = stats::setNames(1, budget$ids[budget$columns[[term]][1L]]),
                    shares = shares)
      })
      return(Reduce(`&`, parts))
    }
    leaves <- which(budget$leaves$term == terms & is.na(budget$leaves$block))
    exact <- budget$kernel == "exact" && length(budget$columns[[terms]]) == 1L && !terms %in% budget$smooths
  }
  states <- bt_r2_states(budget, events)
  closed <- rowSums(states[, leaves, drop = FALSE]) == 0
  law <- model$priors[[budget$total]]
  varies <- any(vapply(shares, function(share) share$distribution != "point", NA))
  if (law$distribution != "point" || varies || !exact) return(closed)
  table <- budget$leaves
  # The fraction of a unit's variance in some of its leaves, NA when it varies.
  # Under redistribution this is the fraction of the variance in the open ones.
  fraction <- function(on, own, open) {
    if (!any(on)) return(0)
    if (budget$redistribute) {
      if (all(on == open)) return(1)
      own <- own[open]
      on <- on[open]
    }
    if (all(on)) return(1)
    fixed <- table$half[own] == 1L
    if (!any(fixed)) return(NA)
    split <- budget$laws[[table$unit[own[1L]]]]
    random <- on[!fixed]
    if (split$distribution != "point" || (any(random) && !all(random))) return(NA)
    (if (on[fixed]) split$lower else 0) + (if (all(random)) 1 - split$lower else 0)
  }
  fractions <- function(on, open = on) vapply(budget$units, function(unit) {
    own <- which(table$unit == unit & !table$empty)
    if (length(own)) fraction(on[own], own, open[own]) else 0
  }, 0)
  constant <- function(x) !anyNA(x) && diff(range(x)) <= 1e-12
  key <- apply(states, 1L, function(on) paste(which(on), collapse = " "))
  first <- which(!duplicated(key))
  fixed <- vapply(first, function(i) {
    open <- states[i, ]
    selected <- open & seq_along(open) %in% leaves
    if (budget$redistribute) {
      if (all(selected == open)) return(TRUE)
      return(constant(fractions(selected, open)[fractions(open) > 0]))
    }
    constant(fractions(selected)) && (quantity != "r2" || constant(fractions(open)))
  }, NA)
  closed | fixed[match(key, key[first])]
}

# The prior probability that a model includes any of the leaves
.r2_included <- function(budget, joint, leaves) {
  table <- budget$leaves[leaves, ]
  if (is.null(joint)) return(1)
  if (any(table$probability == 1)) return(if (budget$total %in% joint$gates) joint$reference[[budget$total]] else 1)
  closed <- matrix(NA_real_, 1L, length(joint$gates), dimnames = list(NULL, joint$gates))
  closed[, table$id[table$probability > 0]] <- 0
  1 - bt_gate_probability(joint, closed)
}

# The mixture of a law with the given probability and an atom at zero
.atom_mixture <- function(law, mass) {
  if (mass == 1) return(law)
  function(at) {
    out <- law(at)
    zero <- c(bt_law_probability(prior("point", list(0)), at), list(error = 0))
    Map(function(a, b) mass * a + (1 - mass) * b, out, zero[names(out)])
  }
}
