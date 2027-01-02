# The compiled form of a prior_R2() declaration.
#
# The leaves of a budget are the fixed part of each term, and its random
# slopes (or the random intercepts) in each random-effect block. A closed
# gate removes the variance of its leaf and leaves every other leaf at the
# prior of the full model. When the declaration redistributes, every
# configuration of the gates has the prior of the model with its open leaves
# only: the units with an open leaf divide the whole budget, and the open
# leaves of a unit divide its share. Multiply 'amount' by the leaf state
# for its effective variance in residual units. Only random leaves apply
# the gate directly to the 'variance' node.
#
# One Dirichlet law allocates the budget to units. With the exact kernel, a
# unit is a term with all its leaves, which divide its share. With the normal
# and Laplace kernels every leaf is a unit, and the law has one cell for each
# coefficient and for each SD of random effects (R2D2M2). A term with meandif or
# orthonormal contrasts has one cell and the exact kernel in every budget, so
# that all levels of its factor have the same prior.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Variance assigned to each leaf of a regression
#'
#' Binds `prior_R2()` to the design for `bt_r2_coefficients()`, `bt_r2_sds()` and `bt_r2_draws()`.
#'
#' @section Model and estimand of allocated variance in residual units:
#' Let \eqn{r} be the declared full explained fraction when the total gate is
#' open, zero otherwise. The residual variance is the unit. Independent of
#' the gates and active total, a Dirichlet partition \eqn{\phi} divides the
#' signal among units. Within unit \eqn{u}, let \eqn{h_{\ell|u}} be the fraction
#' assigned to leaf \eqn{\ell}. For open indicators \eqn{g_\ell}, removal keeps
#' the original fractions and redistribution splits the signal among open
#' units, then among their open parts. The target is the effective variance
#' \deqn{v_\ell=g_\ell W\phi_u^* h_{\ell|u}^*,\qquad W/(1+W)=r.}
#' Stars indicate the fractions after the chosen action. The signal
#' variance sums these contributions and excludes cross-products between terms.
#'
#' @section Derivation:
#' 1. Solve for `variance` \eqn{W=r/(1-r)}. `.r2_leaves()` takes fixed
#'    probabilities from `terms` and random probabilities from the declaration.
#'    A point split at zero or one excludes the empty half. A concentration
#'    without a term represents an always closed unit. Unused exact units
#'    can be pooled by adding concentrations.
#' 2. With the exact kernel give each term one Dirichlet cell. For fixed
#'    and random halves draw independent `fixedShare` \eqn{\lambda_u} from
#'    `share` (one or zero for a sole fixed or random half). Allocate
#'    \eqn{\lambda_u} to the fixed leaf and \eqn{(1-\lambda_u)B_{ub}} to block
#'    \eqn{b}, where \eqn{B_u} is an independent Dirichlet over that term's
#'    blocks with `block_weights`. Only a uniform partition across several
#'    blocks records `weight_ids` for `.sampler_components()`. Its successive
#'    ratios have first shape one and second shape the number of blocks left.
#'    A paired spline instead splits one
#'    cell uniformly between linear and smooth leaves.
#' 3. Normal and Laplace kernels give each ordinary fixed coefficient and
#'    each distinct random SD its own concentration, following the
#'    variance decomposition of Aguilar and Buerkner (2023, Eq. 11).
#'    A smooth has one cell, and so has a term with meandif or orthonormal
#'    contrasts, whose coefficients have the exact kernel (`kernels`). Sum the
#'    concentrations of a leaf for `alpha`.
#'    `fractions` retains fixed cells. Random SD cells are aggregated
#'    and divided later by `bt_r2_sds()` using Dirichlet neutrality.
#' 4. Under removal the stars do nothing. Under redistribution let \eqn{A_u}
#'    indicate any open leaf. For an open unit, divide `parts` by
#'    `retained` \eqn{=\sum_u A_u\phi_u}. If \eqn{F,H} indicate open fixed
#'    and random halves, their respective fractions when active are
#'    \deqn{\lambda_u+(1-\lambda_u)(1-H),\qquad 1-\lambda_u+\lambda_u(1-F).}
#'    For open random blocks divide \eqn{B_{ub}} by the sum over open blocks
#'    (`use`). Normalized Gamma amounts retain exactly the shapes of the
#'    open children. Empty sets add one to their denominator and contribute zero.
#' 5. `amount` is the expression used when open. Random `variance` nodes
#'    explicitly multiply by `open`. Fixed leaves use zero coordinates when
#'    closed and retain the amount node in the table. `bt_r2_draws()`
#'    applies all gates to the amounts to obtain \eqn{v_\ell}.
#'
#' @section What must not change:
#' Renormalize at each level separately. A surviving half inherits the
#' whole unit under redistribution. Do not assign each spline half a
#' separate term concentration under the exact law. A factor with exchangeable
#' contrasts has one share for every kernel, never one for each contrast.
#'
#' @section Decisions:
#' `2026-12-31-factor-share-of-r2-priors`
#'
#' @section Checks:
#' * `tests/testthat/test-r2-budget.R`
#' * `tests/testthat/test-r2-sampler.R`
#' * `tests/testthat/test-maths-allocation.R`
#'
#' @param program,r2,design Destination, budget declaration and predictor design.
#' @param terms,blocks Fixed inclusion probabilities and random leaves with SD counts.
#' @param weights Observation weights for the predictor metric.
#' @param prefix,before Predictor name and preceding coefficient count.
#' @param smooths Terms with a common Gaussian scale.
#' @return The compiled units, leaf expressions, gate identities, prior factors and design maps.
#' @name bt_r2_budget
#' @noRd
NULL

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
#'   `smooth(s(x))`. Their share is that of the SD, as for random effects, also in an
#'   interaction with a factor.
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
#'   `bt_r2_sampler()` a number that multiplies the coefficients. For
#'   `bt_r2_law()` a positive number that multiplies an SD or a coefficient. It does
#'   not change an R-squared.
#' @param model the [bt_regression()] model with the coordinates of the
#'   budget.
#' @param rows for every leaf, the rows of the matrix of loadings of its block
#'   that its SD scales. By default, all rows, which is an error for several terms that
#'   share a block.
#' @param values the quantities of the program in every draw, from
#'   [bt_program_values()].
#' @param events logical matrix with the draws of the gates.
#' @param leaves rows of `budget$leaves`: one leaf, all leaves or some of the random
#'   leaves of one term, or the whole budget.
#' @param quantity `"r2"` for the realized R-squared of the leaves,
#'   `"sd"` for the SD of one leaf or the combined SD of random leaves, or
#'   `"coefficient"` for the contrast in `weights`.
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
#' named by the labels of their leaves, for example `"sd(x | g)"`. A term with
#' meandif or orthonormal contrasts has one cell instead, and its coefficients explain exactly
#' the share of the term, as with the exact kernel. With the exact
#' kernel, a term and its random slopes have one concentration with the name of the term,
#' and several SDs of one leaf divide its variance uniformly on the simplex.
#' The random blocks of a term divide its random part according to a
#' Dirichlet law with concentrations `r2$weights` (one per block by
#' default). These concentrations apply only to blocks containing the term.
#'
#' The variance of a term with meandif or orthonormal contrasts counts every level of
#' the factor equally, as in a balanced design. The prior of the levels therefore depends on their
#' number, but not on the number of rows of each level. All other predictors have
#' their variance in the data. The same holds for the cells of interactions.
#'
#' The two parts of a spline `s(x)`, `linear(s(x))` and `smooth(s(x))`, count as
#' one term `s(x)` of the Dirichlet law with the exact kernel. They divide its share uniformly and
#' keep their own gates. Its concentration is named `"s(x)"`.
#'
#' The coefficients of a term in `smooths` are normal with one SD under every kernel. The
#' share of the term is the expected variance of its contribution given this SD: the squared SD
#' times the sum of the variances of its columns, which is `budget$basis[[term]]$size`. In an
#' interaction of a smooth with a factor that has meandif or orthonormal contrasts, all levels have
#' the same prior, and the share is this expected variance with every level counted equally.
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
  if (identical(r2$gate_action, "absorb")) {
    .r2_stop("With gate_action = 'absorb' the residual takes the share of excluded terms, which needs a prior of the total variance. Use 'remove' or 'redistribute'.")
  }
  redistribute <- identical(r2$gate_action, "redistribute") && any(leaves$probability < 1)
  columns <- lapply(stats::setNames(nm = names(terms)), function(unit) which(design$terms == unit))
  coordinates <- lapply(columns, function(j) if (length(j)) paste0("coefficient", before + j))
  # A factor whose levels are exchangeable has one share, which its coefficients explain exactly.
  kernels <- vapply(stats::setNames(nm = names(terms)), function(term) {
    if (term %in% smooths) "smooth" else if (length(.r2_exchangeable(design, term))) "exact" else r2$kernel
  }, "")

  # The sum over the cells of a unit has the concentration of all of them.
  # Those of several SDs of one leaf join here, and the caller divides them.
  by_term <- stats::setNames(if (named) r2$concentration[units] else rep(r2$concentration, length(units)), units)
  cells <- stats::setNames(rep(1L, length(units)), units)
  alpha <- by_term
  if (!exact) {
    cells[names(terms)] <- ifelse(names(terms) %in% smooths | kernels == "exact", 1L, lengths(columns))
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
  weight_ids <- list()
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
    stem <- named_by(paste0("weight", j, "x"))
    within <- program$partition(keys, unname(block_weights[keys]), stem)
    if (length(keys) > 1L && all(block_weights[keys] == 1)) {
      weight_ids[[unit]] <- paste0(stem, seq_len(length(keys) - 1L))
    }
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
    .r2_basis(design, term, weights, kernels[[term]])
  })
  structure(list(declaration = r2, total = total, units = units, by_term = by_term, alpha = stats::setNames(alpha, units),
                 leaves = leaves, shares = shares, splits = splits, weight_ids = weight_ids, laws = laws, amounts = if (amounts) named_by(paste0("amount", seq_along(owner))), owner = owner,
                 parts = if (length(owner) > 1L) named_by(paste0("amount", seq_len(length(owner) - !amounts))) else character(),
                 variance = variance, fractions = fractions, weights = block_weights, redistribute = redistribute, kernel = r2$kernel, kernels = kernels, columns = columns,
                 coordinates = coordinates, ids = design$ids, basis = basis, smooths = smooths, absent = absent, prefix = prefix),
            class = "bt_r2_budget")
}

# The units of both parts of the splines in a budget, named by these terms
# See bt_r2_budget() for the model and derivation.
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

# See bt_r2_budget() for the model and derivation.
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

# See bt_r2_budget() for the model and derivation.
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

# The variance matrix of columns over the rows of a design
# See .r2_basis() for the model and derivation.
.r2_moment <- function(X, weights = NULL) {
  w <- if (is.null(weights)) rep(1, nrow(X)) else weights
  w <- w / sum(w)
  crossprod(sweep(X, 2L, drop(crossprod(w, X)), "-") * sqrt(w))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Variance explained by the terms of a design
#'
#' @section Model and estimand of the explained variance:
#' Sample a row of the design with probabilities \eqn{\pi_i} proportional to the
#' weights, equal without them. For a draw of the coefficients return
#' \deqn{\mathrm{Var}_\pi(x_i^\top\beta)=\beta^\top M\beta,\qquad \mathrm{Var}_\pi(x_{ij}^\top\beta_j)=\beta_j^\top M_{jj}\beta_j}
#' for all terms together (`total`) and for each term \eqn{j} on its own (`terms`).
#' These are variances in the rows of the data, also for factors.
#'
#' @section Derivation:
#' `.r2_moment()` is the variance matrix \eqn{M} of the columns.
#' \eqn{M_{jj}} is its block of term \eqn{j}. An intercept has no variance.
#'
#' @section What must not change:
#' The total contains the covariances between the terms. The variances of single
#' terms therefore do not add up to it.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param design A `bt_design()`.
#' @param coefficients Named draws of its coefficients.
#' @param weights Weights of the rows.
#' @return A vector `total` and a matrix `terms` with one row for each draw.
#' @noRd
bt_explained_variance <- function(design, coefficients, weights = NULL) {
  .design_check(design)
  if (!is.matrix(coefficients) || !is.numeric(coefficients) || !all(design$ids %in% colnames(coefficients))) {
    .r2_stop("Supply draws of the coefficients with one named column for each column of the design.")
  }
  ids <- design$ids[design$terms != "intercept"]
  terms <- design$terms[design$terms != "intercept"]
  moment <- .r2_moment(design$matrix[, ids, drop = FALSE], .r2_weights(weights, nrow(design$matrix)))
  variance <- function(j) {
    x <- coefficients[, ids[j], drop = FALSE]
    pmax(0, rowSums((x %*% moment[j, j, drop = FALSE]) * x))
  }
  own <- unique(terms)
  each <- matrix(vapply(own, function(term) variance(which(terms == term)), numeric(nrow(coefficients))),
                 nrow(coefficients), dimnames = list(NULL, own))
  list(total = variance(seq_along(ids)), terms = each)
}

# The factors of a term whose levels have exchangeable effects
.r2_exchangeable <- function(design, term) {
  rule <- design$term_contrast[[term]]
  names(rule)[rule %in% c("meandif", "orthonormal")]
}

# The variance matrix of a term's columns, and for the exact kernel the map
# of its standardized directions to the coefficients
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Metric of a fixed term
#'
#' Supplies the scale and direction map for `bt_r2_coefficients()` and `bt_total_budget()`.
#'
#' @section Model and estimand of the variance of a term:
#' Sample one training row with probabilities \eqn{\pi_i=w_i/\sum_j w_j},
#' uniform if unweighted. For its predictor \eqn{x_i^\top\beta} the target
#' is \eqn{\mathrm{Var}(x_i^\top\beta)=\beta^\top M\beta}. If the term has factors
#' with meandif or orthonormal contrasts, replace their levels by independent
#' uniform draws from all declared levels, as in a balanced design. All other predictors
#' keep the values of the sampled row.
#'
#' @section Derivation:
#' 1. Without such a factor subtract \eqn{\bar x=\sum_i\pi_i x_i}. The
#'    cross-product of rows \eqn{\sqrt{\pi_i}(x_i-\bar x)^\top} is `moment`
#'    \eqn{M=\sum_i\pi_i(x_i-\bar x)(x_i-\bar x)^\top}.
#' 2. With them a column is \eqn{x_{i,ac}=r_{ia}C_{\ell_ic}}, where \eqn{C} has
#'    one row for each cell \eqn{\ell} of the levels of these factors and \eqn{r_{ia}}
#'    is the product of all other predictors. Both contrasts satisfy, for \eqn{k} levels,
#'    \deqn{\sum_\ell C_{\ell c}=0,\qquad C^\top C=\kappa I_{k-1},\qquad \sum_cC_{\ell c}^2=\kappa\frac{k-1}{k},}
#'    with \eqn{\kappa=1} for orthonormal and \eqn{\kappa=k/(k-1)} for meandif contrasts, and
#'    products over several factors keep the three properties: with \eqn{m} cells and
#'    \eqn{d} columns, \eqn{C^\top C=\kappa I_d} and \eqn{\sum_cC_{\ell c}^2=\kappa d/m}. For
#'    uniform \eqn{\ell} the mean is zero and
#'    \deqn{M_{(a,c),(b,c')}=\mathrm E_\pi[r_ar_b]\,\frac{\kappa}{m}I_{cc'}=I_{cc'}\frac1d\sum_{c''}\mathrm E_\pi[x_{ac''}x_{bc''}].}
#'    The last form needs only the columns of the data. It does not depend on
#'    the number of rows of each level, because \eqn{\sum_cC_{\ell c}^2} is the same for all levels.
#'    Add the saved column `shift` first, because the products define these moments.
#' 3. With \eqn{M=R^\top R} and upper triangular \eqn{R}, `map` \eqn{=R^{-1}}
#'    sends a unit vector to a coefficient of unit variance.
#'    For independent centered coefficients with common variance \eqn{s^2},
#'    the expected quadratic form is \eqn{s^2\mathrm{tr}(M)}, hence `size`.
#' 4. For one such factor \eqn{M=\kappa I/k}. The effects \eqn{C\beta} of the levels then have
#'    a uniform direction among all vectors with sum zero and the mean square of the
#'    share, so that the levels are exchangeable.
#'
#' @section What must not change:
#' Use the empirical probability denominator. Every column needs a positive
#' variance in this metric, and the exact map requires full rank. Preserve off-diagonal entries. The prior of the levels of a factor with these
#' contrasts depends on their number and never on the number of rows of each level.
#'
#' @section Decisions:
#' `2026-12-31-factor-share-of-r2-priors`
#'
#' @section Checks:
#' * `tests/testthat/test-r2-budget.R`
#' * `tests/testthat/test-maths-allocation.R`
#'
#' @param design,term Design and label of the term.
#' @param weights,kernel Observation weights and coefficient construction.
#' @return The moment matrix with an inverse triangular map or smooth size where needed.
#' @noRd
.r2_basis <- function(design, term, weights, kernel) {
  .stop_ordered_centered(design, term)
  j <- which(design$terms == term)
  X <- design$matrix[, j, drop = FALSE]
  moment <- .r2_moment(X, weights)
  varies <- diag(moment) > 0 & !apply(X, 2L, function(x) all(x == x[1L]))
  factors <- .r2_exchangeable(design, term)
  if (any(!is.finite(moment)) || !(if (length(factors)) any(varies) else all(varies))) {
    .r2_stop("The variance budget needs varying predictors for ", term, ".",
             if (length(design$term_contrast[[term]])) " If a level or a combination of levels has no rows, use meandif or orthonormal contrasts.")
  }
  if (length(factors)) {
    moment[] <- .r2_balanced_moment(design, j, factors, weights)
    # A level of another factor without rows, or a predictor without values other than zero in it
    if (!all(diag(moment) > 0)) {
      .r2_stop("The variance budget needs varying predictors for ", term, " at every level of its other factors. Drop the levels without such rows.")
    }
  }
  # The expected variance of a normal sample of coefficients is the squared SD
  # times this 'size'.
  if (kernel == "smooth") return(list(moment = moment, size = sum(diag(moment))))
  if (kernel != "exact") return(list(moment = moment))
  size <- sqrt(diag(moment))
  if (qr(sweep(moment, 2L, size, "/") / size, tol = 1e-12)$rank < ncol(X)) {
    .r2_stop("The columns of ", term, " and the intercept are linearly dependent, so that they have no variance of their own. Use other contrasts or state a prior of this term.")
  }
  list(moment = moment, map = solve(chol(moment)))
}

# The variance matrix of the columns 'j' with equal weights of all levels of 'factors'
# See .r2_basis() for the model and derivation.
.r2_balanced_moment <- function(design, j, factors, weights) {
  X <- design$matrix[, j, drop = FALSE]
  if (!is.null(design$shift)) X <- sweep(X, 2L, design$shift[j], "+")
  w <- if (is.null(weights)) rep(1, nrow(X)) else weights
  raw <- crossprod(X * sqrt(w / sum(w)))
  key <- function(axes) {
    at <- apply(design$columns[j, axes, drop = FALSE], 1L, paste, collapse = ":")
    match(at, unique(at))
  }
  contrast <- key(factors)
  other <- key(setdiff(colnames(design$columns), factors))
  # One row for each contrast and one column for each product of the other predictors
  at <- matrix(order(other, contrast), max(contrast))
  mean <- Reduce(`+`, lapply(seq_len(nrow(at)), function(i) raw[at[i, ], at[i, ], drop = FALSE])) / nrow(at)
  out <- 0 * raw
  for (i in seq_len(nrow(at))) out[at[i, ], at[i, ]] <- mean
  out
}

# Whether all coordinates of a term are zero, as an expression. JAGS compares
# numbers with an absolute tolerance of about 4e-15, which ordinary draws of a
# coordinate and small shares of a total can reach.
# See bt_r2_coefficients() for the model and derivation.
.r2_zero <- function(coordinates) sprintf("equals(1e150 * (%s), 0)", paste0("abs(", coordinates, ")", collapse = " + "))

# The coordinates of one term of a budget. Returns the coefficients of its
# design columns, in units of 'scale', a number or the name of a node.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Coefficients for a fixed leaf
#'
#' Writes coefficient expressions and supplies the maps used by `bt_r2_sampler()`.
#'
#' @section Model and estimand of a term's contribution:
#' Given open variance \eqn{v}, residual scale \eqn{\sigma} and training metric
#' \eqn{M} from `.r2_basis()`, the exact law is uniform in direction in
#' standardized coordinates with \eqn{\beta^\top M\beta=\sigma^2v}.
#' Normal, Laplace and smooth laws target that equality in expectation
#' given the allocation. A closed term contributes zero.
#'
#' @section Derivation:
#' 1. For the exact kernel, independent standard normal coordinates `z`
#'    have rotation-invariant joint density. Thus \eqn{u=z/\|z\|} is uniform
#'    on the sphere, a fair sign for one column. With \eqn{M=R^\top R} use
#'    \deqn{\beta=\sigma\sqrt v R^{-1}u.}
#'    Substitution cancels both triangular factors. `norm` adds one
#'    inside the root for the zero vector via `.r2_zero()`, leaving
#'    the zero numerator and avoiding division by zero.
#'    A term with meandif or orthonormal contrasts has this law for every kernel,
#'    unless it is a smooth.
#' 2. For ordinary kernel cells set \eqn{v_j} to the adjusted budget variance
#'    times cell `fractions`. Use \eqn{\beta_j=\sigma z_j\sqrt{v_j/M_{jj}}},
#'    with independent standard normals or unit-variance Laplace draws
#'    of density \eqn{e^{-\sqrt{2}|z|}/\sqrt{2}}. Cross terms average to zero
#'    and \eqn{\sum v_j=v}.
#' 3. A smooth uses independent normals times
#'    \eqn{\sigma\sqrt{v/\mathrm{tr}(M)}}, also in an interaction with a factor. With
#'    exchangeable contrasts the curves of all levels then have the same law, because
#'    \eqn{CC^\top} has equal diagonal and equal off-diagonal entries. `bt_r2_sampler()` records the
#'    corresponding coefficient maps, gates, active halves and random
#'    loading rows per partition cell for joint updates. It returns
#'    `NULL` unless the total and each explicit split are ungated,
#'    untruncated Beta coordinates with a logit node or matching site.
#'    Nonempty random leaves sharing a block require explicit rows.
#'
#' @section What must not change:
#' Normalize the direction only for ordinary exact terms and for factors with
#' exchangeable contrasts. A Gaussian
#' smooth shares one scale. The priors are on the input coordinates.
#'
#' @section Decisions:
#' `2026-12-31-factor-share-of-r2-priors`
#'
#' @section Checks:
#' * `tests/testthat/test-r2-budget.R`
#' * `tests/testthat/test-r2-sampler.R`
#' * `tests/testthat/test-maths-allocation.R`
#'
#' @param program,budget Destination and compiled budget.
#' @param term,scale Fixed term and residual SD or its node.
#' @return Coefficient node names in design order.
#' @name bt_r2_coefficients
#' @noRd
NULL

#' @rdname bt_r2_budget
#' @order 2
bt_r2_coefficients <- function(program, budget, term, scale = 1) {
  j <- budget$columns[[term]]
  leaf <- which(budget$leaves$term == term & is.na(budget$leaves$block))
  if (!length(leaf)) .r2_stop("The budget has no fixed part of ", term, ".")
  probability <- budget$leaves$probability[leaf]
  kernel <- budget$kernels[[term]]
  # The budget has its own contrasts, so that its conditional laws are not term priors.
  law <- if (kernel == "laplace") prior("laplace", list(0, 1 / sqrt(2))) else prior("normal", list(0, 1))
  program$primitive(budget$leaves$id[leaf], structure(law, conditional = TRUE), probability)
  amount <- budget$leaves$amount[leaf]
  # The joint sampler of a budget needs an effect of each of its coordinates
  # on the likelihood in the graph, also when their terms are excluded.
  if (probability == 0) return(rep(program$define(paste("0 *", amount)), length(j)))
  z <- budget$coordinates[[term]]
  scale <- .program_scalar(scale)
  basis <- budget$basis[[term]]
  if (kernel == "smooth") {
    sd <- program$define(sprintf("%s * sqrt(%s / %.17g)", scale, amount, basis$size))
    return(vapply(z, function(at) program$define(paste(sd, "*", at)), "", USE.NAMES = FALSE))
  }
  if (kernel == "exact") {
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Random slope scales from an assigned variance
#'
#' Binds random leaves of `bt_r2_budget()` to coefficient columns.
#'
#' @section Model and estimand of random SDs sharing a leaf:
#' Given leaf variance \eqn{v} in residual units and scale \eqn{\sigma}, split
#' \eqn{v} over \eqn{k} distinct SDs using \eqn{P\sim\mathrm{Dirichlet}(a,\ldots,a)}.
#' With column mean squares \eqn{m_j} and SD labels \eqn{o(j)}, require
#' \deqn{\sum_{j:o(j)=h}m_j s_h^2=\sigma^2 vP_h.}
#' This allocates the diagonal contributions. Correlations can add cross terms.
#'
#' @section Derivation:
#' 1. Group `moments` by `owner` into \eqn{M_h=\sum_{o(j)=h}m_j}.
#'    Use `each` \eqn{a=1} for exact allocation or the declared per-SD
#'    concentration for the other kernels. One SD gets the whole leaf.
#' 2. Solve for `relative` \eqn{s_h/\sigma=\sqrt{vP_h/M_h}} and replicate
#'    by label. The extra marginal `shares` law for \eqn{k>1} is
#'    \eqn{\mathrm{Beta}(a,(k-1)a)} by summing the other Gamma amounts.
#'
#' @section What must not change:
#' Random columns use mean squares, including any intercept. Columns with
#' a common SD also share one draw of its allocation. Only their sum has to be positive:
#' a contrast of a level without rows can be zero in the data.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-r2-budget.R`
#' * `tests/testthat/test-maths-allocation.R`
#'
#' @param program,budget Destination and compiled budget.
#' @param term,block Random term and block.
#' @param moments,owner Mean squares and SD labels by column.
#' @param scale,stem Residual SD or its node and optional name prefix.
#' @return Node names, relative scales and factors for the marginal law.
#' @name bt_r2_sds
#' @noRd
NULL

#' @rdname bt_r2_budget
#' @order 3
bt_r2_sds <- function(program, budget, term, block, moments, owner = rep("sd", length(moments)), scale = 1, stem = NULL) {
  leaf <- which(budget$leaves$term == term & budget$leaves$block %in% block)
  if (length(leaf) != 1L) .r2_stop("The budget has no random effects of ", term, " in ", block, ".")
  if (!is.numeric(moments) || !length(moments) || !all(is.finite(moments) & moments >= 0) || length(owner) != length(moments) || anyNA(owner)) {
    .r2_stop("Supply the mean square and the SD of every column.")
  }
  if (any(rowsum(moments, owner) <= 0)) {
    .r2_stop("An SD of ", term, " in ", block, " has only columns of zeros. Remove a predictor that is zero in every row. If a level or a ",
             "combination of levels has no rows, use meandif or orthonormal contrasts, which have one SD.")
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint inclusion of budget leaves
#'
#' Combines the term indicators of `bt_r2_budget()` for `bt_gate_prior()`.
#'
#' @section Model and estimand of the model prior of one predictor:
#' Let \eqn{T} be an optional total switch and \eqn{Z} the leaf switches. A
#' single Beta inclusion law shares its rate, whereas separate laws give
#' individual probabilities. With a total and no compulsory leaf, require
#' at least one active leaf among the term gates when present. Conditional
#' on an open total, the prior weight of a pattern is proportional to
#' \deqn{m(Z)\exp[h(Z)]\det(Q(Z)^\top Q(Z))^\delta,}
#' where \eqn{m} is the admissible base mass, \eqn{h} the additional log weight,
#' \eqn{\delta} the dilution power and \eqn{Q} the groups of `bt_gate_dilution()`.
#'
#' @section Derivation:
#' 1. Match leaf and total IDs to `gates`. An explicit `rate` replaces
#'    the shared rate and can include eligible outside gates.
#' 2. For dilution count each design term once by taking the union of
#'    its fixed and random switches. Project out `base` terms of every
#'    model. Compulsory terms under a total are `always` on its open
#'    branch. Multiply rows by \eqn{\sqrt{w_i/\sum w}}, subtracting an origin
#'    first when the intercept will be projected out.
#' 3. Add log weights and normalize through `bt_gate_prior()`. Its closed
#'    branch omits the weights so the marginal total probability stays fixed.
#'
#' @section What must not change:
#' Exclude terms without regression columns from the determinant. Keep
#' the declared total probability separate from the conditional term law.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-gate-prior.R`
#' * `tests/testthat/test-r2-budget.R`
#'
#' @param model,budget Model and its compiled budget.
#' @param weights,weight Observation weights and extra log weights of patterns.
#' @param gates,rate Formula switches and optional common rate.
#' @return A joint law or NULL when there are no relevant switches.
#' @name bt_r2_gate_prior
#' @noRd
NULL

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
    absent <- names(included)[included == 0]
    open <- c(names(own), always)
    dilute <- function(terms, always) .dilution_weight(design, weights, r2$dilution, terms, always, absent, open)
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

# The log weight of the configurations of 'terms' from the correlations of their
# columns. The terms in 'always' are open in every configuration and count,
# and those in 'absent' are not part of the regression. The others besides 'open'
# are its base.
.dilution_weight <- function(design, weights, power, terms, always = character(), absent = character(), open = c(terms, always)) {
  base <- setdiff(unique(design$terms), c(open, absent))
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
  bt_gate_dilution(X, design$terms, design$sources, terms, power, if (is.null(always)) character() else always, base)
}

# The 'budget' argument of bt_gaussian_sampler(), or NULL when the joint
# sampler does not cover this budget. 'rows' lists for every random leaf the
# rows of its block's covariance factor that its SD scales, all rows by
# default, and 'scale' is the numerical scale of the coefficients.
# See bt_r2_coefficients() for the model and derivation.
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
      kernel <- budget$kernels[[term]]
      if (kernel == "smooth") {
        out$map <- diag(scale / sqrt(budget$basis[[term]]$size), length(out$columns))
      } else if (kernel != "exact") {
        # Every coefficient has a part of its own.
        i <- part - match(unit, budget$owner) + 1L
        out$columns <- out$columns[i]
        out$map <- matrix(scale / sqrt(budget$basis[[term]]$moment[i, i]))
      }
      if (kernel != "exact") out$kernel <- TRUE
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
# See bt_r2_draws() for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Realized explained fractions by draw
#'
#' Reports the total, fixed contribution and within-term divisions of `bt_r2_budget()`.
#'
#' @section Model and estimand of realized R-squared:
#' For a draw of the switches and allocations, let \eqn{v_\ell} be effective
#' leaf variances in residual units and \eqn{V=\sum_\ell v_\ell}.
#' The contribution of a set \eqn{A} to realized explained variance is
#' \deqn{R_A^2=\frac{\sum_{\ell\in A}v_\ell}{1+V}.}
#' This uses the budget's assigned variance even if the fitted design
#' has correlated terms.
#'
#' @section Derivation:
#' 1. `bt_r2_states()` combines constant inclusions, sampled `events`
#'    and any total event. Multiply `amount` by these states. With
#'    removal of fraction \eqn{1-S}, `explained` is \eqn{Sr/(1-r)} and the
#'    total is \eqn{Sr/(1-r+rS)}. With redistribution a nonempty model
#'    retains all of \eqn{r}.
#' 2. Sum all leaves for `total` and leaves without a block for `fixed`.
#'    Divide term sums by \eqn{V} for `shares` (zero at \eqn{V=0}). A term
#'    is included if any of its leaves is open.
#' 3. Divide a term's fixed variance by its total for `fixed_share`
#'    and each random block by the term's random sum for `weights`.
#'    These within-term ratios are missing at a zero denominator.
#'
#' @section What must not change:
#' Use the same denominator for all contributions to the realized total.
#' Inclusion follows events even when a numerical value happens to be zero.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-r2-budget.R`
#' * `tests/testthat/test-maths-allocation.R`
#'
#' @param budget,values,events Compiled plan, evaluated quantities and aligned switch rows.
#' @return Realized totals, leaf variances, term shares, indicators and within-term ratios.
#' @name bt_r2_draws
#' @noRd
NULL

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
# See bt_r2_law() for the model and derivation.
.share_law <- function(shape, rest) if (rest > 0) list(prior("beta", list(shape, rest)))

# The law of one minus a share
# See bt_r2_law() for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior mixture over the open parts of a budget
#'
#' Builds a threshold function from `bt_r2_probability()` or `bt_r2_average()`.
#'
#' @section Model and estimand of a marginal budget law:
#' Under the joint gate and allocation prior of `bt_r2_budget()`, select
#' the whole budget, a leaf, a term or some of its random blocks. The target \eqn{X} is
#' its realized explained fraction, the SD of one leaf or the combined SD of the
#' selected blocks (the root of the sum of their variances), or a contrast of one
#' fixed term in residual units. Let \eqn{A} mean that any selected leaf is
#' included. For \eqn{P(A)>0} the target is the law given \eqn{A} if
#' `conditional`, otherwise
#' \deqn{\mathcal L(X)=(1-P(A))\delta_0+P(A)\mathcal L(X\mid A).}
#' If \eqn{P(A)=0} only the marginal exists, a point at zero.
#' Extra independent shares multiply the selected variance or fraction.
#'
#' @section Derivation:
#' 1. For a contrast \eqn{w}, `.r2_contrast()` uses spherical symmetry in
#'    `bt_r2_coefficients()`. Its exact scale is
#'    \eqn{\|R^{-\top}w\|=\sqrt{w^\top M^{-1}w}} for \eqn{M=R^\top R}.
#'    A smooth uses \eqn{\|w\|/\sqrt{\mathrm{tr}(M)}}. A single kernel
#'    coefficient uses \eqn{|w_j|/\sqrt{M_{jj}}} and its within-term cell
#'    fraction. Multiply by the supplied `scale`.
#' 2. Summing Gamma shapes gives `.share_law()` for a group of shape
#'    \eqn{a} versus remaining shape \eqn{b}, a \eqn{\mathrm{Beta}(a,b)} or one
#'    if \eqn{b=0}. `.complement_law()` reflects a fixed share \eqn{L} into
#'    \eqn{1-L} with unit absolute Jacobian, reversed bounds, swapped Beta
#'    shapes or reflected normal mean. Keep the corresponding block
#'    fraction for a single random leaf. For several random leaves of a unit
#'    use the share of the selected blocks in its random part, one if all are selected.
#' 3. For whole units switching together let \eqn{C} be total concentration,
#'    \eqn{a} the selected concentration and \eqn{b} the other open concentration.
#'    Conditional on the open set, independent Gamma sums give
#'    \deqn{B\sim\mathrm{Beta}(a,b),\qquad S\sim\mathrm{Beta}(a+b,C-a-b),\qquad B\perp S.}
#'    Here \eqn{B} is the selected share within open units and \eqn{S} their
#'    original fraction. For the whole budget use \eqn{B=1} and the full
#'    open shape for \eqn{a+b}. `.r2_open_shapes()` uses `bt_gate_sum()`
#'    with up to 20 interior nodes to mix over other open shapes.
#' 4. Under removal, realized fractions use \eqn{B Sr/(1-r+rS)} times
#'    any within-unit factors. SDs and coefficients use the full allocation
#'    law, counting all other units in \eqn{b}, since closing a neighbor
#'    leaves their scale unchanged. Under redistribution set \eqn{S=1},
#'    using open shapes. For a selection covering all potentially open
#'    leaves without extra shares, the redistributed fraction is the total
#'    given inclusion. Several of the random blocks of a term have the sum of
#'    their Dirichlet weights: with weights \eqn{w}, their fraction is
#'    \eqn{\mathrm{Beta}(\sum_{A}w,\sum_{A^c}w)}.
#' 5. For dependent shares, and for the fixed part of a term with some of its
#'    random blocks, `.r2_share_draws()` samples gates and normalized
#'    Gamma amounts, then splits halves and blocks with the declared
#'    action. For removal keep the paired selected and retained fractions
#'    for realized values. For redistribution divide by the retained sum.
#'    The gates of the draws select those with an included leaf. The SD
#'    of several leaves with gates needs these draws under removal, too, since
#'    their sum depends on which of them are open. A multidimensional exact
#'    contrast includes a squared direction share. Reflect its SD law
#'    with equal signs, halving the positive tail and off-zero density.
#' 6. `.r2_included()` takes one minus the joint probability of all
#'    selected gates closed, accounting for compulsory leaves and the
#'    total. `.atom_mixture()` gives the closed point mass \eqn{1-P(A)}
#'    or omits it under conditioning. Joint restrictions can make
#'    \eqn{A} impossible without preventing a conditional result or a
#'    marginal density of \eqn{0\cdot\infty} (`NaN`). `gap` flags a possible
#'    gap for a one-dimensional exact direction with positive lower total
#'    when no permanently competing share ensures access to zero.
#'
#' @section What must not change:
#' Weight states by their joint prior. Form the realized ratio within each
#' state. Keep any atoms of the open law in addition to the closure mass.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-r2-budget.R`
#' * `tests/testthat/test-r2-law.R`
#' * `tests/testthat/test-maths-allocation.R`
#'
#' @param model,budget Bound prior laws and compiled budget.
#' @param leaves,quantity,conditional Selected rows, target and inclusion conditioning.
#' @param weights,scale Contrast weights and scale multiplier.
#' @param shares,draws Extra independent fractions and number of draws for dependent shares.
#' @return A function giving density, strict tails and point mass at thresholds.
#' @name bt_r2_law
#' @noRd
NULL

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
  if (whole && quantity == "r2" && budget$redistribute && !length(shares)) {
    # The included leaves divide the whole, whatever their shares are.
    return(.atom_mixture(function(at) bt_law_probability(law, at), if (conditional) 1 else .r2_included(budget, joint, leaves)))
  }
  whole <- whole && length(unit) > 1L
  # Excluded leaves of a term add nothing.
  if (length(unit) == 1L) leaves <- leaves[table$probability[leaves] > 0]
  varies <- realized || budget$redistribute
  # Leaves of one unit that are not all included together have separate gates.
  own <- split(table$probability[!table$empty], table$unit[!table$empty])
  partial <- varies && (any(vapply(own, function(q) length(q) > 1L && !(all(q == 1) || all(q == 0)), NA)) ||
                          (several && any(table$probability[!table$empty] < 1))) ||
    (!varies && length(leaves) > 1L && any(table$probability[leaves] < 1))
  # The fixed part of a term and some of its random blocks have no closed form.
  random <- which(table$unit %in% unit & !table$empty & !is.na(table$block))
  partial <- partial || (!whole && length(unit) == 1L && !all(random %in% leaves) && any(random %in% leaves) && !all(leaves %in% random))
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
    keep <- rowSums(attr(share, "open")[, leaves, drop = FALSE]) > 0
    retained <- rowSums(share)
    within <- c(shares, if (dimension > 1L && kernel == "exact") .share_law(1/2, (dimension - 1)/2))
    share <- rowSums(share[, leaves, drop = FALSE]) * Reduce(`*`, lapply(within, bt_rng, n = draws), 1)
    if (budget$redistribute) share <- share / ifelse(retained > 0, retained, 1)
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
  # Several leaves of a unit are all of them, or some or all of its random blocks.
  if (!whole && length(leaves) < sum(table$unit %in% unit & !table$empty)) {
    own <- budget$shares[[leaves[1L]]]
    if (length(leaves) > 1L) {
      own <- own[seq_len(unit %in% names(budget$splits))]
      rest <- setdiff(random, leaves)
      if (length(rest)) own <- c(own, .share_law(sum(budget$weights[table$block[leaves]]), sum(budget$weights[table$block[rest]])))
    }
    shares <- c(own, shares)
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
# See bt_r2_law() for the model and derivation.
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
  kernel <- budget$kernels[[term]]
  if (kernel == "smooth") return(list(leaf = leaf, scale = sqrt(sum(w^2) / budget$basis[[term]]$size), shares = list(), dimension = 1L, kernel = "normal"))
  if (kernel == "exact") return(list(leaf = leaf, scale = sqrt(drop(w %*% solve(moment, w))), shares = list(), dimension = k, kernel = "exact"))
  j <- which(w != 0)
  if (length(j) != 1L) .r2_unavailable("A contrast of several coefficients needs the exact term kernel.")
  shape <- budget$by_term[[budget$leaves$unit[leaf]]]
  list(leaf = leaf, scale = abs(w[j]) / sqrt(moment[j, j]), shares = .share_law(shape, shape * (k - 1)), dimension = k, kernel = kernel)
}

# The prior of the summed concentration of the included units. With 'selected'
# leaves this is the sum over the other units given the inclusion of theirs.
# See bt_r2_law() for the model and derivation.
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

# Prior draws of the shares of the leaves, zero where a leaf is closed, with
# the open leaves of each draw in the attribute 'open'. Under
# redistribution they are relative to the sum of the shares of the draw, and
# the open leaves of a unit divide its whole share: first its open fixed and
# random part, then the open blocks of the random part.
# See bt_r2_law() for the model and derivation.
.r2_share_draws <- function(budget, joint, n) {
  leaves <- budget$leaves
  states <- if (is.null(joint)) matrix(rep(leaves$probability > 0, each = n), n) else bt_r2_states(budget, bt_gate_draws(joint, n))
  states <- states > 0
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
  structure(share, open = states)
}

# Whether each configuration of the gates fixes a quantity of the budget. A
# closed quantity is zero. A fixed total also fixes the quantity when the
# included leaves have fixed shares of it, for example when the only included
# term has the whole total. 'shares' are further shares within a leaf, as in
# bt_r2_law().
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Structural atoms of a budget
#'
#' Classifies gate configurations for the quantities reported by `bt_r2_law()`.
#'
#' @section Model and estimand of point masses given the gates:
#' Given the gates of `bt_r2_budget()`, determine whether the selected
#' quantity is supported on points. Closure or a total or share fixed
#' at zero gives a point at zero. With a fixed
#' total, fixed fractions can also give nonzero points. A scalar exact
#' coefficient with fixed magnitude has two possible signs.
#'
#' @section Derivation:
#' 1. `bt_r2_states()` identifies closed selections. The code does not
#'    check for fixed zero multipliers, so it can miss these atoms when
#'    another factor varies. For positive multipliers,
#'    an active continuous total, varying extra share or continuous
#'    direction leaves a continuous component. For a contrast across
#'    terms require atomic contributions from each.
#' 2. For each distinct pattern `fraction` computes the selected fraction
#'    \eqn{a_u} within each unit. A partial continuous split or a proper
#'    subset of competing random blocks can vary. Whole halves with a
#'    point split contribute their declared fractions.
#' 3. A linear combination \eqn{\sum_u a_u\phi_u} of Dirichlet shares is
#'    constant exactly when all \eqn{a_u} agree, by taking limits at the
#'    simplex vertices. Under redistribution restrict to open units and
#'    their open children. Under removal also check the retained fraction
#'    for a realized ratio since it enters the denominator.
#'
#' @section What must not change:
#' Use the declared supports and gate pattern, never repeated numerical
#' values. Fixed magnitude permits a random sign.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-r2-budget.R`
#'
#' @param model,budget,events Bound model, compiled plan and gate draws.
#' @param leaves,quantity,weights Target rows, quantity and optional contrast.
#' @param shares Additional within-leaf laws.
#' @return A logical indicator per configuration row.
#' @name bt_r2_atoms
#' @noRd
NULL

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
    exact <- budget$kernels[[terms]] == "exact" && length(budget$columns[[terms]]) == 1L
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
# See bt_r2_law() for the model and derivation.
.r2_included <- function(budget, joint, leaves) {
  table <- budget$leaves[leaves, ]
  if (is.null(joint)) return(1)
  if (any(table$probability == 1)) return(if (budget$total %in% joint$gates) joint$reference[[budget$total]] else 1)
  closed <- matrix(NA_real_, 1L, length(joint$gates), dimnames = list(NULL, joint$gates))
  closed[, table$id[table$probability > 0]] <- 0
  1 - bt_gate_probability(joint, closed)
}

# The mixture of a law with the given probability and an atom at zero
# See bt_r2_law() for the model and derivation.
.atom_mixture <- function(law, mass) {
  if (mass == 1) return(law)
  function(at) {
    out <- law(at)
    zero <- c(bt_law_probability(prior("point", list(0)), at), list(error = 0))
    Map(function(a, b) mass * a + (1 - mass) * b, out, zero[names(out)])
  }
}
