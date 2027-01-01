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
# term to the residual, divides it among the open terms when the declaration
# redistributes, or takes it out of the model when the declaration removes it. A
# total of zero leaves neither effects nor heterogeneity.
#
# The coefficients and the residual SD determine the total, the realized share and
# the division and directions of the open terms. The coefficients and the residual are thus
# the coordinates of the model, and all other quantities follow from them.
.total_stop <- function(...) .model_stop(paste0(...), "BayesTools_total_budget_error")
.total_unavailable <- function(...) .model_stop(paste0(...), "BayesTools_total_budget_unavailable")

# 'inclusion' is the inclusion probability of the terms for which the
# declaration states none, and 'total_inclusion' that of the total. 'id' names the
# residual SD. The residual variance is the square of this SD times the unit
# variance, which can depend on other parameters of the model.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Division of a total variance between regression terms and a residual
#'
#' Binds a prior of the total SD and `prior_R2()` to a design. `bt_regression()`
#' uses the result in place of separate priors of coefficients and residual SD.
#'
#' @section Model and estimand of the divided total variance:
#' The total SD \eqn{T} has the prior `total` and a point at zero with
#' probability one minus `total_inclusion`. Independently, the share
#' \eqn{R\in(0,1)} has the prior `total` of `prior_R2()`, and
#' \eqn{\phi\sim\mathrm{Dirichlet}(\alpha)} divides it between the terms
#' \eqn{j=1,\ldots,k}. Let \eqn{M_j} be the variance matrix of the columns of term
#' \eqn{j} over the rows of the design, but with equal weights of all levels of a factor with
#' meandif or orthonormal contrasts (`.r2_basis()`), \eqn{u_j} a uniform
#' direction on the unit sphere of its \eqn{d_j} columns, and \eqn{g_j} its
#' inclusion. Under absorption
#' \deqn{V_j=T^2R\,g_j\phi_j,\qquad \beta_j=\sqrt{V_j}\,M_j^{-1/2}u_j,\qquad \tau^2=T^2-\sum_jV_j.}
#' Under redistribution \eqn{g_j\phi_j/\sum_lg_l\phi_l} replaces \eqn{g_j\phi_j}
#' if a term is open. So \eqn{\beta_j^\top M_j\beta_j=V_j} exactly, and
#' \eqn{\tau} is the residual SD. Under removal \eqn{\tau^2=T^2(1-R)} whatever terms are open,
#' and the variance \eqn{T^2R\sum_j(1-g_j)\phi_j} of the closed terms leaves the model. \eqn{T}
#' is then the total of the model with all terms, and the realized total
#' \eqn{T_*=\sqrt{\sum_jV_j+\tau^2}} is smaller with a closed term. With unequal weights of the levels in the data, the variance
#' of such a term over the rows, as in `bt_explained_variance()`, can differ from \eqn{V_j}.
#' The sum of \eqn{V_j} leaves out the covariances
#' between the terms. With a unit variance \eqn{c(\psi)} of other parameters
#' \eqn{\psi}, \eqn{c(\psi)\tau^2} replaces \eqn{\tau^2}.
#' At \eqn{T=0} all coefficients and \eqn{\tau} are zero.
#'
#' @section Derivation:
#' 1. `.budget_plan()` writes the definitions above as JAGS code. A Dirichlet
#'    vector comes from `bt_program()`. A direction is a sign for one column and
#'    \eqn{z/\lVert z\rVert} with independent standard normal \eqn{z} otherwise.
#' 2. `map` \eqn{=M_j^{-1/2}} is the inverse Cholesky factor of `.r2_basis()`,
#'    so that \eqn{\beta_j^\top M_j\beta_j=V_ju_j^\top u_j=V_j}.
#' 3. For \eqn{T>0} and open terms \eqn{S}, \eqn{(\beta,\tau)} and the realized total
#'    \eqn{T_*}, which is \eqn{T} except under removal, the realized
#'    share \eqn{R^*=\sum_jV_j/T_*^2>0}, its division \eqn{V_j/\sum_lV_l} and the directions
#'    of the terms in \eqn{S} determine each other. The shares and directions of closed
#'    terms do not affect the model and are integrated out. The coefficients and
#'    \eqn{\tau} are therefore the coordinates of the model, and
#'    `bt_total_budget_draws()` recovers \eqn{T_*} and \eqn{R^*}. With a unit variance
#'    all of this is given \eqn{\psi}.
#' 4. `.budget_gate_prior()` joins the gates if the total can be zero, if all terms
#'    share an inclusion rate, or with dilution. Otherwise they are independent.
#'
#' @section What must not change:
#' The prior of \eqn{T} does not depend on the terms, their number or their
#' gates. By default the residual absorbs the share of an excluded term, so that the total and the
#' included terms keep their priors. Under removal the residual SD and the included terms keep
#' theirs, and the total does not. The covariances between terms are not part of
#' \eqn{T}.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`, `2026-12-31-factor-share-of-r2-priors`
#'
#' @section Checks:
#' * `tests/testthat/test-total-budget.R`
#' * `maths/checks/total-budget.py`
#'
#' @param design A `bt_design()`.
#' @param r2 A `prior_R2()`.
#' @param total Prior of the total SD.
#' @param inclusion,total_inclusion Inclusion probabilities of terms without one and of the total.
#' @param weights Weights of the rows in the variance of the terms.
#' @param id Name of the residual SD.
#' @param unit_variance Optional parameters, node and log value of \eqn{c(\psi)}.
#' @return A declaration with the priors of all coordinates and the joint prior of the gates.
#' @noRd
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
  basis <- lapply(stats::setNames(nm = own), function(term) .r2_basis(design, term, weights, "exact"))
  budget <- structure(list(id = id, total = total, share = r2$total, alpha = alpha[own], terms = terms, total_inclusion = total_inclusion,
                 weights = weights,
                 redistribute = identical(r2$gate_action, "redistribute") && any(terms < 1),
                 remove = identical(r2$gate_action, "remove") && any(terms < 1), columns = columns, basis = basis,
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
      isTRUE(all.equal(.r2_basis(design, term, budget$weights, "exact")$moment, budget$basis[[term]]$moment,
                       check.attributes = FALSE))
  }, NA)) && setequal(names(budget$columns), setdiff(design$terms, "intercept"))
}

# The range of a contrast of coordinates of the budget. 'open' has the known
# states of gates by name. For terms with the common size s and the realized
# share r of all terms, the multiple of the total is between
# -s sqrt(r) + w sqrt(1 - r) and s sqrt(r) + w sqrt(1 - r).
# These are one or two intervals, the rows of the result. With removed shares r is the
# share of all terms and the open ones have a part of it, so that s is between 0 and s.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Range of a contrast of coordinates of a divided total
#'
#' @section Model and estimand of the range of a divided total:
#' For weights \eqn{w_j} of the coefficients and \eqn{w_\tau} of the residual SD in
#' `bt_total_budget()`, return the smallest and largest value of
#' \eqn{\sum_jw_j^\top\beta_j+w_\tau\tau} over the support of the prior, given the
#' known states of gates.
#'
#' @section Derivation:
#' 1. With \eqn{s_j=\lVert M_j^{-1/2\top}w_j\rVert}, the largest value of
#'    \eqn{w_j^\top\beta_j} over directions is \eqn{\sqrt{V_j}s_j}.
#' 2. For a share \eqn{r} of the open terms, Cauchy's inequality gives
#'    \eqn{\max_\phi\sum_j\sqrt{r\phi_j}s_j=s\sqrt r} with \eqn{s^2=\sum_js_j^2}
#'    (`size`). The multiple of \eqn{T} is between
#'    \eqn{-s\sqrt r+w_\tau\sqrt{1-r}} and \eqn{s\sqrt r+w_\tau\sqrt{1-r}}.
#' 3. For \eqn{w_\tau>0} the upper one has its maximum at
#'    \eqn{r=s^2/(s^2+w_\tau^2)} (`best`), or at the nearest possible share.
#'    Multiply the ends by the limits of \eqn{T}.
#' 4. One coefficient that is always open has only the two values
#'    \eqn{\pm s\sqrt r}, which gives two intervals.
#' 5. Under removal with a closed term the multiple is \eqn{\pm s\sqrt{RX}+w_\tau\sqrt{1-R}}
#'    with \eqn{X\in(0,1)}. It is linear in \eqn{\sqrt X}, so that its limits are those
#'    for \eqn{X=0} and \eqn{X=1} over the range of \eqn{R}. The range of a
#'    unit variance is not known here, so that \eqn{\tau} then counts as unbounded.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param budget A `bt_total_budget()`.
#' @param weights Named weights of its coordinates.
#' @param open Known states of gates.
#' @return One interval per row.
#' @noRd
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
  # The range of a unit variance, and so of the residual SD, is not known.
  unbounded <- if (is.null(budget$unit_variance)) 0 else sign(residual)
  if (unbounded != 0) residual <- 0
  certain <- intersect(terms, known[state[known]])
  whole <- length(certain) == length(terms)
  share <- if (budget$remove) c(budget$share$lower, budget$share$upper) else if (!length(present)) c(0, 0) else {
    c(if (whole || (budget$redistribute && length(certain))) budget$share$lower else 0, budget$share$upper)
  }
  # Terms can have any part of a share of which the rest is removed.
  some <- if (budget$remove && !whole) 0
  value <- function(r, s) s * sqrt(r) + residual * sqrt(1 - r)
  best <- if (size > 0 || residual != 0) size^2 / (size^2 + residual^2) else 0
  inside <- min(max(best, share[1L]), share[2L])
  ends <- function(size) {
    multiple <- range(vapply(c(size, some), function(s) value(c(share, inside), s), numeric(3)))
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

# x * exp(log_factor). The product rounds a value and its direction alike, and the sum of
# logarithms replaces a factor that is out of range.
.rescale <- function(x, log_factor) ifelse(abs(log_factor) < 700, x * exp(log_factor), sign(x) * exp(log(abs(x)) + log_factor))

# The same budget and coordinates with a unit variance of one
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior of the residual SD in its own unit
#'
#' @section Model and estimand of a residual SD with a unit variance:
#' In `bt_total_budget()` with unit variance \eqn{c(\psi)}, return the prior of
#' \eqn{h(\psi)\tau=h(\psi)T_*\sqrt{1-R^*}/\sqrt{c(\psi)}}, where \eqn{T_*} and \eqn{R^*} are the
#' realized total and share of the open terms and \eqn{h} an optional factor.
#'
#' @section Derivation:
#' \eqn{\psi} is independent of \eqn{(T_*,R^*)}. Given \eqn{\psi} the SD is
#' \eqn{T_*\sqrt{1-R^*}} times the constant \eqn{h(\psi)/\sqrt{c(\psi)}}. Average over
#' 40,000 prior draws of \eqn{\psi}, whose multiples `.group_multiples()` pools.
#'
#' @section What must not change:
#' Use the same draw of \eqn{\psi} in \eqn{h} and \eqn{c}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param model A model with a budget.
#' @param multiple Optional function that returns draws and the log of \eqn{h}.
#' @param ids Further parameters of \eqn{h}.
#' @return A law.
#' @noRd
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior of the realized share of the regression terms
#'
#' @section Model and estimand of the realized share:
#' In `bt_total_budget()` return the prior of \eqn{R^*=\sum_jV_j/T_*^2} given
#' \eqn{T>0} and at least one open term. Its weight is the probability of an open
#' term given \eqn{T>0}. Without an open term the share is zero.
#'
#' @section Derivation:
#' 1. Under redistribution \eqn{R^*=R}. Under absorption \eqn{R^*=RX} with
#'    \eqn{X=\sum_jg_j\phi_j}. Under removal \eqn{R^*=RX/(1-R+RX)}. See `.budget_share_density()`.
#' 2. The weight is one minus the probability that all terms are closed while the
#'    total is open, divided by `total_inclusion`. It is one if a term is always open.
#'
#' @section What must not change:
#' \eqn{T} and \eqn{R^*} are independent given the gates. \eqn{T_*} and \eqn{R^*} are
#' in general dependent under removal with a closed term.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param budget A `bt_total_budget()`.
#' @return A law with the probability of an open term as weight.
#' @noRd
bt_total_budget_share <- function(budget) {
  if (!inherits(budget, "bt_total_budget")) .total_stop("Supply a bt_total_budget() declaration.")
  joint <- budget$gate_prior
  none <- if (any(budget$terms == 1)) 0 else if (is.null(joint)) prod(1 - budget$terms) else {
    closed <- matrix(joint$gates == budget$id, 1L, dimnames = list(NULL, joint$gates))
    bt_gate_probability(joint, closed) / budget$total_inclusion
  }
  # A single term is open in all of these states. A term of a formula can have the name
  # 'R2' but not '(R2)'.
  whole <- budget$redistribute || all(budget$terms == 1) || length(budget$terms) == 1L
  .budget_law(budget, "(R2)", "R2", c(if (whole) budget$share$lower else 0, budget$share$upper), 1 - none)
}

# The prior of the realized total, given that the total is open. Only the removal
# of shares makes it differ from the declared total.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior of the realized total
#'
#' @section Model and estimand of the realized total:
#' In `bt_total_budget()` return the prior of \eqn{T_*=\sqrt{\sum_jV_j+\tau^2}} given \eqn{T>0},
#' averaged over the gates of the terms.
#'
#' @section Derivation:
#' Under absorption and redistribution \eqn{T_*=T}. Under removal
#' \eqn{T_*=T\sqrt{1-R(1-X)}} with \eqn{X=\sum_jg_j\phi_j}, whose multiple of \eqn{T} is
#' independent of \eqn{T} and between \eqn{\sqrt{1-R_u}} and one. `.budget_factor()` averages over it.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param budget A `bt_total_budget()`.
#' @return A law.
#' @noRd
bt_total_budget_total <- function(budget) {
  if (!inherits(budget, "bt_total_budget")) .total_stop("Supply a bt_total_budget() declaration.")
  if (!budget$remove) return(budget$total)
  # A term of a formula cannot have this name.
  .budget_law(budget, "(total)", "(total)", c(budget$total$lower * sqrt(1 - budget$share$upper), budget$total$upper), 1)
}

# The law of a part of a standard deviation, the standard deviation times the
# roots of independent shares
# See bt_total_budget_part() for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Priors of the coordinates of a divided total
#'
#' Supplies the density, probabilities and quantiles of a law of `bt_total_budget()`.
#'
#' @section Model and estimand of a marginal prior of the divided total:
#' Return the prior of one coefficient given that its gate is open, of the residual
#' SD, or of the realized share given at least one open term. The total is open
#' in all of them. Average over the other gates, the shares and the directions.
#'
#' @section Derivation:
#' 1. In `bt_total_budget()` every coordinate is \eqn{Y=TQ} with a multiple
#'    \eqn{Q} of the shares, gates and directions that is independent of \eqn{T}.
#'    Hence
#'    \deqn{f_Y(y)=\mathrm E_Q[f_T(y/Q)/|Q|],\qquad P(Y\le y)=\mathrm E_Q[P(TQ\le y\mid Q)].}
#'    The share is \eqn{RX} with \eqn{X} in place of \eqn{Q}. Under removal it is at most \eqn{y}
#'    if \eqn{R\le y/(y+X(1-y))}.
#' 2. The expectation is an average over 40,000 draws of \eqn{Q} from
#'    `.budget_simulation()` with a fixed seed. The law of \eqn{T} enters exactly.
#'    `.group_multiples()` replaces ordered draws by the means of groups that
#'    are smallest at both ends.
#' 3. `.realized_share_density()` replaces the average for the density of the
#'    share by a sum over the sets of open terms, and `.realized_total_density()` the one for
#'    the total by the exact density of the states without open terms.
#'
#' @section What must not change:
#' Condition on the own gate and on the total only. The number of draws is a
#' numerical setting.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param law A law of a budget.
#' @param draws Number of draws.
#' @return The law of \eqn{T} or \eqn{R} with multiples and their weights.
#' @noRd
.budget_factor <- function(law, draws = 40000L) {
  budget <- law$budget
  # Only the density of the realized total contains the prior of the total.
  key <- digest::digest(list(law$part, law$id, law$fractions, if (law$part == "(total)") budget$total, budget[c("terms", "total_inclusion", "alpha", "share", "redistribute", "remove", "columns", "basis", "gate_prior", "id")]),
                        algo = "xxhash64", serializeVersion = 2L)
  if (!identical(key, .budget_factors$key)) {
    .budget_factors$value <- bt_with_seed(1L, {
      states <- if (is.null(budget$gate_prior)) {
        matrix(stats::runif(draws * length(budget$terms)) < rep(budget$terms, each = draws), draws, dimnames = list(NULL, names(budget$terms)))
      } else bt_gate_draws(budget$gate_prior, draws)
      own <- intersect(c(law$part, budget$id), colnames(states))
      keep <- rowSums(!states[, own, drop = FALSE]) == 0
      if (law$part == "(R2)") {
        terms <- names(budget$terms)
        if (all(terms %in% colnames(states))) keep <- keep & rowSums(states[, terms, drop = FALSE]) > 0
      }
      if (!any(keep)) .total_unavailable("The prior has no draws of this event.")
      if (!all(keep)) states <- states[which(keep)[sample.int(sum(keep), draws, replace = TRUE)], , drop = FALSE]
      simulation <- .budget_simulation(budget, draws, states)
      open <- intersect(names(budget$terms), colnames(states))
      open <- length(open) < length(budget$terms) | rowSums(states[, open, drop = FALSE]) > 0
      multiple <- switch(law$part, "(R2)" = simulation$part, "(total)" = simulation$whole, simulation$multiple[, law$id])
      for (share in law$fractions) {
        multiple <- multiple * if (inherits(share, "bt_law")) sqrt(.stratified_rng(share, draws)$value) else {
          share$multiple[sample.int(length(share$multiple), draws, replace = TRUE, prob = share$weight)]
        }
      }
      density <- if (law$part == "(R2)") .realized_share_density(budget, states) else {
        if (law$part == "(total)" && !length(law$fractions)) .realized_total_density(budget, multiple[open])
      }
      c(.group_multiples(multiple), list(density = density))
    })
    .budget_factors$key <- key
  }
  c(list(base = if (law$part == "(R2)") budget$share else budget$total), .budget_factors$value)
}

# The density of the realized share averages over the sets of open terms, which
# matter by the sum of their concentrations.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Density of the realized share over sets of open terms
#'
#' @section Model and estimand of the density of the realized share:
#' The density of \eqn{R^*} in `bt_total_budget_share()`.
#'
#' @section Derivation:
#' Given the set \eqn{S} of open terms the density is that of
#' `.budget_share_density()`, which depends on \eqn{S} only by
#' \eqn{\sum_{j\in S}\alpha_j}. Sum over the values of this sum with their prior
#' probabilities given \eqn{T>0} and \eqn{S\ne\emptyset}. All sets are enumerated
#' for up to 12 terms, and the simulated ones are used otherwise.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param budget A `bt_total_budget()`.
#' @param states Simulated states of the gates.
#' @return A function of the share.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Density of the realized total with and without open terms
#'
#' @section Model and estimand of the density of the realized total:
#' The density of \eqn{T_*} in `bt_total_budget_total()` under removal.
#'
#' @section Derivation:
#' 1. Let \eqn{p} be the probability that all terms are closed given \eqn{T>0}. Then
#'    \deqn{f(t)=p\,f_\tau(t)+(1-p)\,\mathrm E\{f_T(t/Q)/Q\mid S\ne\emptyset\}}
#'    with the density \eqn{f_\tau} of `.removed_residual()` and \eqn{Q=\sqrt{1-R(1-X)}}.
#' 2. The simulated multiples give the expectation. Without open terms \eqn{X=0}, and
#'    \eqn{\mathrm E\,Q^{-1}=\mathrm E(1-R)^{-1/2}} can be finite while the variance of its
#'    simulated mean is infinite.
#'
#' @section What must not change:
#' The density at zero has to agree with that of the posterior, which is exact in every state.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param budget A `bt_total_budget()`.
#' @param multiple Simulated multiples of the total in states with open terms.
#' @return A function of one value of the total.
#' @noRd
.realized_total_density <- function(budget, multiple) {
  none <- 1 - bt_total_budget_share(budget)$weight
  # Terms with a negligible probability may have no draws.
  open <- if (length(multiple)) .group_multiples(multiple) else list(multiple = 1, weight = 1)
  closed <- if (none > 0) .removed_residual(budget)
  function(t) {
    out <- (1 - none) * sum(open$weight * exp(bt_log_density(budget$total, t / open$multiple)) / open$multiple)
    if (none > 0) out + none * exp(closed(t)) else out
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
    z <- if (law$part == "(R2)" && law$budget$remove) at / (at + factor$multiple * (1 - at)) else at / factor$multiple
    density <- function() {
      if (at == 0) return(.budget_density_at_zero(law, factor))
      if (!is.null(factor$density)) return(factor$density(at))
      sum(factor$weight * exp(bt_log_density(factor$base, z)) / abs(factor$multiple))
    }
    if (identical(what, "density")) return(density())
    p <- bt_law_probability(factor$base, z)
    c(density = if ("density" %in% what) density() else 0,
      below = sum(factor$weight * ifelse(up, p$below, p$above)), above = sum(factor$weight * ifelse(up, p$above, p$below)))[what]
  }, numeric(length(what)))
  matrix(out, length(what), dimnames = list(what, NULL))
}

# Only a single factor of the order one leaves a finite density at zero.
# Multiples of both signs meet at zero, and the density is the mean of its limits.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Limit of the prior density at zero in a divided total
#'
#' @section Model and estimand of the prior density at zero:
#' The limit of \eqn{f_Y(y)} of `.budget_factor()` for \eqn{y\to0}.
#'
#' @section Derivation:
#' 1. A factor with density proportional to \eqn{x^{a-1}} at zero has order
#'    \eqn{a}. The root of a share of order \eqn{a} has order \eqn{2a}. One component
#'    of a uniform direction in several dimensions has order one.
#' 2. A product of independent factors has the smallest order. Two factors with
#'    the same smallest order add a factor \eqn{\log(1/y)}.
#' 3. So the density is zero for a smallest order above one, infinite below
#'    one or if several factors have order one, and otherwise finite.
#'    Such a limit has a closed form if \eqn{T} is the factor of order one.
#'    If a share or a direction is, the value is missing, except for the realized total without
#'    sure terms (`.realized_total_density()`).
#' 4. If \eqn{T} is the factor of order one, the limit is
#'    \eqn{f_T(0)\mathrm E|Q|^{-1}}. If \eqn{Q} has both signs, only half of the
#'    draws contribute on each side of zero, and the mean of both limits is returned.
#' 5. The realized total under removal is small if \eqn{T} is, or if \eqn{1-R} and the part
#'    \eqn{X} of the open terms both are. The orders of these two add up. Without an open term
#'    \eqn{X} is zero.
#'
#' @section What must not change:
#' An infinite density is not a missing one. Point tests at zero depend on it.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param law A law of a budget.
#' @param factor Its value from `.budget_factor()`.
#' @return The density.
#' @noRd
.budget_density_at_zero <- function(law, factor) {
  orders <- unlist(.budget_zero_orders(law))
  least <- min(orders)
  if (least > 1) return(0)
  if (least < 1 || sum(orders == 1) > 1L) return(Inf)
  # Without a sure term, the small multiples of a realized total are those without open terms.
  exact <- law$part == "(R2)" || law$part == "(total)" && (orders[1L] == 1 || all(law$budget$terms < 1))
  if (!is.null(factor$density) && exact) return(factor$density(0))
  if (orders[1L] != 1) return(NA_real_)
  both <- any(factor$multiple < 0) && any(factor$multiple > 0)
  sum(factor$weight * exp(bt_log_density(factor$base, 0)) / abs(factor$multiple)) / (1 + both)
}

.budget_law_quantile <- function(law, p) {
  .law_values(p)
  if (any(p < 0 | p > 1)) .law_error("Quantile probabilities must be in [0, 1].")
  factor <- .budget_factor(law)
  if (length(factor$multiple) == 1L) return(factor$multiple * bt_quantile(factor$base, p))
  start <- bt_with_seed(1L, {
    multiple <- sample(factor$multiple, 4000L, replace = TRUE, prob = factor$weight)
    base <- .stratified_rng(factor$base, 4000L)$value
    sort(if (law$part == "(R2)" && law$budget$remove) base * multiple / (1 - base + base * multiple) else base * multiple)
  })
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
# See .budget_density_at_zero() for the model and derivation.
.budget_zero_order <- function(law) min(unlist(.budget_zero_orders(law)))

.budget_zero_orders <- function(law) {
  c(.budget_factor_orders(law), 2 * vapply(Filter(function(share) inherits(share, "bt_law"), law$fractions), bt_zero_order, 0))
}

# The order of the prior of one minus the share at zero, as bt_zero_order(). Only a
# moment or inverse moment prior at one vanishes there without a bound below one.
.order_at_one <- function(share) {
  if (share$upper < 1) return(Inf)
  if (share$distribution == "beta") return(share$parameters$beta)
  if (!share$distribution %in% c("moment", "invmoment") || share$parameters$location != 1) return(1)
  share$parameters$location <- 0
  share[c("lower", "upper")] <- list(-1, 0)
  bt_zero_order(share)
}

# See .budget_density_at_zero() for the model and derivation.
.budget_factor_orders <- function(law) {
  budget <- law$budget
  share <- budget$share
  low <- if (share$lower > 0) Inf else 2 * bt_zero_order(share)
  high <- 2 * .order_at_one(share)
  if (law$part == "(R2)") {
    # Excluded terms leave a part of the share, whose order is the sum of the
    # concentrations of the fewest open terms.
    sure <- budget$terms == 1
    part <- if (!budget$redistribute && !all(sure) && length(sure) > 1L) if (any(sure)) sum(budget$alpha[sure]) else min(budget$alpha)
    return(c(bt_zero_order(share), part))
  }
  if (law$part == budget$id) return(c(bt_zero_order(budget$total), high))
  if (law$part == "(total)") return(c(bt_zero_order(budget$total), high + 2 * sum(budget$alpha[budget$terms == 1])))
  c(bt_zero_order(budget$total), low, if (length(budget$alpha) > 1L) 2 * budget$alpha[[law$part]],
    if (length(budget$columns[[law$part]]) > 1L) 1)
}

# The part of the graph with the coordinates 'nodes' of a budget, in the form of
# a structured plan
# See bt_total_budget() for the model and derivation.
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
    closed <- if (any(budget$terms < 1) && !budget$remove) paste(parts, "* (1 -", open, ")", collapse = " + ") else "0"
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
# See bt_total_budget() for the model and derivation.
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
  share <- .stratified_rng(budget$share, n)$value
  parts <- parts * share
  multiple <- atom <- matrix(0, n, length(budget$ids), dimnames = list(NULL, budget$ids))
  rest <- if (budget$remove) 1 - share else pmax(0, 1 - rowSums(parts))
  multiple[, budget$id] <- sqrt(rest)
  atom[, budget$id] <- !on
  for (j in seq_len(k)) {
    ids <- budget$columns[[j]]
    z <- matrix(stats::rnorm(n * length(ids)), n)
    z <- if (length(ids) == 1L) sign(z) else z / sqrt(rowSums(z^2))
    multiple[, ids] <- sqrt(parts[, j]) * tcrossprod(z, budget$basis[[j]]$map)
    atom[, ids] <- !(on & open[, j])
  }
  total <- .stratified_rng(budget$total, n)$value * on
  list(total = total, multiple = multiple, values = multiple * total, points = atom == 1, part = part, whole = sqrt(rest + rowSums(parts)))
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior of a contrast with coordinates of a divided total
#'
#' Supplies `bt_linear_probability()`, `bt_linear_density()` and
#' `bt_linear_partition()` if a weight belongs to a coordinate of `bt_total_budget()`.
#'
#' @section Model and estimand of a contrast with a divided total:
#' Return the prior of \eqn{C=\sum_jw_j\beta_j+w_\tau\tau+\sum_lw_l\theta_l} with
#' other coordinates \eqn{\theta}, over all gates or, if `conditional`, given that a
#' gate of the event is open.
#'
#' @section Derivation:
#' 1. Given shares, directions and gates, \eqn{C=TQ+O} with \eqn{O} from the other
#'    coordinates. Draw everything from the prior with a fixed seed.
#' 2. If another coordinate \eqn{\theta_l} with weight \eqn{w_l} has a continuous
#'    prior in a draw, integrate it exactly. The density at \eqn{x} is the average of
#'    \eqn{f_l((x-C_{-l})/w_l)/|w_l|}, and probabilities follow in the same way.
#' 3. Otherwise integrate \eqn{T}: average \eqn{f_T((x-O)/Q)/|Q|}.
#' 4. Draws in which every coordinate is a point are atoms at \eqn{O}. Their
#'    fraction is the probability of the atom. All averages use the
#'    number of draws of the event.
#' 5. At \eqn{x=O} step 3 averages \eqn{1/|Q|}, which can have no finite variance, so
#'    that the density there is missing.
#'
#' @section What must not change:
#' Apply the event before averaging. A point keeps its probability and has no density.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param model A compiled model.
#' @param weights Named contrast weights.
#' @param conditional,event Condition on open gates.
#' @param also Further coordinates to return at atoms.
#' @param draws Number of prior draws.
#' @return Continuous parts with a law, scales and offsets, and atoms.
#' @noRd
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

# See .simulate_budget_contrast() for the model and derivation.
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
# See .simulate_budget_contrast() for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Total, explained and residual SD of draws of a divided total
#'
#' @section Model and estimand of the parts of a divided total:
#' For a draw \eqn{(\beta,\tau)} of the coordinates of `bt_total_budget()` return
#' \deqn{V_j=\beta_j^\top M_j\beta_j,\quad U=\sum_jV_j,\quad T=\sqrt{U+c(\psi)\tau^2},\quad R^*=U/T^2.}
#'
#' @section Derivation:
#' These are the definitions of `bt_total_budget()` solved for \eqn{T} and
#' \eqn{R^*}. Under removal \eqn{T} is the realized total \eqn{T_*}. The model does not determine
#' the declared one if a term is closed. The share is missing at \eqn{T=0}.
#'
#' @section What must not change:
#' \eqn{U} adds the variances of the terms without their covariances, as the prior does.
#' `bt_explained_variance()` gives the variance of their sum.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param budget A `bt_total_budget()`.
#' @param draws Named draws of its coordinates and of \eqn{\psi}.
#' @return Vectors `total`, `explained`, `residual` and `R2`, and `shares` of the terms.
#' @noRd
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint prior density of coefficients and residual SD
#'
#' @section Model and estimand of the density of a divided total:
#' The density of \eqn{(\beta_{\mathrm{open}},\tau)} under `bt_total_budget()` given
#' which terms and whether the total are open, with respect to Lebesgue measure.
#'
#' @section Derivation:
#' 1. Among the open terms the division of \eqn{U} is
#'    \eqn{\mathrm{Dirichlet}(\alpha_{\mathrm{open}})}, independent of the realized total \eqn{T} and
#'    of \eqn{r=U/T^2}, whose joint density \eqn{f(T,r)} is from `.budget_joint_density()`. It is
#'    \eqn{f_T(T)f_{R^*}(r)} except under removal.
#' 2. From \eqn{U=T^2r} and \eqn{\tau=T\sqrt{1-r}},
#'    \deqn{\left|\frac{\partial(U,\tau)}{\partial(T,r)}\right|=\frac{T^2}{\sqrt{1-r}},\qquad\text{so that}\qquad f(U,\tau)=f(T,r)\frac{\tau}{T^3}.}
#' 3. The map \eqn{(U,\phi)\mapsto V} has Jacobian \eqn{U^{k-1}}:
#'    \deqn{f(V,\tau)=f(U,\tau)\,\frac{\Gamma(\sum_j\alpha_j)}{\prod_j\Gamma(\alpha_j)}\,U^{1-\sum_j\alpha_j}\prod_jV_j^{\alpha_j-1}.}
#' 4. A uniform direction \eqn{u_j} in \eqn{d_j} dimensions gives
#'    \eqn{x_j=\sqrt{V_j}u_j} the density
#'    \eqn{f(V_j)\,\Gamma(d_j/2)\pi^{-d_j/2}V_j^{1-d_j/2}}, and
#'    \eqn{\beta_j=M_j^{-1/2}x_j} multiplies it by \eqn{|M_j|^{1/2}}.
#' 5. Collect the powers: \eqn{V_j^{\alpha_j-d_j/2}} (`dirichlet`), the constants
#'    (`direction`) and \eqn{\tau/T^3}. With one open term
#'    \eqn{U^{1-\alpha}V^{\alpha-d/2}=U^{1-d/2}}.
#' 6. A unit variance \eqn{c} replaces \eqn{\tau} by \eqn{\sqrt c\,\tau} and
#'    multiplies the density by \eqn{\sqrt c}.
#'
#' @section What must not change:
#' Under absorption and removal \eqn{f(T,r)} depends on the closed terms. A closed total has no
#' continuous coordinate and returns zero on the log scale. Variances below
#' \eqn{10^{-16}\tau^2} are raised to it, because the density at coefficients of zero
#' can be zero, infinite or depend on the path.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' * `tests/testthat/test-total-budget.R`
#' * `maths/checks/total-budget.py`
#'
#' @param budget A `bt_total_budget()`.
#' @param draws Named draws of its coordinates and of \eqn{\psi}.
#' @param open Names of the open terms, or states of each draw.
#' @return One log density per draw.
#' @noRd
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
    return(.budget_joint_density(budget, open)(tau))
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
  joint <- .budget_joint_density(budget, open)
  explained <- rowSums(variance)
  total <- explained + tau^2
  dirichlet <- if (length(open) == 1L) (1 - size / 2) * log(explained) else {
    lgamma(sum(alpha)) - sum(lgamma(alpha)) + log(variance) %*% (alpha - size / 2) + (1 - sum(alpha)) * log(explained)
  }
  out[use] <- drop(joint(sqrt(total), log(explained) - log(total), 2 * log(tau) - log(total)) + dirichlet +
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Center, scale and limits of a divided total along a line
#'
#' @section Model and estimand of a line through a divided total:
#' For a draw \eqn{(\beta,\tau)} of `bt_total_budget()` that moves by \eqn{s} times a
#' direction, return the center and scale on which the prior density varies in
#' \eqn{s}, and the interval of \eqn{s} around zero inside the support.
#'
#' @section Derivation:
#' 1. \eqn{T^2(s)} and \eqn{U(s)} are quadratic functions
#'    \eqn{q_0+q_1s+q_2s^2} with minimum \eqn{m} at \eqn{s_0=-q_1/(2q_2)}. Then
#'    \eqn{q(s)=m+q_2(s-s_0)^2}, which doubles at the distance
#'    \eqn{\sqrt{m/q_2}} (`scale`).
#' 2. The density of `bt_total_budget_density()` is a function of powers of
#'    \eqn{T^2}, \eqn{U} and \eqn{V_j}. Use the smaller of the scales of \eqn{T^2} and
#'    \eqn{U}. The coordinate \eqn{\operatorname{asinh}((s-s_0)/\mathrm{scale})} is
#'    linear near \eqn{s_0} and logarithmic far from it. It is a scale for integration.
#'    The density still has a cusp, a zero or a pole where a term passes through
#'    \eqn{V_j=0} with \eqn{\alpha_j\ne d_j/2}, and the kinks of the priors.
#' 3. The support is \eqn{\tau\ge0}, the range of \eqn{T} and the range of the share,
#'    each a quadratic inequality in \eqn{s} that holds at zero.
#'    `.quadratic_limits()` gives the nearest roots on both sides. The range of the share
#'    applies only with an open term.
#' 4. Under removal with a closed term the declared total is larger than the realized one and the
#'    declared share is larger than the realized one. Their lower limits \eqn{T_l} and \eqn{R_l} hold for some
#'    variance of the closed terms if \eqn{\tau^2\ge T_l^2(1-R_u)} and
#'    \eqn{\tau^2\le T_u^2(1-R_l)}. The first one always holds if \eqn{R_u=1}.
#'
#' @section What must not change:
#' The center and scale only choose a coordinate for the integration. The limits are
#' part of the prior.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param budget A `bt_total_budget()`.
#' @param draws,direction Named coordinates and their changes per step.
#' @param open Names of the open terms, or states of each draw.
#' @return One row per draw with `center`, `scale`, `lower`, `upper` and `speed`.
#' @noRd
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
  residual <- cbind(tau^2, 2 * tau * move, move^2)
  total <- explained + residual
  limits <- list(cbind(tau, move, 0))
  all <- rowSums(!open[, terms, drop = FALSE]) == 0
  removed <- budget$remove & !all
  constant <- function(x) cbind(rep(x, nrow(draws)), 0, 0)
  # A limit that always holds is left out, because a rounding error would make it positive.
  some <- rowSums(open[, terms, drop = FALSE]) > 0
  if (budget$total$lower > 0) {
    limits <- c(limits, list(removed * (budget$share$upper < 1) * (residual - constant(budget$total$lower^2 * (1 - budget$share$upper))) + (1 - removed) * (total - constant(budget$total$lower^2))))
  }
  if (budget$total$upper < Inf) limits <- c(limits, list(cbind(rep(budget$total$upper^2, nrow(draws)), 0, 0) - total))
  if (budget$share$upper < 1) limits <- c(limits, list(some * (budget$share$upper * total - explained)))
  if (budget$share$lower > 0) {
    # Without a term that leaves its part to the residual
    known <- if (budget$redistribute) some else all
    limits <- c(limits, list(known * (explained - budget$share$lower * total)))
    if (budget$total$upper < Inf) limits <- c(limits, list(removed * (constant(budget$total$upper^2 * (1 - budget$share$lower)) - residual)))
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

# The bt_ordinate_plan() of a quantity 'x' of every draw that moves coordinates of
# the budget by 'direction' per unit. 'log_kernel' has all factors of the
# posterior besides the prior of the budget. The density is smooth in
# u = asinh((x - center) / scale) of each draw, see bt_total_budget_line().
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional densities along a line through a divided total
#'
#' @section Model and estimand of a conditional density along a line:
#' For a quantity \eqn{x} whose replacement by \eqn{x'} moves the coordinates of
#' `bt_total_budget()` by \eqn{(x'-x)} times a direction, return the kernel of its
#' posterior given the other coordinates of the draw for `bt_ordinate()`.
#'
#' @section Derivation:
#' 1. The kernel is the joint prior density of `bt_total_budget_density()` at the moved
#'    coordinates times all other factors (`log_kernel`). The direction is
#'    fixed, so that the change of coordinates has a constant Jacobian.
#' 2. With the center \eqn{a} and scale \eqn{b} of `bt_total_budget_line()`,
#'    integrate over \eqn{u=\operatorname{asinh}((x'-a)/b)}. Then
#'    \eqn{dx'/du=b\cosh u} (`log_slope`) multiplies the kernel, and
#'    its inverse returns the density of \eqn{x'}.
#' 3. The center and the scale differ between the draws, as with the variance that the
#'    terms explain, or with the unit variance. No proposal with a common
#'    spread follows them, so that IWMDE uses the normalized conditional density.
#' 4. Rows with an exact normal law or without a scale stay in \eqn{x'}. They are a
#'    stratum of their own.
#' 5. `stratum` separates models whose densities have different scales. A model
#'    with few draws can have most of the density at a value, which the
#'    precision of the other models does not show.
#'
#' @section What must not change:
#' The states of the gates and the coordinates that the direction does not move
#' stay those of the draw. Values further than \eqn{10^5} scales away are taken to
#' have no density.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param budget A `bt_total_budget()`.
#' @param x Draws of the quantity.
#' @param draws,direction Named coordinates and their changes per unit.
#' @param open Open terms.
#' @param log_kernel Other factors for draw numbers and values.
#' @param gaussian,lower,upper As in `bt_ordinate_plan()`.
#' @param stratum Labels of models with different scales.
#' @return A `bt_ordinate_plan()`.
#' @noRd
bt_total_budget_plan <- function(budget, x, draws, direction, open, log_kernel, gaussian = NULL, lower = -Inf, upper = Inf, stratum = NULL) {
  if (!is.null(budget$unit_variance)) {
    unit <- .log_unit(budget, draws)
    direction[, budget$id] <- .rescale(direction[, budget$id], unit)
    scaled <- .unit_budget(budget, draws, unit)
    return(bt_total_budget_plan(scaled$budget, x, scaled$draws, direction, open, log_kernel, gaussian, lower, upper, stratum))
  }
  line <- bt_total_budget_line(budget, draws, direction, open)
  n <- length(x)
  if (!is.null(stratum) && (!is.null(dim(stratum)) || length(stratum) != n || anyNA(stratum))) .total_stop("Supply one stratum for every value.")
  if (nrow(line) != n) .total_stop("Supply one draw of the coordinates for every value.")
  draws <- draws[, budget$ids, drop = FALSE]
  direction <- direction[, budget$ids, drop = FALSE]
  # A limit at zero stays there without a rounding error.
  limit <- function(step) ifelse(abs(x + step) <= 4 * .Machine$double.eps * abs(x), 0, x + step)
  lower <- pmin(pmax(rep_len(lower, n), limit(line[, "lower"])), x)
  upper <- pmax(pmin(rep_len(upper, n), limit(line[, "upper"])), x)
  # One density needs one scale, and a normal row law none.
  smooth <- !is.na(line[, "scale"])
  if (!is.null(gaussian)) smooth <- smooth & is.na(gaussian[, 1L])
  center <- ifelse(smooth, x + line[, "center"], 0)
  scale <- ifelse(smooth, line[, "scale"], 1)
  label <- paste(smooth, if (is.null(stratum)) 1L else match(stratum, unique(stratum)))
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
    proposal = FALSE,
    x = to(all, x), gaussian = gaussian, lower = to(all, lower), upper = to(all, upper),
    # The two coordinates have scales of their own.
    stratum = if (length(unique(label)) > 1L) match(label, unique(label)),
    log_kernel = function(i, u) {
      value <- pmin(pmax(ifelse(smooth[i], center[i] + scale[i] * sinh(u), u), lower[i]), upper[i])
      out <- rep(-Inf, length(i))
      use <- !smooth[i] | abs(value) <= far[i]
      if (!any(use)) return(out)
      i <- i[use]
      value <- value[use]
      states <- if (is.matrix(open)) open[i, , drop = FALSE] else open
      # A coordinate that is a multiple of 'x' has the same multiple of the value, without a rounding error.
      offset <- draws[i, , drop = FALSE] - x[i] * direction[i, , drop = FALSE]
      offset[abs(offset) <= 4 * .Machine$double.eps * abs(draws[i, , drop = FALSE])] <- 0
      moved <- offset + value * direction[i, , drop = FALSE]
      prior <- bt_total_budget_density(budget, moved, states)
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
# and the division between the terms stay. Except under removal the prior is a product of
# these parts, so that only one of them moves. 'log_likelihood' is a function of
# the numbers of draws and their new coordinates.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional densities of the total and of its share
#'
#' @section Model and estimand of the density of the total and of the share:
#' In `bt_total_budget()` return the kernel of the posterior of \eqn{T} given
#' \eqn{(R^*,\phi,u)}, or of \eqn{R^*} given \eqn{(T,\phi,u)}, for `bt_ordinate()`.
#' Here \eqn{\phi} is the division of \eqn{R^*} between the open terms.
#'
#' @section Derivation:
#' 1. The prior is a product of the joint density \eqn{f(T,R^*)} of `.budget_joint_density()`
#'    and the priors of \eqn{\phi} and \eqn{u}. The kernel is therefore \eqn{f(T',R^*)L} or
#'    \eqn{f(T,r')L}. Except under removal \eqn{T} and \eqn{R^*} are independent.
#' 2. A new \eqn{T'} multiplies all coordinates by \eqn{T'/T}. A new \eqn{r'}
#'    multiplies the coefficients by \eqn{\sqrt{r'/r}} and sets the residual SD
#'    to \eqn{T\sqrt{1-r'}}. With a unit variance this is \eqn{\sqrt{c(\psi)}\,\tau'},
#'    and the likelihood takes \eqn{\tau'}.
#' 3. Integrate the share over the angle \eqn{r=\sin^2a}, with
#'    \eqn{dr/da=\sin2a}. For an order \eqn{c} of \eqn{f_{R^*}} at zero the
#'    density of the angle behaves as \eqn{a^{2c-1}}, which is bounded for
#'    \eqn{c\ge1/2} up to a logarithm if both factors of \eqn{R^*} have the order 1/2.
#'    The other end is analogous.
#' 4. Under absorption and removal \eqn{f(T,R^*)} depends on the open terms, whose
#'    concentrations define the strata.
#' 5. Under removal with a closed term the limits are those of `bt_total_budget_line()`, with
#'    \eqn{\tau^2=T^2(1-R^*)}.
#' 6. IWMDE uses the normalized conditional density, as in `bt_total_budget_plan()`.
#'
#' @section What must not change:
#' Hold the division and the directions fixed, not the coefficients.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param budget A `bt_total_budget()`.
#' @param part The total or the share.
#' @param draws Named draws of the coordinates.
#' @param open Open terms.
#' @param log_likelihood Function of draw numbers and moved coordinates.
#' @return A `bt_ordinate_plan()`.
#' @noRd
bt_total_budget_polar <- function(budget, part = c("total", "R2"), draws, open, log_likelihood) {
  part <- match.arg(part)
  .check_open(budget, draws, open)
  if (!is.null(budget$unit_variance)) {
    unit <- .log_unit(budget, draws)
    scaled <- .unit_budget(budget, draws, unit)
    return(bt_total_budget_polar(scaled$budget, part, scaled$draws, open, log_likelihood = function(i, moved) {
      moved[, budget$id] <- .rescale(moved[, budget$id], -unit[i])
      log_likelihood(i, moved)
    }))
  }
  draws <- draws[, budget$ids, drop = FALSE]
  now <- bt_total_budget_draws(budget, draws)
  if (any(now$total <= 0)) .total_stop("Supply draws with a positive total.")
  terms <- names(budget$terms)
  states <- if (is.matrix(open)) open[, terms, drop = FALSE] else matrix(terms %in% open, nrow(draws), length(terms), byrow = TRUE, dimnames = list(NULL, terms))
  if (part == "R2" && (any(rowSums(states) == 0) || any(now$R2 <= 0))) .total_stop("Supply draws with an effect of a term.")
  all <- rowSums(!states) == 0
  removed <- budget$remove & !all
  key <- do.call(paste0, unname(as.data.frame(states + 0L)))
  first <- match(unique(key), key)
  # The prior of the part, or of both parts if they are dependent
  density <- lapply(first, function(i) {
    if (removed[i]) return(.budget_joint_density(budget, terms[states[i, ]]))
    if (part == "total") return(function(total, log_share, log_rest) bt_log_density(budget$total, total))
    share <- .budget_share_density(budget, terms[states[i, ]])
    function(total, log_share, log_rest) share(log_share, log_rest)
  })
  state <- match(key, key[first])
  prior <- function(i, total, log_share, log_rest) {
    out <- numeric(length(i))
    for (s in unique(state[i])) {
      use <- state[i] == s
      out[use] <- density[[s]](total[use], log_share[use], log_rest[use])
    }
    out
  }
  # The prior depends on the concentration of the open terms.
  stratum <- if (!budget$redistribute) signif(drop(states %*% budget$alpha), 12L)
  limits <- c(budget$total$lower, budget$total$upper) * sqrt(1 - c(budget$share$upper, budget$share$lower))
  if (part == "total") {
    # The residual SD of the draw
    left <- draws[, budget$id] / now$total
    log_share <- log(now$R2)
    log_rest <- 2 * log(left)
    return(bt_ordinate_plan(
      proposal = FALSE, x = now$total, lower = ifelse(removed, limits[1L] / left, budget$total$lower),
      upper = ifelse(removed, pmin(budget$total$upper, limits[2L] / left), budget$total$upper), stratum = if (budget$remove) stratum,
      log_kernel = function(i, value) prior(i, value, log_share[i], log_rest[i]) + log_likelihood(i, draws[i, , drop = FALSE] * (value / now$total[i]))
    ))
  }
  lower <- ifelse(budget$redistribute | all, budget$share$lower, ifelse(removed, pmax(0, 1 - (limits[2L] / now$total)^2), 0))
  upper <- ifelse(removed, pmin(budget$share$upper, 1 - (limits[1L] / now$total)^2), budget$share$upper)
  # The angle with R2 = sin(u)^2 has a bounded density for shapes above 1/2.
  angle <- function(share) asin(sqrt(pmin(1, pmax(0, share))))
  log_kernel <- function(i, u, log_share = pmax(2 * log(sin(u)), -700), log_rest = pmax(2 * log(cos(u)), -700)) {
    moved <- draws[i, , drop = FALSE] * (sin(u) / sqrt(now$R2[i]))
    moved[, budget$id] <- now$total[i] * cos(u)
    prior(i, now$total[i], log_share, log_rest) + log_likelihood(i, moved)
  }
  plan <- bt_ordinate_plan(
    proposal = FALSE, x = angle(now$R2), lower = angle(lower), upper = angle(upper), stratum = stratum,
    log_kernel = function(i, u) log_kernel(i, u) + log(pmax(sin(2 * u), .Machine$double.xmin)),
    inverse = function(i, at) {
      inside <- at >= lower[i] & at <= upper[i]
      u <- angle(at)
      # The density has its limit at both ends.
      at <- pmin(1, pmax(0, at))
      list(value = u, log_jacobian = ifelse(inside, 0, -Inf), log_kernel = log_kernel(i, u, log(at), log1p(-at)))
    }
  )
  plan$display <- now$R2
  plan$limits <- list(lower = lower, upper = upper)
  plan
}

# The interval around zero in which a + b x + c x^2 is not negative, for rows
# (a, b, c) that are not negative at zero
# See bt_total_budget_line() for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Density of the share of a set of open terms
#'
#' @section Model and estimand of the share of the open terms:
#' The density of \eqn{R^*=U/T_*^2} in `bt_total_budget()` given the open terms \eqn{S}.
#'
#' @section Derivation:
#' 1. Without closed terms or under redistribution \eqn{R^*=R}.
#' 2. Under absorption \eqn{R^*=RX} with
#'    \eqn{X=\sum_{j\in S}\phi_j\sim\mathrm{Beta}(a,b)}, where \eqn{a} and \eqn{b} are
#'    the sums of the concentrations of the open and closed terms. \eqn{X}
#'    and \eqn{R} are independent, so that
#'    \deqn{f(r)=\int_{r/R_u}^{\min(1,r/R_l)}f_R(r/x)\,\frac{x^{a-2}(1-x)^{b-1}}{\mathrm B(a,b)}\,dx}
#'    for \eqn{R\in(R_l,R_u)}. Under removal see `.removed_density()`. `exact()` uses the trapezoidal rule in a stretched
#'    logit of the position of \eqn{x} between its limits.
#' 3. With the order \eqn{c} of \eqn{f_R} the leading term for small \eqn{r} is
#'    \eqn{r^{\min(a,c)-1}}, times \eqn{\log(1/r)} for \eqn{a=c}. Below
#'    \eqn{\log r=-40} `tail()` extrapolates with \eqn{r^{a-1}} and \eqn{r^{c-1}}, or
#'    with \eqn{r^{a-1}} and \eqn{r^{a-1}\log(1/r)}, and coefficients from two values.
#'    Other terms, some with a logarithm, are smaller by a power of \eqn{r}.
#' 4. For a share between zero and one a spline of the log density in the logit of
#'    \eqn{r} replaces repeated integration.
#'
#' @section What must not change:
#' Use logarithms of both \eqn{r} and \eqn{1-r}. Either can be too small for the
#' difference from one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-total-budget.R`
#' * `maths/checks/total-budget.py`
#'
#' @param budget A `bt_total_budget()`.
#' @param open Names of the open terms.
#' @return A function of the logarithms of the share and of the rest.
#' @noRd
.budget_share_density <- function(budget, open) {
  closed <- setdiff(names(budget$terms), open)
  share <- budget$share
  if (budget$remove && length(closed)) {
    density <- .removed_density(budget, open)
    return(function(log_r, log_rest) density(NULL, log_r, log_rest))
  }
  if (budget$redistribute || !length(closed)) {
    return(function(log_r, log_rest) {
      r <- exp(log_r)
      # The logarithm can move a limit by a rounding error.
      inside <- r >= share$lower * (1 - 1e-14) & r <= share$upper * (1 + 1e-14)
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
  # Extrapolate the density of a small share by two powers, one for each factor, or by
  # a power and its product with a logarithm for equal powers. Two values, at the
  # logarithms -40 and -30, determine their coefficients.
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
  last <- .order_at_one(share)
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

# The joint log density of the realized total and share given the open terms, as a function
# of the total and the logarithms of the share and of the rest. Without open terms it
# is the density of the total, which is the residual SD.
# See bt_total_budget_density() for the model and derivation.
.budget_joint_density <- function(budget, open) {
  if (budget$remove && length(open) < length(budget$terms)) {
    return(if (length(open)) .removed_density(budget, open) else .removed_residual(budget))
  }
  if (!length(open)) return(function(total, log_r, log_rest) bt_log_density(budget$total, total))
  share <- .budget_share_density(budget, open)
  function(total, log_r, log_rest) bt_log_density(budget$total, total) + share(log_r, log_rest)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint density of the realized total and share if closed terms remove their shares
#'
#' @section Model and estimand of the realized total and share under removal:
#' In `bt_total_budget()` with removal let \eqn{S} be the open terms and \eqn{S^c} the closed ones,
#' both not empty. Return the density of \eqn{(T_*,R^*)} with \eqn{T_*^2=U+\tau^2} and
#' \eqn{R^*=U/T_*^2}, or the density of \eqn{R^*} alone.
#'
#' @section Derivation:
#' 1. \eqn{X=\sum_{j\in S}\phi_j\sim\mathrm{Beta}(a,b)} with the sums \eqn{a} and \eqn{b} of the
#'    concentrations of \eqn{S} and \eqn{S^c} is independent of \eqn{(T,R)}, and
#'    \eqn{U=T^2RX}, \eqn{\tau^2=T^2(1-R)}.
#' 2. Given \eqn{X=x} and \eqn{(T_*,R^*)=(t,r)}, let \eqn{k=1-r+r/x}. Then \eqn{T=t\sqrt k} and
#'    \eqn{R=\rho=r/(xk)}, with the Jacobian
#'    \eqn{|\partial(T,R)/\partial(t,r)|=\sqrt k\cdot1/(xk^2)}. Hence
#'    \deqn{f(t,r)=\int_0^1f_T(t\sqrt k)f_R(\rho)\,\frac{k^{-3/2}}{x}\,\frac{x^{a-1}(1-x)^{b-1}}{\mathrm B(a,b)}\,dx,\qquad f(r)=\int_0^1f_R(\rho)\,\frac{1}{xk^2}\,\frac{x^{a-1}(1-x)^{b-1}}{\mathrm B(a,b)}\,dx.}
#' 3. The limits of \eqn{x} follow from those of \eqn{R} and \eqn{T}:
#'    \eqn{\rho\le R_u} for \eqn{x\ge r(1-R_u)/(R_u(1-r))}, \eqn{\rho\ge R_l} for
#'    \eqn{x\le r(1-R_l)/(R_l(1-r))}, \eqn{t\sqrt k\le T_u} for \eqn{x\ge r/(T_u^2/t^2-1+r)} and
#'    \eqn{t\sqrt k\ge T_l} for \eqn{x\le r/(T_l^2/t^2-1+r)} if the denominator is positive. Components
#'    of a mixture prior of \eqn{T} have limits of their own.
#' 4. Use the trapezoidal rule in the logit \eqn{u} of the position of \eqn{x} between its limits.
#'    The integrand changes at \eqn{x} near \eqn{r} and near one and is a power between and
#'    beyond them, so that the nodes have equal steps from below \eqn{\log r} to zero and then
#'    increasing ones. The step resolves the narrowest factor.
#' 5. At \eqn{r=0} the order of the density is the smaller of \eqn{a} and the order of \eqn{f_R}, at
#'    \eqn{r=1} it is the order of \eqn{f_R} at one.
#'
#' @section What must not change:
#' \eqn{T_*} and \eqn{R^*} are dependent in general. Integrate the share of the closed terms instead of
#' setting it to a value.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' * `tests/testthat/test-total-budget.R`
#' * `maths/checks/total-budget.py`
#'
#' @param budget A `bt_total_budget()`.
#' @param open Names of the open terms.
#' @return A function of the total, or `NULL` for the share alone, and of the logarithms of the
#'   share and of the rest.
#' @noRd
.removed_density <- function(budget, open) {
  share <- budget$share
  a <- sum(budget$alpha[open])
  b <- sum(budget$alpha[setdiff(names(budget$terms), open)])
  one <- .order_at_one(share)
  orders <- c(a, if (share$lower > 0) Inf else bt_zero_order(share))
  spread <- diff(stats::qlogis(bt_quantile(share, c(.25, .75)))) / 1.35
  over_part <- function(law, total, log_r, log_rest) {
    width <- if (is.null(law)) Inf else 2 * .log_spread(law)
    step <- min(.5, .4 / sqrt(1 / spread^2 + (a + b) / 4 + 1 / width^2))
    odds <- exp(log_r - log_rest)
    lower <- if (share$upper < 1) odds * (1 - share$upper) / share$upper else numeric(length(odds))
    upper <- if (share$lower > 0) pmin(1, odds * (1 - share$lower) / share$lower) else rep(1, length(odds))
    if (!is.null(law) && law$upper < Inf) lower <- pmax(lower, exp(log_r) / pmax((law$upper / total)^2 - exp(log_rest), 0))
    if (!is.null(law) && law$lower > 0) {
      rest <- (law$lower / total)^2 - exp(log_rest)
      upper <- pmin(upper, ifelse(rest > 0, exp(log_r) / rest, 1))
    }
    out <- rep(-Inf, length(log_r))
    start <- 8 * floor(log_r / 8)
    for (from in unique(start)) {
      v <- seq(from - 18 / min(1, a + one), 10 * asinh(1.8 / min(1, b)) + step, by = step)
      node <- ifelse(v < 0, v, 10 * sinh(v / 10))
      log_p <- stats::plogis(node, log.p = TRUE)
      log_q <- stats::plogis(-node, log.p = TRUE)
      log_weight <- log(step) + ifelse(v < 0, 0, log(cosh(v / 10))) + log_p + log_q
      rows <- which(start == from & upper > lower)
      for (i in split(rows, ceiling(seq_along(rows) * length(v) / 1e6))) {
        size <- upper[i] - lower[i]
        log_x <- .log_add(log(lower[i]), outer(log(size), log_p, "+"))
        log_y <- .log_add(log1p(-upper[i]), outer(log(size), log_q, "+"))
        log_m <- .log_add(log_r[i], log_x + log_rest[i])
        log_k <- log_m - log_x
        value <- .share_log_density(share, log_r[i] - log_m, log_x + log_rest[i] - log_m) + (a - 2) * log_x + (b - 1) * log_y - lbeta(a, b) +
          if (is.null(law)) -2 * log_k else {
            at <- .inside(law, as.vector(total[i] * exp(log_k / 2)))
            matrix(bt_log_density(law, at), length(i)) - 1.5 * log_k
          }
        out[i] <- log(size) + .log_row_sums(sweep(value, 2L, log_weight, "+"))
      }
    }
    out
  }
  function(total, log_r, log_rest) {
    # The limits at the ends of the share
    ends <- cbind(log_r == -Inf, log_rest == -Inf)
    order <- c(min(orders) - (orders[1L] == orders[2L]) * 1e-8, one)
    log_r <- pmax(log_r, -700)
    log_rest <- pmax(log_rest, -700)
    out <- if (is.null(total)) over_part(NULL, NULL, log_r, log_rest) else {
      .log_row_sums(.mixture_terms_density(budget$total, function(law) over_part(law, total, log_r, log_rest)))
    }
    for (side in 1:2) if (order[side] != 1) out[ends[, side] & out > -Inf] <- if (order[side] > 1) -Inf else Inf
    if (!is.null(total)) out[total < 0] <- -Inf
    out
  }
}

# The density of the residual SD if the shares of the terms leave the model, as a function of it
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Density of the residual SD without open terms under removal
#'
#' @section Model and estimand of the residual SD under removal:
#' In `bt_total_budget()` with removal, return the density of \eqn{\tau=T\sqrt{1-R}}.
#'
#' @section Derivation:
#' 1. \eqn{T} and \eqn{R} are independent, so that
#'    \deqn{f(\tau)=\int f_R(\rho)\,(1-\rho)^{-1/2}f_T\{\tau(1-\rho)^{-1/2}\}\,d\rho.}
#' 2. \eqn{T\in(T_l,T_u)} limits \eqn{1-\rho} to
#'    \eqn{(\tau^2/T_u^2,\tau^2/T_l^2)}. Use the trapezoidal rule in the logit of the
#'    position of \eqn{1-\rho} between its limits, with nodes as in `.removed_density()`. The
#'    second change of the integrand is at \eqn{1-\rho} near \eqn{(\tau/m)^2} for the median \eqn{m} of \eqn{T}.
#' 3. At \eqn{\tau=0} the order of the density is the smaller of the order of \eqn{f_T} and twice the order
#'    \eqn{o} of \eqn{f_R} at one. Return the limit, which is \eqn{f_T(0)\mathrm E(1-R)^{-1/2}}
#'    if \eqn{f_T} has the order one and \eqn{2o>1}. It is also finite if \eqn{2o=1} and the order of
#'    \eqn{f_T} is above one, and infinite if both orders are one. The value at a negligible
#'    \eqn{\tau} replaces a finite limit.
#'
#' @section What must not change:
#' The same density applies to every set of open terms.
#'
#' @section Decisions:
#' `2026-12-31-heterogeneity-prior-is-the-total`
#'
#' @section Checks:
#' `tests/testthat/test-total-budget.R`
#'
#' @param budget A `bt_total_budget()`.
#' @return A function of the residual SD.
#' @noRd
.removed_residual <- function(budget) {
  share <- budget$share
  one <- .order_at_one(share)
  zero <- if (share$lower > 0) 1 else min(1, bt_zero_order(share))
  spread <- diff(stats::qlogis(bt_quantile(share, c(.25, .75)))) / 1.35
  over_share <- function(law, tau) {
    step <- min(.5, .4 / sqrt(1 / spread^2 + 1 / (2 * .log_spread(law))^2))
    lower <- pmax(1 - share$upper, (tau / law$upper)^2)
    upper <- pmin(1 - share$lower, if (law$lower > 0) (tau / law$lower)^2 else rep(1, length(tau)))
    out <- rep(-Inf, length(tau))
    use <- upper > lower
    start <- pmin(0, 8 * floor(2 * log(tau / bt_quantile(law, .5)) / 8))
    for (from in unique(start[use])) {
      v <- seq(from - 18 / min(1, one), 10 * asinh(1.8 / zero) + step, by = step)
      node <- ifelse(v < 0, v, 10 * sinh(v / 10))
      log_p <- stats::plogis(node, log.p = TRUE)
      log_q <- stats::plogis(-node, log.p = TRUE)
      log_weight <- log(step) + ifelse(v < 0, 0, log(cosh(v / 10))) + log_p + log_q
      rows <- which(use & start == from)
      for (i in split(rows, ceiling(seq_along(rows) * length(v) / 1e6))) {
        size <- upper[i] - lower[i]
        log_rest <- .log_add(log(lower[i]), outer(log(size), log_p, "+"))
        log_r <- .log_add(log1p(-upper[i]), outer(log(size), log_q, "+"))
        at <- .inside(law, as.vector(tau[i] * exp(-log_rest / 2)))
        value <- .share_log_density(share, log_r, log_rest) - log_rest / 2 + matrix(bt_log_density(law, at), length(i))
        out[i] <- log(size) + .log_row_sums(sweep(value, 2L, log_weight, "+"))
      }
    }
    out
  }
  least <- 1e-100 * bt_quantile(budget$total, .5)
  orders <- c(bt_zero_order(budget$total), 2 * one)
  function(total, log_r, log_rest) {
    at <- unique(total)
    out <- rep(-Inf, length(at))
    if (any(at >= 0)) out[at >= 0] <- .log_row_sums(.mixture_terms_density(budget$total, function(law) over_share(law, pmax(at[at >= 0], least))))
    if (min(orders) != 1 || all(orders == 1)) out[at == 0] <- if (min(orders) > 1) -Inf else Inf
    out[match(total, at)]
  }
}

# The density of a prior can be infinite at its limits, and values near them can be
# rounded to them.
.inside <- function(law, x) pmin(law$upper * (1 - .Machine$double.eps), pmax(law$lower * (1 + .Machine$double.eps), x))

# One column of weighted log densities for every component of a prior
.mixture_terms_density <- function(law, density) {
  laws <- .mixture_laws(law)
  weight <- if (inherits(law, "bt_mixture")) law$probability else 1
  do.call(cbind, lapply(seq_along(laws), function(k) log(weight[k]) + density(laws[[k]])))
}

# The spread of the logarithm of a positive quantity
.log_spread <- function(law) diff(log(bt_quantile(law, c(.25, .75)))) / 1.35

.log_add <- function(x, y) {
  # 'x' has one value for every row of 'y'.
  x <- matrix(x, nrow(y), ncol(y))
  high <- pmax(x, y)
  low <- pmin(x, y)
  high + ifelse(low == -Inf, 0, log1p(exp(low - high)))
}

.log_row_sums <- function(x) {
  peak <- x[cbind(seq_len(nrow(x)), max.col(x, "first"))]
  ifelse(peak == -Inf, -Inf, peak + log(rowSums(exp(x - peak))))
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
