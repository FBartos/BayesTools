# Declare the joint sampler of a regression with a reduced likelihood, which is
# Gaussian, possibly given latent variables. It draws the design coefficients, their gates and
# prior scales, an optional R-squared budget and the residual SD from their
# conditional posterior given all other parameters.
#
# Coefficients with a normal, t or shrinkage prior, gated or not, are
# integrated out while their gates and scales are drawn. Other ungated
# coefficients with a direct prior have a step of their own, and all
# remaining ones keep their separate samplers. 'coefficients' states the
# multiplier of each coefficient, a number or the name of the residual SD.
# 'loadings' describes the SDs of random effects with priors of their own.
# With the 'program' of the model, the residual SD keeps its own sampler when
# it scales anything else.
# A likelihood with several predictors has one sampler for each 'predictor'.
# That of the first also draws the thresholds of ordered categories, and the
# positive parameters without a predictor that 'positive' names, by default
# all of them with the 'program' and none without it.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior updates for a reduced regression
#'
#' Declares the conditional updates and the graph coordinates they own.
#'
#' @section Model and estimand of the Gaussian sampler:
#' Condition on the graph nodes outside the declaration. With Gaussian or augmented
#' rows, use the integrated likelihood of `bt_gaussian()` or `bt_latent_gaussian()`
#' times the declared joint prior of the coefficients, variances, indicators and any
#' shape. With several predictors use the conditional row likelihood of `bt_rows()`.
#' The target is the joint posterior, including the gate probabilities.
#'
#' @section Derivation:
#' 1. Bind each coefficient, covariance row and gate to one owner. `.sampler_budget()`
#'    records the prior in log amounts. `.sampler_normal()` supplies the conditionally
#'    Gaussian coordinates and `.sampler_direct()` the remaining direct priors.
#' 2. With one latent sweep and no joint gate weights, redistribution or internal
#'    correlation update, `.sampler_components()` can assign one random half to
#'    `component_step()`. Otherwise the ordinary updates keep ownership.
#' 3. For an ungated Bernoulli model with a direct normal intercept and one random
#'    intercept, require scalar directional maps for every fixed unit and no separate
#'    scales or direct coefficients. `joint_coefficients()` then has one inverse length
#'    map per coefficient.
#' 4. `ReducedSampler::update()` restores graph coordinates after
#'    the sweep. Its working proposal runs the forward or reverse sequence with equal
#'    probability before correcting the likelihood.
#'
#' @section What must not change:
#' Preserve the joint gate law, factor maps and scale units. The latent update uses the
#' augmentation described by `bt_latent_gaussian()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' `maths/checks/variance-components.py` and
#' `tests/testthat/test-variance-components.R`.
#'
#' @name bt_gaussian_sampler
#' @noRd
NULL
#' Sample the coefficients of a reduced Gaussian model jointly
#'
#' Declare a joint sampler of the coefficients, their inclusion, their prior
#' scales and the residual standard deviation of a regression with the
#' likelihood of \code{\link{bt_gaussian}}, \code{\link{bt_latent_gaussian}} or
#' \code{\link{bt_rows}}.
#'
#' @param model A model compiled by \code{\link{bt_regression}} with a
#'   `gaussian` argument.
#' @param coefficients Named list with the multiplier of each prior coordinate
#'   outside the budget, a number or the name of the residual standard
#'   deviation. For a linear predictor of [bt_rows()], a coefficient can
#'   also be the `"log(shape)"`, `"logit(zi)"` or `"log(nu - 1)"` of a
#'   parameter with a prior of its own, as an intercept can. Coordinates that are not
#'   listed keep their own samplers. By
#'   default the multipliers declared with the priors.
#' @param loadings Standard deviations of random effects outside the budget, as
#'   a list named by their prior IDs. Each is a list of the `rows` of the
#'   matrices of loadings that are proportional to it, as in `list(g = 1:2)`
#'   for a random term `g`, and of its `multiplier`, a number (1 by
#'   default) or the name of the residual standard deviation.
#' @param budget An R-squared budget as a list of `r2`, `parts` and
#'   `units`; see Details.
#' @param sd Prior ID of the residual standard deviation. It may be supplied
#'   when it scales only the coefficients and loadings of the sampler. Binomial
#'   and count models have none.
#' @param sweeps Positive integer number of joint updates per iteration.
#' @param correlations Random terms with a single correlation parameter, such as
#'   `cs` and `ar` structures, named by the prior IDs of these
#'   correlations. For a reduced likelihood the sampler must also cover
#'   `sd` and all loadings of the term through a budget unit or its SDs.
#'   For [bt_rows()] the sampler can update correlations together with
#'   the group effects. The gate that includes the correlations of a term, from
#'   [bt_correlation_factor()], can be another name.
#' @param program Optional \code{\link{bt_program}} of the model. It then keeps
#'   `sd` out of the sampler when this scales anything else or has another
#'   kind of prior.
#' @param predictor The parameter of a \code{\link{bt_rows}} likelihood whose linear
#'   predictor this sampler updates.
#' @param positive Names of positive parameters of a \code{\link{bt_rows}}
#'   likelihood without a predictor, such as `"phi"`, that this sampler draws
#'   on the log scale. By default all of them with the `program` and none
#'   without it. Those that share their prior coordinate with other parts of the
#'   model, have a gate or a mixture prior, or a monitored sparse Beta logit,
#'   keep their own samplers.
#'
#' @details
#' Coefficients with an untruncated normal, t, Cauchy or Laplace prior, the
#' shrinkage priors of [prior_regularized()] without a slab,
#' [prior_g()] and centered factor priors are integrated out of the
#' likelihood while their gates and prior scales are drawn. The coefficients
#' then follow from their joint normal conditional distribution. A gated
#' coefficient needs a point null at zero. Other coefficients that are always
#' included and have a direct prior are updated one at a time. All remaining
#' coefficients keep their own samplers. A gated standard deviation of random
#' effects is updated here and its gate separately.
#'
#' A budget has the prior ID `r2` of the full R-squared with an
#' untruncated beta prior, the prior IDs `parts` of its partition (one
#' gamma amount of rate one per unit, or the beta ratios of a stick-breaking
#' partition, one fewer than the units), and one list per unit in
#' `units`. Let \eqn{W = r/(1-r)} for the full R-squared \eqn{r}, and let
#' unit \eqn{j} receive the variance \eqn{v_j = W\phi_j} in units of the
#' residual variance \eqn{\sigma^2}, which is one for binomial and count models. A unit
#' has a fixed part, a random part, or both. Its list has the fields
#' \describe{
#' \item{`share`}{prior ID of the beta fraction of the fixed part, for a
#' unit with both parts.}
#' \item{`coefficients`}{prior IDs of the standard normal coordinates
#' \eqn{z} of the fixed part.}
#' \item{`columns`, `map`}{the design columns of the term and a
#' matrix \eqn{T} with one row per column, such that their coefficients are
#' \eqn{\sigma\sqrt{f}\,Tz/|z|} for the fixed variance \eqn{f}.}
#' \item{`kernel`}{`TRUE` to use the variance allocation for
#' coefficients \eqn{\sigma\sqrt{f}\,Tz}, whose coordinate \eqn{z} has a
#' normal or Laplace prior with mean zero and variance one. Use one
#' positive diagonal multiplier per coordinate. Several units may have
#' the same gate.}
#' \item{`curve`}{A second coefficient block for a penalized smooth,
#' with `coefficients`, `columns`, a diagonal `map` and an optional
#' `gate`. It occupies the random part instead of `random` and `rows`.}
#' \item{`gate`}{inclusion key of the coordinates.}
#' \item{`fixed`}{`TRUE` for the fixed part of an excluded term,
#' which has no coordinates.}
#' \item{`random`}{inclusion keys of the random part, `TRUE` when it
#' is always present, or `FALSE` when it never is.}
#' \item{`rows`}{rows of the matrices of loadings, a list by random term,
#' that are proportional to the square root of the random variance.}
#' }
#'
#' A closed gate removes a part of the budget from the likelihood and leaves
#' the prior of all variances unchanged. When the budget also has
#' `redistribute = TRUE`, the units with an included part divide the whole \eqn{W}
#' instead, in proportion to their shares, and the only included part of a unit has its whole
#' share. Coefficients whose prior variance is a
#' part of the budget are integrated out like those with their own priors. Given the other parts, any other fixed
#' part is drawn together with its gate and the direction of its coefficients from
#' fresh candidates weighted by the exact conditional density. The random parts
#' and the residual standard deviation have slice updates.
#'
#' For a latent logistic or count likelihood with two or three nested random
#' intercepts, the budget can also declare \code{components}. Its \code{unit}
#' is the index of the random variance shared by the intercepts, its
#' \code{scale} the multiplier of their standard deviations and its
#' \code{weights} the prior IDs of the beta ratios of their uniform Dirichlet
#' partition, in the order of the random terms. With one sweep, no
#' redistribution and no joint gate weights, the sampler draws each variance
#' with its inclusion indicator, integrating over the group effects. The
#' intercepts must either all be compulsory or have independent inclusion
#' probabilities of one half. During Poisson adaptation the sampler updates
#' the shares and indicators separately before the shared variance. The
#' joint steps begin before burn-in. For one random intercept and one slope, the
#' slope unit may instead have \code{weights = character()} and a gate with
#' prior probability one half. Its loading row keeps the current correlation
#' when the variance and gate change.
#'
#' For a negative binomial model with one of the nested intercepts per
#' observation, \code{components} can include \code{observation = TRUE}.
#' With an inverse gamma shape prior and an ungated, untruncated normal
#' intercept on the predictor scale, a Metropolis step exchanges variance between the observation effect
#' and the reciprocal shape, allowing its indicator to change. The likelihood
#' includes the proposed intercept and observation effects.
#'
#' In a Bernoulli regression without inclusion indicators, with one random
#' intercept, a direct untruncated normal prior on the intercept and one coefficient
#' per fixed budget unit, a joint Metropolis step uses the Gaussian
#' likelihood with group effects integrated out. The step that rescales
#' the budget also moves the intercept.
#'
#' With one observation per random effect, unit loadings and observation
#' weights of one, data determine the residual variance \eqn{\sigma^2}, the variance
#' \eqn{\tau^2} of an exchangeable block and its correlation \eqn{\rho} only
#' through \eqn{\sigma^2 + \tau^2} and \eqn{\tau^2\rho}. If the sampler updates
#' the residual standard deviation, each such correlation also has a slice update
#' along the curve on which these two values and the coefficients are constant.
#' The update evaluates the likelihood, so that it is valid for other loadings
#' and weights too. A declaration that
#' does not reproduce the coefficients and loadings of the model stops the fit.
#'
#' @returns A declaration for \code{\link{bt_fit}}, supplied as
#' `samplers = list(gaussian = declaration)`. Its element `nodes`
#' names the JAGS nodes that the sampler updates, and `coefficients`,
#' `loadings` and `correlations` the prior IDs that it accepted.
#' `call` records settings and `plan` the compiled update. A model in which it accepts
#' none signals an error of class `BayesTools_sampler_unavailable`.
#'
#' @seealso \code{\link{bt_r2_orbit}} for budgets with other likelihoods.
#'
#' @examples
#' d <- data.frame(x = rnorm(30), z = rnorm(30))
#' design <- bt_design(~ x + z, d)
#' model <- bt_regression(design, character(), list(),
#'   list(intercept = prior("normal", list(0, 2)), slopes = prior_g(sigma = 1)),
#'   nulls = list(x = prior("point", list(0)), z = prior("point", list(0))),
#'   gaussian = list(likelihood = bt_gaussian(design, d$x + rnorm(30)), sd = "1"))
#' joint <- bt_gaussian_sampler(model)
#' joint$nodes
bt_gaussian_sampler <- function(model, coefficients = NULL, loadings = NULL, budget = NULL, sd = NULL, sweeps = 1L, correlations = NULL,
                                program = NULL, predictor = NULL, positive = NULL) {
  fail <- function(message) .model_stop(message, "BayesTools_sampler_declaration_error")
  if (!inherits(model, "bt_model") || !is.environment(model) || !environmentIsLocked(model) ||
      is.null(model$reduced)) {
    fail("Supply a compiled regression with an integrated Gaussian likelihood.")
  }
  if (!.draw_integer(sweeps, 1L)) fail("Use a positive number of sweeps.")
  predictors <- model$reduced$predictors
  whole <- model
  model <- .predictor_view(model, predictor, fail)
  own <- if (is.null(model$reduced$predictor)) 0L else model$reduced$predictor
  latent <- !own && model$reduced$family != "gaussian"
  if (!is.null(sd) && identical(model$reduced$sd, "1")) fail("This likelihood has no residual SD.")
  if (!is.null(program) && !inherits(program, "bt_program")) fail("Supply the program of the model.")
  joints <- Filter(function(joint) !is.null(joint$stride), .gate_priors(model))
  # Positions of the coordinates in the sampler group
  group <- new.env()
  group$nodes <- character()
  group$add <- function(node) {
    if (node %in% group$nodes) fail("A coordinate has two declarations.")
    group$nodes <- c(group$nodes, unname(node))
    length(group$nodes)
  }
  group$shared <- function(node) if (node %in% group$nodes) match(node, group$nodes) else group$add(node)
  # The position of a coordinate with a direct prior, and this prior
  group$claim <- function(id, gate = NULL) {
    transformed <- inherits(model$priors[[id]], "bt_correlation")
    node <- if (is.null(gate)) paste0(model$bindings[id], if (transformed) "Primitive") else names(Filter(function(s) identical(s$id, id) && !is.null(s$law), model$sites))
    site <- if (length(node) == 1L && !is.na(node)) model$sites[[node]]
    if (is.null(site) || !identical(site$id, id) || !identical(site$gate, gate) || site$node %in% group$nodes) {
      fail(paste("Coordinate", id, "must have one direct prior."))
    }
    list(at = group$add(site$node), law = site$law)
  }
  # A Beta variable, on the logit scale when a shape is small
  group$logit <- integer()
  group$beta <- function(id) {
    if (id %in% names(model$logit_nodes)) {
      law <- model$priors[[id]]
      group$logit <- c(group$logit, group$add(model$logit_nodes[[id]]))
    } else law <- group$claim(id)$law
    if (!identical(law$distribution, "beta") || law$lower != 0 || law$upper != 1) {
      fail(paste("Coordinate", id, "needs an untruncated Beta prior."))
    }
    c(law$parameters$alpha, law$parameters$beta)
  }
  # The sampler reads the table of the joint prior of its gates.
  group$bit <- function(gate) {
    joint <- Filter(function(prior) gate %in% prior$gates, joints)
    if (!length(joint)) return(0L)
    if (is.null(group$joint)) group$joint <- joint[[1L]]
    if (!identical(group$joint$gates, joint[[1L]]$gates)) fail("The gates of one joint sampler have several joint priors.")
    match(gate, group$joint$gates)
  }

  variance <- if (!is.null(budget)) .sampler_budget(model, budget, group, fail)
  owned <- variance$columns
  multipliers <- .sampler_multipliers(model, coefficients, setdiff(seq_along(model$design$ids), owned), fail)
  linked <- vapply(multipliers, .is_sampler_link, NA)
  normal <- .sampler_normal(model, multipliers[!linked], group, variance$cells)
  direct <- Map(c, .sampler_direct(model, multipliers[!linked & !names(multipliers) %in% normal$ids], group), .sampler_linked(model, multipliers[linked], own, group))
  spreads <- .sampler_spreads(model, loadings, group, fail)
  sd_at <- 0L
  sd_power <- 1
  if (!is.null(program) && !is.null(sd) && !.sampler_direct_sd(model, sd)) sd <- NULL
  if (!is.null(sd) && !identical(sd, model$reduced$sd)) fail("The residual SD of the likelihood is another quantity.")
  if (!is.null(sd)) {
    # An inverse gamma or inverse chi SD is a function of its precision.
    law <- if (is.character(sd) && length(sd) == 1L) model$priors[[sd]]
    if (isTRUE(law$distribution %in% c("invgamma", "invchi")) && !sd %in% names(model$nulls)) {
      sd_at <- group$add(.law_node(model$bindings[[sd]], law$distribution))
      sd_power <- .sampler_power(law)
    } else sd_at <- group$claim(sd)$at
  }
  if (anyDuplicated(unlist(lapply(c(variance$units, spreads), `[[`, "loadings")))) {
    fail("Give each row of a covariance factor one SD.")
  }
  # The gates of correlations
  correlated <- intersect(names(correlations), names(model$gates))
  blocks <- .sampler_correlations(model, correlations[!names(correlations) %in% correlated], variance$units, spreads, if (own) "effects" else if (sd_at > 0L) "sd" else "none", group, fail)
  accepted <- c(setdiff(normal$ids, vapply(variance$cells, `[[`, "", "id")), model$design$ids[direct$column])
  if (!is.null(program) && sd_at > 0L) {
    scaled <- unlist(lapply(c(variance$units, spreads), `[[`, "loadings"))
    other <- c(model$reduced$coefficients[!model$design$ids %in% c(accepted, model$design$ids[owned])],
               model$reduced$loadings[!seq_along(model$reduced$loadings) %in% scaled])
    # Other monitored names can depend on the SD.
    known <- c(names(model$priors), unlist(model$bindings[names(model$priors)], use.names = FALSE))
    if (.program_depends(program, other, sd, known)) return(bt_gaussian_sampler(whole, coefficients, loadings, budget, NULL, sweeps, correlations, predictor = predictor))
  }
  gates <- integer()
  if (own) {
    # The group effects are integrated out for their gates as well.
    nodes <- unique(unlist(c(lapply(variance$units, `[[`, "random_gates"), lapply(spreads, `[[`, "gate"), model$gates[correlated])))
    gates <- vapply(nodes, group$shared, 0L, USE.NAMES = FALSE)
  }
  thresholds <- model$reduced$thresholds
  thresholds <- if (is.character(thresholds) && all(vapply(thresholds, function(id) {
    site <- if (id %in% names(model$priors)) model$sites[[model$bindings[[id]]]]
    !is.null(site) && identical(site$id, id) && is.null(site$gate) && !id %in% unlist(model$aliases)
  }, NA))) vapply(unname(thresholds), function(id) group$claim(id)$at, 0L) else integer()
  positive <- .sampler_positive(model, positive, unlist(lapply(predictors, `[`, c("coefficients", "loadings")), use.names = FALSE), program, group)
  if (!length(group$nodes) && !(own && model$reduced$effects)) {
    .model_stop("No parameter of this model has a joint sampler.", c("BayesTools_sampler_unavailable", "BayesTools_sampler_declaration_error"))
  }
  components <- if (latent && sweeps == 1L && !length(joints) && !length(blocks) && !isTRUE(variance$redistribute)) {
    .sampler_components(model, budget, variance, normal, group, fail)
  }
  # A Bernoulli random-intercept model with one coefficient per
  # directional budget unit and a direct normal intercept.
  joint_beta <- isTRUE(model$reduced$bernoulli_intercept) && sweeps == 1L && !length(model$gates) &&
    !isTRUE(variance$redistribute) && .sampler_intercept(model, normal) &&
    !length(spreads) && !length(direct$column) && !length(variance$cells) &&
    length(model$design$ids) > 1L && length(variance$units) == length(model$design$ids) &&
    sum(vapply(variance$units, `[[`, NA, "random")) == 1L &&
    all(vapply(variance$units, function(u) {
      if (u$random) !u$fixed && identical(u$loadings, 1L) else
        length(u$columns) == 1L && length(u$map) == 1L && u$map != 0
    }, NA))
  shape <- model$reduced$shape
  shape_at <- if (is.null(shape)) 0L else .sampler_shape(model, shape, group)
  # The latent variables come last.
  latent <- if (latent) group$add("btLatent") else 0L
  for (gate in names(model$gates)[model$gates %in% group$nodes]) group$bit(gate)
  joint <- group$joint
  effects <- if (own && model$reduced$effects) group$add(paste0("btEffect", own)) else 0L
  list(nodes = group$nodes,
       coefficients = accepted, loadings = names(spreads), correlations = names(blocks),
       call = c(list(coefficients = coefficients, loadings = loadings, budget = budget, sd = sd, sweeps = sweeps,
                     correlations = correlations), if (own) list(predictor = predictor), if (length(positive$at)) list(positive = names(positive$at))),
       plan = list(joint = joint_beta, components = components, total = variance$total, sticks = isTRUE(variance$sticks), logit = as.integer(group$logit), redistribute = isTRUE(variance$redistribute), units = variance$units, normal = normal$plan,
                   direct = direct, spreads = unname(spreads), correlations = unname(blocks), sd = sd_at, sd_power = sd_power, shape = shape_at, latent = latent, predictor = as.integer(own), effects = effects, gates = as.integer(gates), thresholds = as.integer(thresholds), positive = lapply(positive, unname), sweeps = as.integer(sweeps),
                   table = as.numeric(joint$probability),
                   table_stride = as.integer(joint$stride), table_gates = as.character(unname(model$gates[joint$gates]))))
}

# The variance of a random slope or of a unit divided among nested
# intercepts. Every component has its own optional inclusion indicator.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Ownership of a random variance
#'
#' @section Model and estimand of ownership of a random variance:
#' In a latent logistic or count likelihood with fixed row augmentation, a random
#' budget half scales a single gated slope or a uniform partition across two or three
#' nested intercepts. Target the conditional posterior given the other coefficients and
#' correlations.
#'
#' @section Derivation:
#' 1. `bt_gaussian_sampler()` admits one sweep without redistribution, joint gate
#'    weights or correlation updates. Read the ordered loading rows from the declared
#'    unit. A slope owns both entries of row two of a two-axis factor.
#' 2. For \eqn{m} intercepts the conditional remainder shares of a uniform Dirichlet
#'    have independent \eqn{\mathrm{Beta}(1,m-j)} laws. Claim precisely these `sticks`.
#'    Claim all component gates together only for independent prior odds one, or none
#'    for compulsory intercepts.
#' 3. A row intercept on the count scale can exchange variance with reciprocal shape if
#'    the graph has an inverse gamma shape prior and `.sampler_intercept()` supplies
#'    the translation. The native sampler checks the actual nested maps.
#'
#' @section What must not change:
#' Do not infer a uniform partition from the number of terms. The Beta parameters, gate
#' law and scale must match the likelihood.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/variance-components.py` and
#' `tests/testthat/test-variance-components.R`.
#' @noRd
.sampler_components <- function(model, budget, variance, normal, group, fail) {
  parts <- budget$components
  if (is.null(parts)) return(NULL)
  size <- model$reduced$size
  m <- length(size)
  if (!is.list(parts) || !.draw_integer(parts$unit, 1L) || parts$unit > length(variance$units) ||
      !.law_scalar(parts$scale) || parts$scale <= 0 ||
      !model$reduced$family %in% c("poisson", "negbinomial", "logit")) {
    fail("Supply a random variance unit and its scale for a latent count or logistic likelihood.")
  }
  unit <- variance$units[[parts$unit]]
  gates <- unit$random_gates
  slope <- m == 1L && size == 2L && identical(unit$loadings, 2:3) && length(gates) == 1L &&
    !unit$random_always && identical(parts$weights, character())
  if (!slope && (!m %in% 2:3 || any(size != 1L) || !identical(unit$loadings, seq_len(m)) || unit$fixed ||
      !is.character(parts$weights) || length(parts$weights) != m - 1L ||
      !(unit$random_always && !length(gates) || !unit$random_always && length(gates) == m))) {
    fail("Supply one gated slope or a uniform partition across nested random intercepts.")
  }
  ids <- budget$units[[parts$unit]]$random
  if (length(gates) && any(model$inclusion[ids] != .5)) return(NULL)
  sticks <- vapply(seq_len(m - 1L), function(i) {
    if (!identical(as.numeric(group$beta(parts$weights[i])), c(1, m - i))) {
      fail("Use a uniform Dirichlet partition of the random variance.")
    }
    length(group$nodes)
  }, 0L)
  # Only an inverse gamma shape prior puts 1/shape directly in the graph.
  shape <- model$reduced$shape
  exchange <- isTRUE(parts$observation) && !slope && parts$scale == 1 &&
    model$reduced$family == "negbinomial" && !is.null(shape) &&
    identical(model$priors[[shape]]$distribution, "invgamma") && !shape %in% names(model$nulls) &&
    .sampler_intercept(model, normal)
  list(unit = as.integer(parts$unit), scale = parts$scale, sticks = sticks, exchange = exchange,
       gates = vapply(gates, group$add, 0L, USE.NAMES = FALSE))
}

# One ungated normal intercept directly on the scale of the predictor.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Direct normal intercept
#'
#' @section Model and estimand of direct normal intercept:
#' The Bernoulli and dispersion proposals change an ungated intercept on the predictor
#' scale under its actual normal prior.
#'
#' @section Derivation:
#' 1. Require one normal coordinate mapped directly to the first column with unit
#'    multiplier, no innovation or gate, and an all-ones design column.
#'    `.sampler_normal()` has already checked the support.
#'
#' @section What must not change:
#' An intercept expressed through a scale or another link would require a different
#' proposal density.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/variance-components.py` and
#' `tests/testthat/test-variance-components.R`.
#' @noRd
.sampler_intercept <- function(model, normal) {
  ids <- normal$ids
  columns <- normal$plan$columns
  length(ids) == 1L && columns$column == 1L && columns$factor == 1 &&
    columns$innovation == 0L && normal$plan$units[[1L]]$gate_at == 0L &&
    identical(model$priors[[ids]]$distribution, "normal") && all(model$design$matrix[, 1L] == 1)
}

# The coordinates of positive parameters of a likelihood by rows, the places
# of these parameters among its scalars, and the powers of the coordinates that
# they are. With the 'program', those that the 'terms' of a predictor involve
# keep their own samplers.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Scalar likelihood coordinates
#'
#' @section Model and estimand of scalar likelihood coordinates:
#' A positive parameter without its own predictor is either a direct graph node or a
#' known power of one node. The conditional posterior fixes all predictor coefficients.
#'
#' @section Derivation:
#' 1. Select ungated, unshared nodes with nonnegative support and no dependence through
#'    the supplied predictor expressions. Record their graph positions, scalar indices
#'    and powers for `positive_steps()`.
#'
#' @section What must not change:
#' Do not claim a parameter whose variation also changes another predictor.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
#' @noRd
.sampler_positive <- function(model, names, terms, program, group) {
  out <- list(at = integer(), scalar = integer(), power = numeric())
  if (is.null(names) && !is.null(program)) names <- model$reduced$positive
  known <- c(names(model$priors), unlist(model$bindings[names(model$priors)], use.names = FALSE))
  for (name in intersect(names, model$reduced$positive)) {
    id <- model$reduced$scalars[[name]]
    law <- if (is.character(id)) model$priors[[id]]
    if (is.null(law) || inherits(law, "bt_mixture") || !(.direct_site(law) || law$distribution %in% c("invgamma", "invchi")) || law$lower < 0 ||
        id %in% c(names(model$nulls), names(model$logit_nodes), unlist(model$aliases)) || !is.null(program) && .program_depends(program, terms, id, known)) next
    out$at[name] <- if (.direct_site(law)) group$claim(id)$at else group$add(.law_node(model$bindings[[id]], law$distribution))
    out$scalar <- c(out$scalar, match(name, names(model$reduced$scalars)))
    out$power <- c(out$power, .sampler_power(law))
  }
  out
}

# The shape of a likelihood is updated with its latent variables only.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Primitive of a shape prior
#'
#' @section Model and estimand of primitive of a shape prior:
#' A latent likelihood can have a fixed shape or one inferred jointly with the latent
#' rows. The prior belongs to its sampled graph coordinate.
#'
#' @section Derivation:
#' 1. Leave fixed shapes unclaimed. For an ungated inverse gamma or inverse chi law
#'    locate the positive primitive. Otherwise claim the direct node for
#'    `ShapeStep::draw()`.
#'
#' @section What must not change:
#' The sampled coordinate need not equal the shape used by the row likelihood.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-latent-sampler.R` and `tests/testthat/test-latent-rows.R`.
#' @noRd
.sampler_shape <- function(model, shape, group) {
  law <- model$priors[[shape]]
  gated <- shape %in% names(model$nulls)
  if (is.null(law) || identical(law$distribution, "point") && !gated) return(0L)
  if (isTRUE(law$distribution %in% c("invgamma", "invchi")) && !gated) {
    return(group$add(.law_node(model$bindings[[shape]], law$distribution)))
  }
  group$claim(shape)$at
}

# Whether a residual SD has a prior that the joint sampler covers
.sampler_direct_sd <- function(model, sd) {
  if (!identical(sd, model$reduced$sd) || sd %in% names(model$nulls)) return(FALSE)
  isTRUE(model$priors[[sd]]$distribution %in% c("invgamma", "invchi")) || any(vapply(model$sites, function(s) identical(s$id, sd), NA))
}

# The positions of rows of the covariance factors in the vector that stacks
# the lower triangles of all factors by column. 'rows' is a list by random
# term.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Covariance loading indices
#'
#' @section Model and estimand of covariance loading indices:
#' In each random block the marginal SD of an axis scales one row of a lower triangular
#' loading factor.
#'
#' @section Derivation:
#' 1. A block of size \eqn{k} occupies \eqn{k(k+1)/2} entries. Offset into the stacked
#'    triangles and select each requested row across columns of decreasing length.
#'
#' @section What must not change:
#' Use the same order as `bt_gaussian()`, including both entries of the second row of a
#' slope factor.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' @noRd
.sampler_rows <- function(model, rows, fail) {
  size <- model$reduced$size
  if (is.null(rows)) return(integer())
  if (!is.list(rows) || !.valid_ids(names(rows)) || !all(names(rows) %in% names(size)) || !all(vapply(names(rows), function(id) {
    is.numeric(rows[[id]]) && length(rows[[id]]) > 0L && !anyDuplicated(rows[[id]]) && all(rows[[id]] %in% seq_len(size[[id]]))
  }, NA))) fail("Name the rows of the covariance factors by their random terms.")
  before <- cumsum(c(0, size * (size + 1) / 2))
  as.integer(unlist(lapply(names(rows), function(id) {
    k <- size[[id]]
    before[match(id, names(size))] + which(sequence(k:1, seq_len(k)) %in% rows[[id]])
  })))
}

# A variable as a multiple of a power of its node
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Exponent of a scale primitive
#'
#' @section Model and estimand of exponent of a scale primitive:
#' Represent a positive scale as a constant times a power of its primitive.
#'
#' @section Derivation:
#' 1. Inverting a Gamma variable gives exponent minus one. Inverting the square root of
#'    a chi-square variable gives minus one half. Direct scales use one.
#'
#' @section What must not change:
#' Use the same power when evaluating the log density and writing the coordinate.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' @noRd
.sampler_power <- function(law) switch(law$distribution, invgamma = -1, invchi = -.5, 1)
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Unit of a scale primitive
#'
#' @section Model and estimand of unit of a scale primitive:
#' A beta prime scale with parameters \eqn{\alpha,\beta,s} is defined using a scaled
#' ratio of independent gamma variates.
#'
#' @section Derivation:
#' 1. The F primitive divides its two terms by their shapes. Multiply by
#'    \eqn{s\alpha/\beta} to recover the specified scale. Other primitive scales need
#'    unit multiplier.
#'
#' @section What must not change:
#' Apply this multiplier only once.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' @noRd
.sampler_unit <- function(law) {
  p <- law$parameters
  if (law$distribution == "betaprime") p$scale * p$alpha / p$beta else 1
}
# See .sampler_spreads() for the supported scale transformations.
.sampler_scale <- function(law) {
  is.numeric(law) || law$distribution %in% c("invgamma", "invchi", "betaprime") || (.direct_site(law) && law$lower >= 0)
}

# Columns outside the budget with their multipliers
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Coefficient multipliers outside the budget
#'
#' @section Model and estimand of coefficient multipliers outside the budget:
#' A physical design coefficient can equal its primitive times a constant or the
#' residual SD, or the declared link of a scalar.
#'
#' @section Derivation:
#' 1. Resolve the free IDs against the declared modifiers. Retain numeric multipliers,
#'    links and the residual SD for the appropriate coefficient updates.
#'
#' @section What must not change:
#' A distinct varying parameter cannot be treated as a constant factor.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' @noRd
.sampler_multipliers <- function(model, coefficients, free, fail) {
  ids <- model$design$ids[free]
  if (is.null(coefficients)) {
    coefficients <- lapply(stats::setNames(ids, ids), function(id) {
      if (is.null(model$modifiers[[id]])) 1 else model$modifiers[[id]]
    })
  }
  coefficients <- as.list(coefficients)
  number <- vapply(coefficients, function(x) .law_scalar(x) && x != 0, NA)
  linked <- vapply(coefficients, function(x) .is_sampler_link(x) && .sampler_link(x)$id %in% names(model$priors), NA)
  name <- linked | vapply(coefficients, function(x) is.character(x) && length(x) == 1L && x %in% names(model$priors), NA)
  if (length(coefficients) && (!.valid_ids(names(coefficients)) || !all(names(coefficients) %in% ids) || !all(number | name))) {
    fail("Name each coefficient outside the budget with its multiplier, a number or a parameter.")
  }
  coefficients[number | linked | vapply(coefficients, identical, NA, model$reduced$sd)]
}

# A coefficient that is a function of a parameter, as "log(shape)"
.sampler_links <- "^(log|logit)\\(([[:alpha:]][[:alnum:]_.]*)( - 1)?\\)$"
# See .sampler_link() for the three coordinate maps.
.is_sampler_link <- function(x) is.character(x) && length(x) == 1L && grepl(.sampler_links, x) && !grepl("^logit.* - 1", x)
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Links of scalar coefficients
#'
#' @section Model and estimand of links of scalar coefficients:
#' A scalar can enter a predictor as its log, its log odds or the log of its excess
#' above one.
#'
#' @section Derivation:
#' 1. Extract the prior ID and assign the corresponding link code. The inverse
#'    functions are exponential, inverse logit and one plus exponential.
#'
#' @section What must not change:
#' Keep the shift inside the logarithm.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
#' @noRd
.sampler_link <- function(x) {
  part <- regmatches(x, regexec(.sampler_links, x))[[1L]]
  list(id = part[3L], link = if (part[2L] == "logit") 2L else if (nzchar(part[4L])) 3L else 1L)
}

# These coefficients, whose parameters have a direct prior, or the sampled
# function of the parameter
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Graph coordinates of linked coefficients
#'
#' @section Model and estimand of graph coordinates of linked coefficients:
#' In a separate predictor a coefficient can be a link of one ungated scalar whose
#' prior is specified on the original scale.
#'
#' @section Derivation:
#' 1. If the graph already stores log odds, use the identity. For a log power use the
#'    exponent as multiplier. Otherwise retain the declared link on a direct node.
#' 2. Record the design column and primitive position for `coefficient_density()` and
#'    the inverse map.
#'
#' @section What must not change:
#' Do not transform a logit primitive a second time.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
#' @noRd
.sampler_linked <- function(model, multipliers, own, group) {
  out <- list(at = integer(), column = integer(), factor = numeric(), raw = integer(), link = integer())
  if (!own) return(out)
  for (id in names(multipliers)) {
    entry <- .sampler_link(multipliers[[id]])
    law <- model$priors[[entry$id]]
    factor <- 1
    if (entry$id %in% c(names(model$nulls), unlist(model$aliases, use.names = FALSE), names(model$aliases)) || inherits(law, "bt_mixture")) next
    if (entry$link == 2L && entry$id %in% names(model$logit_nodes)) {
      at <- group$add(model$logit_nodes[[entry$id]])
      entry$link <- 0L
    } else if (entry$link == 1L && (law$distribution %in% c("invgamma", "invchi") || law$distribution == "betaprime" && .sampler_unit(law) == 1)) {
      at <- group$add(.law_node(model$bindings[[entry$id]], law$distribution))
      factor <- .sampler_power(law)
    } else if (.direct_site(law) && !entry$id %in% names(model$logit_nodes)) {
      at <- group$claim(entry$id)$at
    } else next
    out <- Map(c, out, list(at, match(id, model$design$ids), factor, 1L, entry$link))
  }
  out
}

# SDs of random effects: a list by prior ID with the 'rows' of the
# covariance factors that they scale and a 'multiplier', a number or the
# residual SD. An SD with another kind of prior keeps its own sampler, as does
# one that is a multiple of a parameter of a likelihood by rows.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Random SDs outside the budget
#'
#' @section Model and estimand of random SDs outside the budget:
#' An independent group SD scales specified rows of a covariance factor and may vanish
#' under a point-null gate. Its alternative is a positive primitive raised to a known
#' power times a multiplier.
#'
#' @section Derivation:
#' 1. Map the rows by `.sampler_rows()` and identify direct, inverse or scaled priors.
#'    For a gated SD claim the alternative node and record the gate.
#' 2. Record the factor and `raw` flag so that `own_log()` converts between physical
#'    units and residual units.
#'
#' @section What must not change:
#' Scale every row exactly once and keep a gated prior live when its loading vanishes.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' @noRd
.sampler_spreads <- function(model, loadings, group, fail) {
  if (!length(loadings)) return(list())
  if (!is.list(loadings) || !.valid_ids(names(loadings)) || !all(names(loadings) %in% names(model$priors))) {
    fail("Name each SD of random effects by its prior.")
  }
  unscaled <- identical(model$reduced$sd, "1")
  entries <- lapply(loadings, function(x) .sampler_rows(model, x$rows, fail))
  if (anyDuplicated(unlist(entries)) || !all(lengths(entries))) fail("Give each SD of random effects its own rows.")
  own <- Filter(function(id) {
    law <- model$priors[[id]]
    null <- model$nulls[[id]]
    multiplier <- loadings[[id]]$multiplier
    !(unscaled && is.character(multiplier) && all(multiplier %in% names(model$priors))) &&
      !inherits(law, "structured_law") && law$distribution != "point" && .sampler_scale(law) && !.sparse_beta(law) &&
      (is.null(null) || (null$distribution == "point" && null$lower == 0))
  }, names(loadings))
  lapply(stats::setNames(own, own), function(id) {
    law <- model$priors[[id]]
    multiplier <- if (is.null(loadings[[id]]$multiplier)) 1 else loadings[[id]]$multiplier
    raw <- !identical(multiplier, model$reduced$sd) || unscaled
    if (raw && !(.law_scalar(multiplier) && multiplier > 0)) fail("Use a positive multiplier or the residual SD.")
    gate <- if (id %in% names(model$nulls)) unname(model$gates[[model$groups[[id]]]])
    # The alternative of a gated coordinate has a node of its own.
    node <- if (is.null(gate)) model$bindings[[id]] else paste0("bton", match(id, names(model$priors)))
    at <- if (.direct_site(law)) group$claim(id, gate)$at else group$add(.law_node(node, law$distribution))
    power <- .sampler_power(law)
    list(at = at, power = power, factor = (if (raw) multiplier else 1)*.sampler_unit(law), raw = raw,
         loadings = entries[[id]], gate = as.character(gate))
  })
}

# The correlation parameters of random terms: the terms named by prior IDs. The
# only parameter of a term joins with the residual SD and all SDs of its term
# ("sd"). In a likelihood with the group effects in the graph ("effects") all
# of them change alone.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Declared random correlations
#'
#' @section Model and estimand of declared random correlations:
#' A correlation changes the directions of loading rows while their norms describe the
#' marginal SDs. For integrated Gaussian rows a joint scale move requires ownership of
#' all these norms.
#'
#' @section Derivation:
#' 1. Identify the factor entries and the budget unit or collection of separate scales
#'    covering them. Require a direct primitive.
#' 2. With explicit effects a correlation can move by itself. With integrated effects
#'    and a residual SD, record the covered rows for `correlation_with_sd()`.
#'
#' @section What must not change:
#' Keep correlations with a separate sampler when the proposed scale move cannot
#' restore all loading rows.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' @noRd
.sampler_correlations <- function(model, correlations, units, spreads, form, group, fail) {
  if (!length(correlations)) return(list())
  size <- model$reduced$size
  correlations <- unlist(correlations)
  if (!is.character(correlations) || !.valid_ids(names(correlations)) || !all(names(correlations) %in% names(model$priors)) ||
      !all(correlations %in% names(size)[size > 1L]) || form != "effects" && anyDuplicated(correlations)) {
    fail("Name the random term of each correlation by the prior of the correlation.")
  }
  out <- lapply(stats::setNames(nm = names(correlations)), function(id) {
    k <- size[[correlations[[id]]]]
    entries <- .sampler_rows(model, stats::setNames(list(seq_len(k)), correlations[[id]]), fail)
    law <- model$priors[[id]]
    if (inherits(law, "bt_correlation")) law <- law$parameters$base
    unit <- which(vapply(units, function(u) all(entries %in% u$loadings), NA))
    own <- which(vapply(spreads, function(s) any(entries %in% s$loadings), NA))
    covered <- all(entries %in% unlist(lapply(spreads[own], `[[`, "loadings"))) && all(unlist(lapply(spreads[own], `[[`, "loadings")) %in% entries)
    if (form == "none" || inherits(law, "structured_law") || !.direct_site(law) || id %in% c(names(model$nulls), names(model$logit_nodes)) ||
        form == "sd" && !(length(unit) || covered)) return(NULL)
    list(at = group$claim(id)$at, size = as.integer(k), loadings = entries,
         unit = if (length(unit)) unit else 0L, spreads = if (length(unit)) integer() else unname(own))
  })
  Filter(Negate(is.null), out)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Normalized design columns
#'
#' @section Model and estimand of normalized design columns:
#' For coefficients outside the budget, the reduced likelihood uses physical
#' coefficients divided by the residual SD.
#'
#' @section Derivation:
#' 1. Record each design index and graph position. A numeric multiplier acts in
#'    physical units. A multiplier equal to the residual SD cancels in standardized
#'    coordinates.
#'
#' @section What must not change:
#' Retain the sign of a numeric multiplier.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' @noRd
.sampler_columns <- function(model, multipliers, at) {
  number <- vapply(multipliers, is.numeric, NA)
  factor <- rep(1, length(multipliers))
  factor[number] <- as.numeric(unlist(multipliers[number]))
  list(at = as.integer(at), column = match(names(multipliers), model$design$ids), factor = factor, raw = as.integer(number),
       link = integer(length(multipliers)))
}

# Coefficients that are normal given their scales. A term is one unit, and
# all terms that share a scale join together or not at all. The 'cells' are
# the coefficients whose prior variances are parts of the budget.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional normal declarations
#'
#' @section Model and estimand of conditional normal declarations:
#' Given the gate pattern and scale variables, eligible regression coordinates have a
#' Gaussian kernel or a flat prior. Their joint posterior also depends on the
#' integrated likelihood, which couples design columns.
#'
#' @section Derivation:
#' 1. Select complete terms, excluding aliases and incompatible nulls. Keep every term
#'    sharing a structured scale in one declaration or leave them outside this block.
#' 2. Represent direct scales, local and global scales and innovations in the graph
#'    basis. Record the Gram matrix for a joint prior and the gate odds or joint table
#'    bit for each term.
#' 3. Append budget cells with their unit scale and any Laplace mixing scale. Pass
#'    columns, units, scales and the nonidentity Gram matrix to `normal::Sweep::run()`.
#'
#' @section What must not change:
#' One factor may span several columns under one gate. Keep its covariance and
#' distinguish direct coordinates from innovations.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' @noRd
.sampler_normal <- function(model, multipliers, group, cells = list()) {
  structured <- model$structured
  members <- lapply(structured$units, `[[`, "ids")
  shared <- unlist(model$aliases, use.names = FALSE)
  shared <- c(shared, names(model$aliases))
  free <- setdiff(names(multipliers), shared)
  zero <- function(law) is.null(law) || (identical(law$distribution, "point") && law$lower == 0)
  scalar <- function(id) {
    law <- model$priors[[id]]
    p <- law$parameters
    if (identical(law$distribution, "flat")) return(TRUE)
    !inherits(law, "structured_law") && !id %in% structured$ids && isTRUE(law$distribution %in% c("normal", "t", "cauchy", "laplace")) &&
      law$lower == -Inf && law$upper == Inf && abs(p[[1L]]) <= 1e5*p[[2L]]
  }
  regularized <- function(unit) {
    law <- unit$law
    law$distribution == "regularized" && is.null(law$slab_scale) && !isTRUE(unit$scale_component) && !length(unit$component) &&
      !isTRUE(unit$null) && !any(unit$ids %in% structured$dual) &&
      .sampler_scale(if (law$family == "g") law$g else law$scale)
  }
  terms <- unique(unname(model$groups[free]))
  eligible <- vapply(terms, function(term) {
    ids <- names(model$groups)[model$groups == term]
    all(ids %in% free) && all(vapply(model$nulls[intersect(ids, names(model$nulls))], zero, NA)) &&
      all(vapply(ids, function(id) scalar(id) ||
        any(vapply(structured$units, function(u) id %in% u$ids && regularized(u), NA)), NA))
  }, NA)
  terms <- terms[eligible]
  repeat {
    out <- unique(unlist(lapply(structured$units, function(u) if (!u$term %in% terms) u$owner)))
    drop <- unique(unlist(lapply(structured$units, function(u) {
      if (u$term %in% terms && u$law$distribution == "regularized" && u$owner %in% out) u$term
    })))
    if (!length(drop)) break
    terms <- setdiff(terms, drop)
  }
  ids <- names(model$groups)[model$groups %in% terms]
  ids <- intersect(model$design$ids, ids)
  count <- length(ids)
  at <- sd <- mean <- numeric(count)
  innovation <- integer(count)
  gram <- diag(count)
  scales <- list()
  record <- function(columns, at = 0L, power = 1, df = 0, laplace = FALSE, unit = 0L, random = FALSE) {
    list(columns = as.integer(columns), at = at, power = power, df = df, laplace = laplace, unit = as.integer(unit), random = random)
  }
  # The scale is the given power of the variable with this law.
  scale <- function(law, node, power, columns) {
    record(columns, group$add(.law_node(node, law$distribution)), power*.sampler_power(law))
  }
  for (j in seq_len(count)) {
    id <- ids[j]
    if (!scalar(id)) next
    gate <- if (id %in% names(model$nulls)) unname(model$gates[[model$groups[[id]]]])
    own <- group$claim(id, gate)
    at[j] <- own$at
    # A flat prior is a normal one without precision, declared by the SD zero.
    if (own$law$distribution == "flat") next
    mean[j] <- own$law$parameters[[1L]]
    laplace <- own$law$distribution == "laplace"
    sd[j] <- own$law$parameters[[2L]] * if (laplace) sqrt(2) else 1
    df <- switch(own$law$distribution, cauchy = 1, t = own$law$parameters$df, 0)
    if (df > 0 || laplace) scales <- c(scales, list(record(j, df = df, laplace = laplace)))
  }
  used <- which(vapply(structured$units, function(u) u$term %in% terms, NA))
  for (i in used) {
    unit <- structured$units[[i]]
    law <- unit$law
    j <- match(unit$ids, ids)
    innovation[j] <- 1L
    at[j] <- vapply(seq_along(j), function(k) group$add(sprintf("bsZ%dC%d", i, k)), 0L)
    sd[j] <- law$multiplier
    if (law$family %in% c("lasso", "horseshoe")) {
      local <- prior("gamma", list(1, 1))
      scales <- c(scales, list(scale(local, paste0("bsLocal", i), if (law$family == "lasso") .5 else 1, j)))
    }
  }
  for (owner in unique(unlist(lapply(structured$units[used], `[[`, "owner")))) {
    units <- Filter(function(u) u$owner == owner, structured$units[used])
    law <- units[[1L]]$law
    j <- match(unlist(lapply(units, `[[`, "ids")), ids)
    joint <- law$family == "g"
    if (joint) gram[j, j] <- structured$grams[[as.character(owner)]][ids[j], ids[j]]
    power <- if (joint) .5 else 1
    global <- if (joint) law$g else law$scale
    if (is.numeric(global)) {
      sd[j] <- sd[j] * global^power
    } else {
      sd[j] <- sd[j] * .sampler_unit(global)^power
      scales <- c(scales, list(scale(global, paste0(if (joint) "bsG" else "bsGlobal", owner), power, j)))
    }
  }
  units <- lapply(terms, function(term) {
    gate <- if (term %in% names(model$gates)) term
    list(gate_at = if (is.null(gate)) 0L else group$add(model$gates[[gate]]),
         table_bit = if (is.null(gate)) 0L else group$bit(gate),
         log_odds = if (is.null(gate)) 0 else stats::qlogis(model$inclusion[[gate]]),
         columns = match(intersect(ids, names(model$groups)[model$groups == term]), ids))
  })
  own <- multipliers[ids]
  for (term in unique(model$groups[vapply(cells, `[[`, "", "id")])) {
    members <- Filter(function(cell) model$groups[[cell$id]] == term, cells)
    j <- length(ids) + seq_along(members)
    parts <- vapply(members, `[[`, 0L, "unit")
    laplace <- vapply(members, `[[`, NA, "laplace")
    for (part in unique(parts)) {
      scales <- c(scales, list(record(j[parts == part], unit = part, random = members[[match(part, parts)]]$random)), lapply(j[parts == part & laplace], record, laplace = TRUE))
    }
    gate <- members[[1L]]$gate
    units <- c(units, list(list(gate_at = if (is.null(gate)) 0L else group$shared(model$gates[[gate]]),
                                table_bit = if (is.null(gate)) 0L else group$bit(gate),
                                log_odds = if (is.null(gate)) 0 else stats::qlogis(model$inclusion[[gate]]), columns = j)))
    ids <- c(ids, vapply(members, `[[`, "", "id"))
    own[ids[j]] <- list(model$reduced$sd)
    at <- c(at, vapply(members, `[[`, 0L, "at"))
    sd <- c(sd, vapply(members, `[[`, 0, "sd"))
    mean <- c(mean, numeric(length(j)))
    innovation <- c(innovation, rep(1L, length(j)))
  }
  if (length(cells)) {
    full <- diag(length(ids))
    full[seq_len(count), seq_len(count)] <- gram
    gram <- full
  }
  columns <- c(.sampler_columns(model, own, at), list(sd = as.numeric(sd), mean = as.numeric(mean), innovation = innovation))
  # The budget states the design columns of its coordinates.
  columns$column[match(vapply(cells, `[[`, "", "id"), ids)] <- vapply(cells, `[[`, 0L, "column")
  list(ids = ids, plan = list(columns = columns, units = units, scales = scales,
                               gram = if (any(gram[upper.tri(gram)] != 0) || any(diag(gram) != 1)) as.numeric(gram) else numeric()))
}

# Ungated coefficients with any other prior of one coordinate
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Other direct coefficient priors
#'
#' @section Model and estimand of other direct coefficient priors:
#' For an ungated coefficient with a single direct prior site, the conditional density
#' is its own prior times the Gaussian likelihood with other coefficients fixed.
#'
#' @section Derivation:
#' 1. Remove aliases and unsupported sites, then record the primitive and multiplier
#'    via `.sampler_columns()` for `ReducedSampler::coefficient()`.
#'
#' @section What must not change:
#' Do not claim a shared node or a gated alternative in isolation.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' @noRd
.sampler_direct <- function(model, multipliers, group) {
  shared <- c(unlist(model$aliases, use.names = FALSE), names(model$aliases))
  own <- vapply(names(multipliers), function(id) {
    site <- model$sites[[model$bindings[[id]]]]
    !id %in% shared && !is.null(site) && identical(site$id, id) && is.null(site$gate)
  }, NA)
  multipliers <- multipliers[own]
  .sampler_columns(model, multipliers, vapply(names(multipliers), function(id) group$claim(id)$at, 0L))
}

# An R-squared budget is a list with the coordinate 'r2' of its total, its
# 'parts' and 'units'. The parts are unit-rate Gamma amounts, one per unit,
# or the Beta ratios of a stick-breaking Dirichlet partition, one fewer.
# A unit is a list with
#   share         the Beta fraction of its fixed half when it has two halves
#   coefficients  the standard normal coordinates of its fixed half
#   columns, map  design columns, and their coefficients in units of the
#                 residual SD per unit-length vector of the coordinates
#   kernel        TRUE for a fixed half that is the prior variance of its
#                 coordinates, standard normal variables or one Laplace variable
#                 with variance one, instead of their squared length
#   gate          the gate of these coordinates
#   fixed         TRUE for a fixed half without coordinates (an excluded term)
#   random        gates of the random half, TRUE when it is always and FALSE
#                 when it is never present
#   loadings      the covariance factors that its square root scales
#   curve         a random half that is the prior variance of coefficients,
#                 with the fields 'coefficients', 'columns', 'map' and 'gate' of
#                 these. An excluded one has random = FALSE.
# When 'redistribute' is TRUE, the units with an open half share the whole
# total, and a unit gives its amount to its only open half.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Variance budget in sampler coordinates
#'
#' @section Model and estimand of variance budget in sampler coordinates:
#' Given a Beta total, a Dirichlet allocation and optional Beta splits, construct the
#' state for `log_parts()`. A term can use a normalized direction, normal or Laplace
#' cells, a smooth, or an allocation to random effects.
#'
#' @section Derivation:
#' 1. Read concentrations from independent unit-rate Gamma amounts or verify the Beta
#'    ratios against the remaining concentration. Attach the fixed and random halves of
#'    each unit and its split.
#' 2. For a directional term claim standard normal coordinates and keep the full design
#'    map. For a prior scale cell record its column, positive multiplier and gate. A
#'    group SD instead owns the appropriate loading rows.
#' 3. Record shared gate positions, table bits and `redistribute`. The flag
#'    distinguishes a removed contribution from a share reassigned to the other open
#'    terms.
#'
#' @section What must not change:
#' Do not infer independent allocations from the number of factor columns. A curve uses
#' its random half as coefficient variance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
#' @noRd
.sampler_budget <- function(model, budget, group, fail) {
  redistribute <- isTRUE(budget$redistribute)
  if (!is.list(budget) || !setequal(setdiff(names(budget), c("redistribute", "components")), c("r2", "parts", "units"))) {
    fail("Describe the budget by its 'r2', 'parts' and 'units'.")
  }
  r2 <- budget$r2
  parts <- as.character(budget$parts)
  units <- budget$units
  if (!is.list(units) || !length(units) || !all(vapply(units, is.list, NA))) fail("Describe each unit of the budget.")
  if (!is.character(r2) || length(r2) != 1L || !.valid_ids(c(r2, parts))) {
    fail("Name the R-squared coordinate and the coordinates of its partition.")
  }
  k <- length(units)
  total <- group$beta(r2)
  sticks <- length(parts) == k - 1L
  if (!sticks && length(parts) != k) fail("Supply one amount per unit, or one ratio fewer.")
  if (sticks) {
    shapes <- vapply(parts, group$beta, numeric(2))
    alpha <- if (k == 1L) 1 else unname(c(shapes[1L, ], shapes[2L, k - 1L]))
    rest <- rev(cumsum(rev(alpha)))[-1L]
    if (k > 1L && any(abs(shapes[2L, ] - rest) > 1e-10 * rest)) fail("The ratios do not form a Dirichlet partition.")
  } else {
    alpha <- vapply(parts, function(id) {
      law <- group$claim(id)$law
      if (!identical(law$distribution, "gamma") || law$lower != 0 || law$upper != Inf || law$parameters$rate != 1) {
        fail(paste("Allocation coordinate", id, "needs a unit-rate Gamma prior."))
      }
      law$parameters$shape
    }, 0, USE.NAMES = FALSE)
  }
  columns <- ncol(model$design$matrix)
  plans <- lapply(seq_len(k), function(j) {
    unit <- units[[j]]
    known <- c("share", "coefficients", "columns", "map", "kernel", "gate", "fixed", "random", "rows", "curve")
    if (is.null(names(unit)) || !all(names(unit) %in% known)) fail("Unknown field of a budget unit.")
    ids <- as.character(unit$coefficients)
    q <- length(ids)
    curve <- unit$curve
    if (!is.null(curve) && (!is.null(unit$random) || !is.null(unit$rows))) fail("A random half is that of random effects or of coefficients.")
    random <- !is.null(unit$random) || !is.null(curve)
    fixed <- q > 0L || isTRUE(unit$fixed)
    if (!fixed && !random) fail("A unit needs a fixed or a random half.")
    if ((fixed && random) != !is.null(unit$share)) fail("A unit with two halves needs one share.")
    at <- length(group$nodes) + 1L
    share <- if (is.null(unit$share)) c(1, 1) else group$beta(unit$share)
    gate <- unit$gate
    mapped <- function(half) {
      q <- length(half$coefficients)
      if (!is.null(half$gate) && !(q && half$gate %in% names(model$gates))) fail("Unknown gate of a budget unit.")
      index <- as.integer(half$columns)
      if (q && (!is.matrix(half$map) || !identical(dim(half$map), c(length(index), q)) || any(!is.finite(half$map)) ||
                anyDuplicated(index) || anyNA(index) || any(index < 1L | index > columns))) {
        fail("Map the coordinates of a unit to its design columns.")
      }
      index
    }
    index <- mapped(unit)
    normal_cells <- function(half, random) {
      ids <- as.character(half$coefficients)
      index <- mapped(half)
      q <- length(ids)
      gate <- half$gate
      if (!q || length(index) != q || any(diag(half$map) <= 0) || any(half$map[row(half$map) != col(half$map)] != 0)) {
        fail("Coefficients with a prior variance from the budget have one design column and one positive multiplier each.")
      }
      lapply(seq_len(q), function(i) {
        own <- group$claim(ids[i], if (is.null(gate)) NULL else unname(model$gates[[gate]]))
        laplace <- own$law$distribution == "laplace"
        unit_variance <- if (laplace) list(0, 1 / sqrt(2)) else list(0, 1)
        if (!own$law$distribution %in% c("normal", "laplace") || !isTRUE(all.equal(unname(own$law$parameters), unit_variance)) ||
            is.finite(own$law$lower) || is.finite(own$law$upper)) {
          fail(paste("Coordinate", ids[i], "needs a normal or Laplace prior with mean zero and variance one."))
        }
        list(id = ids[i], at = own$at, column = index[i], sd = half$map[i, i], unit = j, gate = gate, laplace = laplace, random = random)
      })
    }
    cells <- NULL
    if (isTRUE(unit$kernel)) {
      cells <- normal_cells(unit, FALSE)
      ids <- character()
      index <- integer()
      unit$map <- NULL
      q <- 0L
    }
    where <- vapply(ids, function(id) {
      x <- group$claim(id, if (is.null(gate)) NULL else unname(model$gates[[gate]]))
      if (!identical(x$law$distribution, "normal") || any(unlist(x$law$parameters[c("mean", "sd")]) != 0:1) ||
          is.finite(x$law$lower) || is.finite(x$law$upper)) fail(paste("Coordinate", id, "needs a standard normal prior."))
      x$at
    }, 0L, USE.NAMES = FALSE)
    # The coefficients of one term have separate variances and one gate.
    gate_at <- if (is.null(gate)) 0L else if (is.null(cells)) group$add(model$gates[[gate]]) else group$shared(model$gates[[gate]])
    gates <- if (is.character(unit$random)) unit$random else character()
    if (!is.null(curve)) cells <- c(cells, normal_cells(curve, TRUE))
    if (!is.null(unit$random) && !isTRUE(unit$random) && !isFALSE(unit$random) && !(length(gates) && all(gates %in% names(model$gates)))) {
      fail("Unknown gate of a random half.")
    }
    list(alpha = alpha[j], fixed = fixed, random = random, share = as.numeric(share),
         share_at = if (is.null(unit$share)) 0L else at, gate_at = gate_at,
         table_bit = if (is.null(gate)) 0L else group$bit(gate),
         log_odds = if (is.null(gate)) 0 else stats::qlogis(model$inclusion[[gate]]),
         coordinates_at = as.integer(where), columns = if (q) index else integer(),
         map = if (q) as.numeric(unit$map) else numeric(), loadings = .sampler_rows(model, unit$rows, fail),
         random_always = isTRUE(unit$random), random_gates = unname(as.character(model$gates[gates])),
         cells = cells)
  })
  cells <- do.call(c, lapply(plans, `[[`, "cells"))
  owned <- c(unlist(lapply(plans, `[[`, "columns")), vapply(cells, `[[`, 0L, "column"))
  if (anyDuplicated(owned)) fail("A design column belongs to one unit.")
  list(total = as.numeric(total), sticks = sticks, redistribute = redistribute, units = plans, cells = cells, columns = owned)
}
