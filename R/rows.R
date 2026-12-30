# Likelihoods with a linear predictor for several of their parameters. The
# standard normal innovations of all group effects are a part of the chain, and
# the normalized density of every row comes from src/row_families.h, which has
# the families in the same order. A parameter with a predictor is on the scale
# of its link: 'log', 'logm1', the logarithm of its excess over one, or 'logit'
# for a probability. The first parameter is the mean, with the link of the
# family. A cumulative family has K - 1 thresholds as well, 'threshold1' and so
# on, which increase. Their prior is that of independent thresholds of one law
# given this order. The predictor of a Gaussian SD can also have the link
# 'log_average': the parameter 'average' is then the SD whose square is the
# average variance of the observations, and the predictor states the
# differences between their logarithmic SDs only.
.row_families <- list(
  gaussian                  = c(mu = "identity", sigma = "log"),
  student                   = c(mu = "identity", sigma = "log", nu = "logm1"),
  negbinomial               = c(mu = "log", shape = "log"),
  gamma                     = c(mu = "log", shape = "log"),
  inverse_gaussian          = c(mu = "log", shape = "log"),
  beta                      = c(mu = "logit", phi = "log"),
  beta_binomial             = c(mu = "logit", phi = "log"),
  zero_inflated_poisson     = c(mu = "log", zi = "logit"),
  zero_inflated_negbinomial = c(mu = "log", shape = "log", zi = "logit"),
  hurdle_poisson            = c(mu = "log", hu = "logit"),
  hurdle_negbinomial        = c(mu = "log", shape = "log", hu = "logit"),
  cloglog                   = c(mu = "cloglog"),
  cumulative_logit          = c(mu = "identity", disc = "log"),
  cumulative_probit         = c(mu = "identity", disc = "log")
)
.row_ordered <- c("cumulative_logit", "cumulative_probit")
.row_links <- c(identity = 0, log = 1, logm1 = 2, logit = 3, cloglog = 0, log_average = 4)
.row_counts <- c("negbinomial", "zero_inflated_poisson", "zero_inflated_negbinomial", "hurdle_poisson", "hurdle_negbinomial")
.row_trials <- c("beta_binomial", "cloglog")

# The response, the size and the constant of every row, as row_families.h has
# them
# Response encoding and data constants for bt_rows() and bt::rows::log_density().
.row_response <- function(y, family, size) {
  n <- length(y)
  if (!is.numeric(y) || !n || any(!is.finite(y))) .model_stop("Supply one finite response per observation.")
  y <- as.double(y)
  if (family %in% c(.row_counts, .row_trials) && any(y < 0 | y != floor(y) | y >= 1e9)) {
    .model_stop("Supply one whole-number count below 1e9 per observation.")
  }
  if (family %in% .row_ordered) {
    if (!.law_scalar(size) || size != floor(size) || size < 2 || size > 100) .model_stop("Supply the number of categories, from 2 to 100, in 'size'.")
    if (any(y < 1 | y > size | y != floor(y))) .model_stop("Supply one category, a whole number from 1 to 'size', per observation.")
    return(list(code = match(family, names(.row_families)), y = y, size = rep(as.double(size), n), constant = numeric(n)))
  }
  if (family %in% c("gamma", "inverse_gaussian") && any(y <= 0)) .model_stop("Supply one positive response per observation.")
  if (family == "beta" && any(y <= 0 | y >= 1)) .model_stop("Supply one response between zero and one, both excluded, per observation.")
  if (!is.null(size) && !family %in% c("gaussian", .row_trials)) {
    .model_stop("Only a Gaussian likelihood has a 'size', the weight of each observation, or one of trials, their number.")
  }
  size <- .gaussian_vector(size, n, "size", positive = TRUE)
  if (family %in% .row_trials && any(size != floor(size) | size >= 1e9 | y > size)) {
    .model_stop("Supply whole numbers of trials in 'size', no smaller than the responses.")
  }
  if (family %in% c("gamma", "inverse_gaussian")) size <- log(y)
  if (family == "beta") {
    size <- log1p(-y)
    y <- log(y)
  }
  code <- match(family, names(.row_families))
  list(code = code, y = y, size = size, constant = .Call(C_bt_row_constants, code, y, size))
}

# One design with a block of rows for each predictor. The terms and variables
# of all but the first one carry the name of their parameter.
# Block diagonal design of bt_rows().
.join_designs <- function(designs) {
  labels <- function(x, k) if (k == 1L || !length(x)) x else paste0(names(designs)[k], "_", x)
  parts <- lapply(seq_along(designs), function(k) {
    design <- designs[[k]]
    own <- function(x) labels(x, k)
    named <- function(x) if (length(x)) stats::setNames(x, own(names(x)))
    list(ids = design$ids, terms = own(design$terms), variables = own(design$variables),
         term_contrast = named(lapply(design$term_contrast, function(x) stats::setNames(x, if (length(x)) own(names(x))))),
         promoted = named(lapply(design$promoted, own)), numeric = named(design$numeric), levels = named(design$levels),
         contrast = named(design$contrast), contrasts = named(design$contrasts))
  })
  field <- function(name) do.call(c, unname(lapply(parts, `[[`, name)))
  ids <- field("ids")
  terms <- lapply(parts, function(part) unique(part$terms))
  if (anyDuplicated(ids) || anyDuplicated(unlist(terms)) || anyDuplicated(field("variables"))) {
    .design_stop(paste("Several predictors have a coefficient named", c(ids[duplicated(ids)], unlist(terms)[duplicated(unlist(terms))],
                                                                        field("variables")[duplicated(field("variables"))])[1L]))
  }
  n <- nrow(designs[[1L]]$matrix)
  X <- matrix(0, n * length(designs), length(ids), dimnames = list(NULL, ids))
  columns <- matrix(0L, length(ids), length(field("variables")), dimnames = list(ids, field("variables")))
  for (k in seq_along(designs)) {
    X[seq_len(n) + n * (k - 1L), designs[[k]]$ids] <- designs[[k]]$matrix
    columns[designs[[k]]$ids, parts[[k]]$variables] <- designs[[k]]$columns
  }
  names <- c("ids", "terms", "variables", "term_contrast", "promoted", "numeric", "levels", "contrast", "contrasts")
  bt_record("bt_design", c(lapply(stats::setNames(nm = names), field),
                           list(columns = columns, matrix = X, version = 2L, parts = unname(designs))))
}

# Functions of new data need the design of one predictor.
.design_single <- function(design) {
  if (!is.null(design$parts)) .design_stop("This design joins several predictors. Use the design of one of them.")
}

# The design that owns these coefficients
.design_part <- function(design, ids) {
  if (is.null(design$parts)) return(design)
  own <- Filter(function(part) all(ids %in% part$ids), design$parts)
  if (!length(own)) .design_stop("These coefficients belong to several predictors.")
  own[[1L]]
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Predictors and data of a distributional mixed model
#'
#' Prepares the row laws for `bt_regression()` and `bt_row_loglik()`.
#'
#' @section Model and estimand of the predictors of a row:
#' Given coefficients, scalar parameters and group innovations, observations
#' are independent with the laws in `bt::rows::log_density()`. For parameter
#' \eqn{j} and observation \eqn{i}, the predictor is
#' \deqn{\eta_{ij}=o_{ij}+X_{ij}\beta_j+u_j\sum_b Z_{ijb}L_{jb}z_{jb,g_b(i)},\qquad z_{jbg}\sim N(0,I).}
#' The innovations are independent across terms, groups and predictors.
#' The unit \eqn{u_j} is one except on the mean with `average = TRUE`,
#' where it is `average`. The target is a record of these predictors,
#' their links and the normalized conditional law of each observation.
#'
#' @section Derivation:
#' 1. `.join_designs()` stacks the designs on a block diagonal. In each
#'    block `offset` gives \eqn{o}, `random` gives the rows of \eqn{Z}
#'    and their group indices. The family used to store each design
#'    selects a reduction plan. The response law comes from `family`.
#' 2. `.row_response()` stores log response as `size` for gamma and inverse
#'    Gaussian, and both log proportions for beta. These are cached terms
#'    in densities on the original response scale. `constant` contains
#'    the data terms derived in `bt::rows::log_density()`.
#' 3. Positive `source` indexes a predictor. A negative value indexes a
#'    scalar by its absolute value. Thresholds retain their values. All
#'    other scalars enter the native calculation as logarithms.
#' 4. Under `average`, `bt::rows::Data::gather()` removes any common
#'    shift from the log scales. Subtracting column means from `X` and
#'    the mean from `offset` changes only that shift.
#'
#' @section What must not change:
#' Keep the mean first and preserve each term's group assignment.
#' Gaussian `size` multiplies precision. It does not replicate observations.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-rows.R`
#' * `tests/testthat/test-maths-t6.R`
#'
#' @param y Responses in observation order.
#' @param family Name of the row law.
#' @param predictors Named designs, offsets and random terms.
#' @param size Precision weights, trial counts or number of categories.
#' @param max_work Work limit per predictor.
#' @param average Whether to parameterize the weighted mean variance.
#' @return A likelihood record with the joint design and parameter map.
#' @name bt_rows
#' @noRd
NULL

bt_rows <- function(y, family, predictors, size = NULL, max_work = Inf, average = FALSE) {
  if (!is.character(family) || length(family) != 1L || !family %in% names(.row_families)) {
    .model_stop(paste0("Use one 'family' out of ", paste0("'", names(.row_families), "'", collapse = ", "), "."))
  }
  links <- .row_families[[family]]
  if (!is.list(predictors) || !length(predictors) || !.valid_ids(names(predictors)) || names(predictors)[1L] != "mu" ||
      !all(names(predictors) %in% names(links))) {
    .model_stop(paste0("Supply the predictors in a list named by the parameters of the family, ",
                       paste0("'", names(links), "'", collapse = ", "), ", with that of 'mu' first."))
  }
  if (!isTRUE(average) && !isFALSE(average) || average && !(family == "gaussian" && "sigma" %in% names(predictors))) {
    .model_stop("Only a Gaussian likelihood with a predictor for 'sigma' can have an 'average'.")
  }
  if (average) links["sigma"] <- "log_average"
  n <- length(y)
  response <- .row_response(y, family, size)
  if (!.law_scalar(max_work) && !identical(max_work, Inf)) .model_stop("Supply one bound for 'max_work'.")
  designs <- lapply(predictors, function(own) if (is.list(own)) own$design)
  predictors <- lapply(stats::setNames(nm = names(predictors)), function(name) {
    own <- predictors[[name]]
    if (!is.list(own) || !all(names(own) %in% c("design", "offset", "random"))) {
      .model_stop("Describe a predictor by its 'design', 'offset' and 'random' terms.")
    }
    .design_check(own$design)
    if (!is.null(own$design$parts)) .model_stop("Every predictor needs a design of its own.")
    if (nrow(own$design$matrix) != n) .model_stop("Every design needs one row per observation.")
    X <- unname(own$design$matrix)
    storage.mode(X) <- "double"
    offset <- .gaussian_vector(own$offset, n, "offset")
    # The level of the predictor of an SD with an average is free. Centered
    # columns keep it representable, such as for calendar years.
    if (average && name == "sigma") {
      X <- sweep(X, 2L, colMeans(X))
      offset <- offset - mean(offset)
    }
    random <- .gaussian_random(if (is.null(own$random)) list() else own$random, n)
    # The Gaussian form of the rows changes with the other parameters. Only
    # the design matters here, and for an average SD the response as well.
    built <- .Call(C_bt_latent_rows, X, match(if (average) "student" else "poisson", .latent_families), if (average) as.double(y) else numeric(n), offset, rep(1, n),
                   unname(lapply(random, `[[`, "Z")), unname(lapply(random, `[[`, "group")), unname(.random_size(random, "copies")),
                   as.double(max_work))
    if (is.null(built[[1L]])) .gaussian_work_stop(built[[2L]])
    list(rows = built[[1L]], work = built[[2L]], ids = own$design$ids,
         size = .random_size(random, "size"), groups = .random_size(random, "groups"))
  })
  terms <- unlist(lapply(unname(predictors), function(own) names(own$size)))
  if (anyDuplicated(terms)) .model_stop("Give every random term a name of its own.")
  design <- .join_designs(designs)
  thresholds <- if (family %in% .row_ordered) paste0("threshold", seq_len(size - 1))
  links <- c(links, stats::setNames(rep("identity", length(thresholds)), thresholds))
  scalars <- c(if (average) "average", setdiff(names(links), names(predictors)))
  source <- ifelse(names(links) %in% names(predictors), match(names(links), names(predictors)), -match(names(links), scalars))
  # A parameter without a predictor enters as its logarithm.
  own <- ifelse(names(links) %in% c(names(predictors), thresholds), links, "log")
  bt_record("bt_rows", list(data = c(response$code, n, length(links), .row_links[own], source, response$y, response$size, response$constant),
    family = family, n = n, predictors = predictors, scalars = scalars, probabilities = intersect(scalars, names(links)[links == "logit"]),
    thresholds = as.character(thresholds), design = design, identity = .design_identity(design), columns = length(design$ids),
    size = unlist(lapply(unname(predictors), `[[`, "size")), groups = unlist(lapply(unname(predictors), `[[`, "groups"))))
}

.rows_check <- function(likelihood) {
  inherits(likelihood, "bt_rows") && is.environment(likelihood) && environmentIsLocked(likelihood)
}

# The likelihood statements of several predictors, their data, and the same
# statements given all effects. 'scalars' names the parameters without a
# predictor. 'priors' are those of the ungated parameters.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Joint density and replay of a row model
#'
#' `bt_regression()` uses these statements for fitting and likelihood replay.
#'
#' @section Model and estimand of the row model given the effects:
#' For the predictors in `bt_rows()`, write \eqn{z} for all independent
#' standard normal innovations and \eqn{\theta} for all other parameters.
#' The joint factor given \eqn{\theta} is
#' \deqn{\varphi(z)\,C(\theta)\prod_i f_i(y_i\mid\eta_i(z),\theta).}
#' Here \eqn{C} supplies the order normalization of random thresholds
#' from `.threshold_orders()`. The row laws enforce the order. The
#' replayed factor conditions on \eqn{z} and omits its density.
#'
#' @section Derivation:
#' 1. `dbtnormals` generates `btEffect` in group-fastest order with log
#'    density \eqn{-(z^\top z+\dim(z)\log(2\pi))/2}. Replay assigns the
#'    corresponding `auxiliary` values. Both call `btpredict` to compute
#'    `btEta` by `bt::reduced::linear_predictor()`.
#' 2. `last` stores log scalars except thresholds. This evaluates a
#'    likelihood at given parameter values, so no change of prior measure
#'    or Jacobian arises. `dbtrows` uses `btZero` as a placeholder and
#'    sums the log densities plus the constants in `btData`.
#' 3. `first` locates the first row constant in a local copy. Adding
#'    \eqn{\log C} there includes it once in the whole model. The data
#'    passed to `bt_row_loglik()` keep the original row constants.
#'
#' @section What must not change:
#' Count the innovation density once. Keep the order normalization in
#' both graphs and out of pointwise scores.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-rows.R`
#'
#' @param binding Likelihood, loadings, effects, scalars and optional coefficients.
#' @param contributions Default coefficient expressions.
#' @param auxiliary Declared laws of the innovations.
#' @param design Joint predictor design.
#' @param priors Ungated parameter laws.
#' @return Fitting and replay statements, data and sampler declarations.
#' @noRd
.rows_code <- function(binding, contributions, auxiliary, design, priors) {
  likelihood <- binding$likelihood
  fields <- c("likelihood", "coefficients", "loadings", "scalars", "effects")
  if (!all(names(binding) %in% fields)) .model_stop(paste0("Bind this likelihood by ", paste0("'", fields, "'", collapse = ", "), "."))
  if (!identical(likelihood$identity, .design_identity(design))) .model_stop("Use the 'design' of the likelihood for its regression.")
  if (!is.null(binding$coefficients)) contributions <- binding$coefficients
  contributions <- .code_expressions(contributions, likelihood$columns, "one coefficient per design column.")
  loadings <- .code_loadings(binding$loadings, likelihood$size)
  scalars <- binding$scalars
  if (length(scalars) != length(likelihood$scalars) || !setequal(names(scalars), likelihood$scalars) ||
      !all(vapply(names(scalars), function(id) .row_scalar(scalars[[id]], id, likelihood) ||
                    is.character(scalars[[id]]) && .valid_ids(scalars[[id]]) && length(scalars[[id]]) == 1L, NA))) {
    .model_stop(paste0("Supply the 'scalars' ", paste0("'", likelihood$scalars, "'", collapse = ", "),
                       ", each a parameter, or a number: positive, except for a threshold, and below one for a probability."))
  }
  scalars <- as.list(scalars)[likelihood$scalars]
  effects <- .integrated_effects(auxiliary, binding$effects, sum(likelihood$size * likelihood$groups))
  n <- likelihood$n
  before <- 0L
  code <- replay <- character()
  data <- list(btData = as.double(likelihood$data), btZero = 0)
  first <- length(data$btData) - n + 1L
  data$btData[first] <- data$btData[first] + .threshold_orders(scalars[likelihood$thresholds], priors)
  terms <- where <- list()
  for (s in seq_along(likelihood$predictors)) {
    own <- likelihood$predictors[[s]]
    beta <- contributions[match(own$ids, design$ids)]
    load <- unlist(loadings[names(own$size)], use.names = FALSE)
    if (is.null(load)) load <- "0"
    count <- sum(own$size * own$groups)
    effect <- paste0("btEffect", s)
    # An average SD is the unit of the effects on the mean.
    unit <- if (s == 1L && "average" %in% names(scalars)) .law_text(scalars$average) else "1"
    shared <- c(sprintf("btBeta%d[%d] <- %s", s, seq_along(beta), beta),
                sprintf("btLoading%d[%d] <- %s", s, seq_along(load), load),
                sprintf("btEta[%d:%d] <- btpredict(btBeta%d,%s,btLoading%d,%s,btRows%d)", (s - 1L) * n + 1L, s * n, s, unit, s, effect, s))
    code <- c(code, if (count) sprintf("%s ~ dbtnormals(btIndex%d)", effect, s), shared)
    at <- before + seq_len(count)
    replay <- c(replay, if (count) sprintf("%s[%d] <- auxiliary%d", effect, seq_len(count), match(effects[at], names(auxiliary))), shared)
    where <- c(where, stats::setNames(sprintf("%s[%d]", rep(effect, count), seq_len(count)), effects[at]))
    data[[paste0("btRows", s)]] <- own$rows
    data[[if (count) paste0("btIndex", s) else effect]] <- if (count) seq_len(count) else 0
    terms[[s]] <- list(sd = unit, coefficients = beta, size = own$size, loadings = if (count) load else "0", family = likelihood$family,
                       effects = count, ids = own$ids)
    before <- before + count
  }
  text <- vapply(scalars, .law_text, "")
  last <- c(if (length(scalars)) sprintf("btScalar[%d] <- %s", seq_along(scalars), ifelse(names(scalars) %in% likelihood$thresholds, text, sprintf("log(%s)", text))),
            "btZero ~ dbtrows(btEta,btScalar,btData)")
  if (!length(scalars)) data$btScalar <- 0
  names(terms) <- names(likelihood$predictors)
  terms[[1L]]$thresholds <- unlist(scalars[likelihood$thresholds])
  terms[[1L]]$scalars <- scalars
  terms[[1L]]$positive <- setdiff(likelihood$scalars, c(likelihood$thresholds, likelihood$probabilities, "average"))
  given <- data[!grepl("^btIndex", names(data))]
  list(code = c(code, last), data = data, complete = TRUE, auxiliary = unlist(where)[names(auxiliary)], replay = c(replay, last), replay_data = given,
       terms = list(predictors = terms, family = likelihood$family, size = likelihood$size, replaced = !is.null(binding$coefficients)))
}

# The likelihood of K categories is zero unless the K - 1 thresholds increase.
# Independent draws of one continuous law have this order with the probability
# 1/(K - 1)!, so that the prior of ordered thresholds has the inverse factor.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Normalization of ordered thresholds
#'
#' `.rows_code()` adds this log factor to the joint score.
#'
#' @section Model and estimand of the threshold prior:
#' For \eqn{m=K-1} independent draws from a common continuous density
#' \eqn{p}, condition on \eqn{\tau_1<\cdots<\tau_m}. The target is the
#' log multiplier of \eqn{\prod_j p(\tau_j)} inside that region.
#'
#' @section Derivation:
#' 1. Exchangeability and zero tie probability give each permutation
#'    probability \eqn{1/m!}. Its inverse contributes \eqn{\log\Gamma(m+1)}.
#' 2. Fixed ordered values and models without thresholds have multiplier one.
#'
#' @section What must not change:
#' The factorial uses the number of thresholds. It requires identical
#' continuous laws and distinct draws.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-rows.R`
#'
#' @param thresholds Ordered values or parameter names.
#' @param priors Declared laws by name.
#' @return The log normalization added on the ordered region.
#' @noRd
.threshold_orders <- function(thresholds, priors) {
  if (!length(thresholds)) return(0)
  if (all(vapply(thresholds, is.numeric, NA))) {
    if (is.unsorted(unlist(thresholds), strictly = TRUE)) .model_stop("The values of the thresholds have to increase.")
    return(0)
  }
  laws <- lapply(thresholds, function(id) if (is.character(id)) priors[[id]])
  law <- laws[[1L]]
  if (anyDuplicated(unlist(thresholds)) || is.null(law) || inherits(law, "bt_mixture") || inherits(law, "structured_law") ||
      law$distribution == "point" || !all(vapply(laws, identical, NA, law))) {
    .model_stop("Give all thresholds the same continuous prior without a mixture or gate, or increasing values.")
  }
  lgamma(length(thresholds) + 1)
}

.row_scalar <- function(x, id, likelihood, length = 1L) {
  is.numeric(x) && length(x) == length && all(is.finite(x)) && (id %in% likelihood$thresholds || all(x > 0)) &&
    (!id %in% likelihood$probabilities || all(x < 1))
}

.law_text <- function(x) if (is.character(x)) x else .law_number(x)

# The model of one predictor given all others, for the declaration of its
# joint sampler
.predictor_view <- function(model, predictor, fail) {
  own <- model$reduced$predictors
  if (is.null(own)) {
    if (!is.null(predictor)) fail("This likelihood has one predictor.")
    return(model)
  }
  if (is.null(predictor)) predictor <- names(own)[1L]
  if (!is.character(predictor) || length(predictor) != 1L || !predictor %in% names(own)) {
    fail(paste0("Select one 'predictor' out of ", paste0("'", names(own), "'", collapse = ", "), "."))
  }
  fields <- as.list.environment(model, all.names = TRUE)
  fields$reduced <- c(own[[predictor]], list(predictor = match(predictor, names(own)), replaced = model$reduced$replaced))
  fields$design <- .design_part(model$design, own[[predictor]]$ids)
  bt_record("bt_model", fields)
}

# Log density of every observation (rows) at draws of the parameters (columns).
# 'parameters' has a matrix of this shape for each predictor, on the scale of
# its link, and one value per draw for each other parameter.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Conditional log likelihood by observation and draw
#'
#' Scores a `bt_rows()` model at supplied predictors and scalars.
#'
#' @section Model and estimand of pointwise row scores:
#' For draw \eqn{s}, condition on all predictors including offsets and
#' realized effects, and on all scalar parameters \eqn{\theta_s}. Return
#' \deqn{\ell_{is}=\log f(y_i\mid\eta_{is},\theta_s)}
#' with respect to counting measure for discrete outcomes and Lebesgue
#' measure on the response for continuous ones.
#'
#' @section Derivation:
#' 1. `linear` stacks the predictors in declaration order. `scalar`
#'    stacks log parameters except for the unchanged thresholds.
#' 2. `bt_row_values` gathers the parameters of each row within a draw,
#'    then adds `constant` to `bt::rows::log_density()`. With `average`,
#'    the scale of a row depends on all scale predictors in that column.
#'
#' @section What must not change:
#' Keep all likelihood constants and exclude priors, including the
#' normalization for ordering. Never integrate over effects here.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-rows.R`
#' * `tests/testthat/test-maths-t6.R`
#'
#' @param likelihood Record from `bt_rows()`.
#' @param parameters Predictor matrices and natural scalar values by draw.
#' @return Matrix of log densities or log masses, observations by draws.
#' @name bt_row_loglik
#' @noRd
NULL

bt_row_loglik <- function(likelihood, parameters) {
  if (!.rows_check(likelihood)) .model_stop("Supply a bt_rows() record.")
  own <- names(likelihood$predictors)
  if (!is.list(parameters) || !setequal(names(parameters), c(own, likelihood$scalars)) || anyDuplicated(names(parameters))) {
    .model_stop(paste0("Supply the 'parameters' ", paste0("'", c(own, likelihood$scalars), "'", collapse = ", "), "."))
  }
  draws <- ncol(parameters[[own[1L]]])
  for (id in own) {
    x <- parameters[[id]]
    if (!is.matrix(x) || !is.numeric(x) || !identical(dim(x), c(likelihood$n, draws)) || any(!is.finite(x))) {
      .model_stop("Supply each predictor as a matrix with one row per observation and one column per draw.")
    }
  }
  for (id in likelihood$scalars) {
    if (!.row_scalar(parameters[[id]], id, likelihood, draws)) {
      .model_stop(paste0("Supply one ", if (id %in% likelihood$thresholds) "finite" else "positive", " '", id, "'",
                         if (id %in% likelihood$probabilities) " below one", " per draw."))
    }
  }
  linear <- do.call(rbind, unname(parameters[own]))
  scalar <- if (length(likelihood$scalars)) do.call(rbind, unname(lapply(likelihood$scalars, function(id) {
    if (id %in% likelihood$thresholds) parameters[[id]] else log(parameters[[id]])
  }))) else matrix(0, 1L, draws)
  storage.mode(linear) <- storage.mode(scalar) <- "double"
  .Call(C_bt_row_values, as.double(likelihood$data), linear, scalar)
}
