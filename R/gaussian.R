# A Gaussian linear mixed model in reduced form. The orthogonal factor of
# the weighted predictors splits the response into its projection and a
# residual that no coefficient can change. Every group effect is a linear
# map of independent standard Normal innovations and is integrated in the
# likelihood. The loadings are in units of the residual SD.
# src/gaussian_reduced.h states the identity.

.gaussian_vector <- function(x, n, label, positive = FALSE) {
  if (is.null(x)) return(rep(if (positive) 1 else 0, n))
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != n || any(!is.finite(x)) || (positive && any(x <= 0))) {
    .model_stop(paste0("Supply one finite ", if (positive) "positive ", label, " per observation."))
  }
  as.double(x)
}

.gaussian_random <- function(random, n) {
  if (!is.list(random) || (length(random) && !.valid_ids(names(random)))) {
    .model_stop("Supply a named list of random terms.")
  }
  lapply(random, function(term) {
    if (!is.list(term) || !setequal(names(term), c("Z", "group")) && !setequal(names(term), c("Z", "members"))) {
      .model_stop("A random term needs 'Z' and 'group', or 'Z' and 'members'.")
    }
    Z <- term$Z
    group <- term$group
    if (!is.matrix(Z) || !is.numeric(Z) || nrow(Z) != n || !ncol(Z) || any(!is.finite(Z))) {
      .model_stop("A random term needs one finite design row per observation.")
    }
    if (!is.null(term$members)) return(.gaussian_members(unname(Z), term$members, n))
    if (!is.numeric(group) || length(group) != n || anyNA(group) || any(group < 1 | group != floor(group)) ||
        !setequal(group, seq_len(max(group)))) {
      .model_stop("Number the groups of a random term consecutively from one.")
    }
    Z <- unname(Z)
    storage.mode(Z) <- "double"
    list(Z = Z, group = as.integer(group), copies = 1L, size = ncol(Z), groups = max(as.integer(group)))
  })
}

# Rows with a weight for every group. The effects of all groups are the
# coefficients of one group with the same loadings, those of the first column
# of Z first.
.gaussian_members <- function(Z, members, n) {
  if (!is.matrix(members) || !is.numeric(members) || nrow(members) != n || !ncol(members) || any(!is.finite(members)) ||
      any(colSums(members != 0) == 0)) {
    .model_stop("Supply 'members' as one row of finite weights per observation, with an observation for every group.")
  }
  groups <- ncol(members)
  expanded <- do.call(cbind, lapply(seq_len(ncol(Z)), function(j) Z[, j] * unname(members)))
  storage.mode(expanded) <- "double"
  list(Z = expanded, group = rep(1L, n), copies = groups, size = ncol(Z), groups = groups)
}

.random_size <- function(random, field) vapply(random, `[[`, 0L, field)

# The columns of a design and their order
.design_identity <- function(design) {
  digest::digest(list(design$ids, unname(design$matrix)), algo = "xxhash64", serializeVersion = 2L)
}

#' Gaussian mixed-model likelihood with integrated group effects
#'
#' Reduce the data of a Gaussian linear or linear mixed model once and supply
#' its likelihood to [bt_regression()]. Every group effect is
#' integrated analytically, so that only coefficients and covariance
#' parameters are sampled.
#'
#' @param design A [bt_design()] result.
#' @param y One finite response per observation.
#' @param weights Optional positive precision weights. The residual variance of
#'   an observation is `sd^2 / weights`.
#' @param offset Optional finite offset per observation. The default is zero.
#' @param random A named list with one entry per random term: the design
#'   `Z` (observations by random coefficients) and the consecutive
#'   `group` number of each observation. Instead of `group`, a matrix
#'   `members` (observations by groups) has the weight of every group in each
#'   observation, whose effect is the weighted sum of theirs: the weights of several
#'   memberships, or, for groups with the covariance matrix \eqn{K}, the rows of the
#'   Cholesky factor `t(chol(K))` of the observations' groups.
#' @param max_work The largest number of operations for one evaluation of the
#'   likelihood. A larger model is refused before its factorization is formed.
#' @param gaussian A `bt_gaussian()` result.
#' @param coefficients A matrix with one row per draw and one column per design
#'   column.
#' @param sd One positive residual SD per draw.
#' @param loadings A matrix with one row per draw and one column per loading, by
#'   term and in column order of each lower triangle including its diagonal.
#'   Columns are positional, as for `coefficients`. Use `NULL` only for
#'   a log likelihood without random terms.
#' @param seed An optional seed that leaves the random numbers of the session
#'   unchanged.
#'
#' @details
#' The effects of one group are \eqn{\sigma A z}{sigma A z}, where \eqn{A} is the
#' lower-triangular matrix of loadings and \eqn{z} is standard Normal. The
#' loadings are in units of the residual SD: a random SD `tau` has the
#' loading `"tau / sigma"`. A zero row removes its coefficient. Terms may be
#' crossed or nested, and may have different numbers of random coefficients.
#'
#' The weighted design is split into an orthonormal basis and a triangular
#' factor. The basis is formed for any design, including one with more columns
#' than observations or with aliased columns, and no rank is decided. After the
#' reduction, a change of the coefficients or of the residual SD costs one
#' quadratic form of the dimension of the basis. A change of a loading requires
#' one sparse factorization of the dimension of the group effects, in an
#' elimination order that is fixed when the data are reduced. Neither depends on
#' the number of observations.
#'
#' To sample a model, pass a list to the `gaussian` argument of
#' [bt_regression()]: `likelihood`, the record; `sd`, the JAGS
#' name of the residual SD (`"sigma"` by default); `coefficients`,
#' optional JAGS expressions that replace the regression coordinates; and
#' `loadings`, one square character matrix per random term.
#'
#' `bt_gaussian_effects()` draws the innovations \eqn{z} from their exact
#' conditional distribution, which completes the joint posterior sample.
#'
#' @returns `bt_gaussian()` returns a locked `bt_gaussian` record with the number of operations of one
#' evaluation in `work`. `bt_gaussian_loglik()` returns the normalized
#' log likelihood per draw. `bt_gaussian_effects()` returns a matrix with one
#' row per draw and the columns `term[group,coefficient]`, with group
#' varying fastest. These are standard normal innovations drawn conditionally.
#' Apply the loading matrix and residual SD to obtain group coefficients
#' in response units. With `members` also apply the membership weights
#' for each observation. A model above
#' `max_work` raises a `bt_gaussian_work_error`.
#'
#' @seealso \code{\link{bt_latent_gaussian}} for binomial, count and Student-t
#' models.
#'
#' @examples
#' data <- data.frame(x = c(-1, 0, 1, -1, 0, 1), g = rep(1:2, each = 3))
#' y <- c(.1, .4, 1.2, -.6, .3, .2)
#' design <- bt_design(~ x, data)
#' likelihood <- bt_gaussian(design, y, random = list(g = list(Z = matrix(1, 6, 1), group = data$g)))
#' bt_gaussian_loglik(likelihood, rbind(c(.2, .4)), .5, matrix(.3 / .5))
#'
#' half <- prior("normal", list(0, 1), list(0, Inf))
#' laws <- list(prior("normal", list(0, 1)), prior("normal", list(0, 1)))
#' model <- bt_regression(design, character(), list(),
#'                        c(setNames(laws, design$ids), list(sigma = half, tau = half)),
#'                        gaussian = list(likelihood = likelihood,
#'                                        loadings = list(g = matrix("tau / sigma"))))
#' \dontrun{
#' fit <- bt_fit(model, chains = 1, sample = 200, burnin = 100, adapt = 100, seed = 1)
#' }
#' @rdname bt_gaussian
bt_gaussian <- function(design, y, weights = NULL, offset = NULL, random = list(), max_work = Inf) {
  .design_check(design)
  X <- design$matrix
  n <- nrow(X)
  if (!is.numeric(y) || length(y) != n || any(!is.finite(y))) .model_stop("Supply one finite response per observation.")
  if (!.law_scalar(max_work) && !identical(max_work, Inf)) .model_stop("Supply one bound for 'max_work'.")
  weights <- .gaussian_vector(weights, n, "weight", positive = TRUE)
  random <- .gaussian_random(random, n)
  row_scale <- sqrt(weights)
  response <- row_scale * (as.double(y) - .gaussian_vector(offset, n, "offset"))
  # The basis keeps every direction of the predictors. No tolerance
  # decides a rank, and the triangular factor is never inverted.
  factor <- qr(row_scale * unname(X), LAPACK = TRUE)
  Q <- qr.Q(factor)
  R <- qr.R(factor)[, order(factor$pivot), drop = FALSE]
  projection <- drop(crossprod(Q, response))
  residual <- response - drop(Q %*% projection)
  # One refinement removes the rounding error of the first projection.
  correction <- drop(crossprod(Q, residual))
  projection <- projection + correction
  residual <- residual - drop(Q %*% correction)
  if (nrow(R) == n) residual[] <- 0
  built <- .Call(C_bt_gaussian_plan, R, projection, sum(residual^2), sum(log(weights)), cbind(residual, Q),
                 unname(lapply(random, function(term) row_scale * term$Z)),
                 unname(lapply(random, `[[`, "group")), unname(.random_size(random, "copies")), as.double(max_work))
  if (is.null(built[[1L]])) {
    .gaussian_work_stop(built[[2L]])
  }
  bt_record("bt_gaussian", list(plan = built[[1L]], output = nrow(R) * (nrow(R) + 1) / 2 + nrow(R) + 2, work = built[[2L]],
    n = n, columns = ncol(X), design = .design_identity(design), weights = weights, weighted = any(weights != weights[1L]),
    size = .random_size(random, "size"), groups = .random_size(random, "groups")))
}

# Other likelihoods have the same reduced form given latent variables, a weight
# and a linear term per row, which the sampler draws anew in each iteration.
# The rows keep the data that determine the reduction at any latent variables.
# The order of the families is that of src/latent_rows.h.
.latent_families <- c("logit", "probit", "negbinomial", "poisson", "student")

#' Non-Gaussian mixed-model likelihoods with integrated group effects
#'
#' Prepare the data of a binomial, count or Student-t mixed model so that
#' [bt_regression()] samples it with a conditionally Gaussian
#' likelihood, in which every group effect is integrated analytically.
#'
#' @param design A [bt_design()] result.
#' @param y The number of successes, the count, or the response of each
#'   observation.
#' @param family The likelihood given the linear predictor
#'   \eqn{\eta}{eta}: `"logit"` and `"probit"` for binomial data,
#'   `"poisson"` and `"negbinomial"` for counts with the mean
#'   \eqn{\exp(\eta)}{exp(eta)}, and `"student"` for responses with
#'   Student-t errors around \eqn{\eta}{eta}.
#' @param trials One positive integer per binomial observation, one by
#'   default. Successes must lie between zero and the trial count. All
#'   counts and trial numbers must be integers below one billion. Omit
#'   `trials` for the other families.
#' @param offset Optional fixed part of the linear predictor.
#' @param random A named list with one entry per random term: the design
#'   `Z` (observations by random coefficients) and the consecutive
#'   `group` number of each observation, or `members`, as in
#'   [bt_gaussian()].
#' @param max_work The largest number of operations for one evaluation of the
#'   integrated likelihood. A larger model is refused before its factorization is
#'   formed.
#'
#' @details
#' Each likelihood is Gaussian in the linear predictor given latent variables of
#' its observations:
#' \itemize{
#' \item logit and negative binomial with a small shape: one Polya-Gamma variable (Polson, Scott and
#' Windle, 2013). The Polya-Gamma shape is the trial count for logit and
#' the observed count plus the negative binomial shape otherwise.
#' Shapes up to four use exact draws for every whole unit. Larger
#' shapes use a sum of Gamma variables with the mean and variance of the exact
#' distribution, or an inverse Gaussian variable for large linear predictors.
#' The skewness of the sum, and of a fraction of a unit, is within
#' \eqn{3 \times 10^{-4}}{3e-4} of the exact one, and the variance of the inverse
#' Gaussian variable has a relative error below that.
#' \item probit: the sum of the latent Normal responses of the trials (Albert and
#' Chib, 1993), or a Gamma variable with its first three moments for more than
#' 100 trials with the same outcome.
#' \item Poisson: the times of two arrivals of a Poisson process, whose logarithms
#' have a normal mixture as their error (Fruehwirth-Schnatter et al., 2009). The
#' mixture approximates the distribution of the log arrival times.
#' For a single process it changes the expected score of an
#' observation by less than \eqn{3 \times 10^{-4}}{3e-4} of its standard deviation, for a
#' process whose number of arrivals is close to its mean. A row can use
#' several processes. The score error in SD units then grows with the
#' square root of their number. The sampler uses the identity that
#' \eqn{\exp(y\eta - e^\eta)}{exp(y eta - exp(eta))} is proportional to the likelihood of any other
#' count \eqn{c} times \eqn{\exp((y - c)\eta)}{exp((y - c) eta)}, and chooses
#' \eqn{c} close to the mean of the observation, also when the model fits the
#' count \eqn{y} badly. The choice follows the chain during adaptation and
#' only extends to new values later.
#' \item negative binomial with shape greater than `4 * max(y, 1)` for that row uses a Poisson count
#' given its Gamma distributed rate.
#' \item Student-t: the precision of the observation.
#' }
#' A negative binomial count with the mean \eqn{\mu}{mu} and the shape
#' \eqn{\phi}{phi} has the variance \eqn{\mu + \mu^2 / \phi}{mu + mu^2 / phi}. The
#' degrees of freedom are the shape of the Student-t likelihood. The shape is
#' updated given the linear predictor with the latent variables integrated out.
#'
#' The sampler integrates the group effects of the Gaussian likelihood as
#' [bt_gaussian()] does, updates the parameters, draws the group
#' effects given the parameters, and then draws new latent variables given the
#' linear predictor.
#'
#' To sample a model, pass a list to the `gaussian` argument of
#' [bt_regression()]: `likelihood`, the record;
#' `coefficients`, optional JAGS expressions that replace the regression
#' coordinates; `loadings`, one square character matrix per random term with
#' the lower-triangular factor of its covariance matrix; `sd`, the name of
#' the scale of Student-t errors, in whose units the loadings are; `shape`,
#' the name or value of the shape of a negative binomial or Student-t likelihood;
#' `effects`, the
#' names of the `auxiliary` laws of the standard Normal group effects, by
#' term with the group varying fastest; and `replay` with
#' `replay_data`, the JAGS statements and data of the observations given the
#' group effects. The fit contains one draw of the group effects per iteration.
#' Calculations after the fit, such as marginal likelihoods, use the statements
#' in `replay`.
#'
#' The sampler of [bt_gaussian_sampler()] also draws the
#' latent variables. For rare events, these variables carry much more
#' information than the data and slow the chain down. Except for Student-t
#' errors, the sampler therefore fits a Gaussian approximation of the likelihood during adaptation and alternates
#' these updates with joint updates under the approximation, which are accepted
#' by their exact Metropolis-Hastings ratio. The total of an R-squared budget is
#' also updated without latent variables, which helps when predictors
#' separate the outcomes.
#'
#' @returns A locked `bt_latent_gaussian` record with the number of operations of one evaluation in `work`. A
#' model above `max_work` raises a `bt_gaussian_work_error`.
#'
#' @references
#' Albert, J. H., and Chib, S. (1993). Bayesian analysis of binary and
#' polychotomous response data. \emph{Journal of the American Statistical
#' Association}, 88, 669-679.
#'
#' Fruehwirth-Schnatter, S., Fruehwirth, R., Held, L., and Rue, H. (2009). Improved
#' auxiliary mixture sampling for hierarchical models of non-Gaussian data.
#' \emph{Statistics and Computing}, 19, 479-492.
#'
#' Polson, N. G., Scott, J. G., and Windle, J. (2013). Bayesian inference for
#' logistic models using Polya-Gamma latent variables. \emph{Journal of the
#' American Statistical Association}, 108, 1339-1349.
#'
#' @seealso \code{\link{bt_gaussian}} for Gaussian models.
#'
#' @examples
#' data <- data.frame(x = c(-1, 0, 1, -1, 0, 1), g = rep(1:2, each = 3))
#' y <- c(1, 2, 4, 0, 1, 3)
#' design <- bt_design(~ x, data)
#' likelihood <- bt_latent_gaussian(design, y, "logit", trials = rep(5, 6),
#'                                  random = list(g = list(Z = matrix(1, 6, 1), group = data$g)))
#' normal <- prior("normal", list(0, 1))
#' ids <- design$ids
#' model <- bt_regression(
#'   design, character(), list(),
#'   c(setNames(list(normal, normal), ids), list(tau = prior("normal", list(0, 1), list(0, Inf)))),
#'   auxiliary = list(z1 = normal, z2 = normal),
#'   gaussian = list(
#'     likelihood = likelihood, loadings = list(g = matrix("tau")), effects = c("z1", "z2"),
#'     replay = c("u[1] <- tau * z1", "u[2] <- tau * z2",
#'                sprintf("for (i in 1:N) { y[i] ~ dbin(ilogit(%s*X[i,1] + %s*X[i,2] + u[g[i]]), 5) }",
#'                        ids[1], ids[2])),
#'     replay_data = list(y = y, g = data$g)))
#' \dontrun{
#' fit <- bt_fit(model, chains = 1, sample = 200, burnin = 100, adapt = 100, seed = 1)
#' }
bt_latent_gaussian <- function(design, y, family, trials = NULL, offset = NULL, random = list(), max_work = Inf) {
  .design_check(design)
  X <- unname(design$matrix)
  storage.mode(X) <- "double"
  n <- nrow(X)
  if (!is.character(family) || length(family) != 1L || !family %in% .latent_families) {
    .model_stop(paste0("Use one 'family' out of ", paste0("'", .latent_families, "'", collapse = ", "), "."))
  }
  whole <- function(x) is.numeric(x) && length(x) == n && all(is.finite(x)) && all(x == floor(x)) && all(x < 1e9)
  binomial <- family %in% c("logit", "probit")
  if (!binomial && !is.null(trials)) .model_stop("Only binomial data have trials.")
  if (is.null(trials)) trials <- rep(1, n)
  if (!whole(trials) || any(trials < 1)) .model_stop("Supply one positive whole number of trials per observation.")
  if (binomial && (!whole(y) || any(y < 0 | y > trials))) .model_stop("Supply one whole number of successes out of the trials per observation.")
  if (family %in% c("negbinomial", "poisson") && (!whole(y) || any(y < 0))) .model_stop("Supply one whole-number count below 1e9 per observation.")
  if (!is.numeric(y) || length(y) != n || any(!is.finite(y))) .model_stop("Supply one finite response per observation.")
  if (!.law_scalar(max_work) && !identical(max_work, Inf)) .model_stop("Supply one bound for 'max_work'.")
  y <- as.double(y)
  trials <- as.double(trials)
  random <- .gaussian_random(random, n)
  built <- .Call(C_bt_latent_rows, X, match(family, .latent_families), y, .gaussian_vector(offset, n, "offset"), trials,
                 unname(lapply(random, `[[`, "Z")), unname(lapply(random, `[[`, "group")), unname(.random_size(random, "copies")), as.double(max_work))
  if (is.null(built[[1L]])) .gaussian_work_stop(built[[2L]])
  # Rough latent variables, which the first update replaces
  mean <- y + .5
  start <- switch(family, logit = c(trials / 4, y - trials / 2), probit = c(trials, sqrt(2 / pi) * (2 * y - trials)),
                  negbinomial = c(mean, mean * log(mean)) / (1 + mean), poisson = c(mean, mean * log(mean) - .5),
                  student = c(rep(1, n), y))
  bt_record("bt_latent_gaussian", list(rows = built[[1L]], output = built[[3L]], family = family, start = start, work = built[[2L]],
    n = n, columns = ncol(X), design = .design_identity(design), weighted = any(trials != trials[1L]), size = .random_size(random, "size"),
    groups = .random_size(random, "groups")))
}

.gaussian_work_stop <- function(work) {
  .model_stop(sprintf("The grouping factors need %.2g operations per evaluation of the likelihood.", work),
              "bt_gaussian_work_error")
}

# The likelihood statements and their data. 'binding' names the JAGS
# expressions of the residual SD, coefficients and loadings. A likelihood
# with latent variables also names the auxiliary law of each group effect
# ('effects') and brings the statements and data of its observations given
# these effects ('replay', 'replay_data') for the calculations after a fit.
# Two families have a 'shape', a positive parameter or number.
.gaussian_code <- function(binding, contributions, auxiliary = NULL, design = NULL, priors = NULL) {
  gaussian <- if (is.list(binding)) binding$likelihood
  latent <- .latent_check(gaussian)
  family <- if (latent) gaussian$family else "gaussian"
  shaped <- family %in% c("negbinomial", "student")
  fields <- c(if (family %in% c("gaussian", "student")) "sd", if (shaped) "shape", if (latent) c("effects", "replay", "replay_data"))
  if (!is.list(binding) || !all(names(binding) %in% c("likelihood", "coefficients", "loadings", fields))) {
    .model_stop(paste0("Bind this likelihood by ", paste0("'", c("likelihood", "coefficients", "loadings", fields), "'", collapse = ", "), "."))
  }
  if (!latent) .gaussian_check(gaussian)
  if (!identical(gaussian$design, .design_identity(design))) .model_stop("Build the likelihood and the regression from the same design.")
  if (!is.null(binding$coefficients)) contributions <- binding$coefficients
  contributions <- .code_expressions(contributions, gaussian$columns, "one coefficient per design column.")
  sd <- .code_expressions(if (!"sd" %in% fields) "1" else if (is.null(binding$sd)) "sigma" else binding$sd, 1L, "the name of the residual SD.")
  loadings <- unlist(.code_loadings(binding$loadings, gaussian$size), use.names = FALSE)
  if (!length(loadings)) loadings <- "0"
  terms <- list(sd = sd, coefficients = contributions, size = gaussian$size, loadings = loadings,
                replaced = !is.null(binding$coefficients), family = family)
  code <- c(sprintf("btBeta[%d] <- %s", seq_along(contributions), contributions),
            sprintf("btLoading[%d] <- %s", seq_along(loadings), loadings),
            sprintf("btScale <- %s", sd),
            "btState <- btreduce(btLoading,btPlan,btSize)",
            "btZero ~ dbtreduced(btBeta,btScale,btState,btPlan)")
  if (!latent) {
    if (length(auxiliary)) .model_stop("A Gaussian likelihood integrates every group effect.")
    return(list(code = code, terms = terms, data = list(btPlan = gaussian$plan, btSize = gaussian$output, btZero = 0)))
  }
  count <- sum(gaussian$size * gaussian$groups)
  effects <- .integrated_effects(auxiliary, binding$effects, count)
  if (!is.character(binding$replay) || !length(binding$replay) || !is.list(binding$replay_data)) {
    .model_stop("Supply the observations given the effects.")
  }
  shape <- if (shaped) binding$shape else 1
  if (length(shape) != 1L || !(.law_scalar(shape) && shape > 0 || is.character(shape) && .valid_ids(shape))) {
    .model_stop("Supply the 'shape' of this likelihood, a parameter or a positive number.")
  }
  if (is.character(shape)) {
    code <- c(code, sprintf("btShape <- %s", shape))
    terms$shape <- shape
  }
  code <- c(code, "btLatent ~ dbtlatent(btStart,btShape)", "btPlan <- btweigh(btLatent,btRows)",
            if (count) "btEffect ~ dbteffects(btBeta,btScale,btLoading,btPlan,btIndex)")
  list(code = code, terms = terms, data = c(list(btRows = gaussian$rows, btStart = gaussian$start, btSize = gaussian$output, btZero = 0),
                             if (is.numeric(shape)) list(btShape = shape), if (count) list(btIndex = seq_len(count))),
       auxiliary = sprintf("btEffect[%d]", match(names(auxiliary), effects)),
       replay = binding$replay, replay_data = binding$replay_data, complete = FALSE)
}

.code_expressions <- function(x, count, label) {
  if (!is.character(x) || length(x) != count || anyNA(x) || any(!nzchar(x))) .model_stop(paste("Supply", label))
  unname(x)
}

# The lower triangle of the loadings of every random term, by column
.code_loadings <- function(loadings, size) {
  if (length(loadings) != length(size) || !setequal(names(loadings), names(size)) || !all(vapply(names(size), function(id) {
    is.matrix(loadings[[id]]) && identical(unname(dim(loadings[[id]])), rep(size[[id]], 2L))
  }, NA))) .model_stop("Supply one square matrix of loadings per random term.")
  lapply(stats::setNames(nm = names(size)), function(id) {
    L <- loadings[[id]]
    .code_expressions(L[lower.tri(L, diag = TRUE)], size[[id]] * (size[[id]] + 1L) / 2L, "one expression per loading.")
  })
}

# The names of the innovations of all group effects in the order of the plan
.integrated_effects <- function(auxiliary, effects, count) {
  if (!all(vapply(auxiliary, function(law) {
    isTRUE(law$distribution == "normal" && law$parameters$mean == 0 && law$parameters$sd == 1 && law$lower == -Inf && law$upper == Inf)
  }, NA))) .model_stop("Integrated group effects need standard normal auxiliary laws. Put scales and correlations into the loadings.")
  if (length(effects) != count || !setequal(effects, names(auxiliary)) || anyDuplicated(effects)) {
    .model_stop("Name one auxiliary law per group effect.")
  }
  effects
}

.latent_check <- function(likelihood) {
  inherits(likelihood, "bt_latent_gaussian") && is.environment(likelihood) && environmentIsLocked(likelihood)
}

.gaussian_check <- function(gaussian) {
  if (!inherits(gaussian, "bt_gaussian") || !is.environment(gaussian) || !environmentIsLocked(gaussian)) {
    .model_stop("Supply a Gaussian likelihood record.")
  }
}

.gaussian_values <- function(gaussian, coefficients, sd, loadings, effects) {
  .gaussian_check(gaussian)
  if (!is.matrix(coefficients) || !is.numeric(coefficients) || ncol(coefficients) != gaussian$columns ||
      any(!is.finite(coefficients))) .model_stop("Supply one row of coefficients per draw.")
  if (!is.numeric(sd) || length(sd) != nrow(coefficients) || any(!is.finite(sd) | sd <= 0)) {
    .model_stop("Supply one positive residual SD per draw.")
  }
  if (is.null(loadings)) loadings <- matrix(0, nrow(coefficients), 0L)
  if (!is.matrix(loadings) || !is.numeric(loadings) || nrow(loadings) != length(sd) ||
      ncol(loadings) != sum(gaussian$size * (gaussian$size + 1L) / 2L) || any(!is.finite(loadings))) {
    .model_stop("Supply one row of covariance loadings per draw.")
  }
  coefficients <- t(unname(coefficients))
  loadings <- t(unname(loadings))
  storage.mode(coefficients) <- storage.mode(loadings) <- "double"
  .Call(C_bt_gaussian_values, gaussian$plan, coefficients, as.double(sd), loadings, effects)
}

#' @rdname bt_gaussian
bt_gaussian_loglik <- function(gaussian, coefficients, sd, loadings = NULL) {
  drop(.gaussian_values(gaussian, coefficients, sd, loadings, FALSE))
}

# The innovations are independent of the chain given its parameters, so
# that one draw per retained row completes the joint posterior sample.
#' @rdname bt_gaussian
bt_gaussian_effects <- function(gaussian, coefficients, sd, loadings, seed = NULL) {
  .gaussian_check(gaussian)
  if (!length(gaussian$size)) .model_stop("This Gaussian likelihood has no random terms.")
  values <- t(bt_with_seed(seed, .gaussian_values(gaussian, coefficients, sd, loadings, TRUE)))
  colnames(values) <- unlist(lapply(names(gaussian$size), function(id) {
    sprintf("%s[%d,%d]", id, rep(seq_len(gaussian$groups[[id]]), gaussian$size[[id]]),
            rep(seq_len(gaussian$size[[id]]), each = gaussian$groups[[id]]))
  }))
  values
}

# Posterior density of the shape of a likelihood at points: its density given
# the linear predictor and the scale, averaged over the draws. This density is
# proportional to the prior times the likelihood of the shape, which panels of
# Gauss-Legendre rules between quantiles of the draws and of the prior
# integrate. The likelihood is taken as constant beyond the panels.
#' Posterior density of the shape of a likelihood
#'
#' Estimate the posterior density of the shape of a negative binomial or Student-t
#' likelihood at given points. The density given the linear predictor and the scale is
#' computed for each selected draw and averaged with equal weights.
#' This allows evaluation in a sparsely sampled tail. Inspect the Monte Carlo
#' error and quadrature change there.
#'
#' @param likelihood A [bt_latent_gaussian()] record of the data.
#' @param linear The linear predictor with any offset and group effects: one row per
#'   observation and one column per draw.
#' @param shape Positive, finite, varying posterior draws of the shape, one per
#'   column of `linear`. All draws place the quadrature nodes before thinning.
#' @param prior A proper continuous [prior()] law on positive shapes.
#' @param at Positive points at which to evaluate the density.
#' @param sd The scale of Student-t errors, one value or one per draw.
#' @param chain The chain of each draw, for the Monte Carlo error. By default, all draws are from one chain.
#' @param max_draws Maximum number of draws to average, an integer of at least two.
#'   More draws are thinned evenly in input order.
#'
#' @details
#' Given the linear predictor and the scale, the density of the shape is proportional to
#' its prior times the likelihood. Gauss-Legendre rules on the log scale, between
#' quantiles of the draws and representable quantiles of the prior, integrate this product. Beyond them the
#' likelihood is approximated by its endpoint values. At large shapes it
#' approaches its Poisson or normal limit.
#'
#' @returns A list with the points `at`, the densities `values`, their `ratio` to
#' the prior density, the relative Monte Carlo error `relative_mcse`, the largest
#' contribution of one draw `max_weight_share`, the relative change with half of the
#' quadrature nodes `quadrature_relative_change` (six instead of twelve
#' per panel) and the number of `draws` used in the average.
#'
#' @seealso [bt_gaussian_ordinate()] for regression coefficients.
#'
#' @examples
#' y <- c(0, 3, 1, 8, 2, 0, 5, 1)
#' likelihood <- bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, "negbinomial")
#' # draws of the log mean and of the shape
#' linear <- matrix(rnorm(200, .9, .3), 8, 200, byrow = TRUE)
#' shape <- exp(rnorm(200, .5, .6))
#' bt_shape_ordinate(likelihood, linear, shape, prior("invgamma", list(.4, .3)), c(1, 5))
bt_shape_ordinate <- function(likelihood, linear, shape, prior, at, sd = NULL, chain = NULL, max_draws = 2000L) {
  if (!.latent_check(likelihood) || !likelihood$family %in% c("negbinomial", "student")) {
    .model_stop("Supply a bt_latent_gaussian() record of a likelihood with a shape.")
  }
  n <- likelihood$n
  if (!is.matrix(linear) || !is.numeric(linear) || nrow(linear) != n || ncol(linear) < 2L || any(!is.finite(linear))) {
    .model_stop("Supply the linear predictor as one row per observation and one column per draw.")
  }
  draws <- ncol(linear)
  if (is.null(sd) && likelihood$family != "student") sd <- 1
  if (!is.numeric(sd) || !length(sd) %in% c(1L, draws) || any(!is.finite(sd) | sd <= 0)) {
    .model_stop("Supply one positive 'sd', or one per draw.")
  }
  sd <- rep_len(as.double(sd), draws)
  if (!is.numeric(shape) || length(shape) != draws || any(!is.finite(shape) | shape <= 0) || !isTRUE(stats::sd(shape) > 0)) {
    .model_stop("Supply one positive draw of the shape per column that vary.")
  }
  if (!inherits(prior, "bt_law") || prior$distribution == "point" || prior$lower < 0) .model_stop("Supply the prior law of the shape.")
  .require_proper(prior, "the prior of the shape of this likelihood, which is flat in its tail")
  if (!is.numeric(at) || !length(at) || any(!is.finite(at) | at <= 0)) .model_stop("Supply positive points.")
  if (!.draw_integer(max_draws, 2L)) .model_stop("Use at least two draws.")
  if (is.null(chain)) chain <- rep(1L, draws)
  if (length(chain) != draws || anyNA(chain)) .model_stop("Supply one 'chain' per draw.")
  use <- unique(round(seq(1, draws, length.out = min(draws, max_draws))))
  linear <- linear[, use, drop = FALSE]
  storage.mode(linear) <- "double"
  x <- log(shape)
  breaks <- unique(stats::quantile(x, c(0, .005, .03, .1, .25, .5, .75, .9, .97, .995, 1), names = FALSE))
  # Wider and wider panels reach the tails of the prior, or the limits of
  # doubles when its quantiles are beyond them.
  steps <- max(diff(breaks)) * 3^(0:7)
  tail <- function(p, limit) {
    q <- vapply(p, function(p) tryCatch(log(bt_quantile(prior, p)), bt_error = function(e) limit), 0)
    pmin(pmax(q, -700), 700)
  }
  low <- tail(c(1e-4, .01), -700)
  high <- tail(c(.99, 1 - 1e-4), 700)
  below <- breaks[1L] - steps
  above <- breaks[length(breaks)] + steps
  breaks <- c(breaks, below[1L], above[1L], below[below > min(low)], above[above < max(high)], low, high)
  breaks <- sort(unique(pmin(pmax(breaks, log(prior$lower), -700), log(prior$upper), 700)))
  heights <- function(nodes) {
    rule <- bt_gl_rule(nodes)
    node <- as.vector(outer(rule$x, diff(breaks)) + rep(breaks[-length(breaks)], each = nodes))
    ends <- exp(breaks[c(1L, length(breaks))])
    outside <- bt_law_probability(prior, ends)
    mass <- c(bt_log_density(prior, exp(node)) + node + log(as.vector(outer(rule$w, diff(breaks)))),
              log(outside$below[1L]), log(outside$above[2L]))
    value <- .Call(C_bt_shape_values, likelihood$rows, linear, sd[use], as.double(c(at, exp(node), ends)))
    point <- value[seq_along(at), , drop = FALSE]
    value <- value[-seq_along(at), , drop = FALSE] + mass
    top <- apply(value, 2L, max)
    exp(point - rep(top + log(colSums(exp(value - rep(top, each = nrow(value))))), each = length(at)))
  }
  height <- heights(12L)
  ratio <- rowMeans(height)
  if (any(!is.finite(ratio))) .ordinate_error("The posterior density of the shape is not representable.")
  list(at = at, values = ratio * exp(bt_log_density(prior, at)), ratio = ratio,
       relative_mcse = vapply(seq_along(at), function(j) if (ratio[j] > 0) bt_mean_mcse(height[j, ] / ratio[j], chain[use]) else NA_real_, 0),
       max_weight_share = ifelse(ratio > 0, apply(height, 1L, max) / rowSums(height), NA_real_),
       quadrature_relative_change = ifelse(ratio > 0, abs(rowMeans(heights(6L)) / ratio - 1), 0), draws = length(use))
}

# Log likelihood of the observations of every group with its normal effects
# integrated out, for likelihoods without a closed form. The mode of each
# integrand centers a product of Gauss-Hermite rules. A finer rule at some of
# the draws measures the error.
.group_nodes <- c(15L, 11L, 7L, 5L)

.hermite_rule <- function(n) {
  J <- matrix(0, n, n)
  J[cbind(seq_len(n - 1L), 2:n)] <- J[cbind(2:n, seq_len(n - 1L))] <- sqrt(seq_len(n - 1L))
  x <- eigen(J, symmetric = TRUE, only.values = TRUE)$values
  # The weight is 1 / sum(h_j(x)^2) for the orthonormal polynomials h_0, h_1, ...
  before <- 0
  h <- rep(1, n)
  total <- h
  for (j in seq_len(n - 1L)) {
    now <- (x * h - sqrt(j - 1) * before) / sqrt(j)
    before <- h
    h <- now
    total <- total + h^2
  }
  cbind(x, -log(total), deparse.level = 0L)
}

#' Integrate group effects out of a non-Gaussian likelihood
#'
#' Compute the log-likelihood of all observations of each group at posterior draws,
#' with the normal effects of the group integrated out numerically. Leave-one-group-out
#' cross-validation uses these values.
#'
#' @param likelihood A [bt_latent_gaussian()] record of the data. Its own
#'   random terms are not used.
#' @param linear The linear predictor without the effects to integrate, and with any
#'   offset: one row per observation and one column per draw.
#' @param group The consecutive group number of each observation, starting at one.
#' @param random A list with one entry per random term of these groups: the design
#'   `Z` (observations by effects) and `loadings`, an array of draws by effects
#'   by effects with a factor \eqn{L} of the covariance matrix \eqn{LL'} of the effects.
#'   Supply these factors on the linear predictor scale, including any
#'   Student t scale multiplier. Separate entries use independent innovations.
#' @param sd The scale of Student-t errors, one value or one per draw.
#' @param shape The shape of a negative binomial or Student-t likelihood, one value or
#'   one per draw.
#'
#' @details
#' The integral has no closed form for these likelihoods. It is computed by adaptive
#' Gauss-Hermite quadrature (Pinheiro and Bates, 1995): a product rule with 15, 11, 7 or 5
#' nodes per dimension for one to four dimensions, centered at the mode of the integrand
#' and scaled by its curvature. The number of dimensions is the rank of the effects in the
#' observations of the group, so a group never has more dimensions than observations. More
#' than four signal an error of class `bt_quadrature_unavailable`.
#'
#' Student-t errors can give an integrand with several modes. The rule is then less
#' accurate.
#'
#' @returns A list with `values`, a matrix of log-likelihoods with one row per group and one
#' column per draw, and `quadrature_change`, the largest change of a value when up to
#' 50 of the draws use a rule with twice the nodes plus one per dimension.
#' The check combines up to 25 evenly spaced draws and up to 25 with the
#' largest summed squared loadings weighted by column mean squares. The change describes the refinement of the rule
#' and is no bound of its error, which is larger for several effects with large SDs.
#'
#' @references
#' Pinheiro, J. C., and Bates, D. M. (1995). Approximations to the log-likelihood
#' function in the nonlinear mixed-effects model. \emph{Journal of Computational and
#' Graphical Statistics}, 4, 12-35.
#'
#' @seealso [bt_gaussian_loglik()] for the exact integral of a Gaussian
#' likelihood.
#'
#' @examples
#' y <- c(1, 0, 3, 5, 2, 4)
#' likelihood <- bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, "poisson")
#' # two draws of the intercept and of the SD of the group effects
#' linear <- matrix(c(.6, .9), 6, 2, byrow = TRUE)
#' term <- list(Z = matrix(1, 6, 1), loadings = array(c(.5, .8), c(2, 1, 1)))
#' bt_group_loglik(likelihood, linear, rep(1:2, each = 3), list(term))
bt_group_loglik <- function(likelihood, linear, group, random, sd = NULL, shape = NULL) {
  if (!.latent_check(likelihood)) .model_stop("Supply a bt_latent_gaussian() record.")
  n <- likelihood$n
  if (!is.matrix(linear) || !is.numeric(linear) || nrow(linear) != n || !ncol(linear) || any(!is.finite(linear))) {
    .model_stop("Supply the linear predictor as one row per observation and one column per draw.")
  }
  draws <- ncol(linear)
  storage.mode(linear) <- "double"
  if (!is.numeric(group) || length(group) != n || anyNA(group) || !setequal(group, seq_len(max(group)))) {
    .model_stop("Number the groups of the observations consecutively.")
  }
  group <- as.integer(group)
  if (!is.list(random) || !length(random)) .model_stop("Supply the design and loadings of one or more random terms.")
  random <- lapply(random, function(term) {
    if (!is.list(term) || !is.matrix(term$Z) || !is.numeric(term$Z) || nrow(term$Z) != n || any(!is.finite(term$Z)) ||
        !is.numeric(term$loadings) || !identical(as.integer(dim(term$loadings)), c(draws, rep(ncol(term$Z), 2L))) ||
        any(!is.finite(term$loadings))) {
      .model_stop("Supply the design 'Z' of each random term and its 'loadings' as an array of draws by effects by effects.")
    }
    storage.mode(term$Z) <- storage.mode(term$loadings) <- "double"
    term
  })
  positive <- function(x, needed, label) {
    if (!needed) return(rep(1, draws))
    if (!is.numeric(x) || !length(x) %in% c(1L, draws) || any(!is.finite(x) | x <= 0)) .model_stop(paste("Supply one positive", label, "per draw."))
    rep_len(as.double(x), draws)
  }
  sd <- positive(sd, likelihood$family == "student", "'sd'")
  shape <- positive(shape, likelihood$family %in% c("negbinomial", "student"), "'shape'")
  Z <- unname(lapply(random, `[[`, "Z"))
  evaluate <- function(at, nodes) {
    # Parts of a few draws leave the calculation interruptible.
    parts <- split(at, (seq_along(at) - 1L) %/% 100L)
    do.call(cbind, lapply(unname(parts), function(s) .Call(C_bt_group_loglik, likelihood$rows, linear[, s, drop = FALSE], Z,
      unname(lapply(random, function(term) term$loadings[s, , , drop = FALSE])), group, sd[s], shape[s], lapply(nodes, .hermite_rule))))
  }
  out <- tryCatch(evaluate(seq_len(draws), .group_nodes), error = function(e) {
    if (!grepl("too many effects", conditionMessage(e), fixed = TRUE)) stop(e)
    .model_stop(sprintf("The integral over more than %d effects per group is unavailable.", length(.group_nodes)), "bt_quadrature_unavailable")
  })
  # The rule is least accurate for large effects.
  size <- numeric(draws)
  for (term in random) for (j in seq_len(ncol(term$Z))) {
    size <- size + rowSums(matrix(term$loadings[, j, ], draws)^2) * mean(term$Z[, j]^2)
  }
  some <- unique(c(round(seq(1, draws, length.out = min(draws, 25L))), utils::head(order(-size), 25L)))
  change <- max(abs(evaluate(some, 2L * .group_nodes + 1L) - out[, some, drop = FALSE]))
  if (!all(is.finite(out)) || !is.finite(change)) .model_stop("The likelihood of a group is not representable.")
  list(values = out, quadrature_change = change)
}
