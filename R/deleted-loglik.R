# Scores of single observations given the others that share a normal effect,
# for the likelihoods of bt_rows() and bt_latent_gaussian().
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Density of an observation given the others with the same effect
#'
#' Compiled integrals of `bt_deleted_loglik()` over the effect of a deleted observation.
#'
#' @section Model and estimand of a deleted observation:
#' At each draw the location of row \eqn{j} is \eqn{c_j+M_jz} with one effect \eqn{z\sim N(0,1)} of all rows. With the densities
#' \eqn{f_j} of the rows given their locations, the score of row \eqn{i} is
#' \deqn{\log p(y_i\mid y_{-i})=\log\int\varphi(z)\prod_jf_j\,dz-\log\int\varphi(z)\prod_{j\ne i}f_j\,dz.}
#'
#' @section Derivation:
#' 1. `bt_deleted_rows` evaluates both integrands at the same nodes \eqn{a+kh} of the trapezoidal rule. The second sum leaves out
#'    the term of row \eqn{i}. Terms of \eqn{\log f_i} without \eqn{z} cancel except in row \eqn{i}, and `rest()` adds them.
#' 2. Newton steps from `start`, each at most three prior SDs and halved until the integrand does not decrease, give a
#'    node \eqn{a} near a maximum of the first log integrand. Its curvature there is \eqn{-P}, and \eqn{P} is at least one.
#'    The step is \eqn{h=\min\{.84P^{-1/2},.7/\max_j(|M_j|/s_j)\}}, as in `bt_averaged_loglik()`.
#'    Here \eqn{s_j} is the unit in which \eqn{f_j} changes with its location: the scale \eqn{\sigma} of Student errors,
#'    \eqn{1/\mathrm{disc}} of ordered categories, \eqn{\sqrt{y/\mathrm{shape}}} of an inverse Gaussian response if it is below
#'    one, and one for most log or logit links. With \eqn{N} trials in total, \eqn{\{1-\exp(-e^x)\}^N} changes within
#'    \eqn{1/\log N}, and \eqn{\Phi(x)^N} within \eqn{1/\sqrt{2\log N}}.
#' 3. A product of densities without a concave logarithm can have several modes. For Student errors \eqn{P} is at least
#'    \eqn{1+\sum_jM_j^2/s_j^2}, because another mode can be narrower than the one of step 2. A bound \eqn{B} of the slope of
#'    all log densities ahead tells how far an integrand can rise. At a distance \eqn{d} from \eqn{z} in the direction \eqn{s=\pm1}
#'    it is at most \eqn{(B-sz)d-d^2/2} above its value. Nodes that this keeps below \eqn{e^{-20}} of every maximum so far are left out, and
#'    the search ends if it does so for every \eqn{d}. The bound is the sum of \eqn{|M_j|b_j}, where
#'    \eqn{b_j} is no smaller than the slope of \eqn{\log f_j} in its location at any location ahead (`rise()`). It is zero
#'    if the row has its peak behind. With the distance \eqn{d} of the location to \eqn{\mathrm{logit}(y)}, the other bounds are
#'    \eqn{(\nu+1)/(2\sigma\sqrt\nu)} for Student errors, \eqn{\phi d/4+1} for a beta response, as
#'    \eqn{|\psi(a)-\log a|<1/a}, \eqn{(1-\mu)[1+\phi\log\{1+(k-1)/\phi\}]} for \eqn{k} successes of a beta-binomial response with the mean
#'    \eqn{\mu} at \eqn{z}, and the same for failures with \eqn{\mu} in place of \eqn{1-\mu}, and
#'    \eqn{\mathrm{shape}/(4y)} below the peak of an inverse Gaussian response. Positive counts have a concave log density, up to
#'    a slope of one towards zero from the truncation at zero, so that the slope at the node, plus one in that case, is the bound. No count with the probability
#'    \eqn{p} of an extra zero has at most \eqn{\log\{1+(1-p)/(ep)\}}, the bound of \eqn{\max_v v/\{1+e^vp/(1-p)\}}.
#' 4. For the other families nodes are added on each side until every integrand decreases and is below \eqn{e^{-20}} of its maximum.
#' 5. The weights of `nodes` are the normalized second integrand, so that they average functions of \eqn{z} over
#'    \eqn{p(z\mid y_{-i})}. With a log link the square of the mean is proportional to \eqn{e^{2M_iz}}, and the variance
#'    of an inverse Gaussian response to \eqn{e^{3M_iz}}. The rules of steps 3 and 4 also apply to the product with the second integrand.
#' 6. With \eqn{\eta=c_j+M_jz}, the log densities of Poisson, logit, negative binomial, gamma, inverse Gaussian and cumulative logit
#'    rows are \eqn{a_j\eta-\sum_kw_{jk}g_{jk}(e^{p_{jk}+q_{jk}\eta})} and a constant, with \eqn{g(u)=u} or \eqn{\log(1+u)}. Each exponential
#'    changes by a constant factor between nodes, and logarithms with weight one are the logarithm of a product. Student rows have
#'    \eqn{-w_j\log(1+r_j^2)} with \eqn{r_j} linear in \eqn{z}. Beta, beta-binomial, zero-inflated and hurdle rows and the
#'    complementary log-log link have further functions of the same exponentials (`others()`). Their
#'    \eqn{\log\Gamma(x)} is Stirling's series at \eqn{x+8} minus \eqn{\log\{x(x+1)\cdots(x+7)\}}.
#'
#' @section What must not change:
#' Both integrals use the same nodes, and the placement of the nodes has no effect on the target.
#'
#' @section Decisions:
#' `2027-01-01-loo-averages-over-effects`
#'
#' @section Checks:
#' `tests/testthat/test-deleted-loglik.R`
#'
#' @param y,family,center,loading,deleted,start,parameters,size,nodes Arguments of `bt_deleted_loglik()`.
#' @return Scores and nodes.
#' @name bt_deleted_loglik
#' @noRd
NULL

#' Score observations given the others with the same effect
#'
#' Compute the log density of an observation given the other observations of its group at posterior draws,
#' with their normal effect integrated out. Leave-one-out cross-validation of generalized mixed models uses these scores.
#'
#' @param y The responses, as in [bt_rows()] or [bt_latent_gaussian()].
#' @param family A family of [bt_latent_gaussian()] (`"logit"`, `"probit"`, `"poisson"`, `"negbinomial"`, `"student"`)
#'   or of [bt_rows()] apart from `"gaussian"`.
#' @param center,loading Matrices with one row per observation and one column per draw. The location of an
#'   observation is `center + loading * z`, with one standard normal `z` per draw.
#' @param deleted The numbers of the observations to score.
#' @param start A value of `z` for each draw that is plausible given the data, such as the one of the draw. Zero by default.
#' @param parameters A named list with the other parameters of the family, such as `shape`, or `sigma` and `nu`, in the order of
#'   [bt_rows()] and on their natural scale: one value per draw, or a matrix like `center`.
#'   Ordered categories need `disc` and `threshold1`, `threshold2` and so on.
#' @param size The numbers of trials, or the number of ordered categories.
#' @param nodes Whether to return the nodes of the integrals.
#'
#' @details
#' All observations share one effect, but their loadings can differ. Any normal effects of a group have this form
#' if `z` is the total effect of one observation, and `center` has the part of the other effects that is independent of it.
#'
#' The integrals use the trapezoidal rule. Its step follows the scale on which the densities change, and the
#' nodes extend until the integrands are negligible. Errors are typically below .001. The nodes suffice for averages
#' of the response's mean and its square, and of probabilities, but not for every function of `z`.
#'
#' @returns A matrix of scores with one row per deleted observation and one column per draw. With `nodes`, a list with
#' these `values`, the nodes `z` (nodes by draws), and their `weights` (deleted observations by draws by nodes),
#' which average a function of `z` given the other observations.
#'
#' @seealso [bt_group_loglik()] for whole groups and [bt_averaged_loglik()] for other likelihoods.
#'
#' @examples
#' # four counts with a shared effect with an SD of .5 or 1
#' y <- c(1, 0, 3, 5)
#' center <- matrix(.4, 4, 2)
#' loading <- matrix(c(.5, 1), 4, 2, byrow = TRUE)
#' bt_deleted_loglik(y, "poisson", center, loading)
bt_deleted_loglik <- function(y, family, center, loading, deleted = seq_along(y), start = NULL, parameters = list(), size = NULL, nodes = FALSE) {
  rows <- .location_rows(y, family, center, loading, parameters, size)
  draws <- ncol(center)
  if (!is.numeric(deleted) || !length(deleted) || !all(deleted %in% seq_along(y))) .model_stop("Supply the numbers of the 'deleted' observations.")
  if (is.null(start)) start <- numeric(draws)
  if (!is.numeric(start) || length(start) != draws || any(!is.finite(start))) .model_stop("Supply one finite 'start' per draw.")
  if (!isTRUE(nodes) && !isFALSE(nodes)) .model_stop("Use TRUE or FALSE for 'nodes'.")
  storage.mode(loading) <- "double"
  out <- tryCatch(
    .Call(C_bt_deleted_rows, rows$law, rows$y, rows$size, rows$center, loading, as.double(start), rows$parameters, as.integer(deleted), nodes),
    error = function(e) .model_stop(conditionMessage(e))
  )
  if (nodes) stats::setNames(out, c("values", "z", "weights")) else out[[1L]]
}

# The data and parameters of observations with a location for compiled code
.location_rows <- function(y, family, center, loading, parameters, size) {
  families <- c(.latent_families, setdiff(names(.row_families), "gaussian"))
  if (!is.character(family) || length(family) != 1L || !family %in% families) {
    .model_stop(paste0("Use one 'family' out of ", paste0("'", unique(families), "'", collapse = ", "), "."))
  }
  n <- length(y)
  for (x in list(center, loading)) {
    if (!is.matrix(x) || !is.numeric(x) || nrow(x) != n || !ncol(x) || !identical(dim(x), dim(center)) || any(!is.finite(x))) {
      .model_stop("Supply 'center' and 'loading' as matrices with one row per observation and one column per draw.")
    }
  }
  draws <- ncol(center)
  if (family %in% .latent_families) {
    law <- length(.row_families) + match(family, .latent_families)
    own <- list(negbinomial = "shape", student = c("sigma", "nu"))[[family]]
    binomial <- family %in% c("logit", "probit")
    if (!is.numeric(y) || any(!is.finite(y)) || family != "student" && any(y < 0 | y != floor(y) | y >= 1e9)) .model_stop("Supply one response of the family per observation, and counts below 1e9.")
    if (!is.null(size) && !binomial) .model_stop("Only a binomial likelihood has a 'size', the number of trials.")
    size <- .gaussian_vector(size, n, "size", positive = TRUE)
    if (binomial && any(size != floor(size) | size >= 1e9 | y > size)) .model_stop("Supply whole numbers of trials in 'size', no smaller than the responses.")
    response <- list(y = as.double(y), size = size)
  } else {
    response <- .row_response(y, family, size)
    law <- response$code
    own <- c(names(.row_families[[family]])[-1L], if (family %in% .row_ordered) paste0("threshold", seq_len(size - 1)))
  }
  if (!is.list(parameters) || !identical(as.character(names(parameters)), as.character(own))) {
    .model_stop(if (length(own)) paste0("Supply the 'parameters' ", paste0("'", own, "'", collapse = ", "), " in this order.") else
      "The family has no other 'parameters'.")
  }
  encoded <- lapply(own, function(id) {
    x <- parameters[[id]]
    threshold <- startsWith(id, "threshold")
    if (!is.numeric(x) || !(identical(dim(x), dim(center)) || is.null(dim(x)) && length(x) == draws) || any(!is.finite(x)) ||
        !threshold && any(x <= 0) || id %in% c("zi", "hu") && any(x >= 1)) {
      .model_stop(paste0("Supply '", id, "' as one valid value per draw, or as a matrix of observations by draws."))
    }
    x <- if (threshold) x else log(x)
    storage.mode(x) <- "double"
    x
  })
  if (family %in% .row_ordered) {
    thresholds <- lapply(parameters[-1L], function(x) if (is.matrix(x)) x else matrix(x, n, draws, byrow = TRUE))
    if (any(unlist(Map(`-`, thresholds[-1L], thresholds[-length(thresholds)])) <= 0)) .model_stop("Supply increasing thresholds.")
  }
  storage.mode(center) <- "double"
  list(law = as.integer(law), y = response$y, size = response$size, center = center, parameters = encoded)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Likelihood of rows as a function of effects
#'
#' Evaluates the integrand of `bt_averaged_loglik()` for a model family.
#'
#' @section Model and estimand of the row likelihoods:
#' At draw \eqn{s} the location of row \eqn{i} is \eqn{\eta_{is}=c_{is}+d_i^\top b} on the scale of the link, with the effects \eqn{b}. For the sum \eqn{k} with the rows
#' \eqn{R_k} the value is \eqn{\sum_{i\in R_k}\log f(y_i\mid\eta_{is},\theta_{is})}, with every normalizing constant.
#'
#' @section Derivation:
#' 1. `bt_effect_rows` in C++ computes the terms that depend on \eqn{\eta} with the densities of `bt_deleted_loglik()`. Its vector code is for binomial
#'    logit, Poisson, negative binomial and Student rows with \eqn{|\eta|} up to 650, 650, 300 and \eqn{10^{100}}. Other rows use the scalar densities.
#' 2. A first call without effects returns the constants of each sum, which are added in R.
#'
#' @section What must not change:
#' The values are log densities of the responses, not ratios.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-averaged-loglik.R`
#'
#' @param y,family,center,design,part,parameters,size Arguments of `bt_effect_loglik()`.
#' @return A function of the effects and the draws.
#' @name bt_effect_loglik
#' @noRd
NULL

#' Log-likelihood as a function of several effects
#'
#' Evaluate the likelihood of observations whose locations move with effects, such as random effects. It is the integrand of
#' [bt_averaged_loglik()] for the families of [bt_deleted_loglik()]. With one sum per location it also gives the `ratio` of [bt_effect_law()].
#'
#' @inheritParams bt_deleted_loglik
#' @param center A matrix of observations by draws: the location if the effects are zero, on the scale of the link.
#' @param design A matrix of observations by effects: the change of the location with an effect.
#' @param part The sum that each observation belongs to, as numbers from one. All observations have a common sum by default.
#'
#' @returns A function of `effects`, a matrix with one row of effects per element of `draw`, and `draw`, the numbers of the draws, all by default. It returns
#'   a matrix with one row per element of `draw` and one column per sum of log-likelihoods.
#' @seealso [bt_averaged_loglik()]
#' @examples
#' # Counts of two groups
#' y <- c(2, 0, 4, 1)
#' design <- diag(2)[c(1, 1, 2, 2), ]
#' log_lik <- bt_effect_loglik(y, "poisson", matrix(.5, 4, 1), design, part = c(1, 1, 2, 2))
#' log_lik(rbind(c(0, 0), c(.2, -.1)), c(1, 1))
bt_effect_loglik <- function(y, family, center, design, part = NULL, parameters = list(), size = NULL) {
  n <- length(y)
  if (!n) .model_stop("Supply at least one observation in 'y'.")
  rows <- .location_rows(y, family, center, center, parameters, size)
  if (!is.matrix(design) || !is.numeric(design) || nrow(design) != n || any(!is.finite(design))) {
    .model_stop("Supply 'design' as a matrix with one row per observation and one column per effect.")
  }
  if (is.null(part)) part <- rep(1L, n)
  if (!is.numeric(part) || length(part) != n || any(!is.finite(part) | part < 1 | part > n | part != floor(part))) .model_stop("Supply one whole number of a sum per observation in 'part'.")
  storage.mode(design) <- "double"
  part <- as.integer(part)
  sums <- function(effects, draw) {
    tryCatch(.Call(C_bt_effect_rows, rows$law, rows$y, rows$size, rows$center, design, rows$parameters, part, max(part), effects, as.integer(draw)),
             error = function(e) .model_stop(conditionMessage(e)))
  }
  constant <- sums(NULL, seq_len(ncol(center)))
  function(effects, draw = seq_len(ncol(center))) {
    if (!is.numeric(draw) || any(!is.finite(draw) | draw < 1 | draw > ncol(center) | draw != floor(draw))) .model_stop("Supply the numbers of the draws in 'draw'.")
    if (!is.matrix(effects) || !is.numeric(effects) || ncol(effects) != ncol(design) || nrow(effects) != length(draw) || any(!is.finite(effects))) {
      .model_stop("Supply 'effects' as a matrix with one row per element of 'draw' and one column per effect.")
    }
    draw <- as.integer(draw)
    storage.mode(effects) <- "double"
    sums(effects, draw) + constant[draw, , drop = FALSE]
  }
}
