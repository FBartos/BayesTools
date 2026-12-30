# Posterior quantities of regression coefficients from a reduced likelihood.
# In every draw the coefficients with a Normal prior given the recorded scales
# are integrated together with the group effects. The marginal likelihoods of
# the models with and without a term follow in closed form, so that the
# averages do not depend on the models that the chain visited. A t or Laplace
# prior is a scale mixture. A draw of its scale from the law given the
# coefficient, or from the prior of an excluded one, completes the draw. The
# prior of a single coefficient may have any density.

.gaussian_unavailable <- function(message) .model_stop(message, "BayesTools_ordinate_unavailable")

# Precision of the Normal law of x with this SD, given x itself.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Conditional precision in a Normal scale mixture
#'
#' Completes the draws used by `.conditional_priors()`.
#'
#' @section Model and estimand of the mixing precision:
#' For location \eqn{m} and scale \eqn{s} (`sd`), write
#' \eqn{z=(x-m)/s}, with \eqn{Z\mid L\sim N(0,1/L)}.
#' Draw the precision \eqn{L/s^2} given \eqn{X=x}. The Normal prior
#' has \eqn{L=1}. A flat prior has zero quadratic penalty.
#'
#' @section Derivation:
#' 1. For Student t with \eqn{\nu} degrees of freedom, including Cauchy
#'    at \eqn{\nu=1}, multiply the Gamma prior with shape and rate
#'    \eqn{\nu/2} by \eqn{\sqrt{L/(2\pi)}\exp(-Lz^2/2)/s}. Hence
#'    \deqn{L\mid z\sim\mathrm{Gamma}((\nu+1)/2,(\nu+z^2)/2).}
#' 2. For Laplace density \eqn{e^{-|z|}/(2s)}, the variance
#'    \eqn{V=1/L} is exponential with rate \eqn{1/2}. Changing variables
#'    contributes \eqn{L^{-2}}. With \eqn{a=|z|} this gives
#'    \deqn{p(L\mid z)=(2\pi L^3)^{-1/2}\exp[-(aL-1)^2/(2L)].}
#' 3. Set \eqn{2y=(aL-1)^2/L}. For \eqn{a>0} each half chi-square
#'    draw `y` gives roots \eqn{1/r,r/a^2} with
#'    \eqn{r=a+y+\sqrt{y(2a+y)}} (`root`). Multiplying the density
#'    \eqn{e^{-y}/\sqrt{\pi y}} by
#'    \eqn{|dy/dL|=|a^2-L^{-2}|/2} gives \eqn{(1+aL)p(L\mid z)}.
#'    Thus choose the small root with probability \eqn{r/(r+a)}
#'    and the large one otherwise. At zero use \eqn{L=1/(2y)}.
#'
#' @section What must not change:
#' Use the Laplace scale, whose corresponding SD is \eqn{\sqrt{2}s}.
#' Divide the standardized precision by \eqn{s^2} once.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/conditional-ordinates.wl` and `tests/testthat/test-maths-t10.R`
#'
#' @param law Untruncated coefficient prior.
#' @param x Values of the coefficient.
#' @return One precision per value.
#' @noRd
.mixture_precision <- function(law, x) {
  if (law$distribution == "flat") return(numeric(length(x)))
  sd <- law$parameters[[2L]]
  z <- (x - law$parameters[[1L]]) / sd
  if (law$distribution == "normal") return(rep(1 / sd^2, length(x)))
  if (law$distribution != "laplace") {
    df <- if (law$distribution == "cauchy") 1 else law$parameters$df
    return(stats::rgamma(length(x), (df + 1) / 2, rate = (df + z^2) / 2) / sd^2)
  }
  # An inverse Gaussian variable with mean 1 / |z| and unit shape
  z <- abs(z)
  y <- stats::rchisq(length(x), 1) / 2
  root <- z + y + sqrt(y * (2 * z + y))
  small <- stats::runif(length(x)) * (root + z) <= root
  ifelse(small, 1 / root, root / z^2) / sd^2
}

# The Normal prior of every coefficient given the scales of each draw: as it
# is in the draw, and under a closed and an open gate. A missing precision
# marks a coefficient that stays at its 'value'. A coefficient in 'single'
# whose prior is not Normal has a flat one under a set gate, and 'laws' keeps
# its prior. 'missing' names the coefficients without either form.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Coefficient priors under each gate state
#'
#' Supplies the prior terms of `.configuration_laws()`.
#'
#' @section Model and estimand of conditional prior parameters:
#' Given a gate state and the scales in one posterior draw, a free
#' coefficient vector \eqn{\theta} with Gaussian prior has mean \eqn{m}
#' and precision \eqn{Q}. Obtain its quadratic penalty
#' \eqn{(\theta-m)^\top Q(\theta-m)} and record the values held fixed.
#' Do this for the observed state and each proposed side of a gate.
#'
#' @section Derivation:
#' 1. Store scalar entries of \eqn{Q} in `precision`, \eqn{m} in `mean`
#'    and fixed coordinates in `value` with missing precision. A zero
#'    precision is a flat factor. For one targeted density kept in `laws`,
#'    the flat factor is temporary. Its prior enters by quadrature.
#' 2. For a scale mixture use `.mixture_precision()` given the current
#'    coefficient on its own side. For the other side first simulate
#'    \eqn{x} from that prior. This draws an unused scale from its prior
#'    since \eqn{\int p(L\mid x)p(x)\,dx=p(L)}.
#' 3. For an exchangeable unit of dimension \eqn{d}, `.structured_sd()`
#'    uses global scale \eqn{\tau} alone for ridge, or
#'    \eqn{\tau\sqrt V} with \eqn{V\sim\mathrm{Gamma}((d+1)/2,1/2)}
#'    for lasso. For horseshoe use \eqn{\tau\lambda} with half-Cauchy
#'    local scale, adding the slab precision if present. Apply the declared
#'    scale multiplier before taking the inverse variance.
#' 4. A g prior uses the centered Gram matrix \eqn{G=X_c^\top X_c/n}.
#'    Given stored scale \eqn{\sqrt g} and fixed factor \eqn{a}, `joint`
#'    supplies \eqn{G/(a^2g)}. The open subset uses its principal precision
#'    block. A sampled multiplier in the predictor acts separately.
#'
#' @section What must not change:
#' A point fixes a coordinate. A flat prior leaves it free. Keep the same
#' scale draw for every configuration using a shared prior.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-ordinate.R` and `tests/testthat/test-jeffreys.R`
#'
#' @param model Regression declaration.
#' @param draws Aligned draws of coordinates and scales.
#' @param events Gate states in the same rows.
#' @param single Coefficients eligible for one-dimensional quadrature.
#' @return Prior parameters by side, joint blocks, separate laws and unsupported IDs.
#' @noRd
.conditional_priors <- function(model, draws, events, single = character()) {
  ids <- model$design$ids
  n <- nrow(draws)
  sides <- c("current", "closed", "open")
  precision <- mean <- value <- array(0, c(n, length(ids), 3L), list(NULL, ids, sides))
  precision[] <- NA_real_
  value[, , "current"] <- draws[, ids, drop = FALSE]
  laws <- missing <- list(closed = NULL, open = NULL)
  now <- function(id, side) {
    group <- model$groups[[id]]
    on <- if (group %in% colnames(events)) events[, group] else rep(TRUE, n)
    if (side == "open") on else !on
  }
  set <- function(id, side, rows, x, center = 0) {
    precision[rows, id, side] <<- x[rows]
    mean[rows, id, side] <<- center
  }
  for (side in c("closed", "open")) for (id in ids) {
    law <- (if (side == "closed") model$nulls else model$priors)[[id]]
    if (is.null(law) || inherits(law, "structured_law")) next
    if (law$distribution == "point") {
      value[, id, side] <- law$parameters[[1L]]
      next
    }
    normal <- !inherits(law, "bt_mixture") && law$distribution %in% c("normal", "t", "cauchy", "laplace", "flat") &&
      law$lower == -Inf && law$upper == Inf
    if (normal) {
      center <- if (law$distribution == "flat") 0 else law$parameters[[1L]]
      rows <- now(id, side)
      x <- draws[, id]
      if (law$distribution != "normal" && !all(rows)) x[!rows] <- bt_rng(law, sum(!rows))
      x <- .mixture_precision(law, x)
      set(id, "current", rows, x, center)
    }
    if (normal && (law$distribution %in% c("normal", "flat") || !id %in% single)) {
      set(id, side, TRUE, x, center)
    } else if (id %in% single && !.has_atom(law)) {
      set(id, side, TRUE, numeric(n))
      laws[[side]][[id]] <- law
    } else missing[[side]] <- c(missing[[side]], id)
  }
  plan <- model$structured
  for (i in seq_along(plan$units)) {
    unit <- plan$units[[i]]
    if (!all(unit$ids %in% ids) || isTRUE(unit$scale_component) || length(unit$component)) next
    side <- if (isTRUE(unit$null)) "closed" else "open"
    if (unit$law$distribution != "regularized") {
      missing[[side]] <- c(missing[[side]], unit$ids)
      next
    }
    x <- if (identical(unit$law$family, "g")) numeric(n) else .structured_sd(unit, i, draws)^-2
    for (id in unit$ids) {
      set(id, side, TRUE, x)
      set(id, "current", now(id, side), x)
    }
  }
  joint <- list()
  for (k in names(plan$grams)) {
    G <- plan$grams[[k]]
    if (!all(rownames(G) %in% ids)) next
    scale <- draws[, paste0("regularization_scale[", k, "]")] * plan$globals[[k]]$multiplier
    joint[[length(joint) + 1L]] <- list(columns = match(rownames(G), ids) - 1L, gram = as.numeric(G), scale = scale^-2)
  }
  # A prior without a representable width is a point.
  point <- which(precision == Inf)
  value[point] <- mean[point]
  precision[point] <- NA_real_
  list(precision = precision, mean = mean, value = value, laws = laws, missing = missing, joint = joint)
}

.has_atom <- function(law) {
  inherits(law, "bt_mixture") && any(vapply(law$laws, function(x) x$distribution == "point", NA))
}

# The scales of every coefficient of a shrinkage group that have mass near
# zero. The density of a contrast is infinite at its origin when all of its
# terms share one of them. For a g prior, whose scale is the root of g, it is
# infinite only when the prior density of g is.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Shared scales that can cause a pole
#'
#' Screens regularized contrasts in `.configuration_laws()` before
#' `bt_gaussian_ordinate()` reports a density.
#'
#' @section Model and estimand of a possible singularity:
#' For a contrast with conditional law \eqn{N(c,S^2)} under a scale
#' mixture, the prior density at \eqn{c} is
#' \eqn{\mathrm E[1/S]/\sqrt{2\pi}}. A positive continuous likelihood
#' there can preserve a pole. Identify shared scales that could make this
#' expectation infinite.
#'
#' @section Derivation:
#' 1. A scale with density bounded below near zero can give
#'    \eqn{\int_0^\epsilon p(s)/s\,ds=\infty}. Record global owners with
#'    positive or infinite density at zero and horseshoe local units.
#' 2. For a g prior the SD is proportional to \eqn{\sqrt g}. A bounded
#'    density of \eqn{g} suffices for integrability near zero. `height`
#'    flags an infinite density as a possibility. For
#'    \eqn{p(g)\propto g^{a-1}} near zero the actual integral
#'    \eqn{\int_0^\epsilon g^{a-3/2}\,dg} diverges only for \eqn{a\le1/2}.
#' 3. Intersect the labels of all varying terms within each configuration.
#'    Constant terms shift the possible pole to their weighted sum.
#'
#' @section What must not change:
#' This is a conservative screen. A positive flag does not prove divergence.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-ordinate.R`
#'
#' @param model Regression declaration with regularization units.
#' @return Candidate scale labels per coefficient and gate side.
#' @noRd
.singular_scales <- function(model) {
  plan <- model$structured
  out <- list(closed = list(), open = list())
  for (i in seq_along(plan$units)) {
    unit <- plan$units[[i]]
    law <- unit$law
    if (law$distribution != "regularized") next
    scale <- if (law$family == "g") law$g else law$scale
    height <- if (is.numeric(scale)) -Inf else bt_log_density(scale, 0)
    out[[if (isTRUE(unit$null)) "closed" else "open"]][unit$ids] <- list(c(
      if (height > (if (law$family == "g") .Machine$double.xmax else -Inf)) paste("global", unit$owner),
      if (law$family == "horseshoe") paste("local", i)))
  }
  out
}

# The logarithm of the prior probability of every configuration of some gates
# (rows of a logical matrix, missing for gates that keep their states), given
# the other gates of each draw
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Prior factors for changing gates
#'
#' Weights configurations in `.configuration_laws()`.
#'
#' @section Model and estimand of gate weights:
#' Given the remaining gates \eqn{r} in a draw, the prior weight of a
#' candidate \eqn{c} is proportional to \eqn{P(C=c,R=r)}. Only log
#' differences for the same set of changed gates are required.
#'
#' @section Derivation:
#' 1. Independent gates of probability \eqn{p_j} contribute to `own`
#'    \deqn{\sum_{j\ \mathrm{set}}[c_j\log p_j+(1-c_j)\log(1-p_j)].}
#' 2. For shared priors overwrite only the specified gates in `states`.
#'    Add the log joint mass from `.gate_log_mass()` once per distinct
#'    state. The conditional denominator \eqn{P(R=r)} cancels in ratios.
#'
#' @section What must not change:
#' Keep the observed states of other gates, including the total gate.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gaussian-ordinate.R`
#'
#' @param model Model with independent or joint gate priors.
#' @param events Observed states by draw.
#' @param open Candidate states by configuration, missing for unchanged gates.
#' @return Log weights by draw and configuration up to common terms.
#' @noRd
.gate_log_prior <- function(model, events, open) {
  joint <- unlist(lapply(.gate_priors(model), `[[`, "gates"))
  shared <- intersect(colnames(open), joint)
  alone <- setdiff(colnames(open), shared)
  p <- vapply(alone, function(gate) model$inclusion[[gate]], 0)
  own <- vapply(seq_len(nrow(open)), function(i) sum(log(ifelse(open[i, alone], p, 1 - p)), na.rm = TRUE), 0)
  out <- matrix(own, nrow(events), nrow(open), byrow = TRUE)
  for (i in seq_len(nrow(open))) {
    known <- shared[!is.na(open[i, shared])]
    if (!length(known)) next
    states <- events[, joint, drop = FALSE] + 0
    states[, known] <- rep(open[i, known] + 0, each = nrow(events))
    key <- do.call(paste0, lapply(seq_len(ncol(states)), function(j) states[, j]))
    first <- !duplicated(key)
    out[, i] <- out[, i] + .gate_log_mass(model, states[first, , drop = FALSE])[match(key, key[first])]
  }
  out
}

# What the likelihood of each draw depends on besides the coefficients, as
# matrices with one column per draw
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Conditional observation weights and offsets
#'
#' Prepares the data for the Gaussian reduction in `.configuration_laws()`.
#'
#' @section Model and estimand of observation precision:
#' Given residual unit \eqn{s}, loadings \eqn{L} and independent standard
#' Normal group innovations \eqn{b}, let
#' \deqn{Y_i\mid b,\beta\sim N(o_i+X_i\beta+sZ_iLb,\sigma_i^2/w_i).}
#' Supply the scales, weights and linear terms needed to integrate \eqn{b}
#' and evaluate the likelihood as a quadratic in \eqn{\beta}.
#'
#' @section Derivation:
#' 1. In units of \eqn{s} the precision is \eqn{v_i=w_i(s/\sigma_i)^2}.
#'    Expanding the residual square gives `given` with rows for
#'    \eqn{v_i} and \eqn{v_i y_i}. The reduction handles the stored
#'    offset. For ordinary Gaussian data \eqn{\sigma_i=s}. An additional
#'    offset \eqn{d} without group effects subtracts
#'    \eqn{X^\top\mathrm{diag}(w)d} (`shift`) from the linear score.
#' 2. For latent likelihoods supply `effects` and `shape` to draw
#'    conditional quadratic terms given the current predictor. The unit
#'    is one except for Student t. The same latent draw serves all gate
#'    states. The approximations of `bt_latent_gaussian()` carry through.
#'
#' @section What must not change:
#' A row SD precedes precision weighting. Loadings are in units of `sd`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-rows.R` and `tests/testthat/test-gaussian-ordinate.R`
#'
#' @param likelihood,model Fitted likelihood and regression declaration.
#' @param draws Aligned posterior draws.
#' @param sd,loadings Residual units and packed covariance factors.
#' @param effects,offset Group innovations or extra offsets, where supported.
#' @param row_sd Observation SDs for Gaussian rows.
#' @return Reduction plan and inputs in draw columns.
#' @noRd
.likelihood_draws <- function(likelihood, model, draws, sd, loadings, effects, offset, row_sd) {
  X <- model$design$matrix
  n <- nrow(draws)
  input <- function(x, columns, message) {
    if (!is.matrix(x) || !is.numeric(x) || !identical(dim(x), c(n, as.integer(columns))) || any(!is.finite(x))) .model_stop(message)
    x <- t(unname(x))
    storage.mode(x) <- "double"
    x
  }
  latent <- inherits(likelihood, "bt_latent_gaussian")
  rows <- inherits(likelihood, "bt_rows")
  if (rows) {
    if (!is.null(offset) || !is.null(effects)) .model_stop("This likelihood has its offset in bt_rows() and integrates the group effects.")
    if (is.null(sd)) sd <- rep(1, n)
  } else if (!is.null(row_sd)) .model_stop("Only a likelihood of bt_rows() has an SD of every observation.")
  if (latent && !identical(likelihood$family, model$reduced$family)) .model_stop("Use the likelihood of the fitted model.")
  if (latent && likelihood$family != "student") sd <- rep(1, n) else if (is.null(sd)) {
    name <- if (is.null(model$reduced)) "sigma" else model$reduced$sd
    if (name %in% colnames(draws)) sd <- draws[, name]
  }
  if (!is.numeric(sd) || length(sd) != n || any(!is.finite(sd) | sd <= 0)) .model_stop("Supply one positive residual SD per draw.")
  own <- if (rows) likelihood$predictors$mu else likelihood
  entries <- sum(own$size * (own$size + 1L) / 2L)
  count <- sum(own$size * own$groups)
  out <- list(plan = if (rows || latent) own$rows else likelihood$plan, sd = as.double(sd))
  out$loadings <- input(if (is.null(loadings) && !entries) matrix(0, n, 0L) else loadings, entries,
                        "Supply one row of covariance loadings per draw.")
  if (rows) {
    given <- input(row_sd, likelihood$n, "Supply the positive SD of every observation in 'row_sd', with one row per draw.")
    if (any(given <= 0)) .model_stop("Supply the positive SD of every observation in 'row_sd', with one row per draw.")
    last <- length(likelihood$data) - 3L * likelihood$n
    given <- likelihood$data[last + likelihood$n + seq_len(likelihood$n)] * (rep(out$sd, each = likelihood$n) / given)^2
    out$given <- rbind(given, given * likelihood$data[last + seq_len(likelihood$n)])
  }
  if (latent) {
    if (!is.null(offset)) .model_stop("A likelihood with latent variables has its offset in bt_latent_gaussian().")
    out$effects <- input(if (is.null(effects) && !count) matrix(0, n, 0L) else effects, count,
                         "Supply the innovations of all group effects.")
    shape <- model$reduced$shape
    out$shape <- as.double(if (is.null(shape)) rep(if (is.null(model$data$btShape)) 1 else model$data$btShape, n) else draws[, shape])
  }
  if (!is.null(offset) && !rows) {
    if (count) .model_stop("A likelihood that integrates group effects has no offsets of the draws.")
    out$shift <- crossprod(X * likelihood$weights, input(offset, nrow(X), "Supply one row of offsets per draw."))
  }
  out
}

# The multiplier of every coefficient, a number or the name of a parameter
.ordinate_multipliers <- function(model, coefficients, fixed) {
  ids <- setdiff(model$design$ids, colnames(fixed))
  if (any(colnames(fixed) %in% unlist(lapply(model$structured$grams, rownames)))) {
    .gaussian_unavailable("The coefficients of a g prior have a joint law. State their multipliers instead of fixing some of them.")
  }
  if (is.null(coefficients)) {
    if (isTRUE(model$reduced$replaced)) {
      .gaussian_unavailable("The likelihood has coefficients of its own. State their multipliers in 'coefficients'.")
    }
    return(model$modifiers[intersect(names(model$modifiers), ids)])
  }
  coefficients <- as.list(coefficients)
  if (!.valid_ids(names(coefficients)) || !setequal(names(coefficients), ids) ||
      !all(vapply(coefficients, function(x) .law_scalar(x) || (is.character(x) && length(x) == 1L), NA))) {
    .model_stop("Name each coefficient outside 'fixed' with its multiplier, a number or a parameter.")
  }
  if (any(unlist(Filter(is.character, coefficients)) %in% ids)) {
    .gaussian_unavailable("The likelihood is not Normal in coefficients that multiply each other.")
  }
  coefficients
}

# The conditional laws of a reduced likelihood in all draws of a fit. Every
# configuration opens or closes some gates, a row of the logical matrix
# 'open' with missing values for the gates that keep their states. The same
# column of 'weights' is its contrast, of the coefficients or, if 'multiplied',
# of their products with the multipliers. Returns the mean and the SD of each
# contrast, a function of the number of quadrature nodes with the logarithm of
# the conditional probability of each configuration up to a constant of the
# draw, and the point 'pole' where its density is infinite. Only 'covered'
# configurations have a law.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Integrated likelihood and contrast law for each configuration
#'
#' Supplies the conditional probabilities used by `bt_gaussian_ordinate()`
#' and `bt_gaussian_inclusion()`.
#'
#' @section Model and estimand of the configuration law:
#' For a nuisance draw \eqn{u} and gate configuration \eqn{c}, let
#' \eqn{\beta=M\theta} with diagonal multipliers \eqn{M}. Given any
#' latent variables, integrate the Normal group effects. The Gaussian
#' model then has mean \eqn{o+X\beta} and covariance
#' \deqn{s^2 V=s^2[\mathrm{diag}(1/v_i)+ZLL^\top Z^\top],}
#' with residual unit \eqn{s}, relative precisions \eqn{v_i} and group
#' loadings \eqn{L}. For augmented likelihoods use the corresponding
#' quadratic kernel. With coefficient prior \eqn{\pi_c}, find
#' \deqn{B_c=P(c\mid u)\int p(y\mid\theta,u,c)\,\pi_c(d\theta\mid u)}
#' up to a common factor, and the conditional posterior law of
#' \eqn{T=w^\top\theta} or \eqn{w^\top M\theta} given \eqn{y,u,c}.
#' Here the gate prior conditions on retained gates. Augmentation factors
#' common to all configurations cancel.
#'
#' @section Derivation:
#' 1. `.likelihood_draws()` and the native reduction give
#'    \eqn{P=X^\top V^{-1}X} and \eqn{h=X^\top V^{-1}(y-o)}.
#'    After subtracting any `shift`, set \eqn{r=h/s} (`score`).
#'    Write \eqn{\beta/s=d+D z} with fixed part \eqn{d} (`held`),
#'    free coordinates \eqn{z} (`moving`) and their columns \eqn{D}
#'    of \eqn{M/s}. For a Gaussian response the common factor is
#'    \deqn{(2\pi s^2)^{-n/2}|V|^{-1/2}\exp[-(y-o)^\top V^{-1}(y-o)/(2s^2)].}
#'    The remaining log likelihood is
#'    \eqn{(d+Dz)^\top r-(d+Dz)^\top P(d+Dz)/2}.
#' 2. `.conditional_priors()` supplies precision \eqn{Q} and linear term
#'    \eqn{Qm}. With \eqn{p} proper Gaussian coordinates and determinant
#'    \eqn{|Q_+|} on them, the prior factor is
#'    \deqn{(2\pi)^{-p/2}|Q_+|^{1/2}\exp[-(z-m)^\top Q(z-m)/2].}
#'    Flat directions have unit density. A genuine improper factor must
#'    be common to the compared models and the posterior must be proper.
#' 3. Collect terms in `bt_gaussian_conditional()`:
#'    \deqn{A=D^\top P D+Q,\quad b=D^\top(r-Pd)+Qm,\quad C=d^\top r-(d^\top P d+m^\top Qm)/2.}
#'    For positive definite \eqn{A}, completing the square gives mean
#'    \eqn{A^{-1}b} and covariance \eqn{A^{-1}}. Integrating \eqn{k}
#'    free coordinates gives the factor
#'    \deqn{(2\pi)^{(k-p)/2}\sqrt{|Q_+|/|A|}\,\exp[C+b^\top A^{-1}b/2].}
#'    The native log mass omits the power of \eqn{2\pi}. Common flat
#'    dimensions cancel. Add `.gate_log_prior()` to form `marginal`.
#' 4. Write \eqn{T=t_0+a^\top z}, including fixed terms in \eqn{t_0}
#'    and multipliers in the weights only for `multiplied`. For
#'    \eqn{A=HH^\top}, forward solves give `mean` and `width`:
#'    \deqn{t_0+(H^{-1}a)^\top H^{-1}b,\qquad \|H^{-1}a\|.}
#' 5. For a single coefficient \eqn{x} with separate prior density
#'    \eqn{\pi}, the temporary flat fit gives \eqn{T=wx} and a Normal
#'    likelihood window with \eqn{\mu=\mathrm{mean}/w} and
#'    \eqn{\sigma=\mathrm{width}/|w|}. Restore the omitted flat constant
#'    and average the prior under that window:
#'    \deqn{I=\int \pi(x)\phi(x;\mu,\sigma^2)\,dx,\qquad B_c\propto\exp(\mathrm{marginal}_c)\sqrt{2\pi}\,I.}
#'    `.log_smoothed_density()` gives \eqn{\log I}. With zero predictor
#'    multiplier (`idle`) the likelihood is constant in \eqn{x}. A
#'    temporary unit Normal integrates to one and the correction is zero
#'    on the log scale. The coefficient keeps its prior.
#'
#' @section What must not change:
#' Use the same nuisance draw for competing states. Retain determinant
#' terms when dimension changes. A zero width marks a point. Screen for
#' moving points and shared scales with `.singular_scales()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/conditional-ordinates.wl` and `tests/testthat/test-gaussian-ordinate.R`
#'
#' @param fit,model Fit and regression declaration.
#' @param likelihood Fitted observation law.
#' @param open,weights Gate states by row and contrasts by column.
#' @param single Coefficients eligible for separate quadrature.
#' @param sd,loadings Residual units and covariance factors.
#' @param effects,offset Group innovations or extra offsets.
#' @param row_sd Observation SDs for Gaussian rows.
#' @param fixed Coefficients held at supplied values.
#' @param coefficients,multiplied Predictor multipliers and contrast scale.
#' @return Coverage, conditional laws, singularity flags and a function of node count returning log masses.
#' @noRd
.configuration_laws <- function(fit, model, likelihood, open, weights, single, sd, loadings, effects, offset, row_sd, fixed, coefficients,
                                multiplied = FALSE) {
  ids <- model$design$ids
  draws <- as.matrix(fit$population)
  n <- nrow(draws)
  given <- .likelihood_draws(likelihood, model, draws, sd, loadings, effects, offset, row_sd)
  multiplier <- matrix(1, n, length(ids), dimnames = list(NULL, ids))
  for (id in names(coefficients)) {
    m <- coefficients[[id]]
    if (is.character(m) && !m %in% colnames(draws)) .model_stop(paste0("The fit has no draws of the multiplier '", m, "'."))
    multiplier[, id] <- if (is.character(m)) draws[, m] else m
  }
  prior <- .conditional_priors(model, draws, fit$events, single)
  # The likelihood does not depend on a coefficient that is multiplied by zero.
  for (side in names(prior$laws)) for (id in names(prior$laws[[side]])) {
    prior$precision[multiplier[, id] == 0, id, side] <- 1
  }
  theta <- draws[, ids, drop = FALSE]
  if (!is.null(fixed)) {
    theta[, colnames(fixed)] <- fixed
    prior$precision[, colnames(fixed), ] <- NA_real_
    prior$value[, colnames(fixed), ] <- fixed
  }
  states <- vapply(seq_len(nrow(open)), function(i) vapply(ids, function(id) {
    gate <- model$groups[[id]]
    state <- if (gate %in% colnames(open)) open[i, gate] else if (weights[id, i] != 0) TRUE else NA
    if (is.na(state)) -1L else as.integer(state)
  }, 0L), integer(length(ids)))
  states <- matrix(states, length(ids), dimnames = list(ids, NULL))
  covered <- vapply(seq_len(ncol(states)), function(i) {
    !any(ids[states[, i] == 0L] %in% prior$missing$closed) && !any(ids[states[, i] == 1L] %in% prior$missing$open)
  }, NA)
  if (!any(covered)) return(list(covered = covered))
  open <- open[covered, , drop = FALSE]
  states <- states[, covered, drop = FALSE]
  weights <- weights[, covered, drop = FALSE]
  count <- ncol(states)
  column <- function(x) {
    x <- if (length(dim(x)) == 2L) t(unname(x)) else aperm(unname(x), c(2L, 1L, 3L))
    storage.mode(x) <- "double"
    x
  }
  law <- .Call(C_bt_gaussian_conditional, given$plan, column(theta), column(multiplier), given$sd, given$loadings,
               column(prior$precision), column(prior$precision * prior$mean), column(prior$value), unname(states), unname(weights),
               prior$joint, given$effects, given$shift, multiplied, given$shape, given$given)
  if (any(!is.finite(law))) .ordinate_error("The data and priors do not determine all coefficients.")
  part <- function(k) matrix(law[seq.int(k, by = 3L, length.out = count), ], n, byrow = TRUE)
  mean <- part(1L)
  width <- part(2L)
  marginal <- part(3L) + .gate_log_prior(model, fit$events, open)
  # The Normal law of a coefficient with a flat prior is its likelihood.
  flat <- lapply(seq_len(count), function(i) {
    id <- ids[weights[, i] != 0]
    own <- if (length(id) == 1L && states[id, i] >= 0L) prior$laws[[states[id, i] + 1L]][[id]]
    if (is.null(own)) return(NULL)
    idle <- multiplier[, id] == 0
    list(law = own, weight = weights[id, i] * (if (multiplied) ifelse(idle, 1, multiplier[, id]) else rep(1, n)), idle = idle)
  })
  singular <- .singular_scales(model)
  # Parameters with only discrete values keep a constant at one of a few places.
  discrete <- function(m) all(vapply(list(model$priors[[m]], model$nulls[[m]]), function(law) {
    is.null(law) || all(vapply(if (inherits(law, "bt_mixture")) law$laws else list(law), function(x) identical(x$distribution, "point"), NA))
  }, NA))
  drifts <- multiplied & vapply(ids, function(id) is.character(coefficients[[id]]) && !discrete(coefficients[[id]]), NA)
  places <- lapply(seq_len(count), function(i) {
    target <- which(weights[, i] != 0 & states[, i] >= 0L)
    side <- states[target, i] + 2L
    constant <- is.na(prior$precision[cbind(1L, target, side)])
    held <- weights[target[constant], i] * prior$value[cbind(1L, target[constant], side[constant])]
    place <- function(own) {
      by <- if (multiplied) multiplier[, target[constant][own], drop = FALSE] else matrix(1, n, sum(own))
      out <- drop(by %*% held[own])
      # Constants that cancel can leave a rounding error.
      ifelse(abs(out) > 1e-12 * drop(abs(by) %*% abs(held[own])), out, 0)
    }
    scales <- Map(function(id, s) singular[[s - 1L]][[id]], ids[target[!constant]], side[!constant])
    all <- if (length(scales) && length(Reduce(intersect, scales))) place(rep(TRUE, sum(constant)))
    # A constant times a parameter has another place in every draw.
    list(pole = if (length(all) && max(all) - min(all) <= 1e-12 * abs(all[1L])) all[1L] else NA_real_,
         moving = any(width[, i] == 0 & place(drifts[target[constant]]) != 0))
  })
  mass <- function(nodes) lapply(seq_len(count), function(i) {
    own <- flat[[i]]
    if (is.null(own)) return(NULL)
    out <- .log_smoothed_density(own$law, mean[, i] / own$weight, ifelse(own$idle, 1, width[, i] / abs(own$weight)), nodes)
    ifelse(own$idle, -.5 * log(2 * pi), out)
  })
  list(covered = covered, mean = mean, sd = width, flat = flat, pole = vapply(places, `[[`, 0, "pole"),
       moving = vapply(places, `[[`, NA, "moving"), evaluate = function(nodes) {
    own <- mass(nodes)
    for (i in which(lengths(own) > 0L)) marginal[, i] <- marginal[, i] + .5 * log(2 * pi) + own[[i]]
    list(mass = own, log_probability = marginal)
  })
}

.ordinate_model <- function(fit, likelihood, fixed, nodes) {
  .require_fit(fit)
  model <- fit$model
  rows <- .rows_check(likelihood)
  if (rows && likelihood$family != "gaussian") .gaussian_unavailable("Only a Gaussian likelihood of bt_rows() is covered.")
  if (!rows && !.latent_check(likelihood)) .gaussian_check(likelihood)
  if (is.null(model$design$ids) || !identical(if (rows) likelihood$identity else likelihood$design, .design_identity(model$design))) {
    .model_stop("Build the likelihood from the design of the fitted model.")
  }
  if (rows) model <- .predictor_view(model, "mu", .model_stop)
  ids <- model$design$ids
  if (length(model$aliases)) .gaussian_unavailable("Coefficients that share a value have no conditional density here.")
  n <- length(bt_sample_info(fit$population)$chain)
  if (!is.null(fixed) && (!is.matrix(fixed) || !is.numeric(fixed) || nrow(fixed) != n || !.valid_ids(colnames(fixed)) ||
                          !all(colnames(fixed) %in% ids) || any(!is.finite(fixed)))) {
    .model_stop("Supply one named column per coefficient and one row per draw in 'fixed'.")
  }
  if (!.draw_integer(nodes, 20L)) .model_stop("Use at least 20 quadrature nodes.")
  model
}

# Whether closing these gates changes the multiplier of a coefficient
.gated_multiplier <- function(model, gates, coefficients) {
  any(names(model$groups)[model$groups %in% gates] %in% unlist(Filter(is.character, coefficients)))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Rao-Blackwell estimate of a regression contrast density
#'
#' Averages the conditional laws of a Gaussian or conditionally Gaussian
#' regression, including configurations absent from the sample.
#'
#' @section Model and estimand of the regression ordinate:
#' Let \eqn{Y} have the fitted regression likelihood with predictor
#' \eqn{o+XM\theta+sZLb}, coefficient prior given the inclusion gates,
#' and standard Normal group innovations \eqn{b}. Here \eqn{M} is diagonal
#' and \eqn{sL} gives group loadings. Report the continuous density of
#' \eqn{T=w^\top\theta} or, with `multiplied`, \eqn{T=w^\top M\theta}.
#' Let \eqn{E} mean at least one requested group is included, by default
#' among the contributing terms. Without conditioning take all states.
#' For the continuous part of the joint posterior measure the target is
#' \deqn{f_E(t)=\frac{dP_{\mathrm{cont}}(T\le t,E\mid y)/dt}{P(E\mid y)}.}
#' A point has no density contribution but can count towards \eqn{P(E\mid y)}.
#'
#' @section Derivation:
#' 1. Enumerate at most six gates of the contrast. Ungated constants
#'    shift the result without opening the event. An always included
#'    contributing group makes the default event certain.
#'    `.configuration_laws()` integrates free Gaussian coefficients and
#'    group effects given nuisance draw \eqn{u_i}, including any sampled
#'    scales and latent variables. Normalize across all configurations
#'    before restricting to `event`:
#'    \deqn{p_{ic}=P(c\mid y,u_i)=B_{ic}/\sum_d B_{id}.}
#' 2. For positive width use the conditional Normal density \eqn{f_{ic}}
#'    of the contrast. With a separate prior \eqn{\pi} for \eqn{x} and
#'    \eqn{T=wx}, Bayes' rule and \eqn{|dx/dt|=1/|w|} give
#'    \deqn{f_{ic}(t)=\frac{\pi(t/w)\phi(t/w;\mu,\sigma^2)}{|w|\int\pi(x)\phi(x;\mu,\sigma^2)\,dx}.}
#'    For an idle coefficient retain the transformed prior, or a point
#'    at zero for its product. A point moving with a continuous multiplier
#'    cannot be evaluated by averaging conditional densities this way.
#' 3. By total expectation the joint height and event probability are
#'    averages of `height` and `share` after a common rescaling:
#'    \deqn{H_i=\sum_{c\in E}p_{ic}f_{ic}(t),\quad S_i=\sum_{c\in E}p_{ic},\quad \widehat f_E=\bar H/\bar S.}
#'    The code divides both by \eqn{\exp(\mathrm{scale})}, restoring it
#'    for the event probability. This integrates out sampled gate noise.
#' 4. Linearize \eqn{\log\bar H-\log\bar S}. For a positive density
#'    `bt_mean_mcse()` estimates the relative error from the chain of
#'    \eqn{H_i/\bar H-S_i/\bar S}. Report \eqn{\max_i H_i/\sum_i H_i}
#'    and, for separate priors, the absolute relative change on halving
#'    `nodes`. Neither measures error in the latent approximation.
#'
#' @section What must not change:
#' Divide the two averages only after integrating over nuisance draws.
#' Require positive event probability. Keep the declared units of the contrast.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-t10.R` and `tests/testthat/test-gaussian-ordinate.R`
#'
#' @param fit,likelihood Regression fit and its likelihood record.
#' @param weights,at Named contrast and evaluation points.
#' @param conditional,event Condition on inclusion and optional groups.
#' @param sd,loadings Residual units and covariance factors.
#' @param effects,offset Innovations or additional offsets.
#' @param fixed,coefficients Held coordinates and predictor multipliers.
#' @param multiplied Whether the contrast includes those multipliers.
#' @param seed,nodes Optional augmentation seed and quadrature size.
#' @param row_sd Observation SDs for Gaussian rows.
#' @return Continuous densities, event probability, draw count and error diagnostics.
#' @name bt_gaussian_ordinate
#' @noRd
NULL

#' Posterior densities and inclusion odds with integrated coefficients
#'
#' Estimate the posterior density of a linear combination of the coefficients of a
#' Gaussian or generalized linear regression. Integrate eligible coefficients and
#' group effects analytically within each draw. This allows estimation in
#' posterior tails where a kernel estimate has few nearby draws.
#' `bt_gaussian_inclusion()` estimates the posterior log odds of the inclusion of
#' each eligible gated term in the same way, also when all draws include or exclude the term.
#'
#' @param fit a fitted [bt_regression()] model.
#' @param likelihood the [bt_gaussian()] or [bt_latent_gaussian()]
#'   record of its data, or a Gaussian [bt_rows()] record for the coefficients of its mean.
#' @param weights weights of the contrast, named by the coefficients of the design.
#' @param at points at which to evaluate the density.
#' @param conditional `TRUE` for the density given the inclusion of at least one
#'   term of the contrast, `FALSE` for that of the continuous part among all
#'   models.
#' @param event optional groups of the contrast. The density is then given the
#'   inclusion of at least one of them instead of any contributing term.
#'   This selection applies only when `conditional = TRUE`. An ungated
#'   constant shifts the contrast without opening its event.
#' @param sd residual SD of every draw, by default the one that the model declares. For [bt_rows()], the unit of
#'   the `loadings`, by default one.
#' @param loadings covariance loadings of every draw, as in
#'   [bt_gaussian_loglik()].
#' @param effects draws of the innovations of all group effects of a [bt_latent_gaussian()] model, in
#'   the order of the `effects` of its likelihood.
#' @param offset optional matrix with a row per draw and a column per observation, for
#'   example sampled group effects. Use only with a [bt_gaussian()]
#'   record without random terms.
#' @param fixed optional matrix with a row per draw and a named column for every
#'   coefficient that is not its coordinate, such as those of an R-squared budget. They
#'   stay at these values and cannot be part of the contrast or of a g prior.
#' @param coefficients optional named list with the multiplier of every coefficient
#'   outside `fixed`, as in [bt_gaussian_sampler()]. Supply one
#'   number or parameter name per coefficient, including one for an
#'   unscaled coefficient. A
#'   model that declares its own coefficients needs it.
#' @param multiplied `TRUE` for a contrast of the products of the coefficients with
#'   their multipliers, such as slopes in units of the response whose coefficients are in units
#'   of the residual SD. [bt_effect_probability()] computes its prior density. A contrast
#'   that can be a nonzero constant times a varying multiplier has
#'   no conditional density given that multiplier and is refused.
#' @param seed optional seed that leaves the random numbers of the session unchanged.
#' @param nodes integer of at least 20 for numerical normalization of a single
#'   coefficient density.
#' @param row_sd for [bt_rows()], a matrix with the residual SD of every
#'   observation (columns) in every draw (rows), before division by
#'   the square root of the observation weight. Required for [bt_rows()].
#'
#' @details
#' A coefficient has a Normal prior given the recorded scales when its own prior is
#' untruncated Normal, or when it belongs to a ridge, lasso, horseshoe or g prior. A t, Cauchy or
#' Laplace prior is a mixture of Normal priors over a scale, which is drawn from its law
#' given the coefficient. All these coefficients are integrated together. The
#' likelihoods of [bt_latent_gaussian()] are Gaussian given their latent
#' variables, which are drawn given the linear predictor. Coefficients with other priors, such as truncated ones, stay at their
#' values.
#'
#' For one coefficient with a continuous prior outside the analytic
#' calculation, including a truncated prior, its Normal likelihood
#' given the draw is multiplied by the prior and normalized by quadrature.
#'
#' The density is averaged over inclusion configurations of up to six
#' gated terms in the contrast. Models with aliased coordinates are unavailable.
#' Every draw gives each of their combinations its conditional probability, which
#' includes combinations that the chain did not visit. The inclusion of all other terms
#' stays at its state in the draw. The estimate divides the average
#' density contribution in eligible configurations by their average
#' probability. Point masses contribute zero density. The result integrates
#' to the continuous probability in the selected population.
#'
#' @returns `bt_gaussian_ordinate()` returns a list with the points `at`, the estimated
#' densities `values`, their relative Monte Carlo errors `relative_mcse`, the
#' largest share of one draw in an estimate `max_weight_share`, the relative change
#' with half as many nodes `quadrature_relative_change`, the posterior probability of the
#' condition `event`, and the number of `draws`. A contrast without such a
#' density raises a `BayesTools_ordinate_unavailable` error. A `bt_ordinate_error`
#' reports a condition without posterior probability and a point where the density can be
#' infinite, such as the zero of a single coefficient with a horseshoe prior.
#'
#' `bt_gaussian_inclusion()` returns a data frame with the `gate` of every term
#' that it covers, its posterior `log_odds`, the relative Monte Carlo error of the
#' odds `relative_mcse`, the absolute change in log odds
#' `quadrature_change` with half as many nodes, and `max_weight_share`.
#' The log odds are the difference of the logs of the average conditional
#' open and closed probabilities. They compare the own gate of the term, also in draws
#' where the total of a [bt_gate_prior()] is closed. The odds are missing when no draw could change the
#' state of the term, such as the only term of a prior that requires one.
#'
#' @seealso [bt_ordinate()] for other conditional densities.
#'
#' @examples
#' data <- data.frame(x = c(-1, 0, 1, -1, 0, 1))
#' design <- bt_design(~ x, data)
#' likelihood <- bt_gaussian(design, c(.1, .4, 1.2, -.6, .3, .2))
#' laws <- list(prior("normal", list(0, 1)), prior("t", list(0, .5, 3)))
#' model <- bt_regression(design, character(), list(),
#'   c(setNames(laws, design$ids), list(sigma = prior("normal", list(0, 1), list(0, Inf)))),
#'   gaussian = list(likelihood = likelihood))
#' \dontrun{
#' fit <- bt_fit(model, chains = 2, sample = 500, burnin = 200, adapt = 200, seed = 1)
#' weights <- setNames(1, design$ids[2])
#' posterior <- bt_gaussian_ordinate(fit, likelihood, weights, 0, seed = 1)$values
#' # The Bayes factor in favor of a zero slope
#' posterior / bt_linear_density(model, weights, 0)$density
#' }
#' @rdname bt_gaussian_ordinate
bt_gaussian_ordinate <- function(fit, likelihood, weights, at, conditional = TRUE, sd = NULL, loadings = NULL,
                                 effects = NULL, offset = NULL, fixed = NULL, coefficients = NULL, multiplied = FALSE,
                                 seed = NULL, nodes = 80L, row_sd = NULL, event = NULL) {
  model <- .ordinate_model(fit, likelihood, fixed, nodes)
  ids <- model$design$ids
  if (!is.numeric(weights) || !.valid_ids(names(weights)) || !all(names(weights) %in% ids) || any(!is.finite(weights)) ||
      !any(weights != 0)) .model_stop("Supply finite weights named by coefficients.")
  if (!is.numeric(at) || !length(at) || any(!is.finite(at))) .model_stop("Supply finite points.")
  if (!isTRUE(conditional) && !isFALSE(conditional)) .model_stop("Set 'conditional' to TRUE or FALSE.")
  if (!isTRUE(multiplied) && !isFALSE(multiplied)) .model_stop("Set 'multiplied' to TRUE or FALSE.")
  target <- names(weights)[weights != 0]
  if (any(target %in% colnames(fixed))) .gaussian_unavailable("A coefficient that stays at its values has no conditional density.")
  coefficients <- .ordinate_multipliers(model, coefficients, fixed)
  opens <- .event_groups(model, weights, event)
  groups <- unique(unname(model$groups[target]))
  # The likelihood of a draw can depend on the inclusion of other terms.
  if (conditional && !all(opens %in% groups)) .gaussian_unavailable("The conditional density needs an event of the terms of the contrast.")
  gates <- intersect(groups, names(model$gates))
  if (length(gates) > 6L) .gaussian_unavailable("The conditional density covers contrasts of at most six gated terms.")
  if (.gated_multiplier(model, gates, coefficients)) {
    .gaussian_unavailable("A term of this contrast multiplies other coefficients.")
  }
  if (any(names(model$groups)[model$groups %in% gates] %in% colnames(fixed))) {
    .gaussian_unavailable("A term of this contrast has coefficients that stay at their values.")
  }
  open <- if (length(gates)) as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), length(gates)))) else matrix(NA, 1L, 0L)
  colnames(open) <- gates
  # Constants shift the contrast and do not contribute to its event.
  if (!length(.linear_contributors(model, weights))) .gaussian_unavailable("The contrast is constant.")
  event <- if (conditional && length(opens) && all(opens %in% gates)) rowSums(open[, opens, drop = FALSE]) > 0 else rep(TRUE, nrow(open))
  contrast <- matrix(0, length(ids), nrow(open), dimnames = list(ids, NULL))
  contrast[target, ] <- weights[target]
  chain <- bt_sample_info(fit$population)$chain
  bt_with_seed(seed, {
    laws <- .configuration_laws(fit, model, likelihood, open, contrast, if (length(target) == 1L) target, sd, loadings, effects, offset,
                                row_sd, fixed, coefficients, multiplied)
    if (!all(laws$covered)) {
      .gaussian_unavailable("The conditional density needs normal, t or Laplace priors, or a single coefficient.")
    }
    if (!any(laws$sd[, event] > 0)) .gaussian_unavailable("The contrast is constant.")
    # The other gates can open in draws that the chain did not visit.
    possible <- event & is.finite(.gate_log_mass(model, open))
    if (any(laws$moving[possible])) {
      .gaussian_unavailable("A constant times a parameter has no density given this parameter.")
    }
    density <- function(i, value, mass) {
      if (is.null(mass)) return(ifelse(laws$sd[, i] > 0, stats::dnorm(value, laws$mean[, i], laws$sd[, i]), 0))
      own <- laws$flat[[i]]
      z <- value / own$weight
      update <- stats::dnorm(z, laws$mean[, i] / own$weight, laws$sd[, i] / abs(own$weight), log = TRUE) - mass
      # The data do not inform an idle coefficient, and its product is zero.
      ifelse(own$idle & multiplied, 0, exp(bt_log_density(own$law, z) + ifelse(own$idle, 0, update)) / abs(own$weight))
    }
    estimate <- function(nodes) {
      now <- laws$evaluate(nodes)
      log_p <- now$log_probability
      top <- log_p[cbind(seq_len(nrow(log_p)), max.col(replace(log_p, is.nan(log_p), -Inf), ties.method = "first"))]
      if (any(!is.finite(top))) .ordinate_error("The prior of this coefficient excludes the values that the data support.")
      log_p <- log_p - top
      log_p <- log_p - log(rowSums(exp(log_p)))
      # The probability of the event can be tiny and cancels from the density.
      scale <- max(log_p[, event])
      if (scale == -Inf) .ordinate_error("The terms of this contrast have no posterior probability.")
      if (any(abs(outer(at, laws$pole[possible], "-")) <= 1e-12 * abs(at), na.rm = TRUE)) {
        .ordinate_error("The posterior density can be infinite at this point.")
      }
      p <- exp(log_p - scale)
      height <- vapply(at, function(value) {
        rowSums(do.call(cbind, lapply(which(event), function(i) p[, i] * ifelse(p[, i] > 0, density(i, value, now$mass[[i]]), 0))))
      }, numeric(nrow(p)))
      list(height = matrix(height, nrow(p)), share = rowSums(p[, event, drop = FALSE]), scale = scale)
    }
    now <- estimate(nodes)
    value <- colMeans(now$height) / mean(now$share)
    if (any(!is.finite(value))) .ordinate_error("The posterior density can be infinite at this point.")
    change <- numeric(length(at))
    if (any(lengths(laws$flat) > 0L)) {
      half <- estimate(nodes %/% 2L)
      change <- ifelse(value > 0, abs(colMeans(half$height) / mean(half$share) / value - 1), 0)
    }
    list(at = at, values = value,
         relative_mcse = vapply(seq_along(at), function(j) {
           if (value[j] > 0) bt_mean_mcse(now$height[, j] / mean(now$height[, j]) - now$share / mean(now$share), chain) else NA_real_
         }, 0),
         max_weight_share = ifelse(value > 0, apply(now$height, 2L, max) / colSums(now$height), NA_real_),
         quadrature_relative_change = change, event = mean(now$share) * exp(now$scale), draws = nrow(now$height))
  })
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Rao-Blackwell estimate of posterior inclusion odds
#'
#' Integrates regression coefficients and compares the two states of
#' each supported gate, even if the chain visited only one state.
#'
#' @section Model and estimand of posterior inclusion odds:
#' For the fitted Gaussian or conditionally Gaussian regression let
#' \eqn{G_j} select the prior of term \eqn{j}. With likelihood and all
#' other priors as fitted, estimate
#' \deqn{\log P(G_j=1\mid y)-\log P(G_j=0\mid y).}
#' This concerns the term's own gate even when a total gate is closed.
#'
#' @section Derivation:
#' 1. Set only gate \eqn{j} in each pair of rows of `open`. Given all
#'    retained states and scales in draw \eqn{i}, `.configuration_laws()`
#'    supplies integrated likelihood times prior weight for both sides.
#'    Their log difference `ratio` is \eqn{r_i=\log(B_{i1}/B_{i0})}.
#' 2. Normalizing the pair gives conditional probabilities
#'    \eqn{p_i^\pm=1/(1+\exp(\mp r_i))}. By total expectation average
#'    each side on the probability scale. `sides` uses log sums to give
#'    \deqn{\widehat{\ell}=\log\bar p^+-\log\bar p^-.}
#' 3. The first-order error of log odds is the relative error of odds.
#'    Apply `bt_mean_mcse()` to
#'    \eqn{p_i^+/\bar p^+-p_i^-/\bar p^-}, retaining covariance.
#'    The maximum share is \eqn{\max_{i,\pm}p_i^\pm/\sum_k p_k^\pm}
#'    with the sum for the same side. Compare log odds at full and
#'    half node counts by absolute difference for separate priors.
#'
#' @section What must not change:
#' Keep other gates at their drawn values. Both laws must be covered.
#' Return missing odds for indeterminate ratios or an impossible side in
#' every draw. An unvisited state alone is insufficient to exclude it.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-t10.R` and `tests/testthat/test-gaussian-ordinate.R`
#'
#' @param fit,likelihood Regression fit and its likelihood record.
#' @param sd,loadings Residual units and covariance factors.
#' @param effects,offset Group innovations or extra offsets.
#' @param fixed,coefficients Held coordinates and predictor multipliers.
#' @param seed,nodes Optional seed and quadrature size.
#' @param row_sd Observation SDs for Gaussian rows.
#' @return A row per covered gate with posterior log odds and diagnostics.
#' @name bt_gaussian_inclusion
#' @noRd
NULL

#' @rdname bt_gaussian_ordinate
bt_gaussian_inclusion <- function(fit, likelihood, sd = NULL, loadings = NULL, effects = NULL, offset = NULL,
                                  fixed = NULL, coefficients = NULL, seed = NULL, nodes = 80L, row_sd = NULL) {
  model <- .ordinate_model(fit, likelihood, fixed, nodes)
  ids <- model$design$ids
  coefficients <- .ordinate_multipliers(model, coefficients, fixed)
  members <- split(ids, factor(model$groups[ids], unique(model$groups[ids])))
  members <- members[names(members) %in% names(model$gates)]
  members <- members[!vapply(members, function(x) any(x %in% colnames(fixed)), NA)]
  members <- members[!vapply(names(members), .gated_multiplier, NA, model = model, coefficients = coefficients)]
  gates <- names(members)
  out <- data.frame(gate = character(), log_odds = numeric(), relative_mcse = numeric(), quadrature_change = numeric(),
                    max_weight_share = numeric())
  if (!length(gates)) return(out)
  open <- matrix(NA, 2L * length(gates), length(gates), dimnames = list(NULL, gates))
  contrast <- matrix(0, length(ids), nrow(open), dimnames = list(ids, NULL))
  single <- unlist(members[lengths(members) == 1L], use.names = FALSE)
  for (j in seq_along(gates)) {
    open[2L * j - 1:0, j] <- c(FALSE, TRUE)
    if (length(members[[j]]) == 1L) contrast[members[[j]], 2L * j - 1:0] <- 1
  }
  chain <- bt_sample_info(fit$population)$chain
  bt_with_seed(seed, {
    laws <- .configuration_laws(fit, model, likelihood, open, contrast, single, sd, loadings, effects, offset, row_sd, fixed, coefficients)
    if (!any(laws$covered)) return(out)
    position <- cumsum(laws$covered)
    ratios <- function(nodes) {
      log_p <- laws$evaluate(nodes)$log_probability
      function(j) log_p[, position[2L * j]] - log_p[, position[2L * j - 1L]]
    }
    fine <- ratios(nodes)
    coarse <- if (any(lengths(laws$flat) > 0L)) ratios(nodes %/% 2L) else fine
    # The probabilities of an open and a closed gate in every draw
    sides <- function(ratio) lapply(list(ratio, -ratio), function(x) {
      x <- stats::plogis(x, log.p = TRUE)
      list(x = x, mean = max(x) + log(mean(exp(x - max(x)))))
    })
    odds <- function(sides) sides[[1L]]$mean - sides[[2L]]$mean
    rows <- lapply(which(laws$covered[2L * seq_along(gates) - 1L] & laws$covered[2L * seq_along(gates)]), function(j) {
      ratio <- fine(j)
      # No draw can change the state of the gate given the others.
      if (anyNA(ratio) || all(ratio == Inf) || all(ratio == -Inf)) return(data.frame(
        gate = gates[j], log_odds = NA_real_, relative_mcse = NA_real_, quadrature_change = NA_real_, max_weight_share = NA_real_))
      side <- sides(ratio)
      share <- lapply(side, function(side) exp(side$x - side$mean))
      data.frame(gate = gates[j], log_odds = odds(side), relative_mcse = bt_mean_mcse(share[[1L]] - share[[2L]], chain),
                 quadrature_change = abs(odds(sides(coarse(j))) - odds(side)), max_weight_share = max(unlist(share)) / length(ratio))
    })
    do.call(rbind, c(list(out), rows))
  })
}
