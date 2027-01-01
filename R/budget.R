# Declarations independent of a design. The domain compiler binds each
# share and gate to a real term before creating any stochastic nodes.
.probability_law <- function(x, label, scalar = TRUE, open = FALSE) {
  if (scalar && .law_scalar(x) && x >= 0 && x <= 1) return(invisible(x))
  if (!inherits(x, "bt_law") || inherits(x, "structured_law")) {
    .law_error(paste("Invalid probability declaration for", label))
  }
  .law_context(x)
  if (x$lower < 0 || x$upper > 1 || (open && x$lower == 1)) {
    .law_error(paste("Invalid probability support for", label))
  }
  invisible(x)
}

# The prior inclusion probability of a gate. Each gate draws its own
# probability from a law, so that only the mean of the law matters.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Marginal inclusion probability
#'
#' Integrates the probability declaration of `bt_gate()` for one gate.
#'
#' @section Model and estimand of a single Bernoulli event:
#' Let \eqn{I\mid P\sim\mathrm{Bernoulli}(P)}. The marginal inclusion
#' probability is \eqn{P(I=1)=E[P]}, including any declared truncation.
#'
#' @section Derivation:
#' 1. A fixed number or point returns its value. For Beta shapes
#'    \eqn{a,b}, write `mass` as \eqn{Z(a)=I_U(a,b)-I_L(a,b)}.
#'    Multiplication by \eqn{p} increases the first shape by one. Thus
#'    \deqn{E[P]=\frac{B(a+1,b)Z(a+1)}{B(a,b)Z(a)}=\frac{a}{a+b}\frac{Z(a+1)}{Z(a)}.}
#'    For an interval in the upper half compute the difference of survivals.
#' 2. Otherwise \eqn{Q(U)} for a fresh standard uniform has the declared
#'    law. Integrate `bt_quantile()` over \eqn{0<u<1}.
#'
#' @section What must not change:
#' Both Beta probabilities use the same truncation bounds. One marginal
#' mean does not determine the joint law of gates sharing a random rate.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-r2-budget.R`, `tests/testthat/test-maths-laws.R`, `maths/checks/scalar-laws.wl`
#'
#' @param probability Fixed probability or prior on the unit interval.
#' @return The marginal probability.
#' @name bt_gate_mean
#' @noRd
NULL

#' @rdname prior_R2
#' @order 3
bt_gate_mean <- function(probability) {
  .probability_law(probability, "probability")
  if (!inherits(probability, "bt_law")) return(probability)
  if (probability$distribution == "point") return(probability$lower)
  if (probability$distribution == "beta") {
    # A factor p increments the first shape of a beta density.
    shape <- unname(probability$parameters)
    mass <- function(a) {
      lower <- stats::pbeta(probability$lower, a, shape[[2L]])
      if (lower < .5) return(stats::pbeta(probability$upper, a, shape[[2L]]) - lower)
      stats::pbeta(probability$lower, a, shape[[2L]], lower.tail = FALSE) - stats::pbeta(probability$upper, a, shape[[2L]], lower.tail = FALSE)
    }
    mean <- shape[[1L]] / (shape[[1L]] + shape[[2L]]) * mass(shape[[1L]] + 1) / mass(shape[[1L]])
    if (!is.finite(mean)) .law_error("The mean of the inclusion probability cannot be represented. Widen its truncation.")
    return(mean)
  }
  stats::integrate(function(p) bt_quantile(probability, p), 0, 1, rel.tol = 1e-8)$value
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior for an optional term
#'
#' Pairs an active law with the inclusion declaration used by `prior_spike_and_slab()`.
#'
#' @section Model and estimand of a gated prior:
#' With inclusion \eqn{I\mid P\sim\mathrm{Bernoulli}(P)}, the active
#' term has `law` and exclusion selects the model's null. For a scalar
#' spike at zero and active law \eqn{H}, the marginal measure is
#' \eqn{(1-\pi)\delta_0+\pi H} with \eqn{\pi=E[P]}.
#'
#' @section Derivation:
#' 1. Condition on `probability` and sum over the two states. Taking
#'    expectations replaces \eqn{P} by `bt_gate_mean()` for this gate.
#'    For a zero spike and positive integer \eqn{k}, this gives
#'    \eqn{E[X^k]=\pi E_H[X^k]} when finite.
#'
#' @section What must not change:
#' Keep the inclusion event even when the active law has atoms.
#' The declaration leaves joint gating to the compiler.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-structured-laws.R`, `tests/testthat/test-r2-budget.R`
#'
#' @param law Active prior.
#' @param probability Inclusion number or law.
#' @return A gate declaration.
#' @name bt_gate
#' @noRd
NULL

#' @rdname prior_R2
#' @order 2
bt_gate <- function(law, probability = .5) {
  if (!inherits(law, c("bt_law", "bt_factor", "structured_law", "bt_lkj"))) {
    .law_error("Supply a scalar or structured prior for the active term.")
  }
  .require_proper(law, "the prior of a term that can be excluded")
  .probability_law(probability, "probability")
  structure(list(law = law, probability = probability), class = "bt_gate")
}

# The prior of 'multiplier' times a quantity that is centred at the location of
# its prior. Truncation bounds and points stay, except the limits of a uniform
# law.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Change the scale of a prior
#'
#' Rescales coefficient and SD declarations, including the active law of a gate.
#'
#' @section Model and estimand of a change in prior spread:
#' For multiplier \eqn{c>0} transform the base variable to
#' \eqn{Y=m+c(X_0-m)} around its location, with \eqn{m=0} for positive
#' families. Then impose the original truncation limits. Uniform bounds
#' move with the variable. Points and improper kernels stay fixed.
#'
#' @section Derivation:
#' 1. The inverse gives \eqn{f_Y(y)=f_0(m+(y-m)/c)/c} before truncation.
#'    This multiplies `sd` or `scale` by `multiplier` for normal, Student,
#'    Cauchy, Laplace, inverse gamma, inverse chi and beta prime.
#' 2. The radii in `.moment_density()` are proportional to \eqn{\sqrt\tau},
#'    so multiply `tau` by \eqn{c^2}. Gamma and exponential rates become
#'    \eqn{b/c}. A lognormal's `meanlog` increases by \eqn{\log c}.
#'    Multiply both natural and effective uniform limits by \eqn{c}.
#' 3. Apply the operation componentwise to mixtures and to the total of
#'    an ordered term. A regularized term changes its multiplier, or
#'    both its shared scale and marginal declaration for `prior_factor()`.
#' 4. Dirichlet and mapped correlation laws are rejected even at one.
#'    A unit multiplier preserves other declarations. Nonunit scaling
#'    requires a supported family and excludes Beta.
#'
#' @section What must not change:
#' Recompute retained probability at evaluation. Scaling an already
#' truncated draw generally changes its bounds. Preserve weights and gates.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`, `tests/testthat/test-structured-laws.R`
#'
#' @param law Coefficient or SD prior.
#' @param multiplier Positive factor.
#' @return Rescaled prior declaration.
#' @name bt_rescale
#' @noRd
NULL

#' @rdname prior_R2
#' @order 4
bt_rescale <- function(law, multiplier) {
  if (!.law_scalar(multiplier) || multiplier <= 0) .law_error("Use a positive number to rescale a prior.")
  if (inherits(law, "bt_gate")) {
    law$law <- bt_rescale(law$law, multiplier)
    return(law)
  }
  if (!inherits(law, "bt_law") || inherits(law, c("bt_dirichlet", "bt_correlation"))) .law_error("Supply the prior of a coefficient or an SD.")
  if (multiplier == 1 || law$distribution %in% c("point", "flat", "reciprocal", "gammashape")) return(law)
  if (inherits(law, "bt_mixture")) {
    law$laws <- lapply(law$laws, bt_rescale, multiplier)
    law$lower <- min(vapply(law$laws, `[[`, 0, "lower"))
    law$upper <- max(vapply(law$laws, `[[`, 0, "upper"))
    return(law)
  }
  if (law$distribution == "ordered") {
    law$total <- bt_rescale(law$total, multiplier)
    law$lower <- min(0, law$total$lower)
    law$upper <- max(0, law$total$upper)
    return(law)
  }
  if (law$distribution == "regularized") {
    if (is.null(law$factor_law)) law$multiplier <- law$multiplier * multiplier
    # The scale of a multivariate factor prior and that of one coefficient
    else law[c("scale", "factor_law")] <- lapply(law[c("scale", "factor_law")], bt_rescale, multiplier)
    return(law)
  }
  p <- law$parameters
  field <- switch(law$distribution, normal = "sd", t = , cauchy = , laplace = , invgamma = , invchi = , betaprime = "scale",
                  moment = , invmoment = "tau", gamma = , exponential = "rate", lognormal = "meanlog", uniform = c("lower", "upper"),
                  .law_error(paste0("A prior with the distribution '", law$distribution, "' cannot be rescaled.")))
  p[field] <- switch(law$distribution, moment = , invmoment = list(p$tau * multiplier^2), gamma = , exponential = list(p$rate / multiplier),
                     lognormal = list(p$meanlog + log(multiplier)), lapply(p[field], `*`, multiplier))
  law$parameters <- p
  if (law$distribution == "uniform") law[c("lower", "upper")] <- list(law$lower * multiplier, law$upper * multiplier)
  law
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior allocation of explained variance
#'
#' Records the model for `bt_r2_budget()`, which binds it to a design.
#'
#' @section Model and estimand of a variance budget:
#' Let \eqn{T} be the declared total fraction of explained variance.
#' Before gates the ratio of explained to residual variance is
#' \eqn{V=T/(1-T)}. Allocate it using simplex proportions
#' \eqn{D\sim\mathrm{Dirichlet}(\alpha)} with `concentration` \eqn{\alpha}.
#' The target is the joint declaration, before any coefficients are drawn.
#'
#' @section Derivation:
#' 1. Solve \eqn{T=V/(1+V)}. For `exact`, term \eqn{j} receives
#'    \eqn{VD_j}. For a term with both parts, `share` \eqn{S_j}
#'    assigns \eqn{VD_jS_j} to the fixed part and
#'    \eqn{VD_j(1-S_j)B_{jk}} to random block \eqn{k}, with Dirichlet
#'    proportions \eqn{B_j} from `weights`. A sole part takes the whole.
#'    A point share at zero or one excludes the zero part. A paired spline
#'    instead splits one unit uniformly between separately gated linear
#'    and smooth parts, independently of `share`.
#' 2. Normal and Laplace kernels allocate directly to coefficients and
#'    random SDs. An allocated coefficient variance \eqn{v} in standardized
#'    units sets the normal SD to \eqn{\sqrt v} or the Laplace scale to
#'    \eqn{\sqrt{v/2}}. Exact ordinary terms instead constrain contribution
#'    variance. Under every kernel a smooth has one Gaussian SD and
#'    expected contribution variance equal to its square times the sum
#'    of column variances.
#' 3. Multiple SDs in a random leaf divide its variance by a symmetric
#'    Dirichlet with shape one for `exact` or the leaf concentration
#'    otherwise. For allocation \eqn{v} and column mean squares \eqn{m_i},
#'    the relative SD is \eqn{\sqrt{v/\sum_i m_i}}.
#' 4. `remove` zeros excluded allocations. `absorb` does too and adds them to
#'    the residual variance of `bt_total_budget()`. For `redistribute` restrict
#'    each division to participating parts and divide their shares by
#'    their sum. With no included part the contribution is zero.
#' 5. Fixed leaves take probabilities from `terms` in `bt_r2_budget()`.
#'    Named inclusion laws give independent Bernoulli rates before
#'    conditioning. Integrating a shared untruncated \eqn{\mathrm{Beta}(a,b)}
#'    rate gives each configuration with \eqn{k} of \eqn{n} gates open
#'    probability \eqn{B(a+k,b+n-k)/B(a,b)}.
#'    With a total gate, term gates and no compulsory leaf,
#'    `bt_r2_gate_prior()` conditions on a nonempty selection.
#'    The total opens with probability given by `bt_gate_mean()`
#'    applied to `total_inclusion`.
#'    A closed total makes all leaves ineffective.
#' 6. For positive `dilution` \eqn{\delta}, multiply open-budget weights by
#'    \eqn{\det(Q_M^\top Q_M)^\delta} and renormalize within the open
#'    budget, preserving its probability. Count each regression term with
#'    any included leaf once. To form \eqn{Q_M}, project out common columns,
#'    group terms by predictor set and remove included strict subsets
#'    before orthonormalizing each group.
#'
#' @section What must not change:
#' Keep allocation, inclusion and coefficient kernel separate. A point at
#' one would require infinite variance. An allocated prior variance need
#' not equal the realized variance of a random coefficient draw.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-r2-budget.R`, `tests/testthat/test-r2-law.R`
#'
#' @param total Prior on the explained fraction.
#' @param concentration Positive allocation shapes.
#' @param share Fixed-effect fraction laws.
#' @param inclusion Term inclusion settings.
#' @param gate_action Destination of excluded shares.
#' @param total_inclusion Optional whole-budget gate.
#' @param kernel Exact, normal or Laplace.
#' @param dilution Determinant exponent.
#' @param weights Random block concentrations.
#' @return An unbound variance budget.
#' @name prior_R2
#' @noRd
NULL

#' Declare a variance budget and inclusion laws
#'
#' Keep inclusion probabilities and variance allocations separate from
#' the coefficient law. Domain compilers match the declarations to terms,
#' the design metric and observation units before fitting.
#'
#' @param total A prior on the unit interval for the total explained variance
#'   fraction. The default is uniform. A point at one is inadmissible.
#' @param concentration A positive scalar or positive vector named by variance unit.
#'   With the exact kernel give one concentration per term, counting both
#'   parts of a spline as `s(x)`. With the other kernels the concentration
#'   applies to each coefficient or random-effect SD, and once to a term with meandif or
#'   orthonormal contrasts. Name random parts
#'   separately, for example `"sd(x | g)"`. With the exact kernel a named
#'   concentration can reserve variance for a term absent from the
#'   formula. Its share follows `gate_action`. The other kernels need
#'   the corresponding design columns. See [bt_r2_budget()].
#' @param share Prior for the share of a term's part of the budget that its fixed
#'   effect has. The remainder belongs to its random effects. A list named by term gives
#'   terms their own priors, and the others keep the uniform prior. The normal and Laplace
#'   kernels allocate separate parts. Omit `share` for those kernels. Prior densities and probabilities of
#'   the random-effect part need a point, beta, uniform or normal law.
#' @param inclusion A probability or probability law, or a named list giving
#'   one per leaf, such as `x` and `"sd(x | g)"`. A single untruncated
#'   Beta prior gives a shared inclusion rate and hence a beta-binomial
#'   model size before further restrictions. A list gives independent
#'   rates. Use `NULL` to omit term inclusion settings. When calling
#'   [bt_r2_budget()] directly, pass the desired fixed-effect probabilities
#'   in `terms`. They take precedence over `inclusion`.
#' @param gate_action What happens to the share of an excluded term. With
#'   `"remove"` its variance leaves the model, so that the included terms and the residual keep
#'   their priors and the total variance is smaller. With `"absorb"` the residual variance takes the share, so that
#'   the total variance stays as it is. This needs a prior of the total variance, as in [bt_total_budget()],
#'   where it is the default. Otherwise the default is `"remove"`. With `"redistribute"` the included terms divide the whole
#'   total in proportion to their shares, and the only included part of a term
#'   with a fixed and a random part has its whole share. The variances of every
#'   model then have the prior that they have without the excluded terms.
#' @param total_inclusion Optional inclusion probability or probability law
#'   for the entire budget.
#' @param kernel Coefficient kernel selected from `"exact"`,
#'   `"normal"` and `"laplace"`. The coefficients of a term explain exactly
#'   its part of the variance, or each coefficient has a normal or Laplace prior with
#'   a variance set by its part and its predictor variance (R2D2).
#'   Terms with meandif or orthonormal contrasts have the exact kernel in every
#'   budget, and smooth terms a common SD, also in interactions.
#' @param dilution Nonnegative exponent for determinant dilution of the
#'   model prior. The default of zero leaves inclusion probabilities unmodified. The
#'   weight of a model penalizes the overlap between its predictors. The terms of one
#'   predictor, such as `x` and `I(x^2)`, count as one, see
#'   \code{\link{bt_r2_budget}}.
#' @param weights Dirichlet concentrations with which the random-effect blocks divide the
#'   random part of a term: one number of at least 0.01, or such numbers named by every block. The
#'   default of one is uniform over all divisions. Larger weights pull the
#'   blocks towards the division in proportion to the weights. Only for the exact kernel.
#' @param law Active scalar, factor or structured law, or [prior_lkj()] for the
#'   correlations of random effects. For `bt_rescale()`, a prior of a coefficient or
#'   an SD. Beta laws have no rescalable parameter. Dirichlet and
#'   transformed correlation laws are unavailable for rescaling.
#' @param multiplier A positive number that multiplies the scale of the prior. For a normal law this
#'   multiplies the SD. It divides gamma and exponential rates, adds its
#'   logarithm to the lognormal log mean, and multiplies `tau` by its square
#'   for moment and inverse moment priors. Locations on the original scale,
#'   bounds, points and improper laws stay fixed except that both limits of
#'   a uniform law are multiplied. Mixture components, ordered totals and
#'   the active law of a gate are rescaled recursively.
#' @param probability A fixed probability or a scalar prior supported on
#'   the unit interval.
#'
#' @details
#' For a draw `r` of the total, the available variance in residual-variance
#' units is \eqn{W = r/(1-r)}. The Dirichlet concentrations determine the
#' expected proportions in the ratio of their values. Raising them together
#' reduces variation around that division. Under `"remove"`, if the retained
#' shares sum to `S`, the realized budget R-squared is
#' \eqn{r S/(1-r+r S)}. Under `"redistribute"` it is `r` when any part is
#' open. Under `"absorb"` it is \eqn{r S}, because the residual variance takes the rest of
#' a fixed total. An empty model has zero signal from the budget under every rule.
#'
#' For an ordinary fixed term the exact kernel allocates variance to its
#' whole contribution on the training rows. The metric centers its design
#' columns and divides the weighted cross-product by the sum of observation
#' weights (by the row count with equal weights). The levels of factors with
#' meandif or orthonormal contrasts count equally instead, as in a balanced design, so
#' that all levels have the same prior for any number of rows per level. The levels of other factors
#' count according to their observed frequencies. The direction is uniform
#' on the unit sphere in the standardized coordinates. With the normal and
#' Laplace kernels a column with empirical variance `v` and allocated share
#' `p` has coefficient variance `W * p / v` in residual-SD units. The Laplace
#' scale is the square root of half that variance.
#'
#' The budget adds the variances assigned to its parts. Cross-products
#' between different terms do not enter this sum. With the exact kernel, the variance of
#' ordinary fixed terms in the data matches the allocation in every draw if the terms are uncorrelated
#' and the data of factors with meandif or orthonormal contrasts are balanced: their levels are
#' equally frequent and independent of the other predictors of an interaction. Otherwise it can
#' differ. Random effects and smooths contribute through their
#' assigned SDs. The block `weights` here are distinct from the observation
#' weights passed to [bt_r2_budget()].
#'
#' @returns A declaration for a model compiler, of class `bt_r2` or `bt_gate`.
#' `bt_gate_mean()` returns the prior inclusion probability of one gate.
#' `bt_rescale()` returns the rescaled prior.
#'
#' @seealso [bt_r2_budget()] compiles a budget.
#'
#' @examples
#' prior_R2()
#' prior_R2(concentration = c(x = 1, f = 2))
#' prior_R2(inclusion = list(x = .5, z = 1))
#' # Give x a fixed-effect share with mean 2/3. Its random part
#' # goes to blocks g and h in expected proportions 2/3 and 1/3.
#' prior_R2(share = list(x = prior("beta", list(2, 1))),
#'          weights = c(g = 2, h = 1))
#' prior_R2(inclusion = prior("beta", list(1, 1)), total_inclusion = .5)
#' # The defaults of R2D2() in brms
#' prior_R2(concentration = .5, kernel = "normal")
#' bt_gate(prior("normal", list(0, .5)), .3)
#' @rdname prior_R2
#' @order 1
prior_R2 <- function(total = prior("beta", list(1,1)), concentration = 1,
                     share = prior("beta", list(1,1)), inclusion = NULL,
                     gate_action = NULL, total_inclusion = NULL, kernel = "exact", dilution = 0,
                     weights = NULL) {
  if (!.law_scalar(dilution) || dilution < 0) .law_error("Use finite nonnegative dilution.")
  actions <- c("absorb", "remove", "redistribute")
  if (!is.null(gate_action)) {
    if (!is.character(gate_action) || length(gate_action) != 1L || !gate_action %in% actions) {
      .law_error("Choose 'absorb', 'remove' or 'redistribute' for 'gate_action'.")
    }
    gate_action <- actions[[match(gate_action, actions)]]
  }
  .probability_law(total, "total", scalar = FALSE, open = TRUE)
  if (is.list(share) && !inherits(share, "bt_law")) {
    if (!length(share) || !.valid_ids(names(share))) .law_error("Name the prior of every share by its term.")
    for (id in names(share)) .probability_law(share[[id]], paste0("share$", id), scalar = FALSE)
  } else .probability_law(share, "share", scalar = FALSE)
  if (!is.null(weights) && (!is.numeric(weights) || !is.null(dim(weights)) || !length(weights) ||
      any(!is.finite(weights) | weights < .01) ||
      (if (is.null(names(weights))) length(weights) != 1L else !.valid_ids(names(weights))))) {
    .law_error("Supply one weight or weights named by random-effect block, of at least 0.01.")
  }
  if (!is.numeric(concentration) || !is.null(dim(concentration)) || !length(concentration) ||
      any(!is.finite(concentration) | concentration <= 0) ||
      (is.null(names(concentration)) && length(concentration) != 1L) ||
      (!is.null(names(concentration)) && !.valid_ids(names(concentration)))) {
    .law_error("Supply one positive concentration or positive concentrations named by term.")
  }
  if (!is.null(inclusion)) {
    if (is.list(inclusion) && !inherits(inclusion, "bt_law")) {
      if (!length(inclusion) || !.valid_ids(names(inclusion))) .law_error("Name every term probability.")
      for (id in names(inclusion)) .probability_law(inclusion[[id]], id)
    } else .probability_law(inclusion, "inclusion")
  }
  if (!is.null(total_inclusion)) .probability_law(total_inclusion, "total_inclusion")
  if (!is.character(kernel) || length(kernel) != 1L || !kernel %in% c("exact", "normal", "laplace")) {
    .law_error("Choose 'exact', 'normal' or 'laplace' for the variance kernel.")
  }
  if (kernel != "exact" && !missing(share)) {
    .law_error("The 'normal' and 'laplace' kernels allocate a part to every SD of random effects. Set their 'concentration' instead of 'share'.")
  }
  if (kernel != "exact" && !is.null(weights)) {
    .law_error("The 'normal' and 'laplace' kernels allocate a part to every SD of random effects. Set their 'concentration' instead of 'weights'.")
  }
  structure(list(total = total, concentration = concentration, share = share, weights = weights,
                 inclusion = inclusion, gate_action = gate_action, total_inclusion = total_inclusion, kernel = kernel, dilution = dilution),
            class = "bt_r2")
}

# The constructors of these priors for users of the packages that fit models
# See `bt_gate()` for the model and derivation.
#' Create a spike-and-slab prior
#'
#' Multiply the included parameter by an independent zero-one indicator
#' \insertCite{kuo1998variable,ohara2009review}{BayesTools}. The parameter
#' is zero when the indicator is zero.
#'
#' @param prior_parameter A proper prior for the included parameter, as in [bt_gate()].
#' @param prior_inclusion A probability between zero and one (default 0.5)
#'   or a scalar prior supported on that interval. For a single gate only
#'   the mean of this prior affects the inclusion probability.
#'   For example, `prior("beta", list(1, 1))` and a fixed probability
#'   of one half give the same marginal inclusion odds.
#' @param x A gate to print.
#' @param ... Unused.
#'
#' @returns A `bt_gate` containing the active `law` and its inclusion
#' `probability`. Printing returns the gate invisibly.
#' @references
#' \insertAllCited{}
#' @seealso [prior()], [bt_gate()], [prior_mixture()]
#' @examples
#' prior_spike_and_slab(prior("normal", list(0, 1)))
#' p1 <- prior_spike_and_slab(
#'   prior(distribution = "normal", parameters = list(mean = 0, sd = 1)),
#'   prior_inclusion = prior(distribution = "beta", parameters = list(alpha = 1, beta = 1))
#' )
#' print(p1)
#' @rdname prior_spike_and_slab
prior_spike_and_slab <- function(prior_parameter, prior_inclusion = 0.5) bt_gate(prior_parameter, prior_inclusion)

# See `bt_mixture()` for the model and derivation.
#' Create a mixture of scalar prior distributions
#'
#' Choose one component with probability proportional to its `prior_weights`.
#' Use [prior_spike_and_slab()] to declare inclusion explicitly.
#'
#' @param prior_list A list of at least two proper scalar priors without
#'   factor contrasts, nested mixtures or `multiply_by` attributes.
#'
#' @details
#' The weights must have a finite sum and each normalized probability
#' must be positive. Rescaling all weights by a common positive factor
#' preserves the odds. If all weights are extremely small, rescale them
#' before construction. For example, two weights of `1e-310` can give a
#' `NaN` cumulative probability. Use two weights of one for equal odds.
#'
#' A point component may occur alongside continuous components.
#' Use [bt_spike_gate()] to turn a mixture containing a spike
#' at zero and at least one other kind of component into an inclusion gate.
#'
#' @returns A `bt_mixture` inheriting from `bt_law`. The `laws` and
#' `probability` fields contain the components and their probabilities
#' in input order.
#' @seealso [prior()], [bt_mixture()], [bt_components()]
#' @examples
#' prior_mixture(list(
#'   prior("point", list(0)),
#'   prior("normal", list(0, 1), prior_weights = 3)
#' ))
prior_mixture <- function(prior_list) bt_mixture(prior_list)

#' @rdname prior_spike_and_slab
print.bt_gate <- function(x, ...) {
  slab <- if (inherits(x$law, "bt_law")) bt_law_info(x$law)$label else if (inherits(x$law, "bt_lkj")) paste0("LKJ(", format(x$law$eta), ")") else class(x$law)[1L]
  cat("Spike(0) + ", slab, ", included with probability ",
      if (is.numeric(x$probability)) format(x$probability, digits = 3L) else paste("~", bt_law_info(x$probability)$label), "\n", sep = "")
  invisible(x)
}
