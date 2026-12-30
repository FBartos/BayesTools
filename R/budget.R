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
#' `tests/testthat/test-r2-budget.R`, `tests/testthat/test-maths-t1.R`, `maths/checks/scalar-laws.wl`
#'
#' @param probability Fixed probability or prior on the unit interval.
#' @return The marginal probability.
#' @noRd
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
#' @noRd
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
#' @noRd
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
#' 4. `remove` zeros excluded allocations. For `redistribute` restrict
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
#' @param gate_action Remove or redistribute excluded shares.
#' @param total_inclusion Optional whole-budget gate.
#' @param kernel Exact, normal or Laplace.
#' @param dilution Determinant exponent.
#' @param weights Random block concentrations.
#' @return An unbound variance budget.
#' @noRd
prior_R2 <- function(total = prior("beta", list(1,1)), concentration = 1,
                     share = prior("beta", list(1,1)), inclusion = NULL,
                     gate_action = c("remove", "redistribute"), total_inclusion = NULL, kernel = "exact", dilution = 0,
                     weights = NULL) {
  if (!.law_scalar(dilution) || dilution < 0) .law_error("Use finite nonnegative dilution.")
  gate_action <- match.arg(gate_action)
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
prior_spike_and_slab <- function(prior_parameter, prior_inclusion = 0.5) bt_gate(prior_parameter, prior_inclusion)
# See `bt_mixture()` for the model and derivation.
prior_mixture <- function(prior_list) bt_mixture(prior_list)

print.bt_gate <- function(x, ...) {
  slab <- if (inherits(x$law, "bt_law")) bt_law_info(x$law)$label else if (inherits(x$law, "bt_lkj")) paste0("LKJ(", format(x$law$eta), ")") else class(x$law)[1L]
  cat("Spike(0) + ", slab, ", included with probability ",
      if (is.numeric(x$probability)) format(x$probability, digits = 3L) else paste("~", bt_law_info(x$probability)$label), "\n", sep = "")
  invisible(x)
}
