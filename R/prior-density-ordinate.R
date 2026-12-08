#' Classify a prior-density ordinate
#'
#' @description
#' `prior_density_ordinate()` classifies the mathematical behavior of a prior at
#' one exact value. The classification uses the prior definition and
#' deterministic provenance recorded on linear-combination prior densities. It
#' does not use samples, kernel density estimates, numerical grids, or nearby
#' probe values to establish the behavior.
#' Declared atom producers refuse nonrepresentable finite-source transformation
#' images with \code{BayesTools_transformation_image_unavailable} (parent
#' \code{BayesTools_transformation}); fields \code{transformation},
#' \code{source_values} and \code{images} identify the failing entries, with
#' \code{call = NULL}. Conservative provenance certification remains unknown
#' when an image cannot be established, without manufacturing a boundary atom.
#'
#' @param x A BayesTools prior object or a `prior_linear_density` object produced
#'   by BayesTools' deterministic prior-density builders.
#' @param value One finite, non-missing numeric value at which to classify the
#'   prior ordinate.
#'
#' @return A named list of class `prior_density_ordinate` with fields:
#'
#' * `schema_version`: the stable result-schema version, currently `"1"`;
#' * `value`: the requested value;
#' * `behavior`: one of `"regular"`, `"zero"`, `"infinite"`,
#'   `"point_mass"`, `"undefined"`, or `"unknown"`;
#' * `log_density`: the continuous log-density ordinate, when available;
#' * `point_mass`: discrete probability at exactly `value`;
#' * `exact`: whether `behavior` follows from deterministic prior provenance
#'   and, for a `"regular"` ordinate, `log_density` is available (in closed
#'   form or from a quadrature accepted by its diagnostics). A regular ordinate
#'   without a value (a quadrature rejected by its diagnostics, or a boundary
#'   limit without a structural value) has `exact = FALSE`, `log_density = NA`
#'   and the failure in `reason`; so has an ordinate whose evaluation point, or
#'   a value computed from `value` on the way to it, is not representable at
#'   full double precision (e.g. a subnormal value or distance from an
#'   offset), with `behavior = "regular"` where the route has established it
#'   (inside the support) and `"unknown"` otherwise (e.g. an inverse affine
#'   value that is not representable). `exact = TRUE` never comes with a
#'   missing regular `log_density`;
#' * `method`: a machine-readable classification method;
#' * `reason`: `NULL` for an ordinary regular ordinate and a concise diagnostic
#'   otherwise;
#' * `provenance`: compact deterministic information used for classification.
#'   When `behavior` is `"point_mass"` (and only then), it contains
#'   `continuous_behavior`: the behavior of the continuous part of the prior at
#'   `value`, i.e., of the measure without its point masses, as one of
#'   `"regular"`, `"zero"`, `"infinite"`, `"undefined"`, or `"unknown"`, with
#'   the same meaning as `behavior`. It is `"zero"` when the prior has no
#'   continuous part there (e.g., a point prior) and `"unknown"` when the
#'   continuous part has no structural classification. `log_density` is then
#'   the log density of that continuous part (not renormalized by the
#'   continuous probability), which for an `"unknown"` continuous part may be a
#'   numerical grid value or `NA`.
#'
#' A `regular` classification is structural. Consequently, `log_density` may
#' be `-Inf` when an otherwise positive finite density underflows in ordinary
#' floating-point evaluation. General numerical convolutions, products, and
#' arbitrary user transformations are reported as `unknown` unless exact point
#' mass establishes the requested behavior.
#' Named monotone transformations retain their normalized arguments and declared
#' source support and atoms through composition. Two-term convolutions retain
#' their independent primitive definitions and signed support hull. Missing
#' structural support gives `unknown`, while a known invalid transformation
#' domain gives `undefined`. Finite endpoints or atoms whose images round to
#' an exponential or hyperbolic-tangent limit do not certify exact provenance.
#' Constant affine routes declare a point even without a source definition.
#' A stored point-only measure has exact zero continuous density away from its
#' atoms, including when no adaptive provenance is attached. Positive continuous
#' grids and deferred measures without a declared continuous mass remain unknown.
#' For `exp_lin`, positive powers are defined on nonnegative sources and map a
#' zero atom to zero with its original mass. The continuous density retains its
#' original mixture weight; atoms have no Jacobian density contribution. Negative
#' powers still refuse zero atoms, and negative source domains remain undefined.
#' Supported conditional-normal mixtures are structurally regular because they
#' include an independent positive-variance Gaussian term. A product term
#' (`multiply_by`) without an additive normal term is a pure scale mixture:
#' away from its deterministic offset it is regular, and at the offset its
#' density is \eqn{\phi(b_m / b_s) E[1 / |s|] / b_s} for a multiplied
#' \eqn{N(b_m, b_s)} term and multiplier \eqn{s}, finite exactly when the
#' multiplier's declared density vanishes at zero and infinite otherwise.
#' Closed inverse moments retain their logarithms even when the natural
#' moment overflows. Provenance records availability, its reason and a
#' floating-resolution diagnostic; the diagnostic is not a rigorous
#' special-function error bound. Unsupported mapped-Beta shifts, differences
#' of log normalizers and unresolved offset arithmetic give a structurally
#' regular inexact ordinate with no log density. For example, a standard
#' Normal multiplied by a Lognormal with meanlog zero and sdlog 40 has
#' offset log density \eqn{800 - \log(2\pi)/2}, which remains available.
#' Levels of ordered priors are the ordered total times their Dirichlet
#' allocation share and are classified in the same way; a non-normal total or
#' multiplied term uses the analogous `"scale_mixture"` quadrature. A level of
#' an interaction takes the share of its slice (the coordinates of the ordinary
#' factors, whose totals and allocations are independent). A level of several
#' ordered factors, a combination across slices, or a combination of
#' increments that is not one cumulative share is a total (or several
#' independent totals) times a multilinear function of independent Beta
#' coordinates of the allocations: for a single total with a simple
#' continuous prior, or normal totals, the ordinate and region probabilities
#' integrate the closed-form conditional law over these coordinates with a
#' tensor Gauss-Jacobi rule, doubled until two rules agree (method
#' `"scale_mixture"`, provenance `ordered_product`); a total with a finite
#' support bound is integrated with the closed-form breakpoints where the
#' argument of its density crosses a bound (at most three coordinates; a
#' density that is infinite at a bound is smoothed there with its closed-form
#' exponent, and refused when the exponent is unknown or below 0.5). Its
#' offset density is classified for a single total times a product of shares,
#' and a Beta exponent below 0.1 rejects the quadrature. Other combinations (several
#' totals that are not normal, point totals that make the level a nonlinear
#' function of several shares) are `unknown` and refused. Their
#' ordinates use
#' quadrature over the multiplier's declared support, split at its bounds, at
#' quantiles of its declared prior (spaced out next to a bound with infinite
#' density) and around the location peak of the conditional normal density
#' (kept next to such a bound) when the multiplied standard deviation is at
#' most half of the absolute value of its mean (always for a Gaussian
#' convolution), and retain
#' integration errors and evaluation budgets in `provenance`. Every independent
#' quadrature
#' (each piece of a split integral, each distinct design row, model or
#' conditional mixture component, and spike-and-slab or mixture leaf) receives
#' the full evaluation budget of the
#' density (its grid size) and its own convergence check. `provenance` reports
#' the evaluations summed over all of them; its `budget` is the grid size per
#' split integral (the budget of each of its pieces), summed over rows,
#' components and leaves. Split integrals also keep each piece's evaluations
#' and absolute error, and row mixtures each row's diagnostics. An accepted
#' quadrature has `exact = TRUE` (the structural classification), while
#' `provenance$integration$exact = FALSE` describes the numerical ordinate.
#' A quadrature rejected by its diagnostics keeps the behavior `"regular"`
#' with `exact = FALSE`, `log_density = NA`, the rejection in `reason` and its
#' diagnostics (`converged = FALSE`) in `provenance`; requesting a density
#' height then rejects the result.
#'
#' Mixture ordinates (model-averaged and conditional mixtures, and linear
#' combinations of mixture or spike-and-slab priors) are the probability-
#' weighted sums of their component ordinates, each classified by its own
#' method; a component with a truncated prior at its support bound uses the
#' one-sided limit inside the support. The continuous behavior of the mixture
#' follows the precedence `"undefined"` over `"infinite"` over `"unknown"`: one
#' undefined component makes the mixture undefined, else one infinite component
#' makes it infinite (even beside an `unknown` one); otherwise, if any component
#' remains `unknown`, the whole mixture is `unknown`, and else it is `"regular"`
#' (some component regular) or `"zero"` (all zero). In any linear combination
#' (inside or outside a mixture), a Gaussian term plus one other continuous
#' scalar term is a Gaussian convolution evaluated by the same quadrature over
#' that term's declared support. When that term is a truncated normal, the
#' density is the closed form (method `"truncated_normal_convolution"`)
#' \eqn{\phi(x; m, s) [\Phi(\beta(x)) - \Phi(\alpha(x))] / [\Phi(B) - \Phi(A)]}:
#' \eqn{m} and \eqn{s^2} are the sums of the means and variances of the
#' untruncated terms, \eqn{A} and \eqn{B} the standardized truncation bounds,
#' and \eqn{\alpha(x)} and \eqn{\beta(x)} the truncation bounds standardized
#' by the normal distribution of the truncated term given the sum \eqn{x}.
#' The exponential of a log-transformed positive term \eqn{X} plus a Gaussian
#' part \eqn{G} (e.g. the unscaled intercept of a `log(intercept)` formula
#' scaling) is the scale product of \eqn{X} and the lognormal
#' \eqn{\exp(G)} (method `"scale_mixture"`), and the log-scale sum
#' \eqn{\log(X) + G} is the log image of that product, with density
#' \eqn{f(e^z) e^z} (method `"scale_mixture"`, provenance kind
#' `"log_scale_product"`).
#' A linear combination \eqn{a'X} of a multivariate t vector prior
#' (`"mt"`, and `"mcauchy"` with one degree of freedom; e.g. levels and
#' contrasts of mean-difference and orthonormal factor priors) with location
#' \eqn{\mu}, scale \eqn{s} (the scale matrix \eqn{s^2 I}) and \eqn{\nu}
#' degrees of freedom is the univariate t with location \eqn{\mu \sum_j a_j},
#' scale \eqn{s \|a\|}{s ||a||} and \eqn{\nu} degrees of freedom; it enters the
#' combination as that scalar term, recorded in `provenance$multivariate_t`
#' (alone it is exact with method `"scalar_affine"`).
#' Sums of Cauchy terms are Cauchy (method
#' `"scalar_affine"`), and two other continuous scalar terms without a
#' Gaussian part are a `"convolution"` quadrature over one term's declared
#' support; where finite support bounds of both terms meet at `value`, the
#' ordinate is classified from the terms' declared behavior at those bounds
#' (the positive finite limit at an end of the support where the density
#' exponents sum to one, e.g. two arcsine terms, is `unknown`). Sums of three
#' or more non-normal terms, or of a Gaussian part and two or more non-normal
#' terms, are `unknown`.
#'
#' An improper prior ([prior_jeffreys()]) has no normalized density: its
#' ordinate stops with a condition of class `BayesTools_prior_improper`.
#'
#' @examples
#' normal_prior <- prior("normal", list(mean = 0, sd = 1))
#' prior_density_ordinate(normal_prior, 0)
#'
#' gamma_prior <- prior("gamma", list(shape = 0.5, rate = 1))
#' prior_density_ordinate(gamma_prior, 0)
#'
#' mixture_prior <- prior_mixture(
#'   list(
#'     prior("point", list(location = 0), prior_weights = 1),
#'     prior("normal", list(mean = 0, sd = 1), prior_weights = 3)
#'   ),
#'   is_null = c(TRUE, FALSE)
#' )
#' prior_density_ordinate(mixture_prior, 0)
#'
#' @export
prior_density_ordinate <- function(x, value){

  check_real(value, "value", allow_NA = FALSE)
  if(!is.finite(value)){
    stop("The 'value' argument must be finite.", call. = FALSE)
  }
  value <- as.numeric(value)

  if(is.prior.improper(x)){
    .bt_prior_improper_stop(x, "prior_density_ordinate()")
  }
  anchored <- .prior_density_ordinate_anchored(x, value)
  if(!is.null(anchored)){
    return(anchored)
  }
  if(is.prior(x)){
    return(.prior_density_ordinate_prior(x, value))
  }
  if(inherits(x, "prior_linear_density")){
    return(.prior_density_ordinate_linear(x, value))
  }

  stop(
    "The 'x' argument must be a BayesTools prior or prior_linear_density object.",
    call. = FALSE
  )
}

#' Whether a prior density has deterministic provenance
#'
#' @description
#' `prior_density_has_provenance()` tells whether the prior measure of `x` is
#' available from deterministic provenance, so that its density heights,
#' ordinate values and region probabilities are evaluated by BayesTools (from
#' structural routes, or from numerical grids refined under error control).
#' It is the public signal for densities without such provenance, whose
#' region probabilities a caller has to obtain in another way (e.g. from
#' prior draws).
#'
#' @details A BayesTools prior object is its own provenance. A
#' `prior_linear_density` has provenance when its builder recorded the prior
#' measure it describes (every density built by the BayesTools prior-density
#' builders, e.g. [JAGS_formula_prior_density()], [parameter_prior_density()]
#' and the prior densities of [marginal_posterior()]), unless that measure
#' contains a `multiply_by` product without a structural density route. It has
#' none when it is a numerical density grid without that record (e.g. the
#' standard-deviation components of nested variance allocations) or such a
#' product: both are used for plotting only, and their heights and region
#' probabilities stop. A density of point masses only is exact without a
#' record.
#'
#' Provenance does not make an ordinate exact: a combination without a
#' structural route (e.g. three non-normal terms) has provenance and refined
#' grid region probabilities, while its ordinates are `"unknown"`, so point
#' hypotheses need [prior_ordinate_status()]. The `method` field of
#' [prior_density_ordinate()] does not separate the cases: it is
#' `"unsupported_provenance"` for a grid without provenance and for a
#' combination without a structural route alike, and `"named_transform"` for
#' such a combination under an output transformation.
#'
#' @param x A BayesTools prior or `prior_linear_density` object.
#'
#' @return `TRUE` or `FALSE`.
#'
#' @examples
#' prior_density_has_provenance(prior("normal", list(mean = 0, sd = 1)))
#'
#' @seealso [prior_density_ordinate()], [prior_ordinate_status()]
#' @export
prior_density_has_provenance <- function(x){

  if(is.prior(x)){
    return(TRUE)
  }
  if(!inherits(x, "prior_linear_density")){
    stop(
      "The 'x' argument must be a BayesTools prior or prior_linear_density object.",
      call. = FALSE
    )
  }
  adaptive <- attr(x, "adaptive_evaluation", exact = TRUE)
  if(is.null(adaptive)){
    # point masses alone are exact: a declared zero continuous mass (a density
    # whose mass is missing is a deferred measure without provenance)
    return(isTRUE(.prior_linear_density_continuous_mass(x) == 0))
  }
  if(!is.list(adaptive) || !is.character(adaptive$kind) ||
     length(adaptive$kind) != 1L || !is.list(adaptive$arguments)){
    return(FALSE)
  }
  !.prior_density_route_has_general_product(.prior_density_route_from_adaptive(adaptive))
}

.prior_density_ordinate_behaviors <- function(){
  c("regular", "zero", "infinite", "point_mass", "undefined", "unknown")
}

.prior_density_ordinate_methods <- function(){
  c(
    "primitive", "point", "finite_mixture", "scalar_affine",
    "linear_normal", "conditional_normal_mixture", "truncated_normal_convolution",
    "scale_mixture", "convolution", "named_transform", "unsupported_provenance"
  )
}

.prior_density_ordinate_reason <- function(behavior){

  switch(
    behavior,
    "regular" = NULL,
    "zero" = "The continuous prior density is zero at the requested value.",
    "infinite" = paste0(
      "The continuous prior density tends to positive infinity at the ",
      "requested value."
    ),
    "point_mass" = paste0(
      "The prior assigns positive discrete probability to the requested value."
    ),
    "undefined" = paste0(
      "The prior-density ordinate is not mathematically defined at the ",
      "requested value."
    ),
    "unknown" = paste0(
      "The prior-density behavior is not available from supported ",
      "deterministic provenance."
    )
  )
}

.prior_density_ordinate_result <- function(value, behavior, log_density,
                                           point_mass = 0, exact = TRUE,
                                           method, reason = NULL,
                                           provenance = list(),
                                           continuous_behavior = behavior){

  if(!behavior %in% .prior_density_ordinate_behaviors()){
    stop("Unknown prior-density ordinate behavior.", call. = FALSE)
  }
  if(!is.character(method) || length(method) != 1L || is.na(method) ||
     !method %in% .prior_density_ordinate_methods()){
    stop("Unknown prior-density ordinate method.", call. = FALSE)
  }
  if(is.null(reason) && !identical(behavior, "regular")){
    reason <- .prior_density_ordinate_reason(behavior)
  }
  if(identical(behavior, "regular") && isTRUE(is.na(log_density))){
    # a regular ordinate without a value (a quadrature rejected by its
    # diagnostics, or a boundary limit without a structural value) is not
    # exact: 'exact = TRUE' always comes with an available log density
    exact <- FALSE
    if(is.null(reason)){
      reason <- .prior_density_ordinate_unavailable_reason(provenance)
    }
  }
  if(identical(behavior, "point_mass")){
    provenance$continuous_behavior <- continuous_behavior
  }

  out <- list(
    schema_version = "1",
    value       = as.numeric(value),
    behavior    = behavior,
    log_density = as.numeric(log_density),
    point_mass  = as.numeric(point_mass),
    exact       = isTRUE(exact),
    method      = as.character(method),
    reason      = reason,
    provenance  = provenance
  )
  class(out) <- c("prior_density_ordinate", "list")
  out
}

# An ordinate without a value because an argument derived from the requested
# value ('what') is not representable at full precision
# (.prior_density_full_precision()): 'behavior' is the structural class where
# the route has established it ("regular" inside the support) and "unknown"
# otherwise; never exact.
.prior_density_ordinate_imprecise <- function(value, what, method, provenance,
                                              behavior = "regular"){

  .prior_density_ordinate_result(
    value       = value,
    behavior    = behavior,
    log_density = NA_real_,
    exact       = FALSE,
    method      = method,
    reason      = paste0(
      what, " is not representable at full precision in ordinary ",
      "floating-point arithmetic."
    ),
    provenance  = provenance
  )
}

# Reason of a regular ordinate without a value: the rejected quadrature's
# diagnostics, or a structural limit that is not available.
.prior_density_ordinate_unavailable_reason <- function(provenance){

  integration <- .prior_density_ordinate_integration(provenance)
  if(is.list(integration) && isFALSE(integration$converged)){
    return(paste0(
      "The prior-density quadrature was rejected by its diagnostics: ",
      "integration reported '", integration$message, "' with absolute error ",
      format(integration$absolute_error), "."
    ))
  }
  "The regular prior-density ordinate has no structural value at the requested value."
}

.prior_density_ordinate_continuous_behavior <- function(x){

  if(identical(x$behavior, "point_mass")){
    behavior <- x$provenance$continuous_behavior
    if(is.character(behavior) && length(behavior) == 1L &&
       behavior %in% .prior_density_ordinate_behaviors()){
      return(behavior)
    }
    return("unknown")
  }
  x$behavior
}

.prior_density_ordinate_compact <- function(x, max_length = 32L){

  if(is.null(x)){
    return(NULL)
  }
  if(is.function(x) || is.environment(x)){
    return("<omitted>")
  }
  if(is.expression(x) || is.call(x) || is.language(x)){
    return(paste(deparse(x, width.cutoff = 120L), collapse = ""))
  }
  if(is.atomic(x)){
    if(length(x) <= max_length){
      return(x)
    }
    return(list(
      length = length(x),
      first  = utils::head(x, 4L),
      last   = utils::tail(x, 4L)
    ))
  }
  if(is.list(x)){
    if(length(x) > max_length){
      return(list(
        length = length(x),
        first  = lapply(utils::head(x, 4L),
                        .prior_density_ordinate_compact,
                        max_length = max_length),
        last   = lapply(utils::tail(x, 4L),
                        .prior_density_ordinate_compact,
                        max_length = max_length)
      ))
    }
    out <- lapply(x, .prior_density_ordinate_compact, max_length = max_length)
    names(out) <- names(x)
    return(out)
  }
  as.character(class(x))
}

.prior_density_ordinate_prior_provenance <- function(prior){

  if(is.prior.regularized_term(prior)){
    return(list(kind = "regularized_coefficient", family = prior$regularization$family,
                regularization = prior$regularization, truncation = prior$truncation))
  }
  list(
    kind       = "primitive",
    family     = if(!is.null(prior$distribution)) prior$distribution else "unknown",
    parameters = .prior_density_ordinate_compact(prior$parameters),
    truncation = .prior_density_ordinate_compact(prior$truncation)
  )
}

.prior_density_ordinate_prior_definition_provenance <- function(prior){

  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    weights <- .prior_density_ordinate_mixture_weights(prior)
    if(is.null(weights)){
      return(list(
        kind         = "unsupported_provenance",
        source_class = class(prior)
      ))
    }
    return(list(
      kind       = "finite_mixture",
      weights    = unname(weights),
      components = Map(function(component, weight){
        list(
          weight     = unname(weight),
          provenance =
            .prior_density_ordinate_prior_definition_provenance(component)
        )
      }, prior, weights)
    ))
  }
  if(is.prior.none(prior)){
    return(list(
      kind       = "primitive",
      family     = "none",
      location   = 0,
      truncation = c(lower = 0, upper = 0)
    ))
  }
  .prior_density_ordinate_prior_provenance(prior)
}

.prior_density_ordinate_unknown_prior <- function(prior, value, reason = NULL){

  if(is.null(reason)){
    reason <- .prior_density_ordinate_reason("unknown")
  }
  .prior_density_ordinate_result(
    value       = value,
    behavior    = "unknown",
    log_density = NA_real_,
    exact       = FALSE,
    method      = "unsupported_provenance",
    reason      = reason,
    provenance  = list(
      kind         = "unsupported_provenance",
      source_class = class(prior),
      family       = if(!is.null(prior$distribution)) prior$distribution else NULL
    )
  )
}

.prior_density_ordinate_prior <- function(prior, value){

  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    return(.prior_density_ordinate_prior_mixture(prior, value))
  }
  if(is.prior.none(prior)){
    return(.prior_density_ordinate_atom_result(
      value      = value,
      locations  = 0,
      probability = 1,
      method     = "point",
      provenance = list(kind = "primitive", family = "none", location = 0)
    ))
  }
  if(is.prior.vector(prior) || is.prior.factor(prior) ||
     is.prior.weightfunction(prior) || is_prior_phacking(prior) ||
     is_prior_bias(prior)){
    return(.prior_density_ordinate_unknown_prior(prior, value))
  }
  # a bare PET or PEESE prior is its underlying (truncated) simple prior
  if(is.prior.simple(prior)){
    return(.prior_density_ordinate_primitive(prior, value))
  }

  .prior_density_ordinate_unknown_prior(prior, value)
}

.prior_density_ordinate_parameters_numeric <- function(prior){

  parameters <- prior$parameters
  is.list(parameters) && length(parameters) > 0L &&
    all(vapply(parameters, function(parameter){
      is.numeric(parameter) && is.vector(parameter) && length(parameter) == 1L &&
        !is.na(parameter) && is.finite(parameter)
    }, logical(1)))
}

.prior_density_ordinate_atom_result <- function(value, locations, probability,
                                                method, provenance){

  keep <- is.finite(locations) & is.finite(probability) & probability > 0
  locations <- locations[keep]
  probability <- probability[keep]
  point_mass <- sum(probability[locations == value])

  if(point_mass > 0){
    return(.prior_density_ordinate_result(
      value               = value,
      behavior            = "point_mass",
      log_density         = -Inf,
      point_mass          = point_mass,
      exact               = TRUE,
      method              = method,
      provenance          = provenance,
      continuous_behavior = "zero"
    ))
  }

  .prior_density_ordinate_result(
    value       = value,
    behavior    = "zero",
    log_density = -Inf,
    exact       = TRUE,
    method      = method,
    reason      = "The discrete prior has no mass at the requested value.",
    provenance  = provenance
  )
}

.prior_density_ordinate_primitive <- function(prior, value){

  provenance <- .prior_density_ordinate_prior_provenance(prior)
  if(is.prior.regularized_term(prior)){
    height <- if(value == 0) .regularized_zero_log_density(prior) else tryCatch(
      .regularized_marginal(prior, value, density = TRUE, log = TRUE),
      BayesTools_regularized_marginal_unavailable = function(e) NA_real_)
    behavior <- if(is.infinite(value)) "zero" else if(isTRUE(height == Inf)) "infinite" else
      if(value == 0 && is.na(height)) "unknown" else "regular"
    return(.prior_density_ordinate_result(value, behavior, height, exact = !is.na(height),
      method = "scale_mixture", provenance = provenance))
  }
  family <- prior$distribution
  supported <- c(
    "normal", "laplace", "lognormal", "t", "gamma", "invgamma", "beta", "exp",
    "uniform", "moment", "invmoment", "point", "bernoulli"
  )
  if(!is.character(family) || length(family) != 1L || !family %in% supported ||
     !.prior_density_ordinate_parameters_numeric(prior)){
    return(.prior_density_ordinate_unknown_prior(prior, value))
  }

  if(identical(family, "point")){
    return(.prior_density_ordinate_atom_result(
      value       = value,
      locations   = prior$parameters$location,
      probability = 1,
      method       = "point",
      provenance   = provenance
    ))
  }

  if(identical(family, "bernoulli")){
    discrete <- tryCatch(
      .prior_simple_truncated_discrete(prior),
      error = function(e) NULL
    )
    if(is.null(discrete)){
      return(.prior_density_ordinate_unknown_prior(prior, value))
    }
    return(.prior_density_ordinate_atom_result(
      value       = value,
      locations   = discrete$support,
      probability = discrete$prob,
      method       = "point",
      provenance   = provenance
    ))
  }

  truncation <- prior$truncation
  valid_truncation <- is.list(truncation) &&
    all(c("lower", "upper") %in% names(truncation)) &&
    all(vapply(truncation[c("lower", "upper")], function(bound){
      is.numeric(bound) && length(bound) == 1L && !is.na(bound)
    }, logical(1)))
  if(!valid_truncation){
    return(.prior_density_ordinate_unknown_prior(prior, value))
  }
  lower <- truncation$lower
  upper <- truncation$upper

  if(value < lower || value > upper){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "zero",
      log_density = -Inf,
      exact       = TRUE,
      method      = "primitive",
      reason      = "The requested value is outside the prior support.",
      provenance  = provenance
    ))
  }

  behavior <- switch(
    family,
    "normal" = "regular",
    "laplace" = "regular",
    "t" = "regular",
    "uniform" = "regular",
    "exp" = "regular",
    "lognormal" = if(value == 0) "zero" else "regular",
    "invgamma" = if(value == 0) "zero" else "regular",
    "gamma" = if(value == 0){
      if(prior$parameters$shape < 1) "infinite" else
        if(prior$parameters$shape == 1) "regular" else "zero"
    }else{
      "regular"
    },
    "beta" = if(value == 0){
      if(prior$parameters$alpha < 1) "infinite" else
        if(prior$parameters$alpha == 1) "regular" else "zero"
    }else if(value == 1){
      if(prior$parameters$beta < 1) "infinite" else
        if(prior$parameters$beta == 1) "regular" else "zero"
    }else{
      "regular"
    },
    "moment" = if(value == prior$parameters$location) "zero" else "regular",
    "invmoment" = if(value == prior$parameters$location) "zero" else "regular"
  )

  if(identical(behavior, "zero")){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = behavior,
      log_density = -Inf,
      exact       = TRUE,
      method      = "primitive",
      provenance  = provenance
    ))
  }
  if(identical(behavior, "infinite")){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = behavior,
      log_density = Inf,
      exact       = TRUE,
      method      = "primitive",
      provenance  = provenance
    ))
  }
  # a nonzero subnormal value: the distribution functions rescale their
  # argument (e.g. dgamma() divides it by the scale), which rounds it to a
  # multiple of the smallest subnormal (a gamma(3, 0.7) log density was off by
  # 2.8e-4 at 1e-320); every scalar route evaluates its argument here
  retained_coordinates <- family %in% c("invgamma", "moment", "invmoment")
  if(!retained_coordinates && is.finite(value) && !.prior_density_affine_full_precision(value)){
    return(.prior_density_ordinate_imprecise(
      value, "The value at which the density is evaluated", "primitive", provenance
    ))
  }
  # the rescaled argument of a normal value whose log the family takes:
  # dgamma() evaluates at value / scale (scale = 1 / rate), which enters its
  # log unless the shape is 1, and dlnorm() takes log(value * sdlog); both are
  # rounded when subnormal (a gamma(2, 1e-20) log density was off by 1.1e-5 at
  # 1e-300)
  rescaled <- switch(
    family,
    "gamma"     = if(isTRUE(prior$parameters$shape != 1)) value * prior$parameters$rate else value,
    "lognormal" = value * prior$parameters$sdlog,
    value
  )
  if(!retained_coordinates && is.finite(value) && value != 0 && isFALSE(.prior_density_full_precision(rescaled))){
    return(.prior_density_ordinate_imprecise(
      value, "The rescaled argument of the density", "primitive", provenance
    ))
  }

  numerical_condition <- NULL
  log_density <- tryCatch(withCallingHandlers(
    .prior_simple_lpdf(prior, value),
    BayesTools_numerical_condition = function(condition){
      numerical_condition <<- condition
      if(inherits(condition, "warning")) invokeRestart("muffleWarning")
    }),
    BayesTools_numerical_unavailable = function(condition){
      numerical_condition <<- condition
      NA_real_
    }
  )
  if(!is.null(numerical_condition)){
    provenance$numerical_condition <- unclass(numerical_condition)
    return(.prior_density_ordinate_imprecise(value,
      paste0("The declared prior density (", numerical_condition$reason, ")"),
      "primitive", provenance))
  }
  if(!is.numeric(log_density) || length(log_density) != 1L ||
     is.na(log_density) || (is.infinite(log_density) && log_density > 0)){
    log_density <- NA_real_
  }
  # extraDistr::dlst() evaluates the t density before its log: a subnormal
  # density is rounded (a Cauchy log density was off by 4.1e-4 at 1e160, and a
  # Jacobian factor above 1 carries that error to ordinary ordinates, 5e-4 for
  # the log image of a half-Cauchy term at z = 370); a density that underflows
  # to 0 keeps the underflow convention (-Inf)
  if(identical(family, "t") && is.finite(log_density) &&
     isTRUE(.prior_simple_base_d(prior, value, log = TRUE) < log(.Machine$double.xmin))){
    return(.prior_density_ordinate_imprecise(
      value, "The t density at the requested value", "primitive", provenance
    ))
  }

  .prior_density_ordinate_result(
    value       = value,
    behavior    = "regular",
    log_density = log_density,
    exact       = TRUE,
    method      = "primitive",
    reason      = if(identical(log_density, -Inf)){
      paste0(
        "The continuous prior density is structurally regular, but its ",
        "log-density underflows in ordinary floating-point arithmetic."
      )
    }else if(is.na(log_density)){
      paste0(
        "The continuous prior density is structurally regular, but its ",
        "log-density is unavailable in ordinary floating-point arithmetic."
      )
    }else{
      NULL
    },
    provenance  = provenance
  )
}

.prior_density_ordinate_mixture_weights <- function(prior){

  if(is.prior.spike_and_slab(prior)){
    inclusion <- tryCatch(
      mean(.get_spike_and_slab_inclusion(prior)),
      error = function(e) NA_real_
    )
    components <- attr(prior, "components", exact = TRUE)
    if(!is.numeric(inclusion) || length(inclusion) != 1L ||
       !is.finite(inclusion) || inclusion < 0 || inclusion > 1 ||
       !is.character(components) || length(components) != length(prior)){
      return(NULL)
    }
    weights <- ifelse(components == "alternative", inclusion, 1 - inclusion)
  }else{
    weights <- attr(prior, "prior_weights", exact = TRUE)
  }

  if(!is.numeric(weights) || length(weights) != length(prior) ||
     anyNA(weights) || any(!is.finite(weights)) || any(weights < 0) ||
     sum(weights) <= 0){
    return(NULL)
  }
  weights / sum(weights)
}

.prior_density_ordinate_log_sum <- function(log_density, weights){

  positive <- weights > 0
  log_density <- log_density[positive]
  weights <- weights[positive]
  if(length(log_density) == 0L){
    return(-Inf)
  }
  if(anyNA(log_density)){
    return(NA_real_)
  }
  terms <- log(weights) + log_density
  if(any(is.infinite(terms) & terms > 0)){
    return(Inf)
  }
  if(all(is.infinite(terms) & terms < 0)){
    return(-Inf)
  }
  maximum <- max(terms)
  maximum + log(sum(exp(terms - maximum)))
}

.prior_density_ordinate_combine <- function(results, weights, value,
                                            method = "finite_mixture",
                                            provenance_extra = list()){

  positive <- weights > 0
  results <- results[positive]
  weights <- weights[positive]
  weights <- weights / sum(weights)

  continuous <- vapply(
    results,
    .prior_density_ordinate_continuous_behavior,
    character(1)
  )
  continuous_behavior <- if(any(continuous == "undefined")){
    "undefined"
  }else if(any(continuous == "infinite")){
    "infinite"
  }else if(all(continuous %in% c("regular", "zero")) &&
           any(continuous == "regular")){
    "regular"
  }else if(all(continuous == "zero")){
    "zero"
  }else{
    "unknown"
  }

  point_mass <- sum(weights * vapply(results, `[[`, numeric(1), "point_mass"))
  log_density <- .prior_density_ordinate_log_sum(
    vapply(results, `[[`, numeric(1), "log_density"),
    weights
  )
  if(identical(continuous_behavior, "undefined")){
    log_density <- NA_real_
  }else if(identical(continuous_behavior, "infinite")){
    log_density <- Inf
  }else if(identical(continuous_behavior, "zero")){
    log_density <- -Inf
  }
  component_provenance <- Map(function(result, weight){
    list(
      weight              = unname(weight),
      behavior            = result$behavior,
      continuous_behavior = .prior_density_ordinate_continuous_behavior(result),
      point_mass           = result$point_mass,
      provenance           = result$provenance
    )
  }, results, weights)
  provenance <- c(
    list(
      kind       = "finite_mixture",
      weights    = unname(weights),
      components = component_provenance
    ),
    provenance_extra
  )

  if(point_mass > 0){
    return(.prior_density_ordinate_result(
      value               = value,
      behavior            = "point_mass",
      log_density         = log_density,
      point_mass          = point_mass,
      exact               = TRUE,
      method              = method,
      provenance          = provenance,
      continuous_behavior = continuous_behavior
    ))
  }

  component_exact <- vapply(results, `[[`, logical(1), "exact")
  exact <- if(identical(continuous_behavior, "undefined")){
    any(component_exact[continuous == "undefined"])
  }else if(identical(continuous_behavior, "infinite")){
    any(component_exact[continuous == "infinite"])
  }else if(continuous_behavior %in% c("regular", "zero")){
    all(component_exact)
  }else{
    FALSE
  }
  # a regular or unclassified mixture without a value keeps the observed
  # cause of its first such component without one (a rejected quadrature or
  # a numerical condition of a leaf, which it carries as its own), not the
  # generic reason of an unavailable ordinate
  reason <- NULL
  if(continuous_behavior %in% c("regular", "unknown") && !isTRUE(exact)){
    for(result in results){
      if(identical(result$behavior, continuous_behavior) && !isTRUE(result$exact) &&
         is.character(result$reason) && length(result$reason) == 1L && nzchar(result$reason)){
        reason <- result$reason
        provenance$numerical_condition <- .prior_density_ordinate_find_condition(result$provenance)
        break
      }
    }
  }
  .prior_density_ordinate_result(
    value       = value,
    behavior    = continuous_behavior,
    log_density = log_density,
    exact       = exact,
    method      = method,
    reason      = reason,
    provenance  = provenance
  )
}

.prior_density_ordinate_prior_mixture <- function(prior, value){

  weights <- .prior_density_ordinate_mixture_weights(prior)
  if(is.null(weights)){
    return(.prior_density_ordinate_unknown_prior(
      prior,
      value,
      "The finite-mixture weights are not available as exact numeric values."
    ))
  }
  results <- lapply(prior, .prior_density_ordinate_prior, value = value)
  .prior_density_ordinate_combine(results, weights, value)
}

# The ordinate of a standard-deviation density at a value that stands for a
# variance point written in the variance unit (the attribute
# 'ordinate_anchors' of the density: the SD doubles 'values', the written
# variances 'written' and their 'law', set by
# .hypothesis_model_plan_random_sd_points()): the variance law's ordinate at
# the written value v with the Jacobian 2 sqrt(v) of the square, so that the
# prior is classified at the value as written (the variance 3 of a U(1, 2)
# scale times sqrt(3 S) is an exact image, its SD sqrt(3) no double); NULL at
# other values.
.prior_density_ordinate_anchored <- function(x, value){

  anchors <- attr(x, "ordinate_anchors", exact = TRUE)
  if(!is.list(anchors) || length(anchors$values) == 0L){
    return(NULL)
  }
  index <- match(value, anchors$values)
  if(is.na(index)){
    return(NULL)
  }
  written <- anchors$written[[index]]
  source <- prior_density_ordinate(anchors$law, written)
  result <- .prior_density_ordinate_wrap(source, value, -log(2 * sqrt(written)), "named_transform", list(
    kind = "named_transform", transformation = "square_root", written_value = written,
    source = source$provenance
  ))
  result$value <- value
  class(result) <- c("prior_density_ordinate", "list")
  result
}

.prior_density_ordinate_wrap <- function(source, value, log_jacobian,
                                         method, provenance){

  # a regular source whose log density is -Inf underflows (e.g. a t density,
  # which extraDistr::dlst() evaluates before its log); a Jacobian factor
  # above 1 can make the transformed density representable (the log image of
  # a half-Cauchy term at z = 700 is exp(-700.45), not 0), so its value is not
  # available
  if(identical(source$behavior, "regular") && identical(source$log_density, -Inf) &&
     isTRUE(log_jacobian < 0)){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "regular",
      log_density = NA_real_,
      exact       = FALSE,
      method      = method,
      reason      = paste0(
        "The source density underflows in ordinary floating-point arithmetic, ",
        "and the Jacobian factor of the transformation, above 1, can make the ",
        "transformed density representable."
      ),
      provenance  = provenance
    ))
  }
  continuous_behavior <- .prior_density_ordinate_continuous_behavior(source)
  log_density <- source$log_density
  if(!is.na(log_density)){
    log_density <- log_density - log_jacobian
  }
  if(.prior_density_ordinate_has_quadrature(source$provenance)){
    provenance$source <- source$provenance
    provenance$integration_scale <- exp(-log_jacobian)
  }
  # a refused source keeps its classed condition (a log source whose rounded
  # inverse meets the pole of its density, .prior_density_ordinate_log_source())
  if(!isTRUE(source$exact) && !is.null(source$provenance$numerical_condition) &&
     is.null(provenance$numerical_condition)){
    provenance$numerical_condition <- source$provenance$numerical_condition
  }

  .prior_density_ordinate_result(
    value               = value,
    behavior            = source$behavior,
    log_density         = log_density,
    point_mass          = source$point_mass,
    exact               = source$exact,
    method              = method,
    reason              = source$reason,
    provenance          = provenance,
    continuous_behavior = continuous_behavior
  )
}

# Whether a provenance record contains a numerical quadrature (an
# 'integration' record with a non-exact value).
.prior_density_ordinate_has_quadrature <- function(provenance){

  if(!is.list(provenance)) return(FALSE)
  if(is.list(provenance[["integration"]]) &&
     identical(provenance[["integration"]][["exact"]], FALSE)) return(TRUE)
  any(vapply(provenance, .prior_density_ordinate_has_quadrature, logical(1)))
}

.prior_density_ordinate_integration <- function(provenance){

  if(!is.list(provenance)) return(NULL)
  if(!is.null(provenance[["integration"]])) return(provenance[["integration"]])
  if(!is.null(provenance$components)){
    components <- lapply(provenance$components, function(component){
      .prior_density_ordinate_integration(component$provenance)
    })
    included <- !vapply(components, is.null, logical(1))
    if(!any(included)) return(NULL)
    weights <- vapply(provenance$components, `[[`, numeric(1), "weight")[included]
    components <- components[included]
    return(list(
      kind = "conditional_normal_mixture", exact = FALSE,
      absolute_error = sum(weights * vapply(components, `[[`, numeric(1), "absolute_error")),
      error_bound = sum(weights * vapply(components, `[[`, numeric(1), "error_bound")),
      evaluations = sum(vapply(components, `[[`, numeric(1), "evaluations")),
      budget = sum(vapply(components, `[[`, numeric(1), "budget")),
      converged = all(vapply(components, `[[`, logical(1), "converged")),
      message = paste(unique(vapply(components, `[[`, character(1), "message")), collapse = "; ")
    ))
  }
  if(!is.null(provenance$source) && !is.null(provenance$integration_scale)){
    integration <- .prior_density_ordinate_integration(provenance$source)
    if(!is.null(integration)){
      integration$absolute_error <- integration$absolute_error * provenance$integration_scale
      integration$error_bound <- integration$error_bound * provenance$integration_scale
    }
    return(integration)
  }
  NULL
}

.prior_density_ordinate_prior_affine <- function(prior, value, offset, scale,
                                                 source_transform = NULL){

  provenance <- list(
    kind             = "scalar_affine",
    offset           = unname(offset),
    scale            = unname(scale),
    source_transform = source_transform,
    source           = if(is.prior(prior)){
      .prior_density_ordinate_prior_definition_provenance(prior)
    }else{
      list(kind = "unsupported_provenance")
    }
  )
  if(!is.finite(offset) || !is.finite(scale)){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "unknown",
      log_density = NA_real_,
      exact       = FALSE,
      method      = "unsupported_provenance",
      reason      = "The scalar affine provenance is degenerate or non-finite.",
      provenance  = provenance
    ))
  }
  if(scale == 0){
    return(.prior_density_ordinate_atom_result(
      value       = value,
      locations   = offset,
      probability = 1,
      method       = "scalar_affine",
      provenance   = provenance
    ))
  }

  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    weights <- .prior_density_ordinate_mixture_weights(prior)
    if(is.null(weights)){
      return(.prior_density_ordinate_unknown_prior(prior, value))
    }
    components <- lapply(prior, function(component){
      .prior_density_ordinate_prior_affine(
        component,
        value,
        offset,
        scale,
        source_transform
      )
    })
    mixture <- .prior_density_ordinate_combine(components, weights, value)
    continuous_behavior <-
      .prior_density_ordinate_continuous_behavior(mixture)
    mixture_provenance <- mixture$provenance
    mixture$method <- "scalar_affine"
    mixture$provenance <- provenance
    mixture$provenance$component_classification <-
      mixture_provenance$components
    if(identical(mixture$behavior, "point_mass")){
      mixture$provenance$continuous_behavior <- continuous_behavior
    }
    return(mixture)
  }

  if(is.prior.none(prior)){
    location <- 0
    return(.prior_density_ordinate_atom_result(
      value       = value,
      locations   = offset + scale * location,
      probability = 1,
      method       = "scalar_affine",
      provenance   = provenance
    ))
  }

  if(is.prior.simple(prior) &&
     prior$distribution %in% c("point", "bernoulli")){
    if(identical(prior$distribution, "point")){
      locations <- prior$parameters$location
      probability <- 1
    }else{
      discrete <- .prior_simple_truncated_discrete(prior)
      locations <- discrete$support
      probability <- discrete$prob
    }
    if(identical(source_transform, "log")){
      if(any(locations <= 0)){
        return(.prior_density_ordinate_result(
          value       = value,
          behavior    = "undefined",
          log_density = NA_real_,
          exact       = TRUE,
          method      = "named_transform",
          reason      = "The log source transformation is undefined for a prior atom.",
          provenance  = provenance
        ))
      }
      locations <- log(locations)
    }else if(!is.null(source_transform)){
      return(.prior_density_ordinate_unknown_prior(prior, value))
    }
    return(.prior_density_ordinate_atom_result(
      value       = value,
      locations   = offset + scale * locations,
      probability = probability,
      method       = "scalar_affine",
      provenance   = provenance
    ))
  }

  classifier <- if(is.null(source_transform)){
    if(is.prior.simple(prior)){
      function(s) .prior_density_ordinate_primitive(prior, s)
    }else{
      function(s) .prior_density_ordinate_unknown_prior(prior, s)
    }
  }else if(identical(source_transform, "log")){
    function(s) .prior_density_ordinate_log_source(prior, s)
  }
  if(is.null(classifier)){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "unknown",
      log_density = NA_real_,
      exact       = FALSE,
      method      = "unsupported_provenance",
      reason      = "The source transformation is not supported structurally.",
      provenance  = provenance
    ))
  }

  # the ordinate at the images offset + scale * bound of the bounds of the
  # source's support and next to them as for the named transformations
  # (.prior_density_ordinate_through_ends(): the one-sided limit inside at an
  # exact image and at the double nearest to a rounded one), and elsewhere at
  # the inverse affine value, exact only where the density varies by at most
  # 1e-4 over the interval of the exact inverse
  ends <- .prior_density_ordinate_prior_end_images(prior, offset, scale, source_transform)
  arguments <- list(a = offset, b = scale)
  .prior_density_ordinate_through_ends(
    value, .prior_density_ordinate_end_match(ends, "lin", arguments, value),
    inverse = function(){
      # the inverse affine value, unless it is the offset's exact image 0, must
      # be representable at full precision: a subnormal one is rounded (a
      # gamma(2, 4) term with weight 3 was off by 4.9e-4 in log at 1e-320), and
      # one that underflows to 0 would be classified at the source's bound (a
      # structural zero for weight 1e30 at 1e-300) or overflows
      if(!.prior_density_affine_full_precision(value, offset, scale)){
        return(.prior_density_ordinate_imprecise(
          value, "The inverse affine value", "unsupported_provenance", provenance,
          behavior = "unknown"
        ))
      }
      (value - offset) / scale
    },
    classifier = classifier,
    wrap = function(source, s){
      .prior_density_ordinate_wrap(source = source, value = value, log_jacobian = log(abs(scale)),
                                   method = "scalar_affine", provenance = provenance)
    },
    bound = function(lo, hi, at = NULL) .prior_density_scalar_interval_bound(prior, 0, 1, source_transform, lo, hi),
    transformation = "lin", arguments = arguments, method = "scalar_affine", provenance = provenance,
    support = ends$source
  )
}

.prior_density_ordinate_log_source <- function(prior, value){

  provenance <- list(
    kind           = "named_transform",
    transformation = "log",
    arguments      = list(),
    source         = .prior_density_ordinate_prior_provenance(prior)
  )
  if(!is.prior.simple(prior) || is.prior.discrete(prior) ||
     is.prior.point(prior)){
    return(.prior_density_ordinate_unknown_prior(prior, value))
  }
  lower <- prior$truncation$lower
  upper <- prior$truncation$upper
  if(!is.numeric(lower) || length(lower) != 1L || is.na(lower) ||
     !is.numeric(upper) || length(upper) != 1L || is.na(upper)){
    return(.prior_density_ordinate_unknown_prior(prior, value))
  }
  if(lower < 0){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "undefined",
      log_density = NA_real_,
      exact       = TRUE,
      method      = "named_transform",
      reason      = "The log source transformation is not defined on the prior support.",
      provenance  = provenance
    ))
  }
  if((lower > 0 && value < log(lower)) ||
     (is.finite(upper) && value > log(upper))){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "zero",
      log_density = -Inf,
      exact       = TRUE,
      method      = "named_transform",
      reason      = "The requested value is outside the transformed prior support.",
      provenance  = provenance
    ))
  }

  # e^z must be representable at full precision: below about z = -708.4 it
  # is subnormal (rounded; off by 2.6e-3 in log at -740 for a gamma(2, 4)
  # term) or 0, which the primitive would classify at the bound (a structural
  # zero or infinity instead of a regular density), and above about 709.8 it
  # overflows, so that the density f_X(e^z) e^z is not evaluated at all.
  # A value at the log of a positive bound is that bound: exp(log(upper)) can
  # round just above upper, outside the prior support. The log 0 of the bound
  # 1 is exact; the log of another bound is rounded, and the affine ordinate
  # asks for it only where it stands for the end (the double certified as the
  # nearest to the image, .prior_density_ordinate_end_match()). It then has
  # the limit at the bound where that limit is regular and the density varies
  # by at most the tolerance of exact ordinates between the bound and e^z
  # (the one-sided-limit convention, .prior_density_ordinate_through_ends());
  # with a zero or infinite limit its side is open and it is refused. Its
  # neighbours are ordinary values.
  original_value <- exp(value)
  bounds <- c(lower, upper)
  bounds <- bounds[is.finite(bounds) & bounds > 0]
  at_bound <- value == log(bounds)
  if(any(at_bound)){
    original_value <- bounds[at_bound][1L]
    if(original_value != 1){
      source <- .prior_density_ordinate_primitive(prior, original_value)
      behavior <- .prior_density_ordinate_continuous_behavior(source)
      if(!isTRUE(source$exact) || !identical(behavior, "regular") || !is.finite(source$log_density)){
        provenance$source <- source$provenance
        return(.prior_density_ordinate_side_refusal(value, "named_transform", provenance))
      }
      exponential <- exp(value)
      variation <- .prior_density_inverse_variation(
        function(lo, hi, at = NULL) .prior_density_prior_interval_bound(prior, lo, hi), source, original_value,
        abs(exponential - original_value) + 2 * .Machine$double.eps * exponential,
        support = c(lower, upper), established = TRUE
      )
      if(variation > .prior_linear_density_refinement_tolerance()$relative){
        provenance$source <- source$provenance
        return(.prior_density_inverse_refusal(value, "named_transform", provenance, variation))
      }
    }
  }
  if(!.prior_density_full_precision(original_value)){
    return(.prior_density_ordinate_imprecise(
      value, "The exponential of the requested value", "named_transform", provenance
    ))
  }
  source <- .prior_density_ordinate_primitive(prior, original_value)
  # e^z is rounded (unless z = 0 or the value is the log of a bound): the
  # exact value lies within 2 units in the last place of it (exp() is
  # taken as within one, with a factor 2 of margin), and the density is
  # exact only where its bound over that interval shows it right to the
  # tolerance (.prior_density_inverse_variation()); a rounded value at a
  # pole or an end of the support is refused (a Beta(2, 0.2) leaf truncated
  # to [0.25, 1] at z = -2^-55, where e^z rounds to the pole 1, gave an exact
  # infinite density instead of 4.26e12, and at z = -3 2^-55 one 20.6% low)
  if(!any(at_bound) && value != 0){
    behavior <- .prior_density_ordinate_continuous_behavior(source)
    if(isTRUE(source$exact) && behavior %in% c("regular", "zero", "infinite") &&
       !(identical(behavior, "regular") && !is.finite(source$log_density))){
      variation <- .prior_density_inverse_variation(
        function(lo, hi, at = NULL) .prior_density_prior_interval_bound(prior, lo, hi),
        source, original_value, 2 * .Machine$double.eps * original_value
      )
      if(variation > .prior_linear_density_refinement_tolerance()$relative){
        provenance$source <- source$provenance
        return(.prior_density_inverse_refusal(value, "named_transform", provenance, variation))
      }
    }
  }
  .prior_density_ordinate_wrap(
    source       = source,
    value        = value,
    log_jacobian = -value,
    method       = "named_transform",
    provenance   = provenance
  )
}

.prior_density_ordinate_point_group_location <- function(group, source_transforms){

  prior <- group$prior
  if(is.prior.none(prior)){
    return(0)
  }
  if(!is.prior.point(prior)){
    return(NULL)
  }
  location <- prior$parameters$location
  if(!is.numeric(location) || length(location) != 1L){
    # an expression location is evaluated only by JAGS: an unsupported term
    return(NA_real_)
  }
  transforms <- source_transforms[names(group$weights)]
  transformed <- rep(location, length(group$weights))
  use_log <- !is.na(transforms) & transforms == "log"
  unsupported <- !is.na(transforms) & transforms != "log"
  if(any(unsupported) || (any(use_log) && location <= 0)){
    return(NA_real_)
  }
  # only log-transformed terms take the log (a negative location of an
  # untransformed point term would otherwise warn about a discarded NaN)
  if(any(use_log)){
    transformed[use_log] <- log(location)
  }
  contributions <- group$weights * transformed
  # a finite nonzero weight and location whose product leaves the double range
  # (1e-200 * 1e-200) is not an atom at zero: an unsupported term
  lost <- is.finite(group$weights) & group$weights != 0 &
    is.finite(transformed) & transformed != 0 &
    (contributions == 0 | !is.finite(contributions))
  if(any(lost)){
    return(NA_real_)
  }
  sum(contributions)
}

.prior_density_ordinate_stable_norm <- function(x){

  maximum <- max(abs(x))
  if(maximum == 0){
    return(0)
  }
  maximum * sqrt(sum((x / maximum)^2))
}

.prior_density_ordinate_linear_normal <- function(prior_list, weights,
                                                  source_transforms, value){

  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, weights),
    error = function(e) NULL
  )
  if(is.null(groups)){
    return(NULL)
  }

  mean_terms <- numeric()
  scale_terms <- numeric()
  terms <- list()
  for(group in groups){
    prior <- group$prior
    transforms <- source_transforms[names(group$weights)]
    transforms[is.na(transforms)] <- "none"

    point_location <- .prior_density_ordinate_point_group_location(
      group,
      source_transforms
    )
    if(length(point_location) == 1L){
      if(is.na(point_location)){
        return(NULL)
      }
      mean_terms <- c(mean_terms, point_location)
      terms[[length(terms) + 1L]] <- list(
        parameter = group$parameter,
        family    = if(is.prior.none(prior)) "none" else prior$distribution,
        weights   = .prior_density_ordinate_compact(group$weights),
        source_transform = .prior_density_ordinate_compact(transforms)
      )
      next
    }

    if(is.prior.mixture(prior) || is.prior.spike_and_slab(prior) ||
       is.prior.ordered(prior)){
      return(NULL)
    }
    full_support <- is.list(prior$truncation) &&
      identical(prior$truncation$lower, -Inf) &&
      identical(prior$truncation$upper, Inf)
    lognormal_support <- is.list(prior$truncation) &&
      identical(prior$truncation$lower, 0) &&
      identical(prior$truncation$upper, Inf)

    if(is.prior.vector(prior) && identical(prior$distribution, "mnormal") &&
       all(transforms == "none") && full_support){
      location <- prior$parameters$mean
      scale <- prior$parameters$sd
      family <- "mnormal"
    }else if(is.prior.simple(prior) && identical(prior$distribution, "normal") &&
             all(transforms == "none") && full_support){
      location <- prior$parameters$mean
      scale <- prior$parameters$sd
      family <- "normal"
    }else if(is.prior.simple(prior) && identical(prior$distribution, "lognormal") &&
             all(transforms == "log") && lognormal_support){
      location <- prior$parameters$meanlog
      scale <- prior$parameters$sdlog
      family <- "lognormal"
    }else{
      return(NULL)
    }

    mean_terms <- c(mean_terms, sum(group$weights) * location)
    scale_terms <- c(scale_terms, abs(group$weights) * scale)
    terms[[length(terms) + 1L]] <- list(
      parameter = group$parameter,
      family    = family,
      weights   = .prior_density_ordinate_compact(group$weights),
      source_transform = .prior_density_ordinate_compact(transforms)
    )
  }

  if(length(scale_terms) == 0L){
    return(NULL)
  }
  location <- sum(mean_terms)
  scale <- .prior_density_ordinate_stable_norm(scale_terms)
  provenance <- list(
    kind    = "linear_normal",
    mean    = location,
    sd      = scale,
    weights = .prior_density_ordinate_compact(weights),
    terms   = terms,
    support = c(lower = -Inf, upper = Inf)
  )
  if(!is.finite(location) || !is.finite(scale) || scale <= 0){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "unknown",
      log_density = NA_real_,
      exact       = FALSE,
      method      = "unsupported_provenance",
      reason      = "The analytic normal parameters are not representable.",
      provenance  = provenance
    ))
  }
  log_density <- stats::dnorm(
    value,
    mean = location,
    sd = scale,
    log = TRUE
  )

  .prior_density_ordinate_result(
    value       = value,
    behavior    = "regular",
    log_density = log_density,
    exact       = TRUE,
    method      = "linear_normal",
    reason      = if(identical(log_density, -Inf)){
      paste0(
        "The continuous prior density is structurally regular, but its ",
        "log-density underflows in ordinary floating-point arithmetic."
      )
    }else{
      NULL
    },
    provenance  = provenance
  )
}

.prior_density_ordinate_deterministic_offset <- function(prior_list, weights,
                                                         source_transforms){

  weights <- weights[weights != 0]
  if(length(weights) == 0L){
    return(0)
  }
  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, weights),
    error = function(e) NULL
  )
  if(is.null(groups)){
    return(NULL)
  }
  locations <- vapply(groups, function(group){
    location <- .prior_density_ordinate_point_group_location(
      group,
      source_transforms
    )
    if(length(location) != 1L || is.na(location)) NA_real_ else location
  }, numeric(1))
  if(anyNA(locations)){
    return(NULL)
  }
  sum(locations)
}

# Conditional-normal specification of a Gaussian convolution (Gaussian terms
# plus one other continuous scalar term); NULL for other combinations.
.prior_density_ordinate_gaussian_convolution_spec <- function(prior_list, weights,
                                                              source_transforms){

  groups <- tryCatch(
    .prior_linear_weight_groups(prior_list, weights),
    error = function(e) NULL
  )
  if(is.null(groups) || length(groups) < 2L){
    return(NULL)
  }
  if(is.null(source_transforms)){
    source_transforms <- stats::setNames(rep(NA_character_, length(weights)), names(weights))
  }
  gaussian <- vapply(groups, function(group){
    point <- .prior_density_ordinate_point_group_location(group, source_transforms)
    if(length(point) == 1L){
      return(!is.na(point))
    }
    normal <- .prior_density_ordinate_linear_normal(
      stats::setNames(list(group$prior), group$parameter),
      group$weights, source_transforms, 0
    )
    !is.null(normal) && isTRUE(normal$exact) &&
      identical(normal$method, "linear_normal")
  }, logical(1))
  if(sum(!gaussian) != 1L){
    return(NULL)
  }

  other <- groups[[which(!gaussian)]]
  prior <- other$prior
  if(length(other$weights) != 1L || !is.finite(other$weights) ||
     !is.na(source_transforms[names(other$weights)]) ||
     !is.prior.simple(prior) || is.prior.point(prior) ||
     is.prior.discrete(prior) || is.prior.mixture(prior) ||
     is.prior.spike_and_slab(prior) || is.prior.vector(prior) ||
     is.prior.ordered(prior) || .is_prior_expression(prior) ||
     !is.null(attr(prior, "multiply_by", exact = TRUE))){
    return(NULL)
  }
  bounds <- unlist(prior$truncation[c("lower", "upper")], use.names = FALSE)
  if(!is.numeric(bounds) || length(bounds) != 2L || anyNA(bounds) ||
     bounds[1L] >= bounds[2L]){
    return(NULL)
  }

  gaussian_weights <- do.call(c, unname(lapply(groups[gaussian], `[[`, "weights")))
  normal <- .prior_density_ordinate_linear_normal(
    prior_list, gaussian_weights, source_transforms, 0
  )
  if(is.null(normal) || !isTRUE(normal$exact) ||
     !identical(normal$method, "linear_normal") ||
     !is.finite(normal$provenance$sd) || normal$provenance$sd <= 0){
    return(NULL)
  }

  # A learned ridge coefficient is Normal conditional on its global scale.
  # Integrate over that scale directly, keeping the independent Gaussian
  # contribution in the conditional variance.
  if(is.prior.regularized_term(prior) && identical(prior$regularization$family, "ridge")){
    spec <- prior$regularization
    return(list(
      additive_mean = normal$provenance$mean, additive_sd = normal$provenance$sd,
      product_mean = 0, product_sd = abs(.prior_linear_fold_scale(other$weights[[1L]], spec$multiplier)),
      multiplier = spec$scale, bounds = unlist(spec$scale$truncation[c("lower", "upper")], use.names = FALSE),
      sources = list(additive = names(groups)[gaussian], multiplied = other$parameter, multiplier = spec$global_name)
    ))
  }
  list(
    additive_mean = normal$provenance$mean,
    additive_sd   = normal$provenance$sd,
    product_mean  = unname(other$weights[[1L]]),
    product_sd    = 0,
    multiplier    = prior,
    bounds        = bounds,
    sources       = list(
      additive   = names(groups)[gaussian],
      multiplied = character(),
      multiplier = other$parameter
    )
  )
}

# Classification of the linear combination sum_j weights[j] * term_j at
# 'value' through its structural route (R/prior-density-route.R).
.prior_density_ordinate_linear_base <- function(prior_list, weights,
                                                source_transforms, value,
                                                n_grid = .prior_linear_density_default_grid()){

  .prior_density_route_ordinate(
    .prior_density_route_linear(prior_list, weights, source_transforms, n_grid),
    value
  )
}

.prior_density_ordinate_transform_arguments <- function(transformation,
                                                        arguments){

  if(is.null(arguments)){
    arguments <- list()
  }
  if(!is.list(arguments)){
    return(NULL)
  }
  allowed <- if(transformation %in% c("lin", "exp_lin")) c("a", "b") else character()
  argument_names <- names(arguments)
  if((length(arguments) > 0L &&
      (is.null(argument_names) || anyNA(argument_names) ||
       any(!nzchar(argument_names)) || anyDuplicated(argument_names))) ||
     any(!argument_names %in% allowed)){
    return(NULL)
  }
  if(any(vapply(arguments, function(argument){
    !is.numeric(argument) || length(argument) != 1L ||
      is.na(argument) || !is.finite(argument)
  }, logical(1)))){
    return(NULL)
  }
  if(transformation %in% c("lin", "exp_lin")){
    if(is.null(arguments$a)) arguments$a <- 0
    if(is.null(arguments$b)) arguments$b <- 1
    arguments <- arguments[c("a", "b")]
  }
  arguments
}

# A source-less scalar affine route can declare a constant atom.
.prior_density_ordinate_provenance_constant <- function(provenance){

  if(is.list(provenance) && identical(provenance$kind, "scalar_affine") &&
     is.numeric(provenance$offset) && length(provenance$offset) == 1L &&
     is.finite(provenance$offset) && is.numeric(provenance$scale) &&
     length(provenance$scale) == 1L && isTRUE(provenance$scale == 0)){
    return(unname(provenance$offset))
  }
  NULL
}

# Structural limits may be infinite; images of finite values must retain their
# mathematical domain rather than round to an exponential or tanh boundary.
.prior_density_ordinate_provenance_image <- function(values, transformation, arguments){

  mapped <- switch(transformation,
    "lin" = arguments$a + arguments$b * values,
    "exp" = exp(values),
    "exp_lin" = exp(arguments$a + arguments$b * log(values)),
    "tanh" = tanh(values),
    NULL
  )
  if(is.null(mapped) || anyNA(mapped)) return(NULL)
  if(any(.density.prior_transformation_image_bad(values, mapped, transformation, arguments))) return(NULL)
  mapped
}

# The components of a recorded finite mixture that can have mass: those
# without a recorded weight and those with a finite positive weight.
.prior_density_ordinate_positive_components <- function(provenance){

  provenance$components[vapply(
    provenance$components,
    function(component){
      is.null(component$weight) ||
        (is.numeric(component$weight) && length(component$weight) == 1L &&
           is.finite(component$weight) && component$weight > 0)
    },
    logical(1)
  )]
}

.prior_density_ordinate_provenance_support <- function(provenance){

  if(!is.list(provenance)){
    return(NULL)
  }
  kind <- provenance$kind
  constant <- .prior_density_ordinate_provenance_constant(provenance)
  if(!is.null(constant)) return(c(lower = constant, upper = constant))
  if(identical(kind, "regularized_combination_unavailable") && isTRUE(provenance$atom_free)){
    return(c(lower = -Inf, upper = Inf))
  }
  if(identical(kind, "primitive") || identical(kind, "regularized_coefficient")){
    truncation <- provenance$truncation
    if(is.list(truncation)){
      lower <- truncation$lower
      upper <- truncation$upper
    }else{
      lower <- truncation[["lower"]]
      upper <- truncation[["upper"]]
    }
    if(is.numeric(lower) && length(lower) == 1L && !is.na(lower) &&
       is.numeric(upper) && length(upper) == 1L && !is.na(upper)){
      return(c(lower = lower, upper = upper))
    }
  }
  if(identical(kind, "linear_normal")){
    return(c(lower = -Inf, upper = Inf))
  }
  if(identical(kind, "scale_mixture") && is.numeric(provenance$support) &&
     length(provenance$support) == 2L && !anyNA(provenance$support)){
    # the support hull of the scale-product route
    return(c(lower = provenance$support[[1L]], upper = provenance$support[[2L]]))
  }
  if(identical(kind, "scalar_affine") && is.list(provenance$source)){
    support <- .prior_density_ordinate_provenance_support(provenance$source)
    if(is.null(support)){
      return(NULL)
    }
    if(identical(provenance$source_transform, "log")){
      if(support[1L] < 0){
        return(NULL)
      }
      support <- c(
        if(support[1L] == 0) -Inf else log(support[1L]),
        if(is.infinite(support[2L])) Inf else log(support[2L])
      )
    }
    mapped <- .prior_density_ordinate_provenance_image(
      support, "lin", list(a = provenance$offset, b = provenance$scale)
    )
    if(is.null(mapped)) return(NULL)
    return(range(mapped))
  }
  if(identical(kind, "convolution")){
    weights <- provenance$weights
    terms <- provenance$terms
    if(!is.numeric(provenance$offset) || length(provenance$offset) != 1L ||
       !is.finite(provenance$offset) || !is.numeric(weights) ||
       any(!is.finite(weights)) || !is.list(terms) || length(terms) != length(weights)){
      return(NULL)
    }
    bounds <- rep(provenance$offset, 2L)
    for(i in which(weights != 0)){
      support <- .prior_density_ordinate_provenance_support(terms[[i]])
      if(is.null(support)) return(NULL)
      mapped <- .prior_density_ordinate_provenance_image(support, "lin", list(a = 0, b = weights[i]))
      if(is.null(mapped)) return(NULL)
      previous_bounds <- bounds
      term_bounds <- range(mapped)
      bounds <- previous_bounds + term_bounds
      if(anyNA(bounds) || any(is.finite(previous_bounds) & is.finite(term_bounds) &
                             !is.finite(bounds))) return(NULL)
    }
    return(c(lower = bounds[1L], upper = bounds[2L]))
  }
  if(identical(kind, "named_transform")){
    transformation <- provenance$transformation
    if(!is.character(transformation) || length(transformation) != 1L ||
       !transformation %in% c("lin", "exp", "exp_lin", "tanh")) return(NULL)
    arguments <- .prior_density_ordinate_transform_arguments(transformation, provenance$arguments)
    if(is.null(arguments)) return(NULL)
    if(transformation %in% c("lin", "exp_lin") && arguments$b == 0){
      location <- if(transformation == "lin") arguments$a else exp(arguments$a)
      if(!is.finite(location) || transformation == "exp_lin" && location == 0) return(NULL)
      return(c(lower = location, upper = location))
    }
    support <- .prior_density_ordinate_provenance_support(provenance$source)
    if(is.null(support) || transformation == "exp_lin" && support[1L] < 0) return(NULL)
    mapped <- .prior_density_ordinate_provenance_image(support, transformation, arguments)
    if(is.null(mapped)) return(NULL)
    return(c(lower = min(mapped), upper = max(mapped)))
  }
  if(identical(kind, "finite_mixture") && length(provenance$components) > 0L){
    components <- .prior_density_ordinate_positive_components(provenance)
    if(length(components) == 0L){
      return(NULL)
    }
    supports <- lapply(components, function(component){
      .prior_density_ordinate_provenance_support(component$provenance)
    })
    if(any(vapply(supports, is.null, logical(1)))){
      return(NULL)
    }
    return(c(
      lower = min(vapply(supports, `[[`, numeric(1), 1L)),
      upper = max(vapply(supports, `[[`, numeric(1), 2L))
    ))
  }
  NULL
}

.prior_density_ordinate_provenance_all_family <- function(provenance, family){

  if(!is.list(provenance)){
    return(FALSE)
  }
  if(identical(provenance$kind, "primitive")){
    return(identical(provenance$family, family))
  }
  if(identical(provenance$kind, "finite_mixture")){
    components <- .prior_density_ordinate_positive_components(provenance)
    return(length(components) > 0L && all(vapply(
      components,
      function(component){
        .prior_density_ordinate_provenance_all_family(
          component$provenance,
          family
        )
      },
      logical(1)
    )))
  }
  FALSE
}

.prior_density_ordinate_provenance_atoms <- function(provenance){

  if(!is.list(provenance)){
    return(NULL)
  }
  kind <- provenance$kind
  constant <- .prior_density_ordinate_provenance_constant(provenance)
  if(!is.null(constant)) return(constant)
  # Conditional on its positive scales every active shrinkage coefficient is
  # continuous, including a horseshoe whose marginal density diverges at zero.
  if(identical(kind, "regularized_coefficient")) return(numeric())
  if(identical(kind, "regularized_combination_unavailable") && isTRUE(provenance$atom_free)) return(numeric())
  if(identical(kind, "linear_normal") ||
     (identical(kind, "scale_mixture") && !is.null(provenance$support))){
    # a scale-product route multiplies two continuous terms
    return(numeric())
  }
  if(identical(kind, "primitive")){
    family <- provenance$family
    if(identical(family, "none")){
      return(0)
    }
    if(identical(family, "point")){
      location <- provenance$parameters$location
      if(is.numeric(location) && length(location) == 1L &&
         is.finite(location)){
        return(unname(location))
      }
      return(NULL)
    }
    if(identical(family, "bernoulli")){
      probability <- provenance$parameters$probability
      if(!is.numeric(probability) || length(probability) != 1L ||
         !is.finite(probability) || probability < 0 || probability > 1){
        return(NULL)
      }
      locations <- c(0, 1)[c(1 - probability, probability) > 0]
      support <- .prior_density_ordinate_provenance_support(provenance)
      if(is.null(support)){
        return(NULL)
      }
      return(locations[locations >= support[1L] & locations <= support[2L]])
    }
    return(numeric())
  }
  if(identical(kind, "finite_mixture")){
    components <- .prior_density_ordinate_positive_components(provenance)
    atoms <- lapply(components, function(component){
      .prior_density_ordinate_provenance_atoms(component$provenance)
    })
    if(any(vapply(atoms, is.null, logical(1)))){
      return(NULL)
    }
    return(unlist(atoms, use.names = FALSE))
  }
  if(identical(kind, "scalar_affine") && is.list(provenance$source)){
    atoms <- .prior_density_ordinate_provenance_atoms(provenance$source)
    if(is.null(atoms)){
      return(NULL)
    }
    if(identical(provenance$source_transform, "log")){
      if(any(atoms <= 0)){
        return(NA_real_)
      }
      atoms <- log(atoms)
    }else if(!is.null(provenance$source_transform)){
      return(NULL)
    }
    return(.prior_density_ordinate_provenance_image(
      atoms, "lin", list(a = provenance$offset, b = provenance$scale)
    ))
  }
  if(identical(kind, "convolution")){
    weights <- provenance$weights
    terms <- provenance$terms
    if(!is.numeric(provenance$offset) || length(provenance$offset) != 1L ||
       !is.finite(provenance$offset) || !is.numeric(weights) ||
       any(!is.finite(weights)) || !is.list(terms) || length(terms) != length(weights)) return(NULL)
    active <- which(weights != 0)
    if(length(active) == 0L) return(unname(provenance$offset))
    atoms <- lapply(terms[active], .prior_density_ordinate_provenance_atoms)
    if(any(vapply(atoms, function(x) !is.null(x) && length(x) == 0L, logical(1)))) return(numeric())
    return(NULL)
  }
  if(identical(kind, "named_transform")){
    transformation <- provenance$transformation
    if(!is.character(transformation) || length(transformation) != 1L ||
       !transformation %in% c("lin", "exp", "exp_lin", "tanh")) return(NULL)
    arguments <- .prior_density_ordinate_transform_arguments(transformation, provenance$arguments)
    if(is.null(arguments)) return(NULL)
    if(transformation %in% c("lin", "exp_lin") && arguments$b == 0){
      location <- if(transformation == "lin") arguments$a else exp(arguments$a)
      if(!is.finite(location) || transformation == "exp_lin" && location == 0) return(NULL)
      return(unname(location))
    }
    atoms <- .prior_density_ordinate_provenance_atoms(provenance$source)
    if(is.null(atoms)) return(NULL)
    if(transformation == "exp_lin" && any(atoms < 0 | atoms == 0 & arguments$b < 0)) return(NULL)
    mapped <- .prior_density_ordinate_provenance_image(atoms, transformation, arguments)
    if(is.null(mapped) || any(!is.finite(mapped))) return(NULL)
    return(unname(mapped))
  }
  NULL
}

# Whether a provenance has a continuous component: a law that is not purely
# atomic. A point, a spike and a Bernoulli primitive and a constant map are
# atomic; a mixture is continuous when a component with positive weight is, a
# transformation or an affine map when its source is, a convolution when a
# term with a nonzero weight is. Other kinds (a normal-linear route, a product
# of continuous scales) and a provenance of unknown kind are continuous.
.prior_density_ordinate_provenance_continuous <- function(provenance){

  if(!is.list(provenance)){
    return(TRUE)
  }
  if(!is.null(.prior_density_ordinate_provenance_constant(provenance))){
    return(FALSE)
  }
  kind <- provenance$kind
  if(identical(kind, "primitive")){
    return(!provenance$family %in% c("none", "point", "bernoulli"))
  }
  if(identical(kind, "finite_mixture")){
    components <- .prior_density_ordinate_positive_components(provenance)
    return(any(vapply(
      components,
      function(component) .prior_density_ordinate_provenance_continuous(component$provenance),
      logical(1)
    )))
  }
  if(identical(kind, "scalar_affine") && is.list(provenance$source)){
    return(.prior_density_ordinate_provenance_continuous(provenance$source))
  }
  if(identical(kind, "convolution") && is.list(provenance$terms) &&
     is.numeric(provenance$weights) && length(provenance$terms) == length(provenance$weights)){
    active <- which(provenance$weights != 0)
    return(any(vapply(provenance$terms[active],
      .prior_density_ordinate_provenance_continuous, logical(1))))
  }
  if(identical(kind, "named_transform") && is.list(provenance$source)){
    transformation <- provenance$transformation
    arguments <- if(is.character(transformation) && length(transformation) == 1L &&
                    transformation %in% c("lin", "exp", "exp_lin", "tanh")){
      .prior_density_ordinate_transform_arguments(transformation, provenance$arguments)
    }
    if(!is.null(arguments) && transformation %in% c("lin", "exp_lin") && arguments$b == 0){
      return(FALSE)
    }
    return(.prior_density_ordinate_provenance_continuous(provenance$source))
  }

  TRUE
}

.prior_density_ordinate_tail_behavior <- function(provenance, direction,
                                                  transformation){

  support <- .prior_density_ordinate_provenance_support(provenance)
  if(!is.null(support)){
    bound <- if(direction < 0) support[1L] else support[2L]
    if(is.finite(bound)){
      return("zero")
    }
  }

  kind <- provenance$kind
  if(identical(kind, "linear_normal")){
    return("zero")
  }
  if(identical(kind, "scalar_affine") && is.list(provenance$source)){
    if(identical(provenance$source_transform, "log")){
      if(identical(transformation, "exp") && direction < 0){
        return(.prior_density_ordinate_exp_lin_boundary(
          provenance$source,
          provenance$scale
        ))
      }
      if(identical(transformation, "tanh") &&
         .prior_density_ordinate_provenance_all_family(
           provenance$source,
           "lognormal"
         )){
        return("zero")
      }
      return("unknown")
    }
    source_direction <- direction * sign(provenance$scale)
    return(.prior_density_ordinate_tail_behavior(
      provenance$source,
      source_direction,
      transformation
    ))
  }
  if(identical(kind, "finite_mixture")){
    components <- .prior_density_ordinate_positive_components(provenance)
    if(length(components) == 0L) return("unknown")
    behavior <- vapply(components, function(component){
      .prior_density_ordinate_tail_behavior(
        component$provenance,
        direction,
        transformation
      )
    }, character(1))
    if(any(behavior == "infinite")) return("infinite")
    if(any(behavior == "unknown")) return("unknown")
    if(any(behavior == "regular")) return("regular")
    return("zero")
  }
  if(identical(kind, "primitive")){
    family <- provenance$family
    if(family %in% c("normal", "moment")) return("zero")
    if(family %in% c("t", "invmoment")) return("infinite")
    if(identical(transformation, "tanh") &&
       identical(family, "lognormal") && direction > 0) return("infinite")
  }
  "unknown"
}

# Log density at 0 of exp(a) X^b (b > 0) where X's density behaves like
# C x^(b - 1) at its lower bound 0 (a "regular" exp_lin boundary): the limit
# of f_X(x) / (b exp(a) x^(b - 1)) is C / (b exp(a)). NA when C is not
# structurally known, and for b < 0 (the image of X's upper tail).
.prior_density_ordinate_exp_lin_zero_log_limit <- function(provenance, a, b){

  if(b <= 0){
    return(NA_real_)
  }
  .prior_density_ordinate_lower_log_coefficient(provenance, b) - log(b) - a
}

# Log of the coefficient C in f(x) ~ C x^(p - 1) as x -> 0+ for a source
# supported on [0, ...): closed forms for primitive beta (exponent alpha)
# and gamma (exponent shape) densities divided by their truncation mass, and
# the density at the bound for exponent-one families; a positive scaling s
# multiplies C by s^(-p), and finite mixtures sum the contributions of their
# components (-Inf, i.e. 0, for a component whose exponent exceeds p). NA
# when C is not structurally known.
.prior_density_ordinate_lower_log_coefficient <- function(provenance, p){

  if(!is.null(.prior_density_ordinate_provenance_constant(provenance))) return(-Inf)
  kind <- provenance$kind
  if(identical(kind, "primitive") && provenance$family %in% c("point", "none", "bernoulli")) return(-Inf)
  support <- .prior_density_ordinate_provenance_support(provenance)
  if(!is.null(support) && is.finite(support[1L]) && support[1L] > 0){
    # no mass near 0: the component contributes nothing at the boundary
    return(-Inf)
  }
  if(identical(kind, "finite_mixture")){
    terms <- vapply(provenance$components, function(component){
      weight <- component$weight
      if(!is.numeric(weight) || length(weight) != 1L || !is.finite(weight) ||
         weight <= 0){
        return(-Inf)
      }
      log(weight) + .prior_density_ordinate_lower_log_coefficient(
        component$provenance, p
      )
    }, numeric(1))
    if(length(terms) == 0L || anyNA(terms)){
      return(NA_real_)
    }
    top <- max(terms)
    if(top == -Inf){
      return(-Inf)
    }
    return(top + log(sum(exp(terms - top))))
  }
  if(identical(kind, "scale_mixture") && isTRUE(provenance$offset == 0) &&
     is.list(provenance$offset_power)){
    power <- provenance$offset_power
    if(power$exponent > p) return(-Inf)
    if(power$exponent < p || power$log_power > 0) return(NA_real_)
    return(power$log_coefficient)
  }
  if(identical(kind, "scalar_affine")){
    offset <- provenance$offset
    scale <- provenance$scale
    if(!is.list(provenance$source) || !is.null(provenance$source_transform) ||
       !is.numeric(offset) || length(offset) != 1L || !isTRUE(offset == 0) ||
       !is.numeric(scale) || length(scale) != 1L || !isTRUE(scale > 0)){
      return(NA_real_)
    }
    return(.prior_density_ordinate_lower_log_coefficient(provenance$source, p) -
             p * log(scale))
  }
  if(!identical(kind, "primitive") || !is.list(provenance$truncation) ||
     !isTRUE(provenance$truncation$lower == 0)){
    return(NA_real_)
  }
  family <- provenance$family
  parameters <- provenance$parameters
  exponent <- switch(
    family,
    "beta"    = parameters$alpha,
    "gamma"   = parameters$shape,
    "normal"  = 1,
    "laplace" = 1,
    "t"       = 1,
    "exp"     = 1,
    "uniform" = 1,
    NA_real_
  )
  if(!is.numeric(exponent) || length(exponent) != 1L || !is.finite(exponent)){
    return(NA_real_)
  }
  if(exponent > p){
    return(-Inf)
  }
  if(exponent < p){
    return(NA_real_)
  }
  if(family %in% c("beta", "gamma")){
    # the log truncation normalizer of the prior (the natural-scale mass
    # underflows for a narrow truncation interval); NA when it cannot be
    # resolved
    log_mass <- tryCatch(
      .prior_simple_log_C(prior(family, parameters, provenance$truncation)),
      BayesTools_numerical_unavailable = function(e) NA_real_
    )
    if(is.na(log_mass)){
      return(NA_real_)
    }
    if(identical(family, "beta")){
      return(-lbeta(parameters$alpha, parameters$beta) - log_mass)
    }
    return(parameters$shape * log(parameters$rate) - lgamma(parameters$shape) -
             log_mass)
  }
  bound <- tryCatch(
    .prior_density_ordinate_primitive(
      prior(family, parameters, provenance$truncation), 0
    ),
    error = function(e) NULL
  )
  if(is.null(bound) ||
     !identical(.prior_density_ordinate_continuous_behavior(bound), "regular")){
    return(NA_real_)
  }
  bound$log_density
}

.prior_density_ordinate_exp_lin_boundary <- function(provenance, b){

  if(!is.null(.prior_density_ordinate_provenance_constant(provenance))) return("zero")
  if(identical(provenance$kind, "primitive") &&
     provenance$family %in% c("point", "none", "bernoulli")) return("zero")
  support <- .prior_density_ordinate_provenance_support(provenance)
  if(!is.null(support)){
    relevant <- if(b > 0) support[1L] else support[2L]
    if(is.finite(relevant) && relevant > 0){
      return("zero")
    }
  }
  if(identical(provenance$kind, "finite_mixture")){
    components <- .prior_density_ordinate_positive_components(provenance)
    if(length(components) == 0L) return("unknown")
    behavior <- vapply(components, function(component){
      .prior_density_ordinate_exp_lin_boundary(component$provenance, b)
    }, character(1))
    if(any(behavior == "infinite")) return("infinite")
    if(any(behavior == "unknown")) return("unknown")
    if(any(behavior == "regular")) return("regular")
    return("zero")
  }
  if(identical(provenance$kind, "scalar_affine") &&
     is.list(provenance$source) &&
     is.null(provenance$source_transform) &&
     is.numeric(provenance$offset) && length(provenance$offset) == 1L &&
     is.finite(provenance$offset) && provenance$offset == 0 &&
     is.numeric(provenance$scale) && length(provenance$scale) == 1L &&
     is.finite(provenance$scale) && provenance$scale > 0){
    return(.prior_density_ordinate_exp_lin_boundary(provenance$source, b))
  }
  if(identical(provenance$kind, "scale_mixture") && b > 0 &&
     isTRUE(provenance$offset == 0) && !is.null(support) &&
     isTRUE(support[[1L]] == 0) && is.list(provenance$offset_power)){
    # a scale product with a recorded power C x^(r - 1) log(1 / x)^(j - 1) at
    # its offset 0 (the product of two Beta shares,
    # .prior_beta_product_scale_zero()): x^b has the power r / b - 1
    power <- provenance$offset_power
    exponent <- power$exponent / b - 1
    if(exponent > 0) return("zero")
    if(exponent < 0 || power$log_power > 0) return("infinite")
    return(if(is.finite(power$log_coefficient)) "regular" else "unknown")
  }
  if(identical(provenance$kind, "scale_mixture") && b > 0 &&
     isTRUE(provenance$offset == 0) && !is.null(support) &&
     isTRUE(support[[1L]] == 0)){
    # a scale product at its offset 0, the lower bound of its support: a
    # finite positive limit is the exponent-one case x^0, and an infinite one
    # stays infinite under a power b >= 1
    offset_behavior <- provenance$offset_behavior
    if(identical(offset_behavior, "regular")){
      exponent <- 1 - b
      return(if(exponent > 0) "zero" else if(exponent < 0) "infinite" else "regular")
    }
    if(identical(offset_behavior, "infinite") && b >= 1){
      return("infinite")
    }
    return("unknown")
  }
  if(!identical(provenance$kind, "primitive")){
    return("unknown")
  }

  family <- provenance$family
  parameters <- provenance$parameters
  if(identical(family, "lognormal")){
    return("zero")
  }
  if(b < 0 && family %in% c("gamma", "exp")){
    return("zero")
  }
  if(b > 0 && identical(family, "invgamma")){
    return("zero")
  }
  exponent <- if(b > 0){
    if(family %in% c("normal", "laplace", "t")) 1 - b else
      if(identical(family, "gamma")) parameters$shape - b else
        if(identical(family, "exp")) 1 - b else
          if(identical(family, "beta")) parameters$alpha - b else
            if(identical(family, "uniform")) 1 - b else NA_real_
  }else{
    if(identical(family, "invgamma")){
      -(parameters$shape + b) / b
    }else{
      NA_real_
    }
  }
  if(is.na(exponent)) return("unknown")
  if(exponent > 0) "zero" else if(exponent < 0) "infinite" else "regular"
}

# ---- images of support ends ------------------------------------------------------

# A transformation takes the one-sided limit inside the support at the image
# of a support end of its source, and only there. Whether a double is that
# image is decided from certificates of the ends:
# - an end whose double is exact (a bound of a prior, or its exact image) and
#   whose image under the map is exact by error-free arithmetic
#   (.prior_density_ordinate_end_image()) is matched by equality only: a
#   neighbouring double is an ordinary value, on the side of the end that the
#   comparison with the exact image decides (Beta(2, 0.2) under sqrt and then
#   lin(-0.5): the neighbour 0.5 - 2^-53 of the exact image 0.5 of the pole at
#   1 has the inverse 1 - 2^-53 inside the support and the density
#   1.6e12, not the infinite limit);
# - the image of an end that is rounded stands for the end at the double
#   nearest to it where that double is certified (by an expansion of the
#   image, .prior_exact_affine_expansion(), or as nearest to both ends of an
#   enclosure of it: the computed double within its error, then the
#   double-double enclosure of the end's exact form, .prior_dd_transform())
#   and the limit is then regular and varies over the interval of the exact
#   inverse by at most the tolerance of exact ordinates; at an end with a
#   zero or infinite limit the side of that double is decided exactly where
#   an expansion or an enclosure of the image decides it. Doubles beyond the
#   enclosure lie on the side it decides, and a double whose side the
#   enclosures leave open is refused.

# Support ends of a transformation's source and their images in the value's
# units: 'source' (lower, upper) with 'source_exact' (whether each double is
# the end itself rather than a rounded image of it; infinite ends are exact)
# and 'source_error' (a bound d on the distance of the end from its double,
# with source +- d doubles where it is the enclosure of a logarithm: 0 where
# exact, NA where not known), and their 'image' with 'image_exact' and
# 'image_error' (.prior_density_ordinate_end_image()), aligned with the
# source ends. A positive end L under exp_lin with a = 0 and b = 1/2 or an
# integer is placed against a value by 'image_position' where L^b is no
# double: an exact end, or a rounded one whose exact form offset + scale x of
# a scalar source's bound x is known ('source_affine', list(bound, offset,
# scale, limit)), for an integer b with an offset only for |b| <= 4, with
# that limit as 'image_limit'. Where the source ends are offset + scale log(b) of the bounds b
# of a log source ('source_log', list(bound, offset, scale)) and the map is
# exp, the image is the power b^n (.prior_density_ordinate_log_power()):
# exact where that power is a double, and otherwise placed against a value by
# 'image_position' (a function of the value, .prior_exact_power_position()),
# with 'image_limit' the source's one-sided limit at that end (source_log's
# 'limit'), which the source ordinate at the rounded double does not give.
# 'source_form' holds lazy double-double enclosures of rounded source ends
# (.prior_dd_lazy()), 'source_limit' their one-sided limits (functions) and
# 'source_ambiguous' whether an end is a mixture's undecided hull; a rounded
# image gets the enclosure of its exact form ('image_form', through
# .prior_dd_transform()), the source's limit as 'image_limit' and
# 'image_ambiguous'.
.prior_density_ordinate_end_images <- function(source, source_exact, transformation, arguments,
                                               source_error = NULL, source_log = NULL, source_affine = NULL,
                                               source_form = NULL, source_limit = NULL, source_ambiguous = NULL){

  source_exact <- unname(as.logical(source_exact)) | !is.finite(source)
  # the exact forms of the ends may differ between the ends (the components
  # of a mixture that reach farthest on either side)
  per_end <- function(form){
    if(!is.null(form)){
      form$offset <- rep_len(form$offset, 2L)
      form$scale <- rep_len(form$scale, 2L)
    }
    form
  }
  source_affine <- per_end(source_affine)
  source_log <- per_end(source_log)
  if(is.null(source_error)){
    source_error <- rep(NA_real_, 2L)
  }
  source_error <- ifelse(source_exact, 0, unname(as.numeric(source_error)))
  images <- lapply(1:2, function(i){
    .prior_density_ordinate_end_image(source[i], source_exact[i], transformation, arguments, source_error[i])
  })
  position <- list(NULL, NULL)
  limit <- list(NULL, NULL)
  # exp_lin with a = 0 maps a positive end L to L^b: a value is placed
  # against sqrt(L) (b = 1/2) or the integer power L^b (at most 15 factors;
  # with an offset, |b| <= 4) by exact products where that image is no double
  # (.prior_exact_root_position(), .prior_exact_power_position(),
  # .prior_exact_affine_power_position()). L is the
  # end's double where it is exact, and otherwise offset + scale x of the
  # scalar source's bound x, whose one-sided limit the source ordinate at the
  # rounded double does not give
  if(identical(transformation, "exp_lin") && isTRUE(arguments$a == 0)){
    b <- arguments$b
    for(i in 1:2){
      end <- unname(as.numeric(source[i]))
      if(images[[i]]$exact || !is.finite(end) || end <= 0){
        next
      }
      if(source_exact[i]){
        offset <- 0
        factors <- end
      }else if(!is.null(source_affine) && is.finite(source_affine$bound[i])){
        offset <- source_affine$offset[i]
        factors <- c(source_affine$scale[i], source_affine$bound[i])
      }else{
        next
      }
      position[i] <- list(if(isTRUE(b == 1 / 2)){
        local({
          factors <- factors
          offset <- offset
          if(length(factors) == 1L){
            function(value) .prior_exact_root_position(factors, value)
          }else{
            function(value) .prior_exact_root_position(factors[2L], value, offset, factors[1L])
          }
        })
      }else if(is.finite(b) && b == round(b) && abs(b) >= 1 && offset == 0 &&
               length(factors) * abs(b) <= 15){
        local({
          factors <- abs(factors)
          b <- b
          function(value) .prior_exact_power_position(factors, b, value)
        })
      }else if(is.finite(b) && b == round(b) && abs(b) >= 1 && abs(b) <= 4 && length(factors) == 2L){
        local({
          factors <- factors
          offset <- offset
          b <- b
          function(value) .prior_exact_affine_power_position(offset, factors[1L], factors[2L], b, value)
        })
      })
      if(!source_exact[i] && !is.null(position[[i]])){
        limit[i] <- list(source_affine$limit[[i]])
      }
    }
  }
  for(i in 1:2){
    power <- if(!is.null(source_log)){
      .prior_density_ordinate_log_power(list(offset = source_log$offset[i], scale = source_log$scale[i]),
                                        transformation, arguments)
    }
    bound <- source_log$bound[i]
    if(is.null(power) || images[[i]]$exact || !is.finite(source[i]) || !is.finite(bound) || bound <= 0){
      next
    }
    limit[i] <- list(source_log$limit[[i]])
    exact <- .prior_exact_double(.prior_exact_power(.prior_exact_number(bound), power))
    if(identical(exact$status, "exact")){
      images[[i]] <- list(value = exact$value, exact = TRUE, error = 0)
    }else{
      position[[i]] <- local({
        bound <- bound
        power <- power
        function(value) .prior_exact_power_position(bound, power, value)
      })
    }
  }
  # the enclosure of a rounded image in double-double arithmetic
  # (.prior_dd_transform()): of the exact end, or of the source end's own
  # enclosure ('source_form'), evaluated only where a value's side needs it;
  # and the source's one-sided limit at a rounded end ('source_limit'), which
  # the source ordinate at the end's double does not give
  form <- list(NULL, NULL)
  for(i in 1:2){
    if(images[[i]]$exact || !is.finite(source[i])){
      next
    }
    end_form <- if(source_exact[i]){
      local({
        end <- source[i]
        function() .prior_dd_number(end)
      })
    }else if(is.list(source_form) && is.function(source_form[[i]])){
      source_form[[i]]
    }
    if(is.function(end_form)){
      form[[i]] <- local({
        end_form <- end_form
        .prior_dd_lazy(function() .prior_dd_transform(end_form(), transformation, arguments))
      })
    }
    if(!source_exact[i] && is.null(limit[[i]]) && is.list(source_limit) && is.function(source_limit[[i]])){
      limit[i] <- list(source_limit[[i]])
    }
  }
  list(
    source          = unname(as.numeric(source)),
    source_exact    = source_exact,
    source_error    = source_error,
    image           = vapply(images, `[[`, numeric(1), "value"),
    image_exact     = vapply(images, `[[`, logical(1), "exact"),
    image_error     = vapply(images, `[[`, numeric(1), "error"),
    image_position  = position,
    image_limit     = limit,
    image_form      = form,
    image_ambiguous = if(is.null(source_ambiguous)) c(FALSE, FALSE) else rep_len(as.logical(source_ambiguous), 2L)
  )
}

# The images of the support ends of a route's source
# (.prior_density_route_ends()) under a named transformation, with their
# exact forms, enclosures, limits and ambiguity
# (.prior_density_ordinate_end_images()).
.prior_density_ordinate_source_end_images <- function(source_ends, transformation, arguments){

  .prior_density_ordinate_end_images(
    source_ends$value, source_ends$exact, transformation, arguments, source_ends$error,
    source_log = source_ends$log, source_affine = source_ends$affine, source_form = source_ends$form,
    source_limit = source_ends$limit, source_ambiguous = source_ends$ambiguous
  )
}

# The integer power n of the exponential map of the ends offset + scale log(b)
# of a log source's bounds b ('source_log', .prior_density_route_ends()):
# exp(offset + scale log(b)) = b^n where the offset is zero and n = scale is
# an integer with 1 <= |n| <= 15 (the expansions of
# .prior_exact_power_position() hold at most 16 factors); NULL otherwise.
# Only 'exp' has this form: 'exp_lin' maps an end L to exp(a) L^b, which is
# no power of b.
.prior_density_ordinate_log_power <- function(source_log, transformation, arguments){

  if(is.null(source_log) || !identical(transformation, "exp") || !isTRUE(source_log$offset == 0)){
    return(NULL)
  }
  n <- source_log$scale
  if(!is.finite(n) || n != round(n) || n == 0 || abs(n) > 15){
    return(NULL)
  }
  n
}

# The image of the support end 'end' (a double, the end itself where
# 'exact', otherwise within 'error' of it) under a named transformation:
# 'value', whether it is the exact image ('exact'), decided by error-free
# arithmetic: 'lin' by an exact product and sum (.prior_exact_add(),
# .prior_exact_multiply()), 'exp' and 'tanh' only at 0 (exp(0) = 1,
# tanh(0) = 0), 'exp_lin' with a = 0 at 1 and as an exact power for b a
# multiple of 1/2 (.prior_exact_form_transform()); an infinite end has its
# limit as an exact image. Otherwise the computed image, which is rounded,
# with 'error' a bound on its distance from the image of the end: the
# propagated error of the end and the rounding of the map, each operation
# within eps relative and the library functions log(), exp() and tanh()
# within one and two units in the last place, with a factor 2 of margin (as
# .prior_density_inverse_halfwidth()), and 'underflow' for results below the
# normal range, where a rounding is absolute (2^-1075 for an operation, two
# subnormal units for a library function) and the relative terms vanish
# (2^-1074 log(2) rounds to 2^-1074 with error 0); NA where the end's error
# is not known.
.prior_density_ordinate_end_image <- function(end, exact, transformation, arguments, error = if(exact) 0 else NA_real_){

  eps <- .Machine$double.eps
  underflow <- .prior_density_underflow_error()
  computed <- suppressWarnings(.density.prior_transformation_x(end, transformation, arguments))
  if(!is.finite(end)){
    return(list(value = computed, exact = TRUE, error = 0))
  }
  rounded <- function(){
    if(is.na(computed) || !is.finite(computed) || is.na(error)){
      return(NA_real_)
    }
    y <- abs(computed)
    switch(
      transformation,
      "lin"     = abs(arguments$b) * error + eps * (abs(arguments$b * end) + y) + underflow,
      "exp"     = y * expm1(error) + 2 * eps * y + underflow,
      "tanh"    = error + 4 * eps * y + underflow,
      "exp_lin" = {
        if(end <= 0 || error >= end){
          NA_real_
        }else{
          log_end <- abs(log(end))
          shift <- abs(arguments$b) * (2 * eps * log_end - log1p(-error / end)) +
            2 * eps * (abs(arguments$b) * log_end + abs(arguments$a) + abs(log(y)))
          y * expm1(shift) + 2 * eps * y + underflow
        }
      },
      NA_real_
    )
  }
  if(!exact || is.na(computed)){
    return(list(value = computed, exact = FALSE, error = rounded()))
  }
  certified <- switch(
    transformation,
    "lin"     = .prior_exact_double(.prior_exact_add(
      .prior_exact_number(arguments$a),
      .prior_exact_multiply(.prior_exact_number(arguments$b), .prior_exact_number(end))
    )),
    "exp"     = if(end == 0) list(value = 1, status = "exact"),
    "tanh"    = if(end == 0) list(value = 0, status = "exact"),
    "exp_lin" = if(arguments$a == 0 && end == 1) list(value = 1, status = "exact") else
      if(arguments$a == 0 && end > 0){
        .prior_exact_form_value(.prior_exact_form_transform(.prior_exact_form(end), "exp_lin", arguments))
      },
    NULL
  )
  if(is.list(certified) && identical(certified$status, "exact")){
    return(list(value = certified$value, exact = TRUE, error = 0))
  }
  list(value = computed, exact = FALSE, error = rounded())
}

# The relation of the double 'value' to the images of the source's support
# ends 'ends' (.prior_density_ordinate_end_images()) under a named
# transformation (see above): NULL where it lies beyond the rounding band of
# each image on the inside, and otherwise list(relation, source, upper, side)
# for an end ('source' its double, 'upper' whether it is the upper end of
# the source's support) with the relation
#   "end"       the exact image of an exact end;
#   "nearest"   the double nearest to a rounded image, with its 'side'
#               ("inside" or "outside") where an expansion decides it;
#   "outside", "inside"  a double whose side is decided exactly;
#   "undecided" a double within the band of a rounded image whose side is
#               open;
# and 'error' the half-width of the enclosure of the end about 'source'
# (.prior_density_ordinate_end_images()), 'limit' the source's one-sided limit
# at the end where the ends carry it ('image_limit'). The value is related to
# both ends before membership is decided (.prior_density_ordinate_end_side()):
# it is outside where it lies beyond either end, undecided where its side
# against either end is open, and inside only where it is inside against
# both; a value at or nearest to one image is so only where the other end
# places it inside (Y = X - 1, X ~ U(1, 1 + 2^-52): the double 2^-52 + 2^-104
# lies inside the band of the exact image 0 of the lower end and one double
# beyond the exact image 2^-52 of the upper one, outside the support). An
# "inside" relation lists every end within whose band the value lies
# ('inside_ends', each a match), so that the inverse is compared with each.
.prior_density_ordinate_end_match <- function(ends, transformation, arguments, value){

  if(is.null(ends) || !is.finite(value)){
    return(NULL)
  }
  sides <- lapply(1:2, function(i) .prior_density_ordinate_end_side(ends, transformation, arguments, value, i))
  states <- vapply(sides, `[[`, character(1), "state")
  match <- function(i, relation, side = NA_character_){
    list(relation = relation, source = ends$source[i], upper = i == 2L, side = side,
         error = ends$source_error[i], limit = ends$image_limit[[i]], source_exact = ends$source_exact[i])
  }
  near <- vapply(sides, function(side) isTRUE(side$near), logical(1))
  if(!any(near | states %in% c("end", "nearest", "undecided"))){
    # beyond the band of both images: the source's own classification at the
    # inverse decides
    return(NULL)
  }
  # beyond either end the value is outside the support
  for(i in which(states == "outside")){
    return(match(i, "outside", "outside"))
  }
  for(i in which(states == "undecided")){
    return(match(i, "undecided"))
  }
  for(i in which(states == "end")){
    return(match(i, "end"))
  }
  nearest <- which(states == "nearest")
  if(length(nearest) == 2L){
    # the double nearest to both images (a support narrower than its rounding)
    # stands for neither end
    return(match(1L, "undecided"))
  }
  if(length(nearest) == 1L){
    return(match(nearest, "nearest", sides[[nearest]]$side))
  }
  inside <- which(states == "inside" & near)
  if(length(inside) == 0L){
    return(NULL)
  }
  first <- match(inside[1L], "inside", "inside")
  first$inside_ends <- lapply(inside, match, relation = "inside", side = "inside")
  first
}

# The side of the double 'value' against the image of the support end 'i' of
# the source (.prior_density_ordinate_end_match()): 'state' "end", "nearest"
# (with 'side' where decided), "inside" or "outside" (with 'near', whether it
# lies within the image's rounding band), "undecided", or "none" for an
# infinite end. The band is 16 units of eps of the image and of the location
# a, for the logarithmic maps also times the logarithm of the image
# (.prior_density_route_corner_band()). An exact image is compared exactly;
# an image placed by exact products ('image_position', or the expansion of
# 'lin' of an exact end) decides by them; a rounded end with a known error
# places the image in an enclosure: under 'lin' between the exact images of
# doubles beyond the end's error on either side, and otherwise within twice
# the error bound of the computed image (.prior_density_ordinate_end_image()).
# The value is nearest where it is the double nearest to both ends of the
# enclosure (and so to the image), with its side where both ends decide it;
# otherwise a value on one side of both ends and nearest to neither is on
# that side, and any other value is undecided. Without an enclosure every value within
# the band, the computed image included, is undecided, and a value beyond the
# band is "far": its side is left to the source's own classification at the
# inverse.
.prior_density_ordinate_end_side <- function(ends, transformation, arguments, value, i){

  eps <- .Machine$double.eps
  end <- ends$source[i]
  image <- ends$image[i]
  if(!is.finite(end) || !is.finite(image)){
    return(list(state = "none"))
  }
  decreasing <- transformation %in% c("lin", "exp_lin") && arguments$b < 0
  location <- if(is.null(arguments$a)) 0 else abs(arguments$a)
  error <- ends$source_error[i]
  # values beyond the image of the lower end of the source lie below its
  # support for an increasing map
  outward <- (if(i == 1L) -1 else 1) * (if(decreasing) -1 else 1)
  side_of <- function(sign) if(sign == outward) "outside" else "inside"
  band <- 16 * eps * (abs(image) + location) *
    (if(identical(transformation, "lin") || image == 0) 1 else 1 + abs(log(abs(image))))
  near <- abs(value - image) <= band
  if(ends$image_exact[i]){
    if(value == image){
      return(list(state = "end"))
    }
    return(list(state = side_of(sign(value - image)), near = near))
  }
  # the exact image of an exact end under 'lin' (an expansion), of an exact
  # end under exp_lin with a = 0 as its square root or power, or of a log
  # source's bound under exp as a power of it (.prior_density_ordinate_end_images())
  position <- if(is.function(ends$image_position[[i]])){
    ends$image_position[[i]](value)
  }else if(identical(transformation, "lin") && ends$source_exact[i]){
    expansion <- .prior_exact_affine_expansion(arguments$a, arguments$b, end)
    if(!is.null(expansion) && length(expansion) > 0L) .prior_exact_expansion_position(expansion, value)
  }
  # the image of an end of an ambiguous mixture hull (no component certified
  # to reach farthest, .prior_density_route_mixture_ends()) has no single
  # limit: a value at or nearest to it is undecided
  ambiguous <- isTRUE(ends$image_ambiguous[i])
  settle <- function(state){
    if(ambiguous && state$state %in% c("end", "nearest")) list(state = "undecided") else state
  }
  if(!is.null(position)){
    if(position$sign == 0){
      return(settle(list(state = "end")))
    }
    if(position$nearest){
      return(settle(list(state = "nearest", side = side_of(position$sign))))
    }
    return(list(state = side_of(position$sign), near = near))
  }
  # the side against an enclosure of the image (two exact expansions): the
  # value is the double nearest to the image wherever the image lies in the
  # enclosure only where it is nearest to both of its ends (the nearest
  # double moves monotonically with its argument); any other double inside
  # the enclosure, the computed image among them, is an ordinary value whose
  # side is open. An enclosure of one point decides exactly.
  decide <- function(enclosure){
    if(length(enclosure) != 2L || any(vapply(enclosure, is.null, logical(1))) ||
       !all(vapply(enclosure, function(e) all(is.finite(e)), logical(1)))){
      return(NULL)
    }
    positions <- lapply(enclosure, .prior_exact_expansion_position, value = value)
    signs <- vapply(positions, `[[`, numeric(1), "sign")
    if(all(signs == 0)){
      return(list(state = "end"))
    }
    decided <- signs[1L] == signs[2L] && signs[1L] != 0
    side <- if(decided) side_of(signs[1L]) else NA_character_
    nearest <- vapply(positions, `[[`, logical(1), "nearest")
    if(all(nearest)){
      return(list(state = "nearest", side = side))
    }
    # a value nearest to one end of the enclosure is the double nearest to
    # the image wherever the image lies near that end, also when both ends
    # lie on one side of it: (0.7 + 3 * 1.1)^2 = 16 + 2^-49 + 2^-104 has the
    # enclosure 16 + 2^-49 -+ r, r >= 2^-104, below 16 + 2^-48, which is
    # still nearest to the image
    if(decided && !any(nearest)){
      return(list(state = side, near = near))
    }
    list(state = "undecided")
  }
  # a coarse enclosure first: the exact images of doubles at least the error
  # of the end beyond it under 'lin', and otherwise the computed image
  # widened by twice its error bound
  coarse <- decide(if(identical(transformation, "lin") && is.finite(error) && error > 0){
    lapply(c(-1, 1), function(direction){
      .prior_exact_affine_expansion(arguments$a, arguments$b, .prior_double_beyond(end, error, direction))
    })
  }else if(is.finite(ends$image_error[i])){
    list(.prior_double_beyond(image, 2 * ends$image_error[i], -1),
         .prior_double_beyond(image, 2 * ends$image_error[i], 1))
  })
  open <- function(state) is.null(state) || identical(state$state, "undecided") ||
    (identical(state$state, "nearest") && is.na(state$side))
  if(!open(coarse)){
    return(settle(coarse))
  }
  # beyond the band without an enclosure (the error of the image unknown):
  # the source's own classification at the inverse decides ("far")
  if(is.null(coarse) && !near){
    return(list(state = "far"))
  }
  # where the coarse enclosure leaves the side open, the double-double
  # enclosure of the image (.prior_dd_transform(), much narrower than a
  # double): log(3) as the end of log(S), S ~ U(1, 3), exp(a) of the upper
  # end 1 of a Beta under exp_lin(a, 1/2), (o + s b)^n
  form <- ends$image_form[[i]]
  enclosure <- if(is.function(form)) form()
  fine <- if(!is.null(enclosure)) decide(.prior_dd_ends(enclosure))
  if(!is.null(fine)){
    return(settle(fine))
  }
  if(!is.null(coarse)){
    return(settle(coarse))
  }
  # without an enclosure (the error of the image unknown, or no expansion
  # of it, as for a subnormal location) no double is certified nearest: the
  # computed image, rounded twice, need not be (o + w log(3), o = 2^-1074,
  # w = -2.9, is computed 2.9e-16 below the end, which lies nearer the
  # double above it)
  list(state = "undecided")
}

# The refusal of an ordinate whose value lies within the rounding of the
# image of a support end on a side that double arithmetic leaves open. Where
# that end's one-sided limit is regular, 'end_limit' (its log density) is kept
# in the provenance: plots draw it as the vertical edge at the end
# (.prior_linear_density_edge_bounds()), a value of the end, not of the value.
.prior_density_ordinate_side_refusal <- function(value, method, provenance, end_limit = NULL){

  reason <- paste0(
    "The requested value lies within the rounding of the image of a support end of the prior, on a side that ",
    "double arithmetic leaves open, so it is not established whether the value lies inside the support"
  )
  provenance$numerical_condition <- .prior_numerical_condition(
    "support end image", "transformed", "full precision", 1L, reason, error = TRUE
  )
  provenance$end_limit <- end_limit
  .prior_density_ordinate_result(
    value = value, behavior = "unknown", log_density = NA_real_, exact = FALSE,
    method = method, reason = paste0(reason, "."), provenance = provenance
  )
}

# The ordinate of a transformation y = g(s) at 'value' from its relation
# 'match' to the images of the source's support ends
# (.prior_density_ordinate_end_match()): zero outside, the refusal where the
# side is open, the limit at an exact image, the limit at the nearest double
# of a rounded image where it is regular and right to the tolerance over the
# interval of the exact inverse (.prior_density_inverse_variation(); its side
# established by the convention), and otherwise the source ordinate at the
# computed inverse ('inverse'(): a source value, or a result that refuses
# it), checked over the interval of the exact inverse
# (.prior_density_ordinate_rounded_inverse()); a value whose side is decided
# inside and whose computed inverse rounds onto or beyond the end takes a
# regular end's limit where it is right to the tolerance over the distance
# of the exact inverse from the end, and is refused otherwise.
# 'wrap' (source, s) gives the transformed result of the source ordinate at
# s, 'support' the source's support ends.
.prior_density_ordinate_through_ends <- function(value, match, inverse, classifier, wrap, bound,
                                                 transformation, arguments, method, provenance, support,
                                                 source_log_jacobian = function(s) 0){

  relation <- if(is.null(match)) "none" else match$relation
  outside <- function(){
    .prior_density_ordinate_result(
      value = value, behavior = "zero", log_density = -Inf, exact = TRUE, method = method,
      reason = "The requested value is outside the transformed prior support.", provenance = provenance
    )
  }
  if(identical(relation, "outside")){
    return(outside())
  }
  # the source's one-sided limit at the end: its own where the match carries
  # it (the double of a rounded source end does not stand for the end), and
  # otherwise the source ordinate at the end's double
  end_limit <- function(end = match){
    limit <- if(is.function(end$limit)) end$limit()
    if(is.null(limit)) classifier(end$source) else limit
  }
  if(identical(relation, "undecided")){
    # the end's limit where it is regular, kept for the plotted edge
    source <- end_limit()
    regular <- isTRUE(source$exact) && is.finite(source$log_density) &&
      identical(.prior_density_ordinate_continuous_behavior(source), "regular")
    limit <- if(regular) wrap(source, match$source)
    keep <- isTRUE(limit$exact) && is.finite(limit$log_density) && identical(limit$behavior, "regular")
    return(.prior_density_ordinate_side_refusal(value, method, provenance,
                                                end_limit = if(keep) limit$log_density))
  }
  if(identical(relation, "end")){
    limit <- if(is.function(match$limit)) match$limit()
    if(!is.null(limit) || !identical(match$source_exact, FALSE)){
      return(wrap(if(is.null(limit)) classifier(match$source) else limit, match$source))
    }
    # the exact image of a rounded source end whose limit is not carried:
    # the source ordinate at the end's double stands for it only where it is
    # right to the tolerance over the end's rounding (as for the nearest
    # double), and the value's side is otherwise open
    relation <- "nearest"
    match$side <- NA_character_
  }
  source_value <- inverse()
  if(is.list(source_value)){
    return(source_value)
  }
  # the end's regular limit for a value whose exact inverse lies inside the
  # support (by the convention at the nearest double, or decided exactly)
  # and within the rounding of the computed inverse 'source_value' (and of
  # the end within its enclosure about its double): right to the tolerance
  # where the bound of the source density between the end and that distance
  # from it shows it; NULL where the end's limit is not regular
  regular_limit <- function(end = match){
    source <- end_limit(end)
    if(!(isTRUE(source$exact) && is.finite(source$log_density) &&
         identical(.prior_density_ordinate_continuous_behavior(source), "regular"))){
      return(NULL)
    }
    result <- wrap(source, end$source)
    if(!isTRUE(result$exact)){
      return(result)
    }
    delta <- .prior_density_inverse_halfwidth(transformation, arguments, value, source_value) + end$error
    variation <- if(is.na(delta)) Inf else .prior_density_inverse_variation(
      bound, source, end$source, abs(source_value - end$source) + delta, source_log_jacobian, support,
      established = TRUE
    )
    if(variation <= .prior_linear_density_refinement_tolerance()$relative){
      return(result)
    }
    provenance$source <- source$provenance
    .prior_density_inverse_refusal(value, method, provenance, variation)
  }
  if(identical(relation, "nearest")){
    limit <- regular_limit()
    if(!is.null(limit)){
      return(limit)
    }
    if(identical(match$side, "outside")){
      return(outside())
    }
    if(!identical(match$side, "inside")){
      return(.prior_density_ordinate_side_refusal(value, method, provenance))
    }
    relation <- "inside"
  }
  # the support ends against which the value is established inside
  established <- c(FALSE, FALSE)
  if(identical(relation, "inside")){
    # the computed inverse rounds onto or beyond an end although the exact
    # one lies inside both: a regular end's limit within the tolerance (the
    # computed lower bound 0.15 - 0.3 S of S ~ U(1, 3) lies 8.3e-17 inside
    # the end and is not its nearest double; its inverse rounds to 3), and
    # otherwise the refusal; every near end is checked, as a support one
    # double wide has both ends near the value
    for(end in if(is.null(match$inside_ends)) list(match) else match$inside_ends){
      established[if(end$upper) 2L else 1L] <- TRUE
      if(!(if(end$upper) source_value < end$source else source_value > end$source)){
        limit <- regular_limit(end)
        return(if(is.null(limit)) .prior_density_ordinate_side_refusal(value, method, provenance) else limit)
      }
    }
  }
  source <- classifier(source_value)
  .prior_density_ordinate_rounded_inverse(
    wrap(source, source_value), bound, source, source_value, value, transformation, arguments, method,
    provenance, source_log_jacobian = source_log_jacobian, support = support,
    established = established
  )
}

# Support ends of a scalar prior S and of log(S) ('source_transform' "log")
# with their certificates (.prior_density_ordinate_end_images() under
# offset + scale * S): the truncation bounds of a simple prior or the hull of
# a mixture's continuous components are doubles; the logarithm of a bound is
# exact only at 0 and 1. NULL without a continuous support or for a log
# source with a negative bound.
.prior_density_ordinate_prior_end_images <- function(prior, offset, scale, source_transform){

  bounds <- .prior_density_ordinate_prior_support_bounds(prior)
  if(is.null(bounds)){
    return(NULL)
  }
  exact <- c(TRUE, TRUE)
  error <- c(0, 0)
  form <- NULL
  if(identical(source_transform, "log")){
    if(bounds[1L] < 0){
      return(NULL)
    }
    exact <- bounds == 0 | bounds == 1 | is.infinite(bounds)
    # the double-double enclosure of the logarithm of each bound
    # (.prior_dd_log()), for the values whose side the coarse enclosure
    # leaves open
    form <- lapply(bounds, function(bound){
      force(bound)
      if(is.finite(bound) && bound > 0) .prior_dd_lazy(function() .prior_dd_log(.prior_dd_number(bound)))
    })
    bounds <- log(bounds)
    # log() is within one unit in the last place, a power of two: the
    # logarithm lies between the doubles that far on either side
    error <- ifelse(exact, 0, 2^(floor(log2(abs(bounds))) - 52))
  }else if(!is.null(source_transform)){
    return(NULL)
  }
  .prior_density_ordinate_end_images(bounds, exact, "lin", list(a = offset, b = scale), source_error = error,
                                     source_form = form)
}

# The one-sided limit, inside the support, of the density of
# offset + scale log(X) at its end offset + scale log(b), for the bound b > 0
# of a simple continuous prior X: the prior's limit f_X(b) at its bound with
# the Jacobian b / |scale|. The end is irrational unless b = 1, so its double
# is a rounded image whose ordinate is refused; an exact image of the end (a
# power b^n of an exponential map, .prior_density_ordinate_end_images()) takes
# this limit instead. NULL for other priors.
.prior_density_ordinate_log_end_limit <- function(prior, bound, offset, scale){

  if(!is.prior.simple(prior) || is.prior.discrete(prior) || is.prior.point(prior) ||
     !is.finite(bound) || bound <= 0){
    return(NULL)
  }
  provenance <- list(
    kind             = "scalar_affine",
    offset           = unname(offset),
    scale            = unname(scale),
    source_transform = "log",
    source           = .prior_density_ordinate_prior_definition_provenance(prior)
  )
  .prior_density_ordinate_wrap(
    source       = .prior_density_ordinate_primitive(prior, bound),
    value        = offset + scale * log(bound),
    log_jacobian = log(abs(scale)) - log(bound),
    method       = "scalar_affine",
    provenance   = provenance
  )
}

# The one-sided limit at the end offset + scale b of a scalar source
# offset + scale X, X ~ prior, at the support bound b of the prior: the
# prior's limit at b (.prior_density_ordinate_primitive()) times the Jacobian
# 1 / |scale|. A rounded end's double lies off the end and need not give this
# limit (it may round outside the support), so an exact image of the end
# (its square root or power under exp_lin with a = 0,
# .prior_density_ordinate_end_images()) takes it instead. NULL for other
# priors.
.prior_density_ordinate_affine_end_limit <- function(prior, bound, offset, scale){

  if(!.prior_density_route_continuous_prior(prior) || !is.finite(bound) || !is.finite(scale) || scale == 0){
    return(NULL)
  }
  provenance <- list(
    kind   = "scalar_affine",
    offset = unname(offset),
    scale  = unname(scale),
    source = .prior_density_ordinate_prior_definition_provenance(prior)
  )
  # a mixture prior's limit at the end of its hull: the components that end
  # there at their limits, the others zero beyond their supports
  .prior_density_ordinate_wrap(
    source       = if(is.prior.simple(prior)) .prior_density_ordinate_primitive(prior, bound) else
      .prior_density_ordinate_prior(prior, bound),
    value        = offset + scale * bound,
    log_jacobian = log(abs(scale)),
    method       = "scalar_affine",
    provenance   = provenance
  )
}

# The hull (lower, upper) of the supports of the continuous components of a
# prior: the truncation bounds of a simple continuous prior, the extremes over
# a mixture's or spike-and-slab's continuous components; NULL without one.
.prior_density_ordinate_prior_support_bounds <- function(prior){

  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    parts <- lapply(prior, .prior_density_ordinate_prior_support_bounds)
    parts <- parts[!vapply(parts, is.null, logical(1))]
    if(length(parts) == 0L){
      return(NULL)
    }
    return(c(min(vapply(parts, `[`, numeric(1), 1L)), max(vapply(parts, `[`, numeric(1), 2L))))
  }
  if(!is.prior.simple(prior) || is.prior.point(prior) || is.prior.discrete(prior) || is.prior.none(prior)){
    return(NULL)
  }
  bounds <- c(prior$truncation$lower, prior$truncation$upper)
  if(!is.numeric(bounds) || length(bounds) != 2L || anyNA(bounds)) NULL else unname(bounds)
}

# 'source_ends' are the support ends of the source with their certificates
# (list(value, exact), .prior_density_route_ends()); without them the ends
# of the source's provenance are taken as rounded images.
.prior_density_ordinate_named_transform <- function(classifier, source_provenance,
                                                    transformation, arguments,
                                                    value, bound = NULL, source_ends = NULL){

  provenance <- list(
    kind           = "named_transform",
    transformation = if(is.character(transformation)) transformation else "custom",
    arguments      = .prior_density_ordinate_compact(arguments),
    source         = source_provenance
  )
  if(!is.character(transformation) || length(transformation) != 1L ||
     !transformation %in% c("lin", "exp", "exp_lin", "tanh")){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "unknown",
      log_density = NA_real_,
      exact       = FALSE,
      method      = "unsupported_provenance",
      reason      = "Arbitrary user transformations are not structurally classified.",
      provenance  = provenance
    ))
  }
  arguments <- .prior_density_ordinate_transform_arguments(
    transformation,
    arguments
  )
  if(is.null(arguments)){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "undefined",
      log_density = NA_real_,
      exact       = TRUE,
      method      = "named_transform",
      reason      = "The named transformation arguments are invalid.",
      provenance  = provenance
    ))
  }
  provenance$arguments <- arguments

  # the ordinate through the images of the source's support ends
  # (.prior_density_ordinate_through_ends()) with the inverse map 'inverse'
  # and the log Jacobian 'log_jacobian' (s) of the source value s
  through <- function(inverse, log_jacobian, source_log_jacobian = function(s) 0){
    if(is.null(source_ends)){
      support <- .prior_density_ordinate_provenance_support(source_provenance)
      source_ends <- if(!is.null(support)) list(value = unname(support), exact = c(FALSE, FALSE))
    }
    ends <- if(!is.null(source_ends)){
      .prior_density_ordinate_source_end_images(source_ends, transformation, arguments)
    }
    .prior_density_ordinate_through_ends(
      value, .prior_density_ordinate_end_match(ends, transformation, arguments, value), inverse, classifier,
      wrap = function(source, s){
        .prior_density_ordinate_bound_image_transform(source, value, log_jacobian(s), provenance,
                                                      transformation, arguments)
      },
      bound, transformation, arguments, "named_transform", provenance, support = ends$source,
      source_log_jacobian = source_log_jacobian
    )
  }

  if(identical(transformation, "lin")){
    if(arguments$b == 0){
      return(.prior_density_ordinate_atom_result(
        value       = value,
        locations   = arguments$a,
        probability = 1,
        method       = "named_transform",
        provenance   = provenance
      ))
    }
    return(through(
      inverse = function(){
        # the inverse map (as the scalar affine route)
        if(!.prior_density_affine_full_precision(value, arguments$a, arguments$b)){
          return(.prior_density_ordinate_imprecise(
            value, "The inverse linear value", "unsupported_provenance", provenance,
            behavior = "unknown"
          ))
        }
        (value - arguments$a) / arguments$b
      },
      log_jacobian = function(s) log(abs(arguments$b))
    ))
  }

  if(identical(transformation, "exp")){
    if(value < 0){
      return(.prior_density_ordinate_result(
        value       = value,
        behavior    = "zero",
        log_density = -Inf,
        exact       = TRUE,
        method      = "named_transform",
        reason      = "The requested value is outside the transformed prior support.",
        provenance  = provenance
      ))
    }
    if(value == 0){
      behavior <- .prior_density_ordinate_tail_behavior(
        source_provenance,
        -1,
        "exp"
      )
      return(.prior_density_ordinate_result(
        value       = value,
        behavior    = behavior,
        log_density = if(behavior == "zero") -Inf else
          if(behavior == "infinite") Inf else NA_real_,
        exact       = !identical(behavior, "unknown"),
        method      = if(behavior == "unknown") "unsupported_provenance" else "named_transform",
        provenance  = provenance
      ))
    }
    # the log is always at full precision or the exact image 0 of the value
    # 1: the log of a positive double is finite, and |log(value)| >= 1.1e-16
    # otherwise
    return(through(inverse = function() log(value), log_jacobian = function(s) log(value)))
  }

  if(identical(transformation, "tanh")){
    if(abs(value) > 1){
      return(.prior_density_ordinate_result(
        value       = value,
        behavior    = "zero",
        log_density = -Inf,
        exact       = TRUE,
        method      = "named_transform",
        reason      = "The requested value is outside the transformed prior support.",
        provenance  = provenance
      ))
    }
    if(abs(value) == 1){
      behavior <- .prior_density_ordinate_tail_behavior(
        source_provenance,
        sign(value),
        "tanh"
      )
      return(.prior_density_ordinate_result(
        value       = value,
        behavior    = behavior,
        log_density = if(behavior == "zero") -Inf else
          if(behavior == "infinite") Inf else NA_real_,
        exact       = !identical(behavior, "unknown"),
        method      = if(behavior == "unknown") "unsupported_provenance" else "named_transform",
        provenance  = provenance
      ))
    }
    return(through(
      inverse = function(){
        source_value <- atanh(value)
        # atanh() returns a subnormal value itself (the rule as for the value)
        if(!.prior_density_affine_full_precision(source_value)){
          return(.prior_density_ordinate_imprecise(
            value, "The inverse tanh value", "unsupported_provenance", provenance,
            behavior = "unknown"
          ))
        }
        source_value
      },
      log_jacobian = function(s) log1p(-value^2)
    ))
  }

  if(arguments$b == 0){
    location <- exp(arguments$a)
    if(!is.finite(location) || location == 0){
      return(.prior_density_ordinate_result(
        value       = value,
        behavior    = "unknown",
        log_density = NA_real_,
        exact       = FALSE,
        method      = "unsupported_provenance",
        reason      = paste0(
          "The constant transformed point is not representable in ordinary ",
          "floating-point arithmetic."
        ),
        provenance  = provenance
      ))
    }
    return(.prior_density_ordinate_atom_result(
      value       = value,
      locations   = location,
      probability = 1,
      method       = "named_transform",
      provenance   = provenance
    ))
  }
  support <- .prior_density_ordinate_provenance_support(source_provenance)
  if(is.null(support)){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "unknown",
      log_density = NA_real_,
      exact       = FALSE,
      method      = "unsupported_provenance",
      reason      = "The exponential-linear transformation lacks structural-domain information for its source.",
      provenance  = provenance
    ))
  }
  if(support[1L] < 0){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "undefined",
      log_density = NA_real_,
      exact       = TRUE,
      method      = "named_transform",
      reason      = paste0(
        "The exponential-linear transformation is not defined on the ",
        "established source support."
      ),
      provenance  = provenance
    ))
  }
  atoms <- .prior_density_ordinate_provenance_atoms(source_provenance)
  if(!is.null(atoms) && (anyNA(atoms) ||
     any(atoms < 0 | atoms == 0 & arguments$b < 0))){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "undefined",
      log_density = NA_real_,
      exact       = TRUE,
      method      = "named_transform",
      reason      = paste0(
        "The exponential-linear transformation is undefined for a positive-",
        "probability source atom."
      ),
      provenance  = provenance
    ))
  }
  if(value < 0){
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = "zero",
      log_density = -Inf,
      exact       = TRUE,
      method      = "named_transform",
      reason      = "The requested value is outside the transformed prior support.",
      provenance  = provenance
    ))
  }
  if(value == 0){
    behavior <- .prior_density_ordinate_exp_lin_boundary(
      source_provenance,
      arguments$b
    )
    return(.prior_density_ordinate_result(
      value       = value,
      behavior    = behavior,
      log_density = if(behavior == "zero") -Inf else
        if(behavior == "infinite") Inf else if(behavior == "regular"){
          .prior_density_ordinate_exp_lin_zero_log_limit(
            source_provenance, arguments$a, arguments$b
          )
        }else NA_real_,
      exact       = !identical(behavior, "unknown"),
      method      = if(behavior == "unknown") "unsupported_provenance" else "named_transform",
      provenance  = provenance
    ))
  }
  through(
    inverse = function(){
      # exp() of the inverse map rounds to a subnormal, underflows to 0 or
      # overflows at extreme values (x = y^2 for b = 1/2 was off by 1.7e-5 in
      # log at y = 1e-160, where x = 1e-320)
      source_value <- exp((log(value) - arguments$a) / arguments$b)
      if(!.prior_density_full_precision(source_value)){
        return(.prior_density_ordinate_imprecise(
          value, "The inverse transformed value", "unsupported_provenance", provenance,
          behavior = "unknown"
        ))
      }
      source_value
    },
    log_jacobian = function(s) log(abs(arguments$b)) + arguments$a + (arguments$b - 1) * log(s),
    source_log_jacobian = function(s) (arguments$b - 1) * log(s)
  )
}

# The transformed ordinate of a source ordinate (.prior_density_ordinate_wrap()).
# A transformation takes the limit at an image of a truncation bound of a
# scale prior only at its own exact image of that corner, before it inverts
# the value (.prior_density_route_corner_ordinate(), in the units of the
# quantity: q^2 k for a variance). A source ordinate at a corner (whose
# provenance's 'bound_image_limit' is the source value) reached through the
# rounded inverse map is therefore a value next to the image or the double of
# an image that no double is (the variance 11.999999999999998 the double of
# the SD 2 sqrt(3) of the variance 12), and is refused as the source refuses
# the values next to its corners, unless the source ordinate there is an exact
# regular limit at a corner where the densities of its scale product are
# finite ('smooth_corner', .prior_scale_product_corner_ordinate()): the route
# has established that the value is inside the support
# (.prior_density_route_corner_neighbourhood()), and the density moves by
# O(eps) relative within the rounding (the variance 1 - 2^-53 of T sqrt(S),
# T ~ U(1, 2), S ~ U(0, 1), whose SD rounds to the corner 1). A jump, a pole,
# a zero limit or a singular density there (a Beta(1, 0.02) share: half of
# its value within the rounding) keeps the refusal.
.prior_density_ordinate_bound_image_transform <- function(source, value, log_jacobian, provenance,
                                                           transformation, arguments){

  smooth <- isTRUE(source$exact) && identical(source$behavior, "regular") && is.finite(source$log_density) &&
    isTRUE(source$provenance$smooth_corner)
  if(is.null(source$provenance$bound_image_limit) || smooth){
    return(.prior_density_ordinate_wrap(source, value, log_jacobian, "named_transform", provenance))
  }
  provenance$source <- source$provenance
  .prior_density_corner_refusal(value, "named_transform", provenance, "rounded")
}

# ---- rounded inverse maps ------------------------------------------------------

# A transformed ordinate evaluates the source density at the computed inverse
# s of the requested double y, while the exact inverse s* = g^-1(y) is a
# real number within the rounding of the inverse map. The value is exact only
# where a bound of the density over the whole interval of source values that
# can be s* shows that it varies by at most the relative 1e-4 of exact
# ordinates: next to a pole the rounding moves it (Y = sqrt(B) - 0.5,
# B ~ Beta(2, 0.2): at y = 0x1.ffffffffffffdp-2 the inverse 1 - 2^-52
# instead of 1 - 1.5 2^-53 put the density 20.6% low), and a narrow
# component can peak inside the interval while the density at its ends
# agrees with the computed one (a mixture of U(1, 2) and, with weight 2e-17,
# N(1.5 + 2^-52, 2^-54): at Y = X - 1 = 0.5 + 2^-53 the density is 1.0000482
# at the computed inverse and at the interval's ends, 1.0194523 at the exact
# one). The interval's half-width is bounded from the rounding of each
# operation of the inverse map (.prior_density_inverse_halfwidth()), and the
# density over it from its components
# (.prior_density_inverse_variation(), .prior_density_route_interval_bound()).

# The half-width of an interval about the computed inverse 'source' of the
# double 'value' under the named map 'transformation' (with 'arguments'; for
# a scalar affine leaf 'lin' with its offset and scale) that contains the
# exact inverse: 0 where error-free arithmetic shows that the computed
# inverse is exact (an affine inverse whose difference and quotient are
# exact, the source 0 of the value 1 under 'exp' and of 0 under 'tanh', the
# square root or integer power of a power map with a = 0), and otherwise a
# bound from round-to-nearest arithmetic (relative error at most eps / 2 per
# operation: the affine inverse fl(fl(y - a) / b) is within eps |s| of
# (y - a) / b) and the library functions log(), exp() and atanh() (taken as
# within one and two units in the last place, with a factor 2 of margin),
# with the absolute rounding of a subnormal source
# (.prior_density_underflow_error()).
.prior_density_inverse_halfwidth <- function(transformation, arguments, value, source){

  eps <- .Machine$double.eps
  underflow <- .prior_density_underflow_error()
  if(!is.finite(source) || !is.finite(value)){
    return(NA_real_)
  }
  switch(
    transformation,
    "lin"     = if(.prior_density_affine_inverse_exact(value, arguments$a, arguments$b, source)) 0 else
      eps * abs(source) * (1 + 4 * eps) + underflow,
    "exp"     = if(value == 1) 0 else 2 * eps * abs(source) + underflow,
    "tanh"    = if(value == 0) 0 else 4 * eps * abs(source) + underflow,
    "exp_lin" = {
      if(.prior_density_power_inverse_exact(value, arguments$a, arguments$b, source)){
        0
      }else{
        log_value <- log(value)
        q <- (log_value - arguments$a) / arguments$b
        2 * eps * abs(source) * (2 + abs(q) + (abs(log_value) + abs(log_value - arguments$a)) / abs(arguments$b)) +
          underflow
      }
    },
    NA_real_
  )
}

# The absolute rounding error that results below the normal range add to the
# relative bounds of rounded images and inverses: at most 2^-1075 for an
# operation and two subnormal units for a library function, so eight
# subnormal units (2^-1071) cover two operations and a library function with
# a factor 2 of margin. Within the normal range it is far below any unit in
# the last place.
.prior_density_underflow_error <- function(){

  2^-1071
}

# Whether (value - offset) / scale, computed as 'source', is the exact
# quotient: TwoSum of the difference and an error-free check of the quotient
# (.prior_exact_add(), .prior_exact_divide()).
.prior_density_affine_inverse_exact <- function(value, offset, scale, source){

  if(offset == 0 && scale == 1){
    return(source == value)
  }
  difference <- .prior_exact_add(.prior_exact_number(value), .prior_exact_number(-offset))
  quotient <- .prior_exact_double(.prior_exact_divide(difference, .prior_exact_number(scale)))
  identical(quotient$status, "exact") && quotient$value == source
}

# Whether exp((log(value) - a) / b), computed as 'source', is the exact
# inverse value^(1 / b) of the power map with a = 0: for b = 2 its exact
# square root, and for b the exact reciprocal of an integer n (|n| <= 64)
# the exact power value^n. That b n = 1 holds exactly is decided by an
# error-free product (.prior_exact_two_product()), not from the rounded
# reciprocal 1 / b: the double b = 1/3 lies below one third, so 1 / b rounds
# to 3 while 3 b = 1 - 2^-54, and the inverse of the power 1.5 is 1.5^(1 / b),
# 1.03 SDs of a N(3.375, 2^-52) source above the power 1.5^3.
.prior_density_power_inverse_exact <- function(value, a, b, source){

  if(a != 0 || value <= 0){
    return(FALSE)
  }
  number <- .prior_exact_number(value)
  exact <- if(b == 2){
    .prior_exact_double(.prior_exact_sqrt(number))
  }else{
    n <- round(1 / b)
    if(!is.finite(n) || n == 0 || abs(n) > 64){
      return(FALSE)
    }
    product <- .prior_exact_two_product(b, n)
    if(product$p != 1 || product$error != 0){
      return(FALSE)
    }
    .prior_exact_double(.prior_exact_power(number, n))
  }
  identical(exact$status, "exact") && exact$value == source
}

# A bound of the relative error of a transformed density served at the
# computed inverse 'source_value' (where the source ordinate is 'source')
# over the interval of the exact inverse (half-width 'delta' about it; its
# ends are the doubles at or beyond s -+ delta, .prior_double_beyond()):
# 'bound' (lo, hi, at) bounds the source density over [lo, hi], given its
# regular source ordinate 'at' at the computed inverse
# (.prior_density_route_interval_bound(); log scale, NULL when it cannot),
# the part of the log Jacobian that depends on the source value,
# 'source_log_jacobian' (s) (the power map's (b - 1) log(s)), is monotone and
# taken at the ends, and the served value and the true one lie in the
# product of these ranges; the evaluation error of the closed-form densities
# is added (.prior_density_closed_form_error(): three times, for the two
# bounds and the served value). A source zero is exact where the bound shows
# the density to be zero over the whole interval, and a source pole never
# (the exact inverse need not be the pole). The exact inverse lies on the
# side of the source's 'support' (lower, upper; NULL for none) that the
# computed inverse lies on: next to the image of a support end the corner
# rules establish the side or refuse. Inside, the ends are clipped to the
# support, and at an end the bound takes the limit from inside; outside, a
# zero source is exact (the density is zero beyond the support, a log
# source's U(5, 9) 4 units in the last place beyond log(9) among them, where
# the bound's rounding margins would straddle the end). Inf where no bound
# is available or where the served value lies outside the bound (an
# inconsistent bound certifies nothing).
.prior_density_inverse_variation <- function(bound, source, source_value, delta,
                                             source_log_jacobian = function(s) 0, support = NULL,
                                             established = FALSE){

  ends <- c(.prior_double_beyond(source_value, delta, -1), .prior_double_beyond(source_value, delta, 1))
  behavior <- .prior_density_ordinate_continuous_behavior(source)
  if(is.numeric(support) && length(support) == 2L && !anyNA(support)){
    # an end inside the interval leaves the side of the exact inverse open
    # unless the image of that end has established it
    # (.prior_density_ordinate_through_ends(); 'established' for the lower
    # and upper end, or one value for both)
    established <- rep_len(established, 2L)
    if(any(support > ends[1L] & support < ends[2L] & !established)){
      return(Inf)
    }
    if(support[1L] <= source_value && source_value <= support[2L]){
      ends <- pmin(pmax(ends, support[1L]), support[2L])
    }else if(identical(behavior, "zero")){
      return(0)
    }
  }
  if(identical(behavior, "infinite") || !is.function(bound)){
    return(Inf)
  }
  # the source ordinate at the computed inverse is a known value of the
  # density inside the interval (.prior_density_route_interval_bound())
  at <- if(identical(behavior, "regular") && is.finite(source$log_density) &&
           ends[1L] <= source_value && source_value <= ends[2L]){
    list(value = source_value, log_density = source$log_density)
  }
  range <- bound(ends[1L], ends[2L], at = at)
  if(is.null(range) || is.na(range$lower) || is.na(range$upper) || range$upper == Inf){
    return(Inf)
  }
  if(identical(behavior, "zero")){
    return(if(range$upper == -Inf) 0 else Inf)
  }
  if(!is.finite(range$lower)){
    return(Inf)
  }
  slack <- 3 * .prior_density_closed_form_error()
  if(source$log_density < range$lower - slack || source$log_density > range$upper + slack){
    return(Inf)
  }
  jacobian <- source_log_jacobian(ends)
  expm1((range$upper - min(jacobian)) - (range$lower - max(jacobian))) + slack
}

# A double at least 'delta' (> 0) from the double 's' in 'direction' (-1 or
# 1): s + direction delta, moved by one more unit in the last place where its
# rounding fell short (the difference of two doubles within a factor 2 of
# each other is exact, so the comparison is).
.prior_double_beyond <- function(s, delta, direction){

  end <- s + direction * delta
  if(direction * (end - s) < delta){
    end <- end + direction * abs(end) * .Machine$double.eps
  }
  end
}

# The refusal of a transformed ordinate whose density varies by more than
# the tolerance of exact ordinates over the interval of its exact inverse,
# with a numerical condition that names the cause.
.prior_density_inverse_refusal <- function(value, method, provenance, variation){

  reason <- paste0(
    "The inverse transformation reaches the source only after rounding, and the prior density varies ",
    if(is.finite(variation)) paste0("by a relative ", format(signif(variation, 3L))) else "by an unresolved amount",
    " over the source values whose image can be the requested value, more than the tolerance of exact ",
    "ordinates (a relative 1e-4)"
  )
  provenance$numerical_condition <- .prior_numerical_condition(
    "rounded inverse", "transformed", "full precision", 1L, reason, error = TRUE
  )
  .prior_density_ordinate_result(
    value = value, behavior = "unknown", log_density = NA_real_, exact = FALSE,
    method = method, reason = paste0(reason, "."), provenance = provenance
  )
}

# The transformed ordinate 'result' of a source ordinate 'source' evaluated at
# the computed inverse 'source_value' of 'value', unless the bound of the
# source density over the interval of the exact inverse ('bound' (lo, hi),
# .prior_density_inverse_variation()) does not show that it is right to the
# tolerance: then the refusal (.prior_density_inverse_refusal()). An exact
# regular, zero or infinite source value is checked (a regular value that
# underflows keeps the underflow convention).
.prior_density_ordinate_rounded_inverse <- function(result, bound, source, source_value, value,
                                                    transformation, arguments, method, provenance,
                                                    source_log_jacobian = function(s) 0, support = NULL,
                                                    established = FALSE){

  behavior <- .prior_density_ordinate_continuous_behavior(source)
  if(!isTRUE(result$exact) || !isTRUE(source$exact) || !behavior %in% c("regular", "zero", "infinite") ||
     (identical(behavior, "regular") && !is.finite(source$log_density))){
    return(result)
  }
  delta <- .prior_density_inverse_halfwidth(transformation, arguments, value, source_value)
  if(identical(delta, 0)){
    return(result)
  }
  variation <- if(is.na(delta)) Inf else
    .prior_density_inverse_variation(bound, source, source_value, delta, source_log_jacobian, support, established)
  if(variation <= .prior_linear_density_refinement_tolerance()$relative){
    return(result)
  }
  provenance$source <- source$provenance
  .prior_density_inverse_refusal(value, method, provenance, variation)
}

# The relative evaluation error allowed for a density computed in closed form
# (R's density functions and the truncation normalizers are accurate to a few
# units in the last place; the allowance leaves a wide margin), added to the
# bound of a transformed density over the interval of a rounded inverse.
.prior_density_closed_form_error <- function(){

  1e-10
}

# The closed-form critical points of the density of a simple continuous
# prior: 'ends', where it jumps, ends or is infinite (its truncation bounds
# and the ends of the family's support: 0 of the positive families, 0 and 1
# of the beta, the bounds of the uniform; its poles lie at these ends),
# 'turns', its modes and antimodes that are parameters themselves (the
# normal's mean, the location of the t, the Laplace and the moment and
# inverse-moment priors), and 'regions' (lower, upper; a row each) that
# contain the modes and antimodes computed from the parameters in double
# arithmetic: (shape - 1) / rate of a gamma with shape above 1,
# exp(meanlog - sdlog^2) of the lognormal, scale / (shape + 1) of the
# inverse gamma, (alpha - 1) / (alpha + beta - 2) of a beta whose parameters
# both lie above or both below 1 (relative rounding from each operation with
# a factor of 2 of margin), and location -+ mode of the moment and
# inverse-moment priors (their densities take tau, from which 'mode' was
# derived; 64 eps of margin). Between them the density is monotone. NULL for
# another family or a parameter that is no finite number.
.prior_density_critical_points <- function(prior){

  eps <- .Machine$double.eps
  parameters <- prior$parameters
  number <- function(name){
    value <- parameters[[name]]
    if(is.numeric(value) && length(value) == 1L && is.finite(value)) value else NA_real_
  }
  region <- function(turn, relative){
    matrix(c(turn - relative * abs(turn), turn + relative * abs(turn)), ncol = 2L)
  }
  none <- matrix(numeric(), ncol = 2L)
  out <- switch(
    prior$distribution,
    "normal"    = list(ends = numeric(), turns = number("mean"), regions = none),
    "t"         = list(ends = numeric(), turns = number("location"), regions = none),
    "laplace"   = list(ends = numeric(), turns = number("location"), regions = none),
    "lognormal" = {
      meanlog <- number("meanlog")
      sdlog <- number("sdlog")
      list(ends = 0, turns = numeric(),
           regions = region(exp(meanlog - sdlog^2), 4 * eps * (2 + abs(meanlog) + sdlog^2)))
    },
    "gamma"     = {
      shape <- number("shape")
      rate <- number("rate")
      list(ends = 0, turns = if(is.na(shape + rate)) NA_real_ else numeric(),
           regions = if(isTRUE(shape > 1)) region((shape - 1) / rate, 4 * eps) else none)
    },
    "invgamma"  = list(ends = 0, turns = numeric(),
                       regions = region(number("scale") / (number("shape") + 1), 4 * eps)),
    "exp"       = list(ends = 0, turns = if(is.na(number("rate"))) NA_real_ else numeric(), regions = none),
    "beta"      = {
      alpha <- number("alpha")
      beta <- number("beta")
      list(ends = c(0, 1), turns = if(is.na(alpha + beta)) NA_real_ else numeric(),
           regions = if(!is.na(alpha + beta) && (alpha - 1) * (beta - 1) > 0){
             region((alpha - 1) / (alpha + beta - 2),
                    4 * eps * (1 + (alpha + 1) / abs(alpha - 1) + (alpha + beta + 2) / abs(alpha + beta - 2)))
           }else none)
    },
    "uniform"   = list(ends = c(number("a"), number("b")), turns = numeric(), regions = none),
    "moment"    = ,
    "invmoment" = {
      location <- number("location")
      mode <- number("mode")
      list(ends = numeric(), turns = location, regions = region(location + c(-1, 1) * mode, 64 * eps))
    },
    NULL
  )
  truncation <- c(prior$truncation$lower, prior$truncation$upper)
  if(is.null(out) || anyNA(out$ends) || anyNA(out$turns) || anyNA(out$regions) ||
     length(truncation) != 2L || anyNA(truncation)){
    return(NULL)
  }
  out$ends <- c(out$ends, truncation[is.finite(truncation)])
  out
}

# Bounds (on the log scale, 'lower' and 'upper') of the density of the prior
# 'prior' at its values in [lo, hi]: for a mixture or spike-and-slab prior the
# weighted sum of its components' bounds (.prior_density_bound_sum()); for a
# simple continuous prior the smallest and largest of its densities at the
# interval's ends and at the modes and antimodes inside it that are
# parameters themselves (exact, so their densities are the extremes),
# between which it is monotone (.prior_density_critical_points()); nothing
# (-Inf) from an atom outside the interval. NULL (no bound) where an end of
# a component's support, a pole, an atom or the region of a computed mode or
# antimode meets the interval, where a density value is not exact, and for a
# prior without closed-form critical points. A regular
# density that underflows contributes at most the smallest normal double.
.prior_density_prior_interval_bound <- function(prior, lo, hi){

  if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
    weights <- .prior_density_ordinate_mixture_weights(prior)
    if(is.null(weights)){
      return(NULL)
    }
    return(.prior_density_bound_sum(lapply(prior, .prior_density_prior_interval_bound, lo = lo, hi = hi),
                                     weights))
  }
  if(is.prior.none(prior)){
    return(.prior_density_atom_interval_bound(0, lo, hi))
  }
  if(!is.prior.simple(prior) || is.prior.regularized_term(prior)){
    return(NULL)
  }
  if(prior$distribution %in% c("point", "bernoulli")){
    locations <- if(identical(prior$distribution, "point")) prior$parameters$location else
      tryCatch(.prior_simple_truncated_discrete(prior)$support, error = function(e) NULL)
    return(.prior_density_atom_interval_bound(locations, lo, hi))
  }
  critical <- .prior_density_critical_points(prior)
  if(is.null(critical) || any(critical$ends > lo & critical$ends < hi) ||
     any(critical$regions[, 1L] <= hi & critical$regions[, 2L] >= lo)){
    return(NULL)
  }
  points <- unique(c(lo, hi, critical$turns[critical$turns > lo & critical$turns < hi]))
  values <- vapply(points, function(x){
    ordinate <- .prior_density_ordinate_primitive(prior, x)
    if(!isTRUE(ordinate$exact)){
      return(c(NA_real_, NA_real_))
    }
    if(identical(ordinate$behavior, "zero")){
      return(c(-Inf, -Inf))
    }
    if(!identical(ordinate$behavior, "regular") || is.na(ordinate$log_density) || ordinate$log_density == Inf){
      return(c(NA_real_, NA_real_))
    }
    if(ordinate$log_density == -Inf){
      return(c(-Inf, log(.Machine$double.xmin)))
    }
    rep(ordinate$log_density, 2L)
  }, numeric(2))
  if(anyNA(values)){
    return(NULL)
  }
  list(lower = min(values[1L, ]), upper = max(values[2L, ]))
}

# Bounds of the density of atoms at 'locations' over [lo, hi]: zero (-Inf)
# when none lies in it, NULL otherwise (an atom there is no density).
.prior_density_atom_interval_bound <- function(locations, lo, hi){

  if(!is.numeric(locations) || anyNA(locations) || any(locations >= lo & locations <= hi)){
    return(NULL)
  }
  list(lower = -Inf, upper = -Inf)
}

# The sum of the bounds 'parts' (log scale) with the probabilities 'weights'
# (normalized); NULL when a part with positive weight has none.
.prior_density_bound_sum <- function(parts, weights){

  weights <- weights / sum(weights)
  keep <- weights > 0
  parts <- parts[keep]
  weights <- weights[keep]
  if(length(parts) == 0L || any(vapply(parts, is.null, logical(1)))){
    return(NULL)
  }
  list(
    lower = .prior_density_ordinate_log_sum(vapply(parts, `[[`, numeric(1), "lower"), weights),
    upper = .prior_density_ordinate_log_sum(vapply(parts, `[[`, numeric(1), "upper"), weights)
  )
}

# Bounds of the density of a scalar source offset + scale S at its values in
# [lo, hi], S = X or log(X) ('source_transform' "log") with X ~ 'prior': the
# values of S lie in the image of the interval (computed in double, widened
# by 2 eps relative for its rounding unless the map is the identity); for a
# log source the values of X lie in exp() of it (widened by 4 eps relative)
# and the Jacobian e^S of the log lies between the values at its ends; the
# Jacobian 1 / |scale| is constant.
.prior_density_scalar_interval_bound <- function(prior, offset, scale, source_transform, lo, hi){

  eps <- .Machine$double.eps
  if(!is.finite(scale) || scale == 0 || !is.finite(offset)){
    return(NULL)
  }
  ends <- sort(c((lo - offset) / scale, (hi - offset) / scale))
  if(offset != 0 || scale != 1){
    ends <- ends + c(-2, 2) * eps * abs(ends)
  }
  if(!all(is.finite(ends))){
    return(NULL)
  }
  # an end of the prior's support within the margin for the rounding of this
  # map beyond the computed interval is reached only through that rounding:
  # the caller clips its interval to the support it establishes
  # (.prior_density_inverse_variation()), so the interval keeps that side
  support <- .prior_density_ordinate_prior_support_bounds(prior)
  keep_side <- function(widened, computed){
    if(is.null(support)){
      return(widened)
    }
    if(support[1L] > widened[1L] && support[1L] <= computed[1L] + (computed[1L] - widened[1L])){
      widened[1L] <- support[1L]
    }
    if(support[2L] < widened[2L] && support[2L] >= computed[2L] - (widened[2L] - computed[2L])){
      widened[2L] <- support[2L]
    }
    widened
  }
  computed <- sort(c((lo - offset) / scale, (hi - offset) / scale))
  if(is.null(source_transform)){
    ends <- keep_side(ends, computed)
    source <- .prior_density_prior_interval_bound(prior, ends[1L], ends[2L])
  }else if(identical(source_transform, "log") && is.prior.simple(prior)){
    original <- keep_side(exp(ends) * (1 + c(-4, 4) * eps), exp(computed))
    if(!all(is.finite(original)) || original[1L] <= 0){
      return(NULL)
    }
    source <- .prior_density_prior_interval_bound(prior, original[1L], original[2L])
    if(!is.null(source)){
      source <- list(lower = source$lower + ends[1L], upper = source$upper + ends[2L])
    }
  }else{
    return(NULL)
  }
  if(is.null(source)){
    return(NULL)
  }
  list(lower = source$lower - log(abs(scale)), upper = source$upper - log(abs(scale)))
}

.prior_density_ordinate_from_adaptive <- function(adaptive, value){

  route <- .prior_density_route_from_adaptive(adaptive)
  if(is.null(route)){
    return(NULL)
  }
  .prior_density_route_neighbour_condition(route, value, .prior_density_route_ordinate(route, value))
}

.prior_density_ordinate_numeric_hash <- function(x){

  encoded <- paste(
    c(dim(x), sprintf("%a", as.numeric(x))),
    collapse = "\r"
  )
  bytes <- as.integer(charToRaw(encoded))
  hash <- 0
  for(byte in bytes){
    hash <- (hash * 131 + byte) %% 2147483647
  }
  sprintf("%08x", as.integer(hash))
}

.prior_density_ordinate_grid_log_density <- function(x, value){

  if(is.null(x$density) || !is.list(x$density) ||
     is.null(x$density$mass) || x$density$mass <= 0){
    return(-Inf)
  }
  height <- tryCatch(
    .prior_linear_density_grid_height(x, value),
    error = function(e) NA_real_
  )
  if(!is.numeric(height) || length(height) != 1L || is.na(height) || height < 0){
    return(NA_real_)
  }
  if(height == 0) -Inf else log(height)
}

.prior_density_ordinate_linear <- function(x, value){

  adaptive <- attr(x, "adaptive_evaluation", exact = TRUE)
  result <- .prior_density_ordinate_from_adaptive(adaptive, value)
  if(is.null(result) && isTRUE(.prior_linear_density_continuous_mass(x) == 0)){
    result <- .prior_density_ordinate_result(
      value       = value,
      behavior    = "zero",
      log_density = -Inf,
      exact       = TRUE,
      method      = "point",
      reason      = "The declared prior measure has no continuous part.",
      provenance  = list(kind = "point_only_measure")
    )
  }
  if(is.null(result)){
    # a density grid without provenance; its builder may record why none
    # exists (e.g. SD components of nested variance allocations)
    reason <- attr(x, "provenance_unavailable", exact = TRUE)
    result <- .prior_density_ordinate_result(
      value       = value,
      behavior    = "unknown",
      log_density = .prior_density_ordinate_grid_log_density(x, value),
      exact       = FALSE,
      method      = "unsupported_provenance",
      reason      = if(is.character(reason) && length(reason) == 1L) reason,
      provenance  = list(
        kind         = "unsupported_provenance",
        source_class = class(x)
      )
    )
    # bounds of the probability above the last value of a range that cannot
    # leave at most the tail above it (lattice laws)
    result$provenance$upper_tail_probability <- attr(x, "upper_tail_probability", exact = TRUE)
  }

  stored_point_mass <- .prior_linear_density_point_mass(x, value)
  continuous_behavior <- .prior_density_ordinate_continuous_behavior(result)
  result$point_mass <- stored_point_mass
  if(stored_point_mass > 0){
    result$behavior <- "point_mass"
    result$exact <- TRUE
    result$reason <- .prior_density_ordinate_reason("point_mass")
    result$provenance$continuous_behavior <- continuous_behavior
    result$provenance$point_locations <- if(!is.null(x$points)){
      .prior_density_ordinate_compact(x$points$x[x$points$p > 0])
    }else{
      numeric()
    }
  }else if(identical(result$behavior, "point_mass")){
    # the route's point mass is not a stored atom (e.g. a location one ulp
    # away): the result describes the continuous part, in the stable schema
    # (a regular ordinate has a NULL reason, assigned as an element, and only
    # a point mass carries 'continuous_behavior')
    result$behavior <- continuous_behavior
    result$provenance$continuous_behavior <- NULL
    result$exact <- !identical(continuous_behavior, "unknown") &&
      !(identical(continuous_behavior, "regular") && is.na(result$log_density))
    result["reason"] <- list(
      if(identical(continuous_behavior, "regular") && !result$exact){
        .prior_density_ordinate_unavailable_reason(result$provenance)
      }else{
        .prior_density_ordinate_reason(continuous_behavior)
      }
    )
  }

  # the display grid supplies a log density only where the structural answer is
  # unknown: a regular continuous part without a structural value stays NA
  if(identical(.prior_density_ordinate_continuous_behavior(result), "unknown") &&
     is.na(result$log_density)){
    result$log_density <- .prior_density_ordinate_grid_log_density(x, value)
  }
  result$value <- value
  class(result) <- c("prior_density_ordinate", "list")
  result
}
