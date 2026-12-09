#' @title Creates a prior distribution
#'
#' @description \code{prior} creates a prior distribution.
#' The prior can be visualized by the \code{plot} function.
#'
#' @param distribution name of the prior distribution. The
#' possible options are
#' \describe{
#'   \item{\code{"point"}}{for a point density characterized by a
#'   \code{location} parameter.}
#'   \item{\code{"normal"}}{for a normal distribution characterized
#'   by a \code{mean} and \code{sd} parameters.}
#'   \item{\code{"laplace"}}{for a double exponential distribution with
#'   \code{location} and positive \code{scale}. Its standard deviation is
#'   \code{sqrt(2) * scale}.}
#'   \item{\code{"lognormal"}}{for a lognormal distribution characterized
#'   by a \code{meanlog} and \code{sdlog} parameters.}
#'   \item{\code{"cauchy"}}{for a Cauchy distribution characterized
#'   by a \code{location} and \code{scale} parameters. Internally
#'   converted into a generalized t-distribution with \code{df = 1}.}
#'   \item{\code{"t"}}{for a generalized t-distribution characterized
#'   by a \code{location}, \code{scale}, and \code{df} parameters.}
#'   \item{\code{"gamma"}}{for a gamma distribution characterized
#'   by either \code{shape} and \code{rate}, or \code{shape} and
#'   \code{scale} parameters. The latter is internally converted to
#'   the \code{shape} and \code{rate} parametrization}
#'   \item{\code{"invgamma"}}{for an inverse-gamma distribution
#'   characterized by a \code{shape} and \code{scale} parameters. The
#'   JAGS part uses the BayesTools module distribution
#'   \code{dbt_invgamma(shape, scale)} on the natural parameter.}
#'   \item{\code{"beta"}}{for a beta distribution
#'   characterized by an \code{alpha} and \code{beta} parameters.}
#'   \item{\code{"exp"}}{for an exponential distribution
#'   characterized by either \code{rate} or \code{scale}
#'   parameter. The later is internally converted to
#'   \code{rate}.}
#'   \item{\code{"uniform"}}{for a uniform distribution defined on a
#'   range from \code{a} to \code{b}}
#'   \item{\code{"moment"}}{for a Johnson-Rossell moment prior characterized
#'   by exactly one of \code{mode} or \code{tau}, an optional \code{order}
#'   that defaults to 1, and an optional \code{location} that defaults to 0.}
#'   \item{\code{"invmoment"}}{for a Johnson-Rossell inverse-moment prior
#'   characterized by exactly one of \code{mode} or \code{tau}, a \code{df},
#'   an optional \code{order} that defaults to 1, and an optional
#'   \code{location} that defaults to 0.}
#'   \item{\code{"dirichlet"}}{for a Dirichlet distribution over a simplex,
#'   whose finite nonnegative coordinates must have a finite total and roundoff
#'   bound and sum to one within that bound,
#'   characterized by a concentration vector \code{alpha}. Numeric entries
#'   must be finite and at least \code{0.01}; this is a supported-input minimum,
#'   not a numerical guarantee. Positive expression-valued concentrations retain
#'   their existing JAGS-only support: expression containers, including literal
#'   elements, are not statically evaluated or validated, and R random generation
#'   refuses them. Cumulative weight functions and ordered allocations require
#'   numeric concentrations. Accepted sampling can still be unavailable; see
#'   \code{\link{prior_functions}}. Two-bin cumulative JAGS initialization near
#'   the minimum can repeatedly refuse unrepresentable interior ratios. Density
#'   and plot methods show one beta marginal per simplex coordinate.}
#' }
#' @param parameters list of appropriate parameters for a given
#' \code{distribution}. A parameter given as an \code{expression()} of model
#' nodes is written into the JAGS model (JAGS only); its numeric constants must
#' be finite: a constant \code{Inf}, \code{NA}, or \code{NaN} stops when the
#' prior is written into JAGS with an error of class
#' \code{BayesTools_expression_nonfinite_constant} (parent class
#' \code{BayesTools_expression_invalid}).
#' @param truncation list with two elements, \code{lower} and
#' \code{upper}, that define the lower and upper truncation of the
#' distribution. Defaults to \code{list(lower = -Inf, upper = Inf)}.
#' The truncation is automatically set to the bounds of the support.
#' A truncation that keeps less than \code{1e-8} of the mass of a continuous
#' prior, or whose kept mass cannot be computed, cannot be sampled reliably
#' and stops with an error of class
#' \code{BayesTools_prior_truncation_mass} (parent class
#' \code{BayesTools_prior_input}); this is not checked for priors whose
#' parameters are expressions, nor for point, discrete, multivariate or
#' weight-function priors.
#' @param prior_weights prior odds associated with a given distribution.
#' The value is passed into the model fitting function, which creates models
#' corresponding to all combinations of prior distributions for each of
#' the model parameters and sets the model priors odds to the product
#' of its prior distributions. A \code{prior_mixture()} whose weights
#' cannot be normalized in double precision (their sum overflows or is below
#' \code{.Machine$double.xmin}) is refused when it is sampled or fitted;
#' rescaling all of its weights by a common factor that makes their sum
#' representable keeps the odds.
#'
#' @details Moment and inverse-moment priors are symmetric nonlocal priors
#' with zero density at \code{location}. The \code{mode} parameter is the
#' positive distance from \code{location} to each symmetric mode; supplied
#' negative values are converted to their absolute value. Positional parameters
#' are interpreted as \code{mode} for \code{"moment"} and \code{mode, df}
#' for \code{"invmoment"}. Use named parameters for \code{tau}, \code{order},
#' \code{location}, or the inverse-moment \code{nu} alias. Positional input
#' always treats the first parameter as \code{mode}. For moment priors,
#' \code{tau = mode^2 / (2 * order)}. For inverse-moment priors,
#' \code{tau = mode^2 * ((df + 1) / (2 * order))^(1 / order)}.
#' Aliases \code{"pmom"}, \code{"pimom"}, and \code{"inversemoment"} are
#' accepted, and inverse-moment \code{df} may also be supplied as \code{nu}.
#'
#' Native inverse-gamma, moment and inverse-moment calculations distinguish
#' certified finite-input tails outside logarithmic range from unavailable
#' arithmetic. Direct density and log-density evaluations signal
#' \code{BayesTools_numerical_range_limit}; unresolved calculations signal
#' \code{BayesTools_numerical_unavailable}. Both inherit
#' \code{BayesTools_numerical_condition} and retain the original input indices,
#' operation, family and requested scale. Truncated evaluations warn only for
#' points inside the declared support and truncation. Numerical tail zeros do
#' not declare zero probability mass or point atoms. Nonempty intervals whose
#' two endpoints both lose tail-log range can have unavailable normalization.
#' Finite-required fitting and bridge consumers refuse these range results;
#' natural integration may consume certified negative-infinite log tails only
#' after checking normalization and the required kernel and Jacobian.
#' Certification requires the inspected MinGW-w64 11.x x86-64 log backend,
#' documented Intel or AMD instruction contracts, checked floating-point modes
#' and a checked extended logarithmic constant. Other backends, overflowing
#' original nonlocal distances and uncertified coordinates remain unavailable
#' in this FAR regime. Constructor parameter domains and ordinary arithmetic
#' are unchanged.
#'
#' @examples
#' # create a standard normal prior distribution
#' p1 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1))
#'
#' # create a half-normal standard normal prior distribution
#' p2 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1),
#' truncation = list(lower = 0, upper = Inf))
#'
#' # the prior distribution can be visualized using the plot function
#' # (see ?plot.prior for all options)
#' plot(p1)
#'
#' # create nonlocal priors centered on zero
#' p3 <- prior("moment", list(mode = 0.5))
#' p4 <- prior("invmoment", list(mode = 0.5, df = 3))
#'
#' # tau can be specified directly when named
#' p5 <- prior("pmom", list(tau = 0.125))
#' p6 <- prior("pimom", list(tau = 0.5, nu = 3))
#'
#' @return \code{prior} and \code{prior_none} return an object of class 'prior'.
#' A named list containing the distribution name, parameters, and prior weights.
#'
#' @name prior
#' @export prior
#' @export prior_none
#' @seealso [plot.prior()], \link[stats]{Normal}, \link[stats]{Lognormal}, \link[stats]{Cauchy},
#' \link[stats]{Beta}, \link[stats]{Exponential},
#' \link[extraDistr]{LocationScaleT}, \link[extraDistr]{InvGamma}.

#' @rdname prior
prior <- function(distribution, parameters, truncation = list(lower = -Inf, upper = Inf), prior_weights = 1){

  # general input check (detailed checks are performed withing the constructors);
  # an improper prior is not a distribution or a parameter of another prior,
  # checked where each argument is first validated
  .bt_refuse_nested_improper(distribution, "distribution", "another prior")
  check_char(distribution, "distribution")
  .bt_refuse_nested_improper(parameters, "parameters", "another prior")
  check_list(parameters, "parameters")
  #sapply(seq_along(parameters), function(i)check_real(parameters[[i]], names(parameters[[i]]), check_length = 0))
  check_list(truncation, "truncation")
  .check_prior_weight(prior_weights)

  # clean the input name
  distribution <- .prior_clean_input_name(distribution)

  if(distribution %in% c("norm", "normal")){
    distribution <- "normal"
  }else if(distribution %in% c("laplace", "doubleexponential")){
    distribution <- "laplace"
  }else if(distribution %in% c("lnorm", "lognormal")){
    distribution <- "lognormal"
  }else if(distribution %in% c("t", "student", "studentt")){
    distribution <- "t"
  }else if(distribution %in% c("cauchy")){
    distribution <- "cauchy"
  }else if(distribution %in% c("invgamma", "inversegamma")){
    distribution <- "invgamma"
  }else if(distribution %in% c("gamma")){
    distribution <- "gamma"
  }else if(distribution %in% c("beta")){
    distribution <- "beta"
  }else if(distribution %in% c("bernoulli", "bernouli", "bern")){
    distribution <- "bernoulli"
  }else if(distribution %in% c("exp", "exponential")){
    distribution <- "exp"
  }else if(distribution %in% c("uniform", "unif")){
    distribution <- "uniform"
  }else if(distribution %in% c("moment", "pmom")){
    distribution <- "moment"
  }else if(distribution %in% c("invmoment", "inversemoment", "pimom")){
    distribution <- "invmoment"
  }else if(distribution %in% c("point", "spike")){
    distribution <- "point"
  }else if(distribution %in% c("multivariatenorm", "multivariatenormal", "mnorm", "mnormal")){
    distribution <- "mnormal"
  }else if(distribution %in% c("multivariatet", "multivariatestudent", "mt", "mstudent")){
    distribution <- "mt"
  }else if(distribution %in% c("multivariatecauchy", "mcauchy")){
    distribution <- "mcauchy"
  }else if(distribution %in% c("mpoint", "mspike")){
    distribution <- "mpoint"
  }else if(distribution %in% c("dirichlet", "simplex")){
    distribution <- "dirichlet"
  }else{
    stop(paste0("The specified distribution name '", distribution,"' is not known. Please, see '?prior' for more information about supported prior distributions."))
  }

  # check the passed settings
  output <- do.call(paste0(".prior_", distribution), list(parameters = parameters, truncation = truncation))

  # refuse a truncation that keeps too little mass to be sampled reliably
  .check_prior_truncation_mass(output)

  # add the prior odds
  output$prior_weights <- prior_weights

  return(output)
}

#' @rdname prior
prior_none <- function(prior_weights = 1){

  .check_prior_weight(prior_weights)

  out <- list()
  out$distribution <- "none"
  out$prior_weights   <- prior_weights
  class(out)       <- c("prior", "prior.none")

  return(out)
}


#' @title Creates a prior distribution for PET or PEESE models
#'
#' @description \code{prior} creates a prior distribution for fitting a PET or
#' PEESE style models in RoBMA. The prior distribution can be visualized
#' by the \code{plot} function.
#'
#' @examples
#' # create a half-Cauchy prior distribution
#' # (PET and PEESE specific functions automatically set lower truncation at 0)
#' p1 <- prior_PET(distribution = "Cauchy", parameters = list(location = 0, scale = 1))
#'
#' plot(p1)
#'
#' @return \code{prior_PET} and \code{prior_PEESE} return an object of class 'prior'.
#'
#' @param truncation list with two elements, \code{lower} and
#' \code{upper}, that define the lower and upper truncation of the
#' distribution. Defaults to \code{list(lower = 0, upper = Inf)}.
#' The truncation is automatically set to the bounds of the support.
#' @inheritParams prior
#' @export prior_PET
#' @export prior_PEESE
#' @seealso [plot.prior()], [prior()]
#' @name prior_PP
NULL

#' @rdname prior_PP
prior_PET   <- function(distribution, parameters, truncation = list(lower = 0, upper = Inf), prior_weights = 1){

  output <- prior(distribution, parameters, truncation, prior_weights)

  class(output) <- c(class(output), "prior.PET")

  return(output)
}
#' @rdname prior_PP
prior_PEESE <- function(distribution, parameters, truncation = list(lower = 0, upper = Inf), prior_weights = 1){

  output <- prior(distribution, parameters, truncation, prior_weights)

  class(output) <- c(class(output), "prior.PEESE")

  return(output)
}

#' @title Creates a prior distribution for factors
#'
#' @description \code{prior_factor} creates a prior distribution for fitting
#' models with factor predictors. (Note that results across different operating
#' systems might vary due to differences in JAGS numerical precision.)
#'
#' @param contrast type of contrast for the prior distribution. The possible options are
#' \describe{
#'   \item{\code{"meandif"}}{for contrast centered around the grand mean
#'   with equal marginal distributions, making the prior distribution exchangeable
#'   across factor levels. In contrast to \code{"orthonormal"}, the marginal distributions
#'   are identical regardless of the number of factor levels and the specified prior
#'   distribution corresponds to the difference from grand mean for each factor level.
#'   Only supports \code{distribution = "mnormal"} and \code{distribution = "mt"}
#'   which generates the corresponding multivariate normal/t distributions. The
#'   distribution must be centered exactly at zero.}
#'   \item{\code{"orthonormal"}}{for contrast centered around the grand mean
#'   with equal marginal distributions, making the prior distribution exchangeable
#'   across factor levels. Only supports \code{distribution = "mnormal"} and
#'   \code{distribution = "mt"} which generates the corresponding multivariate normal/t
#'   distributions. The distribution must be centered exactly at zero.}
#'   \item{\code{"treatment"}}{for contrasts using the first level as a comparison
#'   group and setting equal prior distribution on differences between the individual
#'   factor levels and the comparison level.}
#'   \item{\code{"independent"}}{for one independently regularized coefficient
#'   per factor level. With a free intercept, this coefficient design is
#'   likelihood-rank-deficient and its separation is prior-dependent. In a
#'   BayesTools formula with `0 + factor` or `factor - 1`, the intercept is
#'   instead fixed structurally at zero, so the level coefficients are
#'   identified directly.}
#' }
#'
#' @details
#' The factor prior owns the contrast family. BayesTools does not change that
#' family merely because the formula includes or removes an intercept. In
#' particular, `~ 0 + factor` represents a point-zero intercept and the
#' contrast selected here; it requests one coefficient per level only when
#' `contrast = "independent"`.
#'
#' A formula factor term also accepts a plain point prior at zero
#' (\code{prior("spike", list(0))}) or \code{prior_none()}, which fixes every
#' coefficient of the term at zero in any coding. It declares no contrast and
#' takes no part in the coding of the formula: the term keeps the codes its
#' factors take from their other terms (treatment when none declares one),
#' and it compiles as the zero spike
#' \code{prior_factor("spike", list(0), contrast = )} that gives the formula
#' the same codes, where one does (see [JAGS_formula()] for terms whose
#' factors have different contrasts). A plain point prior at another value is
#' refused, because its meaning depends on the coding.
#'
#' A formula interaction of two or more factors in which a factor is coded by a
#' mean-difference or orthonormal contrast accepts only priors that do not depend
#' on the basis of that contrast: mean-difference and orthonormal priors, and
#' treatment or independent priors that are zero-mean untruncated normal or zero
#' spike priors (priors symmetric about zero when every coded factor of the term
#' has two levels). Other treatment and independent priors, and ordered priors,
#' are refused (see the conditions of [JAGS_formula()]).
#'
#' @examples
#' # create an orthonormal prior distribution
#' p1 <- prior_factor(distribution = "mnormal", contrast = "orthonormal",
#'                    parameters = list(mean = 0, sd = 1))
#'
#' @return return an object of class 'prior'.
#'
#' @inheritParams prior
#' @export  prior_factor
#' @seealso [prior()], [JAGS_formula()]
prior_factor <- function(distribution, parameters, truncation = list(lower = -Inf, upper = Inf), prior_weights = 1, contrast = "meandif"){

  # general input check (detailed checks are performed withing the constructors);
  # prior() refuses an improper prior as the distribution or a parameter
  check_char(contrast, "contrast", allow_values = c("meandif", "orthonormal", "treatment", "dummy", "independent"))

  # check its compatibility with the contrasts
  if(contrast %in% c("meandif", "orthonormal")){

    # add the (yet unspecified) dimensions parameter: a placeholder for the
    # constructor, which refuses an undetermined dimension of a prior created
    # outside of prior_factor(), replaced by NA below
    if(is.null(names(parameters))){
      parameters <- c(parameters, 1)
    }else{
      parameters[["K"]] <- 1
    }

    # change spike/point into mpoint dispatch
    .bt_refuse_nested_improper(distribution, "distribution", "a factor prior")
    if(distribution %in% c("spike", "mspike", "point", "mpoint"))
      distribution <- "mpoint"

    if(!distribution %in% c("multivariatenorm", "multivariatenormal", "mnorm", "mnormal",
                            "multivariatet", "multivariatestudent", "mt", "mstudent",
                            "multivariatecauchy", "mcauchy",
                            "mpoint"))
      stop(paste0("'", contrast,"' contrasts require multivariate prior distribution."))

    # generate the prior object
    output <- prior(distribution = distribution, parameters = parameters, truncation = truncation, prior_weights = prior_weights)

    if(!is.prior.vector(output))
      stop(paste0("'", contrast,"' contrasts require vector prior distribution."))
    output$parameters[["K"]] <- NA
    if(output[["distribution"]] != "mpoint" && !all(sapply(output[["truncation"]], is.infinite)))
      stop(paste0("'", contrast,"' contrasts do not support truncation."))

    class(output) <- c(class(output), "prior.factor", paste0("prior.", contrast))
    .validate_centered_factor_prior(output)

  }else if(contrast %in% c("treatment", "dummy")){

    # generate the prior object
    output <- prior(distribution = distribution, parameters = parameters, truncation = truncation, prior_weights = prior_weights)

    if(!is.prior.simple(output))
      stop("'treatment' contrasts require univariate prior distribution.")

    class(output) <- c(class(output), "prior.factor", "prior.treatment")

  }else if(contrast  == "independent"){

    # generate the prior object
    output <- prior(distribution = distribution, parameters = parameters, truncation = truncation, prior_weights = prior_weights)

    if(!is.prior.simple(output))
      stop("'independent' contrasts require univariate prior distribution.")

    class(output) <- c(class(output), "prior.factor", "prior.independent")
  }

  return(output)
}

#' @title Creates a prior distribution for ordered factor effects
#'
#' @description \code{prior_ordered} creates a factor prior for ordered predictors
#' by separating a scalar total effect from an allocation of that effect across
#' ordered-level increments.
#'
#' @param total scalar prior for the first-to-last effect with
#' \code{"cumulative"}, or the last level's effect from the zero baseline with
#' \code{"cumulative_levels"}.
#' @param allocation allocation prior or fixed split. \code{NULL} creates a
#' late-bound flat Dirichlet allocation with dimension determined by the formula
#' term. Numeric vectors specify fixed splits of finite nonnegative weights
#' with a finite total and roundoff bound, summing to one within that bound.
#' Dirichlet priors specify random
#' allocations. For terms with multiple ordered factors, use a named list. A
#' list is available in a \code{JAGS_formula()} term only: sampling or plotting
#' a standalone prior, or setting its levels with [prior_factor_levels()],
#' raises \code{BayesTools_ordered_unavailable}.
#' @param contrast ordered contrast. \code{"cumulative"} uses
#' \code{nlevels(f) - 1} increments and sets the first level effect to zero.
#' \code{"cumulative_levels"} uses \code{nlevels(f)} increments and gives the
#' first level a non-zero allocation share.
#' @param id optional allocation-sharing id. Sharing uses the id and factor
#' together. For terms with multiple ordered factors, use a named character
#' vector; partial named maps may be reused across terms. In [JAGS_fit()], the
#' priors of two formulas cannot share a Dirichlet allocation (an error of class
#' \code{BayesTools_ordered_unavailable} before sampling); the terms of one
#' formula, or a formula and the model's \code{prior_list}, can.
#' @inheritParams prior
#'
#' @details Spike-and-slab or mixture behavior belongs on \code{total}; e.g.,
#' \code{prior_ordered(prior_spike_and_slab(...))}. Ordered density methods
#' preserve point masses and continuous probability separately for each level;
#' point masses are not included in a kernel density estimate. Bridge sampling
#' is available only when \code{total} is a nonexpression, nondiscrete simple scalar prior and
#' \code{allocation} is fixed or a simple Dirichlet allocation.
#' Mixtures of bound ordered prior containers (see [prior_factor_levels()]) can
#' be constructed and sampled, but their binding in \code{JAGS_formula()} is
#' unavailable. Put the mixture on
#' \code{total} instead. General mixture totals require a single slice;
#' multi-slice interactions support simple scalar, point, and spike-and-slab
#' totals. Unsupported binding raises \code{BayesTools_ordered_unavailable}.
#' Factors use their bound \code{levels()} order, including character predictors
#' converted to factors by the formula. Without \code{id}, each ordinary-factor
#' slice has an independent allocation. With \code{id}, one allocation is shared
#' by all slices and terms with the same id and factor. Joint prior sampling
#' uses the first owner's allocation draws; separate standalone sampling calls
#' remain independent.
#'
#' Estimates tables with \code{transform_factors = TRUE} report the level
#' effects (the first level of a \code{"cumulative"} contrast is the reference
#' and has no row). With \code{transform_factors = FALSE}, they report the
#' sampled parameters: the total effect, labelled \code{f{total}}, and, for
#' random allocations, the allocation share of each increment, labelled by the
#' level the increment reaches, \code{f[share: mid]} (see
#' [JAGS_estimates_table()], [ensemble_estimates_table()], and
#' [parameter_labels()] for the labels of terms with several slices or
#' predictors). The total (one per slice) and each share of a random
#' allocation are quantities of the parameter catalog ([parameter_catalog()]),
#' also under their earlier names (\code{f_ordered_total},
#' \code{f_ordered_allocation[mid]}), and \code{hypothesis_BF()} tests them
#' (for example \code{"f{total} = 0"} or \code{"f[share: mid] > 0.5"}): the
#' total has the prior law of \code{total}, a share the Beta marginal of its
#' Dirichlet allocation. A spike-and-slab or mixture total needs
#' \code{conditional = TRUE} for point tests at its null.
#' Totals and primitive shares remain on the fitted scale when interactions
#' prevent an original-scale factorization. Inclusion conditioning uses the
#' declared total event; a discrete total alone does not create such an event.
#' Literal numeric arguments are emitted at round-trip precision and persisted
#' with the bound recipe. Fits without that provenance require refitting.
#'
#' @return return an object of class 'prior'.
#'
#' @seealso [prior()] [prior_factor()]
#' @export prior_ordered
prior_ordered <- function(total,
                          allocation = NULL,
                          contrast = "cumulative",
                          id = NULL,
                          prior_weights = 1){

  check_char(contrast, "contrast", allow_values = .prior_ordered_contrast_values)
  check_char(id, "id", check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)
  if(!is.null(id) && length(id) == 0L){
    stop("The 'id' argument must be NULL or contain at least one identifier.", call. = FALSE)
  }
  if(!is.null(id) && is.null(names(id)) && length(id) != 1L){
    stop("The unnamed 'id' argument must contain exactly one identifier.", call. = FALSE)
  }
  if(!is.null(id) && any(!nzchar(trimws(id)))){
    stop("The 'id' argument cannot contain empty strings.", call. = FALSE)
  }
  if(!is.null(names(id))) .prior_ordered_map_names_check(id, "id")
  .check_prior_weight(prior_weights)
  .bt_refuse_nested_improper(total, "total", "an ordered prior")
  .prior_ordered_check_total(total)

  .bt_refuse_nested_improper(allocation, "allocation", "an ordered prior")
  allocation <- .prior_ordered_allocation_spec(allocation)

  output <- list(
    distribution  = "ordered",
    total         = total,
    allocation    = allocation,
    contrast      = contrast,
    id            = id,
    prior_weights = prior_weights,
    parameters    = list(K = NA),
    truncation    = list(lower = -Inf, upper = Inf)
  )

  class(output) <- c(
    "prior",
    "prior.factor",
    "prior.ordered",
    paste0("prior.ordered_", contrast)
  )

  output
}


#' @title Creates a spike and slab prior distribution
#'
#' @description \code{prior_spike_and_slab} creates a spike and slab prior
#' distribution corresponding to the specification in
#' \insertCite{kuo1998variable;textual}{BayesTools} (see
#' \insertCite{ohara2009review;textual}{BayesTools} for further details). I.e.,
#' a prior distribution is multiplied by an independent indicator with values
#' either zero or one.
#'
#' @param prior_parameter a prior distribution for the parameter
#' @param prior_inclusion a prior distribution for the inclusion probability. The
#' inclusion probability must be bounded within 0 and 1 range. Defaults to
#' \code{prior("spike", parameters = list(location = 0.5))} which corresponds to 1/2
#' prior probability of including the slab prior distribution (but other prior
#' distributions, like beta etc can be also specified).
#'
#'
#' @examples
#' # create a spike and slab prior distribution
#' p1 <- prior_spike_and_slab(
#'    prior(distribution = "normal", parameters = list(mean = 0, sd = 1)),
#'    prior_inclusion = prior(distribution = "beta", parameters = list(alpha = 1, beta = 1))
#' )
#'
#' @return return an object of class 'prior'.
#'
#' @inheritParams prior
#' @seealso [prior()]
#' @export
prior_spike_and_slab <- function(prior_parameter,
                                 prior_inclusion = prior(distribution = "spike", parameters = list(location = 0.5)),
                                 prior_weights = 1){
  if(!is.prior(prior_parameter))
    stop("'prior_parameter' must be a prior distribution")
  if(!is.prior(prior_inclusion))
    stop("'prior_inclusion' must be a prior distribution")
  .bt_refuse_nested_improper(prior_parameter, "prior_parameter", reason = .bt_improper_gate_reason)
  .bt_refuse_nested_improper(prior_inclusion, "prior_inclusion", reason = .bt_improper_gate_reason)
  .check_spike_and_slab_inclusion_prior(prior_inclusion)
  .check_prior_weight(prior_weights)
  if(is.prior.point(prior_inclusion) && (prior_inclusion$parameters[["location"]] < 0 | prior_inclusion$parameters[["location"]] > 1))
    stop("The probability parameter of 'prior_inclusion' must be within 0 and 1.")
  if(!is.prior.point(prior_inclusion) && (prior_inclusion$truncation[["lower"]] < 0 | prior_inclusion$truncation[["upper"]] > 1))
    stop("The range of the probability parameter (set via the 'truncation' argument) of 'prior_inclusion' must be within 0 and 1.")

  # Create the spike component (point at 0)
  if(is.prior.factor(prior_parameter)){
    if(is.prior.ordered(prior_parameter)){
      stop(
        "For ordered factor priors, put spike-and-slab behavior on the 'total' prior inside prior_ordered().",
        call. = FALSE
      )
    }
    # For factor priors, create a factor spike
    priors_type <- .get_prior_factor_list_type(list(prior_parameter))
    contrast_type <- gsub("prior.", "", priors_type[["class"]], fixed = TRUE)

    spike_component <- prior_factor(
      distribution = "point",
      parameters   = list(location = 0),
      contrast     = contrast_type
    )
  } else {
    # For simple priors, create a simple spike
    spike_component <- prior(
      distribution = "point",
      parameters   = list(location = 0)
    )
  }

  # Create the mixture using the mixture backend
  mixture_output <- prior_mixture(
    prior_list = list(prior_parameter, spike_component),
    components = c("alternative", "null")
  )

  # Store inclusion prior as attribute so it can be retrieved by helper functions
  attr(mixture_output, "inclusion_prior") <- prior_inclusion
  attr(mixture_output, "model_prior_weights") <- prior_weights

  # Add spike_and_slab classes for specialized behavior while keeping mixture functionality
  if(is.prior.factor(prior_parameter)){
    # obtain and store the contrast type
    priors_type <- .get_prior_factor_list_type(list(prior_parameter))

    class(mixture_output) <- c("prior", "prior.spike_and_slab", "prior.factor_spike_and_slab",
                              class(mixture_output)[-1], priors_type[["class"]])
  }else if(is.prior.simple(prior_parameter)){
    class(mixture_output) <- c("prior", "prior.spike_and_slab", "prior.simple_spike_and_slab",
                              class(mixture_output)[-1])
  }else{
    stop("The 'prior_parameter' must be either a simple or factor prior distribution.")
  }

  return(mixture_output)
}

.check_spike_and_slab_inclusion_prior <- function(prior_inclusion){

  scalar_probability_prior <- is.prior.simple(prior_inclusion) &&
    !is.prior.vector(prior_inclusion) &&
    !is.prior.factor(prior_inclusion) &&
    !is.prior.simplex(prior_inclusion) &&
    !is.prior.weightfunction(prior_inclusion) &&
    !is.prior.mixture(prior_inclusion) &&
    !is.prior.spike_and_slab(prior_inclusion) &&
    !is.prior.PET(prior_inclusion) &&
    !is.prior.PEESE(prior_inclusion) &&
    !is_prior_phacking(prior_inclusion) &&
    !is_prior_bias(prior_inclusion)

  if(!scalar_probability_prior){
    stop("'prior_inclusion' must be a scalar probability prior.", call. = FALSE)
  }

  invisible(TRUE)
}

# Helper functions to extract variable and inclusion from spike_and_slab mixture structure
.get_spike_and_slab_variable <- function(spike_and_slab_prior) {
  if (!is.prior.spike_and_slab(spike_and_slab_prior)) {
    stop("This function only works with spike_and_slab priors")
  }

  # Find the alternative component (this is the variable/slab part)
  components    <- attr(spike_and_slab_prior, "components")
  alternative_idx <- which(components == "alternative")

  return(spike_and_slab_prior[[alternative_idx]])
}

.get_spike_and_slab_inclusion <- function(spike_and_slab_prior) {
  if (!is.prior.spike_and_slab(spike_and_slab_prior)) {
    stop("This function only works with spike_and_slab priors")
  }

  return(attr(spike_and_slab_prior, "inclusion_prior"))
}

# The single state that the inclusion prior of a spike-and-slab prior allows:
# 1 (only the slab) for a point at 1 or a Bernoulli with probability 1, 0
# (only the spike) for a point at 0 or a Bernoulli with probability 0, and
# NULL when both states can occur or an expression decides.
.get_spike_and_slab_inclusion_state <- function(spike_and_slab_prior){

  inclusion <- .get_spike_and_slab_inclusion(spike_and_slab_prior)
  if(!is.prior(inclusion) || .is_prior_expression(inclusion)){
    return(NULL)
  }
  value <- if(is.prior.point(inclusion)){
    inclusion$parameters[["location"]]
  }else if(identical(inclusion[["distribution"]], "bernoulli")){
    inclusion$parameters[["probability"]]
  }
  if(!is.numeric(value) || length(value) != 1L || is.na(value) || !value %in% c(0, 1)){
    return(NULL)
  }

  as.numeric(value)
}

#' @title Creates a mixture of prior distributions
#' @description \code{prior_mixture} creates a mixture of prior distributions.
#' This is a more generic version of the \code{prior_spike_and_slab} function.
#'
#' @param prior_list a list of prior distributions to be mixed.
#' @param is_null a logical vector indicating which of the prior distributions
#' should be considered as a null distribution. Defaults to \code{rep(FALSE, length(prior_list))}.
#' @param components a character vector indicating which of the prior distributions
#' belong to the same mixture component (this is an alternative specification to the \code{is_null} argument).
#' Defaults to \code{NULL} (i.e., \code{is_null} is used).
#'
#' @details A mixture of publication-bias priors (PET, PEESE, weight function,
#' p-hacking, composed bias, or none priors) must be named \code{bias} in the
#' prior list of [JAGS_fit()] and [JAGS_add_priors()].
#'
#' The \code{prior_weights} of the components are their prior odds,
#' and any positive finite weights construct a mixture. Weights that cannot be
#' normalized in double precision (their sum, accumulated in double precision,
#' overflows or is below \code{.Machine$double.xmin}) are refused when a
#' component is drawn from them: when the mixture is sampled (\code{rng()},
#' initial values, prior draws) or fitted (its JAGS prior). The error has class
#' \code{BayesTools_mixture_weights_unnormalizable}, which inherits
#' \code{BayesTools_prior_input}, and the fields \code{prior_weights} and
#' \code{total} (their sum in double precision). Rescaling all weights by a
#' common factor that makes their sum representable keeps the odds. A
#' component whose prior probability underflows to zero is never drawn from
#' the prior, and a mixture with a single component is never refused.
#'
#' @return A prior object of class \code{prior.mixture} (with the classes of a
#' factor, ordered or simple mixture where the components have them) that
#' holds the component priors with their \code{prior_weights} and \code{components}.
#'
#' @seealso [prior()]
#' @export
prior_mixture <- function(prior_list, is_null = rep(FALSE, length(prior_list)), components = NULL){

  .check_prior_list(prior_list, allow_expressions = TRUE)
  .bt_refuse_nested_improper(prior_list, "prior_list", reason = .bt_improper_gate_reason)
  check_bool(is_null, "is_null",       check_length = length(prior_list), allow_NULL = TRUE)
  check_char(components, "components", check_length = length(prior_list), allow_NULL = TRUE)
  if(is.null(is_null) && is.null(components))
    stop("Either 'is_null' or 'components' must be specified.")

  if(is.null(components)){
    components <- ifelse(is_null, "null", "alternative")
  }

  for(i in seq_along(prior_list)){
    attr(prior_list[[i]], "component") <- components[i]
  }


  # distinguish normal, factor, and publication bias mixture priors
  if(any(sapply(prior_list, is.prior.factor))){

    # test that the prior is either a factor prior or a spike prior
    if(!all(sapply(prior_list, is.prior.factor) | sapply(prior_list, is.prior.point) | sapply(prior_list, is.prior.none)))
      stop("Factor prior mixture requires that all priors are either factor priors or spike prior distributions")

    # ordered containers have no point or none components of their own
    if(any(vapply(prior_list, is.prior.ordered, logical(1))) &&
       any(vapply(prior_list, function(p) is.prior.point(p) || is.prior.none(p), logical(1)))){
      stop("Ordered prior containers can be mixed only with other ordered prior containers. Put point or spike behavior on the 'total' prior inside prior_ordered().", call. = FALSE)
    }

    # obtain and store the contrast type
    priors_type <- .get_prior_factor_list_type(prior_list)

    # change prior none/scalar spikes into factor prior spikes (an explicit
    # point factor prior keeps its declared contrast); a 'multiply_by'
    # attribute is kept so that formula validation can refuse it
    for(i in seq_along(prior_list)){
      if(is.prior.point(prior_list[[i]]) && !is.prior.factor(prior_list[[i]])){
        # Save mixture metadata before recreating the factor-compatible prior.
        component_attr <- attr(prior_list[[i]], "component", exact = TRUE)
        multiply_by    <- attr(prior_list[[i]], "multiply_by", exact = TRUE)
        prior_weight   <- .prior_model_weight(prior_list[[i]])
        prior_list[[i]] <- prior_factor(
          distribution = "point",
          parameters   = list(location = prior_list[[i]][["parameters"]][["location"]]),
          prior_weights = prior_weight,
          contrast     = gsub("prior.", "", priors_type[["class"]], fixed = TRUE)
        )
        attr(prior_list[[i]], "component")   <- component_attr
        attr(prior_list[[i]], "multiply_by") <- multiply_by
      }else if(is.prior.none(prior_list[[i]])){
        # Save mixture metadata before recreating the factor-compatible prior.
        component_attr <- attr(prior_list[[i]], "component", exact = TRUE)
        multiply_by    <- attr(prior_list[[i]], "multiply_by", exact = TRUE)
        prior_weight   <- .prior_model_weight(prior_list[[i]])
        prior_list[[i]] <- prior_factor(
          distribution = "point",
          parameters   = list(location = 0),
          prior_weights = prior_weight,
          contrast     = gsub("prior.", "", priors_type[["class"]], fixed = TRUE)
        )
        attr(prior_list[[i]], "component")   <- component_attr
        attr(prior_list[[i]], "multiply_by") <- multiply_by
      }
    }

    attr(prior_list, "K")  <- priors_type[["K"]]
    class(prior_list)      <- c("prior", "prior.factor_mixture", "prior.mixture", priors_type[["class"]])


  }else if(any(sapply(prior_list, is.prior.PET)) || any(sapply(prior_list, is.prior.PEESE)) ||
           any(sapply(prior_list, is.prior.weightfunction)) || any(sapply(prior_list, is_prior_phacking)) ||
           any(sapply(prior_list, is_prior_bias))){

    # test that the prior is either a PET, PEESE, weightfunction, p-hacking,
    # composed bias, or none prior
    if(!all(sapply(prior_list, is.prior.PET) | sapply(prior_list, is.prior.PEESE) |
            sapply(prior_list, is.prior.weightfunction) | sapply(prior_list, is_prior_phacking) |
            sapply(prior_list, is_prior_bias) | sapply(prior_list, is.prior.none)))
      stop("Publication-bias prior mixtures require PET, PEESE, weightfunction, p-hacking, composed bias, or none prior distributions.")

    class(prior_list) <- c("prior", "prior.bias_mixture", "prior.mixture")


  }else if(any(sapply(prior_list, is.prior.simple))){

    # test that all priors are simple priors
    if(!all(sapply(prior_list, is.prior.simple) | sapply(prior_list, is.prior.none)))
      stop("Simple prior mixture requires that all priors are simple prior distributions")

    # change none into prior spikes
    for(i in seq_along(prior_list)){
      if(is.prior.none(prior_list[[i]])){
        prior_weight <- .prior_model_weight(prior_list[[i]])
        multiply_by  <- attr(prior_list[[i]], "multiply_by", exact = TRUE)
        prior_list[[i]] <- prior(
          distribution = "point",
          parameters   = list(location = 0),
          prior_weights = prior_weight
        )
        attr(prior_list[[i]], "multiply_by") <- multiply_by
      }
    }

    class(prior_list) <- c("prior", "prior.simple_mixture", "prior.mixture")

  }else{
    stop("The prior mixture must contain either factors, publication bias components, or simple prior distributions.")
  }

  attr(prior_list, "components")    <- components
  attr(prior_list, "prior_weights") <- sapply(prior_list, .prior_model_weight)

  return(prior_list)
}
