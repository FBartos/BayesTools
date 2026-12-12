#### elementary prior related functions ####
#' @title Elementary prior related functions
#'
#' @description Density (pdf / lpdf), distribution
#' function (cdf / ccdf), quantile function (quant),
#' random generation (rng), mean, standard deviation (sd),
#' and marginal variants of the functions (mpdf, mlpf, mcdf,
#' mccdf, mquant) for prior distributions.
#' Joint quantiles are unavailable for vector factor priors; use
#' \code{mquant()} for their marginal quantiles.
#' The marginal methods and \code{var()}/\code{sd()} of a bound orthonormal or
#' mean-difference \code{mnormal}/\code{mt} factor prior describe its
#' continuous levels: they take the scale of each level from the declared
#' factor design, a level whose design row vanishes identically (the reference
#' level of a treatment factor inside an interaction) is the atom at zero that
#' the cell declares and does not enter the common scale, and levels whose
#' non-zero rows differ in norm have no common marginal and refuse.
#' Missing evaluation values \code{NA_real_} and \code{NaN} propagate distinctly
#' through density, distribution and quantile methods for moment, inverse-moment
#' and inverse-gamma scalar priors, including their marginal methods. Generic
#' scalar CDF and complementary CDF methods also retain this distinction under
#' truncation. This statement does not cover truncated Normal quantiles.
#' Continuous truncation uses logarithmic interval masses, including separate
#' signed radial intervals for nonlocal priors. An unresolved positive
#' normalizer stops with \code{BayesTools_numerical_unavailable} before a
#' cached density evaluator or bridge calculation is constructed. Existing
#' Normal-only rounding adjustments are retained; other truncated quantiles
#' never clip an unavailable result into their bounds.
#' Ordinary Gamma normalization is unavailable for a numeric subnormal shape
#' when truncation cuts its positive support: finite base R log tails can be
#' wrong in this floating-point regime. Constructors retain their supported
#' parameter domain and whole-positive-support mass remains exactly one.
#' Raw untruncated base R Gamma extreme calculations are not certified by this
#' normalization guard.
#'
#' Valid interior numerical failures give \code{NaN} with one
#' \code{BayesTools_numerical_unavailable} warning per vector. Established
#' inverse-gamma or nonlocal natural density or quantile range limits retain
#' their raw zero or infinite result with \code{BayesTools_numerical_range_limit}.
#' Ordinary family density range results retain their existing behavior when
#' their log density is available. Both numerical classes inherit
#' \code{BayesTools_numerical_condition}, \code{warning}, and \code{condition}.
#' Conditions record \code{operation}, \code{family}, \code{requested_scale},
#' \code{indices}, and \code{reason}, with \code{call = NULL}. Exact support
#' endpoints and rounded natural probabilities with available log tails do
#' not warn. Sampling failures are errors additionally inheriting
#' \code{BayesTools_prior_rng_unavailable}; all original uniforms are consumed
#' before signaling. Finite-required consumers and JAGS refuse unavailable
#' draws, density values, and normalization, without redraw or model repair.
#'
#' @details Numeric Dirichlet concentrations must be finite and at least
#' \code{0.01}. This supported-input minimum does not guarantee representable
#' draws for every accepted specification. Dirichlet and cumulative
#' weight-function \code{rng()} calls stop with class
#' \code{BayesTools_dirichlet_rng_unavailable}, parent class
#' \code{BayesTools_prior_rng_unavailable}, and classes \code{error} and
#' \code{condition} if sampling produces non-finite entries, entries outside
#' \code{[0, 1]}, or a simplex row with zero total. The condition has
#' \code{call = NULL} and message: "Dirichlet draws are unavailable because
#' sampling produced non-finite or degenerate simplex draws. Use a less extreme
#' 'alpha' specification." There is no retry or repair. Individual rounded
#' zero or one entries are retained and do not represent new prior atoms.
#' Ordinary expression-valued Dirichlet priors retain their JAGS-only support;
#' R random generation refuses priors containing parameter expressions.
#'
#' @param x prior distribution
#' @param y vector of observations
#' @param q vector or matrix of quantiles
#' @param p vector of probabilities
#' @param n number of observations
#' @param ... additional arguments of \code{rng()}; the other functions
#'   ignore them. \code{transform_factor_samples} (default \code{TRUE}):
#'   whether the samples of orthonormal, mean-difference and ordered factor
#'   priors are transformed to the level scale (\code{FALSE}: the raw
#'   coefficients); \code{sample_components} (default \code{FALSE}): whether
#'   mixture and spike-and-slab priors return the sampled component (or
#'   inclusion indicator) instead of the values;
#'   \code{quantity} (ordered priors only, default \code{"level"}): the
#'   draws returned, one of \code{"level"} (the transformed level samples),
#'   \code{"coefficient"} and \code{"increment"} (the raw coefficients),
#'   \code{"total"} (the totals of the ordered sums) or \code{"allocation"}
#'   (the allocation shares).
#'
#' @examples
#' # create a standard normal prior distribution
#' p1 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1))
#'
#' # generate a random sample from the prior
#' rng(p1, 10)
#'
#' # compute cumulative density function
#' cdf(p1, 0)
#'
#' # obtain quantile
#' quant(p1, .5)
#'
#' # compute probability density
#' pdf(p1, c(0, 1, 2))
#'
#' @return \code{pdf} (\code{mpdf}) and \code{lpdf} (\code{mlpdf}) give
#' the (marginal) density and the log of (marginal) density,
#' \code{cdf} (\code{mcdf}) and \code{ccdf} (\code{mccdf}) give the
#' (marginal) distribution and the complement of (marginal) distribution function,
#' \code{quant} (\code{mquant}) give the (marginal) quantile function,
#' and \code{rng} generates random deviates for an object of class 'prior'.
#' For an improper prior ([prior_jeffreys()]), \code{pdf} returns the
#' unnormalized kernel (\code{1} on the real line or \code{1 / x} on
#' \code{(0, Inf)}, \code{0} outside the support) and \code{lpdf} its
#' logarithm (\code{0} or \code{-log(x)}, \code{-Inf} outside); the other
#' functions stop with a condition of class \code{BayesTools_prior_improper}.
#'
#' @exportS3Method rng prior
#' @exportS3Method cdf prior
#' @exportS3Method ccdf prior
#' @exportS3Method quant prior
#' @exportS3Method lpdf prior
#' @exportS3Method pdf prior
#' @exportS3Method mcdf prior
#' @exportS3Method mccdf prior
#' @exportS3Method mquant prior
#' @exportS3Method mlpdf prior
#' @exportS3Method mpdf prior
#' @name prior_functions
NULL


.prior_stop_unsupported_method <- function(method, prior){

  if(is_prior_phacking(prior) || is_prior_bias(prior)){
    .selection_prior_stop_unsupported_generic(method, prior)
  }
  kind <- if(is.prior.ordered(prior)){
    "ordered priors"
  }else if(is.prior.none(prior)){
    "'prior_none()' priors"
  }else if(is.prior.spike_and_slab(prior)){
    "spike and slab priors"
  }else if(is.prior.mixture(prior)){
    "prior mixtures"
  }else{
    "this prior distribution"
  }
  stop(sprintf("No %s is implemented for %s.", method, kind), call. = FALSE)
}


# The draws of a spike-and-slab prior with their components, in the order of
# the random-number stream of rng(): the inclusion probabilities, the
# inclusion indicators (1 = slab), and the slab ('variable') draws; the value
# is the slab draw times the indicator.
.rng_spike_and_slab_parts <- function(prior, n, transform_factor_samples = TRUE,
                                      sample_components = FALSE){

  info <- .bt_fi_info(prior)
  if(is.null(info)){
    inclusion_probability <- rng(.get_spike_and_slab_inclusion(prior), n)
  }else{
    joint <- .bt_fi_draws(info$joint, n)
    inclusion_probability <- joint$rates[[info$term]]
  }
  if(!is.numeric(inclusion_probability) || !is.null(dim(inclusion_probability)) ||
     length(inclusion_probability) != n ||
     anyNA(inclusion_probability) || any(!is.finite(inclusion_probability)) ||
     any(inclusion_probability < 0 | inclusion_probability > 1)){
    stop("'prior_inclusion' must generate scalar probabilities within 0 and 1.", call. = FALSE)
  }
  inclusion <- if(is.null(info)) stats::rbinom(n, size = 1, prob = inclusion_probability) else
    as.numeric(joint$G[, info$term])
  if(sample_components){
    return(list(inclusion = inclusion))
  }

  variable <- if(inherits(prior, "prior.factor_spike_and_slab") &&
                 is.matrix(attr(prior, "factor_design", exact = TRUE)) &&
                 !is.prior.ordered(.get_spike_and_slab_variable(prior))){
    .bt_rng_bound_factor_component(.get_spike_and_slab_variable(prior), n,
      prior, transform_factor_samples)
  }else{
    rng(.get_spike_and_slab_variable(prior), n,
        transform_factor_samples = transform_factor_samples)
  }
  list(
    value                 = variable * inclusion,
    inclusion             = inclusion,
    inclusion_probability = inclusion_probability,
    variable              = variable
  )
}

# The components of 'n' draws from a mixture with the given prior weights, in
# the random-number stream of rng(): also the starting component of every
# mixture's indicator in the JAGS initial values.
.rng_mixture_components <- function(prior_weights, n){

  .check_mixture_prior_weights(prior_weights)
  sample(seq_along(prior_weights), size = n, replace = TRUE, prob = prior_weights)
}

# Raw factor coefficients take their dimension from the bound factor levels when
# the prior itself leaves it unresolved ('K' is NA).
.prior_factor_resolve_dimension <- function(prior){
  if(is.prior.factor(prior) && isTRUE(is.na(prior$parameters[["K"]])) && !is.null(attr(prior, "levels"))){
    prior$parameters[["K"]] <- .get_prior_factor_levels(prior)
  }
  prior
}

#### joint distribution functions ####
#' @rdname prior_functions
rng.prior   <- function(x, n, ...){

  prior <- x

  .check_n(n)
  .check_prior(prior)
  if(is.prior.improper(prior)) .bt_prior_improper_stop(prior, "rng()")

  dots  <- list(...)
  if(!is.null(dots[["transform_factor_samples"]])){
    check_bool(dots[["transform_factor_samples"]], "transform_factor_samples")
    transform_factor_samples <- dots[["transform_factor_samples"]]
  }else{
    transform_factor_samples <- TRUE
  }
  if(is.prior.R2(prior)){
    return(.bt_R2_prior_method(prior, "rng", n, transform_factor_samples = transform_factor_samples))
  }
  if(is.prior.R2_budget(prior)){
    return(.bt_R2_core_method(prior, "rng", n))
  }
  if(!is.null(dots[["sample_components"]])){
    check_bool(dots[["sample_components"]], "sample_components")
    sample_components <- dots[["sample_components"]]
  }else{
    sample_components <- FALSE
  }

  if(is.prior.regularized_term(prior)){
    draws <- .bt_regularized_draw_columns(prior, "coefficient", n, new.env(parent = emptyenv()))
    if(!is.prior.factor(prior)) return(as.vector(draws))
    design <- attr(prior, "factor_design", exact = TRUE)
    if(transform_factor_samples && is.matrix(design)) draws <- draws %*% t(design)
    return(unname(draws))
  }

  if(is.prior.spike_and_slab(prior)){

    block <- attr(prior, "g_term", exact = TRUE)
    if(!is.null(block)){
      draws <- .bt_g_draws(block, n)
      j <- attr(prior, "g_index", exact = TRUE)
      included <- as.numeric(draws$active[, j])
      if(sample_components) return(included)
      return(structure(draws$u[, j] * included, inclusion = included))
    }
    parts <- .rng_spike_and_slab_parts(
      prior, n,
      transform_factor_samples = transform_factor_samples,
      sample_components        = sample_components
    )
    if(sample_components)
      return(parts$inclusion)

    x <- parts$value
    attr(x, "inclusion") <- parts$inclusion

  }else if(is.prior.mixture(prior)){

    .bt_fi_require_marginal(prior)
    components <- .rng_mixture_components(attr(prior, "prior_weights"), n)

    if(sample_components)
      return(components)

    if(inherits(prior, "prior.bias_mixture")){

      branch_info <- lapply(prior, .selection_branch_info)
      spec        <- selection_backend_spec(prior, include_init = FALSE)

      is_PET        <- sapply(prior, is.prior.PET)
      is_PEESE      <- sapply(prior, is.prior.PEESE)
      has_selection <- vapply(branch_info, function(x) !is.null(x$selection), logical(1))
      has_phacking  <- vapply(branch_info, function(x) !is.null(x$phacking),  logical(1))

      out_names <- character()
      if(any(has_selection)){
        omega_names <- paste0("omega[", seq_len(spec$step$n_bins), "]")
        out_names   <- c(out_names, omega_names)

        selection_priors <- lapply(branch_info[has_selection], function(x) x$selection)
        omega_mapping    <- weightfunctions_mapping(selection_priors, one_sided = TRUE)
        selection_index  <- which(has_selection)
      }
      if(any(has_phacking)){
        out_names <- c(out_names, "alpha", "pi_null")
      }
      if(any(is_PET)){
        out_names <- c(out_names, "PET")
      }
      if(any(is_PEESE)){
        out_names <- c(out_names, "PEESE")
      }

      x <- matrix(0, nrow = n, ncol = length(out_names))
      colnames(x) <- out_names
      if(any(has_selection)){
        x[, omega_names] <- 1
      }

      for(component in unique(components)){
        component_rows <- component == components
        n_component    <- sum(component_rows)

        if(has_selection[component]){
          selection_i <- match(component, selection_index)
          selection_samples <- rng(branch_info[[component]]$selection, n_component)
          x[component_rows, omega_names] <- selection_samples[, paste0("omega[", omega_mapping[[selection_i]], "]"), drop = FALSE]
        }

        if(has_phacking[component]){
          phacking_samples <- rng(branch_info[[component]]$phacking, n_component)
          x[component_rows, c("alpha", "pi_null")] <- phacking_samples[, c("alpha", "pi_null"), drop = FALSE]
        }

        if(is_PET[component]){
          x[component_rows, "PET"] <- rng(prior[[component]], n_component, transform_factor_samples = FALSE)
        }
        if(is_PEESE[component]){
          x[component_rows, "PEESE"] <- rng(prior[[component]], n_component, transform_factor_samples = FALSE)
        }
      }

    }else if(inherits(prior, "prior.factor_mixture")){

      prior_type <- .get_prior_factor_list_type(prior)

      bound_design <- attr(prior, "factor_design", exact = TRUE)
      ordered_components <- which(vapply(prior, is.prior.ordered, logical(1)))
      if(length(ordered_components) > 0L) bound_design <- NULL
      if(is.matrix(bound_design)){
        .get_prior_factor_levels(prior)
        x <- matrix(NA_real_, nrow = n,
          ncol = if(transform_factor_samples) nrow(bound_design) else ncol(bound_design))
      }else if(transform_factor_samples && length(ordered_components) > 0L){
        # ordered components transform to their level count (K + 1 for
        # 'cumulative', K for 'cumulative_levels'), which their design declares
        x <- matrix(NA, nrow = n,
          ncol = nrow(.factor_term_design_from_metadata(prior[[ordered_components[1L]]])$design))
      }else if(transform_factor_samples){
        x <- matrix(NA, nrow = n, ncol = prior_type[["K"]] + 1)
      }else{
        x <- matrix(NA, nrow = n, ncol = prior_type[["K"]])
      }

      for(component in unique(components)){
        x[component == components,] <- if(is.matrix(bound_design)){
          .bt_rng_bound_factor_component(prior[[component]], sum(component == components),
            prior, transform_factor_samples)
        }else{
          rng(prior[[component]], sum(component == components), transform_factor_samples = transform_factor_samples)
        }
      }

    }else if(inherits(prior, "prior.simple_mixture")){

      x <- rep(NA, n)
      for(component in unique(components)){
        x[component == components] <- rng(prior[[component]], sum(component == components))
      }

    }else{
      stop("unsupported prior mixture type")
    }


    attr(x, "components") <- components

  }else if(is.prior.ordered(prior)){

    quantity <- if(is.null(dots[["quantity"]])) "level" else dots[["quantity"]]
    x <- .prior_ordered_rng(
      prior = prior,
      n = n,
      transform_factor_samples = transform_factor_samples,
      quantity = quantity
    )

  }else if(is.prior.simple(prior)){

    x <- .prior_simple_rng(prior, n)

  }else if(transform_factor_samples && (is.prior.orthonormal(prior) | is.prior.meandif(prior))){

    par1 <- switch(
      prior[["distribution"]],
      "mnormal" = prior$parameter[["mean"]],
      "mt"      = prior$parameter[["location"]],
      "mpoint"  = prior$parameter[["location"]]
    )

    if(length(par1) != 1){
      stop("unsported distribution specification in 'rng' -- non-symmetric")
    }

    if(par1 != 0){
      stop("the orthonormal/meandif prior distribution must be centered")
    }

    if(is.na(prior$parameters[["K"]]) && !is.null(attr(prior, "levels"))){
      prior$parameters[["K"]] <- .get_prior_factor_levels(prior)
    }else if(is.na(prior$parameters[["K"]])){
      prior$parameters[["K"]] <- 1
      warning("number of factor levels / dimensionality of the prior distribution was not specified -- assuming two factor levels")
    }

    par1 <- rep(0, prior$parameter[["K"]])

    if(prior[["distribution"]] %in% c("mnormal", "mt")){
      par2 <- diag(switch(
        prior[["distribution"]],
        "mnormal" = prior$parameter[["sd"]]^2,
        "mt"      = prior$parameter[["scale"]]^2
      ), ncol = prior$parameter[["K"]], nrow = prior$parameter[["K"]])
    }

    x <- switch(
      prior[["distribution"]],
      "mnormal"    = mvtnorm::rmvnorm(n, mean = par1, sigma = par2),
      "mt"         = mvtnorm::rmvt(n, delta = par1, sigma = par2, df = prior$parameter[["df"]], type = "shifted"),
      "mpoint"     = rmpoint(n, location = par1)
    )


    if(is.prior.orthonormal(prior)){
      x <- x %*% t(contr.orthonormal(1:(prior$parameters[["K"]] + 1)))
    }else if(is.prior.meandif(prior)){
      x <- x %*% t(contr.meandif(1:(prior$parameters[["K"]] + 1)))
    }

  }else if(is.prior.vector(prior)){

    if(prior[["distribution"]] != "mpoint")
      .check_vector_truncation_unsupported(prior$truncation)

    if(prior[["distribution"]] == "dirichlet"){
      return(.prior_dirichlet_rng(prior, n))
    }

    # Raw factor coefficients (transform_factor_samples = FALSE) take their
    # dimension from the bound factor levels, as the transformed draws do.
    prior <- .prior_factor_resolve_dimension(prior)

    par1 <- switch(
      prior[["distribution"]],
      "mnormal" = prior$parameter[["mean"]],
      "mt"      = prior$parameter[["location"]],
      "mpoint"  = prior$parameter[["location"]]
    )

    if(length(par1) != 1){
      stop("unsported distribution specification in 'rng' -- non-symmetric")
    }

    # TODO: generalize this to priors with covariances
    par1 <- rep(par1, length = prior$parameter[["K"]])

    if(prior[["distribution"]] %in% c("mnormal", "mt")){
      par2 <- diag(switch(
        prior[["distribution"]],
        "mnormal" = prior$parameter[["sd"]]^2,
        "mt"      = prior$parameter[["scale"]]^2
      ), ncol = prior$parameter[["K"]], nrow = prior$parameter[["K"]])
    }

    x <- switch(
      prior[["distribution"]],
      "mnormal"    = mvtnorm::rmvnorm(n, mean = par1, sigma = par2),
      "mt"         = mvtnorm::rmvt(n, delta = par1, sigma = par2, df = prior$parameter[["df"]], type = "shifted"),
      "mpoint"     = rmpoint(n, location = par1)
    )

  }else if(is.prior.weightfunction(prior)){

    x <- .weightfunction_rng(prior, n)

  }else if(is_prior_phacking(prior)){

    alpha <- rng(prior$alpha, n)
    x <- cbind(
      alpha   = alpha,
      pi_null = phack_pi_null(alpha, prior$form, prior$source, prior$destination, target = prior$target)
    )

  }else if(is_prior_bias(prior)){

    selection_backend_spec(prior, include_init = FALSE)

    x <- NULL
    if(!is.null(prior$selection)){
      x <- cbind(x, rng(prior$selection, n))
    }
    if(!is.null(prior$phacking)){
      x <- cbind(x, rng(prior$phacking, n))
    }

  }else{

    .prior_stop_unsupported_method("random generation", prior)

  }

  return(x)
}
#' @rdname prior_functions
cdf.prior   <- function(x, q, ...){

  prior <- x

  .check_q(as.vector(q))
  .check_prior(prior)
  if(is.prior.improper(prior)) .bt_prior_improper_stop(prior, "cdf()")
  .check_regularized_joint_method(prior, "cdf")
  if(is.prior.R2(prior)){
    return(.bt_R2_prior_method(prior, "cdf", q))
  }
  if(is.prior.R2_budget(prior)){
    return(.bt_R2_core_method(prior, "cdf", q))
  }

  if(is.prior.spike_and_slab(prior)){

    if(!is.null(attr(prior, "g_term", exact = TRUE))) .bt_g_gate_stop("The coefficient prior law")
    stop("No cdfs are implemented for spike and slab priors.")

  }else if(is.prior.mixture(prior)){

    stop("No cdfs are implemented for prior mixtures.")

  }else if(is.prior.simple(prior)){

    p <- .prior_simple_cdf(prior, q)

  }else if(is.prior.vector(prior)){

    stop("No cdfs are implemented for vector priors.")

  }else if(is.prior.weightfunction(prior)){

    stop("Only marginal cdfs are implemented for prior weightfunctions.")

  }else if(is_prior_phacking(prior) || is_prior_bias(prior)){

    .selection_prior_stop_unsupported_generic("cdf", prior)

  }else{

    .prior_stop_unsupported_method("cdf", prior)

  }

  return(p)
}
#' @rdname prior_functions
ccdf.prior  <- function(x, q, ...){

  prior <- x

  .check_q(as.vector(q))
  .check_prior(prior)
  if(is.prior.improper(prior)) .bt_prior_improper_stop(prior, "ccdf()")
  .check_regularized_joint_method(prior, "ccdf")
  if(is.prior.R2(prior)){
    return(.bt_R2_prior_method(prior, "ccdf", q))
  }
  if(is.prior.R2_budget(prior)){
    return(.bt_R2_core_method(prior, "ccdf", q))
  }

  if(is.prior.spike_and_slab(prior)){

    if(!is.null(attr(prior, "g_term", exact = TRUE))) .bt_g_gate_stop("The coefficient prior law")
    stop("No ccdf are implemented for spike and slab priors.")

  }else if(is.prior.mixture(prior)){

    stop("No ccdf are implemented for prior mixtures.")

  }else if(is.prior.simple(prior)){

    p <- .prior_simple_ccdf(prior, q)

  }else if(is.prior.vector(prior)){

    stop("No cdfs are implemented for vector priors.")

  }else if(is.prior.weightfunction(prior)){

    stop("Only marginal ccdf functions are implemented for prior weightfunctions.")

  }else if(is_prior_phacking(prior) || is_prior_bias(prior)){

    .selection_prior_stop_unsupported_generic("ccdf", prior)

  }else{

    .prior_stop_unsupported_method("ccdf", prior)

  }

  return(p)
}
#' @rdname prior_functions
lpdf.prior  <- function(x, y, ...){

  prior <- x
  x     <- y

  .check_x(as.vector(x))
  .check_prior(prior)
  .check_regularized_joint_method(prior, "lpdf")

  .prior_joint_lpdf(prior, x, "lpdf")
}
# The joint log density; 'method' names the public function in the refusals
# (pdf() evaluates the same density).
.prior_joint_lpdf <- function(prior, x, method){

  # the unnormalized kernel of an improper prior
  if(is.prior.improper(prior)){
    return(.bt_improper_lpdf(prior, x))
  }
  if(is.prior.R2(prior)){
    return(.bt_R2_prior_method(prior, "lpdf", x))
  }
  if(is.prior.R2_budget(prior)){
    return(.bt_R2_core_method(prior, "lpdf", x))
  }
  if(is.prior.spike_and_slab(prior)){

    if(!is.null(attr(prior, "g_term", exact = TRUE))) .bt_g_gate_stop("The coefficient prior law")
    stop(sprintf("No %s are implemented for spike and slab priors.", method), call. = FALSE)

  }else if(is.prior.mixture(prior)){

    stop(sprintf("No %s are implemented for prior mixtures.", method), call. = FALSE)

  }else if(is.prior.simple(prior)){

    log_lik <- .prior_simple_lpdf(prior, x)

  }else if(is.prior.vector(prior)){

    if(prior[["distribution"]] != "mpoint")
      .check_vector_truncation_unsupported(prior$truncation)

    if(prior[["distribution"]] == "dirichlet"){
      return(.prior_dirichlet_lpdf(prior, x))
    }

    # The density is over the raw coefficients, whose dimension comes from the
    # bound factor levels as in rng().
    prior <- .prior_factor_resolve_dimension(prior)

    par1 <- switch(
      prior[["distribution"]],
      "mnormal" = prior$parameter[["mean"]],
      "mt"      = prior$parameter[["location"]],
      "mpoint"  = prior$parameter[["location"]]
    )

    # TODO: generalize this to priors with covariances
    par1 <- rep(par1, length = prior$parameter[["K"]])

    if(prior[["distribution"]] %in% c("mnormal", "mt")){
      par2 <- diag(switch(
        prior[["distribution"]],
        "mnormal" = prior$parameter[["sd"]]^2,
        "mt"      = prior$parameter[["scale"]]^2
      ), ncol = prior$parameter[["K"]], nrow = prior$parameter[["K"]])
    }

    if(identical(prior[["distribution"]], "mnormal") &&
       !.prior_density_full_precision(prior$parameter[["sd"]]^2)){
      # diag(sd^2) is 0 for sd below 1e-154 (the log density was Inf), Inf above
      # 1e154 and rounded when subnormal: a representability limit, refused
      .prior_numerical_signal("density", "mnormal", "log", 1L,
        "The covariance sd^2 of the coordinates is not representable in double precision",
        range = TRUE, error = TRUE)
    }

    log_lik <- switch(
      prior[["distribution"]],
      # par2 is freshly constructed as diagonal above. Revisit this if general
      # covariance is supported; all other dmvnorm checks remain in effect.
      "mnormal"    = mvtnorm::dmvnorm(x, mean = par1, sigma = par2, log = TRUE, checkSymmetry = FALSE),
      "mt"         = mvtnorm::dmvt(x, delta = par1, sigma = par2, df = prior$parameter[["df"]], type = "shifted", log = TRUE),
      "mpoint"     = dmpoint(x, location = par1, log = TRUE)
    )

  }else if(is.prior.weightfunction(prior)){

    stop(sprintf("Only marginal %s are implemented for prior weightfunctions.", method), call. = FALSE)

  }else if(is_prior_phacking(prior) || is_prior_bias(prior)){

    .selection_prior_stop_unsupported_generic(method, prior)

  }else{

    .prior_stop_unsupported_method(method, prior)

  }

  return(log_lik)
}
#' @rdname prior_functions
pdf.prior   <- function(x, y, ...){

  prior <- x
  x     <- y

  .check_x(as.vector(x))
  .check_prior(prior)
  .check_regularized_joint_method(prior, "pdf")

  if(is.prior.R2(prior)){
    lik <- .bt_R2_prior_method(prior, "pdf", x)
  }else if(is.prior.R2_budget(prior)){
    lik <- .bt_R2_core_method(prior, "pdf", x)
  }else if(is.prior.simple(prior)){
    lik <- .prior_simple_pdf(prior, x)
  }else{
    log_lik <- .prior_joint_lpdf(prior, x, "pdf")
    lik     <- exp(log_lik)
  }

  return(lik)
}
#' @rdname prior_functions
quant.prior <- function(x, p, ...){

  prior <- x

  .check_p(p, log.p = FALSE)
  .check_prior(prior)
  if(is.prior.improper(prior)) .bt_prior_improper_stop(prior, "quant()")
  .check_regularized_joint_method(prior, "quant")
  if(is.prior.R2(prior)){
    return(.bt_R2_prior_method(prior, "quant", p))
  }
  if(is.prior.R2_budget(prior)){
    return(.bt_R2_core_method(prior, "quant", p))
  }

  if(is.prior.spike_and_slab(prior)){

    if(!is.null(attr(prior, "g_term", exact = TRUE))) .bt_g_gate_stop("The coefficient prior law")
    stop("No quantile functions are implemented for spike and slab priors.")

  }else if(is.prior.mixture(prior)){

    stop("No quantile functions are implemented for prior mixtures.")

  }else if(is.prior.simple(prior)){

    q <- .prior_simple_quant(prior, p)

  }else if(is.prior.vector(prior) && !is.prior.factor(prior)){

    q <- mquant(prior, p)

  }else if(is.prior.ordered(prior)){

    .prior_stop_unsupported_method("quantile function", prior)

  }else if(is.prior.factor(prior)){

    stop("Joint quantiles are unavailable for factor priors. Use 'mquant()' for marginal quantiles.", call. = FALSE)

  }else if(is.prior.weightfunction(prior)){

    stop("Only marginal quantile functions are implemented for prior weightfunctions.")

  }else if(is_prior_phacking(prior) || is_prior_bias(prior)){

    .selection_prior_stop_unsupported_generic("quantile functions", prior)

  }else{

    .prior_stop_unsupported_method("quantile function", prior)

  }

  return(q)
}

.prior_simple_base_d <- function(prior, x, log = FALSE){

  if(prior$distribution %in% c("hyper_g", "g_normal")) return(.bt_g_density(prior, x, log))
  if(is.prior.regularized_term(prior))
    return(.regularized_marginal(prior, x, density = TRUE, log = log))
  switch(
    prior[["distribution"]],
    "normal"    = stats::dnorm(x, mean = prior$parameters[["mean"]], sd = prior$parameters[["sd"]], log = log),
    "laplace"   = .dlaplace_prior(x, prior$parameters$location, prior$parameters$scale, log = log),
    "lognormal" = stats::dlnorm(x, meanlog = prior$parameters[["meanlog"]], sdlog = prior$parameters[["sdlog"]], log = log),
    "t"         = extraDistr::dlst(x, df = prior$parameters[["df"]], mu = prior$parameters[["location"]], sigma = prior$parameters[["scale"]], log = log),
    "gamma"     = stats::dgamma(x, shape = prior$parameters[["shape"]], rate = prior$parameters[["rate"]], log = log),
    "invgamma"  = .dinvgamma_prior(x, shape = prior$parameters[["shape"]], scale = prior$parameters[["scale"]], log = log),
    "beta"      = stats::dbeta(x, shape1 = prior$parameters[["alpha"]], shape2 = prior$parameters[["beta"]], log = log),
    "bernoulli" = stats::dbinom(x, size = 1, prob = prior$parameters[["probability"]], log = log),
    "exp"       = stats::dexp(x, rate = prior$parameters[["rate"]], log = log),
    "uniform"   = stats::dunif(x, min = prior$parameters[["a"]], max = prior$parameters[["b"]], log = log),
    "moment"    = .dmoment_prior(x, location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], log = log),
    "invmoment" = .dinvmoment_prior(x, location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], df = prior$parameters[["df"]], log = log),
    "point"     = dpoint(x, location = prior$parameters[["location"]], log = log)
  )
}

.prior_simple_base_p <- function(prior, q, lower.tail = TRUE, log.p = FALSE){

  if(prior$distribution %in% c("hyper_g", "g_normal")) return(.bt_g_probability(prior, q, lower.tail, log.p))
  if(is.prior.regularized_term(prior))
    return(.regularized_marginal(prior, q, density = FALSE, log = log.p, lower.tail = lower.tail))
  switch(
    prior[["distribution"]],
    "normal"    = stats::pnorm(q, mean = prior$parameters[["mean"]], sd = prior$parameters[["sd"]], lower.tail = lower.tail, log.p = log.p),
    "laplace"   = .plaplace_prior(q, prior$parameters$location, prior$parameters$scale, lower.tail, log.p),
    "lognormal" = stats::plnorm(q, meanlog = prior$parameters[["meanlog"]], sdlog = prior$parameters[["sdlog"]], lower.tail = lower.tail, log.p = log.p),
    # stats::pt keeps the requested tail exact; extraDistr's upper tail is 1 - p.
    "t"         = stats::pt((q - prior$parameters[["location"]]) / prior$parameters[["scale"]], df = prior$parameters[["df"]], lower.tail = lower.tail, log.p = log.p),
    "gamma"     = stats::pgamma(q, shape = prior$parameters[["shape"]], rate = prior$parameters[["rate"]], lower.tail = lower.tail, log.p = log.p),
    "invgamma"  = .pinvgamma_prior(q, shape = prior$parameters[["shape"]], scale = prior$parameters[["scale"]], lower.tail = lower.tail, log.p = log.p),
    "beta"      = stats::pbeta(q, shape1 = prior$parameters[["alpha"]], shape2 = prior$parameters[["beta"]], lower.tail = lower.tail, log.p = log.p),
    "bernoulli" = stats::pbinom(q, size = 1, prob = prior$parameters[["probability"]], lower.tail = lower.tail, log.p = log.p),
    "exp"       = stats::pexp(q, rate = prior$parameters[["rate"]], lower.tail = lower.tail, log.p = log.p),
    "uniform"   = stats::punif(q, min = prior$parameters[["a"]], max = prior$parameters[["b"]], lower.tail = lower.tail, log.p = log.p),
    "moment"    = .pmoment_prior(q, location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], lower.tail = lower.tail, log.p = log.p),
    "invmoment" = .pinvmoment_prior(q, location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], df = prior$parameters[["df"]], lower.tail = lower.tail, log.p = log.p),
    "point"     = ppoint(q, location = prior$parameters[["location"]], lower.tail = lower.tail, log.p = log.p)
  )
}

.prior_simple_base_q <- function(prior, p, lower.tail = TRUE, log.p = FALSE){

  if(prior$distribution %in% c("hyper_g", "g_normal")) return(.bt_g_quantile(prior, p, lower.tail, log.p))
  if(is.prior.regularized_term(prior)){
    if(log.p && any(is.finite(p) & exp(p) == 0)) .regularized_numerical_unavailable("quantile")
    q <- .regularized_quantile(prior, if(log.p) exp(p) else p)
    return(if(lower.tail) q else -q)
  }
  switch(
    prior[["distribution"]],
    "normal"    = stats::qnorm(p, mean = prior$parameters[["mean"]], sd = prior$parameters[["sd"]], lower.tail = lower.tail, log.p = log.p),
    "laplace"   = .qlaplace_prior(p, prior$parameters$location, prior$parameters$scale, lower.tail, log.p),
    "lognormal" = stats::qlnorm(p, meanlog = prior$parameters[["meanlog"]], sdlog = prior$parameters[["sdlog"]], lower.tail = lower.tail, log.p = log.p),
    "t"         = prior$parameters[["location"]] + prior$parameters[["scale"]] * stats::qt(p, df = prior$parameters[["df"]], lower.tail = lower.tail, log.p = log.p),
    "gamma"     = stats::qgamma(p, shape = prior$parameters[["shape"]], rate = prior$parameters[["rate"]], lower.tail = lower.tail, log.p = log.p),
    "invgamma"  = .qinvgamma_prior(p, shape = prior$parameters[["shape"]], scale = prior$parameters[["scale"]], lower.tail = lower.tail, log.p = log.p),
    "beta"      = stats::qbeta(p, shape1 = prior$parameters[["alpha"]], shape2 = prior$parameters[["beta"]], lower.tail = lower.tail, log.p = log.p),
    "bernoulli" = stats::qbinom(p, size = 1, prob = prior$parameters[["probability"]], lower.tail = lower.tail, log.p = log.p),
    "exp"       = stats::qexp(p, rate = prior$parameters[["rate"]], lower.tail = lower.tail, log.p = log.p),
    "uniform"   = stats::qunif(p, min = prior$parameters[["a"]], max = prior$parameters[["b"]], lower.tail = lower.tail, log.p = log.p),
    "moment"    = .qmoment_prior(p, location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], lower.tail = lower.tail, log.p = log.p),
    "invmoment" = .qinvmoment_prior(p, location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], df = prior$parameters[["df"]], lower.tail = lower.tail, log.p = log.p),
    "point"     = qpoint(p, location = prior$parameters[["location"]], lower.tail = lower.tail, log.p = log.p)
  )
}

.prior_simple_base_r <- function(prior, n){

  if(prior$distribution == "hyper_g") return(.bt_g_quantile(prior, stats::runif(n)))
  if(prior$distribution == "g_normal"){
    if(prior$gated) .bt_g_gate_stop("Sampling an isolated slab")
    return(stats::rnorm(n, 0, prior$parameters$scale * sqrt(rng(prior$g, n))))
  }
  switch(
    prior[["distribution"]],
    "normal"    = stats::rnorm(n, mean = prior$parameters[["mean"]], sd = prior$parameters[["sd"]]),
    "laplace"   = .qlaplace_prior(stats::runif(n), prior$parameters$location, prior$parameters$scale),
    "lognormal" = stats::rlnorm(n, meanlog = prior$parameters[["meanlog"]], sdlog = prior$parameters[["sdlog"]]),
    "t"         = extraDistr::rlst(n, df = prior$parameters[["df"]], mu = prior$parameters[["location"]], sigma = prior$parameters[["scale"]]),
    "gamma"     = stats::rgamma(n, shape = prior$parameters[["shape"]], rate = prior$parameters[["rate"]]),
    "invgamma"  = .rinvgamma_prior(n, shape = prior$parameters[["shape"]], scale = prior$parameters[["scale"]]),
    "beta"      = stats::rbeta(n, shape1 = prior$parameters[["alpha"]], shape2 = prior$parameters[["beta"]]),
    "bernoulli" = stats::rbinom(n, size = 1, prob = prior$parameters[["probability"]]),
    "exp"       = stats::rexp(n, rate = prior$parameters[["rate"]]),
    "uniform"   = stats::runif(n, min = prior$parameters[["a"]], max = prior$parameters[["b"]]),
    "moment"    = .rmoment_prior(n, location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]]),
    "invmoment" = .rinvmoment_prior(n, location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], df = prior$parameters[["df"]]),
    "point"     = rpoint(n, location = prior$parameters[["location"]])
  )
}

.prior_simple_discrete_support <- function(prior){

  switch(
    prior[["distribution"]],
    "bernoulli" = c(0, 1)
  )
}

.prior_simple_discrete_prob <- function(prior){

  switch(
    prior[["distribution"]],
    "bernoulli" = c(1 - prior$parameters[["probability"]], prior$parameters[["probability"]])
  )
}

.prior_simple_truncated_discrete <- function(prior){

  support <- .prior_simple_discrete_support(prior)
  prob    <- .prior_simple_discrete_prob(prior)
  keep    <- support >= prior$truncation[["lower"]] & support <= prior$truncation[["upper"]]

  support <- support[keep]
  prob    <- prob[keep]

  if(length(support) == 0 || sum(prob) <= 0){
    stop("The truncated discrete prior has no probability mass in its support.", call. = FALSE)
  }

  list(
    support = support,
    prob    = prob / sum(prob)
  )
}

.prior_simple_use_survival_truncation <- function(prior){

  if(prior[["distribution"]] == "point" || is.prior.discrete(prior) ||
     is.infinite(prior$truncation[["lower"]])){
    return(FALSE)
  }

  C1 <- .prior_C1(prior)
  is.finite(C1) && C1 > .5
}

.prior_simple_survival_C <- function(prior){

  .prior_simple_base_p(prior, prior$truncation[["lower"]], lower.tail = FALSE) -
    .prior_simple_base_p(prior, prior$truncation[["upper"]], lower.tail = FALSE)
}

.prior_normal_logdiffexp <- function(log_x, log_y){

  if(length(log_x) == 0 || length(log_y) == 0){
    return(numeric(0))
  }

  n     <- max(length(log_x), length(log_y))
  log_x <- rep(log_x, length.out = n)
  log_y <- rep(log_y, length.out = n)

  log_difference <- rep(NA_real_, n)
  both_zero      <- is.infinite(log_x) & log_x < 0 &
    is.infinite(log_y) & log_y < 0
  log_difference[both_zero] <- -Inf

  known <- !is.na(log_x) & !is.na(log_y) & !both_zero
  if(any(known)){
    delta      <- pmin(log_y[known] - log_x[known], 0)
    correction <- numeric(length(delta))
    far_apart  <- delta < log(.5)

    correction[far_apart]  <- log1p(-exp(delta[far_apart]))
    correction[!far_apart] <- log(-expm1(delta[!far_apart]))
    log_difference[known]   <- log_x[known] + correction
  }

  log_difference
}

.prior_normal_logaddexp <- function(log_x, log_y){

  if(length(log_x) == 0 || length(log_y) == 0){
    return(numeric(0))
  }

  n     <- max(length(log_x), length(log_y))
  log_x <- rep(log_x, length.out = n)
  log_y <- rep(log_y, length.out = n)

  log_sum       <- rep(NA_real_, n)
  both_zero     <- is.infinite(log_x) & log_x < 0 &
    is.infinite(log_y) & log_y < 0
  log_sum[both_zero] <- -Inf

  known <- !is.na(log_x) & !is.na(log_y) & !both_zero
  if(any(known)){
    larger         <- pmax(log_x[known], log_y[known])
    smaller        <- pmin(log_x[known], log_y[known])
    log_sum[known] <- larger + log1p(exp(smaller - larger))
  }

  log_sum
}

.prior_normal_log_interval_mass <- function(prior, lower, upper){

  if(length(lower) == 0 || length(upper) == 0){
    return(numeric(0))
  }

  n     <- max(length(lower), length(upper))
  lower <- rep(lower, length.out = n)
  upper <- rep(upper, length.out = n)

  log_mass    <- rep(NA_real_, n)
  known       <- !is.na(lower) & !is.na(upper)
  use_survival <- known & lower >= prior$parameters[["mean"]]

  if(any(use_survival)){
    log_lower <- stats::pnorm(
      lower[use_survival],
      mean       = prior$parameters[["mean"]],
      sd         = prior$parameters[["sd"]],
      lower.tail = FALSE,
      log.p      = TRUE
    )
    log_upper <- stats::pnorm(
      upper[use_survival],
      mean       = prior$parameters[["mean"]],
      sd         = prior$parameters[["sd"]],
      lower.tail = FALSE,
      log.p      = TRUE
    )
    log_mass[use_survival] <- .prior_normal_logdiffexp(log_lower, log_upper)
  }

  use_cdf <- known & !use_survival
  if(any(use_cdf)){
    log_upper <- stats::pnorm(
      upper[use_cdf],
      mean       = prior$parameters[["mean"]],
      sd         = prior$parameters[["sd"]],
      lower.tail = TRUE,
      log.p      = TRUE
    )
    log_lower <- stats::pnorm(
      lower[use_cdf],
      mean       = prior$parameters[["mean"]],
      sd         = prior$parameters[["sd"]],
      lower.tail = TRUE,
      log.p      = TRUE
    )
    log_mass[use_cdf] <- .prior_normal_logdiffexp(log_upper, log_lower)
  }

  log_mass
}

# Whether the truncation mass of a normal prior is unresolved: the two tail
# probabilities it is the difference of (the survival function above the mean,
# the distribution function otherwise) are within a few ulps of each other, so
# their difference is rounding noise (an interval of width 1e-16 around the
# mean has a mass of one ulp of 0.5). Callers refuse such a prior.
.prior_normal_mass_unresolved <- function(prior){

  ends <- stats::pnorm(
    c(prior$truncation[["lower"]], prior$truncation[["upper"]]),
    mean       = prior$parameters[["mean"]],
    sd         = prior$parameters[["sd"]],
    lower.tail = prior$truncation[["lower"]] < prior$parameters[["mean"]],
    log.p      = TRUE
  )
  difference <- abs(ends[2L] - ends[1L])

  is.finite(difference) && difference <= 4 * .Machine$double.eps * max(abs(ends))
}

.prior_normal_log_C <- function(prior){

  .prior_normal_log_interval_mass(
    prior,
    prior$truncation[["lower"]],
    prior$truncation[["upper"]]
  )
}

.prior_simple_cdf <- function(prior, q){

  if(.is_prior_default_range(prior)){
    return(.prior_simple_base_p(prior, q, lower.tail = TRUE))
  }

  if(prior$distribution != "normal" && prior$distribution != "point" && !is.prior.discrete(prior)){
    return(.prior_simple_truncated_probability(prior, q, TRUE))
  }

  p        <- rep(NA_real_, length(q))
  p[is.na(q)] <- q[is.na(q)]
  q_known  <- !is.na(q)
  q_lower  <- q_known & q < prior$truncation[["lower"]]
  q_higher <- q_known & q > prior$truncation[["upper"]]
  q_inside <- q_known & !q_lower & !q_higher

  p[q_lower]  <- 0
  p[q_higher] <- 1

  if(any(q_inside)){
    if(prior[["distribution"]] == "normal"){
      p[q_inside] <- exp(
        .prior_normal_log_interval_mass(
          prior,
          prior$truncation[["lower"]],
          q[q_inside]
        ) -
          .prior_simple_log_C(prior)
      )
      p[q_inside] <- pmin(1, pmax(0, p[q_inside]))
      return(p)
    }

    # only point and discrete priors reach this line: the continuous families
    # returned above, and the survival-function form of the truncation is
    # not used for discrete priors
    p[q_inside] <- .prior_simple_base_p(prior, q[q_inside], lower.tail = TRUE)

    if(prior[["distribution"]] != "point"){
      C1          <- .prior_C1(prior)
      p[q_inside] <- (p[q_inside] - C1) / .prior_C(prior)
    }
  }

  return(p)
}

.prior_simple_ccdf <- function(prior, q){

  if(.is_prior_default_range(prior)){
    return(.prior_simple_base_p(prior, q, lower.tail = FALSE))
  }

  if(prior$distribution != "normal" && prior$distribution != "point" && !is.prior.discrete(prior)){
    return(.prior_simple_truncated_probability(prior, q, FALSE))
  }

  p        <- rep(NA_real_, length(q))
  p[is.na(q)] <- q[is.na(q)]
  q_known  <- !is.na(q)
  q_lower  <- q_known & q < prior$truncation[["lower"]]
  q_higher <- q_known & q > prior$truncation[["upper"]]
  q_inside <- q_known & !q_lower & !q_higher

  p[q_lower]  <- 1
  p[q_higher] <- 0

  if(any(q_inside)){
    if(prior[["distribution"]] == "normal"){
      p[q_inside] <- exp(
        .prior_normal_log_interval_mass(
          prior,
          q[q_inside],
          prior$truncation[["upper"]]
        ) -
          .prior_simple_log_C(prior)
      )
      p[q_inside] <- pmin(1, pmax(0, p[q_inside]))
      return(p)
    }

    # only point and discrete priors reach this line (see .prior_simple_cdf())
    p[q_inside] <- .prior_simple_base_p(prior, q[q_inside], lower.tail = FALSE)

    if(prior[["distribution"]] != "point"){
      C2          <- .prior_C2(prior)
      p[q_inside] <- (p[q_inside] - (1 - C2)) / .prior_C(prior)
    }
  }

  return(p)
}

.prior_simple_lpdf <- function(prior, x, plan = NULL){

  default_range <- if(is.null(plan)) .is_prior_default_range(prior) else plan$default_range
  if(default_range) return(.prior_simple_base_d(prior, x, log = TRUE))
  log_normalizer <- if(prior$distribution == "point") 0 else if(is.null(plan)){
    if(is.prior.discrete(prior)) log(.prior_C(prior)) else .prior_simple_log_C(prior)
  }else{
    plan$log_normalizer
  }
  outside <- !is.na(x) & (x < prior$truncation$lower | x > prior$truncation$upper)
  if(!prior$distribution %in% c("invgamma", "moment", "invmoment")){
    log_lik <- .prior_simple_base_d(prior, x, log = TRUE) - log_normalizer
    log_lik[outside] <- -Inf
    return(log_lik)
  }
  log_lik <- rep(-Inf, length(x))
  log_lik[is.na(x)] <- x[is.na(x)]
  eligible <- which(!is.na(x) & !outside)
  if(length(eligible)){
    log_lik[eligible] <- withCallingHandlers(
      .prior_simple_base_d(prior, x[eligible], log = TRUE) - log_normalizer,
      BayesTools_numerical_condition = function(condition){
        # Only remap the package's native numerical provenance. Unrelated
        # warnings and errors retain their original behavior.
        if(inherits(condition, "warning")){
          condition$indices <- eligible[condition$indices]
          warning(condition)
          invokeRestart("muffleWarning")
        }
      })
  }
  log_lik[outside] <- -Inf
  log_lik
}

.prior_simple_lpdf_evaluator <- function(prior, purpose = "finite"){

  if(!purpose %in% c("finite", "natural_integral")){
    stop("Unknown internal log-density evaluation purpose.", call. = FALSE)
  }
  # an R-squared budget term carries the class 'prior.simple' but has no
  # closed-form density; the numerical routes of combinations that reach it
  # (e.g., a convolution with the intercept) refuse it
  if(is.prior.R2(prior)){
    .bt_R2_term_combination_unavailable(prior)
  }

  default_range <- .is_prior_default_range(prior)
  log_normalizer <- if(default_range ||
                       prior[["distribution"]] == "point"){
    0
  }else if(is.prior.discrete(prior)){
    log(.prior_C(prior))
  }else{
    .prior_simple_log_C(prior)
  }
  plan <- list(
    default_range  = default_range,
    log_normalizer = log_normalizer
  )
  force(prior)
  force(plan)

  function(x){
    tails <- list()
    promote <- function(condition){
      error <- condition
      error$parent <- condition
      class(error) <- c(setdiff(class(error), c("warning", "condition")), "error", "condition")
      stop(error)
    }
    out <- withCallingHandlers(.prior_simple_lpdf(prior, x, plan = plan),
      BayesTools_numerical_unavailable = function(condition){
        if(inherits(condition, "warning")) promote(condition)
      },
      BayesTools_numerical_range_limit = function(condition){
        if(!inherits(condition, "warning")) return(invisible(NULL))
        if(purpose == "natural_integral" && (condition$operation != "density" ||
           condition$requested_scale != "log" ||
           !condition$family %in% c("invgamma", "moment", "invmoment") ||
           condition$family != prior$distribution)) promote(condition)
        tails[[length(tails) + 1L]] <<- condition
        invokeRestart("muffleWarning")
      })
    certified <- integer()
    for(condition in tails){
      indices <- condition$indices
      if(!is.integer(indices) || !length(indices) || anyNA(indices) ||
         any(indices < 1L | indices > length(out))) promote(condition)
      condition$log_density <- out[indices]
      if(purpose == "finite") promote(condition)
      if(anyNA(out[indices]) || !all(out[indices] == -Inf) ||
         !all(.prior_numerical_density_interior(prior, x)[indices])) promote(condition)
      certified <- c(certified, indices)
    }
    if(purpose == "natural_integral"){
      failed <- which(!is.na(x) & (is.na(out) | out == Inf))
      if(length(failed)) .prior_numerical_signal("density", prior$distribution, "log", failed,
        "Natural integration requires an available density with a certified negative-infinite tail",
        error = TRUE)
    }
    if(length(certified)) attr(out, "BayesTools_certified_log_tail") <- unique(certified)
    out
  }
}

.prior_simple_pdf <- function(prior, x){

  if(.is_prior_default_range(prior)){
    return(.prior_simple_base_d(prior, x, log = FALSE))
  }

  if(prior[["distribution"]] != "point" && !is.prior.discrete(prior)){
    if(prior$distribution %in% c("invgamma", "moment", "invmoment")){
      log_density <- withCallingHandlers(.prior_simple_lpdf(prior, x),
        BayesTools_numerical_condition = function(condition){
          if(inherits(condition, "warning") && condition$operation == "density" &&
             condition$requested_scale == "log") invokeRestart("muffleWarning")
        })
      interior <- .prior_numerical_density_interior(prior, x)
      return(.prior_numerical_result(exp(log_density), x, TRUE, "density",
        prior$distribution, "natural", interior))
    }
    log_density <- .prior_numerical_without_warnings(.prior_simple_lpdf(prior, x))
    return(.prior_numerical_result(exp(log_density), x, TRUE, "density",
      prior$distribution, "natural", is.finite(log_density) | is.nan(log_density),
      warn_range = prior$distribution %in% c("invgamma", "moment", "invmoment")))
  }

  lik <- .prior_simple_base_d(prior, x, log = FALSE)
  lik[x < prior$truncation[["lower"]] | x > prior$truncation[["upper"]]] <- 0

  if(prior[["distribution"]] != "point"){
    lik <- lik / .prior_C(prior)
  }

  return(lik)
}

.prior_simple_quant <- function(prior, p){

  if(.is_prior_default_range(prior)){
    return(.prior_simple_base_q(prior, p))
  }

  if(is.prior.discrete(prior)){
    discrete <- .prior_simple_truncated_discrete(prior)
    cdf      <- cumsum(discrete[["prob"]])
    return(vapply(p, function(p_i) discrete[["support"]][which(cdf >= p_i)[1]], numeric(1)))
  }

  if(prior[["distribution"]] == "normal"){
    q            <- rep(NA_real_, length(p))
    p_known      <- !is.na(p)
    p_lower      <- p_known & p == 0
    p_upper      <- p_known & p == 1
    p_inside     <- p_known & p > 0 & p < 1
    lower        <- prior$truncation[["lower"]]
    upper        <- prior$truncation[["upper"]]
    log_C        <- .prior_simple_log_C(prior)

    q[p_lower] <- lower
    q[p_upper] <- upper

    if(any(p_inside)){
      # The tail is chosen once per prior (the survival side for a truncation
      # above the mean). A quantile in the other tail loses accuracy next to
      # the truncation bound where the target probability 1 - p is below the
      # rounding of the opposite tail (upper-tail quantiles for p > 1 - 1e-9
      # of a prior with lower < mean are accurate to about 0.014 at 1 - 2^-52,
      # and a bound at infinity can give Inf): a documented, uncertified
      # limit, not repaired here.
      if(lower >= prior$parameters[["mean"]]){
        log_S2 <- stats::pnorm(
          upper,
          mean       = prior$parameters[["mean"]],
          sd         = prior$parameters[["sd"]],
          lower.tail = FALSE,
          log.p      = TRUE
        )
        log_target <- .prior_normal_logaddexp(
          log_S2,
          log1p(-p[p_inside]) + log_C
        )
        q[p_inside] <- stats::qnorm(
          p          = pmin(log_target, 0),
          mean       = prior$parameters[["mean"]],
          sd         = prior$parameters[["sd"]],
          lower.tail = FALSE,
          log.p      = TRUE
        )
      }else{
        log_F1 <- stats::pnorm(
          lower,
          mean       = prior$parameters[["mean"]],
          sd         = prior$parameters[["sd"]],
          lower.tail = TRUE,
          log.p      = TRUE
        )
        log_target <- .prior_normal_logaddexp(
          log_F1,
          log(p[p_inside]) + log_C
        )
        q[p_inside] <- stats::qnorm(
          p          = pmin(log_target, 0),
          mean       = prior$parameters[["mean"]],
          sd         = prior$parameters[["sd"]],
          lower.tail = TRUE,
          log.p      = TRUE
        )
      }
    }

    return(pmax(lower, pmin(upper, q)))
  }

  if(prior$distribution != "point") return(.prior_simple_truncated_quantile(prior, p))
  .prior_simple_base_q(prior, p)
}

.prior_simple_rng <- function(prior, n){

  if(.is_prior_default_range(prior)){
    return(.prior_simple_base_r(prior, n))
  }

  if(is.prior.discrete(prior)){
    discrete <- .prior_simple_truncated_discrete(prior)
    return(sample(discrete[["support"]], size = n, replace = TRUE, prob = discrete[["prob"]]))
  }

  if(prior$distribution == "point") return(.prior_simple_base_r(prior, n))
  # An exact conditional sign-boundary uniform retains the inverse-CDF location.
  # General R draws need finite support values; JAGS states also need usable log density.
  out <- tryCatch(.prior_numerical_without_warnings(.prior_simple_quant(prior, stats::runif(n))),
    BayesTools_numerical_condition = function(condition){
      class(condition) <- unique(c("BayesTools_prior_rng_unavailable",
                                   setdiff(class(condition), c("warning", "condition")),
                                   "error", "condition"))
      stop(condition)
    })
  # Every prior reaching this point is truncated (default ranges, discrete and
  # point priors returned above).
  .prior_numerical_finite(out, prior$distribution, truncated = TRUE)
}

.prior_C1 <- function(prior){

  if(is.prior.simple(prior)){

    C1 <- switch(
      prior[["distribution"]],
      "normal"    = stats::pnorm(prior$truncation[["lower"]], mean = prior$parameters[["mean"]], sd = prior$parameters[["sd"]], lower.tail = TRUE, log.p = FALSE),
      "laplace"   = .prior_simple_base_p(prior, prior$truncation$lower),
      "lognormal" = stats::plnorm(prior$truncation[["lower"]], meanlog = prior$parameters[["meanlog"]], sdlog = prior$parameters[["sdlog"]], lower.tail = TRUE, log.p = FALSE),
      "t"         = extraDistr::plst(prior$truncation[["lower"]], df = prior$parameters[["df"]], mu = prior$parameters[["location"]], sigma = prior$parameters[["scale"]], lower.tail = TRUE, log.p = FALSE),
      "gamma"     = stats::pgamma(prior$truncation[["lower"]], shape = prior$parameters[["shape"]], rate = prior$parameters[["rate"]], lower.tail = TRUE, log.p = FALSE),
      "invgamma"  = .pinvgamma_prior(prior$truncation[["lower"]], shape = prior$parameters[["shape"]], scale = prior$parameters[["scale"]], lower.tail = TRUE, log.p = FALSE),
      "beta"      = stats::pbeta(prior$truncation[["lower"]], shape1 = prior$parameters[["alpha"]], shape2 = prior$parameters[["beta"]], lower.tail = TRUE, log.p = FALSE),
      "bernoulli" = stats::pbinom(ceiling(prior$truncation[["lower"]]) - 1, size = 1, prob = prior$parameters[["probability"]], lower.tail = TRUE, log.p = FALSE),
      "exp"       = stats::pexp(prior$truncation[["lower"]], rate = prior$parameters[["rate"]], lower.tail = TRUE, log.p = FALSE),
      "uniform"   = stats::punif(prior$truncation[["lower"]], min = prior$parameters[["a"]], max = prior$parameters[["b"]], lower.tail = TRUE, log.p = FALSE),
      "moment"    = .pmoment_prior(prior$truncation[["lower"]], location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], lower.tail = TRUE),
      "invmoment" = .pinvmoment_prior(prior$truncation[["lower"]], location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], df = prior$parameters[["df"]], lower.tail = TRUE),
      "point"     = ppoint(prior$truncation[["lower"]], location = prior$parameters[["location"]], lower.tail = TRUE, log.p = FALSE)
    )

  }

  return(C1)
}
.prior_C2 <- function(prior){

  if(is.prior.simple(prior)){

    C2 <- switch(
      prior[["distribution"]],
      "normal"    = stats::pnorm(prior$truncation[["upper"]], mean = prior$parameters[["mean"]], sd = prior$parameters[["sd"]], lower.tail = TRUE, log.p = FALSE),
      "laplace"   = .prior_simple_base_p(prior, prior$truncation$upper),
      "lognormal" = stats::plnorm(prior$truncation[["upper"]], meanlog = prior$parameters[["meanlog"]], sdlog = prior$parameters[["sdlog"]], lower.tail = TRUE, log.p = FALSE),
      "t"         = extraDistr::plst(prior$truncation[["upper"]], df = prior$parameters[["df"]], mu = prior$parameters[["location"]], sigma = prior$parameters[["scale"]], lower.tail = TRUE, log.p = FALSE),
      "gamma"     = stats::pgamma(prior$truncation[["upper"]], shape = prior$parameters[["shape"]], rate = prior$parameters[["rate"]], lower.tail = TRUE, log.p = FALSE),
      "invgamma"  = .pinvgamma_prior(prior$truncation[["upper"]], shape = prior$parameters[["shape"]], scale = prior$parameters[["scale"]], lower.tail = TRUE, log.p = FALSE),
      "beta"      = stats::pbeta(prior$truncation[["upper"]], shape1 = prior$parameters[["alpha"]], shape2 = prior$parameters[["beta"]], lower.tail = TRUE, log.p = FALSE),
      "bernoulli" = stats::pbinom(prior$truncation[["upper"]], size = 1, prob = prior$parameters[["probability"]], lower.tail = TRUE, log.p = FALSE),
      "exp"       = stats::pexp(prior$truncation[["upper"]], rate = prior$parameters[["rate"]], lower.tail = TRUE, log.p = FALSE),
      "uniform"   = stats::punif(prior$truncation[["upper"]], min = prior$parameters[["a"]], max = prior$parameters[["b"]], lower.tail = TRUE, log.p = FALSE),
      "moment"    = .pmoment_prior(prior$truncation[["upper"]], location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], lower.tail = TRUE),
      "invmoment" = .pinvmoment_prior(prior$truncation[["upper"]], location = prior$parameters[["location"]], tau = prior$parameters[["tau"]], order = prior$parameters[["order"]], df = prior$parameters[["df"]], lower.tail = TRUE),
      "point"     = ppoint(prior$truncation[["upper"]], location = prior$parameters[["location"]], lower.tail = TRUE, log.p = FALSE)
    )

  }

  return(C2)
}
.prior_C  <- function(prior){

  if(is.prior.simple(prior)){

    if(prior$distribution != "point" && !is.prior.discrete(prior)){
      return(if(.is_prior_default_range(prior)) 1 else exp(.prior_simple_log_C(prior)))
    }

    C <- .prior_C2(prior) - .prior_C1(prior)
    if(prior[["distribution"]] != "point" && !is.prior.discrete(prior) &&
       (.prior_simple_use_survival_truncation(prior) || !is.finite(C) || C <= 0)){
      C <- .prior_simple_survival_C(prior)
    }

  }

  return(C)
}

.prior_vector_dimension <- function(prior){

  if(identical(prior$distribution, "dirichlet")){
    return(length(prior$parameters[["alpha"]]))
  }

  K <- prior$parameters[["K"]]
  .check_parameter_dimensions(K, "K", allow_NA = FALSE)
  as.integer(K)
}
.prior_vector_primary_location <- function(prior){

  location <- switch(
    prior[["distribution"]],
    "mnormal" = prior$parameters[["mean"]],
    "mt"      = prior$parameters[["location"]],
    "mpoint"  = prior$parameters[["location"]]
  )

  if(length(location) != 1){
    stop("Only exchangeable vector prior distributions with scalar location parameters are supported.", call. = FALSE)
  }

  location
}
.prior_vector_x_matrix <- function(x, K, name = "x"){

  if(is.matrix(x)){
    if(ncol(x) != K){
      stop(paste0("The '", name, "' argument must have ", K, " columns."), call. = FALSE)
    }
    return(x)
  }

  matrix(rep(x, times = K), ncol = K)
}
# Dirichlet draws with the check that they are usable simplex rows (shared by
# the Dirichlet prior and the cumulative weightfunction).
.prior_dirichlet_draws <- function(alpha, n){

  out <- extraDistr::rdirichlet(n, alpha = alpha)
  if(any(!is.finite(out)) || any(out < 0 | out > 1) || any(rowSums(out) == 0)){
    stop(structure(
      list(
        message = "Dirichlet draws are unavailable because sampling produced non-finite or degenerate simplex draws. Use a less extreme 'alpha' specification.",
        call = NULL
      ),
      class = c("BayesTools_dirichlet_rng_unavailable", "BayesTools_prior_rng_unavailable", "error", "condition")
    ))
  }
  out
}
.prior_dirichlet_rng <- function(prior, n){

  alpha <- prior$parameters[["alpha"]]
  out <- .prior_dirichlet_draws(alpha, n)
  colnames(out) <- paste0("V", seq_along(alpha))
  out
}
.prior_dirichlet_x_matrix <- function(x, K, name = "x"){

  if(is.matrix(x)){
    if(ncol(x) != K){
      stop(paste0("The '", name, "' argument must have ", K, " columns."), call. = FALSE)
    }
    return(x)
  }
  if(is.data.frame(x)){
    x <- as.matrix(x)
    if(ncol(x) != K){
      stop(paste0("The '", name, "' argument must have ", K, " columns."), call. = FALSE)
    }
    return(x)
  }
  if(length(x) == K){
    return(matrix(x, nrow = 1L))
  }
  if(length(x) %% K == 0L){
    return(matrix(x, ncol = K, byrow = TRUE))
  }

  stop(paste0("The '", name, "' argument length must be a multiple of the Dirichlet dimension."), call. = FALSE)
}
.prior_dirichlet_lpdf <- function(prior, x){

  alpha <- prior$parameters[["alpha"]]
  K <- length(alpha)
  x_mat <- .prior_dirichlet_x_matrix(x, K, "x")
  # lgamma(sum(alpha)) - sum(lgamma(alpha)) subtracts terms of size
  # alpha log(alpha): for concentrations of about 1e12 and above the constant
  # loses its absolute accuracy to cancellation (a documented limit of the
  # joint log density, not repaired here)
  log_const <- lgamma(sum(alpha)) - sum(lgamma(alpha))

  apply(x_mat, 1L, function(row){
    if(anyNA(row)){
      return(NA_real_)
    }
    row <- tryCatch(
      .canonicalize_simplex(row, "x"),
      error = function(e) NULL
    )
    if(is.null(row) || any(row > 1)){
      return(-Inf)
    }
    zero <- row == 0
    if(any(zero & alpha < 1)){
      return(Inf)
    }
    if(any(zero & alpha > 1)){
      return(-Inf)
    }
    positive <- row > 0
    log_const + sum((alpha[positive] - 1) * log(row[positive]))
  })
}
.prior_vector_marginal_cdf <- function(prior, q, lower.tail = TRUE){

  K     <- .prior_vector_dimension(prior)
  q_mat <- .prior_vector_x_matrix(q, K, "q")

  if(identical(prior$distribution, "dirichlet")){
    alpha <- prior$parameters[["alpha"]]
    # the complementary concentration is the sum of the others (sum(alpha) -
    # alpha[i] cancels for concentrations of 1e12 and above)
    out <- vapply(seq_len(K), function(i){
      stats::pbeta(q_mat[, i], shape1 = alpha[i], shape2 = sum(alpha[-i]), lower.tail = lower.tail)
    }, numeric(nrow(q_mat)))
    return(matrix(out, nrow = nrow(q_mat), ncol = K))
  }

  loc   <- .prior_vector_primary_location(prior)

  out <- switch(
    prior[["distribution"]],
    "mnormal" = apply(q_mat, 2, stats::pnorm, mean = loc, sd = prior$parameters[["sd"]], lower.tail = lower.tail),
    # stats::pt keeps the requested tail exact (as the scalar adapter does);
    # extraDistr's upper tail is 1 - p and is 0 beyond about 1e6 scales
    "mt"      = apply(q_mat, 2, function(q_i){
      stats::pt((q_i - loc) / prior$parameters[["scale"]], df = prior$parameters[["df"]], lower.tail = lower.tail)
    }),
    "mpoint"  = apply(q_mat, 2, ppoint, location = loc, lower.tail = lower.tail)
  )

  matrix(out, nrow = nrow(q_mat), ncol = K)
}
.prior_vector_marginal_lpdf <- function(prior, x){

  K     <- .prior_vector_dimension(prior)
  x_mat <- .prior_vector_x_matrix(x, K, "x")

  if(identical(prior$distribution, "dirichlet")){
    alpha <- prior$parameters[["alpha"]]
    out <- vapply(seq_len(K), function(i){
      stats::dbeta(x_mat[, i], shape1 = alpha[i], shape2 = sum(alpha[-i]), log = TRUE)
    }, numeric(nrow(x_mat)))
    return(matrix(out, nrow = nrow(x_mat), ncol = K))
  }

  loc   <- .prior_vector_primary_location(prior)

  out <- switch(
    prior[["distribution"]],
    "mnormal" = apply(x_mat, 2, stats::dnorm, mean = loc, sd = prior$parameters[["sd"]], log = TRUE),
    "mt"      = apply(x_mat, 2, extraDistr::dlst, df = prior$parameters[["df"]], mu = loc, sigma = prior$parameters[["scale"]], log = TRUE),
    "mpoint"  = apply(x_mat, 2, dpoint, location = loc, log = TRUE)
  )

  matrix(out, nrow = nrow(x_mat), ncol = K)
}
.prior_vector_marginal_quant <- function(prior, p){

  K   <- .prior_vector_dimension(prior)

  if(identical(prior$distribution, "dirichlet")){
    alpha <- prior$parameters[["alpha"]]
    q <- vapply(seq_len(K), function(i){
      stats::qbeta(p, shape1 = alpha[i], shape2 = sum(alpha[-i]))
    }, numeric(length(p)))
    return(matrix(q, nrow = length(p), ncol = K))
  }

  loc <- .prior_vector_primary_location(prior)

  q <- switch(
    prior[["distribution"]],
    "mnormal" = stats::qnorm(p, mean = loc, sd = prior$parameters[["sd"]]),
    "mt"      = extraDistr::qlst(p, df = prior$parameters[["df"]], mu = loc, sigma = prior$parameters[["scale"]]),
    "mpoint"  = qpoint(p, location = loc)
  )

  matrix(rep(q, times = K), ncol = K)
}
.prior_vector_mean <- function(prior){

  K   <- .prior_vector_dimension(prior)

  if(identical(prior$distribution, "dirichlet")){
    alpha <- prior$parameters[["alpha"]]
    return(alpha / sum(alpha))
  }

  loc <- .prior_vector_primary_location(prior)

  m <- switch(
    prior[["distribution"]],
    "mnormal" = loc,
    "mt"      = ifelse(prior$parameters[["df"]] > 1, loc, NaN),
    "mpoint"  = loc
  )

  rep(m, K)
}
.prior_vector_var <- function(prior){

  K <- .prior_vector_dimension(prior)

  if(identical(prior$distribution, "dirichlet")){
    alpha <- prior$parameters[["alpha"]]
    alpha0 <- sum(alpha)
    return(alpha * (alpha0 - alpha) / (alpha0^2 * (alpha0 + 1)))
  }

  v <- switch(
    prior[["distribution"]],
    "mnormal" = prior$parameters[["sd"]]^2,
    "mt"      = ifelse(prior$parameters[["df"]] > 2, prior$parameters[["scale"]]^2 * prior$parameters[["df"]] / (prior$parameters[["df"]] - 2), NaN),
    "mpoint"  = 0
  )

  rep(v, K)
}

# tools
.is_prior_default_range   <- function(prior){
  switch(
    prior[["distribution"]],
    "g_normal"  = TRUE,
    "hyper_g"   = TRUE,
    "regularized" = TRUE,
    "normal"    = is.infinite(prior$truncation[["lower"]])          & is.infinite(prior$truncation[["upper"]]),
    "laplace"   = is.infinite(prior$truncation$lower) & is.infinite(prior$truncation$upper),
    "lognormal" = prior$truncation[["lower"]] == 0                  & is.infinite(prior$truncation[["upper"]]),
    "t"         = is.infinite(prior$truncation[["lower"]])          & is.infinite(prior$truncation[["upper"]]),
    "gamma"     = prior$truncation[["lower"]] == 0                  & is.infinite(prior$truncation[["upper"]]),
    "invgamma"  = prior$truncation[["lower"]] == 0                  & is.infinite(prior$truncation[["upper"]]),
    "moment"    = is.infinite(prior$truncation[["lower"]])          & is.infinite(prior$truncation[["upper"]]),
    "invmoment" = is.infinite(prior$truncation[["lower"]])          & is.infinite(prior$truncation[["upper"]]),
    "beta"      = prior$truncation[["lower"]] == 0                  & prior$truncation[["upper"]] == 1,
    "bernoulli" = prior$truncation[["lower"]] == 0                  & prior$truncation[["upper"]] == 1,
    "exp"       = prior$truncation[["lower"]] == 0                  & is.infinite(prior$truncation[["upper"]]),
    "uniform"   = prior$truncation[["lower"]] == prior$parameters[["a"]] &
      prior$truncation[["upper"]] == prior$parameters[["b"]],
    "point"     = TRUE,
    "mpoint"          = TRUE,
    "dirichlet"       = TRUE,
    "weightfunction"  = TRUE,
    "none"            = TRUE
  )
}
