#' @title Creates a prior distribution for a p-hacking selection kernel
#'
#' @description \code{prior_phacking()} creates a prior distribution for a
#' mass-preserving p-hacking redistribution kernel. The initial backend supports
#' linear and quadratic power depletion between \code{source} and
#' \code{target}, with depleted probability mass redistributed between
#' \code{target} and \code{destination}.
#'
#' This path is experimental and is not used by a released consumer yet.
#' Mixed source/destination cuts across branches cannot be expressed;
#' \code{segments} does not supply that geometry. Mixed or missing \code{q}
#' currently falls back to a static linear bin rather than encoding mixed
#' forms.
#'
#' @param side side geometry. Currently only \code{"one-sided"} is supported.
#' @param target target p-value cut point.
#' @param source source p-value cut point. Must be larger than \code{target}.
#' @param destination destination p-value cut point. Must be smaller than
#' \code{target}.
#' @param form power depletion form, either \code{"linear"} or
#' \code{"quadratic"}.
#' @param alpha prior distribution for the p-hacking severity parameter.
#' @param report_scale reporting scale for deterministic summaries.
#' @param prior_weights prior odds associated with a given distribution. A
#' \code{prior_mixture()} whose weights cannot be normalized in double
#' precision (their sum overflows or is below \code{.Machine$double.xmin}) is
#' refused when it is sampled or fitted; rescaling all of its weights by a
#' common factor that makes their sum representable keeps the odds.
#'
#' @return \code{prior_phacking()} returns an object of class \code{"prior"}.
#'
#' @export
prior_phacking <- function(side = "one-sided",
                           target = .025,
                           source = .25,
                           destination = .005,
                           form = c("linear", "quadratic"),
                           alpha = prior("beta", list(1, 1)),
                           report_scale = "pi_null",
                           prior_weights = 1){

  check_char(side, "side", allow_NA = FALSE)
  .bt_refuse_nested_improper(alpha, "alpha", "a publication-bias prior")
  check_real(target, "target", lower = 0, upper = 1, allow_bound = FALSE, allow_NA = FALSE)
  check_real(source, "source", lower = 0, upper = 1, allow_bound = FALSE, allow_NA = FALSE)
  check_real(destination, "destination", lower = 0, upper = 1, allow_bound = FALSE, allow_NA = FALSE)
  form <- match.arg(form)
  check_char(report_scale, "report_scale", allow_values = c("pi_null", "alpha"), allow_NA = FALSE)
  .check_prior_weight(prior_weights)

  side <- .weightfunction_normalize_side(side)
  if(side != "one-sided"){
    stop("P-hacking priors currently support only one-sided p-value geometry.", call. = FALSE)
  }

  if(!(destination < target && target < source)){
    stop("P-hacking p-value cut points must satisfy destination < target < source.", call. = FALSE)
  }

  .phack_validate_alpha_prior(alpha)
  constants <- phack_backend_constants(form = form, source = source, destination = destination, target = target)

  output <- list(
    distribution  = "phacking",
    side          = side,
    target        = target,
    source        = source,
    destination   = destination,
    form          = form,
    q             = constants$q,
    alpha         = alpha,
    report_scale  = report_scale,
    parameters    = list(
      target      = target,
      source      = source,
      destination = destination,
      form        = form
    ),
    truncation    = list(lower = 0, upper = 1),
    prior_weights = prior_weights
  )

  class(output) <- c("prior", "prior.phacking")

  return(output)
}

#' @title Creates a composed publication-bias prior
#'
#' @description \code{prior_bias()} composes a step-selection
#' \code{prior_weightfunction()} and/or a \code{prior_phacking()} object. It does
#' not introduce new math; the backend compiler treats the composition as the
#' product of both kernels.
#'
#' @param selection optional \code{prior_weightfunction()} object.
#' @param phacking optional \code{prior_phacking()} object.
#' @inheritParams prior_phacking
#'
#' @return \code{prior_bias()} returns an object of class \code{"prior"}.
#'
#' @export
prior_bias <- function(selection = NULL, phacking = NULL, prior_weights = 1){

  .check_prior_weight(prior_weights)
  .bt_refuse_nested_improper(list(selection, phacking), "selection", "a publication-bias prior")

  if(is.null(selection) && is.null(phacking)){
    stop("At least one of 'selection' or 'phacking' must be specified.", call. = FALSE)
  }
  if(!is.null(selection) && !is.prior.weightfunction(selection)){
    stop("'selection' must be a weightfunction prior created by prior_weightfunction().", call. = FALSE)
  }
  if(!is.null(selection)){
    selection_model_spec(selection)
  }
  if(!is.null(phacking) && !is_prior_phacking(phacking)){
    stop("'phacking' must be a p-hacking prior created by prior_phacking().", call. = FALSE)
  }
  if(!is.null(selection) && !is.null(phacking) && selection$side != phacking$side){
    stop("'selection' and 'phacking' must use the same side geometry.", call. = FALSE)
  }

  output <- list(
    distribution  = "bias",
    selection     = selection,
    phacking      = phacking,
    parameters    = list(),
    truncation    = list(lower = 0, upper = Inf),
    prior_weights = prior_weights
  )

  class(output) <- c("prior", "prior.bias")

  return(output)
}

#' @title Reports whether x is a p-hacking prior
#'
#' @param x object to test.
#'
#' @return A logical value.
#'
#' @export
is_prior_phacking <- function(x){
  inherits(x, "prior.phacking")
}

#' @title Reports whether x is a composed publication-bias prior
#'
#' @inheritParams is_prior_phacking
#'
#' @return A logical value.
#'
#' @export
is_prior_bias <- function(x){
  inherits(x, "prior.bias")
}

.phacking_report_parameter <- function(prior){

  if(!is_prior_phacking(prior)){
    stop("'prior' must be a p-hacking prior.", call. = FALSE)
  }

  if(is.null(prior$report_scale)){
    return("pi_null")
  }

  prior$report_scale
}

.phacking_unreported_parameters <- function(prior){

  setdiff(c("alpha", "pi_null"), .phacking_report_parameter(prior))
}

.selection_phacking_report_parameters <- function(phacking_priors){

  if(length(phacking_priors) == 0L){
    return(character())
  }

  unique(vapply(phacking_priors, .phacking_report_parameter, character(1)))
}

.selection_phacking_unreported_parameters <- function(phacking_priors){

  setdiff(c("alpha", "pi_null"), .selection_phacking_report_parameters(phacking_priors))
}

.selection_prior_phacking_report_parameters <- function(prior){

  .selection_phacking_report_parameters(.selection_prior_phacking_priors(prior))
}

#' @title P-hacking calibration helpers
#'
#' @description \code{phack_pi_null()} converts the sampled severity
#' \code{alpha} to the amount of null probability mass depleted from the source
#' interval. \code{phack_alpha_from_pi_null()} applies the inverse calibration.
#' \code{phack_backend_constants()} returns the z-scale constants used by the
#' backend.
#'
#' @param alpha p-hacking severity parameter.
#' @param pi_null null probability mass depleted from the source interval.
#' @param form power depletion form, either \code{"linear"} or
#' \code{"quadratic"}.
#' @param source source p-value cut point.
#' @param destination destination p-value cut point.
#' @param target target p-value cut point.
#'
#' @return Numeric vector for the calibration helpers and a named list for
#' \code{phack_backend_constants()}.
#'
#' @export
phack_pi_null <- function(alpha, form, source, destination, target = .025){

  check_real(alpha, "alpha", lower = 0, upper = 1, check_length = 0, allow_NA = FALSE)
  if(any(alpha >= 1)){
    stop("'alpha' must be lower than 1.", call. = FALSE)
  }
  constants <- phack_backend_constants(form = form, source = source, destination = destination, target = target)

  return(alpha * constants$pi_null_per_alpha)
}

#' @rdname phack_pi_null
#' @export
phack_alpha_from_pi_null <- function(pi_null, form, source, destination, target = .025){

  check_real(pi_null, "pi_null", lower = 0, check_length = 0, allow_NA = FALSE)
  constants <- phack_backend_constants(form = form, source = source, destination = destination, target = target)

  if(any(pi_null >= constants$pi_null_per_alpha)){
    stop("'pi_null' is too large for alpha <= 1 under the specified p-hacking geometry.", call. = FALSE)
  }

  return(pi_null / constants$pi_null_per_alpha)
}

# The p-hacking null masses that double precision cannot resolve: class
# BayesTools_numerical_unavailable (a BayesTools_numerical_condition error).
.phack_numerical_unavailable <- function(...){

  message <- paste0(...)
  stop(errorCondition(
    message,
    call = NULL,
    class = c("BayesTools_numerical_unavailable", "BayesTools_numerical_condition"),
    operation = "null mass",
    family = "p-hacking",
    requested_scale = "natural",
    indices = integer(),
    reason = message
  ))
}

#' @rdname phack_pi_null
#' @export
phack_backend_constants <- function(form, source, destination, target = .025){

  form <- match.arg(form, choices = c("linear", "quadratic"))
  check_real(target, "target", lower = 0, upper = 1, allow_bound = FALSE, allow_NA = FALSE)
  check_real(source, "source", lower = 0, upper = 1, allow_bound = FALSE, allow_NA = FALSE)
  check_real(destination, "destination", lower = 0, upper = 1, allow_bound = FALSE, allow_NA = FALSE)

  if(!(destination < target && target < source)){
    stop("P-hacking p-value cut points must satisfy destination < target < source.", call. = FALSE)
  }

  q <- switch(
    form,
    "linear"    = 1L,
    "quadratic" = 2L
  )

  z_source_lower <- stats::qnorm(source, lower.tail = FALSE)
  z_target       <- stats::qnorm(target, lower.tail = FALSE)
  z_dest_upper   <- stats::qnorm(destination, lower.tail = FALSE)

  source_mass <- .phack_power_null_moment(z_source_lower, z_target, q, anchor = z_source_lower, reverse = FALSE)
  dest_mass   <- .phack_power_null_moment(z_target, z_dest_upper, q, anchor = z_dest_upper, reverse = TRUE)
  # A mass that is not a finite normal double (cut points so far in the tail
  # that the region probability underflows to a subnormal value or zero) cannot
  # be used. A positive mass can still be wrong by cancellation: this guard does
  # not detect it, the limit below does.
  masses <- c(source_mass, dest_mass)
  if(any(!is.finite(masses) | masses < .Machine$double.xmin)){
    .phack_numerical_unavailable(
      "The p-hacking null masses of the source and destination regions must be positive; ",
      "the cut points are too extreme to be represented in double precision."
    )
  }

  # The limit of double precision: a null moment is a difference of nearly
  # equal terms when its interval is narrow (the numerator is of the order of
  # width^(q + 1) times the density, the terms of the order of the density), so
  # a mass whose estimated relative rounding error exceeds 1e-4 is refused
  # instead of being returned wrong. The estimate is a priori and conservative
  # (source = .25, target = .025, destination = .0249: the quadratic form is
  # estimated at 2e-6 and accurate to 3e-7).
  relative_error <- c(
    source      = .phack_null_moment_relative_error(z_source_lower, z_target, q, anchor = z_source_lower, moment = source_mass),
    destination = .phack_null_moment_relative_error(z_target, z_dest_upper, q, anchor = z_dest_upper, moment = dest_mass)
  )
  if(any(!is.finite(relative_error) | relative_error > 1e-4)){
    .phack_numerical_unavailable(
      "The p-hacking source or destination interval is too narrow to be resolved in double precision. ",
      "Use cut points that are further apart."
    )
  }

  return(list(
    form                    = form,
    q                       = q,
    phack_kind              = .phack_kind(form),
    target                  = target,
    source                  = source,
    destination             = destination,
    z_source                = c(z_source_lower, z_target),
    z_destination           = c(z_target, z_dest_upper),
    source_null_mass        = source_mass,
    destination_null_mass   = dest_mass,
    pi_null_per_alpha       = source_mass,
    beta_null_per_alpha     = source_mass / dest_mass
  ))
}

.selection_backend_prior_weights <- function(branches){

  vapply(branches, function(branch) branch$prior_weights, numeric(1))
}

#' @title Compile selection priors for backend consumers
#'
#' @description \code{selection_backend_spec()} compiles step-selection and
#' p-hacking prior objects into active backend parameters. The returned object
#' contains stable p/z geometry, JAGS prior/transform code, monitor names,
#' initial values, and data constants. Set \code{include_init = FALSE} for
#' deterministic metadata without drawing unused initial values. The initial
#' values of a mixture cover every branch, and its \code{bias_indicator}
#' starts at a branch drawn from the prior weights.
#'
#' @param priors a selection prior, p-hacking prior, composed bias prior,
#' \code{prior_none()}, \code{prior_mixture()}, or a list of those priors. Several
#' priors whose \code{prior_weights} cannot be normalized are refused, as a
#' \code{prior_mixture()} is when it is sampled or fitted.
#' @param backend backend target. Currently only \code{"jags"} is supported.
#' @param names named list of backend parameter names for the public nodes
#' (\code{omega}, \code{alpha}, \code{pi_null}, \code{beta_null},
#' \code{phack_kind}, \code{phack_z_source}, \code{phack_z_dest}); omitted
#' entries keep their default names. The names are used in the generated JAGS
#' code, monitors, and initial values of single-branch and mixture
#' specifications alike, so they must be distinct valid JAGS node names that
#' do not coincide with internal selection nodes. Custom \code{names} (and
#' \code{global_breaks}) change only the syntax, monitors, and initial values
#' that this function emits: the evaluators of the marginal-likelihood tools
#' (\code{JAGS_marglik_parameters()}, \code{JAGS_marglik_priors()} and bridge
#' sampling) read the default names and the grid that \code{JAGS_fit()} emits,
#' so they do not evaluate the draws of a model emitted with customized names
#' correctly (without a warning).
#' @param global_breaks optional global p-value break grid. Like \code{names},
#' it changes only the emitted syntax; the evaluators of the
#' marginal-likelihood tools read the default grid, so they do not evaluate the
#' draws of a model emitted with a customized grid correctly.
#' @param include_init whether to generate JAGS initial values. Defaults to
#' \code{TRUE}; when \code{FALSE}, the returned \code{init} field is \code{NULL}
#' and compilation does not change the random-number state.
#'
#' @return A list describing the compiled backend specification.
#'
#' @export
selection_backend_spec <- function(priors,
                                   backend = "jags",
                                   names = list(omega = "omega", alpha = "alpha"),
                                   global_breaks = NULL,
                                   include_init = TRUE){

  check_char(backend, "backend", allow_values = "jags")
  check_bool(include_init, "include_init", allow_NA = FALSE)
  check_list(names, "names", check_names = c("omega", "alpha", "pi_null", "beta_null", "phack_kind", "phack_z_source", "phack_z_dest"), allow_other = FALSE)
  names <- .selection_backend_names(names)

  # The weights 'omega' are the registered 'omega' node: its specification
  # defines the branches, the global break grid, and the weight syntax.
  branches <- .selection_normalize_priors(priors)
  omega_spec <- .bt_dnode_omega_spec(priors, global_breaks = global_breaks, name = names$omega)
  branch_info <- omega_spec$branches

  has_selection <- vapply(branch_info, function(x) !is.null(x$selection), logical(1))
  has_phacking  <- vapply(branch_info, function(x) !is.null(x$phacking),  logical(1))
  branch_type   <- vapply(branch_info, function(x) x$type, character(1))
  branch_model <- lapply(branch_info, function(x){
    if(is.null(x$selection)) NULL else selection_model_spec(x$selection)
  })
  branch_vector_rule <- vapply(seq_along(branch_info), function(i){
    .bt_dnode_phacking_vector_rule(branch_info[[i]], branch_model[[i]])
  }, integer(1))
  # The p-hacking nodes and the vector rule are the registered 'phacking' nodes:
  # their specification defines the syntax written below.
  phacking_spec <- .bt_dnode_phacking_spec(branch_info, names, vector_rule = branch_vector_rule)

  mode <- .selection_backend_mode(any(has_selection), any(has_phacking))
  kernel_mode <- .selection_mode_code(mode)
  branch_kernel_mode <- vapply(
    branch_info,
    function(x){
      .selection_mode_code(.selection_backend_mode(
        !is.null(x$selection),
        !is.null(x$phacking)
      ))
    },
    integer(1)
  )

  breaks <- omega_spec$global_cuts
  n_bins <- omega_spec$n_bins

  prior_weights <- .selection_backend_prior_weights(branches)
  uses_indicator <- length(branches) > 1L
  # the 'dcat()' prior and the starting branch draw from these weights
  if(uses_indicator){
    .check_mixture_prior_weights(prior_weights)
  }

  prior_code <- character()
  transform_code <- character()
  transform_code <- .bt_dnode_phacking_emit_vector_rule(phacking_spec)

  if(uses_indicator){
    prior_code <- c(prior_code, paste0("bias_indicator ~ dcat(c(", paste0(.JAGS_prior_number(prior_weights), collapse = ", "), "))"))
  }
  if(!is.null(omega_spec$nested)){
    prior_code <- c(prior_code, .bt_nested_weights_syntax(omega_spec$nested))
  }

  for(i in seq_along(branches)){
    # A single branch writes the public omega node directly; mixtures map
    # their component nodes onto `names` in the transform code below.
    step_code <- .bt_dnode_omega_emit_branch(omega_spec, i)
    phacking_code <- .bt_dnode_phacking_emit_branch(phacking_spec, i)
    prior_code <- c(
      prior_code,
      step_code,
      phacking_code
    )
  }

  if(uses_indicator){
    transform_code <- c(
      transform_code,
      .bt_dnode_omega_emit_composition(omega_spec)
    )

    transform_code <- c(
      transform_code,
      .bt_dnode_phacking_emit_composition(phacking_spec)
    )
  }

  monitor <- character()
  if(uses_indicator){
    monitor <- c(monitor, "bias_indicator")
  }
  if(any(has_selection) || any(has_phacking)){
    monitor <- c(monitor, names$omega)
  }
  if(!uses_indicator && any(has_selection)){
    monitor <- c(monitor, .JAGS_monitor_private.weightfunction(branch_info[[which(has_selection)[1L]]]$selection))
  }
  if(any(has_phacking)){
    monitor <- c(
      monitor,
      names$alpha,
      names$phack_kind,
      names$pi_null
    )
  }

  phacking_priors <- lapply(branch_info[has_phacking], function(x) x$phacking)
  phacking <- .selection_backend_phacking_info(phacking_priors, names)

  init <- if(include_init){
    init <- .selection_backend_init(branch_info, prior_weights, uses_indicator, global_cuts = breaks, names = names)
    if(!is.null(omega_spec$nested)){
      init <- .bt_nested_weights_init(omega_spec$nested, init, branch_info)
    }
    init
  }else{
    NULL
  }

  return(list(
    mode           = mode,
    kernel_mode    = kernel_mode,
    branch_type    = branch_type,
    branch_kernel_mode = branch_kernel_mode,
    branch_model   = branch_model,
    branch_vector_rule = branch_vector_rule,
    jags_vector_rule = "sel_vector_rule",
    prior_weights  = prior_weights,
    jags_omega     = names$omega,
    jags_alpha     = names$alpha,
    jags_pi_null   = names$pi_null,
    jags_beta_null = names$beta_null,
    jags_phack_kind = names$phack_kind,
    jags_phack_z_source = names$phack_z_source,
    jags_phack_z_dest   = names$phack_z_dest,
    step           = list(
      breaks          = breaks,
      n_bins          = as.integer(n_bins),
      coefficient     = names$omega,
      coefficient_ids = paste0(names$omega, "[", seq_len(n_bins), "]"),
      z_lower         = stats::qnorm(breaks[-1], lower.tail = FALSE),
      z_upper         = stats::qnorm(
        breaks[-length(breaks)],
        lower.tail = FALSE
      )
    ),
    phacking      = phacking,
    prior_code    = paste0(prior_code[nzchar(prior_code)], collapse = "\n"),
    transform_code = paste0(transform_code[nzchar(transform_code)], collapse = "\n"),
    monitor       = unique(monitor),
    init          = init,
    data          = list(
      sel_p_cuts       = breaks,
      sel_z_lower      = stats::qnorm(breaks[-1], lower.tail = FALSE),
      sel_z_upper      = stats::qnorm(
        breaks[-length(breaks)],
        lower.tail = FALSE
      ),
      sel_n_bins       = as.integer(n_bins),
      phack_component_z_source = phacking$branch_z_source,
      phack_component_z_dest   = phacking$branch_z_destination,
      phack_component_q        = phacking$branch_q,
      phack_component_beta_null_per_alpha = phacking$branch_beta_null_per_alpha
    )
  ))
}
