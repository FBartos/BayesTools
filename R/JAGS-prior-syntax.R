#' @title Add 'JAGS' prior
#'
#' @description Adds priors to a 'JAGS' syntax.
#'
#' @param syntax JAGS model syntax
#' @param prior_list named list of prior distribution
#' (names correspond to the parameter names); a mixture of publication-bias
#' priors ([prior_mixture()]) must be named \code{bias}
#'
#' @details Syntax containing moment, inverse-moment, inverse-gamma
#' (\code{dbt_invgamma}) or improper Jeffreys priors ([prior_jeffreys()],
#' \code{dbt_jeffreys_location} and \code{dbt_jeffreys_scale}) uses the
#' BayesTools JAGS module. \code{JAGS_fit()}
#' loads this module automatically;
#' users running syntax returned by \code{JAGS_add_priors()} directly in JAGS
#' need to load the module first.
#'
#' @return \code{JAGS_add_priors} returns a JAGS syntax.
#'
#' @export
JAGS_add_priors           <- function(syntax, prior_list){

  syntax <- .check_JAGS_syntax(syntax)

  # return the original syntax in case that no prior was specified
  if(length(prior_list) == 0){
    return(syntax)
  }

  .JAGS_add_priors_emitted(syntax, .JAGS_prior_list_syntax(prior_list))
}

# The syntax of the priors of a model's 'prior_list' as JAGS_add_priors()
# emits it, with the statements of each entry ('pieces', NULL for an entry
# that emits none), or NULL for no priors. JAGS_fit() reads the nodes of each
# entry from the pieces of the syntax it fits.
.JAGS_prior_list_syntax <- function(prior_list){

  if(length(prior_list) == 0){
    return(NULL)
  }
  check_list(prior_list, "prior_list")
  if(is.prior(prior_list) | !all(sapply(prior_list, is.prior)))
    stop("'prior_list' must be a list of priors.")
  .check_prior_list_unique_names(prior_list)
  .bt_check_improper_prior_list(prior_list)
  .bt_validate_ordered_shared_allocations(prior_list)
  .bt_regularized_validate_roots(prior_list)
  .bt_g_check_owners(prior_list)

  .JAGS_add_priors.fun(prior_list, pieces = TRUE)
}

# The model syntax with the prior syntax of .JAGS_prior_list_syntax() added at
# the opening of the model block.
.JAGS_add_priors_emitted <- function(syntax, prior_syntax){

  syntax <- .check_JAGS_syntax(syntax)
  if(is.null(prior_syntax)){
    return(syntax)
  }

  # identify parts of the syntax
  opening_bracket <- .JAGS_model_block_opening(syntax)
  syntax_start    <- substr(syntax, 1, opening_bracket)
  syntax_end      <- substr(syntax, opening_bracket + 1, nchar(syntax))

  # merge everything back together
  paste0(syntax_start, "\n", prior_syntax[["syntax"]], "\n", syntax_end)
}

# The syntax of the priors of 'prior_list', the statements of each entry in
# turn (with 'pieces', also the statements of each entry, NULL for an entry
# that emits none).
.JAGS_add_priors.fun       <- function(prior_list, numeric_literals = FALSE, pieces = FALSE){

  syntax_priors <- ""
  syntax_pieces <- vector("list", length(prior_list))
  names(syntax_pieces) <- names(prior_list)
  ordered_allocation_keys <- character()

  for(i in seq_along(prior_list)){

    piece <- NULL
    matched <- TRUE
    if(!is.null(.bt_g_block(prior_list[[i]]))){
      piece <- .bt_g_syntax(prior_list[[i]], names(prior_list)[i])
    }else if(is.prior.regularized(prior_list[[i]])){
      stop("Bind a regularization group in a formula prior list before generating JAGS priors.", call. = FALSE)
    }else if(is.prior.regularized_term(prior_list[[i]])){
      piece <- .bt_regularized_jags(prior_list[[i]], names(prior_list)[i])
    }else if(is.prior.weightfunction(prior_list[[i]])){

      piece <- .JAGS_prior.weightfunction(prior_list[[i]])

    }else if(is_prior_phacking(prior_list[[i]])){

      piece <- .JAGS_prior.phacking(prior_list[[i]])

    }else if(is_prior_bias(prior_list[[i]])){

      piece <- .JAGS_prior.bias(prior_list[[i]])

    }else if(is.prior.PET(prior_list[[i]]) | is.prior.PEESE(prior_list[[i]])){

      piece <- .JAGS_prior.PP(prior_list[[i]])

    }else if(is.prior.R2(prior_list[[i]])){

      piece <- .JAGS_prior.R2(prior_list[[i]], names(prior_list)[i])

    }else if(is.prior.R2_budget(prior_list[[i]])){

      piece <- .bt_R2_core_syntax(prior_list[[i]])

    }else if(is.prior.spike_and_slab(prior_list[[i]])){

      piece <- .JAGS_prior.spike_and_slab(prior_list[[i]], names(prior_list)[i], numeric_literals)

    }else if(is.prior.mixture(prior_list[[i]])){

      piece <- .JAGS_prior.mixture(prior_list[[i]], names(prior_list)[i], numeric_literals)

    }else if(is.prior.ordered(prior_list[[i]])){

      ordered_syntax <- .JAGS_prior.ordered(
        prior_list[[i]],
        names(prior_list)[i],
        emitted_allocations = ordered_allocation_keys
      )
      piece <- ordered_syntax[["syntax"]]
      ordered_allocation_keys <- unique(c(
        ordered_allocation_keys,
        ordered_syntax[["allocation_keys"]]
      ))

    }else if(is.prior.factor(prior_list[[i]])){

      piece <- .JAGS_prior.factor(prior_list[[i]], names(prior_list)[i])

    }else if(is.prior.vector(prior_list[[i]])){

      piece <- .JAGS_prior.vector(prior_list[[i]], names(prior_list)[i])

    }else if(is.prior.simple(prior_list[[i]])){

      piece <- .JAGS_prior.simple(prior_list[[i]], names(prior_list)[i], numeric_literals)

    }else if(is.prior.improper(prior_list[[i]])){

      piece <- .JAGS_prior.improper(prior_list[[i]], names(prior_list)[i], i)

    }else{
      matched <- FALSE
    }
    if(matched){
      syntax_priors <- paste(syntax_priors, piece)
      syntax_pieces[i] <- list(piece)
    }
  }

  if(pieces){
    return(list(syntax = syntax_priors, pieces = syntax_pieces))
  }
  return(syntax_priors)
}
.JAGS_prior.simple         <- function(prior, parameter_name, numeric_literals = FALSE){

  .check_prior(prior, allow_expressions = TRUE)
  if(!is.prior.simple(prior))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")

  # parse expressions to test
  if(.is_prior_expression(prior)){
    prior <- .prior_expression_to_character(prior)
  }
  number <- function(value){
    if(numeric_literals && is.numeric(value) && all(is.finite(value))) .prior_ordered_format_number(value) else .JAGS_prior_number(value)
  }

  # JAGS cannot bound a uniform distribution with T(): a truncated uniform
  # prior is the uniform distribution on the intersection of its range and its
  # truncation
  if(prior[["distribution"]] == "uniform"){
    uniform_range <- c(
      max(prior$parameter[["a"]], prior$truncation[["lower"]]),
      min(prior$parameter[["b"]], prior$truncation[["upper"]])
    )
  }

  # distribution
  syntax <- switch(
    prior[["distribution"]],
    "point"     = paste0(parameter_name," = ",number(prior$parameter[["location"]])),
    "normal"    = paste0(parameter_name," ~ dnorm(",number(prior$parameter[["mean"]]),",", number(.JAGS_parameter_to_precision(prior$parameter[["sd"]], "normal")),")"),
    "laplace"   = {
      scale <- prior$parameters$scale
      if(is.numeric(scale) && !is.finite(1 / scale)){
        .prior_numerical_signal("JAGS syntax", "laplace", "finite", 1L,
          "The reciprocal Laplace scale exceeds the largest representable JAGS rate", error = TRUE)
      }
      rate <- if(is.numeric(scale)) number(1 / scale) else paste0("1/(", scale, ")")
      paste0(parameter_name, " ~ ddexp(", number(prior$parameters$location), ",", rate, ")")
    },
    "lognormal" = paste0(parameter_name," ~ dlnorm(",number(prior$parameter[["meanlog"]]),",", number(.JAGS_parameter_to_precision(prior$parameter[["sdlog"]], "lognormal")),")"),
    "t"         = paste0(parameter_name," ~ dt(",number(prior$parameter[["location"]]),",", number(.JAGS_parameter_to_precision(prior$parameter[["scale"]], "t")),",", number(prior$parameter[["df"]]),")"),
    "gamma"     = paste0(parameter_name," ~ dgamma(",number(prior$parameter[["shape"]]),",",number(prior$parameter[["rate"]]),")"),
    "invgamma"  = paste0(parameter_name," ~ dbt_invgamma(",number(prior$parameter[["shape"]]),",",number(prior$parameter[["scale"]]),")"),
    "exp"       = paste0(parameter_name," ~ dexp(",number(prior$parameter[["rate"]]),")"),
    "beta"      = paste0(parameter_name," ~ dbeta(",number(prior$parameter[["alpha"]]),",",number(prior$parameter[["beta"]]),")"),
    "bernoulli" = paste0(parameter_name," ~ dbern(",number(prior$parameter[["probability"]]),")"),
    "uniform"   = paste0(parameter_name," ~ dunif(",number(uniform_range[1]),",",number(uniform_range[2]),")"),
    "moment"    = paste0(parameter_name," ~ dbt_moment(",number(prior$parameter[["location"]]),",",number(prior$parameter[["tau"]]),",",number(prior$parameter[["order"]]),")"),
    "invmoment" = paste0(parameter_name," ~ dbt_invmoment(",number(prior$parameter[["location"]]),",",number(prior$parameter[["tau"]]),",",number(prior$parameter[["order"]]),",",number(prior$parameter[["df"]]),")")
  )

  # add truncation
  if(prior[["distribution"]] != "uniform" && !.is_prior_default_range(prior)){
    syntax <- paste0(syntax, "T(",
                     ifelse(is.infinite(prior$truncation[["lower"]]),"",number(prior$truncation[["lower"]])),
                     ",",
                     ifelse(is.infinite(prior$truncation[["upper"]]),"",number(prior$truncation[["upper"]])),
                     ")")
  }

  # finish the line
  syntax <- paste0(syntax, "\n")

  return(syntax)
}
# an improper prior: the BayesTools module distribution, whose argument is the
# position of the prior in the prior list
.JAGS_prior.improper       <- function(prior, parameter_name, position){

  check_char(parameter_name, "parameter_name")
  .bt_check_improper_entry(prior, parameter_name)
  paste0(parameter_name, " ~ ", .bt_improper_jags_distribution(prior, position), "\n")
}
.JAGS_prior_dirichlet_eta_name <- function(parameter_name){
  paste0("prior_par_eta_", parameter_name)
}
.JAGS_prior.vector         <- function(prior, parameter_name){

  .check_prior(prior, allow_expressions = TRUE)
  if(!is.prior.vector(prior))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")
  check_int(prior$parameters[["K"]], "K", lower = 1)
  if(prior[["distribution"]] != "mpoint")
    .check_vector_truncation_unsupported(prior$truncation)

  # parse expressions to test
  if(.is_prior_expression(prior)){
    prior <- .prior_expression_to_character(prior)
  }

  if(prior[["distribution"]] == "dirichlet"){
    eta_name <- .JAGS_prior_dirichlet_eta_name(parameter_name)
    syntax <- paste0(vapply(seq_len(prior$parameters[["K"]]), function(i){
      paste0(eta_name, "[", i, "] ~ dgamma(", .JAGS_prior_number(prior$parameters[["alpha"]][i]), ", 1)\n")
    }, character(1)), collapse = "")
    syntax <- paste0(
      syntax,
      paste0(.bt_deterministic_node_emit(.bt_dnode_prior_dirichlet(parameter_name, prior)), "\n", collapse = ""))

  }else if(prior[["distribution"]] %in% c("mnormal", "mt")){
    # create the location/means vector the sigma matrix

    par1 <- switch(
      prior[["distribution"]],
      "mnormal" = prior$parameter[["mean"]],
      "mt"      = prior$parameter[["location"]]
    )
    par2 <- switch(
      prior[["distribution"]],
      "mnormal" = prior$parameter[["sd"]],
      "mt"      = prior$parameter[["scale"]]
    )

    par1 <- .JAGS_prior_number(par1)
    par2 <- .JAGS_prior_number(.JAGS_parameter_to_precision(par2, prior[["distribution"]]))

    # TODO: beautify this code by specific JAGS distributions?
    if(prior[["distribution"]] == "mt"){
      # using the chisq * covariance parametrization since the mt fails with 1 df
      # (using a common df parameter as in Rouder et al. 2012)
      syntax <- paste0("prior_par1_", parameter_name, " = rep(0,", prior$parameter[["K"]], ")\n")
      syntax <- paste0(syntax, "prior_par_s_", parameter_name, " ~ dgamma(", .JAGS_prior_number(prior$parameter[["df"]]/2), ", ", .JAGS_prior_number(prior$parameter[["df"]]/2),")\n")
      syntax <- paste0(
        syntax,
        "for(i in 1:", prior$parameters[["K"]], "){\n",
        "  prior_par2_", parameter_name, "[i,i] <- ", par2, "\n",
        "  for(j in 1:(i-1)){\n",
        "    prior_par2_", parameter_name, "[i,j] <- 0\n",
        "  }\n",
        "  for (j in (i+1):", prior$parameters[["K"]], "){\n",
        "    prior_par2_", parameter_name, "[i,j] <- 0\n",
        "  }\n",
        "}\n",
        "prior_par_z_", parameter_name, " ~ dmnorm(prior_par1_", parameter_name, ",prior_par2_", parameter_name, ")\n")
      syntax <- paste0(
        syntax,
        paste0(.bt_deterministic_node_emit(.bt_dnode_prior_mt(parameter_name, prior)), "\n", collapse = ""))
    }else if(prior[["distribution"]] == "mnormal"){
      syntax <- paste0("prior_par1_", parameter_name, " = rep(", par1, ",", prior$parameter[["K"]], ")\n")
      syntax <- paste0(
        syntax,
        "for(i in 1:", prior$parameters[["K"]], "){\n",
        "  prior_par2_", parameter_name, "[i,i] <- ", par2, "\n",
        "  for(j in 1:(i-1)){\n",
        "    prior_par2_", parameter_name, "[i,j] <- 0\n",
        "  }\n",
        "  for (j in (i+1):", prior$parameters[["K"]], "){\n",
        "    prior_par2_", parameter_name, "[i,j] <- 0\n",
        "  }\n",
        "}\n")
      syntax <- paste0(syntax, parameter_name," ~ dmnorm(prior_par1_", parameter_name, ",prior_par2_", parameter_name, ")\n")
    }

  }else if(prior[["distribution"]] == "mpoint"){

    syntax <- paste0(
      "for(i in 1:", prior$parameters[["K"]], "){\n",
      "  ", parameter_name, "[i] = ", .JAGS_prior_number(prior$parameter[["location"]]), " \n",
      "}\n")

  }


  return(syntax)
}
.JAGS_prior.factor         <- function(prior, parameter_name){

  .check_prior(prior, allow_expressions = TRUE)
  if(!is.prior.factor(prior))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")
  check_int(.get_prior_factor_levels(prior), "levels", lower = 1)

  if(is.prior.ordered(prior)){

    syntax <- .JAGS_prior.ordered(prior, parameter_name)[["syntax"]]

  }else if(is.prior.treatment(prior) | is.prior.independent(prior)){

    syntax <- paste0(
      "for(i in 1:", .get_prior_factor_levels(prior), "){\n",
      "  ", .JAGS_prior.simple(prior, paste0(parameter_name, "[i]")),
      "}\n")

  }else if(is.prior.orthonormal(prior) | is.prior.meandif(prior)){

    prior$parameters[["K"]] <- .get_prior_factor_levels(prior)

    syntax <- .JAGS_prior.vector(prior, parameter_name)

  }

  return(syntax)
}
.JAGS_prior.ordered        <- function(prior, parameter_name, emitted_allocations = character()){

  .bt_require_ordered_metadata(prior, parameter_name)
  .check_prior(prior, allow_expressions = TRUE)
  if(!is.prior.ordered(prior))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")

  metadata <- .prior_ordered_metadata(prior)
  spec <- .bt_ordered_spec(parameter_name, prior)
  total_name <- .prior_ordered_total_name(parameter_name)

  syntax <- .JAGS_prior.ordered_total(prior$total, total_name, metadata$theta_dim, spec$total_node)

  emitted_now <- character()
  dirichlet_records <- spec$allocations[vapply(spec$allocations, function(record){
    identical(record$spec$type, "dirichlet")
  }, logical(1))]
  for(record in dirichlet_records){
    if(record$key %in% emitted_allocations || record$key %in% emitted_now){
      next
    }
    eta_name <- .JAGS_prior_dirichlet_eta_name(record$node)
    for(j in seq_len(record$dim)){
      syntax <- paste0(
        syntax,
        eta_name, "[", j, "] ~ dgamma(", .prior_ordered_format_number(record$spec$alpha[j]), ", 1)\n"
      )
    }
    syntax <- paste0(syntax, paste0(.bt_deterministic_node_emit(
      .bt_dnode_ordered_allocation(parameter_name, record)), collapse = "\n"), "\n")
    emitted_now <- c(emitted_now, record$key)
  }

  syntax <- paste0(syntax, paste0(.bt_deterministic_node_emit(
    .bt_dnode_ordered_coefficients(spec)), collapse = "\n"), "\n")

  list(syntax = syntax, allocation_keys = emitted_now)
}

.JAGS_prior.ordered_total  <- function(total, total_name, theta_dim, total_node = NULL){

  if(is.prior.spike_and_slab(total) && theta_dim > 1L){
    variable_prior <- .get_spike_and_slab_variable(total)
    inclusion_prior <- .get_spike_and_slab_inclusion(total)
    variable_list <- list(variable_prior)
    inclusion_list <- list(inclusion_prior)
    names(variable_list) <- paste0(total_name, "_variable")
    names(inclusion_list) <- paste0(total_name, "_inclusion")

    syntax <- paste0(
      .JAGS_add_priors.fun(inclusion_list, numeric_literals = TRUE),
      total_name, "_indicator ~ dbern(", total_name, "_inclusion)\n"
    )
    for(i in seq_len(theta_dim)){
      syntax <- paste0(
        syntax,
        .JAGS_prior.simple(variable_prior, paste0(total_name, "_variable[", i, "]"), numeric_literals = TRUE),
        .bt_deterministic_node_emit(total_node)[[i]], "\n"
      )
    }
    return(syntax)
  }

  if(theta_dim > 1L){
    if(!is.prior.simple(total) || is.prior.point(total)){
      if(is.prior.point(total)){
        literal <- if(.is_prior_expression(total)) .prior_expression_to_character(total)$parameters$location else{
          .prior_ordered_format_number(total$parameters$location)
        }
        syntax <- ""
        for(i in seq_len(theta_dim)){
          syntax <- paste0(
            syntax,
            total_name, "[", i, "] <- ", literal, "\n"
          )
        }
        return(syntax)
      }
      .bt_ordered_stop("Multi-slice ordered interactions require a simple scalar, point, or spike-and-slab 'total' prior; general mixture totals are unavailable.",
        "BayesTools_ordered_unavailable")
    }

    syntax <- ""
    for(i in seq_len(theta_dim)){
      syntax <- paste0(syntax, .JAGS_prior.simple(total, paste0(total_name, "[", i, "]"), numeric_literals = TRUE))
    }
    return(syntax)
  }

  total_list <- list(total)
  names(total_list) <- total_name
  .JAGS_add_priors.fun(total_list, numeric_literals = TRUE)
}
.JAGS_prior.PP             <- function(prior){

  .check_prior(prior, allow_expressions = TRUE)
  if(!is.prior.PET(prior) & !is.prior.PEESE(prior))
    stop("improper prior provided")

  if(is.prior.PET(prior)){
    syntax <- .JAGS_prior.simple(prior, "PET")
  }else if(is.prior.PEESE(prior)){
    syntax <- .JAGS_prior.simple(prior, "PEESE")
  }

  return(syntax)
}
.JAGS_prior.weightfunction <- function(prior){

  .check_prior(prior)
  if(!is.prior.weightfunction(prior))
    stop("improper prior provided")

  spec <- selection_backend_spec(prior, include_init = FALSE)
  return(.JAGS_selection_backend_syntax(spec))
}
.JAGS_prior.phacking      <- function(prior){

  .check_prior(prior)
  if(!is_prior_phacking(prior))
    stop("improper prior provided")

  spec <- selection_backend_spec(prior, include_init = FALSE)
  return(.JAGS_selection_backend_syntax(spec))
}
.JAGS_prior.bias          <- function(prior){

  .check_prior(prior)
  if(!is_prior_bias(prior))
    stop("improper prior provided")

  spec <- selection_backend_spec(prior, include_init = FALSE)
  return(.JAGS_selection_backend_syntax(spec))
}

.JAGS_selection_backend_syntax <- function(spec){

  code <- c(spec$prior_code, spec$transform_code)
  code <- code[nzchar(code)]
  if(length(code) == 0L){
    return("")
  }
  code <- sub("[\r\n]+$", "", code)

  paste0(paste0(code, collapse = "\n"), "\n")
}

# Single source of truth for the JAGS node names of one weightfunction
# component. The model syntax and the initial values must agree on which node
# is stochastic: `omega_target` is a deterministic array expanded onto the
# global cut grid, so initial values placed there are either ignored or, when
# the expansion changes the array length, abort JAGS with a dimension mismatch.
# Initial values belong on `omega_local` / `log_omega`.
.weightfunction_component_node_names <- function(prior, component_id = NULL,
                                                 global_cuts = NULL,
                                                 force_one_sided = FALSE){

  n_bins        <- .weightfunction_n_bins(prior)
  expansion     <- .weightfunction_mapping_expansion(prior, force_one_sided)
  all_cuts      <- if(is.null(global_cuts)) expansion$cuts else global_cuts
  needs_mapping <- !identical(all_cuts, .weightfunction_local_cuts(prior)) ||
    !identical(expansion$index, seq_len(n_bins))
  suffix        <- if(is.null(component_id)) "" else paste0("_component_", component_id)

  list(
    n_bins        = n_bins,
    expansion     = expansion,
    all_cuts      = all_cuts,
    needs_mapping = needs_mapping,
    omega_local   = if(is.null(component_id) && !needs_mapping){
      "omega"
    }else{
      paste0("omega_local", suffix)
    },
    omega_target  = paste0("omega", suffix),
    log_omega     = paste0("log_omega", suffix),
    omega_ratio   = paste0("omega_ratio", suffix),
    eta           = paste0("eta", suffix),
    std_eta       = paste0("std_eta", suffix)
  )
}

.JAGS_prior.spike_and_slab <- function(prior, parameter_name, numeric_literals = FALSE){

  .check_prior(prior)
  if(!is.prior.spike_and_slab(prior))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")

  prior_variable_list  <- list(.get_spike_and_slab_variable(prior))
  prior_inclusion_list <- list(.get_spike_and_slab_inclusion(prior))
  names(prior_variable_list)  <- paste0(parameter_name, "_variable")
  names(prior_inclusion_list) <- paste0(parameter_name, "_inclusion")
  if(!is.null(.bt_fi_info(prior))){
    return(.bt_fi_spike_syntax(prior, parameter_name, prior_variable_list, numeric_literals))
  }

  syntax <- paste0(
    .JAGS_add_priors.fun(prior_variable_list, numeric_literals),
    .JAGS_add_priors.fun(prior_inclusion_list, numeric_literals),
    parameter_name, "_indicator ~ dbern(",   paste0(parameter_name, "_inclusion"), ")\n",
    .bt_deterministic_node_emit(.bt_dnode_prior_mixture(parameter_name, prior)), "\n"
  )

  return(syntax)
}
.JAGS_prior.mixture        <- function(prior_list, parameter_name, numeric_literals = FALSE){

  .check_prior_list(prior_list, allow_expressions = TRUE)
  if(!is.prior.mixture(prior_list))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")

  if(inherits(prior_list, "prior.bias_mixture")){

    # the compiled indicator ('bias_indicator') and branch nodes have fixed
    # names, which every consumer of the fit expects under 'bias'
    if(parameter_name != "bias")
      stop("A publication-bias mixture must be named 'bias' in the prior list, not '",
           parameter_name, "'.", call. = FALSE)

    # dispatch between publication bias prior mixture and a standard prior mixture
    components        <- .JAGS_bias_mixture_components(prior_list)
    is_PET            <- components$PET
    is_PEESE          <- components$PEESE
    is_weightfunction <- components$weightfunction
    is_phacking       <- components$phacking
    is_bias           <- components$bias
    is_none           <- components$none
    branch_info       <- lapply(prior_list, .selection_branch_info)
    has_selection     <- vapply(branch_info, function(x) !is.null(x$selection), logical(1))
    has_phacking      <- vapply(branch_info, function(x) !is.null(x$phacking),  logical(1))

    # if any prior is bias related, the whole component must be dispatching publication bias
    if(any(!(is_PET | is_PEESE | is_weightfunction | is_phacking | is_bias | is_none)))
      stop("Mixture of publication bias and standard priors is not supported.")

    prior_weights <- attr(prior_list, "prior_weights")
    .check_mixture_prior_weights(prior_weights)
    if(any(has_selection) || any(has_phacking)){
      spec <- selection_backend_spec(prior_list, include_init = FALSE)
      syntax <- .JAGS_selection_backend_syntax(spec)
    }else{
      syntax <- paste0(" bias_indicator ~ dcat(c(", paste0(.JAGS_prior_number(prior_weights), collapse = ", "), "))\n")
    }

    if(any(is_PET)){
      if(sum(is_PET) > 1) stop("Only one PET style publication bias adjustment is allowed.")

      syntax <- paste0(
        syntax,
        .JAGS_prior.bias_term_source(prior_list, "PET"),
        " ", .bt_deterministic_node_emit(
          .bt_dnode_prior_mixture_bias_term(parameter_name, prior_list, "PET")
        ), "\n"
      )
    }
    if(any(is_PEESE)){
      if(sum(is_PEESE) > 1) stop("Only one PEESE style publication bias adjustment is allowed.")

      syntax <- paste0(
        syntax,
        .JAGS_prior.bias_term_source(prior_list, "PEESE"),
        " ", .bt_deterministic_node_emit(
          .bt_dnode_prior_mixture_bias_term(parameter_name, prior_list, "PEESE")
        ), "\n"
      )
    }

  }else{

    prior_weights    <- attr(prior_list, "prior_weights")
    .check_mixture_prior_weights(prior_weights)
    prior_weights <- if(!is.null(.bt_fi_info(prior_list))){
      .bt_fi_mixture_weights(prior_list)
    }else if(numeric_literals){
      # JAGS draws from the weights it reads from these literals, which can
      # differ from the stored weights in the last digits
      literals <- vapply(prior_weights,.prior_ordered_format_number,character(1))
      .check_mixture_prior_weights(.JAGS_read_number(literals))
      literals
    }else{
      .JAGS_prior_number(prior_weights)
    }
    prior_components <- as.list(prior_list)
    class(prior_components) <- "list"
    names(prior_components) <- paste0(parameter_name, "_component_", seq_along(prior_components))

    syntax <- paste0(
      " ", parameter_name, "_indicator ~ dcat(c(", paste0(prior_weights, collapse = ", "), "))\n",
      sapply(.JAGS_add_priors.fun(prior_components, numeric_literals), paste, collapse = "\n"),
      " ", .bt_deterministic_node_emit(.bt_dnode_prior_mixture(parameter_name, prior_list)), "\n"
    )
  }

  return(syntax)
}

# The prior statement of the PET or PEESE term of a publication-bias mixture,
# written for its source node ('PET_1', 'PEESE_1'; see
# .bt_dnode_prior_mixture_bias_term()).
.JAGS_prior.bias_term_source <- function(prior_list, term){

  is_term <- sapply(prior_list, if(identical(term, "PET")) is.prior.PET else is.prior.PEESE)
  named_prior <- prior_list[[which(is_term)]]
  class(named_prior) <- class(named_prior)[!class(named_prior) %in% paste0("prior.", term)]
  named_prior <- stats::setNames(list(named_prior), paste0(term, "_1"))

  .JAGS_add_priors.fun(named_prior)
}


# Structural view of JAGS source. Match SPECIAL (%+[^% \t\r\n]*%) and comments
# in one left-to-right pass, so their contents cannot start another token.
# The greedy leading percent run gives the scanner's longest SPECIAL match.
# Keep special operators as opaque punctuation. Preserve line endings and
# source offsets for consumers that edit the original text.
.JAGS_mask_comments <- function(syntax){

  spans <- gregexpr("(?s)%+[^% \t\r\n]*%|/\\*.*?(?:\\*/|\\z)|#[^\r\n]*", syntax, perl = TRUE)
  regmatches(syntax, spans) <- lapply(regmatches(syntax, spans), function(tokens){
    special <- startsWith(tokens, "%")
    tokens[special] <- strrep("%", nchar(tokens[special]))
    tokens[!special] <- gsub("[^\r\n]", " ", tokens[!special], perl = TRUE)
    tokens
  })

  syntax
}

# The position of the opening brace of the model block: generated syntax is
# inserted there, never into a data block that precedes the model block. A
# comment before or inside the block header is no part of the header.
.JAGS_model_block_opening <- function(syntax){

  opening <- regexpr("(^|[^A-Za-z0-9_.])model[[:space:]]*\\{", .JAGS_mask_comments(syntax), perl = TRUE)
  if(opening < 1L){
    stop("The JAGS model syntax has no 'model' block with an opening brace.", call. = FALSE)
  }

  as.integer(opening) + attr(opening, "match.length") - 1L
}

.check_JAGS_syntax <- function(syntax){

  check_char(syntax, "syntax", allow_NULL = TRUE)
  if(is.null(syntax)){
    syntax <- "model{}"
  }
  if(!grepl("model", syntax, fixed = TRUE))
    stop("syntax must be a JAGS model syntax")
  if(!grepl("{", syntax, fixed = TRUE))
    stop("syntax must be a JAGS model syntax")
  if(!grepl("}", syntax, fixed = TRUE))
    stop("syntax must be a JAGS model syntax")
  return(syntax)
}
# The text of a numeric constant of the emitted JAGS syntax. A constant that
# JAGS reads as another double is sampled as another value than the one the
# prior declares (an atom would no longer equal its declared location), so the
# text of as.character() (15 significant digits) is kept where it reads back to
# the same double, and otherwise the shortest of 16 and 17 significant digits
# that does is used (sprintf() always writes the '.' decimal mark). The text is
# read back as JAGS reads it (.JAGS_read_number()), not with as.numeric().
# Text (an expression) is returned as it is.
.JAGS_prior_number <- function(value){

  if(!is.numeric(value)){
    return(value)
  }

  # as.character() writes the decimal mark of options(OutDec), which
  # as.numeric() does not read back: the constant is always written with '.'
  decimal_mark <- getOption("OutDec", ".")
  vapply(as.double(value), function(x){
    text <- as.character(x)
    if(is.character(decimal_mark) && length(decimal_mark) == 1L &&
       nzchar(decimal_mark) && !identical(decimal_mark, ".")){
      text <- gsub(decimal_mark, ".", text, fixed = TRUE)
    }
    if(!is.finite(x) || identical(.JAGS_read_number(text), x)){
      return(text)
    }
    for(digits in 16:17){
      text <- sprintf(paste0("%.", digits, "g"), x)
      if(identical(.JAGS_read_number(text), x)){
        break
      }
    }
    text
  }, character(1), USE.NAMES = FALSE)
}

# The text 'text' of a finite numeric constant 'value' written with fixed
# digits (17 significant digits, the text of the CAR, mean-centering,
# allocation, LKJ and ordered emitters), checked as .JAGS_prior_number()
# checks its own: kept where JAGS reads it back as the same double, so that
# the model text of such values does not change, and otherwise replaced by the
# text of .JAGS_prior_number(). format() with 17 digits does not always give
# a text that reads back (about one value in 10,000 above 1e40 is one unit in
# the last place off).
# The text reads back as the declared double; the value JAGS samples can still
# differ, which no text can prevent: JAGS folds constant expressions, a
# literal with a minus sign included, and merges two folded constants of one
# model that differ by less than about 16 machine epsilons in absolute value
# (-1 and -1.000000000000001, or -1e-15 and -2e-15, become one value). Plain
# positive literals are not merged, and the absolute change is below 3.6e-15.
.JAGS_checked_number_text <- function(text, value){

  if(identical(.JAGS_read_number(text), as.double(value))) text else .JAGS_prior_number(value)
}

# The text of an R expression (a call, symbol, or constant) that BayesTools
# writes into JAGS code: each finite numeric constant is written by
# .JAGS_prior_number() (digits that read back as the same double, the '.'
# decimal mark whatever options(OutDec), an integer literal such as 2L as a
# JAGS number, a negative constant as a negated one), the rest as deparse()
# writes it with 'width.cutoff', its lines joined by 'collapse'. The constants
# are written as symbols of the same text, so deparse() breaks the lines where
# it breaks them for the constants themselves.
.bt_jags_expression_text <- function(expr, width.cutoff = 500L, collapse = ""){

  constant <- function(value){
    text <- as.symbol(.JAGS_prior_number(abs(value)))
    if(value < 0) call("-", text) else text
  }
  literal <- function(node){
    if(is.numeric(node) && length(node) == 1L && is.finite(node)){
      return(constant(node))
    }
    if(is.call(node)){
      # (an empty or NULL argument is kept as it is: assigning NULL would drop it)
      for(k in seq_along(node)){
        if(!identical(node[[k]], quote(expr = )) && !is.null(node[[k]])){
          node[[k]] <- literal(node[[k]])
        }
      }
    }
    node
  }

  paste(deparse(literal(expr), width.cutoff = width.cutoff, backtick = FALSE), collapse = collapse)
}

# The constants of an R expression that BayesTools writes into JAGS code must
# be finite: JAGS has no text for Inf, NA, or NaN, and reads the word that
# deparse() writes as a node of that name, which model data can define. Such
# a constant (a non-finite number or a logical NA, also an element of a vector
# constant such as c(1, Inf) in a constructed expression) stops with an error
# of class BayesTools_expression_nonfinite_constant (parent
# BayesTools_expression_invalid), whose 'constant' is that element; a symbol
# the user wrote, such as `Inf`, stays a node.
.bt_check_expression_constants <- function(expr){

  constant <- NULL
  find <- function(node){
    if((is.numeric(node) || is.logical(node)) && any(!is.finite(node))){
      constant <<- node[!is.finite(node)][[1L]]
    }else if(is.call(node)){
      for(k in seq_along(node)[-1L]){
        if(is.null(constant) && !identical(node[[k]], quote(expr = )) && !is.null(node[[k]])){
          find(node[[k]])
        }
      }
    }
  }
  find(expr)
  if(is.null(constant)){
    return(invisible(TRUE))
  }

  word <- deparse(constant)
  text <- paste(deparse(expr, width.cutoff = 500L), collapse = "")
  stop(structure(
    class = c("BayesTools_expression_nonfinite_constant", "BayesTools_expression_invalid", "error", "condition"),
    list(
      message    = paste0("The expression '", text, "' has the constant '", word, "', which JAGS would read as a ",
                          "node named '", word, "'. Replace the constant with a finite number."),
      call       = NULL,
      expression = text,
      constant   = constant
    )
  ))
}

# The doubles JAGS reads from the text of numeric constants: the C library's
# strtod(), which rounds correctly. as.numeric() can differ in the last digit
# where R's long double is double (Apple silicon); see src/r-decimal-read.c.
# The text is read under the "C" numeric locale, whatever the session's
# LC_NUMERIC (under which JAGS itself cannot be given a model, see
# .bt_check_numeric_locale()).
.JAGS_read_number <- function(text){

  .BayesTools_require_native("decimal-reading")
  .Call("BayesTools_decimal_read", as.character(text), PACKAGE = "BayesTools")
}
# The publication-bias role of every component of a bias mixture, shared by the
# syntax, initial-value, and monitor emitters.
.JAGS_bias_mixture_components <- function(prior_list){

  list(
    PET            = sapply(prior_list, is.prior.PET),
    PEESE          = sapply(prior_list, is.prior.PEESE),
    weightfunction = sapply(prior_list, is.prior.weightfunction),
    phacking       = sapply(prior_list, is_prior_phacking),
    bias           = sapply(prior_list, is_prior_bias),
    none           = sapply(prior_list, is.prior.none)
  )
}

.JAGS_parameter_to_precision <- function(parameter, family = "declared"){

  if(is.character(parameter)){
    parameter <- paste0("1/pow(", parameter, ", 2)")
  }else{
    # the square of a huge scale overflows (and that of a tiny one underflows):
    # the precision is then the square of the inverse scale, which keeps the
    # value 1 / scale^2 of every other scale exactly
    precision <- 1/parameter^2
    inverse   <- which(is.finite(parameter) & (!is.finite(precision) | precision == 0))
    precision[inverse] <- (1/parameter[inverse])^2
    unrepresentable <- which(is.finite(parameter) & (!is.finite(precision) | precision == 0))
    if(length(unrepresentable) > 0L){
      # the precision must be a finite nonzero double: scales from 1 / sqrt(xmax)
      # = 7.46e-155 to about 2^537.5 = 6.36e161 are accepted (above 6.7e153 the
      # precision is subnormal), the message gives the range rounded inwards
      .prior_numerical_signal("JAGS syntax", family, "finite", unrepresentable,
        paste0("The precision 1 / scale^2 of a scale of ",
               paste(format(parameter[unrepresentable], digits = 3), collapse = ", "),
               " is not representable in double precision; use a scale between 7.5e-155 and 6.3e161",
               " (above 6.7e153 the precision is subnormal and keeps fewer significant digits)"),
        error = TRUE)
    }
    parameter <- precision
  }

  return(parameter)
}
