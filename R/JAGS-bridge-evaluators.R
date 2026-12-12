.bt_JAGS_bridge_compile_prior_list_evaluator <- function(prior_list,
                                                         emitted_allocations = character()){

  if(length(prior_list) == 0L){
    return(list(
      log_prior = function(samples) 0,
      parameters = function(samples) list(),
      allocation_keys = unique(emitted_allocations)
    ))
  }

  if(!is.list(prior_list))
    stop("'prior_list' must be a list.", call. = FALSE)
  if(is.prior(prior_list) | !all(sapply(prior_list, is.prior)))
    stop("'prior_list' must be a list of priors.", call. = FALSE)
  .check_prior_list_unique_names(prior_list)
  .bt_g_bridge_check(prior_list)

  evaluators <- vector("list", length(prior_list))
  ordered_allocation_keys <- unique(emitted_allocations)
  for(i in seq_along(prior_list)){
    if(is.prior.ordered(prior_list[[i]])){
      evaluator <- .bt_JAGS_bridge_compile_ordered_evaluator(
        prior_list[[i]],
        names(prior_list)[i],
        emitted_allocations = ordered_allocation_keys
      )
      ordered_allocation_keys <- unique(c(
        ordered_allocation_keys,
        evaluator[["allocation_keys"]]
      ))
      evaluators[[i]] <- evaluator[["evaluator"]]
    }else{
      evaluators[[i]] <- .bt_JAGS_bridge_compile_prior_evaluator(
        prior_list[[i]],
        names(prior_list)[i]
      )
    }
  }

  list(
    log_prior = function(samples){
      marglik <- 0
      for(evaluator in evaluators){
        marglik <- marglik + evaluator$log_prior(samples)
      }
      marglik
    },
    parameters = function(samples){
      parameters <- list()
      for(evaluator in evaluators){
        parameters <- c(parameters, evaluator$parameters(samples))
      }
      parameters
    },
    allocation_keys = ordered_allocation_keys
  )
}

.bt_JAGS_bridge_compile_prior_evaluator <- function(prior_object, parameter_name){

  force(prior_object)
  force(parameter_name)

  if(!is.null(attr(prior_object, "g_term", exact = TRUE))){
    density <- .bt_g_bridge_density(prior_object, parameter_name)
    values <- .bt_JAGS_bridge_compile_parameter_values(prior_object, parameter_name)
    return(list(
      log_prior = function(samples) density(.bt_regularized_bridge_row(samples)),
      parameters = function(samples) stats::setNames(list(values(samples)), parameter_name)
    ))
  }else if(is.prior.weightfunction(prior_object)){
    return(.bt_JAGS_bridge_compile_weightfunction_evaluator(prior_object))
  }else if(is.prior.none(prior_object)){
    return(list(
      log_prior = function(samples) 0,
      parameters = function(samples) list()
    ))
  }else if(is_prior_phacking(prior_object)){
    return(.bt_JAGS_bridge_compile_phacking_evaluator(prior_object))
  }else if(is_prior_bias(prior_object)){
    return(.bt_JAGS_bridge_compile_bias_evaluator(prior_object))
  }else if(is.prior.mixture(prior_object)){
    .JAGS_marglik_stop_unsupported_mixture(prior_object)
  }else if(is.prior.regularized_term(prior_object)){
    density <- .bt_regularized_bridge_density(prior_object, parameter_name)
    coordinates <- .JAGS_prior_coefficient_names(parameter_name, prior_object)
    values <- .bt_JAGS_bridge_compile_parameter_values(prior_object, coordinates)
    return(list(
      log_prior = function(samples) density(.bt_regularized_bridge_row(samples)),
      parameters = function(samples) stats::setNames(list(values(samples)), parameter_name)
    ))
  }else if(is.prior.PET(prior_object) | is.prior.PEESE(prior_object)){
    return(.bt_JAGS_bridge_compile_PP_evaluator(prior_object))
  }else if(is.prior.R2(prior_object)){
    return(.bt_JAGS_bridge_compile_R2_evaluator(prior_object, parameter_name))
  }else if(is.prior.R2_budget(prior_object)){
    return(.bt_JAGS_bridge_compile_R2_budget_evaluator(prior_object))
  }else if(is.prior.factor(prior_object)){
    return(.bt_JAGS_bridge_compile_factor_evaluator(prior_object, parameter_name))
  }else if(is.prior.vector(prior_object)){
    return(.bt_JAGS_bridge_compile_vector_evaluator(prior_object, parameter_name))
  }else if(is.prior.simple(prior_object)){
    return(.bt_JAGS_bridge_compile_simple_evaluator(prior_object, parameter_name))
  }else if(is.prior.improper(prior_object)){
    return(.bt_JAGS_bridge_compile_improper_evaluator(prior_object, parameter_name))
  }

  stop("Unsupported prior object.", call. = FALSE)
}

.bt_JAGS_bridge_compile_ordered_evaluator <- function(prior_object, parameter_name, emitted_allocations = character()){

  force(prior_object)
  force(parameter_name)
  force(emitted_allocations)

  .prior_ordered_bridge_check(prior_object)
  total_names <- .prior_ordered_total_monitor_names(prior_object, parameter_name)
  total_prior <- prior_object$total

  # The coefficient names and the ordered node are compiled once per call.
  parameter_values <- .bt_JAGS_bridge_compile_parameter_values(
    prior_object,
    .JAGS_prior_factor_names(parameter_name, prior_object)
  )

  emitted_now <- character()
  dirichlet_records <- .prior_ordered_dirichlet_records(prior_object)
  dirichlet_records <- dirichlet_records[
    !vapply(dirichlet_records, function(record){
      record$key %in% emitted_allocations
    }, logical(1))
  ]

  for(record in dirichlet_records){
    emitted_now <- c(emitted_now, record$key)
  }

  evaluator <- list(
    log_prior = function(samples){
      marglik <- 0
      if(!is.prior.point(total_prior)){
        if(!all(total_names %in% names(samples))){
          .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored ordered total prior parameters.")
        }
        total_values <- unname(unlist(samples[total_names], use.names = FALSE))
        marglik <- marglik + sum(lpdf(total_prior, total_values))
      }
      for(record in dirichlet_records){
        eta_names <- paste0(.JAGS_prior_dirichlet_eta_name(record$node), "[", seq_len(record$dim), "]")
        eta <- .bt_JAGS_marglik_positive_auxiliary_values(
          samples = samples,
          parameter_names = eta_names,
          missing_message = "'samples' does not contain all monitored ordered Dirichlet allocation parameters."
        )
        if(is.null(eta)){
          return(-Inf)
        }
        marglik <- marglik + sum(stats::dgamma(eta, shape = record$spec$alpha, rate = 1, log = TRUE))
      }
      marglik
    },
    parameters = function(samples){
      parameter <- list()
      parameter[[parameter_name]] <- parameter_values(samples)
      parameter
    }
  )

  list(evaluator = evaluator, allocation_keys = emitted_now)
}

.bt_JAGS_bridge_compile_simple_evaluator <- function(prior_object, parameter_name){

  force(prior_object)
  force(parameter_name)

  distribution <- prior_object[["distribution"]]
  log_prior    <- .bt_JAGS_bridge_compile_simple_log_prior(prior_object, parameter_name)

  if(identical(distribution, "invgamma")){
    return(list(
      log_prior = log_prior,
      parameters = function(samples){
        value <- .bt_JAGS_marglik_invgamma_values(
          samples = samples,
          parameter_names = parameter_name,
          missing_message = "'samples' does not contain all monitored inverse-gamma prior parameters.",
          signal = TRUE
        )
        parameter <- list()
        parameter[[parameter_name]] <- value
        parameter
      }
    ))
  }

  if(identical(distribution, "point")){
    location <- .bt_formula_numeric_point(prior_object)
    if(is.null(location)) .bt_formula_point_stop(parameter_name,
      "missing_point_owner", "this generic prior reader has no expression replay owner")
    return(list(
      log_prior = log_prior,
      parameters = function(samples){
        parameter <- list()
        parameter[[parameter_name]] <- location
        parameter
      }
    ))
  }

  list(
    log_prior = log_prior,
    parameters = function(samples){
      if(!parameter_name %in% names(samples)){
        .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored scalar prior parameters.")
      }
      parameter <- list()
      parameter[[parameter_name]] <- samples[[parameter_name]]
      parameter
    }
  )
}

# An improper prior enters the bridge through its unnormalized log kernel (0
# or -log(sigma)); the marginal likelihood is defined up to the constant the
# improper priors share (see the 'improper_priors' field of the result).
.bt_JAGS_bridge_compile_improper_evaluator <- function(prior_object, parameter_name){

  force(prior_object)
  force(parameter_name)

  list(
    log_prior = function(samples){
      if(!parameter_name %in% names(samples)){
        .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored scalar prior parameters.")
      }
      sum(.bt_improper_lpdf(prior_object, samples[[parameter_name]]))
    },
    parameters = function(samples){
      if(!parameter_name %in% names(samples)){
        .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored scalar prior parameters.")
      }
      parameter <- list()
      parameter[[parameter_name]] <- samples[[parameter_name]]
      parameter
    }
  )
}

.bt_JAGS_bridge_compile_simple_log_prior <- function(prior_object, parameter_names){

  log_density <- .prior_simple_lpdf_evaluator(prior_object)
  force(parameter_names)
  if(identical(prior_object[["distribution"]], "point")){
    return(function(samples) 0)
  }
  if(identical(prior_object[["distribution"]], "invgamma")){
    return(function(samples){

      values <- .bt_JAGS_marglik_invgamma_values(
        samples = samples,
        parameter_names = parameter_names,
        missing_message = "'samples' does not contain all monitored inverse-gamma prior parameters."
      )
      if(is.null(values)){
        return(-Inf)
      }
      sum(log_density(values))
    })
  }
  if(length(parameter_names) == 1L){
    return(function(samples){
      if(!parameter_names %in% names(samples)){
        .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored prior parameters.")
      }
      log_density(samples[[parameter_names]])
    })
  }
  function(samples){

    if(!all(parameter_names %in% names(samples))){
      .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored factor prior parameters.")
    }
    sum(log_density(unlist(samples[parameter_names], use.names = FALSE)))
  }
}

.bt_JAGS_bridge_compile_parameter_values <- function(prior_object, parameter_names){

  force(prior_object)
  force(parameter_names)

  if(is.prior.R2(prior_object)){
    return(.bt_JAGS_marglik_compile_R2_parameter_values(
      prior_object,
      .bt_parameter_coordinates_base(parameter_names[[1L]])
    ))
  }

  if(is.prior.ordered(prior_object)){
    return(.bt_JAGS_marglik_compile_ordered_parameter_values(
      prior = prior_object,
      parameter_names = parameter_names
    ))
  }

  if(is.prior.point(prior_object)){
    location <- .bt_formula_numeric_point(prior_object)
    if(is.null(location)) .bt_formula_point_stop(parameter_names[[1L]],
      "missing_point_owner", "this generic coefficient reader has no expression replay owner")
    return(function(samples) rep(location, length(parameter_names)))
  }

  if(identical(prior_object[["distribution"]], "invgamma")){
    return(function(samples){
      .bt_JAGS_marglik_invgamma_values(
        samples = samples,
        parameter_names = parameter_names,
        missing_message = "'samples' does not contain all monitored formula prior parameters.",
        signal = TRUE
      )
    })
  }

  # The positions of the parameters are looked up once per distinct set of
  # sample names (bridge sampling evaluates draws with the same names).
  sample_names <- parameter_names
  cached_names <- NULL
  positions <- NULL
  function(samples){
    current_names <- names(samples)
    if(is.null(cached_names) || !identical(current_names, cached_names)){
      matched <- match(sample_names, current_names)
      if(anyNA(matched)){
        .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored formula prior parameters.")
      }
      cached_names <<- current_names
      positions <<- matched
    }
    unname(unlist(samples[positions], use.names = FALSE))
  }
}

.bt_JAGS_bridge_compile_vector_evaluator <- function(prior_object, parameter_name){

  force(prior_object)
  force(parameter_name)

  if(identical(prior_object[["distribution"]], "dirichlet")){
    eta_names <- paste0(.JAGS_prior_dirichlet_eta_name(parameter_name), "[", seq_len(prior_object$parameters[["K"]]), "]")
    alpha <- prior_object$parameters[["alpha"]]
    return(list(
      log_prior = function(samples){
        eta <- .bt_JAGS_marglik_positive_auxiliary_values(
          samples = samples,
          parameter_names = eta_names,
          missing_message = "'samples' does not contain all monitored Dirichlet prior parameters."
        )
        if(is.null(eta)){
          return(-Inf)
        }
        sum(stats::dgamma(eta, shape = alpha, rate = 1, log = TRUE))
      },
      parameters = function(samples){
        eta <- .bt_JAGS_marglik_positive_auxiliary_values(
          samples = samples,
          parameter_names = eta_names,
          missing_message = "'samples' does not contain all monitored Dirichlet prior parameters.",
          signal = TRUE
        )
        parameter <- list()
        parameter[[parameter_name]] <- eta / sum(eta)
        parameter
      }
    ))
  }

  if(prior_object$parameters[["K"]] == 1){
    parameter_monitor_names <- parameter_name
  }else{
    parameter_monitor_names <- paste0(parameter_name, "[", seq_len(prior_object$parameters[["K"]]), "]")
  }

  if(identical(prior_object[["distribution"]], "mpoint")){
    location <- prior_object$parameters[["location"]]
    return(list(
      log_prior = function(samples) 0,
      parameters = function(samples){
        parameter <- list()
        parameter[[parameter_name]] <- rep(location, length(parameter_monitor_names))
        parameter
      }
    ))
  }

  list(
    log_prior = function(samples){
      if(!all(parameter_monitor_names %in% names(samples))){
        .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored vector prior parameters.")
      }
      if(length(parameter_monitor_names) == 1L){
        lpdf(prior_object, samples[[parameter_monitor_names]])
      }else{
        lpdf(prior_object, samples[parameter_monitor_names])
      }
    },
    parameters = function(samples){
      if(!all(parameter_monitor_names %in% names(samples))){
        .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored vector prior parameters.")
      }
      parameter <- list()
      parameter[[parameter_name]] <- samples[parameter_monitor_names]
      parameter
    }
  )
}

.bt_JAGS_bridge_compile_factor_evaluator <- function(prior_object, parameter_name){

  force(prior_object)
  force(parameter_name)

  if(is.prior.treatment(prior_object) | is.prior.independent(prior_object)){
    levels <- .get_prior_factor_levels(prior_object)
    if(levels == 1L){
      return(.bt_JAGS_bridge_compile_simple_evaluator(prior_object, parameter_name))
    }

    parameter_names  <- paste0(parameter_name, "[", seq_len(levels), "]")
    log_prior        <- .bt_JAGS_bridge_compile_simple_log_prior(prior_object, parameter_names)
    parameter_values <- .bt_JAGS_bridge_compile_parameter_values(prior_object, parameter_names)
    return(list(
      log_prior = log_prior,
      parameters = function(samples){
        parameter <- list()
        parameter[[parameter_name]] <- parameter_values(samples)
        parameter
      }
    ))
  }

  factor_prior <- prior_object
  factor_prior$parameters[["K"]] <- .get_prior_factor_levels(prior_object)
  .bt_JAGS_bridge_compile_vector_evaluator(factor_prior, parameter_name)
}

.bt_JAGS_bridge_compile_PP_evaluator <- function(prior_object){

  force(prior_object)

  if(is.prior.PET(prior_object)){
    return(.bt_JAGS_bridge_compile_simple_evaluator(prior_object, "PET"))
  }
  .bt_JAGS_bridge_compile_simple_evaluator(prior_object, "PEESE")
}

.bt_JAGS_bridge_compile_weightfunction_evaluator <- function(prior_object){

  force(prior_object)

  # The weights are the registered 'omega' node of the weight function; the
  # log prior is the density of its free coordinates.
  node <- .bt_dnode_omega("omega", prior_object)
  parameters <- function(samples){
    list(omega = .bt_dnode_omega_prior_values(prior_object, samples, node = node))
  }

  J <- .weightfunction_n_bins(prior_object)
  if(prior_object$weights$type == "fixed" ||
     (prior_object$weights$type == "independent" && J == 1L)){
    return(list(
      log_prior = function(samples) 0,
      parameters = parameters
    ))
  }

  if(prior_object$weights$type == "cumulative"){
    if(J == 2L){
      beta_parameters <- .weightfunction_alpha_marginal(
        prior_object$weights$alpha,
        2L
      )
      return(list(
        log_prior = function(samples){
          omega <- .bt_JAGS_marglik_binary_cumulative_weight(samples)
          if(is.null(omega)){
            return(-Inf)
          }
          stats::dbeta(
            omega,
            shape1 = beta_parameters$alpha,
            shape2 = beta_parameters$beta,
            log = TRUE
          )
        },
        parameters = parameters
      ))
    }

    eta_names <- .bt_dnode_omega_free_names(prior_object)
    alpha <- prior_object$weights$alpha
    return(list(
      log_prior = function(samples){
        eta <- .bt_JAGS_marglik_positive_auxiliary_values(
          samples = samples,
          parameter_names = eta_names,
          missing_message = "'samples' does not contain all monitored cumulative weightfunction parameters."
        )
        if(is.null(eta)){
          return(-Inf)
        }
        sum(stats::dgamma(eta, shape = alpha, rate = 1, log = TRUE))
      },
      parameters = parameters
    ))
  }

  free_names <- .bt_dnode_omega_free_names(prior_object)
  weight_prior <- prior_object$weights$prior
  list(
    log_prior = function(samples){
      if(!all(free_names %in% names(samples))){
        .bt_JAGS_marglik_missing_columns("'samples' does not contain all monitored independent weightfunction parameters.")
      }
      sum(mlpdf(weight_prior, samples[free_names]))
    },
    parameters = parameters
  )
}

.bt_JAGS_bridge_compile_phacking_evaluator <- function(prior_object){

  force(prior_object)

  alpha_evaluator <- .bt_JAGS_bridge_compile_simple_evaluator(prior_object$alpha, "alpha")
  # the registered 'phacking' evaluator computes the severity and the null masses
  spec <- .bt_dnode_phacking_spec(list(.selection_branch_info(prior_object)))

  list(
    log_prior = alpha_evaluator$log_prior,
    parameters = function(samples){
      .bt_dnode_phacking_parameters(spec, samples)
    }
  )
}

.bt_JAGS_bridge_compile_bias_evaluator <- function(prior_object){

  force(prior_object)

  selection_backend_spec(prior_object, include_init = FALSE)

  selection_evaluator <- if(!is.null(prior_object$selection)){
    .bt_JAGS_bridge_compile_weightfunction_evaluator(prior_object$selection)
  }else{
    NULL
  }
  phacking_evaluator <- if(!is.null(prior_object$phacking)){
    .bt_JAGS_bridge_compile_phacking_evaluator(prior_object$phacking)
  }else{
    NULL
  }

  list(
    log_prior = function(samples){
      marglik <- 0
      if(!is.null(selection_evaluator)){
        marglik <- marglik + selection_evaluator$log_prior(samples)
      }
      if(!is.null(phacking_evaluator)){
        marglik <- marglik + phacking_evaluator$log_prior(samples)
      }
      marglik
    },
    parameters = function(samples){
      parameter <- list()
      if(!is.null(selection_evaluator)){
        parameter <- c(parameter, selection_evaluator$parameters(samples))
      }
      if(!is.null(phacking_evaluator)){
        parameter <- c(parameter, phacking_evaluator$parameters(samples))
      }
      parameter
    }
  )
}

.bt_JAGS_bridge_compile_formula_prior_evaluator <- function(formula_prior_list,
                                                            emitted_allocations = character()){

  if(length(formula_prior_list) == 0L){
    return(list(
      log_prior = function(samples) 0,
      parameters = function(samples) list(),
      allocation_keys = unique(emitted_allocations)
    ))
  }

  prior_list <- do.call(c, unname(formula_prior_list))
  .bt_JAGS_bridge_compile_prior_list_evaluator(
    prior_list = prior_list,
    emitted_allocations = emitted_allocations
  )
}

.bt_JAGS_bridge_compile_model_prior_evaluators <- function(prior_list,
                                                           formula_prior_list){

  prior_evaluator <- .bt_JAGS_bridge_compile_prior_list_evaluator(prior_list)
  formula_prior_evaluator <- .bt_JAGS_bridge_compile_formula_prior_evaluator(
    formula_prior_list = formula_prior_list,
    emitted_allocations = prior_evaluator$allocation_keys
  )

  list(
    prior = prior_evaluator,
    formula = formula_prior_evaluator
  )
}

.bt_JAGS_bridge_compile_formula_random_prior_evaluator <- function(
    formula_design_list,
    omitted_latent = character()){

  .bt_JAGS_bridge_check_no_allocation_inclusion(formula_design_list)

  evaluators <- list()
  if(length(formula_design_list) > 0L){
    design_names <- names(formula_design_list)
    if(is.null(design_names)){
      design_names <- rep("", length(formula_design_list))
    }
    for(design_i in seq_along(formula_design_list)){
      design <- formula_design_list[[design_i]]
      if(.bt_formula_design_has_any_random_effects(design)){
        .bt_JAGS_bridge_validate_formula_random_compile(
          parameter = .bt_JAGS_bridge_design_parameter_name(
            design,
            fallback = design_names[[design_i]]
          ),
          design = design,
          label = "stored"
        )
        for(random_term in .bt_formula_design_random_effects(design)){
          evaluators[[length(evaluators) + 1L]] <-
            .bt_JAGS_bridge_compile_random_effect_prior_evaluator(
              random_term = random_term,
              omitted_latent = omitted_latent
            )
        }
      }
    }
  }

  list(
    uses_posterior_row = length(evaluators) > 0L,
    log_prior = function(samples){
      marglik <- 0
      for(evaluator in evaluators){
        contribution <- evaluator$log_prior(samples)
        if(is.null(contribution)){
          return(-Inf)
        }
        marglik <- marglik + contribution
      }
      marglik
    }
  )
}

.bt_JAGS_bridge_compile_random_effect_prior_evaluator <- function(
    random_term,
    omitted_latent = character()){

  force(random_term)
  force(omitted_latent)

  n_columns <- random_term$n_columns
  sampled_random_effect <- identical(
    .bt_random_effect_term_compile_mode(random_term),
    "sampled"
  )
  latent_evaluator <- if(isTRUE(sampled_random_effect)){
    .bt_JAGS_bridge_compile_random_effect_latent_log_density(
      random_term = random_term,
      omitted_latent = omitted_latent
    )
  }else{
    NULL
  }
  structure <- .bt_JAGS_bridge_random_term_structure(random_term)
  scalar_rho_support_evaluator <- .bt_JAGS_bridge_compile_random_effect_scalar_rho_support(
    random_term = random_term,
    structure = structure
  )
  lkj_evaluator <- .bt_JAGS_bridge_compile_random_effect_lkj_prior(
    random_term = random_term,
    structure = structure,
    n_columns = n_columns
  )

  list(
    log_prior = function(samples){
      marglik <- 0
      if(isTRUE(sampled_random_effect)){
        marglik <- latent_evaluator(samples)
      }

      scalar_rho_support <- scalar_rho_support_evaluator(samples)
      if(!is.finite(scalar_rho_support)){
        return(scalar_rho_support)
      }
      marglik <- marglik + scalar_rho_support

      if(!is.null(lkj_evaluator)){
        marglik <- marglik + lkj_evaluator(samples)
      }

      marglik
    }
  )
}

.bt_JAGS_bridge_compile_random_effect_latent_log_density <- function(
    random_term,
    omitted_latent = character()){

  z_names <- as.vector(.bt_random_effect_latent_names(
    random_term = random_term,
    n_groups = random_term$n_groups,
    n_columns = random_term$n_columns
  ))
  active_names <- setdiff(z_names, omitted_latent)
  if(length(active_names) == 0L){
    return(function(samples) 0)
  }

  complete <- length(active_names) == length(z_names)
  structure <- .bt_JAGS_bridge_random_term_structure(random_term)
  known_group <- .bt_random_effect_has_known_group_covariance(random_term)
  omission_error <- function(){
    stop(
      "Bridge sampling can omit only a complete correlated random-effect ",
      "latent block or independent fixed-zero latent components.",
      call. = FALSE
    )
  }
  if(!complete && !structure %in% c("diag", "id")){
    omission_error()
  }
  group_covariance <- if(known_group){
    .bt_random_effect_known_group_covariance(
      random_term,
      context = "Bridge sampling"
    )
  }else{
    NULL
  }
  n_groups <- random_term$n_groups
  n_columns <- random_term$n_columns

  # With a known group covariance, every latent column of an independent
  # (diag/id) block is a separate MVN(0, K) vector. A fixed-zero column can be
  # omitted exactly only as a whole; the remaining columns keep their joint
  # group density.
  group_column_names <- NULL
  if(!is.null(group_covariance)){
    group_column_names <- matrix(z_names, nrow = n_groups, ncol = n_columns)
    column_active <- colSums(matrix(
      group_column_names %in% active_names,
      nrow = n_groups,
      ncol = n_columns
    ))
    if(any(column_active > 0L & column_active < n_groups)){
      omission_error()
    }
    group_column_names <- group_column_names[
      ,
      column_active == n_groups,
      drop = FALSE
    ]
  }

  function(samples){
    if(!all(active_names %in% names(samples))){
      stop(
        "Bridge samples are missing standardized latent random effects for block '",
        random_term$block_name,
        "'.",
        call. = FALSE
      )
    }
    z_values <- samples[active_names]
    if(any(is.na(z_values))){
      return(-Inf)
    }
    if(!is.null(group_covariance)){
      out <- 0
      for(column in seq_len(ncol(group_column_names))){
        out <- out + .bt_mvn_zero_log_density(
          z = as.numeric(samples[group_column_names[, column]]),
          precision = group_covariance$precision,
          log_det = group_covariance$log_det
        )
      }
      return(out)
    }

    out <- sum(stats::dnorm(z_values, mean = 0, sd = 1, log = TRUE))
    if(is.na(out)) -Inf else out
  }
}

.bt_JAGS_bridge_compile_random_effect_scalar_rho_support <- function(random_term,
                                                                    structure){

  force(random_term)
  force(structure)

  if(!structure %in% c("cs", "hcs", "ar1", "car", "har") ||
     random_term$n_columns <= 1L){
    return(function(samples) 0)
  }

  support_spec <- .bt_JAGS_random_effect_scalar_rho_support_spec(
    random_term,
    structure = structure,
    context = "Bridge sampling random-effect metadata"
  )
  rho_evaluator <- .bt_random_effect_compile_rho_draw_evaluator(
    random_term = random_term,
    missing = "error",
    out_of_support = "null",
    context = "Bridge sampling random-effect metadata"
  )
  force(rho_evaluator)

  function(samples){
    rho <- rho_evaluator(
      .bt_JAGS_marglik_random_effect_posterior_row(samples)
    )
    if(is.null(rho) || any(is.na(rho) | !is.finite(rho))){
      return(-Inf)
    }
    if(any(.bt_random_effect_rho_outside_support(
      rho,
      bounds = support_spec$bounds,
      structure = structure
    ))){
      return(-Inf)
    }

    0
  }
}

.bt_JAGS_bridge_compile_random_effect_lkj_prior <- function(random_term,
                                                            structure,
                                                            n_columns){

  force(random_term)
  force(structure)
  force(n_columns)

  if(!identical(structure, "us") || n_columns <= 1L){
    return(NULL)
  }

  block_name <- random_term$block_name
  u_names <- .bt_random_effect_lkj_primitive_names(
    random_term,
    n_columns,
    context = "Bridge sampling random-effect metadata"
  )
  layout <- .bt_random_effect_lkj_layout(
    random_term,
    n_columns,
    context = "Bridge sampling random-effect metadata"
  )
  correlation <- .bt_random_effect_correlation_metadata(
    random_term,
    structure = "us",
    context = "Bridge sampling random-effect metadata"
  )
  eta <- correlation$eta
  if(!is.numeric(eta) || length(eta) != 1L || is.na(eta)){
    stop(
      "Bridge sampling random-effect metadata",
      .bt_random_effect_metadata_block_detail(random_term),
      " is missing canonical 'random_term$correlation$eta'.",
      call. = FALSE
    )
  }

  function(samples){
    if(!all(u_names %in% names(samples))){
      stop(
        "Bridge samples are missing LKJ primitive coordinates for block '",
        block_name,
        "'.",
        call. = FALSE
      )
    }
    u_values <- unname(samples[u_names])
    if(any(is.na(u_values) | u_values <= 0 | u_values >= 1)){
      return(-Inf)
    }

    .bt_lkj_layout_log_prior(
      u_values,
      layout = layout,
      eta = eta
    )
  }
}
