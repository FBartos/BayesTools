#' @title Assess convergence of a BayesTools JAGS fit
#'
#' @description Checks whether a fit from [JAGS_fit()] satisfies its convergence
#' criteria.
#' Derived-draw views are refused with
#' \code{BayesTools_draws_view_inference_unavailable} (also
#' \code{BayesTools_draws_view_unavailable}); assess \code{fit$original_fit}.
#' @param fit a 'BayesTools_fit' object created by [JAGS_fit()] with this
#' version of BayesTools. Fits without its parameter map and fit contract
#' (such as fits created by BayesTools 0.3.0) must be refitted: they stop with
#' an error of class `BayesTools_refit_required` (see
#' [JAGS_validate_fit_contract()]).
#' @param prior_list optional named list of prior distributions (names
#' correspond to the parameter names). When supplied, it must be the prior list
#' stored with \code{fit} (\code{attr(fit, "prior_list")}); another list is an
#' error. The classification of the fitted parameters always comes from the
#' convergence roles of the fit's coordinates (see Details), not from this
#' argument.
#' @param max_Rhat maximum R-hat error for the autofit function.
#'   Defaults to \code{1.05}. R-hat is the larger of the point estimate and
#'   the upper confidence limit of the potential scale reduction factor
#'   (\code{coda::gelman.diag()}), whereas the summary tables show the point
#'   estimate; the \code{Rhat} column of the \code{diagnostics} attribute
#'   holds the same value. With one chain, this criterion is skipped with
#'   a warning; the remaining enabled criteria are still assessed.
#' @param min_ESS minimum effective sample size. Defaults to \code{500}.
#' @param max_error maximum MCMC error. Defaults to \code{0.01}.
#' @param max_SD_error maximum MCMC error as the proportion of standard
#'   deviation of the parameters. Defaults to \code{0.05}.
#' @param add_parameters vector of parameter names that are excluded
#' from the default selection. Parameters named in \code{monitor} are
#' checked even when they are listed here. Automatic fitting in
#' \code{JAGS_fit()} and \code{JAGS_extend()} excludes nothing through this
#' argument; it uses the default selection described in Details.
#' @param fail_fast whether the function should stop after the first failed convergence check.
#' @param check_indicators whether model indicator variables should be included
#' in convergence checks. Binary indicators are checked as Bernoulli
#' occupancies and categorical indicators are checked separately for every
#' observed state. When \code{monitor} is supplied, eligible indicators are
#' added to that selection. Defaults to \code{FALSE}.
#' @param monitor optional character vector selecting parameters for convergence
#' checks. A base name selects all of its indexed elements. A name that is not
#' available stops with an error of class \code{BayesTools_parameter_not_found}.
#' During automatic fitting, base names are checked against the monitored nodes
#' before sampling, whereas an indexed request such as \code{"mu[2]"} is
#' resolved against the fitted columns after the first run and fails then when
#' the element does not exist. Requests are
#' resolved against the monitored parameters that the summary tables show,
#' including derived and auxiliary ones that the default selection leaves out.
#' Private implementation nodes that the summary tables hide cannot be
#' requested.
#' \code{NULL} selects the default parameters; \code{character()} requests no
#' parameters.
#' @param allow_not_assessable whether requested sampled parameters with
#' undefined diagnostics may be ignored. Defaults to \code{FALSE}. A sampled
#' column that does not change in the pooled draws of its chains, including a
#' constant model indicator, is not evidence of convergence and is not
#' assessable, as is a diagnostic whose computation failed; draws that later
#' visit another value make it assessable. A diagnostic computed on
#' draws that vary is a value, not an undefined result, and is assessed even
#' when it is infinite or zero: chains that are each constant but at different
#' values give an R-hat of \code{Inf} and an ESS of 0, which fail
#' \code{max_Rhat} and \code{min_ESS} whatever this argument is. Their MCMC
#' error (the standard error SD / sqrt(ESS) of an ESS of 0) is \code{Inf}, so
#' \code{max_error} and \code{max_SD_error} fail as well. Chains that visit
#' the same values equally often (such as equal occupancies of an indicator
#' state) have equal means and variances and give an R-hat of 1. Automatic
#' fitting in
#' [JAGS_fit()] and [JAGS_extend()] judges assessability from the draws at
#' each check and does not extend a fit for diagnostics that are not
#' assessable then: it stops once every diagnostic that can be assessed
#' satisfies the criteria.
#'
#' @details \code{JAGS_fit()} assigns every fitted coordinate one convergence
#' role, stored in the \code{convergence_role} column of
#' [parameter_coordinates()] and derived from the declared model, never from
#' the draws:
#' \describe{
#'   \item{\code{"sampled"}}{stochastic parameters, including the user's
#'   \code{add_parameters} that depend on a stochastic node; checked by
#'   default.}
#'   \item{\code{"indicator"}}{declared model indicators of mixture,
#'   spike-and-slab, and variance-allocation priors; checked with
#'   \code{check_indicators = TRUE}.}
#'   \item{\code{"structural"}}{declared constants: point priors, one-state
#'   indicators, reference and fixed publication-weight bins, a p-hacking kind
#'   shared by every mixture branch, the point total of an ordered prior and
#'   the coefficients it fixes, unit correlation diagonals and Cholesky
#'   constants, monitored fully observed data, and monitored deterministic
#'   nodes (\code{<-} or \code{=}) whose ancestors in the model syntax are all
#'   data or constants. They are reported as \code{"structural_constant"}.}
#'   \item{\code{"derived"}}{deterministic functions of sampled nodes that
#'   BayesTools generates for formulas (such as random-effect correlation
#'   matrices, their Cholesky factors, and derived latent effects or SDs) and
#'   point priors whose location is an expression; checked only when named in
#'   \code{monitor}.}
#'   \item{\code{"auxiliary"}}{inclusion probabilities, the latent slab draw
#'   \code{<parameter>_variable} of a spike-and-slab prior whose gate can be
#'   closed when the model uses the draw only through the gate, and the
#'   backend anchor of models without monitored parameters, checked only when
#'   named in \code{monitor}, and private implementation nodes that the
#'   summary tables hide (such as Dirichlet gamma draws and the slab draw of
#'   an R-squared budget), which are never checked and cannot be named in
#'   \code{monitor}. A slab draw whose inclusion is fixed at 1, or that the
#'   model also uses outside the gate, keeps the role of its slab prior; a
#'   constant slab is structural.}
#' }
#' Mirrored two-sided publication-weight bins are hidden in the same way.
#' The default selection (\code{monitor = NULL}) consists of the sampled and
#' structural parameters, and of the indicators when \code{check_indicators}
#' is set. It leaves out the node \code{<total>_full} that holds the
#' full-model R-squared \code{<name>{full}} of an R-squared budget under
#' \code{gate_action = "remove"}: while a term is closed, \code{<name>{full}}
#' is identified only through the realized total \code{<name>{total}}, which
#' the default checks. A \code{monitor} that names the node (such as
#' \code{"mu_R2_full"}) checks it. Automatic fitting in \code{JAGS_fit()} and
#' \code{JAGS_extend()} uses the same selection.
#'
#' @examples \dontrun{
#' # simulate data
#' set.seed(1)
#' data <- list(
#'   x = rnorm(10),
#'   N = 10
#' )
#' data$x
#'
#' # define priors
#' priors_list <- list(mu = prior("normal", list(0, 1)))
#'
#' # define likelihood for the data
#' model_syntax <-
#'   "model{
#'     for(i in 1:N){
#'       x[i] ~ dnorm(mu, 1)
#'     }
#'   }"
#'
#' # fit the models
#' fit <- JAGS_fit(model_syntax, data, priors_list)
#' JAGS_check_convergence(fit)
#' }
#' @return \code{JAGS_check_convergence} returns a boolean indicating whether
#' all requested, assessable parameters satisfy the enabled criteria. An
#' explicitly empty \code{monitor} returns \code{logical(0)} rather than
#' claiming convergence. When no parameters remain available (empty sample
#' columns and no structural parameters) or the selection is empty, the
#' function returns \code{TRUE}: there is nothing assessable, which is
#' treated as vacuously satisfied. The \code{diagnostics} attribute contains
#' one row per available parameter and classifies it as
#' \code{"assessable"}, \code{"structural_constant"}, \code{"not_assessable"},
#' \code{"not_requested"}, or \code{"not_checked"} when \code{fail_fast = TRUE}
#' stops before reaching that parameter. Its \code{Rhat} column is the larger
#' of the point estimate and the upper confidence limit of the potential scale
#' reduction factor (see \code{max_Rhat}). The \code{errors} attribute carries
#' the failed checks: one message per failed criterion, with the most extreme
#' value, as in \code{BayesTools} 0.3.0 (for example \code{"R-hat 1.234 is
#' larger than the set target (1.05)."}), followed by the sentence
#' \code{"Failing parameters: 'mu', 'tau'."} that names the failing parameters
#' (the first five and the number of the others), and one message for every
#' parameter whose enabled diagnostics are not assessable.
#'
#' @seealso [JAGS_fit()] [parameter_coordinates()]
#' @export
JAGS_check_convergence <- function(
    fit,
    prior_list = NULL,
    max_Rhat = 1.05,
    min_ESS = 500,
    max_error = 0.01,
    max_SD_error = 0.05,
    add_parameters = NULL,
    fail_fast = FALSE,
    check_indicators = FALSE,
    monitor = NULL,
    allow_not_assessable = FALSE){

  if(inherits(fit, "BayesTools_draws_view")){
    stop(.bt_draws_view_condition(
      "BayesTools_draws_view_inference_unavailable",
      "Model convergence is unavailable for a derived-draw view. Use 'JAGS_check_convergence()' on 'fit$original_fit'.",
      operation = "convergence"
    ))
  }
  # check input
  coordinates <- .bt_require_fit_contract(fit)
  check_list(prior_list, "prior_list", allow_NULL = TRUE)
  if(!is.null(prior_list) && any(!vapply(prior_list, is.prior, logical(1))))
    stop("'prior_list' must be a list of priors.", call. = FALSE)
  check_real(max_Rhat,     "max_Rhat",     lower = 1, allow_NULL = TRUE)
  check_real(min_ESS,      "min_ESS",      lower = 0, allow_NULL = TRUE)
  check_real(max_error,    "max_error",    lower = 0, allow_NULL = TRUE)
  check_real(max_SD_error, "max_SD_error", lower = 0, upper = 1, allow_NULL = TRUE)
  check_char(add_parameters, "add_parameters", check_length = 0, allow_NULL = TRUE,
             allow_NA = FALSE)
  check_bool(fail_fast, "fail_fast", allow_NA = FALSE)
  check_bool(check_indicators, "check_indicators", allow_NA = FALSE)
  check_char(monitor, "monitor", check_length = 0, allow_NULL = TRUE,
             allow_NA = FALSE)
  check_bool(allow_not_assessable, "allow_not_assessable", allow_NA = FALSE)
  if(!is.null(prior_list) &&
     !.bt_convergence_prior_list_matches(prior_list, attr(fit, "prior_list", exact = TRUE))){
    stop(
      "'prior_list' differs from the prior list stored with 'fit'. ",
      "The convergence classification comes from the fit's coordinate roles; ",
      "omit 'prior_list' or supply 'attr(fit, \"prior_list\")'.",
      call. = FALSE
    )
  }

  .bt_check_convergence(
    fit = fit,
    coordinates = coordinates,
    max_Rhat = max_Rhat,
    min_ESS = min_ESS,
    max_error = max_error,
    max_SD_error = max_SD_error,
    add_parameters = add_parameters,
    fail_fast = fail_fast,
    check_indicators = check_indicators,
    monitor = monitor,
    allow_not_assessable = allow_not_assessable
  )
}

# A supplied 'prior_list' must be the fit's own: the stored list itself, or
# the list JAGS_fit() stored after completing its factor metadata. The
# 'init_range' attributes, which only set initial values, are not compared.
.bt_convergence_prior_list_matches <- function(prior_list, fitted_prior_list){

  if(length(prior_list) == 0L || length(fitted_prior_list) == 0L){
    return(length(prior_list) == 0L && length(fitted_prior_list) == 0L)
  }
  prior_list        <- .bt_without_init_range(prior_list)
  fitted_prior_list <- .bt_without_init_range(fitted_prior_list)
  identical(prior_list, fitted_prior_list) ||
    identical(.complete_factor_metadata_prior_list(prior_list), fitted_prior_list)
}

# Convergence check of a fit against its coordinate table. Automatic fitting
# calls it with the coordinates it builds after the first sampling run, so
# that fitting, extension, and the public check share one selection.
.bt_check_convergence <- function(
    fit,
    coordinates,
    max_Rhat,
    min_ESS,
    max_error,
    max_SD_error,
    add_parameters = NULL,
    fail_fast = FALSE,
    check_indicators = FALSE,
    monitor = NULL,
    allow_not_assessable = FALSE){

  prepared <- .bt_convergence_prepare(
    fit = fit,
    coordinates = coordinates,
    add_parameters = add_parameters,
    monitor = monitor
  )
  mcmc_samples_list <- prepared$mcmc_samples_list
  targets           <- prepared$targets
  metadata          <- targets$metadata

  explicitly_empty <- !is.null(monitor) && length(monitor) == 0L
  if(explicitly_empty){
    diagnostics <- .bt_convergence_diagnostics(character())
    diagnostics[["assessable"]] <- NULL
    return(.bt_convergence_result(logical(), diagnostics, NULL))
  }

  selected_parameters <- .bt_convergence_select(metadata, monitor, check_indicators)

  if(nrow(metadata) == 0L){
    diagnostics <- .bt_convergence_diagnostics(character())
    diagnostics[["assessable"]] <- NULL
    return(.bt_convergence_result(TRUE, diagnostics, NULL))
  }

  diagnostics <- .bt_convergence_diagnostics(metadata$parameter)
  selected_rows <- match(selected_parameters, diagnostics[["parameter"]])
  diagnostics[["state"]][selected_rows] <- "assessable"
  structural_rows <- metadata$role == "structural" &
    diagnostics[["parameter"]] %in% selected_parameters
  diagnostics[["state"]][structural_rows] <- "structural_constant"

  sample_rows <- selected_rows[
    diagnostics[["state"]][selected_rows] == "assessable"
  ]
  if(length(sample_rows) > 0L){
    diagnostics[["state"]][sample_rows] <- "not_checked"
    if(length(mcmc_samples_list) == 1L && !is.null(max_Rhat)){
      warning("Only one chain was run. R-hat cannot be computed.", call. = FALSE, immediate. = TRUE)
      max_Rhat <- NULL
    }
    chain_lengths <- vapply(mcmc_samples_list, nrow, integer(1))
    chain_id <- rep.int(seq_along(chain_lengths), chain_lengths)
    for(row in sample_rows){
      diagnostics[["state"]][[row]] <- "assessable"
      parameter_diagnostics <- .bt_convergence_parameter_diagnostics(
        targets$samples[[row]],
        chain_id = chain_id,
        n_chains = length(mcmc_samples_list),
        assess_Rhat = !is.null(max_Rhat),
        assess_ESS = !is.null(min_ESS),
        assess_error = !is.null(max_error),
        assess_SD_error = !is.null(max_SD_error)
      )
      diagnostics[row, names(parameter_diagnostics)] <-
        parameter_diagnostics
      if(!isTRUE(parameter_diagnostics[["assessable"]])){
        diagnostics[["state"]][[row]] <- "not_assessable"
      }
      if(fail_fast && length(.bt_convergence_failures(
        diagnostics = diagnostics[row, , drop = FALSE],
        max_Rhat = max_Rhat, min_ESS = min_ESS,
        max_error = max_error, max_SD_error = max_SD_error,
        allow_not_assessable = allow_not_assessable
      )) > 0L){
        break
      }
    }
  }

  diagnostics[["assessable"]] <- NULL
  fails <- .bt_convergence_failures(
    diagnostics = diagnostics,
    max_Rhat = max_Rhat,
    min_ESS = min_ESS,
    max_error = max_error,
    max_SD_error = max_SD_error,
    allow_not_assessable = allow_not_assessable
  )
  if(fail_fast && length(fails) > 1L){
    fails <- fails[[1L]]
  }

  .bt_convergence_result(length(fails) == 0L, diagnostics, fails)
}

# One convergence target per displayed parameter: the visible posterior
# columns (labelled as in the summary tables) with the convergence role of
# their coordinate, followed by the structural coordinates without draws.
# Indicators are checked as state occupancies. 'R2_full' marks the
# full-model R-squared of an R-squared budget (see .bt_convergence_select()).
.bt_convergence_prepare <- function(fit, coordinates, add_parameters, monitor){

  mcmc_samples_list <- .extract_posterior_samples(fit, as_list = TRUE)
  mcmc_samples      <- do.call(rbind, mcmc_samples_list)
  columns <- colnames(mcmc_samples)
  if(is.null(columns)){
    columns <- character()
  }

  prior_list <- attr(fit, "prior_list", exact = TRUE)
  visible <- .bt_convergence_visible_columns(
    columns = columns,
    prior_list = prior_list,
    remove_parameters = .bt_convergence_excluded_add_parameters(
      add_parameters,
      monitor
    )
  )
  roles <- coordinates$convergence_role[
    match(visible$column, coordinates$coordinate_name)
  ]
  roles[is.na(roles)] <- "sampled"
  unmonitored <- coordinates$coordinate_name[
    coordinates$convergence_role == "structural" &
      !coordinates$coordinate_name %in% columns
  ]
  R2_full_nodes <- .bt_convergence_R2_full_nodes(prior_list)

  samples  <- list()
  metadata <- list()
  add_target <- function(parameter, source, values, role, R2_full = FALSE){
    samples[[length(samples) + 1L]] <<- values
    metadata[[length(metadata) + 1L]] <<- data.frame(
      parameter = parameter,
      source = source,
      role = role,
      R2_full = R2_full,
      stringsAsFactors = FALSE
    )
  }

  for(i in seq_len(nrow(visible))){
    label  <- visible$label[[i]]
    values <- mcmc_samples[, visible$column[[i]]]
    if(!identical(roles[[i]], "indicator")){
      add_target(label, label, values, roles[[i]],
                 R2_full = visible$column[[i]] %in% R2_full_nodes)
      next
    }

    if(any(!is.finite(values)) || any(values != round(values))){
      stop(
        "Model indicator '", label,
        "' must contain finite integer states.",
        call. = FALSE
      )
    }
    observed <- sort(unique(values))
    if(length(observed) <= 1L){
      add_target(label, label, values, "indicator")
    }else if(length(observed) == 2L){
      add_target(label, label, as.numeric(values == observed[[2L]]), "indicator")
    }else{
      for(state in observed){
        state_label <- format(
          state,
          digits = 17,
          scientific = FALSE,
          trim = TRUE
        )
        add_target(
          paste0(label, " (state ", state_label, ")"),
          label,
          as.numeric(values == state),
          "indicator"
        )
      }
    }
  }
  for(parameter in setdiff(unmonitored, visible$label)){
    add_target(parameter, parameter, NULL, "structural")
  }

  if(length(metadata) == 0L){
    metadata <- data.frame(
      parameter = character(),
      source = character(),
      role = character(),
      R2_full = logical(),
      stringsAsFactors = FALSE
    )
  }else{
    metadata <- do.call(rbind, metadata)
    rownames(metadata) <- NULL
  }

  list(
    mcmc_samples_list = mcmc_samples_list,
    targets = list(samples = samples, metadata = metadata)
  )
}

# The full-model R-squared nodes <total>_full that the R-squared budget cores
# of a prior list declare (under gate_action = "remove"; the catalog quantity
# <name>{full}). A budget without a core has no such node.
.bt_convergence_R2_full_nodes <- function(prior_list){

  cores <- Filter(is.prior.R2_budget, prior_list)
  unlist(lapply(cores, function(core) .bt_R2_core_nodes(core)$full), use.names = FALSE)
}

# The parameters that a convergence check assesses: the sampled and structural
# ones and, with 'check_indicators', the indicators; or those that 'monitor'
# requests, with the indicators added under 'check_indicators'. The default
# leaves out the full-model R-squared of a budget ({full}): while a term is
# closed it is identified only through the realized total, which the default
# checks, and it mixes slowly by construction. The readiness check between
# burn-in and sampling uses the same selection.
.bt_convergence_select <- function(metadata, monitor, check_indicators){

  if(is.null(monitor)){
    return(metadata$parameter[
      (metadata$role %in% c("sampled", "structural") & !metadata$R2_full) |
        (check_indicators & metadata$role == "indicator")
    ])
  }
  selected_parameters <- .bt_convergence_resolve_monitor(
    monitor,
    metadata$parameter,
    metadata$source
  )
  if(check_indicators){
    selected_parameters <- unique(c(
      selected_parameters,
      metadata$parameter[metadata$role == "indicator"]
    ))
  }
  selected_parameters
}

.bt_convergence_monitor_base <- function(parameters){

  sub("\\[.*$", "", sub(" \\(state [^)]*\\)$", "", parameters))
}

.bt_convergence_excluded_add_parameters <- function(add_parameters, monitor){

  if(length(add_parameters) == 0L || length(monitor) == 0L){
    return(add_parameters)
  }

  requested <- .bt_convergence_monitor_base(monitor)
  add_parameters[!.bt_convergence_monitor_base(add_parameters) %in% requested]
}

# Resolve an explicit convergence monitor against the fitted columns before
# further sampling, so that an unknown request fails without discarding work.
.bt_convergence_validate_monitor <- function(fit, coordinates, monitor){

  if(length(monitor) == 0L){
    return(invisible(TRUE))
  }

  metadata <- .bt_convergence_prepare(
    fit = fit,
    coordinates = coordinates,
    add_parameters = NULL,
    monitor = monitor
  )$targets$metadata
  .bt_convergence_resolve_monitor(
    monitor,
    metadata$parameter,
    metadata$source
  )

  invisible(TRUE)
}

# Before the first sampling run only the monitored node names are known.
# Validate the requested base names against them; indexed elements are
# resolved against the fitted columns by JAGS_check_convergence().
.bt_convergence_validate_monitor_names <- function(monitor, monitored_names){

  if(length(monitor) == 0L){
    return(invisible(TRUE))
  }

  monitored_names <- monitored_names[!is.na(monitored_names) & nzchar(monitored_names)]
  available <- unique(.bt_convergence_monitor_base(monitored_names))
  for(parameter in unique(monitor)){
    if(!.bt_convergence_monitor_base(parameter) %in% available){
      .bt_parameter_catalog_stop(
        class = "BayesTools_parameter_not_found",
        message = paste0(
          "The requested convergence monitor '", parameter,
          "' is not monitored by the model."
        ),
        alias = parameter,
        available = sort(available)
      )
    }
  }

  invisible(TRUE)
}

.bt_convergence_resolve_monitor <- function(monitor, available_parameters,
                                            available_sources = available_parameters){

  selected <- character()
  for(parameter in unique(monitor)){
    if(grepl("\\[", parameter, fixed = FALSE)){
      matches <- available_sources == parameter |
        available_parameters == parameter
    }else{
      matches <- sub("\\[.*$", "", available_sources) == parameter |
        available_parameters == parameter
    }
    if(!any(matches)){
      .bt_parameter_catalog_stop(
        class = "BayesTools_parameter_not_found",
        message = paste0(
          "The requested convergence monitor '", parameter,
          "' is not available in the fitted model."
        ),
        alias = parameter,
        available = sort(unique(available_parameters))
      )
    }
    selected <- c(selected, available_parameters[matches])
  }
  unique(selected)
}

.bt_convergence_diagnostics <- function(parameters){

  diagnostics <- data.frame(
    parameter = parameters,
    state = rep.int("not_requested", length(parameters)),
    Rhat = rep.int(NA_real_, length(parameters)),
    ESS = rep.int(NA_real_, length(parameters)),
    MCMC_error = rep.int(NA_real_, length(parameters)),
    MCMC_SD_error = rep.int(NA_real_, length(parameters)),
    assessable = rep.int(NA, length(parameters)),
    stringsAsFactors = FALSE
  )
  class(diagnostics) <- c(
    "BayesTools_convergence_diagnostics",
    "data.frame"
  )
  diagnostics
}

.bt_convergence_result <- function(converged, diagnostics, errors){

  if(length(errors) == 0L){
    errors <- NULL
  }
  attr(converged, "diagnostics") <- diagnostics
  attr(converged, "errors") <- errors
  converged
}

# Whether the chains visit the same values equally often, as the occupancies
# of an indicator state can: such chains have equal means and equal variances,
# for which coda::gelman.diag() divides zero by zero; their R-hat is 1 (the
# value of the statistic without its degrees-of-freedom correction is below
# 1). The visits are counted, because the means of such chains differ in the
# last bit where mean() depends on the order of the values (Apple silicon),
# and coda then returns a number below 1. Like R-hat itself, the rule does
# not look at the order of the draws. Chains that do not repeat a value
# (continuous parameters, also copies of one chain) are not such chains and
# stay with coda.
.bt_equal_state_occupancy <- function(chains){

  chains <- lapply(chains, as.numeric)
  # the same values in every chain have the same range in every chain: a
  # cheap test that settles continuous parameters
  ranges <- vapply(chains, range, numeric(2))
  if(!all(is.finite(ranges)) || any(ranges[1L, ] != ranges[1L, 1L]) ||
     any(ranges[2L, ] != ranges[2L, 1L]) || ranges[1L, 1L] == ranges[2L, 1L]){
    return(FALSE)
  }
  values <- unique(chains[[1L]])
  if(length(values) == length(chains[[1L]])){
    return(FALSE)
  }
  shares <- tabulate(match(chains[[1L]], values), length(values)) / length(chains[[1L]])
  for(chain in chains[-1L]){
    visited <- match(chain, values)
    if(anyNA(visited) || !identical(tabulate(visited, length(values)) / length(chain), shares)){
      return(FALSE)
    }
  }
  TRUE
}

.bt_convergence_parameter_diagnostics <- function(
    samples,
    chain_id,
    n_chains,
    assess_Rhat,
    assess_ESS,
    assess_error,
    assess_SD_error){

  output <- list(
    Rhat = NA_real_,
    ESS = NA_real_,
    MCMC_error = NA_real_,
    MCMC_SD_error = NA_real_,
    assessable = TRUE
  )
  enabled <- c(
    Rhat = assess_Rhat && n_chains >= 2L,
    ESS = assess_ESS,
    MCMC_error = assess_error,
    MCMC_SD_error = assess_SD_error
  )
  if(!any(enabled)){
    return(output)
  }
  if(any(!is.finite(samples)) || length(unique(samples)) < 2L){
    output[["assessable"]] <- FALSE
    return(output)
  }

  chains <- lapply(seq_len(n_chains), function(chain){
    values <- samples[chain_id == chain]
    coda::as.mcmc(matrix(
      values,
      ncol = 1L,
      dimnames = list(NULL, "parameter")
    ))
  })
  mcmc_samples <- coda::as.mcmc.list(chains)

  if(assess_Rhat && n_chains >= 2L && .bt_equal_state_occupancy(chains)){
    output[["Rhat"]] <- 1
  }else if(assess_Rhat && n_chains >= 2L){
    output[["Rhat"]] <- tryCatch(
      {
        psrf <- suppressWarnings(coda::gelman.diag(
          mcmc_samples,
          multivariate = FALSE,
          autoburnin = FALSE
        )[["psrf"]])
        # Chains that are each constant at different values give a point
        # estimate of Inf with an NaN upper bound: the value is Inf.
        estimates <- psrf[1L, ]
        estimates <- estimates[!is.na(estimates)]
        if(length(estimates) == 0L) NA_real_ else max(estimates)
      },
      error = function(e) NA_real_
    )
  }
  if(assess_ESS){
    output[["ESS"]] <- tryCatch(
      suppressWarnings(as.numeric(coda::effectiveSize(mcmc_samples)[[1L]])),
      error = function(e) NA_real_
    )
  }
  if(assess_error || assess_SD_error){
    statistics <- tryCatch(
      suppressWarnings(summary(mcmc_samples, quantiles = NULL)[["statistics"]]),
      error = function(e) NULL
    )
    if(!is.null(statistics)){
      if(is.null(dim(statistics))){
        statistics <- t(statistics)
      }
      time_series_se <- statistics[1L, "Time-series SE"]
      standard_deviation <- statistics[1L, "SD"]
      # The pooled draws vary here. A time-series SE of exactly 0 then belongs to
      # chains that are each constant (at different values), for which the ESS
      # is 0 and the standard error SD / sqrt(ESS) is infinite, not 0: the
      # error criteria fail as values, as R-hat Inf and ESS 0 do.
      if(isTRUE(time_series_se == 0)){
        time_series_se <- Inf
      }
      if(assess_error){
        output[["MCMC_error"]] <- time_series_se
      }
      if(assess_SD_error){
        output[["MCMC_SD_error"]] <- time_series_se / standard_deviation
      }
    }
  }

  # Draws that vary are always assessed: a diagnostic that is infinite or zero
  # is a value that fails its criterion, not an undefined result. Only a
  # diagnostic whose computation failed (NA or NaN) is not assessable.
  enabled_names <- names(enabled)[enabled]
  output[["assessable"]] <- !any(is.na(unlist(output[enabled_names])))
  if(!output[["assessable"]]){
    for(name in enabled_names){
      if(is.na(output[[name]])){
        output[[name]] <- NA_real_
      }
    }
  }
  output
}

# One message per quantity of 'diagnostics' that is not assessable, naming
# the diagnostics of the enabled criteria (NULL when not set) that could not
# be computed.
.bt_convergence_not_assessable <- function(diagnostics, max_Rhat, min_ESS,
                                           max_error, max_SD_error){

  enabled <- c(
    Rhat = !is.null(max_Rhat),
    ESS = !is.null(min_ESS),
    MCMC_error = !is.null(max_error),
    MCMC_SD_error = !is.null(max_SD_error)
  )
  labels <- c(
    Rhat = "R-hat",
    ESS = "ESS",
    MCMC_error = "MCMC error",
    MCMC_SD_error = "MCMC SD error"
  )
  messages <- character()
  for(row in which(diagnostics[["state"]] == "not_assessable")){
    unavailable <- names(enabled)[
      enabled & is.na(unlist(diagnostics[row, names(enabled)]))
    ]
    messages <- c(
      messages,
      paste0(
        paste(labels[unavailable], collapse = ", "),
        if(length(unavailable) == 1L) " diagnostic is" else " diagnostics are",
        " not assessable for '",
        diagnostics[["parameter"]][[row]],
        "'."
      )
    )
  }
  messages
}

.bt_convergence_failures <- function(
    diagnostics,
    max_Rhat,
    min_ESS,
    max_error,
    max_SD_error,
    allow_not_assessable){

  fails <- character()
  if(!allow_not_assessable){
    fails <- .bt_convergence_not_assessable(diagnostics, max_Rhat, min_ESS,
      max_error, max_SD_error)
  }
  # A diagnostic that was computed is a value that fails its criterion or not,
  # also in a row where another diagnostic could not be computed: only the
  # diagnostics that failed to compute are not assessable. One message per
  # criterion states the most extreme failing value, as in 0.3.0, and names
  # the failing parameters.
  assessable <- diagnostics[["state"]] %in% c("assessable", "not_assessable")
  checks <- list(
    list(
      column = "Rhat",
      threshold = max_Rhat,
      fails = function(x, target) x > target,
      message = function(x, target){
        paste0("R-hat ", round(max(x), 3), " is larger than the set target (", target, ").")
      }
    ),
    list(
      column = "ESS",
      threshold = min_ESS,
      fails = function(x, target) x < target,
      message = function(x, target){
        paste0("ESS ", round(min(x)), " is lower than the set target (", target, ").")
      }
    ),
    list(
      column = "MCMC_error",
      threshold = max_error,
      fails = function(x, target) x > target,
      message = function(x, target){
        paste0("MCMC error ", round(max(x), 5), " is larger than the set target (", target, ").")
      }
    ),
    list(
      column = "MCMC_SD_error",
      threshold = max_SD_error,
      fails = function(x, target) x > target,
      message = function(x, target){
        paste0("MCMC SD error ", round(max(x), 3), " is larger than the set target (", target, ").")
      }
    )
  )
  for(check in checks){
    if(is.null(check[["threshold"]])){
      next
    }
    failed <- assessable & !is.na(diagnostics[[check[["column"]]]]) &
      check[["fails"]](diagnostics[[check[["column"]]]], check[["threshold"]])
    failed[is.na(failed)] <- FALSE
    if(any(failed)){
      fails <- c(
        fails,
        paste(
          check[["message"]](diagnostics[[check[["column"]]]][failed], check[["threshold"]]),
          .bt_convergence_failing_parameters(diagnostics[["parameter"]][failed])
        )
      )
    }
  }
  fails
}

# The convergence check of automatic fitting in JAGS_fit() and JAGS_extend():
# TRUE when every diagnostic that can be assessed meets the enabled criteria of
# 'autofit_control', and automatic fitting then stops. Assessability is judged
# from the draws of this check: a diagnostic that is not assessable now
# (draws that are constant when pooled, such as a mixture component or
# indicator state that no chain has visited yet, or a computation that
# failed) neither extends the fit nor sizes an extension, so a quantity that
# only more draws would reveal is not waited for. Every diagnostic that is
# assessable counts, also when another diagnostic of the same quantity is not.
# Automatic fitting has no setting for this; the 'allow_not_assessable'
# argument of JAGS_check_convergence() only decides what that check reports. A
# fit with nothing assessable stops. A check that passes carries the messages
# of its diagnostics that are not assessable, in the wording of
# JAGS_check_convergence() (without R-hat for one chain, as that check), as
# its 'not_assessable' attribute for .bt_autofit_warn_not_assessable(). With
# sample_extend = "auto" the check runs without fail_fast, so that the
# extension is sized from every selected quantity.
.bt_autofit_check <- function(fit, coordinates, prior_list, autofit_control,
                              max_Rhat = autofit_control[["max_Rhat"]]){

  attr(fit, "prior_list") <- prior_list
  check <- .bt_check_convergence(
    fit = fit,
    coordinates = coordinates,
    max_Rhat = max_Rhat,
    min_ESS = autofit_control[["min_ESS"]],
    max_error = autofit_control[["max_error"]],
    max_SD_error = autofit_control[["max_SD_error"]],
    fail_fast = !identical(autofit_control[["sample_extend"]], "auto"),
    check_indicators = autofit_control[["check_indicators"]],
    monitor = autofit_control[["monitor"]],
    allow_not_assessable = TRUE
  )
  if(isTRUE(check)){
    attr(check, "not_assessable") <- .bt_convergence_not_assessable(
      attr(check, "diagnostics", exact = TRUE),
      max_Rhat = if(length(.bt_chains(fit)) >= 2L) max_Rhat,
      min_ESS = autofit_control[["min_ESS"]],
      max_error = autofit_control[["max_error"]],
      max_SD_error = autofit_control[["max_SD_error"]]
    )
  }
  check
}

# The warning of an automatic fit that stopped because its convergence check
# passed (.bt_autofit_check()) while diagnostics were not assessable. It is
# signalled only, not stored in the fit's 'warnings' attribute: callers that
# check the returned fit, such as RoBMA, report these diagnostics themselves.
.bt_autofit_warn_not_assessable <- function(check, silent){

  messages <- attr(check, "not_assessable", exact = TRUE)
  if(silent || !isTRUE(check) || length(messages) == 0L){
    return(invisible(NULL))
  }
  warning(warningCondition(
    paste0(
      paste(messages, collapse = " "),
      " Automatic fitting did not extend the fit for these diagnostics;",
      " check the fit with 'JAGS_check_convergence()'."
    ),
    class = c("BayesTools_autofit_not_assessable", "BayesTools_fit_diagnostic")
  ))
  invisible(NULL)
}

# The next extension of automatic fitting with sample_extend = "auto", in draws
# per chain, sized from the 'diagnostics' of the convergence check that failed
# (.bt_autofit_check(), run with fail_fast = FALSE, so that every selected
# quantity is checked) and its criteria (NULL when not set). Over the
# diagnostics that were computed, f is the largest required growth factor:
# min_ESS / ESS, (error / max_error)^2 and (SD_error / max_SD_error)^2, and at
# least 2 for an R-hat above max_Rhat. A diagnostic that is not assessable
# adds nothing. With n retained draws per chain, the extension is
# n * (f - 1) * 1.1 draws rounded up to a multiple of 100; then at most 2 n
# rounded down to a multiple of 100; then at least 1000, which wins when 2 n is
# smaller. The caller then applies the time cap (.bt_autofit_time_cap()) and
# the backend's iteration limit (.bt_autofit_iteration_cap()), to which the
# minimum also yields; the size is a whole double, so that it stays
# representable above the integer range until those caps apply.
.bt_autofit_extension_size <- function(diagnostics, n, max_Rhat, min_ESS, max_error,
                                       max_SD_error){

  rows <- nrow(diagnostics)
  criterion <- function(growth, threshold){
    if(is.null(threshold)){
      return(rep(-Inf, rows))
    }
    # an unavailable diagnostic adds nothing here; a zero target (0 / 0) is met
    growth[is.na(growth)] <- -Inf
    growth
  }
  others <- pmax(
    criterion(min_ESS / diagnostics[["ESS"]], min_ESS),
    criterion((diagnostics[["MCMC_error"]] / max_error)^2, max_error),
    criterion((diagnostics[["MCMC_SD_error"]] / max_SD_error)^2, max_SD_error)
  )
  Rhat_failed <- if(is.null(max_Rhat)) rep(FALSE, rows) else
    !is.na(diagnostics[["Rhat"]]) & diagnostics[["Rhat"]] > max_Rhat
  growth <- pmax(others, ifelse(Rhat_failed, 2, -Inf))
  checked <- diagnostics[["state"]] %in% c("assessable", "not_assessable")
  f <- max(c(1, growth[checked]))

  # n * (f - 1) * 1.1 rounded up to a multiple of 100; f - 1 is inexact (as
  # in min_ESS / ESS - 1), and rounding to 6 decimals removes the excess of
  # products that are whole (9000 * (500 / 450 - 1) * 1.1 is 1100, not 1200)
  draws <- ceiling(round(n * (f - 1) * 11 / 10, 6) / 100) * 100
  draws <- min(draws, floor(2 * n / 100) * 100)
  max(draws, 1000)
}

# The extension after the failed convergence 'check' of 'fit' under the
# automatic fitting settings.
.bt_autofit_extension_size_from <- function(check, fit, autofit_control){

  .bt_autofit_extension_size(
    diagnostics = attr(check, "diagnostics", exact = TRUE),
    n = NROW(.bt_chains(fit)[[1L]]),
    max_Rhat = autofit_control[["max_Rhat"]],
    min_ESS = autofit_control[["min_ESS"]],
    max_error = autofit_control[["max_error"]],
    max_SD_error = autofit_control[["max_SD_error"]]
  )
}

# The longest automatic extension, in retained draws per chain, that the time
# left under 'max_time' allows at the rate observed so far: 'elapsed' is the
# time in seconds on the max_time clock and 'draws' the retained draws per
# chain that the runs on that clock produced, so the rate also charges the
# draws with the adaptation, burn-in, failed attempts and convergence checks
# on that clock. The limit is converted to seconds, so that equivalent limits
# give the same cap. Rounded down to a multiple of 100; Inf without max_time;
# 0 once no time is left, also before a rate was observed; and Inf with time
# left but no draws or no time recorded yet.
.bt_autofit_time_cap <- function(max_time, elapsed, draws){

  if(is.null(max_time)){
    return(Inf)
  }
  unit_seconds <- c(secs = 1, mins = 60, hours = 3600, days = 86400, weeks = 604800)
  left <- max_time[["time"]] * unit_seconds[[max_time[["unit"]]]] - elapsed
  if(left <= 0){
    return(0)
  }
  if(draws <= 0 || elapsed <= 0){
    return(Inf)
  }
  floor(left * draws / elapsed / 100) * 100
}

# The longest automatic extension, in retained draws per chain, whose sampling
# iterations (draws * thin) the backend can run: rjags takes n.iter as a signed
# integer. Rounded down to a multiple of 100.
.bt_autofit_iteration_cap <- function(thin){

  floor(.Machine$integer.max / thin / 100) * 100
}

# The sentence that names the parameters failing a criterion; the first few
# are listed and the 'diagnostics' attribute of the result holds all of them.
.bt_convergence_failing_parameters <- function(parameters, limit = 5L){

  listed <- paste0("'", parameters[seq_len(min(limit, length(parameters)))], "'", collapse = ", ")
  if(length(parameters) > limit){
    listed <- paste0(listed, " and ", length(parameters) - limit, " more")
  }

  paste0("Failing parameters: ", listed, ".")
}
