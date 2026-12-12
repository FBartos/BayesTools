# Distribution methods of bound R2 term priors: random generation through the
# registered coefficient node, and marginal densities, distribution functions,
# quantiles, and moments of single coefficients or factor levels from the
# deterministic quadrature of R/priors-R2-density.R.

# Specification of the implied law of a linear functional L'beta of the term
# coefficients (in residual-SD units).
.bt_R2_term_functional <- function(prior, L){

  .bt_R2_require_bound(prior)
  .bt_R2_source_term_law_unavailable(prior)
  L <- as.numeric(L)
  if(length(L) != prior$d){
    stop("Internal R2 functional dimension does not match the term.", call. = FALSE)
  }
  shapes <- prior$shapes
  if(identical(prior$law, "exact")){
    scale <- sqrt(sum((t(prior$map) %*% L)^2))
    unit <- prior$units[1L]
    d <- prior$d
  }else{
    coordinate <- which(L != 0)
    if(length(coordinate) != 1L){
      .bt_R2_unavailable(paste0(
        "The marginal prior distribution of a combination of several coded coefficients is unavailable for the '",
        prior$law, "' kernel; it is available for single coded coefficients, and for factor levels under the 'exact' law."),
        class = "BayesTools_R2_density_unavailable")
    }
    scale <- abs(L[coordinate] * prior$map[coordinate, coordinate])
    unit <- prior$units[coordinate]
    d <- 1L
  }
  spec <- .bt_R2_functional_spec(
    law     = prior$law,
    a       = shapes$a,
    b       = shapes$b,
    alpha   = shapes$alpha[unit],
    A       = shapes$A,
    n_units = prior$n_units,
    d       = d,
    scale   = scale
  )
  if(!is.null(prior$fixed_share_name)){
    spec <- .bt_R2_split_functional(spec, prior$fixed_share_prior)
  }
  spec
}

# The rows whose marginals the marginal methods describe: the coefficient of a
# continuous term, the level effects of a mean-difference or orthonormal
# factor (rows of its declared design), and the coded coefficients of a
# treatment factor. Rows that vanish identically are atoms at zero, not
# continuous levels.
.bt_R2_marginal_rows <- function(prior){

  if(!is.prior.factor(prior)){
    return(matrix(1, 1, 1))
  }
  if(is.prior.orthonormal(prior) || is.prior.meandif(prior)){
    design <- attr(prior, "factor_design", exact = TRUE)
    if(is.matrix(design)){
      return(design)
    }
    contrast <- if(is.prior.orthonormal(prior)) contr.orthonormal else contr.meandif
    return(contrast(prior$d + 1L))
  }
  diag(prior$d)
}

# One common marginal of the term's rows, or a refusal when the rows differ.
# The law of one linear combination of the coefficients ('functional_L', see
# .bt_R2_functional_law()) is that combination's own law.
.bt_R2_marginal_spec <- function(prior){

  if(!is.null(prior$functional_L)){
    if(.bt_R2_term_has_core(prior)){
      spec <- .bt_R2_term_gated_specs(prior, prior$functional_L)
      if(!is.null(prior$applied_scale)){
        for(i in seq_along(spec$specs)) spec$specs[[i]]$applied_scale <- prior$applied_scale
      }
      if(isTRUE(prior$gated_slab)){
        spec$weights <- spec$weights / sum(spec$weights)
        spec$atom <- 0
      }
      return(spec)
    }
    spec <- .bt_R2_term_functional(prior, prior$functional_L)
    spec$applied_scale <- prior$applied_scale
    return(spec)
  }
  rows <- .bt_R2_marginal_rows(prior)
  rows <- rows[rowSums(abs(rows)) > 0, , drop = FALSE]
  specs <- lapply(seq_len(nrow(rows)), function(i) .bt_R2_term_functional(prior, rows[i, ]))
  scales <- vapply(specs, `[[`, numeric(1), "scale")
  # the allocation shape of the units (absent with a single unit)
  shapes <- vapply(specs, function(spec) if(spec$n_units > 1L) spec$alpha else 1, numeric(1))
  if(length(specs) > 1L && (max(abs(scales - scales[1L])) > 1e-10 * scales[1L] ||
                            max(abs(shapes - shapes[1L])) > 1e-12 * shapes[1L])){
    .bt_R2_unavailable(paste0(
      "The levels of the R-squared budget term '", gsub("__xXx__", ":", prior$term, fixed = TRUE),
      "' have different marginal prior distributions (unequal cell counts or allocations), so there is no common marginal. ",
      "Use rng() for the joint distribution of the levels."),
      class = "BayesTools_R2_density_unavailable")
  }
  if(.bt_R2_term_has_core(prior)){
    spec <- .bt_R2_term_gated_specs(prior, rows[1L, ])
    # the plotted continuous part of a gated term, given that it is open
    if(isTRUE(prior$gated_slab)){
      spec$weights <- spec$weights / sum(spec$weights)
      spec$atom <- 0
    }
    return(spec)
  }
  specs[[1L]]
}

# Only a bound scalar or an explicit projection has its own univariate
# law. Gates with an atom are decomposed into their spike and slab first.
.bt_R2_scalar_law <- function(prior){

  is.prior.R2(prior) && isTRUE(prior$bound) &&
    (!is.null(prior$functional_L) || (prior$d == 1L && !is.prior.factor(prior))) &&
    !.bt_R2_fixed_zero(prior) && !identical(.bt_R2_term_variance_source(prior)$kind, "parameter") &&
    (isTRUE(prior$gated_slab) || !.bt_R2_term_closable(prior))
}

# Collect the outer quadrature work for this request only. The reported
# error is an estimate based on QUADPACK's largest relative piece error,
# not an enclosure of any nested kernel approximation.
.bt_R2_scalar_evaluation <- function(spec){

  diagnostics <- new.env(parent = emptyenv())
  diagnostics$evaluations <- 0
  diagnostics$pieces <- 0L
  diagnostics$relative <- 0
  if(inherits(spec, "BayesTools_R2_functional_mixture")){
    spec$specs <- lapply(spec$specs, function(part){
      part$diagnostics <- diagnostics
      part
    })
  }else{
    spec$diagnostics <- diagnostics
  }
  list(spec = spec, integration = function(scale){
    if(!diagnostics$pieces) return(NULL)
    list(kind = "R2_coefficient", exact = FALSE, converged = TRUE, message = "OK",
         absolute_error = diagnostics$relative * scale, error_bound = .bt_R2_density_tolerance * scale,
         evaluations = diagnostics$evaluations, budget = NA_real_, pieces = diagnostics$pieces)
  })
}

# Draws of the term coefficients (rows) through the registered node, from
# draws of the budget total, the allocation, and the direction coordinates.
.bt_R2_term_rng <- function(prior, n, parameter_name = "R2_term"){

  .bt_R2_require_bound(prior)
  shapes <- prior$shapes
  # the total, or an external total from the prior that JAGS_fit() recorded
  # (R/priors-R2-source.R)
  source <- .bt_R2_term_variance_source(prior)
  draws <- if(identical(source$kind, "parameter")){
    .bt_R2_source_draws(source, n)
  }else{
    matrix(stats::rbeta(n, shapes$a, shapes$b), ncol = 1L, dimnames = list(NULL, prior$total_name))
  }
  budget_priors <- .bt_R2_budget_prior_list(prior)
  if(prior$n_units > 1L){
    gammas <- vapply(shapes$alpha, function(alpha) stats::rgamma(n, shape = alpha), numeric(n))
    gammas <- matrix(gammas, nrow = n, dimnames = list(NULL, .bt_R2_allocation_eta_coordinates(prior)))
    draws <- cbind(draws, gammas)
  }
  # the fixed share of a term with random children (R/priors-R2-random.R)
  if(!is.null(prior$fixed_share_name)){
    draws <- cbind(draws, .bt_R2_fixed_share_rng(prior$fixed_share_prior, n, prior$fixed_share_name))
  }
  directions <- matrix(.bt_R2_direction_rng(prior$law, n * prior$d), nrow = n)
  colnames(directions) <- .bt_R2_direction_coordinates(prior, parameter_name)
  draws <- cbind(draws, directions)
  node <- .bt_dnode_R2_coefficient(parameter_name, prior)
  values <- .bt_deterministic_node_evaluate(node, .bt_deterministic_lookup(draws, budget_priors))
  unname(values)
}

.bt_R2_rng <- function(prior, n, transform_factor_samples = TRUE){

  values <- if(.bt_R2_term_has_core(prior)) .bt_R2_gated_term_rng(prior, n) else .bt_R2_term_rng(prior, n)
  if(!is.null(prior$applied_scale)) values <- values * rng(prior$applied_scale, n)
  if(!is.null(prior$functional_L)){
    return(as.vector(matrix(values, nrow = n) %*% prior$functional_L))
  }
  if(!is.prior.factor(prior)){
    return(as.vector(values))
  }
  if(transform_factor_samples && (is.prior.orthonormal(prior) || is.prior.meandif(prior))){
    rows <- .bt_R2_marginal_rows(prior)
    return(values %*% t(rows))
  }
  values
}

.bt_R2_joint_refusal <- function(prior, method){

  if(is.prior.factor(prior)){
    stop("Joint ", method, " are unavailable for factor priors. Use the marginal ",
         "methods (e.g., 'mquant()') for the marginal distributions.", call. = FALSE)
  }
  invisible(NULL)
}

# The classed refusal of the linear-combination densities (formula prior
# densities, transformed and scaled prior densities, contexts of plots and
# hypotheses) for R2 budget parameters: a formula-measure condition, so that
# the consumers report the measure as unavailable.
.bt_R2_linear_density_unavailable <- function(parameter){

  message <- paste0("The prior density of a linear combination involving '", parameter,
    "' is unavailable: the terms of an R-squared budget are dependent through the budget. ",
    "Use the marginal prior methods of the term (e.g., 'mpdf()') or prior draws.")
  .bt_formula_density_stop(message, reason = "unsupported_contribution_measure", prior_family = "R2",
    diagnostics = .bt_R2_combination_diagnostics(message))
}

# The classed refusal of the numerical ordinate routes of a combination of an
# R2 scalar term with other parameters (a Gaussian convolution or a product,
# e.g. the Savage-Dickey ordinate of a marginal of a formula at a level, which
# adds the intercept). These routes evaluate closed-form densities of simple
# priors; the marginal law of a term (mpdf(), hypothesis_BF() on the term) is
# a nested integral that they do not evaluate and that has not been verified
# inside them. (The grid densities of such combinations, for plots, use the
# marginal law of the term and are unaffected.)
.bt_R2_term_combination_unavailable <- function(prior){

  .bt_R2_density_stop_unavailable(paste0(
    "The prior density ordinate of a combination of the term '", prior$term, "' of the R-squared budget '",
    prior$budget$name, "' with other parameters (such as a marginal of the formula at a level, which adds ",
    "the intercept) is unavailable: its numerical route does not evaluate the marginal law of a budget term. ",
    "Test the coefficient of the term itself (hypothesis_BF()), or use prior draws."))
}

# The diagnostics of an unavailable R2 combination that draw metadata keep
# (measure_unavailable), so that consumers recognize the cause.
.bt_R2_combination_diagnostics <- function(message){
  structure(list(message = message, call = NULL),
    class = c("BayesTools_R2_combination_unavailable", "condition"))
}

# The groups of a linear combination are convolved as independent terms:
# parameters of one R-squared budget (its terms, total, and allocation) are
# dependent, and so are the coded coefficients of an R2 factor (combinations
# of its levels have their marginal methods instead). A single R2 scalar term,
# combined with terms outside its budget, keeps its exact marginal law.
.bt_R2_check_linear_groups <- function(groups){

  .bt_fi_check_linear_groups(groups)
  budget <- vapply(groups, function(group){
    prior <- group$prior
    if(is.prior.R2(prior)){
      return(prior$total_name)
    }
    if(.bt_R2_is_budget_prior(prior)){
      return(.bt_R2_budget_total_name(prior, group$parameter))
    }
    NA_character_
  }, character(1))
  shared <- unique(budget[!is.na(budget) & duplicated(budget)])
  if(length(shared) > 0L){
    .bt_R2_linear_density_unavailable(names(groups)[budget %in% shared][1L])
  }
  for(group in groups[!is.na(budget)]){
    # several coded coefficients of a term (or of the allocation) are dependent
    if(is.prior.vector(group$prior) || length(group$weights) > 1L){
      .bt_R2_linear_density_unavailable(group$parameter)
    }
  }
  invisible(TRUE)
}

# The check of .bt_R2_check_linear_groups() on a whole combination (named
# weights of the coordinates of 'prior_list').
.bt_R2_check_linear_combination <- function(prior_list, weights){

  weights <- weights[is.finite(weights) & weights != 0]
  if(length(weights) == 0L || !any(vapply(prior_list, function(prior){
    is.prior.R2(prior) || .bt_R2_is_budget_prior(prior) || !is.null(.bt_fi_info(prior))
  }, logical(1)))){
    return(invisible(TRUE))
  }
  .bt_R2_check_linear_groups(.prior_linear_weight_groups(prior_list, weights))
}

# Dispatcher of the distribution methods of an R2 term prior.
.bt_R2_prior_method <- function(prior, method, value = NULL, ...){

  .bt_R2_require_bound(prior)
  if(!identical(method, "rng")){
    .bt_R2_source_term_law_unavailable(prior)
  }
  if(method %in% c("cdf", "ccdf", "pdf", "lpdf", "quant")){
    .bt_R2_joint_refusal(prior, switch(method, quant = "quantile functions", paste0(method, "s")))
  }
  if(method != "rng" && .bt_R2_fixed_zero(prior)){
    return(switch(method,
      cdf = , mcdf = ppoint(value, location = 0),
      ccdf = , mccdf = ppoint(value, location = 0, lower.tail = FALSE),
      pdf = , mpdf = dpoint(value, location = 0),
      lpdf = , mlpdf = dpoint(value, location = 0, log = TRUE),
      quant = , mquant = qpoint(value, location = 0),
      mean = , var = 0))
  }
  switch(
    method,
    rng = .bt_R2_rng(prior, value, ...),
    cdf = , mcdf = .bt_R2_spec_cdf(.bt_R2_marginal_spec(prior), as.vector(value)),
    ccdf = , mccdf = .bt_R2_spec_cdf(.bt_R2_marginal_spec(prior), as.vector(value), lower.tail = FALSE),
    pdf = , mpdf = if(is.environment(prior$grid_interpolation)){
      exp(.bt_R2_spec_log_pdf_grid(.bt_R2_marginal_spec(prior), as.vector(value), prior$grid_interpolation))
    }else{
      .bt_R2_spec_pdf(.bt_R2_marginal_spec(prior), as.vector(value))
    },
    lpdf = , mlpdf = if(is.environment(prior$grid_interpolation)){
      .bt_R2_spec_log_pdf_grid(.bt_R2_marginal_spec(prior), as.vector(value), prior$grid_interpolation)
    }else{
      .bt_R2_spec_log_pdf(.bt_R2_marginal_spec(prior), as.vector(value))
    },
    quant = , mquant = if(is.environment(prior$grid_interpolation)){
      .bt_R2_spec_quantile_cached(.bt_R2_marginal_spec(prior), as.vector(value), prior$grid_interpolation)
    }else{
      .bt_R2_spec_quantile(.bt_R2_marginal_spec(prior), as.vector(value))
    },
    mean = if(!is.null(prior$applied_scale) && !is.finite(mean(prior$applied_scale))) NaN else .bt_R2_term_mean(prior),
    var = .bt_R2_spec_variance(.bt_R2_marginal_spec(prior)),
    stop("Internal R2 prior method '", method, "' is unknown.", call. = FALSE)
  )
}

# Joint prior draws of the parameters of a prior list that belong to an
# R-squared budget: the budget total and allocation are drawn once per budget
# (kept in 'registry'), and every term's coefficients are its registered node
# evaluated on those draws, so that the columns keep the joint prior law of
# the fitted model.
.bt_R2_budget_registry_draws <- function(registry, prior_list, total_name, n){

  if(exists(total_name, envir = registry, inherits = FALSE)){
    return(get(total_name, envir = registry, inherits = FALSE))
  }
  terms <- prior_list[vapply(prior_list, function(prior){
    is.prior.R2(prior) && isTRUE(prior$bound) && identical(prior$total_name, total_name)
  }, logical(1))]
  core <- prior_list[[total_name]]
  if(!is.prior.R2_budget(core) && length(terms) > 0L && .bt_R2_term_has_core(terms[[1L]])){
    # the total entry replaced (e.g., by a point in a condition event)
    core <- terms[[1L]]$core
  }
  if(is.prior.R2_budget(core)){
    draws <- if(is.null(.bt_fi_info(core))) .bt_R2_core_draws(core, n) else
      .bt_fi_core_draws(core, n, registry)
    for(term_name in names(terms)){
      directions <- matrix(.bt_R2_direction_rng(terms[[term_name]]$law, n * terms[[term_name]]$d), nrow = n)
      colnames(directions) <- .bt_R2_direction_coordinates(terms[[term_name]], term_name)
      draws <- cbind(draws, directions)
    }
    assign(total_name, draws, envir = registry)
    return(draws)
  }
  budget <- prior_list[vapply(prior_list, .bt_R2_is_budget_prior, logical(1)) &
    names(prior_list) == total_name]
  # an external total (R/priors-R2-source.R): its anchor
  anchor <- if(length(terms) == 0L && length(budget) == 0L) .bt_R2_budget_attribute(prior_list, total_name)
  source <- .bt_R2_variance_source(total_name)
  if(length(terms) > 0L){
    shapes <- terms[[1L]]$shapes
    n_units <- terms[[1L]]$n_units
    allocation_name <- terms[[1L]]$allocation_name
    source <- .bt_R2_term_variance_source(terms[[1L]])
  }else if(length(budget) == 1L || !is.null(anchor$source)){
    shapes <- if(length(budget) == 1L) list(a = budget[[1L]]$parameters[["alpha"]], b = budget[[1L]]$parameters[["beta"]]) else list()
    # the nodes of an external total keep the prefix of a total node
    prefix <- if(is.null(anchor$source)) total_name else .bt_R2_source_node_prefix(anchor$parameter, anchor$name)
    allocation_prior <- prior_list[[paste0(prefix, "_allocation")]]
    shapes$alpha <- if(is.null(allocation_prior)) 1 else allocation_prior$parameters[["alpha"]]
    n_units <- length(shapes$alpha)
    allocation_name <- paste0(prefix, "_allocation")
    if(!is.null(anchor$source)){
      source <- anchor$source
    }
  }else{
    return(NULL)
  }
  draws <- if(identical(source$kind, "parameter")){
    # the draws of the source, shared with its own column
    .bt_R2_source_draws(source, n, prior_list, registry)
  }else{
    matrix(stats::rbeta(n, shapes$a, shapes$b), ncol = 1L, dimnames = list(NULL, total_name))
  }
  if(n_units > 1L){
    gammas <- matrix(vapply(shapes$alpha, function(alpha) stats::rgamma(n, shape = alpha), numeric(n)), nrow = n)
    allocation <- gammas / rowSums(gammas)
    colnames(allocation) <- paste0(allocation_name, "[", seq_len(n_units), "]")
    colnames(gammas) <- paste0(.JAGS_prior_dirichlet_eta_name(allocation_name), "[", seq_len(n_units), "]")
    draws <- cbind(draws, allocation, gammas)
  }
  # the fixed shares and children weights of a random-effect split
  draws <- cbind(draws, .bt_R2_random_registry_draws(prior_list, total_name, n))
  for(term_name in names(terms)){
    directions <- matrix(.bt_R2_direction_rng(terms[[term_name]]$law, n * terms[[term_name]]$d), nrow = n)
    colnames(directions) <- .bt_R2_direction_coordinates(terms[[term_name]], term_name)
    draws <- cbind(draws, directions)
  }
  assign(total_name, draws, envir = registry)
  draws
}

# The total of the R-squared budget whose joint draws the prior-list entry
# 'param_name' reads: the total itself, the total of its allocation, fixed
# share or children weights, and the total of a bound term (NA for an entry
# outside any budget and for an unbound term). A fixed share at a point is
# drawn as a point, but it belongs to its budget too: it may carry the budget
# record (the anchor of a budget with an external total), and the draws of
# the budget read that record.
.bt_R2_budget_total_name <- function(prior, param_name){

  if(!is.prior(prior)){
    return(NA_character_)
  }
  if(is.prior.R2_budget(prior)){
    return(param_name)
  }
  if(.bt_R2_is_budget_prior(prior) || .bt_R2_is_split_prior(prior)){
    role <- attr(prior, "R2_budget", exact = TRUE)$role
    # the entries of a budget with an external total record its key
    # (R/priors-R2-source.R)
    key <- attr(prior, "R2_budget", exact = TRUE)$total_name
    return(if(!is.null(key)){
      key
    }else if(identical(role, "allocation")){
      sub("_allocation$", "", param_name)
    }else if(role %in% c("fixed_share", "children")){
      paste0(attr(prior, "parameter", exact = TRUE), "_", attr(prior, "R2_budget", exact = TRUE)$name)
    }else{
      param_name
    })
  }
  if(is.prior.R2(prior) && isTRUE(prior$bound)){
    return(prior$total_name)
  }
  NA_character_
}

.bt_R2_prior_sample_columns <- function(prior, param_name, prior_list, n, registry){

  if(is.prior.R2_budget(prior)){
    draws <- .bt_R2_budget_registry_draws(registry, prior_list, param_name, n)
    if(!is.null(prior$split)){
      # Fixed shares and child weights are emitted by their own entries.
      columns <- unlist(.bt_R2_core_nodes(prior), use.names = FALSE)
      return(draws[, colnames(draws) %in% columns, drop = FALSE])
    }
    return(draws[, !grepl("^prior_par_z_", colnames(draws)), drop = FALSE])
  }
  if(.bt_R2_is_budget_prior(prior)){
    role <- attr(prior, "R2_budget", exact = TRUE)$role
    draws <- .bt_R2_budget_registry_draws(registry, prior_list,
      .bt_R2_budget_total_name(prior, param_name), n)
    columns <- if(role %in% c("allocation", "children")){
      K <- prior$parameters[["K"]]
      c(paste0(param_name, "[", seq_len(K), "]"),
        paste0(.JAGS_prior_dirichlet_eta_name(param_name), "[", seq_len(K), "]"))
    }else{
      param_name
    }
    return(draws[, columns, drop = FALSE])
  }
  .bt_R2_require_bound(prior, param_name)
  draws <- .bt_R2_budget_registry_draws(registry, prior_list, prior$total_name, n)
  if(!all(.bt_R2_direction_coordinates(prior, param_name) %in% colnames(draws))){
    directions <- matrix(.bt_R2_direction_rng(prior$law, n * prior$d), nrow = n)
    colnames(directions) <- .bt_R2_direction_coordinates(prior, param_name)
    draws <- cbind(draws, directions)
    assign(prior$total_name, draws, envir = registry)
  }
  node <- .bt_dnode_R2_coefficient(param_name, prior)
  values <- .bt_deterministic_node_evaluate(node, .bt_deterministic_lookup(draws, .bt_R2_budget_prior_list(prior)))
  cbind(values, draws[, .bt_R2_direction_coordinates(prior, param_name), drop = FALSE])
}
