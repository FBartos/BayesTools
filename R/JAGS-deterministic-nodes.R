#' @title Generated deterministic nodes
#'
#' @description \code{JAGS_deterministic_nodes()} lists the deterministic
#' nodes that BayesTools generates in the JAGS model of a fit (other than the
#' internal intermediates of random-effect blocks, which the random-effect
#' reconstruction recomputes), with the family that defines them, the
#' coordinates they produce, and the coordinates they are computed from.
#' \code{JAGS_evaluate_deterministic()} recomputes their values from draws of
#' those coordinates. \code{JAGS_deterministic_evaluator()}
#' resolves the nodes of a fit once and returns a function that evaluates them
#' on draws, for repeated evaluations (e.g. one draw at a time).
#'
#' @param fit a model fitted with [JAGS_fit()].
#' @param draws draws to evaluate the nodes on: a numeric matrix with one
#' column per coordinate (for example posterior draws with some columns
#' replaced, or prior draws from [transform_prior_samples()] with
#' \code{formula_scale = list()}), an \code{mcmc} or \code{mcmc.list} object,
#' or a named numeric vector holding a single draw. Coordinates that have a
#' point prior do not need a column. Defaults to the posterior draws of
#' \code{fit}. Draws of applied quantities (draw metadata
#' \code{apply_modifiers = TRUE}) are refused.
#' @param nodes optional character vector of node names (the \code{node}
#' column of \code{JAGS_deterministic_nodes()}) to evaluate. By default, every
#' node whose dependencies are available in \code{draws} is evaluated.
#'
#' @details Each generated node belongs to one family, which defines both the
#' JAGS syntax of the node and the R evaluator used everywhere BayesTools needs
#' its value (prior draws, parameter-catalog quantities, bridge sampling,
#' marginal-likelihood parameters, prediction, marginal posteriors of formula
#' parameters, random-effect unscaling, and convergence roles):
#' \describe{
#'   \item{\code{"random_sd"}}{random-effect SDs derived from a variance
#'   allocation ([random_variance_allocation()]): the source SD (the
#'   allocation's own SD or an external scalar SD source) times the chain of
#'   allocation factors from the root allocation, \code{sqrt(w[i])} (total
#'   variance) or \code{sqrt(K * w[i])} (mean variance) of the Dirichlet
#'   weights and the inclusion gates. The family also contains the parent
#'   allocation components that a child allocation splits further.}
#'   \item{\code{"R2_random_sd"}}{random-effect SDs that an R-squared budget
#'   with a random-effect split owns ([R2_random()]):
#'   \code{sqrt(W * phi[t] * (1 - lambda[t]) * omega[t, c] / m)} in residual-SD
#'   units, from the budget total (\code{W = r / (1 - r)}), the gamma
#'   coordinates of the allocation and of the children weights, and the fixed
#'   share of the term, with \code{m} the second moment of the child's design
#'   columns.}
#'   \item{\code{"random_rho"}}{scalar correlations of structured random-effect
#'   blocks sampled on the Fisher-z (\code{rho = tanh(z)}) or logit scale
#'   (\code{rho = lower + (upper - lower) * plogis(z)}).}
#'   \item{\code{"lkj"}}{the Cholesky factor \code{L}, the correlation matrix
#'   \eqn{R = L L^T} (with an exact unit diagonal), and the monitored partial
#'   correlations \code{cpc = 2 u - 1} of an LKJ-Cholesky block, computed from
#'   its primitives \code{u} with the kernel of the BayesTools JAGS module.}
#'   \item{\code{"omega"}}{the publication weights of a weight-function prior
#'   (alone, as the selection of [prior_bias()], or as branches of a
#'   publication-bias mixture) on the one-sided global p-value bins, with the
#'   bins of two-sided weight functions mirrored. The dependencies are the free
#'   coordinates of the weights (\code{eta}, the monitored \code{omega[2]} of
#'   a binary cumulative weight function, or the independent \code{omega} or
#'   \code{log_omega}); mixture branches are read from their own component
#'   nodes and the \code{bias_indicator}.}
#'   \item{\code{"phacking"}}{the nodes of the p-hacking branches of a
#'   [prior_phacking()], [prior_bias()], or publication-bias mixture prior
#'   (experimental): the form code \code{phack_kind}, the null masses
#'   \code{pi_null = alpha * a} and \code{beta_null = alpha * b} with the
#'   constants of the form, the z geometry \code{phack_z_source} and
#'   \code{phack_z_dest}, and the \code{sel_vector_rule} of the selection
#'   kernel. A publication-bias mixture composes them from its branches
#'   (zeros for a branch without p-hacking) and the \code{bias_indicator}, and
#'   adds the severity \code{alpha} composed from the component severities
#'   \code{alpha_component_k}. \code{pi_null} and \code{beta_null} are
#'   computed from the coordinate \code{alpha}, so a fit that monitors it
#'   needs no component severities.}
#'   \item{\code{"prior_mixture"}}{parameters with spike-and-slab
#'   (\code{p = p_variable * p_indicator}) or mixture priors
#'   (\code{p = sum_k p_component_k * (p_indicator == k)}), and the PET and
#'   PEESE terms of publication-bias mixtures
#'   (\code{PET <- PET_1 * equals(bias_indicator, k)}), per coefficient of
#'   factor priors. Only the components that are active in some draw need to
#'   be available; literal point components are constants. Multi-slice ordered
#'   spike totals use indexed slab sources and one shared inclusion state.}
#'   \item{\code{"prior_dirichlet"}}{the coordinates of an ordinary Dirichlet
#'   prior, \code{theta[i] = eta[i] / sum(eta)}, from its gamma auxiliaries
#'   \code{eta}. The Dirichlet weights of a variance allocation belong to the
#'   allocation family.}
#'   \item{\code{"prior_mt"}}{the coordinates of a multivariate-t prior (also
#'   of an orthonormal or meandif multivariate-t factor, or of a component of a
#'   mixture), \code{theta[i] = z[i] / sqrt(s) + location}, from the normal
#'   coordinates \code{z} and the scale coordinate \code{s}. A location that
#'   is an expression leaves the node unavailable to the evaluator.}
#'   \item{\code{"ordered_allocation"}}{normalized Gamma coordinates of an
#'   ordered allocation. Gamma values take precedence over supplied normalized
#'   weights. Replay accepts nonnegative Gamma values with a positive row sum;
#'   bridge stochastic-source checks retain their positive-coordinate rule.}
#'   \item{\code{"ordered_coefficient"}}{each ordered increment from its declared
#'   total slice and factor allocations. Shared allocation keys have one node.}
#'   \item{\code{"point_expression"}}{scalar expression-valued formula point
#'   coefficients and their declared expression-point parents. Replay uses
#'   the retained location AST, owned data, and available declared parents.
#'   It replaces stale coefficient monitors before dependent formula replay.
#'   A coefficient monitor can supply a formula when its parents are absent;
#'   that coefficient is then unavailable for explicit recomputation.}
#'   \item{\code{"linear_predictor"}}{the linear predictor of a formula
#'   parameter on the fitted rows: the intercept (or its logarithm), the
#'   continuous and factor terms with their \code{multiply_by} multipliers,
#'   the \code{expression()} terms, and the contributions of the sampled
#'   random-effect blocks, evaluated with [JAGS_evaluate_formula()]. It is
#'   evaluated only by \code{JAGS_evaluate_deterministic()}, and only when the
#'   standardized latent effects of the sampled blocks are among the draws.
#'   A block whose SDs come from a row-shaped external source
#'   (\code{random_sd_source(..., shape = "row")}) depends on the source rows
#'   \code{source[1]}, ..., \code{source[N]}, or, when the source's
#'   \code{values} function reconstructs them, on the inputs that function
#'   declares (\code{parameter_source(inputs = )}), and on the Dirichlet
#'   weights and inclusion gates of its allocation.}
#' }
#' Nodes are evaluated with the arithmetic of the R evaluator, which reproduces
#' the JAGS monitors exactly or to the last bits of floating-point rounding.
#' Successful parent outputs replace stale derived columns before dependent
#' nodes are evaluated, for every family.
#' Point coefficient replay uses the bounded formula-expression arithmetic
#' subset, requires one finite scalar per draw, and does not bind the loop
#' index \code{i}. Unsupported replay syntax retains valid fitting and
#' monitored-value routes, and reports
#' \code{BayesTools_formula_point_unavailable} when replay is requested.
#' Missing affected declaration ownership requires refitting.
#'
#' @return \code{JAGS_deterministic_nodes()} returns a data frame with one row
#' per node and the columns \code{node} (node name), \code{family},
#' \code{parameter} (the formula parameter or prior name the node belongs
#' to), \code{block} (the random-effect block, \code{NA} otherwise),
#' \code{coordinates} and \code{dependencies} (list columns of coordinate
#' names), and \code{monitored} (whether all coordinates of the node are
#' monitored in \code{fit}).
#'
#' \code{JAGS_evaluate_deterministic()} returns a numeric matrix with one row
#' per draw and one column per coordinate of the evaluated nodes.
#'
#' \code{JAGS_deterministic_evaluator()} returns a function with one argument,
#' \code{draws} (in the forms accepted by \code{JAGS_evaluate_deterministic()};
#' a named numeric vector for one draw), that returns the matrix
#' \code{JAGS_evaluate_deterministic(fit, draws, nodes)} returns, with the
#' nodes of \code{fit} resolved when the evaluator is created.
#' \code{JAGS_evaluate_deterministic()} is this evaluator applied once.
#'
#' @seealso [JAGS_fit()] [parameter_coordinates()] [transform_prior_samples()]
#' @export
JAGS_deterministic_nodes <- function(fit){

  .bt_require_fit_contract(fit, "fit")
  nodes <- .bt_deterministic_nodes_fit(fit)
  monitored_columns <- colnames(as.matrix(.fit_to_posterior(fit)))

  .bt_deterministic_node_table(nodes, monitored_columns)
}

#' @rdname JAGS_deterministic_nodes
#' @export
JAGS_evaluate_deterministic <- function(fit, draws = NULL, nodes = NULL){

  evaluate <- JAGS_deterministic_evaluator(fit, nodes = nodes)
  if(is.null(draws)){
    draws <- .fit_to_posterior(fit)
  }
  evaluate(draws)
}

#' @rdname JAGS_deterministic_nodes
#' @export
JAGS_deterministic_evaluator <- function(fit, nodes = NULL){

  .bt_require_fit_contract(fit, "fit")
  check_char(nodes, "nodes", check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)

  prior_list <- attr(fit, "prior_list", exact = TRUE)
  if(is.null(prior_list)){
    prior_list <- list()
  }
  all_nodes <- .bt_deterministic_nodes_fit(fit)
  selected <- names(all_nodes)
  requested <- !is.null(nodes)
  if(requested){
    unknown <- setdiff(nodes, names(all_nodes))
    if(length(unknown) > 0L){
      stop(
        "'nodes' contains names that are not generated deterministic nodes of 'fit': ",
        paste0("'", unknown, "'", collapse = ", "),
        ". See JAGS_deterministic_nodes(fit) for the available nodes.",
        call. = FALSE
      )
    }
    selected <- unique(nodes)
  }
  all_nodes <- unname(all_nodes)
  evaluators <- lapply(all_nodes, .bt_deterministic_node_evaluator, prior_list = prior_list)
  # the column names of the last draws matrix checked (the check is repeated
  # only when they change; draws without column names are always checked)
  checked_columns <- NULL

  function(draws){

    .bt_apply_modifiers_supplied_check(draws, "draws")
    if(!(is.matrix(draws) && !is.object(draws) && is.numeric(draws) &&
         !is.null(checked_columns) && identical(colnames(draws), checked_columns))){
      draws <- .bt_deterministic_draws_matrix(draws)
      checked_columns <<- colnames(draws)
    }
    lookup <- .bt_deterministic_lookup(draws, prior_list)
    lookup$fit <- fit
    values <- vector("list", length(all_nodes))
    for(i in seq_along(all_nodes)){
      node_values <- tryCatch(evaluators[[i]](lookup),
        BayesTools_formula_point_unavailable = identity)
      if(inherits(node_values, "BayesTools_formula_point_unavailable")){
        structural <- node_values$reason %in% c("missing_point_parent",
          "unsupported_point_expression", "unsupported_point_row_index", "unresolved_point_parent")
        if(!structural || (requested && all_nodes[[i]]$node %in% selected)) stop(node_values)
        node_values <- NULL
      }
      if(is.null(node_values) && requested && all_nodes[[i]]$node %in% selected){
        if(all_nodes[[i]]$family %in% c("ordered_allocation","ordered_coefficient") ||
           isTRUE(all_nodes[[i]]$spec$kind %in% c("ordered_mixture", "ordered_spike_and_slab"))){
          .bt_ordered_stop(paste0("Ordered deterministic node '",all_nodes[[i]]$node,
            "' is unavailable from 'draws'. Include its declared primitive source coordinates."))
        }
        stop(
          "Deterministic node '", all_nodes[[i]]$node, "' is unavailable from 'draws': ",
          "its dependencies ",
          paste0("'", all_nodes[[i]]$dependencies, "'", collapse = ", "),
          " are not all available as columns of 'draws' or as point priors.",
          call. = FALSE
        )
      }
      if(!is.null(node_values)){
        present <- intersect(colnames(node_values), colnames(lookup$draws))
        current <- lookup$draws[, present, drop = FALSE]
        replacement <- node_values[, present, drop = FALSE]
        equal <- is.na(current)==is.na(replacement) & is.nan(current)==is.nan(replacement) &
          (is.na(current) | current==replacement)
        if(!all(equal)) lookup$draws[, present] <- replacement
        added <- setdiff(colnames(node_values), colnames(lookup$draws))
        if(length(added)) lookup$draws <- cbind(lookup$draws, node_values[, added, drop = FALSE])
      }
      values[i] <- list(if(all_nodes[[i]]$node %in% selected) node_values else NULL)
    }
    values <- values[!vapply(values, is.null, logical(1))]

    if(length(values) == 0L){
      return(matrix(numeric(), nrow = nrow(draws), ncol = 0L))
    }
    out <- if(length(values) == 1L) values[[1L]] else do.call(cbind, values)
    rownames(out) <- NULL
    out
  }
}


# Node specifications ----------------------------------------------------------
#
# Every deterministic node that BayesTools generates in a JAGS model is
# described by one specification of a registered family, except the internal
# intermediates of random-effect blocks (latent transforms, realized
# coefficients, mean-centering locations), which the random-effect
# reconstruction recomputes from the canonical latents, SDs, and correlations. The family defines,
# from that specification alone,
#   - the JAGS syntax of the node (.bt_deterministic_node_emit()),
#   - its R evaluator over draws (.bt_deterministic_node_evaluate()),
#   - its declared dependencies and the coordinates it produces.
# The model syntax is emitted from the same specification that the evaluators
# of prior draws, catalog quantities, bridge sampling, marginal-likelihood
# parameters, prediction, and convergence roles use, so the definitions cannot
# drift apart.

.bt_deterministic_node_families <- c(
  "random_sd",
  "random_rho",
  "lkj",
  "omega",
  "phacking",
  "prior_mixture",
  "prior_dirichlet",
  "prior_mt",
  "ordered_allocation",
  "ordered_coefficient",
  "R2_coefficient",
  "R2_random_sd",
  "linear_predictor",
  "point_expression"
)

.bt_deterministic_node <- function(family, node, coordinates,
                                   dependencies = character(),
                                   parameter = NA_character_,
                                   block = NA_character_,
                                   spec = list()){

  check_char(family, "family", allow_values = .bt_deterministic_node_families,
             allow_NA = FALSE)
  check_char(node, "node", allow_NA = FALSE)
  check_char(coordinates, "coordinates", check_length = 0, allow_NA = FALSE)
  check_char(dependencies, "dependencies", check_length = 0, allow_NULL = TRUE,
             allow_NA = FALSE)
  if(anyDuplicated(coordinates)){
    stop("Deterministic node '", node, "' must define unique coordinates.",
         call. = FALSE)
  }

  out <- list(
    family       = family,
    node         = node,
    coordinates  = coordinates,
    dependencies = unique(dependencies),
    parameter    = as.character(parameter),
    block        = as.character(block),
    spec         = spec
  )
  class(out) <- c("BayesTools_deterministic_node", "list")
  out
}

# JAGS syntax lines of a node.
.bt_deterministic_node_emit <- function(node){

  switch(
    node$family,
    random_sd = .bt_dnode_random_sd_emit(node),
    random_rho = .bt_dnode_rho_emit(node),
    lkj = .bt_dnode_lkj_emit(node),
    omega = .bt_dnode_omega_emit(node),
    phacking = .bt_dnode_phacking_emit(node),
    prior_mixture = .bt_dnode_prior_mixture_emit(node),
    prior_dirichlet = .bt_dnode_prior_dirichlet_emit(node),
    prior_mt = .bt_dnode_prior_mt_emit(node),
    ordered_allocation = .bt_dnode_ordered_allocation_emit(node),
    ordered_coefficient = .bt_dnode_ordered_coefficient_emit(node),
    R2_coefficient = .bt_dnode_R2_coefficient_emit(node),
    R2_random_sd = .bt_dnode_R2_random_sd_emit(node),
    linear_predictor = .bt_dnode_linear_predictor_emit(node),
    point_expression = node$spec$syntax,
    stop("Unsupported deterministic node family '", node$family, "'.", call. = FALSE)
  )
}

# Values of a node on the draws of a lookup: a matrix with one row per draw
# and one column per coordinate, or NULL when a dependency is unavailable.
.bt_deterministic_node_evaluate <- function(node, lookup){

  values <- switch(
    node$family,
    random_sd = .bt_dnode_random_sd_evaluate(node, lookup),
    random_rho = .bt_dnode_rho_evaluate(node, lookup),
    lkj = .bt_dnode_lkj_evaluate(node, lookup),
    omega = .bt_dnode_omega_evaluate(node, lookup),
    phacking = .bt_dnode_phacking_evaluate(node, lookup),
    prior_mixture = .bt_dnode_prior_mixture_evaluate(node, lookup),
    prior_dirichlet = .bt_dnode_prior_dirichlet_evaluate(node, lookup),
    prior_mt = .bt_dnode_prior_mt_evaluate(node, lookup),
    ordered_allocation = .bt_dnode_ordered_allocation_evaluate(node, lookup),
    ordered_coefficient = .bt_dnode_ordered_coefficient_evaluate(node, lookup),
    R2_coefficient = .bt_dnode_R2_coefficient_evaluate(node, lookup),
    R2_random_sd = .bt_dnode_R2_random_sd_evaluate(node, lookup),
    linear_predictor = .bt_dnode_linear_predictor_evaluate(node, lookup),
    point_expression = .bt_dnode_point_expression_evaluate(node, lookup),
    stop("Unsupported deterministic node family '", node$family, "'.", call. = FALSE)
  )
  if(is.null(values)){
    return(NULL)
  }
  values <- matrix(values, nrow = lookup$n, ncol = length(node$coordinates))
  colnames(values) <- node$coordinates
  values
}

# A prepared evaluator of a node: a function of a lookup returning the values
# of .bt_deterministic_node_evaluate(). Allocation SDs locate their columns
# once per set of draw column names (.bt_dnode_random_sd_evaluator()); the
# other families evaluate the node directly.
.bt_deterministic_node_evaluator <- function(node, prior_list){

  if(identical(node$family, "random_sd")){
    return(.bt_dnode_random_sd_evaluator(node, prior_list))
  }
  function(lookup){
    .bt_deterministic_node_evaluate(node, lookup)
  }
}

# The generated deterministic nodes of a fit, keyed by node name.
.bt_deterministic_nodes_fit <- function(fit){

  .bt_R2_validate_fitted_owners(fit)
  .bt_g_check_fitted(fit)
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  ordered <- prior_list[vapply(prior_list, is.prior.ordered, logical(1))]
  for(parameter in names(ordered)) .bt_require_ordered_metadata(ordered[[parameter]], parameter)
  .bt_deterministic_nodes(
    prior_list = prior_list,
    formula_design = attr(fit, "formula_design", exact = TRUE)
  )
}

.bt_deterministic_nodes <- function(prior_list = NULL, formula_design = NULL){

  nodes <- .bt_deterministic_nodes_prior_list(prior_list)
  if(inherits(formula_design, "BayesTools_formula_design")){
    formula_design <- list(formula_design)
  }
  if(is.list(formula_design)){
    for(design in formula_design){
      owner <- design$point_expression_owner
      fixed <- intersect(names(design$prior_list), paste0(design$parameter, "_", design$model_terms))
      if(is.null(owner) && any(vapply(design$prior_list[fixed], function(prior){
        is.prior.point(prior) && is.expression(prior$parameters[["location"]])
      }, logical(1)))){
        .bt_stop_refit_required("Expression-point formula declarations are missing. Refit the model with this version of BayesTools.")
      }
      if(!is.null(owner)){
        # Parent expressions precede dependent coefficients in the ordinary
        # replay loop, which replaces stale derived columns before formula use.
        ordered <- character()
        add <- function(name, path = character()){
          if(name %in% ordered || !name %in% names(owner$points)) return(invisible(NULL))
          if(name %in% path) return(invisible(NULL))
          for(parent in owner$points[[name]]$parameter_dependencies){
            add(parent, c(path, name))
          }
          ordered <<- c(ordered, name)
        }
        for(name in owner$targets) add(name)
        for(name in ordered){
          if(!name %in% vapply(nodes, `[[`, character(1), "node")){
            nodes[[length(nodes) + 1L]] <- .bt_dnode_point_expression(name, owner$prior_list[[name]], design)
          }
        }
      }
      for(random_term in .bt_formula_design_random_effects(design)){
        nodes <- c(nodes, .bt_deterministic_nodes_random_term(
          random_term,
          parameter = design$parameter
        ))
      }
      nodes <- c(nodes, .bt_dnode_random_sd_components(design))
      if(.bt_dnode_linear_predictor_is_defined(design)){
        nodes[[length(nodes) + 1L]] <- .bt_dnode_linear_predictor(design)
      }
    }
  }

  names(nodes) <- vapply(nodes, function(node) node$node, character(1))
  if(anyDuplicated(names(nodes))){
    stop(
      "Generated deterministic nodes must have unique names; duplicated: ",
      paste0("'", unique(names(nodes)[duplicated(names(nodes))]), "'", collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  nodes
}

# Nodes that the priors of a prior list define.
.bt_deterministic_nodes_prior_list <- function(prior_list){

  nodes <- list()
  prior_names <- names(prior_list)
  ordered_keys <- character()
  for(i in seq_along(prior_list)){
    prior <- prior_list[[i]]
    prior_nodes <- if(is.prior.R2(prior)){
      list(.bt_dnode_R2_coefficient(prior_names[[i]], prior))
    }else if(is.prior.ordered(prior)){
      spec <- .bt_ordered_spec(prior_names[[i]], prior)
      records <- spec$allocations[vapply(spec$allocations, function(record){
        identical(record$spec$type, "dirichlet") && !record$key %in% ordered_keys
      }, logical(1))]
      ordered_keys <- c(ordered_keys, names(records))
      c(list(spec$total_node), lapply(records, function(record){
        .bt_dnode_ordered_allocation(spec$parameter, record)
      }), list(.bt_dnode_ordered_coefficients(spec)))
    }else if(is.prior.weightfunction(prior) || is_prior_bias(prior)){
      c(
        list(.bt_dnode_omega(prior_names[[i]], prior)),
        .bt_dnode_phacking_nodes(prior_names[[i]], prior)
      )
    }else if(is_prior_phacking(prior)){
      .bt_dnode_phacking_nodes(prior_names[[i]], prior)
    }else if(inherits(prior, "prior.bias_mixture")){
      c(
        list(
          .bt_dnode_omega(prior_names[[i]], prior),
          .bt_dnode_prior_mixture_bias_term(prior_names[[i]], prior, "PET"),
          .bt_dnode_prior_mixture_bias_term(prior_names[[i]], prior, "PEESE")
        ),
        .bt_dnode_phacking_nodes(prior_names[[i]], prior)
      )
    }else if(is.prior.mixture(prior)){
      # the nodes of the component priors precede the node of the mixture
      c(
        .bt_dnode_prior_vector_nodes(prior_names[[i]], prior),
        list(.bt_dnode_prior_mixture(prior_names[[i]], prior))
      )
    }else{
      .bt_dnode_prior_vector_nodes(prior_names[[i]], prior)
    }
    for(node in prior_nodes){
      if(!is.null(node)){
        nodes[[length(nodes) + 1L]] <- node
      }
    }
  }

  nodes
}

.bt_deterministic_nodes_random_term <- function(random_term,
                                                parameter = NA_character_){

  nodes <- c(
    .bt_dnode_random_sd_from_random_term(random_term, parameter = parameter),
    .bt_dnode_R2_random_sd_from_random_term(random_term, parameter = parameter)
  )
  for(node in list(
    .bt_dnode_rho_from_random_term(random_term, parameter = parameter),
    .bt_dnode_lkj_from_random_term(random_term, parameter = parameter)
  )){
    if(!is.null(node)){
      nodes[[length(nodes) + 1L]] <- node
    }
  }

  nodes
}

# The parents of the generated nodes by JAGS node name (coordinate base): the
# bases of their declared dependencies. The convergence roles read them.
.bt_deterministic_node_parent_bases <- function(nodes){

  parents <- list()
  for(node in nodes){
    dependency_bases <- unique(.bt_parameter_coordinates_base(node$dependencies))
    for(base in unique(.bt_parameter_coordinates_base(node$coordinates))){
      parents[[base]] <- setdiff(
        unique(c(parents[[base]], dependency_bases)),
        base
      )
    }
  }

  parents
}

.bt_deterministic_node_table <- function(nodes, monitored_columns = character()){

  nodes <- unname(nodes)
  out <- data.frame(
    node = vapply(nodes, function(node) node$node, character(1)),
    family = vapply(nodes, function(node) node$family, character(1)),
    parameter = vapply(nodes, function(node) node$parameter, character(1)),
    block = vapply(nodes, function(node) node$block, character(1)),
    stringsAsFactors = FALSE
  )
  out$coordinates <- lapply(nodes, function(node) node$coordinates)
  out$dependencies <- lapply(nodes, function(node) node$dependencies)
  out$monitored <- vapply(nodes, function(node){
    all(node$coordinates %in% monitored_columns)
  }, logical(1))
  rownames(out) <- NULL
  out
}


# Draws and their lookup ---------------------------------------------------------

.bt_deterministic_draws_matrix <- function(draws){

  .bt_apply_modifiers_supplied_check(draws, "draws")
  if(inherits(draws, "mcmc.list") || inherits(draws, "mcmc")){
    draws <- as.matrix(draws)
  }else if(is.data.frame(draws)){
    draws <- as.matrix(draws)
  }else if(is.numeric(draws) && is.null(dim(draws))){
    if(is.null(names(draws))){
      stop("A single draw in 'draws' must be a named numeric vector.", call. = FALSE)
    }
    draws <- matrix(draws, nrow = 1L, dimnames = list(NULL, names(draws)))
  }
  if(!is.matrix(draws) || !is.numeric(draws) || is.null(colnames(draws)) ||
     anyNA(colnames(draws)) || anyDuplicated(colnames(draws))){
    stop(
      "'draws' must be a numeric matrix, 'mcmc', or 'mcmc.list' object with ",
      "unique column names, or a named numeric vector.",
      call. = FALSE
    )
  }

  draws
}

# The values a node is computed from: draws with coordinate columns, and the
# prior list whose point priors supply constant coordinates without a column.
.bt_deterministic_lookup <- function(draws, prior_list = list()){

  if(is.null(prior_list)){
    prior_list <- list()
  }
  list(
    draws = draws,
    prior_list = prior_list,
    n = nrow(draws)
  )
}

# A lookup of one draw of bridge sampling or the marginal-likelihood
# parameters: a named numeric vector or list of coordinates. Absent samples
# (NULL) have no coordinate, as an empty vector: the evaluators then report
# the monitored coordinates they miss.
.bt_deterministic_row_lookup <- function(samples, prior_list = list()){

  if(is.null(samples)){
    samples <- numeric()
  }
  if(is.list(samples)){
    samples <- unlist(samples)
  }
  .bt_deterministic_lookup(
    .bt_JAGS_marglik_random_effect_posterior_row(samples),
    prior_list
  )
}

# Draws of one scalar coordinate: its column, or the location of its point
# prior; NULL when neither is available.
.bt_deterministic_lookup_value <- function(lookup, name){

  .bt_random_effect_parameter_draws(
    parameter_name = name,
    posterior = lookup$draws,
    prior_list = lookup$prior_list
  )
}

# Draws of the Dirichlet weights of an allocation factor (a draws x K matrix,
# from the weight columns or the normalized auxiliary gamma draws); NULL when
# unavailable.
.bt_deterministic_lookup_simplex <- function(lookup, factor){

  weights <- .bt_random_effect_dirichlet_draws(
    parameter_name = factor$weight_name,
    posterior = lookup$draws,
    prior_list = lookup$prior_list
  )
  if(is.null(weights)){
    return(NULL)
  }
  .bt_deterministic_simplex_check(weights, factor)
}

# The Dirichlet weights of an allocation factor, checked against the factor's
# dimension and coordinate.
.bt_deterministic_simplex_check <- function(weights, factor){

  if(ncol(weights) != factor$n_targets){
    stop(
      "Random-effect allocation factor metadata for '",
      factor$weight_name,
      "' expected ", factor$n_targets,
      " Dirichlet coordinate(s), but found ", ncol(weights), ".",
      call. = FALSE
    )
  }
  if(factor$index > ncol(weights)){
    stop(
      "Random-effect allocation factor metadata for '",
      factor$weight_name,
      "' reference coordinate ", factor$index,
      ", but only ", ncol(weights), " coordinate(s) are available.",
      call. = FALSE
    )
  }

  weights
}

# Draws of several coordinates as a matrix with one column per name; NULL when
# any of them is unavailable.
.bt_deterministic_lookup_values <- function(lookup, names){

  indices <- match(names, colnames(lookup$draws))
  if(!anyNA(indices)){
    return(lookup$draws[, indices, drop = FALSE])
  }
  values <- matrix(NA_real_, nrow = lookup$n, ncol = length(names))
  for(i in seq_along(names)){
    value <- .bt_deterministic_lookup_value(lookup, names[[i]])
    if(is.null(value)){
      return(NULL)
    }
    values[, i] <- value
  }
  colnames(values) <- names
  values
}
