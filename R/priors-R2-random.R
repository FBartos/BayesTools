# R-squared budgets in formulas with random effects.
# The additional leaf gates are defined in priors-R2-random-gates.R.
#
# A budget declared with 'random = R2_random()' owns the random-effect SDs of
# its formula. Its variance B = sigma^2 W, W = r / (1 - r), is allocated by the
# Dirichlet allocation phi over its units: the fixed-effect terms of the
# budget, one random-intercept unit ("random_intercept") whose children are
# the blocks with a random intercept, and one unit for every random slope
# whose term has no fixed part (a slope without a fixed-effect term, or a
# budget term excluded by a point prior at zero). A unit's random children are
# (block, term) pairs. A fixed-effect term with children splits its share by
# its fixed share lambda_t (a Beta prior or a point in [0, 1]); the variance of
# its random part, and of a unit without a fixed part, is split among its
# children by the Dirichlet weights omega_t (gamma coordinates, for two or more
# children). The SD of a child with variance v is tau = sqrt(v / m), with m the
# sum over the child's design columns of their second moments mean(z^2) over
# the fitted rows, with the fitted kernel diagonal for known group covariances.
# Heterogeneous structured children first split their variance across levels.
# In residual-SD units the SD parameter of a child is
#   sqrt(W * phi_t * (1 - lambda_t) * omega_tc / m),
# a deterministic node ('R2_random_sd'), and the block multiplies it by the
# budget's sigma ('sd_multiply_by'). The coefficients of a fixed-effect term
# with children use W * phi_t * lambda_t.
#
# The variance to allocate is read through one variance-source record
# (.bt_R2_variance_source()): its JAGS expression and its R evaluator. A budget
# whose total is an SD parameter of the model allocates its square instead
# (R/priors-R2-source.R).

# The public label of the random-intercept unit (the allocation names of
# R2_dirichlet(), the catalog labels), and its internal key in the tree, which
# no term can have: a term label is a deparsed R expression.
.bt_R2_random_intercept_unit <- "random_intercept"
.bt_R2_random_intercept_key <- "(random intercept)"

# The labels that a budget with a split reserves: for every term, the unit
# 'random_intercept' and its marginal R-squared '<budget>_marginal'; for a
# random slope also the block's own 'intercept'.
.bt_R2_random_reserved <- function(budget_name){

  any <- c(.bt_R2_random_intercept_unit, paste0(budget_name, "_marginal"))
  list(any = any, slope = c("intercept", any))
}

#' @title Random-effect split of an R-squared budget
#'
#' @description \code{R2_random()} declares how a [prior_R2()] budget
#' allocates the variance of the random effects of a formula: the fixed share
#' of each fixed-effect term that has random slopes, and the Dirichlet weights
#' with which the random part of a term is divided among its random children.
#' A budget with \code{random = R2_random()} owns the random-effect standard
#' deviations of its formula; see Details of [prior_R2()].
#'
#' @param fixed_share prior of the fixed share \eqn{\lambda_t} of a
#' fixed-effect term that has random slopes: a Beta prior
#' (\code{prior("beta", list(a, b))}, default Beta(1, 1)) or a point in
#' \eqn{[0, 1]} (\code{prior("spike", list(p))}); one prior for every such
#' term, or a list of such priors named by the term labels (terms not listed
#' take Beta(1, 1)).
#' @param weights concentrations of the Dirichlet weights over the random
#' children of a term (its random slopes in different blocks, or the blocks
#' with a random intercept): \code{NULL} (default) for concentration 1, a
#' single value for every child, or a vector named by the random-effect
#' blocks, which gives each block's children that concentration and must name
#' every block of the formula once. Each value must be finite and at least
#' \code{0.01}. The additional weights over the levels of \code{hcs()} and
#' \code{har()} have concentration one per level, independently of these
#' weights over blocks.
#' @param x a random-effect split specification.
#' @param ... additional arguments, currently unused.
#'
#' @details Named concentrations of the budget's [R2_dirichlet()] allocation
#' describe the full candidate model, as without a split: they name every term
#' of the budget (also a term that a formula lacks, or excludes by a point
#' prior at zero) and every random unit of
#' the formula (\code{random_intercept}, and each random slope without a fixed
#' part by its label). Any other name is refused, in every formula. In a
#' formula with random effects, no fixed-effect term or random slope can be
#' labelled \code{random_intercept} or \code{<name>_marginal} (with
#' \code{<name>} the budget's entry name), no random slope \code{intercept},
#' and no fixed-effect term like a fixed-share or children-weight node of the
#' split (\code{<name>_fixed_share_<term>}, \code{<name>_children_<unit>}).
#'
#' @return \code{R2_random()} returns an object of class \code{"R2_random"}.
#'
#' @examples
#' R2_random()
#' R2_random(fixed_share = prior("beta", list(2, 1)), weights = c(subject = 2, item = 1))
#' R2_random(fixed_share = list(x = prior("spike", list(1))))
#' # Separate inclusion gates on the fixed slope and two random effects
#' prior_R2(random = R2_random(), inclusion = list(
#'   x = prior("spike", list(0.5)), "1 | g" = prior("spike", list(0.8)),
#'   "x | g" = prior("spike", list(0.3))))
#'
#' @seealso [prior_R2()], [R2_dirichlet()], [R2_model()]
#' @export
R2_random <- function(fixed_share = prior("beta", list(1, 1)), weights = NULL){

  # a fixed share is bound into the budget: its initial values cannot be
  # declared (only the budget's Beta total can, prior_R2()); an improper
  # prior is refused in each argument where it is first validated
  .bt_refuse_nested_improper(fixed_share, "fixed_share", "an R-squared prior")
  for(share in if(is.prior(fixed_share)) list(fixed_share) else if(is.list(fixed_share)) fixed_share){
    .JAGS_check_init_range_consumed(share, "a 'fixed_share' prior of R2_random()", "fixed_share")
  }
  .bt_R2_validated({
    fixed_share <- .bt_R2_check_fixed_share(fixed_share)
    .bt_refuse_nested_improper(weights, "weights", "an R-squared prior")
    weights <- .bt_R2_check_random_weights(weights)
  })

  structure(list(fixed_share = fixed_share, weights = weights), class = "R2_random")
}

#' @rdname R2_random
#' @export
print.R2_random <- function(x, ...){

  cat("R-squared budget split of random effects\n")
  cat("  fixed share: ", .bt_R2_fixed_share_text(x$fixed_share), "\n", sep = "")
  cat("  weights:     ", .bt_R2_random_weights_text(x$weights), "\n", sep = "")
  invisible(x)
}

.bt_R2_fixed_share_law_text <- function(prior){

  if(is.prior.point(prior)){
    return(paste0("fixed at ", format(prior$parameters[["location"]])))
  }
  paste0("Beta(", format(prior$parameters[["alpha"]]), ", ", format(prior$parameters[["beta"]]), ")")
}

.bt_R2_fixed_share_text <- function(fixed_share){

  if(!is.null(fixed_share$common)){
    return(paste0(.bt_R2_fixed_share_law_text(fixed_share$common), " for every term with random slopes"))
  }
  paste0(paste0(names(fixed_share$terms), ": ", vapply(fixed_share$terms, .bt_R2_fixed_share_law_text, character(1)),
                collapse = ", "), "; Beta(1, 1) for other terms with random slopes")
}

.bt_R2_random_weights_text <- function(weights){

  if(is.null(weights)){
    return("flat Dirichlet over the random children of a term")
  }
  if(is.null(names(weights))){
    return(paste0("symmetric Dirichlet (concentration ", format(weights), ") over the random children of a term"))
  }
  paste0("Dirichlet over the random children of a term, by block: ",
         paste0(names(weights), " = ", format(weights), collapse = ", "))
}

# The law of a fixed share: a Beta prior on [0, 1] with numeric shapes, or a
# point in [0, 1].
.bt_R2_fixed_share_law <- function(prior, what){

  if(!is.prior(prior) || is.prior.mixture(prior) || !is.prior.simple(prior) || .is_prior_expression(prior) ||
     !is.null(attr(prior, "multiply_by", exact = TRUE))){
    stop(what, " must be a Beta prior, prior(\"beta\", list(a, b)), or a point in [0, 1], ",
         "prior(\"spike\", list(p)).", call. = FALSE)
  }
  if(is.prior.point(prior)){
    p <- unname(prior$parameters[["location"]])
    if(!is.numeric(p) || length(p) != 1L || !is.finite(p) || p < 0 || p > 1){
      stop(what, " must be a point in [0, 1].", call. = FALSE)
    }
    return(prior("spike", list(location = p)))
  }
  if(!identical(prior[["distribution"]], "beta") ||
     !identical(as.numeric(unname(unlist(prior[["truncation"]]))), c(0, 1))){
    stop(what, " must be an untruncated Beta prior or a point in [0, 1].", call. = FALSE)
  }
  .bt_R2_check_beta_sum(prior$parameters[["alpha"]], prior$parameters[["beta"]], what)

  prior("beta", list(alpha = unname(prior$parameters[["alpha"]]), beta = unname(prior$parameters[["beta"]])))
}

.bt_R2_check_fixed_share <- function(fixed_share){

  if(is.prior(fixed_share)){
    return(list(common = .bt_R2_fixed_share_law(fixed_share, "'fixed_share'"), terms = NULL))
  }
  if(!is.list(fixed_share) || length(fixed_share) == 0L || is.null(names(fixed_share)) ||
     anyNA(names(fixed_share)) || any(!nzchar(trimws(names(fixed_share))))){
    stop("'fixed_share' must be one prior for every term or a list of priors named by the term labels.", call. = FALSE)
  }
  labels <- trimws(names(fixed_share))
  keys <- .bt_R2_term_key(labels)
  if(anyDuplicated(keys)){
    stop("'fixed_share' names each term once; duplicated: ",
         paste0("'", labels[duplicated(keys)], "'", collapse = ", "), ".", call. = FALSE)
  }
  if(any(grepl("intercept", labels, fixed = TRUE))){
    stop("'fixed_share' names fixed-effect terms; the random intercept has no fixed part.", call. = FALSE)
  }
  priors <- lapply(seq_along(fixed_share), function(i){
    .bt_R2_fixed_share_law(fixed_share[[i]], paste0("The fixed share of '", labels[[i]], "'"))
  })
  names(priors) <- labels

  list(common = NULL, terms = priors)
}

.bt_R2_check_random_weights <- function(weights){

  if(is.null(weights)){
    return(NULL)
  }
  check_real(weights, "weights", lower = 0.01, allow_bound = TRUE, check_length = 0, allow_NA = FALSE)
  if(any(!is.finite(weights))){
    stop("The 'weights' argument must be finite.", call. = FALSE)
  }
  labels <- names(weights)
  if(is.null(labels)){
    if(length(weights) != 1L){
      stop("'weights' must be a single concentration or a vector named by the random-effect blocks.", call. = FALSE)
    }
    return(as.numeric(weights))
  }
  if(anyNA(labels) || any(!nzchar(trimws(labels)))){
    stop("The concentrations in 'weights' must all be named by random-effect blocks.", call. = FALSE)
  }
  if(anyDuplicated(trimws(labels))){
    stop("'weights' names each random-effect block once.", call. = FALSE)
  }

  stats::setNames(as.numeric(weights), trimws(labels))
}

# The fixed choices that a budget with a random-effect split cannot combine
# with: dilution, kernel laws, the linked and conditioning
# conventions, and rescaled concentrations (whose full-model total does not
# include the random units).
.bt_R2_check_random_budget <- function(random, model, dilution){

  if(is.null(random)){
    return(invisible(NULL))
  }
  if(!inherits(random, "R2_random")){
    .bt_R2_stop("'random' must be NULL or a specification from 'R2_random()'.")
  }
  unavailable <- character()
  if(isTRUE(dilution > 0)) unavailable <- c(unavailable, "'dilution'")
  if(!identical(model$law, "exact")) unavailable <- c(unavailable, paste0("the '", model$law, "' kernel law"))
  if(!identical(model$convention, "common")) unavailable <- c(unavailable, paste0("the '", model$convention, "' convention"))
  if(!identical(model$concentration, "inherited")) unavailable <- c(unavailable, "concentration = \"fixed_total\"")
  if(length(unavailable) > 0L){
    .bt_R2_unavailable(paste0(
      "An R-squared budget with a random-effect split ('random') is available only with the exact law, ",
      "the common convention, inherited concentrations, and without dilution; it cannot use ",
      paste(unavailable, collapse = ", "), "."),
      class = "BayesTools_R2_random_unavailable")
  }

  invisible(NULL)
}


# ---------------------------------------------------------------------------
# The tree of a formula: units and random children

# The budgets of a formula with random effects: every budget needs a
# random-effect split, and only one budget can own the random effects.
.bt_R2_random_owner <- function(budgets){

  with_random <- names(budgets)[vapply(budgets, function(budget) !is.null(budget$random), logical(1))]
  without <- setdiff(names(budgets), with_random)
  if(length(without) > 0L){
    .bt_R2_unavailable(paste0(
      "R-squared budget priors are unavailable in formulas with random effects unless the budget allocates ",
      "the random-effect variance, prior_R2(random = R2_random()); budget",
      if(length(without) > 1L) "s ", " ", paste0("'", without, "'", collapse = ", "), " ha",
      if(length(without) > 1L) "ve" else "s", " no 'random'."))
  }
  if(length(with_random) > 1L){
    .bt_R2_unavailable(paste0(
      "Only one R-squared budget of a formula can own its random effects; the budgets ",
      paste0("'", with_random, "'", collapse = ", "), " all declare 'random'."),
      class = "BayesTools_R2_random_unavailable")
  }

  with_random
}

# Resolves the units and random children of the budget 'budget' from the
# parsed random-effect terms of the formula, before the budget binds its
# terms. 'model_terms' are the fixed-effect terms of the formula (labels with
# ':'), 'prior_list' the formula prior list with the user priors. Refuses the
# blocks that cannot have their SDs resolved by unit.
.bt_R2_random_tree <- function(budget, random_effects, prior_random, model_terms, prior_list, data){

  fixed_terms <- setdiff(model_terms, "intercept")
  fixed_keys <- .bt_R2_term_key(fixed_terms)
  budget_keys <- .bt_R2_term_key(budget$terms)
  in_budget <- fixed_keys %in% budget_keys
  excluded <- in_budget & vapply(fixed_terms, function(term){
    term %in% names(prior_list) && .bt_R2_is_exclusion_prior(prior_list[[term]])
  }, logical(1))
  owned_fixed <- fixed_keys[in_budget & !excluded]
  block_names <- vapply(random_effects, `[[`, character(1), "block_name")
  # labels that the split reserves in every role: the random-intercept unit,
  # and the marginal R-squared, the parameter '<parameter>_<budget>_marginal'
  # of the fit, which the coefficient of a term of that name would duplicate
  # (random slopes also cannot use 'intercept'; checked below)
  reserved <- .bt_R2_random_reserved(budget$name)
  taken <- c(fixed_terms, setdiff(names(prior_list), c("intercept", fixed_terms)))
  if(any(.bt_R2_term_key(taken) %in% .bt_R2_term_key(reserved$any))){
    .bt_R2_stop(paste0("The formula term '", taken[.bt_R2_term_key(taken) %in% .bt_R2_term_key(reserved$any)][[1L]],
      "' uses a label that the R-squared budget '", budget$name, "' reserves for its random-effect split (",
      paste0("'", reserved$any, "'", collapse = ", "), "); rename the term or the budget entry."))
  }

  units <- list()
  add_child <- function(key, label, kind, block, block_key){
    if(is.null(units[[key]])){
      units[[key]] <<- list(key = key, label = label, kind = kind, children = list())
    }
    units[[key]]$children[[length(units[[key]]$children) + 1L]] <<- list(block = block, key = block_key)
  }
  blocks <- list()
  for(random_term in random_effects){
    block <- random_term$block_name
    structure <- .bt_random_term_structure(random_term, prior_random)
    indexed <- structure %in% c("cs", "hcs", "ar1", "har", "car")
    if(indexed && !is.null(random_term$group_covariance)){
      .bt_R2_unavailable(paste0(
        "A known between-group covariance is unavailable for the structured block '", block,
        "'. Use an id(), diag() or us() block for this covariance."),
        class = "BayesTools_R2_random_unavailable")
    }
    block_terms <- stats::terms(random_term$term_formula)
    has_intercept <- !indexed && attr(block_terms, "intercept") == 1
    labels <- if(identical(structure, "car")){
      # Time is an index for CAR, distinct from a fixed linear trend.
      paste0("car(", .bt_random_effect_car_time_variable(block_terms), ")")
    }else if(indexed){
      index <- .bt_random_effect_structured_index_variables(random_term$term_formula, structure)
      paste(index, collapse = ":")
    }else attr(block_terms, "term.labels")
    if(isTRUE(.bt_random_effect_homogeneous_sd(random_term, structure)) && (length(labels) + has_intercept) > 1L){
      .bt_R2_unavailable(paste0(
        "The R-squared budget '", budget$name, "' cannot own the random-effect block '", block,
        "', whose single shared SD spans the terms ",
        paste0("'", c(if(has_intercept) "intercept", labels), "'", collapse = ", "),
        ", which belong to different units of the budget. Use a diag() or us() block, or one block per term."),
        class = "BayesTools_R2_random_unavailable")
    }
    if(!is.null(prior_random)){
      block_prior <- .bt_random_prior_for_block(prior_random, block)
      declared <- c(
        if(!is.null(block_prior$sd)) "an SD prior ('sd')",
        if(!is.null(block_prior$covariance$sd)) "an SD prior ('covariance$sd')",
        if(!is.null(block_prior$terms)) "term-specific SD priors ('terms')",
        if(!is.null(block_prior$sd_source)) "an SD source ('sd_source')"
      )
      if(length(declared) > 0L){
        .bt_R2_unavailable(paste0(
          "The random-effect SDs of block '", block, "' belong to the R-squared budget '", budget$name,
          "', so 'prior_random' cannot also give it ", paste(declared, collapse = ", "),
          "; remove ", if(length(declared) > 1L) "them" else "it", " from 'prior_random'."),
          class = "BayesTools_R2_random_unavailable")
      }
      if(identical(.bt_random_effect_parameterization_requested(block_prior), "centered")){
        .bt_R2_unavailable(paste0(
          "The centered parameterization is unavailable for the random-effect block '", block,
          "' whose SDs belong to the R-squared budget '", budget$name,
          "'; use \"noncentered\" (the default), \"mean_centered\", or \"auto\" (noncentered for such blocks)."),
          class = "BayesTools_R2_random_unavailable")
      }
    }
    block_units <- character()
    if(has_intercept){
      add_child(.bt_R2_random_intercept_key, .bt_R2_random_intercept_unit, "intercept", block, "intercept")
      block_units[["intercept"]] <- .bt_R2_random_intercept_key
    }
    for(label in labels){
      key <- .bt_R2_term_key(label)
      if(key %in% .bt_R2_term_key(reserved$slope)){
        .bt_R2_stop(paste0("The random slope '", label, "' in block '", block, "' uses a label that the R-squared ",
          "budget '", budget$name, "' reserves for its random-effect split (",
          paste0("'", reserved$slope, "'", collapse = ", "), "); rename the predictor."))
      }
      position <- match(key, fixed_keys)
      if(!is.na(position) && !in_budget[[position]]){
        .bt_R2_unavailable(paste0(
          "The random slope of '", label, "' in block '", block, "' belongs to the fixed-effect term '",
          fixed_terms[[position]], "', which is not a term of the R-squared budget '", budget$name,
          "' that owns the random effects. Remove the term's own prior so that the budget owns it."),
          class = "BayesTools_R2_random_unavailable")
      }
      if(!is.na(position) && !excluded[[position]]){
        add_child(key, fixed_terms[[position]], "term", block, key)
      }else{
        # a slope without a fixed part: its own unit, labelled as the budget
        # declares an excluded term, or as the block writes the slope
        unit_label <- if(!is.na(position)) fixed_terms[[position]] else label
        add_child(key, if(is.null(units[[key]])) unit_label else units[[key]]$label,
                  if(!is.na(position)) "excluded" else "random_only", block, key)
      }
      block_units[[key]] <- key
      if(structure %in% c("hcs", "har")){
        levels <- .bt_random_effect_structured_index_resolve(data, index)$labels
        if(length(levels) > 1L){
          child <- length(units[[key]]$children)
          units[[key]]$children[[child]]$levels <- levels
        }
      }
    }
    blocks[[block]] <- list(block = block, intercept = has_intercept, units = block_units)
  }

  # the fixed-share and children-weight nodes that the split generates
  # (.bt_R2_random_bind_units()) must not be named like a formula term; this
  # is checked here, before the formula's generic checks of its term labels
  generated <- unlist(lapply(units, function(unit){
    c(if(identical(unit$kind, "term")) .bt_R2_fixed_share_entry(budget$name, unit$label),
      if(length(unit$children) > 1L) .bt_R2_children_entry(budget$name, unit$label))
  }), use.names = FALSE)
  clash <- generated[generated %in% gsub(":", "__xXx__", taken, fixed = TRUE)]
  if(length(clash) > 0L){
    .bt_R2_stop(paste0("The formula term '", gsub("__xXx__", ":", clash[[1L]], fixed = TRUE), "' is named like a node ",
      "that the R-squared budget '", budget$name, "' generates for its random-effect split; rename the term or ",
      "the budget entry."))
  }

  # the concentrations of the children of each unit
  weights <- budget$random$weights
  if(!is.null(names(weights))){
    unknown <- setdiff(names(weights), block_names)
    missing <- setdiff(block_names, names(weights))
    if(length(unknown) > 0L || length(missing) > 0L){
      .bt_R2_stop(paste0("The concentrations in 'weights' of the R-squared budget '", budget$name,
        "' must name every random-effect block of the formula once; blocks: ",
        paste0("'", block_names, "'", collapse = ", "), "; names: ",
        paste0("'", names(weights), "'", collapse = ", "), "."))
    }
  }
  for(key in names(units)){
    units[[key]]$weights <- vapply(units[[key]]$children, function(child){
      if(is.null(weights)) 1 else if(is.null(names(weights))) weights else unname(weights[[child$block]])
    }, numeric(1))
  }

  # the fixed shares of the budget terms with children
  fixed_share <- budget$random$fixed_share
  if(!is.null(fixed_share$terms)){
    share_keys <- .bt_R2_term_key(names(fixed_share$terms))
    unknown <- names(fixed_share$terms)[!share_keys %in% budget_keys]
    if(length(unknown) > 0L){
      .bt_R2_stop(paste0("'fixed_share' of the R-squared budget '", budget$name, "' names terms that are not ",
        "terms of the budget: ", paste0("'", unknown, "'", collapse = ", "), "."))
    }
  }
  for(key in names(units)){
    if(!identical(units[[key]]$kind, "term")){
      next
    }
    units[[key]]$fixed_share <- if(!is.null(fixed_share$common)){
      fixed_share$common
    }else{
      position <- match(key, .bt_R2_term_key(names(fixed_share$terms)))
      if(is.na(position)) prior("beta", list(alpha = 1, beta = 1)) else fixed_share$terms[[position]]
    }
  }

  list(units = units, blocks = blocks, owned_fixed = owned_fixed)
}

# The concentrations of the units of a budget with a random-effect split that
# have no fixed part (the random intercept and slopes without a fixed part),
# from its allocation: 1 without concentrations, the single concentration, or
# the concentration named by the unit. Named concentrations, like those of a
# budget without a split, describe the full candidate model: they must name
# every term of the budget (also a term that this formula lacks or excludes,
# whose concentration is then unused) and every resolved random unit, each
# once, and nothing else. Checked for every budget with a split, also without
# any unit in the formula, since R2_dirichlet() names are not checked against
# the terms when the budget is resolved.
.bt_R2_random_unit_alpha <- function(budget, random_labels){

  alpha <- budget$allocation$alpha
  if(is.null(alpha)){
    return(rep(1, length(random_labels)))
  }
  labels <- names(alpha)
  if(is.null(labels) && length(alpha) == 1L){
    return(rep(as.numeric(alpha), length(random_labels)))
  }
  if(is.null(labels)){
    if(length(random_labels) > 0L){
      .bt_R2_stop(paste0("The R-squared budget '", budget$name, "' allocates random-effect units (",
        paste0("'", random_labels, "'", collapse = ", "), "); name the concentrations of 'allocation' by its units."))
    }
    return(numeric())
  }
  keys <- .bt_R2_term_key(trimws(labels))
  unit_keys <- .bt_R2_term_key(c(budget$terms, random_labels))
  unknown <- labels[!keys %in% unit_keys]
  missing <- c(budget$terms, random_labels)[!unit_keys %in% keys]
  if(length(unknown) > 0L || length(missing) > 0L){
    .bt_R2_stop(paste0("The concentrations of 'allocation' must be named by the units of the R-squared budget '",
      budget$name, "', each once: its terms (also those that this formula lacks or excludes) and its random units; ",
      "units: ", paste0("'", c(budget$terms, random_labels), "'", collapse = ", "),
      "; names: ", paste0("'", labels, "'", collapse = ", "), "."))
  }

  as.numeric(alpha[match(.bt_R2_term_key(random_labels), keys)])
}


# ---------------------------------------------------------------------------
# Variance source

# The variance that the budget allocates: the record of its JAGS expression and
# its R evaluator. The default source is the signal-to-noise ratio
# W = r / (1 - r) of the total R-squared r, in squared residual-SD units; the
# source of a budget declared with total = parameter_source("tau") is the
# square of that SD parameter of the model (R/priors-R2-source.R), whose prior
# JAGS_fit() records in the source ('prior') once it has checked it.
.bt_R2_variance_source <- function(total_name){

  list(kind = "R2_total", total_name = total_name)
}

.bt_R2_variance_source_parameter <- function(name, prior = NULL){

  source <- list(kind = "parameter", name = name)
  if(!is.null(prior)){
    source$prior <- prior
  }
  source
}

# The variance source of a bound term prior, or of the spec of its node: the
# external source it records, else the budget's total.
.bt_R2_term_variance_source <- function(prior){

  if(!is.null(prior$variance_source)) prior$variance_source else .bt_R2_variance_source(prior$total_name)
}

.bt_R2_variance_source_dependencies <- function(source){

  switch(source$kind, R2_total = source$total_name, parameter = source$name,
         stop("Internal R-squared variance source '", source$kind, "' is unknown.", call. = FALSE))
}

# 'open' (a JAGS expression of the open flag of the unit that reads the
# variance; "1" when it is always open) guards the ratio r / (1 - r) where the
# unit is closed: there the unit holds no variance, so r / (1 - r + 1) is
# multiplied by its zero allocation and a total that rounds to 1 in such a
# draw is never divided by zero (an open unit with r = 1 is an invalid state).
.bt_R2_variance_source_emit <- function(source, open = "1"){

  switch(source$kind,
         R2_total = if(identical(open, "1")){
           paste0(source$total_name, " / (1 - ", source$total_name, ")")
         }else{
           paste0(source$total_name, " / (1 - ", source$total_name, " + ", .bt_R2_zero_guard_syntax(paste0("(", open, ")")), ")")
         },
         parameter = paste0("pow(", source$name, ", 2)"),
         stop("Internal R-squared variance source '", source$kind, "' is unknown.", call. = FALSE))
}

# The constant priors that a source supplies to lookups: the recorded prior of
# an external source that is a point (named by the source), else none.
.bt_R2_variance_source_constants <- function(source){

  if(identical(source$kind, "parameter") && !is.null(source$prior) && is.prior.point(source$prior)){
    return(stats::setNames(list(source$prior), source$name))
  }
  list()
}

# The values of the source on the draws of a lookup (NULL when unavailable).
# With 'open' (a logical matrix: the open flags of the units that read the
# variance, one row per draw) a total of 1 is valid in the draws where every
# such unit is closed, which hold no variance: the value there is 0 (the twin
# of the guarded JAGS expression, .bt_R2_variance_source_emit()).
.bt_R2_variance_source_values <- function(source, lookup, open = NULL){

  switch(source$kind,
    R2_total = {
      total <- .bt_deterministic_lookup_value(lookup, source$total_name)
      if(is.null(total)){
        return(NULL)
      }
      closed <- if(is.null(open)) rep(FALSE, length(total)) else rowSums(open) == 0
      if(any(!is.finite(total)) || any(total < 0 | total > 1) || any(total == 1 & !closed)){
        .bt_R2_stop_state(if(is.null(open)) "R-squared budget totals must lie in [0, 1)." else
          "R-squared budget totals must lie in [0, 1), or equal 1 only where every unit of the term is closed.")
      }
      ifelse(total == 1, 0, total / (1 - total))
    },
    parameter = {
      constants <- .bt_R2_variance_source_constants(source)
      if(length(constants) > 0L && !source$name %in% colnames(lookup$draws)){
        lookup$prior_list[names(constants)] <- constants
      }
      tau <- .bt_deterministic_lookup_value(lookup, source$name)
      if(is.null(tau)){
        return(NULL)
      }
      if(any(!is.finite(tau)) || any(tau < 0)){
        .bt_R2_stop_state(paste0("The total SD '", source$name, "' of an R-squared budget must be finite and nonnegative."))
      }
      tau^2
    },
    stop("Internal R-squared variance source '", source$kind, "' is unknown.", call. = FALSE))
}


# ---------------------------------------------------------------------------
# Binding

# The random units of a bound budget: their labels, after the fixed terms.
.bt_R2_random_unit_labels <- function(tree){

  if(is.null(tree)){
    return(character())
  }
  kinds <- vapply(tree$units, `[[`, character(1), "kind")
  labels <- vapply(tree$units, `[[`, character(1), "label")
  # the random intercept first, then the slopes without a fixed part
  unname(c(labels[kinds == "intercept"], labels[kinds %in% c("random_only", "excluded")]))
}

# Node names of the fixed share of a term and of the children weights of a
# unit (prior-list names before the parameter prefix).
.bt_R2_fixed_share_entry <- function(budget_name, term){
  paste0(budget_name, "_fixed_share_", gsub(":", "__xXx__", term, fixed = TRUE))
}
.bt_R2_children_entry <- function(budget_name, unit_label){
  unit_label <- sub("^car\\((.*)\\)$", "car__\\1", unit_label)
  paste0(budget_name, "_children_", gsub(":", "__xXx__", unit_label, fixed = TRUE))
}

# Adds the fixed-share and children-weight priors of a budget with a split to
# the formula prior list, and returns the per-unit records that the
# coefficient nodes and the owned blocks read. 'unit_term' are the allocation
# units (prior-list names of the fixed terms, then the random unit labels).
.bt_R2_random_bind_units <- function(prior_list, budget, parameter, unit_term){

  tree <- budget$random_tree
  records <- list()
  for(unit in tree$units){
    entry_key <- if(identical(unit$kind, "term")) gsub(":", "__xXx__", unit$label, fixed = TRUE) else unit$label
    position <- match(entry_key, unit_term)
    if(is.na(position)){
      stop("Internal R-squared random-effect unit '", unit$label, "' has no allocation unit.", call. = FALSE)
    }
    record <- list(
      key = unit$key, label = gsub("__xXx__", ":", unit$label, fixed = TRUE), kind = unit$kind, unit = position,
      fixed_share_name = NULL, fixed_share_prior = NULL,
      children_name = NULL, children = unit$children, n_children = length(unit$children)
    )
    if(identical(unit$kind, "term")){
      entry <- .bt_R2_fixed_share_entry(budget$name, unit$label)
      if(entry %in% names(prior_list)){
        .bt_R2_stop(paste0("The fixed-share node of the R-squared budget '", budget$name, "' clashes with '", entry,
          "' of the formula prior list; rename the budget."))
      }
      share_prior <- unit$fixed_share
      attr(share_prior, "R2_budget") <- list(name = budget$name, role = "fixed_share", law = budget$law,
                                             term = record$label)
      prior_list[[entry]] <- share_prior
      record$fixed_share_name <- paste0(parameter, "_", entry)
      record$fixed_share_prior <- unit$fixed_share
    }
    if(record$n_children > 1L){
      entry <- .bt_R2_children_entry(budget$name, unit$label)
      if(entry %in% names(prior_list)){
        .bt_R2_stop(paste0("The children-weight node of the R-squared budget '", budget$name, "' clashes with '",
          entry, "' of the formula prior list; rename the budget."))
      }
      children_prior <- .bt_R2_dirichlet_prior(unit$weights)
      attr(children_prior, "R2_budget") <- list(name = budget$name, role = "children", law = budget$law,
        term = record$label, units = vapply(unit$children, `[[`, character(1), "block"))
      prior_list[[entry]] <- children_prior
      record$children_name <- paste0(parameter, "_", entry)
    }
    # Each heterogeneous structured block is one child, hence has one
    # inclusion gate. Its separate SDs divide its variance over the levels.
    for(child in unit$children){
      if(is.null(child$levels)) next
      entry <- paste0(budget$name, "_levels_", child$block)
      if(entry %in% names(prior_list)){
        .bt_R2_stop(paste0("The level weights of the R-squared budget '", budget$name,
          "' clash with '", entry, "' of the formula prior list. Rename the budget or the block."))
      }
      K <- length(child$levels)
      weights <- .bt_R2_dirichlet_prior(rep(1, K))
      label <- paste(record$label, "|", child$block)
      attr(weights, "R2_budget") <- list(name = budget$name, role = "children", law = budget$law,
                                         term = label, units = child$levels)
      prior_list[[entry]] <- weights
      record$level_weights[[child$block]] <- list(
        entry = entry, label = label, children_name = paste0(parameter, "_", entry),
        children = lapply(child$levels, function(level) list(block = level)),
        n_children = K, alpha = weights$parameters$alpha)
    }
    records[[unit$key]] <- record
  }

  list(prior_list = prior_list, records = records)
}

# The catalog, joint sampler and monitor all use the same normalized
# Gamma coordinates for the block shares and any within-block shares.
.bt_R2_random_weight_records <- function(records){
  levels <- unlist(lapply(records, "[[", "level_weights"), recursive = FALSE, use.names = FALSE)
  c(records, levels)
}

# The split record of a budget that the owned blocks read: the variance
# source, the allocation, and for every block the children of its terms; with
# row weights (.bt_R2_formula_weights()) also the weights, which the SD
# specification of a block reads and does not store (.bt_R2_random_sd_spec()).
.bt_R2_random_split_record <- function(budget, parameter, unit_records, n_units, total_name, allocation_name,
                                       weights = NULL){

  blocks <- list()
  for(block in budget$random_tree$blocks){
    children <- list()
    for(block_key in names(block$units)){
      unit <- unit_records[[block$units[[block_key]]]]
      index <- which(vapply(unit$children, function(child){
        identical(child$block, block$block) && identical(child$key, block_key)
      }, logical(1)))
      children[[block_key]] <- list(
        unit = unit$unit, unit_label = unit$label, fixed_share_name = unit$fixed_share_name,
        fixed_share_prior = unit$fixed_share_prior,
        children_name = unit$children_name, child_index = index, n_children = unit$n_children
      )
      children[[block_key]]$levels <- unit$level_weights[[block$block]]
    }
    blocks[[block$block]] <- list(block = block$block, intercept = block$intercept, children = children)
  }

  record <- list(
    budget          = budget$name,
    parameter       = parameter,
    # an external total (R/priors-R2-source.R) has no residual scale: its SDs
    # are in the units of the source
    sigma           = if(is.null(budget$source)) budget$sigma,
    source          = .bt_R2_budget_variance_source(budget, total_name),
    allocation_name = allocation_name,
    n_units         = n_units,
    eta             = if(n_units > 1L) paste0(.JAGS_prior_dirichlet_eta_name(allocation_name), "[", seq_len(n_units), "]") else character(),
    blocks          = blocks
  )
  if(!is.null(weights)){
    record$weights <- weights
  }
  record
}

# The SD binding of a block that a budget owns, before its SD leaves are
# resolved (.bt_R2_random_sd_spec() completes it).
.bt_R2_random_block_binding <- function(split, block_name){

  binding <- .bt_random_sd_binding(
    source = .bt_prior_owned_sd_source(paste0(split$parameter, "_", split$budget)),
    application = "block",
    factors = list(),
    true_allocation = FALSE,
    allocations = list()
  )
  record <- split
  record$blocks <- NULL
  record$block <- split$blocks[[block_name]]
  binding$R2 <- record
  binding
}

# The names that the random-effect split of a budget adds to the model, for
# the model-wide name check of JAGS_fit() (.bt_check_formula_node_clashes()),
# from a JAGS_formula() output: the fixed shares and children weights (entries
# of its prior list, 'listed'), the Gamma coordinates of the children weights
# and the SDs of the owned blocks (JAGS nodes outside the prior list), and the
# marginal R-squared, which is a parameter of the fit but no JAGS node
# ('catalog'). Returns NULL for a formula without a split.
.bt_R2_random_generated_names <- function(output){

  rows <- list()
  add <- function(node, budget, parameter, what, listed = FALSE, catalog = FALSE){
    rows[[length(rows) + 1L]] <<- data.frame(
      node    = node,
      owner   = paste0("the R-squared budget '", budget, "' of formula parameter '", parameter, "' (", what, ")"),
      listed  = listed,
      catalog = catalog,
      stringsAsFactors = FALSE
    )
  }
  for(record in .bt_R2_budget_records(output[["prior_list"]])){
    if(is.null(record$random)){
      next
    }
    if(.bt_R2_random_has_marginal(record)){
      add(.bt_R2_marginal_name(record), record$name, record$parameter, "its marginal R-squared", catalog = TRUE)
    }
    for(unit in .bt_R2_random_weight_records(record$random$records)){
      if(!is.null(unit$fixed_share_name)){
        add(unit$fixed_share_name, record$name, record$parameter, paste0("the fixed share of '", unit$label, "'"),
            listed = TRUE)
      }
      if(!is.null(unit$children_name)){
        add(unit$children_name, record$name, record$parameter, paste0("the children weights of '", unit$label, "'"),
            listed = TRUE)
        add(.JAGS_prior_dirichlet_eta_name(unit$children_name), record$name, record$parameter,
            paste0("the Gamma coordinates of the children weights of '", unit$label, "'"))
      }
    }
  }
  for(random_term in output[["formula_design"]][["random_effects"]]){
    record <- if(.bt_random_effect_is_R2_owned(random_term)) random_term$sd_binding$R2
    if(length(record$leaf_names) > 0L){
      add(record$leaf_names, record$budget, record$parameter,
          paste0("an SD of the random-effect block '", random_term$block_name, "'"))
    }
  }

  do.call(rbind, rows)
}

# Adds the SD bindings of the blocks a budget owns to the binding context.
.bt_R2_random_binding_context <- function(context, split){

  if(is.null(split)){
    return(context)
  }
  for(block_name in names(split$blocks)){
    if(!is.null(context$by_block[[block_name]])){
      .bt_R2_unavailable(paste0("The random-effect SDs of block '", block_name, "' belong to the R-squared budget '",
        split$budget, "' and cannot also be allocated by a random_variance_allocation()."),
        class = "BayesTools_R2_random_unavailable")
    }
    context$by_block[[block_name]] <- .bt_R2_random_block_binding(split, block_name)
  }
  context
}


# ---------------------------------------------------------------------------
# The SDs of an owned block

# Second moment of a child: the sum over its design columns of their mean
# squares over the fitted rows, weighted by the row weights 'weights' of the
# budget (NULL: every row once, the arithmetic of earlier versions).
.bt_R2_random_second_moment <- function(model_matrix, columns, weights = NULL, group_variance = NULL){

  squares <- model_matrix[, columns, drop = FALSE]^2
  if(!is.null(group_variance)) squares <- squares * group_variance
  if(is.null(weights)){
    return(sum(colMeans(squares)))
  }
  sum(colSums(squares * weights)) / sum(weights)
}

# The SD specification of a block whose SDs a budget owns: one deterministic
# SD node per SD leaf, sqrt(W phi_t (1 - lambda_t) omega_tc / m_tc), and the
# effective SDs '<stem>_xRE_STDx[j] = sigma * leaf'. Mirrors the return value
# of .bt_random_effect_sd_spec().
.bt_R2_random_sd_spec <- function(parameter, parameter_suffix, sd_binding, model_matrix,
                                  model_terms, model_terms_type, predictors_type, data,
                                  random_structure, has_intercept, homogeneous_sd,
                                  factor_term_design = NULL){

  record <- sd_binding$R2
  block <- record$block
  n_columns <- ncol(model_matrix)
  # the row weights of the budget enter the second moments only
  weights <- record$weights
  record$weights <- NULL
  group_variance <- record$group_variance
  record$group_variance <- NULL
  if(!is.null(weights) && length(weights) != nrow(model_matrix)){
    stop("Internal error: the row weights of the R-squared budget do not match the rows of random-effect block '",
         block$block, "'.", call. = FALSE)
  }
  leaves <- .bt_random_effect_resolved_sd_leaves(
    parameter = parameter,
    model_matrix = model_matrix,
    model_terms = model_terms,
    model_terms_type = model_terms_type,
    predictors_type = predictors_type,
    data = data,
    random_structure = random_structure,
    has_intercept = has_intercept,
    homogeneous_sd = homogeneous_sd,
    prior_nodes = TRUE,
    factor_term_design = factor_term_design
  )
  terms_indexes <- leaves$terms_indexes
  # the budget key of each column's term
  column_keys <- ifelse(terms_indexes == 0, "intercept",
                        .bt_R2_term_key(gsub("__xXx__", ":", model_terms[pmax(terms_indexes, 1L)], fixed = TRUE)))
  if(random_structure %in% c("cs", "hcs", "ar1", "har", "car")){
    child <- block$children[[1L]]
    column_keys <- rep(names(block$children), n_columns)
    if(!is.null(child$levels)){
      levels <- child$levels
      child$levels <- NULL
      if(levels$n_children != n_columns || leaves$n_leaves != n_columns){
        .bt_R2_stop(paste0("The level weights of block '", block$block, "' do not match its index columns."))
      }
      # Use positions as internal keys. A valid index label can be empty
      # or share the name of a special term such as the intercept.
      column_keys <- paste0("level_", seq_len(n_columns))
      alpha_total <- sum(levels$alpha)
      block$children <- stats::setNames(lapply(seq_len(n_columns), function(j){
        child$level_name <- levels$children_name
        child$level_index <- j
        child$level_weight <- c(levels$alpha[j], alpha_total - levels$alpha[j])
        child
      }), column_keys)
      record$block <- block
    }
  }
  if(!setequal(unique(column_keys), names(block$children))){
    stop("Internal error: the resolved terms of random-effect block '", block$block,
         "' do not match the R-squared budget's random children.", call. = FALSE)
  }
  second_moments <- vapply(names(block$children), function(key){
    .bt_R2_random_second_moment(model_matrix, which(column_keys == key), weights, group_variance)
  }, numeric(1))
  for(key in names(second_moments)){
    if(!is.finite(second_moments[[key]]) || second_moments[[key]] <= 0){
      index <- block$children[[key]]$level_index
      if(!is.null(index)){
        .bt_R2_stop(paste0("Index level '", levels$children[[index]]$block, "' of block '", block$block,
          "' has no positive fitted row proportion. Drop unused levels or check the row weights ",
          "of the R-squared budget '", record$budget, "'."))
      }
      .bt_R2_stop(paste0("The random ", if(identical(key, "intercept")) "intercept" else paste0("slope of '", key, "'"),
        " in block '", block$block, "' has design columns whose second moment is zero on the fitted rows; ",
        "its variance cannot carry a share of the R-squared budget '", record$budget, "'."))
    }
  }

  leaf_key <- vapply(seq_len(leaves$n_leaves), function(leaf){
    keys <- unique(column_keys[leaves$leaf_index_by_column == leaf])
    if(length(keys) != 1L){
      stop("Internal error: an SD of random-effect block '", block$block,
           "' spans several terms of the R-squared budget.", call. = FALSE)
    }
    keys
  }, character(1))
  nodes <- lapply(seq_len(leaves$n_leaves), function(leaf){
    .bt_dnode_R2_random_sd(
      name   = leaves$leaf_names[[leaf]],
      record = record,
      child  = block$children[[leaf_key[[leaf]]]],
      m      = unname(second_moments[[leaf_key[[leaf]]]]),
      block  = block$block
    )
  })
  sd_multiply_by <- if(is.null(record$sigma)) vector("list", n_columns) else rep(list(record$sigma), n_columns)
  syntax <- c(
    vapply(nodes, .bt_deterministic_node_emit, character(1)),
    .bt_random_effect_sd_assignment_syntax(parameter, leaves$leaf_names_by_column, sd_multiply_by = sd_multiply_by)
  )

  binding <- .bt_random_sd_binding(
    sources_by_column = lapply(leaves$leaf_names_by_column, .bt_prior_owned_sd_source),
    application = "column",
    factors_by_column = rep(list(list()), n_columns),
    true_allocation = FALSE,
    allocations = list(),
    sd_component_names = leaves$leaf_names,
    sd_component_terms = leaves$leaf_terms,
    sd_component_index_by_column = leaves$leaf_index_by_column
  )
  record$leaf_names <- leaves$leaf_names
  record$leaf_keys <- leaf_key
  record$second_moments <- second_moments
  binding$R2 <- record

  list(
    terms_indexes = terms_indexes,
    sd_parameter_names = leaves$leaf_names_by_column,
    sd_multiply_by = sd_multiply_by,
    sd_leaves = leaves,
    random_scale_terms = stats::setNames(leaves$leaf_terms, sub(paste0("^", parameter), parameter_suffix, leaves$leaf_names)),
    add_parameters = leaves$leaf_names,
    syntax = syntax,
    prior_list = list(),
    sd_binding = binding
  )
}

# Whether a block's SDs belong to an R-squared budget.
.bt_random_effect_is_R2_owned <- function(random_term){

  is.list(random_term$sd_binding) && !is.null(random_term$sd_binding$R2)
}


# ---------------------------------------------------------------------------
# Node family "R2_random_sd"

.bt_dnode_R2_random_sd <- function(name, record, child, m, block = NA_character_){

  level <- if(!is.null(child$level_name)){
    list(name = child$level_name, index = child$level_index,
         eta = paste0(.JAGS_prior_dirichlet_eta_name(child$level_name), "[", seq_along(record$block$children), "]"))
  }
  if(!is.null(record$split)){
    split <- record$split
    leaf <- which(split$leaves$unit == child$unit & split$leaves$child == child$child_index)
    return(.bt_deterministic_node(
      "R2_random_sd", name, name,
      dependencies = c(split$variable, .bt_R2_split_dependencies(split), level$eta),
      parameter = record$parameter, block = block,
      spec = c(list(split = split, leaf = leaf, m = m), if(!is.null(level)) list(level = level))
    ))
  }
  fixed_share <- child$fixed_share_name
  children_eta <- if(!is.null(child$children_name)){
    paste0(.JAGS_prior_dirichlet_eta_name(child$children_name), "[", seq_len(child$n_children), "]")
  }else{
    character()
  }
  .bt_deterministic_node(
    "R2_random_sd",
    name,
    name,
    dependencies = c(
      .bt_R2_variance_source_dependencies(record$source),
      if(record$n_units > 1L) record$eta,
      fixed_share,
      children_eta, level$eta
    ),
    parameter = record$parameter,
    block = block,
    spec = c(list(
      source          = record$source,
      allocation_name = record$allocation_name,
      n_units         = record$n_units,
      eta             = if(record$n_units > 1L) record$eta else character(),
      unit            = child$unit,
      fixed_share     = fixed_share,
      children_name   = child$children_name,
      children_eta    = children_eta,
      child_index     = child$child_index,
      n_children      = child$n_children,
      m               = m
    ), if(!is.null(level)) list(level = level))
  )
}

.bt_dnode_R2_random_sd_emit <- function(node){

  spec <- node$spec
  level <- if(!is.null(spec$level)) paste0(" * ", spec$level$name, "[", spec$level$index, "]")
  if(!is.null(spec$split)){
    factors <- .bt_R2_split_variance_emit(spec$split, spec$leaf)
    return(paste0(node$node, " <- sqrt(", factors, level, " / ", .JAGS_prior_number(spec$m), ")"))
  }
  factors <- .bt_R2_variance_source_emit(spec$source)
  if(spec$n_units > 1L){
    factors <- paste0(factors, " * ", spec$allocation_name, "[", spec$unit, "]")
  }
  if(!is.null(spec$fixed_share)){
    factors <- paste0(factors, " * (1 - ", spec$fixed_share, ")")
  }
  if(spec$n_children > 1L){
    factors <- paste0(factors, " * ", spec$children_name, "[", spec$child_index, "]")
  }
  paste0(node$node, " <- sqrt(", factors, level, " / ", .JAGS_prior_number(spec$m), ")")
}

# Normalized weights of gamma coordinates 'names' (column 'index', or all
# columns for a level simplex). NULL when a coordinate is unavailable.
.bt_R2_random_eta_weight <- function(lookup, names, index = NULL){

  if(!all(names %in% colnames(lookup$draws))){
    return(NULL)
  }
  eta <- lookup$draws[, names, drop = FALSE]
  eta_sum <- rowSums(eta)
  if(any(!is.finite(eta)) || any(eta < 0) || any(!is.finite(eta_sum)) || any(eta_sum <= 0)){
    .bt_R2_stop_state("R-squared budget allocation gamma coordinates must be finite and nonnegative with positive row sums.")
  }
  if(is.null(index)) eta / eta_sum else eta[, index] / eta_sum
}

.bt_dnode_R2_random_sd_evaluate <- function(node, lookup){

  spec <- node$spec
  level <- if(is.null(spec$level)) 1 else if(!is.null(lookup$level_weights)){
    lookup$level_weights[, spec$level$index]
  }else .bt_R2_random_eta_weight(lookup, spec$level$eta, spec$level$index)
  if(is.null(level)) return(NULL)
  if(!is.null(spec$split)){
    variance <- .bt_R2_split_variance_values(spec$split, spec$leaf, lookup)
    if(is.null(variance)) return(NULL)
    return(sqrt(variance * level / spec$m))
  }
  variance <- .bt_R2_variance_source_values(spec$source, lookup)
  if(is.null(variance)){
    return(NULL)
  }
  if(spec$n_units > 1L){
    # gamma coordinates, never stored normalized weights
    allocation <- .bt_R2_random_eta_weight(lookup, spec$eta, spec$unit)
    if(is.null(allocation)){
      return(NULL)
    }
    variance <- variance * allocation
  }
  if(!is.null(spec$fixed_share)){
    lambda <- .bt_deterministic_lookup_value(lookup, spec$fixed_share)
    if(is.null(lambda)){
      return(NULL)
    }
    if(any(!is.finite(lambda)) || any(lambda < 0 | lambda > 1)){
      .bt_R2_stop_state("R-squared budget fixed shares must lie in [0, 1].")
    }
    variance <- variance * (1 - lambda)
  }
  if(spec$n_children > 1L){
    weight <- .bt_R2_random_eta_weight(lookup, spec$children_eta, spec$child_index)
    if(is.null(weight)){
      return(NULL)
    }
    variance <- variance * weight
  }

  sqrt(variance * level / spec$m)
}

# The budget-owned SD nodes of a random-effect block.
.bt_dnode_R2_random_sd_from_random_term <- function(random_term, parameter = NA_character_){

  record <- random_term$sd_binding$R2
  if(is.null(record) || is.null(record$leaf_names)){
    return(list())
  }
  lapply(seq_along(record$leaf_names), function(leaf){
    key <- record$leaf_keys[[leaf]]
    .bt_dnode_R2_random_sd(
      name   = record$leaf_names[[leaf]],
      record = record,
      child  = record$block$children[[key]],
      m      = unname(record$second_moments[[key]]),
      block  = random_term$block_name
    )
  })
}

# SD draws (draws x columns, the SD parameters without the multiplier) of an
# owned block from draws of the budget coordinates: 'posterior' a draws matrix
# (or one bridge row) and 'prior_list' the formula priors (point priors of
# fixed shares). NULL when a coordinate is unavailable.
.bt_R2_random_sd_draws <- function(random_term, posterior, prior_list){

  nodes <- .bt_dnode_R2_random_sd_from_random_term(random_term)
  if(length(nodes) == 0L){
    return(NULL)
  }
  lookup <- .bt_deterministic_lookup(posterior, .bt_R2_random_lookup_priors(random_term, prior_list))
  .bt_R2_random_block_sd_values(nodes, lookup, random_term$sd_binding$sd_component_index_by_column)
}

# All level SDs in this one block read the same simplex. Normalize its
# primitive gamma columns once per set of draws, also for bridge rows.
.bt_R2_random_block_sd_values <- function(nodes, lookup, index){

  level <- nodes[[1L]]$spec$level
  if(!is.null(level)){
    lookup$level_weights <- .bt_R2_random_eta_weight(lookup, level$eta)
    if(is.null(lookup$level_weights)) return(NULL)
  }
  values <- lapply(nodes, .bt_deterministic_node_evaluate, lookup = lookup)
  if(any(vapply(values, is.null, logical(1)))){
    return(NULL)
  }
  leaves <- do.call(cbind, values)
  leaves[, index, drop = FALSE]
}

# The prior list of the lookups of an owned block: 'prior_list' with the
# constant of an external source that is a point prior when the list lacks it
# (a formula prior list does not hold the model's priors).
.bt_R2_random_lookup_priors <- function(random_term, prior_list){

  constants <- .bt_R2_variance_source_constants(random_term$sd_binding$R2$source)
  missing <- setdiff(names(constants), names(prior_list))
  if(length(missing) > 0L){
    prior_list <- c(prior_list, constants[missing])
  }
  prior_list
}

# The parameterization of a block whose SDs a budget owns: noncentered or
# mean-centered; "auto" resolves to noncentered, and "centered" is refused.
# A mean-centered block needs SDs that cannot be exactly zero, so an explicit
# request on a block with a fixed share of its terms that is a point at one,
# or whose budget's external total has a point prior at zero in the priors of
# the model's parameters ('model_prior_list', JAGS_fit()), is refused; under
# the top-level default of prior_random() ('mean_centering_default') such a
# block is noncentered (.bt_R2_random_mean_centering_reason()).
.bt_R2_random_block_parameterization <- function(block_prior, sd_binding, compile_mode,
                                                 mean_centering_default = FALSE,
                                                 model_prior_list = NULL){

  record <- sd_binding$R2
  requested <- .bt_random_effect_parameterization_requested(block_prior)
  if(identical(requested, "auto")){
    block_prior$parameterization <- "noncentered"
  }else if(identical(requested, "centered")){
    .bt_R2_unavailable(paste0(
      "The centered parameterization is unavailable for the random-effect block '", record$block$block,
      "' whose SDs belong to the R-squared budget '", record$budget,
      "'; use \"noncentered\" (the default), \"mean_centered\", or \"auto\" (noncentered for such blocks)."),
      class = "BayesTools_R2_random_unavailable")
  }else if(identical(requested, "mean_centered") && identical(compile_mode, "sampled") &&
           !isTRUE(mean_centering_default)){
    reason <- .bt_R2_random_mean_centering_reason(sd_binding, model_prior_list)
    if(!is.null(reason)){
      .bt_R2_unavailable(paste0(
        "The mean-centered parameterization is unavailable for the random-effect block '", record$block$block,
        "': ", reason, ". Use the noncentered parameterization."),
        class = "BayesTools_R2_random_unavailable")
    }
  }

  block_prior
}

# Why an owned block cannot be mean-centered, or NULL: a fixed share of one of
# its terms is a point at one, so its SD is exactly zero, or the external
# total of its budget has a point prior at zero among the priors of the
# model's parameters ('model_prior_list'; .bt_R2_source_zero_reason()).
.bt_R2_random_mean_centering_reason <- function(sd_binding, model_prior_list = NULL){

  if(!is.null(sd_binding$R2$split)){
    return("the R-squared budget has leaf gates or a restricted set of leaves")
  }
  children <- sd_binding$R2$block$children
  zero <- vapply(children, function(child){
    prior <- child$fixed_share_prior
    !is.null(prior) && is.prior.point(prior) && prior$parameters[["location"]] == 1
  }, logical(1))
  if(!any(zero)){
    source <- sd_binding$R2$source
    if(!identical(source$kind, "parameter")){
      return(NULL)
    }
    return(.bt_R2_source_zero_reason(sd_binding$R2, model_prior_list[[source$name]]))
  }
  paste0("the fixed share of ", paste0("'", vapply(children[zero], `[[`, character(1), "unit_label"),
    "'", collapse = ", "), " is fixed at one, so its random-effect SD is exactly zero")
}

# The SD evaluator of an owned block for bridge sampling and the
# marginal-likelihood parameters (.bt_JAGS_bridge_compile_random_sd_evaluator()):
# a function of a posterior row (or draws matrix) and the natural scalar state
# 'parameters' that returns the SD parameters of the block's columns. The
# scalar coordinates (the budget total, the fixed shares) are read from
# 'parameters' when supplied there, else from the row; the gamma coordinates
# from the row.
.bt_R2_random_compile_sd_evaluator <- function(random_term, prior_list, posterior_names = NULL){

  nodes <- .bt_dnode_R2_random_sd_from_random_term(random_term)
  index <- random_term$sd_binding$sd_component_index_by_column
  prior_list <- .bt_R2_random_lookup_priors(random_term, prior_list)
  dependencies <- unique(unlist(lapply(nodes, `[[`, "dependencies"), use.names = FALSE))
  scalars <- dependencies[!grepl("[", dependencies, fixed = TRUE)]
  gammas <- setdiff(dependencies, scalars)
  scalar_evaluators <- lapply(scalars, .bt_JAGS_bridge_compile_parameter_draw_evaluator,
                              prior_list = prior_list, posterior_names = posterior_names)

  evaluate <- function(posterior, parameters = NULL, prefer_weights = FALSE){

    posterior <- as.matrix(posterior)
    if(!all(gammas %in% colnames(posterior))){
      return(NULL)
    }
    draws <- posterior[, gammas, drop = FALSE]
    for(i in seq_along(scalars)){
      values <- scalar_evaluators[[i]](posterior, parameters)
      if(is.null(values)){
        return(NULL)
      }
      draws <- cbind(draws, values)
      colnames(draws)[ncol(draws)] <- scalars[[i]]
    }
    lookup <- .bt_deterministic_lookup(draws, prior_list)
    values <- .bt_R2_random_block_sd_values(nodes, lookup, index)
    if(!is.null(values)) unname(values)
  }

  list(evaluate = evaluate, coordinates = dependencies)
}

# Draws of a fixed share from its prior (a Beta prior or a point), as a
# one-column matrix named 'name'.
.bt_R2_fixed_share_rng <- function(prior, n, name){

  values <- if(is.prior.point(prior)){
    rep(prior$parameters[["location"]], n)
  }else{
    stats::rbeta(n, prior$parameters[["alpha"]], prior$parameters[["beta"]])
  }
  matrix(values, ncol = 1L, dimnames = list(NULL, name))
}

# The prior laws of the coefficients of a fixed-effect term with random
# children are unavailable in stage 1: their variance W phi_t lambda_t also
# depends on the fixed share, which the deterministic quadrature of the budget
# does not integrate. Draws (rng()) remain available. Those of a budget whose
# total is an external SD are unavailable too (R/priors-R2-source.R).
.bt_R2_random_term_law_unavailable <- function(prior){

  .bt_R2_source_term_law_unavailable(prior)
  if(is.null(prior$fixed_share_name)){
    return(invisible(TRUE))
  }
  .bt_R2_unavailable(paste0(
    "The prior distribution of the coefficients of the R-squared budget term '",
    gsub("__xXx__", ":", prior$term, fixed = TRUE), "' is unavailable: the term has random slopes, so its ",
    "variance is split by its fixed share. Use rng() for prior draws."),
    class = "BayesTools_R2_density_unavailable")
}

# Whether a formula prior is a fixed share or a children-weight prior of a
# budget's random-effect split (including a fixed share that is a point).
.bt_R2_is_split_prior <- function(prior){

  isTRUE(attr(prior, "R2_budget", exact = TRUE)$role %in% c("fixed_share", "children"))
}

# Joint prior draws of the fixed shares and the children weights (normalized
# and gamma coordinates) of the random-effect split of the budget whose total
# is 'total_name' (a matrix without columns for a budget without a split).
.bt_R2_random_registry_draws <- function(prior_list, total_name, n, split = NULL){

  if(is.null(split)) split <- .bt_R2_budget_attribute(prior_list, total_name)$random
  out <- matrix(numeric(), nrow = n, ncol = 0L)
  for(record in .bt_R2_random_weight_records(split$records)){
    if(!is.null(record$fixed_share_name)){
      out <- cbind(out, .bt_R2_fixed_share_rng(record$fixed_share_prior, n, record$fixed_share_name))
    }
    if(!is.null(record$children_name)){
      alpha <- if(!is.null(record$alpha)) record$alpha else if(is.null(prior_list)){
        split$children_alpha[[record$key]]
      }else prior_list[[record$children_name]]$parameters[["alpha"]]
      gammas <- matrix(vapply(alpha, function(a) stats::rgamma(n, shape = a), numeric(n)), nrow = n)
      weights <- gammas / rowSums(gammas)
      colnames(weights) <- paste0(record$children_name, "[", seq_along(alpha), "]")
      colnames(gammas) <- paste0(.JAGS_prior_dirichlet_eta_name(record$children_name), "[", seq_along(alpha), "]")
      out <- cbind(out, weights, gammas)
    }
  }
  out
}


# ---------------------------------------------------------------------------
# Catalog quantities of a random-effect split (R/JAGS-R2-catalog.R)
#
# The weight of a random child, '<children node>[<block>]' displayed as
# '<name>[weight: <unit>, <block>]', is the normalized gamma coordinate of the
# children weights (an "R2_share" quantity of that simplex, with the Beta
# marginal of its Dirichlet as its prior law). The marginal R-squared,
# '<total>_marginal' displayed as '<name>{marginal}', is
# r * sum_u phi_u lambda_u, with lambda_u the fixed share of a term with random
# children, 1 for a term without them, and 0 for a random unit; its prior law
# is unavailable.

.bt_R2_random_children_columns <- function(record){

  unlist(lapply(.bt_R2_random_weight_records(record$random$records), function(unit){
    if(!is.null(unit$children_name)) paste0(unit$children_name, "[", seq_len(unit$n_children), "]")
  }), use.names = FALSE)
}

.bt_R2_random_children_eta <- function(unit){

  paste0(.JAGS_prior_dirichlet_eta_name(unit$children_name), "[", seq_len(unit$n_children), "]")
}

.bt_R2_weight_name <- function(unit, block){
  paste0(unit$children_name, "[", block, "]")
}

.bt_R2_weight_label_parts <- function(record, unit, block){

  .bt_label_parts(
    components        = paste0(record$name, "[weight: ", unit$label, ", ", block, "]"),
    formula_parameter = record$parameter,
    selector          = .bt_R2_weight_name(unit, block)
  )
}

.bt_R2_marginal_name <- function(record){
  paste0(record$total_name, "_marginal")
}

.bt_R2_marginal_label_parts <- function(record){

  .bt_label_parts(
    components        = paste0(record$name, "{marginal}"),
    formula_parameter = record$parameter,
    selector          = .bt_R2_marginal_name(record)
  )
}

# Every split has a marginal R-squared, unless its total is an external SD
# (R/priors-R2-source.R), which defines no R-squared; without fixed-effect
# terms it is a structural zero.
.bt_R2_random_has_marginal <- function(record){

  !is.null(record$random) && !.bt_R2_record_external(record)
}
.bt_R2_random_marginal_is_zero <- function(record){

  if(!is.null(record$core$split)){
    leaves <- record$core$split$leaves
    return(!any(leaves$active & leaves$child == 0L))
  }
  length(record$terms) == 0L
}

# The stochastic fixed shares of a split (a point is a constant of the prior
# list).
.bt_R2_random_fixed_share_names <- function(record, prior_list){

  names <- unlist(lapply(record$random$records, `[[`, "fixed_share_name"), use.names = FALSE)
  names[!vapply(names, function(name) is.prior.point(prior_list[[name]]), logical(1))]
}

# The coordinates the marginal R-squared of a record reads.
.bt_R2_random_marginal_dependencies <- function(record, prior_list){

  if(!is.null(record$core$split)) return(c(record$total_name, .bt_R2_split_dependencies(record$core$split)))
  c(record$total_name, record$gamma_coordinates, .bt_R2_random_fixed_share_names(record, prior_list))
}

# The coordinates the split quantities of the estimates table read.
.bt_R2_random_split_sources <- function(record, prior_list){

  unique(c(
    if(.bt_R2_random_has_marginal(record)) .bt_R2_random_marginal_dependencies(record, prior_list),
    unlist(lapply(.bt_R2_random_weight_records(record$random$records), function(unit){
      if(!is.null(unit$children_name)) .bt_R2_random_children_eta(unit)
    }), use.names = FALSE)
  ))
}

# The draws of the marginal R-squared of a record.
.bt_R2_random_marginal_values <- function(record, samples, prior_list){

  .bt_R2_require_columns(samples, .bt_R2_random_marginal_dependencies(record, prior_list))
  total <- as.numeric(samples[, record$total_name])
  if(!is.null(record$core$split)){
    split <- record$core$split
    share <- .bt_R2_split_values(split, samples)$share
    return(total * rowSums(share[, split$leaves$child == 0L, drop = FALSE]))
  }
  if(record$n_units > 1L){
    eta <- samples[, record$gamma_coordinates, drop = FALSE]
    phi <- eta / rowSums(eta)
  }else{
    phi <- matrix(1, nrow(samples), 1L)
  }
  # lambda of every unit: 1 for a term without children, its fixed share for
  # a term with children, 0 for a random unit
  lambda <- matrix(1, nrow(samples), record$n_units)
  for(unit in record$random$records){
    if(!identical(unit$kind, "term")){
      lambda[, unit$unit] <- 0
    }else if(!is.null(unit$fixed_share_name)){
      lambda[, unit$unit] <- if(unit$fixed_share_name %in% colnames(samples)){
        as.numeric(samples[, unit$fixed_share_name])
      }else{
        prior_list[[unit$fixed_share_name]]$parameters[["location"]]
      }
    }
  }

  total * rowSums(phi * lambda)
}

# The weight quantities and the marginal R-squared of a budget record.
.bt_R2_random_quantities <- function(record, coordinates, prior_list){

  rows <- list()
  if(is.null(record$random)){
    return(rows)
  }
  status_of <- function(dependencies){
    sources <- match(dependencies, coordinates$coordinate_name)
    if(anyNA(sources) || any(coordinates$monitor_status[sources] == "unavailable")) "unavailable" else "derived"
  }
  total_id <- .bt_R2_record_total_id(record)
  if(.bt_R2_random_has_marginal(record)){
    dependencies <- .bt_R2_random_marginal_dependencies(record, prior_list)
    zero <- .bt_R2_random_marginal_is_zero(record)
    rows[[length(rows) + 1L]] <- .bt_parameter_catalog_quantity(
      canonical_name    = .bt_R2_marginal_name(record),
      namespace         = record$parameter,
      role              = "parameter",
      formula_parameter = record$parameter,
      owner_type        = "r2_budget",
      owner_name        = record$name,
      quantity          = "marginal",
      parent_quantity_id = total_id,
      label_parts       = .bt_R2_marginal_label_parts(record),
      fitted_scale      = "unitless",
      display_scale     = "unitless",
      status            = if(zero) "structural" else status_of(dependencies),
      fixed_value       = if(zero) 0 else NA_real_,
      source_type       = if(zero) "structural_zero" else "composite",
      extraction_key    = list(
        type         = "R2_marginal",
        dependencies = dependencies,
        total        = record$total_name
      )
    )
  }
  for(unit in .bt_R2_random_weight_records(record$random$records)){
    if(is.null(unit$children_name)){
      next
    }
    dependencies <- .bt_R2_random_children_eta(unit)
    status <- status_of(dependencies)
    blocks <- vapply(unit$children, `[[`, character(1), "block")
    for(index in seq_along(blocks)){
      rows[[length(rows) + 1L]] <- .bt_parameter_catalog_quantity(
        canonical_name    = .bt_R2_weight_name(unit, blocks[[index]]),
        namespace         = record$parameter,
        role              = "parameter",
        formula_parameter = record$parameter,
        owner_type        = "r2_budget",
        owner_name        = record$name,
        quantity          = "weight",
        term              = unit$label,
        component         = blocks[[index]],
        arguments         = c(unit$label, blocks[[index]]),
        parent_quantity_id = total_id,
        label_parts       = .bt_R2_weight_label_parts(record, unit, blocks[[index]]),
        fitted_scale      = "unitless",
        display_scale     = "unitless",
        status            = status,
        source_type       = "composite",
        extraction_key    = list(
          type         = "R2_share",
          dependencies = dependencies,
          total        = record$total_name,
          term         = unit$label,
          units        = as.integer(index),
          simplex      = unit$children_name
        )
      )
    }
  }

  rows
}

# The record of a weight key (.bt_R2_share_record()): its unit and the
# concentrations of its children weights.
.bt_R2_weight_record <- function(prior_list, record, key){

  unit <- if(!is.null(record)){
    Filter(function(unit) identical(unit$children_name, key$simplex), .bt_R2_random_weight_records(record$random$records))
  }
  if(length(unit) != 1L || !identical(.bt_R2_random_children_eta(unit[[1L]]), key$dependencies) ||
     key$units > unit[[1L]]$n_children){
    .bt_stop_refit_required(
      "The R-squared budget of the weight quantity of '", key$term,
      "' is not part of the fitted prior list. Refit the model with this version of BayesTools.",
      class = "BayesTools_R2_unavailable"
    )
  }

  list(record = record, term = list(units = as.integer(key$units)), weight = TRUE,
       alpha = prior_list[[key$simplex]]$parameters[["alpha"]])
}

# The draws of a weight: the normalized gamma coordinates of its children.
.bt_R2_weight_values <- function(samples, key){

  .bt_R2_require_columns(samples, key$dependencies)
  eta <- samples[, key$dependencies, drop = FALSE]
  if(any(!is.finite(eta)) || any(eta < 0) || any(rowSums(eta) <= 0)){
    .bt_R2_unavailable(paste0("The Gamma weights of the random children of an R-squared budget must be ",
      "finite and nonnegative with positive sums."))
  }
  as.numeric(eta[, key$units] / rowSums(eta))
}

# The columns of the estimates table of a split: the marginal R-squared and
# the weights, with their label parts.
.bt_R2_random_estimate_columns <- function(record, samples, prior_list){

  created <- list()
  marginal <- NULL
  if(.bt_R2_random_has_marginal(record)){
    marginal <- matrix(.bt_R2_random_marginal_values(record, samples, prior_list), ncol = 1L,
                       dimnames = list(NULL, .bt_R2_marginal_name(record)))
    created[[.bt_R2_marginal_name(record)]] <- .bt_R2_marginal_label_parts(record)
  }
  weights <- NULL
  for(unit in .bt_R2_random_weight_records(record$random$records)){
    if(is.null(unit$children_name)){
      next
    }
    eta <- samples[, .bt_R2_random_children_eta(unit), drop = FALSE]
    blocks <- vapply(unit$children, `[[`, character(1), "block")
    values <- eta / rowSums(eta)
    colnames(values) <- vapply(blocks, function(block) .bt_R2_weight_name(unit, block), character(1))
    weights <- cbind(weights, values)
    for(block in blocks){
      created[[.bt_R2_weight_name(unit, block)]] <- .bt_R2_weight_label_parts(record, unit, block)
    }
  }

  list(marginal = marginal, weights = weights, created = created)
}

.bt_parameter_catalog_valid_R2_marginal_key <- function(key){

  is.character(key$dependencies) && length(key$dependencies) >= 1L && !anyNA(key$dependencies) &&
    is.character(key$total) && length(key$total) == 1L && !is.na(key$total) && nzchar(key$total)
}

.bt_parameter_draw_R2_marginal <- function(fit, key, model_samples){

  prior_list <- attr(fit, "prior_list", exact = TRUE)
  record <- .bt_R2_budget_records(prior_list)[[key$total]]
  if(is.null(record) || is.null(record$random) ||
     !identical(.bt_R2_random_marginal_dependencies(record, prior_list), key$dependencies)){
    .bt_stop_refit_required(
      "The R-squared budget of the marginal R-squared '", key$total,
      "' is not part of the fitted prior list. Refit the model with this version of BayesTools.",
      class = "BayesTools_R2_unavailable"
    )
  }
  .bt_R2_random_marginal_values(record, model_samples, prior_list)
}

.bt_R2_marginal_density_unavailable <- function(){

  .bt_R2_unavailable(paste0(
    "The prior distribution of the marginal R-squared of a budget with a random-effect split is unavailable ",
    "(it is a Beta distribution only under a calibration of the fixed shares that the budget does not impose)."),
    class = "BayesTools_R2_density_unavailable")
}

# The budget coordinates that the SDs of an owned block read (point fixed
# shares and a point source are constants of the prior list).
.bt_R2_random_sd_sources <- function(random_term, prior_list){

  prior_list <- .bt_R2_random_lookup_priors(random_term, prior_list)
  sources <- unique(unlist(lapply(.bt_dnode_R2_random_sd_from_random_term(random_term), `[[`, "dependencies"),
                           use.names = FALSE))
  sources[!vapply(sources, function(name){
    is.prior.point(prior_list[[sub("\\[[0-9]+\\]$", "", name)]])
  }, logical(1))]
}

# A structured child has one gate, even with separate level SDs. Its
# correlation is undefined on draws where the child contributes no signal.
# Only the summary is masked. The latent correlation keeps its prior and
# still enters the generative model and bridge density.
.bt_R2_structured_rho_state <- function(random_term){

  record <- random_term$sd_binding$R2
  if(is.null(record)) return(NULL)
  split <- record$split
  child <- record$block$children[[1L]]
  fixed <- child$fixed_share_prior
  closed <- (is.prior.point(fixed) && isTRUE(fixed$parameters$location == 1)) ||
    (is.prior.point(record$source$prior) && isTRUE(record$source$prior$parameters$location == 0))
  gates <- NULL
  if(!is.null(split)){
    row <- split$leaves[split$leaves$block == random_term$block_name, , drop = FALSE]
    closed <- !row$active
    gates <- c(split$gates[row$gate], split$indicator)
  }
  if(!closed && !length(gates)) return(NULL)
  list(closed = closed, gates = gates)
}

# The prior laws of the SDs (and variances) of a block that an R-squared
# budget owns are unavailable in stage 1; its correlations keep their prior.
.bt_R2_random_sd_law_unavailable <- function(object, key){

  if(isTRUE(key$evaluator %in% c("correlation", "rho")) || !is.character(key$random_block) || !nzchar(key$random_block)){
    return(invisible(TRUE))
  }
  random_term <- .bt_parameter_catalog_find_random_term(object, key)
  if(is.null(random_term) || !.bt_random_effect_is_R2_owned(random_term)){
    return(invisible(TRUE))
  }
  .bt_R2_unavailable(paste0(
    "The prior distribution of the random-effect SDs of block '", random_term$block_name,
    "' is unavailable: they belong to the R-squared budget '", random_term$sd_binding$R2$budget,
    "', whose implied SD laws are not yet derived. Posterior draws and summaries are available."),
    class = "BayesTools_R2_density_unavailable")
}
