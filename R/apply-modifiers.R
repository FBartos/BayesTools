# ============================================================================ #
# apply-modifiers.R
# ============================================================================ #
#
# The switch 'apply_modifiers': whether reported quantities have the formula
# modifiers of their priors applied. A prior with 'multiply_by = m' states its
# parameter in units of m; the model uses m * beta in the linear predictor and
# m * sd as the SD of the latent effects. With the modifiers applied
# ("applied") a fixed coefficient or factor level is m * beta, a random-effect
# or allocation SD |m| * sd (the SD of the latent effects; the multiplier of
# an SD is positive unless a named one takes negative values) and a variance
# m^2 * var; declared ("declared") they are beta, sd and var, as the priors
# state them. On the original predictor scale an SD that combines columns of
# different multipliers is the SD of the effective covariance, and the applied
# correlations are those of the signed effective covariance (on the fitted
# scale the declared correlation times the signs of the multipliers of the
# pair). On the original scale of the predictors the fixed part is the
# fitted contributions mapped by the design basis, including the intercept.
# R-squared, inclusion quantities and variance shares keep their units.
#
# ============================================================================ #

# The refusals of an applied request: 'class' precedes the parent class
# BayesTools_apply_modifiers_unavailable.
.bt_apply_modifiers_condition <- function(message, class, ...){

  structure(
    c(list(message = message, call = NULL), list(...)),
    class = c(class, "BayesTools_apply_modifiers_unavailable", "error", "condition")
  )
}

# A classed refusal for an applied request without a supported route.
.bt_apply_modifiers_unsupported <- function(caller, detail = NULL){

  stop(.bt_apply_modifiers_condition(
    paste0(
      "'apply_modifiers = TRUE' is not available for this request in ", caller,
      if(!is.null(detail)) paste0(" (", detail, ")"),
      ". ",
      "Use 'apply_modifiers = FALSE' for the declared quantities, or the draws of the applied ",
      "quantities from 'parameter_draws()' with a selection of 'parameter_catalog(fit, apply_modifiers = TRUE)'."
    ),
    class = "BayesTools_apply_modifiers_unsupported",
    caller = caller
  ))
}

# The formula modifiers of the quantities of a catalog or a selection
# ("declared" or "applied"); a catalog or a selection stored before they
# recorded them (selection version 2) has the declared ones.
.bt_parameter_catalog_modifiers <- function(catalog){

  if(is.null(catalog[["modifiers"]])) "declared" else catalog[["modifiers"]]
}

.bt_parameter_selection_modifiers <- function(selection){

  if(is.null(selection[["modifiers"]])) "declared" else selection[["modifiers"]]
}

# The formula-term owners of the fixed-effect priors of a formula design
# (without the intercept, which has no multiplier).
.bt_apply_modifiers_fixed_owners <- function(design){

  owners <- intersect(names(design$prior_list), paste0(design$parameter, "_", design$model_terms))
  setdiff(owners, paste0(design$parameter, "_intercept"))
}

# Whether the fit declares a formula modifier: a 'multiply_by' on the prior
# of a fixed formula term, an SD multiplier its random-effect blocks record,
# or a random-effect prior of the fit with a 'multiply_by' attribute (also of
# a design saved without the record, which .bt_apply_modifiers_record_check()
# refuses under TRUE).
.bt_fit_has_modifiers <- function(fit){

  designs <- attr(fit, "formula_design", exact = TRUE)
  for(design in if(is.list(designs)) designs){
    for(owner in .bt_apply_modifiers_fixed_owners(design)){
      if(!is.null(attr(design$prior_list[[owner]], "multiply_by", exact = TRUE))){
        return(TRUE)
      }
    }
    for(term in .bt_formula_design_random_effects(design)){
      if(.bt_random_effect_has_sd_multipliers(term) ||
         !is.null(.bt_random_sd_binding_source_multiply_by(term$sd_binding))){
        return(TRUE)
      }
    }
  }
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  for(prior in if(is.list(prior_list)) prior_list){
    if(is.prior(prior) && .bt_is_random_effect_prior(prior) &&
       !is.null(attr(prior, "multiply_by", exact = TRUE))){
      return(TRUE)
    }
  }

  FALSE
}

# Refuses applied quantities of a fit whose random-effect priors declare a
# multiplier that the design of their block does not record: a design saved
# without the record (BayesTools 0.5.0) applied none in the model, so the
# applied and the declared SDs would coincide against the declaration.
.bt_apply_modifiers_record_check <- function(fit){

  designs <- attr(fit, "formula_design", exact = TRUE)
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  for(design in if(is.list(designs)) designs){
    for(term in .bt_formula_design_random_effects(design)){
      if(is.list(term$sd_multiply_by)){
        next
      }
      source <- if(is.list(term$sd_binding)) term$sd_binding$source
      names <- unique(c(
        .bt_parameter_coordinates_base(stats::na.omit(term$sd_parameter_names)),
        if(!is.null(source)) .bt_random_sd_binding_source_name(source)
      ))
      declared <- Filter(Negate(is.null), c(
        lapply(prior_list[intersect(names, names(prior_list))], attr, which = "multiply_by", exact = TRUE),
        if(is.list(source) && is.prior(source$prior)){
          list(attr(source$prior, "multiply_by", exact = TRUE))
        }
      ))
      if(length(declared) > 0L){
        .bt_stop_refit_required(
          "The random-effect block '", term$block_name, "' of formula '", design$parameter,
          "' declares a 'multiply_by' multiplier on its SD prior that its fitted design does not record ",
          "(a fit saved by an earlier version of BayesTools, whose model applied no such multiplier): ",
          "its applied quantities are unavailable. Refit the model with this version of BayesTools.",
          class = c("BayesTools_apply_modifiers_refit", "BayesTools_apply_modifiers_unavailable"),
          fields = list(block = term$block_name, parameter = design$parameter)
        )
      }
    }
  }

  invisible(TRUE)
}

# On an unmodified fit, both settings use the declared path.
.bt_apply_modifiers_resolve <- function(apply_modifiers, caller, object = NULL,
                                        has_modifiers = NULL){

  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)
  if(!apply_modifiers){
    return(FALSE)
  }
  if(is.null(has_modifiers)){
    if(inherits(object, "BayesTools_fit")){
      .bt_apply_modifiers_record_check(object)
    }
    has_modifiers <- .bt_fit_has_modifiers(object)
  }
  isTRUE(has_modifiers)
}

# Whether mixed posterior samples ('samples', a list of mixed posteriors or
# one) declare a modifier: a 'multiply_by' attribute on a prior they carry
# (their "prior_list" attribute or that of an element), or a formula design
# of their formula state with a modifier.
.bt_samples_have_modifiers <- function(samples){

  has <- function(prior){
    if(!is.prior(prior)){
      return(is.list(prior) && length(prior) > 0L && any(vapply(prior, has, logical(1))))
    }
    !is.null(attr(prior, "multiply_by", exact = TRUE))
  }
  elements <- if(is.list(samples) && !is.data.frame(samples)) c(list(samples), unname(samples)) else list(samples)
  for(element in elements){
    # (the samples of parameter_mixed_posterior() and parameter_plot_samples()
    # record the modifiers of their fit, .bt_apply_modifiers_mark_source())
    if(isTRUE(tryCatch(.bt_meta_get(element, "declared_modifiers"), error = function(e) NULL))){
      return(TRUE)
    }
    for(prior_list in list(attr(element, "prior_list", exact = TRUE), attr(element, "prior", exact = TRUE))){
      if(is.list(prior_list) && has(prior_list)){
        return(TRUE)
      }
    }
    state <- tryCatch(.bt_meta_get(element, "formula_state"), error = function(e) NULL)
    designs <- if(is.list(state)) unlist(lapply(state, function(model){
      if(is.list(model) && is.list(model$formula_design)) model$formula_design
    }), recursive = FALSE)
    for(design in designs){
      if(is.list(design) && .bt_fit_has_modifiers(structure(list(), formula_design = list(design)))){
        return(TRUE)
      }
    }
  }

  FALSE
}

# ---------------------------------------------------------------------------- #
# The applied catalog
# ---------------------------------------------------------------------------- #

# The parameter map of the catalog with the modifiers applied, on the
# predictor scale 'predictor_scale' ("original" or "fitted"): the declared
# map of that scale ('map') whose quantities with a modifier have the
# multiplier named in their display units, the support of the applied
# quantity (rescaled by a number; not derived, NULL, for a parameter or an
# expression), the structural value of the applied quantity, and an
# extraction key with the 'modifier' recipe
# (.bt_parameter_quantity_modifier()). Identifiers, names, aliases and the
# relationships are those of the declared map. Kept in the parameter-map
# runtime cache, one entry per predictor scale.
.bt_parameter_applied_map <- function(fit, map, predictor_scale){

  prior_list     <- attr(fit, "prior_list", exact = TRUE)
  formula_design <- attr(fit, "formula_design", exact = TRUE)
  parameter_map_cache(
    map      = parameter_map(fit),
    provider = paste0("BayesTools.applied_modifiers.", predictor_scale),
    key      = list(version = 2L, predictor_scale = predictor_scale, apply_modifiers = TRUE,
                    quantities = map$quantities, prior_list = prior_list,
                    formula_design = formula_design,
                    formula_scale = attr(fit, "formula_scale", exact = TRUE)),
    compute  = function(){
      quantities <- .bt_parameter_applied_quantities(fit, map$quantities, predictor_scale)
      if(identical(quantities, map$quantities)){
        return(map)
      }
      .bt_parameter_map_new(map$coordinates, quantities, map$aliases, map$relationships)
    }
  )
}

# The quantity rows 'quantities' (of the declared catalog on the predictor
# scale 'predictor_scale') with the modifiers applied.
.bt_parameter_applied_quantities <- function(fit, quantities, predictor_scale){

  designs <- attr(fit, "formula_design", exact = TRUE)
  multipliers <- lapply(designs, .bt_apply_modifiers_fixed_declarations)
  bases <- if(identical(predictor_scale, "original") && .bt_fit_has_modifiers(fit)){
    lapply(designs, .bt_applied_basis, coordinates = parameter_coordinates(fit))
  }
  context <- .bt_apply_modifiers_law_context(fit)
  for(i in seq_len(nrow(quantities))){
    if(!identical(quantities$provider[[i]], "BayesTools")){
      next
    }
    row <- quantities[i, , drop = FALSE]
    weights <- .bt_applied_original_weights(row, bases[[row$formula_parameter]])
    if(inherits(weights, "condition")){
      key <- row$extraction_key[[1L]]
      key$modifier <- list(route = "unavailable", refusal = weights, label = "original")
      quantities$extraction_key[[i]] <- key
      quantities$support[i] <- list(NULL)
      next
    }
    modifier <- .bt_parameter_quantity_modifier(fit, row, multipliers, predictor_scale, context, weights)
    if(is.null(modifier)){
      next
    }
    key <- quantities$extraction_key[[i]]
    key$modifier <- modifier
    quantities$extraction_key[[i]] <- key
    # (the 'rho' of a structured block on the effective route is undefined
    # where its multiplier is zero, .bt_parameter_draw_random_summary())
    if(identical(key$evaluator, "rho") && identical(modifier$route, "effective")){
      quantities$definedness[[i]] <- "correlation"
    }
    if(isTRUE(modifier$declared_law)){
      next
    }
    if(identical(modifier$route, "basis")){
      quantities$display_scale[[i]] <- "original"
      if(is.null(attr(modifier$weights, "scale", exact = TRUE))){
        quantities$status[[i]] <- "derived"
        quantities$fixed_value[[i]] <- NA_real_
      }
    }
    if(nzchar(modifier$label)){
      quantities$display_scale[[i]] <- paste0(quantities$display_scale[[i]], " * ", modifier$label)
    }
    constant <- .bt_apply_modifiers_constant(modifier)
    quantities$support[i] <- list(.bt_apply_modifiers_support(row, constant, modifier, fit))
    if(identical(quantities$status[[i]], "structural")){
      fixed <- quantities$fixed_value[[i]]
      if(!is.null(constant)){
        quantities$fixed_value[[i]] <- fixed * constant
      }else if(fixed != 0){
        quantities$status[[i]] <- "derived"
        quantities$fixed_value[[i]] <- NA_real_
      }
    }
    if(quantities$source_type[[i]] %in% c("identity", "one_to_one_transform")){
      quantities$source_type[[i]] <- if(is.null(constant)) "composite" else "one_to_one_transform"
    }
  }

  quantities
}

# A multiplier declaration of a number or of the text of a parameter or of
# an expression.
.bt_apply_modifiers_declaration <- function(multiplier){

  multiplier <- .bt_formula_multiplier_value(multiplier)
  if(is.numeric(multiplier)){
    list(type = "constant", value = as.numeric(multiplier))
  }else{
    list(type = "state", name = multiplier)
  }
}

# The multiplier declarations of the fixed-effect coordinates of a formula
# design, as the compiler declares them (.bt_formula_compiled_multipliers();
# the coordinates of a term without a multiplier are absent), with the owner
# of each, also for the total of an ordered prior.
.bt_apply_modifiers_fixed_declarations <- function(design){

  out <- list()
  for(owner in .bt_apply_modifiers_fixed_owners(design)){
    prior <- design$prior_list[[owner]]
    multiplier <- attr(prior, "multiply_by", exact = TRUE)
    if(is.null(multiplier)){
      next
    }
    declaration <- c(.bt_apply_modifiers_declaration(multiplier), list(owner = owner))
    # (and the coordinates in the units of the coefficients, from the
    # compiled nodes: the totals of an ordered prior, and the value
    # coordinates of the components of a mixture or spike-and-slab prior or
    # total, '<owner>_variable', '<owner>_component_<k>',
    # '<owner>_ordered_total_variable'; not their indicators)
    columns <- .prior_linear_prior_columns(owner, prior)
    node <- if(is.prior.ordered(prior)){
      columns <- c(columns, .prior_ordered_total_monitor_names(prior, owner))
      .bt_dnode_ordered_total(owner, prior)
    }else if(is.prior.spike_and_slab(prior) || is.prior.mixture(prior)){
      .bt_dnode_prior_mixture(owner, prior)
    }
    columns <- c(columns, unlist(lapply(node$spec$components, `[[`, "coordinates"), use.names = FALSE))
    for(column in columns){
      out[[column]] <- declaration
    }
  }

  out
}

# The context of the declared laws of the multipliers
# (.bt_R2_dilution_multiplier_law()): the priors of the fit and of its
# formula terms, and the retained scalar constants of the fit.
.bt_apply_modifiers_law_context <- function(fit){

  prior_list <- attr(fit, "prior_list", exact = TRUE)
  designs <- attr(fit, "formula_design", exact = TRUE)
  term_priors <- do.call(c, c(list(list()), lapply(designs, function(design){
    Filter(is.prior, design$prior_list)
  })))
  data <- list()
  for(parameter in names(designs)){
    constants <- .bt_apply_modifiers_constants(fit, parameter)
    data[names(constants)] <- as.list(constants)
  }

  .bt_R2_dilution_multiplier_context(
    prior_list = c(Filter(is.prior, if(is.list(prior_list)) prior_list else list()), term_priors),
    data = data
  )
}

# The 'modifier' recipe of the applied quantity 'quantity' (one catalog row),
# or NULL when the modifiers leave it unchanged: list(route, declarations,
# owner, power, nodes, label, laws, gated, undefined). 'route' "multiply"
# multiplies the declared draws by the multiplier (to the power 'power';
# the absolute multiplier for an SD); "effective" evaluates an
# original-scale random-effect SD or variance of a scaled block from the
# effective covariance of the block (.apply_random_sd_unscale()), the SDs
# of its columns times their multipliers; "common" evaluates a correlation
# whose rows combine columns of one multiplier certified nonzero from the
# declared covariance of the block, reading no multiplier. 'declarations' are the
# multipliers the quantity combines (one for "multiply"); 'nodes' the model
# parameters they read; 'laws' the declared law of each that is not a
# number; 'gated' whether one is zero with positive prior probability
# (certified from its declared law); 'undefined' the reason the applied
# quantity has no single value (NULL when it has one).
.bt_parameter_quantity_modifier <- function(fit, quantity, multipliers, predictor_scale, context,
                                             weights = NULL){

  key <- quantity$extraction_key[[1L]]
  parameter <- quantity$formula_parameter
  route <- "multiply"
  power <- 1L
  undefined <- NULL
  sd <- FALSE
  correlation <- FALSE
  sign_free <- FALSE
  undecided <- FALSE
  if(identical(key$type, "coordinate") || identical(key$type, "factor_level")){
    # a fixed coefficient or factor cell, and a quantity of declared
    # multiplied coordinates alone (the total of an ordered prior, the slab
    # value of a spike-and-slab; not its indicator or inclusion probability);
    # a monitored mixture component outside the formula map belongs to the
    # formula whose declarations name it
    if(!nzchar(parameter)){
      owners <- names(Filter(function(declared) all(key$dependencies %in% names(declared)), multipliers))
      parameter <- if(length(owners) == 1L) owners else ""
    }
    if(!nzchar(parameter) || length(key$dependencies) == 0L ||
       (!identical(quantity$role, "fixed_coefficient") &&
        !all(key$dependencies %in% names(multipliers[[parameter]])))){
      return(NULL)
    }
    if(!is.null(weights)) route <- "basis"
    sources <- if(is.null(weights)) key$dependencies else names(weights)
    declarations <- unique(lapply(sources, function(dependency){
      declaration <- multipliers[[parameter]][[dependency]]
      if(is.null(declaration)) list(type = "constant", value = 1, owner = NA_character_) else declaration
    }))
    if(!is.null(weights)){
      # Cancellation is determined by the multiplier, even when two
      # different priors supply columns with that same multiplier.
      declarations <- unique(lapply(declarations, function(d){
        d$owner <- NULL
        d
      }))
    }
    if(is.null(weights) && length(declarations) > 1L){
      undefined <- "its coordinates have different 'multiply_by' multipliers"
    }
  }else if(identical(key$type, "random_summary") &&
           key$evaluator %in% c("sd", "sd_variance", "allocation_sd", "allocation_var")){
    sd <- TRUE
    power <- if(key$evaluator %in% c("sd_variance", "allocation_var")) 2L else 1L
    random_term <- if(nzchar(key$random_block)) .bt_parameter_catalog_find_random_term(fit, key)
    if(key$evaluator %in% c("allocation_sd", "allocation_var")){
      allocation <- .bt_parameter_catalog_find_allocation(fit, key, random_term)
      multiplier <- if(is.prior(allocation$source$prior)) .bt_random_sd_prior_multiply_by(allocation$source$prior)
      declarations <- if(is.null(multiplier)) list() else list(.bt_apply_modifiers_declaration(multiplier))
    }else{
      record <- .bt_apply_modifiers_block_record(random_term)
      if(is.null(record)){
        return(NULL)
      }
      leaf <- .bt_apply_modifiers_sd_leaf(random_term, key)
      leaf_columns <- which(random_term$sd_parameter_names %in% leaf)
      declarations <- unique(record[leaf_columns])
      if(length(declarations) > 1L){
        undefined <- "its SD parameter is shared by columns of different 'multiply_by' multipliers"
      }
      combined <- if(identical(predictor_scale, "original") && is.null(key$observed_sd_scale) &&
                     !.bt_parameter_catalog_random_rescaled_composite(key)){
        .bt_apply_modifiers_combined_columns(fit, parameter, random_term, leaf)
      }
      # (a row of one column is its declared SD times its multiplier; the
      # effective SD reads the multipliers of the columns its row combines)
      if(length(combined) > 1L){
        route <- "effective"
        declarations <- unique(c(declarations, record[combined]))
      }
    }
  }else if(identical(key$type, "random_summary") && key$evaluator %in% c("correlation", "rho")){
    # a correlation is that of the signed effective covariance: on the
    # fitted scale (and in a block that the original scale leaves unchanged)
    # the declared correlation times the signs of the multipliers of its two
    # sides ('sign'); on the original scale of a scaled block read from the
    # effective covariance, with the multipliers of the columns that the two
    # rows of the pair combine. Unchanged when the product of the multipliers
    # is certified positive from their declarations (one multiplier, or each
    # positive; below), and refused where one is gated.
    random_term <- .bt_parameter_catalog_find_random_term(fit, key)
    record <- .bt_apply_modifiers_block_record(random_term)
    if(is.null(record)){
      return(NULL)
    }
    row <- if(!identical(key$evaluator, "rho")) .bt_random_effect_correlation_rows(random_term)[[key$index]]
    columns <- if(is.null(row)) list(seq_along(record), seq_along(record)) else lapply(row$elements, `[[`, "columns")
    sides <- lapply(columns, function(side) unique(record[side]))
    declarations <- unique(unlist(sides, recursive = FALSE))
    combined <- if(identical(predictor_scale, "original")){
      .bt_apply_modifiers_combined_columns(fit, parameter, random_term, rows = unique(unlist(columns)))
    }
    if(!is.null(combined)){
      route <- "effective"
      declarations <- unique(record[combined])
    }else if(any(lengths(sides) > 1L)){
      undefined <- "a side of the correlation combines columns of different 'multiply_by' multipliers"
    }
    correlation <- TRUE
  }else{
    return(NULL)
  }
  # (a multiplier of 1 is no modifier; an effective quantity of several
  # multipliers names each of them, also 1; an effective correlation keeps
  # its route also without one, below)
  effective_correlation <- identical(key$evaluator, "correlation") && identical(route, "effective")
  is_one <- vapply(declarations, .bt_apply_modifiers_is_one, logical(1))
  if(all(is_one) && !effective_correlation && is.null(weights)){
    return(NULL)
  }
  states <- Filter(function(declaration) identical(declaration$type, "state"), declarations)
  laws <- lapply(states, function(declaration){
    tryCatch(.bt_R2_dilution_multiplier_law(declaration$name, context),
             error = function(e) list(law = "undecided", reason = conditionMessage(e)))
  })
  names(laws) <- vapply(states, `[[`, character(1), "name")
  if(correlation){
    # (a multiple correlation sqrt(r' R_ff^-1 r) is invariant to the signs of
    # its coordinates: unchanged unless the original scale mixes columns. The
    # declared original-scale correlation reads its multipliers from the
    # draws and the retained state constants: a pair with a data constant
    # keeps the effective route)
    readable <- vapply(states, function(declaration){
      .bt_parameter_coordinates_base(declaration$name) %in% c(names(attr(fit, "prior_list", exact = TRUE)),
        names(.bt_formula_state_constants(.bt_apply_modifiers_formula_scale(fit, parameter))))
    }, logical(1))
    # A common multiplier cancels, and a multiple correlation is invariant
    # to separate rescalings, only where all those multipliers are nonzero.
    # Otherwise the effective route checks the SDs on each draw.
    multiple <- identical(row$type, "total") && is.null(combined)
    cancels <- multiple || length(declarations) == 1L
    undecided <- cancels && !all(vapply(declarations, .bt_apply_modifiers_nonzero, logical(1), laws = laws))
    sign_free <- (cancels && !undecided) ||
      (all(vapply(declarations, .bt_apply_modifiers_positive, logical(1), fit = fit, laws = laws)) &&
       (is.null(combined) || all(readable)))
  }
  if(is.null(weights) && (!identical(route, "effective") || length(declarations) == 1L)){
    declarations <- declarations[!is_one]
  }
  constants <- unlist(lapply(declarations, function(declaration){
    if(identical(declaration$type, "constant")) declaration$value
  }))
  gated <- any(constants == 0) ||
    any(vapply(laws, function(law) isTRUE(law$law %in% c("zero", "owner")), logical(1)))
  nodes <- unique(unlist(lapply(states, function(declaration){
    if(.bt_formula_multiplier_is_expression(declaration$name)){
      setdiff(all.vars(str2lang(declaration$name)), "i")
    }else declaration$name
  }), use.names = FALSE))
  if(sign_free && !gated){
    # (an original-scale correlation equal to its declared one keeps the
    # declared law, which the functions without applied modifiers serve,
    # and is read from the effective covariance of its two rows: it needs
    # the multipliers of the columns they combine, the declared route those
    # of its whole block)
    if(!effective_correlation){
      return(NULL)
    }
    # (one multiplier of every column the two rows combine, certified
    # nonzero, scales their covariance by its square and cancels in the
    # correlation: it is read from the declared covariance of those rows,
    # with no multiplier of the block; certified nonzero above: not undecided)
    common <- length(declarations) == 1L && !undecided
    return(list(route = if(common) "common" else "effective", declared_law = TRUE, declarations = list(),
                owner = NA_character_, power = 1L, sd = FALSE, sign = FALSE,
                nodes = if(common || is.null(nodes)) character() else nodes,
                label = "", laws = laws, gated = FALSE, undefined = NULL))
  }
  undecided <- undecided && !gated
  if(undecided){
    route <- "effective"
  }
  text <- vapply(declarations, function(declaration){
    if(identical(declaration$type, "constant")) .JAGS_prior_number(declaration$value) else
      if(.bt_formula_multiplier_is_expression(declaration$name)) paste0("(", declaration$name, ")") else declaration$name
  }, character(1))
  label <- if(length(text) == 1L && !undecided) text else paste0("effective(", paste(text, collapse = ", "), ")")
  if(!is.null(weights) && all(is_one)) label <- ""
  if(sd && power == 1L && length(text) == 1L && length(states) > 0L) label <- paste0("|", label, "|")
  if(power == 2L) label <- paste0(label, "^2")
  if(correlation && !identical(route, "effective")) label <- paste0("sign(", paste(text, collapse = " * "), ")")

  list(
    route        = route,
    weights      = weights,
    declarations = lapply(declarations, function(declaration) declaration[c(
      "type", if(identical(declaration$type, "constant")) "value" else "name")]),
    owner        = if(length(declarations) && !is.null(declarations[[1L]]$owner)) declarations[[1L]]$owner else NA_character_,
    power        = power,
    sd           = sd,
    sign         = correlation && !identical(route, "effective"),
    nodes        = if(is.null(nodes)) character() else nodes,
    label        = label,
    laws         = laws,
    gated        = gated,
    undefined    = undefined
  )
}

# Whether the multiplier 'declaration' is certified positive from its
# declaration: a positive number, or a parameter or expression whose declared
# law ('laws', by name) is a positive constant, or nonzero with probability
# one with a declared prior of nonnegative support.
.bt_apply_modifiers_positive <- function(declaration, fit, laws){

  if(identical(declaration$type, "constant")){
    return(declaration$value > 0)
  }
  law <- laws[[declaration$name]]
  if(identical(law$law, "constant")){
    return(law$value > 0)
  }
  prior <- attr(fit, "prior_list", exact = TRUE)[[declaration$name]]
  support <- if(is.prior(prior)) .posterior_support_from_prior(prior)

  isTRUE(law$law %in% c("nonzero", "uncertain")) && isTRUE(support$bounds[1L] >= 0)
}

# Whether the multiplier 'declaration' is certified nonzero from its
# declaration: a nonzero number, or a parameter or expression whose declared
# law ('laws', by name) is a nonzero constant or nonzero with probability one.
.bt_apply_modifiers_nonzero <- function(declaration, laws){

  if(identical(declaration$type, "constant")){
    return(declaration$value != 0)
  }
  law <- laws[[declaration$name]]

  isTRUE(law$law %in% c("nonzero", "uncertain")) || (identical(law$law, "constant") && isTRUE(law$value != 0))
}

# Whether a multiplier declaration is the number 1 (no multiplier).
.bt_apply_modifiers_is_one <- function(declaration){

  identical(declaration$type, "constant") && identical(declaration$value, 1)
}

# The multiplier declarations of the columns of a random-effect block (the
# number 1 for a column without one), or NULL for a block without a modifier.
.bt_apply_modifiers_block_record <- function(random_term){

  if(!is.list(random_term$sd_multiply_by)){
    return(NULL)
  }
  record <- lapply(random_term$sd_multiply_by, function(multiplier){
    if(is.null(multiplier)) list(type = "constant", value = 1) else .bt_apply_modifiers_declaration(multiplier)
  })

  if(all(vapply(record, .bt_apply_modifiers_is_one, logical(1)))) NULL else record
}

# The SD leaf of the SD or variance quantity of 'key' in its block.
.bt_apply_modifiers_sd_leaf <- function(random_term, key){

  leaves <- unique(random_term$sd_parameter_names)
  leaves <- leaves[!is.na(leaves)]
  if(!is.numeric(key$index) || length(key$index) != 1L || key$index > length(leaves)){
    .bt_stop_refit_required("A random-effect SD quantity has no SD parameter in its block. ",
                            "Rebuild the parameter map from the fitted model.")
  }
  leaves[[key$index]]
}

# The columns of a scaled block (of formula 'parameter') that the
# original-scale coefficients of the columns of the SD leaf 'leaf' (or of the
# block columns 'rows') combine (the nonzero entries of their rows of the map
# from the fitted to the original coefficients, .random_sd_unscale_matrix());
# NULL for a block that the original predictor scale leaves unchanged. A block
# without that map (an unidentified design) combines all its columns: the
# extraction of its quantities raises the classed refusal of the map. ('leaf'
# also finds the block among the unscaling groups of the formula: by default
# its first SD leaf.)
.bt_apply_modifiers_combined_columns <- function(fit, parameter, random_term,
                                                 leaf = .bt_apply_modifiers_sd_leaf(random_term, list(index = 1L)),
                                                 rows = NULL){

  map <- .bt_apply_modifiers_unscale_map(fit, parameter, random_term, leaf, allow_missing = TRUE)
  if(is.null(map)) return(NULL)
  if(is.null(map$matrix)) return(seq_along(map$group$leaf_names_by_column))
  if(is.null(rows)) rows <- which(map$group$leaf_names_by_column == leaf)

  which(colSums(map$matrix[rows, , drop = FALSE] != 0) > 0L)
}

.bt_apply_modifiers_unscale_map <- function(fit, parameter, random_term, leaf, allow_missing = FALSE,
                                            include_external = FALSE){

  scale <- .bt_apply_modifiers_formula_scale(fit, parameter)
  if(is.null(scale) || length(scale) == 0L){
    return(NULL)
  }
  leaves <- .bt_random_effect_unscale_leaf_names(random_term)
  groups <- .random_sd_column_unscale_groups(leaves, scale, parameter)
  group <- Filter(function(group){
    leaf %in% group$leaf_names && (include_external || !isTRUE(group$external_sd))
  }, groups)
  if(length(group) == 0L){
    return(NULL)
  }
  group <- group[[1L]]
  design <- attr(fit, "formula_design", exact = TRUE)[[parameter]]
  M <- tryCatch(.random_sd_unscale_matrix(
    column_terms = group$column_terms, formula_scale = scale, prefix = parameter,
    random_term = random_term, source_data = design$source_data
  ), BayesTools_formula_transform_unavailable = function(e) if(allow_missing) NULL else stop(e))
  if(!is.null(M) && ncol(M) != length(group$leaf_names_by_column)){
    stop("Internal error: the original-scale map of a random-effect block disagrees with its SD columns.", call. = FALSE)
  }
  list(matrix = M, group = group)
}

# The fixed scale of a single multiplier, including a named data constant
# or a numeric point prior. The catalog retains its declared name.
.bt_apply_modifiers_constant <- function(modifier){

  if(isTRUE(modifier$sign) || length(modifier$declarations) != 1L) return(NULL)
  declaration <- modifier$declarations[[1L]]
  value <- declaration$value
  if(identical(declaration$type, "state")){
    law <- modifier$laws[[declaration$name]]
    if(!identical(law$law, "constant")) return(NULL)
    value <- law$value
  }
  if(identical(modifier$route, "basis")){
    scale <- attr(modifier$weights, "scale", exact = TRUE)
    if(is.null(scale)) return(NULL)
    value <- value * scale
  }
  if(isTRUE(modifier$sd) && modifier$power == 1L) value <- abs(value)

  value^modifier$power
}

# A single gated R-squared projection has an open component on the whole
# line and its only point at zero. Both survive a pure change of scale by a
# separate positive continuous prior, including after predictor scaling.
.bt_apply_modifiers_support <- function(quantity, constant, modifier, fit){

  support <- quantity$support[[1L]]
  if(is.null(support)) return(NULL)
  if(is.null(constant)){
    if(identical(quantity$role, "fixed_coefficient") && !.bt_applied_shifted(modifier) &&
       identical(support$bounds, c(-Inf, Inf)) && identical(support$points, 0) &&
       length(modifier$declarations) == 1L && .bt_apply_modifiers_certified_nonzero(modifier)){
      priors <- attr(fit, "prior_list", exact = TRUE)
      declaration <- modifier$declarations[[1L]]
      scale <- priors[[declaration$name]]
      key <- quantity$extraction_key[[1L]]
      if(.prior_density_simple_continuous(scale) && .bt_apply_modifiers_positive(declaration, fit, modifier$laws) &&
         !is.null(.bt_R2_term_owner(priors, key$dependencies))) return(support)
    }
    return(NULL)
  }
  source <- .posterior_support_from_attribute(support)$source

  .posterior_support_scale(support, constant, source = source)
}

# The completed formula scale of 'parameter': that of its design, which the
# fitted-scale view of the fit keeps (.bt_parameter_fitted_fit()), else that
# of the fit.
.bt_apply_modifiers_formula_scale <- function(fit, parameter){

  scale <- attr(fit, "formula_design", exact = TRUE)[[parameter]]$formula_scale
  if(is.null(scale)) attr(fit, "formula_scale", exact = TRUE)[[parameter]] else scale
}

# The scalar constants of the fit that a multiplier can read: the retained
# state constants of the formula scale of 'parameter' (of every formula when
# NULL), the finite numeric scalars of the JAGS data (of the fit of a draw
# view, whose data are those of its fit), and the numeric point priors of the
# fit.
.bt_apply_modifiers_constants <- function(fit, parameter){

  parameters <- if(is.null(parameter)) names(attr(fit, "formula_design", exact = TRUE)) else
    parameter[nzchar(parameter)]
  constants <- .bt_formula_bridge_state_constants(lapply(parameters, function(name){
    list(formula_scale = .bt_apply_modifiers_formula_scale(fit, name))
  }))
  owner <- if(inherits(fit, "BayesTools_draws_view")) fit[["original_fit"]] else fit
  data <- if(inherits(owner, "bt_fit")) bt_execution(owner)$data else owner[["data"]]
  for(name in setdiff(names(data), names(constants))){
    value <- data[[name]]
    if(is.numeric(value) && length(value) == 1L && is.null(dim(value)) && is.finite(value)){
      constants[[name]] <- as.numeric(value)
    }
  }
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  for(name in setdiff(names(prior_list), names(constants))){
    point <- .bt_formula_numeric_point(prior_list[[name]])
    if(!is.null(point)){
      constants[[name]] <- point
    }
  }

  unlist(constants)
}

# ---------------------------------------------------------------------------- #
# The applied draws
# ---------------------------------------------------------------------------- #

# Refuses the draws of an applied quantity whose multiplier has an atom at
# zero, from the declared law of the multiplier (the number 0, or a
# parameter or expression that its declared priors make zero with positive
# probability: a gated multiplier).
.bt_apply_modifiers_gated_check <- function(quantity){

  modifier <- quantity$extraction_key[[1L]]$modifier
  if(is.null(modifier) || !isTRUE(modifier$gated)){
    return(invisible(TRUE))
  }
  # (a correlation names its gated multipliers, the others their label)
  correlation <- isTRUE(quantity$extraction_key[[1L]]$evaluator %in% c("correlation", "rho"))
  gated <- names(Filter(function(law) isTRUE(law$law %in% c("zero", "owner")), modifier$laws))
  .bt_apply_modifiers_gated_stop(quantity$canonical_name, modifier$label, correlation, gated)
}

.bt_apply_modifiers_gated_stop <- function(name, label, correlation = FALSE, gated = NULL){

  stop(.bt_apply_modifiers_condition(
    paste0(
      "The applied quantity '", name, "' is unavailable: its 'multiply_by' multiplier ",
      if(correlation && length(gated)) paste0("'", gated, "'", collapse = ", ") else label,
      " is zero with positive prior probability (a gated multiplier). ",
      if(correlation) "The applied correlation is undefined where an SD of its pair is zero. " else
        "The applied quantity has an atom at zero that its declared prior does not describe. ",
      "Use the declared quantity ('apply_modifiers = FALSE')."
    ),
    class = "BayesTools_apply_modifiers_gated",
    parameter = name,
    multiplier = label
  ))
}

# Refuses the draws of an applied quantity without a single value (an SD
# parameter shared by columns of different multipliers). A defensive guard:
# each formula term and SD prior declares one multiplier, and the
# declarations that share an SD parameter across terms are refused when the
# model is compiled, so only a hand-built design reaches it.
.bt_apply_modifiers_undefined_check <- function(quantity){

  modifier <- quantity$extraction_key[[1L]]$modifier
  if(identical(modifier$route, "unavailable")) stop(modifier$refusal)
  if(is.null(modifier) || is.null(modifier$undefined)){
    return(invisible(TRUE))
  }
  stop(.bt_apply_modifiers_condition(
    paste0(
      "The applied quantity '", quantity$canonical_name, "' is unavailable: ", modifier$undefined,
      ", so it has no single applied value. Use the declared quantity ('apply_modifiers = FALSE')."
    ),
    class = "BayesTools_apply_modifiers_undefined",
    parameter = quantity$canonical_name,
    reason = modifier$undefined
  ))
}

# Refuses applied quantities whose multipliers 'names' the draws lack (as
# the other unmonitored sources of a quantity, with the refit request);
# 'declared' FALSE when the declared quantity reads them too.
.bt_apply_modifiers_missing_stop <- function(what, names, declared = TRUE){

  them <- if(length(names) > 1L) "them" else "it"
  .bt_stop_refit_required(
    "The applied ", what, " unavailable: the draws lack the 'multiply_by' multiplier",
    if(length(names) > 1L) "s", " ", paste0("'", names, "'", collapse = ", "),
    ". Supply draws with ", them, " or refit the model with ", them, " monitored",
    if(declared) ", or use the declared quantities ('apply_modifiers = FALSE')", ".",
    class  = c("BayesTools_apply_modifiers_missing", "BayesTools_apply_modifiers_unavailable",
               "BayesTools_missing_monitored_columns"),
    fields = list(multipliers = names)
  )
}

# The draws (a numeric matrix) of the model parameters 'nodes' that the
# multipliers of applied quantities read: from the supplied draws
# 'model_samples' alone when given, otherwise from the coordinates of the fit
# (the materialized draws, chains in order); a constant of the fit (a data
# constant, a retained state constant or a numeric point prior,
# .bt_apply_modifiers_constants()) is its value, and an expression point of a
# formula design is replayed from its parents (.bt_formula_point_values()).
# NULL when there is none of them; a node found nowhere is absent.
.bt_apply_modifiers_state <- function(fit, nodes, model_samples){

  if(length(nodes) == 0L){
    return(NULL)
  }
  read <- function(names){
    names <- unique(names)
    if(!is.null(model_samples)){
      samples <- as.matrix(model_samples)
      columns <- colnames(samples)[colnames(samples) %in% names |
                                     .bt_parameter_coordinates_base(colnames(samples)) %in% names]
      return(samples[, columns, drop = FALSE])
    }
    coordinates <- parameter_coordinates(fit)
    available <- coordinates$coordinate_name[coordinates$monitor_status %in% c("sampled", "structural")]
    columns <- available[available %in% names | .bt_parameter_coordinates_base(available) %in% names]
    if(length(columns) == 0L){
      return(NULL)
    }
    as.matrix(JAGS_materialize_draws(fit, parameters = columns, include_internal = TRUE))
  }
  state <- read(nodes)
  n_draws <- if(!is.null(model_samples)) NROW(as.matrix(model_samples)) else
    sum(vapply(coda::as.mcmc.list(fit), NROW, integer(1)))
  if(is.null(state)){
    state <- matrix(numeric(), nrow = n_draws, ncol = 0L)
  }
  found <- function(node) node %in% colnames(state) || any(.bt_parameter_coordinates_base(colnames(state)) == node)
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  designs <- attr(fit, "formula_design", exact = TRUE)
  constants <- .bt_apply_modifiers_constants(fit, NULL)
  for(node in nodes){
    if(found(node)){
      next
    }
    if(node %in% names(constants)){
      state <- cbind(state, matrix(constants[[node]], nrow = n_draws, ncol = 1L, dimnames = list(NULL, node)))
      next
    }
    for(design in designs){
      owner <- design$point_expression_owner
      if(!is.list(owner) || !node %in% names(owner$points)){
        next
      }
      prior <- if(is.prior(prior_list[[node]])) prior_list[[node]] else owner$prior_list[[node]]
      if(!is.prior.point(prior) || !is.expression(prior$parameters[["location"]])){
        next
      }
      parents <- read(setdiff(all.vars(prior$parameters[["location"]][[1L]]), names(owner$data)))
      values <- tryCatch(.bt_formula_point_values(node, prior, design, samples = parents, n_draws = n_draws),
                         error = function(e) NULL)
      if(!is.null(values)){
        state <- cbind(state, matrix(values[, 1L], ncol = 1L, dimnames = list(NULL, node)))
        break
      }
    }
  }

  state
}

# The per-draw values of the multiplier declaration 'declaration' of the
# applied quantity 'quantity': a number; a parameter read from the draws
# 'state' or from the constants of the fit; an expression evaluated draw by
# draw from those.
.bt_apply_modifiers_multiplier_values <- function(declaration, state, constants, n_draws, quantity, owner){

  if(identical(declaration$type, "constant")){
    return(rep(declaration$value, n_draws))
  }
  name <- declaration$name
  if(!.bt_formula_multiplier_is_expression(name)){
    if(name %in% colnames(state)){
      return(as.numeric(state[, name]))
    }
    if(name %in% names(constants)){
      return(rep(unname(constants[[name]]), n_draws))
    }
    .bt_apply_modifiers_missing_stop(paste0("quantity '", quantity$canonical_name, "' is"), name)
  }

  refuse <- function(detail){
    stop(structure(
      list(
        message = paste0(
          "The applied quantity '", quantity$canonical_name, "' is unavailable: its 'multiply_by' ",
          "multiplier '", name, "' is an expression that cannot be evaluated from the draws of the fit (",
          detail, "). Name a model parameter in 'multiply_by', or use the declared quantity ",
          "('apply_modifiers = FALSE')."
        ),
        call = NULL, parameter = quantity$formula_parameter,
        term = if(is.character(owner) && !is.na(owner)) owner else quantity$canonical_name,
        expression = name
      ),
      class = c("BayesTools_formula_multiplier_expression", "BayesTools_formula_multiplier",
                "BayesTools_apply_modifiers_unavailable", "error", "condition")
    ))
  }
  spec <- tryCatch(.bt_formula_expression_specs(
    list(name), data_names = names(constants),
    parameter_names = setdiff(.bt_formula_expression_parameter_roots(state), names(constants)),
    allow_unresolved = TRUE)[[1L]], error = identity)
  if(inherits(spec, "error")){
    refuse(conditionMessage(spec))
  }
  unresolved <- c(spec$unresolved_dependencies,
                  if("i" %in% .bt_formula_expression_symbols(spec$parsed)) "i")
  if(length(unresolved) > 0L){
    refuse(paste0("it reads ", paste0("'", unresolved, "'", collapse = ", "),
                  ", which neither the draws nor the constants of the fit hold"))
  }
  data <- as.list(constants[spec$data_dependencies])
  context <- paste0("The multiplier of '", quantity$canonical_name, "'")
  draws <- lapply(spec$parameter_dependencies, function(node){
    .bt_formula_expression_parameter_draws(state, NULL, node, n_draws, context)
  })
  names(draws) <- spec$parameter_dependencies

  vapply(seq_len(n_draws), function(draw){
    parameters <- lapply(draws, .bt_formula_expression_parameter_value, draw = draw)
    tryCatch(.bt_formula_expression_eval(spec, data, 1L, parameters, context, mode = "point"),
             error = function(e) refuse(conditionMessage(e)))
  }, numeric(1))
}

# The per-draw factor of the applied quantity 'quantity' with a "multiply"
# modifier: its multiplier to the power of the modifier (the absolute
# multiplier of an SD), over the draws 'state' of the multiplier nodes.
.bt_apply_modifiers_factor <- function(fit, quantity, state, n_draws){

  modifier <- quantity$extraction_key[[1L]]$modifier
  constants <- .bt_apply_modifiers_constants(fit, quantity$formula_parameter)
  values <- lapply(modifier$declarations, .bt_apply_modifiers_multiplier_values, state = state,
                   constants = constants, n_draws = n_draws, quantity = quantity, owner = modifier$owner)
  if(any(!is.finite(unlist(values)))){
    .bt_formula_transform_stop(paste0("The multiplier of the applied quantity '", quantity$canonical_name,
                                      "' is not finite in some draws."), reason = "nonfinite_transform")
  }
  # (a correlation: the product of the signs of the multipliers of its sides,
  # undefined where one is zero, an SD of the pair then being zero)
  if(isTRUE(modifier$sign)){
    signs <- Reduce(`*`, lapply(values, sign))
    signs[signs == 0] <- NA_real_
    return(signs)
  }
  values <- values[[1L]]
  if(isTRUE(modifier$sd) && modifier$power == 1L){
    values <- abs(values)
  }

  if(modifier$power == 2L){
    return(.bt_apply_modifiers_product(values, values, quantity$canonical_name))
  }
  values
}

# Keep genuine zeros and undefined correlations. Reject a product that
# overflows or loses a nonzero draw, including when squaring a multiplier.
.bt_apply_modifiers_product <- function(x, y, name){

  product <- x * y
  if(any(is.infinite(product) | (product == 0 & x != 0 & y != 0), na.rm = TRUE)){
    .bt_formula_transform_stop(paste0("Applying the multiplier of '", name,
      "' exceeds the numeric range. Rescale the multiplier or request the declared quantity."),
      reason = "nonfinite_transform")
  }
  product
}

# The draws 'draws' (an mcmc.list of the quantities 'quantities' of the
# applied catalog, evaluated as declared) with the "multiply" modifiers
# applied. 'model_samples' are supplied draws of the fitted coordinates, the
# only source of the multipliers when given.
.bt_apply_modifiers_multiply <- function(fit, draws, quantities, model_samples){

  basis <- which(vapply(quantities$extraction_key, function(key){
    identical(key$modifier$route, "basis")
  }, logical(1)))
  if(length(basis)){
    values <- .bt_applied_basis_draws(fit, quantities[basis, , drop = FALSE], model_samples)
    position <- 0L
    for(chain in seq_along(draws)){
      rows <- position + seq_len(nrow(draws[[chain]]))
      draws[[chain]][, basis] <- values[rows, , drop = FALSE]
      position <- position + length(rows)
    }
  }
  multiply <- which(vapply(quantities$extraction_key, function(key){
    identical(key$modifier$route, "multiply")
  }, logical(1)))
  if(length(multiply) == 0L){
    return(draws)
  }
  n_draws <- sum(vapply(draws, NROW, integer(1)))
  nodes <- unique(unlist(lapply(quantities$extraction_key[multiply], function(key) key$modifier$nodes),
                         use.names = FALSE))
  state <- .bt_apply_modifiers_state(fit, nodes, model_samples)
  if(!is.null(state) && nrow(state) != n_draws){
    stop("The draws of the multipliers do not align with the draws of the applied quantities.", call. = FALSE)
  }
  factors <- lapply(multiply, function(i){
    .bt_apply_modifiers_factor(fit, quantities[i, , drop = FALSE], state, n_draws)
  })
  position <- 0L
  for(chain in seq_along(draws)){
    rows <- position + seq_len(nrow(draws[[chain]]))
    for(j in seq_along(multiply)){
      if(length(rows)){
        column <- multiply[[j]]
        draws[[chain]][, column] <- .bt_apply_modifiers_product(
          draws[[chain]][, column], factors[[j]][rows], quantities$canonical_name[[column]])
      }
    }
    position <- position + length(rows)
  }

  draws
}

# ---------------------------------------------------------------------------- #
# The interface outside the catalog draws
# ---------------------------------------------------------------------------- #

# The hypothesis provider 'provider' with the resolved switch of a request
# ('apply_modifiers') in its element 'apply_modifiers', which its callbacks
# read (never an argument of a callback). TRUE requires a provider that
# declares the capability ('apply_modifiers_capable').
.hypothesis_model_apply_modifiers <- function(provider, apply_modifiers,
                                              caller = provider[["caller"]]){

  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)
  if(apply_modifiers && !isTRUE(provider[["apply_modifiers_capable"]])){
    stop(.bt_apply_modifiers_condition(
      paste0(
        "'apply_modifiers = TRUE' is not available in ", caller, " for this model: its hypothesis ",
        "provider (build '", provider[["build"]], "') does not declare applied formula modifiers ",
        "('apply_modifiers_capable'). Use 'apply_modifiers = FALSE'."
      ),
      class = "BayesTools_apply_modifiers_provider",
      build = provider[["build"]]
    ))
  }
  object <- if(inherits(provider[["fit"]], "BayesTools_fit")) provider[["fit"]] else provider[["object"]]
  provider[["apply_modifiers"]] <- .bt_apply_modifiers_resolve(apply_modifiers, caller, object)

  provider
}

# The selection of the declared catalog (of the predictor scale of the
# selection 'selection') with the quantities of 'selection'.
.bt_apply_modifiers_declared_rows <- function(fit, selection){

  catalog <- parameter_catalog(fit, transform_scaled = identical(selection$predictor_scale, "original"),
                               apply_modifiers = FALSE)
  rows <- match(selection$quantity_id, catalog$quantities$quantity_id)

  .bt_parameter_selection_new(catalog, catalog$quantities[rows, , drop = FALSE])
}

# Whether the multipliers of the modifier 'modifier' are certified nonzero
# from their declarations: numbers other than 0, and parameters or
# expressions whose declared law is nonzero with probability one.
.bt_apply_modifiers_certified_nonzero <- function(modifier){

  !isTRUE(modifier$gated) &&
    all(vapply(modifier$declarations, .bt_apply_modifiers_nonzero, logical(1), laws = modifier$laws))
}

# The gate states of the applied quantity 'quantity' (a row of the applied
# catalog) from the states 'states' of the declared quantity: the same states
# when the multipliers are certified nonzero and every atom of the declared
# quantity is at zero (where the multiplier keeps it); refused otherwise,
# where the atoms of the applied quantity need its applied law.
.bt_apply_modifiers_gate_states <- function(quantity, states){

  modifier <- quantity$extraction_key[[1L]]$modifier
  if(is.null(modifier) || isTRUE(modifier$declared_law)){
    return(states)
  }
  atoms_at_zero <- is.null(states) || (isTRUE(states$known) &&
    all(is.na(states$atom) | states$atom == 0) &&
    (is.null(states$prior_atoms) || all(states$prior_atoms$x == 0)))
  if(!.bt_apply_modifiers_certified_nonzero(modifier) || !atoms_at_zero){
    .bt_apply_modifiers_unsupported("parameter_gate_states()", paste0(
      "the atoms of the applied quantity '", quantity$canonical_name, "' need its applied law: ",
      if(!atoms_at_zero) "its declared atoms are not all at zero" else
        "its multiplier is not certified nonzero from its declaration"
    ))
  }

  states
}

# The draw metadata 'apply_modifiers' = FALSE (the declared quantities) on
# every element of the samples list 'samples' and on the list itself.
.bt_apply_modifiers_mark_declared <- function(samples){

  for(name in names(samples)){
    samples[[name]] <- .bt_meta_set(samples[[name]], "apply_modifiers", FALSE)
  }

  .bt_meta_set(samples, "apply_modifiers", FALSE)
}

# The samples 'samples' (one posterior, or a list of them and each of its
# elements) with the draw metadata 'declared_modifiers' when the fit 'fit'
# declares a modifier: their priors no longer carry it (the element priors
# of the declared quantities), and the functions without applied modifiers
# refuse them under TRUE (.bt_samples_have_modifiers()).
.bt_apply_modifiers_mark_source <- function(samples, fit){

  if(!.bt_fit_has_modifiers(fit)){
    return(samples)
  }
  if(is.list(samples)){
    for(name in names(samples)){
      samples[[name]] <- .bt_meta_set(samples[[name]], "declared_modifiers", TRUE)
    }
  }

  .bt_meta_set(samples, "declared_modifiers", TRUE)
}

# Refuses supplied draws of the fitted coordinates (the argument 'argument' of
# the caller: a matrix, an mcmc chain, an mcmc.list, a list of them at any
# depth, or a fit, whose chains are its 'mcmc') when they or any of their
# elements record applied quantities, which are not the fitted coordinates
# the caller reads. (A marker the caller stripped, as.matrix() of a list of
# chains, is the caller's.)
.bt_apply_modifiers_supplied_check <- function(model_samples, argument = "model_samples"){

  if(.bt_apply_modifiers_marked(model_samples)){
    stop(.bt_apply_modifiers_condition(
      paste0(
        "The supplied '", argument, "' are draws of applied quantities ('apply_modifiers = TRUE'), not ",
        "the fitted coordinates of the model. Supply the fitted draws of the model."
      ),
      class = "BayesTools_apply_modifiers_supplied"
    ))
  }

  invisible(TRUE)
}

# Whether 'x' or an element of it (a list of any depth) records applied
# quantities. The marker is read from the metadata container without the
# check that the metadata describe the current values (an edited chain keeps
# what it records; the consumers of value-dependent metadata check them).
# A fit is its own marker and its chains ('mcmc'), not its other fields
# (observed data, saved outputs); a list is walked as its elements
# (unclassed: as.list() of a classed list such as POSIXlt returns the same
# class), up to the first marker.
.bt_apply_modifiers_marked <- function(x){

  if(isTRUE(.bt_meta_container(x)[["apply_modifiers"]])){
    return(TRUE)
  }
  if(inherits(x, c("BayesTools_fit", "runjags"))){
    return(.bt_apply_modifiers_marked(.bt_chains(x)))
  }
  if(is.list(x)){
    for(element in unclass(x)){
      if(.bt_apply_modifiers_marked(element)) return(TRUE)
    }
  }
  FALSE
}

# A table of applied samples must request the same units. The ensemble
# table can also apply the modifiers of retained formula states.
.bt_apply_modifiers_resolve_samples <- function(apply_modifiers, samples, caller){

  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)
  if(!apply_modifiers) .bt_apply_modifiers_supplied_check(samples, "samples")

  .bt_apply_modifiers_resolve(apply_modifiers, caller,
                              has_modifiers = apply_modifiers &&
                                (.bt_apply_modifiers_marked(samples) || .bt_samples_have_modifiers(samples)))
}
