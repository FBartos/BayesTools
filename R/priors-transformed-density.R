# The densities of the monitored coefficient columns of 'prior_list' on the
# original scale. 'parameters' restricts them to the prior columns of those
# parameters (all parameters by default). 'memo' is the per-fit memo of
# .bt_prior_density_memo(): the context and each column density are computed
# once per distinct set of inputs and reused by later calls, which return the
# very objects the first call built. 'formula_design' is the part of the fitted
# design that the original-scale random-effect SDs need (see
# .prior_density_context()); it is one of the inputs of the memo, as is
# 'apply_modifiers' (the densities of the declared coefficients, FALSE, are
# the only ones computed in this version).
.generate_transformed_prior_densities <- function(prior_list, column_names, formula_scale = NULL,
                                                  conditional = NULL, conditional_rule = "AND",
                                                  condition_event = NULL,
                                                  n_grid = .prior_linear_density_default_grid(),
                                                  tail_prob = .prior_linear_density_tail_prob(),
                                                  parameters = NULL, memo = NULL,
                                                  formula_design = NULL,
                                                  apply_modifiers){

  check_bool(apply_modifiers, "apply_modifiers", allow_NA = FALSE)
  if(apply_modifiers){
    stop("Internal error: transformed prior densities of applied modifiers are not available.", call. = FALSE)
  }

  # The densities describe monitored coefficient columns, which are the raw
  # JAGS nodes: a formula prior's 'multiply_by' scales only the linear
  # predictor, never the coefficient itself.
  prior_list <- .marginal_posterior_strip_multiply_by(prior_list)

  entry <- .bt_prior_density_memo_entry(memo, list(
    prior_list, column_names, formula_scale, conditional, conditional_rule,
    condition_event, n_grid, tail_prob, formula_design, apply_modifiers
  ))
  context <- entry$context
  if(is.null(context)){
    context <- .prior_density_build_context(
      prior_list       = prior_list,
      column_names     = column_names,
      formula_scale    = formula_scale,
      n_grid           = n_grid,
      tail_prob        = tail_prob,
      conditional      = conditional,
      conditional_rule = conditional_rule,
      condition_event  = condition_event,
      formula_design   = formula_design
    )
    entry$context <- context
  }

  requested <- names(prior_list)
  if(!is.null(parameters)){
    requested <- intersect(requested, parameters)
  }
  prior_columns <- unlist(lapply(requested, function(parameter){
    .prior_linear_prior_columns(parameter, prior_list[[parameter]])
  }), use.names = FALSE)
  prior_columns <- intersect(prior_columns, column_names)

  out <- list()
  unavailable <- NULL
  unavailable_holder <- list()
  for(parameter in prior_columns){
    density <- entry$densities[[parameter]]
    if(is.null(density)){
      density <- tryCatch(.generate_transformed_prior_density(
        parameter    = parameter,
        context      = context,
        prior_list   = prior_list,
        column_names = column_names,
        n_grid       = n_grid,
        tail_prob    = tail_prob
      ), BayesTools_formula_measure_unavailable = function(e) e)
      if(inherits(density, "BayesTools_formula_measure_unavailable")){
        unavailable_holder <- .bt_formula_measure_mark(unavailable_holder, parameter, "prior_density",
          if(is.null(density$detail)) conditionMessage(density) else density$detail,
          cause = density$reason, diagnostics = density$diagnostics)
        unavailable <- .bt_meta_get(unavailable_holder, "measure_unavailable")
        out[parameter] <- list(NULL)
        next
      }
      entry$densities[[parameter]] <- density
    }
    out[[parameter]] <- density
  }

  attr(out, "context") <- context
  class(out) <- c("prior_density_list", "list")
  if(!is.null(unavailable)) out <- .bt_meta_set(out, "measure_unavailable", unavailable)
  return(out)
}

.generate_transformed_prior_density <- function(parameter, context, prior_list,
                                                column_names, n_grid, tail_prob){

  weights <- .prior_density_coefficient_weights(column_names, parameter)
  source_transforms <- NULL
  output_transformation <- NULL
  if(length(context$transforms)) .bt_formula_context_check(context)
  for(transform in context$transforms){
    if(transform$log_intercept && identical(parameter, transform$intercept)){
      source_transforms <- stats::setNames("log", parameter)
      output_transformation <- "exp"
    }
  }
  .prior_density_from_context(context, weights, source_transforms = source_transforms,
    output_transformation = output_transformation)
}

# The per-fit memo of transformed prior densities, or NULL for a fit without a
# parameter map. It lives in the runtime cache of the fit's parameter map (see
# parameter_map_cache()), so it is bounded with that registry, dropped when the
# map's tables are replaced, and never saved with the fit.
.bt_prior_density_memo <- function(model){

  map <- attr(model, "parameter_map", exact = TRUE)
  if(!inherits(map, "BayesTools_parameter_map")){
    return(NULL)
  }

  parameter_map_cache(
    if(inherits(model, "BayesTools_fit")) parameter_map(model) else map,
    provider = "BayesTools",
    key      = "transformed_prior_densities",
    compute  = function(){
      memo <- new.env(parent = emptyenv())
      memo$entries <- list()
      memo
    }
  )
}

# Distinct input sets kept per fit: the two most recently used ones. One set of
# a fitted model holds 0.5-2 MB at the default grid, and the registry of maps
# keeps its memos alive until the map is replaced or evicted, so the total a
# session retains is bounded by this limit times the registry's map bound.
.bt_prior_density_memo_limit <- function(){
  2L
}

# The memo entry of the inputs 'key' (the environment holding their context and
# the densities computed so far). Entries are recognised by identical() inputs,
# so a modified prior list, scaling, grid or conditioning gets its own entry.
# The entries are ordered by use: a hit moves its entry to the front, and a
# new entry beyond the limit drops the least recently used one (a later request
# of the dropped inputs recomputes the same values). A NULL memo returns a fresh
# entry that nothing keeps.
.bt_prior_density_memo_entry <- function(memo, key){

  new_entry <- function(){
    entry <- new.env(parent = emptyenv())
    entry$key       <- key
    entry$context   <- NULL
    entry$densities <- new.env(parent = emptyenv())
    entry
  }
  if(!is.environment(memo)){
    return(new_entry())
  }

  entries <- memo$entries
  for(i in seq_along(entries)){
    if(.bt_content_memo_same(entries[[i]]$key, key)){
      if(i > 1L){
        memo$entries <- c(entries[i], entries[-i])
      }
      return(entries[[i]])
    }
  }

  entry <- new_entry()
  entries <- c(list(entry), entries)
  limit <- .bt_prior_density_memo_limit()
  if(length(entries) > limit){
    entries <- entries[seq_len(limit)]
  }
  memo$entries <- entries

  entry
}

#' @title Extract or Plot Transformed Prior Densities
#'
#' @description Extracts or plots a prior density after applying the same deterministic
#' coefficient transformation used for formula-scale back-transforms. The law
#' includes continuous densities and point masses. The
#' density is that of the monitored coefficient: a prior's \code{multiply_by}
#' scaling applies only to the linear predictor and is not applied here.
#'
#' @param prior_list named list of prior distributions.
#' @param column_names character vector of coefficient column names defining the
#' fitted parameter space.
#' @param formula_scale optional nested formula-scale metadata: the
#' \code{formula_scale} attribute of the fitted model
#' (\code{attr(fit, "formula_scale")}), which carries the fitted design of each
#' formula. Standardization information without the fitted design stops with a
#' \code{BayesTools_formula_transform_unavailable} error.
#' @param parameter the fitted coordinate name, or the factor term's name
#'   when requesting its level deviations with `factor_levels = TRUE`.
#' @param factor_levels whether a term containing a mean-difference or
#'   orthonormal factor should use the marginal of each displayed cell from
#'   its compiled design. This includes a multi-coordinate term when predictor
#'   scaling leaves its coefficient coordinates unchanged. The default returns
#'   the law of one coefficient. With level projection the result is a named
#'   list of `prior_linear_density` objects, including structural point masses.
#' @param omit_identity return \code{NULL} when the coefficient transformation
#' is the identity. This allows a caller to use the original prior object.
#' When `factor_levels = TRUE`, mixed factor codings or a coefficient
#' prior without a shared spherical level law can require individual
#' cell marginals even on the fitted predictor scale.
#' @param n_points number of plotting points. A prior density that needs
#' numerical integration (a Gaussian convolution, a scale mixture, or a sum of
#' two non-normal terms) is plotted at no more than 200 equally spaced points
#' plus its support bounds, jumps, peaks and atoms.
#' @param x_range optional plotting range on the untransformed scale.
#' @param transformation optional output transformation passed to the prior
#' plotting machinery.
#' @param transformation_arguments optional list of transformation arguments.
#' @param transformation_settings whether \code{x_range} is supplied on the
#' transformed scale.
#' @param plot_type either \code{"base"} or \code{"ggplot"}.
#' @param par_name optional plotting label.
#' @param ... additional plotting arguments.
#'
#' @return \code{transformed_prior_density()} returns the original-predictor-scale
#' coefficient law as a \code{prior_linear_density} object, including its point
#' masses. For a projected factor term it returns a `factor_prior_densities`
#' list of marginal laws named by the compiled factor cells. Its print
#' method summarizes atom probabilities and continuous mass by cell, with
#' the support hull when it can be derived from the recorded measure. With
#' \code{omit_identity = TRUE} it returns \code{NULL} when the existing
#' prior already represents the requested display.
#' For an individual coefficient of a compiled transform, its law records
#' its \code{formula_coefficient_transform} and \code{formula_coefficient_target}
#' attributes as in [JAGS_formula_prior_density()].
#' For \code{plot_type = "base"}, \code{plot_transformed_prior()} invisibly returns base-plot metadata.
#' For \code{plot_type = "ggplot"}, returns a \code{ggplot} object. Returns
#' \code{NULL} when the requested parameter is an identity transform and no
#' output transformation was requested. An unchanged multi-coordinate
#' non-centered factor also returns \code{NULL} with \code{factor_levels = TRUE}:
#' the caller plots its declared prior, including any output transformation.
#' A parameter without a prior in
#' \code{prior_list} stops with an error. A prior density that is unavailable
#' stops with an error of class \code{BayesTools_formula_measure_unavailable};
#' in particular, the standard deviation of a random-effect block with a scaled
#' column has no density on this route (it needs the fitted design of the
#' block) and is refused rather than returned as an identity.
#'
#' @seealso [plot_prior_list()] [transform_scale_samples()]
#' @export
plot_transformed_prior <- function(prior_list, column_names, formula_scale = NULL,
                                   parameter, n_points = 1000, x_range = NULL,
                                   transformation = NULL,
                                   transformation_arguments = NULL,
                                   transformation_settings = FALSE,
                                   plot_type = c("base", "ggplot"),
                                   par_name = NULL, ..., factor_levels = FALSE){

  check_int(n_points, "n_points", lower = 2)
  check_real(x_range, "x_range", check_length = 2, allow_NULL = TRUE)
  plot_type <- match.arg(plot_type)
  .check_transformation_input(transformation, transformation_arguments, transformation_settings)

  # An unchanged whole term with no level-deviation projection still uses
  # its declared prior renderer, which applies any output-axis transformation.
  owner <- if(isTRUE(factor_levels)) prior_list[[parameter]]
  declared_factor_plot <- .bt_prior_is_factor_family(owner) &&
    is.null(.factor_display_centered_contrast(owner)) &&
    length(.prior_linear_prior_columns(parameter, owner)) > 1L
  law <- transformed_prior_density(
    prior_list, column_names, formula_scale, parameter,
    omit_identity = is.null(transformation) || declared_factor_plot, factor_levels = factor_levels
  )
  if(is.null(law)) return(NULL)

  if(inherits(law, "factor_prior_densities")){
    levels <- names(law)
    data <- .factor_prior_laws_plot_data(law, seq_along(law), levels, levels,
      n_points, x_range, transformation, transformation_arguments, transformation_settings)
    return(.plot_prior_list.factor(data, plot_type = plot_type,
      par_name = if(is.null(par_name)) parameter else par_name, ...))
  }

  plot_data <- .prior_linear_density_to_plot_data(
    law,
    n_points                 = n_points,
    x_range                  = x_range,
    transformation           = transformation,
    transformation_arguments = transformation_arguments,
    transformation_settings  = transformation_settings
  )

  .plot_prior_list.both(
    plot_data = plot_data,
    plot_type = plot_type,
    par_name  = if(is.null(par_name)) parameter else par_name,
    ...
  )
}

#' @rdname plot_transformed_prior
#' @export
transformed_prior_density <- function(prior_list, column_names, formula_scale = NULL,
                                      parameter, omit_identity = FALSE, factor_levels = FALSE){

  check_list(prior_list, "prior_list")
  check_char(column_names, "column_names", check_length = FALSE)
  check_list(formula_scale, "formula_scale", allow_NULL = TRUE)
  check_char(parameter, "parameter")
  check_bool(omit_identity, "omit_identity", allow_NA = FALSE)
  check_bool(factor_levels, "factor_levels", allow_NA = FALSE)
  owner <- prior_list[[parameter]]
  whole_factor <- factor_levels && .bt_prior_is_factor_family(owner)
  project <- whole_factor && !is.null(.factor_display_centered_contrast(owner))
  if(project && !.bt_factor_metadata_complete(owner)){
    .bt_stop_incomplete_factor_metadata(parameter)
  }
  coordinates <- if(whole_factor) .prior_linear_prior_columns(parameter, owner) else parameter
  if(!all(coordinates %in% column_names)){
    stop("Parameter '", parameter, "' was not found in 'column_names'.", call. = FALSE)
  }
  owners <- if(whole_factor) parameter else .prior_linear_active_parameters(prior_list, stats::setNames(1, parameter))
  if(!length(owners)){
    stop("The prior density of '", parameter, "' is unavailable: 'prior_list' has no prior ",
         "for it. Supply the prior of the parameter or an identity parameter.", call. = FALSE)
  }

  multi <- length(coordinates) > 1L
  identity <- (omit_identity || multi) && all(vapply(coordinates, function(coordinate){
    .plot_transformed_prior_is_identity(prior_list, column_names, formula_scale, coordinate)
  }, logical(1)))
  if(omit_identity && identity && !(project && .bt_factor_needs_cell_priors(owner))){
    # the caller would plot the declared prior, which has no density when it
    # is improper
    .bt_refuse_improper_density(.marginal_posterior_strip_multiply_by(prior_list),
                                stats::setNames(rep(1, length(coordinates)), coordinates))
    return(NULL)
  }
  if(multi && (!identity || !project)){
    stop("A multi-coordinate whole-factor prior requires unchanged coefficient coordinates ",
         "and a compiled level-deviation design. Select a single coefficient for its law.", call. = FALSE)
  }
  if(project){
    design <- .factor_term_design_from_metadata(owner)
    weights <- design$design
    colnames(weights) <- coordinates
    rownames(weights) <- design$cell_names
    context <- .prior_density_build_context(.marginal_posterior_strip_multiply_by(prior_list),
      column_names = coordinates, formula_scale = formula_scale)
    laws <- .factor_prior_level_laws(context, weights, seq_len(nrow(weights)))
    return(structure(stats::setNames(laws, design$cell_names),
      class = c("factor_prior_densities", "list")))
  }

  prior_densities <- .generate_transformed_prior_densities(
    prior_list    = prior_list,
    column_names  = parameter,
    formula_scale = formula_scale,
    parameters    = owners,
    apply_modifiers = FALSE
  )
  .bt_formula_measure_check(prior_densities, "prior_density", parameter)
  law <- prior_densities[[parameter]]
  transforms <- attr(prior_densities, "context", exact = TRUE)$transforms
  for(transform in transforms){
    if(parameter %in% transform$descriptor$target_names){
      attr(law, "formula_coefficient_transform") <- transform$descriptor
      attr(law, "formula_coefficient_target") <- parameter
      break
    }
  }
  law
}

#' @export
print.factor_prior_densities <- function(x, ...){

  for(level in names(x)){
    law <- x[[level]]
    points <- law$points
    entries <- character()
    if(NROW(points)){
      rows <- seq_len(min(3L, nrow(points)))
      entries <- paste0("P(X = ", format(points$x[rows], digits = 6L, trim = TRUE), ") = ",
                        format(points$p[rows], digits = 6L, trim = TRUE))
      if(nrow(points) > length(rows)){
        entries <- c(entries, paste0(nrow(points) - length(rows), " additional atoms"))
      }
    }
    if(!is.null(law$density) && law$density$mass > 0){
      entries <- c(entries, paste("continuous mass", format(law$density$mass, digits = 6L)))
      hull <- .prior_linear_density_support_hull(attr(law, "adaptive_evaluation", exact = TRUE))
      if(!is.null(hull)){
        entries <- c(entries, paste0("support hull [", paste(format(hull, digits = 6L, trim = TRUE),
                                                              collapse = ", "), "]"))
      }
    }
    cat(level, ": ", paste(entries, collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}

.plot_transformed_prior_is_identity <- function(prior_list, column_names, formula_scale, parameter){

  if(is.null(formula_scale) || length(formula_scale) == 0L){
    return(TRUE)
  }

  context <- .prior_density_build_context(
    prior_list    = prior_list,
    column_names  = column_names,
    formula_scale = formula_scale
  )

  # This route has no fitted design: the SD of a random-effect block with a
  # scaled column is refused (no fitted design) and never an identity.
  if(length(.prior_density_context_random_sd_scale(context, parameter)) > 0L){
    return(FALSE)
  }

  for(transform in context$transforms){
    if(parameter %in% transform$descriptor$target_names){
      row <- match(parameter, transform$descriptor$targets$target)
      return(identical(transform$descriptor$targets$map_type[[row]], "identity"))
    }
  }
  TRUE
}

.prior_factor_level_weight_matrix <- function(sample_metadata, parameter, samples = NULL){

  metadata <- sample_metadata
  if(!is.null(samples)){
    metadata <- .add_factor_metadata_from_named_objects(metadata)
  }

  # A null model contributes a scalar point to the model mixture. The
  # factor owner supplies the columns of the fitted coefficient design.
  prior <- attr(metadata, "prior_list", exact = TRUE)
  if(!is.null(prior) && !is.prior(prior)){
    factors <- Filter(.bt_prior_is_factor_family, prior)
    prior <- if(length(factors)) factors[[1L]]
  }
  prior_columns <- if(is.prior(prior)) .prior_linear_prior_columns(parameter, prior)

  if(!is.null(.factor_display_centered_contrast(metadata)) ||
     inherits(metadata, "mixed_posteriors.treatment_transformed") ||
     inherits(metadata, "mixed_posteriors.ordered_transformed")){
    design_info <- .factor_term_design_from_metadata(metadata)
    weights <- design_info$design
    rownames(weights) <- .bt_label(
      .bt_label_factor_level_parts(
        parameter      = parameter,
        x              = metadata,
        transformation = if(inherits(metadata, "mixed_posteriors.treatment_transformed")){
          "none"
        }else if(isTRUE(attr(metadata, "ordered", exact = TRUE)) ||
                 inherits(metadata, "mixed_posteriors.ordered_transformed")){
          .transformed_factor_relation("mixed_posteriors.ordered_transformed")
        }else{
          "dif"
        }
      ),
      style = "selector"
    )
    colnames(weights) <- if(length(prior_columns) == ncol(weights)){
      prior_columns
    }else{
      colnames(as.matrix(sample_metadata))
    }
    return(weights)
  }

  raw_columns <- colnames(as.matrix(sample_metadata))
  weights <- diag(length(raw_columns))
  rownames(weights) <- raw_columns
  colnames(weights) <- if(length(prior_columns) == ncol(weights)){
    prior_columns
  }else{
    raw_columns
  }
  return(weights)
}
