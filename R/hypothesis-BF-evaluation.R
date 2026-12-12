

.hypothesis_expression_key <- function(text) {

  .hypothesis_expression_ast_key(.hypothesis_parse_expression(text))
}

.hypothesis_expression_ast_key <- function(expr){

  canonicalize <- function(node){
    if(identical(.hypothesis_call_name(node), "(")){
      return(canonicalize(node[[2L]]))
    }
    if(!is.call(node)){
      return(node)
    }
    as.call(c(
      list(node[[1L]]),
      lapply(as.list(node[-1L]), canonicalize)
    ))
  }
  .hypothesis_expression_text(canonicalize(expr))
}


.hypothesis_side_expression <- function(side) {

  .bt_hypothesis_node_language(side[["expression"]])
}


.hypothesis_region_scalar_expressions <- function(expr) {

  if(!is.call(expr)){
    return(NA_character_)
  }

  fun <- .hypothesis_call_name(expr)
  if(is.null(fun)){
    return(NA_character_)
  }
  if(fun == "("){
    return(.hypothesis_region_scalar_expressions(expr[[2L]]))
  }
  if(fun %in% c("&", "|")){
    return(unlist(lapply(as.list(expr[-1L]),
                         .hypothesis_region_scalar_expressions),
                  use.names = FALSE))
  }
  if(fun == "!"){
    return(.hypothesis_region_scalar_expressions(expr[[2L]]))
  }
  if(fun %in% c("<", "<=", ">", ">=")){
    lhs <- expr[[2L]]
    rhs <- expr[[3L]]
    lhs_symbols <- .hypothesis_expression_symbols(lhs)
    rhs_symbols <- .hypothesis_expression_symbols(rhs)

    if(length(lhs_symbols) > 0L && length(rhs_symbols) > 0L){
      return(.hypothesis_expression_ast_key(call("-", lhs, rhs)))
    }
    if(length(lhs_symbols) > 0L && length(rhs_symbols) == 0L){
      return(.hypothesis_expression_ast_key(lhs))
    }
    if(length(lhs_symbols) == 0L && length(rhs_symbols) > 0L){
      return(.hypothesis_expression_ast_key(rhs))
    }
  }

  return(NA_character_)
}


.hypothesis_direct_symbol <- function(expr_text) {

  expr <- .hypothesis_parse_expression(expr_text)
  if(is.name(expr)){
    return(as.character(expr))
  }

  return(NULL)
}


.hypothesis_region_mass <- function(quantity, side, prior) {

  if(identical(side$type, "unconstrained")){
    return(structure(1, route = "deterministic", log_mass = 0))
  }

  if(prior){
    deterministic <- .hypothesis_prior_object_region_mass(quantity, side)
    if(!is.null(deterministic)) return(deterministic)
    if(!is.null(quantity$prior_density) && !is.null(quantity$parameter)){
      deterministic <- .hypothesis_prior_density_prob(quantity$prior_density, side,
        quantity$parameter, deterministic_only = TRUE, with_diagnostics = TRUE)
      if(!is.null(deterministic)) return(deterministic)
    }
    deterministic <- .hypothesis_level_region_mass(quantity, side)
    if(!is.null(deterministic)) return(deterministic)
  }
  if(prior && !.hypothesis_quantity_has_prior_draws(quantity)){
    if(is.null(quantity$prior_density)){
      .hypothesis_stop_no_prior_density(quantity$posterior_marginal, "Prior information is required for region hypotheses.")
    }
    mass <- .hypothesis_prior_density_prob(quantity$prior_density, side, quantity$parameter,
      with_diagnostics = TRUE)
  }else{
    draws <- if(prior) .hypothesis_quantity_prior_draws(quantity) else quantity$posterior_draws
    mass <- .hypothesis_draw_region_mass(side, draws)
    attr(mass, "route") <- "sampled"
  }
  mass
}

# Prior mass of a region over explicit levels of one factor whose comparisons
# are all of one linear combination of the levels (a single level is the
# combination with coefficient 1): the exact mass under the joint-context
# density of that combination, the density the point route uses, instead of
# sampled joint-context draws. NULL (the sampled route) for nonlinear
# expressions, comparisons of different combinations, and levels without a
# certifiable joint prior; levels in incompatible weight spaces, and a
# threshold or scaled coefficient the exact route cannot represent
# ('boundary_range', 'coefficient_range'), also keep the sampled route, any
# other refusal propagates. A combination whose level weights all cancel is the
# constant of its offset: its region mass is zero or one.
.hypothesis_level_region_mass <- function(quantity, side) {

  if(is.null(quantity[["posterior_marginals"]])){
    return(NULL)
  }
  expression <- .hypothesis_side_expression(side)
  marginals <- .hypothesis_symbol_marginals(quantity, .hypothesis_expression_symbols(expression))
  if(is.null(marginals)){
    return(NULL)
  }
  target <- .bt_hypothesis_linear_target_name
  rewritten <- tryCatch(
    .hypothesis_level_region_rewrite(expression, target),
    BayesTools_hypothesis_region_numerical_unavailable = function(condition){
      if(condition[["reason"]] %in% c("boundary_range", "coefficient_range")) NULL else stop(condition)
    }
  )
  if(is.null(rewritten)){
    return(NULL)
  }
  combination <- tryCatch(
    .hypothesis_linear_level_combination(marginals, rewritten[["coefficients"]]),
    BayesTools_linear_target_unavailable = function(condition){
      if(identical(condition[["reason"]], "weight_space")) NULL else stop(condition)
    }
  )
  if(is.null(combination) || is.null(combination[["context"]])){
    return(NULL)
  }
  condition <- list(expression = .bt_hypothesis_ast_node(rewritten[["condition"]]))
  if(all(combination[["weights"]] == 0)){
    # A combination that is structurally constant after cancellation (the grand
    # mean of sum-to-zero level effects) is its constant offset, not sampled
    # round-off: the region has prior mass zero or one, and the prior-mass check
    # refuses it as it refuses an exactly cancelled A - A.
    constant <- stats::setNames(data.frame(combination[["offset"]]), target)
    mass <- .hypothesis_draw_region_mass(condition, constant)
    attr(mass, "route") <- "deterministic"
    return(mass)
  }
  prior_density <- .prior_density_from_context(
    combination[["context"]], combination[["weights"]],
    output_transformation           = "lin",
    output_transformation_arguments = list(a = combination[["offset"]], b = 1)
  )
  .hypothesis_prior_density_prob(prior_density, condition, target,
    deterministic_only = TRUE, with_diagnostics = TRUE)
}

# A region over levels as the same region over the scalar linear target symbol
# (the rewrite of hypothesis_linear_target()), through `(`, `!`, `&` and `|`:
# every comparison leaf must have the same scaled level coefficients. NULL for
# any other expression or for leaves of different combinations. Returns the
# rewritten condition and the level coefficients of the combination.
.hypothesis_level_region_rewrite <- function(expression, target) {

  coefficients <- NULL
  rewrite <- function(node){
    fun <- .hypothesis_call_name(node)
    if(is.null(fun)){
      return(NULL)
    }
    if(fun %in% c("(", "!")){
      inner <- rewrite(node[[2L]])
      return(if(is.null(inner)) NULL else as.call(list(node[[1L]], inner)))
    }
    if(fun %in% c("&", "|")){
      left  <- rewrite(node[[2L]])
      right <- rewrite(node[[3L]])
      return(if(is.null(left) || is.null(right)) NULL else
        as.call(list(node[[1L]], left, right)))
    }
    if(!fun %in% c("<", "<=", ">", ">=")){
      return(NULL)
    }
    comparison <- .hypothesis_affine_comparison(node, .hypothesis_expression_symbols(node))
    if(is.null(comparison) || length(comparison$form$coefficients) == 0L){
      return(NULL)
    }
    scaled <- .hypothesis_linear_target_scaled_coefficients(comparison$form, region = TRUE)
    if(is.null(coefficients)){
      coefficients <<- scaled
    }else if(!identical(coefficients, scaled)){
      return(NULL)
    }
    call(fun, as.name(target),
         .hypothesis_linear_target_divide(comparison$value, comparison$form$divisor, region = TRUE))
  }
  condition <- rewrite(expression)
  if(is.null(condition)) NULL else list(condition = condition, coefficients = coefficients)
}

.hypothesis_prior_object_region_mass <- function(quantity, side) {

  prior_object <- quantity$prior_object
  if(is.null(prior_object) || !is.prior.simple(prior_object) ||
     is.prior.point(prior_object) || is.prior.discrete(prior_object)) return(NULL)
  comparison <- .hypothesis_simple_parameter_comparison(side, quantity$parameter)
  if(is.null(comparison)) return(NULL)
  mass <- tryCatch(switch(comparison$operator,
    "<" = cdf(prior_object, comparison$value), "<=" = cdf(prior_object, comparison$value),
    ">" = ccdf(prior_object, comparison$value), ">=" = ccdf(prior_object, comparison$value)),
    BayesTools_numerical_unavailable = function(condition){
      .hypothesis_numerical_stop(condition$reason, "prior region probability",
        diagnostics = condition, region = TRUE)
    })
  if(length(mass) != 1L || !is.finite(mass) || mass < 0 || mass > 1){
    .hypothesis_numerical_stop("invalid_probability", "prior region probability",
      inputs = mass, region = TRUE)
  }
  mass <- as.numeric(mass)
  # Natural zero keeps its existing availability policy. For an accepted
  # positive mass, retain the backend log before natural subnormal rounding.
  if(mass > 0){
    lower_tail <- comparison$operator %in% c("<", "<=")
    log_mass <- tryCatch({
      if(.is_prior_default_range(prior_object)){
        .prior_simple_base_p(prior_object, comparison$value,
          lower.tail = lower_tail, log.p = TRUE)
      }else{
        lower <- prior_object$truncation[["lower"]]
        upper <- prior_object$truncation[["upper"]]
        if(comparison$value <= lower || comparison$value >= upper){
          0
        }else{
          bounds <- if(lower_tail) c(lower, comparison$value) else c(comparison$value, upper)
          .prior_simple_log_interval_mass(prior_object, bounds[[1L]], bounds[[2L]]) -
            .prior_simple_log_C(prior_object)
        }
      }
    }, BayesTools_numerical_unavailable = function(condition){
      .hypothesis_numerical_stop(condition$reason, "prior region log probability",
        diagnostics = condition, region = TRUE)
    })
    if(length(log_mass) != 1L || !is.finite(log_mass) || log_mass > 0){
      .hypothesis_numerical_stop("invalid_log_probability", "prior region log probability",
        inputs = log_mass, region = TRUE)
    }
    attr(mass, "log_mass") <- as.numeric(log_mass)
  }
  attr(mass, "route") <- "deterministic"
  attr(mass, "numerical_diagnostics") <- list(method = "distribution function", absolute_error = 0, convergence = TRUE)
  mass
}


.hypothesis_simple_parameter_comparison <- function(side, parameter) {

  if(is.null(parameter)){
    return(NULL)
  }

  expr <- .hypothesis_side_expression(side)
  expr <- .hypothesis_unwrap_parentheses(expr)
  if(!is.call(expr)){
    return(NULL)
  }
  op <- as.character(expr[[1L]])
  if(!op %in% c("<", "<=", ">", ">=")){
    return(NULL)
  }

  lhs <- expr[[2L]]
  rhs <- expr[[3L]]
  lhs_symbols <- .hypothesis_expression_symbols(lhs)
  rhs_symbols <- .hypothesis_expression_symbols(rhs)

  if(length(lhs_symbols) == 1L && identical(lhs_symbols, parameter) &&
     length(rhs_symbols) == 0L && is.name(lhs)){
    return(list(
      operator = op,
      value    = .hypothesis_parse_number(rhs)
    ))
  }

  if(length(rhs_symbols) == 1L && identical(rhs_symbols, parameter) &&
     length(lhs_symbols) == 0L && is.name(rhs)){
    return(list(
      operator = switch(op, "<" = ">", "<=" = ">=", ">" = "<", ">=" = "<="),
      value    = .hypothesis_parse_number(lhs)
    ))
  }

  NULL
}


.hypothesis_draw_region_mass <- function(side, draws) {

  values <- .hypothesis_draw_region_indicator(side, draws)

  return(mean(values))
}


.hypothesis_draw_region_indicator <- function(side, draws) {

  if(identical(side$type, "unconstrained")) return(rep(TRUE, NROW(draws)))

  expression <- .hypothesis_side_expression(side)
  values <- .hypothesis_structural_condition(expression, draws)
  if(is.null(values)) values <- .hypothesis_eval_condition(expression, draws)

  return(values)
}


.hypothesis_prior_density_prob <- function(prior_density, side, parameter, deterministic_only = FALSE,
                                            with_diagnostics = FALSE) {

  if(is.null(parameter)){
    stop("A quantity name is required for prior-density region tests.",
         call. = FALSE)
  }
  if(!inherits(prior_density, "prior_linear_density")){
    stop("Prior density is not a deterministic scalar prior density.",
         call. = FALSE)
  }

  comparison <- .hypothesis_simple_parameter_comparison(side, parameter)
  condition  <- .hypothesis_side_expression(side)

  # Densities with a structural representation (point masses, scalar and
  # normal distribution functions, conditional-normal quadratures, and finite
  # mixtures of them) give the region probability directly; the grid below
  # is used only for the other combinations and for regions that are not
  # unions of intervals.
  region <- .hypothesis_prior_region(condition, parameter)
  exact <- if(is.null(region)){
    NULL
  }else{
    tryCatch(.prior_linear_density_region_probability(prior_density, region),
      BayesTools_numerical_condition = function(condition){
        .hypothesis_numerical_stop(condition$reason, "prior region probability",
          diagnostics = condition, region = TRUE)
      })
  }
  if(is.null(exact) && isTRUE(deterministic_only)) return(NULL)
  if(is.null(exact) && isTRUE(attr(prior_density, "parameter_prior_density", exact = TRUE)$apply_modifiers)){
    .bt_applied_law_unavailable(parameter,
      "the region cannot be evaluated from the applied prior law. Use a scalar interval")
  }
  prob <- if(is.null(exact)){
    .hypothesis_prior_density_grid_prob(prior_density, comparison, condition,
                                        parameter)
  }else{
    as.numeric(exact)
  }

  # a quadrature total may exceed [0, 1] by at most its absolute error
  numerical_error <- if(is.null(exact)){
    0
  }else{
    attr(exact, "numerical_diagnostics", exact = TRUE)$absolute_error
  }
  probability_bound <- max(16 * .Machine$double.eps * max(1, abs(prob)),
                           numerical_error)
  if(!is.finite(prob) || prob < -probability_bound ||
     prob > 1 + probability_bound){
    stop(errorCondition(
      "Computed prior probability lies materially outside [0, 1].",
      class = c("BayesTools_prior_region_probability_rejected",
                "BayesTools_hypothesis_region"), call = NULL,
      probability = prob, absolute_error = numerical_error,
      probability_bound = probability_bound
    ))
  }
  prob <- max(0, min(1, prob))

  if(!isTRUE(with_diagnostics)) return(as.numeric(prob))
  if(!is.null(exact) && prob > 0){
    log_mass <- attr(exact, "log_mass", exact = TRUE)
    if(!is.null(log_mass)) attr(prob, "log_mass") <- log_mass
  }
  attr(prob, "route") <- if(is.null(exact)) "grid" else "deterministic"
  attr(prob, "numerical_diagnostics") <- if(is.null(exact)) NULL else
    attr(exact, "numerical_diagnostics", exact = TRUE)
  if(!is.null(exact) && is.null(attr(prob, "numerical_diagnostics"))){
    attr(prob, "numerical_diagnostics") <- list(method = "structural region probability", absolute_error = 0, convergence = TRUE)
  }
  return(prob)
}


# Region probability of one density grid: the continuous part is the linear
# interpolant of the grid ordinates, and point masses use the exact condition.
.hypothesis_prior_grid_probability <- function(density_object, comparison,
                                               condition, parameter) {

  prob <- 0
  if(!is.null(density_object[["density"]])){
    density <- density_object[["density"]]
    x <- density[["x"]]
    y <- density[["y"]]
    # Region and total masses both integrate the interpolant exactly
    # (trapezoid rule), so their ratio is independent of the grid's
    # Riemann-sum normalization.
    total <- .hypothesis_trapz(x, y)
    if(length(x) < 2L || !is.finite(total) || total <= 0){
      stop(errorCondition(
        paste0("The continuous prior density grid has no positive integrable ",
               "mass; the prior region probability is unavailable."),
        class = c("BayesTools_prior_region_grid_unavailable",
                  "BayesTools_hypothesis_region"), call = NULL,
        integral = total
      ))
    }
    inside <- if(!is.null(comparison)){
      .hypothesis_comparison_grid_integral(x, y, comparison)
    }else{
      .hypothesis_condition_grid_integral(x, y, condition, parameter)
    }
    prob <- prob + density[["mass"]] * inside / total
  }

  points <- density_object[["points"]]
  if(!is.null(points) && nrow(points) > 0L){
    inside <- .hypothesis_condition_indicator(
      condition, parameter, points[["x"]]
    )
    prob <- prob + sum(points[["p"]][inside])
  }
  prob
}

# Region probability from the prior-density grid of a density with
# provenance, refined until the documented criterion is met.
.hypothesis_prior_density_grid_prob <- function(prior_density, comparison,
                                                condition, parameter) {

  evaluate_probability <- function(density_object){
    .hypothesis_prior_grid_probability(
      density_object, comparison, condition, parameter
    )
  }

  # Point masses alone are exact; a continuous grid needs the provenance
  # that refines it.
  if(is.null(attr(prior_density, "adaptive_evaluation", exact = TRUE))){
    if(is.null(prior_density[["density"]]) ||
       !isTRUE(prior_density[["density"]][["mass"]] > 0)){
      return(evaluate_probability(prior_density))
    }
    .prior_linear_density_stop_no_provenance("region probability")
  }
  .prior_linear_density_check_grid(.prior_density_route_from_adaptive(
    attr(prior_density, "adaptive_evaluation", exact = TRUE)
  ), quantity = "probability")
  refinement <- .prior_linear_density_refine_grids(
    list(prior_density), 1, evaluate = evaluate_probability
  )
  if(!isTRUE(refinement$converged)){
    .prior_linear_density_stop_refinement(refinement, quantity = "probability")
  }
  refinement$total
}


# The region of a condition on 'parameter' whose relations are linear in it
# (e.g. 'theta > 0', '2 * theta < 1', combined with '&', '|', '!'): its
# continuous part as disjoint intervals, and the exact condition as the
# indicator of point masses. NULL for other conditions.
.hypothesis_prior_region <- function(condition, parameter) {

  expr <- .hypothesis_parse_expression(condition)
  intervals <- .hypothesis_region_intervals(expr, parameter)
  if(is.null(intervals)){
    return(NULL)
  }

  list(
    intervals = intervals,
    indicator = function(values){
      .hypothesis_condition_indicator(condition, parameter, values)
    }
  )
}


.hypothesis_region_intervals <- function(expr, parameter) {

  fun <- .hypothesis_call_name(expr)
  if(is.null(fun)){
    return(NULL)
  }
  if(fun == "("){
    return(.hypothesis_region_intervals(expr[[2L]], parameter))
  }
  if(fun == "!"){
    inner <- .hypothesis_region_intervals(expr[[2L]], parameter)
    return(if(is.null(inner)) NULL else .prior_region_intervals_complement(inner))
  }
  if(fun %in% c("&", "|")){
    left  <- .hypothesis_region_intervals(expr[[2L]], parameter)
    right <- .hypothesis_region_intervals(expr[[3L]], parameter)
    if(is.null(left) || is.null(right)){
      return(NULL)
    }
    return(if(fun == "&"){
      .prior_region_intervals_intersect(left, right)
    }else{
      .prior_region_intervals_union(left, right)
    })
  }
  if(!fun %in% c("<", "<=", ">", ">=")){
    return(NULL)
  }

  if(!all(.hypothesis_expression_symbols(expr) %in% parameter)) return(NULL)
  comparison <- .hypothesis_affine_comparison(expr, parameter)
  if(is.null(comparison)) return(NULL)
  linear <- comparison$form
  constant <- linear$constant
  coefficient <- if(length(linear$coefficients) == 0L) 0 else unname(linear$coefficients[[parameter]])
  below <- fun %in% c("<", "<=")
  if(coefficient == 0){
    holds <- do.call(fun, list(constant, 0))
    return(.prior_region_intervals(if(holds) -Inf else numeric(),
                                   if(holds) Inf else numeric()))
  }
  boundary <- -constant / coefficient
  if(!is.finite(boundary) || (constant != 0 && boundary == 0)){
    .hypothesis_numerical_stop("boundary_range", "region boundary", region = TRUE)
  }
  if(below == (coefficient > 0)){
    .prior_region_intervals(-Inf, boundary)
  }else{
    .prior_region_intervals(boundary, Inf)
  }
}


.hypothesis_condition_indicator <- function(condition, parameter, values) {

  draws <- data.frame(values, check.names = FALSE)
  names(draws) <- parameter
  structural <- .hypothesis_structural_condition(condition, draws)
  if(!is.null(structural)) return(structural)

  .hypothesis_eval_condition(condition, draws)
}


.hypothesis_comparison_grid_integral <- function(x, y, comparison) {

  # Integrate the continuous interpolant up to the actual boundary.
  # Multiplying grid ordinates by a step indicator moves that boundary
  # to neighbouring knots and introduces first-order grid error.
  value <- comparison[["value"]]
  lower <- comparison[["operator"]] %in% c("<", "<=")
  keep <- if(lower) x <= value else x >= value
  boundary <- value > min(x) && value < max(x) && !any(x == value)
  boundary_y <- if(boundary) stats::approx(x, y, xout = value)$y else NULL
  x <- x[keep]
  y <- y[keep]
  if(boundary){
    x <- if(lower) c(x, value) else c(value, x)
    y <- if(lower) c(y, boundary_y) else c(boundary_y, y)
  }

  .hypothesis_trapz(x, y)
}


.hypothesis_condition_grid_integral <- function(x, y, condition, parameter) {

  # Integrate the linear interpolant of the grid density over the region.
  # Grid cells whose endpoints disagree on the condition contain a region
  # boundary; it is located by bisection on the condition and inserted as
  # a knot with a linearly interpolated ordinate, so the integral has no
  # first-order boundary error.
  n <- length(x)
  inside <- .hypothesis_condition_indicator(condition, parameter, x)
  left_inside  <- inside[-n]
  right_inside <- inside[-1L]
  width        <- diff(x)
  cell_area    <- width * (y[-n] + y[-1L]) / 2

  unchanged <- left_inside == right_inside
  integral  <- sum(cell_area[unchanged & left_inside])

  changed <- which(!unchanged)
  if(length(changed) > 0L){
    boundary <- .hypothesis_condition_boundary(
      condition    = condition,
      parameter    = parameter,
      lower        = x[changed],
      upper        = x[changed + 1L],
      lower_inside = left_inside[changed]
    )
    boundary_y <- y[changed] + (y[changed + 1L] - y[changed]) *
      (boundary - x[changed]) / width[changed]
    left_area  <- (boundary - x[changed]) * (y[changed] + boundary_y) / 2
    right_area <- (x[changed + 1L] - boundary) *
      (boundary_y + y[changed + 1L]) / 2
    integral <- integral +
      sum(left_area[left_inside[changed]]) +
      sum(right_area[right_inside[changed]])
  }

  integral
}


.hypothesis_condition_boundary <- function(condition, parameter, lower, upper,
                                           lower_inside) {

  # Vectorized bisection: each interval keeps one endpoint on each side of
  # the condition boundary until it is resolved to about 1e-12 relative
  # precision (or to 2^-40 of the grid cell width near zero).
  cell_width <- upper - lower
  for(i in seq_len(64L)){
    width  <- upper - lower
    active <- width > 1e-12 * pmax(abs(lower), abs(upper)) &
      width > 2^-40 * cell_width
    if(!any(active)){
      break
    }
    middle <- (lower[active] + upper[active]) / 2
    stalled <- middle <= lower[active] | middle >= upper[active]
    if(all(stalled)){
      break
    }
    middle_inside <- .hypothesis_condition_indicator(
      condition, parameter, middle
    )
    move_lower <- middle_inside == lower_inside[active] & !stalled
    move_upper <- middle_inside != lower_inside[active] & !stalled
    active_i <- which(active)
    lower[active_i[move_lower]] <- middle[move_lower]
    upper[active_i[move_upper]] <- middle[move_upper]
  }

  (lower + upper) / 2
}

.hypothesis_prior_draws <- function(quantity) {

  if(!.hypothesis_quantity_has_prior_draws(quantity)){
    stop("Prior draws are required for this hypothesis expression.",
         call. = FALSE)
  }

  return(.hypothesis_quantity_prior_draws(quantity))
}


# A hypothesis symbol that names no quantity of the draws: class
# BayesTools_parameter_not_found (parent BayesTools_parameter_resolution_error),
# with the fields 'alias' (the unknown names) and 'available', as for
# unresolved catalog selectors.
.hypothesis_stop_unknown_quantity <- function(missing, available) {

  .bt_parameter_catalog_stop(
    class = "BayesTools_parameter_not_found",
    message = paste0(
      "Hypothesis expression references unknown quantity '",
      paste(missing, collapse = "', '"), "'."
    ),
    alias = missing,
    available = available
  )
}


.hypothesis_eval_expression <- function(text, draws) {

  expr <- .hypothesis_parse_expression(text)
  .hypothesis_validate_expression(expr, condition = FALSE)

  draws <- as.data.frame(draws, check.names = FALSE)
  missing <- setdiff(.hypothesis_expression_symbols(expr), names(draws))
  if(length(missing) > 0L){
    .hypothesis_stop_unknown_quantity(missing, names(draws))
  }

  env <- .hypothesis_draw_environment(draws)
  values <- eval(expr, envir = env)
  check_real(values, "hypothesis expression", check_length = 0,
             allow_NA = FALSE)
  if(any(!is.finite(values))){
    stop("Hypothesis expression produced non-finite values.", call. = FALSE)
  }

  return(as.numeric(values))
}


.hypothesis_eval_condition <- function(text, draws) {

  expr <- .hypothesis_parse_expression(text)
  .hypothesis_validate_expression(expr, condition = TRUE)

  draws <- as.data.frame(draws, check.names = FALSE)
  missing <- setdiff(.hypothesis_expression_symbols(expr), names(draws))
  if(length(missing) > 0L){
    .hypothesis_stop_unknown_quantity(missing, names(draws))
  }

  env <- .hypothesis_draw_environment(draws)
  values <- eval(expr, envir = env)
  if(!is.logical(values)){
    stop("Region hypothesis must evaluate to logical values.", call. = FALSE)
  }
  if(anyNA(values)){
    .hypothesis_numerical_stop("undefined_expression",
      paste0("region '", .hypothesis_expression_text(expr), "'"),
      inputs = list(undefined = sum(is.na(values)), draws = length(values)),
      region = TRUE, structural = TRUE)
  }

  return(values)
}

.hypothesis_draw_environment <- function(draws){

  list2env(as.list(draws), parent = .hypothesis_eval_parent())
}


.hypothesis_expression_is_parameter <- function(expr_text, parameter) {

  identical(.hypothesis_direct_symbol(expr_text), parameter)
}


# The Gaussian kernel height of raw draws at the value, reflected at the finite
# 'bounds' (the support a prior object declares; none by default). A value on a
# finite bound is not a kernel-tail extrapolation.
.hypothesis_sample_density_height <- function(samples, value, label, bounds = c(-Inf, Inf)) {

  sample_sd <- stats::sd(samples)
  if(length(samples) < 2L || !is.finite(sample_sd) || sample_sd <= 0){
    stop("Cannot estimate ", label, " density from degenerate samples.",
         call. = FALSE)
  }
  .hypothesis_warn_point_draw_cluster(samples, value, label)
  # a value that the prior ordinate reads at a finite bound is evaluated there
  value <- .posterior_support_null_value(bounds, value)

  if((value < min(samples) || value > max(samples)) &&
     !any(is.finite(bounds) & value == bounds)){
    warning(
      "The ", label, " samples do not span the point hypothesis. The Gaussian ",
      "KDE height is estimated from kernel tails.",
      call. = FALSE,
      immediate. = TRUE
    )
  }

  # the exact Gaussian kernel sum at the value (bandwidth bw.nrd0 of the
  # draws); no evaluation grid, interpolation or binning
  height <- .density_kde_gaussian_height(
    x      = samples,
    value  = value,
    bw     = stats::bw.nrd0(samples),
    bounds = bounds
  )

  if(!is.finite(height) || height < 0){
    stop("Could not estimate ", label, " density at the point hypothesis.",
         call. = FALSE)
  }

  return(height)
}


.hypothesis_warn_point_draw_cluster <- function(samples, value, label,
                                               threshold = 0.01) {

  point_matches <- samples == value
  point_matches[is.na(point_matches)] <- FALSE
  point_share <- mean(point_matches)
  if(is.finite(point_share) && point_share > threshold){
    warning(
      "More than 1% of ", label,
      " draws exactly match the point hypothesis value. Raw-draw ",
      "point-null Bayes factors use continuous-density approximations and ",
      "may be unreliable for spike-and-slab or other point-mass draws.",
      call. = FALSE
    )
  }

  invisible(point_share)
}


.hypothesis_draw_density_height <- function(samples, value, label,
                                            density_method, bounds = c(-Inf, Inf)) {

  if(identical(density_method, "precomputed")){
    stop(
      "'density_method = \"precomputed\"' requires valid posterior density ",
      "metadata and cannot be used with raw draws or compound expressions.",
      call. = FALSE
    )
  }

  if(identical(density_method, "normal")){
    return(.hypothesis_normal_density_height(samples, value, label))
  }

  return(.hypothesis_sample_density_height(samples, value, label, bounds))
}


.hypothesis_normal_density_height <- function(samples, value, label, log = FALSE,
                                               warn_cluster = TRUE) {

  sample_sd <- stats::sd(samples)
  if(length(samples) >= 2L && all(is.finite(samples)) && !is.finite(sample_sd)){
    .hypothesis_numerical_stop("normal_scale_unavailable", "normal density parameters",
      inputs = list(label = label, standard_deviation = sample_sd),
      diagnostics = list(label = label, standard_deviation = sample_sd, finite_positive_scale = TRUE))
  }
  if(length(samples) < 2L || !is.finite(sample_sd) || sample_sd <= 0){
    stop("Cannot estimate ", label, " normal density from degenerate samples.",
         call. = FALSE)
  }
  if(isTRUE(warn_cluster)) .hypothesis_warn_point_draw_cluster(samples, value, label)

  height <- stats::dnorm(value, mean = mean(samples), sd = sample_sd, log = log)
  if(isTRUE(log)) return(as.numeric(height))
  if(!is.finite(height) || height < 0){
    stop("Could not estimate ", label,
         " normal density at the point hypothesis.", call. = FALSE)
  }

  return(height)
}


# Point hypotheses need a regular prior ordinate at the null that is
# classified exactly from the prior's structure (one rule on every route of
# hypothesis_BF()). Other ordinates stop with a classed error that callers
# match by class, never by message: BayesTools_point_mass_at_null,
# BayesTools_infinite_ordinate, BayesTools_zero_ordinate,
# BayesTools_undefined_ordinate and BayesTools_inexact_ordinate, each also of
# class BayesTools_hypothesis_ordinate.
.hypothesis_stop_ordinate <- function(class, message) {

  stop(structure(
    class = c(class, "BayesTools_hypothesis_ordinate", "error", "condition"),
    list(message = message, call = NULL)
  ))
}

.hypothesis_point_mass_message <- function() {

  "There is a point mass in the prior at the exact null hypothesis value. The Savage-Dickey density ratio is invalid."
}

# User-supplied prior draws (numeric or data-frame inputs without a prior
# object) have no structural prior density: their kernel (or normal) estimate
# of the prior ordinate is used with a classed warning of the same inexact
# class.
.hypothesis_warn_inexact_ordinate <- function(labels) {

  warning(structure(
    class = c("BayesTools_inexact_ordinate", "BayesTools_hypothesis_ordinate",
              "warning", "condition"),
    list(
      message = paste0(
        "Prior density at point hypothesis ",
        paste0("'", labels, "'", collapse = ", "), " is estimated from ",
        "the supplied prior draws: draw-only prior inputs have no structural ",
        "prior density, so the ordinate is not classified exactly. Supply a ",
        "BayesTools prior object for an exact prior density."
      ),
      call = NULL
    )
  ))
}

.hypothesis_stop_inexact_ordinate <- function(label, reason) {

  refusal <- .hypothesis_inexact_ordinate_refusal(label, reason)
  .hypothesis_stop_ordinate(refusal$condition, refusal$reason)
}

.hypothesis_inexact_ordinate_refusal <- function(label, reason) {

  list(
    condition = "BayesTools_inexact_ordinate",
    reason    = paste0(
      "Prior density at point hypothesis '", label, "' is unavailable: ",
      reason, ". Test a region hypothesis instead."
    )
  )
}

#' Point-hypothesis eligibility of prior ordinates
#'
#' @description `prior_ordinate_status()` applies the exactness rule of point
#' hypotheses ([hypothesis_BF()], [Savage_Dickey_BF()]) to a prior density at
#' each requested value and reports the outcome instead of stopping. A value is
#' eligible for a Savage-Dickey point hypothesis when its prior ordinate is
#' `"regular"`, classified exactly by [prior_density_ordinate()], and has an
#' available log density. Otherwise the row names the condition class and the
#' message with which a point hypothesis at that value stops.
#'
#' @param prior_density a BayesTools prior or a `prior_linear_density`, as
#'   accepted by [prior_density_ordinate()].
#' @param values finite numeric values of the point hypotheses (at least
#'   one).
#' @param labels optional labels of the point hypotheses used in the messages,
#'   one per value; defaults to the values.
#'
#' @return A data frame with one row per value and the columns
#' \describe{
#'   \item{`value`}{the value.}
#'   \item{`eligible`}{whether a point hypothesis at the value has an exact
#'   regular prior ordinate.}
#'   \item{`condition`}{the class of the error a point hypothesis at the value
#'   stops with: `"BayesTools_point_mass_at_null"`,
#'   `"BayesTools_infinite_ordinate"`, `"BayesTools_zero_ordinate"`,
#'   `"BayesTools_undefined_ordinate"`, or `"BayesTools_inexact_ordinate"`
#'   (all also of class `BayesTools_hypothesis_ordinate`), or
#'   `"BayesTools_prior_improper"` for an improper prior
#'   ([prior_jeffreys()]), which has no ordinate and no region probability;
#'   `NA` when eligible.}
#'   \item{`reason`}{the message of that error; `NA` when eligible.}
#'   \item{`continuous_behavior`}{the behavior of the prior without its point
#'   masses at the value (`"regular"`, `"zero"`, `"infinite"`,
#'   `"undefined"`, or `"unknown"`): the ordinate's
#'   `provenance$continuous_behavior` at a point mass and its `behavior`
#'   otherwise; `"undefined"` for an improper prior.}
#' }
#'
#' @examples
#' spike_and_slab <- prior_mixture(
#'   list(
#'     prior("point", list(location = 0), prior_weights = 1),
#'     prior("normal", list(mean = 0, sd = 1), prior_weights = 1)
#'   ),
#'   is_null = c(TRUE, FALSE)
#' )
#' prior_ordinate_status(spike_and_slab, c(0, 0.5))
#'
#' @seealso [prior_density_ordinate()], [hypothesis_BF()]
#' @export
prior_ordinate_status <- function(prior_density, values, labels = NULL){

  if(!is.null(values) && length(values) == 0L){
    stop("The 'values' argument must contain at least one value.", call. = FALSE)
  }
  check_real(values, "values", check_length = 0, allow_NA = FALSE)
  if(any(!is.finite(values))){
    stop("The 'values' argument must contain only finite values.", call. = FALSE)
  }
  if(is.null(labels)){
    labels <- vapply(values, .hypothesis_number_label, character(1))
  }
  check_char(labels, "labels", check_length = length(values), allow_NA = FALSE)
  if(!is.prior(prior_density) && !inherits(prior_density, "prior_linear_density")){
    stop(
      "The 'prior_density' argument must be a BayesTools prior or prior_linear_density object.",
      call. = FALSE
    )
  }

  if(is.prior.improper(prior_density)){
    return(.prior_ordinate_status_improper(prior_density, as.numeric(values)))
  }
  .prior_ordinate_status(prior_density, as.numeric(values), labels)$status
}

# An improper prior has no normalized density: no point or region hypothesis
# is defined, so the reason names the improper prior and suggests nothing.
.prior_ordinate_status_improper <- function(prior, values){

  refusal <- tryCatch(.bt_prior_improper_stop(prior, "prior_density_ordinate()"),
                      BayesTools_prior_improper = function(condition) condition)
  data.frame(
    value               = values,
    eligible            = FALSE,
    condition           = "BayesTools_prior_improper",
    reason              = conditionMessage(refusal),
    continuous_behavior = "undefined",
    stringsAsFactors    = FALSE
  )
}

# The exactness rule of point hypotheses as data: one row per value with its
# eligibility, the class and message of its refusal, and the continuous
# behavior; 'ordinates' keeps the classified ordinates.
.prior_ordinate_status <- function(prior_density, values, labels){

  ordinates <- lapply(values, function(value){
    prior_density_ordinate(prior_density, value)
  })
  rows <- lapply(seq_along(values), function(i){
    refusal <- .prior_ordinate_refusal(ordinates[[i]], labels[[i]])
    data.frame(
      value               = values[[i]],
      eligible            = is.null(refusal),
      condition           = if(is.null(refusal)) NA_character_ else refusal$condition,
      reason              = if(is.null(refusal)) NA_character_ else refusal$reason,
      continuous_behavior = .prior_density_ordinate_continuous_behavior(ordinates[[i]]),
      stringsAsFactors    = FALSE
    )
  })
  status <- do.call(rbind, rows)
  rownames(status) <- NULL

  list(status = status, ordinates = ordinates)
}

# The refusal of a point hypothesis at a classified prior ordinate: NULL for a
# regular, exactly classified ordinate with an available log density, and
# otherwise the class and message of the error it stops with.
.prior_ordinate_refusal <- function(ordinate, label){

  behavior <- ordinate$behavior
  if(identical(behavior, "point_mass")){
    return(list(
      condition = "BayesTools_point_mass_at_null",
      reason    = .hypothesis_point_mass_message()
    ))
  }
  if(behavior %in% c("infinite", "zero", "undefined")){
    return(list(
      condition = paste0("BayesTools_", behavior, "_ordinate"),
      reason    = paste0(
        "Prior density at point hypothesis '", label, "' is ", behavior,
        ", so the Savage-Dickey density ratio is undefined."
      )
    ))
  }
  if(identical(behavior, "regular") && !is.finite(ordinate$log_density)){
    # a structurally regular ordinate whose value is unavailable (reported
    # with exact = FALSE): a quadrature rejected by its diagnostics, or the
    # ordinate's own reason (e.g. a value not representable at full
    # precision, or a boundary limit without a structural value)
    integration <- .prior_density_ordinate_integration(ordinate$provenance)
    reason <- ordinate$reason
    return(.hypothesis_inexact_ordinate_refusal(
      label,
      if(is.list(integration) && isFALSE(integration$converged) &&
         is.character(integration$message) && length(integration$message) == 1L){
        paste0("its prior ordinate integral was rejected by its diagnostics ('",
               integration$message, "')")
      }else if(is.character(reason) && length(reason) == 1L && nzchar(reason)){
        paste0("its regular prior ordinate has no value (", sub("\\.$", "", reason), ")")
      }else{
        "its regular prior ordinate has no structural value"
      }
    ))
  }
  if(!identical(behavior, "regular") || !isTRUE(ordinate$exact)){
    reason <- ordinate$reason
    return(.hypothesis_inexact_ordinate_refusal(
      label,
      if(is.character(reason) && length(reason) == 1L && nzchar(reason)){
        paste0("its prior ordinate has no exact structural classification (",
               sub("\\.$", "", reason), ")")
      }else{
        "its prior ordinate has no exact structural classification"
      }
    ))
  }

  NULL
}

# A hypothesis needs the prior density of its marginal posterior. A marginal
# that records its prior law as unavailable (for example an expression prior)
# refuses with the typed condition of that cause; one without a record keeps
# the plain message.
.hypothesis_stop_no_prior_density <- function(posterior, message) {

  if(!is.null(posterior)) .bt_formula_measure_check(posterior, "prior_density")
  stop(message, call. = FALSE)
}

# The one exactness rule of point hypotheses, shared by hypothesis_BF() and
# Savage_Dickey_BF(): stops at the first value that is not eligible
# (prior_ordinate_status()) with its class and message; returns the (regular,
# exact) ordinate.
.hypothesis_check_prior_ordinate <- function(prior_density, value, label) {

  if(is.null(prior_density)){
    stop("Prior density is required for point hypotheses.", call. = FALSE)
  }
  result <- .prior_ordinate_status(prior_density, value, label)
  status <- result$status
  ineligible <- which(!status$eligible)
  if(length(ineligible) > 0L){
    .hypothesis_stop_ordinate(
      status$condition[[ineligible[[1L]]]],
      status$reason[[ineligible[[1L]]]]
    )
  }

  invisible(result$ordinates[[1L]])
}


# The prior density of a point-hypothesis expression of one quantity: the
# quantity's own density for the parameter itself, and for an affine
# expression c + w * parameter the same measure with scaled weights and a
# 'lin' shift. NULL otherwise.
.hypothesis_expression_prior_density <- function(quantity, side) {

  prior_density <- quantity[["prior_density"]]
  parameter <- quantity[["parameter"]]
  if(is.null(prior_density) || is.null(parameter)){
    return(NULL)
  }
  expr_text <- .hypothesis_side_expression(side)
  if(.hypothesis_expression_is_parameter(expr_text, parameter)){
    return(prior_density)
  }

  expr <- .hypothesis_parse_expression(expr_text)
  symbols <- unique(.hypothesis_expression_symbols(expr))
  if(!identical(symbols, parameter)){
    return(NULL)
  }
  linear <- .hypothesis_linear_coefficients(expr, symbols, quantity[["posterior_draws"]])
  adaptive <- attr(prior_density, "adaptive_evaluation", exact = TRUE)
  if(is.null(linear)) return(NULL)
  if(length(linear$coefficients) == 0L){
    return(.prior_linear_combination_density(list(value = prior("point", list(0))),
      c(value = 1), n_grid = 64L))
  }
  if(!identical(adaptive$kind, "linear_combination") ||
     !is.null(adaptive$arguments$output_transformation)) return(NULL)
  arguments <- adaptive$arguments
  .prior_linear_combination_density(
    prior_list = arguments$prior_list,
    weights = .hypothesis_affine_product(linear$coefficients[[1L]], arguments$weights),
    n_grid = arguments$n_grid, tail_prob = arguments$tail_prob,
    source_transforms = arguments$source_transforms
  )
}


# Whether a quantity carries deterministic prior information (a prior
# object, prior densities, or a joint prior context), so that a prior
# ordinate from sampled draws would be an inexact stand-in.
.hypothesis_quantity_has_prior_structure <- function(quantity) {

  if(!is.null(quantity[["prior_density"]]) ||
     !is.null(quantity[["prior_object"]]) ||
     length(quantity[["prior_densities"]]) > 0L){
    return(TRUE)
  }
  marginals <- c(
    list(quantity[["posterior_marginal"]]),
    as.list(quantity[["posterior_marginals"]])
  )
  any(vapply(marginals, function(marginal){
    !is.null(marginal) && (
      !is.null(.bt_meta_get(marginal, "prior_density")) ||
        !is.null(.bt_meta_get(marginal, "prior_context"))
    )
  }, logical(1)))
}


.hypothesis_check_prior_mass <- function(mass, label, allow_one = FALSE) {

  # A region with prior mass one is a valid encompassing hypothesis in an
  # explicit comparison. An implicit comparison permits a rounded-one side
  # only when its independently evaluated complement has positive mass.
  if(!is.finite(mass) || mass <= 0){
    stop(errorCondition(
      paste0("Prior region mass for hypothesis '", label, "' is zero or non-finite."),
      class = c("BayesTools_prior_region_mass_unavailable",
                "BayesTools_hypothesis_region"), call = NULL,
      label = label, mass = mass, reason = "zero_or_nonfinite"
    ))
  }
  if(!isTRUE(allow_one) && mass >= 1){
    stop(errorCondition(
      paste0("Prior region mass for hypothesis '", label,
             "' is one, so its complement has zero prior mass."),
      class = c("BayesTools_prior_region_mass_unavailable",
                "BayesTools_hypothesis_region"), call = NULL,
      label = label, mass = mass, reason = "zero_complement"
    ))
  }

  return(invisible(TRUE))
}

.hypothesis_check_prior_density <- function(density, label) {

  if(!is.finite(density) || density <= 0){
    behavior <- if(isTRUE(density == 0)) "zero" else
      if(isTRUE(is.infinite(density))) "infinite" else "undefined"
    .hypothesis_stop_ordinate(
      paste0("BayesTools_", behavior, "_ordinate"),
      paste0("Prior density at point hypothesis '", label,
             "' is zero or non-finite.")
    )
  }

  return(invisible(TRUE))
}

.hypothesis_draw_density_log_height <- function(samples, value, label, density_method,
                                               bounds = c(-Inf, Inf)){

  if(!identical(density_method, "normal")){
    return(log(.hypothesis_draw_density_height(samples, value, label, density_method, bounds)))
  }
  .hypothesis_normal_density_height(samples, value, label, log = TRUE)
}

# The draws of a numeric quantity that are not at a declared point-mass
# location of its prior (TRUE for the absolutely continuous part); NULL when
# the prior density declares no point mass. The locations come from the
# declared prior density on the parameter scale, never from the draws, and are
# matched exactly on the raw parameter draws, before any expression is
# evaluated.
.hypothesis_continuous_draw_mask <- function(quantity){

  parameter <- quantity[["parameter"]]
  draws <- quantity[["posterior_draws"]]
  points <- quantity[["prior_density"]][["points"]]
  if(is.null(parameter) || !parameter %in% names(draws) ||
     !is.data.frame(points) || nrow(points) == 0L){
    return(NULL)
  }
  locations <- points[["x"]][points[["p"]] > 0]
  if(length(locations) == 0L){
    return(NULL)
  }
  !(draws[[parameter]] %in% locations)
}

# Log posterior ordinate at 'value' from raw draws. With a 'continuous' mask
# the ordinate is that of the absolutely continuous part: the continuous
# share of the draws times the kernel (or normal) height of the continuous
# draws only. Without continuous draws the height is zero.
.hypothesis_continuous_draw_log_height <- function(samples, continuous, value, label,
                                                   density_method, bounds = c(-Inf, Inf)){

  if(is.null(continuous) || all(continuous) || length(continuous) != length(samples)){
    return(.hypothesis_draw_density_log_height(samples, value, label, density_method, bounds))
  }
  if(!any(continuous)){
    return(-Inf)
  }
  log(mean(continuous)) +
    .hypothesis_draw_density_log_height(samples[continuous], value, label, density_method, bounds)
}

# The bounds at which the kernel estimate of the raw posterior draws of a point
# hypothesis is reflected: the exact support the supplied prior object declares
# for the parameter (its truncation, or the support of its family; the support
# the marginal-posterior route reflects at), carried to the evaluated form
# `coefficient * parameter` (numerator units, those of the draws' ordinate).
# Unbounded without a prior object, for an expression of another form, for a
# support without an interval, and when the draws leave the declared support.
.hypothesis_draw_reflection_bounds <- function(quantity, linear){

  unbounded <- c(-Inf, Inf)
  prior_object <- quantity[["prior_object"]]
  parameter <- quantity[["parameter"]]
  if(is.null(prior_object) || is.null(parameter) || is.null(linear) ||
     !identical(names(linear[["coefficients"]]), parameter) ||
     !parameter %in% names(quantity[["posterior_draws"]])){
    return(unbounded)
  }
  bounds <- .posterior_support_for_kde(
    quantity[["posterior_draws"]][[parameter]],
    support = .posterior_support_from_prior(prior_object)
  )[["bounds"]]
  if(is.null(bounds)){
    return(unbounded)
  }
  coefficient <- linear[["coefficients"]][[parameter]]
  if(coefficient > 0) coefficient * bounds else rev(coefficient * bounds)
}
