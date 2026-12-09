# functions for checking input into prior distributions related functions
.check_and_name_parameters <- function(parameters, names, distribution){

  if(length(parameters) != length(names))
    stop(paste0(distribution, " prior distribution requires ", length(names), " parameters."), call. = FALSE)
  if(!is.null(names(parameters))){
    if(!all(names(parameters) %in% names))
      stop(paste0("Parameters ", paste(paste0("'", names(parameters)[!names(parameters) %in% c(names, "")], "'"), sep = ", ", collapse = ""), " are not supported for a ", distribution," distribution."), call. = FALSE)
  }else{
    names(parameters) <- names
  }

  # order
  parameters <- parameters[names]

  return(parameters)
}
.check_and_set_truncation  <- function(truncation, lower = -Inf, upper = Inf){

  if(length(truncation) > 2)
    stop("More than two truncation points were supplied.")

  if(!is.null(names(truncation))){
    if(!all(names(truncation) %in% c("lower", "upper")))
      stop("Truncation points must be named 'lower' and 'upper'.")
    if(length(truncation) == 1){
      if(names(truncation) == "lower"){
        truncation$upper  <- upper
      }else if(names(truncation) == "upper"){
        truncation$lower  <- lower
      }
    }
  }else{
    if(length(truncation) == 2){
      names(truncation) <- c("lower", "upper")
    }else if(length(truncation) == 1){
      names(truncation) <- "lower"
      truncation$upper  <- upper
    }else{
      truncation <- list(
        lower = lower,
        upper = upper
      )
    }
  }

  check_real(truncation$lower, "truncation$lower", check_length = 1, allow_NA = FALSE)
  check_real(truncation$upper, "truncation$upper", check_length = 1, allow_NA = FALSE)

  if(lower != -Inf){
    # change the default value to a distribution specific value or throw an error of misspecified by user
    if(truncation$lower == -Inf){
      truncation$lower <- lower
    }else if(truncation$lower < lower)
      stop(paste0("Lower truncation point must be larger or equal to ", lower, "."))
  }

  if(upper != Inf){
    # change the default value to a distribution specific value or throw an error of misspecified by user
    if(truncation$upper == Inf){
      truncation$upper <- upper
    }else if(truncation$upper > upper)
      stop(paste0("Upper truncation point must be smaller or equal to ", upper, "."))
  }

  if(truncation$lower >= truncation$upper)
    stop("The lower truncation point must be lower than the upper truncation points.")

  # order
  truncation <- truncation[c("lower", "upper")]

  return(truncation)
}
.check_parameter           <- function(parameter, name, length = 1){

  # allow expressions to be forwarded through the construction functions
  if(is.expression(parameter))
    return()

  if(length == 0){
    if(!is.numeric(parameter) | !is.vector(parameter))
      stop(paste0("The '", name, "' must be a numeric vector."), call. = FALSE)
  }else{
    if(!is.numeric(parameter) | !is.vector(parameter) | length(parameter) != length)
      stop(paste0("The '", name, "' must be a numeric vector of length ", length, "."), call. = FALSE)
  }

  if(anyNA(parameter))
    stop(paste0("The '", name, "' must be defined."), call. = FALSE)
  if(any(!is.finite(parameter)))
    stop(paste0("The '", name, "' must be finite."), call. = FALSE)
}
.check_parameter_positive  <- function(parameter, name, include_zero = FALSE){

  # allow expressions to be forwarded through the construction functions
  if(is.expression(parameter))
    return()

  check_real(parameter, name, check_length = 0, allow_NA = FALSE)
  if(any(!is.finite(parameter)))
    stop(paste0("The '", name, "' must be finite."), call. = FALSE)

  if(include_zero){
    if(any(parameter < 0, na.rm = TRUE))
      stop(paste0("The '", name, "' must be non-negative."), call. = FALSE)
  }else{
    if(any(parameter <= 0, na.rm = TRUE))
      stop(paste0("The '", name, "' must be positive."), call. = FALSE)
  }
}
# The 'scale' of the gamma and exponential priors is converted to the rate
# 1 / scale, which cannot be done for an expression.
.check_parameter_scale_numeric <- function(parameter, distribution){

  if(is.expression(parameter))
    stop(paste0("The 'scale' of a ", distribution, " prior must be numeric: only the 'rate' ",
                "parametrization accepts an expression."), call. = FALSE)
}
.check_parameter_dimensions<- function(parameter, name, allow_NA = FALSE){

  # allow expressions to be forwarded through the construction functions
  if(is.expression(parameter))
    return()

  if(length(parameter) != 1)
    stop(paste0("The '", name, "' must be a numeric vector of length 1."), call. = FALSE)

  if(is.na(parameter)){
    if(allow_NA)
      return()
    stop(paste0("The '", name, "' must be defined."), call. = FALSE)
  }

  if(!is.numeric(parameter))
    stop(paste0("The '", name, "' must be a numeric vector of length 1."), call. = FALSE)

  if(!is.finite(parameter))
    stop(paste0("The '", name, "' must be finite."), call. = FALSE)

  # exactly an integer: a tolerance would let seq_len() and as.integer()
  # truncate a value such as 3 - 1e-10 to 2
  if(parameter != round(parameter))
    stop(paste0("The '", name ,"' must be an integer"), call. = FALSE)

  if(parameter < 1)
    stop(paste0("The '", name ,"' must be a positive integer"), call. = FALSE)
}
.check_parameter_range          <- function(parameter, name, lower, upper, include_bounds = FALSE){

  # allow expressions to be forwarded through the construction functions
  if(is.expression(parameter))
    return()

  check_real(parameter, name, check_length = 0, allow_NA = FALSE)
  if(any(!is.finite(parameter)))
    stop(paste0("The '", name, "' must be finite."), call. = FALSE)

  if(include_bounds){
    if(any(parameter < lower, na.rm = TRUE) | any(parameter > upper, na.rm = TRUE))
      stop(paste0("The '", name, "' must be higher than or equal to ", lower, " and lower than or equal to ", upper, "."), call. = FALSE)
  }else{
    if(any(parameter <= lower, na.rm = TRUE) | any(parameter >= upper, na.rm = TRUE))
      stop(paste0("The '", name, "' must be higher than ", lower, " and lower than ", upper, "."), call. = FALSE)
  }
}

# Whether a declared dimension 'K' of a bound factor prior (NULL: undeclared; NA:
# declared unresolved) conflicts with the number of coefficients of its coding:
# anything but a scalar number equal to it, or NA.
.bt_factor_K_declaration_conflicts <- function(declared, coefficient_dim){

  !is.null(declared) && (length(declared) != 1L ||
    !(is.numeric(declared) || (is.logical(declared) && is.na(declared))) ||
    (!is.na(declared) && (!is.finite(declared) || declared != coefficient_dim)))
}

.get_prior_factor_levels       <- function(prior){
  bound_design <- attr(prior, "factor_design", exact = TRUE)
  if(is.matrix(bound_design)){
    if(inherits(prior, c("prior.factor_mixture", "prior.factor_spike_and_slab")) &&
       !any(vapply(prior, is.prior.ordered, logical(1)))){
      dimensions <- c(list(attr(prior, "K", exact = TRUE)),
        lapply(prior[vapply(prior, is.prior.factor, logical(1))], function(component){
          if(!identical(attr(component, "factor_design", exact = TRUE), bound_design) ||
             !identical(attr(component, "factor_contrasts", exact = TRUE), attr(prior, "factor_contrasts", exact = TRUE))){
            stop("Bound factor components must share their declared coding and dimensions.", call. = FALSE)
          }
          component$parameters[["K"]]
        }))
      for(dimension in dimensions){
        if(.bt_factor_K_declaration_conflicts(dimension, ncol(bound_design))){
          stop("Bound factor dimensions disagree with an explicit 'K' declaration.", call. = FALSE)
        }
      }
    }
    return(ncol(bound_design))
  }
  mixture_K <- attr(prior, "K", exact = TRUE)
  if(inherits(prior, "prior.factor_mixture") &&
     !is.null(mixture_K) && !is.na(mixture_K)){
    return(mixture_K)
  }else if(is.prior.ordered(prior)){
    coefficient_dim <- attr(prior, "coefficient_dim", exact = TRUE)
    if(!is.null(coefficient_dim)){
      return(coefficient_dim)
    }
    if(!is.null(attr(prior, "levels", exact = TRUE))){
      if(identical(prior$contrast, "cumulative_levels")){
        return(attr(prior, "levels", exact = TRUE))
      }
      return(attr(prior, "levels", exact = TRUE) - 1)
    }
  }else if(is.prior.independent(prior)){
    return(attr(prior, "levels"))
  }else if(is.prior.treatment(prior)){
    return(attr(prior, "levels") - 1)
  }else if(is.prior.orthonormal(prior)){
    return(attr(prior, "levels") - 1)
  }else if(is.prior.meandif(prior)){
    return(attr(prior, "levels") - 1)
  }else if(is.prior.point(prior)){
    # allow to deal with spike priors assuming there is an intercept & the prior is not independent
    return(attr(prior, "levels") - 1)
  }
}
.get_prior_factor_level_names  <- function(prior){
  if(is.null(attr(prior, "level_names"))){
    if(is.prior.independent(prior) ||
       (is.prior.ordered(prior) && identical(prior$contrast, "cumulative_levels"))){
      return(seq_len(.get_prior_factor_levels(prior)))
    }else{
      return(1:(.get_prior_factor_levels(prior)+1))
    }
  }else{
    return(attr(prior, "level_names"))
  }
}
.get_prior_factor_list_type    <- function(prior_list){

  # Scalar point and none priors carry no factor type. An explicit factor prior
  # (including a point factor prior) keeps its declared contrast; the K of a
  # point factor is declared only once its levels are bound.
  priors_type <- do.call(rbind, lapply(prior_list, function(p) {
    if(is.prior.none(p) || (is.prior.point(p) && !is.prior.factor(p))){
      return(data.frame(
        "treatment"         = NA,
        "independent"       = NA,
        "orthonormal"       = NA,
        "meandif"           = NA,
        "ordered"           = NA,
        "K"                 = NA,
        "K_declared"        = NA
      ))
    }else{
      K <- if(is.prior.ordered(p)) {
        # the sample matrix of a mixture needs the level count
        if(is.null(.get_prior_factor_levels(p))){
          stop("Mixtures of ordered prior containers require bound containers: set the factor levels of every ordered component with 'prior_factor_levels()' first.", call. = FALSE)
        }
        .get_prior_factor_levels(p)
      }else if(is.matrix(attr(p, "factor_design", exact = TRUE))) {
        .get_prior_factor_levels(p)
      }else if(!is.null(p[["parameters"]][["K"]])) {
        p[["parameters"]][["K"]]
      }else{
        NA
      }
      return(data.frame(
        "treatment"         = is.prior.treatment(p),
        "independent"       = is.prior.independent(p),
        "orthonormal"       = is.prior.orthonormal(p),
        "meandif"           = is.prior.meandif(p),
        "ordered"           = is.prior.ordered(p),
        "K"                 = K,
        "K_declared"        = !(is.prior.point(p) && is.na(K))
      ))
    }
  }))
  priors_type <- priors_type[!apply(priors_type, 1, function(x) all(is.na(x))),]

  # an undeclared K takes the K of the sibling factor priors; a K conflict
  # needs two declarations
  K_declared  <- priors_type[["K_declared"]]
  priors_type <- priors_type[, colnames(priors_type) != "K_declared", drop = FALSE]
  if(any(K_declared) && !all(K_declared)){
    priors_type[["K"]][!K_declared] <- priors_type[["K"]][K_declared][1]
  }
  priors_type <- unique(priors_type)

  if(nrow(priors_type) > 1)
    stop("The prior_list must contain only one type of factor priors.")

  class_type <- unlist(priors_type[-ncol(priors_type)])
  class_type <- names(class_type)[which(class_type)]

  return(list(
    "class" = paste0("prior.", class_type),
    "K"     = priors_type[["K"]]
  ))
}
.is_prior_interaction          <- function(prior){
  if(is.null(attr(prior, "interaction", exact = TRUE))){
    return(FALSE)
  }else{
    return(attr(prior, "interaction", exact = TRUE))
  }
}
.is_prior_expression           <- function(prior){

  parameters <- prior[["parameters"]]
  if(is.null(parameters)){
    return(FALSE)
  }

  for(i in seq_along(parameters)){
    if(is.expression(parameters[[i]])){
      return(TRUE)
    }
  }

  return(FALSE)
}
# Whether a prior is a point prior at the numeric location 0; an expression
# location is not a numeric zero.
.is_prior_point_zero <- function(prior){

  if(!is.prior.point(prior)){
    return(FALSE)
  }
  location <- prior[["parameters"]][["location"]]
  is.numeric(location) && isTRUE(all(location == 0))
}
# Whether a prior, a model list of priors, or a mixture, spike-and-slab, or
# factor-mixture prior has a parameter given as an expression (JAGS-only
# support, no R-side prior law): any component of a mixture, and the total of
# an ordered prior when the total has one (an ordered prior has no other
# expression-valued parameter).
.bt_prior_has_expression <- function(prior){

  if(is.prior.spike_and_slab(prior) && .bt_prior_has_expression(.get_spike_and_slab_inclusion(prior))){
    return(TRUE)
  }
  if(is.prior.ordered(prior)){
    return(.bt_prior_has_expression(prior[["total"]]))
  }
  if(is.prior.mixture(prior) || (is.list(prior) && !is.prior(prior))){
    return(any(vapply(prior, .bt_prior_has_expression, logical(1))))
  }
  is.prior(prior) && .is_prior_expression(prior)
}
# The JAGS text of the expression-valued parameters of a prior, with their
# numeric constants written as JAGS reads them back (.bt_jags_expression_text()).
# A non-finite constant has no JAGS text and stops before the prior is
# written (.bt_check_expression_constants()); 'jags = FALSE' writes the text
# for printing.
.prior_expression_to_character <- function(prior, jags = TRUE){
  prior[["parameters"]] <- lapply(prior[["parameters"]], function(x){
    if(is.expression(x)){
      return(vapply(as.list(x), function(expr){
        if(jags){
          .bt_check_expression_constants(expr)
        }
        .bt_prior_expression_text(expr)
      }, character(1)))
    }else{
      return(x)
    }
  })
  return(prior)
}
# The text of one element 'expr' of an expression-valued prior parameter that
# .prior_expression_to_character() writes (into the JAGS model). options(scipen)
# can change the text of a constant ('1234.5' or '1.2345e+03'), not the double
# JAGS reads from it, whatever options(OutDec, scipen, digits). R replays an
# expression point location from this text (.bt_formula_point_parse()). A
# nested 'expression(...)' is removed from the text as BayesTools 0.5.0
# removed it (.clean_from_expression(): from the text, not from the call, so
# '2 * expression(theta + b)' is written '2 * theta + b'), which keeps every
# declaration that fitted before as the model it was.
.bt_prior_expression_text <- function(expr){

  .clean_from_expression(.bt_jags_expression_text(expr, width.cutoff = 500L, collapse = ""))
}
# Whether that removal changed the text of 'expr': the JAGS model then holds
# another expression than the call 'expr' (other operands, or other names:
# 'aexpression(2)' is written 'a2'), so an expression point location has no R
# replay (.bt_formula_point_finalize()). No number text contains
# 'expression(', so options(scipen) does not enter.
.bt_prior_expression_text_changed <- function(expr){

  text <- .bt_jags_expression_text(expr, width.cutoff = 500L, collapse = "")
  !identical(.clean_from_expression(text), text)
}

#' @title Reports whether x is a prior object
#'
#' @description Reports whether x is a prior object. Point priors inherit the
#' prior.simple property. `is.prior.regularized()` identifies a regularization
#' group declaration. `is.prior.regularized_term()` identifies a coefficient
#' prior carrying its group's shrinkage model. Fixed-scale ridge and lasso
#' coefficients represented by ordinary normal and Laplace priors retain
#' their ordinary prior types.
#'
#' @param x An object to test.
#'
#' @examples
#' # create some prior distributions
#' p0 <- prior(distribution = "point",  parameters = list(location = 0))
#' p1 <- prior_PET(distribution = "normal", parameters = list(mean = 0, sd = 1))
#'
#' is.prior(p0)
#' is.prior.simple(p0)
#' is.prior.point(p0)
#' is.prior.PET(p0)
#'
#' is.prior(p1)
#' is.prior.simple(p1)
#' is.prior.point(p1)
#' is.prior.PET(p1)
#'
#' @return returns a boolean indicating whether the test object
#' is a prior (of specific type).
#'
#' @export is.prior
#' @export is.prior.simple
#' @export is.prior.discrete
#' @export is.prior.vector
#' @export is.prior.simplex
#' @export is.prior.point
#' @export is.prior.none
#' @export is.prior.improper
#' @export is.prior.PET
#' @export is.prior.PEESE
#' @export is.prior.weightfunction
#' @export is.prior.factor
#' @export is.prior.orthonormal
#' @export is.prior.meandif
#' @export is.prior.treatment
#' @export is.prior.independent
#' @export is.prior.ordered
#' @export is.prior.spike_and_slab
#' @export is.prior.mixture
#' @export is.prior.regularized
#' @export is.prior.regularized_term
#' @name is.prior
NULL

#' @rdname is.prior
is.prior                 <- function(x){
  inherits(x, "prior")
}
#' @rdname is.prior
is.prior.point           <- function(x){
  inherits(x, "prior.point")
}
#' @rdname is.prior
is.prior.none            <- function(x){
  inherits(x, "prior.none")
}
#' @rdname is.prior
is.prior.improper        <- function(x){
  inherits(x, "prior.improper")
}
#' @rdname is.prior
is.prior.simple          <- function(x){
  inherits(x, "prior.simple")
}
#' @rdname is.prior
is.prior.discrete        <- function(x){
  inherits(x, "prior.discrete")
}
#' @rdname is.prior
is.prior.vector          <- function(x){
  inherits(x, "prior.vector")
}
#' @rdname is.prior
is.prior.simplex         <- function(x){
  inherits(x, "prior.simplex")
}
#' @rdname is.prior
is.prior.PET             <- function(x){
  inherits(x, "prior.PET")
}
#' @rdname is.prior
is.prior.PEESE           <- function(x){
  inherits(x, "prior.PEESE")
}
#' @rdname is.prior
is.prior.weightfunction  <- function(x){
  inherits(x, "prior.weightfunction")
}
.is_prior_weightfunction_null <- function(x){
  is.prior.none(x) ||
    (is.prior.point(x) &&
       length(x$parameters[["location"]]) == 1L &&
       is.numeric(x$parameters[["location"]]) &&
       isTRUE(x$parameters[["location"]] == 1))
}
#' @rdname is.prior
is.prior.factor          <- function(x){
  inherits(x, "prior.factor")
}
.bt_prior_is_factor_family <- function(x){

  is.prior.factor(x) ||
    inherits(x, "prior.factor_mixture") ||
    inherits(x, "prior.factor_spike_and_slab")
}
#' @rdname is.prior
is.prior.ordered         <- function(x){
  inherits(x, "prior.ordered")
}
#' @rdname is.prior
is.prior.orthonormal     <- function(x){
  inherits(x, "prior.orthonormal")
}
#' @rdname is.prior
is.prior.treatment       <- function(x){
  inherits(x, "prior.treatment")
}
#' @rdname is.prior
is.prior.independent     <- function(x){
  inherits(x, "prior.independent")
}
#' @rdname is.prior
is.prior.spike_and_slab  <- function(x){
  inherits(x, "prior.spike_and_slab")
}
#' @rdname is.prior
is.prior.meandif         <- function(x){
  inherits(x, "prior.meandif")
}
#' @rdname is.prior
is.prior.mixture         <- function(x){
  inherits(x, "prior.mixture")
}
#' @rdname is.prior
is.prior.regularized      <- function(x){
  inherits(x, "prior.regularized")
}
#' @rdname is.prior
is.prior.regularized_term <- function(x){
  inherits(x, "prior.regularized_term")
}

.validate_centered_factor_prior <- function(prior, name = "prior"){

  if(is.prior.mixture(prior)){
    for(i in seq_along(prior)){
      .validate_centered_factor_prior(
        prior[[i]],
        paste0(name, "[[", i, "]]")
      )
    }
    return(invisible(TRUE))
  }

  if(!is.prior.orthonormal(prior) && !is.prior.meandif(prior)){
    return(invisible(TRUE))
  }
  # Every regularized factor kernel is centered at zero by construction.
  if(is.prior.regularized_term(prior)) return(invisible(TRUE))

  center_name <- switch(
    prior[["distribution"]],
    "mnormal" = "mean",
    "mt"      = "location",
    "mpoint"  = "location",
    NULL
  )
  center <- if(is.null(center_name)) NULL else prior[["parameters"]][[center_name]]

  if(!is.numeric(center) || length(center) != 1L ||
     is.na(center) || !is.finite(center) || center != 0){
    stop(
      "The '", name, "' mean-difference or orthonormal factor prior must ",
      "be centered exactly at zero.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.validate_strictly_positive_prior <- function(prior, name = "prior"){

  fail <- function(component = name){
    stop(
      "The '", component, "' prior used by log(intercept) must have ",
      "strictly positive support.",
      call. = FALSE
    )
  }

  if(is.prior.none(prior)){
    fail()
  }

  if(is.prior.spike_and_slab(prior)){
    if(!identical(.get_spike_and_slab_inclusion_state(prior), 1)){
      fail(paste0(name, " spike component"))
    }
    .validate_strictly_positive_prior(
      .get_spike_and_slab_variable(prior),
      paste0(name, " slab component")
    )
    return(invisible(TRUE))
  }

  if(is.prior.mixture(prior)){
    weights <- attr(prior, "prior_weights", exact = TRUE)
    component_indices <- if(is.numeric(weights) &&
                            length(weights) == length(prior) &&
                            all(is.finite(weights)) &&
                            all(weights >= 0)){
      which(weights > 0)
    }else{
      seq_along(prior)
    }
    if(length(component_indices) == 0L){
      fail()
    }
    for(i in component_indices){
      .validate_strictly_positive_prior(
        prior[[i]],
        paste0(name, "[[", i, "]]")
      )
    }
    return(invisible(TRUE))
  }

  if(is.prior.point(prior) && !is.prior.vector(prior)){
    location <- prior$parameters[["location"]]
    if(!is.numeric(location) || length(location) != 1L ||
       is.na(location) || !is.finite(location) || location <= 0){
      fail()
    }
    return(invisible(TRUE))
  }

  if(is.prior.discrete(prior)){
    if(!identical(prior[["distribution"]], "bernoulli")){
      fail()
    }
    probability <- prior$parameters[["probability"]]
    excludes_zero <- is.numeric(prior$truncation[["lower"]]) &&
      length(prior$truncation[["lower"]]) == 1L &&
      is.finite(prior$truncation[["lower"]]) &&
      prior$truncation[["lower"]] > 0
    fixed_one <- is.numeric(probability) && length(probability) == 1L &&
      is.finite(probability) && probability == 1
    if(!excludes_zero && !fixed_one){
      fail()
    }
    return(invisible(TRUE))
  }

  if(is.prior.simple(prior) && !is.prior.vector(prior)){
    lower <- prior$truncation[["lower"]]
    upper <- prior$truncation[["upper"]]
    if(!is.numeric(lower) || length(lower) != 1L || is.na(lower) ||
       !is.numeric(upper) || length(upper) != 1L || is.na(upper) ||
       lower < 0 || upper <= 0){
      fail()
    }
    return(invisible(TRUE))
  }

  fail()
}

.check_prior <- function(prior, name = "prior", allow_expressions = FALSE, allow_regularized = FALSE){

  if(!is.prior(prior))
    stop(paste0("The '", name, "' argument must be a valid prior object."), call. = FALSE)

  if(is.prior.regularized(prior) && !allow_regularized)
    stop("Place the regularization group in the named 'prior_list' of a formula.", call. = FALSE)

  if(!allow_expressions && .is_prior_expression(prior))
    stop(paste0("The '", name, "' argument must not contain parameter expressions."), call. = FALSE)

  if(is.prior.weightfunction(prior) || is_prior_bias(prior)){
    selection_model_spec(prior)
  }

  return()
}
.prior_model_weight <- function(prior){

  prior_weight <- attr(prior, "model_prior_weights", exact = TRUE)
  if(is.null(prior_weight)) prior_weight <- prior[["prior_weights"]]
  declaration <- attr(prior, "model_probability_declaration", exact = TRUE)
  logs <- attr(prior, "model_log_prior_weights", exact = TRUE)
  if(!is.null(declaration) || !is.null(logs)){
    .model_probability_validate(prior_weight, logs, declaration)
    if(!declaration$stage %in% c("prior", "conditional_prior", "component", "event")) stop("The model prior probability stage is malformed.", call. = FALSE)
  }
  prior_weight
}
.set_prior_model_weight <- function(prior, prior_weight){

  attr(prior, "model_log_prior_weights") <- NULL
  attr(prior, "model_probability_declaration") <- NULL
  if(is.prior.mixture(prior)){
    attr(prior, "model_prior_weights") <- prior_weight
  }else{
    prior[["prior_weights"]] <- prior_weight
  }

  prior
}

.prior_model_log_weight <- function(prior){

  weight <- .prior_model_weight(prior)
  if(is.null(weight)) weight <- 1
  logs <- attr(prior, "model_log_prior_weights", exact = TRUE)
  if(is.null(logs)) log(weight) else logs
}

.set_prior_model_probability <- function(prior, probability, log_probability, declaration){

  .model_probability_validate(probability, log_probability, declaration)
  prior <- .set_prior_model_weight(prior, probability)
  attr(prior, "model_log_prior_weights") <- log_probability
  attr(prior, "model_probability_declaration") <- declaration
  prior
}

.prior_model_probability_pair <- function(priors, stage = "prior"){

  weights <- vapply(priors, function(prior){
    weight <- .prior_model_weight(prior)
    if(is.null(weight)) 1 else weight
  }, numeric(1))
  logs <- vapply(priors, .prior_model_log_weight, numeric(1))
  declarations <- lapply(priors, attr, which = "model_probability_declaration", exact = TRUE)
  owned <- !vapply(declarations, is.null, logical(1))
  if(any(owned) && !all(owned)) .bt_stop_refit_required("The model prior distributions have incomplete probability ownership. Recompute or refit with the current BayesTools version.")
  if(all(owned)){
    identities <- vapply(declarations, function(x) x$model_indices, integer(1))
    if(anyDuplicated(identities)) stop("The model prior probability identities are not aligned.", call. = FALSE)
  }else identities <- seq_along(priors)
  total <- sum(weights)
  ordinary <- if(is.finite(total) && total >= .Machine$double.xmin) weights / total else rep(NA_real_, length(weights))
  eta <- if(all(owned)) max(vapply(declarations, `[[`, numeric(1), "eta")) else 0
  pair <- .model_probability_prior(weights, logs, stage, ordinary = ordinary, prior_eta = eta)
  pair$declaration$model_indices <- as.integer(identities)
  pair
}
.check_prior_weight <- function(prior_weights, name = "prior_weights"){

  check_real(prior_weights, name, lower = 0, allow_bound = FALSE, allow_NA = FALSE)

  if(any(!is.finite(prior_weights)))
    stop(paste0("The '", name, "' must be finite."), call. = FALSE)

  return()
}
# The prior weights of one mixture are odds. Constructors and the analytic
# probability routes (which work on the log scale) accept any positive finite
# weights. Where a component is drawn from the weights (R's sample() and
# sample.int() in rng(), the initial values and the prior replays) or the
# weights are emitted for JAGS's dcat() to draw from, they are normalized by
# their sum: accumulated in double precision in component order by sample()
# and JAGS, and by R's sum() (in extended precision where the platform has it)
# in the factor-mixture prior draws. A sum that overflows turns every
# probability into zero, and one component is always drawn; JAGS draws from a
# subnormal sum with the wrong proportions (it scales the sum by a uniform
# draw). Such weights are refused there rather than rescaled: a common factor
# keeps the odds, and rescaling here would set small positive weights to zero.
# A component whose share of a normal sum underflows to zero is admitted; it is
# simply never drawn from the prior. A single component is always drawn,
# whatever its weight.
.check_mixture_prior_weights <- function(prior_weights){

  if(!is.numeric(prior_weights) || length(prior_weights) < 2L){
    return(invisible(TRUE))
  }
  prior_weights <- as.double(prior_weights)
  total <- 0
  for(weight in prior_weights){
    total <- total + weight
  }

  weights_text <- paste0("The mixture 'prior_weights' (",
                         paste(vapply(prior_weights, format, character(1), digits = 3), collapse = ", "),
                         ") cannot be normalized: ")
  common_factor <- paste("Rescale all 'prior_weights' by a common factor that makes their sum",
                         "representable; the prior odds stay the same.")
  if(!is.finite(total) || !is.finite(sum(prior_weights))){
    .mixture_prior_weights_stop(
      paste0(weights_text, "their sum overflows in double precision. ", common_factor),
      prior_weights, Inf)
  }
  if(total < .Machine$double.xmin){
    .mixture_prior_weights_stop(
      paste0(weights_text, "their sum (", format(total, digits = 17),
             ") is too small to be represented at full double precision. ", common_factor),
      prior_weights, total)
  }

  invisible(TRUE)
}
.mixture_prior_weights_stop <- function(message, prior_weights, total){

  stop(structure(
    list(
      message       = message,
      call          = NULL,
      prior_weights = prior_weights,
      total         = total
    ),
    class = c("BayesTools_mixture_weights_unnormalizable", "BayesTools_prior_input", "error", "condition")
  ))
}
# The smallest share of the untruncated mass that a truncation of a continuous
# prior may keep. JAGS draws a truncated prior by inverting a rounded
# probability: when the truncation keeps little mass, the draw can be the
# bound, zero or an infinite value (JAGS 5.0.2).
.prior_truncation_min_mass <- 1e-8

# Refuses a continuous scalar prior with numeric parameters whose truncation
# keeps less than .prior_truncation_min_mass of the untruncated mass, or a mass
# that is not a positive finite number. Point, discrete and vector priors have
# no such truncation, regularized terms are not constructed with one, and
# parameters given as expressions have no mass here.
.check_prior_truncation_mass <- function(prior){

  # prior() runs this on every call: inherits() and the unclassed list, since
  # each $ on the classed prior looks for a method first
  if(!inherits(prior, "prior.simple") ||
     inherits(prior, c("prior.point", "prior.discrete", "prior.regularized_term"))){
    return(invisible(TRUE))
  }
  x      <- unclass(prior)
  bounds <- c(x$truncation[["lower"]], x$truncation[["upper"]])
  # (the whole support of the family keeps all of the mass)
  if((bounds[1L] == -Inf && bounds[2L] == Inf) || .is_prior_expression(x) ||
     isTRUE(.is_prior_default_range(x))){
    return(invisible(TRUE))
  }

  if(x$distribution == "moment" || x$distribution == "invmoment"){
    # the native log mass is the faster route for the nonlocal priors
    mass <- exp(.prior_nonlocal_log_interval_mass(x, bounds[1L], bounds[2L]))
  }else{
    # F(upper) - F(lower), from the upper tails above the median; its rounding
    # error (about 1e-16) is far below the threshold
    # (an inverse-gamma variable is at most b where a Gamma(shape, rate =
    # scale) variable is at least 1 / b)
    base_p <- if(x$distribution == "invgamma") function(lower.tail){
      stats::pgamma(1 / bounds, shape = x$parameters[["shape"]], rate = x$parameters[["scale"]],
                    lower.tail = !lower.tail)
    } else function(lower.tail) .prior_simple_base_p(x, bounds, lower.tail = lower.tail)
    p <- base_p(TRUE)
    if(isTRUE(p[1L] > .5)){
      q    <- base_p(FALSE)
      mass <- q[1L] - q[2L]
    }else{
      mass <- p[2L] - p[1L]
    }
  }
  if(is.finite(mass) && mass >= .prior_truncation_min_mass){
    return(invisible(TRUE))
  }

  # named as print() names it: a Cauchy prior is stored as t with df = 1
  distribution <- x$distribution
  parameters   <- x$parameters
  if(distribution == "t" && parameters[["df"]] == 1){
    distribution <- "Cauchy"
    parameters   <- parameters[c("location", "scale")]
  }
  parameters <- paste0(names(parameters), " = ", vapply(parameters, format, character(1), digits = 15),
                       collapse = ", ")
  kept <- if(is.na(mass)) "a share of the mass of the untruncated distribution that cannot be computed" else
    paste0(format(mass, digits = 3), " of the mass of the untruncated distribution")
  stop(structure(
    list(
      message   = paste0(
        "The truncation [", format(bounds[1L], digits = 15), ", ", format(bounds[2L], digits = 15),
        "] of the '", distribution, "' prior distribution (", parameters, ") keeps ", kept, "; at least ",
        format(.prior_truncation_min_mass), " is needed to sample it reliably. ",
        "State the prior on the scale of the interval, for example a distribution with most of its ",
        "mass in it (a uniform prior if the interval is bounded)."),
      call      = NULL,
      mass      = mass,
      threshold = .prior_truncation_min_mass
    ),
    class = c("BayesTools_prior_truncation_mass", "BayesTools_prior_input", "error", "condition")
  ))
}
.check_prior_list_unique_names <- function(prior_list, name = "prior_list"){

  prior_names <- names(prior_list)
  if(length(prior_list) > 0L &&
     (is.null(prior_names) || length(prior_names) != length(prior_list) ||
      anyNA(prior_names) || any(!nzchar(prior_names)))){
    stop(
      paste0("The '", name, "' argument must be a fully named list."),
      call. = FALSE
    )
  }
  if(anyDuplicated(prior_names)){
    duplicate_names <- unique(prior_names[duplicated(prior_names)])
    stop(
      paste0(
        "The '", name, "' argument must not contain duplicate names ('",
        paste0(duplicate_names, collapse = "', '"), "')."
      ),
      call. = FALSE
    )
  }

  return()
}
.check_prior_list <- function(prior_list, name = "prior_list", check_length = 0, allow_NULL = FALSE,
                              allow_prior.point = TRUE, allow_prior.simple = TRUE, allow_prior.discrete = TRUE, allow_prior.vector = TRUE,
                              allow_prior.PET = TRUE, allow_prior.PEESE = TRUE, allow_prior.weightfunction = TRUE, allow_prior.factor = TRUE,
                              allow_expressions = FALSE){

  check_list(prior_list, name, check_length = check_length, allow_other = FALSE, allow_NULL = allow_NULL)

  if(allow_NULL && is.null(prior_list) || length(prior_list) == 0)
    return()

  for(i in seq_along(prior_list)){
    .check_prior(prior_list[[i]], paste0(name, "[[", i, "]] argument must be a prior distribution."), allow_expressions = allow_expressions)

    if(!allow_prior.point && is.prior.point(prior_list[[i]]))
      stop(paste0("The '", name, "' argument must not contain point priors (element [[", i, "]])."), call. = FALSE)

    if(!allow_prior.simple && is.prior.simple(prior_list[[i]]))
      stop(paste0("The '", name, "' argument must not contain simple priors (element [[", i, "]])."), call. = FALSE)

    if(!allow_prior.discrete && is.prior.discrete(prior_list[[i]]))
      stop(paste0("The '", name, "' argument must not contain discrete priors (element [[", i, "]])."), call. = FALSE)

    if(!allow_prior.vector && is.prior.vector(prior_list[[i]]))
      stop(paste0("The '", name, "' argument must not contain vector priors (element [[", i, "]])."), call. = FALSE)

    if(!allow_prior.PET && is.prior.PET(prior_list[[i]]))
      stop(paste0("The '", name, "' argument must not contain PET priors (element [[", i, "]])."), call. = FALSE)

    if(!allow_prior.PEESE && is.prior.PEESE(prior_list[[i]]))
      stop(paste0("The '", name, "' argument must not contain PEESE priors (element [[", i, "]])."), call. = FALSE)

    if(!allow_prior.weightfunction && is.prior.weightfunction(prior_list[[i]]))
      stop(paste0("The '", name, "' argument must not contain weightfunction priors (element [[", i, "]])."), call. = FALSE)

    if(!allow_prior.factor && is.prior.factor(prior_list[[i]]))
      stop(paste0("The '", name, "' argument must not contain factor priors (element [[", i, "]])."), call. = FALSE)

    if(is.prior.mixture(prior_list[[i]])){
      stop(paste0("The '", name, "' argument must not contain mixture priors (element [[", i, "]])."), call. = FALSE)
    }
  }

  return()
}


# clean user input
.prior_clean_input_name <- function(name){

  name <- tolower(name)
  name <- gsub(".", "", name, fixed = TRUE)
  name <- gsub(",", "", name, fixed = TRUE)
  name <- gsub(";", "", name, fixed = TRUE)
  name <- gsub("/", "", name, fixed = TRUE)
  name <- gsub("-", "", name, fixed = TRUE)
  name <- gsub("_", "", name, fixed = TRUE)
  name <- gsub(" ", "", name, fixed = TRUE)

  return(name)
}
