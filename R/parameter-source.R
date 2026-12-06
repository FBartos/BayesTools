#' External JAGS parameter source
#'
#' @description
#' `parameter_source()` describes an existing JAGS node that another generated
#' model component may reference without creating or owning a prior for it.
#'
#' @param name JAGS node name.
#' @param shape source shape. `"scalar"` references one existing JAGS node;
#'   `"row"` references a vector node aligned to the formula rows. Generated
#'   row-shaped random-effect syntax indexes the node inside the observation
#'   loop.
#' @param values optional function for R-side reconstruction of row-shaped
#'   sources. When supplied with `shape = "row"`, it must accept named
#'   arguments `parameters`, `data`, and `n_rows`, or include `...`, and return
#'   a numeric vector of length `n_rows`. Prediction and bridge-sampling
#'   reconstruction evaluate a supplied `values` function first; without one
#'   they use the posterior columns named `name[1]`, ..., `name[N]` when
#'   present. Supply `values` when those columns are absent or when prediction
#'   needs source values for arbitrary new rows (missing `values` then
#'   errors).
#'   For formula bridge reconstruction, `data` contains raw row-aligned
#'   formula/model data rather than standardized design matrices. Scalar sources
#'   do not accept `values`.
#' @param inputs character vector declaring the posterior coordinates
#'   (column names such as `"tau_scale"` or `"beta[2]"`) that `values` reads
#'   from `parameters`; `character()` for a function of `data` alone. Required
#'   with `values` and supported only with it. Declared inputs are the
#'   dependencies of the source in [JAGS_deterministic_nodes()], and `values`
#'   receives only these coordinates: reading any other parameter, or
#'   evaluating draws that lack a declared input, stops with an error.
#'
#' @details Access control for formula bridge/prediction callbacks only guards
#' named lookup of forbidden formula parameters and undeclared inputs on the
#' stamped `parameters` list (`$` / `[[` / `[`). It is not a sandbox: callbacks
#' may still close over external state, and a raw node name without `values`
#' remains valid whenever the corresponding posterior columns (or non-new-row
#' fitted mapping) suffice.
#'
#' A `values` function without `inputs` stops with an error of class
#' `BayesTools_missing_source_inputs` (also `BayesTools_parameter_source`),
#' also when a source object without declared inputs is used.
#'
#' @return A list-like `parameter_source` object.
#' @export
parameter_source <- function(name, shape = c("scalar", "row"),
                             values = NULL, inputs = NULL){

  check_char(name, "name", allow_NA = FALSE)
  .bt_check_external_parameter_source_name(name)
  .bt_check_jags_node_name(name, "name", extended = TRUE)
  shape <- match.arg(shape)
  if(!is.null(values) && !is.function(values)){
    stop("'values' must be NULL or a function.", call. = FALSE)
  }
  .bt_check_parameter_source_values_function(values, "values")
  if(identical(shape, "scalar") && !is.null(values)){
    stop("'values' is supported only for row-shaped parameter sources.", call. = FALSE)
  }
  .bt_check_parameter_source_inputs(inputs, values, "inputs")

  out <- list(
    name = name,
    shape = shape,
    values = values
  )
  # the inputs of a values function (sources without one have none)
  if(!is.null(values)){
    out$inputs <- unique(as.character(inputs))
  }
  class(out) <- c("parameter_source", "list")

  out
}

.bt_check_parameter_source_inputs <- function(inputs, values, name){

  if(is.null(inputs)){
    if(!is.null(values)){
      stop(errorCondition(
        paste0(
          "'", name, "' must declare the posterior coordinates that the ",
          "'values' function reads from 'parameters' (character() for a ",
          "function of 'data' alone)."
        ),
        class = c("BayesTools_missing_source_inputs", "BayesTools_parameter_source"),
        call  = NULL
      ))
    }
    return(invisible(TRUE))
  }
  if(is.null(values)){
    stop(
      "'", name, "' is supported only for parameter sources with a 'values' function.",
      call. = FALSE
    )
  }
  if(!is.character(inputs) || anyNA(inputs) || any(!nzchar(inputs))){
    stop(
      "'", name, "' must be a character vector of posterior coordinate names.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# The declared inputs of a source's values function: a character vector
# (NULL for a source without a values function).
.bt_parameter_source_inputs <- function(source){

  if(inherits(source, "random_sd_source")){
    source <- source$source
  }

  source[["inputs"]]
}

.bt_check_parameter_source <- function(x, allow_NULL = FALSE){

  if(is.null(x) && isTRUE(allow_NULL)){
    return(invisible(TRUE))
  }
  if(!inherits(x, "parameter_source")){
    stop("'source' must be created with parameter_source().", call. = FALSE)
  }
  check_char(x$name, "source$name", allow_NA = FALSE)
  .bt_check_external_parameter_source_name(x$name)
  .bt_check_jags_node_name(x$name, "source$name", extended = TRUE)
  if(!is.character(x$shape) || length(x$shape) != 1L ||
     is.na(x$shape) || !x$shape %in% c("scalar", "row")){
    stop("'source' metadata are inconsistent.", call. = FALSE)
  }
  if(!is.null(x$values) && !is.function(x$values)){
    stop("'source$values' must be NULL or a function.", call. = FALSE)
  }
  .bt_check_parameter_source_values_function(x$values, "source$values")
  if(identical(x$shape, "scalar") && !is.null(x$values)){
    stop("'source$values' is supported only for row-shaped parameter sources.", call. = FALSE)
  }
  .bt_check_parameter_source_inputs(x[["inputs"]], x$values, "source$inputs")

  invisible(TRUE)
}

.bt_check_parameter_source_values_function <- function(values, name){

  if(is.null(values)){
    return(invisible(TRUE))
  }
  if(!is.function(values)){
    stop("'", name, "' must be NULL or a function.", call. = FALSE)
  }
  value_formals <- formals(values)
  if(is.null(value_formals)){
    stop(
      "'", name,
      "' must be an R function that accepts named arguments 'parameters', 'data', and 'n_rows', or includes '...'.",
      call. = FALSE
    )
  }
  formal_names <- names(value_formals)
  # The function is called with the three named arguments only: another
  # argument without a default could never be supplied.
  without_default <- vapply(value_formals, function(formal){
    identical(formal, quote(expr = ))
  }, logical(1))
  extra_required <- setdiff(
    formal_names[without_default],
    c("parameters", "data", "n_rows", "...")
  )
  required_names <- c("parameters", "data", "n_rows")
  missing_names <- setdiff(required_names, formal_names)
  if(!"..." %in% formal_names && length(missing_names) > 0L){
    stop(
      "'", name,
      "' must accept named arguments 'parameters', 'data', and 'n_rows', or include '...'.",
      call. = FALSE
    )
  }
  if(length(extra_required) > 0L){
    stop(
      "'", name, "' has additional required argument(s) ",
      paste0("'", extra_required, "'", collapse = ", "),
      " that cannot be supplied; give them defaults.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.bt_parameter_source_shape <- function(source){

  if(!is.character(source$shape) || length(source$shape) != 1L ||
     is.na(source$shape) || !source$shape %in% c("scalar", "row")){
    stop("'source' metadata are inconsistent.", call. = FALSE)
  }

  source$shape
}

.bt_parameter_source_is_row <- function(source){

  identical(.bt_parameter_source_shape(source), "row")
}

.bt_parameter_source_jags_expression <- function(source, row_index = NULL){

  .bt_check_parameter_source(source)
  if(!.bt_parameter_source_is_row(source)){
    return(source$name)
  }
  if(is.null(row_index)){
    stop(
      "Row-shaped parameter source '", source$name,
      "' requires a row index in generated JAGS syntax.",
      call. = FALSE
    )
  }
  check_char(row_index, "row_index", allow_NA = FALSE)
  .bt_check_jags_simple_index(row_index, "row_index")

  paste0(source$name, "[", row_index, "]")
}

.bt_parameter_source_label <- function(source){

  if(is.null(source)){
    return(NA_character_)
  }
  if(.bt_parameter_source_is_row(source)){
    return(paste0(source$name, "[row]"))
  }

  source$name
}

.bt_parameter_source_row_names <- function(source, n_rows){

  .bt_check_parameter_source(source)
  if(!.bt_parameter_source_is_row(source)){
    stop(
      "Parameter source '", source$name, "' is not row-shaped.",
      call. = FALSE
    )
  }
  check_int(n_rows, "n_rows", lower = 1, allow_NA = FALSE)

  paste0(source$name, "[", seq_len(n_rows), "]")
}

# Words a JAGS model cannot use as a node or index name. A parameter source
# also refuses the control-flow words, the truncation function `T` and the
# constants of the model language, which JAGS rejects at compile time.
.bt_jags_reserved_words <- function(extended = FALSE){

  words <- c("data", "in", "model", "var")
  if(isTRUE(extended)){
    words <- c(words, "for", "if", "else", "T", "F", "TRUE", "FALSE", "NA",
               "Inf", "NaN")
  }

  words
}

.bt_check_jags_node_name <- function(x, name, extended = FALSE){

  if(length(x) != 1L || is.na(x) ||
     !grepl("^[A-Za-z][A-Za-z0-9_.]*$", x)){
    stop(
      "'", name, "' must start with a letter and contain only letters, numbers, periods, and underscores.",
      call. = FALSE
    )
  }
  if(x %in% .bt_jags_reserved_words(extended)){
    stop(
      "'", name, "' cannot use the reserved JAGS keyword '", x, "'.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.bt_check_external_parameter_source_name <- function(x){

  .bt_validate_random_effect_reserved_name(
    x,
    context = "external parameter sources"
  )

  invisible(TRUE)
}

.bt_check_jags_simple_index <- function(x, name){

  if(!grepl("^([A-Za-z][A-Za-z0-9_]*|[1-9][0-9]*)$", x)){
    stop(
      "'", name, "' must be a simple JAGS index name or positive integer.",
      call. = FALSE
    )
  }
  if(x %in% .bt_jags_reserved_words(extended = TRUE)){
    stop(
      "'", name, "' cannot use the reserved JAGS keyword '", x, "'.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' @rdname parameter_source
#' @description
#' `random_sd_source()` marks a parameter source as an external random-effect
#' SD source. It is intended for variance allocations that should use an
#' already-defined JAGS node, such as scalar `tau` or row-shaped `tau`, instead
#' of creating a prior-owned total SD parameter.
#'
#' @param source JAGS node name or `parameter_source()` object. When `source`
#'   is a `parameter_source()` object, `shape` must not be supplied separately;
#'   the shape is inherited from `source`.
#' @param positive whether the model guarantees that the external SD is
#'   strictly positive, at every row for a row-shaped source. A log-link
#'   SD can make this declaration. The default allows a zero SD.
#'
#' @details A source whose node a declared prior of [JAGS_fit()] owns (a
#' parameter of `prior_list` or a coefficient of a formula, an element of a
#' vector, factor or ordered prior, or a node that a prior generates, such as
#' the slab `tau_variable` of a spike and slab, the component
#' `tau_component_2` of a mixture, the total `eta_f_ordered_total` of an
#' ordered prior, the global or local scale of a regularized prior, a node of
#' an R-squared budget such as `eta_R2_gate`, the scale `prior_par_s_tau` of a
#' multivariate t prior, or the publication weights `omega` of a selection
#' prior) must have support in \eqn{[0, \infty)} for every component
#' it reaches under that prior; a coordinate of an ordered prior has the
#' support of its total times its shares, and a node that a prior generates
#' has, by coordinate, the support that the prior writes. A prior that admits
#' negative values, such as an untruncated normal or the Normal latent
#' coordinates of a multivariate t prior, or whose support cannot be
#' established, such as a point at an expression, is refused before sampling
#' with an error of class `BayesTools_random_sd_source_support` (also
#' `BayesTools_random_effects_error`; fields `source`, `owner` and `prior`).
#' Truncate such a prior at zero. A source that no declared prior owns (a
#' node defined in the model syntax, the output of a formula) is not checked;
#' its values must be nonnegative, and `positive` declares whether they can
#' be zero.
#'
#' @return A list-like `random_sd_source` object.
#' @export
random_sd_source <- function(source, shape = c("scalar", "row"), positive = FALSE){

  check_bool(positive, "positive", allow_NA = FALSE)
  if(inherits(source, "parameter_source")){
    if(!missing(shape)){
      stop("'shape' must not be supplied when 'source' is already a parameter_source().", call. = FALSE)
    }
    parameter <- source
  }else{
    shape <- match.arg(shape)
    parameter <- parameter_source(source, shape = shape)
  }
  .bt_check_parameter_source(parameter)

  out <- list(
    name = parameter$name,
    shape = parameter$shape,
    source = parameter,
    kind = "external",
    owned = FALSE
  )
  if(positive) out$positive <- TRUE
  class(out) <- c("random_sd_source", "list")

  out
}

.bt_check_random_sd_source <- function(x, allow_NULL = FALSE){

  if(is.null(x) && isTRUE(allow_NULL)){
    return(invisible(TRUE))
  }
  if(!inherits(x, "random_sd_source")){
    stop("'sd_source' must be created with random_sd_source().", call. = FALSE)
  }
  .bt_check_parameter_source(x$source)
  if(!is.null(x$positive)) check_bool(x$positive, "source$positive", allow_NA = FALSE)
  if(!identical(x$kind, "external") || !identical(x$owned, FALSE)){
    stop("'sd_source' metadata are inconsistent.", call. = FALSE)
  }
  if(!identical(x$name, x$source$name) ||
     !identical(x$shape, x$source$shape)){
    stop("'sd_source' metadata are inconsistent.", call. = FALSE)
  }
  if(!is.null(x$source$values) && !is.function(x$source$values)){
    stop("'sd_source$source$values' must be NULL or a function.", call. = FALSE)
  }

  invisible(TRUE)
}

.bt_random_sd_source_expression <- function(x, row_index = NULL){

  .bt_check_random_sd_source(x)
  .bt_parameter_source_jags_expression(x$source, row_index = row_index)
}

.bt_random_sd_source_label <- function(x){

  .bt_check_random_sd_source(x)
  .bt_parameter_source_label(x$source)
}

.bt_random_sd_source_is_row_indexed <- function(x){

  .bt_check_random_sd_source(x)
  .bt_parameter_source_is_row(x$source)
}

.bt_parameter_source_values_function <- function(source, validated = FALSE){

  if(inherits(source, "random_sd_source")){
    if(!isTRUE(validated)){
      .bt_check_random_sd_source(source)
    }
    return(source$source$values)
  }
  if(!isTRUE(validated)){
    .bt_check_parameter_source(source)
  }

  source$values
}

.bt_parameter_source_has_values <- function(source){

  !is.null(.bt_parameter_source_values_function(source))
}

.bt_parameter_source_draw_parameters <- function(posterior, draw,
                                                parameters = NULL){

  out <- as.list(stats::setNames(
    as.numeric(posterior[draw, , drop = TRUE]),
    colnames(posterior)
  ))
  if(!is.null(parameters)){
    if(!is.list(parameters)){
      stop("'parameters' must be a list.", call. = FALSE)
    }
    out[names(parameters)] <- parameters
    forbidden <- attr(
      parameters,
      "forbidden_formula_parameters",
      exact = TRUE
    )
    if(length(forbidden) > 0L){
      attr(out, "forbidden_formula_parameters") <- forbidden
    }
  }

  out
}

.bt_parameter_source_forbid_formula_parameters <- function(
    parameters,
    forbidden){

  if(!is.list(parameters)){
    stop("'parameters' must be a list.", call. = FALSE)
  }
  if(length(forbidden) == 0L){
    return(parameters)
  }
  check_char(
    forbidden,
    "forbidden",
    check_length = 0,
    allow_NA = FALSE
  )
  attr(parameters, "forbidden_formula_parameters") <- unique(forbidden)

  parameters
}

# The parameters a source's values function receives for one draw: its
# declared inputs, without forbidden formula parameters (a declared input
# missing from the draw stops here).
.bt_parameter_source_guard_parameters <- function(parameters, source){

  forbidden <- attr(
    parameters,
    "forbidden_formula_parameters",
    exact = TRUE
  )
  inputs <- .bt_parameter_source_inputs(source)
  parameter_names <- names(parameters)
  if(is.null(parameter_names)){
    parameter_names <- rep("", length(parameters))
  }
  missing <- setdiff(inputs, parameter_names)
  if(length(missing) > 0L){
    stop(
      "Parameter source '", .bt_parameter_source_label(source),
      "' is missing its declared input(s) ",
      paste0("'", missing, "'", collapse = ", "), ".",
      call. = FALSE
    )
  }
  keep <- !parameter_names %in% forbidden & parameter_names %in% inputs
  out <- parameters[keep]
  attr(out, "forbidden_formula_parameters") <- forbidden
  attr(out, "declared_inputs") <- inputs
  attr(out, "parameter_source_label") <- .bt_parameter_source_label(source)
  class(out) <- c("BayesTools_parameter_source_parameters", "list")

  out
}

.bt_parameter_source_guard_access <- function(x, name){

  if(!is.character(name) || length(name) != 1L || is.na(name)){
    return(invisible(TRUE))
  }
  forbidden <- attr(x, "forbidden_formula_parameters", exact = TRUE)
  if(name %in% forbidden){
    stop(
      "Parameter source callback for source '",
      attr(x, "parameter_source_label", exact = TRUE),
      "' cannot consume formula parameter '", name,
      "' because it has sampled random contributions.",
      call. = FALSE
    )
  }
  inputs <- attr(x, "declared_inputs", exact = TRUE)
  if(!name %in% inputs){
    stop(
      "Parameter source callback for source '",
      attr(x, "parameter_source_label", exact = TRUE),
      "' reads '", name, "', which is not among its declared 'inputs'.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' @export
`$.BayesTools_parameter_source_parameters` <- function(x, name){

  .bt_parameter_source_guard_access(x, name)
  .subset2(unclass(x), name)
}

#' @export
`[[.BayesTools_parameter_source_parameters` <- function(x, i, ...){

  .bt_parameter_source_guard_access(x, i)
  unclass(x)[[i, ...]]
}

#' @export
`[.BayesTools_parameter_source_parameters` <- function(x, i, ...){

  if(!missing(i) && is.character(i)){
    for(name in i){
      .bt_parameter_source_guard_access(x, name)
    }
  }
  if(missing(i)){
    return(do.call(`[`, c(list(unclass(x)), list(...))))
  }
  do.call(`[`, c(list(unclass(x), i), list(...)))
}

.bt_parameter_source_value_draws <- function(source, n_rows, posterior,
                                            data = NULL,
                                            parameters = NULL,
                                            context = "Parameter source",
                                            validated = FALSE,
                                            row_names = NULL){

  # `validated` says the caller resolved this source once and validated it
  # then, and `row_names` are the node names that resolution produced. A bridge
  # evaluates one source over thousands of draws, and the source and its row
  # names are properties of the term rather than of the draw.
  if(!isTRUE(validated)){
    .bt_check_parameter_source(source)
  }
  values_function <- .bt_parameter_source_values_function(source, validated)
  if(is.null(values_function)){
    return(NULL)
  }
  if(!is.matrix(posterior)){
    stop("'posterior' must be a matrix.", call. = FALSE)
  }
  check_int(n_rows, "n_rows", lower = 1, allow_NA = FALSE)

  out <- matrix(NA_real_, nrow = nrow(posterior), ncol = n_rows)
  for(draw in seq_len(nrow(posterior))){
    draw_parameters <- .bt_parameter_source_draw_parameters(
      posterior = posterior,
      draw = draw,
      parameters = parameters
    )
    draw_parameters <- .bt_parameter_source_guard_parameters(
      draw_parameters,
      source
    )
    values <- tryCatch(
      values_function(
        parameters = draw_parameters,
        data = data,
        n_rows = n_rows
      ),
      error = function(e)e
    )
    if(inherits(values, "error")){
      stop(
        context, " for source '", .bt_parameter_source_label(source),
        "' failed: ", conditionMessage(values),
        call. = FALSE
      )
    }
    if(!is.numeric(values)){
      stop(
        context, " for source '", .bt_parameter_source_label(source),
        "' must return a numeric vector.",
        call. = FALSE
      )
    }
    values <- as.numeric(values)
    if(length(values) != n_rows){
      stop(
        context, " for source '", .bt_parameter_source_label(source),
        "' must return a numeric vector of length ", n_rows, ".",
        call. = FALSE
      )
    }
    if(anyNA(values)){
      stop(
        context, " for source '", .bt_parameter_source_label(source),
        "' returned missing values.",
        call. = FALSE
      )
    }
    out[draw, ] <- values
  }

  colnames(out) <- if(is.null(row_names)){
    .bt_parameter_source_row_names(source, n_rows)
  }else{
    row_names
  }
  out
}
