# formula helper functions
# `terms()` cannot expand `.` without data and would fail with its own message;
# refuse dot expansion in the package's words before any formula is analysed.
.bt_check_formula_dot <- function(formula){
  if("." %in% all.names(formula)){
    stop(
      "Unsupported fixed-formula term '.'. Dot expansion is not supported; ",
      "list each data-frame column explicitly.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
.remove_response        <- function(formula){
  # removes response from the expression
  # (prevents crash on formula evaluations)
  .bt_check_formula_dot(formula)
  if(attr(stats::terms(formula), "response")  == 1){
    formula[2] <- NULL
  }
  return(formula)
}
.extract_expressions    <- function(formula, legacy = FALSE){
  # extract all expressions from the formula

  return(.bt_extract_expression_bodies(.bt_formula_rhs(formula), legacy = legacy))
}
.clean_from_expression  <- function(x){
  # expression to character

  return(sub("expression\\((.*)\\)", "\\1", x))
}
.remove_expressions     <- function(formula){
  # remove all expressions from the formula

  rhs_index <- .bt_formula_rhs_index(formula)
  rhs <- .bt_remove_expression_terms(formula[[rhs_index]])
  if(is.null(rhs)){
    rhs <- 1
  }
  formula[[rhs_index]] <- rhs

  return(formula)
}
.bt_formula_rhs_index <- function(formula){
  if(length(formula) == 3L) 3L else 2L
}
.bt_formula_rhs <- function(formula){
  formula[[.bt_formula_rhs_index(formula)]]
}
.bt_validate_fixed_formula_grammar <- function(formula){

  validate_expression <- function(expression){
    if(is.symbol(expression)){
      # (a `.` never reaches this check: .remove_response() refuses it first)
      return(invisible(TRUE))
    }
    if(is.numeric(expression) && length(expression) == 1L &&
       is.finite(expression) && expression %in% c(0, 1)){
      return(invisible(TRUE))
    }
    if(is.call(expression)){
      if(!is.null(.bt_inline_spec(expression))) return(invisible(TRUE))
      call_name <- if(is.symbol(expression[[1L]])){
        as.character(expression[[1L]])
      }else{
        ""
      }
      if(identical(call_name, "^") && length(expression) == 3L){
        degree <- expression[[3L]]
        if(is.numeric(degree) && length(degree) == 1L && is.finite(degree) &&
           degree >= 2 && degree <= .Machine$integer.max && degree == floor(degree)){
          validate_expression(expression[[2L]])
          return(invisible(TRUE))
        }
      }
      if(call_name %in% c("+", "-", "*", ":", "/", "^", "(")){
        for(argument in as.list(expression)[-1L]){
          validate_expression(argument)
        }
        return(invisible(TRUE))
      }

      expression_label <- .bt_deparse_expr(expression)
      if(identical(call_name, "offset")){
        stop(
          "Unsupported fixed-formula call '", expression_label,
          "'. offset() is not supported; use expression(...) for an explicit ",
          "JAGS-scale offset.",
          call. = FALSE
        )
      }
      stop(
        "Unsupported fixed-formula call '", expression_label,
        "'. Create the transformed value as a data-frame column and reference ",
        "that column by name.",
        call. = FALSE
      )
    }

    stop(
      "Unsupported fixed-formula expression '",
      .bt_deparse_expr(expression),
      "'. Use literal data-frame column names.",
      call. = FALSE
    )
  }

  validate_expression(.bt_formula_rhs(formula))
  invisible(TRUE)
}
.bt_validate_formula_replay_grammar <- function(formula){

  if(!inherits(formula, "formula")){
    stop("'formula' must be a formula.", call. = FALSE)
  }

  validation_formula <- .remove_response(formula)
  validation_formula <- .remove_expressions(validation_formula)
  validation_formula <- .remove_random_effects(validation_formula)
  .bt_validate_fixed_formula_grammar(validation_formula)
}
.bt_is_expression_call <- function(x){
  is.call(x) && identical(as.character(x[[1L]]), "expression")
}
.bt_contains_expression_call <- function(x){
  if(.bt_is_expression_call(x)){
    return(TRUE)
  }
  if(is.call(x) || is.pairlist(x)){
    return(any(vapply(as.list(x)[-1], .bt_contains_expression_call, logical(1))))
  }

  FALSE
}
# The texts of the expression() terms of a formula: written into the linear
# predictor and evaluated in R, with their numeric constants as JAGS reads them
# back (deparse()'s default width); with 'legacy', as fits saved before these
# constants were written exactly wrote them (deparse(), 15 significant digits).
.bt_extract_expression_bodies <- function(x, legacy = FALSE){
  if(.bt_is_expression_call(x)){
    return(lapply(as.list(x)[-1], function(expression_body){
      if(legacy){
        return(paste0(deparse(expression_body), collapse = " "))
      }
      .bt_jags_expression_text(expression_body, width.cutoff = 60L, collapse = " ")
    }))
  }
  if(is.call(x) || is.pairlist(x)){
    return(unlist(lapply(as.list(x)[-1], .bt_extract_expression_bodies, legacy = legacy), recursive = FALSE))
  }

  list()
}
# Whether a fitted formula design records that its expression() terms are
# written exactly (.bt_jags_expression_text(), the 'expression_rendering' of
# .JAGS_formula_design_object()). A design without the record was saved
# before: its fit used the deparse() text of its terms (15 significant
# digits), which supplied terms may match (.bt_formula_expression_terms_match()).
.bt_formula_design_exact_expressions <- function(design){

  identical(design$expression_rendering, "exact")
}
# The text of an expression() term as R parses it ('parsed', an expression
# vector) and its terminal tokens in order: their parser 'token' types, their
# 'text', and the 'value' JAGS reads from each numeric constant
# (.JAGS_read_number(), the C library's strtod()); NA for the other tokens and
# for a constant JAGS reads as no number (such as 2L or TRUE). R's parser does
# not round long digit strings correctly, so its doubles can differ from the
# ones JAGS reads from the same text. NULL for a text that does not parse.
.bt_formula_expression_tokens <- function(text){

  parsed <- tryCatch(parse(text = text, keep.source = TRUE), error = function(e) NULL)
  if(is.null(parsed)){
    return(NULL)
  }
  tokens <- utils::getParseData(parsed, includeText = TRUE)
  if(is.null(tokens)){
    return(list(parsed = parsed, token = character(), text = character(), value = numeric()))
  }
  tokens <- tokens[tokens$terminal, , drop = FALSE]
  tokens <- tokens[order(tokens$line1, tokens$col1), , drop = FALSE]
  value <- rep.int(NA_real_, nrow(tokens))
  numeric <- tokens$token == "NUM_CONST"
  value[numeric] <- .JAGS_read_number(tokens$text[numeric])

  list(parsed = parsed, token = tokens$token, text = tokens$text, value = value)
}
# Whether two texts of an expression() term are the same term: the same text,
# or the same sequence of tokens (.bt_formula_expression_tokens()) with the
# same doubles as JAGS reads them from the numeric constants (identical()) and
# the same text of every other token. The text of a constant depends on
# options(scipen) ('1e-08' or '0.00000001'), its value does not. A text that
# does not parse is only the same as an identical text.
.bt_formula_expression_terms_equal <- function(x, y){

  x <- paste(x, collapse = " ")
  y <- paste(y, collapse = " ")
  if(identical(x, y)){
    return(TRUE)
  }
  x <- .bt_formula_expression_tokens(x)
  y <- .bt_formula_expression_tokens(y)
  if(is.null(x) || is.null(y) || !identical(x$token, y$token)){
    return(FALSE)
  }
  read <- !is.na(x$value) & !is.na(y$value)

  identical(x$value[read], y$value[read]) && identical(x$text[!read], y$text[!read])
}
# The legacy texts (.bt_extract_expression_bodies()) of the expression() terms
# of a supplied 'formula' that may match the terms of a 'fitted_design': only
# for a design saved before it recorded the exact rendering
# (.bt_formula_design_exact_expressions()), NULL otherwise.
.bt_formula_expression_legacy_terms <- function(formula, fitted_design){

  if(.bt_formula_design_exact_expressions(fitted_design) || !inherits(formula, "formula")){
    return(NULL)
  }

  .extract_expressions(formula, legacy = TRUE)
}
# The expression() terms of a supplied 'formula' as the 'fitted_design' wrote
# them: a supplied term that is a fitted term (.bt_formula_expression_terms_equal())
# is the fitted text. For a design saved before it recorded the exact
# rendering, a supplied term whose legacy text is a fitted term is also that
# fitted term, which the fit used (fitted with the constants of that text).
# Other terms keep their text.
.bt_formula_expression_fitted_terms <- function(formula, fitted_design){

  supplied <- .extract_expressions(formula)
  legacy <- .bt_formula_expression_legacy_terms(formula, fitted_design)
  fitted_terms <- fitted_design$transformed_terms
  fitted_term <- function(term){
    Find(function(fitted) .bt_formula_expression_terms_equal(fitted, term), fitted_terms)
  }
  for(k in seq_along(supplied)){
    fitted <- fitted_term(supplied[[k]])
    if(is.null(fitted) && !is.null(legacy)){
      fitted <- fitted_term(legacy[[k]])
    }
    if(!is.null(fitted)){
      supplied[[k]] <- paste(fitted, collapse = " ")
    }
  }

  supplied
}
# Whether the expression() terms of a design rebuilt from a supplied
# 'formula' ('rebuilt', the text of the formatter) are the terms of a
# 'fitted_design', in order (.bt_formula_expression_terms_equal(), whatever
# the options that wrote either text); for a design saved before it recorded
# the exact rendering, also the fitted term as the legacy rendering writes
# the supplied term (.bt_formula_expression_legacy_terms()).
.bt_formula_expression_terms_match <- function(fitted_design, rebuilt, formula){

  fitted <- fitted_design$transformed_terms
  if(identical(fitted, rebuilt)){
    return(TRUE)
  }
  if(length(fitted) != length(rebuilt)){
    return(FALSE)
  }
  legacy <- .bt_formula_expression_legacy_terms(formula, fitted_design)
  if(!is.null(legacy) && length(legacy) != length(fitted)){
    return(FALSE)
  }

  all(vapply(seq_along(fitted), function(k){
    .bt_formula_expression_terms_equal(fitted[[k]], rebuilt[[k]]) ||
      (!is.null(legacy) && .bt_formula_expression_terms_equal(fitted[[k]], legacy[[k]]))
  }, logical(1)))
}
.bt_formula_expression_label <- function(expression_body){

  if(is.character(expression_body)){
    return(paste(expression_body, collapse = " "))
  }
  paste(deparse(expression_body), collapse = " ")
}
.bt_formula_expression_stop <- function(expression_label, detail = NULL){

  stop(
    "expression() term '", expression_label, "' is not replayable",
    if(is.null(detail)) "." else paste0(": ", detail, "."),
    " Use numeric constants, replayable data, 'i' row indexing, sampled scalar ",
    "or one-dimensional indexed parameters, arithmetic operators, or abs(), ",
    "exp(), log(), and sqrt().",
    call. = FALSE
  )
}
.bt_validate_formula_expression_node <- function(node, expression_label){

  if(is.numeric(node) && length(node) == 1L && is.finite(node)){
    return(invisible(TRUE))
  }
  if(is.symbol(node)){
    symbol <- as.character(node)
    if(!identical(symbol, "i")){
      valid_name <- tryCatch({
        .bt_check_jags_node_name(symbol, "expression symbol")
        TRUE
      }, error = function(e) FALSE)
      if(!isTRUE(valid_name)){
        .bt_formula_expression_stop(
          expression_label,
          paste0("invalid JAGS symbol '", symbol, "'")
        )
      }
    }
    return(invisible(TRUE))
  }
  if(!is.call(node) || !is.symbol(node[[1L]])){
    .bt_formula_expression_stop(expression_label, "unsupported syntax")
  }

  call_name <- as.character(node[[1L]])
  arguments <- as.list(node)[-1L]
  valid_arity <- switch(
    call_name,
    "(" = length(arguments) == 1L,
    "+" = length(arguments) %in% c(1L, 2L),
    "-" = length(arguments) %in% c(1L, 2L),
    "*" = length(arguments) == 2L,
    "/" = length(arguments) == 2L,
    "^" = length(arguments) == 2L,
    "[" = length(arguments) >= 2L,
    "abs" = length(arguments) == 1L,
    "exp" = length(arguments) == 1L,
    "log" = length(arguments) == 1L,
    "sqrt" = length(arguments) == 1L,
    FALSE
  )
  if(!isTRUE(valid_arity)){
    .bt_formula_expression_stop(
      expression_label,
      paste0("unsupported call '", call_name, "'")
    )
  }
  for(argument in arguments){
    .bt_validate_formula_expression_node(
      argument,
      expression_label
    )
  }
  invisible(TRUE)
}
# The R call of an expression() term (its text, or an R expression as
# deparse() writes it), validated for replay. With 'jags_constants', its
# numeric constants are the doubles JAGS reads from the text
# (.bt_formula_expression_tokens()), so that R evaluates a fitted term with
# the constants the fit used; otherwise the doubles of R's parser (the
# location of an expression point prior as the version-1 owners of fits saved
# by BayesTools 0.5.0 store it, .bt_formula_point_label()).
.bt_parse_formula_expression <- function(expression_body, jags_constants = TRUE){

  expression_label <- .bt_formula_expression_label(expression_body)
  tokens <- if(jags_constants){
    .bt_formula_expression_tokens(expression_label)
  }else{
    list(parsed = tryCatch(parse(text = expression_label), error = function(e) NULL))
  }
  parsed <- tokens$parsed
  if(is.null(parsed) || length(parsed) != 1L){
    .bt_formula_expression_stop(expression_label, "invalid expression syntax")
  }
  .bt_validate_formula_expression_node(
    parsed[[1L]],
    expression_label
  )
  if(!jags_constants){
    return(parsed[[1L]])
  }
  .bt_formula_expression_jags_constants(parsed[[1L]], tokens$value[tokens$token == "NUM_CONST"])
}
# A valid expression() term (.bt_validate_formula_expression_node()) with its
# numeric constants replaced by 'values', the doubles JAGS reads from the
# numeric constants of its text in order (.bt_formula_expression_tokens()).
# The calls of a valid term keep their arguments in the order of the text, so
# the n-th constant of the call is the n-th of the text. A constant JAGS reads
# as no number (NA: an integer such as 2L, which BayesTools writes into JAGS as
# 2) keeps R's value.
.bt_formula_expression_jags_constants <- function(parsed, values){

  n <- 0L
  replace <- function(node){
    if(is.numeric(node)){
      n <<- n + 1L
      return(if(n <= length(values) && !is.na(values[[n]])) values[[n]] else node)
    }
    if(is.call(node)){
      for(k in seq_along(node)[-1L]){
        node[[k]] <- replace(node[[k]])
      }
    }
    node
  }
  parsed <- replace(parsed)
  if(n != length(values)){
    stop("Internal error: the expression() term has ", n, " numeric constants, its text ",
         length(values), ".", call. = FALSE)
  }

  parsed
}
# The expression() specs a fitted design stores
# (.bt_formula_expression_specs()), with the numeric constants of their terms
# as JAGS read them from the fitted text (their 'label'): a design saved
# before the specs carried them holds the doubles of R's parser. Other values
# are returned as they are.
.bt_formula_expression_fitted_specs <- function(specs){

  if(length(specs) == 0L || !.bt_formula_expression_specs_valid(specs)){
    return(specs)
  }

  lapply(specs, function(spec){
    spec$parsed <- .bt_parse_formula_expression(spec$label)
    spec
  })
}
.bt_formula_expression_symbols <- function(node){

  if(is.symbol(node)){
    return(as.character(node))
  }
  if(!is.call(node)){
    return(character())
  }
  unique(unlist(lapply(
    as.list(node)[-1L],
    .bt_formula_expression_symbols
  ), use.names = FALSE))
}
.bt_validate_formula_expression_parameter_index <- function(node,
                                                            parameter_names,
                                                            expression_label){

  if(!is.call(node)){
    return(invisible(TRUE))
  }
  call_name <- if(is.symbol(node[[1L]])) as.character(node[[1L]]) else ""
  arguments <- as.list(node)[-1L]
  if(identical(call_name, "[") && is.symbol(arguments[[1L]]) &&
     as.character(arguments[[1L]]) %in% parameter_names &&
     length(arguments) != 2L){
    .bt_formula_expression_stop(
      expression_label,
      paste0(
        "sampled parameter '", as.character(arguments[[1L]]),
        "' must use exactly one index"
      )
    )
  }
  for(argument in arguments){
    .bt_validate_formula_expression_parameter_index(
      argument,
      parameter_names,
      expression_label
    )
  }
  invisible(TRUE)
}
.bt_formula_expression_specs <- function(expressions, data_names = character(),
                                         parameter_names = character(),
                                         allow_unresolved = FALSE,
                                         jags_constants = TRUE){

  lapply(expressions, function(expression_body){
    label <- .bt_formula_expression_label(expression_body)
    parsed <- .bt_parse_formula_expression(label, jags_constants = jags_constants)
    dependencies <- setdiff(.bt_formula_expression_symbols(parsed), "i")
    overlap <- intersect(
      dependencies,
      intersect(data_names, parameter_names)
    )
    if(length(overlap) > 0L){
      .bt_formula_expression_stop(
        label,
        paste0(
          "dependency ", paste0("'", overlap, "'", collapse = ", "),
          " is both data and a parameter"
        )
      )
    }
    data_dependencies <- dependencies[dependencies %in% data_names]
    parameter_dependencies <- dependencies[dependencies %in% parameter_names]
    .bt_validate_formula_expression_parameter_index(
      parsed,
      parameter_dependencies,
      label
    )
    unresolved_dependencies <- setdiff(
      dependencies,
      c(data_dependencies, parameter_dependencies)
    )
    if(length(unresolved_dependencies) > 0L && !isTRUE(allow_unresolved)){
      .bt_formula_expression_stop(
        label,
        paste0(
          "unknown replay dependency ",
          paste0("'", unresolved_dependencies, "'", collapse = ", ")
        )
      )
    }
    list(
      label = label,
      parsed = parsed,
      dependencies = dependencies,
      data_dependencies = data_dependencies,
      parameter_dependencies = parameter_dependencies,
      unresolved_dependencies = unresolved_dependencies
    )
  })
}
.bt_formula_expression_specs_valid <- function(specs){

  is.list(specs) && all(vapply(specs, function(spec){
    is.list(spec) && is.character(spec$label) && length(spec$label) == 1L &&
      (is.language(spec$parsed) ||
       (is.numeric(spec$parsed) && length(spec$parsed) == 1L &&
        is.finite(spec$parsed))) &&
      is.character(spec$dependencies) &&
      is.character(spec$data_dependencies) &&
      is.character(spec$parameter_dependencies) &&
      is.character(spec$unresolved_dependencies)
  }, logical(1)))
}
.bt_validate_formula_expressions <- function(expressions, data,
                                             parameter_names = character(),
                                             allow_unresolved = FALSE){

  if(length(expressions) == 0L){
    return(list())
  }
  data_names <- names(data)
  if(is.null(data_names) || any(!nzchar(data_names)) || anyDuplicated(data_names)){
    stop("Formula expression source data must have unique, nonempty names.",
         call. = FALSE)
  }
  if("i" %in% data_names){
    stop(
      "Formula expression source data cannot contain a column named 'i' ",
      "because it is reserved for JAGS-style row indexing.",
      call. = FALSE
    )
  }
  .bt_formula_expression_specs(
    expressions = expressions,
    data_names = data_names,
    parameter_names = parameter_names,
    allow_unresolved = allow_unresolved
  )
}
.bt_formula_expression_data_list <- function(data, context){

  if(is.null(data)){
    return(list())
  }
  if(is.data.frame(data)){
    return(as.list(data))
  }
  if(is.list(data)){
    return(data)
  }
  stop(context, " must be a data.frame or named list.", call. = FALSE)
}
.bt_formula_expression_validate_data_value <- function(value, name, n_rows,
                                                       context){

  if(!is.numeric(value) && !is.integer(value) && !is.logical(value)){
    stop(context, " data dependency '", name, "' must be numeric or logical.",
         call. = FALSE)
  }
  if(anyNA(value) || any(!is.finite(value))){
    stop(context, " data dependency '", name, "' must be finite.", call. = FALSE)
  }
  dimensions <- dim(value)
  row_aligned <- if(is.null(dimensions)){
    length(value) %in% c(1L, n_rows)
  }else{
    length(dimensions) > 0L && dimensions[1L] == n_rows
  }
  if(!isTRUE(row_aligned)){
    stop(
      context, " data dependency '", name,
      "' must be scalar or have ", n_rows, " rows.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
.bt_formula_expression_data <- function(specs, formula_data, model_data = NULL,
                                        n_rows, context){

  dependencies <- unique(unlist(lapply(
    specs,
    `[[`,
    "data_dependencies"
  ), use.names = FALSE))
  if(length(dependencies) == 0L){
    return(list())
  }
  formula_data <- .bt_formula_expression_data_list(formula_data, context)
  model_data <- .bt_formula_expression_data_list(model_data, context)
  overlap <- intersect(names(formula_data), names(model_data))
  for(name in intersect(overlap, dependencies)){
    if(!identical(formula_data[[name]], model_data[[name]])){
      stop(
        context, " received conflicting formula and model data for '", name,
        "'.",
        call. = FALSE
      )
    }
  }
  combined <- formula_data
  combined[setdiff(names(model_data), names(combined))] <-
    model_data[setdiff(names(model_data), names(combined))]
  missing <- setdiff(dependencies, names(combined))
  if(length(missing) > 0L){
    stop(
      context, " is missing data dependency ",
      paste0("'", missing, "'", collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  out <- combined[dependencies]
  for(name in names(out)){
    .bt_formula_expression_validate_data_value(
      out[[name]],
      name,
      n_rows,
      context
    )
  }
  out
}
.bt_formula_expression_merge_data <- function(data, stored_data = NULL,
                                              context = "Formula expression"){

  out <- .bt_formula_expression_data_list(data, context)
  stored <- .bt_formula_expression_data_list(stored_data, context)
  overlap <- intersect(names(out), names(stored))
  for(name in overlap){
    if(!identical(out[[name]], stored[[name]])){
      stop(context, " received conflicting values for data dependency '", name,
           "'.", call. = FALSE)
    }
  }
  out[setdiff(names(stored), names(out))] <- stored[setdiff(names(stored), names(out))]
  out
}
.bt_formula_expression_merge_jags_data <- function(generated, supplied,
                                                   context){

  if(is.null(generated)){
    generated <- list()
  }
  if(is.null(supplied)){
    supplied <- list()
  }
  overlap <- intersect(names(generated), names(supplied))
  for(name in overlap){
    if(!identical(generated[[name]], supplied[[name]])){
      stop(context, " contains conflicting JAGS data named '", name, "'.",
           call. = FALSE)
    }
  }
  generated[setdiff(names(supplied), names(generated))] <-
    supplied[setdiff(names(supplied), names(generated))]
  generated
}
.bt_formula_expression_finalize_design <- function(design, formula_data,
                                                   model_data,
                                                   parameter_names,
                                                   forbidden_parameters,
                                                   context){

  expressions <- design$transformed_terms
  if(length(expressions) == 0L){
    design$expression_specs <- list()
    design$expression_data <- list()
    return(design)
  }
  formula_data_list <- .bt_formula_expression_data_list(formula_data, context)
  model_data_list <- .bt_formula_expression_data_list(model_data, context)
  data_names <- unique(c(names(formula_data_list), names(model_data_list)))
  parameter_names <- unique(.bt_parameter_coordinates_base(parameter_names))
  specs <- .bt_formula_expression_specs(
    expressions = expressions,
    data_names = data_names,
    parameter_names = parameter_names,
    allow_unresolved = FALSE
  )
  expression_parameters <- unique(unlist(lapply(
    specs,
    `[[`,
    "parameter_dependencies"
  ), use.names = FALSE))
  forbidden <- intersect(expression_parameters, forbidden_parameters)
  if(length(forbidden) > 0L){
    stop(
      context, " cannot replay formula-output dependency ",
      paste0("'", forbidden, "'", collapse = ", "),
      "; cross-formula and self-referential expression dependencies are not ",
      "supported.",
      call. = FALSE
    )
  }
  design$expression_specs <- specs
  design$expression_data <- .bt_formula_expression_data(
    specs = specs,
    formula_data = formula_data_list,
    model_data = model_data_list,
    n_rows = nrow(design$source_data),
    context = context
  )
  design
}
.bt_formula_expression_sample_names <- function(samples){

  if(is.matrix(samples) || is.data.frame(samples)){
    return(colnames(samples))
  }
  names(samples)
}
.bt_formula_expression_parameter_roots <- function(samples,
                                                   parameters = NULL){

  sample_names <- .bt_formula_expression_sample_names(samples)
  sample_roots <- if(is.null(sample_names)) character() else
    .bt_parameter_coordinates_base(sample_names)
  unique(c(sample_roots, names(parameters)))
}
.bt_formula_expression_indexed_draws <- function(values, indices){

  out <- list(
    values = unname(as.matrix(values)),
    indices = indices,
    size = max(indices)
  )
  class(out) <- c("BayesTools_formula_expression_indexed_draws", "list")
  out
}
.bt_formula_expression_parameter_value <- function(draws, draw){

  if(inherits(draws, "BayesTools_formula_expression_indexed_draws")){
    value <- rep.int(NA_real_, draws$size)
    value[draws$indices] <- draws$values[draw, ]
    return(value)
  }
  unname(draws[draw, ])
}
.bt_formula_expression_resolve_specs <- function(expressions, data, samples,
                                                 parameters = NULL){

  if(.bt_formula_expression_specs_valid(expressions)){
    if(any(vapply(expressions, function(spec){
      length(spec$unresolved_dependencies) > 0L
    }, logical(1)))){
      expressions <- vapply(expressions, `[[`, character(1), "label")
    }else{
      return(expressions)
    }
  }
  data_names <- names(.bt_formula_expression_data_list(
    data,
    "Formula expression source data"
  ))
  .bt_formula_expression_specs(
    expressions = expressions,
    data_names = data_names,
    parameter_names = .bt_formula_expression_parameter_roots(
      samples,
      parameters
    ),
    allow_unresolved = FALSE
  )
}
.bt_formula_expression_validate_replay_data <- function(specs, data, n_rows,
                                                        context){

  dependencies <- unique(unlist(lapply(
    specs,
    `[[`,
    "data_dependencies"
  ), use.names = FALSE))
  missing <- setdiff(dependencies, names(data))
  if(length(missing) > 0L){
    stop(
      context, " is missing expression data dependency ",
      paste0("'", missing, "'", collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  for(name in dependencies){
    .bt_formula_expression_validate_data_value(
      data[[name]],
      name,
      n_rows,
      context
    )
  }
  invisible(TRUE)
}
.bt_formula_expression_parameter_draws <- function(samples, parameters,
                                                   parameter, n_draws,
                                                   context){

  if(!is.null(parameters[[parameter]])){
    if(n_draws != 1L){
      stop(context, " internal parameter reconstruction requires one draw.",
           call. = FALSE)
    }
    value <- parameters[[parameter]]
    if(!is.numeric(value) || is.matrix(value) || length(dim(value)) > 1L){
      stop(context, " parameter '", parameter,
           "' must be scalar or one-dimensional.", call. = FALSE)
    }
    return(matrix(unname(value), nrow = 1L))
  }

  if(is.matrix(samples) || is.data.frame(samples)){
    sample_names <- colnames(samples)
    direct <- !is.null(sample_names) && parameter %in% sample_names
    indexed <- JAGS_indexed_parameter_matrix(samples, parameter)
    if(isTRUE(direct) && !is.null(indexed)){
      stop(context, " parameter '", parameter,
           "' has both scalar and indexed coordinates.", call. = FALSE)
    }
    if(isTRUE(direct)){
      return(matrix(samples[, parameter], ncol = 1L))
    }
    if(!is.null(indexed)){
      indices <- .JAGS_indexed_parameter_indices(colnames(indexed), parameter)
      return(.bt_formula_expression_indexed_draws(indexed, indices))
    }
  }else{
    sample_names <- names(samples)
    direct <- !is.null(sample_names) && parameter %in% sample_names
    indexed <- JAGS_indexed_parameter_vector(samples, parameter)
    if(isTRUE(direct) && length(indexed) > 0L){
      stop(context, " parameter '", parameter,
           "' has both scalar and indexed coordinates.", call. = FALSE)
    }
    if(isTRUE(direct)){
      return(matrix(samples[[parameter]], nrow = 1L))
    }
    if(length(indexed) > 0L){
      indices <- .JAGS_indexed_parameter_indices(names(indexed), parameter)
      return(.bt_formula_expression_indexed_draws(
        matrix(unname(indexed), nrow = 1L),
        indices
      ))
    }
  }
  stop(
    context, " cannot reconstruct expression parameter '", parameter,
    "' from posterior or bridge coordinates.",
    call. = FALSE
  )
}
.bt_formula_expression_index <- function(x, ...){

  indices <- list(...)
  if(length(indices) <= 1L){
    return(base::`[`(x, ...))
  }
  dimensions <- dim(x)
  if(length(dimensions) != length(indices)){
    stop("Indexed expression must supply one index for every array dimension.",
         call. = FALSE)
  }
  index_lengths <- lengths(indices)
  common_length <- max(index_lengths)
  if(common_length == 0L ||
     any(!index_lengths %in% c(1L, common_length))){
    stop("Indexed expression indices must have length 1 or a common nonzero length.",
         call. = FALSE)
  }
  for(index_i in seq_along(indices)){
    index <- indices[[index_i]]
    if((!is.numeric(index) && !is.logical(index)) || is.complex(index) ||
       !is.null(dim(index)) || any(!is.finite(index)) ||
       any(index <= 0 | index != floor(index) | index > dimensions[[index_i]])){
      stop("Indexed expression coordinates must be finite positive integers within their array dimensions.",
           call. = FALSE)
    }
    index <- as.numeric(index)
    indices[[index_i]] <- if(length(index) == 1L){
      rep.int(index, common_length)
    }else{
      index
    }
  }
  x[do.call(cbind, indices)]
}
.bt_formula_expression_eval <- function(spec, data, n_rows,
                                        parameter_values = list(), context,
                                        mode = "row"){

  env_data <- data
  if(identical(mode, "row")) env_data[["i"]] <- seq_len(n_rows)
  env_data[names(parameter_values)] <- parameter_values
  env_data[["["]] <- if(identical(mode, "point")) .bt_formula_point_index else .bt_formula_expression_index
  value <- tryCatch(
    eval(spec$parsed, envir = list2env(env_data, parent = baseenv())),
    error = function(e) e
  )
  if(inherits(value, "error")){
    if(identical(mode, "point") && inherits(value, "BayesTools_formula_point_unavailable")) stop(value)
    stop(
      context, " '", spec$label, "' could not be evaluated: ",
      conditionMessage(value),
      call. = FALSE
    )
  }
  if(!is.numeric(value) && !is.integer(value) && !is.logical(value)){
    stop(context, " '", spec$label, "' must evaluate to numeric values.",
         call. = FALSE)
  }
  if(identical(mode, "point") && !is.numeric(value)){
    .bt_formula_point_stop(context, "nonnumeric_point_expression", "the result must be numeric")
  }
  value <- as.numeric(value)
  if(identical(mode, "point") && length(value) != 1L){
    .bt_formula_point_stop(context, "nonscalar_point_expression", "the result must be one finite scalar")
  }
  if(length(value) == 1L){
    value <- rep.int(value, n_rows)
  }
  if(length(value) != n_rows){
    stop(
      context, " '", spec$label,
      "' must evaluate to length 1 or ", n_rows, ".",
      call. = FALSE
    )
  }
  if(any(!is.finite(value))){
    if(identical(mode, "point")) .bt_formula_point_stop(context,
      "nonfinite_point_expression", "the expression produced a nonfinite value")
    stop(context, " '", spec$label, "' produced non-finite values.",
         call. = FALSE)
  }
  value
}
.bt_formula_expression_row_values <- function(expressions, data, n_rows,
                                              context = "Formula expression",
                                              samples = NULL,
                                              parameters = NULL){

  if(length(expressions) == 0L){
    return(rep.int(0, n_rows))
  }
  check_int(n_rows, "n_rows", lower = 0, allow_NA = FALSE)
  if(n_rows == 0L){
    return(numeric())
  }
  env_data <- .bt_formula_expression_data_list(data, context)
  if("i" %in% names(env_data)){
    stop(
      context,
      " source data cannot contain a column named 'i' because it is reserved ",
      "for JAGS-style row indexing inside expression() terms.",
      call. = FALSE
    )
  }
  specs <- .bt_formula_expression_resolve_specs(
    expressions,
    env_data,
    samples,
    parameters
  )
  .bt_formula_expression_validate_replay_data(
    specs,
    env_data,
    n_rows,
    context
  )

  total <- rep.int(0, n_rows)
  for(spec in specs){
    parameter_values <- lapply(spec$parameter_dependencies, function(parameter){
      values <- .bt_formula_expression_parameter_draws(
        samples,
        parameters,
        parameter,
        n_draws = 1L,
        context = context
      )
      .bt_formula_expression_parameter_value(values, 1L)
    })
    names(parameter_values) <- spec$parameter_dependencies
    total <- total + .bt_formula_expression_eval(
      spec,
      env_data,
      n_rows,
      parameter_values,
      context
    )
  }

  total
}

.bt_formula_expression_contribution_matrix <- function(expressions, data,
                                                       n_rows, n_draws,
                                                       context = "Formula expression",
                                                       samples = NULL,
                                                       parameters = NULL){

  env_data <- .bt_formula_expression_data_list(data, context)
  specs <- .bt_formula_expression_resolve_specs(
    expressions,
    env_data,
    samples,
    parameters
  )
  .bt_formula_expression_validate_replay_data(
    specs,
    env_data,
    n_rows,
    context
  )
  parameter_names <- unique(unlist(lapply(
    specs,
    `[[`,
    "parameter_dependencies"
  ), use.names = FALSE))
  parameter_draws <- lapply(parameter_names, function(parameter){
    .bt_formula_expression_parameter_draws(
      samples,
      parameters,
      parameter,
      n_draws,
      context
    )
  })
  names(parameter_draws) <- parameter_names

  output <- matrix(0, nrow = n_rows, ncol = n_draws)
  for(spec in specs){
    if(length(spec$parameter_dependencies) == 0L){
      value <- .bt_formula_expression_eval(
        spec,
        env_data,
        n_rows,
        context = context
      )
      output <- output + matrix(value, nrow = n_rows, ncol = n_draws)
      next
    }
    for(draw in seq_len(n_draws)){
      parameter_values <- lapply(
        spec$parameter_dependencies,
        function(parameter){
          .bt_formula_expression_parameter_value(
            parameter_draws[[parameter]],
            draw
          )
        }
      )
      names(parameter_values) <- spec$parameter_dependencies
      output[, draw] <- output[, draw] + .bt_formula_expression_eval(
        spec,
        env_data,
        n_rows,
        parameter_values,
        context
      )
    }
  }
  output
}

.bt_resolve_formula_expression_terms <- function(formula, fitted_design,
                                                 replay_fitted_formula){

  if(isTRUE(replay_fitted_formula)){
    terms <- .bt_formula_expression_fitted_specs(fitted_design$expression_specs)
    if(is.null(terms)){
      terms <- fitted_design$transformed_terms
    }
    if(is.null(terms)){
      return(list())
    }
    return(terms)
  }
  if(is.null(formula)){
    return(list())
  }
  # a supplied term of a fit saved before the constants were written exactly
  # is evaluated with the constants the fit used
  .bt_formula_expression_fitted_terms(formula, fitted_design)
}

.bt_remove_expression_terms <- function(x){
  if(.bt_is_expression_call(x)){
    return(NULL)
  }

  if(is.call(x)){
    call_name <- if(is.symbol(x[[1L]])) as.character(x[[1L]]) else ""
    if(call_name == "+" && length(x) == 3L){
      lhs <- .bt_remove_expression_terms(x[[2L]])
      rhs <- .bt_remove_expression_terms(x[[3L]])
      if(is.null(lhs)){
        return(rhs)
      }
      if(is.null(rhs)){
        return(lhs)
      }
      return(call("+", lhs, rhs))
    }
    if(call_name == "-" && length(x) == 3L){
      if(.bt_contains_expression_call(x[[3L]])){
        stop("expression() terms must be additive formula terms.", call. = FALSE)
      }
      lhs <- .bt_remove_expression_terms(x[[2L]])
      rhs <- x[[3L]]
      if(is.null(lhs)){
        lhs <- 1
      }
      return(call("-", lhs, rhs))
    }
    if(.bt_contains_expression_call(x)){
      stop("expression() terms must be additive formula terms.", call. = FALSE)
    }
  }

  x
}
.bt_formula_random_terms <- function(formula){

  if(inherits(formula, "BayesTools_random_effects")){
    return(formula$terms)
  }
  random_terms <- attr(formula, "random_terms", exact = TRUE)
  if(is.list(random_terms)){
    return(random_terms)
  }

  .bt_parse_random_effects(formula)$terms
}
.bt_formula_random_formula <- function(formula){

  if(inherits(formula, "BayesTools_random_effects")){
    return(formula$formula)
  }

  formula
}
.bt_formula_preserve_random_terms <- function(formula, random_terms){

  if(is.list(random_terms)){
    attr(formula, "random_terms") <- random_terms
  }
  formula
}
.has_random_effects     <- function(formula){
  return(length(.bt_formula_random_terms(formula)) > 0L)
}
.remove_random_effects  <- function(formula){
  return(.bt_fixed_formula(formula))
}
.get_grouping_factor    <- function(x){
  has_grouping            <- grepl("\\|", x)
  grouping                <- rep("", length(x))
  grouping[has_grouping]  <- trimws(sub(".*\\|\\s*", "", x[has_grouping]))
  return(grouping)
}
.JAGS_formula_default_prior_names <- function(){
  c("__default_continuous", "__default_factor")
}
.JAGS_formula_is_lazy_default_prior <- function(x){
  is.function(x) && typeof(x) == "closure" && length(formals(x)) == 0L
}
.JAGS_formula_check_prior_list <- function(prior_list){

  default_prior_names <- .JAGS_formula_default_prior_names()
  prior_names         <- names(prior_list)

  for(i in seq_along(prior_list)){
    prior_name  <- if(is.null(prior_names)) "" else prior_names[[i]]
    prior_value <- prior_list[[i]]

    # an R-squared budget is an entry named by its budget (see prior_R2())
    if(is.R2_budget(prior_value) || inherits(prior_value, "BayesTools_g")){
      next
    }
    if(is.list(prior_value) && !is.prior(prior_value) && length(prior_value) > 0L &&
       all(vapply(prior_value, is.R2_budget, logical(1)))){
      .bt_R2_stop("Several R-squared budgets are separate entries of the formula prior list, each named by its budget.")
    }

    if(prior_name %in% default_prior_names){
      if(is.prior(prior_value) || .JAGS_formula_is_lazy_default_prior(prior_value)){
        next
      }
      if(is.function(prior_value)){
        stop(
          paste0(
            "The 'prior_list[[\"", prior_name, "\"]]' entry must be a prior object ",
            "or a zero-argument function returning a prior object."
          ),
          call. = FALSE
        )
      }
    }

    if(!is.prior(prior_value)){
      stop("'prior_list' must be a list of priors.", call. = FALSE)
    }
  }

  return()
}
.JAGS_formula_resolve_default_prior <- function(default_prior, default_name){

  if(.JAGS_formula_is_lazy_default_prior(default_prior)){
    default_prior <- default_prior()
    if(!is.prior(default_prior)){
      stop(
        paste0(
          "The 'prior_list[[\"", default_name, "\"]]' lazy default must return ",
          "a BayesTools prior object."
        ),
        call. = FALSE
      )
    }
  }
  .bt_refuse_formula_term_improper(default_prior, default_name)

  return(default_prior)
}
.JAGS_formula_canonicalize_none_prior <- function(prior_object){

  if(!is.prior.none(prior_object)){
    return(prior_object)
  }

  output <- prior(
    "point",
    list(location = 0),
    prior_weights = .prior_model_weight(prior_object)
  )
  prior_attributes <- attributes(prior_object)
  metadata_names <- setdiff(names(prior_attributes), c("names", "class"))
  for(metadata_name in metadata_names){
    attr(output, metadata_name) <- prior_attributes[[metadata_name]]
  }

  output
}
# Whether a prior is a point mass at exactly zero that declares no factor
# coding: prior_none() or a plain point prior whose locations are all zero. On
# a factor term it fixes every coefficient at zero in any coding.
.bt_formula_is_plain_zero_prior <- function(prior){

  if(is.prior.none(prior)){
    return(TRUE)
  }
  if(!is.prior.point(prior) || .bt_prior_is_factor_family(prior) || .is_prior_expression(prior)){
    return(FALSE)
  }
  location <- prior$parameters[["location"]]
  is.numeric(location) && length(location) >= 1L && all(location == 0)
}
# The zero spike of prior_factor() in the 'contrast' of a factor term, which
# replaces a plain point prior at zero or prior_none() ('prior') on the term:
# for a budget's terms in the budget's contrast (.bt_R2_exclusion_prior()),
# otherwise in the codes the term has (.bt_formula_zero_factor_priors()). It
# keeps the model weight; with 'keep_metadata', also the other attributes
# (such as 'multiply_by'), which a point prior at zero on a continuous term
# keeps too (.JAGS_formula_canonicalize_none_prior()).
.bt_formula_zero_factor_prior <- function(prior, contrast, keep_metadata = TRUE){

  output <- prior_factor(
    "spike", list(0), contrast = contrast,
    prior_weights = .prior_model_weight(prior)
  )
  if(isTRUE(keep_metadata)){
    prior_attributes <- attributes(prior)
    for(metadata_name in setdiff(names(prior_attributes), c("names", "class"))){
      attr(output, metadata_name) <- prior_attributes[[metadata_name]]
    }
  }

  output
}
# A plain point prior at zero on a factor term declares no contrast and takes
# no part in the coding of the formula: the contrasts of the factors ('data')
# and the codes of every term ('factor_codes') are resolved without it. It
# then fixes the term's columns, the products of the codes the term has (a
# factor's resolved contrast, or independent where the term codes it by level
# indicators), at zero, as the zero spike of prior_factor()
# (.bt_formula_zero_factor_prior()) in the contrast of an explicit spike that
# compiles the formula the same way, if one does: 'resolve' resolves the
# contrasts and codes with such a spike in place of the zero prior. The
# contrast that describes the term's codes is tried first (their common
# contrast, else the orthonormal, else the mean-difference, else the
# treatment contrast among them), then the treatment, mean-difference,
# orthonormal, and independent contrasts. Where no spike compiles the same way (the
# factors of the term are coded differently), the zero prior keeps the codes
# of the term and takes that contrast for its summaries. No prior_factor()
# spike has an ordered contrast, so a term coded by ordered contrasts only is
# refused unless such a spike compiles it the same way.
.bt_formula_zero_factor_priors <- function(prior_list, model_terms, model_terms_type,
                                           predictors_type, data, factor_codes, resolve,
                                           ordered_codes){

  factor_predictors <- names(predictors_type)[predictors_type == "factor"]
  contrast_names <- c(orthonormal = "contr.orthonormal", meandif = "contr.meandif",
                      treatment = "contr.treatment", independent = "contr.independent")
  bound <- prior_list
  for(model_term in model_terms[model_terms_type[model_terms] == "factor"]){
    prior <- prior_list[[model_term]]
    if(is.null(prior) || !.bt_formula_is_plain_zero_prior(prior)){
      next
    }
    factors <- intersect(strsplit(model_term, ":", fixed = TRUE)[[1L]], factor_predictors)
    codes <- vapply(factors, function(factor_name){
      if(factor_codes[factor_name, model_term] == 2L){
        return("contr.independent")
      }
      contrast <- attr(data[[factor_name]], "contrasts", exact = TRUE)
      if(is.null(contrast)) "contr.treatment" else if(is.character(contrast)) contrast[[1L]] else NA_character_
    }, character(1))
    ordered <- .prior_ordered_is_contrast_name(codes)
    if(anyNA(codes) || !all(codes[!ordered] %in% contrast_names)){
      stop("Internal error: unsupported resolved contrast of the factor term '", model_term, "'.",
           call. = FALSE)
    }
    described <- unique(codes[!ordered])
    describing <- if(length(described) == 0L){
      NULL
    }else if(all(described == "contr.independent")){
      "independent"
    }else{
      names(contrast_names)[contrast_names %in% described][[1L]]
    }
    same_coding <- function(contrast){
      explicit <- prior_list
      explicit[[model_term]] <- prior_factor("spike", list(0), contrast = contrast)
      resolved <- tryCatch(resolve(explicit), error = function(e) NULL)
      !is.null(resolved) && identical(resolved$codes, factor_codes) &&
        identical(resolved$data[factor_predictors], data[factor_predictors])
    }
    contrast <- describing
    for(candidate in unique(c(describing, "treatment", "meandif", "orthonormal", "independent"))){
      if(same_coding(candidate)){
        contrast <- candidate
        break
      }
    }
    if(is.null(contrast)){
      # the remedy that compiles: an ordered zero spike, unless the ordered
      # priors of BayesTools 0.5.0 refuse it on the term
      # (.bt_validate_indicator_coded_factor_priors(), by 'ordered_codes'),
      # else the independent zero spike, which codes the term by level
      # indicators
      ordered_factor <- factors[ordered][[1L]]
      remedy <- if(any(ordered_codes[factors[ordered], model_term] == 2L)){
        paste0("prior_factor(\"spike\", list(0), contrast = \"independent\"), which has one ",
               "coefficient per level, each fixed at zero,")
      }else{
        paste0("prior_ordered(prior(\"spike\", list(0)), contrast = \"",
               sub("contr.ordered_", "", codes[[ordered_factor]], fixed = TRUE), "\")")
      }
      .bt_ordered_stop(paste0(
        "A point prior at zero on the factor term '", model_term, "' is unavailable: its ",
        "factor '", ordered_factor, "' has the ordered contrast of its other terms, ",
        "which no prior_factor() point prior expresses. Use ", remedy, " for the term instead."
      ), "BayesTools_ordered_unavailable")
    }
    bound[[model_term]] <- .bt_formula_zero_factor_prior(prior, contrast)
  }

  bound
}

# The 'multiply_by' multiplier of a fixed-effect term prior is a number (also
# written as the text of one finite decimal number, such as "2" or "-1.5e0",
# which is that number: .bt_formula_multiplier_number()), a JAGS node
# reference (a name, or an indexed element such as "tau[2]", which the R
# consumers read by its coordinate name; the pattern of random-effect SD
# multipliers, .bt_random_sd_prior_multiply_by()), or any other text, an
# expression of model parameters, data and numbers such as "sigma + 1". The model holds an
# expression in parentheses ('(sigma + 1) * mu_x * mu_data_x[i]';
# .bt_dnode_linear_predictor_multiplier_syntax()); the R consumers that would
# evaluate it (prediction, bridge sampling, original-scale conversions, prior
# laws, hypothesis tests, mixed posteriors) refuse it instead
# (.bt_formula_multiplier_expression_stop()), and none reads it as a node name.
# A text that is not one such expression is refused when the formula is
# compiled (.bt_formula_multiplier_check()).
.bt_formula_multiplier_node_pattern <- "^[A-Za-z][A-Za-z0-9._]*(\\[[1-9][0-9]*(,[1-9][0-9]*)*\\])?$"
.bt_formula_multiplier_number_pattern <- "^[[:space:]]*[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][+-]?[0-9]+)?[[:space:]]*$"

# The number of a multiplier written as the text of one finite decimal number,
# read as JAGS reads the text (.JAGS_read_number()); NULL for any other value.
# The surrounding whitespace that the pattern admits is the whitespace that is
# trimmed (also vertical tabs and form feeds, at either end).
.bt_formula_multiplier_number <- function(multiply_by){

  if(!is.character(multiply_by) || length(multiply_by) != 1L || is.na(multiply_by) ||
     !grepl(.bt_formula_multiplier_number_pattern, multiply_by)){
    return(NULL)
  }
  value <- .JAGS_read_number(trimws(multiply_by, whitespace = "[[:space:]]"))
  if(is.finite(value)) value
}

# A fixed-term multiplier with the text of a number replaced by that number,
# so that it has the meaning of the number wherever it is read: JAGS_formula()
# stores it so (.bt_formula_multiplier_normalize_priors()), and the readers
# of stored multipliers apply it as well.
.bt_formula_multiplier_value <- function(multiply_by){

  number <- .bt_formula_multiplier_number(multiply_by)
  if(is.null(number)) multiply_by else number
}

.bt_formula_multiplier_normalize_priors <- function(prior_list, model_terms){

  for(model_term in intersect(model_terms, names(prior_list))){
    number <- .bt_formula_multiplier_number(attr(prior_list[[model_term]], "multiply_by", exact = TRUE))
    if(!is.null(number)){
      attr(prior_list[[model_term]], "multiply_by") <- number
    }
  }

  prior_list
}

.bt_formula_multiplier_is_expression <- function(multiply_by){

  is.character(multiply_by) && length(multiply_by) == 1L && !is.na(multiply_by) &&
    !grepl(.bt_formula_multiplier_node_pattern, multiply_by) &&
    is.null(.bt_formula_multiplier_number(multiply_by))
}

# Refuses an invalid fixed-term multiplier when the formula is compiled: one
# finite number, or one text that is a node reference or parses as one
# expression (a text such as "sigma) * (2" would not be multiplied as a whole
# in the model even in parentheses) whose numbers JAGS reads as finite
# numbers (.bt_formula_multiplier_jags_number_pattern; not "2L" or "1e400").
# An expression of model parameters, model data or numbers ("sigma + 1",
# "exp(k)", "exp(0)") multiplies the term in the model; where its role
# matters, the R-squared dilution decides it from the laws of its nodes
# (.bt_R2_dilution_multiplier_law()), and the R consumers that would
# evaluate it refuse it
# (.bt_formula_multiplier_expression_stop()).
.bt_formula_multiplier_check <- function(multiply_by, model_term){

  if(is.null(multiply_by)){
    return(invisible(NULL))
  }
  valid <- if(is.numeric(multiply_by)){
    length(multiply_by) == 1L && is.null(dim(multiply_by)) && is.finite(multiply_by)
  }else if(is.character(multiply_by) && length(multiply_by) == 1L && !is.na(multiply_by) &&
           nzchar(trimws(multiply_by))){
    if(.bt_formula_multiplier_is_expression(multiply_by)){
      .bt_formula_multiplier_expression_valid(multiply_by)
    }else TRUE
  }else FALSE
  if(!valid){
    stop(structure(
      list(
        message = paste0(
          "The 'multiply_by' attribute of the prior of the formula term '", model_term,
          "' must be one finite number, the name of a model parameter, or one ",
          "expression of model parameters, model data and finite numbers."
        ),
        call = NULL,
        term = model_term,
        expression = if(.bt_formula_multiplier_is_expression(multiply_by)) multiply_by
      ),
      class = c("BayesTools_formula_multiplier_invalid", "BayesTools_formula_multiplier",
                "error", "condition")
    ))
  }

  invisible(multiply_by)
}

# The pattern of a number token of a multiplier expression that JAGS reads (a
# decimal without sign, suffix or hexadecimal digits).
.bt_formula_multiplier_jags_number_pattern <- "^([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][+-]?[0-9]+)?$"

# Whether the multiplier text 'multiply_by' parses as one expression whose
# constants are numbers JAGS reads as finite numbers (no strings, logical or
# missing values, integer or complex suffixes, or numbers that overflow).
.bt_formula_multiplier_expression_valid <- function(multiply_by){

  parsed <- tryCatch(parse(text = multiply_by, keep.source = TRUE), error = identity)
  if(inherits(parsed, "error") || length(parsed) != 1L){
    return(FALSE)
  }
  tokens <- utils::getParseData(parsed)
  tokens <- tokens[tokens$terminal, , drop = FALSE]
  if(any(tokens$token %in% c("STR_CONST", "NULL_CONST"))){
    return(FALSE)
  }
  numbers <- tokens$text[tokens$token == "NUM_CONST"]
  all(grepl(.bt_formula_multiplier_jags_number_pattern, numbers)) &&
    all(is.finite(.JAGS_read_number(numbers)))
}

# An internal scale of the prior-density algebra (the Beta share of an
# ordered level, named '.ordered_share' by .prior_ordered_share_terms()) is
# a 'multiply_by' name whose prior in the same list carries the marker
# 'ordered_allocation' that only that constructor sets. It is recognised by
# that marker alone: a text that is not a node reference is an expression,
# whatever the list or the draws hold under that name.
.bt_prior_internal_scale <- function(multiply_by, prior_list){

  is.character(multiply_by) && length(multiply_by) == 1L && !is.na(multiply_by) &&
    is.list(prior_list) && isTRUE(attr(prior_list[[multiply_by]], "ordered_allocation", exact = TRUE))
}

# The name that a 'multiply_by' multiplier reads from 'prior_list': a node
# reference, or an internal scale of the list (.bt_prior_internal_scale());
# NULL for a number (also written as text) and for an expression, which is
# never read as a name (the readers of the multiplier refuse it).
.bt_prior_multiplier_node <- function(multiply_by, prior_list){

  if(.bt_prior_internal_scale(multiply_by, prior_list)){
    return(multiply_by)
  }
  if(is.character(multiply_by) && length(multiply_by) == 1L && !is.na(multiply_by) &&
     grepl(.bt_formula_multiplier_node_pattern, multiply_by)){
    multiply_by
  }
}

# The refusal of an R consumer of a fixed-term multiplier that is an
# expression: 'parameter' is the formula parameter, 'owner' the term's prior
# node ('mu_x', 'mu_x__xXx__f') or its term ('x', 'x:f'), 'multiply_by' the
# expression, and 'consumer' names what is unavailable. A caller that knows
# only the prior node passes 'parameter = NA', and the message names the prior.
.bt_formula_multiplier_expression_stop <- function(parameter, owner, multiply_by,
                                                   consumer = "This result"){

  term <- owner
  known_parameter <- is.character(parameter) && length(parameter) == 1L && !is.na(parameter)
  if(known_parameter && startsWith(owner, paste0(parameter, "_"))){
    term <- format_parameter_names(owner, formula_parameters = parameter, formula_prefix = FALSE)
  }
  where <- if(known_parameter){
    paste0("the term '", term, "' of formula '", parameter, "'")
  }else{
    paste0("the formula prior '", owner, "'")
  }
  stop(structure(
    list(
      message = paste0(
        consumer, " is unavailable for ", where,
        ": its 'multiply_by' multiplier '", multiply_by, "' is an expression, which only ",
        "the JAGS model evaluates. Name a model parameter or a monitored node in ",
        "'multiply_by' instead (such as a node defined as 'm <- ", multiply_by, "')."
      ),
      call = NULL,
      parameter = parameter,
      term = term,
      expression = multiply_by
    ),
    class = c("BayesTools_formula_multiplier_expression", "BayesTools_formula_multiplier",
              "error", "condition")
  ))
}

# Refuses the first fixed-effect term of a formula prior list ('prior_list',
# by node '<parameter>_<term>') whose multiplier is an expression; the
# intercept and priors of other parameters are skipped.
.bt_formula_multiplier_expressions_refuse <- function(prior_list, parameter,
                                                      consumer = "This result"){

  if(!is.list(prior_list) || is.null(names(prior_list))){
    return(invisible(TRUE))
  }
  for(owner in names(prior_list)){
    if(identical(owner, paste0(parameter, "_intercept")) || !startsWith(owner, paste0(parameter, "_"))){
      next
    }
    multiply_by <- attr(prior_list[[owner]], "multiply_by", exact = TRUE)
    if(.bt_formula_multiplier_is_expression(multiply_by)){
      .bt_formula_multiplier_expression_stop(parameter, owner, multiply_by, consumer)
    }
  }

  invisible(TRUE)
}

# The places nested in the prior of a formula term that carry a 'multiply_by'
# attribute, each as list(placement = <text>, multiply_by = <value>): the
# components of a mixture prior, the spike, the slab and the inclusion prior
# of a spike-and-slab prior, and the total and the allocation priors of an
# ordered prior, recursively ("the slab of component 2 of the mixture prior").
.bt_formula_nested_multiplier_placements <- function(prior){

  if(!is.prior(prior)){
    return(list())
  }
  parts <- if(is.prior.ordered(prior)){
    allocations <- .bt_prior_ordered_allocation_priors(prior$allocation)
    c(list(`the total of the ordered prior` = prior$total),
      stats::setNames(allocations, rep("the allocation prior of the ordered prior", length(allocations))))
  }else if(is.prior.spike_and_slab(prior)){
    components <- attr(prior, "components", exact = TRUE)
    c(stats::setNames(unclass(prior), ifelse(components == "null", "the spike of the spike-and-slab prior",
                                             "the slab of the spike-and-slab prior")),
      list(`the inclusion prior of the spike-and-slab prior` = .get_spike_and_slab_inclusion(prior)))
  }else if(is.prior.mixture(prior)){
    stats::setNames(unclass(prior), paste0("component ", seq_along(prior), " of the mixture prior"))
  }
  placements <- list()
  for(k in seq_along(parts)){
    part <- parts[[k]]
    if(!is.prior(part)){
      next
    }
    multiply_by <- attr(part, "multiply_by", exact = TRUE)
    if(!is.null(multiply_by)){
      placements[[length(placements) + 1L]] <- list(placement = names(parts)[[k]], multiply_by = multiply_by)
    }
    for(nested in .bt_formula_nested_multiplier_placements(part)){
      nested$placement <- paste(nested$placement, "of", names(parts)[[k]])
      placements[[length(placements) + 1L]] <- nested
    }
  }

  placements
}

# The refusal of a 'multiply_by' attribute on a prior nested in the prior of
# the formula term 'model_term' ('nested', of
# .bt_formula_nested_multiplier_placements()): numbers, names and expressions
# alike, since the model applies only the multiplier of the whole term.
.bt_formula_multiplier_placement_stop <- function(model_term, nested){

  value <- if(is.numeric(nested$multiply_by)) .JAGS_prior_number(nested$multiply_by[[1L]]) else
    paste0("'", nested$multiply_by[[1L]], "'")
  stop(structure(
    list(
      message = paste0(
        "The 'multiply_by' attribute ", value, " on ", nested$placement, " of the formula term '",
        model_term, "' is not supported: a multiplier applies only to the prior of a whole term. ",
        "Set 'multiply_by' on the prior of '", model_term, "' itself."
      ),
      call = NULL,
      term = model_term,
      placement = nested$placement,
      multiply_by = nested$multiply_by
    ),
    class = c("BayesTools_formula_multiplier_placement", "BayesTools_formula_multiplier",
              "error", "condition")
  ))
}

.bt_validate_formula_term_priors <- function(prior_list, model_terms, model_terms_type){

  # The linear predictor enters the intercept unscaled; a 'multiply_by'
  # multiplier applies only to the coefficients of formula terms, as an
  # attribute of the prior of a whole term: a prior nested in it (a component
  # of a mixture, the spike, slab or inclusion prior of a spike-and-slab
  # prior, the total or an allocation prior of an ordered prior) does not
  # carry its own, which the model would not apply.
  if(!is.null(attr(prior_list[["intercept"]], "multiply_by", exact = TRUE)) ||
     length(.bt_formula_nested_multiplier_placements(prior_list[["intercept"]])) > 0L){
    stop(
      "The intercept prior 'prior_list[[\"intercept\"]]' has a 'multiply_by' ",
      "attribute, but intercept priors cannot be scaled. Remove 'multiply_by' ",
      "from the intercept prior; it is supported only for the priors of ",
      "formula terms.",
      call. = FALSE
    )
  }
  for(model_term in model_terms){
    placements <- .bt_formula_nested_multiplier_placements(prior_list[[model_term]])
    if(length(placements) > 0L){
      .bt_formula_multiplier_placement_stop(model_term, placements[[1L]])
    }
    .bt_formula_multiplier_check(attr(prior_list[[model_term]], "multiply_by", exact = TRUE), model_term)
  }

  for(model_term in model_terms){
    this_prior <- prior_list[[model_term]]
    term_type <- model_terms_type[[model_term]]
    if(is.prior.R2(this_prior)){
      next
    }
    factor_prior <- .bt_prior_is_factor_family(this_prior)

    if(factor_prior){
      .validate_centered_factor_prior(
        this_prior,
        paste0("prior_list[[\"", model_term, "\"]]")
      )
    }
    # a point prior at zero fixes the coefficients of a factor term in any
    # coding (.bt_formula_zero_factor_priors()); another point is a value in
    # a coding, which only a prior_factor() point declares
    if(identical(term_type, "factor") && !factor_prior &&
       !.bt_formula_is_plain_zero_prior(this_prior)){
      stop(
        "Unsupported prior distribution defined for '", model_term,
        "' factor variable. See '?prior_factor' for details.",
        if(is.prior.point(this_prior)) paste0(
          " A point prior on a factor term is accepted at zero (or as prior_none()), ",
          "which fixes every coefficient of the term at zero in any coding, or as a ",
          "prior_factor() point prior, whose value is defined in its contrast."
        ),
        call. = FALSE
      )
    }
    if(identical(term_type, "continuous") &&
       (factor_prior || is.prior.discrete(this_prior) ||
        is.prior.PET(this_prior) || is.prior.PEESE(this_prior) ||
        is.prior.weightfunction(this_prior))){
      stop(
        "Unsupported prior distribution defined for '", model_term,
        "' continuous variable. See '?prior' for details.",
        call. = FALSE
      )
    }
  }

  invisible(TRUE)
}
# In R coding a formula term codes a factor by level indicators instead of its
# contrast when the term without that factor is not in the formula (the value
# 2 in the terms "factors" attribute that stats::model.matrix() follows),
# e.g., `g` in the `g:x` term of `~ g + g:x`, and for the first coded factor
# of a formula without an intercept (`g` in `~ 0 + g`). The term then has one
# coefficient per level of that factor. Mean-difference and orthonormal
# priors are defined on contrast coefficients, so on such a term they would be
# applied to the level coefficients as independent priors; they are rejected
# instead. A point mass at zero (such as the null-hypothesis spike of a
# model-averaged term) fixes every coefficient at zero in any basis and is
# accepted. Ordered priors keep their outcome of BayesTools 0.5.0 in declared
# coding as well ('ordered_only'): they are rejected on a term with an omitted
# lower-order term ('codes' are then R's codes of the formula with an
# intercept).
.bt_validate_indicator_coded_factor_priors <- function(prior_list, model_terms,
                                                       model_terms_type,
                                                       predictors_type,
                                                       term_factors,
                                                       structural_factors = term_factors,
                                                       coding = "R",
                                                       ordered_only = FALSE){

  factor_predictors <- names(predictors_type)[predictors_type == "factor"]
  for(model_term in model_terms[model_terms_type[model_terms] == "factor"]){
    this_prior <- prior_list[[model_term]]
    if(isTRUE(ordered_only) && !is.prior.ordered(this_prior)){
      next
    }
    contrast <- if(is.prior.meandif(this_prior)){
      "meandif"
    }else if(is.prior.orthonormal(this_prior)){
      "orthonormal"
    }else if(is.prior.ordered(this_prior)){
      this_prior$contrast
    }
    zero_prior <- .bt_formula_prior_is_zero(this_prior)
    if(is.null(contrast) || (zero_prior && !is.prior.ordered(this_prior))){
      next
    }

    components <- rownames(term_factors)[term_factors[, model_term] > 0]
    indicator_factors <- components[
      components %in% factor_predictors &
        term_factors[components, model_term] == 2
    ]
    if(length(indicator_factors) == 0L){
      next
    }
    # A regularized interaction may couple a centered factor's directions
    # independently in each level of a factor that contributes indicators.
    # A purely indicator-coded term has no centered direction to shrink.
    parts <- .bt_regularized_factor_parts(this_prior)
    if((.bt_regularized_interaction(this_prior) ||
        any(components %in% setdiff(factor_predictors, indicator_factors))) &&
       all(vapply(parts, function(p){
         is.prior.regularized_term(p) || !is.null(attr(p, "regularized_factor_binding", exact = TRUE)) ||
           .posterior_atoms_is_zero_point(p)
       }, logical(1)))){
      next
    }

    # a factor coded by indicators only because the formula has no intercept
    no_intercept <- indicator_factors[
      structural_factors[indicator_factors, model_term] != 2
    ]
    if(length(no_intercept) > 0L){
      message <- paste0(
        "The '", contrast, "' prior of the factor term '", model_term,
        "' is unavailable: the formula has no intercept, so R's coding codes ",
        paste0("'", no_intercept, "'", collapse = " and "),
        if(!identical(model_term, paste0(no_intercept, collapse = ":"))) paste0(" in '", model_term, "'"),
        " by level indicators and gives one coefficient ",
        "per level instead of '", contrast, "' contrast coefficients. Add an ",
        "intercept to the formula or use declared coding (the default without ",
        "attr(formula, \"coding\") <- \"R\") to keep the '", contrast,
        "' contrast, or use prior_factor(contrast = \"independent\") for one ",
        "independent coefficient per level."
      )
    }else{
      missing_terms <- vapply(indicator_factors, function(indicator_factor){
        paste0(setdiff(components, indicator_factor), collapse = ":")
      }, character(1))
      message <- paste0(
        "The '", contrast, "' prior of the factor term '", model_term,
        "' is unavailable: the formula has no term ",
        paste0("'", missing_terms, "'", collapse = " or "),
        ", so '", model_term, "' codes ",
        paste0("'", indicator_factors, "'", collapse = " and "),
        " by level indicators and has one coefficient per level instead of '",
        contrast, "' contrast coefficients. Add ",
        paste0("'", missing_terms, "'", collapse = " and "),
        " to the formula to keep the '", contrast, "' contrast, or use ",
        "prior_factor(contrast = \"independent\") for one independent ",
        "coefficient per level.",
        if(identical(coding, "R") && !is.prior.ordered(this_prior)) paste0(
          " Declared coding, the default without attr(formula, \"coding\") <- ",
          "\"R\", also keeps the '", contrast, "' contrast."
        )
      )
    }
    if(is.prior.ordered(this_prior)){
      .bt_ordered_stop(message, "BayesTools_ordered_unavailable")
    }
    # BayesTools 0.5.0 raised this refusal as a simpleError; the class stays
    .bt_formula_transform_stop(
      message, reason = "indicator_coded_factor_prior",
      terms = model_term, predictors = indicator_factors, .class = "simpleError"
    )
  }

  invisible(TRUE)
}
# The coordinates of a mean-difference or orthonormal coded factor are one of
# many equivalent bases of the centred level space, so a prior over them
# defines a level-effect prior that does not depend on the basis only if it is
# invariant under the changes of that basis. Spherical (orthonormal or
# mean-difference) priors are. With two or more coordinates (a factor of three
# or more levels) the changes of basis are all rotations, and among priors with
# independent coordinates only the zero-mean normal is invariant under them
# (Maxwell's characterisation), with the zero spike as its degenerate case.
# With one coordinate (`one_coordinate`, every coded factor of the term has two
# levels) the basis can only change sign, so a prior symmetric about zero
# suffices. Every other treatment or independent prior, and every ordered prior
# (its increments are tied to the declared order of the coordinates), would be
# a different model for each basis.
.bt_formula_prior_rotation_invariant <- function(prior, one_coordinate = FALSE){

  if(is.prior.mixture(prior)){
    return(all(vapply(seq_along(prior), function(i){
      .bt_formula_prior_rotation_invariant(prior[[i]], one_coordinate)
    }, logical(1))))
  }
  if(is.prior.none(prior)){
    return(TRUE)
  }
  # The regularization binder conditions every centered factor unit on a
  # single scalar variance, including a centered factor crossed with an
  # independently coded partner.
  if(is.prior.regularized_term(prior)) return(TRUE)
  if(is.prior.ordered(prior)){
    return(FALSE)
  }
  # the exact law of an R-squared budget is defined in the design metric, so
  # it does not depend on the contrast; the coordinatewise kernels do
  if(is.prior.R2(prior)){
    return(identical(prior$law, "exact") || isTRUE(one_coordinate))
  }
  if(is.prior.orthonormal(prior) || is.prior.meandif(prior) ||
     .posterior_atoms_is_zero_point(prior)){
    return(TRUE)
  }

  parameters <- prior[["parameters"]]
  truncation <- prior[["truncation"]]
  is_zero <- function(x){
    is.numeric(x) && length(x) == 1L && isTRUE(x == 0)
  }
  if(!one_coordinate){
    return(identical(prior[["distribution"]], "normal") && is_zero(parameters[["mean"]]) &&
             isTRUE(truncation[["lower"]] == -Inf) && isTRUE(truncation[["upper"]] == Inf))
  }

  # one coordinate: symmetric truncation and a family centred at zero
  lower <- truncation[["lower"]]
  upper <- truncation[["upper"]]
  if(!is.numeric(lower) || !is.numeric(upper) || length(lower) != 1L ||
     length(upper) != 1L || !isTRUE(lower == -upper)){
    return(FALSE)
  }
  distribution <- prior[["distribution"]]
  if(!is.character(distribution) || length(distribution) != 1L){
    return(FALSE)
  }
  switch(
    distribution,
    "normal"    = is_zero(parameters[["mean"]]),
    "t"         = ,
    "cauchy"    = ,
    "moment"    = ,
    "invmoment" = is_zero(parameters[["location"]]),
    "uniform"   = is.numeric(parameters[["a"]]) && is.numeric(parameters[["b"]]) &&
      length(parameters[["a"]]) == 1L && length(parameters[["b"]]) == 1L &&
      isTRUE(parameters[["a"]] == -parameters[["b"]]),
    FALSE
  )
}
# The check of one factor term, between its per-term contrasts and its design:
# a term of two or more factors in which a factor is coded by a mean-difference
# or orthonormal contrast needs a prior that is invariant under a change of that
# basis (see .bt_formula_prior_rotation_invariant()), otherwise the term is
# refused before any design or JAGS data exist. `level_names` is the term's
# level metadata (a list of the levels of each factor), from which the number of
# levels of the coded factors follows; without it the rule for three or more
# levels applies. An ordered prior is also an ordered refusal.
.bt_validate_basis_invariant_factor_prior <- function(prior, model_term,
                                                      factor_contrasts,
                                                      level_names = NULL){

  coded <- factor_contrasts[factor_contrasts %in% c("contr.orthonormal", "contr.meandif")]
  if(length(factor_contrasts) < 2L || length(coded) == 0L){
    return(invisible(TRUE))
  }
  coded_factors <- names(coded)
  coded_levels  <- vapply(coded_factors, function(factor){
    length(level_names[[factor]])
  }, integer(1))
  one_coordinate <- all(coded_levels == 2L)
  if(.bt_formula_prior_rotation_invariant(prior, one_coordinate)){
    return(invisible(TRUE))
  }

  term <- gsub("__xXx__", ":", model_term, fixed = TRUE)
  ordered <- is.prior.ordered(prior)
  quoted_factors <- paste0("'", coded_factors, "'", collapse = " and ")
  alternative <- paste0(
    "mean-difference or orthonormal prior (prior_factor(\"mnormal\", \"mt\" or ",
    "\"mcauchy\", contrast = \"meandif\" or \"orthonormal\")), for '", term, "'."
  )
  message <- if(one_coordinate && !ordered){
    paste0(
      "The prior of the interaction term '", term, "' is unavailable: it is not symmetric ",
      "about zero, so it would not treat the two levels of ", quoted_factors,
      " exchangeably. Use a prior that is symmetric about zero (a zero-centred normal, ",
      "t, or Cauchy prior without asymmetric truncation, or a zero spike prior), or a ",
      alternative
    )
  }else{
    paste0(
      "The prior of the interaction term '", term, "' is unavailable: it depends on the basis of ",
      paste0(
        "the ", ifelse(coded == "contr.meandif", "mean-difference", "orthonormal"),
        " contrast of '", coded_factors, "'", collapse = " and "
      ),
      ", so it would not treat the levels of ", quoted_factors,
      " exchangeably. Use a zero-mean normal prior or a zero spike prior, or a ",
      alternative
    )
  }
  .bt_formula_transform_stop(
    message,
    reason = "basis_dependent_factor_prior", terms = term, predictors = coded_factors,
    .class = if(ordered) "BayesTools_ordered_unavailable"
  )
}
.bt_validate_formula_reconstruction_prior <- function(prior_object,
                                                       prior_name){

  if(!is.null(attr(prior_object, "basis_dim", exact = TRUE)) ||
     is.prior.point(prior_object) ||
     is.prior.factor(prior_object) ||
     is.prior.simple(prior_object) ||
     is.prior.improper(prior_object)){
    return(invisible(TRUE))
  }

  stop(
    "Unsupported formula reconstruction prior for '", prior_name,
    "'. Formula metadata must contain a canonical simple or factor prior.",
    call. = FALSE
  )
}
.bt_validate_formula_log_intercept_prior <- function(prior_list,
                                                      parameter = NULL){

  intercept_name <- if(is.null(parameter)){
    "intercept"
  }else{
    paste0(parameter, "_intercept")
  }
  if(!intercept_name %in% names(prior_list)){
    stop(
      "A formula using log(intercept) must define a prior for '",
      intercept_name, "'.",
      call. = FALSE
    )
  }

  .validate_strictly_positive_prior(
    prior_list[[intercept_name]],
    if(is.null(parameter)){
      "prior_list[[\"intercept\"]]"
    }else{
      paste0("formula_prior_list[[\"", intercept_name, "\"]]")
    }
  )
}
#' @title Add an Intercept to a Formula
#'
#' @description Converts a no-intercept formula to the corresponding formula
#' with an intercept while preserving the formula environment. Additive,
#' parenthesized, and unary-plus no-intercept encodings such as \code{- 1},
#' \code{+ 0}, and \code{0 +} are removed without editing transformed calls
#' such as \code{I(x - 1)} or \code{offset(x - 1)}.
#'
#' @param formula a formula object.
#'
#' @return A formula object with an intercept.
#'
#' @export
formula_add_intercept <- function(formula){

  if(!inherits(formula, "formula")){
    stop("'formula' must be a formula.", call. = FALSE)
  }

  if(attr(stats::terms(formula), "intercept") == 1L){
    return(formula)
  }

  formula_env   <- environment(formula)
  formula_attrs <- attributes(formula)
  rhs_index     <- if(length(formula) == 3L) 3L else 2L
  rhs           <- .formula_strip_no_intercept(formula[[rhs_index]])

  if(is.null(rhs)){
    rhs <- 1
  }

  out <- formula
  out[[rhs_index]] <- rhs
  environment(out) <- formula_env

  for(attribute in setdiff(names(formula_attrs), c("class", ".Environment", "names"))){
    attr(out, attribute) <- formula_attrs[[attribute]]
  }

  # A removal such as `0 + g * x - x` keeps its inner `0`, so the intercept is
  # appended: terms() applies the later `+ 1` to the whole expression.
  if(attr(stats::terms(out), "intercept") == 0L){
    out[[rhs_index]] <- call("+", out[[rhs_index]], 1)
    environment(out) <- formula_env
  }

  return(out)
}
.formula_strip_no_intercept <- function(expr){

  if(is.call(expr) && length(expr) == 2L &&
     (identical(expr[[1L]], as.name("(")) ||
      identical(expr[[1L]], as.name("+")))){
    return(.formula_strip_no_intercept(expr[[2L]]))
  }

  if(.formula_is_no_intercept_additive_term(expr)){
    return(NULL)
  }

  if(is.call(expr) && identical(expr[[1L]], as.name("+")) && length(expr) == 3L){
    lhs <- .formula_strip_no_intercept(expr[[2L]])
    rhs <- .formula_strip_no_intercept(expr[[3L]])

    if(is.null(lhs)){
      return(rhs)
    }
    if(is.null(rhs)){
      return(lhs)
    }
    return(call("+", lhs, rhs))
  }

  if(is.call(expr) && identical(expr[[1L]], as.name("-")) && length(expr) == 3L &&
     .formula_is_numeric_constant(expr[[3L]], 1)){
    return(.formula_strip_no_intercept(expr[[2L]]))
  }

  return(expr)
}

.formula_is_no_intercept_additive_term <- function(expr){

  .formula_is_numeric_constant(expr, 0) || .formula_is_negative_one(expr)
}

.formula_is_negative_one <- function(expr){

  (is.numeric(expr) && length(expr) == 1L && identical(as.numeric(expr), -1)) ||
    (is.call(expr) && identical(expr[[1L]], as.name("-")) && length(expr) == 2L &&
       .formula_is_numeric_constant(expr[[2L]], 1))
}

.formula_is_numeric_constant <- function(expr, value){

  if(is.call(expr) && length(expr) == 2L &&
     (identical(expr[[1L]], as.name("(")) ||
      identical(expr[[1L]], as.name("+")))){
    return(.formula_is_numeric_constant(expr[[2L]], value))
  }

  is.numeric(expr) && length(expr) == 1L && identical(as.numeric(expr), as.numeric(value))
}
