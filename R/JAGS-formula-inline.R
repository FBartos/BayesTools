# Inline predictors are data transformations, never JAGS expressions. Lower a
# supported call to one syntactic variable before applying the existing term
# and contrast rules. In particular poly() is one matrix column of the model
# frame, so all its design columns have the same term and inclusion owner.
.bt_inline_stop <- function(label, detail){

  .bt_formula_transform_stop(
    paste0("Cannot construct formula predictor '", label, "'. ", detail),
    reason = "inline_predictor", term = label)
}

# A self-delimiting, reversible JAGS name. Unlike make.names(), this keeps
# different calls distinct even inside interactions and indexed coordinates.
.bt_inline_key <- function(label){

  paste0("BTxFORMx", paste(as.character(charToRaw(enc2utf8(label))), collapse = ""), "Z")
}

.bt_inline_display <- function(x){

  if(!length(x) || !any(grepl("BTxFORMx", x, fixed = TRUE))) return(x)
  hits <- gregexpr("BTxFORMx([0-9a-f]{2})+Z", x, perl = TRUE)
  regmatches(x, hits) <- lapply(regmatches(x, hits), function(tokens){
    vapply(tokens, function(token){
      start <- seq.int(9L, nchar(token) - 2L, by = 2L)
      bytes <- strtoi(substring(token, start, start + 1L), base = 16L)
      if(any(bytes == 0L)) return(token)
      label <- rawToChar(as.raw(bytes))
      if(!validUTF8(label)) return(token)
      Encoding(label) <- "UTF-8"
      if(grepl("^(I|log|poly|stats::poly)\\(", label)) label else token
    }, character(1), USE.NAMES = FALSE)
  })
  x
}

# Parse literal arguments. No lookup of functions or values in the source
# environment, even if a formula masks log(), I() or poly().
.bt_inline_spec <- function(expr){

  if(!is.call(expr)) return(NULL)
  op <- if(is.symbol(expr[[1L]])) as.character(expr[[1L]]) else if(identical(expr[[1L]], quote(stats::poly))) "poly" else ""
  if(!op %in% c("log", "I", "poly")) return(NULL)
  label <- attr(stats::terms(.bt_rhs_formula(expr, baseenv())), "term.labels")[[1L]]
  args <- as.list(expr)[-1L]
  if(!length(args) || any(vapply(args, identical, logical(1), quote(expr = )))){
    .bt_inline_stop(label, "Supply a numeric data column and complete arguments.")
  }
  source <- args[[1L]]
  degree <- 1L
  raw <- FALSE
  if(op == "poly"){
    supplied <- names(args)
    if(is.null(supplied)) supplied <- rep("", length(args))
    if(!supplied[1L] %in% c("", "x")) .bt_inline_stop(label, "Supply the numeric data column first.")
    if(length(args) > 1L && supplied[2L] == "") supplied[2L] <- "degree"
    if(any(!supplied[-1L] %in% c("degree", "raw")) || anyDuplicated(supplied[-1L])){
      .bt_inline_stop(label, "Use poly(x, degree, raw = FALSE) or poly(x, degree, raw = TRUE).")
    }
    names(args) <- supplied
    if("degree" %in% supplied) degree <- args[["degree"]]
    if("raw" %in% supplied) raw <- args[["raw"]]
    if(!is.numeric(degree) || length(degree) != 1L || !is.finite(degree) ||
       degree < 1 || degree > .Machine$integer.max || degree != floor(degree) ||
       !(isTRUE(raw) || isFALSE(raw))){
      .bt_inline_stop(label, "Use a positive whole number for 'degree' and TRUE or FALSE for 'raw'.")
    }
    degree <- as.integer(degree)
  }else{
    if(length(args) != 1L || (!is.null(names(args)) && !names(args)[1L] %in% c("", "x"))){
      .bt_inline_stop(label, "Use log(x) or I(x^2) with one numeric data column.")
    }
    if(op == "I"){
      if(!is.call(source) || !identical(source[[1L]], as.name("^")) || length(source) != 3L ||
         !is.numeric(source[[3L]]) || !isTRUE(source[[3L]] == 2)){
        .bt_inline_stop(label, "Use I(x^2) with one numeric data column.")
      }
      source <- source[[2L]]
    }
  }
  if(!is.symbol(source) || !nzchar(as.character(source)) || identical(source, as.name("."))){
    .bt_inline_stop(label, "Supply a numeric data column by name.")
  }
  list(label = label, op = op, source = as.character(source), degree = degree, raw = raw)
}

# Rewrite only predictor positions. Grouping expressions, structure-specific
# arguments and expression() terms retain their own grammars.
.bt_inline_formula <- function(formula){

  specs <- list()
  rewrite <- function(expr, random = FALSE){
    if(!is.call(expr)) return(expr)
    spec <- .bt_inline_spec(expr)
    if(!is.null(spec)){
      if(random && spec$op == "poly") .bt_inline_stop(spec$label, "Polynomial random slopes are unavailable.")
      key <- .bt_inline_key(spec$label)
      specs[[key]] <<- spec
      return(as.name(key))
    }
    op <- if(is.symbol(expr[[1L]])) as.character(expr[[1L]]) else ""
    if(op %in% c("+", "-", "*", ":", "/", "^", "(")){
      for(i in seq_along(expr)[-1L]) expr[[i]] <- rewrite(expr[[i]], random)
    }else if(op %in% c("|", "||") && length(expr) > 1L){
      expr[[2L]] <- rewrite(expr[[2L]], TRUE)
    }else if(op %in% c("random", "re", "us", "un", "diag", "id")){
      term <- .bt_random_effect_unnamed_term_positions(as.list(expr))
      if(length(term) == 1L) expr[[term]] <- rewrite(expr[[term]], TRUE)
    }
    expr
  }
  index <- .bt_formula_rhs_index(formula)
  if(!any(all.names(formula[[index]]) %in% c("I", "log", "poly"))){
    return(list(formula = formula, specs = specs))
  }
  formula[[index]] <- rewrite(formula[[index]])
  list(formula = formula, specs = specs)
}

# Term labels in declared priors and scaling options can be written with
# different whitespace from the parsed formula.
.bt_inline_names <- function(x){

  if(!length(x) || !any(grepl("(", x, fixed = TRUE))) return(x)
  for(i in which(grepl("(log|I|poly)\\s*\\(", x))){
    expr <- tryCatch(str2lang(x[i]), error = function(e) NULL)
    if(!is.call(expr)) next
    term <- .bt_inline_formula(.bt_rhs_formula(expr, baseenv()))
    if(length(term$specs)) x[i] <- .bt_deparse_expr(.bt_formula_rhs(term$formula))
  }
  x
}

# The dimension of a polynomial also matters when it is a candidate term
# absent from a kernel budget. Reuse its usual design builder only there.
.bt_inline_candidate_data <- function(data, variables){

  for(variable in setdiff(variables, names(data))){
    label <- .bt_inline_display(variable)
    if(!grepl("^(I|log|poly|stats::poly)\\(", label)) next
    spec <- .bt_inline_spec(str2lang(label))
    if(!is.null(spec) && spec$source %in% names(data)){
      specs <- .bt_inline_bind(stats::setNames(list(spec), variable), data, NULL)
      data <- .bt_inline_data(data, specs, variable)
    }
  }
  data
}

.bt_inline_prior_names <- function(priors){

  names(priors) <- .bt_inline_names(names(priors))
  for(i in which(vapply(priors, is.R2_budget, logical(1)))){
    budget <- priors[[i]]
    if(!is.null(budget$terms)) budget$terms <- .bt_inline_names(budget$terms)
    if(!is.null(names(budget$alpha))) names(budget$alpha) <- .bt_inline_names(names(budget$alpha))
    if(!is.null(names(budget$allocation$alpha))){
      names(budget$allocation$alpha) <- .bt_inline_names(names(budget$allocation$alpha))
    }
    if(is.list(budget$inclusion_spec) && !is.prior(budget$inclusion_spec)){
      names(budget$inclusion_spec) <- .bt_inline_names(names(budget$inclusion_spec))
    }
    if(!is.null(budget$inclusion$laws)){
      names(budget$inclusion$laws) <- .bt_inline_names(names(budget$inclusion$laws))
    }
    if(!is.null(budget$random$fixed_share$terms)){
      names(budget$random$fixed_share$terms) <- .bt_inline_names(names(budget$random$fixed_share$terms))
    }
    priors[[i]] <- budget
  }
  priors
}

.bt_inline_column <- function(data, spec){

  x <- data[[spec$source]]
  if(!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x))){
    .bt_inline_stop(spec$label, paste0("Supply a finite numeric column '", spec$source, "' in 'data'."))
  }
  as.numeric(x)
}

.bt_inline_data <- function(data, specs, predictors){

  for(key in intersect(names(specs), predictors)){
    spec <- specs[[key]]
    x <- .bt_inline_column(data, spec)
    if(spec$op == "log" && any(x <= 0)){
      .bt_inline_stop(spec$label, "The logarithm requires positive values.")
    }
    value <- switch(spec$op, log = log(x), I = x^2,
      poly = stats::poly(x, degree = spec$degree, coefs = spec$coefs, raw = spec$raw, simple = TRUE))
    if(any(!is.finite(value))) .bt_inline_stop(spec$label, "The transformed values must be finite.")
    if(is.matrix(value) && ncol(value) == 1L) value <- as.numeric(value)
    data[[key]] <- value
  }
  data
}

.bt_inline_design_valid <- function(design){

  specs <- design$inline_predictors
  if(is.null(specs)){
    return(!any(grepl("^BTxFORMx([0-9a-f]{2})+Z$", design$predictors)))
  }
  if(!is.list(specs) || is.null(names(specs)) || anyDuplicated(names(specs))) return(FALSE)
  all(vapply(names(specs), function(key){
    spec <- specs[[key]]
    if(!is.list(spec) || !is.character(spec$label) || length(spec$label) != 1L ||
       !identical(key, .bt_inline_key(spec$label))) return(FALSE)
    expected <- tryCatch(.bt_inline_spec(str2lang(spec$label)), error = function(e) NULL)
    if(is.null(expected) || !identical(spec[names(expected)], expected)) return(FALSE)
    if(spec$op != "poly" || spec$raw) return(TRUE)
    if(!is.list(spec$coefs) ||
       !identical(spec$coefs, attr(design$model_frame[[key]], "coefs", exact = TRUE))) return(FALSE)
    alpha <- spec$coefs$alpha
    norm2 <- spec$coefs$norm2
    is.numeric(alpha) && length(alpha) == spec$degree && all(is.finite(alpha)) &&
      is.numeric(norm2) && length(norm2) == spec$degree + 2 && all(is.finite(norm2) & norm2 > 0)
  }, logical(1)))
}

# Collapse the standardization records of the basis columns back to the
# predictor that is selected by formula_scale and owns those columns.
.bt_inline_scale_terms <- function(terms, scale){

  basis <- attr(scale, "unscale_design", exact = TRUE)$basis_columns
  if(is.null(basis)) return(terms)
  for(key in names(basis)) terms[terms %in% basis[[key]]] <- key
  unique(terms)
}

.bt_inline_bind <- function(specs, data, rebuild){

  for(key in names(specs)){
    spec <- specs[[key]]
    if(key %in% names(data)){
      .bt_inline_stop(spec$label, paste0("Rename the column '", key, "' that conflicts with this transformation."))
    }
    if(!is.null(rebuild)){
      stored <- rebuild$inline_predictors[[key]]
      if(is.null(stored) || !identical(stored[names(spec)], spec)){
        .bt_stop_refit_required("The transformation '", spec$label, "' differs from the fitted formula.")
      }
      specs[[key]] <- stored
    }else if(spec$op == "poly" && !spec$raw){
      x <- .bt_inline_column(data, spec)
      basis <- tryCatch(stats::poly(x, degree = spec$degree),
        error = function(e) .bt_inline_stop(spec$label, conditionMessage(e)))
      specs[[key]]$coefs <- attr(basis, "coefs")
    }
  }
  specs
}

# The polynomial coefficient vector is one prior owner, without factor
# levels or contrasts. A budget records its dimension when its metric binds.
.bt_inline_basis_prior <- function(prior, size, term){

  if(is.prior.R2(prior)){
    class(prior)[class(prior) == "prior.simple"] <- "prior.vector"
  }else if(inherits(prior, "prior.vector_spike_and_slab")){
    for(i in seq_along(prior)) prior[[i]] <- .bt_inline_basis_prior(prior[[i]], size, term)
  }else if(.bt_formula_is_plain_zero_prior(prior) && !is.prior.vector(prior)){
    # A structural zero fixes the entire term, also in a budget submodel.
    prior$distribution <- "mpoint"
    prior$parameters[["K"]] <- size
    class(prior)[class(prior) == "prior.simple"] <- "prior.vector"
  }else if(is.prior.vector(prior) && !is.prior.factor(prior)){
    K <- prior$parameters[["K"]]
    if(length(K) != 1L || is.na(K) || K != size){
      .bt_inline_stop(.bt_inline_display(term), paste0("Supply a vector prior with K = ", size, "."))
    }
  }else{
    .bt_inline_stop(.bt_inline_display(term), paste0("Supply a vector prior with K = ", size, " or an R-squared budget."))
  }
  attr(prior, "basis_dim") <- size
  prior
}
