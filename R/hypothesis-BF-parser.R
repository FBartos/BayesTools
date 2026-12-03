#' @title Hypothesis parser helpers
#'
#' @description Utilities for parsing point-null hypothesis references and
#' level references in the same syntax accepted by \code{\link{hypothesis_BF}}.
#'
#' @param hypothesis character vector with hypothesis statements or a validated
#'   `BayesTools_hypothesis_ast`.
#' @param allow_compound whether compound left-hand side expressions such as
#' \code{"theta + 0 = 0"} should be returned with \code{direct = FALSE}
#' instead of rejected.
#' @param text character vector with possible \code{parameter[level]}
#' references. Formula interaction names such as \code{factor:moderator[level]}
#' may be supplied without backticks.
#'
#' @return \code{hypothesis_parse_point_reference()} returns a data frame with
#' columns \code{hypothesis}, \code{side}, \code{symbol}, \code{parameter},
#' \code{level}, \code{value}, \code{operator}, and \code{direct}.
#' \code{hypothesis_parse_level_reference()} returns a data frame with columns
#' \code{input}, \code{symbol}, \code{parameter}, \code{level}, and
#' \code{direct}. \code{hypothesis_normalize_level_references()} returns a
#' character vector.
#'
#' @export
hypothesis_parse_point_reference <- function(hypothesis,
                                             allow_compound = TRUE){

  check_bool(allow_compound, "allow_compound", allow_NA = FALSE)
  if(inherits(hypothesis, "BayesTools_hypothesis_ast")){
    ast <- hypothesis
    hypothesis_text <- hypothesis_render(ast)
  }else{
    check_char(hypothesis, "hypothesis", check_length = 0, allow_NA = FALSE)
    hypothesis_text <- hypothesis
    ast <- hypothesis_parse(hypothesis)
  }
  rows <- list()
  for(i in seq_along(ast$statements)){
    statement <- ast$statements[[i]]
    side_names <- if(isTRUE(statement$explicit)) c("left", "right") else "left"
    for(side_name in side_names){
      side <- statement[[side_name]]
      if(!side[["type"]] %in% c("point", "not_point")){
        next
      }
      row <- .bt_hypothesis_point_reference_row(
        hypothesis = hypothesis_text[[i]],
        side_name  = side_name,
        side       = side
      )
      if(!isTRUE(allow_compound) && !isTRUE(row[["direct"]])){
        stop(
          "Point hypothesis side '", side[["label"]],
          "' is not a direct parameter or level reference.",
          call. = FALSE
        )
      }
      rows[[length(rows) + 1L]] <- row
    }
  }

  if(length(rows) == 0L){
    return(.hypothesis_empty_point_reference_table())
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL

  return(out)
}


#' @rdname hypothesis_parse_point_reference
#' @export
hypothesis_parse_level_reference <- function(text){

  if(is.character(text) && length(text) == 0L){
    return(data.frame(input = character(), symbol = character(), parameter = character(),
      level = character(), direct = logical(), stringsAsFactors = FALSE))
  }
  check_char(text, "text", check_length = 0, allow_NA = FALSE)

  rows <- lapply(text, function(text_i){
    normalized <- .hypothesis_normalize_level_references(text_i)
    node <- tryCatch(
      .bt_hypothesis_ast_node(.hypothesis_parse_expression(normalized)),
      error = function(e) NULL
    )
    symbol <- if(is.null(node)){
      NULL
    }else if(identical(node$type, "symbol")){
      node$name
    }else if(identical(node$type, "level_reference")){
      paste0(node$parameter, "[", node$level, "]")
    }else{
      NULL
    }
    direct <- !is.null(node) && identical(node$type, "level_reference")

    data.frame(
      input     = text_i,
      symbol    = if(is.null(symbol)) NA_character_ else symbol,
      parameter = if(direct) node$parameter else NA_character_,
      level     = if(direct) node$level else NA_character_,
      direct    = direct,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL

  return(out)
}


#' @rdname hypothesis_parse_point_reference
#' @export
hypothesis_normalize_level_references <- function(text){

  check_char(text, "text", check_length = 0, allow_NA = FALSE)

  return(unname(vapply(
    text,
    .hypothesis_normalize_level_references,
    character(1)
  )))
}


.hypothesis_empty_point_reference_table <- function(){

  data.frame(
    hypothesis = character(),
    side       = character(),
    symbol     = character(),
    parameter  = character(),
    level      = character(),
    value      = numeric(),
    operator   = character(),
    direct     = logical(),
    stringsAsFactors = FALSE
  )
}


.hypothesis_parse_level_symbol <- function(symbol){

  empty <- list(
    parameter = NA_character_,
    level     = NA_character_,
    direct    = FALSE
  )
  if(is.null(symbol) || !nzchar(symbol)){
    return(empty)
  }

  # The level extends from the first `[` to the final `]`, so backticked
  # level names may themselves contain brackets (e.g. cut() levels "(0,1]").
  ref <- regexec("^([^\\[]+)\\[(.+)\\]$", symbol, perl = TRUE)
  match <- regmatches(symbol, ref)[[1L]]
  if(length(match) != 3L){
    return(empty)
  }
  # A `]` followed later by `[` closes one bracket group and opens another:
  # interaction names such as `mu_f[dif: a]__xXx__g[dif: u]` are single
  # symbols, not a level reference of `mu_f`.
  if(grepl("\\].*\\[", match[[3L]])){
    return(empty)
  }

  # white space before the bracket is not part of the root, backticked or not
  return(list(
    parameter = trimws(match[[2L]], which = "right"),
    level     = trimws(match[[3L]]),
    direct    = TRUE
  ))
}


.hypothesis_parse_statement_spec <- function(hypothesis, original = hypothesis,
                                            mask = original) {

  # Keep positions in the input for display. Quoted names, catalog aliases and
  # level labels can themselves contain whitespace, relations, or 'vs'.
  chars <- strsplit(mask, "", fixed = TRUE)[[1L]]
  chars[.hypothesis_quoted_characters(chars)] <- "x"
  mask <- paste0(chars, collapse = "")
  brackets <- gregexpr("\\[[^][]*\\]", mask, perl = TRUE)
  matches <- regmatches(mask, brackets)[[1L]]
  regmatches(mask, brackets) <- list(strrep("x", nchar(matches)))
  # The labels, 'vs', and complements are read from the text, so a comment
  # would change them; the grammar has none.
  if(grepl("#", mask, fixed = TRUE)){
    stop("Hypothesis statements cannot contain comments ('#').", call. = FALSE)
  }
  spaces <- gregexpr("[[:space:]]+", mask)
  regmatches(original, spaces) <- list(rep(" ", length(regmatches(mask, spaces)[[1L]])))
  mask <- gsub("[[:space:]]+", " ", mask)
  labels <- Map(.hypothesis_parameter_left_label,
                .hypothesis_split_vs(original, mask), .hypothesis_split_vs(mask, mask))
  hypothesis <- .hypothesis_normalize_level_references(hypothesis)
  .hypothesis_reject_assignment_arrow(hypothesis)
  parts <- .hypothesis_split_vs(hypothesis)
  if(any(parts == "unconstrained") &&
     (length(parts) != 2L || all(parts == "unconstrained"))){
    stop("'unconstrained' must be one side of an explicit 'vs' comparison with a point ('=') or a region.",
         call. = FALSE)
  }
  left  <- .parse_hypothesis_side(parts[[1L]], labels[[1L]]$label)
  right <- if(length(parts) == 2L) {
    .parse_hypothesis_side(parts[[2L]], labels[[2L]]$label)
  }else{
    .hypothesis_complement_side(left, labels[[1L]]$mask)
  }

  list(
    input    = hypothesis,
    left     = left,
    right    = right,
    explicit = length(parts) == 2L
  )
}


# The display label of a side keeps its notation, except that one relation
# with a constant on the left and a parameter expression on the right reads
# parameter-left ("0 > x" as "x < 0"), each operand as written. 'mask' is the
# label with quoted names and levels masked, so that it locates the relation.
.hypothesis_parameter_left_label <- function(label, mask) {

  out <- list(label = label, mask = mask)
  operators <- .hypothesis_top_operators(mask)
  if(identical(label, "unconstrained") || length(operators) != 1L){
    return(out)
  }
  relation <- operators[[1L]]
  flipped  <- switch(relation$operator, "<" = ">", "<=" = ">=", ">" = "<", ">=" = "<=",
                     "=" = "=", "==" = "==", "!=" = "!=", NULL)
  lhs <- substr(mask, 1L, relation$start - 1L)
  rhs <- substring(mask, relation$end + 1L)
  if(is.null(flipped) || .hypothesis_text_has_symbols(lhs) ||
     !.hypothesis_text_has_symbols(rhs)){
    return(out)
  }
  flip <- function(text){
    paste(trimws(substring(text, relation$end + 1L)), flipped,
          trimws(substr(text, 1L, relation$start - 1L)))
  }

  list(label = flip(label), mask = flip(mask))
}


.hypothesis_text_has_symbols <- function(text) {

  expression <- tryCatch(parse(text = text, keep.source = FALSE), error = function(e) NULL)
  length(expression) == 1L && length(all.vars(expression[[1L]])) > 0L
}


.hypothesis_reject_assignment_arrow <- function(text) {

  chars <- strsplit(text, "", fixed = TRUE)[[1L]]
  quoted <- .hypothesis_quoted_characters(chars)

  i <- 1L
  while(i <= length(chars)){
    ch <- chars[[i]]
    if(!quoted[[i]] && ch == "<" && i < length(chars) &&
             chars[[i + 1L]] == "-"){
      stop("Hypothesis uses '<-'. Use '=' or '==' for equality hypotheses.",
           call. = FALSE)
    }
    i <- i + 1L
  }

  invisible(TRUE)
}


.hypothesis_normalize_level_references <- function(text) {

  chars <- strsplit(text, "", fixed = TRUE)[[1L]]
  if(length(chars) == 0L) return(text)
  # Quoted level labels inside brackets belong to the reference being
  # normalized; only existing backtick roots are protected at this stage.
  quoted <- .hypothesis_quoted_characters(chars, quotes = "`")
  runs <- rle(quoted)
  ends <- cumsum(runs$lengths)
  starts <- c(1L, head(ends, -1L) + 1L)
  pieces <- vapply(seq_along(ends), function(i){
    piece <- paste0(chars[seq.int(starts[[i]], ends[[i]])], collapse = "")
    if(!runs$values[[i]]){
      piece <- gsub(
        "(?<![A-Za-z0-9._])([A-Za-z.][A-Za-z0-9._]*(?::[A-Za-z.][A-Za-z0-9._]*)*)\\s*\\[\\s*([^\\]\\[]+)\\s*\\]",
        "`\\1[\\2]`",
        piece,
        perl = TRUE
      )
      piece <- gsub(
        "`([^`\\[]+)\\[\\s*([^\\]\\[]*\\S)\\s*\\]`",
        "`\\1[\\2]`",
        piece,
        perl = TRUE
      )
    }
    piece
  }, character(1))

  paste0(pieces, collapse = "")
}

# Same quote/escape state as the AST alias scanner, including backslash parity.
.hypothesis_quoted_characters <- function(chars, quotes = c("`", "'", "\"")){

  quoted <- rep(FALSE, length(chars))
  quote <- ""
  escaped <- FALSE
  for(i in seq_along(chars)){
    current <- chars[[i]]
    if(nzchar(quote)){
      quoted[[i]] <- TRUE
      if(escaped){
        escaped <- FALSE
      }else if(identical(current, "\\")){
        escaped <- TRUE
      }else if(identical(current, quote)){
        quote <- ""
      }
    }else if(current %in% quotes){
      quote <- current
      quoted[[i]] <- TRUE
    }
  }
  quoted
}

.hypothesis_split_vs <- function(hypothesis, syntax = hypothesis) {

  found <- .hypothesis_vs_positions(syntax)

  if(length(found) == 0L){
    parts <- hypothesis
  }else if(length(found) == 1L){
    parts <- c(
      substr(hypothesis, 1L, found[[1L]] - 1L),
      substr(hypothesis, found[[1L]] + 2L, nchar(hypothesis))
    )
  }else{
    parts <- character()
  }
  parts <- trimws(parts)
  parts <- parts[nzchar(parts)]

  if(length(parts) == 0L || length(parts) > 2L ||
     (length(found) == 1L && length(parts) != 2L)){
    stop("Hypothesis must contain one statement or one explicit 'vs' comparison. ",
         "Quote a parameter named 'vs' in backticks.", call. = FALSE)
  }

  return(parts)
}

# The positions of the 'v' of each whitespace-delimited 'vs' of a statement
# that is outside quotes and parentheses.
.hypothesis_vs_positions <- function(syntax) {

  chars <- strsplit(syntax, "", fixed = TRUE)[[1L]]
  quoted <- .hypothesis_quoted_characters(chars)
  depth <- 0L
  found <- integer()

  i <- 1L
  while(i <= length(chars)){
    ch <- chars[[i]]
    if(quoted[[i]]){
      i <- i + 1L
      next
    }
    if(!quoted[[i]]){
      if(ch == "("){
        depth <- depth + 1L
      }else if(ch == ")"){
        depth <- max(0L, depth - 1L)
      }else if(depth == 0L && i > 1L && i < length(chars) &&
               tolower(ch) == "v" && tolower(chars[[i + 1L]]) == "s" &&
               grepl("\\s", chars[[i - 1L]]) &&
               i + 2L <= length(chars) && grepl("\\s", chars[[i + 2L]])){
        found <- c(found, i)
        i <- i + 2L
        next
      }
    }
    i <- i + 1L
  }

  found
}


.parse_hypothesis_side <- function(side, label) {

  side <- trimws(side)
  if(!nzchar(side)){
    stop("Empty hypothesis side.", call. = FALSE)
  }

  if(identical(side, "unconstrained")){
    return(list(type = "unconstrained", label = side))
  }
  operators <- .hypothesis_top_operators(side)
  if(length(operators) == 1L &&
     operators[[1L]]$operator %in% c("=", "==", "!=") &&
     !.hypothesis_has_boolean(side)){
    return(.hypothesis_parse_point_side(side, operators[[1L]], label))
  }

  expr <- .hypothesis_parse_region_expression(side, operators)
  if(.hypothesis_condition_has_equality(expr)){
    if(.hypothesis_region_has_negated_equality(expr)){
      stop(
        "Point equalities cannot be negated. Use an explicit point ",
        "hypothesis or its top-level '!=' complement.",
        call. = FALSE
      )
    }
    stop(
      "Equality constraints cannot be combined with '&' or '|', and point ",
      "equalities cannot be parenthesized inside a region expression.",
      call. = FALSE
    )
  }
  .hypothesis_validate_expression(expr, condition = TRUE)

  simple_expr <- .hypothesis_unwrap_parentheses(expr)
  simple_fun <- .hypothesis_call_name(simple_expr)
  if(!is.null(simple_fun) &&
     simple_fun %in% c("<", "<=", ">", ">=")){
    lhs_expr <- simple_expr[[2L]]
    rhs_expr <- simple_expr[[3L]]
    lhs_symbols <- .hypothesis_expression_symbols(lhs_expr)
    rhs_symbols <- .hypothesis_expression_symbols(rhs_expr)
    if(length(lhs_symbols) == 0L && length(rhs_symbols) > 0L){
      simple_fun <- switch(
        simple_fun,
        ">"  = "<",
        ">=" = "<=",
        "<"  = ">",
        "<=" = ">="
      )
      swap_expr <- lhs_expr
      lhs_expr  <- rhs_expr
      rhs_expr  <- swap_expr
      expr <- as.call(list(as.name(simple_fun), lhs_expr, rhs_expr))
      rhs_symbols <- character()
    }
    lhs <- .hypothesis_expression_text(lhs_expr)
    rhs <- .hypothesis_expression_text(rhs_expr)
    return(list(
      type      = "region",
      label     = label,
      condition = .hypothesis_expression_text(expr),
      condition_expression = expr,
      expr      = lhs,
      expression = lhs_expr,
      value     = if(length(rhs_symbols) == 0L){
        .hypothesis_parse_number(rhs_expr)
      }else{
        NULL
      },
      operator  = simple_fun,
      rhs       = rhs,
      rhs_expression = rhs_expr,
      simple    = TRUE
    ))
  }

  list(
    type      = "region",
    label     = label,
    condition = .hypothesis_expression_text(expr),
    condition_expression = expr,
    simple    = FALSE
  )
}


.bt_hypothesis_point_reference_row <- function(hypothesis, side_name, side){

  node <- side$expression
  direct <- node$type %in% c("symbol", "level_reference")
  symbol <- if(!direct){
    NA_character_
  }else if(identical(node$type, "level_reference")){
    paste0(node$parameter, "[", node$level, "]")
  }else{
    node$name
  }
  parameter <- if(!direct){
    NA_character_
  }else if(identical(node$type, "level_reference")){
    node$parameter
  }else{
    node$name
  }
  level <- if(identical(node$type, "level_reference")){
    node$level
  }else{
    NA_character_
  }

  data.frame(
    hypothesis = hypothesis,
    side = side_name,
    symbol = symbol,
    parameter = parameter,
    level = level,
    value = side$value,
    operator = if(identical(side$type, "point")) "=" else "!=",
    direct = direct,
    stringsAsFactors = FALSE
  )
}

.hypothesis_parse_point_side <- function(side, relation, label){

  lhs <- trimws(substr(side, 1L, relation[["start"]] - 1L))
  rhs <- trimws(substr(side, relation[["end"]] + 1L, nchar(side)))
  op <- relation[["operator"]]
  if(!nzchar(lhs) || !nzchar(rhs)){
    stop(
      "Point hypothesis relation must have both left and right sides.",
      call. = FALSE
    )
  }

  lhs_expression <- .hypothesis_parse_expression(lhs)
  .hypothesis_validate_expression(lhs_expression, condition = FALSE)
  rhs_expression <- .hypothesis_parse_expression(rhs)
  lhs_symbols <- .hypothesis_expression_symbols(lhs_expression)
  rhs_symbols <- .hypothesis_expression_symbols(rhs_expression)
  if(length(rhs_symbols) == 0L){
    expression <- lhs_expression
    value <- .hypothesis_parse_point_value(rhs)
  }else if(length(lhs_symbols) == 0L){
    .hypothesis_validate_expression(rhs_expression, condition = FALSE)
    expression <- rhs_expression
    value <- .hypothesis_parse_point_value(lhs)
  }else{
    .hypothesis_validate_expression(rhs_expression, condition = FALSE)
    expression <- as.call(list(
      as.name("-"), lhs_expression, rhs_expression
    ))
    value <- 0
  }
  list(
    type  = if(op == "!=") "not_point" else "point",
    label = label,
    expr  = .hypothesis_expression_text(expression),
    expression = expression,
    value = value
  )
}

.hypothesis_unwrap_parentheses <- function(expr){

  while(identical(.hypothesis_call_name(expr), "(")){
    expr <- expr[[2L]]
  }
  expr
}

.hypothesis_call_name <- function(expr){

  if(!is.call(expr) || !is.name(expr[[1L]])){
    return(NULL)
  }
  as.character(expr[[1L]])
}

.hypothesis_expression_text <- function(expr){

  if(is.name(expr)){
    return(.hypothesis_symbol_text(expr))
  }
  # Numeric literals are rendered with their shortest round-trip label so
  # labels read as written (0.2, not 0.20000000000000001) while re-parsing
  # the text still reproduces the exact parsed values.
  placeholders <- .hypothesis_literal_placeholders(expr)
  text <- paste(deparse(placeholders$expression, width.cutoff = 500L, backtick = TRUE,
                        control = c("keepNA", "keepInteger", "niceNames",
                                    "digits17")),
                collapse = "")
  for(i in rev(seq_along(placeholders$labels))){
    text <- gsub(names(placeholders$labels)[[i]], placeholders$labels[[i]],
                 text, fixed = TRUE)
  }
  text
}

# The text of a symbol. Whitespace-delimited 'vs' (any case) is the statement
# separator, so a symbol with that name is quoted although it is syntactic.
.hypothesis_symbol_text <- function(symbol){

  if(identical(tolower(as.character(symbol)), "vs")){
    return(paste0("`", as.character(symbol), "`"))
  }

  paste(deparse(symbol, width.cutoff = 500L, backtick = TRUE), collapse = "")
}

.hypothesis_literal_placeholders <- function(expr){

  labels <- character()
  counter <- 0L
  original_text <- paste(deparse(expr, width.cutoff = 500L, backtick = TRUE,
    control = c("keepNA", "keepInteger", "niceNames", "digits17")), collapse = "")
  replace <- function(node){
    if(is.numeric(node) && length(node) == 1L && is.null(attributes(node)) &&
       is.finite(node) && node >= 0){
      repeat{
        counter <<- counter + 1L
        placeholder <- paste0(".BayesToolsHypothesisLiteral", counter, ".")
        if(!grepl(placeholder, original_text, fixed = TRUE)) break
      }
      labels[[placeholder]] <<- .hypothesis_literal_label(as.numeric(node))
      return(as.name(placeholder))
    }
    if(is.name(node) && identical(tolower(as.character(node)), "vs")){
      repeat{
        counter <<- counter + 1L
        placeholder <- paste0(".BayesToolsHypothesisLiteral", counter, ".")
        if(!grepl(placeholder, original_text, fixed = TRUE)) break
      }
      labels[[placeholder]] <<- .hypothesis_symbol_text(node)
      return(as.name(placeholder))
    }
    if(is.call(node)){
      return(as.call(lapply(as.list(node), replace)))
    }
    node
  }

  list(expression = replace(expr), labels = labels)
}

.hypothesis_literal_label <- function(x){

  # 15 significant digits is R's default deparse precision; more digits are
  # used only when needed to reproduce the exact double.
  for(digits in 15:17){
    label <- sprintf(paste0("%.", digits, "g"), x)
    if(identical(.hypothesis_read_number(label), x)){
      return(label)
    }
  }
  .hypothesis_exact_number_label(x)
}

.hypothesis_region_has_negated_equality <- function(expr, negated = FALSE){

  if(!is.call(expr)){
    return(FALSE)
  }
  fun <- .hypothesis_call_name(expr)
  if(identical(fun, "!")){
    return(.hypothesis_region_has_negated_equality(expr[[2L]], TRUE))
  }
  if(!is.null(fun) && fun %in% c("=", "==", "!=")){
    return(negated)
  }
  any(vapply(
    as.list(expr[-1L]),
    .hypothesis_region_has_negated_equality,
    logical(1),
    negated = negated
  ))
}


.hypothesis_complement_side <- function(side, mask) {

  label <- side$label
  if(side$type %in% c("point", "not_point") || isTRUE(side$simple)){
    # Flip the original relation to retain operand order and numeric spelling.
    relation <- .hypothesis_top_operators(mask, outermost = TRUE)[[1L]]
    complement <- switch(relation$operator, "!=" = "=", "==" = "!=", "=" = "!=",
                         "<" = ">=", "<=" = ">", ">" = "<=", ">=" = "<")
    label <- paste0(substr(label, 1L, relation$start - 1L), complement,
                    substring(label, relation$end + 1L))
  }
  if(side$type %in% c("point", "not_point")){
    out <- side
    out$type <- if(side$type == "point") "not_point" else "point"
    out$label <- label
    return(out)
  }

  if(!is.null(side[["simple"]]) && isTRUE(side[["simple"]])){
    complement <- switch(
      side[["operator"]],
      ">"  = "<=",
      ">=" = "<",
      "<"  = ">=",
      "<=" = ">"
    )
    condition <- paste(side[["expr"]], complement, side[["rhs"]])
    condition_expression <- as.call(list(
      as.name(complement),
      side[["expression"]],
      side[["rhs_expression"]]
    ))
    return(list(
      type      = "region",
      label     = label,
      condition = condition,
      condition_expression = condition_expression,
      expr      = side[["expr"]],
      expression = side[["expression"]],
      value     = side[["value"]],
      operator  = complement,
      rhs       = side[["rhs"]],
      rhs_expression = side[["rhs_expression"]],
      simple    = TRUE
    ))
  }

  condition_expression <- as.call(list(
    as.name("!"),
    as.call(list(as.name("("), side[["condition_expression"]]))
  ))
  return(list(
    type       = "region",
    label      = paste0("not (", side[["label"]], ")"),
    condition  = side[["condition"]],
    condition_expression = condition_expression,
    complement = TRUE,
    simple     = FALSE
  ))
}


.hypothesis_display_text <- function(text) {

  gsub("`([^`]+)`", "\\1", text, perl = TRUE)
}


.hypothesis_top_operators <- function(text, outermost = FALSE) {

  chars       <- strsplit(text, "", fixed = TRUE)[[1L]]
  quoted      <- .hypothesis_quoted_characters(chars)
  depth       <- 0L
  # Display labels may retain enclosing parentheses. In that case select the
  # shallowest relation, excluding named arguments inside arithmetic functions.
  op_depth    <- if(outermost) Inf else 0L
  found       <- list()
  two_char    <- c("<=", ">=", "==", "!=", "&&", "||")
  one_char    <- c("<", ">", "=", "&", "|")

  i <- 1L
  while(i <= length(chars)){
    ch <- chars[[i]]
    if(quoted[[i]]){
      i <- i + 1L
      next
    }
    if(!quoted[[i]]){
      if(ch == "("){
        depth <- depth + 1L
      }else if(ch == ")"){
        depth <- max(0L, depth - 1L)
      }else if(depth <= op_depth){
        op <- NULL
        if(i < length(chars)){
          candidate <- paste0(chars[[i]], chars[[i + 1L]])
          if(candidate %in% two_char){
            op <- candidate
          }
        }
        if(is.null(op) && ch %in% one_char){
          op <- ch
        }
        if(!is.null(op)){
          if(depth < op_depth){
            found <- list()
            op_depth <- depth
          }
          found[[length(found) + 1L]] <- list(
            operator = op,
            start    = i,
            end      = i + nchar(op) - 1L
          )
          i <- i + nchar(op)
          next
        }
      }
    }
    i <- i + 1L
  }

  return(found)
}


.hypothesis_parse_region_expression <- function(text, operators = NULL){

  text <- trimws(text)
  expr <- tryCatch(.hypothesis_parse_expression(text), error = identity)
  if(!inherits(expr, "error")) return(expr)

  # R handles ordinary expressions. For a chain, split only the outer region
  # operators in precedence order and let R parse its arithmetic operands.
  # A chain is the only permitted departure from R syntax. Substituting a
  # chainable binary operator must yield a single syntactically valid expression.
  syntax <- tryCatch(parse(text = gsub("[<>]=?", "*", text), keep.source = FALSE),
                     error = function(e) NULL)
  if(length(syntax) != 1L) stop(expr)
  if(is.null(operators)) operators <- .hypothesis_top_operators(text)
  ops <- vapply(operators, `[[`, character(1), "operator")
  for(op in c("|", "&")){
    split <- tail(which(ops == op), 1L)
    if(length(split)){
      at <- operators[[split]]$start
      return(call(op,
        .hypothesis_parse_region_expression(substr(text, 1L, at - 1L)),
        .hypothesis_parse_region_expression(substring(text, at + 1L))))
    }
  }
  if(startsWith(text, "!") && !startsWith(text, "!=")){
    return(call("!", .hypothesis_parse_region_expression(substring(text, 2L))))
  }
  if(!length(ops) && startsWith(text, "(") && endsWith(text, ")")){
    return(call("(", .hypothesis_parse_region_expression(substr(text, 2L, nchar(text) - 1L))))
  }
  if(length(ops) != 2L || !all(ops %in% c("<", "<=", ">", ">="))){
    stop(expr)
  }

  direction <- substr(ops, 1L, 1L)
  if(direction[[1L]] != direction[[2L]]){
    stop("Interval inequalities must point in the same direction.", call. = FALSE)
  }
  first  <- operators[[1L]]
  second <- operators[[2L]]
  lhs    <- .hypothesis_parse_expression(substr(text, 1L, first$start - 1L))
  target <- .hypothesis_parse_expression(substr(text, first$end + 1L, second$start - 1L))
  rhs    <- .hypothesis_parse_expression(substring(text, second$end + 1L))
  if(!length(.hypothesis_expression_symbols(target))){
    stop("An interval must have a parameter expression between its bounds.", call. = FALSE)
  }
  if(length(c(.hypothesis_expression_symbols(lhs), .hypothesis_expression_symbols(rhs)))){
    stop("Interval bounds must be finite numeric constants.", call. = FALSE)
  }
  left_value  <- .hypothesis_parse_number(lhs)
  right_value <- .hypothesis_parse_number(rhs)
  ordered <- if(direction[[1L]] == "<") left_value < right_value else left_value > right_value
  if(!ordered){
    stop("The lower interval bound must be less than the upper bound.", call. = FALSE)
  }
  reverse_first <- switch(ops[[1L]], "<" = ">", "<=" = ">=", ">" = "<", ">=" = "<=")
  call("&", call(reverse_first, target, lhs), call(ops[[2L]], target, rhs))
}


.hypothesis_has_boolean <- function(text) {

  chars       <- strsplit(text, "", fixed = TRUE)[[1L]]
  quoted      <- .hypothesis_quoted_characters(chars)
  for(i in seq_along(chars)){
    if(!quoted[[i]] && chars[[i]] %in% c("&", "|")){
      return(TRUE)
    }
  }

  return(FALSE)
}


.hypothesis_parse_number <- function(text) {

  expr <- .hypothesis_parse_expression(text)
  names <- .hypothesis_expression_symbols(expr)
  if(length(names) > 0L){
    stop("Right side of a point/one-sided hypothesis must be a numeric value.",
         call. = FALSE)
  }
  .hypothesis_validate_expression(expr, condition = FALSE)

  value <- eval(expr, envir = .hypothesis_eval_parent())
  check_real(value, "hypothesis value", check_length = 1, allow_NA = FALSE)
  if(!is.finite(value)){
    stop("Hypothesis value must be finite.", call. = FALSE)
  }

  return(value)
}

.hypothesis_parse_point_value <- function(text){

  expr <- .hypothesis_parse_expression(text)
  numeric_literal <- function(x){
    (is.numeric(x) || is.integer(x)) && length(x) == 1L && is.finite(x)
  }
  valid_literal <- function(x){
    if(numeric_literal(x)){
      return(TRUE)
    }
    fun <- .hypothesis_call_name(x)
    if(!is.null(fun) && fun %in% c("+", "-") &&
       length(x) == 2L){
      return(numeric_literal(x[[2L]]))
    }
    FALSE
  }
  if(!valid_literal(expr)){
    stop(
      "The right side of a point hypothesis must be a numeric value written ",
      "as one finite literal with an optional unary sign.",
      call. = FALSE
    )
  }

  value <- eval(expr, envir = .hypothesis_eval_parent())
  if(!is.numeric(value) || length(value) != 1L || !is.finite(value)){
    stop("Point hypothesis value must be finite.", call. = FALSE)
  }
  as.numeric(value)
}

.hypothesis_parse_expression <- function(text) {

  if(is.name(text) || is.call(text) || is.numeric(text) || is.integer(text) ||
     is.logical(text)){
    return(text)
  }
  if(!is.character(text) || length(text) != 1L || is.na(text)){
    stop("Hypothesis expression must be scalar text or a parsed language object.",
         call. = FALSE)
  }

  parsed <- tryCatch(parse(text = text, keep.source = FALSE),
                     error = function(e)e)
  if(inherits(parsed, "error") || length(parsed) != 1L){
    stop("Could not parse hypothesis expression '", text, "'.", call. = FALSE)
  }

  return(parsed[[1L]])
}


.hypothesis_eval_parent <- local({
  env <- new.env(parent = baseenv())
  env[["plogis"]] <- stats::plogis
  env[["qlogis"]] <- stats::qlogis
  function(){
    env
  }
})


.hypothesis_validate_expression <- function(expr, condition) {

  if(condition){
    .hypothesis_validate_region(expr)
  }else{
    .hypothesis_validate_arithmetic(expr)
  }

  return(invisible(TRUE))
}

.hypothesis_validate_arithmetic <- function(expr){

  if(is.numeric(expr) || is.integer(expr)){
    if(length(expr) != 1L || !is.finite(expr)){
      stop(
        "Hypothesis arithmetic requires finite numeric literals.",
        call. = FALSE
      )
    }
    return(invisible(TRUE))
  }
  if(is.logical(expr)){
    literal <- paste(deparse(expr, width.cutoff = 500L), collapse = "")
    stop(
      "Unescaped reserved literal '", literal,
      "' is not a hypothesis parameter or finite numeric value.",
      call. = FALSE
    )
  }
  if(is.name(expr)){
    return(invisible(TRUE))
  }
  if(!is.call(expr)){
    stop("Unsupported hypothesis arithmetic expression.", call. = FALSE)
  }

  call_head <- expr[[1L]]
  if(!is.name(call_head)){
    call_label <- paste(deparse(call_head, width.cutoff = 500L), collapse = "")
    stop("Unsupported hypothesis expression call '", call_label, "'.",
         call. = FALSE)
  }
  fun <- as.character(call_head)
  allowed_functions <- c("abs", "exp", "log", "sqrt", "plogis", "qlogis")
  if(!fun %in% c("(", "+", "-", "*", "/", "^", allowed_functions)){
    stop("Unsupported hypothesis expression operator or function '", fun, "'.",
         call. = FALSE)
  }

  n_arguments <- length(expr) - 1L
  valid_arity <- switch(
    fun,
    "(" = n_arguments == 1L,
    "+" = n_arguments %in% c(1L, 2L),
    "-" = n_arguments %in% c(1L, 2L),
    "*" = n_arguments == 2L,
    "/" = n_arguments == 2L,
    "^" = n_arguments == 2L,
    n_arguments == 1L
  )
  if(!valid_arity){
    if(n_arguments == 0L){
      stop(
        "Hypothesis expression call '", fun,
        "' requires at least one argument.",
        call. = FALSE
      )
    }
    stop(
      "Hypothesis expression call '", fun,
      "' has an unsupported number of arguments.",
      call. = FALSE
    )
  }
  for(i in seq.int(2L, length(expr))){
    .hypothesis_validate_arithmetic(expr[[i]])
  }

  if(length(.hypothesis_expression_symbols(expr)) == 0L){
    value <- tryCatch(
      suppressWarnings(eval(expr, envir = .hypothesis_eval_parent())),
      error = function(e) NULL
    )
    if(is.null(value) || !is.numeric(value) || length(value) != 1L ||
       !is.finite(value)){
      stop(
        "Constant hypothesis arithmetic must evaluate to one finite numeric ",
        "value.",
        call. = FALSE
      )
    }
  }

  invisible(TRUE)
}

.hypothesis_validate_region <- function(expr){

  if(!is.call(expr)){
    stop(
      "A region hypothesis must be a comparison, optionally parenthesized, ",
      "negated, or combined with '&' or '|'.",
      call. = FALSE
    )
  }
  call_head <- expr[[1L]]
  if(!is.name(call_head)){
    stop("Unsupported region hypothesis expression.", call. = FALSE)
  }
  fun <- as.character(call_head)
  n_arguments <- length(expr) - 1L

  if(fun == "("){
    if(n_arguments != 1L){
      stop("Parenthesized regions require exactly one expression.",
           call. = FALSE)
    }
    .hypothesis_validate_region(expr[[2L]])
    return(invisible(TRUE))
  }
  if(fun == "!"){
    if(n_arguments != 1L){
      stop("Region negation requires exactly one region.", call. = FALSE)
    }
    .hypothesis_validate_region(expr[[2L]])
    return(invisible(TRUE))
  }
  if(fun %in% c("&", "|")){
    if(n_arguments != 2L){
      stop(
        "Region boolean operators require exactly two region expressions.",
        call. = FALSE
      )
    }
    .hypothesis_validate_region(expr[[2L]])
    .hypothesis_validate_region(expr[[3L]])
    return(invisible(TRUE))
  }
  if(fun %in% c("<", "<=", ">", ">=")){
    if(n_arguments != 2L){
      stop("Region relations require exactly two arithmetic expressions.",
           call. = FALSE)
    }
    .hypothesis_validate_arithmetic(expr[[2L]])
    .hypothesis_validate_arithmetic(expr[[3L]])
    return(invisible(TRUE))
  }

  stop(
    "Unsupported region operator '", fun,
    "'. Use '<', '<=', '>', or '>=' and combine regions with '&', '|', or '!'.",
    call. = FALSE
  )
}


.hypothesis_condition_has_equality <- function(expr) {

  if(!is.call(expr)){
    return(FALSE)
  }
  fun <- .hypothesis_call_name(expr)
  if(!is.null(fun) && fun %in% c("=", "==", "!=")){
    return(TRUE)
  }

  return(any(vapply(as.list(expr[-1L]), .hypothesis_condition_has_equality,
                    logical(1))))
}


.hypothesis_expression_symbols <- function(expr) {

  collect <- function(node){
    if(is.name(node)){
      return(as.character(node))
    }
    if(!is.call(node) || length(node) == 1L){
      return(character())
    }
    unlist(lapply(as.list(node[-1L]), collect), use.names = FALSE)
  }

  unique(collect(expr))
}


.hypothesis_statement_symbols <- function(statement) {

  symbols <- character()
  for(side_name in c("left", "right")){
    nodes <- .bt_hypothesis_symbol_nodes(statement[[side_name]]$expression)
    symbols <- c(symbols, vapply(nodes, function(node) {
      if(identical(node$type, "level_reference")) {
        paste0(node$parameter, "[", node$level, "]")
      } else {
        node$name
      }
    }, character(1)))
  }

  return(unique(symbols))
}


.hypothesis_all_symbols <- function(statements) {

  unique(unlist(
    lapply(statements, .hypothesis_statement_symbols),
    use.names = FALSE
  ))
}


.hypothesis_single_symbol <- function(statements) {

  symbols <- .hypothesis_all_symbols(statements)
  if(length(symbols) == 1L){
    return(symbols)
  }

  return(NULL)
}
