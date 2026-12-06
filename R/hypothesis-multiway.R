# ============================================================================ #
# hypothesis-multiway.R
# ============================================================================ #
#
# Statements with more than two hypotheses ("a vs b vs c"). Each hypothesis is
# a point or a region of one quantity, and the hypotheses must not overlap.
# Every hypothesis has a value: its Bayes factor against the unconstrained
# distribution (a posterior over prior probability for a region, a posterior
# over prior density for a point). The statement is evaluated as ordinary
# two-sided statements ("a vs unconstrained", ..., and the pairs "a vs b",
# ... on request) by the entry point that received it, and assembled here:
#
# - the main table has one row per hypothesis with its Bayes factor against
#   the others with equal weights, value / mean(values of the others), and the
#   hypothesis's own prior and posterior density or probability;
# - the pairwise table, on request, has one row per unordered pair with the
#   columns of an ordinary two-sided statement.
#
# A statement with one or two hypotheses is not touched.
#
# ============================================================================ #


# The hypotheses of a statement: its text split at the whitespace-delimited
# 'vs' separators outside quotes, brackets, parentheses, and the catalog
# aliases 'aliases' that the parser quotes (.bt_hypothesis_catalog_aliases()),
# the quotes and parentheses read from the text with the aliases masked.
.hypothesis_multiway_parts <- function(statement, aliases = character()) {

  # (quoted names, bracketed level labels, and aliases can contain 'vs', quotes
  # and parentheses)
  chars <- strsplit(.bt_hypothesis_quote_statement_aliases(statement, aliases)[["mask"]], "", fixed = TRUE)[[1L]]
  chars[.hypothesis_quoted_characters(chars)] <- "x"
  mask <- paste0(chars, collapse = "")
  brackets <- gregexpr("\\[[^][]*\\]", mask, perl = TRUE)
  matches  <- regmatches(mask, brackets)[[1L]]
  regmatches(mask, brackets) <- list(strrep("x", nchar(matches)))

  found <- .hypothesis_vs_positions(mask)
  if (length(found) == 0L) {
    return(statement)
  }
  starts <- c(1L, found + 2L)
  ends   <- c(found - 1L, nchar(statement))

  trimws(substring(statement, starts, ends))
}


# The hypotheses of each statement of a request, read in two ordered
# attempts: (A) split at the separators without the catalog aliases, and (B)
# split with the aliases masked (longest first). A reading is valid when the
# expansion accepts its parts (.hypothesis_multiway_valid(), with the aliases
# quoted in each part, so an operator inside an alias is no operator): A if
# valid, else B if valid, else A (and the error of its expansion). An alias in
# backticks is always one name, so an alias that contains ' vs ' and reads as
# hypotheses when split needs backticks. A statement whose readings both have
# one or two parts is left to the parser, which reads the aliases as names.
# Each reading of more than two parts carries the kind of each part
# (attribute "sides", .hypothesis_multiway_side()). 'aliases' is NULL or a
# function that returns the catalog aliases that the parser quotes (called
# once per request).
.hypothesis_multiway_split <- function(hypothesis, aliases = NULL) {

  names <- if (is.function(aliases)) as.character(aliases()) else character()
  lapply(hypothesis, function(statement) {
    plain  <- .hypothesis_multiway_parts(statement)
    masked <- .hypothesis_multiway_parts(statement, names)
    if (max(length(plain), length(masked)) <= 2L) {
      return(plain)
    }
    readings <- if (identical(plain, masked)) list(plain) else list(plain, masked)
    readings <- lapply(readings, function(parts) {
      structure(parts, sides = vapply(parts, .hypothesis_multiway_side, character(1), aliases = names,
                                      USE.NAMES = FALSE))
    })
    for (reading in readings) {
      if (.hypothesis_multiway_valid(reading)) {
        return(reading)
      }
    }
    readings[[1L]]
  })
}


# The kind of a part of a statement as the expansion reads it: "empty",
# "unconstrained", the type of its parsed side ("point", "not_point",
# "region"; as "<part> vs unconstrained" with the catalog aliases 'aliases'
# quoted), or "unreadable" when the parser does not read it.
.hypothesis_multiway_side <- function(part, aliases) {

  if (!nzchar(part)) {
    return("empty")
  }
  if (identical(part, "unconstrained")) {
    return("unconstrained")
  }
  statement <- paste(part, "vs unconstrained")
  tryCatch({
    quoted <- .bt_hypothesis_quote_statement_aliases(statement, aliases, parts = c(part, "unconstrained"))
    .bt_hypothesis_ast_statement_from_spec(
      .hypothesis_parse_statement_spec(quoted$text, statement, quoted$mask)
    )[["left"]][["type"]]
  }, error = function(condition) "unreadable")
}


# Whether the expansion accepts a reading (.hypothesis_multiway_split()):
# with more than two parts, every part a point or a region (no empty part,
# 'unconstrained', negated point, or part the parser does not read); with one
# or two, every part read by the parser ('unconstrained' included).
.hypothesis_multiway_valid <- function(parts) {

  sides <- attr(parts, "sides")
  if (length(parts) > 2L) {
    all(sides %in% c("point", "region"))
  } else {
    !any(sides %in% c("empty", "unreadable"))
  }
}


# The two-sided statements that evaluate the statements of a request with a
# statement of more than two hypotheses, and their layout: for each statement
# of the request either the position of its statement ('single') or the
# hypotheses, the positions of their "h vs unconstrained" statements
# ('values'), the pairs, and the positions of the pairs' statements
# ('pairwise', on request). NULL for a request without such a statement.
# 'parts' gives for each statement the hypotheses it was written from (NULL
# for a statement of the request): the parser reads the catalog aliases within
# each of them, as the split read them, never across the separator written
# here (.hypothesis_parse()). 'aliases' as in .hypothesis_multiway_split().
.hypothesis_multiway_expand <- function(hypothesis, include_pairwise = FALSE, aliases = NULL) {

  if (!is.character(hypothesis) || length(hypothesis) == 0L || anyNA(hypothesis)) {
    return(NULL)
  }
  split   <- .hypothesis_multiway_split(hypothesis, aliases)
  n_parts <- lengths(split)
  if (!any(n_parts > 2L)) {
    return(NULL)
  }

  statements <- character()
  parts      <- list()
  layout     <- vector("list", length(hypothesis))
  for (i in seq_along(hypothesis)) {
    if (n_parts[[i]] <= 2L) {
      statements  <- c(statements, hypothesis[[i]])
      parts       <- c(parts, list(NULL))
      layout[[i]] <- list(type = "single", statement = length(statements))
      next
    }
    # (the kinds of the parts by which the reading was chosen; a part that the
    # parser does not read is refused by the parser of the caller)
    sides      <- attr(split[[i]], "sides")
    hypotheses <- as.vector(split[[i]])
    if (any(sides == "empty")) {
      .hypothesis_multiway_stop(paste0(
        "A hypothesis of the statement '", hypothesis[[i]], "' is empty."
      ))
    }
    # 'unconstrained' and a negated point contain the other hypotheses
    contains <- sides %in% c("unconstrained", "not_point")
    if (any(contains)) {
      .hypothesis_multiway_stop(paste0(
        "A statement with more than two hypotheses compares points ('=') and ",
        "regions that exclude each other; '",
        hypotheses[contains][[1L]], "' in '",
        hypothesis[[i]], "' contains the other hypotheses."
      ))
    }
    values     <- length(statements) + seq_along(hypotheses)
    statements <- c(statements, paste(hypotheses, "vs unconstrained"))
    parts      <- c(parts, lapply(hypotheses, function(h) c(h, "unconstrained")))
    pairs      <- utils::combn(length(hypotheses), 2L)
    pairwise   <- NULL
    if (include_pairwise) {
      pairwise   <- length(statements) + seq_len(ncol(pairs))
      statements <- c(statements, paste(hypotheses[pairs[1L, ]], "vs", hypotheses[pairs[2L, ]]))
      parts      <- c(parts, lapply(seq_len(ncol(pairs)), function(k) hypotheses[pairs[, k]]))
    }
    layout[[i]] <- list(
      type = "multiway", statement = hypothesis[[i]], hypotheses = hypotheses,
      values = values, pairs = pairs, pairwise = pairwise
    )
  }

  list(statements = statements, parts = parts, layout = layout)
}


# The statements of the request as submitted, and the position in the
# request of the statement that each expanded statement evaluates.
.hypothesis_multiway_requested <- function(multiway) {

  vapply(multiway[["layout"]], function(entry) {
    if (identical(entry[["type"]], "multiway")) entry[["statement"]] else
      multiway[["statements"]][[entry[["statement"]]]]
  }, character(1))
}

.hypothesis_multiway_origin <- function(multiway) {

  origin <- integer(length(multiway[["statements"]]))
  for (i in seq_along(multiway[["layout"]])) {
    entry <- multiway[["layout"]][[i]]
    origin[if (identical(entry[["type"]], "multiway")) c(entry[["values"]], entry[["pairwise"]]) else
      entry[["statement"]]] <- i
  }

  origin
}


# A refusal of expanded statements whose quantity depends on an improper prior
# names the statements as submitted.
.hypothesis_multiway_catch <- function(expr, multiway) {

  .hypothesis_improper_restate(
    expr,
    submitted = .hypothesis_multiway_requested(multiway),
    origin    = .hypothesis_multiway_origin(multiway)
  )
}


# The refusal of statements whose quantity depends on an improper prior names
# each refused statement as submitted ('submitted', the statements of the
# request), in the order of the request. The refusal holds the positions of
# the statements it evaluated, which 'origin' maps to the request (the
# identity without a multi-way expansion); a refusal without positions stays
# as it is.
.hypothesis_improper_restate <- function(expr, submitted, origin = seq_along(submitted)) {

  tryCatch(
    expr,
    BayesTools_hypothesis_improper_prior = function(condition) {
      index <- condition[["statement_index"]]
      if (is.null(index)) stop(condition)
      index <- sort(unique(origin[index]))
      .bt_hypothesis_improper_stop(submitted[index], condition[["parameters"]], index)
    }
  )
}


.hypothesis_multiway_stop <- function(reason) {

  .hypothesis_model_stop(.hypothesis_model_refusal(reason, "statement"))
}


# The set of values of one quantity that a hypothesis states: the 'key' of the
# quantity (its expression; for a comparison of two expressions, their
# difference), the numbers it is compared with ('breaks'), and its membership
# function of the quantity. NULL for a hypothesis that is no point and no
# region built from comparisons of one quantity with numbers.
.hypothesis_multiway_side_set <- function(side) {

  expression <- .bt_hypothesis_node_language(side[["expression"]])
  if (identical(side[["type"]], "point")) {
    value <- side[["value"]]
    return(list(
      key = .hypothesis_expression_ast_key(expression), breaks = value,
      member = function(x) x == value, point = TRUE
    ))
  }
  if (!identical(side[["type"]], "region")) {
    return(NULL)
  }

  keys   <- character()
  breaks <- numeric()
  build  <- function(node) {
    fun <- .hypothesis_call_name(node)
    if (is.null(fun)) {
      return(NULL)
    }
    if (fun == "(") {
      return(build(node[[2L]]))
    }
    if (fun == "!") {
      inner <- build(node[[2L]])
      return(if (!is.null(inner)) function(x) !inner(x))
    }
    if (fun %in% c("&", "&&", "|", "||")) {
      left  <- build(node[[2L]])
      right <- build(node[[3L]])
      if (is.null(left) || is.null(right)) {
        return(NULL)
      }
      return(if (fun %in% c("&", "&&")) function(x) left(x) & right(x) else function(x) left(x) | right(x))
    }
    if (!fun %in% c("<", "<=", ">", ">=")) {
      return(NULL)
    }
    lhs <- node[[2L]]
    rhs <- node[[3L]]
    lhs_symbols <- length(.hypothesis_expression_symbols(lhs)) > 0L
    rhs_symbols <- length(.hypothesis_expression_symbols(rhs)) > 0L
    if (lhs_symbols && !rhs_symbols) {
      key   <- .hypothesis_expression_ast_key(lhs)
      value <- .hypothesis_parse_number(rhs)
    } else if (!lhs_symbols && rhs_symbols) {
      key   <- .hypothesis_expression_ast_key(rhs)
      value <- .hypothesis_parse_number(lhs)
      fun   <- switch(fun, "<" = ">", "<=" = ">=", ">" = "<", ">=" = "<=")
    } else if (lhs_symbols && rhs_symbols) {
      key   <- .hypothesis_expression_ast_key(as.call(list(as.name("-"), lhs, rhs)))
      value <- 0
    } else {
      return(NULL)
    }
    keys   <<- c(keys, key)
    breaks <<- c(breaks, value)
    compare <- match.fun(fun)

    function(x) compare(x, value)
  }
  member <- tryCatch(build(expression), error = function(e) NULL)
  if (is.null(member) || length(unique(keys)) != 1L) {
    return(NULL)
  }

  list(key = keys[[1L]], breaks = breaks, member = member, point = FALSE)
}


# Stops unless the hypotheses of every statement with more than two hypotheses
# are points and regions of one quantity that do not overlap. 'ast' holds the
# parsed two-sided statements of the request (.hypothesis_multiway_expand());
# the hypothesis is the left side of its "h vs unconstrained" statement. Two
# regions overlap when they share an interval; a point inside or at the bound
# of a region is no overlap.
.hypothesis_multiway_check <- function(ast, multiway) {

  for (entry in multiway[["layout"]]) {
    if (!identical(entry[["type"]], "multiway")) {
      next
    }
    labels <- entry[["hypotheses"]]
    sides  <- lapply(entry[["values"]], function(i) ast[["statements"]][[i]][["left"]])
    sets   <- lapply(sides, .hypothesis_multiway_side_set)
    unsupported <- vapply(sets, is.null, logical(1))
    if (any(unsupported)) {
      .hypothesis_multiway_stop(paste0(
        "A statement with more than two hypotheses compares points ('=') and ",
        "regions of one quantity, e.g. 'mu < 0 vs mu = 0 vs mu > 0'; '",
        labels[unsupported][[1L]], "' in '", entry[["statement"]], "' is neither."
      ))
    }
    keys <- vapply(sets, `[[`, character(1), "key")
    if (length(unique(keys)) > 1L) {
      .hypothesis_multiway_stop(paste0(
        "The hypotheses of '", entry[["statement"]], "' must restrict the same ",
        "quantity, written in the same way; they refer to '",
        paste(unique(keys), collapse = "' and '"), "'."
      ))
    }
    # one value in every open piece between and beyond the stated numbers
    breaks <- sort(unique(unlist(lapply(sets, `[[`, "breaks"))))
    grid   <- c(breaks[[1L]] - 1, (breaks[-1L] + breaks[-length(breaks)]) / 2,
                breaks[[length(breaks)]] + 1)
    for (i in seq_along(sets)) {
      for (j in seq_len(i - 1L)) {
        overlap <- if (sets[[i]][["point"]] && sets[[j]][["point"]]) {
          sets[[i]][["breaks"]] == sets[[j]][["breaks"]]
        } else if (!sets[[i]][["point"]] && !sets[[j]][["point"]]) {
          any(sets[[i]][["member"]](grid) & sets[[j]][["member"]](grid))
        } else {
          FALSE
        }
        if (overlap) {
          .hypothesis_multiway_stop(paste0(
            "The hypotheses '", labels[[j]], "' and '", labels[[i]], "' of '",
            entry[["statement"]], "' overlap. A statement with more than two ",
            "hypotheses compares hypotheses that exclude each other."
          ))
        }
      }
    }
  }

  invisible(TRUE)
}


# log(mean(exp(x))), NA with a missing value.
.hypothesis_multiway_log_mean <- function(x) {

  if (anyNA(x)) {
    return(NA_real_)
  }
  if (all(x == -Inf)) {
    return(-Inf)
  }
  if (any(x == Inf)) {
    return(Inf)
  }
  m <- max(x)

  m + log(mean(exp(x - m)))
}


# The columns of the two-sided table 'full' that are aligned with its rows,
# as plain vectors and lists.
.hypothesis_multiway_rows <- function(full) {

  n <- nrow(full)
  aligned <- function(name) {
    value <- attr(full, name, exact = TRUE)
    if (length(value) == n) value else rep(list(NULL), n)
  }
  bound <- attr(full[["BF"]], "bound_operator", exact = TRUE)
  log_BF <- attr(full, "raw_log_BF", exact = TRUE)
  if (is.null(log_BF)) {
    log_BF <- log(attr(full, "raw_BF", exact = TRUE))
  }
  warnings <- attr(full, "warnings", exact = TRUE)

  list(
    names       = rownames(full),
    labels      = sub(" \\([0-9]+\\)$", "", rownames(full)),
    statement   = attr(full, "row_statement", exact = TRUE),
    log_BF      = as.numeric(log_BF),
    bound       = if (is.null(bound)) rep(NA_character_, n) else rep_len(as.character(bound), n),
    diagnostics = aligned("numerical_diagnostics"),
    prior_diagnostics = aligned("prior_numerical_diagnostics"),
    warnings    = warnings,
    data        = lapply(stats::setNames(nm = names(full)), function(name) {
      column <- full[[name]]
      if (inherits(column, "BayesTools_BF")) as.numeric(column) else as.vector(column)
    })
  )
}


# A hypothesis table of the rows 'rows' of the two-sided table (as returned by
# .hypothesis_multiway_rows()), with the natural-log Bayes factors, bounds,
# and row names given, formatted as the entry points format their tables.
.hypothesis_multiway_table <- function(full, source, rows, log_BF, bound, row_names,
                                       columns, logBF, BF01, override = list(),
                                       global_warnings = TRUE) {

  out <- as.data.frame(
    lapply(source[["data"]], function(column) column[rows]),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  for (name in names(override)) {
    out[[name]] <- override[[name]]
  }
  rownames(out) <- row_names
  diagnostics   <- source[["diagnostics"]][rows]
  out[["BF"]] <- format_BF_from_log(
    log_BF, logBF = logBF, BF01 = BF01, bound_operator = bound,
    diagnostics = diagnostics
  )
  attr(out[["BF"]], "bound_operator") <- if (BF01) .invert_BF_bound_operator(bound) else bound
  attr(out[["BF_error"]], "name") <- "error%(BF)"
  out <- out[, columns, drop = FALSE]

  # the warnings of the kept rows under their new names, then the others
  warnings <- source[["warnings"]]
  kept <- character()
  if (length(warnings) > 0L) {
    warning_names <- names(warnings)
    if (is.null(warning_names)) {
      warning_names <- rep("", length(warnings))
    }
    matched <- match(warning_names, source[["names"]][rows])
    kept    <- stats::setNames(as.character(warnings[!is.na(matched)]),
                               row_names[matched[!is.na(matched)]])
    if (global_warnings) {
      unmatched <- !warning_names %in% source[["names"]]
      kept <- c(warnings[unmatched], kept)
    }
  }

  attr(out, "raw_BF")     <- exp(log_BF)
  attr(out, "raw_log_BF") <- log_BF
  attr(out, "numerical_diagnostics")       <- diagnostics
  attr(out, "prior_numerical_diagnostics") <- source[["prior_diagnostics"]][rows]
  attr(out, "logBF")    <- logBF
  attr(out, "BF01")     <- BF01
  attr(out, "type")     <- .hypothesis_BF_table_types(colnames(out))
  attr(out, "warnings") <- if (length(kept) > 0L) kept
  attr(out, "rownames") <- attr(full, "rownames", exact = TRUE)
  class(out) <- c("BayesTools_table", "BayesTools_hypothesis_BF", "data.frame")

  out
}


# The row names of a table of several statements on one quantity: the label
# with the statement number of the request, and for a statement of more than
# two hypotheses the hypothesis ("mu (2.1)") or the pair ("mu (2.1-3)").
.hypothesis_multiway_row_names <- function(labels, tags) {

  repeated <- labels %in% labels[duplicated(labels)]
  labels[repeated] <- paste0(labels[repeated], " (", tags[repeated], ")")

  make.unique(labels, sep = " ")
}


# The tables of a request with a statement of more than two hypotheses, from
# the table 'full' of its two-sided statements (all display columns, Bayes
# factors as evaluated): the main table, with the pairwise table as its
# attribute "pairwise" when pairs were requested.
.hypothesis_multiway_assemble <- function(full, multiway, ast, include_densities,
                                          include_probabilities, include_method,
                                          logBF, BF01) {

  source <- .hypothesis_multiway_rows(full)
  if (length(source[["statement"]]) != nrow(full)) {
    stop("Internal error: the statements of the hypothesis table rows are unknown.",
         call. = FALSE)
  }
  rows_of <- function(statement) which(source[["statement"]] == statement)

  # main table
  rows <- integer(); log_BF <- numeric(); BF_error <- numeric()
  bound <- character(); tags <- character(); null <- character()
  other_sides <- logical()
  for (i in seq_along(multiway[["layout"]])) {
    entry <- multiway[["layout"]][[i]]
    if (identical(entry[["type"]], "single")) {
      at <- rows_of(entry[["statement"]])
      rows     <- c(rows, at)
      log_BF   <- c(log_BF, source[["log_BF"]][at])
      BF_error <- c(BF_error, source[["data"]][["BF_error"]][at])
      bound    <- c(bound, source[["bound"]][at])
      tags     <- c(tags, rep(as.character(i), length(at)))
      null     <- c(null, source[["data"]][["Null"]][at])
      other_sides <- c(other_sides, rep(FALSE, length(at)))
      next
    }
    value_rows <- lapply(entry[["values"]], rows_of)
    n_quantities <- unique(lengths(value_rows))
    if (length(n_quantities) != 1L || n_quantities < 1L) {
      stop("Internal error: the hypotheses of a statement have different rows.",
           call. = FALSE)
    }
    for (quantity in seq_len(n_quantities)) {
      at     <- vapply(value_rows, `[[`, integer(1), quantity)
      values <- source[["log_BF"]][at]
      errors <- source[["data"]][["BF_error"]][at]
      for (k in seq_along(at)) {
        others <- .hypothesis_multiway_log_mean(values[-k])
        log_BF <- c(log_BF, values[[k]] - others)
        # first-order relative error of value / mean(values of the others)
        weights <- exp(values[-k] - others) / (length(at) - 1L)
        weights[!is.finite(weights)] <- 0
        terms   <- c(errors[[k]], ifelse(weights > 0, weights * errors[-k], 0))
        BF_error <- c(BF_error, if (anyNA(terms)) NA_real_ else sqrt(sum(terms^2)))
        bound <- c(bound, if (all(is.na(source[["bound"]][at[-k]]))) source[["bound"]][[at[[k]]]] else NA_character_)
        tags  <- c(tags, paste0(i, ".", k))
      }
      rows <- c(rows, at)
      null <- c(null, rep("others", length(at)))
      other_sides <- c(other_sides, rep(TRUE, length(at)))
    }
  }

  # the display columns: those of the ordinary statements, and for the
  # hypotheses of a larger statement their own densities and probabilities
  single <- vapply(multiway[["layout"]], function(entry) identical(entry[["type"]], "single"), logical(1))
  columns <- c("Alternative", "Null", "BF", "BF_error")
  if (any(single)) {
    part <- ast
    part[["statements"]] <- ast[["statements"]][vapply(multiway[["layout"]][single], `[[`, integer(1), "statement")]
    columns <- .hypothesis_BF_output_columns(part, include_densities, include_probabilities, include_method)
  }
  sides <- unlist(lapply(multiway[["layout"]][!single], function(entry) {
    vapply(entry[["values"]], function(statement) {
      ast[["statements"]][[statement]][["left"]][["type"]]
    }, character(1))
  }), use.names = FALSE)
  if (include_densities && "point" %in% sides) {
    columns <- c(columns, "prior_density", "posterior_density")
  }
  if (include_probabilities && "region" %in% sides) {
    columns <- c(columns, "prior_prob_alt", "posterior_prob_alt")
  }
  if (include_method) {
    columns <- c(columns, "method")
  }
  order   <- c("Alternative", "Null", "BF", "BF_error", "prior_density", "posterior_density",
               "prior_prob_alt", "posterior_prob_alt", "prior_prob_null", "posterior_prob_null",
               "method")
  columns <- order[order %in% columns]

  override <- list(Null = null, BF_error = BF_error)
  for (name in intersect(c("prior_prob_null", "posterior_prob_null"), names(source[["data"]]))) {
    values <- source[["data"]][[name]][rows]
    values[other_sides] <- NA_real_
    override[[name]] <- values
  }
  main <- .hypothesis_multiway_table(
    full, source, rows, log_BF, bound,
    row_names = .hypothesis_multiway_row_names(source[["labels"]][rows], tags),
    columns = columns, logBF = logBF, BF01 = BF01, override = override
  )
  for (name in c("footnotes", "density_diagnostics", "hypothesis_ast")) {
    attr(main, name) <- attr(full, name, exact = TRUE)
  }
  attr(main, "multiway") <- multiway[["layout"]]

  # pairwise table
  pair_rows <- integer(); pair_tags <- character(); pair_statements <- integer()
  for (i in which(!single)) {
    entry <- multiway[["layout"]][[i]]
    if (is.null(entry[["pairwise"]])) {
      next
    }
    statement_rows <- lapply(entry[["pairwise"]], rows_of)
    for (quantity in seq_along(statement_rows[[1L]])) {
      for (pair in seq_along(statement_rows)) {
        pair_rows <- c(pair_rows, statement_rows[[pair]][[quantity]])
        pair_tags <- c(pair_tags, paste0(i, ".", entry[["pairs"]][1L, pair], "-", entry[["pairs"]][2L, pair]))
      }
    }
    pair_statements <- c(pair_statements, entry[["pairwise"]])
  }
  if (length(pair_rows) > 0L) {
    part <- ast
    part[["statements"]] <- ast[["statements"]][pair_statements]
    pairwise <- .hypothesis_multiway_table(
      full, source, pair_rows, source[["log_BF"]][pair_rows], source[["bound"]][pair_rows],
      row_names = .hypothesis_multiway_row_names(source[["labels"]][pair_rows], pair_tags),
      columns = .hypothesis_BF_output_columns(part, include_densities, include_probabilities, include_method),
      logBF = logBF, BF01 = BF01, global_warnings = FALSE
    )
    attr(main, "title")     <- "Hypotheses:"
    attr(pairwise, "title") <- "Pairwise comparisons:"
    attr(main, "pairwise")  <- pairwise
  }

  main
}
