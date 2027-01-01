# Canonical predictor-attached cell labels, structured cell metadata,
# and backward-compatible selector resolution shared across BayesToolsVerse.

.bt_cell_stop <- function(message, class = "BayesTools_cell_input") {
  stop(errorCondition(message, class = c(class, "BayesTools_cell_error", "bt_error"), call = NULL))
}

# Quote a cell level token only when unquoted characters would collide with
# the selector or expression grammar (], [, :, ,, =, quotes, backtick, backslash,
# outer whitespace, or a literal leading "dif:" on a non-dif axis).
.bt_quote_cell_token <- function(token, is_dif = FALSE) {
  token <- as.character(token)
  needs <- grepl("[\"'\u0060\\\\\\[\\]:=,]|^\\s|\\s$", token, perl = TRUE) |
    (!is_dif & grepl("^dif:\\s*", token))
  out <- token
  if (any(needs)) {
    esc <- gsub("\\", "\\\\", token[needs], fixed = TRUE)
    esc <- gsub('"', '\\"', esc, fixed = TRUE)
    out[needs] <- paste0('"', esc, '"')
  }
  out
}

# Unquote a single bracket token if wrapped in double quotes, returning list(value, quoted).
.bt_unquote_token <- function(raw) {
  s <- trimws(raw)
  n <- nchar(s)
  if (n >= 2L && substr(s, 1L, 1L) == '"' && substr(s, n, n) == '"') {
    inner <- substr(s, 2L, n - 1L)
    # Unescape \" and \\ sequentially
    chars <- strsplit(inner, "", fixed = TRUE)[[1L]]
    out <- character(0)
    i <- 1L
    while (i <= length(chars)) {
      if (chars[i] == "\\" && i < length(chars)) {
        out <- c(out, chars[i + 1L])
        i <- i + 2L
      } else {
        out <- c(out, chars[i])
        i <- i + 1L
      }
    }
    return(list(value = paste(out, collapse = ""), quoted = TRUE))
  }
  list(value = s, quoted = FALSE)
}

# Split text on a single-character separator outside [...], "...", and `...`.
.bt_split_outside <- function(text, sep) {
  chars <- strsplit(text, "", fixed = TRUE)[[1L]]
  n <- length(chars)
  if (!n) return(character(0))
  out <- character(0)
  buf <- character(0)
  bracket_depth <- 0L
  in_quote <- FALSE
  in_bt <- FALSE
  i <- 1L
  while (i <= n) {
    ch <- chars[i]
    if (in_quote) {
      buf <- c(buf, ch)
      if (ch == "\\" && i < n) {
        buf <- c(buf, chars[i + 1L])
        i <- i + 2L
        next
      }
      if (ch == '"') in_quote <- FALSE
      i <- i + 1L
      next
    }
    if (in_bt) {
      buf <- c(buf, ch)
      if (ch == "`") in_bt <- FALSE
      i <- i + 1L
      next
    }
    if (ch == '"') {
      in_quote <- TRUE
      buf <- c(buf, ch)
    } else if (ch == "`") {
      in_bt <- TRUE
      buf <- c(buf, ch)
    } else if (ch == "[") {
      bracket_depth <- bracket_depth + 1L
      buf <- c(buf, ch)
    } else if (ch == "]") {
      bracket_depth <- max(0L, bracket_depth - 1L)
      buf <- c(buf, ch)
    } else if (ch == sep && bracket_depth == 0L) {
      out <- c(out, paste(buf, collapse = ""))
      buf <- character(0)
    } else {
      buf <- c(buf, ch)
    }
    i <- i + 1L
  }
  c(out, paste(buf, collapse = ""))
}

# Find the single top-level bracket suffix `prefix[inner]` respecting quotes inside [...].
.bt_split_bracket <- function(token) {
  s <- trimws(token)
  chars <- strsplit(s, "", fixed = TRUE)[[1L]]
  n <- length(chars)
  if (!n) return(list(ok = FALSE))
  in_quote <- FALSE
  in_bt <- FALSE
  open_pos <- NA_integer_
  close_pos <- NA_integer_
  depth <- 0L
  i <- 1L
  while (i <= n) {
    ch <- chars[i]
    if (in_quote) {
      if (ch == "\\" && i < n) { i <- i + 2L; next }
      if (ch == '"') in_quote <- FALSE
      i <- i + 1L
      next
    }
    if (in_bt) {
      if (ch == "`") in_bt <- FALSE
      i <- i + 1L
      next
    }
    if (ch == '"') {
      in_quote <- TRUE
    } else if (ch == "`") {
      in_bt <- TRUE
    } else if (ch == "[") {
      if (depth == 0L) {
        if (!is.na(open_pos)) return(list(ok = FALSE))
        open_pos <- i
      }
      depth <- depth + 1L
    } else if (ch == "]") {
      depth <- depth - 1L
      if (depth < 0L) return(list(ok = FALSE))
      if (depth == 0L) close_pos <- i
    }
    i <- i + 1L
  }
  if (in_quote || in_bt || depth != 0L) return(list(ok = FALSE))
  if (is.na(open_pos)) {
    return(list(ok = TRUE, has_bracket = FALSE, prefix = s, inner = NULL))
  }
  if (is.na(close_pos) || close_pos != n || open_pos == 1L) {
    return(list(ok = FALSE))
  }
  prefix <- trimws(substr(s, 1L, open_pos - 1L))
  inner <- substr(s, open_pos + 1L, close_pos - 1L)
  list(ok = TRUE, has_bracket = TRUE, prefix = prefix, inner = inner)
}

# Strip outer backticks from an identifier token (from bt_affine() / formula parsing).
.bt_strip_backticks <- function(x) {
  s <- trimws(x)
  n <- nchar(s)
  if (n >= 2L && substr(s, 1L, 1L) == "`" && substr(s, n, n) == "`") {
    return(substr(s, 2L, n - 1L))
  }
  s
}

# Locale-independent numeric formatting for canonical grid tokens (always "." decimal).
.bt_fmt_cell_num <- function(x, digits = 2L) {
  vapply(x, function(v) {
    if (!is.finite(v)) return(as.character(v))
    if (v == 0) return("0")
    s <- formatC(round(v, digits), format = "f", digits = digits, decimal.mark = ".")
    if (grepl(".", s, fixed = TRUE)) {
      s <- sub("0+$", "", s)
      s <- sub("[.]$", "", s)
    }
    s
  }, character(1L))
}

# At least two digits, and more where different values of a grid would otherwise have one label
.bt_cell_digits <- function(x) {
  x <- unique(x[is.finite(x)])
  digits <- 2L
  while (digits < 15L) {
    labels <- .bt_fmt_cell_num(x, digits)
    if (!anyDuplicated(labels) && !any(x != 0 & labels %in% c("0", "-0"))) break
    digits <- digits + 1L
  }
  digits
}

#' @rdname bt_cells
#' @order 3
bt_format_cell <- function(cells, style = c("canonical", "table")) {
  style <- match.arg(style)
  if (!is.data.frame(cells)) {
    .bt_cell_stop("Supply a structured cell metadata data frame to bt_format_cell().")
  }
  req <- c("row", "axis", "predictor", "role", "level")
  if (!all(req %in% names(cells))) {
    .bt_cell_stop(paste("Cell metadata must include columns:", paste(req, collapse = ", ")))
  }
  if (!nrow(cells)) return(character(0))
  sep <- if (style == "canonical") ":" else ", "
  row_ids <- unique(cells$row)
  vapply(row_ids, function(rid) {
    sub <- cells[cells$row == rid, , drop = FALSE]
    sub <- sub[order(sub$axis), , drop = FALSE]
    parts <- vapply(seq_len(nrow(sub)), function(k) {
      pred <- as.character(sub$predictor[k])
      role <- as.character(sub$role[k])
      lvl <- sub$level[k]
      if (identical(role, "slope") || is.na(lvl)) return(pred)
      is_dif <- identical(role, "dif")
      tok <- .bt_quote_cell_token(lvl, is_dif = is_dif)
      if (is_dif) paste0(pred, "[dif: ", tok, "]") else paste0(pred, "[", tok, "]")
    }, character(1L))
    paste(parts, collapse = sep)
  }, character(1L))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Contrasts of the cells of one term
#'
#' Map fitted coordinates to effects and slopes on the declared axes.
#'
#' @section Model and estimand of term cells:
#' For coefficients \eqn{\beta} of `term` in `bt_design()`, return `block`
#' \eqn{B} such that \eqn{B\beta} gives the unshifted contribution at each
#' factor combination per unit of the selected numeric basis product.
#' A reference row is zero for every \eqn{\beta}.
#'
#' @section Derivation:
#' 1. Use the product in `.design_matrix()` before the column shift.
#'    Enumerate factor levels and columns of wide numeric axes in `grid`.
#'    For coordinate \eqn{j}, read positions \eqn{k_{jv}} from `design$columns`.
#' 2. At row \eqn{r}, multiply the factor entries of `.design_codes()`
#'    and select the requested numeric columns.
#' \deqn{B_{rj}=\prod_{v\in F}C_v[\ell_{rv},k_{jv}]
#' \prod_{v\in W}\mathbf{1}(k_{jv}=k_{rv}).}
#'    Here \eqn{F} contains the factors and \eqn{W} the wide axes.
#'    Empty products give one for the intercept and scalar slopes.
#' 3. `is_ref` tests \eqn{\sum_j |B_{rj}|=0}. Omit such rows unless
#'    `keep_reference` is true.
#'
#' @section What must not change:
#' Use the stored positions even if the same factor has several codings.
#' These rows describe one term. Other terms can contribute at a reference level.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-cells.R` and `tests/testthat/test-maths-gaussian-joint.R`.
#' @name bt_term_cells
#' @noRd
NULL
#' Predictor-attached cell labels and structured cell resolution
#'
#' Construct structured predictor-axis metadata for regression terms and
#' marginal-means grids, format canonical predictor-attached labels (such as
#' `alloc[random]:ablat` or `alloc[dif: random]:ablat`), and parse or
#' resolve canonical and backward-compatible legacy cell selectors.
#'
#' @param design A design object created by \code{\link{bt_design}}.
#' @param term Single character string naming a declared term in `design`.
#' @param keep_reference Logical; if `TRUE`, retain reference levels with `reference = TRUE`.
#' @param data Optional grid data frame (defaults to \code{\link{bt_grid}(design, term)}).
#' @param cells Structured cell metadata data frame with columns `row`, `axis`, `predictor`, `role`, `level`, `value` and `reference`.
#' @param style Output label format: `"canonical"` (colon-separated) or `"table"` (comma-separated).
#' @param text,selector Single character cell selector string.
#' @param aliases Logical; if `TRUE`, accept backward-compatible legacy trailing-bracket selectors in addition to canonical predictor-attached selectors.
#'
#' @returns `bt_term_cells()` and `bt_grid_cells()` return a list containing
#' canonical `labels`, structured `cells` metadata, `rows`
#' summaries and the `term`. Term cells include the contrast `block` and a
#' `reference` flag for each row whose contrast is identically zero.
#' Such rows are omitted by default. Grid cells include the grid `data`
#' and `table_labels`.
#' `bt_format_cell()` returns a character vector of formatted cell labels.
#' `bt_parse_cell()` returns the input `raw`, predictor-attached `axes` and
#' a `legacy` interpretation when available. `bt_resolve_cell()` returns the matched integer row index
#' or signals a classed `BayesTools_cell_error`.
#' @name bt_cells
#' @aliases bt_term_cells
#' @rdname bt_cells
#' @order 1
bt_term_cells <- function(design, term, keep_reference = FALSE) {
  .design_check(design)
  if (!is.character(term) || length(term) != 1L || is.na(term) || !term %in% design$terms) {
    .bt_cell_stop("Select an exact declared term from the design.")
  }
  if (!(isTRUE(keep_reference) || isFALSE(keep_reference))) {
    .bt_cell_stop("Set 'keep_reference' to TRUE or FALSE.")
  }
  index <- which(design$terms == term)
  ids <- design$ids[index]
  if (identical(term, "intercept")) {
    cells <- data.frame(
      row = 1L, axis = 1L, term = "intercept", predictor = "intercept",
      type = "numeric", role = "slope", contrast = NA_character_,
      level = NA_character_, value = NA_real_, reference = FALSE,
      stringsAsFactors = FALSE
    )
    block <- matrix(1, 1L, length(ids), dimnames = list("intercept", ids))
    return(list(
      term = term, block = block, labels = "intercept", reference = FALSE,
      cells = cells,
      rows = data.frame(row = 1L, term = "intercept", label = "intercept",
                        reference = FALSE, stringsAsFactors = FALSE)
    ))
  }

  axes <- strsplit(term, ":", fixed = TRUE)[[1L]]
  factors <- intersect(axes, names(design$levels))
  contrast <- design$term_contrast[[term]]

  # A polynomial or a spline has a row for each of its columns.
  wide <- .design_wide(design, term)
  if (!length(factors) && !length(wide)) {
    cells <- data.frame(
      row = rep(1L, length(axes)),
      axis = seq_along(axes),
      term = rep(term, length(axes)),
      predictor = axes,
      type = rep("numeric", length(axes)),
      role = rep("slope", length(axes)),
      contrast = rep(NA_character_, length(axes)),
      level = rep(NA_character_, length(axes)),
      value = rep(NA_real_, length(axes)),
      reference = rep(FALSE, length(axes)),
      stringsAsFactors = FALSE
    )
    lbl <- bt_format_cell(cells, style = "canonical")
    block <- matrix(1, 1L, length(ids), dimnames = list(lbl, ids))
    return(list(
      term = term, block = block, labels = lbl, reference = FALSE,
      cells = cells,
      rows = data.frame(row = 1L, term = term, label = lbl,
                        reference = FALSE, stringsAsFactors = FALSE)
    ))
  }

  valued <- intersect(axes, c(factors, wide))
  grid <- expand.grid(lapply(stats::setNames(nm = valued), function(v) {
    if (v %in% factors) design$levels[[v]] else design$numeric[[v]]
  }), stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  n_all <- nrow(grid)
  block <- matrix(1, n_all, length(index))
  for (v in factors) {
    row_i <- match(grid[[v]], design$levels[[v]])
    block <- block * design$contrasts[[v]][row_i, design$columns[index, v], drop = FALSE]
  }
  for (v in wide) block <- block * outer(match(grid[[v]], design$numeric[[v]]), design$columns[index, v], "==")
  is_ref <- rowSums(abs(block)) == 0
  keep <- if (keep_reference) rep(TRUE, n_all) else !is_ref
  grid <- grid[keep, , drop = FALSE]
  block <- block[keep, , drop = FALSE]
  is_ref <- is_ref[keep]
  n_keep <- nrow(grid)

  meta_rows <- vector("list", n_keep * length(axes))
  pos <- 0L
  for (r in seq_len(n_keep)) {
    for (a_idx in seq_along(axes)) {
      v <- axes[a_idx]
      pos <- pos + 1L
      if (v %in% factors) {
        c_v <- if (!is.null(contrast) && v %in% names(contrast)) as.character(contrast[[v]]) else as.character(design$contrast[[v]])
        role_v <- if (c_v %in% c("meandif", "orthonormal")) "dif" else "level"
        meta_rows[[pos]] <- data.frame(
          row = r, axis = a_idx, term = term, predictor = v,
          type = "factor", role = role_v, contrast = c_v,
          level = as.character(grid[[v]][r]), value = NA_real_,
          reference = is_ref[r], stringsAsFactors = FALSE
        )
      } else {
        meta_rows[[pos]] <- data.frame(
          row = r, axis = a_idx, term = term, predictor = if (v %in% wide) grid[[v]][r] else v,
          type = "numeric", role = "slope", contrast = NA_character_,
          level = NA_character_, value = NA_real_,
          reference = is_ref[r], stringsAsFactors = FALSE
        )
      }
    }
  }
  cells <- if (length(meta_rows)) {
    do.call(rbind, meta_rows)
  } else {
    data.frame(row = integer(0), axis = integer(0), term = character(0),
               predictor = character(0), type = character(0), role = character(0),
               contrast = character(0), level = character(0), value = numeric(0),
               reference = logical(0), stringsAsFactors = FALSE)
  }
  rownames(cells) <- NULL
  labels <- bt_format_cell(cells, style = "canonical")
  dimnames(block) <- list(labels, ids)
  list(
    term = term,
    block = block,
    labels = labels,
    reference = is_ref,
    cells = cells,
    rows = data.frame(row = seq_len(n_keep), term = rep(term, n_keep),
                      label = labels, reference = is_ref, stringsAsFactors = FALSE)
  )
}

# See bt_grid() for the settings from which the labels are made.
#' @rdname bt_cells
#' @order 2
bt_grid_cells <- function(design, term, data = NULL) {
  .design_check(design)
  if (!is.character(term) || length(term) != 1L || is.na(term) || !term %in% design$terms) {
    .bt_cell_stop("Select an exact declared term from the design.")
  }
  if (is.null(data)) data <- bt_grid(design, term)
  if (!is.data.frame(data) || !nrow(data)) {
    .bt_cell_stop("Supply a nonempty grid data frame.")
  }
  if (identical(term, "intercept")) {
    cells <- data.frame(
      row = seq_len(nrow(data)), axis = rep(1L, nrow(data)),
      term = rep("intercept", nrow(data)), predictor = rep("intercept", nrow(data)),
      type = rep("numeric", nrow(data)), role = rep("slope", nrow(data)),
      contrast = rep(NA_character_, nrow(data)), level = rep(NA_character_, nrow(data)),
      value = rep(NA_real_, nrow(data)), reference = rep(FALSE, nrow(data)),
      stringsAsFactors = FALSE
    )
    lbl <- bt_format_cell(cells, style = "canonical")
    return(list(
      term = term, data = data, labels = lbl, table_labels = lbl,
      cells = cells,
      rows = data.frame(row = seq_len(nrow(data)), term = rep(term, nrow(data)),
                        label = lbl, reference = rep(FALSE, nrow(data)), stringsAsFactors = FALSE)
    ))
  }

  axes <- strsplit(term, ":", fixed = TRUE)[[1L]]
  # The settings of log(x) are those of x.
  if (!all(axes %in% names(data))) axes <- design$sources[[term]]
  n_rows <- nrow(data)
  digits <- vapply(axes, function(v) if (is.numeric(data[[v]])) .bt_cell_digits(data[[v]]) else 2L, 0L)
  meta_rows <- vector("list", n_rows * length(axes))
  pos <- 0L
  for (r in seq_len(n_rows)) {
    for (a_idx in seq_along(axes)) {
      v <- axes[a_idx]
      pos <- pos + 1L
      reference <- design$references[[v]]
      if (!is.null(design$levels[[v]]) || !is.null(reference$values)) {
        meta_rows[[pos]] <- data.frame(
          row = r, axis = a_idx, term = term, predictor = v,
          type = "factor", role = "level", contrast = NA_character_,
          level = as.character(data[[v]][r]), value = NA_real_,
          reference = FALSE, stringsAsFactors = FALSE
        )
      } else {
        num_v <- as.numeric(data[[v]][r])
        ref <- if (is.null(reference)) design$means[[v]] else reference$mean
        sdv <- if (is.null(reference)) design$sds[[v]] else reference$sd
        tok <- if (is.finite(sdv) && sdv > 0) {
          z <- (num_v - ref) / sdv
          sd_labels <- c("-1SD", "0SD", "1SD")
          hit <- match(round(z), c(-1, 0, 1))
          if (!is.na(hit) && abs(z - c(-1, 0, 1)[hit]) < 1e-8) sd_labels[hit] else .bt_fmt_cell_num(num_v, digits[[a_idx]])
        } else {
          .bt_fmt_cell_num(num_v, digits[[a_idx]])
        }
        meta_rows[[pos]] <- data.frame(
          row = r, axis = a_idx, term = term, predictor = v,
          type = "numeric", role = "value", contrast = NA_character_,
          level = tok, value = num_v,
          reference = FALSE, stringsAsFactors = FALSE
        )
      }
    }
  }
  cells <- do.call(rbind, meta_rows)
  rownames(cells) <- NULL
  labels <- bt_format_cell(cells, style = "canonical")
  table_labels <- bt_format_cell(cells, style = "table")
  list(
    term = term,
    data = data,
    labels = labels,
    table_labels = table_labels,
    cells = cells,
    rows = data.frame(row = seq_len(n_rows), term = rep(term, n_rows),
                      label = labels, reference = rep(FALSE, n_rows), stringsAsFactors = FALSE)
  )
}

#' @rdname bt_cells
#' @order 4
bt_parse_cell <- function(text) {
  if (!is.character(text) || length(text) != 1L || is.na(text) || !nzchar(trimws(text))) {
    .bt_cell_stop("Supply a nonempty character cell selector.")
  }
  raw <- .bt_strip_backticks(trimws(text))
  raw <- trimws(raw)

  # First check legacy single trailing bracket over a compound ':' term, e.g.
  # "alloc:ablat[random]", "alloc:ablat[alternate, -1SD]", "f1:f2[f2=high,f1=low]".
  parts <- .bt_split_outside(raw, ":")
  parts <- vapply(parts, function(p) trimws(.bt_strip_backticks(p)), character(1L), USE.NAMES = FALSE)
  if (any(!nzchar(parts))) {
    .bt_cell_stop(paste0("Invalid cell selector '", text, "'."))
  }

  parsed_parts <- lapply(parts, .bt_split_bracket)
  if (any(!vapply(parsed_parts, `[[`, logical(1L), "ok"))) {
    .bt_cell_stop(paste0("Unbalanced or malformed brackets in cell selector '", text, "'."))
  }

  has_br <- vapply(parsed_parts, `[[`, logical(1L), "has_bracket")
  # Detect legacy compound form: >1 colon-separated axis AND ONLY the final axis
  # has a bracket AND its bracket contains a comma, key=value, or belongs to a
  # compound term when matching against non-last factor axes.
  # Note: "alloc:ablat[random]" is syntactically identical to attached (slope alloc +
  # bracketed ablat[random]), so we record BOTH interpretations cleanly!
  axes_attached <- lapply(seq_along(parts), function(k) {
    pr <- parsed_parts[[k]]
    pred <- .bt_strip_backticks(pr$prefix)
    if (!pr$has_bracket) {
      return(list(predictor = pred, has_value = FALSE, value = NULL, dif = FALSE, quoted = FALSE))
    }
    uq <- .bt_unquote_token(pr$inner)
    if (uq$quoted) {
      return(list(predictor = pred, has_value = TRUE, value = uq$value, dif = FALSE, quoted = TRUE))
    }
    is_dif <- grepl("^dif:\\s*", uq$value)
    val <- if (is_dif) {
      sub("^dif:\\s*", "", uq$value)
    } else uq$value
    uq2 <- .bt_unquote_token(val)
    list(predictor = pred, has_value = TRUE, value = uq2$value, dif = is_dif, quoted = uq2$quoted)
  })

  legacy <- NULL
  if (length(parts) >= 2L && !any(has_br[-length(parts)]) && isTRUE(has_br[length(parts)])) {
    term_axes <- vapply(parsed_parts, function(p) .bt_strip_backticks(p$prefix), character(1L), USE.NAMES = FALSE)
    inner <- parsed_parts[[length(parts)]]$inner
    # Check comma-separated entries (outside quotes)
    raw_items <- .bt_split_outside(inner, ",")
    items <- lapply(raw_items, function(it) {
      kv <- .bt_split_outside(it, "=")
      if (length(kv) == 2L) {
        key <- trimws(.bt_strip_backticks(kv[1L]))
        uq <- .bt_unquote_token(kv[2L])
        is_dif <- !uq$quoted && grepl("^dif:\\s*", uq$value)
        val <- if (is_dif) .bt_unquote_token(sub("^dif:\\s*", "", uq$value))$value else uq$value
        list(key = key, value = val, dif = is_dif, quoted = uq$quoted)
      } else {
        uq <- .bt_unquote_token(it)
        is_dif <- !uq$quoted && grepl("^dif:\\s*", uq$value)
        val <- if (is_dif) .bt_unquote_token(sub("^dif:\\s*", "", uq$value))$value else uq$value
        list(key = NULL, value = val, dif = is_dif, quoted = uq$quoted)
      }
    })
    legacy <- list(
      term_axes = term_axes,
      raw_inner = inner,
      items = items,
      all_named = all(vapply(items, function(it) !is.null(it$key), logical(1L))),
      any_named = any(vapply(items, function(it) !is.null(it$key), logical(1L)))
    )
  }

  list(
    raw = text,
    axes = axes_attached,
    legacy = legacy
  )
}

# Match one parsed value against a single axis cell row.
# Returns "exact", "numeric", or "none".
.bt_match_axis_value <- function(ax_spec, cell_row) {
  role <- as.character(cell_row$role)
  typ <- as.character(cell_row$type)
  lvl <- as.character(cell_row$level)
  val <- as.numeric(cell_row$value)

  if (identical(role, "slope")) {
    return(if (!ax_spec$has_value) "exact" else "none")
  }
  if (!ax_spec$has_value) return("none")

  # Reject [dif: ...] on any non-dif axis (treatment/independent/marginal)
  if (isTRUE(ax_spec$dif) && !identical(role, "dif")) return("none")

  qval <- as.character(ax_spec$value)
  # Exact token match (respecting quoted literal "dif: a" vs dif tag)
  if (identical(qval, lvl)) {
    if (identical(role, "dif") && isTRUE(ax_spec$quoted) && !isTRUE(ax_spec$dif) && grepl("^dif:\\s*", lvl)) {
      return("exact")
    }
    return("exact")
  }

  # Numeric grid aliases: +1SD -> 1SD, mean -> 0SD, or numeric tolerance matching typed precision
  if (identical(typ, "numeric") && identical(role, "value") && !isTRUE(ax_spec$dif)) {
    qnorm <- trimws(qval)
    if (identical(qnorm, "+1SD") && identical(lvl, "1SD")) return("exact")
    if (identical(tolower(qnorm), "mean") && identical(lvl, "0SD")) return("exact")
    if (is.finite(val) && grepl("^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$", qnorm)) {
      num_q <- suppressWarnings(as.numeric(qnorm))
      if (is.finite(num_q)) {
        if (abs(val - num_q) <= 1e-12 * max(1, abs(val))) return("exact")
        # Precision-aware tolerance from typed decimal digits
        if (grepl("[eE]", qnorm)) {
          sp <- strsplit(tolower(qnorm), "e", fixed = TRUE)[[1L]]
          expo <- as.integer(sp[2L])
          dec <- if (grepl(".", sp[1L], fixed = TRUE)) nchar(sub("^[^.]*[.]", "", sp[1L])) else 0L
          tol <- 0.5 * 10^(expo - dec) + 1e-12 * max(1, abs(val))
        } else if (grepl(".", qnorm, fixed = TRUE)) {
          dec <- nchar(sub("^[^.]*[.]", "", qnorm))
          tol <- 0.5 * 10^(-dec) + 1e-12 * max(1, abs(val))
        } else {
          tol <- 0.5 + 1e-12 * max(1, abs(val))
        }
        if (abs(val - num_q) <= tol) return("numeric")
      }
    }
  }
  "none"
}

#' @rdname bt_cells
#' @order 5
bt_resolve_cell <- function(selector, cells, aliases = TRUE) {
  if (!is.character(selector) || length(selector) != 1L || is.na(selector) || !nzchar(trimws(selector))) {
    .bt_cell_stop("Supply a nonempty character cell selector.")
  }
  if (!is.data.frame(cells) || !nrow(cells)) {
    .bt_cell_stop("No cells available to resolve selector against.", "BayesTools_cell_unknown")
  }
  if (!(isTRUE(aliases) || isFALSE(aliases))) {
    .bt_cell_stop("Set 'aliases' to TRUE or FALSE.")
  }

  row_ids <- unique(cells$row)
  canon_labels <- bt_format_cell(cells, style = "canonical")
  names(canon_labels) <- as.character(row_ids)
  valid_msg <- paste(canon_labels, collapse = ", ")

  # 1. Exact canonical label match
  sel_trim <- .bt_strip_backticks(trimws(selector))
  exact_hit <- which(canon_labels == sel_trim)
  if (length(exact_hit) == 1L) return(row_ids[exact_hit])

  parsed <- bt_parse_cell(selector)

  # 2. Attached predictor-axis match (any axis order)
  p_axes <- parsed$axes
  p_preds <- vapply(p_axes, `[[`, character(1L), "predictor")
  if (!anyDuplicated(p_preds)) {
    exact_rows <- integer(0)
    approx_rows <- integer(0)
    for (rid in row_ids) {
      sub <- cells[cells$row == rid, , drop = FALSE]
      sub <- sub[order(sub$axis), , drop = FALSE]
      if (nrow(sub) != length(p_preds) || !setequal(sub$predictor, p_preds)) next
      ord <- match(sub$predictor, p_preds)
      statuses <- vapply(seq_len(nrow(sub)), function(k) {
        .bt_match_axis_value(p_axes[[ord[k]]], sub[k, , drop = FALSE])
      }, character(1L))
      if (all(statuses != "none")) {
        if (all(statuses == "exact")) exact_rows <- c(exact_rows, rid)
        else approx_rows <- c(approx_rows, rid)
      }
    }
    if (length(exact_rows) == 1L) return(exact_rows)
    if (length(exact_rows) > 1L) {
      .bt_cell_stop(paste0("Ambiguous cell selector '", selector, "'. Matching canonical labels: ",
                           paste(canon_labels[as.character(exact_rows)], collapse = ", "), "."),
                    "BayesTools_cell_ambiguous")
    }
    if (length(approx_rows) == 1L) return(approx_rows)
    if (length(approx_rows) > 1L) {
      .bt_cell_stop(paste0("Ambiguous numeric cell selector '", selector, "'. Matching canonical labels: ",
                           paste(canon_labels[as.character(approx_rows)], collapse = ", "), "."),
                    "BayesTools_cell_ambiguous")
    }
  }

  # 3. Backward-compatible legacy single-trailing-bracket form
  if (isTRUE(aliases) && !is.null(parsed$legacy)) {
    leg <- parsed$legacy
    if (leg$any_named && !leg$all_named) {
      .bt_cell_stop(paste0("Mix of named and positional values in cell selector '", selector,
                           "'. Use canonical labels such as: ", valid_msg, "."),
                    "BayesTools_cell_input")
    }
    exact_rows <- integer(0)
    approx_rows <- integer(0)
    for (rid in row_ids) {
      sub <- cells[cells$row == rid, , drop = FALSE]
      sub <- sub[order(sub$axis), , drop = FALSE]
      if (nrow(sub) != length(leg$term_axes) || !setequal(sub$predictor, leg$term_axes)) next
      valued_idx <- which(sub$role != "slope")
      if (!length(valued_idx)) next
      if (leg$all_named) {
        keys <- vapply(leg$items, `[[`, character(1L), "key")
        if (anyDuplicated(keys) || length(keys) != length(valued_idx) ||
            !setequal(keys, sub$predictor[valued_idx])) next
        ord <- match(sub$predictor[valued_idx], keys)
        statuses <- vapply(seq_along(valued_idx), function(k) {
          it <- leg$items[[ord[k]]]
          ax_sp <- list(predictor = sub$predictor[valued_idx[k]], has_value = TRUE,
                        value = it$value, dif = it$dif, quoted = it$quoted)
          .bt_match_axis_value(ax_sp, sub[valued_idx[k], , drop = FALSE])
        }, character(1L))
      } else {
        # Positional legacy: match either full raw inner string (for single valued axis
        # whose level may contain commas) or comma-split tuple aligned to valued axes in term order.
        if (length(valued_idx) == 1L) {
          uq <- .bt_unquote_token(leg$raw_inner)
          is_dif <- !uq$quoted && grepl("^dif:\\s*", uq$value)
          val <- if (is_dif) .bt_unquote_token(sub("^dif:\\s*", "", uq$value))$value else uq$value
          ax_sp <- list(predictor = sub$predictor[valued_idx[1L]], has_value = TRUE,
                        value = val, dif = is_dif, quoted = uq$quoted)
          statuses <- .bt_match_axis_value(ax_sp, sub[valued_idx[1L], , drop = FALSE])
        } else {
          if (length(leg$items) != length(valued_idx)) next
          # Enforce declared term order for positional tuples
          if (!identical(sub$predictor, leg$term_axes)) next
          statuses <- vapply(seq_along(valued_idx), function(k) {
            it <- leg$items[[k]]
            ax_sp <- list(predictor = sub$predictor[valued_idx[k]], has_value = TRUE,
                          value = it$value, dif = it$dif, quoted = it$quoted)
            .bt_match_axis_value(ax_sp, sub[valued_idx[k], , drop = FALSE])
          }, character(1L))
        }
      }
      if (all(statuses != "none")) {
        if (all(statuses == "exact")) exact_rows <- c(exact_rows, rid)
        else approx_rows <- c(approx_rows, rid)
      }
    }
    if (length(exact_rows) == 1L) return(exact_rows)
    if (length(exact_rows) > 1L) {
      .bt_cell_stop(paste0("Ambiguous legacy cell selector '", selector, "'. Use a canonical label: ",
                           paste(canon_labels[as.character(exact_rows)], collapse = ", "), "."),
                    "BayesTools_cell_ambiguous")
    }
    if (length(approx_rows) == 1L) return(approx_rows)
    if (length(approx_rows) > 1L) {
      .bt_cell_stop(paste0("Ambiguous legacy cell selector '", selector, "'. Use a canonical label: ",
                           paste(canon_labels[as.character(approx_rows)], collapse = ", "), "."),
                    "BayesTools_cell_ambiguous")
    }
  }

  .bt_cell_stop(paste0("Unknown cell selector '", selector, "'. Valid canonical labels: ", valid_msg, "."),
                "BayesTools_cell_unknown")
}
