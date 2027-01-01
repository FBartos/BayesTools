# Pure console formatting and printing for bt_table and bt_table_set.
# Never mutates numeric storage on the underlying table object.

.bt_visible_columns <- function(cols, include_hidden_parameter = FALSE) {
  vis <- Filter(function(c) {
    !isFALSE(c$visible) || (isTRUE(include_hidden_parameter) && identical(c$name, "parameter"))
  }, cols)
  if (!length(vis) && identical(names(cols), "parameter")) {
    vis <- cols
  }
  vis
}

#' @rdname bt_table
#' @order 9
bt_format_table <- function(x, digits = NULL, scientific = TRUE, na = "-",
                            big.mark = "", decimal.mark = getOption("OutDec"),
                            include_hidden_parameter = FALSE) {
  if (!inherits(x, "bt_table")) .bt_table_error("Expected a 'bt_table' object.")
  adaptive_bf <- is.null(digits)
  d_base <- if (adaptive_bf) 3L else {
    if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
        digits != floor(digits) || digits < 0 || digits > 50) {
      .bt_table_error("Supply NULL or an integer digits count between 0 and 50.")
    }
    as.integer(digits)
  }
  x_data  <- .subset2(x, "data")
  x_cols  <- .subset2(x, "columns")
  x_rows  <- .subset2(x, "rows")
  x_cells <- .subset2(x, "cells")
  n <- nrow(x_data)
  vis_cols <- .bt_visible_columns(x_cols, include_hidden_parameter = include_hidden_parameter)
  if (!length(vis_cols)) {
    df_empty <- structure(
      list(),
      names = character(0),
      row.names = if (n) make.unique(x_rows$label) else integer(0),
      class = "data.frame"
    )
    return(df_empty)
  }
  out <- vector("list", length(vis_cols))
  names(out) <- vapply(vis_cols, `[[`, character(1L), "title")

  col_bounds <- function(nm) {
    b_ops <- rep(NA_character_, n)
    p_num <- rep(NA_real_, n)
    p_den <- rep(NA_real_, n)
    if (nrow(x_cells)) {
      sub_c <- x_cells[x_cells$column == nm, , drop = FALSE]
      if (nrow(sub_c)) {
        pos <- match(sub_c$row_id, x_rows$id)
        ok <- !is.na(pos)
        b_ops[pos[ok]] <- sub_c$bound_operator[ok]
        p_num[pos[ok]] <- sub_c$prov_num[ok]
        p_den[pos[ok]] <- sub_c$prov_den[ok]
      }
    }
    list(b_ops = b_ops, p_num = p_num, p_den = p_den)
  }

  fmt_num <- function(v, d, b_ops = NULL) {
    vapply(seq_along(v), function(i) {
      val <- v[[i]]
      if (is.na(val)) return(na)
      op <- if (!is.null(b_ops) && !is.na(b_ops[[i]])) b_ops[[i]] else ""
      if (!is.finite(val)) return(paste0(op, as.character(val)))
      vr <- if (abs(val) < 1e15) {
        if (op == ">") .bt_bf_round_dir(val, d, "floor")
        else if (op == "<") .bt_bf_round_dir(val, d, "ceil")
        else round(val, d)
      } else val
      if (vr == 0) vr <- 0
      paste0(op, formatC(vr, format = "f", digits = d, big.mark = big.mark, decimal.mark = decimal.mark))
    }, character(1L))
  }

  for (k in seq_along(vis_cols)) {
    col <- vis_cols[[k]]
    nm <- col$name
    tp <- col$type
    v <- x_data[[nm]]
    if (!n) {
      out[[k]] <- character(0)
      next
    }
    col_digits <- if (!is.na(col$format$digits)) col$format$digits else NULL
    col_sci <- if (!is.na(col$format$scientific)) isTRUE(col$format$scientific) else isTRUE(scientific)

    if (identical(tp, "string") || identical(tp, "logical")) {
      out[[k]] <- ifelse(is.na(v), na, as.character(v))
    } else if (identical(tp, "integer") || identical(tp, "ess")) {
      cb <- col_bounds(nm)
      out[[k]] <- fmt_num(v, 0L, cb$b_ops)
    } else if (identical(tp, "mcse")) {
      cb <- col_bounds(nm)
      d_use <- if (!is.null(col_digits)) col_digits else (d_base + 2L)
      out[[k]] <- fmt_num(v, d_use, cb$b_ops)
    } else if (identical(tp, "pvalue")) {
      cb <- col_bounds(nm)
      d_use <- if (!is.null(col_digits)) col_digits else d_base
      thr <- 10^(-d_use)
      thr_str <- paste0("<", formatC(thr, format = "f", digits = d_use, decimal.mark = decimal.mark))
      out[[k]] <- vapply(seq_along(v), function(i) {
        val <- v[[i]]
        if (is.na(val)) return(na)
        op <- if (!is.na(cb$b_ops[[i]])) cb$b_ops[[i]] else ""
        if (!is.finite(val)) return(paste0(op, as.character(val)))
        if ((op == "" || op == "<") && val > 0 && val < thr) return(thr_str)
        vr <- if (op == ">") .bt_bf_round_dir(val, d_use, "floor")
              else if (op == "<") .bt_bf_round_dir(val, d_use, "ceil")
              else round(val, d_use)
        if (vr == 0) vr <- 0
        paste0(op, formatC(vr, format = "f", digits = d_use, decimal.mark = decimal.mark))
      }, character(1L))
    } else if (identical(tp, "bf")) {
      cb <- col_bounds(nm)
      has_any_b <- any(!is.na(cb$b_ops))
      has_any_p <- any(is.finite(cb$p_num) & is.finite(cb$p_den) & cb$p_num > 0 & cb$p_den > 0)
      bf_digits <- if (!is.null(col_digits)) col_digits else if (adaptive_bf) NULL else d_base
      out[[k]] <- bt_format_bf(
        v,
        digits = bf_digits,
        scientific = col_sci,
        log = identical(col$bf$scale, "log"),
        bound = if (has_any_b) cb$b_ops else NULL,
        na = na,
        big.mark = big.mark,
        decimal.mark = decimal.mark,
        bound_provenance = if (has_any_p) data.frame(num = cb$p_num, den = cb$p_den) else NULL
      )
    } else {
      # number, prob, rhat, percent
      cb <- col_bounds(nm)
      d_use <- if (!is.null(col_digits)) col_digits else d_base
      out[[k]] <- fmt_num(v, d_use, cb$b_ops)
    }
  }
  df <- as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE)
  if (n) rownames(df) <- make.unique(x_rows$label)
  df
}

.bt_print_notes <- function(notes) {
  if (!length(notes)) return(invisible(NULL))
  texts <- unique(vapply(notes, function(nt) {
    if (!is.null(nt$symbol) && nzchar(nt$symbol)) paste0(nt$symbol, " ", nt$text) else nt$text
  }, character(1L)))
  for (txt in texts) cat(txt, "\n", sep = "")
  invisible(NULL)
}

#' @rdname bt_table
#' @order 17
print.bt_table <- function(x, digits = NULL, scientific = TRUE, na.print = "-",
                           big.mark = "", decimal.mark = getOption("OutDec"),
                           row.names = NULL, quote = FALSE, right = NULL,
                           print.gap = 1L, max = NULL, ...) {
  x_title <- .subset2(x, "title")
  x_data  <- .subset2(x, "data")
  x_cols  <- .subset2(x, "columns")
  x_rows  <- .subset2(x, "rows")
  x_fn    <- .subset2(x, "footnotes")
  x_wn    <- .subset2(x, "warnings")
  x_meta  <- .subset2(x, "metadata")

  if (!is.null(x_title) && nzchar(x_title)) {
    cat(x_title, "\n", sep = "")
  }
  if (!nrow(x_data)) {
    .bt_print_notes(x_fn)
    .bt_print_notes(x_wn)
    return(invisible(x))
  }
  inc_hidden_param <- isFALSE(row.names)
  formatted <- bt_format_table(x, digits = digits, scientific = scientific, na = na.print,
                               big.mark = big.mark, decimal.mark = decimal.mark,
                               include_hidden_parameter = inc_hidden_param)
  vis_cols <- .bt_visible_columns(x_cols, include_hidden_parameter = inc_hidden_param)
  if (!length(vis_cols)) {
    .bt_print_notes(x_fn)
    .bt_print_notes(x_wn)
    return(invisible(x))
  }
  show_rn <- if (!is.null(row.names)) {
    isTRUE(row.names)
  } else if (!is.null(x_meta$show_row_names)) {
    isTRUE(x_meta$show_row_names)
  } else {
    !("parameter" %in% vapply(vis_cols, `[[`, character(1L), "name"))
  }
  if (isTRUE(quote)) {
    for (k in seq_along(formatted)) formatted[[k]] <- paste0('"', formatted[[k]], '"')
  }
  headers <- names(formatted)
  aligns <- if (isTRUE(right)) {
    rep("right", length(vis_cols))
  } else if (isFALSE(right)) {
    rep("left", length(vis_cols))
  } else {
    vapply(vis_cols, function(c) c$format$align, character(1L))
  }
  gap_str <- paste(rep(" ", max(1L, as.integer(print.gap))), collapse = "")
  rn_col <- if (show_rn) x_rows$label else NULL
  rn_w <- if (show_rn) max(c(0L, nchar(rn_col, type = "width"))) else 0L

  col_widths <- vapply(seq_along(headers), function(k) {
    max(nchar(headers[k], type = "width"), nchar(formatted[[k]], type = "width"))
  }, integer(1L))

  pad_vec <- function(vals, width, align) {
    w <- nchar(vals, type = "width")
    sp <- vapply(pmax(0L, width - w), function(m) paste(rep(" ", m), collapse = ""), character(1L))
    if (align == "left") paste0(vals, sp) else paste0(sp, vals)
  }

  hdr_cells <- vapply(seq_along(headers), function(k) {
    pad_vec(headers[k], col_widths[k], aligns[k])
  }, character(1L))
  hdr_line <- if (show_rn) {
    paste(c(paste(rep(" ", rn_w), collapse = ""), hdr_cells), collapse = gap_str)
  } else {
    paste(hdr_cells, collapse = gap_str)
  }
  cat(hdr_line, "\n", sep = "")

  mat_cols <- lapply(seq_along(headers), function(k) {
    pad_vec(formatted[[k]], col_widths[k], aligns[k])
  })
  rn_pad <- if (show_rn) pad_vec(rn_col, rn_w, "left") else NULL
  n_show <- nrow(formatted)
  if (!is.null(max) && is.numeric(max) && length(max) == 1L && is.finite(max) && max > 0) {
    n_cols_eff <- max(1L, length(headers))
    n_show <- min(n_show, max(1L, as.integer(floor(max / n_cols_eff))))
  }
  for (r in seq_len(n_show)) {
    row_cells <- vapply(mat_cols, `[[`, character(1L), r)
    line <- if (show_rn) paste(c(rn_pad[r], row_cells), collapse = gap_str) else paste(row_cells, collapse = gap_str)
    cat(line, "\n", sep = "")
  }
  if (n_show < nrow(formatted)) {
    cat(" [ reached getOption(\"max.print\") -- omitted ", nrow(formatted) - n_show, " rows ]\n", sep = "")
  }

  .bt_print_notes(x_fn)
  .bt_print_notes(x_wn)
  invisible(x)
}

#' @rdname bt_table
#' @order 18
print.bt_table_set <- function(x, digits = NULL, scientific = TRUE, na.print = "-",
                               big.mark = "", decimal.mark = getOption("OutDec"), ...) {
  x_title    <- .subset2(x, "title")
  x_subtitle <- .subset2(x, "subtitle")
  x_tables   <- .subset2(x, "tables")
  x_fn       <- .subset2(x, "footnotes")
  x_wn       <- .subset2(x, "warnings")

  printed_any <- FALSE
  if (!is.null(x_title) && nzchar(x_title)) {
    if (!is.null(x_subtitle) && nzchar(x_subtitle)) {
      cat(x_title, " (", x_subtitle, ")\n", sep = "")
    } else {
      cat(x_title, "\n", sep = "")
    }
    printed_any <- TRUE
  }
  for (tbl in x_tables) {
    if (!nrow(.subset2(tbl, "data")) && !length(.subset2(tbl, "footnotes")) && !length(.subset2(tbl, "warnings"))) next
    if (printed_any) cat("\n")
    print.bt_table(tbl, digits = digits, scientific = scientific, na.print = na.print,
                   big.mark = big.mark, decimal.mark = decimal.mark, ...)
    printed_any <- TRUE
  }
  if (length(x_fn) || length(x_wn)) {
    if (printed_any) cat("\n")
    .bt_print_notes(x_fn)
    .bt_print_notes(x_wn)
  }
  invisible(x)
}
