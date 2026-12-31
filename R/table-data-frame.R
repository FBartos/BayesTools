# Long data.frame coercion for bt_table and bt_table_set adhering strictly
# to BayesToolsVerse public-api.md (full precision, leading component &
# parameter columns, CI_<prob>/PI_<prob> names, companion bound columns).

.bt_table_to_df_one <- function(x) {
  x_data  <- .subset2(x, "data")
  x_cols  <- .subset2(x, "columns")
  x_rows  <- .subset2(x, "rows")
  x_cells <- .subset2(x, "cells")
  n <- nrow(x_data)
  cols_out <- list(
    as.character(x_rows$component),
    as.character(x_rows$parameter)
  )
  names_out <- c("component", "parameter")
  keys_out  <- c("component\r1\rval", "parameter\r1\rval")
  occ_cnt <- c(component = 1L, parameter = 1L)
  for (col in x_cols) {
    nm <- col$name
    exp_nm <- col$export_name
    if (exp_nm %in% c("component", "parameter")) {
      cols_out[[match(exp_nm, names_out)]] <- x_data[[nm]]
      next
    }
    occ <- if (exp_nm %in% names(occ_cnt)) occ_cnt[[exp_nm]] + 1L else 1L
    occ_cnt[[exp_nm]] <- occ
    cols_out[[length(cols_out) + 1L]] <- x_data[[nm]]
    names_out <- c(names_out, exp_nm)
    keys_out  <- c(keys_out, paste0(exp_nm, "\r", occ, "\rval"))
    # Export companion bound_operator column anchored to its parent (export_name, occ)
    if (nrow(x_cells)) {
      sub_c <- x_cells[x_cells$column == nm & !is.na(x_cells$bound_operator), , drop = FALSE]
      if (nrow(sub_c)) {
        b_vec <- rep(NA_character_, n)
        pos <- match(sub_c$row_id, x_rows$id)
        ok <- !is.na(pos)
        b_vec[pos[ok]] <- sub_c$bound_operator[ok]
        cols_out[[length(cols_out) + 1L]] <- b_vec
        names_out <- c(names_out, paste0(exp_nm, "_bound_operator"))
        keys_out  <- c(keys_out, paste0(exp_nm, "\r", occ, "\rbnd"))
      }
    }
  }
  names(cols_out) <- names_out
  df <- as.data.frame(cols_out, stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE)
  attr(df, ".bt_col_keys") <- keys_out
  df
}

.bt_typed_na <- function(template, n) {
  if (is.integer(template)) return(rep(NA_integer_, n))
  if (is.numeric(template)) return(rep(NA_real_, n))
  if (is.logical(template)) return(rep(NA, n))
  rep(NA_character_, n)
}

#' @rdname bt_table
#' @order 21
as.data.frame.bt_table <- function(x, row.names = NULL, optional = FALSE,
                                   stringsAsFactors = FALSE, ...) {
  if (...length()) .bt_table_error("Unexpected arguments to as.data.frame.bt_table().")
  df <- .bt_table_to_df_one(x)
  attr(df, ".bt_col_keys") <- NULL
  if (!is.null(row.names)) rownames(df) <- row.names
  else rownames(df) <- NULL
  df
}

#' @rdname bt_table
#' @order 22
as.data.frame.bt_table_set <- function(x, row.names = NULL, optional = FALSE,
                                       stringsAsFactors = FALSE, ...) {
  if (...length()) .bt_table_error("Unexpected arguments to as.data.frame.bt_table_set().")
  frames <- lapply(.subset2(x, "tables"), .bt_table_to_df_one)
  non_empty <- Filter(function(d) nrow(d) > 0L, frames)
  if (!length(non_empty)) {
    if (length(frames)) {
      df <- frames[[1L]]
      attr(df, ".bt_col_keys") <- NULL
      rownames(df) <- NULL
      return(df)
    }
    return(data.frame(component = character(0), parameter = character(0),
                      stringsAsFactors = FALSE))
  }
  all_keys <- character(0)
  key_names <- character(0)
  templates <- list()
  for (d in non_empty) {
    nms <- names(d)
    ks <- attr(d, ".bt_col_keys", exact = TRUE)
    for (idx in seq_along(ks)) {
      key <- ks[[idx]]
      if (!key %in% all_keys) {
        if (endsWith(key, "\rbnd")) {
          parent_key <- sub("\rbnd$", "\rval", key)
          p_pos <- match(parent_key, all_keys)
          if (!is.na(p_pos)) {
            all_keys <- append(all_keys, key, after = p_pos)
          } else {
            all_keys <- c(all_keys, key)
          }
        } else {
          all_keys <- c(all_keys, key)
        }
        key_names[[key]] <- nms[[idx]]
        templates[[key]] <- d[[idx]]
      }
    }
  }
  safe_names <- paste0("..bt_col_", seq_along(all_keys))
  aligned <- lapply(non_empty, function(d) {
    n <- nrow(d)
    dk <- attr(d, ".bt_col_keys", exact = TRUE)
    cols <- lapply(all_keys, function(key) {
      pos <- match(key, dk)
      if (!is.na(pos)) d[[pos]] else .bt_typed_na(templates[[key]], n)
    })
    names(cols) <- safe_names
    as.data.frame(cols, stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE)
  })
  df <- do.call(rbind, aligned)
  names(df) <- unname(key_names[all_keys])
  if (!is.null(row.names)) rownames(df) <- row.names
  else rownames(df) <- NULL
  df
}
