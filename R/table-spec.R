# Declarative, plain-data table representation (bt_table & bt_table_set)
# shared across BayesToolsVerse packages and structured for clean console
# printing, long data.frame coercion, and future JASP integration.

.bt_table_types <- c("string", "logical", "integer", "number", "prob", "pvalue",
                     "bf", "mcse", "ess", "rhat", "percent")

.bt_table_error <- function(message, class = "BayesTools_table_input") {
  stop(errorCondition(message, class = c(class, "BayesTools_table_error", "bt_error"), call = NULL))
}

.bt_table_check_plain <- function(x, path = "table") {
  if (is.null(x)) return(invisible(TRUE))
  if (is.environment(x) || is.function(x) ||
      typeof(x) %in% c("externalptr", "pairlist", "bytecode", "promise", "weakref") ||
      is.language(x) || is.expression(x) || is.symbol(x) ||
      isS4(x) || inherits(x, c("ggplot", "S7_object", "formula", "terms"))) {
    .bt_table_error(paste0("Table field '", path, "' must contain only plain serializable data."),
                    "BayesTools_table_schema_error")
  }
  at <- attributes(x)
  if (length(at)) {
    for (nm in names(at)) {
      if (nm %in% c("terms", ".Environment")) {
        .bt_table_error(paste0("Table attribute '", path, "@", nm, "' must contain only plain serializable data."),
                        "BayesTools_table_schema_error")
      }
      .bt_table_check_plain(at[[nm]], paste0(path, "@", nm))
    }
  }
  if (is.list(x)) {
    raw <- unclass(x)
    nms <- names(raw)
    for (i in seq_along(raw)) {
      child <- if (!is.null(nms) && nzchar(nms[i])) paste0(path, "$", nms[i]) else paste0(path, "[[", i, "]]")
      .bt_table_check_plain(raw[[i]], child)
    }
  }
  invisible(TRUE)
}

#' Declarative plain-data statistical tables and table sets
#'
#' Construct, inspect, subset, combine, format, and coerce declarative plain-data
#' `bt_table` and `bt_table_set` objects. Values are stored at full
#' numeric precision with typed column specifications, sparse cell-level bounds
#' and provenance, structured axis metadata, and anchored footnotes and warnings.
#'
#' @param name,title,export_name Internal column name, display title, and exported long-frame column name.
#' @param type Declared column type: one of `"string"`, `"logical"`, `"integer"`, `"number"`, `"prob"`, `"pvalue"`, `"bf"`, `"mcse"`, `"ess"`, `"rhat"`, or `"percent"`.
#' @param overtitle Optional grouping header above the column title.
#' @param digits Integer decimal precision from 0 to 50. Use `NA` in a column
#'   specification to inherit the formatting setting. In printing and
#'   formatting, `NULL` gives adaptive Bayes factor formatting, three
#'   decimals for ordinary numbers and five for Monte Carlo errors.
#'   Integer and effective sample size columns have no decimals.
#' @param scientific Logical controlling scientific notation for extreme
#'   Bayes factors. Use `NA` in a column specification to inherit it.
#' @param align Optional column alignment (`"left"` or `"right"`).
#' @param interval Optional list with `kind` (`"CI"` or `"PI"`), `probability`
#'   in `[0, 1]` and optional `group` and `endpoint`.
#' @param bf Optional list with `kind`, `direction` (`"10"` or `"01"`)
#'   and `scale` (`"linear"` or `"log"`). Defaults are `"bf"`,
#'   `"10"` and `"linear"`. Supply values already on that scale and
#'   in that direction.
#' @param visible Logical flag indicating whether the column is printed to the console.
#' @param id,component,subtitle Table or table-set identifier, component label, and optional subtitle.
#' @param data Data frame of unformatted values with the same column names
#'   and order as `columns`. Use character vectors for strings. Enter
#'   percentages in percent units and probabilities in the unit interval.
#' @param columns List of `bt_column_spec()` objects or an equivalent column specification data frame.
#' @param rows Plain `data.frame` of row metadata aligned to `data`, including `parameter` and optional `id`, `component`, `label`, and `role`.
#' @param axes Optional plain `data.frame` of structured predictor-axis metadata linked by `row_id` or `row`.
#' @param cells Optional data frame keyed by unique pairs of `row_id` and
#'   `column`. Set `bound_operator` to `"<"`, `">"` or `NA`. Allowed
#'   `status` values are `"ok"`, `"bounded"`, `"undefined"`,
#'   `"unavailable"` and `"not_applicable"`. Other fields record
#'   `log_bf10` and exact rational provenance (`prov_num`, `prov_den`).
#' @param footnotes,warnings Optional character vectors or lists of anchored note records (`text`, optional `row_ids`, `columns`, `symbol`, `code`).
#' @param metadata Optional plain serializable list of supplementary table or report metadata.
#' @param tables List of `bt_table` objects with distinct `id` values.
#' @param x A `bt_table` or `bt_table_set` object.
#' @param i,j Integer positions, full-length logical masks or names.
#'   `bt_table_subset()` matches rows by ID, then label, then parameter.
#'   It matches columns by internal name before export name. Select at
#'   least one column without duplicates.
#' @param na,na.print Replacement string for missing values during console formatting.
#' @param big.mark,decimal.mark Formatting separators for fixed-decimal output.
#' @param include_hidden_parameter Logical; include a hidden `parameter` column when formatting without row names.
#' @param row.names,quote,right,print.gap,max,optional,stringsAsFactors,deparse.level,... Printing,
#'   coercion and combining arguments. For ordinary tables and sets,
#'   coercion accepts `row.names` and ignores `optional` and
#'   `stringsAsFactors`. It rejects extra arguments.
#' @param drop Whether to simplify a one-column selection when indexing the data frame.
#'
#' @returns `bt_column_spec()` returns a normalized column specification list.
#' `bt_table()` and `bt_table_subset()` return a `bt_table` object.
#' `bt_table_set()` returns a `bt_table_set` object.
#' `bt_table_columns()`, `bt_table_rows()`, `bt_table_cells()`, and
#' `bt_table_axes()` return the corresponding normalized table metadata.
#' `bt_format_table()` returns a character data frame of formatted cells.
#' `as.data.frame()` returns a full-precision long `data.frame` with
#' leading `component` and `parameter` columns and companion
#' `*_bound_operator` columns whenever bounds are present. A column exported as
#' `component` or `parameter` replaces that leading column without its bounds. Hidden
#' columns are exported too. Table sets stack the member tables, filling
#' missing columns with typed missing values.
#' `rbind.bt_table()` binds tables with identical statistical column schemas;
#' `rbind.bt_table_set()` raises a classed error.
#'
#' `dim()` and `dimnames()` describe the table data. Single brackets
#' select data frame columns or rows and columns. Use `bt_table_subset()`
#' to retain table metadata. Dollar and double brackets can retrieve a
#' column or field by name, or a member of a table set.
#' @examples
#' tab <- bt_table("estimates", data.frame(mean = c(.2, .8)),
#'                 list(bt_column_spec("mean", title = "Mean")),
#'                 data.frame(parameter = c("a", "b")))
#' bt_format_table(tab)
#' as.data.frame(bt_table_subset(tab, i = "b"))
#' @name bt_table
#' @aliases bt_column_spec
#' @rdname bt_table
#' @order 1
bt_column_spec <- function(name, title = name, type = "number",
                           overtitle = NULL, digits = NA_integer_,
                           scientific = NA, align = NULL,
                           interval = NULL, bf = NULL,
                           export_name = name, visible = TRUE) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
    .bt_table_error("Column 'name' must be a nonempty character string.", "BayesTools_table_schema_error")
  }
  if (!is.character(title) || length(title) != 1L || is.na(title)) {
    .bt_table_error(paste0("Column '", name, "' title must be a single non-NA character string."),
                    "BayesTools_table_schema_error")
  }
  if (!is.character(type) || length(type) != 1L || !type %in% .bt_table_types) {
    .bt_table_error(paste0("Column '", name, "' has unsupported type '", type, "'. Allowed: ",
                           paste(.bt_table_types, collapse = ", "), "."),
                    "BayesTools_table_type_error")
  }
  if (!is.null(overtitle) && (!is.character(overtitle) || length(overtitle) != 1L || is.na(overtitle))) {
    .bt_table_error(paste0("Column '", name, "' overtitle must be NULL or a single character string."),
                    "BayesTools_table_schema_error")
  }
  if (!is.na(digits)) {
    if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
        digits != floor(digits) || digits < 0 || digits > 50) {
      .bt_table_error(paste0("Column '", name, "' digits must be NA or an integer in 0..50."),
                      "BayesTools_table_schema_error")
    }
    digits <- as.integer(digits)
  } else {
    digits <- NA_integer_
  }
  if (!is.logical(scientific) || length(scientific) != 1L) {
    .bt_table_error(paste0("Column '", name, "' scientific flag must be logical(1)."),
                    "BayesTools_table_schema_error")
  }
  if (is.null(align)) {
    align <- if (identical(type, "string")) "left" else "right"
  }
  if (!is.character(align) || length(align) != 1L || !align %in% c("left", "right")) {
    .bt_table_error(paste0("Column '", name, "' align must be 'left' or 'right'."),
                    "BayesTools_table_schema_error")
  }
  if (!is.null(interval)) {
    if (!is.list(interval) || is.null(interval$kind) || !interval$kind %in% c("CI", "PI") ||
        is.null(interval$probability) || !is.numeric(interval$probability) ||
        length(interval$probability) != 1L || !is.finite(interval$probability) ||
        interval$probability < 0 || interval$probability > 1) {
      .bt_table_error(paste0("Column '", name, "' interval must declare kind ('CI'/'PI') and probability in [0, 1]."),
                      "BayesTools_table_schema_error")
    }
    interval <- list(
      kind        = as.character(interval$kind)[1L],
      probability = as.numeric(interval$probability)[1L],
      group       = if (is.null(interval$group)) NULL else as.character(interval$group)[1L],
      endpoint    = if (is.null(interval$endpoint)) NULL else as.character(interval$endpoint)[1L]
    )
  }
  if (!is.null(bf)) {
    if (!is.list(bf)) {
      .bt_table_error(paste0("Column '", name, "' bf metadata must be a list."), "BayesTools_table_schema_error")
    }
    dir_v <- if (is.null(bf$direction)) "10" else as.character(bf$direction)[1L]
    sc_v  <- if (is.null(bf$scale)) "linear" else as.character(bf$scale)[1L]
    knd_v <- if (is.null(bf$kind)) "bf" else as.character(bf$kind)[1L]
    if (!dir_v %in% c("10", "01")) {
      .bt_table_error(paste0("Column '", name, "' bf$direction must be '10' or '01'."),
                      "BayesTools_table_schema_error")
    }
    if (!sc_v %in% c("linear", "log")) {
      .bt_table_error(paste0("Column '", name, "' bf$scale must be 'linear' or 'log'."),
                      "BayesTools_table_schema_error")
    }
    bf <- list(kind = knd_v, direction = dir_v, scale = sc_v)
  } else if (identical(type, "bf")) {
    bf <- list(kind = "bf", direction = "10", scale = "linear")
  }
  if (!is.character(export_name) || length(export_name) != 1L || is.na(export_name) || !nzchar(export_name)) {
    .bt_table_error(paste0("Column '", name, "' export_name must be a nonempty character string."),
                    "BayesTools_table_schema_error")
  }
  if (!is.logical(visible) || length(visible) != 1L || is.na(visible)) {
    .bt_table_error(paste0("Column '", name, "' visible flag must be TRUE or FALSE."),
                    "BayesTools_table_schema_error")
  }
  list(
    name        = name,
    title       = title,
    type        = type,
    overtitle   = overtitle,
    format      = list(digits = digits, scientific = scientific, align = align),
    interval    = interval,
    bf          = bf,
    export_name = export_name,
    visible     = isTRUE(visible)
  )
}

.bt_normalize_columns <- function(columns) {
  if (is.data.frame(columns)) {
    if (!"name" %in% names(columns)) {
      .bt_table_error("Columns data frame must include a 'name' column.", "BayesTools_table_schema_error")
    }
    cols <- lapply(seq_len(nrow(columns)), function(i) {
      get_v <- function(nm, def) if (nm %in% names(columns)) columns[[nm]][[i]] else def
      bf_val <- get_v("bf", NULL)
      if (is.null(bf_val) && any(c("bf_direction", "bf_scale", "bf_kind") %in% names(columns))) {
        b_dir <- get_v("bf_direction", NA_character_)
        b_sc  <- get_v("bf_scale", NA_character_)
        b_knd <- get_v("bf_kind", NA_character_)
        if (!is.na(b_dir) || !is.na(b_sc) || !is.na(b_knd)) {
          bf_val <- list(
            direction = if (is.na(b_dir)) "10" else as.character(b_dir),
            scale     = if (is.na(b_sc)) "linear" else as.character(b_sc),
            kind      = if (is.na(b_knd)) "bf" else as.character(b_knd)
          )
        }
      }
      iv_val <- get_v("interval", NULL)
      if (is.null(iv_val) && all(c("interval_kind", "interval_probability") %in% names(columns))) {
        ik <- get_v("interval_kind", NA_character_)
        ip <- get_v("interval_probability", NA_real_)
        if (!is.na(ik) && !is.na(ip)) {
          iv_val <- list(
            kind        = as.character(ik),
            probability = as.numeric(ip),
            group       = { ig <- get_v("interval_group", NULL); if (is.null(ig) || is.na(ig)) NULL else as.character(ig) },
            endpoint    = { ie <- get_v("interval_endpoint", NULL); if (is.null(ie) || is.na(ie)) NULL else as.character(ie) }
          )
        }
      }
      vis_val <- get_v("visible", TRUE)
      bt_column_spec(
        name        = as.character(columns$name[[i]]),
        title       = as.character(get_v("title", columns$name[[i]])),
        type        = as.character(get_v("type", "number")),
        overtitle   = { ov <- get_v("overtitle", NULL); if (is.null(ov) || is.na(ov)) NULL else as.character(ov) },
        digits      = get_v("digits", NA_integer_),
        scientific  = get_v("scientific", NA),
        align       = { al <- get_v("align", NULL); if (is.null(al) || is.na(al)) NULL else as.character(al) },
        interval    = iv_val,
        bf          = bf_val,
        export_name = as.character(get_v("export_name", columns$name[[i]])),
        visible     = if (is.null(vis_val) || is.na(vis_val)) TRUE else isTRUE(vis_val)
      )
    })
    nms <- vapply(cols, `[[`, character(1L), "name")
    if (anyDuplicated(nms)) {
      .bt_table_error("Column names must be unique.", "BayesTools_table_schema_error")
    }
    names(cols) <- nms
    return(cols)
  }
  if (!is.list(columns) || !length(columns)) {
    .bt_table_error("Supply a nonempty list or data frame of column specifications.", "BayesTools_table_schema_error")
  }
  cols <- lapply(columns, function(spec) {
    if (!is.list(spec) || is.null(spec$name)) {
      .bt_table_error("Each column specification must be a list created by bt_column_spec().",
                      "BayesTools_table_schema_error")
    }
    fmt <- if (is.list(spec$format)) spec$format else list()
    bt_column_spec(
      name        = spec$name,
      title       = if (is.null(spec$title)) spec$name else spec$title,
      type        = if (is.null(spec$type)) "number" else spec$type,
      overtitle   = spec$overtitle,
      digits      = if (!is.null(fmt$digits)) fmt$digits else if (!is.null(spec$digits)) spec$digits else NA_integer_,
      scientific  = if (!is.null(fmt$scientific)) fmt$scientific else if (!is.null(spec$scientific)) spec$scientific else NA,
      align       = if (!is.null(fmt$align)) fmt$align else spec$align,
      interval    = spec$interval,
      bf          = spec$bf,
      export_name = if (is.null(spec$export_name)) spec$name else spec$export_name,
      visible     = if (is.null(spec$visible)) TRUE else isTRUE(spec$visible)
    )
  })
  nms <- vapply(cols, `[[`, character(1L), "name")
  if (anyDuplicated(nms)) {
    .bt_table_error("Column names must be unique.", "BayesTools_table_schema_error")
  }
  names(cols) <- nms
  cols
}

.bt_normalize_rows <- function(rows, n, default_component) {
  if (!is.data.frame(rows)) {
    .bt_table_error("Supply a plain data frame for 'rows'.", "BayesTools_table_schema_error")
  }
  if (nrow(rows) != n) {
    .bt_table_error("Number of rows in 'rows' must equal nrow(data).", "BayesTools_table_schema_error")
  }
  if (!"parameter" %in% names(rows)) {
    .bt_table_error("'rows' must include a 'parameter' column.", "BayesTools_table_schema_error")
  }
  out <- as.data.frame(rows, stringsAsFactors = FALSE, optional = TRUE)
  out$parameter <- as.character(out$parameter)
  if (!"id" %in% names(out)) {
    out$id <- if (n) paste0("r", seq_len(n)) else character(0)
  } else {
    out$id <- as.character(out$id)
  }
  if (anyNA(out$id) || any(!nzchar(out$id)) || anyDuplicated(out$id)) {
    .bt_table_error("'rows$id' must contain unique nonempty character strings.", "BayesTools_table_schema_error")
  }
  if (!"component" %in% names(out)) {
    out$component <- rep(default_component, n)
  } else {
    out$component <- as.character(out$component)
  }
  if (!"label" %in% names(out)) {
    out$label <- out$parameter
  } else {
    out$label <- as.character(out$label)
  }
  if (!"role" %in% names(out)) {
    out$role <- rep("estimate", n)
  } else {
    out$role <- as.character(out$role)
  }
  opt_chr <- c("term", "owner", "target", "group", "basis", "event")
  for (nm in opt_chr) {
    if (!nm %in% names(out)) out[[nm]] <- rep(NA_character_, n)
    else out[[nm]] <- as.character(out[[nm]])
  }
  rownames(out) <- NULL
  out
}

.bt_normalize_cells <- function(cells, row_ids, col_names) {
  empty <- data.frame(
    row_id = character(0), column = character(0),
    bound_operator = character(0), status = character(0),
    reason = character(0), log_bf10 = numeric(0),
    prov_num = numeric(0), prov_den = numeric(0),
    stringsAsFactors = FALSE
  )
  if (is.null(cells) || (is.data.frame(cells) && !nrow(cells))) return(empty)
  if (!is.data.frame(cells) || !all(c("row_id", "column") %in% names(cells))) {
    .bt_table_error("'cells' must be NULL or a data frame with 'row_id' and 'column'.",
                    "BayesTools_table_schema_error")
  }
  n <- nrow(cells)
  out <- data.frame(
    row_id = as.character(cells$row_id),
    column = as.character(cells$column),
    bound_operator = if ("bound_operator" %in% names(cells)) as.character(cells$bound_operator) else rep(NA_character_, n),
    status = if ("status" %in% names(cells)) as.character(cells$status) else rep("ok", n),
    reason = if ("reason" %in% names(cells)) as.character(cells$reason) else rep(NA_character_, n),
    log_bf10 = if ("log_bf10" %in% names(cells)) as.numeric(cells$log_bf10) else rep(NA_real_, n),
    prov_num = if ("prov_num" %in% names(cells)) as.numeric(cells$prov_num) else rep(NA_real_, n),
    prov_den = if ("prov_den" %in% names(cells)) as.numeric(cells$prov_den) else rep(NA_real_, n),
    stringsAsFactors = FALSE
  )
  if (anyNA(out$row_id) || any(!out$row_id %in% row_ids)) {
    .bt_table_error("Every 'cells$row_id' must reference an existing row ID.", "BayesTools_table_reference_error")
  }
  if (anyNA(out$column) || any(!out$column %in% col_names)) {
    .bt_table_error("Every 'cells$column' must reference an existing column name.", "BayesTools_table_reference_error")
  }
  keys <- paste(out$row_id, out$column, sep = "\r")
  if (anyDuplicated(keys)) {
    .bt_table_error("'cells' keys (row_id, column) must be unique.", "BayesTools_table_schema_error")
  }
  bad_op <- !is.na(out$bound_operator) & !out$bound_operator %in% c("<", ">")
  if (any(bad_op)) {
    .bt_table_error("'cells$bound_operator' must be NA, '<', or '>'.", "BayesTools_table_schema_error")
  }
  allowed_status <- c("ok", "bounded", "undefined", "unavailable", "not_applicable")
  if (anyNA(out$status) || any(!out$status %in% allowed_status)) {
    .bt_table_error(paste("Invalid 'cells$status'. Allowed:", paste(allowed_status, collapse = ", ")),
                    "BayesTools_table_schema_error")
  }
  rownames(out) <- NULL
  out
}

.bt_normalize_notes <- function(notes, row_ids = NULL, col_names = NULL, kind = "footnotes") {
  if (is.null(notes) || !length(notes)) return(list())
  if (is.character(notes)) {
    notes <- lapply(notes, function(txt) list(text = txt))
  }
  if (!is.list(notes)) {
    .bt_table_error(paste0("'", kind, "' must be NULL, character, or a list of note records."),
                    "BayesTools_table_schema_error")
  }
  lapply(seq_along(notes), function(i) {
    item <- notes[[i]]
    if (is.character(item) && length(item) == 1L) item <- list(text = item)
    if (!is.list(item) || is.null(item$text) || !is.character(item$text) ||
        length(item$text) != 1L || is.na(item$text)) {
      .bt_table_error(paste0("Each entry in '", kind, "' must supply a single character 'text'."),
                      "BayesTools_table_schema_error")
    }
    rids <- if (is.null(item$row_ids)) character(0) else as.character(item$row_ids)
    cols <- if (is.null(item$columns)) character(0) else as.character(item$columns)
    if (!is.null(row_ids) && length(rids) && any(!rids %in% row_ids)) {
      .bt_table_error(paste0("Note anchor 'row_ids' in '", kind, "' references an unknown row ID."),
                      "BayesTools_table_reference_error")
    }
    if (!is.null(col_names) && length(cols) && any(!cols %in% col_names)) {
      .bt_table_error(paste0("Note anchor 'columns' in '", kind, "' references an unknown column."),
                      "BayesTools_table_reference_error")
    }
    list(
      id      = if (is.null(item$id)) paste0(substr(kind, 1L, 1L), i) else as.character(item$id)[1L],
      text    = item$text,
      symbol  = if (is.null(item$symbol)) NULL else as.character(item$symbol)[1L],
      code    = if (is.null(item$code)) NULL else as.character(item$code)[1L],
      row_ids = rids,
      columns = cols
    )
  })
}

.bt_validate_column_data <- function(data, cols) {
  if (!is.data.frame(data) || inherits(data, "bt_table")) {
    .bt_table_error("'data' must be a plain data.frame.", "BayesTools_table_schema_error")
  }
  if (!identical(names(data), names(cols))) {
    .bt_table_error("'data' column names and order must match 'columns' exactly.",
                    "BayesTools_table_schema_error")
  }
  clean <- data
  rownames(clean) <- NULL
  for (nm in names(cols)) {
    v <- clean[[nm]]
    tp <- cols[[nm]]$type
    if (!is.null(attributes(v))) {
      .bt_table_error(paste0("Column '", nm, "' in 'data' must not carry hidden attributes; store bounds/metadata in 'cells' or 'columns'."),
                      "BayesTools_table_schema_error")
    }
    if (identical(tp, "string")) {
      if (!is.character(v)) {
        .bt_table_error(paste0("Column '", nm, "' declared type 'string' must be character."),
                        "BayesTools_table_type_error")
      }
    } else if (identical(tp, "logical")) {
      if (!is.logical(v)) {
        .bt_table_error(paste0("Column '", nm, "' declared type 'logical' must be logical."),
                        "BayesTools_table_type_error")
      }
    } else if (identical(tp, "integer")) {
      if (!is.numeric(v)) {
        .bt_table_error(paste0("Column '", nm, "' declared type 'integer' must be numeric/integer."),
                        "BayesTools_table_type_error")
      }
      fin <- v[is.finite(v)]
      if (length(fin) && any(abs(fin - round(fin)) > 1e-8)) {
        .bt_table_error(paste0("Column '", nm, "' declared type 'integer' contains non-integer values."),
                        "BayesTools_table_type_error")
      }
    } else {
      if (!is.numeric(v)) {
        .bt_table_error(paste0("Column '", nm, "' declared type '", tp, "' must be numeric (no formatted strings)."),
                        "BayesTools_table_type_error")
      }
      if (identical(tp, "prob")) {
        fin <- v[is.finite(v)]
        if (length(fin) && any(fin < -1e-12 | fin > 1 + 1e-12)) {
          .bt_table_error(paste0("Column '", nm, "' declared type 'prob' has values outside [0, 1]."),
                          "BayesTools_table_type_error")
        }
      }
      if (identical(tp, "bf") && identical(cols[[nm]]$bf$scale, "linear")) {
        fin <- v[is.finite(v)]
        if (length(fin) && any(fin < 0)) {
          .bt_table_error(paste0("Linear BF column '", nm, "' cannot contain negative values."),
                          "BayesTools_table_type_error")
        }
      }
    }
  }
  clean
}

#' @rdname bt_table
#' @order 2
bt_table <- function(id, data, columns, rows, title = NULL, component = id,
                     axes = NULL, cells = NULL, footnotes = list(),
                     warnings = list(), metadata = list()) {
  if (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(id)) {
    .bt_table_error("Supply a single nonempty character 'id'.", "BayesTools_table_schema_error")
  }
  if (!is.null(title) && (!is.character(title) || length(title) != 1L || is.na(title))) {
    .bt_table_error("Supply NULL or a single non-NA character 'title'.", "BayesTools_table_schema_error")
  }
  if (!is.character(component) || length(component) != 1L || is.na(component) || !nzchar(component)) {
    .bt_table_error("Supply a single nonempty character 'component'.", "BayesTools_table_schema_error")
  }
  if (!is.list(metadata)) {
    .bt_table_error("'metadata' must be a list.", "BayesTools_table_schema_error")
  }
  cols <- .bt_normalize_columns(columns)
  clean_data <- .bt_validate_column_data(data, cols)
  clean_rows <- .bt_normalize_rows(rows, nrow(clean_data), component)
  clean_cells <- .bt_normalize_cells(cells, clean_rows$id, names(cols))
  clean_fn <- .bt_normalize_notes(footnotes, clean_rows$id, names(cols), "footnotes")
  clean_wn <- .bt_normalize_notes(warnings, clean_rows$id, names(cols), "warnings")

  clean_axes <- NULL
  if (!is.null(axes)) {
    if (!is.data.frame(axes) || !"row_id" %in% names(axes)) {
      if (is.data.frame(axes) && "row" %in% names(axes) && is.numeric(axes$row)) {
        if (any(axes$row < 1L | axes$row > nrow(clean_rows))) {
          .bt_table_error("'axes$row' indices out of bounds.", "BayesTools_table_reference_error")
        }
        axes$row_id <- clean_rows$id[as.integer(axes$row)]
      } else {
        .bt_table_error("'axes' must be NULL or a data frame with 'row_id' (or integer 'row').",
                        "BayesTools_table_schema_error")
      }
    }
    if (nrow(axes) && any(!axes$row_id %in% clean_rows$id)) {
      .bt_table_error("Every 'axes$row_id' must reference an existing row ID.",
                      "BayesTools_table_reference_error")
    }
    rownames(axes) <- NULL
    clean_axes <- axes
  }

  .bt_table_check_plain(clean_data, "data")
  .bt_table_check_plain(clean_rows, "rows")
  .bt_table_check_plain(clean_cells, "cells")
  .bt_table_check_plain(clean_fn, "footnotes")
  .bt_table_check_plain(clean_wn, "warnings")
  .bt_table_check_plain(metadata, "metadata")
  .bt_table_check_plain(clean_axes, "axes")

  structure(list(
    schema    = "bt_table",
    version   = 1L,
    id        = id,
    title     = title,
    component = component,
    data      = clean_data,
    columns   = cols,
    rows      = clean_rows,
    axes      = clean_axes,
    cells     = clean_cells,
    footnotes = clean_fn,
    warnings  = clean_wn,
    metadata  = metadata
  ), class = "bt_table")
}

#' @rdname bt_table
#' @order 3
bt_table_set <- function(tables, id = "report", title = NULL, subtitle = NULL,
                         footnotes = list(), warnings = list(), metadata = list()) {
  if (!is.list(tables)) {
    .bt_table_error("'tables' must be a list of bt_table objects.", "BayesTools_table_schema_error")
  }
  if (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(id)) {
    .bt_table_error("Supply a single nonempty character 'id'.", "BayesTools_table_schema_error")
  }
  if (!is.null(title) && (!is.character(title) || length(title) != 1L || is.na(title))) {
    .bt_table_error("Supply NULL or a single non-NA character 'title'.", "BayesTools_table_schema_error")
  }
  if (!is.null(subtitle) && (!is.character(subtitle) || length(subtitle) != 1L || is.na(subtitle))) {
    .bt_table_error("Supply NULL or a single non-NA character 'subtitle'.", "BayesTools_table_schema_error")
  }
  if (!is.list(metadata)) {
    .bt_table_error("'metadata' must be a list.", "BayesTools_table_schema_error")
  }
  tables <- Filter(Negate(is.null), tables)
  if (length(tables)) {
    ok <- vapply(tables, inherits, logical(1L), "bt_table")
    if (!all(ok)) {
      .bt_table_error("Every element of 'tables' must inherit from 'bt_table'.",
                      "BayesTools_table_schema_error")
    }
    ids <- vapply(tables, function(tb) .subset2(tb, "id"), character(1L))
    if (anyDuplicated(ids)) {
      .bt_table_error("Table IDs inside a bt_table_set must be unique.", "BayesTools_table_schema_error")
    }
    for (k in seq_along(tables)) {
      .bt_table_check_plain(attributes(tables[[k]]), paste0("tables[[", k, "]]@attributes"))
    }
    names(tables) <- ids
  }
  clean_fn <- .bt_normalize_notes(footnotes, NULL, NULL, "footnotes")
  clean_wn <- .bt_normalize_notes(warnings, NULL, NULL, "warnings")
  .bt_table_check_plain(clean_fn, "footnotes")
  .bt_table_check_plain(clean_wn, "warnings")
  .bt_table_check_plain(metadata, "metadata")

  structure(list(
    schema    = "bt_table_set",
    version   = 1L,
    id        = id,
    title     = title,
    subtitle  = subtitle,
    tables    = tables,
    footnotes = clean_fn,
    warnings  = clean_wn,
    metadata  = metadata
  ), class = "bt_table_set")
}

#' @rdname bt_table
#' @order 4
bt_table_columns <- function(x) {
  if (!inherits(x, "bt_table")) .bt_table_error("Expected a 'bt_table' object.")
  .subset2(x, "columns")
}

#' @rdname bt_table
#' @order 5
bt_table_rows <- function(x) {
  if (!inherits(x, "bt_table")) .bt_table_error("Expected a 'bt_table' object.")
  .subset2(x, "rows")
}

#' @rdname bt_table
#' @order 6
bt_table_cells <- function(x) {
  if (!inherits(x, "bt_table")) .bt_table_error("Expected a 'bt_table' object.")
  .subset2(x, "cells")
}

#' @rdname bt_table
#' @order 7
bt_table_axes <- function(x) {
  if (!inherits(x, "bt_table")) .bt_table_error("Expected a 'bt_table' object.")
  .subset2(x, "axes")
}

#' @rdname bt_table
#' @order 8
bt_table_subset <- function(x, i = NULL, j = NULL) {
  if (!inherits(x, "bt_table")) .bt_table_error("Expected a 'bt_table' object.")
  x_data  <- .subset2(x, "data")
  x_cols  <- .subset2(x, "columns")
  x_rows  <- .subset2(x, "rows")
  x_cells <- .subset2(x, "cells")
  x_axes  <- .subset2(x, "axes")
  x_fn    <- .subset2(x, "footnotes")
  x_wn    <- .subset2(x, "warnings")
  x_meta  <- .subset2(x, "metadata")

  n <- nrow(x_data)
  if (is.null(i)) {
    idx <- seq_len(n)
  } else if (is.logical(i)) {
    if (length(i) != n || anyNA(i)) .bt_table_error("Logical row index must have length nrow(x) with no NA.")
    idx <- which(i)
  } else if (is.character(i)) {
    m_id <- match(i, x_rows$id)
    m_lbl <- match(i, x_rows$label)
    m_par <- match(i, x_rows$parameter)
    idx <- ifelse(!is.na(m_id), m_id, ifelse(!is.na(m_lbl), m_lbl, m_par))
    if (anyNA(idx)) .bt_table_error("Unknown row identifier in bt_table_subset().", "BayesTools_table_reference_error")
  } else if (is.numeric(i)) {
    if (anyNA(i) || any(i != floor(i))) .bt_table_error("Row indices must be finite integers.")
    idx <- seq_len(n)[as.integer(i)]
    if (anyNA(idx)) .bt_table_error("Row index out of bounds in bt_table_subset().", "BayesTools_table_reference_error")
  } else {
    .bt_table_error("Unsupported row index type in bt_table_subset().")
  }

  col_names <- names(x_cols)
  if (is.null(j)) {
    j_idx <- seq_along(col_names)
  } else if (is.logical(j)) {
    if (length(j) != length(col_names) || anyNA(j)) {
      .bt_table_error("Logical column index must have length ncol(x) with no NA.")
    }
    j_idx <- which(j)
  } else if (is.character(j)) {
    exp_names <- vapply(x_cols, `[[`, character(1L), "export_name")
    m_nm <- match(j, col_names)
    m_exp <- match(j, exp_names)
    j_idx <- ifelse(!is.na(m_nm), m_nm, m_exp)
    if (anyNA(j_idx)) .bt_table_error("Unknown column identifier in bt_table_subset().", "BayesTools_table_reference_error")
  } else if (is.numeric(j)) {
    if (anyNA(j) || any(j != floor(j))) .bt_table_error("Column indices must be finite integers.")
    j_idx <- seq_along(col_names)[as.integer(j)]
    if (anyNA(j_idx)) .bt_table_error("Column index out of bounds in bt_table_subset().", "BayesTools_table_reference_error")
  } else {
    .bt_table_error("Unsupported column index type in bt_table_subset().")
  }
  if (!length(j_idx) || anyDuplicated(j_idx)) {
    .bt_table_error("Column subset in bt_table_subset() must select one or more distinct columns.",
                    "BayesTools_table_schema_error")
  }
  kept_cols <- col_names[j_idx]

  new_data <- x_data[idx, kept_cols, drop = FALSE]
  rownames(new_data) <- NULL
  new_cols <- x_cols[kept_cols]
  new_rows <- x_rows[idx, , drop = FALSE]
  old_ids <- new_rows$id
  # Ensure unique row IDs even when rows are repeated
  new_ids <- make.unique(old_ids, sep = "__dup")
  new_rows$id <- new_ids
  rownames(new_rows) <- NULL

  # Reindex sparse cell records across reordered / repeated rows and kept columns
  new_cells <- if (nrow(x_cells) && length(idx)) {
    sub_col <- x_cells[x_cells$column %in% kept_cols, , drop = FALSE]
    if (nrow(sub_col)) {
      parts <- lapply(seq_along(idx), function(pos) {
        sub <- sub_col[sub_col$row_id == old_ids[pos], , drop = FALSE]
        if (!nrow(sub)) return(NULL)
        sub$row_id <- new_ids[pos]
        sub
      })
      parts <- Filter(Negate(is.null), parts)
      if (length(parts)) do.call(rbind, parts) else NULL
    } else NULL
  } else NULL

  # Reindex structured axes
  new_axes <- if (!is.null(x_axes) && nrow(x_axes) && length(idx)) {
    parts <- lapply(seq_along(idx), function(pos) {
      sub <- x_axes[x_axes$row_id == old_ids[pos], , drop = FALSE]
      if (!nrow(sub)) return(NULL)
      sub$row_id <- new_ids[pos]
      if ("row" %in% names(sub)) sub$row <- pos
      sub
    })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts)) do.call(rbind, parts) else x_axes[0L, , drop = FALSE]
  } else if (!is.null(x_axes)) {
    x_axes[0L, , drop = FALSE]
  } else NULL

  # Reindex anchored notes (retain unanchored notes; drop notes whose row or column anchors all disappeared)
  reindex_notes <- function(notes) {
    out <- list()
    for (nt in notes) {
      if (length(nt$columns)) {
        kept_nt_cols <- intersect(nt$columns, kept_cols)
        if (!length(kept_nt_cols)) next
        nt$columns <- kept_nt_cols
      }
      if (length(nt$row_ids)) {
        mapped <- new_ids[old_ids %in% nt$row_ids]
        if (!length(mapped)) next
        nt$row_ids <- mapped
      }
      out[[length(out) + 1L]] <- nt
    }
    out
  }

  # Remap row-aligned statistical metadata (raw evidence & density diagnostics)
  has_bf <- any(vapply(new_cols, function(c) identical(c$type, "bf"), logical(1L)))
  new_meta <- x_meta
  if (!is.null(new_meta$raw_log_BF) && length(new_meta$raw_log_BF) == n) {
    new_meta$raw_log_BF <- if (has_bf) new_meta$raw_log_BF[idx] else NULL
  }
  if (!is.null(new_meta$raw_BF) && length(new_meta$raw_BF) == n) {
    new_meta$raw_BF <- if (has_bf) new_meta$raw_BF[idx] else NULL
  }
  if (is.list(new_meta$density_rows) && length(new_meta$density_rows) == n) {
    if (has_bf) {
      d_rows <- new_meta$density_rows[idx]
      new_meta$density_rows <- d_rows
      d_diag <- do.call(rbind, Filter(Negate(is.null), d_rows))
      if (is.data.frame(d_diag)) rownames(d_diag) <- NULL
      new_meta$density_diagnostics <- d_diag
    } else {
      new_meta$density_rows <- NULL
      new_meta$density_diagnostics <- NULL
    }
  }

  out <- bt_table(
    id        = .subset2(x, "id"),
    data      = new_data,
    columns   = new_cols,
    rows      = new_rows,
    title     = .subset2(x, "title"),
    component = .subset2(x, "component"),
    axes      = new_axes,
    cells     = new_cells,
    footnotes = reindex_notes(x_fn),
    warnings  = reindex_notes(x_wn),
    metadata  = new_meta
  )
  keep_cls <- identical(kept_cols, col_names) ||
    (is.null(x_meta$raw_log_BF) || has_bf)
  if (keep_cls && length(class(x)) > 1L) class(out) <- class(x)
  out
}

.bt_table_fields <- c("schema", "version", "id", "title", "component", "data",
                      "columns", "rows", "axes", "cells", "footnotes", "warnings", "metadata")
.bt_table_set_fields <- c("schema", "version", "id", "title", "subtitle",
                          "tables", "footnotes", "warnings", "metadata")

#' @rdname bt_table
#' @order 10
dim.bt_table <- function(x) dim(.subset2(x, "data"))
#' @rdname bt_table
#' @order 11
dimnames.bt_table <- function(x) list(.subset2(x, "rows")$label, names(.subset2(x, "data")))

#' @rdname bt_table
#' @order 12
`[.bt_table` <- function(x, i, j, drop = TRUE) {
  df <- .subset2(x, "data")
  rownames(df) <- make.unique(.subset2(x, "rows")$label)
  n_args <- nargs() - !missing(drop)
  if (n_args == 2L && !missing(i)) {
    return(df[i])
  }
  if (missing(drop)) {
    if (missing(i) && missing(j)) return(df[, , drop = FALSE])
    if (missing(i)) return(df[, j])
    if (missing(j)) return(df[i, , drop = FALSE])
    return(df[i, j])
  }
  if (missing(i) && missing(j)) return(df[, , drop = drop])
  if (missing(i)) return(df[, j, drop = drop])
  if (missing(j)) return(df[i, , drop = drop])
  df[i, j, drop = drop]
}

#' @rdname bt_table
#' @order 13
`$.bt_table` <- function(x, name) {
  d <- .subset2(x, "data")
  if (is.data.frame(d) && name %in% names(d)) return(.subset2(d, name))
  if (identical(name, "component")) {
    rw <- .subset2(x, "rows")
    comp_col <- .subset2(rw, "component")
    tbl_comp <- .subset2(x, "component")
    if (length(comp_col) && any(comp_col != tbl_comp)) return(comp_col)
    return(tbl_comp)
  }
  if (name %in% .bt_table_fields) return(.subset2(x, name))
  if (identical(name, "parameter")) return(.subset2(.subset2(x, "rows"), "parameter"))
  .subset2(x, name)
}

#' @rdname bt_table
#' @order 14
`[[.bt_table` <- function(x, i, ...) {
  if (...length() == 0L && is.character(i) && length(i) == 1L) {
    d <- .subset2(x, "data")
    if (is.data.frame(d) && i %in% names(d)) return(.subset2(d, i))
    if (identical(i, "component")) {
      rw <- .subset2(x, "rows")
      comp_col <- .subset2(rw, "component")
      tbl_comp <- .subset2(x, "component")
      if (length(comp_col) && any(comp_col != tbl_comp)) return(comp_col)
      return(tbl_comp)
    }
    if (i %in% .bt_table_fields) return(.subset2(x, i))
    if (identical(i, "parameter")) return(.subset2(.subset2(x, "rows"), "parameter"))
    return(.subset2(x, i))
  }
  if (...length() > 0L) {
    df <- .subset2(x, "data")
    rownames(df) <- make.unique(.subset2(x, "rows")$label)
    return(df[[i, ...]])
  }
  .subset2(x, i)
}

#' @rdname bt_table
#' @order 15
`$.bt_table_set` <- function(x, name) {
  if (name %in% .bt_table_set_fields) return(.subset2(x, name))
  tbls <- .subset2(x, "tables")
  if (is.list(tbls) && name %in% names(tbls)) return(.subset2(tbls, name))
  .subset2(x, name)
}

#' @rdname bt_table
#' @order 16
`[[.bt_table_set` <- function(x, i, ...) {
  if (...length() == 0L && is.character(i) && length(i) == 1L) {
    if (i %in% .bt_table_set_fields) return(.subset2(x, i))
    tbls <- .subset2(x, "tables")
    if (is.list(tbls) && i %in% names(tbls)) return(.subset2(tbls, i))
    return(.subset2(x, i))
  }
  if (...length() == 0L && is.numeric(i) && length(i) == 1L) {
    tbls <- .subset2(x, "tables")
    return(tbls[[i]])
  }
  .subset2(x, i)
}

.bt_col_schema_key <- function(col) {
  list(
    name        = col$name,
    type        = col$type,
    title       = col$title,
    export_name = col$export_name,
    visible     = isTRUE(col$visible),
    bf          = col$bf,
    interval    = col$interval
  )
}

#' @rdname bt_table
#' @order 19
rbind.bt_table <- function(..., deparse.level = 1) {
  items <- Filter(Negate(is.null), list(...))
  if (!length(items)) return(NULL)
  if (!all(vapply(items, inherits, logical(1L), "bt_table"))) {
    .bt_table_error("All non-NULL arguments to rbind.bt_table() must be 'bt_table' objects.",
                    "BayesTools_table_schema_error")
  }
  first <- items[[1L]]
  first_cols <- .subset2(first, "columns")
  ref_schema <- lapply(first_cols, .bt_col_schema_key)
  for (k in seq_along(items)[-1L]) {
    cur_cols <- .subset2(items[[k]], "columns")
    if (!identical(names(cur_cols), names(first_cols)) ||
        !identical(lapply(cur_cols, .bt_col_schema_key), ref_schema)) {
      .bt_table_error("Cannot rbind bt_table objects with incompatible column schemas (name, type, title, export_name, visible, bf, or interval).",
                      "BayesTools_table_schema_error")
    }
  }
  if (length(items) == 1L) return(first)

  all_data <- do.call(rbind, lapply(items, .subset2, "data"))
  rownames(all_data) <- NULL

  rows_list <- vector("list", length(items))
  cells_list <- list()
  axes_list <- list()
  fn_list <- list()
  wn_list <- list()
  used_ids <- character(0)
  row_offset <- 0L
  has_axes <- any(vapply(items, function(tb) {
    ax <- .subset2(tb, "axes")
    !is.null(ax) && nrow(ax) > 0L
  }, logical(1L)))

  for (k in seq_along(items)) {
    tb <- items[[k]]
    rw <- .subset2(tb, "rows")
    old_ids <- rw$id
    if (length(old_ids)) {
      new_ids <- make.unique(c(used_ids, old_ids), sep = "__r")
      new_ids <- new_ids[length(used_ids) + seq_along(old_ids)]
      used_ids <- c(used_ids, new_ids)
      rw$id <- new_ids
    } else {
      new_ids <- character(0)
    }
    rows_list[[k]] <- rw

    tb_cells <- .subset2(tb, "cells")
    if (nrow(tb_cells) && length(old_ids)) {
      cc <- tb_cells
      cc$row_id <- new_ids[match(cc$row_id, old_ids)]
      cells_list[[length(cells_list) + 1L]] <- cc
    }
    tb_axes <- .subset2(tb, "axes")
    if (!is.null(tb_axes) && nrow(tb_axes) && length(old_ids)) {
      ax <- tb_axes
      if ("row_id" %in% names(ax)) ax$row_id <- new_ids[match(ax$row_id, old_ids)]
      if ("row" %in% names(ax)) ax$row <- ax$row + row_offset
      axes_list[[length(axes_list) + 1L]] <- ax
    }
    remap_notes <- function(notes) {
      lapply(notes, function(nt) {
        if (length(nt$row_ids)) nt$row_ids <- new_ids[match(nt$row_ids, old_ids)]
        nt
      })
    }
    fn_list <- c(fn_list, remap_notes(.subset2(tb, "footnotes")))
    wn_list <- c(wn_list, remap_notes(.subset2(tb, "warnings")))
    row_offset <- row_offset + nrow(rw)
  }

  dedup_notes <- function(notes) {
    if (!length(notes)) return(list())
    out <- list()
    seen_unanchored <- character(0)
    for (nt in notes) {
      if (!length(nt$row_ids) && !length(nt$columns)) {
        if (nt$text %in% seen_unanchored) next
        seen_unanchored <- c(seen_unanchored, nt$text)
      }
      out[[length(out) + 1L]] <- nt
    }
    out
  }

  all_rows <- do.call(rbind, rows_list)
  rownames(all_rows) <- NULL
  first_meta <- .subset2(first, "metadata")
  if (isFALSE(first_meta$show_row_names) && nrow(all_rows) && all(grepl("^[0-9]+$", all_rows$label))) {
    all_rows$label <- as.character(seq_len(nrow(all_rows)))
  }
  all_cells <- if (length(cells_list)) do.call(rbind, cells_list) else NULL
  first_axes <- .subset2(first, "axes")
  all_axes <- if (has_axes && length(axes_list)) {
    do.call(rbind, axes_list)
  } else if (!is.null(first_axes)) {
    first_axes[0L, , drop = FALSE]
  } else NULL

  meta <- first_meta
  if (all(vapply(items, function(tb) !is.null(.subset2(tb, "metadata")$raw_log_BF), logical(1L)))) {
    meta$raw_log_BF <- unlist(lapply(items, function(tb) .subset2(tb, "metadata")$raw_log_BF), use.names = FALSE)
  }
  if (all(vapply(items, function(tb) !is.null(.subset2(tb, "metadata")$raw_BF), logical(1L)))) {
    meta$raw_BF <- unlist(lapply(items, function(tb) .subset2(tb, "metadata")$raw_BF), use.names = FALSE)
  }
  if (all(vapply(items, function(tb) is.list(.subset2(tb, "metadata")$density_rows), logical(1L)))) {
    d_rows <- do.call(c, lapply(items, function(tb) .subset2(tb, "metadata")$density_rows))
    meta$density_rows <- d_rows
    d_diag <- do.call(rbind, Filter(Negate(is.null), d_rows))
    if (is.data.frame(d_diag)) rownames(d_diag) <- NULL
    meta$density_diagnostics <- d_diag
  }

  out <- bt_table(
    id        = .subset2(first, "id"),
    data      = all_data,
    columns   = first_cols,
    rows      = all_rows,
    title     = .subset2(first, "title"),
    component = .subset2(first, "component"),
    axes      = all_axes,
    cells     = all_cells,
    footnotes = dedup_notes(fn_list),
    warnings  = dedup_notes(wn_list),
    metadata  = meta
  )
  shared_cls <- Reduce(intersect, lapply(items, class))
  if (length(shared_cls) && "bt_table" %in% shared_cls) class(out) <- shared_cls
  out
}

#' @rdname bt_table
#' @order 20
rbind.bt_table_set <- function(..., deparse.level = 1) {
  .bt_table_error(
    "Cannot rbind 'bt_table_set' objects directly; bind individual tables (for example, x$hypothesis) or coerce with as.data.frame() first.",
    "BayesTools_table_schema_error"
  )
}
