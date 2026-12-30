\name{bt_table}
\alias{bt_column_spec}
\alias{bt_table}
\alias{bt_table_set}
\alias{bt_table_columns}
\alias{bt_table_rows}
\alias{bt_table_cells}
\alias{bt_table_axes}
\alias{bt_table_subset}
\alias{bt_format_table}
\alias{dim.bt_table}
\alias{dimnames.bt_table}
\alias{[.bt_table}
\alias{$.bt_table}
\alias{[[.bt_table}
\alias{$.bt_table_set}
\alias{[[.bt_table_set}
\alias{print.bt_table}
\alias{print.bt_table_set}
\alias{rbind.bt_table}
\alias{rbind.bt_table_set}
\alias{as.data.frame.bt_table}
\alias{as.data.frame.bt_table_set}
\title{Declarative plain-data statistical tables and table sets}
\description{
Construct, inspect, subset, combine, format, and coerce declarative plain-data
\code{bt_table} and \code{bt_table_set} objects. Values are stored at full
numeric precision with typed column specifications, sparse cell-level bounds
and provenance, structured axis metadata, and anchored footnotes and warnings.
}
\usage{
bt_column_spec(name, title = name, type = "number", overtitle = NULL,
  digits = NA_integer_, scientific = NA, align = NULL, interval = NULL,
  bf = NULL, export_name = name, visible = TRUE)

bt_table(id, data, columns, rows, title = NULL, component = id, axes = NULL,
  cells = NULL, footnotes = list(), warnings = list(), metadata = list())

bt_table_set(tables, id = "report", title = NULL, subtitle = NULL,
  footnotes = list(), warnings = list(), metadata = list())

bt_table_columns(x)
bt_table_rows(x)
bt_table_cells(x)
bt_table_axes(x)
bt_table_subset(x, i = NULL, j = NULL)

bt_format_table(x, digits = NULL, scientific = TRUE, na = "-", big.mark = "",
  decimal.mark = getOption("OutDec"), include_hidden_parameter = FALSE)

\method{print}{bt_table}(x, digits = NULL, scientific = TRUE, na.print = "-",
  big.mark = "", decimal.mark = getOption("OutDec"), row.names = NULL,
  quote = FALSE, right = NULL, print.gap = 1L, max = NULL, ...)
\method{print}{bt_table_set}(x, digits = NULL, scientific = TRUE, na.print = "-",
  big.mark = "", decimal.mark = getOption("OutDec"), ...)
\method{rbind}{bt_table}(..., deparse.level = 1)
\method{rbind}{bt_table_set}(..., deparse.level = 1)
\method{as.data.frame}{bt_table}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)
\method{as.data.frame}{bt_table_set}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)
}
\arguments{
\item{name, title, export_name}{Internal column name, display title, and exported long-frame column name.}
\item{type}{Declared column type: one of \code{"string"}, \code{"logical"}, \code{"integer"}, \code{"number"}, \code{"prob"}, \code{"pvalue"}, \code{"bf"}, \code{"mcse"}, \code{"ess"}, \code{"rhat"}, or \code{"percent"}.}
\item{overtitle}{Optional grouping header above the column title.}
\item{digits}{Optional column or formatting decimal precision (\code{NULL} uses adaptive Bayes factor formatting and 3 decimals for ordinary numeric columns).}
\item{scientific}{Logical controlling scientific notation (\code{x x 10^k}) for extreme Bayes factors.}
\item{align}{Optional column alignment (\code{"left"} or \code{"right"}).}
\item{interval}{Optional list describing interval semantics (\code{kind}, \code{probability}, \code{group}, \code{endpoint}).}
\item{bf}{Optional list describing Bayes factor semantics (\code{kind}, \code{direction}, \code{scale}).}
\item{visible}{Logical flag indicating whether the column is printed to the console.}
\item{id, component, subtitle}{Table or table-set identifier, component label, and optional subtitle.}
\item{data}{Plain \code{data.frame} storing full-precision unformatted column values.}
\item{columns}{List of \code{bt_column_spec()} objects or an equivalent column specification data frame.}
\item{rows}{Plain \code{data.frame} of row metadata aligned to \code{data}, including \code{parameter} and optional \code{id}, \code{component}, \code{label}, and \code{role}.}
\item{axes}{Optional plain \code{data.frame} of structured predictor-axis metadata linked by \code{row_id} or \code{row}.}
\item{cells}{Optional sparse \code{data.frame} of per-cell bounds (\code{bound_operator}), statuses, canonical \code{log_bf10}, and exact rational provenance (\code{prov_num}, \code{prov_den}).}
\item{footnotes, warnings}{Optional character vectors or lists of anchored note records (\code{text}, optional \code{row_ids}, \code{columns}, \code{symbol}, \code{code}).}
\item{metadata}{Optional plain serializable list of supplementary table or report metadata.}
\item{tables}{List of \code{bt_table} objects with distinct \code{id} values.}
\item{x}{A \code{bt_table} or \code{bt_table_set} object.}
\item{i, j}{Optional row and column selectors for \code{bt_table_subset()}.}
\item{na, na.print}{Replacement string for missing values during console formatting.}
\item{big.mark, decimal.mark}{Formatting separators for fixed-decimal output.}
\item{include_hidden_parameter}{Logical; include a hidden \code{parameter} column when formatting without row names.}
\item{row.names, quote, right, print.gap, max, optional, stringsAsFactors, deparse.level, ...}{Standard printing, coercion, and combining arguments.}
}
\value{
\code{bt_column_spec()} returns a normalized column specification list.
\code{bt_table()} and \code{bt_table_subset()} return a \code{bt_table} object.
\code{bt_table_set()} returns a \code{bt_table_set} object.
\code{bt_table_columns()}, \code{bt_table_rows()}, \code{bt_table_cells()}, and
\code{bt_table_axes()} return the corresponding normalized table metadata.
\code{bt_format_table()} returns a character data frame of formatted cells.
\code{as.data.frame()} returns a full-precision long \code{data.frame} with
leading \code{component} and \code{parameter} columns and companion
\code{*_bound_operator} columns whenever bounds are present.
\code{rbind.bt_table()} binds tables with identical statistical column schemas;
\code{rbind.bt_table_set()} raises a classed error.
}
