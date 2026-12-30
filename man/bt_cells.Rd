\name{bt_cells}
\alias{bt_term_cells}
\alias{bt_grid_cells}
\alias{bt_format_cell}
\alias{bt_parse_cell}
\alias{bt_resolve_cell}
\title{Predictor-attached cell labels and structured cell resolution}
\description{
Construct structured predictor-axis metadata for regression terms and
marginal-means grids, format canonical predictor-attached labels (such as
\code{alloc[random]:ablat} or \code{alloc[dif: random]:ablat}), and parse or
resolve canonical and backward-compatible legacy cell selectors.
}
\usage{
bt_term_cells(design, term, keep_reference = FALSE)
bt_grid_cells(design, term, data = NULL)
bt_format_cell(cells, style = c("canonical", "table"))
bt_parse_cell(text)
bt_resolve_cell(selector, cells, aliases = TRUE)
}
\arguments{
\item{design}{A design object created by \code{\link{bt_design}}.}
\item{term}{Single character string naming a declared term in \code{design}.}
\item{keep_reference}{Logical; if \code{TRUE}, retain reference levels with \code{reference = TRUE}.}
\item{data}{Optional grid data frame (defaults to \code{\link{bt_grid}(design, term)}).}
\item{cells}{Structured cell metadata data frame with columns \code{row}, \code{axis}, \code{predictor}, \code{role}, and \code{level}.}
\item{style}{Output label format: \code{"canonical"} (colon-separated) or \code{"table"} (comma-separated).}
\item{text, selector}{Single character cell selector string.}
\item{aliases}{Logical; if \code{TRUE}, accept backward-compatible legacy trailing-bracket selectors in addition to canonical predictor-attached selectors.}
}
\value{
\code{bt_term_cells()} and \code{bt_grid_cells()} return a list containing
canonical \code{labels}, structured \code{cells} metadata, \code{rows}
summaries, and the term contrast \code{block} or grid \code{data}.
\code{bt_format_cell()} returns a character vector of formatted cell labels.
\code{bt_parse_cell()} returns a parsed representation of attached and legacy
interpretations. \code{bt_resolve_cell()} returns the matched integer row index
or signals a classed \code{BayesTools_cell_error}.
}
