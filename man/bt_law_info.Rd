\name{bt_law_info}
\alias{bt_law_info}
\alias{print.bt_law}
\alias{plot.bt_law}
\alias{lines.bt_law}
\alias{bt_prepare_plot.bt_law}
\title{Inspect, print, and plot prior laws}
\description{
Return structured metadata (family name, parameters, natural and effective
support, truncation status, declared density poles, and formatted labels) for
a \code{bt_law} object, and provide standard \code{print()}, \code{plot()},
\code{lines()}, and \code{bt_prepare_plot()} methods.
}
\usage{
bt_law_info(law, digits = 2L, show_contrast = TRUE)

\method{print}{bt_law}(x, digits = 2L, silent = FALSE, ...)

\method{bt_prepare_plot}{bt_law}(object, kind = "prior", n = 1000L, xlim = NULL,
  coverage = 0.999, tail_iqr = 4, transform = NULL, prior_range = NULL,
  n_points = NULL, ...)

\method{plot}{bt_law}(x, plot_type = "base", ..., as_data = FALSE,
  xlim = NULL, coverage = 0.999, tail_iqr = 4, n = 1000L,
  transform = NULL, prior_range = NULL, n_points = NULL)

\method{lines}{bt_law}(x, plot_type = "base", ..., as_data = FALSE, xlim = NULL,
  coverage = 0.999, tail_iqr = 4, n = 1000L,
  transform = NULL, prior_range = NULL, n_points = NULL)
}
\arguments{
\item{law, x, object}{A \code{bt_law} prior object.}
\item{digits}{Positive integer number of significant/decimal digits for formatting.}
\item{show_contrast}{Logical; include factor contrast prefix in formatted label.}
\item{silent}{Logical; suppress console printing when \code{TRUE}.}
\item{kind}{Plot kind; scalar laws support \code{"prior"}.}
\item{n, n_points}{Integer evaluation grid size (at least 16); \code{n_points} aliases \code{n}.}
\item{xlim}{Optional numeric length-two horizontal display limits.}
\item{coverage}{Target central coverage in \code{(0, 1)} before half-IQR tail capping.}
\item{tail_iqr}{Positive half-IQR tail multiplier (default \code{4}, mapping Cauchy(0, 1) to \code{[-4, 4]}).}
\item{transform}{Optional monotone display transform (e.g. \code{"exp"}, \code{"log"}, \code{"tanh"}, \code{"d_to_r"}).}
\item{prior_range}{Optional numeric length-two source-scale evaluation window.}
\item{plot_type}{Graphics backend: \code{"base"} or \code{"ggplot"}.}
\item{as_data}{Logical; return the resolved \code{bt_plot_spec} without drawing.}
\item{...}{Additional graphical arguments forwarded to \code{bt_draw_plot()}.}
}
\value{
\code{bt_law_info()} returns a named list describing the law; \code{bt_prepare_plot.bt_law()}
returns a resolved \code{bt_plot_spec}; \code{plot.bt_law()} returns a \code{ggplot}
object or invisibly returns the spec in base graphics.
}
