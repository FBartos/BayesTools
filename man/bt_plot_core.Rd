\name{bt_plot_core}
\alias{bt_pretty_axes}
\alias{bt_transform_support}
\alias{bt_distribution_range}
\alias{bt_law_range}
\alias{bt_resolve_ycap}
\alias{bt_clip_cue4}
\alias{bt_clip_curve_x}
\alias{bt_transform_poles}
\alias{bt_palette}
\alias{bt_plot_spec}
\alias{as_bt_plot_spec}
\alias{bt_resolve_layout}
\alias{combine_plots}
\alias{bt_plot_collection}
\alias{theme_bayestools}
\alias{bt_device_state}
\alias{bt_draw_plot.bt_plot_spec}
\alias{bt_draw_plot.bt_plot_collection}
\alias{print.bt_plot_spec}
\alias{plot.bt_plot_spec}
\alias{print.bt_plot_collection}
\alias{plot.bt_plot_collection}
\title{Declarative plotting core, range engine, and unified renderers}
\description{
Plain-data plotting specification (\code{bt_plot_spec}), range-enclosing pretty
axes (\code{bt_pretty_axes}), calibrated distribution range and two-regime y-cap
primitives, multi-trace composition (\code{combine_plots}), multi-panel
collections (\code{bt_plot_collection}), and unified Base R and \pkg{ggplot2}
renderers with floating enclosing axes (\code{theme_bayestools}).
}
\usage{
bt_pretty_axes(range, n = 5L, support = c(-Inf, Inf), include_zero = FALSE,
  enclose = TRUE)

bt_transform_support(support, transform = "identity")

bt_distribution_range(q_fn = NULL, draws = NULL, weights = NULL,
  atoms = numeric(0), support = c(-Inf, Inf), coverage = 0.999,
  tail_iqr = 4, atom_mask = NULL)

bt_law_range(law, coverage = 0.999, tail_iqr = 4)

bt_resolve_ycap(curves, poles = NULL, max_width_frac = 0.02,
  max_excess_mass = 0.01, tower_ratio = 10, pole_headroom = 1.25,
  y_cap = "auto", x_limits = NULL, central_x = NULL)

bt_clip_cue4(curves, cap_height, fade_frac = 0.12, y_floor = 0)

bt_clip_curve_x(curves, x_limits)
bt_transform_poles(law, transform = "identity")

bt_palette(n, kind = c("categorical", "continuous", "model"))

bt_plot_spec(kind, layers, axes = list(), metadata = list(),
  id = NULL, title = NULL, legend = NULL, clipping = NULL, layout = NULL)

as_bt_plot_spec(x, ...)

bt_resolve_layout(spec, xlim = NULL, ylim = NULL, ylim2 = NULL,
  y_cap = "auto", coverage = NULL, tail_iqr = 4,
  x_range = c("union", "posterior"), legend = NULL)

combine_plots(..., x_range = "union", y_cap = "auto",
  xlim = NULL, ylim = NULL, ylim2 = NULL, labels = NULL)

bt_plot_collection(panels, title = NULL, ids = NULL)

theme_bayestools(base_size = 11, base_family = "",
  legend_position = "bottom", ...)

bt_device_state()

\method{bt_draw_plot}{bt_plot_spec}(data, plot_type = "base", ...,
  add = FALSE, xlim = NULL, ylim = NULL, ylim2 = NULL,
  main = NULL, xlab = NULL, ylab = NULL, ylab2 = NULL, par_name = NULL,
  col = NULL, lty = NULL, lwd = NULL, pch = 21, bg = "grey70",
  cex = 1, cex.axis = NULL, cex.lab = NULL, cex.main = NULL,
  las = 1, bty = "n", legend = NULL, legend_position = NULL,
  legend_title = NULL, legend_labels = NULL, dots_prior = NULL,
  y_cap = "auto", coverage = NULL, tail_iqr = NULL,
  x_range = NULL, theme = NULL, frame = c("floating", "box", "none"))

\method{bt_draw_plot}{bt_plot_collection}(data, plot_type = "base", ...)

\method{print}{bt_plot_spec}(x, ...)

\method{plot}{bt_plot_spec}(x, plot_type = "base", ...)

\method{print}{bt_plot_collection}(x, ...)

\method{plot}{bt_plot_collection}(x, plot_type = "base", ...)
}
\arguments{
\item{range}{Numeric length-two data range.}
\item{n}{Target tick count or palette size.}
\item{support}{Numeric length-two mathematical support bounds.}
\item{include_zero}{Logical; force zero into the axis range.}
\item{enclose}{Logical; if \code{TRUE} (default), expand ticks to strictly enclose \code{range}; if \code{FALSE}, choose nice interior ticks inside \code{range} while preserving exact limits.}
\item{transform}{Character transformation name.}
\item{q_fn}{Optional quantile function taking a probability vector.}
\item{draws}{Optional numeric vector of posterior draws.}
\item{weights}{Optional nonnegative weights matching \code{draws}.}
\item{atoms}{Optional numeric vector of declared structural point-mass locations.}
\item{atom_mask}{Optional logical vector marking structural atom draws in \code{draws}.}
\item{coverage}{Target central coverage before half-IQR tail capping.}
\item{tail_iqr}{Positive half-IQR tail multiplier (default \code{4}).}
\item{law}{A \code{bt_law} object.}
\item{curves}{Data frame with numeric columns \code{x}, \code{y}, and character \code{group}.}
\item{poles}{Optional data frame of declared density singularities (\code{x}, \code{side}, \code{kind}).}
\item{max_width_frac, max_excess_mass, tower_ratio, pole_headroom}{Two-regime y-cap thresholds.}
\item{y_cap}{\code{"auto"}, \code{FALSE}, or a positive numeric cap height.}
\item{x_limits}{Optional visible horizontal range.}
\item{central_x}{Optional named list with the 25\% and 75\% quantiles of each group. The default computes them from the curves.}
\item{y_floor}{The lower end of the vertical axis. \code{fade_frac} is a share of the height above it.}
\item{cap_height}{Numeric clipping height, or \code{NULL} for no clipping.}
\item{fade_frac}{Fraction of cap height rendered dotted near clipped exits.}
\item{kind}{Plot spec kind or palette family.}
\item{layers, axes, metadata, id, title, legend, clipping, layout}{Declarative \code{bt_plot_spec} fields.}
\item{spec, x, data}{A \code{bt_plot_spec}, \code{bt_plot_collection}, or coercible object.}
\item{xlim, ylim, ylim2}{Optional explicit horizontal, primary vertical, and secondary probability limits.}
\item{x_range}{Default x-window policy: \code{"union"} (default) or \code{"posterior"}.}
\item{labels}{Optional character labels for combined traces.}
\item{panels, ids}{List of child panels and optional stable machine-readable IDs.}
\item{base_size, base_family, legend_position}{Theme typography and legend placement.}
\item{plot_type}{Graphics backend: \code{"base"} or \code{"ggplot"}.}
\item{add}{Logical; overlay onto an active device or return ggplot layers.}
\item{main, xlab, ylab, ylab2, par_name}{Plot and axis titles.}
\item{col, lty, lwd, pch, bg, cex, cex.axis, cex.lab, cex.main, las, bty}{Graphical style overrides.}
\item{legend_title, legend_labels, dots_prior}{Legend and prior-layer style overrides.}
\item{theme}{Optional \pkg{ggplot2} theme replacing \code{theme_bayestools()}.}
\item{frame}{Axis frame style: \code{"floating"} (default), \code{"box"}, or \code{"none"}.}
\item{...}{Additional arguments passed to methods or theme elements.}
}
\value{
Axis definitions, range summaries, declarative \code{bt_plot_spec} or
\code{bt_plot_collection} records, or rendered \pkg{ggplot2} / base graphics output.
}
