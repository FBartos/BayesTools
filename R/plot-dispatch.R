# Dispatch is owned here, panels and drawing remain with the domain.
#' Prepare a detached domain plot and render it separately
#'
#' Dispatch on a model to prepare its domain panel without a
#' graphics device. Save or transfer the panel, then dispatch on the panel
#' to render it without the original model. Load the domain package in the
#' receiving session to register its methods.
#'
#' @param object A prior law, fitted model or supported derived quantity.
#' @param data The prepared domain panel.
#' @param plot_type Renderer selected by the domain method. For [bt_plot_spec()]
#'   use `"base"` or `"ggplot"`.
#' @param ... Domain-specific choices, such as a parameter or an axis label.
#'
#' @returns Preparation returns a serializable panel. Drawing produces base
#' graphics or returns the requested plot object. Unregistered object
#' classes signal `BayesTools_plot_method`.
#' @rdname bt_prepare_plot
bt_prepare_plot <- function(object, ...) UseMethod("bt_prepare_plot")
#' @rdname bt_prepare_plot
bt_draw_plot <- function(data, plot_type = "base", ...) UseMethod("bt_draw_plot")

#' @rdname bt_prepare_plot
bt_prepare_plot.default <- function(object, ...) {
  .model_stop("Load the domain package for this model before preparing its plot.", "BayesTools_plot_method")
}

#' @rdname bt_prepare_plot
bt_draw_plot.default <- function(data, plot_type = "base", ...) {
  .model_stop("Load the domain package for this panel before drawing it.", "BayesTools_plot_method")
}
