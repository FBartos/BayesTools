# Dispatch is owned here, panels and drawing remain with the domain.
bt_prepare_plot <- function(object, ...) UseMethod("bt_prepare_plot")
bt_draw_plot <- function(data, plot_type = "base", ...) UseMethod("bt_draw_plot")

bt_prepare_plot.default <- function(object, ...) {
  .model_stop("Load the domain package for this model before preparing its plot.", "BayesTools_plot_method")
}

bt_draw_plot.default <- function(data, plot_type = "base", ...) {
  .model_stop("Load the domain package for this panel before drawing it.", "BayesTools_plot_method")
}
