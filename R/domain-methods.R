# Only the receiving package knows the model. Every consumer re-exports
# the identical generic, so package attachment order cannot change dispatch.
#' Interpret ensemble inference and estimates
#'
#' Dispatch to the method that interprets the fitted model or ensemble.
#' The model package specifies the quantities it can interpret.
#'
#' @param object A fitted object with a registered method.
#' @param ... Additional arguments passed to the method.
#' @returns The interpretation supplied by the model method.
#' @seealso [summary_models()], [plot_models()]
interpret <- function(object, ...) UseMethod("interpret")
#' @rdname model_generics
#' @order 3
marginal_means <- function(object, ...) UseMethod("marginal_means")
#' Shared methods for fitted models
#'
#' Modelling packages register methods for their fitted objects. See the
#' method for the model class for its arguments and return value.
#'
#' @param object,x,model A fitted model or ensemble.
#' @param ... Additional arguments passed to the method.
#'
#' @details
#' `summary_models()` summarizes the models in an ensemble.
#' `log_lik()` extracts log likelihoods and `marginal_means()` computes
#' marginal means. `summary_R2()` summarizes how much variance the parts of a
#' model explain. `plot_diagnostic()` plots diagnostics.
#' `dffits()` measures the influence of observations on fitted values.
#' Its default method calls [stats::dffits()].
#'
#' @returns A model summary, log likelihoods, marginal means, a diagnostic
#' plot or influence measures, depending on the generic and model class.
#' @seealso [interpret()], [plot_models()], [covratio()]
#' @name model_generics
#' @aliases summary_models
#' @rdname model_generics
#' @order 1
summary_models <- function(object, ...) UseMethod("summary_models")
#' @rdname model_generics
#' @order 6
summary_R2 <- function(object, ...) UseMethod("summary_R2")
#' @rdname model_generics
#' @order 2
log_lik <- function(object, ...) UseMethod("log_lik")
#' @rdname model_generics
#' @order 5
dffits <- function(model, ...) UseMethod("dffits")
#' Dispatch diagnostics to fitted models
#'
#' The package implementing a model supplies its methods. Use the same
#' generic for all supported classes regardless of attachment order.
#' The model packages document target choices and return types.
#'
#' @param x,model,fit A model with the corresponding registered method.
#' @param ... Arguments passed to the method.
#'
#' @details
#' Use `covratio()` for covariance ratios. The default method calls
#' [stats::covratio()]. The diagnostic methods cover densities, traces
#' and autocorrelations. See [plot_diagnostic()] for general diagnostic plots.
#'
#' @returns The result of the method, such as a diagnostic plot or table,
#' or the covariance ratios for the default method of `covratio()`.
#' @seealso [dffits()]
#' @name domain-methods
#' @aliases covratio
#' @rdname domain-methods
#' @order 1
covratio <- function(model, ...) UseMethod("covratio")
#' Plot estimates from models
#'
#' Compare models using the plot method registered for the fitted object.
#' See that method for the available parameters and display options.
#'
#' @param x A fitted model or ensemble with a registered method.
#' @param ... Additional arguments passed to the method.
#' @returns The plot output of the model method.
#' @seealso [summary_models()], [interpret()]
plot_models <- function(x, ...) UseMethod("plot_models")
#' @rdname model_generics
#' @order 4
plot_diagnostic <- function(x, ...) UseMethod("plot_diagnostic")
#' @rdname domain-methods
#' @order 3
plot_diagnostic_density <- function(x, ...) UseMethod("plot_diagnostic_density")
#' @rdname domain-methods
#' @order 4
plot_diagnostic_trace <- function(x, ...) UseMethod("plot_diagnostic_trace")
#' @rdname domain-methods
#' @order 5
plot_diagnostic_autocorrelation <- function(x, ...) UseMethod("plot_diagnostic_autocorrelation")
#' @rdname domain-methods
#' @order 6
diagnostics <- function(fit, ...) UseMethod("diagnostics")
#' @rdname domain-methods
#' @order 7
diagnostics_density <- function(fit, ...) UseMethod("diagnostics_density")
#' @rdname domain-methods
#' @order 8
diagnostics_trace <- function(fit, ...) UseMethod("diagnostics_trace")
#' @rdname domain-methods
#' @order 9
diagnostics_autocorrelation <- function(fit, ...) UseMethod("diagnostics_autocorrelation")

summary_R2.default <- function(object, ...) {
  stop(errorCondition("Supply a fitted model of a package with a method for summary_R2().", class = "bt_error", call = NULL))
}

# Keep ordinary regression diagnostics available when this package is attached.
#' @rdname model_generics
#' @order 6
dffits.default <- function(model, ...) stats::dffits(model, ...)
#' @rdname domain-methods
#' @order 2
covratio.default <- function(model, ...) stats::covratio(model, ...)
