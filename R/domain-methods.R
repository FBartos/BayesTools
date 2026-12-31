# Only the receiving package knows the model. Every consumer re-exports
# the identical generic, so package attachment order cannot change dispatch.
interpret <- function(object, ...) UseMethod("interpret")
marginal_means <- function(object, ...) UseMethod("marginal_means")
summary_models <- function(object, ...) UseMethod("summary_models")
summary_R2 <- function(object, ...) UseMethod("summary_R2")
log_lik <- function(object, ...) UseMethod("log_lik")
dffits <- function(model, ...) UseMethod("dffits")
covratio <- function(model, ...) UseMethod("covratio")
plot_models <- function(x, ...) UseMethod("plot_models")
plot_diagnostic <- function(x, ...) UseMethod("plot_diagnostic")
plot_diagnostic_density <- function(x, ...) UseMethod("plot_diagnostic_density")
plot_diagnostic_trace <- function(x, ...) UseMethod("plot_diagnostic_trace")
plot_diagnostic_autocorrelation <- function(x, ...) UseMethod("plot_diagnostic_autocorrelation")
diagnostics <- function(fit, ...) UseMethod("diagnostics")
diagnostics_density <- function(fit, ...) UseMethod("diagnostics_density")
diagnostics_trace <- function(fit, ...) UseMethod("diagnostics_trace")
diagnostics_autocorrelation <- function(fit, ...) UseMethod("diagnostics_autocorrelation")

# Keep ordinary regression diagnostics available when this package is attached.
dffits.default <- function(model, ...) stats::dffits(model, ...)
covratio.default <- function(model, ...) stats::covratio(model, ...)
