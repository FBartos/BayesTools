\name{domain-methods}
\alias{interpret}
\alias{marginal_means}
\alias{summary_models}
\alias{summary_R2}
\alias{log_lik}
\alias{dffits}
\alias{covratio}
\alias{plot_models}
\alias{plot_diagnostic}
\alias{plot_diagnostic_density}
\alias{plot_diagnostic_trace}
\alias{plot_diagnostic_autocorrelation}
\alias{diagnostics}
\alias{diagnostics_density}
\alias{diagnostics_trace}
\alias{diagnostics_autocorrelation}
\title{Dispatch to fitted domain models}
\description{The package implementing a model supplies its methods.
Use the same generic for all supported classes regardless of attachment order.
The individual model packages document target choices and return types.}
\usage{
interpret(object, ...)
marginal_means(object, ...)
summary_models(object, ...)
summary_R2(object, ...)
log_lik(object, ...)
dffits(model, ...)
covratio(model, ...)
plot_models(x, ...)
plot_diagnostic(x, ...)
plot_diagnostic_density(x, ...)
plot_diagnostic_trace(x, ...)
plot_diagnostic_autocorrelation(x, ...)
diagnostics(fit, ...)
diagnostics_density(fit, ...)
diagnostics_trace(fit, ...)
diagnostics_autocorrelation(fit, ...)
}
\arguments{
\item{x, model, object, fit}{A model with the corresponding registered method.}
\item{...}{Arguments passed to the domain method.}
}
\value{The domain result, such as a log likelihood matrix, model table
or diagnostic plot.}
