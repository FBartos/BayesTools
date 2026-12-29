\name{bridge_sampler}
\alias{bridge_sampler}
\alias{bf}
\alias{bayes_factor}
\alias{post_prob}
\alias{logml}
\alias{error_measures}
\alias{bt_bridge_error_measures}
\alias{bt_format_bf}
\alias{print.bt_bridge_result}
\alias{print.bt_bf}
\alias{print.bt_bf_repetitions}
\title{Report bridge estimates and compare log marginal likelihoods}
\description{Use fitted models, completed bridge results or natural log marginal likelihoods. Compare models on the same response and reference measure.}
\usage{
bridge_sampler(samples, ...)
logml(x, ...)
bf(x1, x2, log = FALSE, ...)
bayes_factor(x1, x2, log = FALSE, ...)
post_prob(x, ..., prior_prob = NULL, model_names = NULL)
error_measures(bridge_object, ...)
bt_bridge_error_measures(x)
bt_format_bf(values, digits = NULL, scientific = TRUE, log = FALSE,
  bound = NULL, na = "-", big.mark = "", decimal.mark = getOption("OutDec"),
  bound_provenance = NULL)
\method{print}{bt_bridge_result}(x, digits = NULL, ...)
\method{print}{bt_bf}(x, digits = NULL, scientific = TRUE, ...)
\method{print}{bt_bf_repetitions}(x, digits = NULL, scientific = TRUE, ...)
}
\arguments{
\item{samples}{A BayesTools fit with a joint likelihood supplied through the remaining arguments, a domain analysis or a completed bridge.}
\item{bridge_object}{A completed bridge record.}
\item{x, x1, x2}{Completed bridge, finite numeric log evidence or a supported domain analysis.
For \code{post_prob()}, each element of a numeric vector represents a distinct
model. A completed bridge record represents one model across repetitions. For uncertainty measures use a sampled bridge.}
\item{values}{Numeric vector of Bayes factor or log Bayes factor values to format.}
\item{digits}{Number of decimal places for printed values, or \code{NULL} (default) for adaptive linear Bayes factor formatting (3 decimals in \code{[1, 10)}, 2 in \code{[10, 100)}, 1 in \code{[100, 1000)}, integer in \code{[1000, 100000)}, reciprocal \code{1/m} below \code{1}, and 3 decimals on the log scale).}
\item{scientific}{Use \code{1.234 x 10^6} notation for linear magnitudes at least \code{1e5} and \code{1 / (1.234 x 10^6)} for nonzero linear values at most \code{1e-5}.}
\item{log}{Report or format on the natural log Bayes factor scale.}
\item{bound}{Optional character vector of bound operators such as \code{">"} or \code{"<"}.}
\item{na}{Replacement string for missing values.}
\item{big.mark}{Optional thousands separator for fixed-decimal formatting.}
\item{decimal.mark}{Decimal separator character (defaults to \code{getOption("OutDec")}).}
\item{bound_provenance}{Optional data frame with positive numeric \code{num} and \code{den} columns recording exact rational provenance (\code{values = num / den}) so outward bound rounding avoids floating-point jitter.}
\item{prior_prob}{One nonnegative weight per model. The default assigns equal mass.}
\item{model_names}{Optional names in comparison order.}
\item{...}{Arguments to \code{\link{bt_bridge}} for a BayesTools fit, additional models for posterior probabilities, or arguments of a domain method.}
}
\value{A bridge record, median log evidence, a Bayes factor object or normalized model probabilities. Repeated comparisons pair the repetitions in order. A shorter sequence is recycled with a warning. The error measures return per-repetition estimates of the coefficient of variation, squared relative error, percentage, log evidence Monte Carlo error and overlap.}
\examples{
post_prob(-10001,-10000,model_names=c("first","second"))
bf(-8,-10,log=TRUE)
}
