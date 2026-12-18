\name{bridge_sampler}
\alias{bridge_sampler}
\alias{bf}
\alias{bayes_factor}
\alias{post_prob}
\alias{logml}
\alias{error_measures}
\alias{bt_bridge_error_measures}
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
}
\arguments{
\item{samples}{A BayesTools fit with a joint likelihood supplied through the remaining arguments, a domain analysis or a completed bridge.}
\item{bridge_object}{A completed bridge record.}
\item{x, x1, x2}{Completed bridge, finite numeric log evidence or a supported domain analysis.
For \code{post_prob()}, each element of a numeric vector represents a distinct
model. A completed bridge record represents one model across repetitions. For uncertainty measures use a sampled bridge.}
\item{log}{Report the natural log Bayes factor.}
\item{prior_prob}{One nonnegative weight per model. The default assigns equal mass.}
\item{model_names}{Optional names in comparison order.}
\item{...}{Arguments to \code{\link{bt_bridge}} for a BayesTools fit, additional models for posterior probabilities, or arguments of a domain method.}
}
\value{A bridge record, median log evidence, a Bayes factor object or normalized model probabilities. Repeated comparisons pair the repetitions in order. A shorter sequence is recycled with a warning. The error measures return per-repetition estimates of the coefficient of variation, squared relative error, percentage, log evidence Monte Carlo error and overlap.}
\examples{
post_prob(-10001,-10000,model_names=c("first","second"))
bf(-8,-10,log=TRUE)
}
