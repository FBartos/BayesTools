\name{bt_bridge_draws}
\alias{bt_bridge_draws}
\alias{bt_model_weights}
\alias{bt_summary}
\title{Evidence and summaries for declared posterior populations}
\description{
Evaluate a full joint log density on complete scalar chains, combine model
probabilities and summarize a weighted posterior without resampling.
}
\usage{
bt_bridge_draws(draws, log_target, ..., lower = NULL, upper = NULL,
  method = "normal", repetitions = 1L, maxiter = 10000L,
  cores = 1L, silent = TRUE, seed = NULL)

bt_model_weights(logml, prior_weight, status)

bt_summary(draws, probs = c(.025, .5, .975))
}
\arguments{
\item{draws}{A \code{bt_draws} or \code{bt_samples} object. Summaries also
accept \code{bt_ensemble}. Bridge input must consist of all rows of one
equally weighted population with one column per independent continuous
coordinate. Omit fixed and deterministic columns.}
\item{log_target}{Function of a named numeric vector. Return a scalar natural
log joint density including likelihood constants, normalized priors and
Jacobians for any transformations already applied to the supplied draws.
The engine accounts for its own transformations from the specified bounds.
An optional function attribute \code{bt_batch} receives a matrix with the
same columns and returns a vector of row scores.}
\item{...}{Additional arguments to the density function.}
\item{lower, upper}{Bounds in column order. Supply one per column or
\code{NULL} for a wholly unbounded side.}
\item{method}{Either \code{"normal"} or \code{"warp3"}.}
\item{repetitions}{Number of independent proposal batches.}
\item{maxiter}{Maximum iterations of the log evidence solver.}
\item{cores}{Worker count. More than one requests independent socket workers
and requires a serializable target.}
\item{silent}{Suppress progress messages.}
\item{seed}{Optional local seed.}
\item{logml}{Numeric vector of log evidences in model order.}
\item{prior_weight}{Nonnegative prior masses in the same order.}
\item{status}{One of \code{"sampled"}, \code{"exact"}, \code{"failed"} or
\code{"excluded"} per model. Failed and excluded models require zero prior
weight. An unavailable positive-weight component raises \code{bt_missing_evidence}.}
\item{probs}{Distinct empirical quantile probabilities.}
}
\value{
\code{bt_bridge_draws} returns the same evidence record as \code{\link{bt_bridge}}.
\code{bt_model_weights} returns posterior probabilities in input order.
\code{bt_summary} returns a data frame of means, population SDs and inverse
empirical CDF quantiles. A positive mass at infinity gives infinite mean
and undefined SD. Condition explicitly before summarizing a quantity
undefined in some components.
}
\examples{
x <- bt_draws(cbind(theta = c(1, 2, 4)), log_weights = log(c(2, 3, 5)))
bt_summary(x)
bt_model_weights(c(-3, -2), c(1, 1), c("sampled", "exact"))
}
