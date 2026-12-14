\name{bt_bridge}
\alias{bt_bridge}
\title{Estimate marginal likelihood from a fitted source and a joint likelihood}
\description{
Bind a single model's physical posterior coordinates to its normalized
scalar priors and a user-supplied log likelihood. Estimate its evidence
by bridge sampling or evaluate a fully fixed model exactly.
}
\usage{
bt_bridge(fit, log_likelihood, ..., method = "normal", repetitions = 1L,
  maxiter = 10000L, cores = 1L, silent = TRUE, seed = NULL, extra = NULL,
  integrated_auxiliary = character())
}
\arguments{
\item{fit}{A current \code{\link{bt_fit}()} result without inclusion gates.}
\item{log_likelihood}{A function of a named vector in the declared
parameterization, followed by any supplied arguments. Return one natural log
joint likelihood, including normalizing constants and omitting prior densities.}
\item{...}{Additional arguments passed to \code{log_likelihood}.}
\item{method}{Use \code{"normal"} or \code{"warp3"}.}
\item{repetitions}{Number of independent proposal sets.}
\item{maxiter}{Maximum iterations per bridge.}
\item{cores}{Number of workers for posterior evaluations. The default is one.}
\item{silent}{Suppress progress output.}
\item{seed}{Optional nonnegative integer for the upstream proposal generator.
A seeded call restores the caller's RNG state even if the callback fails.}
\item{extra}{Optional function of the full fitted draw matrix. For domain
models with additional stochastic coordinates, return a list containing
\code{values}, an aligned numeric matrix, and \code{laws}, a named list
of independent scalar priors in column order.}
\item{integrated_auxiliary}{Distinct IDs of declared auxiliary variables
integrated out in the supplied likelihood. That likelihood must include
the entire normalized prior integral over these variables. Their draws
and densities are omitted from the bridge.}
}
\details{
Chain halves are split within each chain by \pkg{bridgesampling}. The
fitted coefficient identifiers are passed to the likelihood, even if
the JAGS variables have different names. Fixed values remain in the
parameter vector but are absent from the continuous bridge. Include
every stochastic dimension used by the likelihood in the model's priors
or auxiliary declarations, or supply an explicit additional binding.
Derived coordinates and undisclosed priors cannot be inferred from JAGS
syntax. \code{integrated_auxiliary} cannot remove model coefficients.
A supplied function is responsible for preserving the fitted
target and any coordinate mapping. In particular, do not multiply
predictive deletion scores to approximate a correlated joint density.

For \code{\link{prior_ordered}()} models the bridge uses the total and
independent beta fractions of the remaining allocation, once per shared
simplex. For \code{\link{prior_regularized}()} it uses independent standard
Gaussian coefficients alongside the declared scales. The likelihood receives
the physical increments or regression coefficients in either case. Do not
supply the corresponding scale or allocation monitors through \code{extra}.
}
\value{
A list with \code{logml} (the median log evidence for repeated bridges),
\code{bridge} (upstream object or \code{NULL} for a fixed model),
\code{method}, \code{seed}, \code{integrated_auxiliary} and the fitted
\code{source} identifier. \code{success} indicates finite results.
For sampled bridges, \code{repetitions} reports one row per proposal set.
The \code{iteration_limit_exceeded} flag is true if any reported count,
including retries, exceeds \code{maxiter}, and missing if the counts
cannot establish this. Finite results remain available with a
\code{BayesTools_marglik_iteration_limit} warning. Non-finite results
raise \code{BayesTools_marglik_repetition_failure}. A rank-deficient
proposal sample raises \code{BayesTools_marglik_rank_deficiency}.
}
\examples{
model <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = 0.1),
                  list(mu = prior("normal", list(0, 1))))
fit <- bt_fit(model, chains = 2L, sample = 500L, burnin = 100L,
              adapt = 100L, seed = 31L)
score <- function(theta, y) dnorm(y, theta[["mu"]], 1, log = TRUE)
bt_bridge(fit, score, y = 0.1, seed = 41L)$logml
}
