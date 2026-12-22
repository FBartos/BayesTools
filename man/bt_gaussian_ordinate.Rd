\name{bt_gaussian_ordinate}
\alias{bt_gaussian_ordinate}
\title{Posterior density of a contrast with integrated coefficients}
\description{
Estimate the posterior density of a linear combination of the coefficients of a
Gaussian or binomial regression. The other coefficients and the group effects are
integrated analytically in every draw, so that the estimate remains accurate in
the tails of the posterior, where a kernel density estimate has few draws.
}
\usage{
bt_gaussian_ordinate(fit, likelihood, weights, at, conditional = TRUE,
  sd = NULL, loadings = NULL, effects = NULL, offset = NULL,
  fixed = NULL, seed = NULL, nodes = 80L)
}
\arguments{
\item{fit}{a fitted \code{\link{bt_regression}()} model.}
\item{likelihood}{the \code{\link{bt_gaussian}()} or \code{\link{bt_binomial}()}
record of its data.}
\item{weights}{weights of the contrast, named by the coefficients of the design.}
\item{at}{points at which to evaluate the density.}
\item{conditional}{\code{TRUE} for the density given the inclusion of at least one
term of the contrast, \code{FALSE} for that of the continuous part among all draws,
or a logical vector that selects draws.}
\item{sd}{residual SD of every draw, by default the parameter \code{sigma}.}
\item{loadings}{covariance loadings of every draw, as in
\code{\link{bt_gaussian_loglik}()}.}
\item{effects}{draws of the innovations of all group effects of a binomial model, in
the order of the \code{effects} of its likelihood.}
\item{offset}{optional matrix with a row per draw and a column per observation, for
example the sampled group effects of a Gaussian likelihood without random terms.}
\item{fixed}{optional matrix with a row per draw and a named column for every
coefficient that is not its coordinate, such as those of an R-squared budget. They
stay at these values and cannot be part of the contrast.}
\item{seed}{optional seed that leaves the random numbers of the session unchanged.}
\item{nodes}{number of quadrature nodes for a prior that is not a mixture of Normal
priors.}
}
\details{
A coefficient has a Normal prior given the recorded scales when its own prior is
Normal, or when it belongs to a ridge, lasso, horseshoe or g prior. A t, Cauchy or
Laplace prior is a mixture of Normal priors over a scale, which is drawn from its law
given the coefficient. All these coefficients are integrated together. A binomial
likelihood is Gaussian given Polya-Gamma weights, which are drawn given the linear
predictor. Coefficients with other priors, such as truncated ones, stay at their
values.

A contrast of one coefficient may have any prior density. Its Normal likelihood
given the draw is multiplied by the prior and normalized by quadrature.
}
\value{
The result of \code{\link{bt_ordinate}()}, with estimated densities in \code{values},
their relative Monte Carlo errors in \code{relative_mcse}, the error of the
quadrature in \code{quadrature_relative_change}, and the share of the selected draws
in \code{event}. A contrast without such a density raises a
\code{BayesTools_ordinate_unavailable} error.
}
\seealso{\code{\link{bt_ordinate}()} for other conditional densities.}
\examples{
data <- data.frame(x = c(-1, 0, 1, -1, 0, 1))
design <- bt_design(~ x, data)
likelihood <- bt_gaussian(design, c(.1, .4, 1.2, -.6, .3, .2))
laws <- list(prior("normal", list(0, 1)), prior("t", list(0, .5, 3)))
model <- bt_regression(design, character(), list(),
  c(setNames(laws, design$ids), list(sigma = prior("normal", list(0, 1), list(0, Inf)))),
  gaussian = list(likelihood = likelihood))
fit <- bt_fit(model, chains = 2, sample = 500, burnin = 200, adapt = 200, seed = 1)
weights <- setNames(1, design$ids[2])
posterior <- bt_gaussian_ordinate(fit, likelihood, weights, 0, seed = 1)$values
# The Bayes factor in favor of a zero slope
posterior / bt_linear_density(model, weights, 0)$density
}
