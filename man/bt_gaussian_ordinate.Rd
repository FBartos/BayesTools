\name{bt_gaussian_ordinate}
\alias{bt_gaussian_ordinate}
\alias{bt_gaussian_inclusion}
\title{Posterior densities and inclusion odds with integrated coefficients}
\description{
Estimate the posterior density of a linear combination of the coefficients of a
Gaussian or generalized linear regression. The other coefficients and the group effects are
integrated analytically in every draw, so that the estimate remains accurate in
the tails of the posterior, where a kernel density estimate has few draws.
\code{bt_gaussian_inclusion()} estimates the posterior log odds of the inclusion of
every gated term in the same way, also when all draws include or exclude the term.
}
\usage{
bt_gaussian_ordinate(fit, likelihood, weights, at, conditional = TRUE,
  sd = NULL, loadings = NULL, effects = NULL, offset = NULL,
  fixed = NULL, coefficients = NULL, multiplied = FALSE,
  seed = NULL, nodes = 80L, row_sd = NULL,
  event = NULL)

bt_gaussian_inclusion(fit, likelihood, sd = NULL, loadings = NULL,
  effects = NULL, offset = NULL, fixed = NULL, coefficients = NULL,
  seed = NULL, nodes = 80L, row_sd = NULL)
}
\arguments{
\item{fit}{a fitted \code{\link{bt_regression}()} model.}
\item{likelihood}{the \code{\link{bt_gaussian}()} or \code{\link{bt_latent_gaussian}()}
record of its data, or a Gaussian \code{\link{bt_rows}()} record for the coefficients of its mean.}
\item{weights}{weights of the contrast, named by the coefficients of the design.}
\item{at}{points at which to evaluate the density.}
\item{conditional}{\code{TRUE} for the density given the inclusion of at least one
term of the contrast, \code{FALSE} for that of the continuous part among all
models.}
\item{event}{optional groups of the contrast. The density is then given the
inclusion of at least one of them instead of any term of the contrast.}
\item{sd}{residual SD of every draw, by default the one that the model declares. For \code{\link{bt_rows}()}, the unit of
the \code{loadings}, by default one.}
\item{loadings}{covariance loadings of every draw, as in
\code{\link{bt_gaussian_loglik}()}.}
\item{effects}{draws of the innovations of all group effects of a \code{\link{bt_latent_gaussian}()} model, in
the order of the \code{effects} of its likelihood.}
\item{offset}{optional matrix with a row per draw and a column per observation, for
example the sampled group effects of a Gaussian likelihood without random terms.}
\item{fixed}{optional matrix with a row per draw and a named column for every
coefficient that is not its coordinate, such as those of an R-squared budget. They
stay at these values and cannot be part of the contrast or of a g prior.}
\item{coefficients}{optional named list with the multiplier of every coefficient
that is a multiple of its coordinate, as in \code{\link{bt_gaussian_sampler}()}. A
model that declares its own coefficients needs it.}
\item{multiplied}{\code{TRUE} for a contrast of the products of the coefficients with
their multipliers, such as slopes in units of the response whose coefficients are in units
of the residual SD. \code{\link{bt_effect_probability}()} computes its prior density. A contrast
that can be a constant times a parameter has no such density and is refused.}
\item{seed}{optional seed that leaves the random numbers of the session unchanged.}
\item{nodes}{number of quadrature nodes for a prior that is not a mixture of Normal
priors.}
\item{row_sd}{for \code{\link{bt_rows}()}, a matrix with the residual SD of every
observation (columns) in every draw (rows).}
}
\details{
A coefficient has a Normal prior given the recorded scales when its own prior is
Normal, or when it belongs to a ridge, lasso, horseshoe or g prior. A t, Cauchy or
Laplace prior is a mixture of Normal priors over a scale, which is drawn from its law
given the coefficient. All these coefficients are integrated together. The
likelihoods of \code{\link{bt_latent_gaussian}()} are Gaussian given their latent
variables, which are drawn given the linear predictor. Coefficients with other priors, such as truncated ones, stay at their
values.

A contrast of one coefficient may have any prior density. Its Normal likelihood
given the draw is multiplied by the prior and normalized by quadrature.

The density is averaged over the inclusion of the terms of the contrast, at most six.
Every draw gives each of their combinations its conditional probability, which
includes combinations that the chain did not visit. The inclusion of all other terms
stays at its state in the draw.
}
\value{
\code{bt_gaussian_ordinate()} returns a list with the points \code{at}, the estimated
densities \code{values}, their relative Monte Carlo errors \code{relative_mcse}, the
largest share of one draw in an estimate \code{max_weight_share}, the error of the
quadrature \code{quadrature_relative_change}, the posterior probability of the
condition \code{event}, and the number of \code{draws}. A contrast without such a
density raises a \code{BayesTools_ordinate_unavailable} error. A \code{bt_ordinate_error}
reports a condition without posterior probability and a point where the density can be
infinite, such as the zero of a single coefficient with a horseshoe prior.

\code{bt_gaussian_inclusion()} returns a data frame with the \code{gate} of every term
that it covers, its posterior \code{log_odds}, the relative Monte Carlo error of the
odds \code{relative_mcse}, the error of the quadrature \code{quadrature_change} of the
log odds, and \code{max_weight_share}. They compare the own gate of the term, also in draws
where the total of a \code{\link{bt_gate_prior}()} is closed. The odds are missing when no draw could change the
state of the term, such as the only term of a prior that requires one.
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
