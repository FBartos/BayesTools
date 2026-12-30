\name{bt_shape_ordinate}
\alias{bt_shape_ordinate}
\title{Posterior density of the shape of a likelihood}
\description{
Estimate the posterior density of the shape of a negative binomial or Student-t
likelihood at given points by averaging the conditional densities given the
linear predictor and scale of each draw.
}
\usage{
bt_shape_ordinate(likelihood, linear, shape, prior, at, sd = NULL, chain = NULL,
  max_draws = 2000L)
}
\arguments{
\item{likelihood}{A \code{\link{bt_latent_gaussian}()} record of the data.}
\item{linear}{The linear predictor with any offset and group effects: one row per
observation and one column per draw.}
\item{shape}{The posterior draws of the shape. They place the quadrature nodes.}
\item{prior}{The \code{\link{prior}()} law of the shape.}
\item{at}{Positive points at which to evaluate the density.}
\item{sd}{The scale of Student-t errors, one value or one per draw.}
\item{chain}{The chain of each draw, for the Monte Carlo error. By default, all draws are from one chain.}
\item{max_draws}{The largest number of draws to use. More draws are thinned evenly.}
}
\details{
Given the linear predictor and the scale, the density of the shape is proportional to
its prior times the likelihood. Gauss-Legendre rules on the log scale, between
quantiles of the draws and representable quantiles of the prior, integrate this product. Beyond them the
likelihood is taken as constant, which holds for large shapes, where the likelihood
approaches its Poisson or normal limit.

If the prior density diverges at a finite endpoint, the rule can miss
prior mass and overestimate the posterior density. Inspect
\code{quadrature_relative_change} for sensitivity to the number of nodes.
}
\value{
A list with the points \code{at}, the densities \code{values}, the average
normalized likelihood \code{ratio}, the relative Monte Carlo error \code{relative_mcse}, the largest
contribution of one draw \code{max_weight_share}, the relative change with half of the
quadrature nodes \code{quadrature_relative_change} and the number of \code{draws}.
Where the prior density is positive and finite, \code{ratio} is the posterior
density divided by the prior density. At zero or infinite prior density this
quotient is undefined. The function still returns the average likelihood
after dividing each draw's likelihood by its integral against the prior.
}
\seealso{\code{\link{bt_gaussian_ordinate}()} for regression coefficients.}
\examples{
y <- c(0, 3, 1, 8, 2, 0, 5, 1)
likelihood <- bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, "negbinomial")
# draws of the log mean and of the shape
linear <- matrix(rnorm(200, .9, .3), 8, 200, byrow = TRUE)
shape <- exp(rnorm(200, .5, .6))
bt_shape_ordinate(likelihood, linear, shape, prior("invgamma", list(.4, .3)), c(1, 5))
}
