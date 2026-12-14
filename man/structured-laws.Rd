\name{prior_ordered}
\alias{prior_ordered}
\alias{prior_regularized}
\alias{bt_expand_priors}
\alias{bt_structured_rng}
\alias{bt_structured_draws}
\title{Ordered effects and shared shrinkage priors}
\description{
Bind a monotone factor or a group of regularized coefficients to a training
design. Prior simulation and JAGS compilation share the fitted contrast
groups, allocation owners and coefficient ordering.
}
\usage{
prior_ordered(total, allocation = NULL, contrast = "cumulative",
  id = NULL, prior_weights = 1)
prior_regularized(family, scale, terms = NULL, slab_scale = NULL,
  slab_df = 4, contrast = NULL)
bt_expand_priors(design, priors)
bt_structured_rng(design, priors, n, nulls = list())
bt_structured_draws(fit, term,
  quantity = c("coefficients", "levels", "total", "allocation"),
  conditional = FALSE)
}
\arguments{
\item{total}{A scalar law for the total effect. A point law is allowed.}
\item{allocation}{A vector of nonnegative fractions summing to one, or
\code{list(alpha = ...)} with one positive Dirichlet concentration per
increment. The default uses a flat Dirichlet.}
\item{contrast}{The matching fitted contrast. Ordered effects support
\code{"cumulative"} and \code{"cumulative_levels"}. For regularization,
\code{NULL} uses the design coding.}
\item{id}{Optional allocation ID for sharing across terms and slices
on the same ordered axis.}
\item{prior_weights}{Positive model weight for the ordered alternative.}
\item{family}{One of \code{"ridge"}, \code{"lasso"} and \code{"horseshoe"}.}
\item{scale}{A positive numeric global scale or a continuous law on positive values.}
\item{terms}{Names of non-intercept terms sharing a global scale. A named
group without an explicit term list selects unassigned slopes.}
\item{slab_scale, slab_df}{For the regularized horseshoe, positive slab
scale and degrees of freedom. Leave the scale unset for a classical horseshoe.}
\item{design}{A fitted predictor design from \code{\link{bt_design}}.}
\item{priors}{Named priors per coordinate, term or regularization group.}
\item{n}{Positive number of prior draws.}
\item{nulls}{Optional named null priors for complete gated terms.
For ordered terms use a point at zero. A regularized alternative and a
regularized null own separate global and local scales even when their
declarations are the same.}
\item{fit}{A current model fit.}
\item{term}{A term label in the fitted design. Prefix terms in the log
standard deviation design with \code{"scale:"}.}
\item{quantity}{Request fitted coordinates, factor cells, ordered totals or
allocation fractions. Totals and fractions require an ordered term.}
\item{conditional}{Keep draws with the named term's inclusion gate open.}
}
\details{
With cumulative coding the first level is zero. With cumulative-levels coding
each level receives an increment, including the first. Each increment is the
product of the signed total and a simplex fraction. A term can have one ordered
axis crossed with other predictors. Location and log-scale regressions
have separate scale and allocation owners even when their terms have
identical names. Allocation draws remain defined when
the inclusion gate is closed.

Centered factors share a local scale across their exchangeable coordinates.
Treatment and independent coding give one unit per coordinate, including
separate slices crossed with centered factors. A ridge unit has Gaussian
coefficients with the global standard deviation. Group lasso multiplies that
scale by the square root of a Gamma variable with shape \eqn{(d+1)/2} for
unit dimension \eqn{d} and rate one half. A horseshoe uses a half-Cauchy
local multiplier. A finite slab combines the product and slab scales by
adding their inverse variances.
}
\value{
The constructors return structured declarations. \code{bt_expand_priors()}
returns a named coordinate list. \code{bt_structured_rng()} returns a
\code{bt_draws} population of the structured terms and their monitored
owners. \code{bt_structured_draws()} returns a matrix in retained row order.
}
\examples{
d <- bt_design(~g, data.frame(g = ordered(letters[1:3])), contrast = "cumulative")
p <- prior_ordered(prior("normal", list(0, .5)))
simulated <- bt_structured_rng(d, list(g = p), n = 10L)
as.matrix(simulated)
}
