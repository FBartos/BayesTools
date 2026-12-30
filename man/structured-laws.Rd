\name{prior_ordered}
\alias{prior_ordered}
\alias{prior_regularized}
\alias{prior_g}
\alias{bt_expand_priors}
\alias{bt_structured_rng}
\alias{bt_structured_draws}
\alias{bt_ordered_contrast}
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
prior_g(g = prior("invgamma", list(1/2, 1/16)), terms = NULL,
  sigma = "sigma")
bt_expand_priors(design, priors)
bt_structured_rng(design, priors, n, nulls = list())
bt_structured_draws(fit, term,
  quantity = c("coefficients", "levels", "total", "allocation", "sd"),
  conditional = FALSE)
bt_ordered_contrast(unit, weights)
}
\arguments{
\item{total}{A scalar law for the total effect. A point law is allowed.}
\item{allocation}{A vector of nonnegative fractions summing to one, or
\code{list(alpha = ...)} with one positive Dirichlet concentration per
increment. The default uses a flat Dirichlet. An interaction of several ordered
factors takes a list of them named by factor, and the others are flat.}
\item{contrast}{The matching fitted contrast. Ordered effects support
\code{"cumulative"} and \code{"cumulative_levels"}. For regularization,
\code{NULL} uses the design coding.}
\item{id}{Optional allocation ID for sharing across terms and slices
on the same ordered axis. A character vector named by factor shares the allocations
of these factors only.}
\item{prior_weights}{Positive model weight for the ordered alternative.}
\item{family}{One of \code{"ridge"}, \code{"lasso"} and \code{"horseshoe"}.}
\item{scale}{A positive numeric global scale or a continuous law on positive values.}
\item{g}{A positive number or a continuous law on positive values.}
\item{sigma}{The unit of the coefficients: the name of the parameter with the
residual standard deviation, or a positive number for a model without one.
Use \code{1} for coefficients in the units of the linear predictor.}
\item{terms}{Names of non-intercept terms sharing a global scale or \eqn{g}. A named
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
\item{quantity}{Request fitted coordinates, factor cells, ordered totals,
allocation fractions, or the standard deviations of regularized coefficients,
which are zero while the gate is closed. Totals and fractions require an ordered term.}
\item{conditional}{Keep draws with the named term's inclusion gate open.}
\item{unit}{An ordered unit of a model, from \code{model$structured$units}.}
\item{weights}{Numeric weights named by coefficients.}
}
\details{
With cumulative coding the first level is zero. With cumulative-levels coding
each level receives an increment, including the first. Each increment is the
product of the signed total and a simplex fraction. In an interaction with a
polynomial, each of its columns has its own total. In an interaction of
several ordered factors, each of them has its own fractions, and an increment
is the total times the product of its fractions, as for \code{mo(a):mo(b)} in brms. Location and log-scale regressions
have separate scale and allocation owners even when their terms have
identical names. Allocation draws remain defined when
the inclusion gate is closed.

In an interaction of factors, the coordinates of a centered factor depend on
the order of its levels. Treatment and independent priors of such a term need
a normal law with mean zero, or any law that is symmetric about zero when the
centered factors have two levels. The same holds for a scalar \code{prior()} of
a term with a centered factor of more than two levels. Each
coordinate of a \code{bt_mixture()} has its own component, so a mixture is
accepted only for centered factors with two levels. \code{bt_expand_priors()} refuses
other laws and ordered priors with a \code{BayesTools_basis_dependent_prior}
condition. A flat \code{\link{prior_jeffreys}} is the same in every basis and is accepted.

Centered factors share a local scale across their exchangeable coordinates.
Treatment and independent coding give one unit per coordinate, including
separate slices crossed with centered factors. The columns of a polynomial
belong to one term and share a unit, within each of these coordinates. A ridge unit has Gaussian
coefficients with the global standard deviation. Group lasso multiplies that
scale by the square root of a Gamma variable with shape \eqn{(d+1)/2} for
unit dimension \eqn{d} and rate one half. A horseshoe uses a half-Cauchy
local multiplier. A finite slab combines the product and slab scales by
adding their inverse variances.

\code{prior_g()} gives the coefficients \eqn{\beta_S} of the terms that are
included the joint prior
\eqn{\beta_S \sim N(0, g\,(X_S'X_S/n)^{-1})}{beta_S ~ N(0, g (X_S'X_S/n)^-1)}
with centered columns \eqn{X_S}, times the square of \code{sigma}. Every combination of
included terms therefore has the prior of its own model, and neither the
units nor the location of a predictor matter. The default law of \eqn{g} is
the Zellner-Siow prior with scale \eqn{\sqrt{2}/4}. Because \eqn{g}
multiplies the inverse of \eqn{X_S'X_S/n}, the hyper-g prior with parameter
\eqn{a} is \code{prior("betaprime", list(1, a/2 - 1, 1/n))}, and its
hyper-g/n version has the scale 1 instead. The terms need
continuous predictors and linearly independent columns. A polynomial
\code{poly(x, k)} contributes \code{k} columns with one gate. Gated terms
need a point null at zero.
}
\value{
The constructors return structured declarations. \code{bt_expand_priors()}
returns a named coordinate list. \code{bt_structured_rng()} returns a
\code{bt_draws} population of the structured terms and their monitored
owners. \code{bt_structured_draws()} returns a matrix in retained row order.
\code{bt_ordered_contrast()} writes a contrast of the increments of an ordered
unit as \code{weights} of the fractions that it depends on, with these factors
in \code{unit$factors}. Without any of them, the contrast is that multiple of
the total.
}
\examples{
d <- bt_design(~g, data.frame(g = ordered(letters[1:3])), contrast = "cumulative")
p <- prior_ordered(prior("normal", list(0, .5)))
simulated <- bt_structured_rng(d, list(g = p), n = 10L)
as.matrix(simulated)
}
