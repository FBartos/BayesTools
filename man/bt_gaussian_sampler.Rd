\name{bt_gaussian_sampler}
\alias{bt_gaussian_sampler}
\title{Sample the coefficients of a reduced Gaussian model jointly}
\description{
Declare a joint sampler of the coefficients, their inclusion, their prior
scales and the residual standard deviation of a regression with the
likelihood of \code{\link{bt_gaussian}}, \code{\link{bt_latent_gaussian}} or
\code{\link{bt_rows}}.
}
\usage{
bt_gaussian_sampler(model, coefficients = NULL, loadings = NULL,
                    budget = NULL, sd = NULL, sweeps = 1L, correlations = NULL,
                    program = NULL, predictor = NULL, positive = NULL)
}
\arguments{
\item{model}{A model compiled by \code{\link{bt_regression}} with a
\code{gaussian} argument.}
\item{coefficients}{Named list with the multiplier of each prior coordinate
outside the budget, a number or the name of the residual standard
deviation. For a linear predictor of \code{\link{bt_rows}()}, a coefficient can
also be the \code{"log(shape)"}, \code{"logit(zi)"} or \code{"log(nu - 1)"} of a
parameter with a prior of its own, as an intercept can. Coordinates that are not
listed keep their own samplers. By
default the multipliers declared with the priors.}
\item{loadings}{Standard deviations of random effects outside the budget, as
a list named by their prior IDs. Each is a list of the \code{rows} of the
matrices of loadings that are proportional to it, as in \code{list(g = 1:2)}
for a random term \code{g}, and of its \code{multiplier}, a number (1 by
default) or the name of the residual standard deviation.}
\item{budget}{An R-squared budget as a list of \code{r2}, \code{parts} and
\code{units}; see Details.}
\item{sd}{Prior ID of the residual standard deviation. It may be supplied
when it scales only the coefficients and loadings of the sampler. Binomial
and count models have none.}
\item{sweeps}{Number of joint updates per iteration.}
\item{correlations}{Random terms with a single correlation parameter, such as
\code{cs} and \code{ar} structures, named by the prior IDs of these
correlations. A correlation is accepted together with \code{sd} and all
standard deviations of its term. The gate that includes the correlations of a term, from
\code{\link{bt_correlation_factor}()}, can be another name.}
\item{program}{Optional \code{\link{bt_program}} of the model. It then keeps
\code{sd} out of the sampler when this scales anything else or has another
kind of prior.}
\item{predictor}{The parameter of a \code{\link{bt_rows}} likelihood whose linear
predictor this sampler updates.}
\item{positive}{Names of positive parameters of a \code{\link{bt_rows}}
likelihood without a predictor, such as \code{"phi"}, that this sampler draws
on the log scale. By default all of them with the \code{program} and none
without it. Those that share their prior coordinate with other parts of the
model, have a gate or a mixture prior, or a Beta prior with a shape below 0.5,
keep their own samplers.}
}
\value{
A declaration for \code{\link{bt_fit}}, supplied as
\code{samplers = list(gaussian = declaration)}. Its element \code{nodes}
names the JAGS nodes that the sampler updates, and \code{coefficients},
\code{loadings} and \code{correlations} the prior IDs that it accepted. A model in which it accepts
none signals an error of class \code{BayesTools_sampler_unavailable}.
}
\details{
Coefficients with an untruncated normal, t, Cauchy or Laplace prior, the
shrinkage priors of \code{\link{prior_regularized}()} without a slab,
\code{\link{prior_g}()} and centered factor priors are integrated out of the
likelihood while their gates and prior scales are drawn. The coefficients
then follow from their joint normal conditional distribution. A gated
coefficient needs a point null at zero. Other coefficients that are always
included and have a direct prior are updated one at a time. All remaining
coefficients keep their own samplers. A gated standard deviation of random
effects is usually updated here and its gate separately.

A budget has the prior ID \code{r2} of the full R-squared with an
untruncated beta prior, the prior IDs \code{parts} of its partition (one
gamma amount of rate one per unit, or the beta ratios of a stick-breaking
partition, one fewer than the units), and one list per unit in
\code{units}. Let \eqn{W = r/(1-r)} for the full R-squared \eqn{r}, and let
unit \eqn{j} receive the variance \eqn{v_j = W\phi_j} in units of the
residual variance \eqn{\sigma^2}, which is one for binomial and count models. A unit
has a fixed part, a random part, or both. Its list has the fields
\describe{
\item{\code{share}}{prior ID of the beta fraction of the fixed part, for a
unit with both parts.}
\item{\code{coefficients}}{prior IDs of the standard normal coordinates
\eqn{z} of the fixed part.}
\item{\code{columns}, \code{map}}{the design columns of the term and a
matrix \eqn{T} with one row per column, such that their coefficients are
\eqn{\sigma\sqrt{f}\,Tz/|z|} for the fixed variance \eqn{f}.}
\item{\code{kernel}}{\code{TRUE} when \eqn{f} is instead the prior variance of
a single coefficient \eqn{\sigma\sqrt{f}\,Tz}, whose coordinate \eqn{z} has a
normal or Laplace prior with mean zero and variance one. Several units may
then have the same gate.}
\item{\code{gate}}{inclusion key of the coordinates.}
\item{\code{fixed}}{\code{TRUE} for the fixed part of an excluded term,
which has no coordinates.}
\item{\code{random}}{inclusion keys of the random part, \code{TRUE} when it
is always present, or \code{FALSE} when it never is.}
\item{\code{rows}}{rows of the matrices of loadings, a list by random term,
that are proportional to the square root of the random variance.}
}

A closed gate removes a part of the budget from the likelihood and leaves
the prior of all variances unchanged. When the budget also has
\code{redistribute = TRUE}, the units with an included part divide the whole \eqn{W}
instead, in proportion to their shares, and the only included part of a unit has its whole
share. Coefficients whose prior variance is a
part of the budget are integrated out like those with their own priors. Given the other parts, any other fixed
part is drawn together with its gate and the direction of its coefficients from
fresh candidates weighted by the exact conditional density. The random parts
and the residual standard deviation have slice updates.

For a latent logistic or count likelihood with two or three nested random
intercepts, the budget can also declare \code{components}. Its \code{unit}
is the index of the random variance shared by the intercepts, its
\code{scale} the multiplier of their standard deviations and its
\code{weights} the prior IDs of the beta ratios of their uniform Dirichlet
partition, in the order of the random terms. With one sweep, no
redistribution and no joint gate weights, the sampler draws each variance
with its inclusion indicator, integrating over the group effects. The
intercepts must either all be compulsory or have independent inclusion
probabilities of one half. For one random intercept and one slope, the
slope unit may instead have \code{weights = character()} and a gate with
prior probability one half. Its loading row keeps the current correlation
when the variance and gate change.

For a negative binomial model with one of the nested intercepts per
observation, \code{components} can include \code{observation = TRUE}.
With an inverse gamma shape prior and a normal intercept on the predictor
scale, a Metropolis step exchanges variance between the observation effect
and the reciprocal shape, allowing its indicator to change. The likelihood
includes the proposed intercept and observation effects.

Extending a fit with these component updates or reusing its sampler
plan requires a version of BayesTools that supports the updates. Older
versions cannot sample the component weights or indicators in that plan.

In a Bernoulli regression without inclusion indicators, with one random
intercept, a direct normal prior on the intercept and one coefficient
per fixed budget unit, a joint Metropolis step uses the Gaussian
likelihood with group effects integrated out. The step that rescales
the budget also moves the intercept.

With one observation per random effect, data determine the residual variance
\eqn{\sigma^2}, the variance \eqn{\tau^2} of an exchangeable block and its
correlation \eqn{\rho} only through \eqn{\sigma^2 + \tau^2} and
\eqn{\tau^2\rho}. Each correlation therefore has a slice update along the curve
on which these two values and the coefficients are constant. A declaration that
does not reproduce the coefficients and loadings of the model stops the fit.
}
\seealso{\code{\link{bt_r2_orbit}} for budgets with other likelihoods.}
\examples{
d <- data.frame(x = rnorm(30), z = rnorm(30))
design <- bt_design(~ x + z, d)
model <- bt_regression(design, character(), list(),
  list(intercept = prior("normal", list(0, 2)), slopes = prior_g(sigma = 1)),
  nulls = list(x = prior("point", list(0)), z = prior("point", list(0))),
  gaussian = list(likelihood = bt_gaussian(design, d$x + rnorm(30)), sd = "1"))
joint <- bt_gaussian_sampler(model)
joint$nodes
}
