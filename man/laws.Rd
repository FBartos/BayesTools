\name{laws}
\alias{prior}
\alias{prior_factor}
\alias{prior_jeffreys}
\alias{bt_law_jags}
\alias{bt_log_density}
\alias{bt_rng}
\alias{bt_cdf}
\alias{bt_quantile}
\alias{bt_tail_index}
\alias{bt_light_tails}
\alias{bt_zero_order}
\title{Declare and evaluate a scalar prior law}
\description{The invchi law takes scale and degrees of freedom. Its reciprocal square has Gamma shape df/2 and rate df times scale squared divided by two.
Use the same distribution, parameters and effective support for JAGS code,
log densities, random draws, cumulative probabilities and quantiles.
}
\usage{
prior(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
  prior_weights = 1)

prior_factor(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
  prior_weights = 1, contrast = "meandif")

prior_jeffreys(type = c("location", "scale", "gamma_shape"))

bt_law_jags(law, node)

bt_log_density(law, x)

bt_rng(law, n)

bt_cdf(law, x)

bt_quantile(law, p)

bt_tail_index(law, side = 0)

bt_light_tails(law)

bt_zero_order(law)
}
\arguments{
\item{distribution}{A distribution name from the list below.}
\item{parameters}{List of finite numeric scalars, either fully named or in the stated order.}
\item{truncation}{List of lower and upper limits. A single named bound
is enough for one-sided truncation. Limits intersect the natural support.}
\item{prior_weights}{Positive finite relative model weight. This does not
scale the density of the law.}
\item{contrast}{Factor coding, one of \code{"meandif"}, \code{"orthonormal"},
\code{"treatment"} (also \code{"dummy"}) or \code{"independent"}.}
\item{side}{\code{-1} or \code{1} for the negative or positive values only.}
\item{type}{Kind of the parameter: \code{"location"} for the density 1 on the
real line, \code{"scale"} for \eqn{1/\sigma} on the positive numbers, and
\code{"gamma_shape"} for \eqn{\sqrt{\psi_1(a) - 1/a}}, the Jeffreys prior of the
shape of a gamma variable given its mean.}
\item{law}{The result of \code{prior()}, \code{prior_factor()} or
\code{prior_jeffreys()}.}
\item{node}{A JAGS identifier, optionally with positive integer or identifier
indices, for example \code{"beta[2]"}.}
\item{x}{Numeric evaluation values without missing entries.}
\item{n}{Nonnegative integer number of draws.}
\item{p}{Numeric probabilities between zero and one, inclusive.}
}
\details{
The available distributions and their parameters are
\describe{
\item{\code{normal}}{\code{mean}, \code{sd}.}
\item{\code{t}}{\code{location}, \code{scale}, \code{df}. Also \code{"student-t"}.}
\item{\code{laplace}}{\code{location}, \code{scale}. The standard deviation
is the scale times \eqn{\sqrt{2}}. Also \code{"doubleexponential"}.}
\item{\code{cauchy}}{\code{location}, \code{scale}.}
\item{\code{moment}}{Mode distance, with optional named \code{order}
and \code{location}. Also \code{"pmom"}.}
\item{\code{invmoment}}{Mode distance and \code{df}, with optional
named \code{order} and \code{location}. Also \code{"pimom"} and
\code{"inverse-moment"}. A named \code{nu} can replace \code{df}.}
\item{\code{point}}{\code{location}. Also \code{"spike"}.}
\item{\code{gamma}}{\code{shape}, \code{rate}. A named \code{scale} can replace \code{rate}.}
\item{\code{invgamma}}{\code{shape}, \code{scale}. The reciprocal is gamma
with the same shape and rate equal to this scale. Also \code{"inverse-gamma"}.}
\item{\code{beta}}{\code{alpha}, \code{beta}.}
\item{\code{betaprime}}{\code{alpha}, \code{beta}, \code{scale}. The scale
times the odds of a beta variable.}
\item{\code{uniform}}{\code{lower}, \code{upper}. Also accepts \code{a}, \code{b}.}
\item{\code{exponential}}{\code{rate} or a named \code{scale}. Also \code{"exp"}.}
\item{\code{lognormal}}{\code{meanlog}, \code{sdlog}.}
}
Scales, shapes, rates and degrees of freedom must be positive. Continuous
truncation must retain at least \code{1e-8} of the original probability.
The log density uses the retained mass as its normalizer. At a point prior
it returns the log probability mass, zero at the declared point and
\code{-Inf} elsewhere. The CDF includes its right endpoint, and the zero and
one quantiles return the support endpoints.

Both nonlocal priors have zero density at their \code{location}
(default 0) and symmetric modes. Supply the distance from the center to
either mode as \code{mode} or use its absolute value as the first positional
argument. A negative mode denotes the same symmetric law. Alternatively
specify \code{tau} by name. For positive integer order \eqn{r} (default 1),
mode distance \eqn{m} and degrees of freedom \eqn{\nu}, the moment law uses
\eqn{\tau = m^2/(2r)} and the inverse-moment law uses
\eqn{\tau = m^2 ((\nu+1)/(2r))^{1/r}}.

With independent fair sign \eqn{S} and a unit-rate Gamma variate \eqn{G},
the centered moment variate is \eqn{S\sqrt{2\tau G}} with shape
\eqn{r + 1/2}. The inverse-moment variate is
\eqn{S\sqrt{\tau} G^{-1/(2r)}} with shape \eqn{\nu/(2r)}.
A truncation crossing the center assigns each sign its retained prior
probability, normalized across the two signs. Reserve the auxiliary
JAGS prefixes \code{bt_sign_}, \code{bt_radius_} and \code{bt_negative_}.

\code{prior_factor()} records the contrast of a factor term. Independent
normal and point coordinates support \code{"mnormal"} and \code{"mpoint"}.
For centered contrasts, \code{"mt"} uses location zero, positive scale and
degrees of freedom. \code{"mcauchy"} uses one degree of freedom.
The entire vector shares an inverse-chi scale with those parameters,
as in \code{\link{prior_regularized}()}. Thus a linear contrast with
weights \eqn{w} is Student distributed, with scale multiplied by
\eqn{\sqrt{\sum_j w_j^2}}. A shared Student vector cannot be truncated.
Use \code{\link{bt_structured_rng}()} for simulation on a design.

\code{prior_jeffreys()} declares an improper prior by its density, whose
constant is arbitrary. The posterior exists only if the data determine the
parameter. For example, no posterior exists for the prior \eqn{1/\sigma} and
a constant response. Such a prior has no probabilities, quantiles or random
draws, and it cannot be truncated, a component of a mixture, the prior of a
term that can be excluded, or the prior of a random-effect SD. These uses
raise \code{BayesTools_prior_improper}. \code{prior_factor("flat", list())} has
the density 1 for the coefficients of a factor term. Marginal likelihoods
are defined up to the constant, so that \code{\link{bf}()} and
\code{\link{post_prob}()} compare only models that share their improper priors.

\code{prior("dirichlet", list(alpha = ...))} declares positive
concentrations for a simplex allocation. It can be passed to
\code{\link{prior_ordered}()} or to a random variance allocation. Use
a concentration per increment for an ordered term. The declaration
itself has no one-dimensional density or quantile.

The JAGS statement uses precision for normal, t, Cauchy and lognormal
laws. An inverse gamma uses a gamma auxiliary node prefixed with
\code{bt_recip_}. Reserve that name in the surrounding model. Point laws
produce deterministic assignments. Invalid laws raise
\code{BayesTools_invalid_law}, which inherits from \code{BayesTools_law_error}.
A retained probability below the threshold raises
\code{BayesTools_prior_truncation_mass}.
}
\value{
The constructors return a \code{bt_law} containing \code{distribution},
\code{parameters}, \code{weight}, \code{lower}, \code{upper} and \code{contrast}.
\code{bt_law_jags()} returns a character string, including the node name.
The remaining functions return numeric vectors with one result per input
value or, for \code{bt_rng()}, one per requested draw. \code{bt_tail_index()}
returns the order below which the absolute moments of the law are finite, \code{Inf} if
all are. The mean needs an index above one and the variance an index above two.
\code{bt_light_tails()} returns whether the law is normal or bounded.
\code{bt_zero_order()} returns the power of a small distance from zero to which the
probability within this distance is proportional, \code{Inf} if it vanishes faster.
}
\examples{
tau <- prior("normal", list(mean = 0, sd = 0.25), truncation = list(lower = 0))
bt_law_jags(tau, "tau")
bt_log_density(tau, c(-0.2, 0, 0.2))
bt_cdf(tau, bt_quantile(tau, c(0.1, 0.5, 0.9)))
bt_rng(tau, 3)
prior_factor("normal", list(0, 0.25), contrast = "meandif")
prior("moment", list(-0.5))
prior("invmoment", list(tau = 0.5, df = 3), list(lower = 0))
}
