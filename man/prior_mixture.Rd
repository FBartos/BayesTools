\name{prior_spike_and_slab}
\alias{prior_spike_and_slab}
\alias{prior_mixture}
\title{Spike-and-slab and mixture priors}
\description{
\code{prior_spike_and_slab()} is the prior of a parameter that is zero unless it is
included, and \code{prior_mixture()} a mixture of several priors. The functions of
RoBMA and glmmBMA that fit a single model use them as the prior of one parameter. The
model-averaged functions do not accept them for the terms that they average over, and have
arguments for the prior inclusion probabilities.
}
\usage{
prior_spike_and_slab(prior_parameter, prior_inclusion = 0.5)

prior_mixture(prior_list)
}
\arguments{
\item{prior_parameter}{The prior of the included parameter.}
\item{prior_inclusion}{The prior probability of inclusion, or a prior of it on the
unit interval. A single parameter depends only on the mean of such a prior.}
\item{prior_list}{A list of at least two scalar priors. Their \code{prior_weights}
are proportional to the prior probabilities of the components.}
}
\value{A prior.}
\examples{
prior_spike_and_slab(prior("normal", list(0, 1)))
prior_mixture(list(
  prior("point", list(0)),
  prior("normal", list(0, 1), prior_weights = 3)
))
}
