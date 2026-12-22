\name{bt_jags_target}
\alias{bt_jags_target}
\title{Evaluate the observed likelihood of a fitted JAGS model}
\description{
Compile a private, single-chain copy of an ungated JAGS model. Evaluate
its joint log likelihood at one or more specified parameter vectors.
}
\usage{
bt_jags_target(fit)
}
\arguments{
\item{fit}{A current \code{\link{bt_fit}()} result from a direct scalar
model or regression.}
}
\details{
The returned function takes a named numeric vector or numeric matrix
with one column per free parameter. Use fitted coordinate IDs, including
any direct stochastic auxiliaries. Column order is arbitrary. Fixed
coordinates and deterministic aliases may be omitted. When supplied,
they must agree with the declared point or source value. Omit additional
monitors.

The target visits all observed stochastic nodes and sums their full
normalized log densities once per node. It refreshes deterministic
ancestors at each supplied row. Priors are excluded. In particular,
if a model encodes another likelihood through auxiliary observations,
the target evaluates the declared observations, including any constants
specific to that encoding.

For transformed and structured priors and centered auxiliaries, the
compiler creates a likelihood-only graph with the original predictor and
observation equations. The supplied physical coefficients replace the
sampling coordinates. The bridge accounts for their normalized prior in
its own independent coordinates. The likelihood never includes the
density of a temporary input node. Partially observed nodes, hidden latent
variables and gated models cannot use this target.
Supply a model-specific function to \code{\link{bt_bridge}()} when a
different representation or integration boundary is needed.

The scoring function stores its model recipe. A process-local slot
retains at most one disposable console. A fresh worker reconstructs its
own console from the recipe and needs the matching package libraries.
The fitted chains, continuation state and R random-number stream are
unchanged.
}
\value{
A function returning one numeric joint log likelihood per supplied row.
Its \code{bt_batch} attribute is the same scoring interface for use by
the bridge sampler. Invalid declarations and inputs raise a
\code{bt_jags_target_error}.
}
\examples{
model <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = .3),
                  list(mu = prior("normal", list(0, 1))))
fit <- bt_fit(model, chains = 1, sample = 100, burnin = 100,
              adapt = 100, seed = 12)
evaluate <- bt_jags_target(fit)
evaluate(c(mu = 0))
evaluate(cbind(mu = c(-.2, 0, .2)))
}
