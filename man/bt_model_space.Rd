\name{bt_model_space}
\alias{bt_model_space}
\title{Inclusion of gates and visited models}
\description{
Summarize the inclusion states of the draws of a model-averaged fit: the prior and
posterior inclusion probability of every gate, and those of every model that the
draws visited.
}
\usage{
bt_model_space(fit, effective = list())
}
\arguments{
\item{fit}{a fitted model with gates.}
\item{effective}{optional list of functions for gates that have an effect only in
some models, such as the gate of a correlation, which needs both random effects. Each
is named by its gate, receives the logical matrix of the states of all gates and returns
whether the gate has an effect in each row. This can depend only on gates that are not
in \code{effective} or have an earlier function, whose gates are closed where they have no effect.}
}
\details{
Posterior probabilities are shares of the draws. A Bayes factor compares the posterior
with the prior odds. Draws that all agree on a gate or a model bound its posterior odds
by their number; \code{\link{bt_gaussian_inclusion}()} estimates the odds of the terms of
a Gaussian or generalized linear regression without this bound. The Bayes factor is missing when the
prior excludes or requires a gate or a model.

A closed total of \code{\link{bt_gate_prior}()} closes the other gates of this prior here:
a term counts as included when its own gate and the total are open.
\code{bt_gaussian_inclusion()} compares the states of its own gate.

States that differ only in a gate without effect are one model, in which this gate
is closed. For a gate in \code{effective}, the posterior probability and Bayes
factor use draws where it has an effect. Both are missing if there are no such
draws. The reported prior is the declared gate probability. It equals the
conditional prior when the gate has positive probability of being applicable.
}
\value{
A list with
\item{states}{a logical matrix with the open gates of every draw.}
\item{gates}{a data frame with the prior and the posterior probability of every
\code{gate}, the number of draws \code{n_draws} behind the latter, and the Bayes
factor for its inclusion.}
\item{included}{a logical matrix with the open gates of every visited model, from the
most to the least frequent one.}
\item{models}{a data frame with the prior and the posterior probability of these models
and the Bayes factor of each one against all others.}
\item{n_models}{the number of models with a positive prior probability. With
\code{effective}, it is missing for more than sixteen other gates, and for more than 65536 models
without the last gate in \code{effective}.}
}
\examples{
data <- data.frame(x = c(-1, 0, 1, -1, 0, 1), z = c(1, -1, 0, 0, 1, -1))
design <- bt_design(~ x + z, data)
normal <- prior("normal", list(0, 1))
model <- bt_regression(design, character(), list(),
  c(setNames(rep(list(normal), 3), design$ids), list(sigma = prior("normal", list(0, 1), list(0, Inf)))),
  nulls = setNames(rep(list(prior("point", list(0))), 2), design$ids[2:3]),
  gaussian = list(likelihood = bt_gaussian(design, c(.1, .4, 1.2, -.6, .3, .2))))
fit <- bt_fit(model, chains = 2, sample = 500, burnin = 200, adapt = 200, seed = 1)
space <- bt_model_space(fit)
space$gates
cbind(space$included, space$models)
}
