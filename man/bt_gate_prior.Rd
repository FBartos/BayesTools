\name{bt_gate_prior}
\alias{bt_gate_prior}
\alias{bt_gate_probability}
\alias{bt_gate_inclusion}
\alias{bt_gate_sum}
\alias{bt_gate_draws}
\alias{bt_gate_dilution}
\title{Joint prior of inclusion gates}
\usage{
bt_gate_prior(probability, rate = NULL, total = NULL, required = FALSE,
  weight = NULL)

bt_gate_probability(prior, open)

bt_gate_inclusion(prior)

bt_gate_sum(prior, values, given = character(), offset = 0, cells = Inf)

bt_gate_draws(prior, n)

bt_gate_dilution(X, groups, terms, power, always = character(),
  base = character())
}
\arguments{
\item{probability}{inclusion probabilities of the gates, named by the
inclusion keys of the model. They must equal the \code{inclusion} of the
model that uses the prior.}
\item{rate}{an untruncated Beta prior of one inclusion rate that all gates
except the total share. It replaces their probabilities, which must be equal.}
\item{total}{name of a gate that closes all others.}
\item{required}{\code{TRUE} to exclude the configuration in which all gates
besides the total are closed.}
\item{weight}{function of a logical matrix with one row per configuration of
the gates besides the total. It returns the log weights that multiply their
prior probabilities, such as \code{bt_gate_dilution()}.}
\item{prior}{a joint prior from \code{bt_gate_prior()}.}
\item{open}{matrix with one row per configuration and a column named by each
gate.}
\item{values}{numbers named by the gates.}
\item{given}{names of gates that are open.}
\item{offset}{number added to the sum when the total is open.}
\item{cells}{the largest number of different sums other than zero and closed
totals. Neighbouring sums are averaged to stay below it.}
\item{n}{number of draws.}
\item{X}{matrix of predictors, multiplied by the square roots of any
observation weights.}
\item{groups}{term of each column of \code{X}.}
\item{terms}{terms of the gates, in their order.}
\item{power}{nonnegative power of the determinant.}
\item{always}{terms that are included whenever the total is open.}
\item{base}{terms of every model, which are projected out of the others.}
}
\value{
\code{bt_gate_prior()} returns the prior for \code{\link{bt_regression}}. Its
elements \code{mode} and \code{configurations} are a configuration with the
highest probability and the number of configurations with a positive one.

\code{bt_gate_probability()} returns the probability of each row of
\code{open}, \code{bt_gate_inclusion()} the probability that each gate has an
effect, \code{bt_gate_sum()} a data frame with the distribution of the sum of
\code{values} over the open gates, and \code{bt_gate_draws()} a logical matrix
of configurations. In all of them a closed total closes the other gates.
\code{bt_gate_dilution()} returns a function for \code{weight}.
}
\description{
Declares a prior under which inclusion gates depend on each other: a shared
inclusion rate, a gate that closes all others, or weights of configurations.
}
\details{
With a shared rate the probability of a configuration depends only on its
number of open gates, which stays inexpensive for many gates. Unequal
probabilities and weights need the probabilities of all configurations and
are limited to twelve gates besides the total.

\code{bt_gate_dilution()} multiplies the prior probability of a model by the
determinant of the correlation matrix of its orthonormalized terms to the
given power, which reduces the prior of redundant terms.
}
\examples{
p <- c(x = .5, z = .5, w = .5)
shared <- bt_gate_prior(p, rate = prior("beta", list(1, 1)))
bt_gate_probability(shared, rbind(c(x = 0, z = 0, w = 0), c(1, 1, 1)))
bt_gate_sum(shared, c(x = 1, z = 1, w = 1))
}
