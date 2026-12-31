\name{bt_gate_prior}
\alias{bt_gate_prior}
\alias{bt_gate_probability}
\alias{bt_gate_inclusion}
\alias{bt_model_inclusion}
\alias{bt_gate_mass}
\alias{bt_gate_sum}
\alias{bt_gate_draws}
\alias{bt_gate_dilution}
\alias{bt_gate_heredity}
\title{Joint prior of inclusion gates}
\usage{
bt_gate_prior(probability, rate = NULL, total = NULL, required = FALSE,
  weight = NULL)

bt_gate_probability(prior, open)

bt_gate_inclusion(prior)

bt_model_inclusion(model, given = FALSE)

bt_gate_mass(model, open)

bt_gate_sum(prior, values, given = character(), offset = 0, nodes = Inf)

bt_gate_draws(prior, n, effective = TRUE)

bt_gate_dilution(X, groups, sources, terms, power, always = character(),
  base = character())

bt_gate_heredity(lower, type = "strong")
}
\arguments{
\item{probability}{inclusion probabilities of the gates, named by the
inclusion keys of the model. They must equal the \code{inclusion} of the
model that uses the prior.}
\item{rate}{an untruncated Beta prior of one inclusion rate that all gates
except the total share. It replaces their probabilities, which must be equal.}
\item{total}{name of a gate that closes all others. The model must multiply the
effects of the other gates by the coordinate of the total, as
\code{\link{bt_r2_budget}()} does. The total cannot be a regression term.}
\item{required}{\code{TRUE} to exclude the configuration in which all gates
besides the total are closed.}
\item{weight}{function of a logical matrix with one row per configuration of
the gates besides the total. It returns the log weights that multiply their
prior probabilities, such as \code{bt_gate_dilution()}.}
\item{lower}{list with the gates of the lower-order terms of an interaction, in
elements named by the gate of the interaction. An empty name is a term
that every model includes.}
\item{type}{\code{"strong"} for interactions that need all of these gates, or
\code{"weak"} for one of them.}
\item{prior}{a joint prior from \code{bt_gate_prior()}.}
\item{open}{matrix with one row per configuration and a column of zeros and
ones named by each gate. Gates with a missing state are summed out.}
\item{model}{a \code{\link{bt_model}()} with inclusion gates.}
\item{values}{numbers named by the gates.}
\item{given}{names of gates that are open. For \code{bt_model_inclusion()}, \code{TRUE} for
the probabilities of gates that a total closes, given that the total is open.}
\item{offset}{number added to the sum when the total is open.}
\item{nodes}{the largest number of different sums besides zero, the smallest
and the largest one. A Gauss rule for the logarithm of the sum replaces a larger
number, which keeps the expectation of smooth functions.}
\item{n}{number of draws.}
\item{effective}{\code{FALSE} for the states that a sampler visits, in which a closed total
leaves the other gates as they are.}
\item{X}{matrix of predictors, multiplied by the square roots of any
observation weights.}
\item{groups}{term of each column of \code{X}.}
\item{sources}{list named by the terms with the names of the predictors that each
term reads, in any order, such as the \code{sources} of a \code{\link{bt_design}}.}
\item{terms}{terms of the gates, in their order.}
\item{power}{nonnegative power of the determinant.}
\item{always}{terms that are included whenever the total is open.}
\item{base}{terms of every model, which are projected out of the others.}
}
\value{
\code{bt_gate_prior()} returns the prior for \code{\link{bt_regression}}. Its
elements \code{mode} and \code{configurations} are the states of the gates with
the highest probability, from which a sampler can start, and the number of
configurations with a positive probability. The gates that a closed total
closes have states of their own in \code{mode}.

\code{bt_gate_probability()} returns the probability of each row of
\code{open}, \code{bt_gate_mass()} the same for all gates of a model with several
joint priors or independent gates, \code{bt_gate_inclusion()} and
\code{bt_model_inclusion()} the probability that each gate has an effect, \code{bt_gate_sum()} a data frame with the distribution of the sum of
\code{values} over the open gates, and \code{bt_gate_draws()} a logical matrix
of configurations. In all of them a closed total closes the other gates, unless
\code{effective} is \code{FALSE}.
\code{bt_gate_dilution()} and \code{bt_gate_heredity()} return functions for \code{weight}.
}
\description{
Declares a prior under which inclusion gates depend on each other: a shared
inclusion rate, a gate that closes all others, or weights of configurations.
}
\details{
With a shared rate the probability of a configuration depends only on its
number of open gates, which stays inexpensive for many gates. Unequal
probabilities and weights need the probabilities of all configurations and
are limited to twenty gates besides the total. Models with linearly dependent
terms can have dilution for up to twelve gates.

\code{bt_gate_heredity()} excludes models with an interaction but without the
gates in \code{lower}. The other models keep the ratios of their probabilities.

\code{bt_gate_dilution()} multiplies the prior probability of a model by a
determinant to the given power, which reduces the prior of models with
redundant predictors. The included terms that read the same predictors form
one group, such as \code{x} and \code{I(x^2)}, or \code{x:z} and \code{I(x^2):z}. The columns of the base terms are projected out of
all groups, and those of the included terms that read only some of the
predictors of a group out of this group, so that \code{x:z} loses \code{x} and
\code{z}. The columns of each group are orthonormalized, and the weight is the
determinant of the cross-product of all these columns. It penalizes the overlap between predictors, but not
between the terms of one predictor. Models with linearly dependent columns, such as
those of \code{x} and \code{poly(x, 2)} next to an intercept, have probability zero.
The smallest singular value of the columns, without the first base column and
scaled to unit length, decides: up to 1e-13 they are dependent, and from there to
1e-9 rounding errors can hide a dependence, which is an error. The same limits
hold for the part of a column that the first base column does not span. This concerns
higher powers of values that are far from zero relative to their SD, such as
\code{x} to \code{I(x^4)} for the years 2000 to 2007, and the same quantity
in two forms with different rounding errors, such as \code{sin(2 * pi * x)} and
\code{sin(2 * pi * (x - 2020))}. Subtract an origin, for example with a column of
elapsed years, or remove one of the terms. Dependent terms can also give this error
in data with many thousands of rows.

Three kinds of rounding errors stay unnoticed, so that dependent terms count as
independent. Values more than about 1e7 SDs from zero, such as seconds since 1970
within three minutes, have too few digits left: use elapsed time. Periodic terms many
periods from zero, such as \code{sin(2 * pi * x / 86400)} for seconds since 1970, can
hide a linear dependence in windows of any length: use the position within the
period, such as the time of day. A term that would be constant in exact arithmetic,
such as \code{sin(2 * pi * x)} for whole and half years, varies by its rounding
errors: remove it.
}
\examples{
p <- c(x = .5, z = .5, w = .5)
shared <- bt_gate_prior(p, rate = prior("beta", list(1, 1)))
bt_gate_probability(shared, rbind(c(x = 0, z = 0, w = 0), c(1, 1, 1)))
bt_gate_sum(shared, c(x = 1, z = 1, w = 1))
}
