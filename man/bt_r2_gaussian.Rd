\name{bt_r2_gaussian}
\alias{bt_r2_gaussian}
\title{Declare an R-squared budget of a regression model for joint sampling}
\description{
Describe how an R-squared budget determines the coefficients and random
effects of a regression with the likelihood of \code{\link{bt_gaussian}} or
\code{\link{bt_binomial}}.
The total, its partition, the coefficients and their inclusion are then
updated jointly, with the residual standard deviation on request.
}
\usage{
bt_r2_gaussian(model, r2, parts, units, sd = NULL, direct = NULL,
               gate_table = NULL, sweeps = 1L)
}
\arguments{
\item{model}{A model compiled by \code{\link{bt_regression}} with a
\code{gaussian} argument.}
\item{r2}{Prior ID of the full R-squared with an untruncated beta prior.}
\item{parts}{Prior IDs of the partition of the budget: one gamma amount of
rate one per unit, or the beta ratios of a stick-breaking partition, one
fewer than the units.}
\item{units}{One list per unit of the budget; see Details.}
\item{sd}{Prior ID of the residual standard deviation. It may be supplied
when it scales the coefficients of the budget and no other parameter. A
binomial model has none.}
\item{direct}{Design columns of further coefficients, named by their prior
IDs, whose value is the prior coordinate itself.}
\item{gate_table}{Joint prior probabilities of dependent gates: a list of
the inclusion keys \code{gates} and of the \code{probability} of each of
their states, with the first gate varying fastest.}
\item{sweeps}{Number of joint updates per iteration.}
}
\value{
A declaration for \code{\link{bt_fit}}, supplied as
\code{samplers = list(budget = declaration)}.
}
\details{
Let \eqn{W = r/(1-r)} for the full R-squared \eqn{r}, and let unit
\eqn{j} receive the variance \eqn{v_j = W\phi_j} in units of the residual
variance \eqn{\sigma^2}, which is one for a binomial model. A unit has a fixed part, a random part, or both. Its list has
the fields
\describe{
\item{\code{share}}{prior ID of the beta fraction of the fixed part, for a
unit with both parts.}
\item{\code{coefficients}}{prior IDs of the standard normal coordinates
\eqn{z} of the fixed part.}
\item{\code{columns}, \code{map}}{the design columns of the term and a
matrix \eqn{T} with one row per column, such that their coefficients are
\eqn{\sigma\sqrt{f}\,Tz/|z|} for the fixed variance \eqn{f}.}
\item{\code{gate}}{inclusion key of the coordinates.}
\item{\code{fixed}}{\code{TRUE} for the fixed part of an excluded term,
which has no coordinates.}
\item{\code{random}}{inclusion keys of the random part, \code{TRUE} when it
is always present, or \code{FALSE} when it never is.}
\item{\code{loadings}}{positions in the vector of loadings that are
proportional to the square root of the random variance.}
}

A closed gate removes a part from the likelihood and leaves the prior of
all variances unchanged. Given the other parts, each fixed part is drawn
together with its gate and the direction of its coefficients from fresh
candidates weighted by the exact conditional density. The random parts and
the residual standard deviation have slice updates. A declaration that
does not reproduce the coefficients and loadings of the model stops the
fit.
}
\seealso{\code{\link{bt_r2_orbit}} for other likelihoods.}
