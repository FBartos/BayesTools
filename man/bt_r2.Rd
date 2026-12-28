\name{bt_r2}
\alias{bt_r2}
\alias{bt_gate}
\alias{bt_gate_mean}
\alias{bt_rescale}
\title{Declare a variance budget and inclusion laws}
\description{
Keep inclusion probabilities and variance allocations separate from
the coefficient law. Domain compilers match the declarations to terms,
the design metric and observation units before fitting.
}
\usage{
bt_r2(total = prior("beta", list(1, 1)), concentration = 1,
  share = prior("beta", list(1, 1)), inclusion = NULL,
  gate_action = c("remove", "redistribute"), total_inclusion = NULL, kernel = "exact", dilution = 0)

bt_gate(law, probability = .5)

bt_gate_mean(probability)

bt_rescale(law, multiplier)
}
\arguments{
\item{total}{Prior for total explained variance fraction. A point at one
is inadmissible.}
\item{concentration}{A positive scalar or positive vector named by term. The two parts
of a spline are the term \code{s(x)}, see \code{\link{bt_r2_budget}()}.}
\item{share}{Prior for the share of a term's part of the budget that its fixed
effect has. The remainder belongs to its random effects. The normal and Laplace
kernels allocate a part to each of them and do not use it.}
\item{inclusion}{A probability or probability law, or a named list giving
one per term. Use \code{NULL} to omit term inclusion settings.}
\item{gate_action}{What happens to the share of an excluded term. With
\code{"remove"} its variance leaves the model and the included terms keep
their priors. With \code{"redistribute"} the included terms divide the whole
total in proportion to their shares, and the only included part of a term
with a fixed and a random part has its whole share. The variances of every
model then have the prior that they have without the excluded terms.}
\item{total_inclusion}{Optional inclusion probability or probability law
for the entire budget.}
\item{kernel}{Coefficient kernel selected from \code{"exact"},
\code{"normal"} and \code{"laplace"}. The coefficients of a term explain exactly
its part of the variance, or each coefficient has a normal or Laplace prior with
its own part as the prior variance (R2D2).}
\item{dilution}{Nonnegative exponent for determinant dilution of the
model prior. The default of zero leaves inclusion probabilities unmodified. The
weight of a model penalizes the overlap between its predictors. The terms of one
predictor, such as \code{x} and \code{I(x^2)}, count as one, see
\code{\link{bt_r2_budget}}.}
\item{law}{Active scalar, factor or structured law, or \code{\link{prior_lkj}()} for the
correlations of random effects. For \code{bt_rescale()}, a prior of a coefficient or
an SD, or a \code{bt_r2} declaration.}
\item{multiplier}{A positive number that multiplies the scale of the prior. The location,
truncation bounds and points of a prior stay as they are, except for the limits of a
uniform prior, and so do improper priors.}
\item{probability}{A fixed probability or a scalar prior supported on
the unit interval.}
}
\value{A \code{bt_r2} or \code{bt_gate} declaration for a model compiler.
\code{bt_gate_mean()} returns the prior inclusion probability of one gate.
\code{bt_rescale()} returns the rescaled prior. A rescaled variance budget
makes all effects and SDs \code{multiplier} times as large. With the total \eqn{r},
the terms then explain the variance \eqn{m^2 r/(1-r)} in units of the residual variance.
All R-squared values that are reported describe this variance: a uniform prior with a multiplier
of 1/2 is a prior of the explained proportion with the median 0.2.}
\seealso{\code{\link{bt_r2_budget}()} compiles a budget.}
\examples{
bt_r2(inclusion = list(x = .5, z = 1))
# The defaults of R2D2() in brms
bt_r2(concentration = .5, kernel = "normal")
bt_gate(prior("normal", list(0, .5)), .3)
}
