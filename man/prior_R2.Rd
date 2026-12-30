\name{prior_R2}
\alias{prior_R2}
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
prior_R2(total = prior("beta", list(1, 1)), concentration = 1,
  share = prior("beta", list(1, 1)), inclusion = NULL,
  gate_action = c("remove", "redistribute"), total_inclusion = NULL, kernel = "exact", dilution = 0,
  weights = NULL)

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
effect has. The remainder belongs to its random effects. A list named by term gives
terms their own priors, and the others keep the uniform prior. The normal and Laplace
kernels allocate a part to each of them and do not use it. Prior densities and probabilities of
the random-effect part need a point, beta, uniform or normal law.}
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
\item{weights}{Dirichlet concentrations with which the random-effect blocks divide the
random part of a term: one number of at least 0.01, or such numbers named by every block. The
default of one is uniform over all divisions. Larger weights pull the
blocks towards the division in proportion to the weights. Only for the exact kernel.}
\item{law}{Active scalar, factor or structured law, or \code{\link{prior_lkj}()} for the
correlations of random effects. For \code{bt_rescale()}, a prior of a coefficient or
an SD.}
\item{multiplier}{A positive number that multiplies the scale of the prior. The location,
truncation bounds and points of a prior stay as they are, except for the limits of a
uniform prior, and so do improper priors.}
\item{probability}{A fixed probability or a scalar prior supported on
the unit interval.}
}
\value{A declaration for a model compiler, of class \code{bt_r2} or \code{bt_gate}.
\code{bt_gate_mean()} returns the prior inclusion probability of one gate.
\code{bt_rescale()} returns the rescaled prior.}
\seealso{\code{\link{bt_r2_budget}()} compiles a budget.}
\examples{
prior_R2(inclusion = list(x = .5, z = 1))
# The defaults of R2D2() in brms
prior_R2(concentration = .5, kernel = "normal")
bt_gate(prior("normal", list(0, .5)), .3)
}
