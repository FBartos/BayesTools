\name{bt_r2}
\alias{bt_r2}
\alias{bt_gate}
\alias{bt_gate_mean}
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
}
\arguments{
\item{total}{Prior for total explained variance fraction. A point at one
is inadmissible.}
\item{concentration}{A positive scalar or positive vector named by term.}
\item{share}{Prior for a share of the total budget.}
\item{inclusion}{A probability or probability law, or a named list giving
one per term. Use \code{NULL} to omit term inclusion settings.}
\item{gate_action}{What happens to the share of an excluded term. With
\code{"remove"} its variance leaves the model and the included terms keep
their priors. With \code{"redistribute"} the included terms divide the whole
total in proportion to their shares.}
\item{total_inclusion}{Optional inclusion probability or probability law
for the entire budget.}
\item{kernel}{Coefficient kernel selected from \code{"exact"},
\code{"normal"} and \code{"laplace"}.}
\item{dilution}{Nonnegative exponent for determinant dilution of the
model prior. Zero leaves inclusion probabilities unmodified.}
\item{law}{Active scalar, factor or structured law.}
\item{probability}{A fixed probability or a scalar prior supported on
the unit interval.}
}
\value{A \code{bt_r2} or \code{bt_gate} declaration for a model compiler.
\code{bt_gate_mean()} returns the prior inclusion probability of one gate.}
\seealso{\code{\link{bt_r2_budget}()} compiles a budget.}
\examples{
bt_r2(inclusion = list(x = .5, z = 1))
bt_gate(prior("normal", list(0, .5)), .3)
}
