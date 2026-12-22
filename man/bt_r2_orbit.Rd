\name{bt_r2_orbit}
\alias{bt_r2_orbit}
\title{Declare an R-squared allocation for joint sampling}
\description{
Identify a beta-distributed total and the independent gamma amounts whose
normalized proportions allocate the total variance budget. The declaration
lets JAGS update these coordinates jointly while fitting the supplied model.
}
\usage{
bt_r2_orbit(model, r2, amounts, gates = rep(NA_character_, length(amounts)))
}
\arguments{
\item{model}{A model compiled by \code{\link{bt_model}}.}
\item{r2}{Prior ID of the full R-squared coordinate with an untruncated
beta prior.}
\item{amounts}{Character vector of at least two distinct prior IDs, each
with an independent, untruncated gamma prior of rate one. These coordinates
and \code{r2} must be directly sampled and remain present in every model.}
\item{gates}{One inclusion group key per amount. Use \code{NA} for an
always active amount. A repeated key ties amounts to the same indicator.
A named vector must name every amount by its prior ID and is reordered to
match \code{amounts}. An unnamed vector follows the order of \code{amounts}.}
}
\value{
A list with \code{r2}, \code{amounts}, \code{gates}, beta shapes
\code{a} and \code{b}, and gamma shapes \code{alpha}. Supply it to
\code{\link{bt_fit}} through \code{samplers = list(orbit = declaration)}.
}
\details{
Write \eqn{r} for the full R-squared, \eqn{T} for the sum of all amounts,
and \eqn{S} for the fraction of \eqn{T} in active amounts. The model
syntax defines how these quantities enter the likelihood. The declaration
uses the model's prior IDs and inclusion group keys, which may differ from
the JAGS node names.

After a coordinate slice sweep, the additional proposal preserves the
active variance budget \eqn{S r / (1-r)} and the relative proportions
within the active set. It refreshes \eqn{T} and the proportions within
the inactive set. With all amounts inactive, the proposal redraws the
coordinates from their priors. With all active, it changes only the
common scale of the amounts.

With both active and inactive amounts, the conditional proposal for
\eqn{S} uses a direct draw when \code{a} equals the sum of \code{alpha}
and otherwise uses slice sampling on the logit scale. The proposal is
reversible under the independent priors. The sampler accepts or rejects
it using the full likelihood ratio, including any observations that
depend on the individual amounts or the full R-squared. A proposal outside
the representable interior of the coordinates is skipped.
}
\examples{
model <- bt_model(
  "model {
     fraction <- (u + z*v) / (u + v)
     y ~ dnorm(0, 1 / (1 + fraction * r / (1-r)))
   }",
  data = list(y = 0.4),
  priors = list(r = prior("beta", list(1, 2)),
                u = prior("gamma", list(0.5, 1)),
                v = prior("gamma", list(0.5, 1)),
                z = prior("point", list(1))),
  nulls = list(z = prior("point", list(0)))
)
declaration <- bt_r2_orbit(model, "r", c("u", "v"), gates = c(NA, "z"))
\dontrun{
fit <- bt_fit(model, samplers = list(orbit = declaration))
fit$execution$samplers
}
}
