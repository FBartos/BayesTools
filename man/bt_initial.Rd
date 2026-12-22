\name{bt_initial}
\alias{bt_initial}
\title{Initialize physical scalar coordinates}
\description{Resolve named model coordinates to their JAGS stochastic sources.
An inverse gamma uses a reciprocal variable, an inverse chi a precision,
and a transformed correlation the corresponding link scale.}
\usage{bt_initial(model, values, branch = NULL)}
\arguments{
\item{model}{A model declared with \code{bt_model} or \code{bt_regression}.}
\item{values}{Named numeric vector of values in the physical parameter units,
strictly inside the support. Use independent scalar IDs.}
\item{branch}{Specify \code{"alternative"} or \code{"null"} for a gated
direct scalar coordinate. This initializes the corresponding slab only.}
}
\value{A named list suitable for the \code{inits} argument of \code{bt_fit}.}
\examples{
m <- bt_model("model { y ~ dnorm(0, 1/s^2) }",list(y=1),
              list(s=prior("invgamma",list(2,1))))
bt_initial(m,c(s=.5))
}
