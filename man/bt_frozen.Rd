\name{bt_frozen}
\alias{bt_frozen}
\title{Find coordinates that never move}
\usage{
bt_frozen(fit, minimum = 100L)
}
\arguments{
\item{fit}{a fit from \code{\link{bt_fit}()}.}
\item{minimum}{the smallest number of draws that can show it.}
}
\description{
Returns the names of the coordinates that have a continuous prior and the same
value in all draws of all chains. The potential scale reduction factor and the
effective sample size of such chains are undefined, so checks of these
statistics can miss them.
}
\details{
Only draws that include a gated coordinate count. A sparse Beta variable is
checked on the logit scale, where it is sampled.
}
\value{A character vector.}
\examples{
\dontrun{
bt_frozen(fit)
}
}
