\name{bt_with_seed}
\alias{bt_with_seed}
\title{Evaluate an expression with a seed}
\description{Evaluates an expression with a seed and restores the state and the kinds of
the random number generators of the session.}
\usage{
bt_with_seed(seed, expr)
}
\arguments{
\item{seed}{one integer, or \code{NULL} to use the random numbers of the session.}
\item{expr}{an expression. It always uses the Mersenne-Twister, inversion and rejection
generators, so that a seed gives the same numbers in every session.}
}
\value{The value of \code{expr}.}
\details{With the Box-Muller generator, a session that has used one Normal number of a pair
continues with a new pair.}
\examples{
identical(bt_with_seed(1, rnorm(3)), bt_with_seed(1, rnorm(3)))
}
