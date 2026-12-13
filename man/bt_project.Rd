\name{bt_project}
\alias{bt_project}
\alias{bt_linear_law}
\alias{bt_test}
\title{Project a joint population and evaluate linear contrasts}
\description{Resolve shared gates only after cancelling coefficients. The exact prior for a linear contrast uses independent Gaussian and constant coefficients. Region tests compare odds. Point tests compare prior to posterior density using a Gaussian kernel.}
\usage{
bt_project(fit, weights, conditional = FALSE, event = NULL)

bt_linear_law(model, weights, conditional = TRUE)

bt_test(fit, weights, relation, threshold = 0, conditional = TRUE)
}
\arguments{
\item{fit}{A current fit.}
\item{model}{A model declaration.}
\item{weights}{Matrix of contrasts with coordinate names on its columns for a projection. For one test or prior law use a named numeric vector.}
\item{conditional}{Restrict both the prior and the draws to the specified event or to inclusion of at least one nonzero term.}
\item{event}{Optional group ID for a common conditioning event.}
\item{relation}{One of the strings =, < and >.}
\item{threshold}{A finite null value.}
}
\value{A projection returns values, point-mass membership, event masks and row identities. A law gives branch probabilities and Gaussian moments. A test returns log evidence and its underlying quantities.}
