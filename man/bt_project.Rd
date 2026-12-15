\name{bt_project}
\alias{bt_project}
\alias{bt_linear_law}
\alias{bt_continuous_support}
\alias{bt_test}
\title{Project a joint population and evaluate linear contrasts}
\description{Resolve shared gates only after cancelling coefficients. The exact prior for a linear contrast uses independent Gaussian and constant coefficients. Region tests compare odds. Point tests compare prior to posterior density using a Gaussian kernel.}
\usage{
bt_project(fit, weights, conditional = FALSE, event = NULL, offset = 0)

bt_linear_law(model, weights, conditional = TRUE, event = NULL)

bt_continuous_support(model, weights, conditional = FALSE, event = NULL)

bt_test(fit, weights, relation, threshold = 0, conditional = TRUE, event = NULL)
}
\arguments{
\item{fit}{A current fit.}
\item{model}{A model declaration.}
\item{weights}{Matrix of contrasts with coordinate names on its columns for a projection. For one test or prior law use a named numeric vector.}
\item{conditional}{Restrict both the prior and the draws to the specified event or to inclusion of at least one contributing term. An ungated constant shifts the contrast without opening the event. An ungated continuous term keeps all draws. A point alternative with an inclusion gate still contributes its gate.}
\item{event}{Optional group ID for a common conditioning event. Use the named coefficient gate when converting a shifted main effect.}
\item{offset}{Optional constant offset (scalar, numeric vector of additive terms,
\code{list(w, x)}, or a list of one offset per contrast row) combined with structural
point coordinates in one canonical compensated sum.}
\item{relation}{One of the strings =, < and >.}
\item{threshold}{A finite null value.}
}
\value{A projection returns values, point-mass membership, event masks, contributing group names and row identities. A law gives branch probabilities and Gaussian moments. Continuous support returns the bounds after removing structural point masses. A test returns log evidence and its underlying quantities.}
