\name{bt_project}
\alias{bt_project}
\alias{bt_linear_law}
\alias{bt_continuous_support}
\alias{bt_test}
\title{Project a joint population and evaluate linear contrasts}
\description{Resolve shared gates only after cancelling coefficients. The exact prior for a linear contrast uses independent Gaussian and constant coefficients. Region tests compare odds. Point tests compare prior to posterior density using a Gaussian kernel.}
\usage{
bt_project(fit, weights, conditional = FALSE, event = NULL)

bt_linear_law(model, weights, conditional = TRUE, event = NULL)

bt_continuous_support(model, weights, conditional = FALSE, event = NULL,
  at = NULL, effects = FALSE, connected = TRUE)

bt_test(fit, weights, relation, threshold = 0, conditional = TRUE, event = NULL)
}
\arguments{
\item{fit}{A current fit.}
\item{model}{A model declaration.}
\item{weights}{Matrix of contrasts with coordinate names on its columns for a projection. For one test or prior law use a named numeric vector.}
\item{conditional}{Restrict both the prior and the draws to the specified event or to inclusion of at least one contributing term. An ungated constant shifts the contrast without opening the event. An ungated continuous term keeps all draws. A point alternative with an inclusion gate still contributes its gate.}
\item{event}{Optional group IDs. Conditional results then require the inclusion of at least one of these groups instead of a contributing term. Use the terms that a statement names when a change of units adds others to its contrast.}
\item{at}{A point. The result is then the connected part of the support that contains it. By default, a disconnected support is refused.}
\item{effects}{Whether the weights are those of the effects of the coefficients, as in \code{\link{bt_effect_probability}()}.}
\item{connected}{Without \code{at}, whether to refuse a disconnected support. Otherwise the result is the outer range of its parts.}
\item{relation}{One of the strings =, < and >.}
\item{threshold}{A finite null value.}
}
\value{A projection returns values, point-mass membership, event masks, contributing group names and row identities. A law gives branch probabilities and Gaussian moments. Continuous support returns the bounds after removing structural point masses. A test returns log evidence and its underlying quantities.}
