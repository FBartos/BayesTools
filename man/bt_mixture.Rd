\name{bt_mixture}
\alias{bt_mixture}
\alias{bt_components}
\alias{bt_spike_gate}
\alias{bt_model_modules}
\title{Declare scalar prior components and model dependencies}
\description{
Explicit scalar mixture membership is monitored for each observation of
the posterior. Inclusion in the alternative and membership in a point
component are separate events. Module declarations travel with the graph.
}
\usage{
bt_mixture(laws)
bt_components(laws)
bt_spike_gate(law)
bt_model_modules(model, modules)
}
\arguments{
\item{laws}{List of prior laws. For \code{bt_mixture} supply at least
two ordinary scalar priors. Their positive prior weights give the relative
probabilities within the mixture. The sum is the weight of the mixture
when compared to a different inclusion state.}
\item{law}{A prior.}
\item{model}{A compiled \code{bt_model}.}
\item{modules}{Character vector of package names providing JAGS modules.}
}
\value{
\code{bt_mixture} returns a \code{bt_law}. For each independent
combination of laws, \code{bt_components} returns its product probability
and the selected scalar laws. It refuses expansions over 16,384 terms.
\code{bt_spike_gate} returns the \code{\link{bt_gate}} of the other components
of a mixture with a point at zero, and any other prior unchanged.
\code{bt_model_modules} returns a new model with the required modules.
}
\details{
A fitted mixture is a discrete ensemble. The continuous single-model
bridge cannot score it directly. Integrate over model membership or
combine separate component evidences with their declared masses.
Use \code{bt_law_probability} to distinguish a point mass from density.
}
\examples{
law <- bt_mixture(list(prior("point", list(0)), prior("normal", list(0, .4))))
bt_law_probability(law, 0)
}
