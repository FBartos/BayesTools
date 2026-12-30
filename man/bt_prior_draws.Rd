\name{bt_prior_draws}
\alias{bt_prior_draws}
\alias{bt_effect_draws}
\alias{bt_program_law}
\title{Prior draws of a model and the prior of a derived quantity}
\description{
Draw the coordinates and gates of a compiled model from their priors, compute the posterior
draws of a contrast of effects, and compute the prior of a quantity that is a positive
multiple of one coordinate, such as a random-effect SD that is a share of a common SD.
}
\usage{
bt_prior_draws(model, draws, ids = names(model$priors))

bt_effect_draws(fit, weights, conditional = TRUE, event = NULL)

bt_program_law(model, program, node, source, open = character(), scale = 1, draws = 50000L)
}
\arguments{
\item{model}{a compiled model.}
\item{draws}{the number of draws. \code{bt_program_law()} draws the coordinates that
determine the multiple.}
\item{ids}{names of coordinates.}
\item{fit}{a fit of a compiled model.}
\item{weights}{weights of the contrast, named by coefficients. Every coefficient is
multiplied by its multiplier, such as the residual SD.}
\item{conditional}{\code{TRUE} for the draws that include a term of the contrast.}
\item{event}{optional groups, of which conditional draws include at least one
instead of a term of the contrast.}
\item{program}{the \code{\link{bt_program}()} of the model, or a list with its
\code{expressions}.}
\item{node}{name of the derived quantity. It has to be a multiple of \code{source}, which
is checked at several values of \code{source}.}
\item{source}{name of the coordinate, which needs a continuous prior on positive values.}
\item{open}{gates that condition the prior on being open.}
\item{scale}{a positive constant that multiplies the quantity.}
}
\details{
The draws of every coordinate with a prior of its own are stratified: the draws of its prior, of its null prior, and
of each component of a mixture have one value in each of their intervals of equal probability,
in random order, so that averages have smaller errors than those of independent draws. The
gates and the components are independent draws. A coordinate with a closed gate comes from its
null prior. Gates have the states that a sampler visits. A closed total of a
\code{\link{bt_gate_prior}()} leaves the others as they are. Coefficients with a joint prior,
such as \code{\link{prior_g}()} or \code{\link{prior_ordered}()}, are independent draws of
that prior, with the scale or shares that they have in common.

\code{bt_program_law()} is for shares of an SD or a variance. The other coordinates of the
quantity need point priors or a continuous prior on positive values, on each side of their gate.
It refuses others, coefficients with a joint prior, and a quantity that is not a multiple of
\code{source}, with a \code{BayesTools_linear_target_unavailable} error.
}
\value{
\code{bt_prior_draws()} returns a list with the matrix \code{values} of the coordinates,
the logical matrix \code{gates}, and the logical matrix \code{points}, which marks values of a
point prior.

\code{bt_effect_draws()} returns a list with the \code{values} of the contrast in the selected
draws, whether each one belongs to an \code{atom} of its law, and the selected draws of the fit,
\code{event}. A constant in units of a parameter varies with it and is not an atom.

\code{bt_program_law()} returns a function of thresholds. Its result is a list with the
\code{density} of the continuous part, the probability \code{below} and \code{above}, the
discrete probability \code{atom} at the threshold, and the Monte Carlo \code{error} of the
density. The density at zero is an average of inverse multiples. It is missing when this average
has no finite variance, as for shares with a concentration below one, or when the prior of
\code{source} has a zero or infinite density there. The attribute \code{breaks} has
the points where the density can have a cusp. The element \code{draws} is the number of
draws of shares that vary.
}
\seealso{\code{\link{bt_r2_law}()} for parts of a variance budget.}
\examples{
program <- bt_program()
program$primitive("tau", prior("normal", list(0, 1), list(0, Inf)))
share <- program$partition(c("study", "lab"), c(1, 1), "part")
study <- program$define(paste("tau * sqrt(", share[["study"]], ")"))
model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(0, 1 / (1 + ", study, "^2)) }")),
  collapse = "\n"), list(y = 1), program$priors)
law <- bt_with_seed(1, bt_program_law(model, program, study, "tau"))
law(c(.5, 1))$density
}
