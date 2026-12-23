\name{bt_prior_draws}
\alias{bt_prior_draws}
\alias{bt_program_law}
\title{Prior draws of a model and the prior of a derived quantity}
\description{
Draw the coordinates and gates of a compiled model from their priors, and compute the
prior of a quantity that is a positive multiple of one coordinate, such as a random-effect
SD that is a share of a common SD.
}
\usage{
bt_prior_draws(model, draws, ids = names(model$priors))

bt_program_law(model, program, node, source, open = character(), scale = 1, draws = 50000L)
}
\arguments{
\item{model}{a compiled model.}
\item{draws}{the number of draws. \code{bt_program_law()} draws the coordinates that
determine the multiple.}
\item{ids}{names of coordinates.}
\item{program}{the \code{\link{bt_program}()} of the model, or a list with its
\code{expressions}.}
\item{node}{name of the derived quantity.}
\item{source}{name of the coordinate, which needs a continuous prior on positive values.}
\item{open}{gates that condition the prior on being open.}
\item{scale}{a positive constant that multiplies the quantity.}
}
\details{
The draws of every coordinate are stratified: there is one in each of \code{draws}
intervals of equal probability, in random order, so that averages have smaller errors than
those of independent draws. A coordinate with a closed gate comes from its null prior.
Coefficients with a joint prior, such as \code{\link{prior_g}()}, are refused with a
\code{BayesTools_linear_target_unavailable} error, as is a quantity that is not a multiple
of \code{source}.
}
\value{
\code{bt_prior_draws()} returns a list with the matrix \code{values} of the coordinates
and the logical matrix \code{gates}.

\code{bt_program_law()} returns a function of thresholds. Its result is a list with the
\code{density} of the continuous part, the probability \code{below} and \code{above}, the
discrete probability \code{atom} at the threshold, and the Monte Carlo \code{error} of the
density. The attribute \code{breaks} has the points where the density can have a cusp.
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
