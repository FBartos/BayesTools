\name{bt_program}
\alias{bt_program}
\alias{bt_program_code}
\alias{bt_program_values}
\title{Collect the coordinates and derived quantities of a model}
\usage{
bt_program(priors = list(), prefix = "value")

bt_program_code(program)

bt_program_values(program, draws, design = NULL)
}
\arguments{
\item{priors}{prior laws of coordinates that exist already, named by the
coordinate.}
\item{prefix}{start of the names of derived quantities.}
\item{program}{a program, or a list with its \code{expressions}.}
\item{draws}{matrix of draws with one column per coordinate.}
\item{design}{optional \code{\link{bt_design}()} whose coefficients the
expressions call \code{coefficient1}, \code{coefficient2} and so on.}
}
\description{
Packages build models from prior coordinates, inclusion gates and scalar
expressions of both. A program collects them once, so that the fitted JAGS
model and calculations from its draws use the same formulas.
}
\details{
The program is an environment with three functions:
\describe{
\item{\code{primitive(name, law, probability = 1, label = name)}}{declares a
coordinate. A probability between zero and one adds a gate that sets the
coordinate to zero, and a probability of zero fixes it there. \code{label} is
the public name of the gate.}
\item{\code{define(expression)}}{names a derived quantity. The expression is a
string in the common language of JAGS and R, including \code{equals()} and \code{logit()}.}
\item{\code{partition(ids, alpha, stem, amounts = FALSE)}}{divides one by a
Dirichlet distribution with concentrations \code{alpha} and returns the names of
the parts. The coordinates are Beta ratios, one fewer than parts, or with
\code{amounts = TRUE} one Gamma amount per part.}
}
Its elements \code{priors}, \code{nulls}, \code{events} and
\code{expressions} contain the declarations. The first two are the arguments
\code{priors} and \code{nulls} of \code{\link{bt_regression}()}.
}
\value{
\code{bt_program()} returns the environment, \code{bt_program_code()} one JAGS
statement per derived quantity, and \code{bt_program_values()} an environment
with the draws and all derived quantities. Nonfinite values raise a
\code{BayesTools_program_error}.
}
\seealso{\code{\link{bt_r2_budget}()}, which writes a program.}
\examples{
p <- bt_program()
p$primitive("tau", prior("normal", list(0, 1), list(0, Inf)))
share <- p$partition(c("a", "b"), c(1, 1), "part")
variance <- p$define(paste("tau^2 *", share[["a"]]))
bt_program_code(p)
bt_program_values(p, cbind(tau = 1:2, part1 = .25))[[variance]]
}
