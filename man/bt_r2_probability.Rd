\name{bt_r2_probability}
\alias{bt_r2_probability}
\alias{bt_r2_average}
\title{Prior law of quantities of an R-squared budget}
\usage{
bt_r2_probability(
  total, at, shares = list(), quantity = "sd", scale = 1, dimension = 1L,
  kernel = "exact", retained = NULL, odds = 1
)
bt_r2_average(total, at, share, retained = NULL, quantity = "sd", scale = 1, odds = 1)
}
\arguments{
\item{total}{prior of the total R-squared \eqn{r}, a law on (0, 1).}
\item{at}{thresholds.}
\item{shares}{independent laws on (0, 1), or numbers, whose product is the
share of the part in the variance the budget allocates.}
\item{quantity}{\code{"sd"} for a standard deviation, \code{"coefficient"}
for a coefficient, or \code{"r2"} for the part's share of R-squared.}
\item{scale}{positive multiplier of a standard deviation or coefficient.}
\item{dimension}{number of columns of the coefficient's term under the
exact kernel.}
\item{kernel}{variance kernel of a coefficient, as in \code{\link{bt_r2}}.}
\item{retained}{law of the open parts' share \eqn{S} for the realized
R-squared \eqn{r S / (1 - r + r S)}, independent of \code{shares}. In
\code{bt_r2_average()} the draws of \eqn{S} that belong to \code{share}.}
\item{odds}{positive multiplier of the odds \eqn{r / (1 - r)} of the total, the squared
multiplier of a budget from \code{\link{bt_rescale}()}.}
\item{share}{draws of the part's share of the variance the budget allocates.
With \code{retained}, the part is contained in the open parts.}
}
\value{A list with \code{density}, \code{below} and \code{above}, the
probabilities on both sides, and \code{atom} at each threshold.
\code{bt_r2_average()} adds \code{error}, the standard error of the density. With
a fixed total the draws give only probabilities, and both \code{density} and
\code{error} are missing.}
\description{
Computes the prior density and probabilities of the quantities that a budget
declared with \code{\link{bt_r2}} determines.
}
\details{
With \eqn{B} the product of \code{shares}, a part has the variance
\eqn{v = B r / (1 - r)} in units of the residual variance. A standard
deviation is \code{scale} times \eqn{\sqrt{v}}. A coefficient is
\code{scale} times \eqn{\sqrt{v} u}, where \eqn{u} is one coordinate of a
uniform direction in \code{dimension} dimensions (\code{"exact"}), or a
Normal or Laplace variable with unit variance. A term's share of a
symmetric Dirichlet allocation is a Beta law.

The density of a coefficient at zero can be zero or infinite. It is zero for
the only column of a term under the exact kernel when all shapes exceed 1/2.

The integrals use nested double-exponential rules, refined until two rules
agree. A classed error is raised when they do not.

\code{bt_r2_average()} averages the exact law given the shares over draws of
them. Use it when the shares are dependent, for example when parts of one
term have separate gates. With \code{retained}, its R-squared is
\eqn{r B / (1 - r + r S)} for a draw \eqn{B} of \code{share}.
}
\examples{
# The coefficient of one of three terms with one column
bt_r2_probability(prior("beta", list(1, 1)), at = c(.1, .5),
                  shares = list(prior("beta", list(1, 2))),
                  quantity = "coefficient")
}
