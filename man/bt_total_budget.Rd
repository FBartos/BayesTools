\name{bt_total_budget}
\alias{bt_total_budget}
\alias{bt_total_budget_draws}
\alias{bt_total_budget_density}
\alias{bt_total_budget_line}
\alias{bt_total_budget_plan}
\alias{bt_total_budget_polar}
\alias{bt_total_budget_share}
\alias{bt_total_budget_total}
\alias{bt_total_budget_fraction}
\alias{bt_total_budget_part}
\title{Divide a total SD between the terms of a regression and the residual}
\usage{
bt_total_budget(design, r2, total, inclusion = 1, total_inclusion = 1,
  weights = NULL, id = "tau", unit_variance = NULL)

bt_total_budget_draws(budget, draws)

bt_total_budget_density(budget, draws, open = names(budget$terms))

bt_total_budget_line(budget, draws, direction,
  open = names(budget$terms))

bt_total_budget_plan(budget, x, draws, direction, open, log_kernel,
  gaussian = NULL, lower = -Inf, upper = Inf, stratum = NULL)

bt_total_budget_polar(budget, part = c("total", "R2"), draws, open,
  log_likelihood)

bt_total_budget_share(budget)

bt_total_budget_total(budget)

bt_total_budget_fraction(law, shares)

bt_total_budget_part(model, multiple = NULL, ids = character())
}
\arguments{
\item{design}{a \code{\link{bt_design}()}. All terms besides the intercept
divide the total.}
\item{r2}{a \code{\link{prior_R2}()} declaration. Its \code{total} is the prior
of the share of the variance that the terms explain, which has to be continuous,
and its \code{concentration} divides this share between them. A single prior as
its \code{inclusion} is a rate that all terms share. It needs the
\code{"exact"} kernel and no \code{share}, \code{weights} or
\code{total_inclusion}.}
\item{total}{the prior of the total SD, a continuous \code{\link{prior}()} on
positive values or a mixture of them.}
\item{inclusion}{inclusion probability of the terms for which \code{r2} states none.}
\item{total_inclusion}{inclusion probability of the total SD. An excluded total
is zero and leaves no effect of any term.}
\item{weights}{optional weights of the rows of the design in the variance that a
term explains.}
\item{id}{name of the residual SD among the coordinates of the model.}
\item{unit_variance}{optional list for a residual variance that is the square of
the coordinate \code{id} times a function of other parameters, such as the mean variance of
random effects with separate SDs. It has the names \code{ids} of these
parameters, the \code{node} of the model code with the value of the function, and the
function \code{log_value} that gives its logarithm for a matrix of draws.}
\item{budget}{the declaration that \code{bt_total_budget()} returns.}
\item{draws}{matrix of draws with the coefficients and the residual SD as columns.}
\item{open}{names of the included terms, or a logical matrix with one row per
draw and one column per term and residual SD.}
\item{direction}{matrix like \code{draws} with the change of each coordinate per step.}
\item{x}{a quantity of every draw that moves the coordinates by \code{direction}
per unit.}
\item{log_kernel}{function of the numbers of draws and new values of \code{x}. It
returns the log posterior up to a constant and without the prior of the budget.}
\item{gaussian, lower, upper}{see \code{\link{bt_ordinate_plan}()}.}
\item{stratum}{labels of draws of models whose densities have different scales. Every
stratum has draws in the density, see \code{\link{bt_ordinate_plan}()}.}
\item{part}{the total SD or the share \code{"R2"} of the open terms.}
\item{log_likelihood}{function of the numbers of draws and a matrix with their new
coordinates. It returns the log posterior without the prior of the budget.}
\item{law}{the prior of an SD in a budget, such as \code{budget$priors$tau}.}
\item{shares}{list of independent priors between zero and one, or of draws of
positive factors of the variance.}
\item{model}{a compiled model of the budget, see \code{\link{bt_regression}()}.}
\item{multiple}{function of a matrix of prior draws that returns a list with the \code{draws},
which it may change, and the \code{log_factor}, the logarithm of a factor of the residual SD.}
\item{ids}{names of the coordinates that \code{multiple} uses.}
}
\description{
The usual residual SD, such as the heterogeneity of a meta-regression, has a
prior that does not depend on the predictors, so that the total variation grows
with every predictor. Here the prior belongs to the total SD. The terms explain
the share \eqn{R^2} of its variance, and the rest is the residual variance.
}
\details{
With the total \eqn{T}, the share \eqn{R^2} and the Dirichlet parts
\eqn{\phi_j}{phi_j}, term \eqn{j} explains the variance \eqn{T^2 R^2 \phi_j}{T^2 R^2 phi_j}
over the rows of the design, with equal weights of all levels of a factor with meandif or
orthonormal contrasts as in a balanced design, and the residual variance is \eqn{T^2 (1 - R^2)}{T^2 (1 - R^2)}. The
coefficients of a term have a uniform direction given this variance. By default the
residual absorbs the part of an excluded term (\code{gate_action = "absorb"}). With
\code{"redistribute"} the included terms divide it. Both keep the prior of the total in every
model. With \code{"remove"} the part leaves the model, and the included terms and the
residual keep their priors. The prior of the total then belongs to the model with all terms,
and the total of a model without some of them is smaller.

Pass the declaration as \code{budget} to \code{\link{bt_regression}()}, where
\code{id} is an auxiliary coordinate. The elements \code{priors} and
\code{nulls} contain the priors of its coordinates.

Each coordinate has its own prior, which is that of the total times an
independent factor. Its density averages over 40,000 fixed draws of this factor.
At zero it belongs to totals near zero, so that a ratio of densities there does
not compare models without the term.

Along a line through a draw, the joint density has two scales if the other
coordinates, or the other terms, are small. Apart from powers of single coefficients at zero, it is smooth in
\code{asinh((step - center) / scale)} with the elements of
\code{bt_total_budget_line()}. \code{bt_total_budget_plan()} uses them to integrate
over the line. These scales differ between the draws, so that IWMDE has no fitted
proposal and averages the normalized conditional densities, as qCMDE does.
}
\value{
\code{bt_total_budget()} returns a declaration. \code{bt_total_budget_draws()}
returns the \code{total} of the included terms and the residual, the \code{explained} and \code{residual} SD, \code{R2}, which is missing without a total, and
the \code{shares} of the terms, and \code{bt_total_budget_density()} the joint
log density of the coefficients of the open terms and the residual SD. It is
constant for effects below 1e-8 of the residual SD, because it can be zero or
infinite at coefficients of zero.
\code{bt_total_budget_line()} returns a matrix with the \code{center} and
\code{scale} of the density along a line, missing if the total has no minimum
above zero, the \code{lower} and \code{upper} limits of the step, between
which the residual SD, the total and the share stay in their ranges, and the
\code{speed}, the change of the total per step for long steps.
\code{bt_total_budget_plan()} returns a \code{\link{bt_ordinate_plan}()} with the
\code{limits} and the \code{display} of the quantity.
\code{bt_total_budget_polar()} returns such a plan of the total, which scales all
coordinates, or of the share, which changes their division between the terms and
the residual. \code{bt_total_budget_share()} returns the prior of the share of the
open terms if there are any, \code{bt_total_budget_total()} the prior of the total of the
included terms and the residual if the total is included, and \code{bt_total_budget_fraction()} the prior of an SD
times the roots of the \code{shares}. \code{bt_total_budget_part()} returns the prior of the
residual SD of a model times a factor, averaged over the other parameters that
the unit variance and the factor depend on.
}
\seealso{\code{\link{bt_r2_budget}()} for budgets relative to a given residual SD.}
\examples{
d <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)))
b <- bt_total_budget(d, prior_R2(), prior("normal", list(0, 0.5), list(0, Inf)))
b$priors
bt_total_budget_draws(b, cbind(mu_x = 0.2, tau = 0.3))$R2
}
