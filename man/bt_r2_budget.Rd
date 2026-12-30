\name{bt_r2_budget}
\alias{bt_r2_budget}
\alias{bt_r2_coefficients}
\alias{bt_r2_sds}
\alias{bt_r2_gate_prior}
\alias{bt_r2_sampler}
\alias{bt_r2_states}
\alias{bt_r2_draws}
\alias{bt_r2_atoms}
\alias{bt_r2_law}
\title{Compile an R-squared budget}
\usage{
bt_r2_budget(program, r2, design, terms = numeric(), blocks = list(),
  weights = NULL, prefix = NULL, before = if (is.null(prefix)) 0L,
  smooths = character())

bt_r2_coefficients(program, budget, term, scale = 1)

bt_r2_sds(program, budget, term, block, moments,
  owner = rep("sd", length(moments)), scale = 1, stem = NULL)

bt_r2_gate_prior(model, budget, weights = NULL, weight = NULL,
  gates = names(model$gates), rate = NULL)

bt_r2_sampler(model, budget, rows = NULL, scale = 1)

bt_r2_draws(budget, values, events)

bt_r2_states(budget, events)

bt_r2_atoms(model, budget, events, leaves = seq_len(nrow(budget$leaves)),
  quantity = "r2", weights = NULL, shares = list())

bt_r2_law(model, budget, leaves = seq_len(nrow(budget$leaves)),
  quantity = "r2", conditional = FALSE, weights = NULL, scale = 1,
  shares = list(), draws = 50000L)
}
\arguments{
\item{program}{a \code{\link{bt_program}()} that receives the coordinates.}
\item{r2}{a \code{\link{prior_R2}()} declaration.}
\item{design}{the \code{\link{bt_design}()} of the regression.}
\item{terms}{inclusion probabilities of the terms with a fixed effect, named
by the terms of the design. A term with probability zero keeps its share.}
\item{blocks}{named list with the terms that have random slopes in each
random-effect block. \code{"random_intercept"} denotes random intercepts. A
vector named by the terms gives the number of their SDs, one by default.}
\item{weights}{optional observation weights of the predictors' variances. For
\code{bt_r2_law()} and \code{bt_r2_atoms()}, the weights of a contrast of the
coefficients, named by the design. The law needs the coefficients of one term.}
\item{prefix}{the name of the parameter whose linear predictor the budget
belongs to, for all predictors of \code{\link{bt_rows}()} but the first one.}
\item{before}{the number of coefficients in the designs of the preceding
predictors. A budget with a \code{prefix} has to state it.}
\item{smooths}{the terms whose coefficients are a normal sample with one SD, such as
\code{smooth(s(x))}. Their share is that of the SD, as for random effects.}
\item{gates}{the gates of the formula of the budget, by default all gates of the model.
A \code{dilution} needs all of them in the budget.}
\item{weight}{optional function of further log weights of the configurations, as in
\code{\link{bt_gate_prior}()}, such as \code{bt_gate_heredity()}. Without a total gate or
a shared inclusion rate it can depend on gates outside of the budget, which its
attribute \code{gates} names. The probability of a total gate does not change.}
\item{rate}{optional Beta prior of one inclusion rate that all \code{gates} share, those of
terms outside of the budget too. It takes the place of a rate that the declaration states.}
\item{budget}{the result of \code{bt_r2_budget()}.}
\item{term}{name of a term with a fixed effect. For \code{bt_r2_sds()}, of a term
with random effects.}
\item{block}{name of a random-effect block.}
\item{moments}{mean square of each column of the term in the design of the block.}
\item{owner}{the SD that each column has. Columns with equal entries share one.}
\item{stem}{optional beginning of the names of the shares of several SDs.}
\item{scale}{the residual SD as a number or the name of a node. For
\code{bt_r2_law()}, a multiplier of the quantity.}
\item{model}{the \code{\link{bt_regression}()} model with the coordinates of the
budget.}
\item{rows}{for every leaf, the rows of the matrix of loadings of its block
that its SD scales. By default, all rows, which is an error for several terms that
share a block.}
\item{values}{the quantities of the program in every draw, from
\code{\link{bt_program_values}()}.}
\item{events}{logical matrix with the draws of the gates.}
\item{leaves}{rows of \code{budget$leaves}: one leaf, all leaves or the random
leaves of one term, or the whole budget.}
\item{quantity}{\code{"r2"} for the realized R-squared of the leaves,
\code{"sd"} for the SD of one leaf, or \code{"coefficient"} for the contrast in
\code{weights}.}
\item{conditional}{whether the law is conditional on the inclusion of the
leaves.}
\item{shares}{further independent laws of shares within a leaf.}
\item{draws}{number of prior draws of the shares where they have no joint law in
closed form. This is the case when the leaves of one term have separate gates.}
}
\description{
A \code{\link{prior_R2}()} declaration divides the explained variance among the
terms of a model. \code{bt_r2_budget()} binds it to a design. The parts of the
budget are its leaves: the fixed effect of each term, and its random slopes in
each random-effect block. The other functions use the compiled budget to declare
the coefficients, the joint prior of the gates and the joint sampler, and to
calculate prior laws.
}
\details{
\code{budget$leaves} is a data frame with one row per leaf. \code{label},
\code{term} and \code{block} identify it, and \code{id} names its gate. The
derived quantity \code{amount} is the variance of the leaf when included,
in units of the residual variance. For random leaves \code{variance} applies
the leaf gate. For fixed leaves it retains \code{amount} even when excluded.
Use \code{bt_r2_draws()} for the effective variance, which is zero for
every excluded leaf. The variance of a random slope divided by the mean square of its
predictor is the squared SD of the slope.

With the exact kernel, a Dirichlet law divides the budget among the terms, and
\code{share} divides the part of a term between its fixed and random effects. With
the normal and Laplace kernels, the Dirichlet law has one cell for each
coefficient and for each SD of random effects, as in the R2D2M2 prior (Aguilar
and \enc{Bürkner}{Buerkner}, 2023), and the concentrations of random effects are
named by the labels of their leaves, for example \code{"sd(x | g)"}. With the exact
kernel, a term and its random slopes have one concentration with the name of the term,
and several SDs of one leaf divide its variance uniformly.

The two parts of a spline \code{s(x)}, \code{linear(s(x))} and \code{smooth(s(x))}, count as
one term \code{s(x)} of the Dirichlet law with the exact kernel. They divide its share uniformly and
keep their own gates. Its concentration is named \code{"s(x)"}.

The coefficients of a term in \code{smooths} are normal with one SD under every kernel. The
share of the term is the expected variance of its contribution given this SD: the squared SD
times the sum of the variances of its columns, which is \code{budget$basis[[term]]$size}.

A \code{share} fixed at zero or one leaves one part of a term without variance.
This part is excluded from the model.

A declaration with \code{gate_action = "redistribute"} divides the whole budget
among the terms with an included leaf in proportion to their shares. The included leaves of a term
divide its share, so that each configuration of the gates has the prior of the model with its included leaves only.

\code{dilution} multiplies the prior probability of each model by a weight to this
power, and its default of zero leaves the probabilities as they are. The weight
uses the columns of the regression. A model includes a term with its fixed effect,
its random effects, or both, and the columns of the term count once. Terms of the
same predictors form a group: \code{x}, \code{I(x^2)} and \code{(x | g)}, or
\code{x:z} and \code{I(x^2):z}. A group loses the columns of included terms with only
some of its predictors, as \code{x:z} those of \code{x} and \code{z}. The weight is the
determinant of the cross-product of the orthonormalized groups
(\code{\link{bt_gate_dilution}}).
Every term keeps its own gate, and all gates must belong to the budget. Terms of
every model with priors of their own are projected out. Only transformations written in the formula are
recognized: a column \code{x_sq} of the data is another predictor than \code{x}. Random
effects of terms outside of the regression do not change the weight of a model.

A likelihood with several linear predictors can have one budget for each. The
names of the quantities and gates of the budget start with its \code{prefix}, as in
\code{sigma_budgetTotal} and \code{sigma_x}, as do those of its random-effect blocks in the
likelihood. The names in \code{blocks} and the labels in \code{budget$leaves} remain
those of its formula. Pass the joint priors of the gates of all budgets as a list to
\code{\link{bt_regression}()}.

To fit a model, call \code{bt_r2_budget()}, \code{bt_r2_coefficients()} for
every term and \code{bt_r2_sds()} for every random leaf, bind the program with \code{\link{bt_regression}()}, and bind it again
with the \code{gate_prior} from \code{bt_r2_gate_prior()} unless this is
\code{NULL}. \code{bt_r2_sampler()} returns the \code{budget} argument of
\code{\link{bt_gaussian_sampler}()}.
}
\value{
\code{bt_r2_budget()} returns the compiled budget, \code{bt_r2_coefficients()} the
names of the coefficients, \code{bt_r2_sds()} a list with the \code{leaf}, the
names of the \code{sd} of each column and of its value \code{relative} to
\code{scale}, and the arguments \code{scale} and \code{shares} of
\code{bt_r2_law()} for each SD, \code{bt_r2_gate_prior()} a
\code{\link{bt_gate_prior}()} or \code{NULL} without gates,
\code{bt_r2_sampler()} a sampler declaration or \code{NULL} for a budget that the
joint sampler does not cover, and \code{bt_r2_states()} a logical matrix that
states which leaves each draw includes. \code{bt_r2_atoms()} states for each draw
whether its gates fix the quantity, at zero or, with a fixed total, at another
value.

\code{bt_r2_draws()} returns the realized R-squared of every draw as a list:
the \code{total}, the part of the \code{fixed} effects, the \code{variance} of
every leaf in units of the residual variance, the \code{shares} of the terms in
the explained variance and whether the draw has \code{included} them, the
\code{fixed_share} of terms with both parts, and the \code{weights} of the
blocks in the random variance of a term.

\code{bt_r2_law()} returns a function of thresholds with the value of
\code{\link{bt_r2_probability}()}, and the number of \code{draws} if it depends on
simulated shares. The attribute \code{gap} tells whether a lower
bound of the R-squared can leave a gap around zero in the values of a coefficient, so
that \code{\link{bt_density_ratio}()} should not smooth its draws. Coefficients and SDs are in units of
the residual SD.

Invalid declarations raise a \code{BayesTools_r2_error}, and valid ones without
an implementation a \code{BayesTools_r2_unavailable}.
}
\references{
Aguilar, J. E., & \enc{Bürkner}{Buerkner}, P.-C. (2023). Intuitive joint priors
for Bayesian linear multilevel models: The R2D2M2 prior. \emph{Electronic Journal
of Statistics, 17}(1), 1711--1767.
}
\seealso{\code{\link{bt_r2_probability}()}, \code{\link{bt_gate_prior}()}.}
\examples{
design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, -1, 1, 0)))
p <- bt_program()
budget <- bt_r2_budget(p, prior_R2(), design, terms = c(x = 1, z = 1))
p$primitive("intercept", prior("normal", list(0, 1)))
beta <- c("coefficient1", bt_r2_coefficients(p, budget, "x"),
          bt_r2_coefficients(p, budget, "z"))
model <- bt_regression(design, bt_program_code(p), list(), p$priors,
  gaussian = list(likelihood = bt_gaussian(design, c(0, 1, 1, 2)), sd = "1",
                  coefficients = beta))
# The probability that x explains less than a tenth of the variance
bt_r2_law(model, budget, leaves = 1)(.1)$below
}
