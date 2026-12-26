\name{bt_rows}
\alias{bt_rows}
\alias{bt_row_loglik}
\title{Likelihoods with a linear predictor for several parameters}
\description{
Prepare the data of a mixed model in which the mean and other parameters of the
likelihood, such as the residual standard deviation, have linear predictors with
fixed and random effects. \code{\link{bt_regression}()} compiles the model.
\code{bt_row_loglik()} computes the log-likelihood of every observation.
}
\usage{
bt_rows(y, family, predictors, size = NULL, max_work = Inf)

bt_row_loglik(likelihood, parameters)
}
\arguments{
\item{y}{The response of each observation.}
\item{family}{The likelihood, by its parameters: \code{"gaussian"} with
\code{mu} and \code{sigma}, \code{"student"} with \code{mu}, \code{sigma} and the
degrees of freedom \code{nu}, or \code{"negbinomial"} with \code{mu} and
\code{shape}.}
\item{predictors}{A list named by the parameters that have a linear predictor,
\code{mu} first. Each is a list of its \code{design}, a \code{\link{bt_design}()}
result, and optionally an \code{offset} and a named list \code{random} with the
design \code{Z} and the consecutive \code{group} numbers of each random term.
Give each design its own \code{prefix}.}
\item{size}{The weight of each observation in a Gaussian likelihood, whose
variance is \eqn{\sigma^2} divided by the weight.}
\item{max_work}{The largest number of operations for one evaluation of the
likelihood of one predictor with integrated group effects.}
\item{likelihood}{A \code{bt_rows()} record.}
\item{parameters}{A list with one matrix per predictor, on the scale of its
link, with one row per observation and one column per draw, and one vector of
positive values for every other parameter.}
}
\details{
The linear predictor of \code{sigma} and \code{shape} is their logarithm, and
that of \code{nu} is \eqn{\log(\nu - 1)}{log(nu - 1)}. The mean has the identity
link, or the log link for counts.

The record contains the common \code{design} of all predictors for
\code{\link{bt_regression}()}. Its coefficients keep the names in the single
designs, and the terms of all predictors but the first start with the name of the
parameter, as in \code{sigma_x}. Pass a list to the \code{gaussian} argument of
\code{bt_regression()}: \code{likelihood}, the record; \code{coefficients},
optional JAGS expressions that replace the regression coordinates;
\code{loadings}, one square character matrix per random term of any predictor with
the lower-triangular factor of its covariance matrix; \code{scalars}, the names or
values of all parameters without a linear predictor; and \code{effects}, the names
of the \code{auxiliary} laws of the standard normal group effects, by predictor and
term with the group varying fastest.

Every predictor with random effects needs its own
\code{\link{bt_gaussian_sampler}()}, with the name of the parameter as
\code{predictor}. Supply all of them as
\code{samplers = list(gaussian = list(first, second))}. If the likelihood is
Gaussian in the predictor, such as that of the mean of a Gaussian or Student-t
response, the sampler integrates the group effects. For any other parameter, it
fits a Gaussian approximation of the likelihood during adaptation. The
approximation proposes new values, which the exact likelihood accepts or rejects.
}
\value{
\code{bt_rows()} returns a record. \code{bt_row_loglik()} returns a matrix with one
row per observation and one column per draw.
}
\seealso{\code{\link{bt_gaussian}} and \code{\link{bt_latent_gaussian}} for models of
the mean alone.}
\examples{
data <- data.frame(x = rnorm(40), g = rep(1:8, each = 5))
y <- data$x + exp(0.3 * data$x) * rnorm(40)
random <- list(Z = matrix(1, 40, 1), group = data$g)
rows <- bt_rows(y, "gaussian", list(
  mu = list(design = bt_design(~ x, data), random = list(g = random)),
  sigma = list(design = bt_design(~ x, data, prefix = "sigma"))))
normal <- prior("normal", list(0, 1))
effects <- paste0("z", 1:8)
model <- bt_regression(
  rows$design, character(), list(),
  list(intercept = normal, x = normal, sigma_intercept = normal, sigma_x = normal,
       tau = prior("normal", list(0, 1), list(0, Inf))),
  auxiliary = setNames(rep(list(normal), 8), effects),
  gaussian = list(likelihood = rows, loadings = list(g = matrix("tau")), effects = effects))
samplers <- list(
  bt_gaussian_sampler(model, loadings = list(tau = list(rows = list(g = 1))), predictor = "mu"),
  bt_gaussian_sampler(model, predictor = "sigma"))
fit <- bt_fit(model, chains = 1, sample = 200, burnin = 100, adapt = 100, seed = 1,
              samplers = list(gaussian = samplers))
}
