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
bt_rows(y, family, predictors, size = NULL, max_work = Inf, average = FALSE)

bt_row_loglik(likelihood, parameters)
}
\arguments{
\item{y}{The response of each observation.}
\item{family}{The likelihood, by its parameters: \code{"gaussian"} with
\code{mu} and \code{sigma}; \code{"student"} with \code{mu}, \code{sigma} and the
degrees of freedom \code{nu}; \code{"negbinomial"}, \code{"gamma"} or
\code{"inverse_gaussian"} with \code{mu} and \code{shape}; \code{"beta"} or
\code{"beta_binomial"} with \code{mu} and the precision \code{phi};
\code{"zero_inflated_poisson"} with \code{mu} and the probability of an
additional zero \code{zi}; \code{"zero_inflated_negbinomial"} with \code{mu},
\code{shape} and \code{zi}; \code{"hurdle_poisson"} with \code{mu} and the
probability of a zero \code{hu}; \code{"hurdle_negbinomial"} with \code{mu},
\code{shape} and \code{hu}; \code{"cloglog"}, a binomial likelihood with
\code{mu}; or \code{"cumulative_logit"} and \code{"cumulative_probit"}, a
likelihood of ordered categories with \code{mu}, the discrimination \code{disc}
and the thresholds \code{threshold1}, \code{threshold2} and so on.}
\item{predictors}{A list named by the parameters that have a linear predictor,
\code{mu} first. Each is a list of its \code{design}, a \code{\link{bt_design}()}
result, and optionally an \code{offset} and a named list \code{random} with the
design \code{Z} and the consecutive \code{group} numbers, or \code{members}, of
each random term as in \code{\link{bt_gaussian}()}.
Give each design its own \code{prefix}.}
\item{size}{The weight of each observation in a Gaussian likelihood, whose
variance is \eqn{\sigma^2} divided by the weight, or the number of trials of
each observation for \code{"beta_binomial"} and \code{"cloglog"}; one by default.
For ordered categories, their number.}
\item{max_work}{The largest number of operations for one evaluation of the
likelihood of one predictor with integrated group effects.}
\item{average}{Whether a Gaussian likelihood with a predictor for \code{sigma} has
the additional parameter \code{average}, the unit of the mean. See Details.}
\item{likelihood}{A \code{bt_rows()} record.}
\item{parameters}{A list with one matrix per predictor, on the scale of its
link, with one row per observation and one column per draw, and one vector of
values for every other parameter: positive, except for a threshold, and below one
for a probability.}
}
\details{
The linear predictor of \code{sigma}, \code{shape} and \code{phi} is their
logarithm, that of \code{nu} is \eqn{\log(\nu - 1)}{log(nu - 1)}, and that of
\code{zi} and \code{hu} their log odds. The mean of Gaussian and Student-t
responses has the identity link. That of counts and positive responses has the
log link, and that of a beta or beta-binomial proportion the logit link.
\code{"cloglog"} has the probability \eqn{1 - \exp(-\exp(\mu))}{1 - exp(-exp(mu))}.

With \code{average = TRUE} the predictor \eqn{\eta} of \code{sigma} spreads the
variances around an average that is a parameter of its own:
\deqn{\sigma_i = \mathrm{average} \exp(\eta_i) / \sqrt{\sum_j w_j \exp(2 \eta_j) / \sum_j w_j}}{
sigma[i] = average * exp(eta[i]) / sqrt(sum(w * exp(2 * eta)) / sum(w))}
with the weights \eqn{w} in \code{size}, so that the weighted mean of the variances
\eqn{\sigma_i^2}{sigma[i]^2} is the square of \code{average}. A prior of \code{average}, and
priors of the mean in its units, then do not depend on the terms in the predictor.
The likelihood does not change with the level of \eqn{\eta}: give the intercept the
prior \code{prior("point", list(0))}. Name the parameter by \code{average} in \code{scalars}. The
\code{loadings} of the random effects on \code{mu} are in its units, and it is the
\code{sd} of the \code{\link{bt_gaussian_sampler}()} of \code{mu}.

The probability of the ordered categories 1 to \eqn{k} is
\eqn{F(\mathrm{disc} (\tau_k - \mu))}{F(disc * (tau[k] - mu))} with the threshold
\eqn{\tau_k}{tau[k]} and the logistic or normal distribution function \eqn{F}. The
linear predictor of \code{disc} is its logarithm, and the number 1 in
\code{scalars} fixes it. The thresholds take the place of the intercept of
\code{mu}, whose prior has to be \code{prior("point", list(0))}. Give all of them
the same continuous prior. The likelihood has the thresholds in increasing order,
and the joint prior is that of independent thresholds given this order, with its
normalizing constant. Supply initial values that increase. The \code{scalars} can
also fix all thresholds at increasing values.

A gamma response with the mean \eqn{m} has the variance \eqn{m^2/}\code{shape},
an inverse Gaussian one \eqn{m^3/}\code{shape}, and a beta response
\eqn{m(1-m)/(1+}\code{phi}\eqn{)}. The probability of a beta-binomial response
has this beta law. In a zero-inflated or hurdle model, \code{mu} belongs to the
law of the counts without the additional zeros or the hurdle. The positive counts
of a hurdle model have this law truncated at zero.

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
