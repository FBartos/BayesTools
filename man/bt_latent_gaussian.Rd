\name{bt_latent_gaussian}
\alias{bt_latent_gaussian}
\title{Non-Gaussian mixed-model likelihoods with integrated group effects}
\description{
Prepare the data of a binomial, count or Student-t mixed model so that
\code{\link{bt_regression}()} samples it with a conditionally Gaussian
likelihood, in which every group effect is integrated analytically.
}
\usage{
bt_latent_gaussian(design, y, family, trials = NULL, offset = NULL,
                   random = list(), max_work = Inf)
}
\arguments{
\item{design}{A \code{\link{bt_design}()} result.}
\item{y}{The number of successes, the count, or the response of each
observation.}
\item{family}{The likelihood given the linear predictor
\eqn{\eta}{eta}: \code{"logit"} and \code{"probit"} for binomial data,
\code{"poisson"} and \code{"negbinomial"} for counts with the mean
\eqn{\exp(\eta)}{exp(eta)}, and \code{"student"} for responses with
Student-t errors around \eqn{\eta}{eta}.}
\item{trials}{The number of trials of each binomial observation, one by
default.}
\item{offset}{Optional fixed part of the linear predictor.}
\item{random}{A named list with one entry per random term: the design
\code{Z} (observations by random coefficients) and the consecutive
\code{group} number of each observation, or \code{members}, as in
\code{\link{bt_gaussian}()}.}
\item{max_work}{Upper limit on the estimated cost of the group factorization
and solves per evaluation. A larger model is refused before factorization.}
}
\details{
Each likelihood is Gaussian in the linear predictor given latent variables of
its observations:
\itemize{
\item logit and negative binomial with a small shape: one Polya-Gamma variable (Polson, Scott and
Windle, 2013). Polya-Gamma shapes up to four use exact draws for every whole
unit. The remaining fraction, or the full shape above four, uses a sum of
Gamma variables with a matched tail or an inverse Gaussian for large absolute tilts.
The skewness of the sum, and of a fraction of a unit, is within
\eqn{3 \times 10^{-4}}{3e-4} of the exact one, and the variance of the inverse
Gaussian variable has a relative error below that.
\item probit: the sum of the latent Normal responses of the trials (Albert and
Chib, 1993). For more than 100 trials with the same outcome, a shifted
and scaled Gamma draw matches the first three moments of their sum.
A Normal draw replaces it when the fitted Gamma shape reaches \eqn{10^8}.
\item Poisson: the last arrival before time one, if any, and the gap from
that arrival (or zero) to the next. A normal mixture approximates the errors
on the log scale (Fruehwirth-Schnatter et al., 2009). The
mixture is the only approximation. It changes the expected score of an
observation by less than \eqn{3 \times 10^{-4}}{3e-4} of its standard deviation, for a
process whose number of arrivals is close to its mean. The sampler therefore uses that
\eqn{\exp(y\eta - e^\eta)}{exp(y eta - exp(eta))} is the likelihood of any other
count \eqn{c} times \eqn{\exp((y - c)\eta)}{exp((y - c) eta)}, and chooses
\eqn{c} close to the mean of the observation, also when the model fits the
count \eqn{y} badly. The sampler may split the rate among several processes.
The count and number of processes adapt to the range of log means seen
in the chain. After adaptation the range only expands.
\item negative binomial with shape above four times the larger of the count
and one: a Poisson count given its Gamma distributed rate.
\item Student-t: the precision of the observation.
}
A negative binomial count with the mean \eqn{\mu}{mu} and the shape
\eqn{\phi}{phi} has the variance \eqn{\mu + \mu^2 / \phi}{mu + mu^2 / phi}. The
degrees of freedom are the shape of the Student-t likelihood. The shape is
updated given the linear predictor with the latent variables integrated out.

The sampler integrates the group effects of the Gaussian likelihood as
\code{\link{bt_gaussian}()} does, updates the parameters, draws the group
effects given the parameters, and then draws new latent variables given the
linear predictor.

To sample a model, pass a list to the \code{gaussian} argument of
\code{\link{bt_regression}()}: \code{likelihood}, the record;
\code{coefficients}, optional JAGS expressions that replace the regression
coordinates; \code{loadings}, one square character matrix per random term with
the lower-triangular factor of its covariance matrix; \code{sd}, the name of
the scale of Student-t errors, in whose units the loadings are; \code{shape},
the name or value of the shape of a negative binomial or Student-t likelihood;
\code{effects}, the
names of the \code{auxiliary} laws of the standard Normal group effects, by
term, then coefficient, with the group varying fastest; and \code{replay} with
\code{replay_data}, the JAGS statements and data of the observations given the
group effects. The fit contains one draw of the group effects per iteration.
Calculations after the fit, such as marginal likelihoods, use the statements
in \code{replay}.

The sampler of \code{\link{bt_gaussian_sampler}()} also draws the
latent variables. For rare events, these variables carry much more
information than the data and slow the chain down. Except for Student-t
errors, the sampler therefore fits a Gaussian approximation of the likelihood during adaptation and alternates
these updates with joint updates under the approximation, which are accepted
by their exact Metropolis-Hastings ratio. The total of an R-squared budget is
also updated without latent variables, which helps when predictors
separate the outcomes.
}
\value{
A record with the estimated cost of the group factorization and solves per
evaluation in \code{work}. A model above \code{max_work} raises a
\code{bt_gaussian_work_error}.
}
\references{
Albert, J. H., and Chib, S. (1993). Bayesian analysis of binary and
polychotomous response data. \emph{Journal of the American Statistical
Association}, 88, 669-679.

Fruehwirth-Schnatter, S., Fruehwirth, R., Held, L., and Rue, H. (2009). Improved
auxiliary mixture sampling for hierarchical models of non-Gaussian data.
\emph{Statistics and Computing}, 19, 479-492.

Polson, N. G., Scott, J. G., and Windle, J. (2013). Bayesian inference for
logistic models using Polya-Gamma latent variables. \emph{Journal of the
American Statistical Association}, 108, 1339-1349.
}
\seealso{\code{\link{bt_gaussian}} for Gaussian models.}
\examples{
data <- data.frame(x = c(-1, 0, 1, -1, 0, 1), g = rep(1:2, each = 3))
y <- c(1, 2, 4, 0, 1, 3)
design <- bt_design(~ x, data)
likelihood <- bt_latent_gaussian(design, y, "logit", trials = rep(5, 6),
                                 random = list(g = list(Z = matrix(1, 6, 1), group = data$g)))
normal <- prior("normal", list(0, 1))
ids <- design$ids
model <- bt_regression(
  design, character(), list(),
  c(setNames(list(normal, normal), ids), list(tau = prior("normal", list(0, 1), list(0, Inf)))),
  auxiliary = list(z1 = normal, z2 = normal),
  gaussian = list(
    likelihood = likelihood, loadings = list(g = matrix("tau")), effects = c("z1", "z2"),
    replay = c("u[1] <- tau * z1", "u[2] <- tau * z2",
               sprintf("for (i in 1:N) { y[i] ~ dbin(ilogit(\%s*X[i,1] + \%s*X[i,2] + u[g[i]]), 5) }",
                       ids[1], ids[2])),
    replay_data = list(y = y, g = data$g)))
fit <- bt_fit(model, chains = 1, sample = 200, burnin = 100, adapt = 100, seed = 1)
}
