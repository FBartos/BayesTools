\name{bt_binomial}
\alias{bt_binomial}
\title{Binomial mixed-model likelihood with integrated group effects}
\description{
Prepare the data of a logistic or logistic mixed model so that
\code{\link{bt_regression}()} samples it with a conditionally Gaussian
likelihood, in which every group effect is integrated analytically.
}
\usage{
bt_binomial(design, y, trials = NULL, offset = NULL, random = list(),
            max_work = Inf)
}
\arguments{
\item{design}{A \code{\link{bt_design}()} result.}
\item{y}{The number of successes of each observation.}
\item{trials}{The number of trials of each observation, one by default.}
\item{offset}{Optional fixed part of the linear predictor.}
\item{random}{A named list with one entry per random term: the design
\code{Z} (observations by random coefficients) and the consecutive
\code{group} number of each observation.}
\item{max_work}{The largest number of operations for one evaluation of the
integrated likelihood. A larger model is refused before its factorization is
formed.}
}
\details{
Given one Polya-Gamma variable per observation, a binomial likelihood with a
logit link is Gaussian in the linear predictor (Polson, Scott and Windle,
2013). The sampler integrates the group effects of this Gaussian likelihood as
\code{\link{bt_gaussian}()} does, updates the parameters, draws the group
effects given the parameters, and then draws new Polya-Gamma variables given
the linear predictor. Observations with up to four trials use exact
Polya-Gamma draws. More trials use a sum of Gamma variables with the mean and
variance of the exact distribution, up to a relative error below
\eqn{10^{-7}}{1e-7}, and a skewness within
\eqn{2 \times 10^{-4}}{2e-4} of the exact one, or an inverse Gaussian variable
for large linear predictors.

To sample a model, pass a list to the \code{gaussian} argument of
\code{\link{bt_regression}()}: \code{likelihood}, the record;
\code{coefficients}, optional JAGS expressions that replace the regression
coordinates; \code{loadings}, one square character matrix per random term with
the lower-triangular factor of its covariance matrix; \code{effects}, the
names of the \code{auxiliary} laws of the standard Normal group effects, by
term with the group varying fastest; and \code{replay} with
\code{replay_data}, the JAGS statements and data of the observations given the
group effects. The fit contains one draw of the group effects per iteration.
Calculations after the fit, such as marginal likelihoods, use the statements
in \code{replay}.

The sampler of \code{\link{bt_gaussian_sampler}()} also draws the
Polya-Gamma variables. For rare events, these variables carry much more
information than the data and slow the chain down. The sampler therefore fits a
Gaussian approximation of the likelihood during adaptation and alternates
these updates with joint updates under the approximation, which are accepted
by their exact Metropolis-Hastings ratio. The total of an R-squared budget is
also updated without Polya-Gamma variables, which helps when predictors
separate the outcomes.
}
\value{
A record with the number of operations of one evaluation in \code{work}. A
model above \code{max_work} raises a \code{bt_gaussian_work_error}.
}
\references{
Polson, N. G., Scott, J. G., and Windle, J. (2013). Bayesian inference for
logistic models using Polya-Gamma latent variables. \emph{Journal of the
American Statistical Association}, 108, 1339-1349.
}
\seealso{\code{\link{bt_gaussian}} for Gaussian models.}
\examples{
data <- data.frame(x = c(-1, 0, 1, -1, 0, 1), g = rep(1:2, each = 3))
y <- c(1, 2, 4, 0, 1, 3)
design <- bt_design(~ x, data)
likelihood <- bt_binomial(design, y, trials = rep(5, 6),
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
