\name{bt_gaussian}
\alias{bt_gaussian}
\alias{bt_gaussian_loglik}
\alias{bt_gaussian_effects}
\title{Gaussian mixed-model likelihood with integrated group effects}
\description{
Reduce the data of a Gaussian linear or linear mixed model once and supply
its likelihood to \code{\link{bt_regression}()}. Every group effect is
integrated analytically, so that only coefficients and covariance
parameters are sampled.
}
\usage{
bt_gaussian(design, y, weights = NULL, offset = NULL, random = list(),
            max_work = Inf)
bt_gaussian_loglik(gaussian, coefficients, sd, loadings = NULL)
bt_gaussian_effects(gaussian, coefficients, sd, loadings, seed = NULL)
}
\arguments{
\item{design}{A \code{\link{bt_design}()} result.}
\item{y}{One finite response per observation.}
\item{weights}{Optional positive precision weights. The residual variance of
an observation is \code{sd^2 / weights}.}
\item{offset}{Optional fixed part of the mean.}
\item{random}{A named list with one entry per random term: the design
\code{Z} (observations by random coefficients) and the consecutive
\code{group} number of each observation. Instead of \code{group}, a matrix
\code{members} (observations by groups) has the weight of every group in each
observation, whose effect is the weighted sum of theirs: the weights of several
memberships, or, for groups with the covariance matrix \eqn{K}, the rows of the
Cholesky factor \code{t(chol(K))} of the observations' groups.}
\item{max_work}{Upper limit on the estimated cost of the group factorization
and solves per evaluation. A larger model is refused before factorization.}
\item{gaussian}{A \code{bt_gaussian()} result.}
\item{coefficients}{A matrix with one row per draw and one column per design
column.}
\item{sd}{One positive residual SD per draw.}
\item{loadings}{A matrix with one row per draw and one column per loading, by
term and in column order of each lower triangle.}
\item{seed}{An optional seed that leaves the random numbers of the session
unchanged.}
}
\details{
The effects of one group are \eqn{\sigma A z}{sigma A z}, where \eqn{A} is the
lower-triangular matrix of loadings and \eqn{z} is standard Normal. The
loadings are in units of the residual SD: a random SD \code{tau} has the
loading \code{"tau / sigma"}. A zero row removes its coefficient. Terms may be
crossed or nested, and may have different numbers of random coefficients.

The weighted design is split into an orthonormal basis and a triangular
factor. The basis is formed for any design, including one with more columns
than observations or with aliased columns, and no rank is decided. After the
reduction, a change of the coefficients or of the residual SD costs one
quadratic form of the dimension of the basis. A change of a loading requires
one sparse factorization of the dimension of the group effects, in an
elimination order that is fixed when the data are reduced. Neither depends on
the number of observations.

To sample a model, pass a list to the \code{gaussian} argument of
\code{\link{bt_regression}()}: \code{likelihood}, the record; \code{sd}, the JAGS
name of the residual SD (\code{"sigma"} by default); \code{coefficients},
optional JAGS expressions that replace the regression coordinates; and
\code{loadings}, one square character matrix per random term.

\code{bt_gaussian_effects()} draws the innovations \eqn{z} from their exact
conditional distribution, which completes the joint posterior sample.
}
\value{
\code{bt_gaussian()} returns a record with the estimated cost of the group
factorization and solves per evaluation in \code{work}.
\code{bt_gaussian_loglik()} returns the normalized
log likelihood per draw. \code{bt_gaussian_effects()} returns a matrix with one
row per draw and the columns \code{term[group,coefficient]}. A model above
\code{max_work} raises a \code{bt_gaussian_work_error}.
}
\seealso{\code{\link{bt_latent_gaussian}} for binomial, count and Student-t
models.}
\examples{
data <- data.frame(x = c(-1, 0, 1, -1, 0, 1), g = rep(1:2, each = 3))
y <- c(.1, .4, 1.2, -.6, .3, .2)
design <- bt_design(~ x, data)
likelihood <- bt_gaussian(design, y, random = list(g = list(Z = matrix(1, 6, 1), group = data$g)))
bt_gaussian_loglik(likelihood, rbind(c(.2, .4)), .5, matrix(.3 / .5))

half <- prior("normal", list(0, 1), list(0, Inf))
laws <- list(prior("normal", list(0, 1)), prior("normal", list(0, 1)))
model <- bt_regression(design, character(), list(),
                       c(setNames(laws, design$ids), list(sigma = half, tau = half)),
                       gaussian = list(likelihood = likelihood,
                                       loadings = list(g = matrix("tau / sigma"))))
fit <- bt_fit(model, chains = 1, sample = 200, burnin = 100, adapt = 100, seed = 1)
}
