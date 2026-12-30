\name{bt_group_loglik}
\alias{bt_group_loglik}
\title{Integrate group effects out of a non-Gaussian likelihood}
\description{
Compute the log-likelihood of all observations of each group at posterior draws,
with the normal effects of the group integrated out numerically. Leave-one-group-out
cross-validation uses these values.
}
\usage{
bt_group_loglik(likelihood, linear, group, random, sd = NULL, shape = NULL)
}
\arguments{
\item{likelihood}{A \code{\link{bt_latent_gaussian}()} record of the data. Its own
random terms are not used.}
\item{linear}{The linear predictor without the effects to integrate, and with any
offset: one row per observation and one column per draw.}
\item{group}{The consecutive group number of each observation.}
\item{random}{A list with one entry per random term of these groups: the design
\code{Z} (observations by effects) and \code{loadings}, an array of draws by effects
by effects with a factor \eqn{L} of the covariance matrix \eqn{LL'} of the effects.}
\item{sd}{The scale of Student-t errors, one value or one per draw.}
\item{shape}{The shape of a negative binomial or Student-t likelihood, one value or
one per draw.}
}
\details{
The integral has no closed form for these likelihoods. It is computed by adaptive
Gauss-Hermite quadrature (Pinheiro and Bates, 1995): a product rule with 15, 11, 7 or 5
nodes per dimension for one to four dimensions. The number of dimensions is the rank of the effects in the
observations of the group, so a group never has more dimensions than observations. More
than four signal an error of class \code{bt_quadrature_unavailable}.

Both rules use the same center, found by searching for a mode from zero.
The curvature there sets the scale. For Student-t errors the calculation
uses the conditional expected precision in place of the observed curvature.
Both rules can miss the same secondary mode and give similar scores even
when the error is large.
}
\value{
A list with \code{values}, a matrix of log-likelihoods with one row per group and one
column per draw, and \code{quadrature_change}, the largest change of a value when up to
50 of the draws use a rule with more than twice as many nodes per dimension.
The comparison uses up to 25 evenly spaced draws and up to 25 with the
largest effects, counting overlaps once. The change gives no error bound.
}
\references{
Pinheiro, J. C., and Bates, D. M. (1995). Approximations to the log-likelihood
function in the nonlinear mixed-effects model. \emph{Journal of Computational and
Graphical Statistics}, 4, 12-35.
}
\seealso{\code{\link{bt_gaussian_loglik}()} for the exact integral of a Gaussian
likelihood.}
\examples{
y <- c(1, 0, 3, 5, 2, 4)
likelihood <- bt_latent_gaussian(bt_design(~ 1, data.frame(y)), y, "poisson")
# two draws of the intercept and of the SD of the group effects
linear <- matrix(c(.6, .9), 6, 2, byrow = TRUE)
term <- list(Z = matrix(1, 6, 1), loadings = array(c(.5, .8), c(2, 1, 1)))
bt_group_loglik(likelihood, linear, rep(1:2, each = 3), list(term))
}
