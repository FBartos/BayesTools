\name{bt_density_ratio}
\alias{bt_density_ratio}
\alias{bt_draws_log_density}
\title{Density of posterior draws at a point}
\description{\code{bt_draws_log_density()} estimates the log density of posterior
draws at a point. \code{bt_density_ratio()} divides the posterior density by the
prior density at a null value, the Savage-Dickey Bayes factor in favor of the null.}
\usage{
bt_draws_log_density(x, at, method = "KDE", bounds = c(-Inf, Inf))
bt_density_ratio(x, at, prior, method = "KDE", support = NULL, continuous = NULL)
}
\arguments{
\item{x}{Posterior draws of the tested quantity.}
\item{at}{The point, or the null value.}
\item{prior}{A prior from \code{\link{prior}}, or a vectorized function that returns the
prior density. The density may be missing where it can be infinite.}
\item{method}{\code{"KDE"} is a kernel density estimate. \code{"normal"} uses a
Normal approximation of the posterior, which does not hold at a bound of the prior.}
\item{bounds}{The ends of the support, at which the kernel is reflected.}
\item{support}{The ends of the part of the prior that contains the null, such as those of
\code{\link{bt_continuous_support}()}, or a matrix with the ends of several intervals in
its rows, whose connected part around the null is used. The kernel is reflected there, and only the draws
between them are smoothed. By default, they are those of the declared prior, or the
nearest places where the density of the function becomes zero. That search does not go
beyond the window of the kernel and can miss a gap that is narrow relative to it.}
\item{continuous}{\code{TRUE} for the draws of the continuous part of a law with
atoms, such as the draws that include a coefficient. Only these draws are
smoothed. \code{prior} is then the density of the continuous part, which
integrates to its probability.}
}
\details{The prior has its exact density at the null. Only the posterior is
estimated, and a kernel density estimate is too low at a peak or a cusp of the
posterior and too high where the density is almost zero. Prefer a likelihood-based density, such as that of
\code{\link{bt_ordinate}()}, wherever the model has one.}
\value{A log density, or a density ratio.}
\examples{
set.seed(1)
draws <- rnorm(10000, 0.2, 0.3)
exp(bt_draws_log_density(draws, 0))
bt_density_ratio(draws, 0, prior("normal", list(0, 1)))
dnorm(0, 0.2, 0.3) / dnorm(0)
}
\seealso{\code{\link{bt_ordinate}}, \code{\link{bt_reflect_kde}}}
