\name{bt_smoothed_density}
\alias{bt_smoothed_density}
\alias{bt_density_ratio}
\title{Densities averaged over a Normal window}
\description{\code{bt_smoothed_density()} averages a prior density over a Normal
window, which is the density of the prior plus independent Normal noise.
\code{bt_density_ratio()} estimates the posterior density divided by the prior
density at a null value, the Savage-Dickey Bayes factor in favor of the null.}
\usage{
bt_smoothed_density(prior, at, sd, nodes = 40L, breaks = NULL)
bt_density_ratio(x, at, prior, method = "KDE", breaks = NULL, continuous = NULL)
}
\arguments{
\item{prior}{A prior from \code{\link{prior}}, or a vectorized function that
returns the prior density. If the function has an argument \code{window},
\code{bt_density_ratio()} calls it with the SD of the window for the averaged density.}
\item{at}{Centers of the window, or the null value.}
\item{sd}{Standard deviation of the window, one value or one for each center.}
\item{nodes}{Number of Gauss-Legendre nodes next to a bound or break of the prior. The
integration range is divided at quantiles of the prior and around the center of the
window, and every other part has a fifth of the nodes. The components of a mixture are
integrated separately, and a Normal prior has a closed form.}
\item{breaks}{Points where the prior density has a cusp or a jump. The bounds
of a declared prior are included.}
\item{x}{Posterior draws of the tested quantity.}
\item{method}{\code{"KDE"} divides a kernel density estimate by the prior
averaged over the same kernel. \code{"normal"} uses a Normal approximation of
the posterior.}
\item{continuous}{\code{TRUE} for the draws of the continuous part of a law with
atoms, such as the draws that include a coefficient. Only these draws are
smoothed. \code{prior} is then the density of the continuous part, which
integrates to its probability.}
}
\details{A prior with a cusp at the null, such as that of a coefficient under
a \code{\link{bt_r2}} budget, gives a posterior with the same cusp. A kernel
density estimate smooths it. Averaging the prior over the same kernel keeps the
ratio comparable.}
\value{Averaged densities, or one density ratio.}
\examples{
normal <- prior("normal", list(0, 1))
bt_smoothed_density(normal, c(0, 1), 0.5)
dnorm(c(0, 1), 0, sqrt(1.25))
}
\seealso{\code{\link{bt_r2_probability}}, \code{\link{bt_reflect_kde}}}
