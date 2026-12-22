\name{bt_mean_mcse}
\alias{bt_mean_mcse}
\title{Monte Carlo error of a posterior mean}
\usage{bt_mean_mcse(x, chain = NULL)}
\arguments{
\item{x}{Finite numeric scores, in draw order within each chain.}
\item{chain}{One numeric, character or factor identifier per score. With
\code{NULL}, the scores form a single chain.}
}
\description{
Estimate the standard error of the pooled mean across independent stationary
chains. Within each chain use the initial monotone positive sequence of
paired autocorrelations with an independent-draw variance floor. Compare
the resulting error with the dispersion of the chain means, weighted by
chain length, and report the larger estimate.
}
\details{
When estimating a conditional mean, include all rows. Use the centered score
divided by the observed event frequency inside the event and zero elsewhere.
Constant draws have zero empirical variation. This cannot establish that
all states have been visited or that the chains have converged.
}
\value{An estimated standard error, or \code{NA} if a chain has fewer than two draws.}
\examples{
bt_mean_mcse(c(1, 0, 0, 1, 1, 1), rep(1:2, each = 3))
}
