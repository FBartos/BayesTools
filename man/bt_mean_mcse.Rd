\name{bt_mean_mcse}
\alias{bt_mean_mcse}
\alias{bt_chain_stats}
\title{Monte Carlo error of a posterior mean}
\usage{
bt_mean_mcse(x, chain = NULL)

bt_chain_stats(draws, chain = NULL)
}
\arguments{
\item{x}{Finite numeric scores, in draw order within each chain.}
\item{chain}{One numeric, character or factor identifier per score. With
\code{NULL}, the scores form a single chain.}
\item{draws}{Matrix of draws with one column per quantity.}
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
\value{\code{bt_mean_mcse} returns an estimated standard error, or \code{NA} if a
chain has fewer than two draws. \code{bt_chain_stats} returns a data frame with the
time-series error of the mean, also relative to the standard deviation, the
effective sample size of \code{\link[coda]{effectiveSize}}, and the R-hat of
\code{\link[coda]{gelman.diag}} for chains of equal length. They are \code{NA} for a
quantity with missing or constant values. R-hat is infinite when no chain moves
and their values differ. For a quantity with two values, such as an indicator, it has
no correction for the degrees of freedom, which raises false alarms for rare events.}
\examples{
bt_mean_mcse(c(1, 0, 0, 1, 1, 1), rep(1:2, each = 3))
}
