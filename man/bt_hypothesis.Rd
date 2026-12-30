\name{bt_hypothesis}
\alias{bt_hypothesis}
\alias{BayesTools_hypothesis_BF}
\alias{print.BayesTools_hypothesis_BF}
\alias{as.data.frame.BayesTools_hypothesis_BF}
\alias{$.BayesTools_hypothesis_BF}
\alias{[.BayesTools_hypothesis_BF}
\alias{[[.BayesTools_hypothesis_BF}
\alias{bt_hypothesis_source}
\alias{bt_hypothesis_table}
\alias{bt_on_bounds}
\alias{bt_partition_cells}
\title{Test hypotheses about contrasts of parameters}
\description{
Read statements about contrasts of parameters and compute their Bayes factors.
The package that fits the model supplies the prior and the posterior of a contrast.
}
\usage{
bt_hypothesis(statement, source, pairwise = FALSE)
bt_hypothesis_source(contrast, prior, draws, point, chain, labels = NULL,
  joint = NULL)
bt_hypothesis_table(tests, pairs = list(), conditional = TRUE, logBF = FALSE,
  BF01 = FALSE, densities = FALSE, probabilities = FALSE, methods = FALSE)
bt_on_bounds(points, bounds)
bt_partition_cells(below, above, atom)
}
\arguments{
\item{statement}{One statement. A hypothesis is a point such as \code{x = 0}, a
direction such as \code{x > z}, an interval such as \code{-1 < x < 1}, a
combination of regions with \code{&}, \code{|} and \code{!}, or
\code{unconstrained}. Hypotheses are separated by \code{vs}.}
\item{source}{The result of \code{bt_hypothesis_source}.}
\item{pairwise}{Also compare every pair of more than two hypotheses.}
\item{contrast}{A function of the texts \code{left} and \code{right} of two sides
that returns their difference, or \code{left} alone if \code{right} is
\code{NULL}: a list of named \code{weights}, the constant \code{offset}, and
the \code{label} of the tested quantity. The optional \code{gate} names its
inclusion events, and \code{declared_base} and \code{declared_scale} identify
quantities written in several units.}
\item{prior}{A function of a contrast (\code{target}), increasing \code{bounds} and
a list of \code{contrasts}. It returns the prior probabilities of the cells
below, at, between and above the bounds. Given \code{contrasts}, it returns
them as \code{continuous}, and lists the point masses that they leave out as
\code{atoms}, each with its \code{probability} and the \code{values} of the contrasts.
Probabilities from simulated prior draws have their number as the attribute
\code{draws}, which adds a bound on their error to that of the Bayes factor.}
\item{draws}{A function of a contrast and the \code{bounds} that returns the
posterior \code{values} under the conditioning event, whether each is a point
mass (\code{atom}), the \code{event} for all draws, the contributing
\code{groups}, and optionally a \code{note}.}
\item{point}{A function of a contrast, a value and a label. It returns the
\code{log_bf} against the value, \code{prior_density}, \code{posterior_density},
\code{method} and optional \code{diagnostics} with \code{relative_mcse} and
\code{warnings}. For a value of positive prior probability \code{p}, it returns
\code{p} and the \code{indicator} of the draws at the value, and the number of
\code{draws} if \code{p} is simulated. Both have
\code{event}, \code{groups} and \code{note} as above.}
\item{chain}{The chain of each posterior draw.}
\item{labels}{Printed names of parameters that contain operators.}
\item{joint}{An optional function of a list of contrasts of one term and their
\code{groups} that returns a matrix of joint prior draws under the conditioning event, with one column for
each contrast. It allows regions such as \code{(f[b] > 0) & (f[c] > f[b])}.}
\item{tests, pairs}{Lists of the \code{tests} and \code{pairs} of statements.}
\item{conditional}{Whether the tests condition on inclusion, which the footnotes state.}
\item{logBF, BF01}{Report logarithms, or evidence for the null hypothesis.}
\item{densities, probabilities, methods}{Add columns with the densities at a
point, the probabilities of the regions, or the methods.}
\item{points, bounds}{Numeric values.}
\item{below, above, atom}{Probabilities below, above and at each increasing bound.}
}
\details{
A single hypothesis is compared with its complement, and a point is the null
hypothesis. The compared hypotheses have to differ and concern the same quantity.
A point of positive prior probability and its negation are compared by their
probabilities. Each of more than two hypotheses, which may not overlap, is compared
with an equally weighted mixture of the others. The error of a Bayes factor
combines the Monte Carlo errors of the regions, including their covariance, with
those of the densities. If no posterior draw supports one of the hypotheses, the
Bayes factor is zero or infinite, and it is missing if no draw supports either,
with a note in the table. Hypotheses that cannot be compared give an error of class
\code{BayesTools_hypothesis_statement}, and also
\code{BayesTools_hypothesis_unavailable} if the draws or the prior are the reason.

\code{bt_on_bounds} moves a point mass that misses a bound only by rounding onto
the bound, such as \code{0.1^2} and \code{0.01}.
}
\value{
\code{bt_hypothesis} returns the lists \code{tests} and \code{pairs}.
\code{bt_hypothesis_table} returns a \code{bt_table}, or with pairs a
\code{bt_table_set}, of class \code{BayesTools_hypothesis_BF}.
\code{bt_partition_cells} returns the probabilities of the cells below, at,
between and above the bounds.
}
\examples{
x <- stats::rnorm(1000, 0.5)
source <- bt_hypothesis_source(
  contrast = function(left, right = NULL) {
    side <- if (is.null(right)) left else paste0("(", left, ") - (", right, ")")
    c(bt_affine(side, function(label) list(weights = c(x = 1), offset = 0)), list(label = left))
  },
  prior = function(target, bounds, contrasts = NULL) {
    p <- stats::pnorm(bounds / abs(target$weights))
    cells <- if (length(bounds)) bt_partition_cells(p, 1 - p, 0 * p) else 1
    if (is.null(contrasts)) cells else list(continuous = cells, atoms = list())
  },
  draws = function(target, bounds) {
    list(values = x * target$weights, atom = logical(1000), event = rep(TRUE, 1000), groups = "x")
  },
  point = function(target, at, label) stop("not available"),
  chain = rep(1, 1000)
)
test <- bt_hypothesis("x > 0", source)
bt_hypothesis_table(test$tests)
}
