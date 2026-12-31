\name{bt_ordinate}
\alias{bt_ordinate}
\alias{bt_ordinate_plan}
\alias{bt_density_control}
\alias{bt_linear_probability}
\alias{bt_linear_density}
\alias{bt_effect_probability}
\alias{bt_linear_partition}
\alias{bt_law_probability}
\alias{bt_linear_coordinates}
\title{Evaluate a conditional mixture ordinate or a prior contrast}
\description{
Specify one conditional kernel per joint posterior draw. Conditional density
estimation normalizes each kernel separately. Importance weighting evaluates
a fitted conditional proposal on the original draws and multiplies by a
joint density ratio. The prior contrast calculation uses declared laws and
gate probabilities.
}
\usage{
bt_ordinate_plan(x, log_kernel = NULL, gaussian = NULL, nuisance = NULL,
  lower = -Inf, upper = Inf, inverse = NULL, direct = FALSE, stratum = NULL,
  normalization_chart = "tangent", proposal = NULL)

bt_ordinate(x, at, log_kernel = NULL, gaussian = NULL, nuisance = NULL,
  lower = -Inf, upper = Inf, chain = rep(1L, length(x)), ids = seq_along(x),
  method = "qCMDE", control = NULL, population = NULL, inverse = NULL,
  normalization_chart = "tangent", direct = FALSE, stratum = NULL)

bt_density_control(method = "qCMDE", control = NULL)

bt_law_probability(law, at, scale = 1, offset = 0)

bt_linear_coordinates(model, weights)

bt_linear_probability(model, weights, at, conditional = TRUE, event = NULL)

bt_linear_density(model, weights, at, conditional = TRUE, event = NULL,
  tails = TRUE)

bt_effect_probability(model, weights, at, conditional = TRUE, nodes = 10L,
  event = NULL)

bt_linear_partition(model, weights, thresholds, conditional = TRUE,
  event = NULL, separate_atoms = FALSE, eval_weights = NULL)
}
\arguments{
\item{x}{Focal values from the continuous branch of the selected population,
or a \code{bt_ordinate_plan} object passed to \code{bt_ordinate()}.}
\item{at}{Finite coordinates for the ordinate, or one finite threshold for the prior.}
\item{thresholds}{Strictly increasing finite numeric thresholds partitioning the scalar axis.}
\item{log_kernel}{Function of two paired vectors, row numbers in \code{x}
and candidate values. Return one unnormalized conditional log density per pair.
The nuisance state and normalization convention must stay fixed within each row.}
\item{gaussian}{Numeric matrix with a mean and standard deviation per row
before support truncation. Use two missing entries for a row that needs
\code{log_kernel}. Never pass an approximation as an exact Gaussian row.}
\item{nuisance}{Numeric matrix of conditioning coordinates invariant under focal replacement.
Required only for conditional IWMDE weights. With no columns the proposal is marginal.}
\item{lower, upper}{Focal support limits, scalar or one value per draw.}
\item{chain, ids}{Chain labels and distinct positive integer source row IDs.}
\item{method}{\code{"qCMDE"} or \code{"IWMDE"}.}
\item{control}{Named list of density controls. \code{samples} selects a fixed
budget (500 for qCMDE, 1000 for IWMDE, or \code{Inf} for all draws).
\code{normalization_points} and \code{normalization_prob} control quadrature
resolution. \code{target_relative_mcse}, \code{display_grid} and \code{n_points}
describe precision and display requests for use by callers.}
\item{normalization_chart}{Use \code{"tangent"} for general integrands or
\code{"logistic"} to map the full support of log-link slopes without
exponentiating very large candidate values in the outer panels.}
\item{direct}{Logical scalar or per-draw mask indicating rows whose
\code{inverse} supplies normalized \code{log_density} directly, bypassing
row-kernel normalization and IWMDE proposal weighting.}
\item{stratum}{Optional per-draw stratum identifier vector used to group
disjoint branch scales during numerical normalization and IWMDE proposal fitting.
At least 50 rows of each stratum are used, or all of its rows, also if
\code{samples} is smaller, and every stratum has its share of all rows as weight.
If the rows that are not \code{direct} have several strata, IWMDE uses the normalized conditional density, as in qCMDE,
for the rows of a stratum and kind of support with fewer than 50 distinct values,
because a proposal from so few values is not reliable.}
\item{proposal}{Optional coordinate of the draws for the proposal of IWMDE, if it differs
from that of the integration: a list of the draws \code{x}, their limits \code{lower}
and \code{upper}, and \code{log_slope}, the logarithm of its derivative with respect to
the coordinate of the plan at each draw. Each element has one value per draw.}
\item{inverse}{Optional function of row indices and evaluation values for
a conditional, one-to-one transformation. Return a list of the corresponding
original coordinates (\code{value}) and log absolute inverse derivative
(\code{log_jacobian}). Use negative infinity outside the conditional support.
Normalization and proposal fitting stay on the original coordinates.}
\item{population}{For a mixed distribution, a list with \code{chain} and
\code{active} (a logical mask) for the full selected population. Active rows
must correspond to \code{x} in order.}
\item{law}{A scalar prior declaration.}
\item{scale, offset}{The multiplier and constant of an affine transformation.}
\item{model}{A compiled model declaration.}
\item{weights}{Named coefficients of a linear contrast.}
\item{conditional}{Restrict the prior to the inclusion event.}
\item{tails}{Set to \code{FALSE} if only the density is needed. The probabilities of
coordinates of a \code{\link{bt_total_budget}()} are then missing, which saves time.}
\item{event}{Names of groups. A conditional prior then includes at least one of
them. By default these are the remaining nonzero groups.}
\item{nodes}{Number of quadrature nodes in each of the 18 panels of the prior of a multiplier.}
\item{separate_atoms}{Logical flag. When \code{TRUE}, return continuous cell
probabilities and discrete point-mass states separately.}
\item{eval_weights}{Optional list of named weight vectors evaluated at each
separated discrete atom using the same compensated projection arithmetic as
\code{bt_project()}. Each contrast must be deterministic at every separated
reference atom; otherwise a classed \code{bt_ordinate_error} is raised.}
}
\details{
Numerical rows use a tangent transformation of the full support by default, or
a logistic transformation when requested, and composite Gauss-Kronrod
quadrature with an embedded Gauss rule. Concentration
cuts are located from observed draws and local kernel probes, so an isolated
narrow mode that is sparsely visited in the active subset or missed by
quadrature probes may escape the normalization diagnostic; supply
\code{stratum} when discrete nuisance states have distinct conditional supports
or narrow peak locations. Finite boundary pieces use a log-boundary change of
variables for integrable algebraic endpoint singularities, and nonzero finite
endpoints use a leading power-law check to flag material mass inside the
unrepresentable half-ULP boundary neighborhood; multi-component singular
mixtures concentrating material mass inside a single floating-point ULP of a
nonzero endpoint are outside standard double-precision quadrature (reparameterize
or shift the singular endpoint to zero). An exact
Gaussian row uses its Normal interval mass. IWMDE fits Gaussian working
weights, a logit chart for finite intervals and a compact positive-distance
proposal for a single finite boundary. Its normalization diagnostic is
computed separately and does not rescale the estimate.

Monte Carlo standard errors use within-chain batches and a lower bound
from the dispersion of chain means. The effective count uses the
batch-adjusted Kish count, capped separately by the variance of a
contribution divided by the between-chain variance estimate for the mean.
The errors omit the
uncertainty of estimating a proposal. If only some active rows of a mixed
population are selected, the reported relative error adds the active-mass
and active-branch relative errors as a conservative bound. The separate
finite-population subsampling error is not added a second time.
}
\value{
\code{bt_density_control()} returns validated settings.
\code{bt_ordinate_plan()} returns a validated \code{bt_ordinate_plan} object.
\code{bt_linear_coordinates()} returns weights on scalar coordinates,
their prior and null laws, groups and ordered unit declarations. Ordered
totals and fixed shares reduce exactly. Inverse-chi scales shared by a ridge group give a common Student distribution. Two independent non-Gaussian coordinates are integrated by numerical convolution.
\code{bt_law_probability()} accepts one or several thresholds for a single law. It, \code{bt_linear_probability()}, and vectorized \code{bt_linear_density()} return continuous density, probability below
and above the threshold, and the discrete probability at the threshold.
\code{bt_effect_probability()} returns the same for the effects of coefficients whose
priors have a \code{multiply_by} attribute, averaged over the prior of the multiplying
parameter, which can be a part of the contrast as well. The density is missing where it can be infinite, such as
that at zero of an effect in units of an SD with a half-Normal prior. The other functions describe the coefficients before the multiplication.
\code{bt_linear_partition()} returns the \code{2 * length(thresholds) + 1} disjoint interval and point-atom probabilities computed within each atomic component before applying mixture weights, or a list with \code{continuous} and \code{atoms} when \code{separate_atoms = TRUE}.
\code{bt_ordinate()} returns estimated ordinates, their logs, source IDs,
mass, estimated precision and integration diagnostics. Clients must inspect
the numerical and precision diagnostics before using an estimate.
}
\examples{
x <- qnorm((seq_len(200) - 0.5) / 200)
r <- bt_ordinate(x, c(-1, 0, 1), gaussian = cbind(rep(0, 200), 1))
r$values
}
