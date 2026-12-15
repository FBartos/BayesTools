\name{bt_bridge}
\alias{bt_bridge}
\title{Estimate marginal likelihood from a fitted source and a joint likelihood}
\description{
Bind a single model's physical posterior coordinates to its normalized
scalar priors and a user-supplied log likelihood. Estimate its evidence
by bridge sampling or evaluate a fully fixed model exactly.
}
\usage{
bt_bridge(fit, log_likelihood = NULL, ..., method = "normal", repetitions = 1L,
  maxiter = 10000L, cores = 1L, silent = TRUE, seed = NULL, extra = NULL,
  integrated_auxiliary = character(), discrete = NULL,
  state_log_evidence = NULL)
}
\arguments{
\item{fit}{A current \code{\link{bt_fit}()} result, either a single model or a product-space model with inclusion gates or scalar mixtures.}
\item{log_likelihood}{A function of a named vector in the declared
parameterization, followed by any supplied arguments. Return one natural log
joint likelihood, including normalizing constants and omitting prior densities.
The default uses \code{\link{bt_jags_target}(fit)}. Additional coordinates or
integrated auxiliary variables require an explicit likelihood.}
\item{...}{Additional arguments passed to \code{log_likelihood}.}
\item{method}{Use \code{"normal"} or \code{"warp3"}.}
\item{repetitions}{Number of independent proposal sets.}
\item{maxiter}{Maximum iterations per bridge.}
\item{cores}{Number of workers for posterior evaluations. The default is one.}
\item{silent}{Suppress progress output.}
\item{seed}{Optional nonnegative integer for the proposal generator.
A seeded call restores the caller's RNG state even if the callback fails.}
\item{extra}{Optional function of the full fitted draw matrix. For domain
models with additional stochastic coordinates, return a list containing
\code{values}, an aligned numeric matrix, and \code{laws}, a named list
of independent scalar priors in column order. For an untruncated beta
law, name any columns that already contain logits in a character vector
\code{logits}. The callback still receives probabilities. The beta
density and the change of variables are evaluated together on the logit
scale, without dividing rounded cumulative weights.}
\item{integrated_auxiliary}{Distinct IDs of declared auxiliary variables
integrated out in the supplied likelihood. That likelihood must include
the entire normalized prior integral over these variables. Their draws
and densities are omitted from the bridge.}
\item{discrete}{Optional list describing domain-level discrete model states for
product-space bridge sampling: \code{state} (per-draw state labels),
\code{log_prior} (named normalized log prior probabilities), and optional
\code{extra(state_key, rows, physical)} returning per-state extra coordinates.}
\item{state_log_evidence}{Optional function \code{function(descriptor)} returning
an exact log marginal likelihood for an unvisited positive-dimensional discrete
state (or \code{NA_real_} when unavailable) so the completeness audit can certify
whether unvisited states carry negligible posterior mass.}
}
\details{
For an ungated sparse beta coordinate with a shape below one half, the
compiler monitors the log ratio of two independently augmented gamma
variates. The reported probability can round to one without losing its
logit. The gamma sum integrates out independently. Ordered simplex
coordinates use log ratios of the original shares and remaining sums.
For a custom likelihood that depends on a tail smaller than floating
point resolution, expose the logit as a coordinate of \code{bt_bridge_draws}
and evaluate the tail on its log scale.

The first half of each chain trains the proposal. The remaining draws
supply posterior evaluations. Real coordinates are unchanged. Half-bounded
coordinates use the logarithm of their distance from the finite endpoint,
and finite intervals use log odds. The absolute Jacobian enters the joint
density. The normal method fits a multivariate Gaussian in this space.
Warp-III averages the transformed density at opposite whitened coordinates
before comparing it to the standard Normal reference.

Each repetition draws an independent proposal set against the same
held-out posterior draws and solves the bridge identity on the log scale.
The controller generates all proposal draws, so changing the number of
PSOCK workers preserves seeded results for deterministic callbacks.
Supply data explicitly via \code{...} or a serializable closure. Workers
do not inherit objects from the caller's global workspace. For vectorized
evaluation, set the callback's \code{"bt_batch"} attribute to a function
accepting a matrix with the same named columns, followed by the same
additional arguments. Return a vector of one log likelihood per row.

Fitted coefficient identifiers are passed to the likelihood, even if
the JAGS variables have different names. Fixed values remain in the
parameter vector but are absent from the continuous bridge. Include
every stochastic dimension used by the likelihood in the model's priors
or auxiliary declarations, or supply an explicit additional binding.
Derived coordinates and undisclosed priors cannot be inferred from JAGS
syntax. \code{integrated_auxiliary} cannot remove model coefficients.
A supplied function is responsible for preserving the fitted
target and any coordinate mapping. In particular, do not multiply
predictive deletion scores to approximate a correlated joint density.

For \code{\link{prior_ordered}()} models the bridge uses the total and
independent beta fractions of the remaining allocation, once per shared
simplex. For \code{\link{prior_regularized}()} it uses independent standard
Gaussian coefficients alongside the declared scales. The likelihood receives
the physical increments or regression coefficients in either case. Do not
supply the corresponding scale or allocation monitors through \code{extra}.
}
\value{
A list with \code{logml} (the median log evidence for repeated bridges),
\code{bridge} (a \code{bt_bridge_result} or \code{NULL} for a fixed model),
\code{method}, \code{seed}, \code{integrated_auxiliary} and the fitted
\code{source} identifier. \code{success} indicates finite results.
For sampled bridges, \code{repetitions} reports one row per proposal set.
The same table appears in \code{bridge$diagnostics}, with one estimate,
iteration count, convergence flag, residual, overlap and precision record
per proposal set. Converged estimates report \code{mcse_logml} using a
chain-aware delta method with independent proposal uncertainty. This
estimate is conditional on the trained proposal. The posterior contribution
uses a monotone sequence of positive autocovariance pairs within each
chain, with independent-sample and between-chain variance checks. The
proposal contribution uses independent rows. The uncertainty estimate
excludes uncertainty in the fitted transformation. Warp-III uses the
same symmetrized score for both signs of a retained posterior draw.

The pooled average of \eqn{4A(1-A)}, where \eqn{A=p/(p+q)} for the
normalized target and proposal in the whitened coordinates, estimates
their overlap. The effective crossover count equals half this estimate
times the number of held-out draws. The normal method reports the
approximate coefficient of variation \code{cv} and
\code{percentage} on the evidence scale.

If the equation remains unresolved at \code{maxiter}, a finite result is
flagged with \code{converged = FALSE}, \code{iteration_limit_exceeded = TRUE}
and a \code{BayesTools_marglik_iteration_limit} warning. Top-level flags
\code{root_converged}, \code{overlap_adequate}, \code{sampling_adequate}, and
\code{usable_evidence} summarize whether each repetition converged, had adequate
target-proposal overlap, met Monte Carlo sampling adequacy, and produced usable
evidence for downstream comparisons. Product-space bridges additionally report \code{product_space},
\code{n_states_declared}, \code{n_states_visited}, \code{n_states_covered},
\code{state_exploration_adequate}, \code{coverage_rate}, and a per-state
summary table in \code{bridge$states}. Unexplored discrete states or poor
between-state mixing trigger a \code{BayesTools_marglik_unexplored_states}
warning and mark \code{usable_evidence = FALSE}.
Fewer than one effective crossover between the two populations triggers a
\code{bt_bridge_overlap_error}. Non-finite results raise
\code{BayesTools_marglik_repetition_failure}. A rank-deficient proposal
sample raises \code{BayesTools_marglik_rank_deficiency}.
}
\examples{
model <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = 0.1),
                  list(mu = prior("normal", list(0, 1))))
fit <- bt_fit(model, chains = 2L, sample = 500L, burnin = 100L,
              adapt = 100L, seed = 31L)
score <- function(theta, y) dnorm(y, theta[["mu"]], 1, log = TRUE)
bt_bridge(fit, score, y = 0.1, seed = 41L)$logml
}
