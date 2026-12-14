\name{samples}
\alias{bt_draws}
\alias{bt_ensemble}
\alias{bt_samples}
\alias{bt_join_samples}
\alias{bt_sample_info}
\alias{bt_sample_masks}
\alias{as.matrix.bt_draws}
\alias{as.matrix.bt_samples}
\title{Project and condition joint draws}
\description{
Bind retained chains or simulated draws to a source. Select quantities,
condition on an event and optionally draw a sample with replacement. All
quantities in a projection share one ordered set of row occurrences.
}
\usage{
bt_draws(chains, events = NULL, atoms = NULL, defined = NULL,
         log_weights = NULL, generation = 1L, constants = NULL)

bt_ensemble(sources, log_mass)

bt_samples(source, quantities = NULL, event = NULL, n = NULL, seed = NULL)

bt_join_samples(...)

bt_sample_info(x)

bt_sample_masks(x)

\method{as.matrix}{bt_draws}(x, ...)

\method{as.matrix}{bt_samples}(x, ...)
}
\arguments{
  \item{chains}{A numeric matrix, a nonempty list of numeric matrices,
  or a \code{coda} chain list. Each chain must have at least one row.
  All chains must have the same unique column names in the same order.
  Zero columns are permitted for a constant-only model.}
  \item{events}{Optional logical matrix of declared events with distinct
  column names and one row per draw, stacked in chain order. Missing
  event values are invalid.}
  \item{atoms}{Optional logical matrix identifying membership in a point
  mass. Its dimensions and column names must match the stacked chains.
  \code{NA} means unknown and is the default.}
  \item{defined}{Optional logical matrix of the same shape. Values are
  defined by default. A defined draw must be finite. An undefined draw
  must be \code{NA} with unknown atom membership.}
  \item{log_weights}{Optional vector of log weights, one per stacked row.
  The default gives each draw equal weight.}
  \item{generation}{A nonnegative integer or nonempty string describing
  this revision of a source. Matching labels cannot establish shared
  ownership.}
  \item{constants}{Named numeric vector of additional fixed coordinates.
  Supply masks for the original chain columns only. Constants are defined
  point masses and may be finite or positive infinity.}
  \item{sources}{Nonempty list of \code{bt_draws} objects in model order.
  Optional names identify the models.}
  \item{log_mass}{Vector of log model weights in source order. If named,
  names must match the sources in order.}
  \item{source}{A \code{bt_draws}, \code{bt_ensemble} or \code{bt_samples}
  object. A projection can only select quantities that it retains.}
  \item{quantities}{Distinct coordinate names in the requested order.
  The default selects every coordinate common to the active models, in
  the first active model's column order.}
  \item{event}{One declared event name, or a logical vector with one
  known value per input row. For an ensemble, concatenate complete
  sources in model order, including zero-weight rows. For an existing
  projection, use its current row order.}
  \item{n}{Optional positive integer number of display draws to sample
  with replacement after conditioning. The default retains every row
  with positive conditional weight.}
  \item{seed}{Optional nonnegative integer seed for resampling.
  An explicit seed restores the caller's random-number state.
  Without a seed, resampling advances the current stream.}
  \item{x}{A source or projection for the accessors. Matrix conversion
  applies to a single draw source or a projection.}
  \item{...}{For \code{bt_join_samples}, at least two projections with
  disjoint coordinate names. Unused by the matrix methods.}
}
\details{
Log weights are normalized within each source. Model weights are normalized
separately. Negative infinity represents zero mass. Each weight vector
must have at least one finite element. Positive infinity, missing weights
and unrepresentable log weight ranges are rejected. If a positive weight
underflows when converted to a sampling probability, the display sample
warns with \code{BayesTools_sampling_resolution}. Always condition on
the full log-weighted source before drawing a display sample.

Conditioning multiplies each model's mass by its within-model event
probability before normalizing the mixture. Further conditions refine the
original event. A model can have positive conditional mass even when a
finite display sample contains no draws from that model.

To join resampled coordinates, sample once and project columns of that
same result. Separate sampling calls create separate allocations, even
with the same seed. A resampled view supports column selection only.
Use the complete source to change the event or draw a new sample. Save
related projections together to preserve their common source identity.

Matrix conversion returns the coordinate values only. Use the accessors
to keep weights, masks and row provenance alongside them. The row weights
of a resampled projection are equal. Its original chain and iteration
identify the source of each occurrence. Resampled rows cannot be treated
as Markov chains for convergence diagnostics.
}
\value{
\code{bt_draws} and \code{bt_ensemble} return locked source objects.
\code{bt_samples} and \code{bt_join_samples} return locked
\code{bt_samples} projections. Joining requires the same source, event,
allocation and row order. Invalid requests signal \code{bt_samples_error},
including \code{bt_empty_event} for a zero-mass event and
\code{bt_incompatible_samples} for misaligned projections.

\code{bt_sample_info} returns a data frame with \code{chain},
\code{iteration}, \code{source} (the original stacked row within the model),
\code{occurrence} (the row in the projection), \code{model} and
\code{log_weight}. Indices start at one. Iterations use recorded
\code{coda} timing when available. Attributes include \code{generation},
\code{resampled}, \code{log_event_mass} (the joint event probability on
the log scale) and \code{log_model_mass} (conditional log probabilities
in original model order).

\code{bt_sample_masks} returns logical matrices \code{atom} and
\code{defined}. Accessors on a single source retain its complete physical
rows. Accessors on an ensemble use its default projection.
}
\examples{
values <- cbind(mu = c(0, 1, 2), tau = c(1, 2, 3))
source <- bt_draws(values, events = cbind(open = c(FALSE, TRUE, TRUE)))
s <- bt_samples(source, event = "open", n = 5, seed = 41)
joined <- bt_join_samples(bt_samples(s, "tau"), bt_samples(s, "mu"))
as.matrix(joined)
bt_sample_info(joined)
}
