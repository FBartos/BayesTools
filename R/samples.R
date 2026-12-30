# A source has identity, even when its values and generation match another
# source. Saving related projections together preserves that identity.
.draw_record <- function(type, ...) {

  bt_record(type, list(type = type, data = list(...)))
}

.draw_error <- function(message, subclass = NULL) {

  stop(errorCondition(message, class = c(subclass, "bt_samples_error", "bt_error"), call = NULL))
}

.draw_data <- function(x, types) {

  if (!is.environment(x) || !environmentIsLocked(x) || !identical(class(x), x$type) ||
      !x$type %in% types || !bindingIsLocked("type", x) ||
      !exists("data", x, inherits = FALSE) || !bindingIsLocked("data", x)) {
    .draw_error(paste("Expected", paste(types, collapse = " or "), "with a valid source."))
  }
  x$data
}

.draw_names <- function(x, count, label) {

  if (count == 0L && is.null(x)) return(character())
  if (!.valid_ids(x) || !is.null(dim(x)) || length(x) != count) {
    .draw_error(paste(label, "require unique, nonempty names."))
  }
  unname(x)
}

.draw_integer <- function(x, minimum = 0) {

  is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x) &&
    x >= minimum && x <= .Machine$integer.max && x == floor(x)
}

# See `bt_draws()` for the model and derivation.
.draw_normalize <- function(x, count) {

  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != count ||
      anyNA(x) || any(x == Inf) || !any(is.finite(x))) {
    .draw_error("Supply one finite or -Inf log weight per item, with positive total mass.")
  }
  shifted <- as.numeric(x) - max(x)
  if (any(is.finite(x) & !is.finite(shifted))) .draw_error("Log weights span an unsupported range.")
  shifted - log(sum(exp(shifted)))
}

# See `bt_draws()` for the model and derivation.
.draw_iterations <- function(chain) {

  times <- attr(chain, "mcpar", exact = TRUE)
  if (is.null(times)) return(seq_len(nrow(chain)))
  if (!is.numeric(times) || length(times) != 3L || any(!is.finite(times)) ||
      times[3L] <= 0 || times[2L] != times[1L] + (nrow(chain) - 1) * times[3L]) {
    .draw_error("Chain start, end and thinning must match its retained iterations.")
  }
  times[1L] + (seq_len(nrow(chain)) - 1L) * times[3L]
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Joint empirical law of retained rows
#'
#' Builds one source for `bt_ensemble()` or `bt_samples()`.
#'
#' @section Model and estimand of row probabilities:
#' For joint draws \eqn{x_i} from a fit or simulation and log weights
#' \eqn{a_i}, the empirical law is \eqn{\sum_i w_i\delta_{x_i}} where
#' \eqn{w_i=e^{a_i}/\sum_j e^{a_j}}. By default each row has mass \eqn{1/N}.
#'
#' @section Derivation:
#' 1. Stack chains in order, preserving the original iteration for each row.
#'    For recorded start \eqn{s} and thinning \eqn{h}, row \eqn{i} within
#'    a chain has iteration \eqn{s+(i-1)h}.
#' 2. `.draw_normalize()` subtracts \eqn{b=\max_i a_i} from every log weight.
#'    The common factor cancels, giving
#'    \deqn{\log w_i=a_i-b-\log\sum_j\exp(a_j-b).}
#' 3. Attach constants as point masses to each row. Carry `events`,
#'    `defined` and `atoms` in the same order, including for zero-weight rows.
#'
#' @section What must not change:
#' A repeated value alone cannot identify a structural atom or an event.
#' Normalize over all retained rows, including chains of different lengths.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-samples.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param chains Matrix or list of chain matrices.
#' @param events,atoms,defined Row events and coordinate membership masks.
#' @param log_weights Optional log masses in stacked order.
#' @param generation Source revision.
#' @param constants Fixed named values.
#' @return A locked source of joint draws and their metadata.
#' @name bt_draws
#' @noRd
NULL

#' Bind numeric chains in chain-major order.
#'
#' The logical masks describe the columns of the original chains. An
#' undefined value must be NA. Unknown atom membership is NA, including
#' when all observed draws happen to agree. Named constants are fixed atoms.
bt_draws <- function(chains, events = NULL, atoms = NULL, defined = NULL,
                     log_weights = NULL, generation = 1L, constants = NULL) {

  if (is.matrix(chains)) chains <- list(chains)
  valid <- function(x) is.matrix(x) && is.numeric(x) && nrow(x) > 0L
  if (!is.list(chains) || !length(chains) || !all(vapply(chains, valid, logical(1)))) {
    .draw_error("Supply a numeric matrix or a list of matrices with at least one row per chain.")
  }
  if (!.draw_integer(generation) && !(is.character(generation) && length(generation) == 1L &&
      is.null(dim(generation)) && !is.na(generation) && nzchar(generation))) {
    .draw_error("Generation must be a nonnegative integer or a nonempty identifier.")
  }
  ids <- .draw_names(colnames(chains[[1L]]), ncol(chains[[1L]]), "Chain columns")
  sizes <- vapply(chains, nrow, integer(1))
  count <- sum(sizes)
  blocks <- lapply(chains, function(chain) {
    if (!identical(.draw_names(colnames(chain), ncol(chain), "Chain columns"), ids)) {
      .draw_error("Every chain must have the same columns in the same order.")
    }
    matrix(as.numeric(chain), nrow(chain), ncol(chain))
  })
  values <- do.call(rbind, unname(blocks))
  colnames(values) <- ids
  mask <- function(x, default) {
    if (is.null(x)) return(matrix(default, count, length(ids), dimnames = dimnames(values)))
    if (!is.logical(x) || !identical(dim(x), dim(values)) ||
        !identical(colnames(x), colnames(values))) {
      .draw_error("Masks must be logical matrices aligned with the stacked chain columns.")
    }
    matrix(x, count, length(ids), dimnames = dimnames(values))
  }
  known <- mask(defined, TRUE)
  atom <- mask(atoms, NA)
  if (anyNA(known) || any(is.infinite(values)) || any(is.nan(values)) ||
      any(known != !is.na(values)) || any(!known & !is.na(atom))) {
    .draw_error("Draws must be finite where defined, and missing with unknown atom status elsewhere.")
  }
  if (!is.null(constants)) {
    fixed <- .draw_names(names(constants), length(constants), "Constants")
    if (!is.numeric(constants) || !is.null(dim(constants)) || anyNA(constants) ||
        any(constants == -Inf) || any(fixed %in% ids)) {
      .draw_error("Use distinct constant IDs and known numeric values. Only constants may be +Inf.")
    }
    if (length(fixed)) {
      add <- matrix(constants, count, length(fixed), byrow = TRUE, dimnames = list(NULL, fixed))
      values <- cbind(values, add)
      known <- cbind(known, !is.na(add))
      atom <- cbind(atom, !is.na(add))
    }
  }
  if (is.null(events)) events <- matrix(FALSE, count, 0L)
  if (!is.matrix(events) || !is.logical(events) || nrow(events) != count || anyNA(events)) {
    .draw_error("Events need one known logical value per source row and event.")
  }
  .draw_names(colnames(events), ncol(events), "Events")
  if (is.null(log_weights)) log_weights <- numeric(count)
  rows <- data.frame(chain = rep.int(seq_along(chains), sizes),
                     iteration = unlist(lapply(chains, .draw_iterations), use.names = FALSE),
                     source = seq_len(count), occurrence = seq_len(count), model = 1L,
                     log_weight = .draw_normalize(log_weights, count))
  .draw_record("bt_draws", values = values, defined = known, atom = atom, events = events,
               rows = rows, generation = generation)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Mixture of empirical model posteriors
#'
#' Supplies model masses to `.draw_condition()`.
#'
#' @section Model and estimand of the unconditional ensemble:
#' Given model log masses \eqn{b_m} and within-model row probabilities
#' \eqn{w_{mi}} from `bt_draws()`, the joint law assigns mass
#' \eqn{\alpha_m w_{mi}} to row \eqn{i} of model \eqn{m}.
#'
#' @section Derivation:
#' 1. Summing out the row gives \eqn{\alpha_m=e^{b_m}/\sum_k e^{b_k}}.
#'    Store these log probabilities using `.draw_normalize()` alongside
#'    the original sources.
#'
#' @section What must not change:
#' A model's contribution is independent of the number of draws used to represent it.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-samples.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param sources Draw sources in model order.
#' @param log_mass One log mass per model.
#' @return An ensemble retaining the separate within-model laws.
#' @name bt_ensemble
#' @noRd
NULL

#' Combine sources with one log mass per model, in source order.
bt_ensemble <- function(sources, log_mass) {

  if (!is.list(sources) || !length(sources) || !is.null(dim(sources))) {
    .draw_error("An ensemble needs a nonempty list of draw sources.")
  }
  for (x in sources) .draw_data(x, "bt_draws")
  ids <- names(sources)
  if (!is.null(ids)) .draw_names(ids, length(sources), "Models")
  if (!is.null(names(log_mass)) && !identical(names(log_mass), ids)) {
    .draw_error("Named model masses must follow the source names in order.")
  }
  mass <- .draw_normalize(log_mass, length(sources))
  names(mass) <- ids
  .draw_record("bt_ensemble", sources = sources, mass = mass)
}

# Model weights and within-model row weights are distinct. Recompute the
# joint mass from original rows when refining a condition, before sampling.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Conditioning joint model and row masses
#'
#' Updates the full population before projection or resampling in `bt_samples()`.
#'
#' @section Model and estimand of an event in the ensemble:
#' Let \eqn{\alpha_m} be model probabilities and \eqn{w_{mi}} original
#' row probabilities within each model. Given the intersection \eqn{E}
#' of all requested conditions, the desired joint probabilities are
#' \deqn{P(m,i\mid E)=\alpha_m w_{mi} I_E(m,i)/P(E).}
#'
#' @section Derivation:
#' 1. Filter current rows by `keep`. Recover original log weights from
#'    `block` by source index. Within each surviving model compute
#'    `fraction` as the log of \eqn{f_m=\sum_{i:(m,i)\in E}w_{mi}}.
#' 2. `joint` contains \eqn{\log(\alpha_m f_m)}. Taking the log of the sum
#'    of their exponentials gives `log_event_mass`. Normalizing yields
#'    `log_model_mass`, with zero mass for excluded models.
#' 3. Add that log model probability to the normalized within-model log
#'    weights. On retained rows the two factors give
#'    \deqn{\frac{\alpha_m f_m}{\sum_k\alpha_k f_k}\frac{w_{mi}}{f_m}=\frac{\alpha_m w_{mi}}{P(E)}.}
#'
#' @section What must not change:
#' Each refinement reports the probability of the entire intersection
#' under the original law. Reject an empty event.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-samples.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param plan Original model masses, source blocks and current rows.
#' @param event Declared name, aligned logical mask or no condition.
#' @return Updated plan with joint event mass, conditional model masses and row weights.
#' @noRd
.draw_condition <- function(plan, event) {

  log_total <- function(w) max(w) + log(sum(exp(w - max(w))))
  rows <- plan$rows
  keep <- is.finite(plan$mass[rows$model]) & is.finite(rows$log_weight)
  if (is.character(event) && length(event) == 1L && is.null(dim(event)) && !is.na(event)) {
    for (i in unique(rows$model[keep])) {
      flags <- plan$blocks[[i]]$events
      if (!event %in% colnames(flags)) {
        .draw_error(sprintf("Event '%s' was not declared in model %d.", event, i))
      }
      at <- which(rows$model == i & keep)
      keep[at] <- flags[rows$source[at], event]
    }
  } else if (!is.null(event)) {
    if (!is.logical(event) || !is.null(dim(event)) || anyNA(event) || length(event) != nrow(rows)) {
      .draw_error("Use one declared event name or a complete logical mask of the source rows.")
    }
    keep <- keep & event
  }
  if (!any(keep)) .draw_error("The event has zero mass.", "bt_empty_event")
  rows <- rows[keep, , drop = FALSE]
  joint <- plan$mass
  if (!is.null(event)) {
    joint[] <- -Inf
    for (i in unique(rows$model)) {
      at <- which(rows$model == i)
      block <- plan$blocks[[i]]$rows
      w <- block$log_weight[rows$source[at]]
      fraction <- if (length(w) == sum(is.finite(block$log_weight))) 0 else log_total(w)
      joint[i] <- plan$mass[i] + fraction
      if (!is.finite(joint[i])) .draw_error("The event log mass is outside the supported range.")
      rows$log_weight[at] <- .draw_normalize(w, length(w))
    }
    plan$conditions <- c(plan$conditions, list(event))
  }
  plan$log_event_mass <- if (identical(joint, plan$mass)) 0 else log_total(joint)
  plan$log_model_mass <- .draw_normalize(joint, length(joint))
  names(plan$log_model_mass) <- names(plan$mass)
  rows$log_weight <- rows$log_weight + unname(plan$log_model_mass[rows$model])
  if (any(!is.finite(rows$log_weight))) .draw_error("The joint log weights are outside the supported range.")
  rows$occurrence <- seq_len(nrow(rows))
  rownames(rows) <- NULL
  plan$rows <- rows
  plan
}

# See `bt_samples()` for the model and derivation.
.draw_pick <- function(rows, n, seed) {

  if (!.draw_integer(n, 1) || (!is.null(seed) && !.draw_integer(seed))) {
    .draw_error("Supply a positive integer sample size and a nonnegative integer seed.")
  }
  p <- exp(rows$log_weight)
  # A display sample uses the representable normalized probabilities.
  # The nonsampled source retains every finite log mass for conditioning.
  if (any(p == 0)) warning(warningCondition(
    "Some model probabilities are below the display sampling resolution. Condition on the full weighted population.",
    class="BayesTools_sampling_resolution", call=NULL))
  if (!is.null(seed)) {
    saved <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit({
      if (is.null(saved)) {
        rm(".Random.seed", envir = globalenv())
      } else {
        assign(".Random.seed", saved, envir = globalenv())
      }
    })
    set.seed(seed)
  }
  picked <- rows[sample.int(nrow(rows), n, replace = TRUE, prob = p), , drop = FALSE]
  picked$occurrence <- seq_len(n)
  picked$log_weight <- -log(n)
  rownames(picked) <- NULL
  picked
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Joint projection and optional resampling
#'
#' Selects coordinates of a weighted law for `bt_summary()` or display.
#'
#' @section Model and estimand of a projected posterior:
#' Given conditional row probabilities \eqn{p_i} from `.draw_condition()`
#' and coordinate selection \eqn{H}, the projected law has CDF
#' \eqn{F(t)=\sum_i p_i I[H(x_i)\le t]} with componentwise comparison.
#'
#' @section Derivation:
#' 1. Keep requested columns on the same ordered rows. Without resampling,
#'    retain their conditional weights.
#' 2. For display, `.draw_pick()` draws \eqn{n} independent indices with
#'    replacement using representable \eqn{p_i}. The expected count of
#'    row \eqn{i} is \eqn{np_i}. Each occurrence gets log weight \eqn{-\log n}
#'    and the same index is used for every coordinate and mask.
#'
#' @section What must not change:
#' Condition before resampling. A resampled projection may only be narrowed
#' to columns. Its occurrence order is not a Markov chain.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-samples.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param source Original population or earlier projection.
#' @param quantities Optional coordinate selection.
#' @param event Event in input row order.
#' @param n,seed Optional display size and local seed.
#' @return A projection with one allocation shared by all columns.
#' @name bt_samples
#' @noRd
NULL

#' Project common fitted coordinates from a source or a previous projection.
#'
#' A logical event follows the input rows in model, chain and iteration order.
#' Resampling uses one allocation for the whole block. Further projections of
#' this display sample can select columns, but cannot redefine its target.
bt_samples <- function(source, quantities = NULL, event = NULL, n = NULL, seed = NULL) {

  input <- .draw_data(source, c("bt_draws", "bt_ensemble", "bt_samples"))
  if (!is.null(seed) && is.null(n)) .draw_error("A seed requires a sample size.")
  if (inherits(source, "bt_samples")) {
    plan <- input$plan
    available <- input$ids
    if (!is.null(plan$allocation) && (!is.null(event) || !is.null(n))) {
      .draw_error("Condition and resample from the complete weighted population.")
    }
    if (!is.null(event)) plan <- .draw_condition(plan, event)
  } else {
    ensemble <- inherits(source, "bt_ensemble")
    blocks <- if (ensemble) lapply(input$sources, .draw_data, "bt_draws") else list(input)
    indices <- lapply(seq_along(blocks), function(i) {
      rows <- blocks[[i]]$rows
      rows$model <- i
      rows
    })
    plan <- list(owner = source, blocks = blocks, rows = do.call(rbind, indices),
                 mass = if (ensemble) input$mass else 0)
    plan <- .draw_condition(plan, event)
    active <- which(is.finite(plan$log_model_mass))
    available <- Reduce(intersect, lapply(blocks[active], function(b) colnames(b$values)))
  }
  if (is.null(quantities)) quantities <- available
  ids <- .draw_names(quantities, length(quantities), "Quantities")
  missing <- setdiff(ids, available)
  if (length(missing)) .draw_error(sprintf("Quantity '%s' is unavailable in this population.", missing[1L]))
  if (!is.null(n)) {
    plan$rows <- .draw_pick(plan$rows, n, seed)
    plan$allocation <- bt_record("bt_allocation", list(size = n))
  }
  .draw_record("bt_samples", plan = plan, ids = ids)
}

#' Combine disjoint coordinates of the same ordered occurrences.
bt_join_samples <- function(...) {

  parts <- lapply(list(...), .draw_data, "bt_samples")
  if (length(parts) < 2L) .draw_error("Supply at least two sample projections.")
  plan <- parts[[1L]]$plan
  ids <- character()
  for (part in parts) {
    other <- part$plan
    if (!identical(plan$owner, other$owner) || !identical(plan$allocation, other$allocation) ||
        !identical(plan$conditions, other$conditions) || !identical(plan$rows, other$rows)) {
      .draw_error("Projections must share the source, event and ordered occurrences.", "bt_incompatible_samples")
    }
    if (any(part$ids %in% ids)) .draw_error("Joined quantities must have distinct IDs.")
    ids <- c(ids, part$ids)
  }
  .draw_record("bt_samples", plan = plan, ids = ids)
}

.draw_matrix <- function(x, field) {

  data <- .draw_data(x, c("bt_samples", "bt_draws"))
  if (inherits(x, "bt_draws")) return(data[[field]])
  rows <- data$plan$rows
  ids <- data$ids
  out <- matrix(if (field == "values") NA_real_ else NA, nrow(rows), length(ids),
                dimnames = list(NULL, ids))
  if (length(ids)) {
    for (i in unique(rows$model)) {
      at <- which(rows$model == i)
      block <- data$plan$blocks[[i]][[field]]
      out[at, ] <- block[rows$source[at], ids, drop = FALSE]
    }
  }
  out
}

as.matrix.bt_draws <- function(x, ...) .draw_data(x, "bt_draws")$values

as.matrix.bt_samples <- function(x, ...) .draw_matrix(x, "values")

bt_sample_masks <- function(x) {

  if (inherits(x, "bt_ensemble")) x <- bt_samples(x)
  list(atom = .draw_matrix(x, "atom"), defined = .draw_matrix(x, "defined"))
}

bt_sample_info <- function(x) {

  if (inherits(x, "bt_ensemble")) x <- bt_samples(x, character())
  data <- .draw_data(x, c("bt_draws", "bt_samples"))
  raw <- inherits(x, "bt_draws")
  plan <- data$plan
  rows <- if (raw) data$rows else plan$rows
  attr(rows, "log_event_mass") <- if (raw) 0 else plan$log_event_mass
  attr(rows, "log_model_mass") <- if (raw) 0 else plan$log_model_mass
  attr(rows, "generation") <- if (raw) data$generation else if (inherits(plan$owner, "bt_draws")) {
    plan$blocks[[1L]]$generation
  } else lapply(plan$blocks, function(b) b$generation)
  attr(rows, "resampled") <- !is.null(plan$allocation)
  rows
}
