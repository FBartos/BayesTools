# Population owners and their projections --------------------------------------

.bt_population_error <- function(message, class = NULL){

  stop(errorCondition(message, class = c(class, "BayesTools_population_error"), call = NULL))
}

# The refusal of missing draws of a quantity that is not declared as possibly
# undefined: 'detail' completes the second sentence for the caller.
.bt_missing_draws_message <- function(label, detail){

  paste0(
    "The posterior draws of '", label, "' contain missing values. Missing ",
    "draws are accepted only for quantities declared as possibly undefined",
    detail
  )
}

.bt_population_ids <- function(ids, what, empty = FALSE){

  if(!is.character(ids) || !is.null(dim(ids)) || (!empty && !length(ids)) ||
     anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)){
    .bt_population_error(paste0(what, " must be unique, nonempty character IDs."))
  }
  unname(ids)
}

# Environments give the source and each allocation identity. Serializing
# projections together preserves their sharing. Nothing is looked up by seed.
.bt_population_record <- function(class, ...){

  x <- list2env(list(version = 1L, record_type = class, ...), parent = emptyenv())
  class(x) <- class
  lockEnvironment(x, bindings = TRUE)
  x
}

.bt_require_population <- function(x, class){

  if(!is.environment(x) || !environmentIsLocked(x) || !identical(base::class(x), class) ||
     !identical(x$version, 1L) || !identical(x$record_type, class) ||
     !all(vapply(ls(x, all.names = TRUE), bindingIsLocked, logical(1), env = x))){
    .bt_population_error(paste0("Expected a current ", class, " object."),
                         "BayesTools_incompatible_population")
  }
}

.bt_population_logs <- function(x, n, what){

  if(!is.numeric(x) || !is.null(dim(x)) || length(x) != n ||
     anyNA(x) || any(x == Inf) || !any(is.finite(x))){
    .bt_population_error(paste0(what, " must have one log mass per entry, with positive total mass."))
  }
  shifted <- x - max(x)
  if(any(is.finite(x) & !is.finite(shifted))){
    .bt_population_error(paste0(what, " span an unrepresentable log range."))
  }
  shifted - log(sum(exp(shifted)))
}

.bt_population_mask <- function(mask, values, field, default){

  if(is.null(mask)) return(matrix(default, nrow(values), ncol(values), dimnames = dimnames(values)))
  if(!is.matrix(mask) || !is.logical(mask) || !identical(dim(mask), dim(values)) ||
     !identical(colnames(mask), colnames(values))){
    .bt_population_error(paste0("'", field, "' must match the draw dimensions and quantity IDs."))
  }
  matrix(as.logical(mask), nrow(values), ncol(values), dimnames = dimnames(values))
}

.bt_population_iterations <- function(chain, iterations){

  if(is.null(iterations)){
    mcpar <- attr(chain, "mcpar", exact = TRUE)
    if(is.null(mcpar)) return(seq_len(nrow(chain)))
    if(!is.numeric(mcpar) || length(mcpar) != 3L || any(!is.finite(mcpar)) ||
       mcpar[3L] <= 0 || mcpar[2L] != mcpar[1L] + (nrow(chain) - 1) * mcpar[3L]){
      .bt_population_error("The chain iteration metadata are inconsistent.")
    }
    iterations <- mcpar[1L] + (seq_len(nrow(chain)) - 1) * mcpar[3L]
  }else if(!is.null(attr(chain, "mcpar", exact = TRUE))){
    .bt_population_error("Do not override iteration metadata supplied by a chain.")
  }
  if(!is.numeric(iterations) || !is.null(dim(iterations)) || length(iterations) != nrow(chain) ||
     any(!is.finite(iterations)) || is.unsorted(iterations, strictly = TRUE)){
    .bt_population_error("Each chain needs one strictly increasing, finite iteration per draw.")
  }
  unname(iterations)
}

#' Joint samples and their source populations
#'
#' @description Bind complete aligned chains or simulations once. Project
#' quantities, condition on a declared event and optionally draw an aligned
#' display sample. One allocation is shared across all requested quantities.
#'
#' @param chains A numeric matrix with unique quantity IDs in its column names,
#'   or a nonempty list of such matrices in identical column order. A matrix
#'   may have zero columns. The producer is responsible for alignment.
#' @param generation A nonempty string or nonnegative integer identifying
#'   the source revision. Equal revisions do not establish population identity.
#' @param events Optional named-column logical matrix of complete event masks
#'   in chain-major order, one row per source draw.
#' @param defined,included,atom Optional logical matrices with the same rows
#'   and quantity IDs as the stacked chains. Definedness defaults to true.
#'   Only explicitly undefined values may be missing. Inclusion and atom
#'   membership default to unknown (NA) and are independent of numeric zeros.
#' @param kind One of "posterior" and "prior".
#' @param log_weights Optional log masses of individual rows within this
#'   population. These are distinct from observation powers.
#' @param iterations Optional iteration vectors, one per chain, supplied as a
#'   list or as a vector for a single chain. Defaults to the recorded coda
#'   iterations or sequential indices. Simulations have no chain diagnostics.
#' @param constants Optional named numeric vector of fixed quantities.
#'   Supply masks for the chain columns only. Each constant is defined and
#'   belongs to a point mass. Its inclusion status is unknown.
#' @param positive_infinite IDs for which positive infinity is a legal value.
#' @param populations Nonempty list of independent population owners of the
#'   same kind. A source may represent an exact model with one constant row.
#' @param log_mass One log model mass per population, in the same order and
#'   with matching names if named. Use negative infinity for zero mass.
#' @param population A population, ensemble or existing samples projection.
#' @param quantities Unique quantity IDs, in the desired order.
#' @param event Optional ID of one declared event on the complete sources.
#' @param rows Optional distinct positive integer positions in the projection.
#'   This is slicing, not further conditioning. Weights retain their values.
#' @param n Optional positive number of display draws sampled with replacement.
#' @param seed Optional nonnegative integer. A seeded call restores the
#'   caller's random-number state.
#' @param ... For joining, jointly bound samples with disjoint columns.
#'   Unused for matrix export.
#' @param samples A samples projection.
#' @param x A samples projection.
#' @return A locked population, ensemble or samples object. Matrix export
#'   returns plain values. The mask accessor returns defined, included and
#'   atom matrices. The information accessor returns source and occurrence
#'   indices, chain and iteration where applicable, and log row weights.
#'   Attributes retain the population kind, source generations, resampling
#'   flag, event ID, log event mass and conditional log model masses.
#' @details A joint event is applied before resampling. A model's mass is
#'   multiplied by its event probability. A model with positive probability
#'   can receive no display rows. The log model masses describe the target,
#'   independent of that allocation. Display draws carry equal empirical
#'   weights and do not form MCMC chains. Source chain and iteration identify
#'   their provenance. Subprojections retain the same event and allocation.
#'   A seed cannot establish pairing across independent resampling calls.
#'   Invalid input signals `BayesTools_population_error`.
#' @name bt_population
#' @export
bt_population <- function(chains, generation, events = NULL, defined = NULL,
                          kind = "posterior", log_weights = NULL, iterations = NULL,
                          included = NULL, atom = NULL, constants = NULL,
                          positive_infinite = character()){

  .bt_population_from_rows(chains, generation, events, defined, kind, log_weights,
                           iterations, included, atom, constants, positive_infinite)
}

# Only a validated fitted source can issue an owner token. A generation label
# supplied by an importer remains descriptive and never grants provenance.
.bt_population_from_rows <- function(chains, generation, events = NULL, defined = NULL,
                                     kind = "posterior", log_weights = NULL, iterations = NULL,
                                     included = NULL, atom = NULL, constants = NULL,
                                     positive_infinite = character(), owner = NULL) {
  if(missing(generation) || length(generation) != 1L || !is.null(dim(generation)) ||
     !(is.character(generation) && !is.na(generation) && nzchar(generation) ||
       is.numeric(generation) && is.finite(generation) && generation >= 0 && generation == floor(generation))){
    .bt_population_error("Supply a scalar source generation.")
  }
  if(!identical(kind, "prior") && !identical(kind, "posterior")){
    .bt_population_error("The population kind must be 'posterior' or 'prior'.")
  }
  if(is.matrix(chains)) chains <- list(chains)
  if(!is.list(chains) || !length(chains) || !all(vapply(chains, function(z){
    is.matrix(z) && is.numeric(z) && nrow(z) > 0L
  }, logical(1)))){
    .bt_population_error("Supply nonempty aligned numeric matrices, one per chain.")
  }
  ids <- if(ncol(chains[[1L]])) .bt_population_ids(colnames(chains[[1L]]), "Columns") else character()
  if(!all(vapply(chains, function(z){
    ncol(z) == length(ids) && (!length(ids) || identical(unname(colnames(z)), ids))
  }, logical(1)))){
    .bt_population_error("The chains must have identical quantity IDs in identical order.")
  }
  sizes <- vapply(chains, nrow, integer(1))
  count <- sum(sizes)
  if(!is.null(iterations) && !is.list(iterations)) iterations <- list(iterations)
  if(is.null(iterations)) iterations <- vector("list", length(chains))
  if(length(iterations) != length(chains)) .bt_population_error("Supply iterations for every chain.")
  times <- unlist(Map(.bt_population_iterations, chains, iterations), use.names = FALSE)
  values <- do.call(rbind, unname(lapply(chains, function(z) matrix(as.numeric(z), nrow(z), ncol(z)))))
  colnames(values) <- ids
  defined <- .bt_population_mask(defined, values, "defined", TRUE)
  included <- .bt_population_mask(included, values, "included", NA)
  atom <- .bt_population_mask(atom, values, "atom", NA)
  if(!is.null(constants)){
    fixed <- .bt_population_ids(names(constants), "Constant names")
    if(!is.numeric(constants) || !is.null(dim(constants)) || anyNA(constants) || any(fixed %in% ids)){
      .bt_population_error("Constants must be known numeric values with distinct quantity IDs.")
    }
    values <- cbind(values, matrix(constants, count, length(fixed), byrow = TRUE,
                                   dimnames = list(NULL, fixed)))
    fixed_mask <- matrix(TRUE, count, length(fixed), dimnames = list(NULL, fixed))
    defined <- cbind(defined, fixed_mask)
    atom <- cbind(atom, fixed_mask)
    fixed_mask[] <- NA
    included <- cbind(included, fixed_mask)
    ids <- c(ids, fixed)
  }
  positive_infinite <- .bt_population_ids(positive_infinite, "Infinite-value IDs", empty = TRUE)
  if(!all(positive_infinite %in% ids) || any(is.nan(values)) || any(values == -Inf, na.rm = TRUE) ||
     any(is.infinite(values[, !ids %in% positive_infinite, drop = FALSE]))){
    .bt_population_error("Draws contain an invalid infinity or NaN, or an unknown infinite-value ID.")
  }
  if(anyNA(defined) || any(defined == is.na(values)) || any(!defined & !is.na(atom))){
    if(kind == "posterior" && any(defined & is.na(values), na.rm = TRUE)){
      bad <- which(defined & is.na(values), arr.ind = TRUE)
      column <- bad[1L, "col"]
      .bt_population_error(.bt_missing_draws_message(
        ids[column], paste0(". Supply complete draws for this coordinate. The first missing draw is ",
                            bad[1L, "row"], ".")
      ))
    }
    .bt_population_error("Definedness, missing values and atom membership are inconsistent.")
  }
  if(is.null(events)) events <- matrix(FALSE, count, 0L)
  if(!is.matrix(events) || !is.logical(events) || nrow(events) != count || anyNA(events)){
    .bt_population_error("Supply one known logical value per draw and event.")
  }
  if(ncol(events)) .bt_population_ids(colnames(events), "Event names")
  events <- matrix(as.logical(events), count, ncol(events), dimnames = list(NULL, colnames(events)))
  if(is.null(log_weights)) log_weights <- numeric(count)
  .bt_population_record("bt_population",
    generation = generation, source_owner = owner, kind = kind, values = values, defined = defined,
    included = included, atom = atom, events = events, sizes = unname(sizes),
    iterations = times, log_weights = .bt_population_logs(log_weights, count, "Row weights"))
}

#' @rdname bt_population
#' @export
bt_ensemble <- function(populations, log_mass){

  if(!is.list(populations) || !length(populations) || !is.null(dim(populations))){
    .bt_population_error("Supply a list of source populations.")
  }
  for(x in populations) .bt_require_population(x, "bt_population")
  kind <- populations[[1L]]$kind
  if(!all(vapply(populations, function(x) identical(x$kind, kind), logical(1)))){
    .bt_population_error("Prior and posterior populations cannot be averaged together.")
  }
  ids <- names(populations)
  if(!is.null(ids)) .bt_population_ids(ids, "Model names")
  if(!is.null(names(log_mass)) && !identical(names(log_mass), ids)){
    .bt_population_error("Named model masses must match the population names in order.")
  }
  masses <- .bt_population_logs(log_mass, length(populations), "Model masses")
  names(masses) <- ids
  .bt_population_record("bt_ensemble", populations = populations, kind = kind, log_mass = masses)
}

.bt_population_resample <- function(log_weights, n, seed){

  probabilities <- exp(log_weights)
  if(any(probabilities == 0)){
    .bt_population_error("A positive row mass cannot be represented for resampling. Use the complete weighted population.")
  }
  if(!is.null(seed)){
    old_kind <- RNGkind()
    old_state <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      do.call(RNGkind, as.list(old_kind))
      if(is.null(old_state)){
        if(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)){
          rm(".Random.seed", envir = .GlobalEnv)
        }
      }else{
        assign(".Random.seed", old_state, envir = .GlobalEnv)
      }
    })
    set.seed(seed)
  }
  sample.int(length(probabilities), n, replace = TRUE, prob = probabilities)
}

.bt_population_plan <- function(owner, quantities, event, n, seed){

  sources <- if(inherits(owner, "bt_ensemble")) owner$populations else list(owner)
  masses <- if(inherits(owner, "bt_ensemble")) owner$log_mass else 0
  if(!is.null(event)){
    .bt_population_ids(event, "Events")
    if(length(event) != 1L) .bt_population_error("Select a single joint event.")
  }
  rows <- vector("list", length(sources))
  logsum <- function(z) max(z) + log(sum(exp(z - max(z))))
  event_logs <- rep(-Inf, length(sources))
  for(i in which(is.finite(masses))){
    x <- sources[[i]]
    keep <- is.finite(x$log_weights)
    if(!is.null(event)){
      if(!event %in% colnames(x$events)){
        .bt_population_error(paste0("Event '", event, "' is missing from source ", i, "."))
      }
      keep <- keep & x$events[, event]
    }
    if(!any(keep)) next
    missing <- setdiff(quantities, colnames(x$values))
    if(length(missing)){
      .bt_population_error(paste0("Unknown quantity '", missing[1L], "' in source ", i, "."))
    }
    # Normalize within each source before applying the model mass. Adding
    # a tiny model's large negative log mass directly to the row weights
    # would erase their relative sizes if it were the sole eligible model.
    weights <- x$log_weights[keep]
    event_logs[i] <- if(is.null(event) || all(keep)) 0 else logsum(weights)
    weights <- .bt_population_logs(weights, length(weights), "Eligible row weights")
    rows[[i]] <- data.frame(model = i, source = which(keep),
      chain = rep.int(seq_along(x$sizes), x$sizes)[keep],
      iteration = x$iterations[keep], log_weight = unname(weights))
  }
  if(all(vapply(rows, is.null, logical(1)))){
    .bt_population_error("No positive-mass rows satisfy the requested event.", "BayesTools_empty_population")
  }
  index <- do.call(rbind, rows)
  active <- unique(index$model)
  if(!is.null(event)){
    joint <- masses + event_logs
    if(any(!is.finite(joint[active]))){
      .bt_population_error("A joint event log mass cannot be represented.")
    }
    event_mass <- if(all(event_logs[is.finite(masses)] == 0)) 0 else logsum(joint)
    masses <- .bt_population_logs(joint, length(joint), "Conditional model masses")
  }else{
    event_mass <- 0
  }
  index$log_weight <- index$log_weight + unname(masses[index$model])
  if(any(!is.finite(index$log_weight))){
    .bt_population_error("A joint row log mass cannot be represented.")
  }
  if(!is.null(n)){
    chosen <- .bt_population_resample(index$log_weight, n, seed)
    index <- index[chosen, , drop = FALSE]
    index$log_weight <- -log(n)
  }
  if(identical(owner$kind, "prior")){
    index$chain <- NA_integer_
    index$iteration <- NA_real_
  }
  index$occurrence <- seq_len(nrow(index))
  rownames(index) <- NULL
  .bt_population_record("bt_allocation", owner = owner, sources = sources,
    index = index, event = event, log_event_mass = event_mass, log_model_mass = masses,
    resampled = !is.null(n))
}

.bt_population_projection <- function(plan, quantities, rows){

  .bt_population_ids(quantities, "Quantities", empty = TRUE)
  .bt_population_record("bt_samples", plan = plan, quantities = unname(quantities), rows = rows)
}

.bt_population_check_rows <- function(rows, size){

  if(!is.numeric(rows) || !is.null(dim(rows)) || !length(rows) || any(!is.finite(rows)) ||
     any(rows != floor(rows)) || any(rows < 1 | rows > size) || anyDuplicated(rows)){
    .bt_population_error("Use distinct, positive, in-range occurrence positions.")
  }
}

#' @rdname bt_population
#' @export
bt_samples <- function(population, quantities, event = NULL, rows = NULL, n = NULL, seed = NULL){

  .bt_population_ids(quantities, "Quantities", empty = TRUE)
  if(!is.null(seed) && is.null(n)) .bt_population_error("A seed requires a resampling size 'n'.")
  if(inherits(population, "bt_samples")){
    .bt_require_population(population, "bt_samples")
    plan <- population$plan
    positions <- population$rows
    if(!is.null(event) || !is.null(n) || !all(quantities %in% population$quantities)){
      .bt_population_error("A projection can only select existing rows and quantities. Start a new request at the population.")
    }
  }else{
    if(inherits(population, "bt_ensemble")){
      .bt_require_population(population, "bt_ensemble")
    }else{
      .bt_require_population(population, "bt_population")
    }
    if(!is.null(n)){
      count <- function(x, lower){
        is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x) &&
          x >= lower && x <= .Machine$integer.max && x == floor(x)
      }
      if(!count(n, 1) || (!is.null(seed) && !count(seed, 0))){
        .bt_population_error("Supply a positive integer 'n' and a nonnegative integer 'seed'.")
      }
      if(!is.null(rows)) .bt_population_check_rows(rows, n)
    }
    plan <- .bt_population_plan(population, quantities, event, n, seed)
    positions <- seq_len(nrow(plan$index))
  }
  if(!is.null(rows)){
    if(is.null(n)) .bt_population_check_rows(rows, length(positions))
    positions <- positions[rows]
  }
  .bt_population_projection(plan, quantities, positions)
}

#' @rdname bt_population
#' @export
bt_join_samples <- function(...){

  views <- list(...)
  if(length(views) < 2L) .bt_population_error("Supply at least two jointly bound projections.")
  for(x in views) .bt_require_population(x, "bt_samples")
  first <- views[[1L]]
  for(x in views[-1L]){
    if(!identical(first$plan$owner, x$plan$owner) ||
       !identical(first$plan$event, x$plan$event) ||
       !identical(first$rows, x$rows) ||
       ((first$plan$resampled || x$plan$resampled) && !identical(first$plan, x$plan))){
      .bt_population_error("The source population, event or ordered occurrences differ.",
                           "BayesTools_incompatible_population")
    }
  }
  ids <- as.character(unlist(lapply(views, function(x) x$quantities), use.names = FALSE))
  .bt_population_projection(first$plan, ids, first$rows)
}

.bt_population_gather <- function(samples, field){

  .bt_require_population(samples, "bt_samples")
  plan <- samples$plan
  ids <- samples$quantities
  rows <- samples$rows
  model <- plan$index$model[rows]
  source <- plan$index$source[rows]
  out <- matrix(if(field == "values") NA_real_ else NA, length(rows), length(ids),
                dimnames = list(NULL, ids))
  if(length(ids)) for(i in unique(model)){
    at <- which(model == i)
    out[at, ] <- plan$sources[[i]][[field]][source[at], ids, drop = FALSE]
  }
  out
}

#' @rdname bt_population
#' @export
as.matrix.bt_samples <- function(x, ...){

  .bt_population_gather(x, "values")
}

#' @rdname bt_population
#' @export
bt_sample_masks <- function(samples){

  list(defined = .bt_population_gather(samples, "defined"),
       included = .bt_population_gather(samples, "included"),
       atom = .bt_population_gather(samples, "atom"))
}

#' @rdname bt_population
#' @export
bt_sample_info <- function(samples){

  .bt_require_population(samples, "bt_samples")
  plan <- samples$plan
  out <- plan$index[samples$rows, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "kind") <- plan$owner$kind
  attr(out, "generation") <- lapply(plan$sources, function(x) x$generation)
  attr(out, "resampled") <- plan$resampled
  attr(out, "event") <- plan$event
  attr(out, "log_model_mass") <- plan$log_model_mass
  attr(out, "log_event_mass") <- plan$log_event_mass
  out
}
