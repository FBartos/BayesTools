# JAGS objects stay local to one transaction. The sampled variables and
# terminal RNG states together identify the input to the next transaction.
.engine_error <- function(message, kind = "request") {
  stop(errorCondition(message, class = c(paste0("bt_engine_", kind, "_error"),
                                         "bt_engine_error", "bt_error"), call = NULL))
}

.engine_count <- function(x, name, minimum = 0L) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != 1L || !is.finite(x) ||
      x < minimum || x > .Machine$integer.max || x != floor(x)) {
    .engine_error(sprintf("'%s' must be one whole number from %d to %d.",
                          name, minimum, .Machine$integer.max))
  }
  as.integer(x)
}

.engine_backend <- function() {
  jags <- rjags::jags.version()
  interface <- numeric_version(getNamespaceVersion("rjags"))
  if (jags < "5.0.0" || interface < "5-5") {
    .engine_error("Use JAGS 5.0.0 or later with rjags 5-5 or later.", "backend")
  }
  list(jags = as.character(jags), rjags = as.character(interface))
}

# JAGS consumes array values in R storage order. Keep the dimensions and
# drop R-specific metadata, which may retain the caller's environment.
.engine_arrays <- function(x, name) {
  if (!is.list(x) || is.object(x) || !is.null(dim(x))) {
    .engine_error(paste0("Supply '", name, "' as a named list of JAGS arrays."))
  }
  if (!length(x)) return(list())
  ids <- names(x)
  if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    .engine_error(paste0("Supply unique, nonempty names in '", name, "'."))
  }
  out <- lapply(seq_along(x), function(i) {
    value <- x[[i]]
    if (is.object(value) || !typeof(value) %in% c("double", "integer", "logical") ||
        !length(value) || any(is.nan(value) | is.infinite(value))) {
      .engine_error(sprintf("Invalid '%s' entry '%s'. Supply numeric values or NA.", name, ids[i]))
    }
    shape <- dim(value)
    attributes(value) <- NULL
    if (is.logical(value)) value <- as.integer(value)
    if (!is.null(shape)) dim(value) <- as.integer(shape)
    value
  })
  stats::setNames(out, as.character(ids))
}

.engine_seeds <- function(chains, seed) bt_with_seed(seed, sample.int(.Machine$integer.max, chains))

.engine_initial_values <- function(inits, chains, seed) {
  if (is.null(inits)) inits <- list()
  if (!is.list(inits) || is.object(inits)) {
    .engine_error("Supply 'inits' as a named list or one list for each chain.")
  }
  if (length(inits) && all(vapply(inits, is.list, logical(1)))) {
    if (length(inits) != chains) .engine_error("Supply one initial-value list per chain.")
    values <- lapply(inits, .engine_arrays, name = "inits")
  } else {
    values <- rep(list(.engine_arrays(inits, "inits")), chains)
  }
  if (any(vapply(values, function(x) length(x) > 0L && any(startsWith(names(x), ".RNG.")), logical(1)))) {
    .engine_error("Use 'seed' to set the JAGS generators. Omit .RNG.* from 'inits'.")
  }
  seeds <- .engine_seeds(chains, seed)
  lapply(seq_len(chains), function(i) {
    c(values[[i]], list(.RNG.name = "base::Super-Duper", .RNG.seed = seeds[i]))
  })
}

.engine_steps <- function(adapt, burnin, sample, thin) {
  if ((as.double(adapt) + burnin + sample) * thin > .Machine$integer.max) {
    .engine_error("The requested iterations exceed JAGS limits. Reduce adapt, burnin, sample or thin.")
  }
}

.engine_check_block <- function(chains, states, n, sample, thin, variables = NULL) {
  if (!inherits(chains, "mcmc.list") || length(chains) != n || n < 1L ||
      !is.list(states) || length(states) != n) {
    .engine_error("Expected one sample matrix and terminal state per chain.", "source")
  }
  if (is.null(variables)) variables <- colnames(chains[[1L]])
  if (!length(variables) || anyNA(variables) || any(!nzchar(variables)) || anyDuplicated(variables)) {
    .engine_error("The requested monitors must produce distinct, named JAGS columns.", "monitor")
  }
  for (i in seq_len(n)) {
    chain <- chains[[i]]
    if (!inherits(chain, "mcmc") || !is.matrix(chain) || !is.numeric(chain) ||
        nrow(chain) != sample || !identical(colnames(chain), variables) ||
        !identical(attr(chain, "mcpar"), attr(chains[[1L]], "mcpar")) || coda::thin(chain) != thin) {
      .engine_error("The sampled chain dimensions, timing or monitor names do not agree.", "source")
    }
    if (any(!is.finite(chain))) {
      .engine_error("A monitored value is missing or nonfinite. Monitor defined coordinates only.", "monitor")
    }
    state <- states[[i]]
    if (!is.list(state) || !is.character(state[[".RNG.name"]]) ||
        length(state[[".RNG.name"]]) != 1L || !nzchar(state[[".RNG.name"]]) ||
        !is.numeric(state[[".RNG.state"]]) || !length(state[[".RNG.state"]]) ||
        anyNA(state[[".RNG.state"]])) {
      .engine_error(sprintf("Missing terminal RNG state for chain %d.", i), "source")
    }
  }
  invisible(NULL)
}

# Parse JAGS monitor variable name ("mu", "omega", "b[1:3]", "M[1:2,2]", "x[2L]")
# strictly matching JAGS/rjags subset grammar without discarding empty fields.
.engine_parse_varname <- function(varname) {
  s <- trimws(varname)
  if (!grepl("\\[", s)) {
    if (!grepl("^[A-Za-z][A-Za-z0-9._]*$", s)) {
      .engine_error(paste("Invalid monitor name:", varname), "monitor")
    }
    return(list(name = s, lower = NULL, upper = NULL))
  }
  m <- regexec("^([A-Za-z][A-Za-z0-9._]*)\\s*\\[(.*)\\]$", s)
  parts <- regmatches(s, m)[[1L]]
  if (length(parts) != 3L) .engine_error(paste("Invalid monitor name:", varname), "monitor")
  base <- parts[2L]
  inside <- trimws(parts[3L])
  if (!nzchar(inside) || startsWith(inside, ",") || endsWith(inside, ",") ||
      grepl(",\\s*,", inside)) {
    .engine_error(paste("Invalid monitor subset:", varname), "monitor")
  }
  parse_pos_int <- function(tok) {
    tok <- trimws(tok)
    if (!grepl("^[0-9]+L?$", tok)) {
      .engine_error(paste("Invalid monitor index:", varname), "monitor")
    }
    val <- suppressWarnings(as.integer(sub("L$", "", tok)))
    if (is.na(val) || val < 1L) .engine_error(paste("Invalid monitor index:", varname), "monitor")
    val
  }
  toks <- trimws(strsplit(inside, ",", fixed = TRUE)[[1L]])
  lower <- upper <- integer(length(toks))
  for (i in seq_along(toks)) {
    tk <- toks[i]
    if (!nzchar(tk) || startsWith(tk, ":") || endsWith(tk, ":")) {
      .engine_error(paste("Invalid monitor slice:", varname), "monitor")
    }
    ab <- strsplit(tk, ":", fixed = TRUE)[[1L]]
    if (length(ab) == 1L) {
      val <- parse_pos_int(ab)
      lower[i] <- upper[i] <- val
    } else if (length(ab) == 2L) {
      lo <- parse_pos_int(ab[1L])
      hi <- parse_pos_int(ab[2L])
      if (hi < lo) .engine_error(paste("Invalid monitor slice:", varname), "monitor")
      lower[i] <- lo
      upper[i] <- hi
    } else {
      .engine_error(paste("Invalid monitor slice:", varname), "monitor")
    }
  }
  list(name = base, lower = lower, upper = upper)
}

.engine_coda_names <- function(basename, dim) {
  if (prod(dim) == 1) return(basename)
  ndim <- length(dim)
  lower <- rep(1L, ndim)
  upper <- as.integer(dim)
  pn <- tryCatch(.engine_parse_varname(basename), bt_engine_error = function(e) NULL)
  if (!is.null(pn) && !is.null(pn$lower) && !is.null(pn$upper)) {
    if (length(pn$lower) == length(pn$upper)) {
      dim2 <- pn$upper - pn$lower + 1L
      if (isTRUE(all.equal(dim[dim != 1L], dim2[dim2 != 1L], check.attributes = FALSE))) {
        basename <- pn$name
        lower <- pn$lower
        upper <- pn$upper
        ndim <- length(dim2)
      }
    }
  }
  indices <- as.character(seq.int(lower[1L], upper[1L]))
  if (ndim > 1L) {
    for (i in 2:ndim) {
      indices <- outer(indices, seq.int(lower[i], upper[i]), FUN = paste, sep = ",")
    }
  }
  paste0(basename, "[", as.vector(indices), "]")
}

# The native functions return a message when JAGS fails. Interrupts and time
# limits are R's own errors and pass through.
.engine_jags <- function(routine, ..., kind = "backend") {
  out <- .Call(routine, ...)
  if (is.character(out)) .engine_error(out, kind)
  out
}

# One JAGS session for all chains, or one for each chain when several threads
# run them. Apple's version of JAGS runs the chains of a session concurrently
# whatever the number of threads, so there each chain has its own as well.
.engine_sample <- function(program, data, monitor, initial, sample, burnin, adapt, thin, silent,
                           sampler_plan = NULL, threads = 1L) {
  .engine_steps(adapt, burnin, sample, thin)
  loadNamespace("rjags")
  file <- tempfile(fileext = ".bug")
  writeLines(program, file)
  on.exit(unlink(file), add = TRUE)
  rng_names <- vapply(initial, function(state) {
    if (is.character(state[[".RNG.name"]]) && length(state[[".RNG.name"]]) == 1L) state[[".RNG.name"]] else NA_character_
  }, character(1))
  values <- lapply(initial, function(state) state[names(state) != ".RNG.name"])
  separate <- threads > 1L || identical(unname(Sys.info()["sysname"]), "Darwin")
  silent <- silent || threads > 1L
  groups <- if (separate) as.list(seq_along(initial)) else list(seq_along(initial))
  sampler_plan <- .decompose_pairs(sampler_plan)
  sessions <- list()
  on.exit(for (session in sessions) .Call(C_bt_jags_close, session$handle), add = TRUE)

  iterate <- function(n, label) {
    if (n <= 0L) return(invisible(NULL))
    if (!silent) {
      cat(label, "\n")
      bar <- utils::txtProgressBar(min = 0, max = n, style = 3L)
      on.exit(close(bar), add = TRUE)
    }
    # Threads keep their caches for the whole phase and look for interrupts
    chunk <- if (threads > 1L) n else as.integer(ceiling(n / 50))
    done <- 0L
    while (done < n) {
      step <- min(chunk, n - done)
      .engine_jags(C_bt_jags_update, lapply(sessions, `[[`, "handle"), step, as.integer(threads))
      done <- done + step
      if (!silent) utils::setTxtProgressBar(bar, done)
    }
  }

  for (chains in groups) {
    sessions <- c(sessions, list(.engine_jags(C_bt_jags_open, file, data, values[chains], rng_names[chains], sampler_plan)))
  }
  if (!silent) cat(sessions[[1L]]$output)
  if (any(vapply(sessions, `[[`, logical(1), "shared"))) threads <- 1L
  adapting <- any(vapply(sessions, `[[`, logical(1), "adapting"))
  adapted <- TRUE
  if (adapting) {
    iterate(as.integer(adapt * thin), "Adapting")
    adapted <- all(vapply(sessions, function(session) .engine_jags(C_bt_jags_adapt_finish, session$handle), logical(1)))
    if (adapt > 0L && !adapted) {
      warning(warningCondition("JAGS adaptation was incomplete.", class = "bt_engine_adaptation_warning",
                               call = NULL))
    }
  }
  iterate(as.integer(burnin * thin), "Burn-in")
  parsed <- lapply(monitor, .engine_parse_varname)
  for (session in sessions) {
    .engine_jags(C_bt_jags_set_monitors, session$handle, vapply(parsed, `[[`, character(1), "name"),
                 lapply(parsed, `[[`, "lower"), lapply(parsed, `[[`, "upper"), as.integer(thin), kind = "monitor")
  }
  iterate(as.integer(sample * thin), "Sampling")
  start <- (if (adapting) as.double(adapt) else 0) * thin + as.double(burnin) * thin + thin
  blocks <- lapply(sessions, function(session) {
    raw <- .engine_jags(C_bt_jags_collect, session$handle, as.integer(sample * thin))
    raw$chains <- .engine_chains(raw$monitors, start, thin)
    raw$state <- Map(function(state, name) c(state, list(.RNG.name = name)), raw$state, raw$rng)
    raw
  })
  if (!all(vapply(blocks, function(x) identical(x$samplers, blocks[[1L]]$samplers), logical(1)))) {
    .engine_error("JAGS chains received different sampler assignments.", "backend")
  }
  chains <- coda::mcmc.list(do.call(c, lapply(blocks, `[[`, "chains")))
  states <- do.call(c, lapply(blocks, function(block) unname(block$state)))
  .engine_check_block(chains, states, length(initial), sample, thin)
  reports <- Filter(length, lapply(blocks, `[[`, "reports"))
  list(chains = chains, end_state = states, adapted = adapted, samplers = blocks[[1L]]$samplers,
       reports = if (length(reports)) reports)
}

# The monitored arrays have the iterations and the chains as last dimensions.
.engine_chains <- function(monitors, start, thin) {
  if (!length(monitors)) .engine_error("No monitored values were returned by JAGS.", "monitor")
  parts <- lapply(names(monitors), function(name) {
    d <- dim(monitors[[name]])
    if (length(d) < 3L) .engine_error("Invalid dimensions for sampled output.", "monitor")
    shape <- d[seq_len(length(d) - 2L)]
    list(names = .engine_coda_names(name, shape),
         values = array(monitors[[name]], c(prod(shape), d[length(d) - 1L], d[length(d)])))
  })
  lapply(seq_len(dim(parts[[1L]]$values)[3L]), function(chain) {
    draws <- do.call(cbind, lapply(parts, function(part) t(matrix(part$values[, , chain], nrow(part$values)))))
    colnames(draws) <- unlist(lapply(parts, `[[`, "names"))
    coda::mcmc(draws, start = start, thin = thin)
  })
}

# Only installed R package names and versions are persisted. Resolve the
# DLL in the active library on every process.
.load_jags_packages <- function(modules) {
  for (pkg in names(modules)) {
    if (!requireNamespace(pkg, quietly = TRUE) ||
        as.character(getNamespaceVersion(pkg)) != modules[[pkg]]) {
      .engine_error(paste("Install the matching JAGS module package", pkg, modules[[pkg]]), "backend")
    }
    dll <- getLoadedDLLs()[[pkg]]
    if (is.null(dll)) .engine_error(paste("No package DLL for", pkg), "backend")
    rjags::load.module(pkg, path = dirname(dll[["path"]]), quiet = TRUE)
  }
  invisible(NULL)
}

# Execution hooks belong to the current process. The run carries only
# optional disposable acceleration data, never code, handles or paths.
.sample_chains <- function(program, data, monitor, initial, sample, burnin, adapt, thin, silent,
                           cores, modules, module_control, previous = NULL,
                           sampler_plan = NULL) {
  .load_jags_packages(modules)
  count <- min(.engine_count(cores, "cores", 1L), length(initial))
  if (!is.null(module_control)) {
    if (!is.list(module_control) || !is.function(module_control$begin) ||
        !is.function(module_control$end)) .engine_error("Invalid module lifecycle.")
    module_control$begin(as.list(previous), module_control$config)
  }
  block <- .engine_sample(program, data, monitor, initial, sample, burnin, adapt, thin, silent,
                          sampler_plan = sampler_plan, threads = count)
  if (length(block$reports)) .record_corrections(block$reports)
  if (!is.null(module_control)) block$module_state <- list(module_control$end(module_control$config))
  block
}

.engine_plan_binding <- function(program, data) {
  digest::digest(list(program = as.character(program), data = data),
                 algo = "xxhash64", serializeVersion = 2L)
}

# Upgrade component plans from the first development builds on both
# a fresh run of a saved model and an extension of a saved chain.
.engine_sampler_plan <- function(plan) {
  if (!is.list(plan) || !is.list(plan$groups) ||
      !(identical(plan$version, 2L) || identical(plan$version, 3L))) {
    .engine_error("Supply a valid Stage B2 sampler plan or NULL.")
  }
  version <- .sampler_plan_version(plan$groups)
  if (plan$version > version) .engine_error("Sampler plan version 3 requires a variance component declaration.")
  plan$version <- version
  plan
}

.engine_stamp <- function(record) {
  record$fingerprint <- digest::digest(record, algo = "xxhash64", serializeVersion = 2L)
  structure(record, class = "bt_run")
}

.engine_validate <- function(run) {
  if (!identical(class(run), "bt_run") || !is.list(run) || !identical(run[["version"]], 2L)) {
    .engine_error("Supply a current bt_run() result. Refit older models.", "source")
  }
  record <- unclass(run)
  fingerprint <- record[["fingerprint"]]
  record[["fingerprint"]] <- NULL
  if (!identical(fingerprint, digest::digest(record, algo = "xxhash64", serializeVersion = 2L))) {
    .engine_error("The saved JAGS run has changed. Restore the original run or refit.", "source")
  }
  if (!identical(record$backend, .engine_backend())) {
    .engine_error("The JAGS or rjags version has changed. Refit before extending.", "backend")
  }
  .engine_check_block(record$chains, record$end_state, length(record$chains), record$sample, record$thin)
  record
}

# Adaptation, burn-in and sampling counts use retained-draw units. JAGS
# skips adaptation for samplers that require none. Public iteration labels
# reserve the requested warm-up interval in either case.
#' Run JAGS and continue saved chains
#'
#' Compile and sample a JAGS model or extend all chains from their saved
#' terminal states. The input run stays unchanged.
#'
#' @param module_control Optional list with functions `begin(previous, config)` and `end(config)` and a configuration named `config`. The first function installs acceleration data before model compilation. The second may return serializable cache data for the next run. Supply the hooks again when extending. They must leave the target distribution unchanged.
#' @param sampler_plan Optional serializable sampler declaration generated by [bt_sampler_program()] and bound directly to JAGS nodes during initialization.
#' @param discard_previous If true, treat all earlier draws as warm-up. Continue from their terminal states and keep only the new draws.
#' @param modules Installed R packages with a JAGS module matching the package name. Saved chains require matching package versions.
#' @param cores Number of threads that run the chains. It does not change the draws, except for rounding. Chains with samplers of the `glm` module of JAGS run one after another.
#' @param program One character string containing the JAGS model. Supply
#'   realized inputs in `data`. JAGS data blocks are unsupported.
#' @param data A named list of numeric or logical scalars, vectors or arrays.
#'   Use `list()` for no inputs and `NA` for missing observations.
#'   Names within arrays and other R metadata are discarded.
#' @param monitor Distinct JAGS monitor names. Each requested trace must be
#'   available and finite at every retained iteration.
#' @param chains Positive integer number of chains. With one
#'   core they run in turn.
#' @param sample Positive number of draws to retain per chain in this call.
#' @param burnin Number of draws to discard per chain after adaptation.
#' @param adapt Number of draws allocated to sampler adaptation on this call.
#'   Set to zero to disable adaptation. JAGS can skip unnecessary adaptation.
#' @param thin Positive integer number of iterations per draw.
#' @param seed Optional integer seed. An explicit seed preserves the caller's
#'   random number stream. Otherwise chain seeds come from that stream.
#' @param inits Optional named list of initial values or one such list per
#'   chain. The engine supplies the random number generator fields.
#' @param silent Logical. Suppress compilation messages and progress bars, which
#'   are shown with one core only.
#' @param run An unchanged result of `bt_run()` or `bt_extend()`.
#'
#' @details
#' The counts for adaptation, burn-in and sampling are whole numbers in units
#' of `thin` iterations. The first public iteration is
#' `(adapt + burnin) * thin + 1`. Extension appends to this schedule
#' and records its own adaptation separately. An incomplete requested
#' adaptation produces a `bt_engine_adaptation_warning`.
#'
#' Save with `saveRDS()` and restore with `readRDS()`. Extension
#' requires the same JAGS and rjags versions and the same available modules
#' and sampler settings. JAGS rebuilds its samplers from the last parameter
#' and generator states. Adaptive samplers can follow a different path from
#' an uninterrupted run because their tuning history is not saved.
#'
#' Invalid requests, missing monitors, backend errors and changes to a saved
#' run raise a condition inheriting from `bt_engine_error`.
#'
#' @returns A serializable `bt_run` list. The `chains` field is a
#' `coda::mcmc.list` with JAGS column names. The record includes
#' `program`, `data`, `monitor`, `end_state` for each
#' chain, the retained per-chain `sample` count, settings, sampler assignments,
#' the initial adaptation result, the extension history, backend versions,
#' a schema version and a fingerprint. When `discard_previous = TRUE`,
#' the old sample count is added to `burnin` and `sample` counts only
#' the new draws. No live JAGS model is retained.
#'
#' @examples
#' \dontrun{
#' run <- bt_run("model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }",
#'               list(y = 0.2), "mu", chains = 2L, sample = 200L, seed = 12L)
#' longer <- bt_extend(run, 100L)
#' summary(longer$chains)
#' }
#' @aliases engine
#' @rdname engine
bt_run <- function(program, data, monitor, chains = 3L, sample = 5000L, burnin = 2000L,
                   adapt = 500L, thin = 1L, seed = NULL, inits = NULL, silent = TRUE, cores = 1L,
                   modules = character(), module_control = NULL,
                   sampler_plan = NULL) {
  if (!is.character(program) || length(program) != 1L || is.na(program) || !nzchar(trimws(program))) {
    .engine_error("Supply one nonempty JAGS model program.")
  }
  program <- as.character(program)
  if (grepl("\\bdata\\s*\\{", gsub("#[^\n]*", "", program), perl = TRUE)) {
    .engine_error("Supply realized data directly. JAGS data blocks cannot be replayed.")
  }
  if (!is.character(monitor) || !is.null(dim(monitor)) || !length(monitor) ||
      anyNA(monitor) || any(!nzchar(trimws(monitor))) || anyDuplicated(monitor)) {
    .engine_error("Supply distinct, nonempty JAGS monitor names.", "monitor")
  }
  monitor <- as.character(monitor)
  data <- .engine_arrays(data, "data")
  chains <- .engine_count(chains, "chains", 1L)
  sample <- .engine_count(sample, "sample", 1L)
  burnin <- .engine_count(burnin, "burnin")
  adapt <- .engine_count(adapt, "adapt")
  thin <- .engine_count(thin, "thin", 1L)
  if (!is.null(seed)) seed <- .engine_count(seed, "seed", -.Machine$integer.max)
  if (!is.logical(silent) || length(silent) != 1L || is.na(silent)) .engine_error("Supply TRUE or FALSE for 'silent'.")
  silent <- isTRUE(silent)
  if (!is.null(sampler_plan)) {
    sampler_plan <- .engine_sampler_plan(sampler_plan)
    if (length(sampler_plan$groups) > 0L || !is.null(sampler_plan$binding)) {
      expected_binding <- .engine_plan_binding(program, data)
      if (!identical(sampler_plan$binding, expected_binding)) {
        .engine_error("Sampler plan does not match the supplied JAGS program and data. Rebuild it from this model.")
      }
    }
  }
  .engine_steps(adapt, burnin, sample, thin)
  backend <- .engine_backend()
  initial <- .engine_initial_values(inits, chains, seed)
  if (!is.character(modules) || anyNA(modules) || anyDuplicated(modules) ||
      !all(grepl("^[A-Za-z][A-Za-z0-9.]*$", modules))) .engine_error("Invalid JAGS module package names.")
  modules <- vapply(modules, function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) .engine_error(paste("Install the module package", pkg))
    as.character(getNamespaceVersion(pkg))
  }, character(1))
  block <- .sample_chains(program, data, monitor, initial, sample, burnin, adapt, thin, silent, cores,
                          modules, module_control, sampler_plan = sampler_plan)
  first <- (as.double(adapt) + burnin) * thin + 1
  draws <- coda::mcmc.list(lapply(block$chains, function(chain) {
    coda::mcmc(as.matrix(chain), start = first, thin = thin)
  }))
  .engine_stamp(list(version = 2L, backend = backend, program = program, data = data, monitor = monitor,
                     chains = draws, end_state = block$end_state, sample = sample, burnin = burnin,
                     adapt = adapt, adapted = block$adapted, thin = thin, seed = seed, silent = silent,
                     extensions = list(), modules = modules, samplers = block$samplers,
                     reports = .engine_reports(block, sample, thin, length(initial)),
                     module_state = block$module_state, sampler_plan = sampler_plan))
}

#' @rdname engine
bt_extend <- function(run, sample, adapt = 0L, cores = 1L, discard_previous = FALSE, silent = NULL,
                      module_control = NULL) {
  record <- .engine_validate(run)
  if (!is.null(record$sampler_plan)) record$sampler_plan <- .engine_sampler_plan(record$sampler_plan)
  if (!is.null(silent)) {
    if (!isTRUE(silent) && !isFALSE(silent)) .engine_error("Supply TRUE or FALSE for 'silent'.")
    record$silent <- isTRUE(silent)
  }
  sample <- .engine_count(sample, "sample", 1L)
  adapt <- .engine_count(adapt, "adapt")
  if (!isTRUE(discard_previous) && !isFALSE(discard_previous)) .engine_error("Invalid discard_previous.")
  first <- stats::start(record$chains[[1L]])
  total <- as.double(record$sample) + sample
  if (first + (total - 1) * record$thin > .Machine$integer.max) {
    .engine_error("The extended iteration numbers exceed the integer limit.")
  }
  block <- .sample_chains(record$program, record$data, record$monitor, record$end_state,
                          sample, 0L, adapt, record$thin, record$silent, cores, record$modules,
                          module_control, record$module_state,
                          sampler_plan = record$sampler_plan)
  n <- length(record$chains)
  .engine_check_block(block$chains, block$end_state, n, sample, record$thin,
                      colnames(record$chains[[1L]]))
  if (discard_previous) {
    first <- first + as.double(record$sample) * record$thin
    record$burnin <- as.double(record$burnin) + record$sample
    total <- sample
  }
  record$chains <- coda::mcmc.list(lapply(seq_len(n), function(i) {
    values <- as.matrix(block$chains[[i]])
    if (!discard_previous) values <- rbind(as.matrix(record$chains[[i]]), values)
    coda::mcmc(values, start = first, thin = record$thin)
  }))
  if (discard_previous) record$reports <- NULL
  record$reports <- c(record$reports, .engine_reports(block, sample, record$thin, n))
  if (!identical(record$samplers, block$samplers)) {
    .engine_error("JAGS sampler assignments changed during extension. Load the same JAGS modules as for the first run.", "backend")
  }
  record$samplers <- block$samplers
  record$module_state <- block$module_state
  record$sample <- as.integer(total)
  record$end_state <- block$end_state
  record$extensions[[length(record$extensions) + 1L]] <- list(
    sample = sample, adapt = adapt, adapted = block$adapted, discard_previous = discard_previous
  )
  .engine_stamp(record)
}

# Diagnostic records describe completed sampling blocks. Unlike
# acceleration data, they remain part of a fit after cache removal.
.engine_reports <- function(block, sample, thin, chains) {
  if (!length(block$reports)) return(NULL)
  list(list(workers = block$reports, sample = sample, thin = thin, chains = chains))
}

.sampler_session <- new.env(parent = emptyenv())

# The controller owns session totals. Count each returned transition
# exactly once regardless of how chains were split between sessions.
.record_corrections <- function(reports) {
  for (worker in reports) for (entry in worker) {
    if (entry[[2L]] %in% c("R2Orbit", "GaussianReduced", "VarianceComponents")) next
    counters <- entry[[1L]]
    old <- bt_sampler_counts()
    .sampler_session$corrections <- old + counters[c(4L, 5L)] + counters[c(6L, 7L)]
  }
  invisible(NULL)
}

bt_sampler_counts <- function(clear = FALSE) {
  if (!isTRUE(clear) && !isFALSE(clear)) .engine_error("Use TRUE or FALSE for clear.")
  if (clear || is.null(.sampler_session$corrections)) .sampler_session$corrections <- c(0, 0)
  .sampler_session$corrections
}
