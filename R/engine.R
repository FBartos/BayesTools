# JAGS objects stay local to one transaction. The sampled variables and
# terminal RNG states together identify the input to the next transaction.
.engine_error <- function(message, kind = "request") {
  stop(errorCondition(message, class = c(paste0("bt_engine_", kind, "_error"),
                                         "bt_engine_error", "bt_error"), call = NULL))
}

.engine_worker_init <- function(paths) {
  .libPaths(paths)
  loadNamespace("BayesTools")
  loadNamespace("rjags")
  list(
    BayesTools = as.character(getNamespaceVersion("BayesTools")),
    rjags = as.character(getNamespaceVersion("rjags")),
    jags = as.character(rjags::jags.version())
  )
}
environment(.engine_worker_init) <- baseenv()

.engine_adaptive_stepper <- function(initial = 25L) {
  next_raw_step <- as.integer(initial)
  list(
    update = function(actual_raw, dt, unit = 1L, target_sec = 2.0) {
      if (actual_raw <= 0L) return(next_raw_step)
      cap <- as.integer(min(as.double(.Machine$integer.max),
                            as.double(max(1L, next_raw_step)) * 4))
      full_raw <- max(as.double(unit), floor(as.double(next_raw_step) / unit) * unit)
      is_full <- as.double(actual_raw) >= full_raw
      if (is.finite(dt) && dt >= 0.02) {
        est <- max(1L, as.integer(round(actual_raw * target_sec / dt)))
        if (dt > target_sec) {
          next_raw_step <<- min(est, actual_raw)
        } else if (is_full) {
          next_raw_step <<- min(est, cap)
        } else {
          tail_cap <- as.integer(min(as.double(cap), as.double(actual_raw) * 4))
          next_raw_step <<- min(est, max(next_raw_step, tail_cap))
        }
      } else if (is_full) {
        next_raw_step <<- cap
      }
      next_raw_step
    },
    init = function(total_raw) {
      max(1, min(total_raw, as.double(max(1L, next_raw_step))))
    }
  )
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

.engine_seeds <- function(chains, seed) {
  if (!is.null(seed)) {
    saved <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (saved) previous <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    kinds <- RNGkind()
    on.exit({
      do.call(RNGkind, as.list(kinds))
      if (saved) {
        assign(".Random.seed", previous, envir = .GlobalEnv)
      } else {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    })
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  }
  sample.int(.Machine$integer.max, chains)
}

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
  pn <- tryCatch(.engine_parse_varname(basename), error = function(e) NULL)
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

.engine_check_abort <- function(abort_file) {
  if (!is.null(abort_file) && file.exists(abort_file)) {
    stop(errorCondition("Chain aborted after a sibling chain failed.",
                        class = c("bt_engine_sibling_abort_error", "bt_engine_error"),
                        call = NULL))
  }
}

.engine_sample_native <- function(program, data, monitor, initial, sample, burnin, adapt, thin,
                                  silent, sampler_plan, abort_file = NULL) {
  .engine_check_abort(abort_file)
  loadNamespace("rjags")
  .engine_steps(adapt, burnin, sample, thin)
  prog_file <- tempfile(fileext = ".bug")
  writeLines(program, prog_file)
  on.exit(unlink(prog_file), add = TRUE)
  n <- length(initial)
  rng_names <- vapply(initial, function(st) {
    if (is.list(st) && is.character(st[[".RNG.name"]]) && length(st[[".RNG.name"]]) == 1L) {
      st[[".RNG.name"]]
    } else NA_character_
  }, character(1))
  inits_clean <- lapply(initial, function(st) {
    if (!is.list(st)) return(list())
    st[[".RNG.name"]] <- NULL
    st
  })
  .engine_check_abort(abort_file)
  sess <- tryCatch(
    .Call(C_bt_jags_open, prog_file, data, inits_clean, rng_names, sampler_plan),
    error = function(e) .engine_error(conditionMessage(e), "backend")
  )
  on.exit(.Call(C_bt_jags_close, sess$handle), add = TRUE)
  if (!silent && is.character(sess$output) && length(sess$output) == 1L && nzchar(sess$output)) {
    cat(sess$output)
  }

  stepper <- .engine_adaptive_stepper(25L)
  update_adaptive_state <- stepper$update
  init_adaptive_raw <- stepper$init

  run_chunks <- function(total_iter, label) {
    if (total_iter <= 0L) return(invisible(NULL))
    pb <- if (!silent && total_iter > 0L) {
      cat(label, "\n")
      utils::txtProgressBar(min = 0, max = total_iter, style = 3L)
    } else NULL
    if (!is.null(pb)) on.exit(close(pb), add = TRUE)
    chunk <- if (is.null(abort_file)) {
      max(1L, min(total_iter, as.integer(ceiling(total_iter / 50))))
    } else {
      as.integer(init_adaptive_raw(as.double(total_iter)))
    }
    done <- 0L
    while (done < total_iter) {
      .engine_check_abort(abort_file)
      step <- min(chunk, total_iter - done)
      t0 <- if (!is.null(abort_file)) proc.time()[["elapsed"]] else 0
      .Call(C_bt_jags_update, sess$handle, as.integer(step))
      done <- done + step
      if (!is.null(abort_file)) {
        dt <- proc.time()[["elapsed"]] - t0
        next_step <- update_adaptive_state(step, dt)
        if (done < total_iter) chunk <- max(1L, min(total_iter - done, next_step))
      }
      if (!is.null(pb)) utils::setTxtProgressBar(pb, done)
    }
    invisible(NULL)
  }

  tryCatch({
    adapted <- TRUE
    if (isTRUE(sess$adapting)) {
      if (adapt > 0L) run_chunks(as.integer(adapt * thin), "Adapting")
      adapted <- isTRUE(.Call(C_bt_jags_adapt_finish, sess$handle))
      if (adapt > 0L && !adapted) {
        warning(warningCondition("JAGS adaptation was incomplete.", class = "bt_engine_adaptation_warning",
                                 call = NULL))
      }
    }
    if (burnin > 0L) run_chunks(as.integer(burnin * thin), "Burn-in")

    parsed <- lapply(monitor, .engine_parse_varname)
    base_names <- vapply(parsed, `[[`, character(1), "name")
    lowers <- lapply(parsed, `[[`, "lower")
    uppers <- lapply(parsed, `[[`, "upper")
    tryCatch(
      .Call(C_bt_jags_set_monitors, sess$handle, base_names, lowers, uppers, as.integer(thin)),
      error = function(e) .engine_error(conditionMessage(e), "monitor")
    )

    run_chunks(as.integer(sample * thin), "Sampling")
    raw <- .Call(C_bt_jags_collect, sess$handle, as.integer(sample * thin))

    mon <- raw$monitors
    if (!length(mon)) .engine_error("No monitored values were returned by JAGS.", "monitor")
    start_iter <- (if (isTRUE(sess$adapting)) as.double(adapt) else 0) * thin + as.double(burnin) * thin + thin
    ans <- vector("list", n)
    for (ch in seq_len(n)) {
      ans_ch <- vector("list", length(mon))
      vnames_ch <- character(0)
      for (i in seq_along(mon)) {
        varname <- names(mon)[[i]]
        arr <- mon[[i]]
        d <- dim(arr)
        if (length(d) < 3L) .engine_error("Invalid dimensions for sampled output.", "monitor")
        vardim <- d[seq_len(length(d) - 2L)]
        nvar <- as.integer(prod(vardim))
        niter <- d[length(d) - 1L]
        vals <- as.vector(arr)
        mat <- matrix(NA_real_, nrow = niter, ncol = nvar)
        for (j in seq_len(nvar)) {
          mat[, j] <- vals[j + (seq_len(niter) - 1L) * nvar + (ch - 1L) * niter * nvar]
        }
        vnames_ch <- c(vnames_ch, .engine_coda_names(varname, vardim))
        ans_ch[[i]] <- mat
      }
      mat_ch <- do.call(cbind, ans_ch)
      colnames(mat_ch) <- vnames_ch
      ans[[ch]] <- coda::mcmc(mat_ch, start = start_iter, thin = thin)
    }
    chains <- coda::mcmc.list(ans)

    states <- raw$state
    for (ch in seq_len(n)) {
      states[[ch]][[".RNG.name"]] <- raw$rng[ch]
    }
    .engine_check_block(chains, states, n, sample, thin)
    list(chains = chains, end_state = states, adapted = adapted,
         samplers = raw$samplers, reports = raw$reports)
  }, error = function(e) {
    if (inherits(e, "bt_engine_error")) stop(e)
    .engine_error(conditionMessage(e), "backend")
  })
}

.engine_sample <- function(program, data, monitor, initial, sample, burnin, adapt, thin, silent,
                           sampler_plan = NULL, abort_file = NULL) {
  if (!is.null(sampler_plan)) {
    return(.engine_sample_native(program, data, monitor, initial, sample, burnin, adapt, thin,
                                 silent, sampler_plan, abort_file = abort_file))
  }
  .engine_check_abort(abort_file)
  .engine_steps(adapt, burnin, sample, thin)
  connection <- textConnection(program)
  on.exit(close(connection))
  progress <- if (silent) "none" else "text"
  n <- length(initial)
  tryCatch({
    .engine_check_abort(abort_file)
    model <- withCallingHandlers(
      rjags::jags.model(connection, data = data, inits = initial, n.chains = n,
                        n.adapt = 0L, n.threads = 1L, quiet = silent),
      warning = function(w) .engine_error(conditionMessage(w), "backend")
    )
    if (is.null(abort_file)) {
      adapted <- rjags::adapt(model, adapt * thin, end.adaptation = TRUE, progress.bar = progress)
      if (adapt > 0L && !adapted) {
        warning(warningCondition("JAGS adaptation was incomplete.", class = "bt_engine_adaptation_warning",
                                 call = NULL))
      }
      if (burnin > 0L) stats::update(model, n.iter = burnin * thin, progress.bar = progress)
      chains <- withCallingHandlers(
        rjags::coda.samples(model, variable.names = monitor, n.iter = sample * thin,
                            thin = thin, na.rm = FALSE, progress.bar = progress),
        warning = function(w) .engine_error(conditionMessage(w), "monitor")
      )
    } else {
      stepper <- .engine_adaptive_stepper(25L)
      update_state <- stepper$update
      init_raw <- stepper$init
      adapt_total <- as.integer(adapt * thin)
      if (adapt_total > 0L) {
        chunk <- as.integer(init_raw(as.double(adapt_total)))
        done <- 0L
        adapted <- TRUE
        while (done < adapt_total) {
          .engine_check_abort(abort_file)
          step <- min(chunk, adapt_total - done)
          last_chunk <- (done + step) >= adapt_total
          iter_before <- if (is.list(model) && is.function(model$iter)) model$iter() else NA_integer_
          t0 <- proc.time()[["elapsed"]]
          adapted <- rjags::adapt(model, step, end.adaptation = last_chunk, progress.bar = "none")
          dt <- proc.time()[["elapsed"]] - t0
          iter_after <- if (is.list(model) && is.function(model$iter)) model$iter() else NA_integer_
          actual <- if (is.numeric(iter_before) && length(iter_before) == 1L && is.finite(iter_before) &&
                        is.numeric(iter_after) && length(iter_after) == 1L && is.finite(iter_after)) {
            as.integer(max(0L, iter_after - iter_before))
          } else step
          done <- done + step
          next_step <- update_state(actual, dt)
          if (!last_chunk) chunk <- max(1L, min(adapt_total - done, next_step))
        }
      } else {
        .engine_check_abort(abort_file)
        adapted <- rjags::adapt(model, 0L, end.adaptation = TRUE, progress.bar = "none")
      }
      if (adapt > 0L && !adapted) {
        warning(warningCondition("JAGS adaptation was incomplete.", class = "bt_engine_adaptation_warning",
                                 call = NULL))
      }
      burn_total <- as.integer(burnin * thin)
      if (burn_total > 0L) {
        chunk <- as.integer(init_raw(as.double(burn_total)))
        done <- 0L
        while (done < burn_total) {
          .engine_check_abort(abort_file)
          step <- min(chunk, burn_total - done)
          t0 <- proc.time()[["elapsed"]]
          stats::update(model, n.iter = step, progress.bar = "none")
          dt <- proc.time()[["elapsed"]] - t0
          done <- done + step
          next_step <- update_state(step, dt)
          if (done < burn_total) chunk <- max(1L, min(burn_total - done, next_step))
        }
      }
      raw_init <- init_raw(as.double(sample) * as.double(thin))
      chunk_draws <- max(1L, min(sample, as.integer(floor(raw_init / thin))))
      done_draws <- 0L
      parts <- list()
      first_start <- NULL
      while (done_draws < sample) {
        .engine_check_abort(abort_file)
        step_draws <- min(chunk_draws, sample - done_draws)
        t0 <- proc.time()[["elapsed"]]
        part <- withCallingHandlers(
          rjags::coda.samples(model, variable.names = monitor, n.iter = as.integer(step_draws * thin),
                              thin = thin, na.rm = FALSE, progress.bar = "none"),
          warning = function(w) .engine_error(conditionMessage(w), "monitor")
        )
        dt <- proc.time()[["elapsed"]] - t0
        if (is.null(first_start)) first_start <- stats::start(part[[1L]])
        parts[[length(parts) + 1L]] <- part
        done_draws <- done_draws + step_draws
        next_raw <- update_state(as.integer(step_draws * thin), dt, unit = thin)
        if (done_draws < sample) {
          chunk_draws <- max(1L, min(sample - done_draws, as.integer(floor(next_raw / thin))))
        }
      }
      if (length(parts) == 1L) {
        chains <- parts[[1L]]
      } else {
        chains <- coda::mcmc.list(lapply(seq_len(n), function(ch) {
          mat <- do.call(rbind, lapply(parts, function(pt) as.matrix(pt[[ch]])))
          coda::mcmc(mat, start = first_start, thin = thin)
        }))
      }
    }
    states <- model$state(internal = TRUE)
    .engine_check_block(chains, states, n, sample, thin)
    list(chains = chains, end_state = states, adapted = adapted,
         samplers = rjags::list.samplers(model), reports = NULL)
  }, error = function(e) {
    if (inherits(e, "bt_engine_error")) stop(e)
    .engine_error(conditionMessage(e), "backend")
  })
}

# Only installed R package names and versions are persisted. Resolve the
# DLL in the active library on every process, including fresh PSOCK workers.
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
                           cores, modules, worker_output, module_control, previous = NULL,
                           sampler_plan = NULL) {
  .load_jags_packages(modules)
  count <- min(.engine_count(cores, "cores", 1L), length(initial))
  if (!is.character(worker_output) || length(worker_output) != 1L || is.na(worker_output) ||
      (nzchar(worker_output) && (!dir.exists(dirname(worker_output)) || dir.exists(worker_output)))) {
    .engine_error("Specify an output file in an existing directory or an empty string.")
  }
  if (!is.null(module_control)) {
    if (!is.list(module_control) || !is.function(module_control$begin) ||
        !is.function(module_control$end)) .engine_error("Invalid module lifecycle.")
    states <- vector("list", count)
    for (i in seq_along(previous)) {
      j <- (i - 1L) %% count + 1L
      states[[j]] <- c(states[[j]], previous[i])
    }
  }
  if (count == 1L) {
    if (!is.null(module_control)) module_control$begin(states[[1L]], module_control$config, count)
    # Apple's dispatch backend can execute several chains concurrently
    # even with n.threads=1. Use a single live chain at a time there.
    if (length(initial) > 1L && identical(unname(Sys.info()["sysname"]), "Darwin")) {
      pieces <- lapply(initial, .single_chain, program = program, data = data, monitor = monitor,
                       sample = sample, burnin = burnin, adapt = adapt, thin = thin,
                       sampler_plan = sampler_plan)
      block <- .join_chains(pieces, adapt)
    } else {
      block <- .engine_sample(program, data, monitor, initial, sample, burnin, adapt, thin, silent,
                              sampler_plan = sampler_plan)
      if (length(block$reports)) block$reports <- list(block$reports) else block$reports <- NULL
    }
    if (length(block$reports)) .record_corrections(block$reports)
    if (!is.null(module_control)) block$module_state <- list(module_control$end(module_control$config))
    return(block)
  }
  workers <- if (nzchar(worker_output)) parallel::makePSOCKcluster(count, outfile = worker_output) else
    parallel::makePSOCKcluster(count)
  on.exit(parallel::stopCluster(workers), add = TRUE)
  abort_file <- tempfile("bt_abort_")
  on.exit(unlink(abort_file), add = TRUE)
  worker_versions <- parallel::clusterCall(workers, .engine_worker_init, .libPaths())
  expected_bt <- as.character(getNamespaceVersion("BayesTools"))
  expected_rjags <- as.character(getNamespaceVersion("rjags"))
  expected_jags <- as.character(rjags::jags.version())
  for (wv in worker_versions) {
    if (!identical(wv$BayesTools, expected_bt) ||
        !identical(wv$rjags, expected_rjags) ||
        !identical(wv$jags, expected_jags)) {
      .engine_error(sprintf(
        "PSOCK worker loaded mismatched backend versions (BayesTools %s vs %s, rjags %s vs %s, JAGS %s vs %s).",
        wv$BayesTools, expected_bt, wv$rjags, expected_rjags, wv$jags, expected_jags
      ), "backend")
    }
  }
  if (length(modules)) parallel::clusterCall(workers, .load_jags_packages, modules)
  if (!is.null(module_control)) {
    parallel::clusterApply(workers, states, module_control$begin, module_control$config, count)
  }
  raw_blocks <- parallel::parLapply(workers, initial, .single_chain_safe, program = program,
    data = data, monitor = monitor, sample = sample, burnin = burnin, adapt = adapt, thin = thin,
    sampler_plan = sampler_plan, abort_file = abort_file)
  first_real <- NULL
  first_any <- NULL
  for (i in seq_along(raw_blocks)) {
    res <- raw_blocks[[i]]
    if (!isTRUE(res$ok)) {
      if (is.null(first_any)) first_any <- res
      if (is.null(first_real) && !("bt_engine_sibling_abort_error" %in% res$classes)) {
        first_real <- res
      }
    }
  }
  if (!is.null(first_any)) {
    err <- if (!is.null(first_real)) first_real else first_any
    cls <- if (is.character(err$classes) && length(err$classes)) err$classes else c("bt_engine_backend_error", "bt_engine_error", "error", "condition")
    stop(errorCondition(err$message, class = setdiff(cls, c("error", "condition")), call = NULL))
  }
  blocks <- lapply(raw_blocks, `[[`, "value")
  state <- if (!is.null(module_control)) parallel::clusterCall(workers, module_control$end, module_control$config)
  block <- .join_chains(blocks, adapt)
  block$module_state <- state
  if (length(block$reports)) .record_corrections(block$reports)
  block
}

.join_chains <- function(blocks, adapt) {
  adapted <- all(vapply(blocks, function(block) block$adapted, logical(1)))
  if (!adapted && adapt > 0) warning(warningCondition("JAGS adaptation was incomplete.",
    class = "bt_engine_adaptation_warning", call = NULL))
  if (!all(vapply(blocks, function(x) identical(x$samplers, blocks[[1L]]$samplers), logical(1)))) {
    .engine_error("JAGS chains received different sampler assignments.", "backend")
  }
  reports <- Filter(length, lapply(blocks, function(block) block$reports))
  list(samplers = blocks[[1L]]$samplers,
       chains = coda::mcmc.list(lapply(blocks, function(block) block$chains[[1L]])),
       end_state = lapply(blocks, function(block) block$end_state[[1L]]), adapted = adapted,
       reports = if (length(reports)) reports else NULL)
}

.single_chain <- function(state, program, data, monitor, sample, burnin, adapt, thin,
                          sampler_plan = NULL, abort_file = NULL) {
  .engine_sample(program, data, monitor, list(state), sample, burnin, adapt, thin, TRUE,
                 sampler_plan = sampler_plan, abort_file = abort_file)
}

.single_chain_safe <- function(state, program, data, monitor, sample, burnin, adapt, thin,
                               sampler_plan = NULL, abort_file = NULL) {
  if (!is.null(abort_file) && file.exists(abort_file)) {
    return(list(ok = FALSE,
                message = "Chain aborted after a sibling chain failed.",
                classes = c("bt_engine_sibling_abort_error", "bt_engine_error", "error", "condition")))
  }
  tryCatch(
    list(ok = TRUE, value = .single_chain(state, program, data, monitor, sample, burnin, adapt, thin,
                                          sampler_plan = sampler_plan, abort_file = abort_file)),
    error = function(e) {
      if (!is.null(abort_file) && !inherits(e, "bt_engine_sibling_abort_error")) {
        try(writeLines("abort", abort_file), silent = TRUE)
      }
      list(ok = FALSE, message = conditionMessage(e), classes = class(e))
    }
  )
}

.engine_plan_binding <- function(program, data) {
  digest::digest(list(program = as.character(program), data = data),
                 algo = "xxhash64", serializeVersion = 2L)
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
bt_run <- function(program, data, monitor, chains = 3L, sample = 5000L, burnin = 2000L,
                   adapt = 500L, thin = 1L, seed = NULL, inits = NULL, silent = TRUE, cores = 1L,
                   modules = character(), worker_output = "", module_control = NULL,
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
    if (!is.list(sampler_plan) || !identical(sampler_plan$version, 2L) || !is.list(sampler_plan$groups)) {
      .engine_error("Supply a valid Stage B2 sampler plan or NULL.")
    }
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
                          modules, worker_output, module_control, sampler_plan = sampler_plan)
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

bt_extend <- function(run, sample, adapt = 0L, cores = 1L, discard_previous = FALSE, silent = NULL,
                      worker_output = "", module_control = NULL) {
  record <- .engine_validate(run)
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
                          worker_output, module_control, record$module_state,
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
    .engine_error("JAGS sampler assignments changed during extension.", "backend")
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
# exactly once regardless of how chains were split across processes.
.record_corrections <- function(reports) {
  for (worker in reports) for (entry in worker) {
    if (entry[[2L]] %in% c("R2Orbit", "GaussianReduced")) next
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
