.scenario_helpers_dir <- local({

  frames <- sys.frames()
  ofiles <- vapply(frames, function(frame) {
    ofile <- frame[["ofile"]]
    if (is.null(ofile)) "" else ofile
  }, character(1))
  ofiles <- ofiles[nzchar(ofiles)]
  candidates <- c(
    dirname(ofiles),
    getwd(),
    file.path(getwd(), "tests", "scenarios"),
    file.path(getwd(), "scenarios")
  )
  candidates <- unique(normalizePath(
    candidates,
    winslash = "/",
    mustWork = FALSE
  ))
  available <- vapply(candidates, function(candidate) {
    file.exists(file.path(candidate, "helper-scenarios.R"))
  }, logical(1))
  if (!any(available)) {
    stop("Cannot locate tests/scenarios/helper-scenarios.R.", call. = FALSE)
  }

  candidates[which(available)[1L]]
})

# vdiffr closes its SVG device without reselecting the caller's device, so
# with several devices open R would continue on an arbitrary one.
.write_canonical_svg <- function(plot, file, title = "") {

  previous_device <- grDevices::dev.cur()
  on.exit({
    if (previous_device > 1L && previous_device %in% grDevices::dev.list()) {
      grDevices::dev.set(previous_device)
    }
  }, add = TRUE)

  vdiffr::write_svg(plot, file, title)
}

if (!exists(".scenario_state", inherits = TRUE)) {
  .scenario_state <- new.env(parent = emptyenv())
}


.scenario_is_true <- function(value) {

  if (length(value) != 1L || is.na(value)) {
    return(FALSE)
  }

  return(tolower(as.character(value)) %in% c("1", "true", "yes", "y"))
}


.scenario_is_interactive <- function() {

  return(interactive())
}


.scenario_validate_flag <- function(value, name) {

  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    stop("'", name, "' must be TRUE or FALSE.", call. = FALSE)
  }

  return(value)
}


.scenario_validate_name <- function(name, type = "artifact") {

  valid <- is.character(name) && length(name) == 1L && !is.na(name) &&
    grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", name) && !endsWith(name, ".")
  if (!valid) {
    stop(
      "Scenario ", type, " names must use letters, numbers, ",
      "underscores, hyphens, and internal periods.",
      call. = FALSE
    )
  }
  if (type %in% c("scenario", "text") &&
      grepl("\\.new$", name, ignore.case = TRUE)) {
    stop("Scenario ", type, " names ending in '.new' are reserved for candidates.",
         call. = FALSE)
  }

  return(name)
}


.scenario_config <- function() {

  if (!exists("config", envir = .scenario_state, inherits = FALSE)) {
    stop("Call scenario_start() before using scenario helpers.", call. = FALSE)
  }

  return(get("config", envir = .scenario_state, inherits = FALSE))
}


# Start one scenario. Direct interactive execution shows output; all execution
# modes compare without replacement unless their explicit controls request an
# update.
scenario_start <- function(name, regenerate = NULL, refit = NULL, update = NULL,
                           update_timings = NULL, show_output = NULL,
                           root = .scenario_helpers_dir,
                           create_missing = NULL, width = 150L) {

  name <- .scenario_validate_name(name, "scenario")
  direct_interactive <- .scenario_is_interactive() &&
    !.scenario_is_true(Sys.getenv("BAYESTOOLS_SCENARIO_RUNNER"))
  env_regenerate <- .scenario_is_true(
    Sys.getenv("BAYESTOOLS_SCENARIO_REGENERATE")
  )

  if (is.null(regenerate)) {
    regenerate <- FALSE
  }
  regenerate <- .scenario_validate_flag(regenerate, "regenerate")
  regenerate <- regenerate || env_regenerate

  env_refit <- .scenario_is_true(Sys.getenv("BAYESTOOLS_SCENARIO_REFIT"))
  if (is.null(refit)) {
    refit <- FALSE
  }
  refit <- .scenario_validate_flag(refit, "refit")
  refit <- refit || env_refit || regenerate

  env_update <- .scenario_is_true(Sys.getenv("BAYESTOOLS_SCENARIO_UPDATE"))
  if (is.null(update)) {
    update <- FALSE
  }
  update <- .scenario_validate_flag(update, "update")
  update <- update || env_update || regenerate

  env_update_timings <- .scenario_is_true(
    Sys.getenv("BAYESTOOLS_SCENARIO_UPDATE_TIMINGS")
  )
  if (is.null(update_timings)) {
    update_timings <- FALSE
  }
  update_timings <- .scenario_validate_flag(update_timings, "update_timings")
  update_timings <- update_timings || env_update_timings

  if (is.null(show_output)) {
    show_output <- direct_interactive
  }
  show_output <- .scenario_validate_flag(show_output, "show_output")

  if (is.null(create_missing)) {
    create_missing <- direct_interactive || update
  }
  create_missing <- .scenario_validate_flag(create_missing, "create_missing")

  if (!is.numeric(width) || length(width) != 1L || is.na(width) ||
      width < 20 || width != as.integer(width)) {
    stop("'width' must be one integer of at least 20.", call. = FALSE)
  }

  root <- normalizePath(root, winslash = "/", mustWork = FALSE)
  config <- list(
    name           = name,
    root           = root,
    cache_dir      = file.path(root, "cache", name),
    results_dir    = file.path(root, "results", name),
    snapshots_dir  = file.path(root, "_snaps", name),
    timings_dir    = file.path(root, "timings"),
    regenerate     = regenerate,
    refit          = refit,
    update         = update,
    update_timings = update_timings,
    show_output    = show_output,
    create_missing = create_missing,
    direct         = direct_interactive,
    width          = as.integer(width)
  )
  assign("config", config, envir = .scenario_state)
  assign(
    "timing_baseline",
    .scenario_read_timings(.scenario_timing_paths()[["expected"]]),
    envir = .scenario_state
  )
  assign("timing_maintained",
         get("timing_baseline", envir = .scenario_state, inherits = FALSE),
         envir = .scenario_state)
  assign("timings", .scenario_empty_timings(), envir = .scenario_state)
  assign("cached_fit_names", character(), envir = .scenario_state)
  assign("timing_warned", character(), envir = .scenario_state)
  assign("plot_names", character(), envir = .scenario_state)

  if (refit && update) {
    message("Refitting models and updating locked outputs for scenario '",
            name, "'.")
  } else if (refit) {
    message("Refitting models for scenario '", name, "'.")
  } else if (update) {
    message("Updating locked outputs for scenario '", name, "'.")
  }

  return(invisible(config))
}


# Include the Stan source in the fitted-model cache key. Read lines so that
# identical programs get the same key in Windows and Unix checkouts.
scenario_stan_version <- function(file) {

  source <- readLines(file.path(.scenario_config()$root, "stan", file), warn = FALSE)
  strtoi(substr(digest::digest(source, algo = "sha256"), 1L, 7L), base = 16L) + 1L
}


# Several fits can use the same Stan program with different design matrices.
scenario_stan_model <- local({

  compiled <- new.env(parent = emptyenv())
  function(file) {

    key <- paste(file, scenario_stan_version(file))
    if (is.null(compiled[[key]])) {
      path <- file.path(.scenario_config()$root, "stan", file)
      compiled[[key]] <- rstan::stan_model(file = path, auto_write = FALSE)
    }
    compiled[[key]]
  }
})


.scenario_fit_paths <- function(name) {

  config <- .scenario_config()
  name   <- .scenario_validate_name(name, "fit")

  return(list(
    fit    = file.path(config[["cache_dir"]], paste0(name, ".rds")),
    call   = file.path(config[["cache_dir"]], paste0(name, ".call.txt")),
    timing = file.path(config[["cache_dir"]], paste0(name, ".timing.rds"))
  ))
}


# Canonical fitting call shared by scenario cache writes and benchmark reads.
.scenario_fit_call <- function(expr, cache_version = NULL) {

  fit_call <- deparse(expr, width.cutoff = 500L)
  if (!is.null(cache_version)) {
    if (!is.numeric(cache_version) || length(cache_version) != 1L ||
        is.na(cache_version) || cache_version < 1L ||
        cache_version != as.integer(cache_version)) {
      stop("'cache_version' must be NULL or one positive integer.",
           call. = FALSE)
    }
    fit_call <- c(
      paste0("cache_version: ", as.integer(cache_version)),
      fit_call
    )
  }

  return(fit_call)
}


# Load an existing cached fit only when its fitting call still matches; a fit
# that the current build refuses as stale stops with an error of class
# "BayesTools_scenario_stale_cache" (the check is skipped when refitting).
# Otherwise evaluate the expression and replace the fit and call cache.
scenario_fit <- function(name, code, cache_version = NULL) {

  config   <- .scenario_config()
  paths    <- .scenario_fit_paths(name)
  expr     <- substitute(code)
  fit_call <- .scenario_fit_call(expr, cache_version)

  cached_call <- if (file.exists(paths[["call"]])) {
    tryCatch(
      readLines(paths[["call"]], warn = FALSE, encoding = "UTF-8"),
      error = function(error) NULL
    )
  } else {
    NULL
  }
  call_matches <- identical(cached_call, fit_call)

  if (file.exists(paths[["fit"]]) && !config[["refit"]] && call_matches) {
    fit <- tryCatch(
      readRDS(paths[["fit"]]),
      error = function(error) {
        stop(
          "Cached scenario fit '", name,
          "' cannot be read. Regenerate the scenario cache.",
          call. = FALSE
        )
      }
    )
    .scenario_check_cached_fit(name, fit)
    .scenario_mark_cached_fit(name)
    return(fit)
  }
  if (file.exists(paths[["fit"]]) && !config[["refit"]]) {
    reason <- if (is.null(cached_call)) {
      "Missing cached call for"
    } else {
      "Fit call changed for"
    }
    message(
      reason, " scenario fit '", name, "'; refitting."
    )
  }

  .scenario_reset_memory_peak()
  started    <- .scenario_clock()
  evaluation <- .scenario_evaluate_fit(expr, envir = parent.frame())
  elapsed    <- max(0, .scenario_clock() - started)
  memory_gb  <- .scenario_memory_peak_gb()
  fit        <- evaluation[["fit"]]
  phases     <- evaluation[["phases"]]
  if (length(phases) > 0L) {
    phases <- c(model = max(0, elapsed - sum(phases)), phases)
  }
  provenance <- .scenario_timing_provenance()
  dir.create(config[["cache_dir"]], recursive = TRUE, showWarnings = FALSE)
  saveRDS(fit, paths[["fit"]])
  saveRDS(
    list(
      version    = 3L,
      fit_call   = fit_call,
      elapsed    = elapsed,
      memory_gb  = memory_gb,
      phases     = phases,
      provenance = provenance
    ),
    paths[["timing"]]
  )
  .scenario_write_lines(fit_call, paths[["call"]])
  .scenario_register_fit_timings(
    name, elapsed, memory_gb, phases, provenance
  )

  return(fit)
}


# Refuse a cached BayesTools fit that the current build treats as stale. The
# cache key is the fitting call, so a fit saved under an earlier fitted-object
# contract (e.g., an older parameter-map version) would otherwise load and fail
# in the middle of a block. The check validates the fit contract and the
# persisted parameter map; both stop with a "BayesTools_refit_required"
# condition, whose classes the error keeps. Objects that are not BayesTools
# fits, such as lme4 reference fits, are not checked.
.scenario_check_cached_fit <- function(name, fit) {

  if (!inherits(fit, "BayesTools_fit")) {
    return(invisible(fit))
  }

  components <- sub(
    "_version$", "",
    setdiff(BayesTools::JAGS_fit_contract_schema()[["field"]], "schema_version")
  )
  refusal <- tryCatch(
    {
      BayesTools::JAGS_validate_fit_contract(fit, requires = components)
      BayesTools::parameter_map(fit)
      NULL
    },
    BayesTools_refit_required = function(condition) condition
  )
  if (is.null(refusal)) {
    return(invisible(fit))
  }

  scenario <- .scenario_config()[["name"]]
  stop(structure(
    class = c(
      "BayesTools_scenario_stale_cache",
      setdiff(class(refusal), c("error", "condition")),
      "error", "condition"
    ),
    list(
      message  = paste0(
        "Cached scenario fit '", name, "' of scenario '", scenario,
        "' is stale. Reason: ", conditionMessage(refusal),
        " Remedy: test_scenarios(filter = \"", scenario,
        "\", refit = TRUE) or tools/test-scenario.R ", scenario, " --refit."
      ),
      call     = NULL,
      scenario = scenario,
      fit      = name,
      reason   = conditionMessage(refusal)
    )
  ))
}


.scenario_write_lines <- function(lines, path) {

  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  connection <- file(path, open = "wb")
  on.exit(close(connection), add = TRUE)
  writeLines(lines, connection, useBytes = TRUE)

  return(invisible(path))
}


.scenario_evaluate_fit <- function(expr, envir) {

  # bridge sampling inside a fit block is timed as its marglik phase
  phase_functions <- c(marglik = "JAGS_bridgesampling")
  collector <- new.env(parent = emptyenv())
  collector[["elapsed"]] <- stats::setNames(numeric(), character())
  bindings <- vector("list", length(phase_functions))
  names(bindings) <- names(phase_functions)

  for (phase in names(phase_functions)) {
    function_name <- phase_functions[[phase]]
    if (!exists(function_name, envir = envir, mode = "function",
                inherits = TRUE)) {
      next
    }
    bindings[[phase]] <- list(
      name      = function_name,
      local     = exists(function_name, envir = envir, inherits = FALSE),
      value     = if (exists(function_name, envir = envir, inherits = FALSE)) {
        get(function_name, envir = envir, inherits = FALSE)
      } else {
        NULL
      },
      original  = get(function_name, envir = envir, mode = "function",
                      inherits = TRUE)
    )
  }
  on.exit({
    for (binding in rev(bindings)) {
      if (is.null(binding)) {
        next
      }
      if (binding[["local"]]) {
        assign(binding[["name"]], binding[["value"]], envir = envir)
      } else if (exists(binding[["name"]], envir = envir, inherits = FALSE)) {
        rm(list = binding[["name"]], envir = envir)
      }
    }
  }, add = TRUE)

  for (phase in names(bindings)) {
    binding <- bindings[[phase]]
    if (is.null(binding)) {
      next
    }
    wrapper <- local({
      this_phase <- phase
      original   <- binding[["original"]]
      function(...) {

        started <- .scenario_clock()
        on.exit({
          phase_elapsed <- max(0, .scenario_clock() - started)
          elapsed <- collector[["elapsed"]]
          if (!this_phase %in% names(elapsed)) {
            elapsed[[this_phase]] <- 0
          }
          elapsed[[this_phase]] <- elapsed[[this_phase]] + phase_elapsed
          collector[["elapsed"]] <- elapsed
        }, add = TRUE)
        original(...)
      }
    })
    assign(binding[["name"]], wrapper, envir = envir)
  }

  fit <- eval(expr, envir = envir)
  return(list(fit = fit, phases = collector[["elapsed"]]))
}


.scenario_register_fit_timings <- function(name, elapsed, memory_gb, phases,
                                            provenance) {

  assign(
    "cached_fit_names",
    setdiff(.scenario_cached_fit_names(), name),
    envir = .scenario_state
  )
  .scenario_register_timing(
    "fit", name, elapsed, provenance, memory_gb = memory_gb
  )
  phase_types <- c(
    model   = "fit_model",
    loo     = "fit_loo",
    marglik = "fit_marglik"
  )
  for (phase in names(phases)) {
    .scenario_register_timing(
      phase_types[[phase]], name, phases[[phase]], provenance
    )
  }

  return(invisible(elapsed))
}


.scenario_candidate_path <- function(path) {

  return(sub("(\\.[^.]+)$", ".new\\1", path))
}


.scenario_clock <- function() {

  return(unname(proc.time()[["elapsed"]]))
}


.scenario_reset_memory_peak <- function() {

  invisible(gc(reset = TRUE))
}


.scenario_memory_peak_gb <- function() {

  memory <- gc()
  max_used_mb <- memory[, ncol(memory)]
  return(sum(max_used_mb) / 1024)
}


.scenario_timing_provenance <- function() {

  system <- Sys.info()[["sysname"]]
  if (is.null(system) || is.na(system)) {
    system <- "unknown"
  }

  return(list(
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    platform  = paste(system, R.version$platform, sep = "/")
  ))
}


.scenario_empty_timings <- function() {

  return(data.frame(
    type      = character(),
    name      = character(),
    elapsed   = numeric(),
    memory_gb = numeric(),
    r_version = character(),
    platform  = character(),
    stringsAsFactors = FALSE
  ))
}


.scenario_timing_key <- function(timings) {

  return(paste(timings[["type"]], timings[["name"]], sep = "/"))
}


.scenario_timing_types <- function() {

  return(c(
    "fit", "fit_model", "fit_loo", "fit_marglik", "time", "text", "plot"
  ))
}


.scenario_order_timings <- function(timings) {

  type_order <- match(timings[["type"]], .scenario_timing_types())
  timings <- timings[order(type_order, timings[["name"]]), , drop = FALSE]
  rownames(timings) <- NULL
  return(timings)
}


.scenario_timing_paths <- function() {

  config   <- .scenario_config()
  expected <- file.path(config[["timings_dir"]], paste0(config[["name"]], ".tsv"))

  # The ignored `.new.tsv` companion always records the complete last run.
  return(list(
    expected = expected,
    last_run = .scenario_candidate_path(expected)
  ))
}


.scenario_read_timings <- function(path) {

  if (!file.exists(path)) {
    return(.scenario_empty_timings())
  }
  timings <- tryCatch(
    utils::read.delim(
      path,
      header           = TRUE,
      stringsAsFactors = FALSE,
      check.names      = FALSE
    ),
    error = function(error) {
      stop("Cannot read scenario timing baseline: ", path, ".", call. = FALSE)
    }
  )
  required <- names(.scenario_empty_timings())
  previous <- setdiff(required, "memory_gb")
  if (identical(names(timings), previous)) {
    timings[["memory_gb"]] <- NA_real_
    timings <- timings[required]
  }
  if (!identical(names(timings), required)) {
    stop("Scenario timing baseline has invalid columns: ", path, ".",
         call. = FALSE)
  }

  timings[["type"]]      <- as.character(timings[["type"]])
  timings[["name"]]      <- as.character(timings[["name"]])
  timings[["elapsed"]]   <- as.numeric(timings[["elapsed"]])
  timings[["memory_gb"]] <- as.numeric(timings[["memory_gb"]])
  timings[["r_version"]] <- as.character(timings[["r_version"]])
  timings[["platform"]]  <- as.character(timings[["platform"]])
  valid <- !is.na(timings[["type"]]) & !is.na(timings[["name"]]) &
    timings[["type"]] %in% .scenario_timing_types() &
    grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", timings[["name"]]) &
    !endsWith(timings[["name"]], ".") &
    is.finite(timings[["elapsed"]]) & timings[["elapsed"]] >= 0 &
    (is.na(timings[["memory_gb"]]) |
      (is.finite(timings[["memory_gb"]]) & timings[["memory_gb"]] >= 0)) &
    !is.na(timings[["r_version"]]) & nzchar(timings[["r_version"]]) &
    !is.na(timings[["platform"]]) & nzchar(timings[["platform"]])
  if (any(!valid) || anyDuplicated(.scenario_timing_key(timings))) {
    stop("Scenario timing baseline has invalid rows: ", path, ".",
         call. = FALSE)
  }

  rownames(timings) <- NULL
  return(.scenario_order_timings(timings))
}


.scenario_timing_function_aliases <- function() {

  return(list(
    "JAGS_fit"                  = "JAGS_fit",
    "JAGS_bridgesampling"       = c("JAGS_bridgesampling", "bridgesampling", "marglik"),
    "JAGS_estimates_table"      = c("JAGS_estimates_table", "estimates"),
    "JAGS_inference_table"      = c("JAGS_inference_table", "inference"),
    "JAGS_summary_table"        = c("JAGS_summary_table", "summary_table"),
    "JAGS_check_convergence"    = c("JAGS_check_convergence", "convergence"),
    "parameter_mixed_posterior" = "parameter_mixed_posterior",
    "marginal_posterior"        = "marginal_posterior",
    "hypothesis_BF"             = c("hypothesis_BF", "hypothesis"),
    "plot_posterior"            = c("plot_posterior", "posterior"),
    "plot_prior"                = c("plot_prior", "prior"),
    "summary"                   = "summary"
  ))
}


.scenario_normalize_timing_name <- function(name) {

  name <- tolower(gsub("[._-]+", ".", name))
  return(paste0(".", name, "."))
}


.scenario_timing_name_matches <- function(name, aliases) {

  name    <- .scenario_normalize_timing_name(name)
  aliases <- .scenario_normalize_timing_name(aliases)
  return(vapply(name, function(value) {
    any(vapply(aliases, function(alias) {
      grepl(alias, value, fixed = TRUE)
    }, logical(1)))
  }, logical(1)))
}


.scenario_timing_functions <- function(timings) {

  functions <- rep(NA_character_, nrow(timings))
  functions[timings[["type"]] == "fit_marglik"] <- "JAGS_bridgesampling"

  aliases      <- .scenario_timing_function_aliases()
  constructors <- "JAGS_fit"
  for (name in constructors) {
    selected <- timings[["type"]] == "fit_model" & is.na(functions)
    functions[selected] <- name
  }

  post_fit <- setdiff(names(aliases), constructors)
  for (name in post_fit) {
    selected <- timings[["type"]] %in% c("time", "text", "plot") &
      is.na(functions) &
      .scenario_timing_name_matches(timings[["name"]], aliases[[name]])
    functions[selected] <- name
  }

  return(functions)
}


.scenario_resolve_timing_functions <- function(functions) {

  if (!is.character(functions) || length(functions) == 0L ||
      anyNA(functions) || any(!nzchar(functions))) {
    stop("'functions' must be one or more function names.", call. = FALSE)
  }
  aliases  <- .scenario_timing_function_aliases()
  resolved <- vapply(functions, function(value) {
    matched <- vapply(aliases, function(alias) {
      normalized_value <- .scenario_normalize_timing_name(value)
      normalized_alias <- .scenario_normalize_timing_name(alias)
      normalized_value %in% normalized_alias
    }, logical(1))
    if (!any(matched)) {
      stop("Unknown scenario timing function: ", value, ".", call. = FALSE)
    }
    names(aliases)[which(matched)[1L]]
  }, character(1))
  return(unique(unname(resolved)))
}


.scenario_stored_timings <- function(root) {

  root        <- normalizePath(root, winslash = "/", mustWork = TRUE)
  timings_dir <- file.path(root, "timings")
  paths <- list.files(
    timings_dir,
    pattern    = "[.]tsv$",
    full.names = TRUE
  )
  paths <- paths[!endsWith(paths, ".new.tsv")]
  if (length(paths) == 0L) {
    stop("No stored scenario timing baselines are available.", call. = FALSE)
  }

  timings <- lapply(paths, function(path) {
    timing <- .scenario_read_timings(path)
    timing[["scenario"]] <- sub("[.]tsv$", "", basename(path))
    timing[c("scenario", setdiff(names(timing), "scenario"))]
  })
  return(do.call(rbind, timings))
}


.scenario_timing_unit <- function(unit) {

  if (!is.character(unit) || length(unit) != 1L || is.na(unit) ||
      !unit %in% c("s", "m", "h")) {
    stop("'unit' must be 's', 'm', or 'h'.", call. = FALSE)
  }
  return(switch(
    unit,
    s = list(divisor = 1,    label = "seconds"),
    m = list(divisor = 60,   label = "minutes"),
    h = list(divisor = 3600, label = "hours")
  ))
}


# Plot committed scenario timing baselines by individually named function call.
plot_scenario_times <- function(scenario = NULL, functions = NULL,
                                unit = "s",
                                root = .scenario_helpers_dir) {

  if (!is.null(scenario) &&
      (!is.character(scenario) || length(scenario) != 1L ||
       is.na(scenario) || !nzchar(scenario))) {
    stop("'scenario' must be NULL or one scenario name.", call. = FALSE)
  }

  timings <- .scenario_stored_timings(root)
  if (!is.null(scenario)) {
    if (!scenario %in% timings[["scenario"]]) {
      stop(
        "Scenario timing baseline is unavailable for '", scenario, "'.",
        call. = FALSE
      )
    }
    timings <- timings[timings[["scenario"]] == scenario, , drop = FALSE]
  }
  timings[["function"]] <- .scenario_timing_functions(timings)
  timings <- timings[!is.na(timings[["function"]]), , drop = FALSE]

  if (!is.null(functions)) {
    functions <- .scenario_resolve_timing_functions(functions)
    timings <- timings[
      timings[["function"]] %in% functions,
      ,
      drop = FALSE
    ]
  }
  if (nrow(timings) == 0L) {
    stop("No individual function timings matched the selection.", call. = FALSE)
  }

  unit <- .scenario_timing_unit(unit)
  groups <- timings[["function"]]
  plot_elapsed <- timings[["elapsed"]] / unit[["divisor"]]
  medians <- tapply(plot_elapsed, groups, stats::median)
  order   <- names(sort(medians))
  elapsed <- split(
    plot_elapsed,
    factor(groups, levels = order)
  )
  title <- if (is.null(scenario)) {
    "Scenario times across scenarios"
  } else {
    paste("Scenario times:", scenario)
  }
  old_par <- graphics::par(mar = c(4, 12, 4, 1))
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::boxplot(
    elapsed,
    horizontal = TRUE,
    las        = 1,
    xlab       = paste0("Elapsed time (", unit[["label"]], ")"),
    main       = title
  )

  rownames(timings) <- NULL
  return(invisible(timings))
}


.scenario_write_timings <- function(timings, path) {

  timings <- .scenario_order_timings(timings)
  lines <- c(
    paste(names(timings), collapse = "\t"),
    if (nrow(timings) > 0L) {
      apply(timings, 1L, function(row) {
        row[["elapsed"]] <- sprintf("%.9f", as.numeric(row[["elapsed"]]))
        row[["memory_gb"]] <- if (is.na(row[["memory_gb"]])) {
          "NA"
        } else {
          sprintf("%.6f", as.numeric(row[["memory_gb"]]))
        }
        paste(row, collapse = "\t")
      })
    }
  )
  .scenario_write_lines(lines, path)
  return(invisible(path))
}


.scenario_current_timings <- function() {

  if (!exists("timings", envir = .scenario_state, inherits = FALSE)) {
    return(.scenario_empty_timings())
  }

  return(get("timings", envir = .scenario_state, inherits = FALSE))
}


.scenario_cached_fit_names <- function() {

  if (!exists("cached_fit_names", envir = .scenario_state, inherits = FALSE)) {
    return(character())
  }

  return(get("cached_fit_names", envir = .scenario_state, inherits = FALSE))
}


.scenario_mark_cached_fit <- function(name) {

  name <- .scenario_validate_name(name, "fit")
  assign(
    "cached_fit_names",
    unique(c(.scenario_cached_fit_names(), name)),
    envir = .scenario_state
  )

  return(invisible(name))
}


.scenario_expected_timing_keys <- function(baseline) {

  cached <- baseline[["name"]] %in% .scenario_cached_fit_names() &
    baseline[["type"]] %in% c(
      "fit", "fit_model", "fit_loo", "fit_marglik"
    )

  return(.scenario_timing_key(baseline[!cached, , drop = FALSE]))
}


.scenario_timing_issues <- function(final = TRUE) {

  current     <- .scenario_current_timings()
  baseline    <- get("timing_baseline", envir = .scenario_state, inherits = FALSE)
  issues <- data.frame(
    id               = character(),
    text             = character(),
    large_change     = logical(),
    stringsAsFactors = FALSE
  )
  add_issue <- function(id, text, large_change = FALSE) {

    issues <<- rbind(
      issues,
      data.frame(
        id               = id,
        text             = text,
        large_change     = large_change,
        stringsAsFactors = FALSE
      )
    )
  }

  baseline_key <- .scenario_timing_key(baseline)
  expected_key <- .scenario_expected_timing_keys(baseline)
  current_key  <- .scenario_timing_key(current)
  matched      <- match(current_key, baseline_key)
  assessable   <- current[["elapsed"]] >= 0.75
  comparable   <- !is.na(matched) & assessable
  # A call regresses when it is more than 25% and at least half a second
  # slower than its baseline; smaller differences are load noise.
  regressed <- comparable &
    current[["elapsed"]] > 1.25 * baseline[["elapsed"]][matched] &
    current[["elapsed"]] - baseline[["elapsed"]][matched] >= 0.5
  for (i in which(regressed)) {
    old <- baseline[["elapsed"]][matched[[i]]]
    new <- current[["elapsed"]][[i]]
    absolute_change <- new - old
    percentage_change <- if (old == 0) Inf else 100 * (new / old - 1)
    add_issue(
      paste0("call:", current_key[[i]]),
      paste0(
        "+", sprintf("%.1f", absolute_change), " s (+",
        sprintf("%.0f", percentage_change), "%; ",
        sprintf("%.1f", old), " s -> ", sprintf("%.1f", new), " s) ",
        current_key[[i]]
      ),
      large_change = absolute_change > 2
    )
  }

  current_memory  <- current[["memory_gb"]]
  baseline_memory <- baseline[["memory_gb"]][matched]
  memory_comparable <- !is.na(matched) & is.finite(current_memory) &
    is.finite(baseline_memory)
  memory_regressed <- memory_comparable & current_memory > 2 &
    current_memory > 1.20 * baseline_memory
  memory_excessive <- is.finite(current_memory) & current_memory > 8
  for (i in which(memory_regressed | memory_excessive)) {
    new <- current_memory[[i]]
    text <- if (memory_regressed[[i]]) {
      old <- baseline_memory[[i]]
      percentage_change <- if (old == 0) Inf else 100 * (new / old - 1)
      paste0(
        "+", sprintf("%.1f", new - old), " GB (+",
        sprintf("%.0f", percentage_change), "%; ",
        sprintf("%.1f", old), " GB -> ", sprintf("%.1f", new),
        " GB) peak R memory ", current_key[[i]]
      )
    } else {
      paste0(
        sprintf("%.1f", new), " GB peak R memory (>8.0 GB) ",
        current_key[[i]]
      )
    }
    if (memory_regressed[[i]] && memory_excessive[[i]]) {
      text <- paste0(text, "; exceeds 8.0 GB")
    }
    add_issue(paste0("memory:", current_key[[i]]), text)
  }

  observed_key <- current_key
  if (final && nrow(baseline) > 0L) {
    missing <- setdiff(expected_key, observed_key)
    if (length(missing) > 0L) {
      add_issue(
        "structure",
        paste0("timing entries are missing: ", paste(missing, collapse = ", "))
      )
    }
  }

  same_entries <- length(expected_key) > 0L &&
    setequal(current_key, expected_key)
  if (final && same_entries) {
    split_fit_names <- current[["name"]][current[["type"]] == "fit_model"]
    average_rows <- assessable & !(current[["type"]] == "fit" &
      current[["name"]] %in% split_fit_names)
    average_current <- current[average_rows, , drop = FALSE]
    if (nrow(average_current) > 0L) {
      average_key <- .scenario_timing_key(average_current)
      baseline_elapsed <- baseline[["elapsed"]][match(
        average_key, baseline_key
      )]
      percentage_change <- ifelse(
        baseline_elapsed == 0,
        ifelse(average_current[["elapsed"]] == 0, 0, Inf),
        100 * (average_current[["elapsed"]] / baseline_elapsed - 1)
      )
      average_change <- mean(percentage_change)
      if (average_change > 15) {
        add_issue(
          "average",
          paste0(
            "average timing regression: ", sprintf("%.0f", average_change),
            "% (unweighted mean across ", length(percentage_change),
            " calls; threshold 15%)"
          )
        )
      }
    }
  }

  if (nrow(issues) > 0L) {
    issues <- issues[!duplicated(issues[["id"]]), , drop = FALSE]
  }
  rownames(issues) <- NULL
  return(issues)
}


.scenario_red <- function(text) {

  if (!requireNamespace("cli", quietly = TRUE)) {
    return(text)
  }
  return(cli::col_red(text))
}


.scenario_warn_timing_issues <- function(issues) {

  if (nrow(issues) == 0L) {
    return(invisible(issues))
  }
  warned <- get("timing_warned", envir = .scenario_state, inherits = FALSE)
  issues <- issues[!issues[["id"]] %in% warned, , drop = FALSE]
  if (nrow(issues) == 0L) {
    return(invisible(issues))
  }
  assign(
    "timing_warned", c(warned, issues[["id"]]), envir = .scenario_state
  )
  text <- issues[["text"]]
  text[issues[["large_change"]]] <- .scenario_red(
    text[issues[["large_change"]]]
  )
  warning(
    "Scenario performance warnings for '", .scenario_config()[["name"]],
    "':\n- ", paste(text, collapse = "\n- "),
    call. = FALSE
  )

  return(invisible(issues))
}


.scenario_merge_timings <- function(baseline, current,
                                    accept_slower = FALSE) {

  if (nrow(current) == 0L) {
    return(baseline)
  }
  baseline_key <- .scenario_timing_key(baseline)
  for (i in seq_len(nrow(current))) {
    key     <- .scenario_timing_key(current[i, , drop = FALSE])
    matched <- match(key, baseline_key)
    if (is.na(matched)) {
      baseline <- rbind(baseline, current[i, , drop = FALSE])
      baseline_key <- c(baseline_key, key)
      next
    }

    replacement <- baseline[matched, , drop = FALSE]
    changed <- FALSE
    if (accept_slower ||
        current[["elapsed"]][[i]] < baseline[["elapsed"]][[matched]]) {
      replacement[["elapsed"]] <- current[["elapsed"]][[i]]
      changed <- TRUE
    }
    current_memory  <- current[["memory_gb"]][[i]]
    baseline_memory <- baseline[["memory_gb"]][[matched]]
    if (is.finite(current_memory) &&
        (accept_slower || is.na(baseline_memory) ||
          current_memory < baseline_memory)) {
      replacement[["memory_gb"]] <- current_memory
      changed <- TRUE
    }
    if (changed) {
      replacement[["r_version"]] <- current[["r_version"]][[i]]
      replacement[["platform"]]  <- current[["platform"]][[i]]
      baseline[matched, ] <- replacement
    }
  }

  return(.scenario_order_timings(baseline))
}


.scenario_register_timing <- function(type, name, elapsed,
                                      provenance = .scenario_timing_provenance(),
                                      memory_gb = NA_real_) {

  type <- match.arg(type, .scenario_timing_types())
  name <- .scenario_validate_name(name, type)
  if (!is.numeric(elapsed) || length(elapsed) != 1L ||
      !is.finite(elapsed) || elapsed < 0) {
    stop("Scenario elapsed time must be one finite non-negative number.",
         call. = FALSE)
  }
  if (!is.numeric(memory_gb) || length(memory_gb) != 1L ||
      (!is.na(memory_gb) && (!is.finite(memory_gb) || memory_gb < 0))) {
    stop("Scenario memory must be NA or one finite non-negative number in GB.",
         call. = FALSE)
  }
  valid_provenance <- is.list(provenance) &&
    is.character(provenance[["r_version"]]) &&
    length(provenance[["r_version"]]) == 1L &&
    !is.na(provenance[["r_version"]]) &&
    nzchar(provenance[["r_version"]]) &&
    is.character(provenance[["platform"]]) &&
    length(provenance[["platform"]]) == 1L &&
    !is.na(provenance[["platform"]]) &&
    nzchar(provenance[["platform"]])
  if (!valid_provenance) {
    provenance <- .scenario_timing_provenance()
  }

  current <- .scenario_current_timings()
  row <- data.frame(
    type      = type,
    name      = name,
    elapsed   = as.numeric(elapsed),
    memory_gb = as.numeric(memory_gb),
    r_version = provenance[["r_version"]],
    platform  = provenance[["platform"]],
    stringsAsFactors = FALSE
  )
  keep    <- .scenario_timing_key(current) != .scenario_timing_key(row)
  current <- .scenario_order_timings(rbind(current[keep, , drop = FALSE], row))
  assign("timings", current, envir = .scenario_state)

  config <- .scenario_config()
  if (config[["direct"]]) {
    baseline <- get(
      "timing_maintained", envir = .scenario_state, inherits = FALSE
    )
    expected_key <- .scenario_expected_timing_keys(get(
      "timing_baseline", envir = .scenario_state, inherits = FALSE
    ))
    complete <- length(expected_key) > 0L &&
      setequal(.scenario_timing_key(current), expected_key)
    .scenario_warn_timing_issues(.scenario_timing_issues(final = complete))
    paths <- .scenario_timing_paths()
    updated <- .scenario_merge_timings(
      baseline,
      current,
      accept_slower = config[["update_timings"]]
    )
    if (!identical(updated, baseline)) {
      .scenario_write_timings(updated, paths[["expected"]])
      assign("timing_maintained", updated, envir = .scenario_state)
    }
    .scenario_write_timings(current, paths[["last_run"]])
  }

  return(invisible(elapsed))
}


.scenario_finalize_timing <- function(scenario = NULL, allow_update = TRUE,
                                      completed = TRUE) {

  if (!exists("config", envir = .scenario_state, inherits = FALSE)) {
    return(invisible(NULL))
  }
  config <- .scenario_config()
  if (!is.null(scenario) && !identical(config[["name"]], scenario)) {
    return(invisible(NULL))
  }
  current <- .scenario_current_timings()

  paths <- .scenario_timing_paths()
  issues <- .scenario_timing_issues(final = TRUE)
  .scenario_warn_timing_issues(issues)

  baseline <- get(
    "timing_maintained", envir = .scenario_state, inherits = FALSE
  )
  if (allow_update && nrow(current) > 0L) {
    existed <- file.exists(paths[["expected"]])
    replace_all <- completed && config[["update_timings"]] &&
      length(.scenario_cached_fit_names()) == 0L
    updated <- if (replace_all) {
      current
    } else {
      .scenario_merge_timings(
        baseline,
        current,
        accept_slower = config[["update_timings"]]
      )
    }
    if (!identical(updated, baseline)) {
      .scenario_write_timings(updated, paths[["expected"]])
      assign("timing_maintained", updated, envir = .scenario_state)
      message(
        if (existed) "Updated" else "Added",
        " scenario timings: ", paths[["expected"]]
      )
    }
  } else if (config[["update_timings"]] && !allow_update) {
    warning(
      "Scenario timing baseline for '", config[["name"]],
      "' was not updated because the scenario failed or did not complete.",
      call. = FALSE
    )
  }

  .scenario_write_timings(current, paths[["last_run"]])

  return(invisible(current))
}


.scenario_plot_filename <- function(name) {

  name <- gsub("[^a-z0-9]", "-", tolower(name))
  name <- gsub("--+", "-", name)
  name <- gsub("^-|-$", "", name)

  return(paste0(name, ".svg"))
}


.scenario_claim_plot_filename <- function(name) {

  filename <- .scenario_plot_filename(name)
  owners <- get("plot_names", envir = .scenario_state, inherits = FALSE)
  if (filename %in% names(owners) && !identical(owners[[filename]], name)) {
    stop("Scenario plot filename '", filename, "' is already owned by '",
         owners[[filename]], "'; '", name, "' maps to the same filename.",
         call. = FALSE)
  }
  owners[[filename]] <- name
  assign("plot_names", owners, envir = .scenario_state)

  return(invisible(filename))
}


.scenario_copy_file <- function(from, to, type) {

  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  copied <- file.copy(from, to, overwrite = TRUE)
  if (!copied) {
    stop("Failed to write scenario ", type, ": ", to, call. = FALSE)
  }

  return(invisible(to))
}


.scenario_text_candidates <- function(root, scenarios) {

  changes <- lapply(scenarios, function(scenario) {
    candidates <- list.files(
      file.path(root, "results", scenario),
      pattern    = "[.]new[.]txt$",
      full.names = TRUE
    )
    # a candidate without a baseline is offered too; accepting it creates it
    expected   <- sub("[.]new[.]txt$", ".txt", candidates)

    data.frame(
      type     = rep("table", length(candidates)),
      scenario = rep(scenario, length(candidates)),
      name = if (length(candidates) == 0L) character() else paste0(
        scenario, "/", sub("[.]new[.]txt$", "", basename(candidates))
      ),
      expected  = expected,
      candidate = candidates,
      stringsAsFactors = FALSE
    )
  })
  changes <- do.call(rbind, changes)
  if (is.null(changes)) {
    changes <- data.frame(
      type      = character(),
      scenario  = character(),
      name      = character(),
      expected  = character(),
      candidate = character(),
      stringsAsFactors = FALSE
    )
  }
  rownames(changes) <- NULL

  return(changes[order(changes[["scenario"]], changes[["name"]]), , drop = FALSE])
}


.scenario_plot_candidates <- function(root, scenarios) {

  changes <- lapply(scenarios, function(scenario) {
    candidates <- list.files(
      file.path(root, "_snaps", scenario),
      pattern    = "[.]new[.]svg$",
      full.names = TRUE
    )
    # a candidate without a baseline is offered too; accepting it creates it
    expected   <- sub("[.]new[.]svg$", ".svg", candidates)

    data.frame(
      type      = rep("figure", length(candidates)),
      scenario  = rep(scenario, length(candidates)),
      name      = if (length(candidates) == 0L) character() else paste0(
        scenario, "/", sub("[.]new[.]svg$", "", basename(candidates))
      ),
      expected  = expected,
      candidate = candidates,
      stringsAsFactors = FALSE
    )
  })
  changes <- do.call(rbind, changes)
  if (is.null(changes)) {
    changes <- data.frame(
      type      = character(),
      scenario  = character(),
      name      = character(),
      expected  = character(),
      candidate = character(),
      stringsAsFactors = FALSE
    )
  }
  rownames(changes) <- NULL

  return(changes[order(changes[["scenario"]], changes[["name"]]), , drop = FALSE])
}


.scenario_snapshot_candidates <- function(root, scenarios,
                                          types = c("table", "figure")) {

  types <- match.arg(types, c("table", "figure"), several.ok = TRUE)
  changes <- list()
  if ("table" %in% types) {
    changes[["table"]] <- .scenario_text_candidates(root, scenarios)
  }
  if ("figure" %in% types) {
    changes[["figure"]] <- .scenario_plot_candidates(root, scenarios)
  }
  changes <- do.call(rbind, changes)
  rownames(changes) <- NULL

  return(changes[order(
    changes[["scenario"]], match(changes[["type"]], c("table", "figure")),
    changes[["name"]]
  ), , drop = FALSE])
}


.scenario_snapshot_review <- function(path, files = NULL) {

  required <- c("shiny", "diffviewer")
  available <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
  if (!all(available)) {
    message(
      "Interactive snapshot review is unavailable; install: ",
      paste(required[!available], collapse = ", "), "."
    )
    return(FALSE)
  }

  testthat::snapshot_review(files = files, path = path)
  return(TRUE)
}


.scenario_files_identical <- function(x, y) {

  return(identical(
    unname(tools::md5sum(x)),
    unname(tools::md5sum(y))
  ))
}


.scenario_review_snapshots <- function(root, scenarios,
                                       types = c("table", "figure"),
                                       subject = "Scenario") {

  changes <- .scenario_snapshot_candidates(root, scenarios, types)
  if (nrow(changes) == 0L) {
    message("No cached ", tolower(subject), " snapshots to review.")
    return(invisible(changes))
  }

  new_baseline <- !file.exists(changes[["expected"]])
  message(
    subject, " snapshot mismatches:\n- ",
    paste0(
      "[", changes[["type"]], "] ", changes[["name"]],
      ifelse(new_baseline, " (no baseline yet)", ""),
      collapse = "\n- "
    )
  )
  if (!.scenario_is_interactive()) {
    message("Cached candidates were kept for later interactive review.")
    return(invisible(changes))
  }

  review_root <- tempfile("bayestools-scenario-review-")
  on.exit(unlink(review_root, recursive = TRUE), add = TRUE)
  staged_expected  <- character(nrow(changes))
  staged_candidate <- character(nrow(changes))
  staged_md5       <- character(nrow(changes))
  for (i in seq_len(nrow(changes))) {
    directory <- file.path(
      review_root, "_snaps", changes[["scenario"]][[i]]
    )
    staged_expected[[i]] <- file.path(
      directory,
      basename(changes[["expected"]][[i]])
    )
    staged_candidate[[i]] <- .scenario_candidate_path(staged_expected[[i]])
    if (new_baseline[[i]]) {
      # A stand-in lets the review show the whole candidate as new. It never
      # equals the candidate, so an unchanged stand-in means that the candidate
      # was rejected and a stand-in equal to the candidate that it was accepted:
      # an empty file, or one line for an empty candidate, for a table, and an
      # empty but valid SVG for a figure, which the reviewer renders.
      stand_in <- if (identical(changes[["type"]][[i]], "figure")) {
        '<svg xmlns="http://www.w3.org/2000/svg" width="1" height="1"/>'
      } else if (file.size(changes[["candidate"]][[i]]) == 0) {
        "No baseline yet."
      } else {
        character()
      }
      .scenario_write_lines(stand_in, staged_expected[[i]])
    } else {
      .scenario_copy_file(
        changes[["expected"]][[i]], staged_expected[[i]], "review snapshot"
      )
    }
    staged_md5[[i]] <- unname(tools::md5sum(staged_expected[[i]]))
    .scenario_copy_file(
      changes[["candidate"]][[i]], staged_candidate[[i]], "review candidate"
    )
  }

  reviewed <- .scenario_snapshot_review(review_root)
  if (!reviewed) {
    return(invisible(changes))
  }

  changes[["status"]] <- "skipped"
  for (i in seq_len(nrow(changes))) {
    if (file.exists(staged_candidate[[i]])) {
      next
    }

    if (.scenario_files_identical(
      staged_expected[[i]], changes[["candidate"]][[i]]
    )) {
      .scenario_copy_file(
        changes[["candidate"]][[i]],
        changes[["expected"]][[i]],
        paste("accepted", changes[["type"]][[i]], "snapshot")
      )
      changes[["status"]][[i]] <- "accepted"
      unlink(changes[["candidate"]][[i]])
    } else if (identical(unname(tools::md5sum(staged_expected[[i]])), staged_md5[[i]])) {
      changes[["status"]][[i]] <- "rejected"
      unlink(changes[["candidate"]][[i]])
    } else {
      stop(
        "Reviewed ", tolower(subject), " snapshot has an unexpected value: ",
        changes[["name"]][[i]], ".",
        call. = FALSE
      )
    }
  }

  message(
    subject, " snapshot review complete: ",
    paste0(
      changes[["name"]], " [", changes[["type"]], ":",
      changes[["status"]], "]", collapse = ", "
    ), "."
  )
  return(invisible(changes))
}


review_scenario_snapshots <- function(filter = NULL, root = NULL) {

  has_last_run <- exists(
    "last_scenario_run", envir = .scenario_state, inherits = FALSE
  )
  if (is.null(root) && has_last_run) {
    last_run  <- get(
      "last_scenario_run", envir = .scenario_state, inherits = FALSE
    )
    root      <- last_run[["root"]]
    scenarios <- last_run[["scenarios"]]
  } else {
    if (is.null(root)) {
      root <- .scenario_helpers_dir
    }
    root      <- normalizePath(root, winslash = "/", mustWork = TRUE)
    scenarios <- names(.scenario_list_files(root))
  }
  files <- stats::setNames(rep("", length(scenarios)), scenarios)
  files <- .scenario_filter_files(files, filter)

  return(.scenario_review_snapshots(root, names(files)))
}


# Evaluate an ordinary scenario computation and record its performance.
scenario_time <- function(name, code) {

  .scenario_config()
  name    <- .scenario_validate_name(name, "time")
  expr    <- substitute(code)
  .scenario_reset_memory_peak()
  started <- .scenario_clock()
  result  <- withVisible(eval(expr, envir = parent.frame()))
  elapsed <- max(0, .scenario_clock() - started)
  memory_gb <- .scenario_memory_peak_gb()
  .scenario_register_timing("time", name, elapsed, memory_gb = memory_gb)

  if (result[["visible"]]) {
    return(result[["value"]])
  }
  return(invisible(result[["value"]]))
}


# Capture a result as R would print it at the top level and lock the output to a
# tracked text file.
scenario_text <- function(name, code) {

  config <- .scenario_config()
  name   <- .scenario_validate_name(name, "text")
  set.seed(1)
  path   <- file.path(config[["results_dir"]], paste0(name, ".txt"))
  candidate <- .scenario_candidate_path(path)
  expr   <- substitute(code)
  result <- NULL

  old_options <- options(width = config[["width"]], useFancyQuotes = FALSE)
  on.exit(options(old_options), add = TRUE)
  .scenario_reset_memory_peak()
  started <- .scenario_clock()
  output <- capture.output(
    {
      result <- suppressMessages(withVisible(
        eval(expr, envir = parent.frame())
      ))
      if (result[["visible"]]) {
        print(result[["value"]])
      }
    },
    type = "output"
  )
  elapsed <- max(0, .scenario_clock() - started)
  memory_gb <- .scenario_memory_peak_gb()
  .scenario_register_timing("text", name, elapsed, memory_gb = memory_gb)
  value <- result[["value"]]
  if (isTRUE(config[["show_output"]]) && length(output) > 0L) {
    writeLines(output)
  }

  if (!file.exists(path) && !config[["create_missing"]] &&
      !config[["update"]]) {
    testthat::fail(paste0(
      "Missing locked scenario text 'results/", config[["name"]], "/",
      basename(path), "'. Create and review it locally."
    ))
    return(invisible(value))
  }

  if (config[["update"]] || !file.exists(path)) {
    .scenario_write_lines(output, path)
    unlink(candidate)
    message(
      if (config[["update"]]) "Updated" else "Added",
      " scenario text: ", path
    )
  } else {
    expected <- readLines(path, warn = FALSE, encoding = "UTF-8")
    if (identical(output, expected)) {
      unlink(candidate)
      testthat::succeed()
    } else {
      .scenario_write_lines(output, candidate)
      if (config[["direct"]] && is.null(.scenario_snapshot_context())) {
        message("Changed scenario table saved for review: ", candidate)
        return(invisible(value))
      }
      testthat::expect_equal(
        output,
        expected,
        info = paste0(
          "Scenario text '", config[["name"]], "/", name,
          "' changed. The candidate is cached at ", candidate,
          " and will be offered for review after test_scenario() completes."
        )
      )
    }
  }

  return(invisible(value))
}


.scenario_snapshot_context <- function() {

  get_snapshotter <- get0(
    "get_snapshotter",
    envir    = asNamespace("testthat"),
    inherits = FALSE
  )
  snapshotter <- get_snapshotter()
  if (is.null(snapshotter) || is.null(snapshotter$file)) {
    return(NULL)
  }

  return(snapshotter)
}


.scenario_evaluate_plot <- function(expr, envir, restore_par = TRUE) {

  if (restore_par) {
    old_par <- graphics::par(no.readonly = TRUE)
    old_par[["new"]] <- NULL
    graphics::par(new = FALSE)
    on.exit({
      graphics::par(old_par)
      graphics::par(new = FALSE)
    }, add = TRUE)
  }

  value <- eval(expr, envir = envir)
  if (is.function(value)) {
    value <- value()
  }
  if (inherits(value, "ggplot")) {
    print(value)
  }

  return(invisible(value))
}


# Draw when interactive output is enabled, compare with a tracked SVG, and
# record the canonical render's performance.
scenario_plot <- function(name, code) {

  config      <- .scenario_config()
  if (.scenario_is_true(Sys.getenv("BAYESTOOLS_SCENARIO_RUNNER")) &&
      !requireNamespace("vdiffr", quietly = TRUE)) {
    stop("Package 'vdiffr' is required to render managed scenario plots; this run is incomplete.",
         call. = FALSE)
  }
  name        <- .scenario_validate_name(name, "plot")
  .scenario_claim_plot_filename(name)
  set.seed(1)
  expr        <- substitute(code)
  eval_env    <- parent.frame()
  show_output <- isTRUE(config[["show_output"]])
  snapshotter <- .scenario_snapshot_context()
  figure_elapsed <- numeric()
  figure_memory  <- numeric()

  figure <- function() {

    set.seed(1)
    .scenario_reset_memory_peak()
    started   <- .scenario_clock()
    completed <- FALSE
    on.exit({
      if (completed) {
        figure_elapsed <<- c(
          figure_elapsed,
          max(0, .scenario_clock() - started)
        )
        figure_memory <<- c(figure_memory, .scenario_memory_peak_gb())
      }
    }, add = TRUE)
    # vdiffr closes its temporary device, so its par settings cannot leak.
    .scenario_evaluate_plot(expr, eval_env, restore_par = FALSE)
    completed <- TRUE
    return(invisible(NULL))
  }
  on.exit({
    if (length(figure_elapsed) > 0L) {
      .scenario_register_timing(
        "plot", name, sum(figure_elapsed), memory_gb = max(figure_memory)
      )
    }
  }, add = TRUE)

  if (is.null(snapshotter)) {
    if (!show_output && !.scenario_is_interactive()) {
      stop(
        "scenario_plot() must run through tools/test-scenario.R or testthat::test_file().",
        call. = FALSE
      )
    }

    testthat::skip_if_not_installed("vdiffr")
    expected  <- file.path(
      config[["snapshots_dir"]],
      .scenario_plot_filename(name)
    )
    candidate <- .scenario_candidate_path(expected)
    generated <- tempfile("bayestools-scenario-", fileext = ".svg")
    on.exit(unlink(generated), add = TRUE)
    .write_canonical_svg(figure, generated, name)

    if (show_output) {
      set.seed(1)
      .scenario_evaluate_plot(expr, eval_env)
    }

    if (!file.exists(expected) && !config[["create_missing"]] &&
        !config[["update"]]) {
      .scenario_copy_file(generated, candidate, "plot candidate")
      testthat::fail(paste0(
        "Missing locked scenario plot '_snaps/", config[["name"]], "/",
        basename(expected), "'. The new snapshot is at ", candidate, "."
      ))
      return(invisible(NULL))
    }

    if (config[["update"]] || !file.exists(expected)) {
      .scenario_copy_file(generated, expected, "plot")
      unlink(candidate)
      message(
        if (config[["update"]]) "Updated" else "Added",
        " scenario plot: ", expected
      )
      testthat::succeed()
    } else if (testthat::compare_file_text(expected, generated)) {
      unlink(candidate)
      testthat::succeed()
    } else {
      .scenario_copy_file(generated, candidate, "plot candidate")
      if (config[["direct"]]) {
        message("Changed scenario plot saved for review: ", candidate)
      } else {
        testthat::fail(paste0(
          "Scenario plot '", config[["name"]], "/", name,
          "' changed. The old snapshot was kept; the new snapshot is at ",
          candidate, "."
        ))
      }
    }

    return(invisible(NULL))
  }

  testthat::skip_if_not_installed("vdiffr")

  if (!identical(snapshotter$file, config[["name"]])) {
    stop(
      "Scenario '", config[["name"]], "' must be stored in 'test-",
      config[["name"]], ".R' so vdiffr uses the expected snapshot directory.",
      call. = FALSE
    )
  }

  expected <- file.path(
    snapshotter$snap_dir,
    config[["name"]],
    .scenario_plot_filename(name)
  )
  if (!file.exists(expected) && !config[["create_missing"]] &&
      !config[["update"]]) {
    testthat::fail(paste0(
      "Missing locked scenario plot '_snaps/", config[["name"]], "/",
      basename(expected), "'. Create and review it locally."
    ))
    return(invisible(NULL))
  }

  writer <- function(plot, file, title = "") {

    .write_canonical_svg(plot, file, title)
    if (config[["update"]]) {
      .scenario_copy_file(file, expected, "plot")
      unlink(.scenario_candidate_path(expected))
    }
  }

  vdiffr::expect_doppelganger(
    title  = name,
    fig    = figure,
    writer = writer
  )

  if (show_output) {
    set.seed(1)
    .scenario_evaluate_plot(expr, eval_env)
  }

  return(invisible(NULL))
}


# Compare estimates against a reference on a common difference scale.
scenario_agreement_plot <- function(reference, estimate, main = "",
                                    reference_label = "lme4",
                                    estimate_label = "BayesTools") {

  if (!is.numeric(reference) || !is.numeric(estimate)) {
    stop("'reference' and 'estimate' must be numeric vectors.", call. = FALSE)
  }
  if (length(reference) != length(estimate)) {
    stop("'reference' and 'estimate' must have the same length.",
         call. = FALSE)
  }
  if (!is.character(reference_label) || length(reference_label) != 1L ||
      is.na(reference_label) || !nzchar(reference_label)) {
    stop("'reference_label' must be one non-empty string.", call. = FALSE)
  }
  if (!is.character(estimate_label) || length(estimate_label) != 1L ||
      is.na(estimate_label) || !nzchar(estimate_label)) {
    stop("'estimate_label' must be one non-empty string.", call. = FALSE)
  }

  difference <- estimate - reference
  keep       <- is.finite(reference) & is.finite(estimate)
  if (!any(keep)) {
    stop("Agreement plot is unavailable: no finite reference-estimate pairs.",
         call. = FALSE)
  }
  if (any(!keep)) {
    warning(
      sum(!keep), " non-finite reference-estimate pairs were removed.",
      immediate. = TRUE
    )
  }
  band <- if (sum(keep) == 1L) {
    0
  } else {
    0.1 * stats::sd(reference[keep])
  }
  y_limit <- max(2 * band, 1.05 * abs(difference[keep]))

  graphics::plot(
    reference[keep], difference[keep],
    main = main, xlab = reference_label,
    ylab = paste0(estimate_label, " - ", reference_label),
    ylim = c(-y_limit, y_limit), type = "n"
  )
  graphics::rect(
    graphics::par("usr")[[1L]], -band,
    graphics::par("usr")[[2L]],  band,
    col = "grey90", border = NA
  )
  graphics::abline(h = 0, lty = 2, col = "grey50")
  graphics::points(reference[keep], difference[keep], pch = 19, cex = 0.7)

  return(invisible(NULL))
}


# Posterior mean, median, and central 95% interval of one parameter's draws.
scenario_posterior_summary <- function(draws) {

  return(c(
    estimate = mean(draws), median = stats::median(draws),
    lCI = unname(stats::quantile(draws, 0.025)),
    uCI = unname(stats::quantile(draws, 0.975))
  ))
}


# Select posterior draws and rename them to comparison labels: `columns` maps
# the labels (names) to the columns of `draws` (values).
scenario_draws <- function(draws, columns) {

  draws   <- as.matrix(draws)
  missing <- setdiff(columns, colnames(draws))
  if (length(missing) > 0L) {
    stop("Draws lack the columns: ", paste(missing, collapse = ", "), ".",
         call. = FALSE)
  }
  draws <- draws[, unname(columns), drop = FALSE]
  colnames(draws) <- names(columns)

  return(draws)
}


# Compare sources parameter by parameter: one row per parameter and source,
# first the point values of `references` (named numeric vectors, such as ML
# estimates or an exact reference), then the posterior summaries of
# `posteriors` (draws matrices named by `parameters`; absent columns give NA).
# A reference matrix can supply estimate, lCI, uCI, and optionally SE columns.
scenario_comparison_table <- function(parameters, references = list(),
                                      posteriors = list(), label = "source",
                                      digits = 3, paired = FALSE) {

  show_se <- any(vapply(references, function(x) "SE" %in% colnames(x), logical(1)))
  reference_rows <- lapply(names(references), function(source) {
    reference <- references[[source]]
    rows <- data.frame(source = source, parameter = parameters,
                       estimate = NA_real_, median = NA_real_, lCI = NA_real_, uCI = NA_real_)
    if (show_se) rows$SE <- NA_real_
    if (is.matrix(reference)) {
      columns <- intersect(c("estimate", "lCI", "uCI", "SE"), colnames(reference))
      rows[columns] <- reference[match(parameters, rownames(reference)), columns, drop = FALSE]
    } else {
      rows$estimate <- unname(reference[parameters])
    }
    rows
  })
  posterior_rows <- lapply(names(posteriors), function(source) {
    draws <- posteriors[[source]]
    summaries <- t(vapply(parameters, function(parameter) {
      if (parameter %in% colnames(draws)) {
        scenario_posterior_summary(draws[, parameter])
      } else {
        c(estimate = NA_real_, median = NA_real_, lCI = NA_real_, uCI = NA_real_)
      }
    }, numeric(4)))
    rows <- data.frame(source = source, parameter = parameters, summaries, row.names = NULL)
    if (show_se) rows$SE <- NA_real_
    rows
  })
  out <- do.call(rbind, c(reference_rows, posterior_rows))
  out[-c(1L, 2L)] <- round(out[-c(1L, 2L)], digits)
  sources <- c(names(references), names(posteriors))
  if (paired) {
    stopifnot(length(references) == length(posteriors))
    sources <- as.vector(rbind(names(references), names(posteriors)))
  }
  out <- out[order(match(out$parameter, parameters), match(out$source, sources)), ]
  rownames(out) <- NULL
  names(out)[1L] <- label

  return(out)
}


# Draw a comparison table: one column per parameter, each on its own scale
# (its range printed at the column's bottom and top), with the sources side by
# side; references are open diamonds, posteriors filled points with their 95%
# intervals.
scenario_comparison_plot <- function(table, main = "") {

  sources    <- unique(table[[1L]])
  parameters <- unique(table[["parameter"]])
  posterior  <- vapply(sources, function(source) {
    any(!is.na(table[["median"]][table[[1L]] == source]))
  }, logical(1))
  intervals <- vapply(sources, function(source) {
    any(!is.na(table[["lCI"]][table[[1L]] == source]))
  }, logical(1))
  colours <- character(length(sources))
  colours[!posterior] <- c("#000000", "#666666", "#999999")[seq_len(sum(!posterior))]
  colours[posterior]  <- c("#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9")[seq_len(sum(posterior))]
  symbols <- ifelse(posterior, 19, 5)

  k       <- length(parameters)
  offsets <- if (length(sources) == 1L) 0 else seq(-0.3, 0.3, length.out = length(sources))
  rotate  <- k > 6L
  bottom  <- if (rotate) min(10, max(4, 2 + 0.33 * max(nchar(parameters)))) else 4
  graphics::par(mar = c(bottom, 1, 5, 1))
  graphics::plot(NA, xlim = c(0.5, k + 0.5), ylim = c(-0.06, 1.06), axes = FALSE,
                 xlab = "", ylab = "")
  graphics::title(main = main, line = 3)
  graphics::rect(seq_len(k) - 0.45, 0, seq_len(k) + 0.45, 1, border = NA,
                 col = rep(c("grey97", "grey92"), length.out = k))
  label_value <- function(x) formatC(signif(x, 2), format = "fg", digits = 2)

  for (i in seq_len(k)) {
    rows   <- table[table[["parameter"]] == parameters[i], ]
    values <- c(rows[["estimate"]], rows[["lCI"]], rows[["uCI"]])
    if (!any(is.finite(values))) {
      next
    }
    limits <- range(values, na.rm = TRUE)
    if (diff(limits) == 0) {
      limits <- limits + c(-1, 1) * max(abs(limits[1L]) * 0.1, 0.1)
    }
    # pad the range, without crossing 0 for nonnegative quantities such as SDs
    padded  <- limits + c(-1, 1) * 0.08 * diff(limits)
    limits  <- c(if (limits[1L] >= 0) max(0, padded[1L]) else padded[1L], padded[2L])
    rescale <- function(x) (x - limits[1L]) / diff(limits)
    graphics::text(i, -0.035, label_value(limits[1L]), cex = 0.65, col = "grey40")
    graphics::text(i,  1.035, label_value(limits[2L]), cex = 0.65, col = "grey40")
    for (j in seq_along(sources)) {
      row <- rows[rows[[1L]] == sources[j], ]
      if (nrow(row) == 0L || is.na(row[["estimate"]])) {
        next
      }
      x <- i + offsets[j]
      if (!is.na(row[["lCI"]])) {
        graphics::segments(x, rescale(row[["lCI"]]), x, rescale(row[["uCI"]]), col = colours[j], lwd = 2)
      }
      graphics::points(x, rescale(row[["estimate"]]), pch = symbols[j], col = colours[j], cex = 1.2, lwd = 2)
    }
  }

  if (rotate) {
    graphics::text(seq_len(k), -0.1, parameters, srt = 40, adj = c(1, 1), xpd = NA, cex = 0.75)
  } else {
    labels <- vapply(strwrap(parameters, 14, simplify = FALSE), paste, character(1), collapse = "\n")
    graphics::axis(1, at = seq_len(k), labels = labels, tick = FALSE, cex.axis = 0.75, padj = 0.5)
  }
  graphics::legend(x = (k + 1) / 2, y = 1.08, xjust = 0.5, yjust = 0, horiz = TRUE, xpd = NA, bty = "n",
                   legend = sources, col = colours, pch = symbols, lwd = ifelse(intervals, 2, NA), cex = 0.85)

  return(invisible(NULL))
}


# Lock a comparison as a text table (exact values, for review of changes) and
# as a figure (scenario_comparison_plot()). Interactive runs show the figure
# and print the table only with `show_table = TRUE`; the arguments are those
# of scenario_comparison_table().
scenario_comparison <- function(name, parameters, references = list(),
                                posteriors = list(), label = "source",
                                main = name, show_table = FALSE, paired = FALSE) {

  table  <- scenario_comparison_table(parameters, references = references,
                                      posteriors = posteriors, label = label, paired = paired)
  config <- .scenario_config()
  if (!show_table && isTRUE(config[["show_output"]])) {
    assign("config", utils::modifyList(config, list(show_output = FALSE)), envir = .scenario_state)
    on.exit(assign("config", config, envir = .scenario_state), add = TRUE)
  }
  scenario_text(name, table)
  assign("config", config, envir = .scenario_state)
  scenario_plot(name, scenario_comparison_plot(table, main = main))

  return(invisible(table))
}


# Log Bayes factor of two bridge-sampling marginal likelihoods; positive
# values favour the first.
scenario_log_bf_bridge <- function(marglik_1, marglik_0) {

  return(bridgesampling::bf(marglik_1, marglik_0, log = TRUE)[["bf"]])
}


# One row per method of a test of H1 against H0, as log BF10 (positive values
# favour H1).
scenario_bf_table <- function(H1, H0, log_BF10, note = "") {

  return(data.frame(H1 = H1, H0 = H0, method = names(log_BF10),
                    log_BF10 = round(unname(log_BF10), 3), note = note))
}


# Reference log marginal likelihood of a Gaussian mixed model whose fixed
# coefficients have independent N(0, 1) priors and whose SDs have
# half-normal(0, `sd_prior_sd`) priors. With the coefficients and the random
# effects integrated out, y | theta ~ N(0, X X' + covariance(theta)), where
# `covariance(theta)` includes the residual variance, so only the variance
# parameters theta remain. They are importance-sampled from a multivariate t
# (5 df) fitted to the posterior `draws` (columns in theta order) on the log
# scale of the SDs and the logit scale of the correlations named in
# `correlation_bounds`, whose uniform priors on (lower, upper) are logistic
# there. Returns the log marginal likelihood and its relative standard error.
scenario_gaussian_logml <- function(y, X, covariance, draws,
                                    correlation_bounds = list(),
                                    sd_prior_sd = 1, size = 20000L) {

  y      <- as.numeric(y)
  XX     <- tcrossprod(X)
  is_cor <- colnames(draws) %in% names(correlation_bounds)
  lower  <- vapply(colnames(draws)[is_cor], function(name) correlation_bounds[[name]][[1L]], numeric(1))
  upper  <- vapply(colnames(draws)[is_cor], function(name) correlation_bounds[[name]][[2L]], numeric(1))

  U <- as.matrix(draws)
  U[, !is_cor] <- log(U[, !is_cor])
  U[, is_cor]  <- stats::qlogis(t((t(U[, is_cor, drop = FALSE]) - lower) / (upper - lower)))
  center <- colMeans(U)
  scale  <- 1.5 * stats::cov(U)
  proposals <- mvtnorm::rmvt(size, sigma = scale, df = 5, delta = center, type = "shifted")
  log_q     <- mvtnorm::dmvt(proposals, delta = center, sigma = scale, df = 5, log = TRUE, type = "shifted")

  log_w <- vapply(seq_len(size), function(i) {
    u     <- proposals[i, ]
    theta <- exp(u)
    theta[is_cor] <- lower + (upper - lower) * stats::plogis(u[is_cor])
    mvtnorm::dmvnorm(y, sigma = XX + covariance(theta), log = TRUE) +
      sum(log(2) + stats::dnorm(theta[!is_cor], sd = sd_prior_sd, log = TRUE) + u[!is_cor]) +
      sum(stats::dlogis(u[is_cor], log = TRUE))
  }, numeric(1)) - log_q
  weights <- exp(log_w - max(log_w))

  return(c(
    logml = max(log_w) + log(mean(weights)),
    relative_se = stats::sd(weights) / sqrt(size) / mean(weights)
  ))
}


# Merge predictions with their data rows: a numeric vector adds one column; a
# matrix of draws with one row per data row adds its mean and SD.
scenario_prediction_table <- function(data, predictions, digits = 3) {

  out <- data
  for (name in names(predictions)) {
    value <- predictions[[name]]
    if (is.matrix(value)) {
      if (nrow(value) != nrow(data)) {
        stop("Prediction '", name, "' must have one row per data row.",
             call. = FALSE)
      }
      out[[name]] <- round(rowMeans(value), digits)
      out[[paste0(name, " sd")]] <- round(apply(value, 1, stats::sd), digits)
    } else {
      if (length(value) != nrow(data)) {
        stop("Prediction '", name, "' must have one value per data row.",
             call. = FALSE)
      }
      out[[name]] <- round(value, digits)
    }
  }
  rownames(out) <- NULL

  return(out)
}


.scenario_artifacts_in_file <- function(path) {

  artifacts <- list(
    text    = character(),
    plot    = character(),
    dynamic = c(text = FALSE, plot = FALSE)
  )
  expressions <- parse(path, keep.source = FALSE)

  walk <- function(node) {

    if (!is.call(node)) {
      return(invisible(NULL))
    }

    call_name <- if (is.symbol(node[[1L]])) {
      as.character(node[[1L]])
    } else {
      ""
    }
    types <- switch(
      call_name,
      scenario_text       = "text",
      scenario_plot       = "plot",
      scenario_comparison = c("text", "plot"),
      NULL
    )
    for (type in types) {
      artifact_name <- node[[2L]]
      if (is.character(artifact_name) && length(artifact_name) == 1L &&
          !is.na(artifact_name)) {
        artifacts[[type]] <<- c(artifacts[[type]], artifact_name)
      } else {
        artifacts[["dynamic"]][[type]] <<- TRUE
      }
    }

    children <- as.list(node)[-1L]
    for (i in seq_along(children)) {
      if (identical(children[[i]], quote(expr = ))) {
        next
      }
      walk(children[[i]])
    }
    return(invisible(NULL))
  }

  for (expression in expressions) {
    walk(expression)
  }
  artifacts[["text"]] <- unique(artifacts[["text"]])
  artifacts[["plot"]] <- unique(artifacts[["plot"]])

  return(artifacts)
}


.scenario_orphan_artifacts <- function(path) {

  filename <- basename(path)
  if (!grepl("^test-.*\\.[Rr]$", filename)) {
    stop("Scenario files must be named 'test-<scenario>.R'.", call. = FALSE)
  }

  scenario_name <- sub("^test-(.*)\\.[Rr]$", "\\1", filename)
  scenario_root <- dirname(path)
  artifacts     <- .scenario_artifacts_in_file(path)
  orphans       <- character()

  specifications <- list(
    text = list(
      directory = file.path(scenario_root, "results", scenario_name),
      extension = ".txt",
      candidate = "\\.new\\.txt$"
    ),
    plot = list(
      directory = file.path(scenario_root, "_snaps", scenario_name),
      extension = ".svg",
      candidate = "\\.new\\.svg$"
    )
  )

  for (type in names(specifications)) {
    if (artifacts[["dynamic"]][[type]]) {
      next
    }
    specification <- specifications[[type]]
    existing <- list.files(
      specification[["directory"]],
      pattern    = paste0("\\", specification[["extension"]], "$"),
      full.names = FALSE
    )
    existing <- existing[!grepl(specification[["candidate"]], existing)]
    expected <- if (type == "plot") {
      vapply(artifacts[[type]], .scenario_plot_filename, character(1))
    } else {
      paste0(artifacts[[type]], specification[["extension"]])
    }
    unused   <- setdiff(existing, expected)
    if (length(unused) > 0L) {
      directory <- if (type == "text") "results" else "_snaps"
      orphans <- c(
        orphans,
        file.path(directory, scenario_name, unused)
      )
    }
  }

  return(chartr("\\", "/", sort(orphans)))
}


.scenario_report_orphans <- function(path) {

  orphans <- .scenario_orphan_artifacts(path)
  if (length(orphans) > 0L) {
    message(
      "Orphaned scenario artifacts are not referenced by ", basename(path),
      ":\n- ", paste(orphans, collapse = "\n- ")
    )
  }

  return(invisible(orphans))
}


# Once every test file of the directory has run, testthat deletes each
# `_snaps/` file that no test announced, and vdiffr announces a figure only
# when its block reaches the comparison. A block that stops early (stale
# cached fits, a skip) would therefore delete the locked figures after it.
# Record the locked snapshots before a run; the returned function restores the
# recorded files testthat removed and names them. Files the run rewrote
# (accepted updates) stay as written, candidates are not protected, and
# deliberate removal stays manual.
.scenario_keep_locked_snapshots <- function(root) {

  snapshot_root <- file.path(root, "_snaps")
  locked        <- list.files(snapshot_root, recursive = TRUE)
  locked        <- locked[!grepl("[.]new[.][^./]+$", locked)]
  backup_root   <- tempfile("bayestools-locked-snapshots-")
  for (file in locked) {
    .scenario_copy_file(
      file.path(snapshot_root, file),
      file.path(backup_root, file),
      "snapshot backup"
    )
  }
  restored <- FALSE

  return(function() {

    if (restored) {
      return(invisible(character()))
    }
    restored <<- TRUE
    on.exit(unlink(backup_root, recursive = TRUE), add = TRUE)

    removed <- locked[!file.exists(file.path(snapshot_root, locked))]
    for (file in removed) {
      .scenario_copy_file(
        file.path(backup_root, file),
        file.path(snapshot_root, file),
        "locked snapshot"
      )
    }
    if (length(removed) > 0L) {
      message(
        "Locked scenario snapshots not reached in this run were kept:\n- ",
        paste(removed, collapse = "\n- ")
      )
    }

    return(invisible(removed))
  })
}


.scenario_list_files <- function(root = .scenario_helpers_dir) {

  files <- list.files(
    root,
    pattern    = "^test-[a-z0-9]([a-z0-9._-]*[a-z0-9_-])?\\.[Rr]$",
    full.names = TRUE
  )
  scenario_names <- sub(
    "^test-([a-z0-9]([a-z0-9._-]*[a-z0-9_-])?)\\.[Rr]$",
    "\\1",
    basename(files)
  )
  names(files) <- scenario_names

  return(files)
}


.scenario_filter_files <- function(files, filter = NULL) {

  if (is.null(filter)) {
    return(files)
  }
  if (!is.character(filter) || length(filter) != 1L || is.na(filter)) {
    stop("'filter' must be NULL or one regular expression.", call. = FALSE)
  }

  selected <- tryCatch(
    grepl(filter, names(files)),
    error = function(error) {
      stop("Invalid scenario 'filter': ", conditionMessage(error),
           call. = FALSE)
    }
  )
  files <- files[selected]
  if (length(files) == 0L) {
    stop("No scenarios matched 'filter' = ", encodeString(filter, quote = "'"),
         ".", call. = FALSE)
  }

  return(files)
}


.scenario_test_files <- function(paths, reporter, stop_on_failure) {

  root      <- unique(dirname(paths))
  finalized <- character()
  interrupted <- FALSE
  finish <- function(path, failed, skipped = FALSE, completed = TRUE) {

    scenario <- names(paths)[match(basename(path), basename(paths))]
    finalized <<- c(finalized, scenario)
    .scenario_finalize_timing(
      scenario,
      allow_update = !stop_on_failure || (!failed && !interrupted),
      completed = completed && !failed && !skipped && !interrupted
    )
    .scenario_report_orphans(path)
    return(invisible(NULL))
  }
  finalizer_class <- R6::R6Class(
    "ScenarioFinalizeReporter",
    inherit = testthat::Reporter,
    public  = list(
      path   = NULL,
      failed = FALSE,
      skipped = FALSE,
      start_file = function(filename) {

        self$path   <- file.path(root, basename(filename))
        self$failed <- FALSE
        self$skipped <- FALSE
      },
      add_result = function(context, test, result) {

        if (inherits(result, c("expectation_failure", "expectation_error"))) {
          self$failed <- TRUE
        }
        if (inherits(result, "expectation_skip")) {
          self$skipped <- TRUE
        }
      },
      end_file = function() {

        finish(self$path, self$failed, self$skipped)
      }
    )
  )
  combined_reporter <- testthat::MultiReporter$new(reporters = list(
    testthat:::find_reporter(reporter),
    finalizer_class$new()
  ))
  scenario_filter <- paste0(
    "^(",
    paste(gsub(".", "\\.", names(paths), fixed = TRUE), collapse = "|"),
    ")$"
  )
  restore_snapshots <- .scenario_keep_locked_snapshots(root)

  return(tryCatch(
    withCallingHandlers(testthat::test_dir(
      root,
      filter          = scenario_filter,
      reporter        = combined_reporter,
      package         = "BayesTools",
      load_package    = "none",
      stop_on_failure = stop_on_failure
    ), interrupt = function(condition) interrupted <<- TRUE),
    finally = {
      restore_snapshots()
      if (exists("config", envir = .scenario_state, inherits = FALSE)) {
        scenario <- .scenario_config()[["name"]]
        pending  <- match(scenario, names(paths))
        if (!is.na(pending) && !scenario %in% finalized) {
          finish(paths[[pending]], failed = TRUE, completed = FALSE)
        }
      }
    }
  ))
}


.scenario_results_complete <- function(results) {

  results <- as.data.frame(results)
  return(nrow(results) > 0L &&
    !any(results[["failed"]] > 0L | results[["error"]] | results[["skipped"]]))
}


# Run maintainer scenarios from an interactive development session. `filter`
# is a regular expression matched against scenario names.
test_scenario <- function(filter = NULL, reporter = "progress", refit = FALSE,
                          update = FALSE, update_timings = FALSE,
                          regenerate = FALSE,
                          load_package = TRUE, stop_on_failure = FALSE,
                          root = .scenario_helpers_dir) {

  refit           <- .scenario_validate_flag(refit, "refit")
  update          <- .scenario_validate_flag(update, "update")
  update_timings  <- .scenario_validate_flag(
    update_timings,
    "update_timings"
  )
  regenerate      <- .scenario_validate_flag(regenerate, "regenerate")
  load_package    <- .scenario_validate_flag(load_package, "load_package")
  stop_on_failure <- .scenario_validate_flag(
    stop_on_failure,
    "stop_on_failure"
  )
  refit  <- refit || regenerate
  update <- update || regenerate

  root         <- normalizePath(root, winslash = "/", mustWork = TRUE)
  project_root <- normalizePath(
    file.path(root, "..", ".."),
    winslash = "/",
    mustWork = TRUE
  )
  files <- .scenario_list_files(root)
  if (length(files) == 0L) {
    stop("No scenarios are defined.", call. = FALSE)
  }
  files <- .scenario_filter_files(files, filter)
  assign(
    "last_scenario_run",
    list(root = root, scenarios = names(files)),
    envir = .scenario_state
  )

  if (load_package) {
    pkgload::load_all(project_root, quiet = TRUE, helpers = FALSE)
    dll <- getLoadedDLLs()[["BayesTools"]]
    message("Scenario package source: ", project_root, "; DLL: ",
            if (is.null(dll)) "unavailable" else dll[["path"]])
  }

  environment_names <- c(
    "AGENT",
    "NOT_CRAN",
    "BAYESTOOLS_SCENARIO_REGENERATE",
    "BAYESTOOLS_SCENARIO_REFIT",
    "BAYESTOOLS_SCENARIO_UPDATE",
    "BAYESTOOLS_SCENARIO_UPDATE_TIMINGS",
    "BAYESTOOLS_SCENARIO_RUNNER"
  )
  old_environment <- Sys.getenv(environment_names, unset = NA_character_)
  old_directory   <- getwd()
  on.exit({
    setwd(old_directory)
    for (i in seq_along(environment_names)) {
      name <- environment_names[[i]]
      if (is.na(old_environment[[i]])) {
        Sys.unsetenv(name)
      } else {
        do.call(Sys.setenv, stats::setNames(list(old_environment[[i]]), name))
      }
    }
  }, add = TRUE)
  on.exit(
    review_scenario_snapshots(),
    add = TRUE
  )

  Sys.setenv(
    AGENT                             = "1",
    NOT_CRAN                          = "true",
    BAYESTOOLS_SCENARIO_REGENERATE         = if (regenerate) "TRUE" else "FALSE",
    BAYESTOOLS_SCENARIO_REFIT              = if (refit) "TRUE" else "FALSE",
    BAYESTOOLS_SCENARIO_UPDATE             = if (update) "TRUE" else "FALSE",
    BAYESTOOLS_SCENARIO_UPDATE_TIMINGS     = if (update_timings) "TRUE" else "FALSE",
    BAYESTOOLS_SCENARIO_RUNNER             = "TRUE"
  )
  setwd(project_root)

  if (length(files) == 1L) {
    message("Running scenario '", names(files), "'.")
  } else {
    message("Running ", length(files), " scenarios.")
  }
  result <- .scenario_test_files(files, reporter, stop_on_failure)
  return(invisible(result))
}


# Plural entry point matching that one call may run several scenarios.
test_scenarios <- test_scenario
