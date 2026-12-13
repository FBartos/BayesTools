skip_if_not_test_profile("unit")

test_that("worker output paths are validated without creating logs", {

  expect_null(.JAGS_validate_worker_output(NULL))
  for(value in list("", NA_character_, c("first.log", "second.log"), 1, list("log"))){
    expect_error(.JAGS_validate_worker_output(value), "'worker_output'", fixed = TRUE)
  }
  missing_parent <- file.path(tempfile("missing-worker-log-directory-"), "worker.log")
  expect_error(.JAGS_validate_worker_output(missing_parent), "'worker_output'", fixed = TRUE)
  expect_error(.JAGS_validate_worker_output(tempdir()), "'worker_output'", fixed = TRUE)
  expect_false(dir.exists(dirname(missing_parent)))
  log_path <- tempfile("worker output ", fileext = ".log")
  normalized <- file.path(normalizePath(dirname(log_path), winslash = "/"), basename(log_path))
  expect_identical(.JAGS_validate_worker_output(log_path), normalized)
  expect_false(file.exists(log_path))

  cluster <- structure(list(1L, 2L), class = "runtime_test_cluster")
  arguments <- list()
  testthat::local_mocked_bindings(
    makePSOCKcluster = function(cores, ...){
      expect_identical(cores, 2L)
      arguments[[length(arguments) + 1L]] <<- list(...)
      cluster
    },
    .package = "parallel"
  )
  expect_identical(.JAGS_make_cluster(2L), cluster)
  expect_identical(.JAGS_make_cluster(2L, worker_output = normalized), cluster)
  expect_identical(arguments, list(list(), list(outfile = normalized)))
  expect_false(file.exists(log_path))
})

test_that("runtime topology reaches every process and cleanup follows worker exit", {

  message <- "'runtime_setup' must be NULL or a function accepting one context argument."
  expect_error(.JAGS_validate_runtime_setup(list()), message, fixed = TRUE)
  expect_invisible(.JAGS_run_runtime_setup(NULL, chains = 10L))
  expect_error(.JAGS_run_runtime_setup(function(context) stop("setup failed"), 10L),
    "setup failed", fixed = TRUE)

  contexts <- list()
  events <- character()
  setup <- function(context){

    contexts[[length(contexts) + 1L]] <<- context
    events <<- c(events, paste(context$phase, context$role))
    invisible(NULL)
  }
  cluster <- structure(as.list(seq_len(3L)), class = "runtime_test_cluster")
  testthat::local_mocked_bindings(
    clusterApply = function(cl, x, fun, setup){
      expect_identical(cl, cluster)
      expect_identical(environment(fun), baseenv())
      lapply(x, fun, setup = setup)
    },
    stopCluster = function(cl) events <<- c(events, "stop"),
    .package = "parallel"
  )
  set.seed(5)
  original_rng <- .Random.seed
  .JAGS_run_runtime_setup(setup, chains = 10L)
  expect_identical(contexts[[1L]], list(phase = "start", role = "local",
    chains = 10L, processes = 1L, process_id = 1L, process_chains = 10L,
    parallel = FALSE))
  .JAGS_run_runtime_setup(setup, chains = 10L, cl = cluster)
  expect_identical(contexts[[2L]], list(phase = "start", role = "coordinator",
    chains = 10L, processes = 3L, process_id = 0L, process_chains = 0L,
    parallel = TRUE))
  expect_identical(vapply(contexts[3:5], `[[`, integer(1), "process_id"), 1:3)
  expect_identical(vapply(contexts[3:5], `[[`, integer(1), "process_chains"),
    c(4L, 3L, 3L))
  expect_identical(sum(vapply(contexts[3:5], `[[`, integer(1), "process_chains")), 10L)
  .JAGS_finish_runtime_setup(setup, chains = 10L, cl = cluster)
  expect_identical(tail(events, 2L), c("stop", "finish coordinator"))
  expect_identical(contexts[[6L]]$phase, "finish")
  expect_identical(.Random.seed, original_rng)

  testthat::local_mocked_bindings(
    stopCluster = function(cl) stop("worker socket is unavailable"),
    .package = "parallel"
  )
  expect_warning(.JAGS_finish_runtime_setup(setup, chains = 10L, cl = cluster),
    paste0("Parallel JAGS worker cleanup failed: worker socket is unavailable. ",
      "The runtime finish callback was not run."), fixed = TRUE)
  expect_length(contexts, 6L)
})

test_that("a failed worker call is a transport failure and other errors keep their class", {

  backend <- function(...) list(...)
  arguments <- list(value = 3, monitor = c("mu", "tau"))
  expect_identical(.JAGS_run_backend(backend, arguments), arguments)
  run <- function(){
    .JAGS_run_backend(.bt_rjags_run, list(model = "", data = list(), inits = list(1L, 2L),
      monitor = "mu", adapt = 100L, burnin = 100L, sample = 100L, thin = 1L, cl = list(1L, 2L),
      silent = TRUE))
  }

  for(message in c("error reading from connection", "error writing to connection",
      "invalid connection", "connection is not open",
      "cannot open the connection", "connection timed out",
      "error writing to socket", "worker socket is unavailable",
      "connection closed by remote host", "connection refused",
      "broken pipe", "connection reset by peer",
      "one node produced an error: error writing to connection", "unknown failure")){
    original <- simpleError(message, call = quote(unserialize(node$con)))
    testthat::local_mocked_bindings(clusterApply = function(...) stop(original), .package = "parallel")
    condition <- run()
    expect_s3_class(condition, "BayesTools_JAGS_worker_connection_error")
    expect_identical(condition$parent, original)
    expect_match(conditionMessage(condition), message, fixed = TRUE)
    expect_match(conditionMessage(condition), "Automatic retries were stopped.", fixed = TRUE)

    # The same error outside a worker call (a local backend on an unrelated
    # file connection, or the coordinator) keeps its condition and retry policy.
    expect_identical(.JAGS_run_backend(function(...) stop(original), list()), original)
  }

  # an error that a worker returns is not a transport failure, whatever its wording
  returned <- simpleError("error reading from connection")
  testthat::local_mocked_bindings(
    clusterApply = function(cl, x, fun, ...) lapply(x, function(input) list(value = returned, warnings = list())),
    .package = "parallel"
  )
  expect_identical(run(), returned)
  for(original in list(simpleError("Node inconsistent with parents"), errorCondition(
      "The requested convergence monitor 'connection[2]' is not available in the fitted model.",
      class = "BayesTools_parameter_not_found"))){
    expect_identical(.JAGS_run_backend(function(...) stop(original), list()), original)
  }
})

test_that("parallel transport failures stop initialization retries immediately", {

  calls <- stops <- 0L
  original <- simpleError("error writing to connection",
    call = quote(serialize(data, node$con)))
  testthat::local_mocked_bindings(
    makePSOCKcluster = function(cores){
      structure(as.list(seq_len(cores)), class = "runtime_test_cluster")
    },
    clusterCall = function(cl, fun, ...) lapply(cl, function(worker) fun(...)),
    stopCluster = function(cl) stops <<- stops + 1L,
    .package = "parallel"
  )
  testthat::local_mocked_bindings(
    .JAGS_require_packages = function(...) invisible(NULL),
    .JAGS_load_modules = function(...) invisible(NULL),
    .bt_attach_parameter_map = function(fit, ...) fit,
    .bt_attach_draw_geometry = function(fit, ...) fit,
    .bt_attach_fit_contract = function(fit, ...) fit,
    .package = "BayesTools"
  )
  # the worker call of the first attempt fails
  testthat::local_mocked_bindings(
    clusterApply = function(...){
      calls <<- calls + 1L
      stop(original)
    },
    .package = "parallel"
  )
  for(silent in c(TRUE, FALSE)){
    calls <- stops <- 0L
    messages <- character()
    fit <- withCallingHandlers(JAGS_fit(
      model_syntax = "model{ x ~ dnorm(mu, 1) }", data = list(x = 0),
      prior_list = list(mu = prior("normal", list(0, 1))),
      chains = 2, adapt = 50, burnin = 50, sample = 100,
      autofit_control = list(restarts = 10, sample_extend = 100), parallel = TRUE,
      cores = 2, silent = silent, seed = 1
    ), warning = function(condition){
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleWarning")
    })
    expect_identical(calls, 1L)
    expect_identical(stops, 1L)
    expect_s3_class(fit, "BayesTools_JAGS_worker_connection_error")
    expect_identical(fit$parent, original)
    expect_match(conditionMessage(fit), conditionMessage(original), fixed = TRUE)
    expect_match(conditionMessage(fit), "Automatic retries were stopped.", fixed = TRUE)
    expect_length(messages, if(silent) 0L else 1L)
    expect_false(any(grepl("was restarted", messages, fixed = TRUE)))
    if(!silent){
      expect_match(messages[[1L]], conditionMessage(fit), fixed = TRUE)
    }
  }
})

test_that("cleanup reaches surviving nodes after the first worker disconnects", {

  broken <- rawConnection(raw(), "r+")
  healthy <- rawConnection(raw(), "r+")
  on.exit(try(close(broken), silent = TRUE), add = TRUE)
  on.exit(try(close(healthy), silent = TRUE), add = TRUE)
  cluster <- structure(list(list(id = 1L, con = broken), list(id = 2L, con = healthy)),
    class = "runtime_test_cluster")
  contacted <- integer()
  finished <- FALSE
  testthat::local_mocked_bindings(
    stopCluster = function(cl){
      expect_identical(class(cl), class(cluster))
      if(length(cl) > 1L) stop("first worker disconnected")
      contacted <<- c(contacted, cl[[1L]]$id)
      if(cl[[1L]]$id == 1L) stop("error writing to connection")
      close(cl[[1L]]$con)
    },
    .package = "parallel"
  )
  expect_warning(.JAGS_finish_runtime_setup(function(context){
    finished <<- TRUE
  }, chains = 2L, cl = cluster),
    paste0("Parallel JAGS worker cleanup failed: first worker disconnected. ",
      "The runtime finish callback was not run."), fixed = TRUE)
  expect_identical(contacted, 1:2)
  expect_error(isOpen(broken), "invalid connection", fixed = TRUE)
  expect_error(isOpen(healthy), "invalid connection", fixed = TRUE)
  expect_false(finished)
})

test_that("fit retries and extensions use the actual current worker topology", {

  basic_fit <- contract_test_backend_fit(4L)
  attr(basic_fit, "prior_list") <- list()
  attr(basic_fit, "model_syntax") <- "model{}"
  attr(basic_fit, "required_packages") <- character()
  attr(basic_fit, "jags_modules") <- character()
  attr(basic_fit, "add_parameters") <- character()
  control <- list(max_Rhat = NULL, min_ESS = NULL, max_error = NULL,
    max_SD_error = NULL, max_time = NULL, sample_extend = 1,
    restarts = 2, max_extend = 1, check_indicators = FALSE)
  events <- character()
  contexts <- list()
  backend_calls <- convergence_calls <- 0L
  extension_arguments <- fit_arguments <- list()
  cluster_arguments <- list()
  worker_output <- tempfile("runtime-worker-output-", fileext = ".log")
  normalized_output <- file.path(normalizePath(dirname(worker_output), winslash = "/"),
    basename(worker_output))
  setup_failure <- FALSE
  setup <- function(context){

    contexts[[length(contexts) + 1L]] <<- context
    events <<- c(events, paste(context$phase, context$role))
    if(setup_failure && context$role == "worker") stop("worker setup failed")
    invisible(NULL)
  }
  testthat::local_mocked_bindings(
    makePSOCKcluster = function(cores, ...){
      cluster_arguments[[length(cluster_arguments) + 1L]] <<- list(...)
      structure(as.list(seq_len(cores)), class = "runtime_test_cluster")
    },
    clusterCall = function(cl, fun, ...) lapply(cl, function(worker) fun(...)),
    stopCluster = function(cl) events <<- c(events, "stop"),
    clusterApply = function(cl, x, fun, setup) lapply(x, fun, setup = setup),
    .package = "parallel"
  )
  testthat::local_mocked_bindings(
    .JAGS_require_packages = function(...) events <<- c(events, "packages"),
    .JAGS_load_modules = function(jags_modules, cl = NULL, ...){
      events <<- c(events, if(is.null(cl)) "local modules" else "worker modules")
    },
    .bt_attach_parameter_map = function(fit, ...) fit,
    .bt_attach_draw_geometry = function(fit, ...) fit,
    .bt_attach_fit_contract = function(fit, ...) fit,
    .bt_check_convergence = function(...){
      convergence_calls <<- convergence_calls + 1L
      convergence_calls > 1L
    },
    .package = "BayesTools"
  )
  testthat::local_mocked_bindings(
    .bt_rjags_fit = function(...){
      events <<- c(events, "fit")
      fit_arguments[[length(fit_arguments) + 1L]] <<- list(...)
      backend_calls <<- backend_calls + 1L
      if(backend_calls == 1L) stop("retry probe")
      basic_fit
    },
    .bt_rjags_extend = function(...){
      events <<- c(events, "extend")
      extension_arguments[[length(extension_arguments) + 1L]] <<- list(...)
      basic_fit
    },
    .package = "BayesTools"
  )

  for(parallel in c(FALSE, TRUE)){
    events <- character()
    contexts <- list()
    backend_calls <- convergence_calls <- 0L
    extension_arguments <- fit_arguments <- list()
    cluster_arguments <- list()
    fit <- JAGS_fit(
      model_syntax = "model{ x ~ dnorm(mu, 1) }", data = list(x = 0),
      prior_list = list(mu = prior("normal", list(0, 1))),
      chains = 4, adapt = 50, burnin = 50, sample = 100,
      autofit = TRUE, autofit_control = control, parallel = parallel,
      cores = 3, silent = TRUE, seed = 1, runtime_setup = setup,
      worker_output = worker_output
    )
    start_events <- if(parallel){
      c("start coordinator", rep("start worker", 3L))
    }else "start local"
    finish_events <- if(parallel) c("stop", "finish coordinator") else "finish local"
    expect_identical(events, c("packages", "local modules", if(parallel) "worker modules", start_events,
      "fit", "fit", "extend", finish_events))
    expect_identical(attr(fit, "runtime_setup", exact = TRUE), setup)
    expect_null(attr(fit, "worker_output", exact = TRUE))
    expect_false(file.exists(worker_output))
    if(parallel){
      expect_identical(cluster_arguments, list(list(outfile = normalized_output)))
    }else{
      expect_length(cluster_arguments, 0L)
    }
    expect_identical(extension_arguments[[1L]]$cl, fit_arguments[[1L]]$cl)
    expect_length(extension_arguments[[1L]]$cl, if(parallel) 3L else 0L)
    if(parallel){
      expect_identical(vapply(contexts[2:4], `[[`, integer(1), "process_chains"),
        c(2L, 1L, 1L))
    }

    # Changing the core count changes the actual number of workers.
    events <- character()
    contexts <- list()
    extended <- JAGS_extend(fit, autofit_control = control,
      parallel = TRUE, cores = 2, silent = TRUE, worker_output = worker_output)
    expect_identical(events, c("packages", "local modules", "worker modules", "start coordinator",
      "start worker", "start worker", "extend", "stop", "finish coordinator"))
    expect_identical(vapply(contexts[2:3], `[[`, integer(1), "process_chains"), c(2L, 2L))
    expect_length(tail(extension_arguments, 1L)[[1L]]$cl, 2L)
    expect_identical(attr(extended, "runtime_setup", exact = TRUE), setup)
    expect_identical(tail(cluster_arguments, 1L)[[1L]], list(outfile = normalized_output))
    expect_null(attr(extended, "worker_output", exact = TRUE))

    events <- character()
    contexts <- list()
    capped <- JAGS_extend(extended, autofit_control = control,
      parallel = TRUE, cores = 8, silent = TRUE)
    # Logging is an explicit setting for this invocation, not replayed from fit.
    expect_identical(tail(cluster_arguments, 1L)[[1L]], list())
    expect_length(tail(extension_arguments, 1L)[[1L]]$cl, 4L)
    expect_identical(vapply(contexts[2:5], `[[`, integer(1), "process_chains"), rep(1L, 4L))

    events <- character()
    local <- JAGS_extend(capped, autofit_control = control,
      parallel = FALSE, silent = TRUE)
    expect_identical(events, c("packages", "local modules", "start local", "extend", "finish local"))
    expect_null(tail(extension_arguments, 1L)[[1L]]$cl)

    events <- character()
    disabled <- JAGS_extend(local, autofit_control = control,
      parallel = TRUE, cores = 2, silent = TRUE, runtime_setup = NULL)
    expect_identical(events, c("packages", "local modules", "worker modules", "extend", "stop"))
    expect_null(attr(disabled, "runtime_setup", exact = TRUE))
  }

  events <- character()
  setup_failure <- TRUE
  expect_error(JAGS_extend(fit, autofit_control = control,
    parallel = TRUE, cores = 2, silent = TRUE), "worker setup failed", fixed = TRUE)
  expect_identical(events, c("packages", "local modules", "worker modules", "start coordinator",
    "start worker", "stop", "finish coordinator"))

  # A failed parallel extension retains usable draws, while reporting the
  # worker transport failure (as the failed worker call classifies it)
  # instead of suggesting another initialization.
  setup_failure <- FALSE
  extension_calls <- 0L
  testthat::local_mocked_bindings(
    .bt_rjags_extend = function(...){
      extension_calls <<- extension_calls + 1L
      stop(.JAGS_worker_connection_error(simpleError("error reading from connection")))
    },
    .package = "BayesTools"
  )
  expect_warning(retained <- JAGS_extend(fit, autofit_control = control,
    parallel = TRUE, cores = 2, silent = TRUE),
    "returning the last valid fit.*Parallel JAGS worker communication failed.*error reading from connection")
  expect_identical(extension_calls, 1L)
  expect_identical(bt_execution(retained)$end_state, bt_execution(fit)$end_state)
  expect_s3_class(retained, "BayesTools_fit")
})

test_that("runtime clusters start workers with the session's builds and stop once", {

  events <- character()
  contexts <- list()
  cluster_arguments <- list()
  worker_values <- list()
  setup <- function(context){

    contexts[[length(contexts) + 1L]] <<- context
    events <<- c(events, paste(context$phase, context$role))
    invisible(NULL)
  }
  package_failure <- FALSE
  testthat::local_mocked_bindings(
    makePSOCKcluster = function(cores, ...){
      cluster_arguments[[length(cluster_arguments) + 1L]] <<- list(...)
      events <<- c(events, "start")
      as.list(seq_len(cores))
    },
    clusterCall = function(cl, fun, ...){
      events <<- c(events, "initialize")
      expect_identical(environment(fun), baseenv())
      worker_values <<- list(...)
      NULL
    },
    clusterApply = function(cl, x, fun, setup) lapply(x, fun, setup = setup),
    stopCluster = function(cl) events <<- c(events, "stop"),
    .package = "parallel"
  )
  testthat::local_mocked_bindings(
    .JAGS_require_packages = function(required_packages, cl, operation){
      events <<- c(events, paste("packages", paste(required_packages, collapse = "+"), operation))
      if(package_failure) stop("Required packages are not available: 'RoBMA'.", call. = FALSE)
      invisible(NULL)
    },
    .package = "BayesTools"
  )
  withr::local_options(list(
    BayesTools.runtime_test_forwarded = 11,
    BayesTools.runtime_test_overridden = "session"
  ))

  cl <- JAGS_runtime_cluster(3, packages = c("BayesTools", "RoBMA", "RoBMA"),
    runtime_setup = setup,
    options = list(RoBMA.runtime_test = TRUE, BayesTools.runtime_test_overridden = "given"),
    operation = "Parallel zplot density computation")
  expect_identical(cluster_arguments, list(list(rscript_args = "--vanilla")))
  expect_identical(events, c("start", "initialize",
    "packages BayesTools+RoBMA Parallel zplot density computation",
    "start coordinator", rep("start worker", 3L)))
  # workers receive the session's library paths and the options, the given
  # entries taking precedence over the session's BayesTools options
  expect_identical(worker_values[[1L]], .libPaths())
  forwarded <- worker_values[[2L]]
  expect_identical(forwarded[["RoBMA.runtime_test"]], TRUE)
  expect_identical(forwarded[["BayesTools.runtime_test_overridden"]], "given")
  expect_identical(forwarded[["BayesTools.runtime_test_forwarded"]], 11)
  expect_identical(anyDuplicated(names(forwarded)), 0L)
  expect_true(all(startsWith(names(forwarded), "BayesTools.") | names(forwarded) == "RoBMA.runtime_test"))
  expect_identical(vapply(contexts, `[[`, integer(1), "chains"), rep(3L, 4L))
  expect_identical(vapply(contexts[2:4], `[[`, integer(1), "process_chains"), rep(1L, 3L))

  events <- character()
  expect_null(JAGS_runtime_cluster_stop(cl))
  expect_identical(events, c("stop", "finish coordinator"))
  # stopping again has no effect
  events <- character()
  expect_invisible(JAGS_runtime_cluster_stop(cl))
  expect_identical(events, character())

  # a failed start stops the workers without running or finishing the setup
  events <- character()
  package_failure <- TRUE
  expect_error(JAGS_runtime_cluster(2, packages = "RoBMA", runtime_setup = setup),
    "Required packages are not available: 'RoBMA'.", fixed = TRUE)
  expect_identical(events, c("start", "initialize", "packages RoBMA Parallel computation", "stop"))

  # a runtime setup that fails on a worker is finished after the workers stop
  events <- character()
  package_failure <- FALSE
  failing_setup <- function(context){

    events <<- c(events, paste(context$phase, context$role))
    if(context$role == "worker") stop("worker setup failed", call. = FALSE)
    invisible(NULL)
  }
  expect_error(JAGS_runtime_cluster(2, runtime_setup = failing_setup),
    "worker setup failed", fixed = TRUE)
  expect_identical(events, c("start", "initialize",
    "packages BayesTools Parallel computation", "start coordinator",
    "start worker", "stop", "finish coordinator"))
})

test_that("runtime cluster inputs are validated", {

  expect_error(JAGS_runtime_cluster(0), "The 'cores' must be equal or higher than 1.", fixed = TRUE)
  expect_error(JAGS_runtime_cluster(2, packages = NA_character_),
    "The 'packages' argument cannot contain NA/NaN values.", fixed = TRUE)
  expect_error(JAGS_runtime_cluster(2, runtime_setup = list()),
    "'runtime_setup' must be NULL or a function accepting one context argument.", fixed = TRUE)
  for(options in list(list(1), list(a = 1, a = 2), c(a = 1), list(a = 1, 2))){
    expect_error(JAGS_runtime_cluster(2, options = options),
      "'options' must be a list of options with unique names.", fixed = TRUE)
  }
  for(cl in list(list(), structure(list(1L), class = c("SOCKcluster", "cluster")))){
    expect_error(JAGS_runtime_cluster_stop(cl),
      "'cl' must be a cluster created by 'JAGS_runtime_cluster()'.", fixed = TRUE)
  }
  expect_error(JAGS_package_builds(NULL), "The 'packages' argument cannot be NULL.", fixed = TRUE)
  expect_identical(JAGS_package_builds("stats"), .JAGS_package_builds("stats"))
  expect_null(JAGS_package_builds("BayesToolsMissingPackageForTest")[["BayesToolsMissingPackageForTest"]])
})

test_that("runtime cluster workers run without startup files and with the session's settings", {

  # skip only when this machine cannot start PSOCK workers at all; a failure
  # of JAGS_runtime_cluster() itself must fail the test
  probe <- tryCatch(
    parallel::makePSOCKcluster(1L, rscript_args = "--vanilla",
      setup_timeout = 10, timeout = 30),
    error = function(e) e
  )
  if(inherits(probe, "error")){
    skip(paste("PSOCK workers could not be started:", conditionMessage(probe)))
  }
  parallel::stopCluster(probe)

  withr::local_options(list(BayesTools.runtime_test_forwarded = "forwarded"))
  cl <- JAGS_runtime_cluster(2, packages = "stats",
    options = list(BayesTools.runtime_test_given = 5))
  on.exit(JAGS_runtime_cluster_stop(cl), add = TRUE)

  worker <- parallel::clusterCall(cl, function(){
    list(
      paths = .libPaths(),
      forwarded = getOption("BayesTools.runtime_test_forwarded"),
      given = getOption("BayesTools.runtime_test_given"),
      stats = "stats" %in% loadedNamespaces(),
      vanilla = "--vanilla" %in% commandArgs()
    )
  })
  for(values in worker){
    expect_identical(values$paths, .libPaths())
    expect_identical(values$forwarded, "forwarded")
    expect_identical(values$given, 5)
    expect_true(values$stats)
    expect_true(values$vanilla)
  }
  expect_identical(parallel::clusterCall(cl, function() 1L), list(1L, 1L))
})

test_that("runtime reports run in every process that ran chains and keep process positions", {

  message <- "'runtime_report' must be NULL or a function accepting one context argument."
  expect_error(.JAGS_validate_runtime_report(list()), message, fixed = TRUE)
  expect_error(JAGS_fit("model{}", runtime_report = "report"), message, fixed = TRUE)

  cluster <- structure(as.list(seq_len(3L)), class = "runtime_test_cluster")
  applied <- 0L
  testthat::local_mocked_bindings(
    clusterApply = function(cl, x, fun, callback){
      expect_identical(cl, cluster)
      expect_identical(environment(fun), baseenv())
      applied <<- applied + 1L
      lapply(x, fun, callback = callback)
    },
    .package = "parallel"
  )
  expect_null(.JAGS_run_runtime_report(NULL, 4L, cluster))
  expect_identical(applied, 0L)

  contexts <- list()
  callback <- function(context){

    contexts[[length(contexts) + 1L]] <<- context
    if(context$process_id == 2L) NULL else context$process_id
  }
  set.seed(3)
  original_rng <- .Random.seed
  expect_identical(.JAGS_run_runtime_report(callback, 4L), list(1L))
  expect_identical(contexts[[1L]], list(phase = "report", role = "local",
    chains = 4L, processes = 1L, process_id = 1L, process_chains = 4L,
    parallel = FALSE))
  expect_identical(.JAGS_run_runtime_report(callback, 4L, cluster), list(1L, NULL, 3L))
  expect_identical(applied, 1L)
  expect_identical(vapply(contexts[2:4], `[[`, character(1L), "role"), rep("worker", 3L))
  expect_identical(vapply(contexts[2:4], `[[`, character(1L), "phase"), rep("report", 3L))
  expect_identical(vapply(contexts[2:4], `[[`, integer(1L), "process_chains"), c(2L, 1L, 1L))
  expect_identical(.Random.seed, original_rng)

  # warnings and errors of the callback are signalled with their process, an
  # error leaves NULL in place, and the capture wrapper also returns them
  failing <- function(context){

    if(context$process_id == 1L) warning("Counter read was partial.", call. = FALSE)
    if(context$process_id == 2L) stop("Counter read failed.", call. = FALSE)
    context$process_id
  }
  expected_messages <- c("Runtime report in worker 1: Counter read was partial.",
    "Runtime report in worker 2: Counter read failed.")
  messages <- character()
  captured <- withCallingHandlers(.JAGS_capture_runtime_report(failing, 3L, cluster),
    warning = function(condition){
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleWarning")
    })
  expect_identical(captured, list(values = list(1L, NULL, 3L), warnings = expected_messages))
  expect_identical(messages, expected_messages)
  expect_warning(value <- .JAGS_run_runtime_report(function(context){
    stop("Counter read failed.", call. = FALSE)
  }, 1L), "Runtime report in the local process: Counter read failed.", fixed = TRUE)
  expect_identical(value, list(NULL))

  # a failed transport leaves NULL for every process, with one warning
  testthat::local_mocked_bindings(
    clusterApply = function(cl, x, fun, callback) stop("error reading from connection", call. = FALSE),
    .package = "parallel"
  )
  expect_warning(value <- .JAGS_run_runtime_report(callback, 4L, cluster),
    "Runtime report could not be completed: error reading from connection", fixed = TRUE)
  expect_identical(value, list(NULL, NULL, NULL))

  # the stored report: the kept runs, or NULL when no process reported a value
  expect_null(.JAGS_runtime_report_value(list()))
  expect_null(.JAGS_runtime_report_value(list(list(NULL), list(NULL, NULL))))
  runs <- list(list(NULL), list(NULL, 2L))
  expect_identical(.JAGS_runtime_report_value(runs), runs)
})

test_that("runtime reports reach real worker processes", {

  # skip only when this machine cannot start PSOCK workers at all; a failure
  # of JAGS_runtime_cluster() itself must fail the test
  probe <- tryCatch(
    parallel::makePSOCKcluster(1L, rscript_args = "--vanilla",
      setup_timeout = 10, timeout = 30),
    error = function(e) e
  )
  if(inherits(probe, "error")){
    skip(paste("PSOCK workers could not be started:", conditionMessage(probe)))
  }
  parallel::stopCluster(probe)

  cl <- JAGS_runtime_cluster(2, packages = "stats")
  on.exit(JAGS_runtime_cluster_stop(cl), add = TRUE)
  report <- function(context){

    list(pid = Sys.getpid(), process_id = context$process_id, role = context$role)
  }
  environment(report) <- baseenv()
  values <- .JAGS_run_runtime_report(report, chains = 2L, cl = cl)
  expect_length(values, 2L)
  pids <- vapply(values, `[[`, integer(1L), "pid")
  expect_identical(anyDuplicated(pids), 0L)
  expect_false(Sys.getpid() %in% pids)
  expect_identical(vapply(values, `[[`, integer(1L), "process_id"), 1:2)
  expect_identical(vapply(values, `[[`, character(1L), "role"), rep("worker", 2L))
})

test_that("the JAGS thread control changes nothing when the JAGS library is absent", {

  missing <- "BayesTools-test-missing-library.dll"
  expect_identical(.bt_jags_threads(libraries = missing), NA_integer_)
  expect_identical(.bt_jags_threads(1L, libraries = missing), NA_integer_)
  expect_identical(.bt_jags_threads(1L, libraries = c(NA_character_, missing)), NA_integer_)
  expect_error(.bt_jags_threads(0L), "'threads' must be NA or a positive integer.", fixed = TRUE)
  for(invalid in list(1.9, c(2L, 0L), integer(0), "1", NULL)){
    expect_error(.bt_jags_threads(invalid), "'threads' must be one integer.", fixed = TRUE)
  }
  if(.Platform$OS.type != "windows"){
    expect_identical(.bt_jags_threads(), NA_integer_)
    expect_identical(.bt_jags_threads(1L), NA_integer_)
  }

  # without a thread control the helper evaluates its expression and sets nothing
  calls <- list()
  testthat::local_mocked_bindings(.bt_jags_threads = function(threads = NA_integer_, libraries = .bt_jags_libraries){
    calls[[length(calls) + 1L]] <<- threads
    NA_integer_
  })
  expect_identical(.bt_with_single_threaded_jags("value"), "value")
  expect_identical(calls, list(NA_integer_))
})

test_that("an interrupt right after the count is set leaves the previous count", {

  count <- 3L
  testthat::local_mocked_bindings(.bt_jags_threads = function(threads = NA_integer_, libraries = .bt_jags_libraries){
    previous <- count
    if(!is.na(threads)) count <<- threads
    if(identical(threads, 1L)) rlang::interrupt()
    previous
  })
  tryCatch(.bt_with_single_threaded_jags(NULL), interrupt = function(condition) NULL)
  expect_identical(count, 3L)
})

test_that("JAGS runs its linear algebra on one thread and the previous count returns", {

  original <- .bt_jags_threads()
  skip_if(is.na(original), "The loaded JAGS library exports no OpenMP thread control (only its Windows build does).")
  withr::defer(.bt_jags_threads(original))

  missing <- "BayesTools-test-missing-library.dll"
  expect_identical(.bt_jags_threads(3L), original)
  expect_identical(.bt_jags_threads(1L, libraries = missing), NA_integer_)
  expect_identical(.bt_jags_threads(), 3L)
  expect_identical(.bt_jags_threads(libraries = c(missing, .bt_jags_libraries)), 3L)
  # a loaded library without the thread controls, and rejected counts, change nothing
  expect_identical(.bt_jags_threads(1L, libraries = "R.dll"), NA_integer_)
  for(invalid in list(1.9, c(2L, 0L), integer(0), 0L)){
    expect_error(.bt_jags_threads(invalid))
  }
  expect_identical(.bt_jags_threads(), 3L)

  expect_identical(.bt_with_single_threaded_jags(.bt_jags_threads()), 1L)
  expect_identical(.bt_jags_threads(), 3L)
  expect_identical(.bt_with_single_threaded_jags(.bt_with_single_threaded_jags(.bt_jags_threads())), 1L)
  expect_identical(.bt_jags_threads(), 3L)
  expect_error(.bt_with_single_threaded_jags(stop("sampler failed")), "sampler failed", fixed = TRUE)
  expect_identical(.bt_jags_threads(), 3L)
  tryCatch(.bt_with_single_threaded_jags(rlang::interrupt()), interrupt = function(condition) NULL)
  expect_identical(.bt_jags_threads(), 3L)

  # a serial chain group
  testthat::local_mocked_bindings(.bt_rjags_group = function(...) list(threads = .bt_jags_threads()))
  out <- .bt_rjags_run(model = "", data = list(), inits = list(1L, 2L), monitor = "mu", adapt = 100L,
    burnin = 100L, sample = 100L, thin = 1L, cl = NULL, silent = TRUE)
  expect_identical(out$threads, 1L)
  expect_identical(.bt_jags_threads(), 3L)

  # a step of a PSOCK worker, also a failing one
  expect_identical(.bt_rjags_worker(NULL, function(input) .bt_jags_threads())$value, 1L)
  expect_identical(.bt_jags_threads(), 3L)
  expect_s3_class(.bt_rjags_worker(NULL, function(input) stop("worker failed"))$value, "error")
  expect_identical(.bt_jags_threads(), 3L)

  # the generator of a BUGS data block
  compiled <- NULL
  testthat::local_mocked_bindings(jags.model = function(...){
    compiled <<- .bt_jags_threads()
    list(data = function() list(x2 = 2))
  }, .package = "rjags")
  prepared <- .bt_rjags_realize_data("data{\n  x2 <- 2 * x\n}\nmodel{\n  y ~ dnorm(x2, 1)\n}",
    list(x = 1, y = 0.5), 1L, "y")
  expect_identical(compiled, 1L)
  expect_identical(prepared$data$x2, 2)
  expect_identical(.bt_jags_threads(), 3L)
})
