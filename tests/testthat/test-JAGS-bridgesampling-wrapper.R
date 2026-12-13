skip_if_not_test_profile("unit")

test_that("bridge callbacks reject undefined priors and retain zero density outside support", {

  posterior <- coda::mcmc(cbind(mu = seq(-.5, .5, length.out = 20),
    auxiliary = c(seq(2, 20, 2), seq(1, 19, 2))))
  proposal <- NA_real_
  callback_value <- NULL
  random_prior <- NULL
  testthat::local_mocked_bindings(
    bridge_sampler = function(...){
      arguments <- list(...)
      samples <- arguments$samples[1L, ]
      samples[["mu"]] <- proposal
      if(!is.null(random_prior)){
        arguments$bridge_formula_random_prior_evaluator <- random_prior
      }
      callback_names <- c(
        "data", "bridge_prior_evaluator", "bridge_formula_prior_evaluator",
        "bridge_formula_random_prior_evaluator", "bridge_formula_parameter_evaluator",
        "add_parameters", "fixed_random_latent", "bridge_context", "bridge_context_evaluator"
      )
      callback_value <<- do.call(
        arguments$log_posterior,
        c(list(samples.row = samples), arguments[callback_names])
      )
      structure(list(logml = 0, niter = 1L, mcse_logml = 0, method = "normal"), class = "bridge")
    },
    .package = "bridgesampling"
  )
  for(with_auxiliary in c(FALSE, TRUE)){
    arguments <- list(
      fit = posterior,
      log_posterior = function(parameters, data) 0,
      data = list(),
      prior_list = list(mu = prior("normal", list(0, 1), list(-1, 1)))
    )
    if(with_auxiliary){
      arguments$add_parameters <- "auxiliary"
      arguments$add_bounds <- list(lb = c(auxiliary = -Inf), ub = c(auxiliary = Inf))
    }
    for(invalid in c(NA_real_, NaN)){
      proposal <- invalid
      expect_error(
        do.call(JAGS_bridgesampling, arguments),
        "Bridge log prior evaluated to NA or NaN. Check the prior specification and monitored posterior samples.",
        fixed = TRUE
      )
    }
    proposal <- 2
    do.call(JAGS_bridgesampling, arguments)
    expect_identical(callback_value, -Inf)
  }

  formula_output <- JAGS_formula(
    ~ 1 + diag(1 | id), "mu", data.frame(id = factor(c("a", "b"))),
    list(intercept = prior("point", list(0))),
    prior_random = prior_random(id = random_block(sd = prior("point", list(1))))
  )
  testthat::local_mocked_bindings(
    .bt_JAGS_bridge_compile_random_effect_lkj_prior = function(...) function(samples) NaN,
    .package = "BayesTools"
  )
  compiled_random <- BayesTools:::.bt_JAGS_bridge_compile_formula_random_prior_evaluator(
    list(mu = formula_output$formula_design)
  )
  random_term <- formula_output$formula_design$random_effects[[1L]]
  latent_names <- as.vector(BayesTools:::.bt_random_effect_latent_names(
    random_term, random_term$n_groups, random_term$n_columns
  ))
  latent_samples <- stats::setNames(rep(0, length(latent_names)), latent_names)
  random_prior <- list(
    log_prior = function(samples) compiled_random$log_prior(latent_samples),
    uses_posterior_row = FALSE
  )
  proposal <- .2
  expect_error(
    do.call(JAGS_bridgesampling, arguments),
    "Bridge log prior evaluated to NA or NaN. Check the prior specification and monitored posterior samples.",
    fixed = TRUE
  )
})

test_that("bridge chain metadata preserves owned fit conversion errors", {

  testthat::local_mocked_bindings(
    as.mcmc.list = function(...) stop("Malformed fit chains.", call. = FALSE),
    .package = "coda"
  )
  expect_error(
    BayesTools:::.bt_JAGS_bridge_chain_metadata(
      structure(list(), class = c("bt_sampling_transaction", "BayesTools_fit")), matrix(1, nrow = 2)
    ),
    "Malformed fit chains.", fixed = TRUE
  )
})

.mock_bridge_sampler <- function(...){

  arguments <- list(...)
  repetitions <- arguments[["repetitions"]]
  if(is.null(repetitions)){
    repetitions <- 1L
  }
  maxiter <- arguments[["maxiter"]]
  niter <- if(maxiter <= 1L){
    c(2L, rep.int(1L, repetitions - 1L))
  }else{
    rep.int(7L, repetitions)
  }

  structure(
    list(
      logml = seq_len(repetitions),
      niter = niter,
      mcse_logml = rep.int(0.05, repetitions),
      method = "normal"
    ),
    class = "bridge_list"
  )
}

test_that("JAGS_bridgesampling aggregates repeated bridge estimates explicitly", {

  testthat::local_mocked_bindings(
    bridge_sampler = .mock_bridge_sampler,
    .package = "bridgesampling"
  )
  posterior <- coda::as.mcmc(matrix(
    seq_len(20),
    ncol = 1,
    dimnames = list(NULL, "mu")
  ))
  prior_list <- list(mu = prior("normal", list(0, 1)))

  result <- JAGS_bridgesampling(
    fit = posterior,
    log_posterior = function(parameters, data) 0,
    data = list(),
    prior_list = prior_list,
    repetitions = 2,
    maxiter = 1000
  )

  expect_s3_class(result, "BayesTools_marglik")
  expect_identical(result[["scale"]], "natural_log")
  expect_equal(result[["logml"]], 1.5)
  expect_identical(result[["aggregation"]][["rule"]], "median_finite_logml")
  expect_identical(result[["aggregation"]][["n_included"]], 2L)
  expect_identical(result[["aggregation"]][["n_failed"]], 0L)
  expect_identical(result[["repetitions"]][["logml"]], c(1, 2))
  expect_identical(result[["repetitions"]][["niter"]], c(7, 7))
  expect_identical(result[["repetitions"]][["mcse"]], c(0.05, 0.05))
  expect_true(all(result[["repetitions"]][["success"]]))
  expect_true(all(result[["repetitions"]][["within_maxiter"]]))
  expect_identical(result[["repetitions"]][["method"]], c("normal", "normal"))
  expect_identical(result[["repetitions"]][["n_chains"]], c(1L, 1L))
  expect_identical(result[["repetitions"]][["n_draws"]], c(20L, 20L))
  expect_s3_class(result[["diagnostics"]][["upstream"]], "bridge_list")
})

test_that("JAGS_bridgesampling forwards bridge controls and the use_neff default", {

  seen <- new.env(parent = emptyenv())
  bridge_sampler <- function(...){
    arguments <- list(...)
    seen$controls <- arguments[c(
      "cores", "repetitions", "method", "maxiter", "silent", "use_neff"
    )]
    .mock_bridge_sampler(...)
  }
  testthat::local_mocked_bindings(
    bridge_sampler = bridge_sampler,
    .package = "bridgesampling"
  )
  posterior <- coda::as.mcmc(matrix(
    seq_len(20),
    ncol = 1,
    dimnames = list(NULL, "mu")
  ))

  JAGS_bridgesampling(
    fit = posterior,
    log_posterior = function(parameters, data) 0,
    data = list(),
    prior_list = list(mu = prior("normal", list(0, 1))),
    cores       = 3L,
    repetitions = 4L,
    method      = "warp3",
    maxiter     = 2500L,
    silent      = FALSE
  )

  expect_identical(
    seen$controls,
    list(
      cores       = 3L,
      repetitions = 4L,
      method      = "warp3",
      maxiter     = 2500L,
      silent      = FALSE,
      use_neff    = TRUE
    )
  )
})

test_that("JAGS_bridgesampling passes use_neff as the logical flag upstream defines", {

  # bridgesampling::bridge_sampler() branches on `if (use_neff)` and computes
  # the ESS itself. Anything but a logical scalar is either silently ignored
  # (length 1) or aborts the sampler with "the condition has length > 1".
  seen <- new.env(parent = emptyenv())
  bridge_sampler <- function(...){
    arguments <- list(...)
    seen$use_neff <- arguments[["use_neff"]]
    .mock_bridge_sampler(...)
  }
  testthat::local_mocked_bindings(
    bridge_sampler = bridge_sampler,
    .package = "bridgesampling"
  )

  chain1 <- coda::mcmc(matrix(
    c(rnorm(20, 0, 1), rnorm(20, 0.1, 1)),
    ncol = 2,
    dimnames = list(NULL, c("mu", "sigma"))
  ))
  chain2 <- coda::mcmc(matrix(
    c(rnorm(20, 0, 1), rnorm(20, 0.1, 1)),
    ncol = 2,
    dimnames = list(NULL, c("mu", "sigma"))
  ))
  posterior <- coda::mcmc.list(chain1, chain2)

  JAGS_bridgesampling(
    fit = posterior,
    log_posterior = function(parameters, data) 0,
    data = list(),
    prior_list = list(
      mu = prior("normal", list(0, 1)),
      sigma = prior("normal", list(0, 1))
    )
  )

  expect_true(is.logical(seen$use_neff))
  expect_length(seen$use_neff, 1L)
  expect_false(is.na(seen$use_neff))
})


test_that("JAGS_bridgesampling drives the real upstream sampler on multiple chains", {

  # Deliberately NOT mocked: every argument this wrapper forwards has to be
  # one bridgesampling::bridge_sampler() actually accepts. A mocked sampler
  # cannot catch a forwarded value that upstream rejects.
  set.seed(1)
  make_chain <- function() coda::mcmc(matrix(
    c(rnorm(400), rnorm(400)),
    ncol = 2,
    dimnames = list(NULL, c("mu", "sigma"))
  ))
  posterior <- coda::mcmc.list(make_chain(), make_chain(), make_chain())

  arguments <- list(
    fit = posterior,
    log_posterior = function(parameters, data) 0,
    data = list(),
    prior_list = list(
      mu = prior("normal", list(0, 1)),
      sigma = prior("normal", list(0, 1))
    ),
    seed = 1
  )
  result <- do.call(JAGS_bridgesampling, arguments)

  # The target (two standard-normal priors, zero likelihood) is normalized, so
  # its log marginal likelihood is exactly 0: the estimate has to agree with 0
  # within its reported Monte Carlo error.
  expect_s3_class(result, "BayesTools_marglik")
  expect_true(is.finite(result[["logml"]]))
  expect_true(is.finite(result[["repetitions"]][["mcse"]]))
  expect_lt(abs(result[["logml"]]), 4 * result[["repetitions"]][["mcse"]])
  expect_identical(result[["diagnostics"]][["chains"]][["count"]], 3L)

  explicit <- do.call(JAGS_bridgesampling, c(arguments, list(use_neff = FALSE)))
  expect_s3_class(explicit, "BayesTools_marglik")
  expect_true(is.finite(explicit[["logml"]]))
  expect_true(is.finite(explicit[["repetitions"]][["mcse"]]))
  expect_lt(abs(explicit[["logml"]]), 4 * explicit[["repetitions"]][["mcse"]])
  expect_identical(explicit[["diagnostics"]][["chains"]][["count"]], 3L)

  # A fit of the runjags package (documented input of 0.4.0) is read through
  # the chains it stores in 'mcmc', without runjags: the result is that of the
  # chains themselves.
  runjags_arguments <- arguments
  runjags_arguments[["fit"]] <- structure(list(mcmc = posterior, burnin = 1000, sample = 400), class = "runjags")
  from_runjags <- do.call(JAGS_bridgesampling, runjags_arguments)
  expect_identical(from_runjags[["logml"]], result[["logml"]])
  expect_identical(from_runjags[["diagnostics"]][["chains"]], result[["diagnostics"]][["chains"]])
  # the fit itself stays the source of the priors it declares
  declared <- runjags_arguments
  attr(declared[["fit"]], "prior_list") <- arguments[["prior_list"]]
  declared[["prior_list"]] <- NULL
  expect_identical(do.call(JAGS_bridgesampling, declared)[["logml"]], result[["logml"]])
  # only runjags can add the variables of a stored 'mutate' function
  runjags_arguments[["fit"]] <- structure(
    list(mcmc = posterior, summary.pars = list(mutate = function(x) x)), class = "runjags")
  expect_error(
    do.call(JAGS_bridgesampling, runjags_arguments),
    paste0("The 'runjags' fit stores a 'mutate' function, whose variables only runjags can add. ",
           "Pass its draws, 'coda::as.mcmc.list(fit)' with runjags loaded, instead of the fit, ",
           "and priors declared on the fit as 'prior_list'."),
    fixed = TRUE
  )
  runjags_arguments[["fit"]] <- structure(list(), class = "runjags")
  expect_error(
    do.call(JAGS_bridgesampling, runjags_arguments),
    "The 'runjags' fit stores no posterior draws in its 'mcmc' element.", fixed = TRUE
  )
})

test_that("JAGS_bridgesampling restores the caller's random-number state on the sampler route", {

  # The sampler is mocked to consume the stream; the seed argument must make
  # its draws reproducible and leave .Random.seed and RNGkind() untouched.
  seen <- new.env(parent = emptyenv())
  seen$draws <- numeric()
  bridge_sampler <- function(...){
    seen$draws <- c(seen$draws, stats::runif(1))
    .mock_bridge_sampler(...)
  }
  testthat::local_mocked_bindings(
    bridge_sampler = bridge_sampler,
    .package = "bridgesampling"
  )
  posterior <- coda::as.mcmc(matrix(
    seq_len(20),
    ncol = 1,
    dimnames = list(NULL, "mu")
  ))
  call_bridge <- function(seed){
    JAGS_bridgesampling(
      fit = posterior,
      log_posterior = function(parameters, data) 0,
      data = list(),
      prior_list = list(mu = prior("normal", list(0, 1))),
      seed = seed
    )
  }

  set.seed(77)
  seed_before <- .Random.seed
  kind_before <- RNGkind()
  call_bridge(5)
  expect_identical(.Random.seed, seed_before)
  expect_identical(RNGkind(), kind_before)
  call_bridge(5)
  expect_identical(.Random.seed, seed_before)
  expect_identical(seen$draws[[1L]], seen$draws[[2L]])
})

test_that("print.BayesTools_marglik reports a successful sampler result", {

  testthat::local_mocked_bindings(
    bridge_sampler = .mock_bridge_sampler,
    .package = "bridgesampling"
  )
  output <- capture.output(
    result <- print(JAGS_bridgesampling(
      fit = coda::as.mcmc(matrix(seq_len(20), ncol = 1, dimnames = list(NULL, "mu"))),
      log_posterior = function(parameters, data) 0,
      data = list(),
      prior_list = list(mu = prior("normal", list(0, 1))),
      repetitions = 2L
    ))
  )
  expect_identical(output[[1L]], "BayesTools marginal-likelihood result")
  expect_identical(output[[2L]], paste0("  logml (natural log): ", format(result[["logml"]])))
  expect_identical(output[[3L]], "  aggregation: median_finite_logml")
  expect_identical(output[[4L]], "  repetitions: 2 included, 0 failed")
  expect_length(output, 4L)
})

test_that("a result of one sampler repetition prints as the bridge result of 0.3.0", {

  # the text of bridgesampling's print of a 'bridge' object, as 0.3.0 printed
  # a JAGS_bridgesampling() result
  upstream <- structure(
    list(logml = -27.228432, niter = 6L, method = "normal", repetitions = 1, mcse_logml = .01),
    class = "bridge"
  )
  release_text <- c(
    "Bridge sampling estimate of the log marginal likelihood: -27.22843",
    "Estimate obtained in 6 iteration(s) via method \"normal\"."
  )
  testthat::local_mocked_bindings(
    bridge_sampler = function(...) upstream,
    .package = "bridgesampling"
  )
  posterior <- coda::as.mcmc(matrix(seq_len(20), ncol = 1, dimnames = list(NULL, "mu")))
  call_bridge <- function(...){
    JAGS_bridgesampling(
      fit = posterior, log_posterior = function(parameters, data) 0, data = list(),
      prior_list = list(mu = prior("normal", list(0, 1))), ...
    )
  }
  result <- call_bridge()
  printed <- capture.output(returned <- print(result))
  expect_identical(printed, release_text)
  expect_identical(printed, capture.output(print(upstream)))
  expect_identical(returned, result)

  # a known excess of the iteration limit (a condition added since 0.3.0) adds one line
  expect_warning(limited <- call_bridge(maxiter = 5L), class = "BayesTools_marglik_iteration_limit")
  expect_true(limited[["iteration_limit_exceeded"]])
  expect_identical(capture.output(print(limited)), c(
    release_text,
    "  iteration counts exceeded 'maxiter'; inspect 'repetitions' and 'diagnostics' (counts may include upstream retries)"
  ))

  # failed, manual, exact and repeated results have no bridge print and keep the summary
  expect_identical(capture.output(print(bridgesampling_object(NA)))[[1L]], "BayesTools marginal-likelihood result")
  expect_identical(capture.output(print(bridgesampling_object(-10)))[[1L]], "BayesTools marginal-likelihood result")
  testthat::local_mocked_bindings(
    bridge_sampler = .mock_bridge_sampler,
    .package = "bridgesampling"
  )
  expect_identical(capture.output(print(call_bridge(repetitions = 2L)))[[1L]], "BayesTools marginal-likelihood result")

})

test_that("stored marglik results use their bridge methods in a new session", {

  skip_on_cran()
  skip_if_not_installed("bridgesampling")
  rscript <- file.path(R.home("bin"), if(.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  skip_if_not(file.exists(rscript), "Rscript is unavailable.")

  set.seed(1)
  make_chain <- function() coda::mcmc(matrix(
    c(rnorm(400), rnorm(400)), ncol = 2, dimnames = list(NULL, c("mu", "sigma"))
  ))
  posterior  <- coda::mcmc.list(make_chain(), make_chain())
  prior_list <- list(mu = prior("normal", list(0, 1)), sigma = prior("normal", list(0, 1)))
  single   <- JAGS_bridgesampling(posterior, function(parameters, data) 0, list(), prior_list, seed = 1)
  repeated <- JAGS_bridgesampling(posterior, function(parameters, data) 0, list(), prior_list, repetitions = 2L, seed = 1)

  # the new session loads BayesTools with library(), as a user's session does: load_all() loads bridgesampling
  # itself, so a load_all() host uses its installed copy when that is the same version
  host_path    <- normalizePath(getNamespaceInfo(asNamespace("BayesTools"), "path"), winslash = "/", mustWork = TRUE)
  installed    <- find.package("BayesTools", lib.loc = .libPaths(), quiet = TRUE)
  library_path <- if(file.exists(file.path(host_path, "Meta", "package.rds"))) host_path else installed[1L]
  skip_if(is.na(library_path), "No installed BayesTools is available to the new session.")
  library_version <- read.dcf(file.path(library_path, "DESCRIPTION"), fields = "Version")[[1L]]
  skip_if(!identical(library_version, as.character(getNamespaceVersion("BayesTools"))),
          "The installed BayesTools differs from the loaded source tree.")

  script_file <- tempfile(fileext = ".R")
  on.exit(unlink(script_file), add = TRUE)
  writeLines(c(
    paste0(".libPaths(", paste(deparse(.libPaths()), collapse = ""), ")"),
    paste0("suppressMessages(library(BayesTools, lib.loc = ", deparse(dirname(library_path)), "))"),
    "arguments <- commandArgs(trailingOnly = TRUE)",
    "x <- readRDS(arguments[[1L]])",
    "cat('LOADED:', isNamespaceLoaded('bridgesampling'), '\\n')",
    "if(identical(arguments[[2L]], 'summary')) print(summary(x)) else print(x)"
  ), script_file)

  # the first call on a stored result in a new session: bridgesampling is not loaded yet
  first_call_in_new_session <- function(result, call){
    result_file <- tempfile(fileext = ".rds")
    on.exit(unlink(result_file), add = TRUE)
    saveRDS(result, result_file)
    output <- suppressWarnings(system2(rscript, c("--vanilla", shQuote(script_file), shQuote(result_file), call), stdout = TRUE, stderr = TRUE))
    # a session that fails before its first call (it cannot start or load BayesTools) skips;
    # a failure after that line is a failure of the code under test
    loaded <- grep("^LOADED:", output)
    skip_if(length(loaded) == 0L, paste("The new session failed before its first call:", paste(utils::tail(output, 3L), collapse = " ")))
    expect_null(attr(output, "status"), info = paste(utils::tail(output, 3L), collapse = " "))
    expect_identical(trimws(output[[loaded[[1L]]]]), "LOADED: FALSE")
    trimws(output[-seq_len(loaded[[1L]])])
  }

  # summary() reads the bridge summary of the stored sampler result
  expect_identical(
    first_call_in_new_session(single, "summary"),
    trimws(capture.output(print(summary(single[["diagnostics"]][["upstream"]]))))
  )
  expect_identical(
    first_call_in_new_session(repeated, "summary"),
    trimws(capture.output(print(summary(repeated[["diagnostics"]][["upstream"]]))))
  )

  # print() of a single repetition is the print of the bridge result of 0.3.0
  printed <- first_call_in_new_session(single, "print")
  expect_identical(printed, trimws(capture.output(print(single[["diagnostics"]][["upstream"]]))))
  expect_match(printed[[1L]], "^Bridge sampling estimate of the log marginal likelihood: ")
  expect_match(printed[[2L]], "^Estimate obtained in [0-9]+ iteration\\(s\\) via method \"normal\"\\.$")
})

test_that("the print of a real single-repetition result is the print of its upstream bridge object", {

  # (not mocked: the upstream sampler is the real one)
  set.seed(1)
  chain <- function() coda::mcmc(matrix(
    c(rnorm(400), rnorm(400)), ncol = 2, dimnames = list(NULL, c("mu", "sigma"))
  ))
  real <- JAGS_bridgesampling(
    fit = coda::mcmc.list(chain(), chain()), log_posterior = function(parameters, data) 0, data = list(),
    prior_list = list(mu = prior("normal", list(0, 1)), sigma = prior("normal", list(0, 1))), seed = 1
  )
  expect_identical(capture.output(print(real)), capture.output(print(real[["diagnostics"]][["upstream"]])))
  expect_match(capture.output(print(real))[[1L]], "^Bridge sampling estimate of the log marginal likelihood: ")
})

test_that("JAGS_bridgesampling seeds bridge proposal draws explicitly", {

  seen <- new.env(parent = emptyenv())
  seen$draws <- numeric()
  bridge_sampler <- function(...){
    seen$draws <- c(seen$draws, stats::runif(1))
    .mock_bridge_sampler(...)
  }
  testthat::local_mocked_bindings(
    bridge_sampler = bridge_sampler,
    .package = "bridgesampling"
  )
  posterior <- coda::as.mcmc(matrix(
    seq_len(20),
    ncol = 1,
    dimnames = list(NULL, "mu")
  ))
  call_bridge <- function(seed){
    JAGS_bridgesampling(
      fit = posterior,
      log_posterior = function(parameters, data) 0,
      data = list(),
      prior_list = list(mu = prior("normal", list(0, 1))),
      seed = seed
    )
  }

  call_bridge(11)
  invisible(stats::runif(10))
  call_bridge(11)

  expect_identical(seen$draws[[1L]], seen$draws[[2L]])
  expect_error(
    call_bridge(1.5),
    "The 'seed' argument must be an integer vector.",
    fixed = TRUE
  )
})

test_that("JAGS_bridgesampling checks repeated iteration limits collectively", {

  testthat::local_mocked_bindings(
    bridge_sampler = .mock_bridge_sampler,
    .package = "bridgesampling"
  )
  posterior <- coda::as.mcmc(matrix(
    seq_len(20),
    ncol = 1,
    dimnames = list(NULL, "mu")
  ))
  prior_list <- list(mu = prior("normal", list(0, 1)))

  expect_warning(result <- JAGS_bridgesampling(
    fit = posterior,
    log_posterior = function(parameters, data) 0,
    data = list(),
    prior_list = prior_list,
    repetitions = 2,
    maxiter = 1
  ), class = "BayesTools_marglik_iteration_limit")

  expect_s3_class(result, "BayesTools_marglik")
  expect_true(any(!result[["repetitions"]][["within_maxiter"]]))
  expect_false(result[["repetitions"]][["success"]][[1L]])
  expect_identical(
    result[["repetitions"]][["warning"]][[1L]],
    paste0(
      "The bridge-sampling iteration count exceeded 'maxiter' = 1. ",
      "Iteration counts may include upstream retries."
    )
  )
})

test_that("JAGS_bridgesampling validates the log-posterior callback eagerly", {

  expect_error(
    JAGS_bridgesampling(
      fit = NULL,
      log_posterior = 1
    ),
    "'log_posterior' must be a function.",
    fixed = TRUE
  )
})

test_that("priors with parameter expressions are refused by name before the bridge", {

  set.seed(1)
  draws <- coda::mcmc(cbind(x = stats::rnorm(40), x_sigma = stats::rgamma(40, 2), aux = stats::rnorm(40)))
  never <- function(parameters, data) stop("The callback was evaluated.")
  expression_normal <- prior("normal", list(0, expression(x_sigma)))
  sigma <- prior("invgamma", list(1/2, 1/2))
  cases <- list(
    list(prior_list = list(x = expression_normal, x_sigma = sigma)),
    list(prior_list = list(x = prior_mixture(list(expression_normal, prior("cauchy", list(0, 1))),
      is_null = c(TRUE, FALSE)), x_sigma = sigma)),
    list(prior_list = list(x = prior_spike_and_slab(expression_normal), x_sigma = sigma)),
    list(prior_list = list(x = expression_normal, x_sigma = sigma), add_parameters = "aux",
      add_bounds = list(lb = c(aux = -Inf), ub = c(aux = Inf))),
    # every prior a point: the exact zero-dimensional evaluation
    list(prior_list = list(x_sigma = prior("point", list(1)), x = prior("point", list(location = expression(x_sigma)))))
  )
  conditions <- lapply(cases, function(case){
    tryCatch(do.call(JAGS_bridgesampling, c(list(fit = draws, log_posterior = never), case)), error = identity)
  })
  expect_identical(unique(lapply(conditions, class)),
    list(c("BayesTools_marglik_prior_expression", "BayesTools_marglik_input", "error", "condition")))
  expect_identical(unique(lapply(conditions, `[[`, "parameters")), list(stats::setNames("x", "")))
  expect_identical(unique(vapply(conditions, conditionMessage, character(1))),
    "Bridge sampling is unavailable for priors with parameter expressions: 'x'.")
  expect_null(conditions[[1L]]$call)

  # several priors are named in their declaration order
  condition <- tryCatch(JAGS_bridgesampling(draws, never, prior_list = list(
    x = expression_normal, x_sigma = prior("gamma", list(2, expression(aux))), aux = sigma)), error = identity)
  expect_identical(condition$parameters, stats::setNames(c("x", "x_sigma"), c("", "")))
  expect_identical(conditionMessage(condition),
    "Bridge sampling is unavailable for priors with parameter expressions: 'x', 'x_sigma'.")

  # the refusal does not replace the input errors of the call (as BayesTools
  # 0.5.0.9034 reported them for these calls)
  input_errors <- list(
    list(call = list(prior_list = list(x_sigma = sigma, expression_normal)),
         message = "The 'prior_list' argument must be a fully named list."),
    list(call = list(prior_list = list(x_sigma = sigma, x_sigma = expression_normal)),
         message = "The 'prior_list' argument must not contain duplicate names ('x_sigma')."),
    list(call = list(prior_list = list(x = expression_normal, x_sigma = sigma), add_parameters = "unmonitored"),
         message = "'add_bounds' must be a list."),
    list(call = list(prior_list = list(x = expression_normal, x_sigma = sigma), fit = "bad"),
         message = "the method is not implemented for this output")
  )
  for(input_error in input_errors){
    condition <- tryCatch(do.call(JAGS_bridgesampling, utils::modifyList(
      list(fit = draws, log_posterior = never), input_error$call)), error = identity)
    expect_identical(class(condition), c("simpleError", "error", "condition"))
    expect_identical(conditionMessage(condition), input_error$message)
  }
})

test_that("JAGS_bridgesampling_posterior refuses priors with parameter expressions by name", {

  set.seed(1)
  posterior <- cbind(x = stats::rnorm(40), x_sigma = stats::rgamma(40, 2), aux = stats::rnorm(40))
  expression_normal <- prior("normal", list(0, expression(x_sigma)))
  sigma <- prior("invgamma", list(1/2, 1/2))
  expected_class <- c("BayesTools_marglik_prior_expression", "BayesTools_marglik_input", "error", "condition")
  cases <- list(
    list(prior_list = list(x = expression_normal, x_sigma = sigma)),
    list(prior_list = list(x = prior_mixture(list(expression_normal, prior("cauchy", list(0, 1))),
      is_null = c(TRUE, FALSE)), x_sigma = sigma)),
    list(prior_list = list(x = prior_spike_and_slab(expression_normal), x_sigma = sigma)),
    list(prior_list = list(x = expression_normal, x_sigma = sigma), add_parameters = "aux",
      add_bounds = list(lb = c(aux = -Inf), ub = c(aux = Inf))),
    list(prior_list = list(x_sigma = prior("point", list(1)), x = prior("point", list(location = expression(x_sigma)))))
  )
  conditions <- lapply(cases, function(case){
    tryCatch(do.call(JAGS_bridgesampling_posterior, c(list(posterior = posterior), case)), error = identity)
  })
  expect_identical(unique(lapply(conditions, class)), list(expected_class))
  expect_identical(unique(lapply(conditions, `[[`, "parameters")), list(stats::setNames("x", "")))
  expect_identical(unique(vapply(conditions, conditionMessage, character(1))),
    "Bridge sampling is unavailable for priors with parameter expressions: 'x'.")
  expect_null(conditions[[1L]]$call)

  # several priors are named in their declaration order
  condition <- tryCatch(JAGS_bridgesampling_posterior(posterior, list(
    x = expression_normal, x_sigma = prior("gamma", list(2, expression(aux))), aux = sigma)), error = identity)
  expect_identical(class(condition), expected_class)
  expect_identical(condition$parameters, stats::setNames(c("x", "x_sigma"), c("", "")))

  # the checks of the arguments' types and shapes come first
  input_errors <- list(
    list(call = list(posterior = as.data.frame(posterior), prior_list = cases[[1L]]$prior_list),
         message = "'posterior' must be a matrix"),
    list(call = list(posterior = posterior, prior_list = c(cases[[1L]]$prior_list, list(aux = 1))),
         message = "'prior_list' must be a list of priors."),
    list(call = list(posterior = posterior, prior_list = cases[[1L]]$prior_list, add_parameters = 1),
         message = "'add_parameters' must be a character vector."),
    list(call = list(posterior = posterior, prior_list = cases[[1L]]$prior_list, add_parameters = "aux"),
         message = "'add_bounds' must be a list."),
    list(call = list(posterior = posterior, prior_list = cases[[1L]]$prior_list,
                     add_bounds = list(lb = c(aux = -Inf), ub = c(aux = Inf))),
         message = "'add_bounds' requires at least one 'add_parameters' entry.")
  )
  for(input_error in input_errors){
    condition <- tryCatch(do.call(JAGS_bridgesampling_posterior, input_error$call), error = identity)
    expect_identical(class(condition), c("simpleError", "error", "condition"))
    expect_identical(conditionMessage(condition), input_error$message)
  }
  # and so do the checks of the names of 'prior_list', with the error of a
  # prior list without expressions
  name_errors <- list(
    empty = list(prior_list = stats::setNames(cases[[1L]]$prior_list, c("", "x_sigma")),
                 message = "The 'prior_list' argument must be a fully named list."),
    missing = list(prior_list = unname(cases[[1L]]$prior_list),
                   message = "The 'prior_list' argument must be a fully named list."),
    duplicated = list(prior_list = list(x = expression_normal, x = sigma),
                      message = "The 'prior_list' argument must not contain duplicate names ('x').")
  )
  for(case in names(name_errors)){
    condition <- tryCatch(JAGS_bridgesampling_posterior(posterior, name_errors[[case]]$prior_list), error = identity)
    control <- tryCatch(JAGS_bridgesampling_posterior(posterior, lapply(name_errors[[case]]$prior_list, function(p){
      sigma
    })), error = identity)
    expect_identical(class(condition), c("simpleError", "error", "condition"), info = case)
    expect_identical(conditionMessage(condition), name_errors[[case]]$message, info = case)
    expect_identical(conditionMessage(control), conditionMessage(condition), info = case)
  }

  # priors without expressions are prepared as before
  prepared <- JAGS_bridgesampling_posterior(posterior, list(x = prior("normal", list(0, 1)), x_sigma = sigma))
  expect_identical(colnames(prepared), c("x", "x_sigma"))
  expect_identical(attr(prepared, "lb"), c(x = -Inf, x_sigma = 0))
})

test_that("JAGS_bridgesampling bypasses formula and context replay for ordinary models", {

  seen <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    bridge_sampler = function(...){
      arguments <- list(...)
      callback <- arguments[["log_posterior"]]
      required <- setdiff(names(formals(callback)), c("samples.row", "..."))
      callback_arguments <- arguments[required]
      callback_arguments[["samples.row"]] <- c(mu = 0.25, tau = 0.50)
      value <- do.call(callback, callback_arguments)
      structure(
        list(
          logml = value,
          niter = 1L,
          mcse_logml = 0.01,
          method = "normal"
        ),
        class = "bridge"
      )
    },
    .package = "bridgesampling"
  )
  posterior <- coda::as.mcmc(matrix(
    rep(c(0.25, 0.50), each = 20L),
    ncol = 2L,
    dimnames = list(NULL, c("mu", "tau"))
  ))
  priors <- list(
    mu  = prior("normal", list(0, 1)),
    tau = prior("normal", list(0, 1), truncation = list(0, Inf))
  )

  result <- JAGS_bridgesampling(
    fit = posterior,
    log_posterior = function(parameters, data){
      seen$parameters <- parameters
      data$offset + parameters$mu - parameters$tau
    },
    data = list(offset = -2),
    prior_list = priors,
    bridge_context = FALSE
  )

  expect_identical(seen$parameters, list(mu = 0.25, tau = 0.50))
  expected <- lpdf(priors$mu, 0.25) + lpdf(priors$tau, 0.50) - 2.25
  expect_equal(result$logml, expected, tolerance = 0)
})

test_that("JAGS_bridgesampling evaluates fixed scalar and vector models exactly", {

  posterior <- coda::as.mcmc(matrix(
    rep(c(0.25, 2, 2), each = 20),
    nrow = 20,
    dimnames = list(NULL, c("mu", "beta[1]", "beta[2]"))
  ))
  prior_list <- list(
    mu   = prior("point", list(0.25)),
    beta = prior("mpoint", list(2, 2))
  )

  result <- JAGS_bridgesampling(
    fit = posterior,
    log_posterior = function(parameters, data, bridge_context){
      expect_s3_class(
        bridge_context,
        "BayesTools_bridge_nodes_context"
      )
      expect_named(bridge_context, "nodes")
      expect_equal(bridge_context$nodes[["mu"]], parameters[["mu"]])
      expect_equal(
        unname(bridge_context$nodes[c("beta[1]", "beta[2]")]),
        parameters[["beta"]]
      )
      data[["offset"]] + parameters[["mu"]] + sum(parameters[["beta"]])
    },
    data = list(offset = -10),
    prior_list = prior_list,
    bridge_context = "nodes",
    packages = "BayesTools"
  )

  expect_s3_class(result, "BayesTools_marglik")
  expect_equal(result[["logml"]], -5.75)
  expect_identical(
    result[["aggregation"]][["rule"]],
    "exact_zero_dimensional"
  )
  expect_identical(result[["aggregation"]][["n_repetitions"]], 0L)
  expect_null(result[["diagnostics"]][["upstream"]])
  expect_identical(result[["diagnostics"]][["chains"]][["count"]], 1L)
  expect_identical(result[["diagnostics"]][["chains"]][["draws"]], 20L)
})

test_that("a bridge target without any declared parameter is refused, not evaluated exactly", {

  constant <- function(parameters, data) -2.5
  raw <- coda::as.mcmc(matrix(0, nrow = 20, ncol = 1, dimnames = list(NULL, "mu")))
  fit <- test_fit_from_chains(raw)
  attr(fit, "prior_list") <- list(mu = prior("point", list(0)))
  fit <- attach_test_parameter_map(fit)

  # raw draws with the prior list omitted, and an empty prior list
  expect_error(JAGS_bridgesampling(raw, constant), class = "BayesTools_marglik_input")
  expect_error(JAGS_bridgesampling(raw, constant, prior_list = list()), class = "BayesTools_marglik_input")
  expect_error(JAGS_bridgesampling(fit, constant, prior_list = list()), class = "BayesTools_marglik_input")
  declared <- tryCatch(JAGS_bridgesampling(raw, constant), error = function(e) conditionMessage(e))
  expect_match(declared, "without any declared parameter", fixed = TRUE)
  expect_match(declared, "'prior_list'", fixed = TRUE)

  # declared point coordinates keep the exact zero-dimensional route
  for(result in list(
    JAGS_bridgesampling(raw, constant, prior_list = list(mu = prior("point", list(0)))),
    JAGS_bridgesampling(fit, constant, prior_list = list(mu = prior("point", list(0)))),
    JAGS_bridgesampling(fit, constant)
  )){
    expect_identical(result[["aggregation"]][["rule"]], "exact_zero_dimensional")
    expect_equal(result[["logml"]], -2.5, tolerance = 0)
  }
})

test_that("supplied non-formula priors must match the priors stored in the fit", {

  set.seed(16)
  draws <- cbind(mu = abs(stats::rnorm(400)), sigma = stats::rgamma(400, 2, 2))
  fit <- test_fit_from_chains(coda::as.mcmc(draws))
  attr(fit, "prior_list") <- list(
    mu    = prior("normal", list(0, 1), list(0, Inf)),
    sigma = prior("gamma", list(2, 2))
  )
  fit <- attach_test_parameter_map(fit)
  callback <- function(parameters, data) 0

  # the stored priors, omitted or supplied identically, give one target
  stored <- JAGS_bridgesampling(fit, callback, seed = 1)
  identical_priors <- JAGS_bridgesampling(fit, callback, seed = 1, prior_list = list(
    mu    = prior("normal", list(0, 1), list(0, Inf)),
    sigma = prior("gamma", list(2, 2))
  ))
  expect_identical(identical_priors[["logml"]], stored[["logml"]])
  expect_true(is.finite(stored[["logml"]]))

  # a supplied prior that differs from the stored one targets another model
  truncation <- expect_error(
    JAGS_bridgesampling(fit, callback, seed = 1, prior_list = list(
      mu = prior("normal", list(0, 1)), sigma = prior("gamma", list(2, 2))
    )),
    class = "BayesTools_refit_required"
  )
  expect_match(conditionMessage(truncation), "differ from the fitted priors: mu.", fixed = TRUE)
  parameters <- expect_error(
    JAGS_bridgesampling(fit, callback, seed = 1, prior_list = list(
      mu = prior("normal", list(0, 2), list(0, Inf)), sigma = prior("gamma", list(2, 1))
    )),
    class = "BayesTools_refit_required"
  )
  expect_match(conditionMessage(parameters), "differ from the fitted priors: mu, sigma.", fixed = TRUE)

  # a deliberate subset of the stored priors stays allowed
  subset <- JAGS_bridgesampling(fit, callback, seed = 1, prior_list = list(
    mu = prior("normal", list(0, 1), list(0, Inf))
  ))
  expect_true(is.finite(subset[["logml"]]))
})

test_that("BayesTools fits require the parameter map for bridge replay", {

  fit <- coda::as.mcmc(matrix(
    seq_len(20),
    ncol = 1,
    dimnames = list(NULL, "mu")
  ))
  fit <- test_fit_from_chains(fit)

  expect_error(
    JAGS_bridgesampling(
      fit = fit,
      log_posterior = function(parameters, data) 0,
      prior_list = list(mu = prior("normal", list(0, 1)))
    ),
    "Refit the model with the current BayesTools version.",
    fixed = TRUE,
    class = "BayesTools_refit_required"
  )
})

test_that("global log-posterior callbacks survive a PSOCK round trip", {

  # The worker loads BayesTools to unserialize the callback, which takes over a
  # minute when covr instruments the package.
  cluster <- tryCatch(
    parallel::makePSOCKcluster(
      1L,
      setup_timeout = 10,
      timeout = 600
    ),
    error = function(e) e
  )
  if(inherits(cluster, "error")){
    skip(paste(
      "A PSOCK worker could not be started:",
      conditionMessage(cluster)
    ))
  }
  on.exit(parallel::stopCluster(cluster), add = TRUE)

  testthat::local_mocked_bindings(
    bridge_sampler = function(...){
      arguments <- list(...)
      worker_value <- parallel::clusterCall(
        cluster,
        function(compiled_callback){
          user_callback <- get(
            "log_posterior",
            envir = environment(compiled_callback),
            inherits = FALSE
          )
          user_callback(
            parameters = list(mu = 1),
            data = list(offset = 2)
          )
        },
        arguments[["log_posterior"]]
      )
      structure(
        list(
          logml = unlist(worker_value),
          niter = 1L,
          mcse_logml = 0.01,
          method = "normal"
        ),
        class = "bridge"
      )
    },
    .package = "bridgesampling"
  )

  global_names <- paste0(
    ".BayesTools_psock_",
    Sys.getpid(),
    c("_callback", "_posterior", "_priors")
  )
  callback_name <- global_names[[1L]]
  posterior_name <- global_names[[2L]]
  prior_name <- global_names[[3L]]
  assign(
    callback_name,
    function(parameters, data){
      parameters[["mu"]] + data[["offset"]]
    },
    envir = .GlobalEnv
  )
  assign(
    posterior_name,
    coda::as.mcmc(matrix(
      seq_len(20),
      ncol = 1,
      dimnames = list(NULL, "mu")
    )),
    envir = .GlobalEnv
  )
  assign(
    prior_name,
    list(mu = prior("normal", list(0, 1))),
    envir = .GlobalEnv
  )
  on.exit(
    rm(list = global_names, envir = .GlobalEnv),
    add = TRUE
  )

  bridge_call <- substitute(
    BayesTools::JAGS_bridgesampling(
      fit = FIT,
      log_posterior = CALLBACK,
      data = list(offset = 2),
      prior_list = PRIORS,
      maxiter = 1000
    ),
    list(
      FIT = as.name(posterior_name),
      CALLBACK = as.name(callback_name),
      PRIORS = as.name(prior_name)
    )
  )
  result <- eval(bridge_call, envir = .GlobalEnv)

  expect_false(inherits(result, "error"))
  expect_s3_class(result, "BayesTools_marglik")
  expect_equal(result[["logml"]], 3)
  expect_identical(result[["repetitions"]][["niter"]], 1)
  expect_identical(result[["diagnostics"]][["chains"]][["count"]], 1L)
})

test_that("JAGS_bridgesampling reports the original error of a failed fit", {

  testthat::local_mocked_bindings(
    .bt_rjags_fit = function(...) stop("Compilation error on line 1: unknown variable tau"),
    .package = "BayesTools"
  )
  testthat::local_mocked_bindings(
    .JAGS_require_packages = function(...) invisible(NULL),
    .JAGS_load_modules = function(...) invisible(NULL),
    .package = "BayesTools"
  )
  failed <- JAGS_fit(
    model_syntax = "model{ mu ~ dnorm(0, tau) }",
    prior_list = list(mu = prior("normal", list(0, 1))),
    chains = 1,
    adapt = 50,
    burnin = 50,
    sample = 100,
    autofit_control = list(
      max_Rhat = NULL,
      min_ESS = NULL,
      max_error = NULL,
      max_SD_error = NULL,
      max_time = list(time = 60, unit = "secs"),
      sample_extend = 1,
      restarts = 1,
      max_extend = 1,
      check_indicators = FALSE
    ),
    silent = TRUE,
    seed = 1
  )
  expect_s3_class(failed, "error")
  expect_false(inherits(failed, "BayesTools_fit"))

  expect_error(
    JAGS_bridgesampling(
      fit = failed,
      log_posterior = function(parameters, data) 0,
      data = list()
    ),
    paste0(
      "Bridge sampling is unavailable because the model fit failed: ",
      "Compilation error on line 1: unknown variable tau."
    ),
    fixed = TRUE
  )
})

test_that("JAGS_bridgesampling rejects deterministic bridge coordinates", {

  # Review scenario: a row-shaped source tau[i] <- s * tau_data[i] supplied as
  # tau[1..n] bridge coordinates. The draws span only the direction of s,
  # so the bridge target is improper and must not produce an estimate.
  sampler_calls <- 0L
  testthat::local_mocked_bindings(
    bridge_sampler = function(...){
      sampler_calls <<- sampler_calls + 1L
      .mock_bridge_sampler(...)
    },
    .package = "bridgesampling"
  )
  set.seed(81)
  n_draws <- 400L
  s <- stats::rgamma(n_draws, 2, 2)
  tau_data <- c(0.6, 1.1, 1.4, 0.9)
  tau_names <- paste0("tau[", seq_along(tau_data), "]")
  deterministic <- cbind(s = s, outer(s, tau_data))
  colnames(deterministic) <- c("s", tau_names)
  call_bridge <- function(posterior){
    JAGS_bridgesampling(
      fit = coda::as.mcmc(posterior),
      log_posterior = function(parameters, data) 0,
      data = list(),
      prior_list = list(s = prior("gamma", list(2, 2))),
      add_parameters = tau_names,
      add_bounds = list(
        lb = stats::setNames(rep(0, length(tau_names)), tau_names),
        ub = stats::setNames(rep(Inf, length(tau_names)), tau_names)
      )
    )
  }

  expect_error(
    call_bridge(deterministic),
    paste0(
      "The bridge-sampling target was rejected by diagnostics: the posterior ",
      "draws of the bridge coordinates are rank-deficient (rank 1 of 5 varying ",
      "coordinates; linearly dependent coordinate(s): "
    ),
    fixed = TRUE
  )
  expect_identical(sampler_calls, 0L)

  # Free stochastic nodes span the full coordinate space.
  stochastic <- deterministic
  stochastic[, tau_names] <- matrix(
    stats::rgamma(n_draws * length(tau_names), 2, 2),
    ncol = length(tau_names)
  )
  expect_s3_class(call_bridge(stochastic), "BayesTools_marglik")
  expect_identical(sampler_calls, 1L)

  # Fewer draws than coordinates cannot span the coordinate space; the remedy
  # is more draws, not a different source route.
  expect_error(
    call_bridge(stochastic[1:4, , drop = FALSE]),
    paste0(
      "The bridge-sampling target was rejected by diagnostics: 4 posterior ",
      "draws span only rank 3 of 5 varying bridge coordinates. Increase the ",
      "number of posterior draws, for example with a larger 'sample' in ",
      "JAGS_fit() or with JAGS_extend()."
    ),
    fixed = TRUE
  )
  expect_identical(sampler_calls, 1L)
})

test_that("JAGS_bridgesampling aborts on non-finite repetitions by default", {

  testthat::local_mocked_bindings(
    bridge_sampler = function(...){
      structure(
        list(
          logml = c(-10, NA_real_, -12),
          niter = c(4L, 1000L, 5L),
          mcse_logml = c(0.1, NA_real_, 0.2),
          method = "warp3"
        ),
        class = "bridge_list"
      )
    },
    .package = "bridgesampling"
  )
  posterior <- coda::as.mcmc(matrix(
    seq_len(20),
    ncol = 1,
    dimnames = list(NULL, "mu")
  ))

  expect_error(
    JAGS_bridgesampling(
      fit = posterior,
      log_posterior = function(parameters, data) 0,
      data = list(),
      prior_list = list(mu = prior("normal", list(0, 1)))
    ),
    class = "BayesTools_marglik_repetition_failure"
  )
})

test_that("explicit drop policy records non-finite repetitions", {

  testthat::local_mocked_bindings(
    bridge_sampler = function(...){
      warning("upstream diagnostic")
      structure(
        list(
          logml = c(-10, Inf, -14),
          niter = c(4L, 1000L, 5L),
          mcse_logml = c(0.1, NA_real_, 0.2),
          method = "warp3"
        ),
        class = "bridge_list"
      )
    },
    .package = "bridgesampling"
  )
  posterior <- coda::as.mcmc(matrix(
    seq_len(20),
    ncol = 1,
    dimnames = list(NULL, "mu")
  ))

  expect_warning(
    result <- JAGS_bridgesampling(
      fit = posterior,
      log_posterior = function(parameters, data) 0,
      data = list(),
      prior_list = list(mu = prior("normal", list(0, 1))),
      nonfinite = "drop"
    ),
    "Dropped non-finite bridge-sampling repetition\\(s\\) 2"
  )

  expect_equal(result[["logml"]], -12)
  expect_identical(result[["aggregation"]][["n_included"]], 2L)
  expect_identical(result[["aggregation"]][["n_failed"]], 1L)
  expect_false(result[["repetitions"]][["finite"]][[2L]])
  expect_match(
    result[["repetitions"]][["error"]][[2L]],
    "non-finite log marginal likelihood",
    fixed = TRUE
  )
  expect_identical(
    result[["diagnostics"]][["upstream_warnings"]],
    "upstream diagnostic"
  )
})

test_that("non-finite repetitions name their cause and keep the muffled warnings", {

  mock_upstream <- function(logml, niter){
    force(logml)
    force(niter)
    function(...){
      warning("upstream diagnostic")
      structure(
        list(
          logml = logml,
          niter = niter,
          mcse_logml = rep(0.1, length(logml)),
          method = "warp3"
        ),
        class = "bridge_list"
      )
    }
  }
  posterior <- coda::as.mcmc(matrix(
    seq_len(20),
    ncol = 1,
    dimnames = list(NULL, "mu")
  ))
  bridge <- function(...){
    JAGS_bridgesampling(
      fit = posterior,
      log_posterior = function(parameters, data) 0,
      data = list(),
      prior_list = list(mu = prior("normal", list(0, 1))),
      ...
    )
  }
  catch <- function(expr) tryCatch(expr, error = function(e) e)

  # iteration limit exceeded in one of several repetitions
  testthat::local_mocked_bindings(
    bridge_sampler = mock_upstream(c(-10, NA_real_, -12), c(4L, 1001L, 5L)),
    .package = "bridgesampling"
  )
  expect_warning(error <- catch(bridge(maxiter = 1000)),
    class = "BayesTools_marglik_iteration_limit")
  expect_s3_class(error, "BayesTools_marglik_repetition_failure")
  expect_match(
    conditionMessage(error),
    "repetition(s) 2 (the iteration reached its limit 'maxiter' = 1000)",
    fixed = TRUE
  )
  expect_match(conditionMessage(error), "Upstream warning(s): upstream diagnostic.", fixed = TRUE)
  expect_match(conditionMessage(error), "Increase 'maxiter'", fixed = TRUE)
  expect_match(conditionMessage(error), "set 'nonfinite = \"drop\"' only when", fixed = TRUE)
  expect_identical(error$upstream_warnings, "upstream diagnostic")
  expect_identical(error$repetitions$repetition, 2L)

  # a single non-finite repetition: no iteration limit, and "drop" is no remedy
  testthat::local_mocked_bindings(
    bridge_sampler = mock_upstream(NA_real_, 5L),
    .package = "bridgesampling"
  )
  error <- catch(bridge())
  expect_s3_class(error, "BayesTools_marglik_repetition_failure")
  expect_match(
    conditionMessage(error),
    "repetition(s) 1 (the estimate was non-finite after 5 iteration(s))",
    fixed = TRUE
  )
  expect_match(conditionMessage(error), "Inspect the 'log_posterior' callback", fixed = TRUE)
  expect_false(grepl("drop", conditionMessage(error), fixed = TRUE))
  expect_false(grepl("Increase 'maxiter'", conditionMessage(error), fixed = TRUE))

  # every repetition dropped: the same condition family
  testthat::local_mocked_bindings(
    bridge_sampler = mock_upstream(c(NA_real_, Inf), c(3L, 4L)),
    .package = "bridgesampling"
  )
  error <- catch(bridge(nonfinite = "drop"))
  expect_s3_class(error, "BayesTools_marglik_repetition_failure")
  expect_match(conditionMessage(error), "did not return any finite", fixed = TRUE)
  expect_identical(error$repetitions$repetition, 1:2)
  expect_identical(error$upstream_warnings, "upstream diagnostic")
  expect_false(grepl("drop", sub("^.*finite", "", conditionMessage(error)), fixed = TRUE))
})

test_that("callback condition classes survive the bridge-sampling context", {

  posterior <- coda::mcmc(matrix(0, nrow = 100L, ncol = 1L,
                                dimnames = list(NULL, "theta")))
  callback_condition <- structure(
    list(message = "callback refused", call = NULL, detail = "kept"),
    class = c("custom_callback_error", "error", "condition")
  )
  error <- tryCatch(
    JAGS_bridgesampling(
      fit = posterior,
      log_posterior = function(parameters, data) stop(callback_condition),
      data = NULL,
      prior_list = list(theta = prior("point", list(location = 0))),
      seed = 1
    ),
    error = function(e) e
  )
  expect_s3_class(error, "custom_callback_error")
  expect_identical(conditionMessage(error), "Bridge sampling failed: callback refused")
  expect_identical(error$detail, "kept")
  expect_identical(error$upstream_warnings, character())
})

test_that("an NA of the callback at a posterior draw is refused", {

  # No mocking: the counts come from the warnings of the real upstream sampler.
  # The exact posterior of mu | y under mu ~ N(0, 1) and unit-variance data.
  withr::local_seed(9)
  y <- c(0.3, 1.2, -0.4, 0.8, 0.5)
  draws <- stats::rnorm(4000, sum(y) / 6, sqrt(1 / 6))
  fit   <- coda::mcmc(matrix(draws, ncol = 1L, dimnames = list(NULL, "mu")))
  priors <- list(mu = prior("normal", list(0, 1)))
  loglik <- function(parameters, data) sum(stats::dnorm(data$y, parameters$mu, 1, log = TRUE))
  bridge <- function(callback){
    JAGS_bridgesampling(fit, callback, data = list(y = y), prior_list = priors, seed = 1)
  }

  # the valid callback is the reference: no NA, no condition
  expect_no_warning(reference <- bridge(loglik))
  expect_true(reference$success)

  # NA above mu = 0.7 hits the posterior draws the sampler evaluates (the
  # second half of the supplied draws)
  evaluated <- draws[2001:4000]
  error <- tryCatch(
    bridge(function(parameters, data) if(parameters$mu > 0.7) NA_real_ else loglik(parameters, data)),
    error = function(e) e
  )
  expect_s3_class(error, "error")
  expect_s3_class(error, "BayesTools_marglik_callback_na")
  expect_s3_class(error, "BayesTools_marglik_input")
  expect_identical(error$n_posterior_na, as.numeric(sum(evaluated > 0.7)))
  expect_match(
    conditionMessage(error),
    paste0("returned NA at ", sum(evaluated > 0.7), " of 2000 posterior draws"),
    fixed = TRUE
  )
  expect_match(conditionMessage(error), "-Inf for a state of zero density", fixed = TRUE)
  expect_gt(length(error$upstream_warnings), 0L)
})

test_that("an NA of the callback at a proposal draw is evaluated as zero density and reported", {

  # NA only beyond the range of the posterior draws is met by proposal draws
  # alone (uniform draws have lighter tails than the normal proposal): the
  # estimate is finite, the NA is evaluated as zero density and its share is
  # reported
  withr::local_seed(9)
  bounded <- coda::mcmc(matrix(stats::runif(4000, -1, 1), ncol = 1L, dimnames = list(NULL, "mu")))
  tails   <- function(parameters, data) if(abs(parameters$mu) > 1.5) NA_real_ else 0
  warned  <- NULL
  result  <- withCallingHandlers(
    JAGS_bridgesampling(bounded, tails, data = list(), prior_list = list(mu = prior("normal", list(0, 1))),
                        seed = 1, repetitions = 2L),
    warning = function(w){
      warned <<- w
      invokeRestart("muffleWarning")
    }
  )
  expect_s3_class(warned, "BayesTools_marglik_callback_na")
  expect_s3_class(warned, "BayesTools_marglik_input")
  expect_s3_class(warned, "warning")
  expect_gt(warned$n_proposal_na, 0)
  expect_identical(warned$n_proposal, 4000)
  expect_match(
    conditionMessage(warned),
    paste0("returned NA at ", warned$n_proposal_na, " of 4000 bridge-sampling proposal draws (",
           format(100 * warned$n_proposal_na / 4000, digits = 2), "%)"),
    fixed = TRUE
  )
  expect_true(result$success)
  expect_true(is.finite(result$logml))
  expect_true(any(grepl("on the proposal draws produced NA", result$diagnostics$upstream_warnings, fixed = TRUE)))
})

test_that("the NA counts of the callback are summed over the repetitions of the sampler", {

  signal <- BayesTools:::.bt_JAGS_bridge_signal_callback_na
  proposal <- "5 evaluation(s) of log_prob() on the proposal draws produced NA and have been replaced by -Inf."
  other    <- c("3 of the 2000 log_prob() evaluations on the proposal draws produced -Inf/Inf.", "upstream diagnostic")

  expect_true(signal(other, 2000, 3))
  expect_warning(
    signal(c(other, proposal, proposal, proposal), n_posterior = 2000, repetitions = 3),
    "returned NA at 15 of 6000 bridge-sampling proposal draws (0.25%)",
    fixed = TRUE,
    class = "BayesTools_marglik_callback_na"
  )
  expect_error(
    signal(c(proposal, "12 evaluation(s) of log_prob() on the posterior draws produced NA and have been replaced by -Inf."), 2000, 1),
    "returned NA at 12 of 2000 posterior draws",
    fixed = TRUE,
    class = "BayesTools_marglik_input"
  )
})

test_that("an NA of the callback with method = 'warp3' is outside the NA policy", {

  # The roxygen states the scope of the policy: bridgesampling stops on an NA
  # of the warp3 route with an upstream error, before it words any warning.
  withr::local_seed(9)
  y <- c(0.3, 1.2, -0.4, 0.8, 0.5)
  draws <- stats::rnorm(4000, sum(y) / 6, sqrt(1 / 6))
  fit   <- coda::mcmc(matrix(draws, ncol = 1L, dimnames = list(NULL, "mu")))
  priors <- list(mu = prior("normal", list(0, 1)))
  loglik <- function(parameters, data) sum(stats::dnorm(data$y, parameters$mu, 1, log = TRUE))
  bridge <- function(callback, method){
    JAGS_bridgesampling(fit, callback, data = list(y = y), prior_list = priors, seed = 1, method = method)
  }
  with_na <- function(parameters, data) if(parameters$mu > 0.7) NA_real_ else loglik(parameters, data)

  expect_no_warning(valid <- bridge(loglik, "warp3"))
  expect_true(valid$success)
  expect_s3_class(tryCatch(bridge(with_na, "normal"), error = function(e) e), "BayesTools_marglik_callback_na")

  error <- tryCatch(bridge(with_na, "warp3"), error = function(e) e)
  expect_s3_class(error, "error")
  expect_false(inherits(error, "BayesTools_marglik_callback_na"))
  # (the wording of the upstream error differs between platforms)
  expect_match(conditionMessage(error), "Bridge sampling failed: ", fixed = TRUE)

  # the warnings that bridgesampling words for the warp3 route are not counted
  signal <- BayesTools:::.bt_JAGS_bridge_signal_callback_na
  expect_true(signal(
    "12 evaluation(s) of log_prob() on the warp-transformed posterior draws produced NA and have been replaced by -Inf.",
    2000, 1
  ))
})

test_that("the inclusion-gate refusal of bridge sampling lists at most three indicators", {

  indicator_design <- function(...){
    structure(
      list(
        parameter = "mu",
        random_allocations = list(list(
          inclusion = lapply(c(...), function(name) list(indicator_name = name))
        ))
      ),
      class = "BayesTools_formula_design"
    )
  }
  expect_true(BayesTools:::.bt_JAGS_bridge_check_no_allocation_inclusion(list(mu = indicator_design())))
  expect_error(
    BayesTools:::.bt_JAGS_bridge_check_no_allocation_inclusion(list(mu = indicator_design("inclusion_g"))),
    "Affected indicator node(s): 'inclusion_g'.",
    fixed = TRUE
  )
  expect_error(
    BayesTools:::.bt_JAGS_bridge_check_no_allocation_inclusion(
      list(mu = indicator_design("g1", "g2", "g3", "g4"))
    ),
    "Affected indicator node(s): 'g1', 'g2', 'g3', ....",
    fixed = TRUE
  )
})

test_that("empty formula inputs are no formula input for a fit without formulas", {

  testthat::local_mocked_bindings(
    bridge_sampler = .mock_bridge_sampler,
    .package = "bridgesampling"
  )
  posterior <- coda::as.mcmc(matrix(
    seq_len(20),
    ncol = 1,
    dimnames = list(NULL, "mu")
  ))
  bridge <- function(...){
    JAGS_bridgesampling(
      fit = posterior,
      log_posterior = function(parameters, data) 0,
      data = list(),
      prior_list = list(mu = prior("normal", list(0, 1))),
      seed = 1,
      ...
    )
  }
  reference <- bridge()
  for(argument in c("formula_list", "formula_data_list", "formula_prior_list",
                    "formula_scale_list", "formula_random_prior_list",
                    "formula_random_effects_compile_list")){
    result <- do.call(bridge, structure(list(list()), names = argument))
    expect_identical(result[["logml"]], reference[["logml"]])
  }

  # a supplied formula input still cannot replace missing fitted metadata
  error <- tryCatch(
    bridge(formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1))))),
    error = function(e) e
  )
  expect_s3_class(error, "BayesTools_refit_required")
  expect_match(conditionMessage(error), "fitted formula-design metadata are missing", fixed = TRUE)
})

test_that("marginal-likelihood results keep the bridge class of released results", {

  # Real upstream sampler (as above): the targets are normalized priors times
  # the constants exp(0) and exp(-1), so their log marginal likelihoods are 0
  # and -1 up to Monte Carlo error.
  skip_if_not_installed("bridgesampling")
  set.seed(1)
  make_chain <- function() coda::mcmc(matrix(
    c(rnorm(400), rnorm(400)),
    ncol = 2,
    dimnames = list(NULL, c("mu", "sigma"))
  ))
  posterior  <- coda::mcmc.list(make_chain(), make_chain(), make_chain())
  prior_list <- list(mu = prior("normal", list(0, 1)), sigma = prior("normal", list(0, 1)))
  first  <- JAGS_bridgesampling(posterior, function(parameters, data) 0,  list(), prior_list, seed = 1)
  second <- JAGS_bridgesampling(posterior, function(parameters, data) -1, list(), prior_list, seed = 1)

  expect_identical(class(first), c("BayesTools_marglik", "bridge", "list"))
  expect_identical(class(bridgesampling_object(-1)), c("BayesTools_marglik", "bridge", "list"))
  expect_identical(bridgesampling::logml(first), first[["logml"]])

  # bf() and post_prob() apply as to the released bridge objects
  bayes_factor <- bridgesampling::bf(first, second)
  expect_equal(bayes_factor$bf, exp(first[["logml"]] - second[["logml"]]))
  expect_equal(bridgesampling::bf(first, second, log = TRUE)$bf, first[["logml"]] - second[["logml"]])
  probabilities <- bridgesampling::post_prob(first, second)
  expect_equal(unname(probabilities), unname(stats::setNames(
    exp(c(first[["logml"]], second[["logml"]])) / sum(exp(c(first[["logml"]], second[["logml"]]))),
    NULL
  )))
  expect_equal(
    unname(bridgesampling::post_prob(bridgesampling_object(0), bridgesampling_object(-Inf))),
    c(1, 0)
  )
  expect_equal(bridgesampling::bf(bridgesampling_object(0), bridgesampling_object(-1))$bf, exp(1))

  # a single repetition keeps the scalar fields that its print reads, not the
  # sampler draws, which stay once in 'diagnostics$upstream'
  upstream <- first[["diagnostics"]][["upstream"]]
  for(field in c("niter", "method")){
    expect_identical(first[[field]], upstream[[field]], info = field)
  }
  expect_null(first[["q11"]])
  expect_null(first[["q22"]])

  # summary() and error_measures() forward to the stored sampler result
  expect_identical(bridgesampling::error_measures(first), bridgesampling::error_measures(upstream))
  summary_table <- summary(first)
  expect_identical(summary_table, summary(upstream))
  expect_identical(summary_table$Logml_Estimate, first[["logml"]])
  expect_identical(summary_table$Method, "normal")

  # repetitions: the aggregate is available to logml(), bf() and post_prob(); the
  # summary and the error measures are those of the stored bridge_list
  repeated <- JAGS_bridgesampling(posterior, function(parameters, data) 0, list(), prior_list, repetitions = 2L, seed = 1)
  expect_identical(class(repeated), c("BayesTools_marglik", "bridge", "list"))
  expect_identical(bridgesampling::logml(repeated), repeated[["logml"]])
  expect_equal(bridgesampling::bf(repeated, second, log = TRUE)$bf, repeated[["logml"]] - second[["logml"]])
  expect_null(repeated[["q11"]])
  repeated_upstream <- repeated[["diagnostics"]][["upstream"]]
  expect_s3_class(repeated_upstream, "bridge_list")
  expect_identical(summary(repeated), summary(repeated_upstream))
  expect_s3_class(summary(repeated), "summary.bridge_list")
  expect_identical(bridgesampling::error_measures(repeated), bridgesampling::error_measures(repeated_upstream))
  expect_named(bridgesampling::error_measures(repeated), c("min", "max", "IQR"))
})

test_that("summary() and error_measures() of results without a sampler result are a clear typed error", {

  skip_if_not_installed("bridgesampling")
  posterior <- coda::mcmc(matrix(0, nrow = 100L, ncol = 1L, dimnames = list(NULL, "theta")))
  exact <- JAGS_bridgesampling(
    fit = posterior, log_posterior = function(parameters, data) 0, data = NULL,
    prior_list = list(theta = prior("point", list(location = 0)))
  )
  expect_identical(exact[["aggregation"]][["rule"]], "exact_zero_dimensional")
  for(result in list(exact, bridgesampling_object(-10), bridgesampling_object(-Inf), bridgesampling_object(NA))){
    for(call in list(function() summary(result), function() bridgesampling::error_measures(result))){
      condition <- expect_error(call(), class = "BayesTools_marglik_sampler_result_unavailable")
      expect_s3_class(condition, "BayesTools_marglik_unavailable")
      expect_null(conditionCall(condition))
      expect_identical(conditionMessage(condition), paste0(
        "The bridge-sampling result is unavailable: summary() and error_measures() ",
        "require a sampled marginal likelihood, and a failed, manual or exact ",
        "marginal-likelihood result stores no sampler result in 'diagnostics$upstream'."
      ))
    }
  }
})

test_that("manual marginal-likelihood objects declare their scale", {

  result <- bridgesampling_object(-Inf)

  expect_s3_class(result, "BayesTools_marglik")
  expect_identical(result[["scale"]], "natural_log")
  expect_identical(result[["aggregation"]][["rule"]], "supplied_scalar")
  expect_equal(nrow(result[["repetitions"]]), 0L)
  expect_error(bridgesampling_object(Inf), "may only be infinite when it is -Inf")
  expect_error(bridgesampling_object(c(1, 2)), "one numeric")
})

test_that("bridge wrapper preserves explicit use_neff and its default", {

  seen <- list()
  testthat::local_mocked_bindings(
    bridge_sampler = function(use_neff, ...){
      arguments <- c(list(use_neff = use_neff), list(...))
      seen[[length(seen) + 1L]] <<- arguments[names(arguments) == "use_neff"]
      structure(list(logml = 0, niter = 7L, mcse_logml = .05,
                     method = "normal"), class = "bridge")
    },
    .package = "bridgesampling"
  )
  posterior <- coda::mcmc(matrix(seq_len(20), ncol = 1L,
                                dimnames = list(NULL, "mu")))
  arguments <- list(fit = posterior, log_posterior = function(parameters, data) 0,
                    data = list(), prior_list = list(mu = prior("normal", list(0, 1))))
  default <- do.call(JAGS_bridgesampling, arguments)
  expect_identical(seen, list(list(use_neff = TRUE)))
  explicit <- do.call(JAGS_bridgesampling, c(arguments, list(use_neff = FALSE)))
  expect_identical(seen, list(list(use_neff = TRUE), list(use_neff = FALSE)))
  expect_s3_class(default, "BayesTools_marglik")
  expect_s3_class(explicit, "BayesTools_marglik")
})

test_that("deferred callback arguments record warnings without escape", {

  testthat::local_mocked_bindings(
    bridge_sampler = .mock_bridge_sampler,
    .package = "bridgesampling"
  )
  posterior <- coda::mcmc(matrix(seq_len(20), ncol = 1L,
                                dimnames = list(NULL, "mu")))
  expect_no_warning(result <- JAGS_bridgesampling(
    fit = posterior,
    log_posterior = function(parameters, data, extra) extra,
    data = list(),
    prior_list = list(mu = prior("normal", list(0, 1))),
    extra = { warning("extra warning"); 0 }
  ))
  expect_identical(result$diagnostics$upstream_warnings, "extra warning")
  expect_true(result$repetitions$success)
})

test_that("deferred callback argument errors retain bridge context", {

  testthat::local_mocked_bindings(
    bridge_sampler = .mock_bridge_sampler,
    .package = "bridgesampling"
  )
  posterior <- coda::mcmc(matrix(seq_len(20), ncol = 1L,
                                dimnames = list(NULL, "mu")))
  expect_error(JAGS_bridgesampling(
    fit = posterior,
    log_posterior = function(parameters, data, extra) extra,
    data = list(),
    prior_list = list(mu = prior("normal", list(0, 1))),
    extra = stop("extra unavailable")
  ), "Bridge sampling failed: extra unavailable", fixed = TRUE)
})

test_that("exact point route ignores upstream use_neff controls", {

  posterior <- coda::mcmc(matrix(0, nrow = 100L, ncol = 1L,
                                dimnames = list(NULL, "theta")))
  arguments <- list(
    fit = posterior,
    log_posterior = function(parameters, data) 0,
    data = NULL,
    prior_list = list(theta = prior("point", list(location = 0))),
    seed = 1
  )
  default <- do.call(JAGS_bridgesampling, arguments)
  expect_identical(default$logml, 0)
  expect_identical(default$aggregation$rule, "exact_zero_dimensional")
  for(use_neff in list(TRUE, FALSE, NULL)){
    explicit <- do.call(JAGS_bridgesampling, c(arguments, list(use_neff = use_neff)))
    expect_identical(explicit$logml, default$logml)
    expect_identical(explicit$aggregation, default$aggregation)
  }
})

test_that("exact point route forwards genuine likelihood arguments", {

  posterior <- coda::mcmc(matrix(0, nrow = 100L, ncol = 1L,
                                dimnames = list(NULL, "theta")))
  result <- JAGS_bridgesampling(
    fit = posterior,
    log_posterior = function(parameters, data, extra) extra,
    data = NULL,
    prior_list = list(theta = prior("point", list(location = 0))),
    use_neff = FALSE,
    packages = "stats",
    extra = -3,
    seed = 1
  )
  expect_identical(result$logml, -3)
  expect_identical(result$aggregation$rule, "exact_zero_dimensional")
})

test_that("exact point route ignores all named upstream controls", {

  posterior <- coda::mcmc(matrix(0, nrow = 100L, ncol = 1L,
                                dimnames = list(NULL, "theta")))
  arguments <- list(
    fit = posterior,
    log_posterior = function(parameters, data) 0,
    data = NULL,
    prior_list = list(theta = prior("point", list(location = 0))),
    seed = 1
  )
  controls <- list(packages = character(), use_neff = FALSE, varlist = character(),
                   envir = .GlobalEnv, rcppFile = NULL, param_types = character(),
                   verbose = FALSE)
  for(control in c("varlist", "envir", "rcppFile", "param_types", "verbose")){
    explicit <- do.call(JAGS_bridgesampling, c(arguments, controls[control]))
    expect_identical(explicit$logml, 0)
  }
  combined <- do.call(JAGS_bridgesampling, c(arguments, controls))
  expect_identical(combined$logml, 0)
  expect_identical(combined$aggregation$rule, "exact_zero_dimensional")

  arguments$log_posterior <- function(parameters, data, foo) foo
  genuine <- do.call(JAGS_bridgesampling, c(arguments, controls, list(foo = -3)))
  expect_identical(genuine$logml, -3)
})

test_that("exact point callback warnings are recorded without escape", {

  posterior <- coda::mcmc(matrix(0, nrow = 100L, ncol = 1L,
                                dimnames = list(NULL, "theta")))
  call_bridge <- function(log_posterior = function(parameters, data, foo) foo, ...){
    JAGS_bridgesampling(
      fit = posterior, log_posterior = log_posterior, data = NULL,
      prior_list = list(theta = prior("point", list(location = 0))),
      seed = 1, ...
    )
  }
  default <- call_bridge(foo = -3)
  set.seed(55)
  seed_before <- .Random.seed
  kind_before <- RNGkind()
  expect_no_warning(deferred <- call_bridge(
    foo = { stats::runif(1); warning("55 deferred exact warning"); -3 }
  ))
  expect_identical(deferred$diagnostics$upstream_warnings, "55 deferred exact warning")
  expect_no_warning(body <- call_bridge(function(parameters, data, foo){
    stats::runif(1)
    warning("55 exact body warning")
    warning("55 exact body warning")
    foo
  }, foo = -3))
  expect_identical(body$diagnostics$upstream_warnings, "55 exact body warning")
  for(result in list(deferred, body)){
    expect_identical(result$logml, -3)
    expect_identical(result$aggregation, default$aggregation)
    expect_identical(result$repetitions, default$repetitions)
    expect_identical(result$diagnostics$chains, default$diagnostics$chains)
  }
  expect_identical(.Random.seed, seed_before)
  expect_identical(RNGkind(), kind_before)
})

test_that("exact point callback errors retain bridge context and RNG state", {

  posterior <- coda::mcmc(matrix(0, nrow = 100L, ncol = 1L,
                                dimnames = list(NULL, "theta")))
  call_bridge <- function(log_posterior = function(parameters, data) 0, ...){
    JAGS_bridgesampling(
      fit = posterior, log_posterior = log_posterior, data = NULL,
      prior_list = list(theta = prior("point", list(location = 0))),
      seed = 1, ...
    )
  }
  set.seed(55)
  seed_before <- .Random.seed
  kind_before <- RNGkind()
  expect_error(call_bridge(function(parameters, data, foo) foo,
    foo = { stats::runif(1); stop("55 deferred exact error") }),
    "Bridge sampling failed: 55 deferred exact error", fixed = TRUE)
  expect_error(call_bridge(function(parameters, data){
    stats::runif(1)
    stop("55 exact body error")
  }), "Bridge sampling failed: 55 exact body error", fixed = TRUE)
  expect_error(call_bridge(varlist = stop("55 reserved control evaluation")),
    "Bridge sampling failed: 55 reserved control evaluation", fixed = TRUE)
  expect_identical(.Random.seed, seed_before)
  expect_identical(RNGkind(), kind_before)
})

test_that("exact point result validation retains its own error context", {

  posterior <- coda::mcmc(matrix(0, nrow = 100L, ncol = 1L,
                                dimnames = list(NULL, "theta")))
  call_bridge <- function(value){
    JAGS_bridgesampling(
      fit = posterior, log_posterior = function(parameters, data) value,
      data = NULL, prior_list = list(theta = prior("point", list(location = 0)))
    )
  }
  na_error <- tryCatch(call_bridge(NA_real_), error = identity)
  expect_identical(conditionMessage(na_error), paste0(
    "The exact zero-dimensional log marginal likelihood evaluated to NA. ",
    "Check that the log-posterior callback returns a numeric value."
  ))
  inf_error <- tryCatch(call_bridge(Inf), error = identity)
  expect_identical(conditionMessage(inf_error), paste0(
    "'logml' must be one numeric natural-log marginal likelihood (NA for a ",
    "failed computation) and may only be infinite when it is -Inf."
  ))
})

test_that("bridge iteration telemetry preserves availability and always warns on excess", {

  posterior <- coda::as.mcmc(matrix(seq_len(20), ncol = 1L,
    dimnames = list(NULL, "mu")))
  upstream <- list(logml = c(-1, -3), niter = c(2, 3), method = "normal")
  testthat::local_mocked_bindings(bridge_sampler = function(...){
    warning("upstream retry diagnostic")
    structure(upstream, class = "bridge_list")
  }, .package = "bridgesampling")
  bridge <- function(silent = TRUE, nonfinite = "error"){
    warnings <- list()
    output <- capture.output(value <- withCallingHandlers(JAGS_bridgesampling(
      fit = posterior, log_posterior = function(parameters, data) 0,
      data = list(), prior_list = list(mu = prior("normal", list(0, 1))),
      repetitions = 2L, maxiter = 10L, silent = silent, nonfinite = nonfinite
    ), warning = function(w){
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }))
    list(value = value, warnings = warnings, output = output)
  }
  cases <- list(below = c(2, 3), equal = c(10, 10), above = c(11, 12),
    missing = NULL, unknown = c(NA_real_, NA_real_),
    mixed_unknown = c(3, NA_real_), mixed_excess = c(11, NA_real_))
  flags <- list(below = FALSE, equal = FALSE, above = TRUE,
    missing = NA, unknown = NA, mixed_unknown = NA, mixed_excess = TRUE)
  for(name in names(cases)){
    upstream$niter <- cases[[name]]
    for(silent in c(TRUE, FALSE)){
      out <- bridge(silent)
      expect_identical(out$value$iteration_limit_exceeded, flags[[name]])
      expect_true(out$value$success)
      expect_identical(out$value$logml, -2)
      expect_identical(BayesTools:::.bt_marglik_value(out$value), -2)
      if(isTRUE(flags[[name]])){
        expect_length(out$warnings, 1L)
        if(length(out$warnings) == 1L){
          warning <- out$warnings[[1L]]
          expect_s3_class(warning, "BayesTools_marglik_iteration_limit")
          expect_s3_class(warning, "BayesTools_marglik_diagnostic")
          expect_null(conditionCall(warning))
          expect_identical(warning$maxiter, 10L)
          expect_identical(warning$upstream_warnings, "upstream retry diagnostic")
          expect_identical(warning$repetitions,
            out$value$repetitions[!is.na(out$value$repetitions$niter) &
              out$value$repetitions$niter > 10, , drop = FALSE])
          expect_identical(conditionMessage(warning), paste0(
            "Marginal likelihood could not be estimated within the maximum number of ",
            "iterations and might be more variable than usual."))
        }
        expect_match(paste(capture.output(print(out$value)), collapse = "\n"),
          "iteration counts exceeded", fixed = TRUE)
      }else{
        expect_length(out$warnings, 0L)
        expect_length(capture.output(print(out$value)), 4L)
      }
      if(silent) expect_length(out$output, 0L)
    }
  }

  upstream$logml <- c(-1, NA_real_)
  upstream$niter <- c(2, 11)
  out <- bridge(nonfinite = "drop")
  expect_identical(out$value$iteration_limit_exceeded, TRUE)
  expect_identical(out$value$logml, -1)
  expect_true(out$value$success)
  expect_identical(out$value$aggregation$n_failed, 1L)
  expect_true(any(vapply(out$warnings, inherits, logical(1),
    what = "BayesTools_marglik_iteration_limit")))
  expect_true(any(vapply(out$warnings, function(w){
    grepl("Dropped non-finite", conditionMessage(w), fixed = TRUE)
  }, logical(1))))
})

test_that("manual exact and historical marginal likelihoods preserve unavailable telemetry", {

  for(logml in list(-1, -Inf, NA_real_)){
    value <- bridgesampling_object(logml)
    expect_identical(value$iteration_limit_exceeded, NA)
    old <- value
    old$iteration_limit_exceeded <- NULL
    expect_no_error(BayesTools:::.bt_validate_marglik_result(old))
    expect_identical(capture.output(print(old)), capture.output(print(value)))
    expect_identical(BayesTools:::.bt_marglik_value(old),
      BayesTools:::.bt_marglik_value(value))
    for(flag in list(TRUE, FALSE, NA)){
      value$iteration_limit_exceeded <- flag
      expect_no_error(BayesTools:::.bt_validate_marglik_result(value))
    }
    for(flag in list(1, logical(), c(TRUE, FALSE), "TRUE")){
      value$iteration_limit_exceeded <- flag
      expect_error(BayesTools:::.bt_validate_marglik_result(value),
        "iteration_limit_exceeded", fixed = TRUE)
    }
  }
  exact <- JAGS_bridgesampling(
    fit = coda::as.mcmc(matrix(rep(0, 20), ncol = 1L,
      dimnames = list(NULL, "mu"))),
    log_posterior = function(parameters, data) -2,
    data = list(), prior_list = list(mu = prior("point", list(0))))
  expect_identical(exact$iteration_limit_exceeded, NA)
  expect_identical(exact$aggregation$rule, "exact_zero_dimensional")
  expect_identical(exact$logml, -2)
})

test_that("successful upstream retry retains finite result and visible iteration diagnostic", {

  # N(0, 1) prior times N(0.5, 0.8) likelihood: the posterior is normal and the
  # log marginal likelihood is the log N(0.5 | 0, sqrt(1 + 0.8^2)) density
  mu_sd <- sqrt(1 / (1 + 1 / .8^2))
  mu_mean <- (.5 / .8^2) * mu_sd^2
  analytic <- dnorm(.5, 0, sqrt(1 + .8^2), log = TRUE)
  # bridge sampling fits its proposal on the first half of the draws and iterates
  # on the second: both halves must be exchangeable draws of the posterior, so the
  # quantile grid is interleaved (odd, then even indices) instead of sorted
  quantiles <- qnorm((seq_len(400) - .5) / 400, mu_mean, mu_sd)
  posterior <- coda::as.mcmc(matrix(c(quantiles[c(TRUE, FALSE)], quantiles[c(FALSE, TRUE)]),
    ncol = 1L, dimnames = list(NULL, "mu")))
  maxiter <- 3L
  for(silent in c(TRUE, FALSE)){
    warnings <- list()
    output <- capture.output(value <- withCallingHandlers(JAGS_bridgesampling(
      fit = posterior,
      log_posterior = function(parameters, data) dnorm(parameters$mu, .5, .8, log = TRUE),
      data = list(), prior_list = list(mu = prior("normal", list(0, 1))),
      repetitions = 2L, seed = 43L, use_neff = FALSE, maxiter = maxiter, silent = silent
    ), warning = function(w){
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }))
    expect_identical(value$iteration_limit_exceeded, TRUE)
    expect_true(value$success)
    # the upstream retry is what exceeds the limit: its count is not a convergence failure
    expect_true(all(value$repetitions$niter > maxiter))
    expect_lt(abs(value$logml - analytic), .05)
    expect_identical(value$logml, median(value$repetitions$logml))
    expect_length(warnings, 1L)
    if(length(warnings) == 1L){
      expect_s3_class(warnings[[1L]], "BayesTools_marglik_iteration_limit")
      expect_identical(warnings[[1L]]$repetitions, value$repetitions)
    }
    if(silent) expect_length(output, 0L) else expect_gt(length(output), 0L)
  }
})

test_that("iteration warning reports the complete observed retry context", {

  warnings <- list()
  result <- withCallingHandlers(BayesTools:::.bt_marglik_from_upstream(
    upstream = list(logml = c(-1, -3), niter = c(11, 12), method = "normal"),
    maxiter = 10L, nonfinite = "error",
    chain_metadata = list(count = 1L, draws = 20L, draws_per_chain = 20L),
    upstream_warnings = c("retry diagnostic", "retry diagnostic")
  ), warning = function(w){
    warnings[[length(warnings) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  expect_length(warnings, 1L)
  expect_identical(conditionMessage(warnings[[1L]]), paste0(
    "Marginal likelihood could not be estimated within the maximum number of ",
    "iterations and might be more variable than usual."))
  expect_identical(warnings[[1L]]$repetitions$repetition, 1:2)
  expect_identical(warnings[[1L]]$repetitions$niter, c(11, 12))
  expect_identical(warnings[[1L]]$maxiter, 10L)
  expect_identical(warnings[[1L]]$upstream_warnings, "retry diagnostic")
  expect_identical(result$iteration_limit_exceeded, TRUE)
  result["iteration_limit_exceeded"] <- list(NULL)
  expect_error(BayesTools:::.bt_validate_marglik_result(result),
    "iteration_limit_exceeded", fixed = TRUE)
})

test_that("iteration warnings of refused nonfinite aggregates carry their affected repetitions", {

  upstream <- list(logml = c(-1, NA_real_), niter = c(2, 11), method = "normal")
  testthat::local_mocked_bindings(bridge_sampler = function(...){
    structure(upstream, class = "bridge_list")
  }, .package = "bridgesampling")
  for(logml in list(c(-1, NA_real_), c(NA_real_, NA_real_))){
    upstream$logml <- logml
    policies <- if(all(is.na(logml))) c("error", "drop") else "error"
    for(nonfinite in policies){
      warnings <- list()
      condition <- tryCatch(withCallingHandlers(JAGS_bridgesampling(
        fit = coda::as.mcmc(matrix(seq_len(20), ncol = 1L,
          dimnames = list(NULL, "mu"))),
        log_posterior = function(parameters, data) 0,
        data = list(), prior_list = list(mu = prior("normal", list(0, 1))),
        repetitions = 2L, maxiter = 10L, silent = TRUE, nonfinite = nonfinite
      ), warning = function(w){
        warnings[[length(warnings) + 1L]] <<- w
        invokeRestart("muffleWarning")
      }), error = identity)
      expect_s3_class(condition, "BayesTools_marglik_repetition_failure")
      expect_length(warnings, 1L)
      if(length(warnings) == 1L){
        warning <- warnings[[1L]]
        expect_s3_class(warning, "BayesTools_marglik_iteration_limit")
        expect_identical(conditionMessage(warning), paste0(
          "Marginal likelihood could not be estimated within the maximum number of ",
          "iterations and might be more variable than usual."))
        expect_identical(warning$repetitions$repetition, 2L)
        expect_identical(warning$repetitions$niter, 11)
        expect_identical(warning$maxiter, 10L)
      }
    }
  }
})

test_that("raw affine dependence refuses bounded bridge coordinates before sampling", {
  x2 <- seq(1, 4, length.out = 200)
  dependent <- cbind(x1 = 2 * x2 + 1, x2 = x2)
  sampler_calls <- 0L
  testthat::local_mocked_bindings(bridge_sampler = function(...){
    sampler_calls <<- sampler_calls + 1L
    structure(list(logml = -1, niter = 1L, method = "normal", mcse_logml = .1), class = "bridge")
  }, .package = "bridgesampling")
  for(bounds in list(c(0, 10), c(0, Inf), c(-Inf, 10), c(-Inf, Inf))){
    posterior <- dependent
    attr(posterior, "lb") <- c(x1 = bounds[1], x2 = bounds[1])
    attr(posterior, "ub") <- c(x1 = bounds[2], x2 = bounds[2])
    expect_error(.bt_JAGS_bridge_check_coordinate_rank(posterior), "rank-deficient (rank 1 of 2", fixed = TRUE)
    expect_error(JAGS_bridgesampling(coda::as.mcmc(dependent),
      log_posterior = function(parameters, data) 0, data = list(),
      prior_list = list(x1 = prior("normal", list(0, 1), truncation = list(bounds[1], bounds[2]))),
      add_parameters = "x2", add_bounds = list(lb = c(x2 = bounds[1]), ub = c(x2 = bounds[2]))),
      "rank-deficient (rank 1 of 2", fixed = TRUE)
  }
  expect_identical(sampler_calls, 0L)
  full_rank <- dependent
  full_rank[, "x2"] <- dependent[c(seq(2, 200, 2), seq(1, 199, 2)), "x2"]
  expect_s3_class(JAGS_bridgesampling(coda::as.mcmc(full_rank),
    log_posterior = function(parameters, data) 0, data = list(),
    prior_list = list(x1 = prior("normal", list(0, 1), truncation = list(0, 10))),
    add_parameters = "x2", add_bounds = list(lb = c(x2 = 0), ub = c(x2 = 10))), "BayesTools_marglik")
  expect_identical(sampler_calls, 1L)
})

test_that("bridge rank checks preserve transformed-only and ordinary controls", {
  t <- seq(1, 2, length.out = 200)
  transformed_dependence <- cbind(x1 = exp(t), x2 = exp(2 * t))
  attr(transformed_dependence, "lb") <- c(x1 = 0, x2 = 0)
  attr(transformed_dependence, "ub") <- c(x1 = Inf, x2 = Inf)
  expect_error(.bt_JAGS_bridge_check_coordinate_rank(transformed_dependence), "rank-deficient (rank 1 of 2", fixed = TRUE)
  full_rank <- cbind(x1 = t, x2 = sin(t))
  expect_true(.bt_JAGS_bridge_check_coordinate_rank(full_rank))
  expect_true(.bt_JAGS_bridge_check_coordinate_rank(cbind(x1 = t, constant = 1)))
  expect_error(.bt_JAGS_bridge_check_coordinate_rank(full_rank[1:2, ]), "2 posterior draws span only rank 1 of 2", fixed = TRUE)
  expect_error(.bt_JAGS_bridge_check_coordinate_rank(cbind(x1 = t, x2 = 2 * t)), "rank-deficient (rank 1 of 2", fixed = TRUE)
})

test_that("independent bridge coordinates retain rank at large magnitudes", {

  independent <- cbind(x1 = c(1, 2, 3, 4), x2 = c(1, 4, 2, 3))
  # These centered columns are independent; their first two rows have
  # determinant -3. This moderate-scale reference also uses the existing QR.
  expect_identical(qr(scale(independent), tol = 1e-7)$rank, 2L)
  sampler_calls <- 0L
  sampler_arguments <- NULL
  testthat::local_mocked_bindings(bridge_sampler = function(...){
    sampler_calls <<- sampler_calls + 1L
    sampler_arguments <<- list(...)
    structure(list(logml = -1, niter = 1L, method = "normal", mcse_logml = .1), class = "bridge")
  }, .package = "bridgesampling")

  for(coordinate_scale in c(1, 1e160)){
    coordinates <- independent * coordinate_scale
    original <- coordinates
    expect_true(all(is.finite(coordinates)))
    expect_error(.bt_JAGS_bridge_check_matrix_rank(coordinates), NA)
    expect_identical(coordinates, original)
    for(lower in c(0, -Inf)){
      posterior <- coordinates
      attr(posterior, "lb") <- c(x1 = lower, x2 = lower)
      attr(posterior, "ub") <- c(x1 = Inf, x2 = Inf)
      original_posterior <- posterior
      expect_error(.bt_JAGS_bridge_check_coordinate_rank(posterior), NA)
      expect_identical(posterior, original_posterior)
      sampler_calls <- 0L
      sampler_arguments <- NULL
      expect_error(JAGS_bridgesampling(coda::as.mcmc(coordinates),
        log_posterior = function(parameters, data) 0, data = list(),
        prior_list = list(x1 = prior("normal", list(0, coordinate_scale), truncation = list(lower, Inf))),
        add_parameters = "x2", add_bounds = list(lb = c(x2 = lower), ub = c(x2 = Inf))), NA)
      expect_identical(sampler_calls, 1L)
      if(!is.null(sampler_arguments)){
        expect_identical(sampler_arguments$samples, coda::as.mcmc(original_posterior))
        expect_identical(sampler_arguments$lb, attr(original_posterior, "lb"))
        expect_identical(sampler_arguments$ub, attr(original_posterior, "ub"))
      }
      expect_identical(coordinates, original)
    }
  }

  # Numerical conditioning preserves the accepted QR tolerance and the
  # exclusion of genuinely constant or nonfinite columns.
  for(epsilon in c(1e-8, 1e-5)){
    near_affine <- cbind(x1 = independent[, "x1"],
      x2 = independent[, "x1"] + epsilon * independent[, "x2"])
    expected_rank <- if(epsilon == 1e-8) 1L else 2L
    expect_identical(qr(scale(near_affine), tol = 1e-7)$rank, expected_rank)
    for(coordinate_scale in c(1, 1e160)){
      if(expected_rank == 1L){
        condition <- tryCatch(.bt_JAGS_bridge_check_matrix_rank(near_affine * coordinate_scale),
          error = identity)
        expect_s3_class(condition, "BayesTools_marglik_rank_deficiency")
        if(inherits(condition, "error")){
          expect_match(conditionMessage(condition), "rank-deficient (rank 1 of 2", fixed = TRUE)
          expect_null(conditionCall(condition))
        }
      }else{
        expect_error(.bt_JAGS_bridge_check_matrix_rank(near_affine * coordinate_scale), NA)
      }
    }
  }
  expect_true(.bt_JAGS_bridge_check_matrix_rank(cbind(x1 = independent[, "x1"],
    zero = 0, constant = 7, nonfinite = c(1, 2, Inf, 4))))
})

test_that("tiny affine bridge coordinates refuse before bound transformations", {

  x2 <- seq(1, 4, length.out = 200)
  moderate <- cbind(x1 = 2 * x2 + 1, x2 = x2)
  expect_identical(qr(scale(moderate), tol = 1e-7)$rank, 1L)
  # Log transformation removes the affine relation, so only the transformed
  # check would wrongly accept this supplied deterministic coordinate.
  expect_identical(qr(scale(log(moderate)), tol = 1e-7)$rank, 2L)
  sampler_calls <- 0L
  testthat::local_mocked_bindings(bridge_sampler = function(...){
    sampler_calls <<- sampler_calls + 1L
    structure(list(logml = -1, niter = 1L, method = "normal", mcse_logml = .1), class = "bridge")
  }, .package = "bridgesampling")

  for(coordinate_scale in c(1, 1e-200)){
    scaled_x2 <- coordinate_scale * x2
    coordinates <- cbind(x1 = 2 * scaled_x2 + coordinate_scale, x2 = scaled_x2)
    original <- coordinates
    expect_true(all(is.finite(coordinates)))
    expect_identical(qr(scale(log(coordinates)), tol = 1e-7)$rank, 2L)
    expect_error(.bt_JAGS_bridge_check_matrix_rank(coordinates),
      "rank-deficient (rank 1 of 2", fixed = TRUE)
    expect_identical(coordinates, original)
    for(lower in c(0, -Inf)){
      posterior <- coordinates
      attr(posterior, "lb") <- c(x1 = lower, x2 = lower)
      attr(posterior, "ub") <- c(x1 = Inf, x2 = Inf)
      original_posterior <- posterior
      expect_error(.bt_JAGS_bridge_check_coordinate_rank(posterior),
        "rank-deficient (rank 1 of 2", fixed = TRUE)
      expect_identical(posterior, original_posterior)
      sampler_calls <- 0L
      expect_error(JAGS_bridgesampling(coda::as.mcmc(coordinates),
        log_posterior = function(parameters, data) 0, data = list(),
        prior_list = list(x1 = prior("normal", list(0, coordinate_scale), truncation = list(lower, Inf))),
        add_parameters = "x2", add_bounds = list(lb = c(x2 = lower), ub = c(x2 = Inf))),
        "rank-deficient (rank 1 of 2", fixed = TRUE)
      expect_identical(sampler_calls, 0L)
      expect_identical(coordinates, original)
    }
  }
})

test_that("bridge rank refusals expose diagnostic classes and exact context", {

  sampler_calls <- 0L
  testthat::local_mocked_bindings(bridge_sampler = function(...){
    sampler_calls <<- sampler_calls + 1L
    structure(list(logml = -1, niter = 1L, method = "normal"), class = "bridge")
  }, .package = "bridgesampling")
  public_rank <- function(coordinates){
    tryCatch(JAGS_bridgesampling(
      coda::as.mcmc(coordinates),
      log_posterior = function(parameters, data) 0,
      data = list(),
      prior_list = setNames(rep(list(prior("normal", list(0, 1))),
        ncol(coordinates)), colnames(coordinates))
    ), error = identity)
  }
  t <- seq(-1, 1, length.out = 20L)
  cases <- list(
    list(coordinates = cbind(x1 = c(-1, 1), x2 = c(1, -1)),
      reason = "insufficient_draws", n_draws = 2L,
      message = paste0("The bridge-sampling target was rejected by diagnostics: ",
        "2 posterior draws span only rank 1 of 2 varying bridge coordinates. ",
        "Increase the number of posterior draws, for example with a larger ",
        "'sample' in JAGS_fit() or with JAGS_extend().")),
    list(coordinates = cbind(x1 = t, x2 = 2 * t),
      reason = "dependent_coordinates", n_draws = 20L,
      message = paste0("The bridge-sampling target was rejected by diagnostics: ",
        "the posterior draws of the bridge coordinates are rank-deficient ",
        "(rank 1 of 2 varying coordinates; linearly dependent coordinate(s): 'x2'). ",
        "Only free stochastic nodes whose prior density 'log_posterior' adds ",
        "can be supplied through 'add_parameters'; reconstruct deterministic ",
        "nodes, such as row-shaped SD sources computed from other parameters, ",
        "with parameter_source(values = ..., inputs = ...) or inside 'log_posterior'."))
  )
  for(case in cases){
    condition <- public_rank(case$coordinates)
    expect_s3_class(condition, "BayesTools_marglik_rank_deficiency")
    expect_s3_class(condition, "BayesTools_marglik_input")
    expect_identical(condition$reason, case$reason)
    expect_identical(condition$rank, 1L)
    expect_identical(condition$n_coordinates, 2L)
    expect_identical(condition$n_draws, case$n_draws)
    expect_identical(condition$dependent_coordinates, "x2")
    expect_identical(conditionMessage(condition), case$message)
    expect_null(conditionCall(condition))
  }
  expect_identical(sampler_calls, 0L)

  # The fields use the filtered diagnostic matrix, not the supplied width.
  coordinates <- cbind(x1 = t, x2 = 2 * t, x3 = 3 * t, x4 = 4 * t,
    x5 = 5 * t, constant = 7, nonfinite = c(Inf, rep(1, 19)))
  condition <- tryCatch(BayesTools:::.bt_JAGS_bridge_check_matrix_rank(coordinates),
    error = identity)
  expect_identical(condition$n_coordinates, 5L)
  expect_identical(condition$dependent_coordinates, paste0("x", 2:5))
  expect_match(conditionMessage(condition), "'x2', 'x3', 'x4', ...", fixed = TRUE)
  colnames(coordinates) <- NULL
  condition <- tryCatch(BayesTools:::.bt_JAGS_bridge_check_matrix_rank(coordinates),
    error = identity)
  expect_identical(condition$dependent_coordinates, character())

  # Reasons describe the observed sample diagnostic, not an exclusive cause.
  a <- c(0, 1, 0, 1)
  b <- c(0, 0, 1, 1)
  mixed <- cbind(a = a, b = b, c = a + b, d = 2 * a + b, e = a + 2 * b)
  condition <- public_rank(mixed)
  expect_s3_class(condition, "BayesTools_marglik_rank_deficiency")
  expect_identical(condition$reason, "insufficient_draws")
  expect_identical(condition$rank, 2L)
  expect_identical(condition$n_coordinates, 5L)
  expect_identical(condition$n_draws, 4L)
  expect_identical(condition$dependent_coordinates, c("c", "d", "e"))
  duplicated <- cbind(x1 = rep(c(0, 1), each = 3L),
    x2 = rep(c(0, 2), each = 3L))
  condition <- public_rank(duplicated)
  expect_s3_class(condition, "BayesTools_marglik_rank_deficiency")
  expect_identical(condition$reason, "dependent_coordinates")
  expect_identical(condition$rank, 1L)
  expect_identical(condition$n_coordinates, 2L)
  expect_identical(condition$n_draws, 6L)
  expect_identical(condition$dependent_coordinates, "x2")
  expect_identical(sampler_calls, 0L)
})

.bridge_formula_validation_inputs <- function(){

  list(
    formula_list = list(mu = ~ 1, sigma = ~ 1),
    formula_data_list = list(mu = list(), sigma = list()),
    formula_prior_list = list(mu = list(), sigma = list()),
    formula_scale_list = NULL,
    formula_random_prior_list = NULL,
    formula_random_effects_compile_list = NULL
  )
}

.bridge_formula_validation_design <- function(){

  formula_data <- data.frame(.row = 1)
  out <- lapply(c("mu", "sigma"), function(parameter){
    JAGS_formula(
      formula = ~ 1,
      parameter = parameter,
      data = formula_data,
      prior_list = list(intercept = prior("point", list(0)))
    )$formula_design
  })
  stats::setNames(out, c("mu", "sigma"))
}

.bridge_formula_validation_context <- function(inputs, fitted_design = NULL){

  fit <- list()
  if(is.null(fitted_design)){
    fitted_design <- .bridge_formula_validation_design()
  }
  attr(fit, "formula_design") <- fitted_design
  for(parameter in names(fitted_design)){
    scale <- .bt_formula_scale_finalize(fitted_design[[parameter]]$formula_scale,
      fitted_design[[parameter]], fitted_design[[parameter]]$prior_list)
    fitted_design[[parameter]]$formula_scale <- scale
  }
  attr(fit, "formula_design") <- fitted_design

  do.call(
    BayesTools:::.bt_JAGS_bridge_formula_context,
    c(list(fit = fit), inputs)
  )
}

test_that("bridge formula inputs require fully named unique required lists", {

  invalid_names <- list(
    unnamed = NULL,
    missing = c(NA_character_, "sigma"),
    empty = c("", "sigma"),
    duplicate = c("mu", "mu")
  )

  for(argument in c(
    "formula_list",
    "formula_data_list",
    "formula_prior_list"
  )){
    for(case in names(invalid_names)){
      inputs <- .bridge_formula_validation_inputs()
      if(is.null(invalid_names[[case]])){
        inputs[[argument]] <- unname(inputs[[argument]])
      }else{
        names(inputs[[argument]]) <- invalid_names[[case]]
      }

      expected <- if(identical(case, "duplicate")){
        paste0(
          "The '", argument,
          "' argument must not contain duplicate names"
        )
      }else{
        paste0(
          "The '", argument,
          "' argument must be a fully named list."
        )
      }
      expect_error(
        .bridge_formula_validation_context(inputs),
        expected,
        fixed = TRUE,
        info = paste(argument, case)
      )
    }
  }
})

test_that("bridge formula inputs validate explicitly supplied optional names", {

  invalid_names <- list(
    unnamed = NULL,
    missing = c(NA_character_, "sigma"),
    empty = c("", "sigma"),
    duplicate = c("mu", "mu"),
    unrecognized = c("mu", "tau")
  )

  for(argument in c(
    "formula_scale_list",
    "formula_random_prior_list",
    "formula_random_effects_compile_list"
  )){
    for(case in names(invalid_names)){
      inputs <- .bridge_formula_validation_inputs()
      inputs[[argument]] <- list(NULL, NULL)
      if(!is.null(invalid_names[[case]])){
        names(inputs[[argument]]) <- invalid_names[[case]]
      }

      expected <- if(identical(case, "duplicate")){
        paste0(
          "The '", argument,
          "' argument must not contain duplicate names"
        )
      }else if(identical(case, "unrecognized")){
        paste0(
          "The 'tau' objects are not recognized by the '",
          argument,
          "' argument."
        )
      }else{
        paste0(
          "The '", argument,
          "' argument must be a fully named list."
        )
      }
      expect_error(
        .bridge_formula_validation_context(inputs),
        expected,
        fixed = TRUE,
        info = paste(argument, case)
      )
    }
  }
})

test_that("bridge formula inputs preserve empty optional lists", {

  inputs <- .bridge_formula_validation_inputs()
  inputs$formula_scale_list <- list()
  inputs$formula_random_prior_list <- list()
  inputs$formula_random_effects_compile_list <- list()

  rebuildability <- do.call(
    BayesTools:::.bt_JAGS_bridge_formula_inputs_rebuildability,
    inputs
  )

  expect_identical(
    rebuildability,
    list(rebuildable = TRUE, detail = NULL)
  )
})

test_that("bridge formula name errors retain fitted-design mismatch context", {

  inputs <- .bridge_formula_validation_inputs()
  names(inputs$formula_prior_list) <- c("mu", "mu")

  expect_error(
    .bridge_formula_validation_context(inputs),
    paste0(
      "JAGS_bridgesampling() supplied formula-related inputs do not fully ",
      "match the fitted formula design. First mismatch: The ",
      "'formula_prior_list' argument must not contain duplicate names"
    ),
    fixed = TRUE
  )
})

test_that("bridge formula inputs cannot replace missing fitted metadata", {

  expect_error(
    do.call(
      BayesTools:::.bt_JAGS_bridge_formula_context,
      c(list(fit = list()), .bridge_formula_validation_inputs())
    ),
    paste0(
      "the fitted formula-design metadata are missing. Refit the model with ",
      "this version of BayesTools; supplied formula inputs cannot replace ",
      "fitted replay metadata."
    ),
    fixed = TRUE,
    class = "BayesTools_refit_required"
  )
})

.bridge_formula_prior_context <- function(multiply_by = NULL){

  formula_data <- data.frame(x = c(-1, 0, 1))
  formula_priors <- list(
    intercept = prior("normal", list(0, 1)),
    x = prior("normal", list(0, 1))
  )
  if(!is.null(multiply_by)){
    attr(formula_priors$x, "multiply_by") <- multiply_by
  }
  formula_output <- JAGS_formula(
    formula = ~ 1 + x,
    parameter = "mu",
    data = formula_data,
    prior_list = formula_priors
  )

  list(
    design = formula_output$formula_design,
    inputs = list(
      formula_list = list(mu = formula_output$formula),
      formula_data_list = list(mu = formula_data),
      formula_prior_list = list(mu = formula_priors),
      formula_scale_list = NULL,
      formula_random_prior_list = NULL,
      formula_random_effects_compile_list = NULL
    )
  )
}

test_that("bridge formula context compares semantic prior multiplier metadata", {

  multiplier_cases <- list(
    added = list(fitted = NULL, supplied = "sigma"),
    removed = list(fitted = "sigma", supplied = NULL),
    changed_name = list(fitted = "sigma", supplied = "tau"),
    changed_value = list(fitted = 2, supplied = 3)
  )

  for(case in names(multiplier_cases)){
    fitted <- .bridge_formula_prior_context(
      multiplier_cases[[case]]$fitted
    )
    supplied <- .bridge_formula_prior_context(
      multiplier_cases[[case]]$supplied
    )

    expect_error(
      .bridge_formula_validation_context(
        supplied$inputs,
        fitted_design = list(mu = fitted$design)
      ),
      paste0(
        "formula prior metadata differ for parameter 'mu', ",
        "prior 'mu_x'"
      ),
      fixed = TRUE,
      info = case
    )
  }
})

test_that("bridge formula context ignores nonsemantic prior attributes", {

  fitted <- .bridge_formula_prior_context("sigma")
  supplied <- .bridge_formula_prior_context("sigma")
  attr(fitted$design$prior_list$mu_x, "bridge_note") <- "fitted only"
  attr(supplied$inputs$formula_prior_list$mu$x, "bridge_note") <- "supplied only"

  expect_silent(
    context <- .bridge_formula_validation_context(
      supplied$inputs,
      fitted_design = list(mu = fitted$design)
    )
  )
  expect_s3_class(
    context$formula_design_list$mu,
    "BayesTools_formula_design"
  )
})

test_that("bridge formula context treats fitted source semantics as authoritative", {

  formula_data <- data.frame(
    id = factor(c("a", "b", "a"), levels = c("a", "b")),
    tau_factor = c(1, 2, 3)
  )
  fitted_source <- parameter_source(
    "tau",
    shape = "row",
    values = function(parameters, data, n_rows){
      data$tau_factor[seq_len(n_rows)]
    },
    inputs = character()
  )
  fitted_prior_random <- prior_random(
    id = random_block(sd_source = random_sd_source(fitted_source))
  )
  formula_priors <- list(intercept = prior("normal", list(0, 1)))
  formula <- ~ 1 + random(1 | id, name = "id", covariance = "diag")
  fitted <- JAGS_formula(
    formula = formula,
    parameter = "mu",
    data = formula_data,
    prior_list = formula_priors,
    prior_random = fitted_prior_random
  )
  fit <- list()
  completed_scale <- .bt_formula_scale_finalize(fitted$formula_scale, fitted$formula_design,
    fitted$prior_list)
  fitted$formula_design$formula_scale <- completed_scale
  attr(fit, "formula_design") <- list(mu = fitted$formula_design)
  context_args <- list(
    fit = fit,
    formula_list = list(mu = formula),
    formula_data_list = list(mu = formula_data),
    formula_prior_list = list(mu = formula_priors),
    formula_scale_list = NULL,
    formula_random_prior_list = list(mu = fitted_prior_random)
  )

  context <- do.call(
    BayesTools:::.bt_JAGS_bridge_formula_context,
    context_args
  )
  expect_identical(
    context$formula_design_list$mu,
    fitted$formula_design
  )
  expect_null(context$formula_data_list)

  changed_callback <- parameter_source(
    "tau",
    shape = "row",
    values = function(parameters, data, n_rows){
      2 * data$tau_factor[seq_len(n_rows)]
    },
    inputs = character()
  )
  callback_args <- context_args
  callback_args$formula_random_prior_list <- list(mu = prior_random(
    id = random_block(sd_source = random_sd_source(changed_callback))
  ))
  expect_error(
    do.call(
      BayesTools:::.bt_JAGS_bridge_formula_context,
      callback_args
    ),
    "SD sources or allocations, their declared inputs, or parameter_source(values = ) callbacks differ",
    fixed = TRUE,
    class = "BayesTools_refit_required"
  )
  expect_error(
    do.call(
      BayesTools:::.bt_JAGS_bridge_formula_context,
      callback_args
    ),
    paste0(
      "callbacks are compared by identity, including their environment, so inputs ",
      "built again by the same helper differ; omit the formula inputs to use the ",
      "stored design)."
    ),
    fixed = TRUE
  )

  source_data_args <- context_args
  source_data_args$formula_data_list$mu$tau_factor <- c(3, 2, 1)
  expect_error(
    do.call(
      BayesTools:::.bt_JAGS_bridge_formula_context,
      source_data_args
    ),
    "original formula source data differ for parameter 'mu'",
    fixed = TRUE
  )
})


test_that("bridge node pieces merge by name with the last assignment winning", {

  # The merge runs for every draw of a bridge. Its contract: first appearance
  # decides a node's position, the last assignment decides its value, and
  # empty or unnamed pieces contribute nothing.
  merged <- .bt_JAGS_bridge_merge_nodes(
    c(a = 1, b = 2),
    numeric(),
    c(3, 4),
    NULL,
    c(b = 20, c = 30),
    c(a = 10L)
  )
  expect_identical(merged, c(a = 10, b = 20, c = 30))
  expect_identical(.bt_JAGS_bridge_merge_nodes(), numeric())
  expect_identical(.bt_JAGS_bridge_merge_nodes(numeric(), c(1, 2)), numeric())
})


test_that("the cached bridge node layout reproduces the by-name merge", {

  # A bridge builds the node layout once and replays it by position. Every
  # state must give the vector the by-name merge builds, including repeated
  # names across pieces, matrix coordinates and logical values.
  state <- c("mu" = 0.5, "tau" = 1.25, "rho[1]" = 0.1)
  pieces <- list(
    prior_parameters = list(mu = 2.5, tau = 1.25),
    formula_prior_parameters = list(`mu_gamma` = c(1, 2, 3)),
    formula_parameters = list(mu = c(0.1, 0.2), flag = TRUE),
    add_parameter_values = list(block = matrix(1:6 / 2, nrow = 2L))
  )
  random_nodes <- c("tau" = 3.5, "sigma[2]" = 0.75)

  reference <- .bt_JAGS_bridge_context_nodes(
    state = state,
    prior_parameters = pieces$prior_parameters,
    formula_prior_parameters = pieces$formula_prior_parameters,
    formula_parameters = pieces$formula_parameters,
    add_parameter_values = pieces$add_parameter_values,
    random_nodes = random_nodes
  )

  node_cache <- new.env(parent = emptyenv())
  cached <- .bt_JAGS_bridge_context_nodes(
    state = state,
    prior_parameters = pieces$prior_parameters,
    formula_prior_parameters = pieces$formula_prior_parameters,
    formula_parameters = pieces$formula_parameters,
    add_parameter_values = pieces$add_parameter_values,
    random_nodes = random_nodes,
    node_cache = node_cache
  )
  expect_identical(cached, reference)

  # a second state of the same shape reuses the layout
  other_state <- state + 1
  other_pieces <- pieces
  other_pieces$formula_parameters$mu <- c(-1, -2)
  other_random <- random_nodes * 2
  expect_identical(
    .bt_JAGS_bridge_context_nodes(
      state = other_state,
      prior_parameters = other_pieces$prior_parameters,
      formula_prior_parameters = other_pieces$formula_prior_parameters,
      formula_parameters = other_pieces$formula_parameters,
      add_parameter_values = other_pieces$add_parameter_values,
      random_nodes = other_random,
      node_cache = node_cache
    ),
    .bt_JAGS_bridge_context_nodes(
      state = other_state,
      prior_parameters = other_pieces$prior_parameters,
      formula_prior_parameters = other_pieces$formula_prior_parameters,
      formula_parameters = other_pieces$formula_parameters,
      add_parameter_values = other_pieces$add_parameter_values,
      random_nodes = other_random
    )
  )

  # a different shape rebuilds the layout instead of replaying a stale one
  changed <- pieces
  changed$formula_parameters$mu <- c(0.1, 0.2, 0.3)
  expect_identical(
    .bt_JAGS_bridge_context_nodes(
      state = state,
      prior_parameters = changed$prior_parameters,
      formula_prior_parameters = changed$formula_prior_parameters,
      formula_parameters = changed$formula_parameters,
      add_parameter_values = changed$add_parameter_values,
      random_nodes = random_nodes,
      node_cache = node_cache
    ),
    .bt_JAGS_bridge_context_nodes(
      state = state,
      prior_parameters = changed$prior_parameters,
      formula_prior_parameters = changed$formula_prior_parameters,
      formula_parameters = changed$formula_parameters,
      add_parameter_values = changed$add_parameter_values,
      random_nodes = random_nodes
    )
  )

  # unnamed pieces have no position rule and return to the by-name merge
  unnamed_state <- unname(state)
  expect_identical(
    .bt_JAGS_bridge_context_nodes(
      state = unnamed_state,
      prior_parameters = pieces$prior_parameters,
      formula_prior_parameters = pieces$formula_prior_parameters,
      formula_parameters = pieces$formula_parameters,
      add_parameter_values = pieces$add_parameter_values,
      random_nodes = random_nodes,
      node_cache = node_cache
    ),
    .bt_JAGS_bridge_context_nodes(
      state = unnamed_state,
      prior_parameters = pieces$prior_parameters,
      formula_prior_parameters = pieces$formula_prior_parameters,
      formula_parameters = pieces$formula_parameters,
      add_parameter_values = pieces$add_parameter_values,
      random_nodes = random_nodes
    )
  )
})


test_that("the node selection takes unnamed nodes alike with and without the cache", {

  nodes <- c(a = 1, 2, c = 3)
  expect_identical(
    .bt_JAGS_bridge_select_nodes(nodes, c("", "c")),
    .bt_JAGS_bridge_select_nodes(nodes, c("", "c"), new.env(parent = emptyenv()))
  )
  expect_identical(
    unname(.bt_JAGS_bridge_select_nodes(nodes, c("", "c"))),
    c(2, 3)
  )
})

test_that("the rebuilt formula context neither merges nor reports the supplied data", {

  data <- data.frame(x = c(0.5, 1, 2, 3))
  formula_prior <- list(
    intercept = prior("normal", list(0, 1)),
    x = prior("normal", list(0, 1))
  )
  fitted <- JAGS_formula(~ 1 + x, "mu", data, formula_prior)
  fit <- coda::mcmc(matrix(0, 20L, 2L, dimnames = list(NULL, c("mu_intercept", "mu_x"))))
  attr(fit, "prior_list") <- fitted$prior_list
  attr(fit, "formula_design") <- list(mu = fitted$formula_design)
  fit <- attach_test_parameter_map(fit)

  # a data column named like a generated JAGS data entry used to be reported as
  # "conflicting data" although the rebuilt data lists are never used
  conflicting <- data
  conflicting[["N_mu"]] <- c(9, 9, 9, 9)
  rebuilt <- .bt_JAGS_bridge_rebuild_formula_context(
    fit = fit,
    formula_list = list(mu = fitted$formula),
    formula_data_list = list(mu = conflicting),
    formula_prior_list = list(mu = formula_prior),
    formula_scale_list = NULL,
    formula_random_prior_list = NULL
  )
  expect_identical(names(rebuilt), "formula_design_list")
  expect_identical(names(rebuilt$formula_design_list), "mu")
})

test_that("the cached node selection keeps the availability check", {

  nodes <- c(a = 1, b = 2, c = 3)
  node_cache <- new.env(parent = emptyenv())

  expect_identical(
    .bt_JAGS_bridge_select_nodes(nodes, c("c", "a"), node_cache),
    .bt_JAGS_bridge_select_nodes(nodes, c("c", "a"))
  )
  # replayed selection on a second state of the same layout
  expect_identical(
    .bt_JAGS_bridge_select_nodes(c(a = 10, b = 20, c = 30), c("c", "a"),
                                 node_cache),
    c(c = 30, a = 10)
  )
  # a different request and a missing node are rejected as before
  expect_identical(
    .bt_JAGS_bridge_select_nodes(nodes, "b", node_cache),
    c(b = 2)
  )
  expect_error(
    .bt_JAGS_bridge_select_nodes(nodes, c("a", "d"), node_cache),
    "Requested bridge context node(s) are unavailable: 'd'.",
    fixed = TRUE
  )
  expect_error(
    .bt_JAGS_bridge_select_nodes(c(a = 1), c("a", "d"), node_cache),
    "Requested bridge context node(s) are unavailable: 'd'.",
    fixed = TRUE
  )
})


test_that("the cached bridge node information reproduces the per-draw build", {

  # The node information is built once per bridge and replayed by the shape of
  # the pieces that decide the node names (as the node layout is). Every state
  # must give the table the uncached build gives.
  state <- c("mu" = 0.5, "tau" = 1.25, "rho[1]" = 0.1)
  pieces <- list(
    prior_parameters = list(mu = 2.5, tau = 1.25),
    formula_prior_parameters = list(`mu_gamma` = c(1, 2, 3)),
    formula_parameters = list(mu = c(0.1, 0.2), flag = TRUE),
    add_parameter_values = list(block = matrix(1:6 / 2, nrow = 2L))
  )
  random <- list(
    mu = list(
      study = list(
        nodes = c("study[1]" = 0.1, "study[2]" = 0.2, "tau" = 3.5),
        allocation = list(weights = list(c("w[1]" = 0.5, "w[2]" = 0.5)))
      ),
      site = list(nodes = c("site[1]" = 1, "study[2]" = 2), allocation = NULL)
    )
  )
  node_info <- function(state, pieces, random, node_cache = NULL){
    .bt_JAGS_bridge_context_node_info(
      state = state,
      prior_parameters = pieces$prior_parameters,
      formula_prior_parameters = pieces$formula_prior_parameters,
      formula_parameters = pieces$formula_parameters,
      add_parameter_values = pieces$add_parameter_values,
      random = random,
      node_cache = node_cache
    )
  }

  builds <- 0L
  build <- .bt_JAGS_bridge_build_node_info
  testthat::local_mocked_bindings(
    .bt_JAGS_bridge_build_node_info = function(...){
      builds <<- builds + 1L
      build(...)
    },
    .package = "BayesTools"
  )

  reference <- node_info(state, pieces, random)
  expect_gt(nrow(reference), length(state))
  expect_true(all(c("state", "prior_parameters", "formula_prior_parameters",
                    "formula_parameters", "add_parameters", "random") %in% reference$source))
  expect_identical(builds, 1L)

  node_cache <- new.env(parent = emptyenv())
  expect_identical(node_info(state, pieces, random, node_cache), reference)
  expect_identical(builds, 2L)

  # draws of the same shape (other values) are answered without a build
  other_pieces <- pieces
  other_pieces$formula_parameters$mu <- c(-1, -2)
  other_pieces$add_parameter_values$block <- matrix(6:1 / 3, nrow = 2L)
  other_random <- random
  other_random$mu$study$nodes[] <- 9
  expect_identical(node_info(state + 1, other_pieces, other_random, node_cache), reference)
  expect_identical(node_info(state, pieces, random, node_cache), reference)
  expect_identical(builds, 2L)

  # every change of a shape that decides a node name rebuilds the table, and it
  # equals the uncached build of the changed pieces
  rebuilds <- list(
    state_name = list(state = stats::setNames(state, c("mu", "tau", "rho[2]")), pieces = pieces, random = random),
    length = list(state = state, pieces = {
      out <- pieces
      out$formula_parameters$mu <- c(0.1, 0.2, 0.3)
      out
    }, random = random),
    dimension = list(state = state, pieces = {
      out <- pieces
      out$add_parameter_values$block <- matrix(1:6 / 2, nrow = 3L)
      out
    }, random = random),
    piece_name = list(state = state, pieces = {
      out <- pieces
      names(out$prior_parameters) <- c("mu", "sigma")
      out
    }, random = random),
    list_of_a_piece = list(state = state, pieces = {
      out <- pieces
      out$formula_prior_parameters <- list()
      out$prior_parameters$`mu_gamma` <- c(1, 2, 3)
      out
    }, random = random),
    dropped_piece = list(state = state, pieces = {
      out <- pieces
      out$formula_parameters$flag <- "text"
      out
    }, random = random),
    random_node = list(state = state, pieces = pieces, random = {
      out <- random
      names(out$mu$study$nodes)[1L] <- "study[9]"
      out
    }),
    random_block = list(state = state, pieces = pieces, random = {
      out <- random
      names(out$mu) <- c("study", "other")
      out
    }),
    allocation = list(state = state, pieces = pieces, random = {
      out <- random
      names(out$mu$study$allocation$weights[[1L]]) <- c("w[1]", "w[3]")
      out
    }),
    no_random = list(state = state, pieces = pieces, random = list())
  )
  for(name in names(rebuilds)){
    changed <- rebuilds[[name]]
    before <- builds
    cached <- node_info(changed$state, changed$pieces, changed$random, node_cache)
    expect_identical(builds, before + 1L, info = name)
    expect_identical(cached, node_info(changed$state, changed$pieces, changed$random), info = name)
    expect_false(identical(cached, reference), info = name)
    # and the cache now serves that shape
    before <- builds
    expect_identical(node_info(changed$state, changed$pieces, changed$random, node_cache), cached, info = name)
    expect_identical(builds, before, info = name)
  }

  # without a cache every call builds
  before <- builds
  node_info(state, pieces, random)
  node_info(state, pieces, random)
  expect_identical(builds, before + 2L)
})
