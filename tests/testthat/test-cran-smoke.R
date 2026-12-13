skip_if_not_test_profile("cran")

# The only tests CRAN runs (tests/testthat.R): the package and its native code
# load, every registered method resolves, and the JAGS module compiles and
# samples. Full behavior is covered by the other profiles.

test_that("native routines and S3 methods are registered", {

  dll <- getLoadedDLLs()[["BayesTools"]]
  expect_false(is.null(dll))
  registered <- getDLLRegisteredRoutines(dll)[[".Call"]]
  expect_setequal(.BayesTools_native_symbols(), names(registered))

  # columns: generic, class, method, and the package of a foreign generic. The
  # declarations come from the NAMESPACE file: tests that register mock methods
  # at run time add rows holding functions to the live namespace table
  path     <- find.package("BayesTools")
  methods  <- parseNamespaceFile(basename(path), dirname(path))[["S3methods"]]
  resolved <- vapply(seq_len(nrow(methods)), function(i){
    owner <- if(is.na(methods[i, 4L])) "BayesTools" else methods[i, 4L]
    !is.null(getS3method(methods[i, 1L], methods[i, 2L], optional = TRUE,
                         envir = asNamespace(owner)))
  }, logical(1))
  expect_identical(methods[!resolved, 3L], character())

  exports <- getNamespaceExports("BayesTools")
  missing <- exports[!vapply(exports, exists, logical(1),
                             envir = asNamespace("BayesTools"), inherits = FALSE)]
  expect_identical(missing, character())
})

test_that("the JAGS module compiles, samples, and bridges a minimal model", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  expect_true(isTRUE(BayesTools_load_JAGS_module(quiet = TRUE, warn = TRUE)))

  # the priors, the LKJ block, a gate on z (closed: z is drawn from its prior),
  # and a block of theta and phi use every distribution, function, and sampler
  # of the module; the improper priors of mu and tau have data below them
  mu  <- prior_jeffreys("location")
  tau <- prior_jeffreys("scale")
  attr(mu, "init_range")  <- c(-1, 1)
  attr(tau, "init_range") <- c(0.5, 2)
  prior_list <- list(
    theta = prior("moment", list(mode = .5)),
    phi   = prior("invmoment", list(mode = .5, df = 6)),
    sigma = prior("invgamma", list(2, 1)),
    mu    = mu,
    tau   = tau
  )
  y <- c(-0.8, 0.1, 0.4, 1.3)
  lkj <- JAGS_lkj_corr_cholesky("Omega", K = 3, eta = 1, include_correlation = TRUE)
  ordered <- "Omega_L_ordered[1:9] <- bt_lkj_cholesky_ordered(Omega_lkj_u[1:3], 3, position[1:3])"
  gate <- "z ~ dnorm(0, 1)\ngate_marker ~ dbt_gate(z, 0)"

  likelihood <- "for(i in 1:4){ y[i] ~ dnorm(mu, 1 / pow(tau, 2)) }"
  model <- bt_model(
    syntax = paste0("model{\n", lkj$syntax, ordered, "\n", gate, "\n", likelihood, "\n}"),
    data = list(position = c(3, 1, 2), gate_marker = 0, y = y),
    priors = prior_list,
    monitor = c(lkj$monitor, "Omega_lkj_u", "Omega_L_ordered")
  )
  fit <- suppressWarnings(bt_fit(model,
    chains = 1, adapt = 100, burnin = 100, sample = 500,
    silent = TRUE, seed = 1, sampler_blocks = list(c("theta", "phi"))
  ))
  expect_s3_class(fit, "bt_fit")
  expect_s3_class(fit, "BayesTools_fit")
  expect_identical(attr(fit, "sampler_declarations")$blocks$node, c("theta", "phi"))
  expect_true("BayesTools" %in% attr(fit, "jags_modules"))
  samples <- as.matrix(coda::as.mcmc(fit))
  expect_true(all(c("theta", "phi", "sigma", "mu", "tau") %in% colnames(samples)))
  expect_true(all(is.finite(samples)))
  expect_true(all(samples[, "sigma"] > 0))
  expect_true(all(samples[, "tau"] > 0))
  # the ordered factor of the module is the R kernel (JAGS flattens row by row)
  u <- samples[, paste0("Omega_lkj_u[", 1:3, "]"), drop = FALSE]
  expected <- .bt_lkj_cholesky_cpc_u_to_L_ordered(u, K = 3, position = c(3, 1, 2))
  expect_identical(
    unname(samples[, paste0("Omega_L_ordered[", 1:9, "]"), drop = FALSE]),
    matrix(aperm(expected, c(1L, 3L, 2L)), nrow = nrow(u))
  )

  marglik <- JAGS_bridgesampling(
    fit           = fit,
    log_posterior = function(parameters, data){
      sum(stats::dnorm(data$y, parameters$mu, parameters$tau, log = TRUE))
    },
    data          = list(y = y),
    prior_list    = prior_list,
    seed          = 1
  )
  expect_s3_class(marglik, "BayesTools_marglik")
  expect_true(is.finite(marglik$logml))
  expect_identical(marglik$improper_priors, c(mu = "location", tau = "scale"))
})
