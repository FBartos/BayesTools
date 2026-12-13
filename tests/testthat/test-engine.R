test_that("a seeded JAGS run owns exactly the requested retained iterations", {
  program <- "model { mu ~ dnorm(0, 1)
    for (i in 1:N) { y[i] ~ dnorm(mu, 1) }
  }"
  inputs <- list(y = c(-.2, 0, .2), N = 3L)
  fit <- function(n) {
    bt_run(program, inputs, "mu", chains = 2L, sample = n, burnin = 20L,
           adapt = 50L, thin = 3L, seed = 42L,
           inits = list(list(mu = 1), list(mu = -1)))
  }

  set.seed(29)
  before <- .Random.seed
  run <- fit(500L)
  expect_identical(.Random.seed, before)
  expect_s3_class(run, "bt_run")
  expect_s3_class(run$chains, "mcmc.list")
  expect_identical(run$program, program)
  expect_identical(run$data, inputs)
  expect_identical(run$monitor, "mu")
  expect_length(run$chains, 2L)
  expect_length(run$end_state, 2L)
  for (i in 1:2) {
    chain <- run$chains[[i]]
    expect_identical(dim(chain), c(500L, 1L))
    expect_identical(colnames(chain), "mu")
    expect_equal(attr(chain, "mcpar"), c(211, 1708, 3))
    expect_true(length(run$end_state[[i]]$.RNG.state) > 0L)
    expect_identical(run$end_state[[i]]$.RNG.name, "base::Super-Duper")
  }
  expect_false(identical(run$chains[[1L]], run$chains[[2L]]))
  # The full conditional is N(0, 1/4) and independent of the previous
  # draw. Check mean and variance against six Monte Carlo standard errors.
  draws <- as.numeric(as.matrix(run$chains))
  expect_lt(abs(mean(draws)), 6 * .5 / sqrt(length(draws)))
  expect_lt(abs(stats::var(draws) - .25), 6 * .25 * sqrt(2 / (length(draws) - 1)))
  expect_identical(fit(500L), run)

  bytes <- serialize(run, NULL)
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  saveRDS(run, saved)
  extended <- bt_extend(run, 30L)
  expect_identical(serialize(run, NULL), bytes)
  expect_identical(bt_extend(readRDS(saved), 30L), extended)
  expect_identical(extended$sample, 530L)
  expect_equal(attr(extended$chains[[1L]], "mcpar"), c(211, 1798, 3))
  expect_identical(extended$extensions[[1L]]$sample, 30L)
  whole <- fit(530L)
  expect_identical(extended$chains, whole$chains)
  expect_identical(extended$end_state, whole$end_state)
  expect_identical(bt_extend(extended, 10L)$chains, fit(540L)$chains)
})

test_that("the engine preserves arrays, one-row matrices and unmonitored state", {
  program <- "model {
    for (i in 1:N) {
      theta[i] ~ dnorm(mu, 1)
      y[i] ~ dnorm(theta[i], 1)
    }
    mu ~ dnorm(0, 1)
    contrast <- theta[1] - theta[2]
  }"
  inputs <- list(y = c(.5, -.2), N = 2L)
  attr(inputs$y, "foreign") <- new.env()
  run <- bt_run(program, inputs, c("theta", "contrast"), chains = 1L, sample = 1L,
                burnin = 0L, adapt = 0L, seed = 7L, inits = list(theta = c(.1, -.1)))
  expect_identical(dim(run$chains[[1L]]), c(1L, 3L))
  expect_null(attr(run$data$y, "foreign"))
  expect_true("mu" %in% names(run$end_state[[1L]]))
  extended <- bt_extend(run, 12L)
  values <- as.matrix(extended$chains)
  expect_setequal(colnames(values), c("theta[1]", "theta[2]", "contrast"))
  expect_equal(values[, "contrast"], values[, "theta[1]"] - values[, "theta[2]"])
  expect_identical(extended, bt_extend(unserialize(serialize(run, NULL)), 12L))

  check_plain <- function(x) {
    if (is.environment(x) || is.function(x) || typeof(x) == "externalptr") return(FALSE)
    if (is.list(x) && !all(vapply(x, check_plain, logical(1)))) return(FALSE)
    all(vapply(attributes(x), check_plain, logical(1)))
  }
  expect_true(check_plain(extended))
})

test_that("adaptation can be repeated after restoring the run", {
  run <- bt_run("model { mu ~ dt(0, 1, 3); y ~ dnorm(mu, 1) }",
                list(y = .1), "mu", chains = 2L, sample = 100L,
                burnin = 50L, adapt = 500L, seed = 11L)
  next_run <- bt_extend(run, 50L, adapt = 500L)
  expect_identical(bt_extend(unserialize(serialize(run, NULL)), 50L, adapt = 500L), next_run)
  expect_identical(next_run$extensions[[1L]]$adapt, 500L)
  for (i in 1:2) {
    expect_identical(as.matrix(next_run$chains[[i]])[1:100, , drop = FALSE],
                     as.matrix(run$chains[[i]]))
    expect_equal(attr(next_run$chains[[i]], "mcpar"), c(551, 700, 1))
  }
})

test_that("invalid inputs and missing monitors fail explicitly", {
  program <- "model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }"
  use <- function(data = list(y = .5), monitor = "mu", ...) {
    bt_run(program, data, monitor, burnin = 0L, adapt = 0L, ...)
  }
  for (data in list(list(.5), list(y = 0, y = 1), list(y = Inf), list(y = NaN),
                    list(y = factor("a")), list(y = numeric()), list(y = function() .5))) {
    expect_error(use(data = data, sample = 2L), class = "bt_engine_request_error")
  }
  for (n in list(0, -1, 1.1, NA_real_, Inf, TRUE, "1", c(1, 2), 2^31)) {
    expect_error(use(sample = n), class = "bt_engine_request_error")
  }
  expect_error(use(sample = 2L, thin = 2^30), class = "bt_engine_request_error")
  expect_error(use(sample = 2L, chains = 2L, inits = list(list(mu = 0))), class = "bt_engine_request_error")
  expect_error(use(sample = 2L, inits = list(.RNG.seed = 7)), class = "bt_engine_request_error")
  expect_error(use(sample = 2L, inits = function() list()), class = "bt_engine_request_error")
  expect_error(use(sample = 2L, monitor = c("mu", "mu")), class = "bt_engine_monitor_error")
  expect_error(use(sample = 2L, monitor = c("mu", "missing")), "missing", class = "bt_engine_monitor_error")
  expect_error(use(sample = 2L, monitor = "missing"), "missing", class = "bt_engine_monitor_error")
  expect_error(use(sample = 2L, data = list(y = 0, unused = 1)), class = "bt_engine_backend_error")
  expect_error(bt_run("data { y ~ dnorm(0,1) } model { mu ~ dnorm(y,1) }", list(), "mu"),
               class = "bt_engine_request_error")
})

test_that("extension rejects altered sources before calling JAGS", {
  run <- bt_run("model { mu ~ dnorm(0,1); y ~ dnorm(mu,1) }", list(y = 1),
                "mu", chains = 2L, sample = 6L, burnin = 0L, adapt = 0L, seed = 7L)
  expect_error(bt_extend(list(mcmc = run$chains), 1L), class = "bt_engine_source_error")
  expect_error(bt_extend(run, 1L, adapt = -1), class = "bt_engine_request_error")
  expect_error(bt_extend(run, .Machine$integer.max), class = "bt_engine_request_error")
  for (change in list(
    function(x) { x$version <- 0L; x },
    function(x) { x$data$y <- 2; x },
    function(x) { x$program <- "model {}"; x },
    function(x) { x$chains[[1L]][1L, 1L] <- 999; x },
    function(x) { x$end_state <- rev(x$end_state); x },
    function(x) { x$end_state[[1L]]$.RNG.state <- NULL; x }
  )) {
    expect_error(bt_extend(change(run), 1L), class = "bt_engine_source_error")
  }
})

test_that("discarding a warm-up block retains the terminal state and draw order", {
  program <- "model { x ~ dnorm(0, 1) }"
  pilot <- bt_run(program, list(), "x", chains = 2L, sample = 18L, burnin = 0L,
                  thin = 2L, adapt = 0L, seed = 102L)
  complete <- bt_extend(pilot, 9L)
  sampling <- bt_extend(pilot, 9L, discard_previous = TRUE)
  expect_equal(sampling$burnin, 18)
  expect_equal(sampling$end_state, complete$end_state)
  for (i in 1:2) {
    expect_identical(as.numeric(sampling$chains[[i]]), as.numeric(complete$chains[[i]][19:27, ]))
  }
  expect_error(bt_extend(pilot, 1L, discard_previous = NA), class = "bt_engine_error")
})
