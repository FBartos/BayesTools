test_that("summaries of plain draws follow their definitions", {
  set.seed(1)
  x <- cbind(a = stats::rnorm(400), b = stats::rexp(400))
  chain <- rep(1:2, each = 200)
  result <- bt_summary(x, c(.1, .5), chain = chain)
  expect_equal(result$sd, unname(apply(x, 2, stats::sd)))
  expect_equal(unname(as.matrix(result[c("q0.1", "q0.5")])), unname(t(apply(x, 2, stats::quantile, c(.1, .5)))))
  expect_equal(result[c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat")], bt_chain_stats(x, chain)[-1])
  expect_equal(bt_quantiles(x, c(.1, .5)), t(apply(x, 2, stats::quantile, c(.1, .5))), ignore_attr = TRUE)
  expect_equal(bt_summary(bt_draws(x), c(.1, .5))[["q0.1"]], unname(apply(x, 2, stats::quantile, .1, type = 1)))
  weight <- rep(1:2, each = 200)
  center <- sum(weight * x[, "a"]) / 600
  expect_equal(bt_summary(bt_draws(x, log_weights = log(weight)))$sd[1], sqrt(sum(weight * (x[, "a"] - center)^2) / 600))
  expect_true(is.na(bt_summary(x[1, , drop = FALSE])$sd[1]))

  y <- x
  y[1:100, "b"] <- NA
  expect_error(bt_summary(y), class = "bt_samples_error")
  part <- bt_summary(y, .5, chain = chain, na.rm = TRUE)
  expect_equal(part$mean, c(mean(x[, "a"]), mean(x[-(1:100), "b"])))
  expect_true(is.na(part$ESS[2]))
  y[, "b"] <- NA
  expect_true(all(is.na(bt_summary(y, .5, na.rm = TRUE)[2, -1])))

  heavy <- bt_summary(abs(x), .5, chain = chain, tails = c(a = 1.5, b = 1))
  expect_true(all(is.na(heavy[c("sd", "MCMC_error", "MCMC_SD_error")])))
  expect_identical(is.na(heavy$mean), c(FALSE, TRUE))
  expect_equal(heavy$ESS, bt_chain_stats(log(abs(x)), chain)$ESS)
})

test_that("convergence checks name the statistics that failed", {
  statistics <- data.frame(parameter = c("a", "b", "c", "d"), MCMC_error = c(.1, .2, NA, .1), MCMC_SD_error = c(.01, .02, NA, .01),
                           ESS = c(1000, 250, NA, 600), R_hat = c(1, 1.2, NA, 1))
  result <- bt_check_convergence(statistics, bt_convergence_checks())
  expect_identical(result$failed, c(b = "ESS, R_hat", c = "ESS unavailable, R_hat unavailable"))
  expect_equal(result$growth, 2)
  expect_named(bt_check_convergence(statistics, bt_convergence_checks(), FALSE)$failed, "b")
  expect_named(bt_check_convergence(statistics, bt_convergence_checks(NULL, NULL, max_error = .15), "c")$failed, c("b", "c"))
  # An error twice the limit needs four times the draws.
  expect_equal(bt_check_convergence(statistics, bt_convergence_checks(NULL, NULL, max_error = .1), FALSE)$growth, 4)
  expect_length(bt_check_convergence(statistics, bt_convergence_checks(NULL, NULL))$failed, 0)
  expect_error(bt_convergence_checks(max_Rhat = .9), class = "bt_engine_control_error")
  expect_error(bt_autofit_control(max_time = list(time = 1, unit = "minutes")), class = "bt_engine_control_error")
  expect_error(bt_autofit_control(sample_extend = 1.5), class = "bt_engine_control_error")
  expect_null(bt_autofit_control(max_time = NULL)$max_time)
})

test_that("automatic fitting extends, stops and discards the warm-up", {
  model <- bt_model("model{ y ~ dnorm(x, 1) }", list(y = 1), list(x = prior("normal", list(0, 1))))
  calls <- 0L
  assess <- function(fit, checks, required) {
    calls <<- calls + 1L
    bt_check_convergence(bt_chain_stats(as.matrix(fit$population), bt_sample_info(fit$population)$chain), checks, required)
  }
  settings <- list(model, chains = 2L, sample = 100L, burnin = 100L, adapt = 50L, seed = 1L)
  fit <- function(...) do.call(bt_autofit, c(settings, list(control = bt_autofit_control(...), assess = assess)))
  result <- fit(min_ESS = 1500, sample_extend = 400)
  expect_identical(result$execution$sample, 900L)
  expect_identical(calls, 3L)
  expect_identical(fit(min_ESS = 1e6, max_extend = 2, sample_extend = 50)$execution$sample, 200L)
  expect_identical(fit(min_ESS = 1e6, max_time = list(time = 0, unit = "secs"))$execution$sample, 100L)
  # The first draws are those of an ordinary fit unless the warm-up is screened.
  plain <- do.call(bt_fit, settings)
  expect_identical(as.matrix(result$population)[1:100, ], as.matrix(plain$population)[1:100, ])
  screened <- fit(min_ESS = 1, burnin_max_Rhat = "auto")
  expect_identical(screened$execution$sample, 100L)
  assess <- function(...) list(failed = c(x = "R_hat"), growth = 2)
  expect_warning(late <- fit(max_extend = 0, burnin_max_Rhat = 1, burnin_extend = 20, burnin_max_extend = 2), "Warm-up R-hat", class = "bt_autofit_warning")
  expect_identical(late$execution$sample, 100L)
  expect_equal(late$execution$burnin, 0 + 100 + 2 * 20)
  # Twice the draws at most, and at least 1,000.
  expect_equal(bt_extension_draws(list(execution = list(sample = 5000)), 1.5), 2800)
  expect_equal(bt_extension_draws(list(execution = list(sample = 5000)), Inf), 10000)
  expect_equal(bt_extension_draws(list(execution = list(sample = 100)), 5), 1000)
})

test_that("a failed initialization is repeated with the next seed", {
  seeds <- NULL
  local_mocked_bindings(bt_fit = function(model, ..., seed) {
    seeds <<- c(seeds, seed)
    if (length(seeds) < 3L) .engine_error("no start", "backend")
    "fit"
  }, bt_autoextend = function(fit, ...) fit)
  run <- function(...) bt_autofit("model", seed = 5L, control = bt_autofit_control(...), assess = NULL)
  expect_identical(suppressWarnings(run()), "fit")
  expect_equal(seeds, 5:7)
  seeds <- NULL
  expect_warning(expect_error(run(restarts = 1), class = "bt_engine_backend_error"), "Retrying", class = "bt_autofit_warning")
  expect_equal(seeds, 5:6)
})

test_that("a parameter that never moves fails whatever its statistics are", {
  set.seed(1)
  statistics <- bt_chain_stats(cbind(a = stats::rnorm(4000), b = stats::rbinom(4000, 1, .5) * .3), rep(1:2, each = 2000))
  expect_length(bt_check_convergence(statistics, bt_convergence_checks())$failed, 0)
  check <- bt_check_convergence(statistics, bt_convergence_checks(), frozen = "b")
  expect_identical(check, list(failed = c(b = "constant draws"), growth = 2))
  expect_identical(bt_check_convergence(statistics, bt_convergence_checks(NULL, NULL), frozen = "b"), check)
})

test_that("limits that no fit can reach are refused", {
  expect_error(bt_convergence_checks(max_error = 0), "positive", class = "bt_engine_control_error")
  expect_error(bt_convergence_checks(max_SD_error = 1.5), "at most one", class = "bt_engine_control_error")
  stuck <- bt_chain_stats(cbind(x = rep(1:2, each = 50)), rep(1:2, each = 50))
  expect_identical(bt_check_convergence(stuck, bt_convergence_checks(min_ESS = 0))$growth, 2)
  expect_named(bt_check_convergence(stuck, bt_convergence_checks(NULL, NULL, max_error = 1))$failed, "x")
})

test_that("the first attempt has the seed of the model and the time limit holds after the checks", {
  model <- bt_model("model { y ~ dnorm(x, 1) }", list(y = 1), list(x = prior("normal", list(0, 1))))
  passes <- function(fit, checks, required) list(failed = character(), growth = 1)
  fit <- bt_autofit(model, chains = 1L, sample = 20, burnin = 10, adapt = 10, seed = -17L, control = bt_autofit_control(), assess = passes)
  expect_equal(as.matrix(fit$population), as.matrix(bt_fit(model, chains = 1L, sample = 20, burnin = 10, adapt = 10, seed = -17L)$population))
  slow <- function(fit, checks, required) { Sys.sleep(.2); list(failed = c(x = "ESS"), growth = 2) }
  control <- bt_autofit_control(max_time = list(time = .1, unit = "secs"), sample_extend = 10)
  expect_identical(nrow(as.matrix(bt_autoextend(fit, control, slow)$population)), 20L)
})

test_that("weighted draws have no statistics of the chains", {
  draws <- bt_draws(cbind(x = stats::rnorm(40)), log_weights = rep(0:1, 20))
  expect_error(bt_summary(draws, chain = rep(1:2, each = 20)), "equal weights")
})
