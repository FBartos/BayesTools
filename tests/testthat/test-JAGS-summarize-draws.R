skip_if_not_test_profile("unit")

# ============================================================================ #
# TEST FILE: JAGS_summarize_draws()
# ============================================================================ #
#
# PURPOSE:
#   The summary of a matrix of draws equals the rows the estimates table
#   prints for the same draws: estimates, MCMC error, ESS and R-hat, the
#   equal-occupancy R-hat of an indicator, and the blanks of an indicator and
#   of a constant column.
# ============================================================================ #

# Two chains of a normal coefficient, a spike-and-slab coefficient with its
# indicator (each chain includes it in a quarter of its draws, in another
# order), and a constant coefficient; and the fit that carries them.
summarize_draws_fixture <- function(){

  set.seed(3)
  n_iter <- 200L
  occupancy <- c(rep(0, 150L), rep(1, 50L))
  chains <- lapply(1:2, function(chain){
    indicator <- if(chain == 1L) occupancy else rev(occupancy)
    coda::mcmc(cbind(
      mu             = rnorm(n_iter, 1, 0.5),
      beta           = ifelse(indicator == 1, rnorm(n_iter, 0.4, 0.1), 0),
      beta_indicator = indicator,
      gamma          = rep(2, n_iter)
    ))
  })
  priors <- list(
    mu    = prior("normal", list(0, 1)),
    beta  = prior_spike_and_slab(prior("normal", list(0, 1))),
    gamma = prior("normal", list(0, 1))
  )
  fit <- test_fit_from_chains(coda::mcmc.list(chains))
  attr(fit, "prior_list") <- priors
  attr(fit, "parameter_map") <- .bt_build_parameter_map(
    columns = colnames(chains[[1L]]), prior_list = priors)
  fit <- .bt_attach_fit_contract(.bt_attach_draw_geometry(fit))

  list(fit = fit, draws = do.call(rbind, lapply(chains, as.matrix)))
}

test_that("JAGS_summarize_draws() gives the rows of the estimates table", {

  fixture <- summarize_draws_fixture()
  table   <- runjags_estimates_table(fixture$fit)
  draws   <- fixture$draws
  # the table labels the indicator row by its coefficient
  expect_identical(rownames(table), c("mu", "beta", "beta (inclusion)", "gamma"))
  colnames(draws) <- rownames(table)

  summary <- JAGS_summarize_draws(draws, n_chains = 2, indicator = c(FALSE, FALSE, TRUE, FALSE))
  expect_s3_class(summary, c("BayesTools_table", "BayesTools_runjags_summary"))
  expect_identical(as.matrix(as.data.frame(summary)), as.matrix(as.data.frame(table)))
  expect_identical(capture.output(print(summary)), capture.output(print(table)))

  # the indicator visits 0 and 1 equally often in both chains: R-hat 1, and
  # its SD and quantiles are blank
  expect_identical(summary["beta (inclusion)", "R_hat"], 1)
  expect_true(all(is.na(summary["beta (inclusion)", c("SD", "0.025", "0.5", "0.975")])))
  expect_identical(summary["beta (inclusion)", "Mean"], 0.25)
  # a constant column: no error ratio, no R-hat, and an ESS of 0
  expect_identical(unlist(summary["gamma", c("Mean", "SD", "MCMC_error", "ESS")], use.names = FALSE),
                   c(2, 0, 0, 0))
  expect_true(all(is.na(summary["gamma", c("MCMC_SD_error", "R_hat")])))
})

test_that("JAGS_summarize_draws() follows the rules of the tables for chains, quantiles, and missing draws", {

  draws <- summarize_draws_fixture()$draws[, c("mu", "beta")]

  # one chain: no R-hat; the other diagnostics are those of the pooled chain
  one <- JAGS_summarize_draws(draws, n_chains = 1, probs = c(0.1, 0.9))
  expect_identical(colnames(one), c("Mean", "SD", "0.1", "0.9", "MCMC_error", "MCMC_SD_error", "ESS", "R_hat"))
  expect_identical(attr(one, "type"),
                   c(rep("estimate", 4L), "MCMC_error", "MCMC_SD_error", "ESS", "R_hat"))
  expect_true(all(is.na(one$R_hat)))
  expect_equal(one$ESS, unname(coda::effectiveSize(coda::mcmc(draws))), tolerance = 1e-12)
  expect_equal(unlist(one["mu", c("0.1", "0.9")], use.names = FALSE),
               unname(stats::quantile(draws[, "mu"], c(0.1, 0.9))), tolerance = 1e-12)

  # an indicator flag for all columns of indicators
  indicators <- summarize_draws_fixture()$draws[, c("beta_indicator", "beta_indicator")]
  colnames(indicators) <- c("first", "second")
  indicators[, "second"] <- 1 - indicators[, "second"]
  all_indicators <- JAGS_summarize_draws(indicators, n_chains = 2, indicator = TRUE)
  expect_true(all(is.na(all_indicators[, c("SD", "0.025", "0.5", "0.975")])))
  expect_identical(all_indicators$Mean, c(0.25, 0.75))
  expect_identical(
    as.matrix(as.data.frame(all_indicators)),
    as.matrix(as.data.frame(JAGS_summarize_draws(indicators, n_chains = 2, indicator = c(TRUE, TRUE))))
  )

  # a column that is undefined in some draws is summarized over its defined
  # draws, without MCMC diagnostics
  undefined <- draws
  undefined[1:10, "beta"] <- NA
  partial <- JAGS_summarize_draws(undefined, n_chains = 2)
  expect_equal(partial["beta", "Mean"], mean(undefined[, "beta"], na.rm = TRUE), tolerance = 1e-12)
  expect_true(all(is.na(partial["beta", c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat")])))
  expect_false(anyNA(partial["mu", ]))
})

test_that("JAGS_summarize_draws() refuses malformed input", {

  draws <- summarize_draws_fixture()$draws

  expect_error(JAGS_summarize_draws(as.data.frame(draws), 2), "'draws' must be a numeric matrix.", fixed = TRUE)
  expect_error(JAGS_summarize_draws(unname(draws), 2),
               "'draws' must have a non-empty name for every column.", fixed = TRUE)
  expect_error(JAGS_summarize_draws(draws[, 0L], 2), "'draws' must have at least one column.", fixed = TRUE)
  infinite <- draws
  infinite[1L, 1L] <- Inf
  expect_error(JAGS_summarize_draws(infinite, 2), "'draws' must not contain infinite values.", fixed = TRUE)
  expect_error(JAGS_summarize_draws(draws, 3),
               "'draws' must stack 'n_chains' chains of equal length with at least two draws each; it has 400 rows for 3 chains.",
               fixed = TRUE)
  expect_error(JAGS_summarize_draws(draws[1:2, ], 2), "it has 2 rows for 2 chains.", fixed = TRUE)
  expect_error(JAGS_summarize_draws(draws, 0), "The 'n_chains' must be equal or higher than 1.", fixed = TRUE)
  expect_error(JAGS_summarize_draws(draws, 2, indicator = c(TRUE, FALSE)),
               "'indicator' must be one logical or one logical per column of 'draws'.", fixed = TRUE)
  expect_error(JAGS_summarize_draws(draws, 2, probs = 1.5), "The 'probs' must be equal or lower than 1.", fixed = TRUE)

  # indicator columns hold 0 and 1 (missing values are allowed)
  expect_error(JAGS_summarize_draws(draws, 2, indicator = TRUE),
               "The indicator columns 'mu', 'beta', 'gamma' of 'draws' must hold only 0 and 1 (or NA).", fixed = TRUE)
  expect_error(JAGS_summarize_draws(draws, 2, indicator = c(FALSE, TRUE, TRUE, FALSE)),
               "The indicator column 'beta' of 'draws' must hold only 0 and 1 (or NA).", fixed = TRUE)
  flags <- cbind(flag = c(2, 3, 2, 3, 3, 2, 3, 2), theta = seq_len(8))
  expect_error(JAGS_summarize_draws(flags, 2, indicator = c(TRUE, FALSE)),
               "The indicator column 'flag' of 'draws' must hold only 0 and 1 (or NA).", fixed = TRUE)
  undefined_indicator <- draws[, "beta_indicator", drop = FALSE]
  undefined_indicator[1:10, ] <- NA
  expect_identical(JAGS_summarize_draws(undefined_indicator, 2, indicator = TRUE)[1L, "Mean"],
                   mean(undefined_indicator, na.rm = TRUE))

  # each probability is reported once, under its own label
  expect_error(JAGS_summarize_draws(draws, 2, probs = c(0.5, 0.5)),
               "'probs' must not repeat a probability; it repeats 0.5.", fixed = TRUE)
  expect_error(JAGS_summarize_draws(draws, 2, probs = c(0.5, 0.5 + .Machine$double.eps / 2)),
               "'probs' must have distinct column labels; the probabilities 0.50000000000000000, 0.50000000000000011 are all labelled '0.5'.",
               fixed = TRUE)
})
