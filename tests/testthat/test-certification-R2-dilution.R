skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")
skip_if_not_installed("bridgesampling")

# Live fits of diluted R-squared budgets (prior_R2(dilution = )). The
# reference law is the independent configuration table of
# helper-R2-dilution.R (residual Gram determinant ratios), not the package
# table. Monte Carlo errors of frequencies are batch-means standard errors
# (batches of 500 draws per chain), and every bound is stated as a multiple of
# them: five standard errors for each cell of a joint table (16 cells, so a
# false failure has probability below 1e-5 per fit), plus the bridge-sampling
# error where separate fits enter.

R2_dilution_cert_design <- local({
  d <- R2_oracle_pair(50, 0.7, seed = 20261201)
  set.seed(20261202)
  d$x3 <- 0.5 * d$x1 + stats::rnorm(50)
  d$y <- 0.35 * d$x1 + 0.25 * d$x2 + stats::rnorm(50)
  d
})

# batch-means standard errors of the column means of the indicator draws of
# each chain (a list of matrices), pooled over chains
R2_dilution_cert_se <- function(chains, batch = 500L){
  batches <- do.call(rbind, lapply(chains, function(draws){
    block <- rep(seq_len(nrow(draws) %/% batch), each = batch)
    rowsum(draws[seq_along(block), , drop = FALSE], block) / batch
  }))
  apply(batches, 2L, stats::sd) / sqrt(nrow(batches))
}

R2_dilution_cert_chains <- function(fit, columns){
  lapply(fit$mcmc, function(chain) as.matrix(chain)[, columns, drop = FALSE])
}

R2_dilution_cert_budget <- function(total, dilution = 1, inclusion = prior("beta", list(1, 1)), terms = NULL){
  prior_R2(terms = terms, total = total, inclusion = inclusion,
           allocation = if(is.null(terms)) R2_dirichlet() else R2_dirichlet(c(1, 0.5)),
           model = R2_model(sigma = "sigma"), dilution = dilution)
}

R2_dilution_cert_prior_fit <- function(budget, seed){
  JAGS_fit(
    model_syntax       = "model{ }",
    data               = list(),
    prior_list         = list(sigma = prior("lognormal", list(0, 1))),
    formula_list       = list(mu = ~ x1 + x2 + x3),
    formula_data_list  = list(mu = R2_dilution_cert_design),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), R2 = budget)),
    chains = 4, adapt = 500, burnin = 1000, sample = 25000, seed = seed, silent = TRUE)
}

test_that("prior-only fits sample the joint (B, G) table and give inclusion Bayes factors of one", {

  X <- stats::model.matrix(~ x1 + x2 + x3, R2_dilution_cert_design)
  for(spiked in c(FALSE, TRUE)){
    total <- if(spiked) prior_spike_and_slab(prior("beta", list(1, 2)), prior_inclusion = prior("spike", list(0.4))) else
      prior("beta", list(1, 2))
    fit <- R2_dilution_cert_prior_fit(R2_dilution_cert_budget(total), seed = 10 + spiked)
    on <- if(spiked) 0.4 else 1
    reference <- R2_oracle_law(X, list(x1 = 2, x2 = 3, x3 = 4), 1, omega = 1, a = 1, b = 1, nonempty = spiked, on = on)
    gates <- c("mu_R2_gate[1]", "mu_R2_gate[2]", "mu_R2_gate[3]")
    chains <- R2_dilution_cert_chains(fit, c(gates, if(spiked) "mu_R2_indicator"))
    cells <- lapply(chains, function(draws){
      code <- 1 + draws[, gates] %*% c(1, 2, 4) + if(spiked) 8 * draws[, "mu_R2_indicator"] else 0
      outer(as.vector(code), seq_len(if(spiked) 16L else 8L), "==") * 1
    })
    frequency <- colMeans(do.call(rbind, cells))
    expected <- if(spiked) c(reference$off, reference$on) else reference$on
    se <- R2_dilution_cert_se(cells)
    cat(sprintf("\nspike %s: max |frequency - table| %.4f, max in batch SEs %.2f\n", spiked,
                max(abs(frequency - expected)), max(abs(frequency - expected) / pmax(se, 1e-12))))
    expect_true(all(abs(frequency - expected) <= 5 * se + 1e-12))

    # the prior inclusion probabilities of the inference table are the table
    # marginals, and the prior-only Bayes factors are one within Monte Carlo
    # error (|log BF| <= 5 SE(p) / (p (1 - p)))
    inference <- JAGS_inference_table(fit)
    open <- c(x1 = sum(reference$on[reference$x1]), x2 = sum(reference$on[reference$x2]), x3 = sum(reference$on[reference$x3]))
    rows <- paste0("(mu) ", names(open))
    expect_lt(max(abs(inference[rows, "prior_prob"] - open)), 1e-12)
    open_chains <- R2_dilution_cert_chains(fit, c("mu_R2_open[1]", "mu_R2_open[2]", "mu_R2_open[3]"))
    se_open <- R2_dilution_cert_se(open_chains)
    tolerance <- 5 * se_open / (open * (1 - open))
    cat(sprintf("log BF %s: %s (tolerance %s)\n", spiked, paste(round(log(inference[rows, "inclusion_BF"]), 4), collapse = ", "),
                paste(round(tolerance, 4), collapse = ", ")))
    expect_true(all(abs(log(inference[rows, "inclusion_BF"])) <= tolerance))
  }
})

test_that("chains of duplicate gated terms start in both singletons and visit both under spikes of 0.5 and 0.95", {

  # x1 and its duplicate xd, fair gates, prior only: under the slab the two
  # singletons have 1/2 each (their union is singular); under the spike the
  # gates keep the nonempty fair base law (each configuration 1/3), so P(gate
  # 1 open) = 0.5 p + (2 / 3) (1 - p) with p the spike probability. The
  # package starts chain 1 in {x1} and chain 2 in {xd}; every chain must
  # visit both singletons and match the law cell by cell on its own.
  data <- R2_dilution_cert_design
  data$xd <- data$x1
  for(on in c(0.5, 0.95)){
    priors <- list(intercept = prior("normal", list(0, 1)),
                   R2 = R2_dilution_cert_budget(prior_spike_and_slab(prior("beta", list(1, 2)), prior_inclusion = prior("spike", list(on))),
                                                inclusion = prior("spike", list(0.5))))
    output <- JAGS_formula(~ x1 + xd, "mu", data, priors)
    expect_identical(exp(output$prior_list$mu_R2$gates$dilution$log_slab), c(0, 0.5, 0.5, 0))
    expect_identical(lapply(JAGS_get_inits(output$prior_list, chains = 2, seed = 41), `[[`, "mu_R2_gate"), list(c(1, 0), c(0, 1)))
    fit <- JAGS_fit("model{ }", data = list(), prior_list = list(sigma = prior("lognormal", list(0, 1))),
                    formula_list = list(mu = ~ x1 + xd), formula_data_list = list(mu = data), formula_prior_list = list(mu = priors),
                    chains = 2, adapt = 500, burnin = 1000, sample = 25000, seed = 41, silent = TRUE)
    chains <- R2_dilution_cert_chains(fit, c("mu_R2_gate[1]", "mu_R2_gate[2]", "mu_R2_indicator"))
    expected <- c((1 - on) * c(0, 1, 1, 1) / 3, on * c(0, 0.5, 0.5, 0))
    gate_one <- 0.5 * on + 2 / 3 * (1 - on)
    ess <- coda::effectiveSize(coda::mcmc.list(lapply(chains, coda::mcmc)))
    for(index in seq_along(chains)){
      draws <- chains[[index]]
      code <- 1 + draws[, c("mu_R2_gate[1]", "mu_R2_gate[2]")] %*% c(1, 2) + 4 * draws[, "mu_R2_indicator"]
      cells <- outer(as.vector(code), 1:8, "==") * 1
      frequency <- colMeans(cells)
      se <- R2_dilution_cert_se(list(cells))
      gate <- draws[, "mu_R2_gate[1]", drop = FALSE]
      se_gate <- R2_dilution_cert_se(list(gate))
      cat(sprintf("\nduplicates, spike %.2f, chain %d: singletons %.4f, %.4f (expected %.4f); P(gate 1 open) %.4f (expected %.4f, batch SE %.4f); max cell deviation in batch SEs %.2f\n",
                  on, index, frequency[[6L]], frequency[[7L]], expected[[6L]], mean(gate), gate_one, se_gate,
                  max(abs(frequency - expected) / pmax(se, 1e-12))))
      expect_true(all(frequency[6:7] > 0))
      expect_identical(frequency[[8L]], 0)
      expect_true(all(abs(frequency - expected) <= 5 * se + 1e-12))
      expect_lt(abs(mean(gate) - gate_one), 5 * se_gate)
    }
    cat(sprintf("gate ESS %s of %d draws\n", paste(round(ess[1:2]), collapse = ", "), 2L * 25000L))
  }
})

test_that("one diluted fit reproduces the bridge-sampling model average with the table's prior model weights", {

  data <- R2_dilution_cert_design
  arguments <- function(formula, budget){
    priors <- list(intercept = prior("normal", list(0, 100)))
    if(!is.null(budget)) priors$R2 <- budget
    list(
      model_syntax       = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
      data               = list(y = data$y, N = nrow(data)),
      prior_list         = list(sigma = prior("lognormal", list(0, 10), truncation = list(lower = 0.01, upper = 100))),
      formula_list       = list(mu = formula),
      formula_data_list  = list(mu = data),
      formula_prior_list = list(mu = priors)
    )
  }
  # the four submodels as separate fits with the undiluted budget
  plain <- R2_dilution_cert_budget(prior("beta", list(1, 2)), dilution = 0, inclusion = NULL, terms = c("x1", "x2"))
  formulas <- list(none = ~ 1, x1 = ~ x1, x2 = ~ x2, x12 = ~ x1 + x2)
  log_ml <- vapply(names(formulas), function(name){
    input <- arguments(formulas[[name]], if(name != "none") plain)
    fit <- do.call(JAGS_fit, c(input, list(chains = 3, adapt = 1000, burnin = 2000, sample = 5000,
                                           seed = match(name, names(formulas)), silent = TRUE)))
    JAGS_bridgesampling(fit,
      log_posterior = function(parameters, data){
        sum(stats::dnorm(data$y, parameters[["mu"]], parameters[["sigma"]], log = TRUE))
      },
      data = input$data, prior_list = input$prior_list, formula_list = input$formula_list,
      formula_data_list = input$formula_data_list, formula_prior_list = input$formula_prior_list,
      repetitions = 3, seed = 1)$logml
  }, numeric(1))

  # the prior model weights of the reference table (fair gates, omega = 1)
  X <- stats::model.matrix(~ x1 + x2, data)
  reference <- R2_oracle_law(X, list(x1 = 2, x2 = 3), 1, omega = 1, pi = c(0.5, 0.5))
  log_post <- log(reference$slab) + log_ml
  expected <- exp(log_post - max(log_post))
  expected <- expected / sum(expected)

  gated <- R2_dilution_cert_budget(prior("beta", list(1, 2)), inclusion = prior("spike", list(0.5)), terms = c("x1", "x2"))
  fit <- do.call(JAGS_fit, c(arguments(~ x1 + x2, gated), list(chains = 4, adapt = 1000, burnin = 2000, sample = 20000,
                                                              seed = 31, silent = TRUE)))
  cells <- lapply(R2_dilution_cert_chains(fit, c("mu_R2_gate[1]", "mu_R2_gate[2]")), function(gates){
    code <- 1 + gates %*% c(1, 2)
    outer(as.vector(code), 1:4, "==") * 1
  })
  observed <- colMeans(do.call(rbind, cells))
  se <- R2_dilution_cert_se(cells)
  # bridge log marginal likelihoods within 0.02 (the R2-budget-priors case)
  # move a posterior probability by at most p (1 - p) 0.02 per model, twice
  tolerance <- 4 * se + 0.01
  cat("\n", sprintf("%-5s prior %.4f  single fit %.4f  model average %.4f  tolerance %.4f\n", names(formulas),
                    reference$slab, observed, expected, tolerance), sep = "")
  expect_true(all(abs(observed - expected) <= tolerance))
  # dilution moved the prior model weights, and the comparison detects it:
  # the undiluted (uniform) model weights fall outside the tolerance
  expect_lt(abs(reference$slab[[4L]] - 0.25 * (1 - 0.7^2) / (0.75 + 0.25 * (1 - 0.7^2))), 1e-12)
  undiluted <- exp(log_ml - max(log_ml))
  undiluted <- undiluted / sum(undiluted)
  cat(sprintf("undiluted model average %s\n", paste(round(undiluted, 4), collapse = ", ")))
  expect_true(any(abs(observed - undiluted) > tolerance))
})

test_that("an exact integer alias at n = 1e6 has zero mass in every row order", {

  # x3 = x1 + x2 exactly (D(111) = 0); the reduction keeps the computed
  # singular value of the alias below its error in any row order
  n <- 1000000L
  set.seed(20261203)
  x1 <- sample(0:9, n, TRUE)
  x2 <- sample(0:4, n, TRUE) + x1 %/% 3
  data <- data.frame(x1 = x1, x2 = x2, x3 = x1 + x2)
  budget <- prior_R2(inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1), dilution = 0.3)
  laws <- lapply(list(seq_len(n), rev(seq_len(n)), sample(n)), function(order){
    output <- JAGS_formula(~ x1 + x2 + x3, "mu", data[order, ], list(intercept = prior("normal", list(0, 1)), R2 = budget))
    table <- output$prior_list$mu_R2$gates$dilution
    expect_identical(table$status[[8L]], "singular")
    expect_identical(exp(table$log_slab[[8L]]), 0)
    exp(table$log_slab)
  })
  expect_lt(max(vapply(laws[-1L], function(law) max(abs(law - laws[[1L]])), numeric(1))), 1e-12)
})
