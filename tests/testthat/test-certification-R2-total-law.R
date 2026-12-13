skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")

# Live JAGS fits of the realized total R2{total} of prior_R2() budgets whose
# terms can close or are absent, under gate_action = "remove": prior-only
# fits against the law of the package (test-priors-R2-total-law.R checks the
# law itself against quadrature), and the interval and point Bayes factors of
# a fit with data against an independent simulation in R of the full-model
# total r, the Gamma coordinates of the units and the gates (no package
# function). Monte Carlo errors of the fits are batch-means standard errors
# (batches of 500 draws per chain); every bound is five of them at each
# value (a false failure has probability below 1e-5 per value).

R2_total_cert_data <- local({
  set.seed(20261210)
  n <- 60L
  data <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n), f = factor(rep(c("a", "b", "c"), length.out = n)))
  # w correlated with x, so that dilution tilts the configurations
  data$w <- 0.6 * data$x + stats::rnorm(n)
  data$y <- 0.45 * data$x + 0.3 * data$z + stats::rnorm(n)
  data
})

R2_total_cert_fit <- function(budget, formula, data = NULL, seed){
  likelihood <- !is.null(data)
  JAGS_fit(
    model_syntax       = if(likelihood) "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }" else "model{ }",
    data               = if(likelihood) list(y = data$y, N = nrow(data)) else list(),
    prior_list         = list(sigma = prior("lognormal", list(0, 1))),
    formula_list       = list(mu = formula),
    formula_data_list  = list(mu = R2_total_cert_data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), R2 = budget)),
    chains = 4, adapt = 500, burnin = 1000, sample = 10000, seed = seed, silent = TRUE)
}

# batch-means standard errors of the means of the columns of indicator draws
# (a list of per-chain matrices), pooled over chains
R2_total_cert_se <- function(chains, batch = 500L){
  batches <- do.call(rbind, lapply(chains, function(draws){
    block <- rep(seq_len(nrow(draws) %/% batch), each = batch)
    rowsum(draws[seq_along(block), , drop = FALSE], block) / batch
  }))
  apply(batches, 2L, stats::sd) / sqrt(nrow(batches))
}

R2_total_cert_spike <- function(p, slab) prior_spike_and_slab(slab, prior_inclusion = prior("spike", list(p)))

test_that("prior-only fits draw the realized total from its law", {

  beta <- prior("beta", list(1.5, 2))
  cases <- list(
    equal_shapes = list(prior_R2(terms = c("x", "z", "w"), total = beta, allocation = R2_dirichlet(c(x = 1, z = 1, w = 1)),
                                 inclusion = prior("spike", list(0.5)), model = R2_model(sigma = "sigma")), ~ x + z + w),
    unequal_shapes = list(prior_R2(terms = c("x", "z", "w"), total = beta, allocation = R2_dirichlet(c(x = 0.7, z = 1.3, w = 2.2)),
                                   inclusion = list(x = prior("spike", list(0.6)), z = prior("spike", list(0.5)), w = prior("spike", list(0.3))),
                                   model = R2_model(sigma = "sigma")), ~ x + z + w),
    spike_and_slab = list(prior_R2(terms = c("x", "z", "w"), total = R2_total_cert_spike(0.7, prior("beta", list(1.3, 2.1))),
                                   allocation = R2_dirichlet(c(x = 0.7, z = 1, w = 1.5)),
                                   inclusion = list(z = prior("spike", list(0.5)), w = prior("spike", list(0.4))),
                                   model = R2_model(sigma = "sigma")), ~ x + z + w),
    absent_term = list(prior_R2(terms = c("x", "z", "f"), total = beta, allocation = R2_dirichlet(c(x = 0.8, z = 1.2, f = 2)),
                                model = R2_model(sigma = "sigma")), ~ x + z),
    shared_rate = list(prior_R2(terms = c("x", "z", "w"), total = beta, allocation = R2_dirichlet(c(x = 0.7, z = 1.3, w = 2.2)),
                                inclusion = prior("beta", list(1, 1)), model = R2_model(sigma = "sigma")), ~ x + z + w),
    diluted = list(prior_R2(terms = c("x", "z", "w"), total = beta, allocation = R2_dirichlet(c(x = 0.7, z = 1.3, w = 2.2)),
                            inclusion = prior("spike", list(0.5)), dilution = 1, model = R2_model(sigma = "sigma")), ~ x + z + w)
  )
  for(name in names(cases)){
    fit <- R2_total_cert_fit(cases[[name]][[1L]], cases[[name]][[2L]], seed = 100 + match(name, names(cases)))
    core <- attr(fit, "prior_list")$mu_R2
    # the realized total of these budgets has states of open sets
    expect_gt(length(.bt_R2_core_total_components(core)$states), 0L, label = name)
    atom <- mcdf(core, 0)
    values <- c(0, mquant(core, atom + (1 - atom) * c(0.1, 0.3, 0.5, 0.7, 0.9)))
    expected <- mcdf(core, values)
    chains <- lapply(coda::as.mcmc.list(fit), function(chain){
      draws <- as.matrix(chain)[, "mu_R2"]
      outer(draws, values, "<=") * 1
    })
    frequency <- colMeans(do.call(rbind, chains))
    se <- R2_total_cert_se(chains)
    cat(sprintf("\n%s: atom %.4f, max |frequency - law| %.5f, max in batch SEs %.2f\n", name, atom,
                max(abs(frequency - expected)), max(abs(frequency - expected) / pmax(se, 1e-12))))
    expect_true(all(abs(frequency - expected) <= 5 * se + 1e-12), label = name)
  }
})

test_that("interval and point Bayes factors of the realized total agree with an independent simulation of the prior", {

  # x always open (0.7), z and w gated (1 and 1.5; 0.5 and 0.4), f absent
  # (2), a spike-and-slab total (0.8, Beta(1.3, 2.1))
  alpha <- c(x = 0.7, z = 1, w = 1.5, f = 2)
  budget <- prior_R2(terms = names(alpha), total = R2_total_cert_spike(0.8, prior("beta", list(1.3, 2.1))),
                     allocation = R2_dirichlet(alpha), inclusion = list(z = prior("spike", list(0.5)), w = prior("spike", list(0.4))),
                     model = R2_model(sigma = "sigma"))
  fit <- R2_total_cert_fit(budget, ~ x + z + w, data = R2_total_cert_data, seed = 7)
  draws <- as.matrix(coda::as.mcmc.list(fit))[, "mu_R2"]

  # the prior by simulation: r, the slab, the gates and the Gamma
  # coordinates of all units (f is never open)
  set.seed(20261211)
  n <- 4e6
  r <- stats::rbeta(n, 1.3, 2.1)
  slab <- stats::runif(n) < 0.8
  open <- cbind(x = 1, z = stats::runif(n) < 0.5, w = stats::runif(n) < 0.4, f = 0)
  gamma <- vapply(alpha, function(shape) stats::rgamma(n, shape), numeric(n))
  share <- rowSums(gamma * open) / rowSums(gamma)
  total <- ifelse(slab, r * share / (1 - r + r * share), 0)
  nonzero <- total[total > 0]
  odds <- function(p) p / (1 - p)

  # interval: the posterior probability from the draws, the prior one from the
  # simulation; the bound on log BF is five standard errors of the simulated
  # prior probability through the delta method, 5 SE(p) / (p (1 - p))
  for(conditional in c(FALSE, TRUE)){
    table <- hypothesis_BF(fit, "R2{total} > 0.3", conditional = conditional, include_probabilities = TRUE)
    simulated <- if(conditional) nonzero else total
    prior_mc <- mean(simulated > 0.3)
    se_prior <- sqrt(prior_mc * (1 - prior_mc) / length(simulated))
    posterior <- if(conditional) mean(draws[draws > 0] > 0.3) else mean(draws > 0.3)
    expect_equal(table$posterior_prob_alt, posterior, tolerance = 1e-12)
    expect_lt(abs(table$prior_prob_alt - prior_mc), 5 * se_prior)
    reference <- odds(posterior) / odds(prior_mc)
    tolerance <- 5 * se_prior / (prior_mc * (1 - prior_mc))
    cat(sprintf("\ninterval (conditional %s): BF %.5f, reference %.5f, |log ratio| %.2e (bound %.2e)\n", conditional,
                table$BF, reference, abs(log(table$BF / reference)), tolerance))
    expect_lt(abs(log(table$BF / reference)), tolerance)
  }

  # point: the exact prior ordinate against a box-kernel estimate of the
  # simulated density at 0.3 (half-width h = 0.005): its window probability
  # is binomial, so the relative standard error is sqrt((1 - q) / (N q)) with
  # q the window probability; the kernel bias, h^2 f'' / (6 f), stays below
  # 1e-3 for |f'' / f| < 240. The Bayes factor is the prior over the
  # posterior ordinate (Savage-Dickey).
  h <- 0.005
  for(conditional in c(FALSE, TRUE)){
    point <- hypothesis_BF(fit, "R2{total} = 0.3", conditional = conditional)
    diagnostics <- attr(point, "numerical_diagnostics")[[1L]]
    simulated <- if(conditional) nonzero else total
    window <- mean(abs(simulated - 0.3) < h)
    kernel <- window / (2 * h)
    relative_se <- sqrt((1 - window) / (length(simulated) * window))
    cat(sprintf("point (conditional %s): prior ordinate %.5f, kernel %.5f, relative difference %.2e (bound %.2e)\n",
                conditional, exp(diagnostics$log_prior), kernel, abs(exp(diagnostics$log_prior) / kernel - 1),
                5 * relative_se + 1e-3))
    expect_lt(abs(diagnostics$log_prior - log(kernel)), 5 * relative_se + 1e-3)
    expect_lt(abs(log(as.data.frame(point)$BF10) - (diagnostics$log_prior - diagnostics$log_posterior)), 1e-12)
  }
})
