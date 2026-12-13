skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")
skip_if_not_installed("bridgesampling")

# Row weights of R-squared budgets (R2_model(weights = )) in live fits. A row
# of weight w is w observations with the same predictors, so a budget over
# integer weights is the budget over the rows repeated as often: prior draws
# of both under one seed, and posteriors of a hand-written weighted normal
# likelihood against the expanded unweighted one. The weighted likelihood of
# the row means, ybar_i ~ N(mu_i, sigma^2 / w_i), plus the within-row sum of
# squares SSW ~ sigma^2 chi^2_(N - n) (N = sum(w) observations in n rows),
# is the likelihood of the expanded rows up to a constant, so the posteriors
# and Bayes factors agree. A Bayes factor of a weighted regression with
# weighted-orthogonal continuous terms, whose weights grow with x^2, is held
# against the independent quadrature of
# test-certification-R2-budget-priors.R with n = N and the shares of the
# expanded data. Binomial counts with their trials as weights against the
# same data as 0/1 rows: posteriors, and bridge-sampled log marginal
# likelihoods that differ by sum(lchoose(trials, successes)).

# Rows with a continuous predictor, a three-level factor, four groups and
# integer weights; outcomes of the expanded rows, with their row means and
# within-row sum of squares.
R2_weights_data <- local({
  set.seed(20261209)
  n <- 24L
  data <- data.frame(
    x = stats::rnorm(n),
    f = factor(rep(c("a", "b", "c"), length.out = n)),
    g = factor(rep(1:4, length.out = n)),
    w = sample(1:6, n, replace = TRUE)
  )
  row <- rep(seq_len(n), data$w)
  signal <- 0.4 * data$x + c(0, 0.5, -0.3)[data$f] + c(-0.4, 0.1, 0.5, -0.2)[data$g] + 0.3 * data$x * c(1, -1, 0.5, 0)[data$g]
  y <- signal[row] + stats::rnorm(length(row))
  data$ybar <- as.numeric(tapply(y, row, mean))
  list(rows = data, expanded = data[row, ], y = y, SSW = sum((y - data$ybar[row])^2))
})

R2_weights_syntax <- c(
  weighted = paste0("model{\n  for(i in 1:n_rows){ ybar[i] ~ dnorm(mu[i], w[i] / pow(sigma, 2)) }\n",
                    "  SSW ~ dgamma((n_obs - n_rows) / 2, 1 / (2 * pow(sigma, 2)))\n}"),
  expanded = "model{ for(i in 1:n_obs){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }"
)

R2_weights_likelihood_data <- function(data, y, SSW, weighted){
  if(weighted){
    list(ybar = data$ybar, w = data$w, SSW = SSW, n_rows = nrow(data), n_obs = sum(data$w))
  }else{
    list(y = y, n_obs = length(y))
  }
}

# A fit of the weighted rows or of the expanded rows; NULL syntax for prior
# draws only.
R2_weights_fit <- function(weighted, likelihood, formula = ~ x + f + (1 + x | g), seed = 11,
                           sample = 2000, chains = 2){

  data <- if(weighted) R2_weights_data$rows else R2_weights_data$expanded
  random <- R2_random(fixed_share = prior("beta", list(2, 2)))
  JAGS_fit(
    model_syntax       = if(likelihood) R2_weights_syntax[[if(weighted) "weighted" else "expanded"]] else "model{ }",
    data               = if(likelihood) R2_weights_likelihood_data(R2_weights_data$rows, R2_weights_data$y,
                                                                   R2_weights_data$SSW, weighted) else list(),
    prior_list         = list(sigma = prior("lognormal", list(0, 1))),
    formula_list       = list(mu = formula),
    formula_data_list  = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 5)), R2 = prior_R2(
      random = random, model = R2_model(weights = if(weighted) "w", contrast = "meandif")))),
    formula_random_prior_list = list(mu = prior_random()),
    chains = chains, adapt = 1000, burnin = 1000, sample = sample, seed = seed, silent = TRUE)
}

R2_weights_moments <- function(samples){
  draws <- as.matrix(samples)
  out <- lapply(colnames(draws), function(parameter){
    chains    <- lapply(samples, function(chain) as.numeric(chain[, parameter]))
    value     <- draws[, parameter]
    deviation <- coda::mcmc.list(lapply(chains, function(chain) coda::mcmc((chain - mean(value))^2)))
    c(mean = mean(value), sd = stats::sd(value),
      se_mean = stats::sd(value) / sqrt(unname(coda::effectiveSize(coda::mcmc.list(lapply(chains, coda::mcmc))))),
      se_sd = stats::sd(unlist(deviation)) / sqrt(unname(coda::effectiveSize(deviation))) / (2 * stats::sd(value)))
  })
  stats::setNames(out, colnames(draws))
}

# The posterior means and SDs of two fits of the same parameters agree within
# their Monte Carlo errors (|z| < 4); returns the parameters.
R2_weights_expect_same_posterior <- function(samples_a, samples_b){

  moments_a <- R2_weights_moments(samples_a)
  moments_b <- R2_weights_moments(samples_b)
  expect_identical(names(moments_a), names(moments_b))
  problems <- expectation_problems({
    for(parameter in names(moments_a)){
      a <- moments_a[[parameter]]
      b <- moments_b[[parameter]]
      if(max(a[["sd"]], b[["sd"]]) < 1e-12){
        # the fixed entries of the correlation factors
        expect_lt(abs(a[["mean"]] - b[["mean"]]), 1e-12, label = parameter)
        next
      }
      z_mean <- (a[["mean"]] - b[["mean"]]) / sqrt(a[["se_mean"]]^2 + b[["se_mean"]]^2)
      z_sd <- (a[["sd"]] - b[["sd"]]) / sqrt(a[["se_sd"]]^2 + b[["se_sd"]]^2)
      cat(sprintf("%-28s mean %8.4f %8.4f (z %5.2f)  sd %7.4f %7.4f (z %5.2f)\n",
                  parameter, a[["mean"]], b[["mean"]], z_mean, a[["sd"]], b[["sd"]], z_sd))
      expect_lt(abs(z_mean), 4, label = paste(parameter, "mean"))
      expect_lt(abs(z_sd), 4, label = paste(parameter, "sd"))
    }
  })
  expect_identical(problems, character())
  names(moments_a)
}

test_that("a budget over integer weights draws the prior of the rows repeated as often under one seed", {

  weighted <- R2_weights_fit(weighted = TRUE, likelihood = FALSE)
  expanded <- R2_weights_fit(weighted = FALSE, likelihood = FALSE)
  draws_weighted <- as.matrix(coda::as.mcmc.list(weighted))
  draws_expanded <- as.matrix(coda::as.mcmc.list(expanded))
  expect_identical(colnames(draws_weighted), colnames(draws_expanded))
  expect_gt(length(grep("^mu_x", colnames(draws_weighted))), 0L)
  # the constants of the two texts differ in their last printed digits
  difference <- abs(draws_weighted - draws_expanded) / pmax(1, abs(draws_expanded))
  cat(sprintf("\nlargest relative difference of %d prior draws: %.2e\n", length(difference), max(difference)))
  expect_lt(max(difference), 1e-10)
})

test_that("the weighted likelihood of the rows gives the posterior of the expanded rows", {

  weighted <- R2_weights_fit(weighted = TRUE, likelihood = TRUE, seed = 12, sample = 10000, chains = 3)
  expanded <- R2_weights_fit(weighted = FALSE, likelihood = TRUE, seed = 13, sample = 10000, chains = 3)
  parameters <- R2_weights_expect_same_posterior(coda::as.mcmc.list(weighted), coda::as.mcmc.list(expanded))
  expect_true(all(c("sigma", "mu_intercept", "mu_x", "mu_R2") %in% parameters))
})

# Weighted-centred, weighted-orthogonal and weighted-standardised x and z in
# rows with integer weights that grow with x^2; outcomes of the expanded rows.
# The unweighted metric of x is about 30% smaller than the weighted one, and
# the quadrature with the unweighted metrics gives a log BF smaller by 0.19.
R2_weights_regression <- local({
  set.seed(20261210)
  n <- 30L
  x0 <- stats::rnorm(n)
  w <- 1L + as.integer(round(0.6 * x0^2))
  standardize <- function(v) v / sqrt(sum(w * v^2) / sum(w))
  x <- standardize(stats::lm.wfit(matrix(1, n), x0, w)$residuals)
  z <- standardize(stats::lm.wfit(cbind(1, x), stats::rnorm(n), w)$residuals)
  row <- rep(seq_len(n), w)
  y <- 0.35 * x[row] + 0.1 * z[row] + stats::rnorm(length(row))
  ybar <- as.numeric(tapply(y, row, mean))
  # the shares of the terms in the expanded data, which are centred and
  # orthogonal
  yc <- y - mean(y)
  share <- function(v) sum(v * yc)^2 / sum(v^2) / sum(yc^2)
  list(rows = data.frame(x = x, z = z, w = w), ybar = ybar, SSW = sum((y - ybar[row])^2), n_obs = length(row),
       shares = c(x = share(x[row]), z = share(z[row])),
       orthogonality = c(sum(w * x), sum(w * z), sum(w * x * z)),
       unweighted_metric = c(x = mean((x - mean(x))^2), z = mean((z - mean(z))^2)))
})

R2_weights_log1F1 <- function(k, c, y){

  vapply(y, function(value){
    if(value == 0) return(0)
    m <- 0:(ceiling(4 * value + 4 * sqrt(value) * sqrt(k) + 60))
    terms <- lgamma(k + m) - lgamma(k) + lgamma(c) - lgamma(c + m) - lgamma(m + 1) + m * log(value)
    top <- max(terms)
    top + log(sum(exp(terms - top)))
  }, numeric(1))
}

R2_weights_integrate <- function(f, lower = 0, upper = 1){
  stats::integrate(f, lower, upper, rel.tol = 1e-10, subdivisions = 2000L)$value
}

# The log Bayes factor of the exact law over two one-column orthogonal terms
# (R2_cert_reference(), reference "exact_two") with a Beta(a, b) total and a
# Beta(alpha) share, at n observations with the shares R2.
R2_weights_reference <- function(n, R2, a, b, alpha){

  k <- (n - 1) / 2
  log(R2_weights_integrate(function(r){
    vapply(r, function(r_i){
      W <- r_i / (1 - r_i)
      R2_weights_integrate(function(phi){
        a1 <- sqrt(2 * n * W * phi * R2[1])
        a2 <- sqrt(2 * n * W * (1 - phi) * R2[2])
        plus <- R2_weights_log1F1(k, 1 / 2, (a1 + a2)^2 / 4)
        minus <- R2_weights_log1F1(k, 1 / 2, (a1 - a2)^2 / 4)
        top <- pmax(plus, minus)
        stats::dbeta(phi, alpha[1], alpha[2]) *
          exp(-n * W / 2 + top + log((exp(plus - top) + exp(minus - top)) / 2))
      })
    }, numeric(1)) * stats::dbeta(r, a, b)
  }))
}

# A bridge-sampled fit of the weighted rows, with the prior settings of
# R2_cert_fit(): an N(0, 100^2) intercept and sigma ~ lognormal(0, 10)
# truncated to [0.01, 100].
R2_weights_bridge_fit <- function(terms, seed){

  formula <- if(length(terms)) stats::reformulate(terms) else ~ 1
  formula_priors <- list(intercept = prior("normal", list(0, 100)))
  if(length(terms)){
    formula_priors[["R2"]] <- prior_R2(terms = terms, total = prior("beta", list(1, 2)),
      allocation = R2_dirichlet(c(1, 0.5)), model = R2_model(law = "exact", convention = "common",
      concentration = "inherited", sigma = "sigma", weights = "w", contrast = "orthonormal"))
  }
  data <- R2_weights_regression
  arguments <- list(
    model_syntax       = R2_weights_syntax[["weighted"]],
    data               = list(ybar = data$ybar, w = data$rows$w, SSW = data$SSW, n_rows = nrow(data$rows),
                              n_obs = data$n_obs),
    prior_list         = list(sigma = prior("lognormal", list(0, 10), truncation = list(lower = 0.01, upper = 100))),
    formula_list       = list(mu = formula),
    formula_data_list  = list(mu = data$rows),
    formula_prior_list = list(mu = formula_priors)
  )
  fit <- do.call(JAGS_fit, c(arguments, list(chains = 3, adapt = 1000, burnin = 2000, sample = 5000,
    seed = seed, silent = TRUE)))
  JAGS_bridgesampling(fit,
    log_posterior = function(parameters, data){
      sum(stats::dnorm(data$ybar, parameters[["mu"]], parameters[["sigma"]] / sqrt(data$w), log = TRUE)) +
        stats::dgamma(data$SSW, (data$n_obs - data$n_rows) / 2, rate = 1 / (2 * parameters[["sigma"]]^2), log = TRUE)
    },
    data = arguments$data, prior_list = arguments$prior_list,
    formula_list = arguments$formula_list, formula_data_list = arguments$formula_data_list,
    formula_prior_list = arguments$formula_prior_list, repetitions = 3, seed = seed)
}

test_that("the bridge-sampling Bayes factor of a weighted regression matches quadrature over the expanded rows", {

  expect_lt(max(abs(R2_weights_regression$orthogonality)), 1e-10)
  expect_lt(R2_weights_regression$unweighted_metric[["x"]], 0.75)
  null <- R2_weights_bridge_fit(character(), seed = 21)
  full <- R2_weights_bridge_fit(c("x", "z"), seed = 22)
  bridge <- full$logml - null$logml
  exact <- R2_weights_reference(R2_weights_regression$n_obs, R2_weights_regression$shares, a = 1, b = 2,
                                alpha = c(1, 0.5))
  cat(sprintf("\nweighted x + z: bridge log BF %8.4f  quadrature %8.4f  difference %7.4f\n", bridge, exact, bridge - exact))
  expect_true(is.finite(bridge))
  expect_lt(abs(bridge - exact), 0.05)
})

# Binomial counts of rows with a continuous predictor and a three-level
# factor, and the same data as 0/1 rows.
R2_weights_binomial <- local({
  set.seed(20261211)
  n <- 20L
  data <- data.frame(
    x      = stats::rnorm(n),
    f      = factor(rep(c("a", "b", "c"), length.out = n))
  )
  # trials that depend on 'x', so that the weighted metric differs from the
  # unweighted one
  data$trials <- 1 + round(4 * data$x^2)
  data$k <- stats::rbinom(n, data$trials, stats::plogis(-0.2 + 0.8 * data$x + c(0, 0.5, -0.4)[data$f]))
  row <- rep(seq_len(n), data$trials)
  expanded <- data[row, ]
  expanded$y <- as.integer(sequence(data$trials) <= data$k[row])
  list(rows = data, expanded = expanded, lchoose = sum(lchoose(data$trials, data$k)))
})

# A bridge-sampled fit of the counts with their trials as weights, or of the
# 0/1 rows.
R2_weights_binomial_fit <- function(weighted, seed){

  data <- if(weighted) R2_weights_binomial$rows else R2_weights_binomial$expanded
  arguments <- list(
    model_syntax       = if(weighted) "model{ for(i in 1:n_rows){ k[i] ~ dbin(ilogit(mu[i]), trials[i]) } }" else
      "model{ for(i in 1:n_rows){ y[i] ~ dbern(ilogit(mu[i])) } }",
    data               = if(weighted) list(k = data$k, trials = data$trials, n_rows = nrow(data)) else
      list(y = data$y, n_rows = nrow(data)),
    formula_list       = list(mu = ~ x + f),
    formula_data_list  = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 2.5)), R2 = prior_R2(
      model = R2_model(sigma = pi / sqrt(3), weights = if(weighted) "trials", contrast = "meandif"))))
  )
  fit <- do.call(JAGS_fit, c(arguments, list(chains = 3, adapt = 1000, burnin = 1000, sample = 5000, seed = seed,
                                             silent = TRUE)))
  bridge <- JAGS_bridgesampling(fit,
    log_posterior = function(parameters, data){
      if(is.null(data$k)){
        sum(stats::dbinom(data$y, 1, stats::plogis(parameters[["mu"]]), log = TRUE))
      }else{
        sum(stats::dbinom(data$k, data$trials, stats::plogis(parameters[["mu"]]), log = TRUE))
      }
    },
    data = arguments$data, formula_list = arguments$formula_list, formula_data_list = arguments$formula_data_list,
    formula_prior_list = arguments$formula_prior_list, repetitions = 3, seed = seed)
  list(fit = fit, bridge = bridge)
}

test_that("binomial counts with their trials as weights give the posterior and marginal likelihood of the 0/1 rows", {

  weighted <- R2_weights_binomial_fit(weighted = TRUE, seed = 31)
  expanded <- R2_weights_binomial_fit(weighted = FALSE, seed = 32)
  parameters <- R2_weights_expect_same_posterior(coda::as.mcmc.list(weighted$fit), coda::as.mcmc.list(expanded$fit))
  expect_true(all(c("mu_intercept", "mu_x", "mu_R2") %in% parameters))
  difference <- weighted$bridge$logml - expanded$bridge$logml
  cat(sprintf("\nbinomial: log marginal likelihoods differ by %8.4f, sum(lchoose) %8.4f, discrepancy %7.4f\n",
              difference, R2_weights_binomial$lchoose, difference - R2_weights_binomial$lchoose))
  expect_lt(abs(difference - R2_weights_binomial$lchoose), 0.05)
})
