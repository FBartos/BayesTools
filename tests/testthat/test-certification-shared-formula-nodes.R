skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")
skip_if_not_installed("bridgesampling")

# Two formulas that share a random-effect SD source: the intercept of the
# formula 'aux' as the SD of the random intercepts of 'mu' ("coefficient"),
# and a model parameter 'tau' as the SD of the random intercepts of both
# formulas ("shared"). Both outcomes are Gaussian with a known residual SD of
# 0.7, y1 ~ N(mu, 0.7) and y2 ~ N(aux, 0.7), with N(0, 1) priors on the
# coefficients and a half-normal(0, 1) prior on the source. The posterior
# means and SDs of the fit (coefficients, source and the realized random
# intercepts) are held to those of hand-written JAGS models with
# the same priors and likelihood (non-centered random intercepts; 4 x 20000
# draws), and the posterior mean and SD of the source to quadrature, each
# within 4 combined Monte Carlo SEs (ESS-based, of the mean and of the
# squared deviations). With the coefficients and the random intercepts
# integrated out analytically, the marginal likelihood is a one-dimensional
# integral over the source (adaptive quadrature to a relative error of 1e-10);
# the bridge estimates with the latent intercepts and with them integrated
# out ('bridge_context = "marginal"') are held to it within 4 of their
# reported Monte Carlo SEs under 3 bridge seeds. In development the moments
# were within 2.2 SEs of the references (the source mean of the coefficient
# model within 2.8 SEs of quadrature) and the bridge estimates within 1.7
# reported SEs.

shared_nodes_frame <- local({
  set.seed(21)
  frame <- data.frame(x = stats::rnorm(40), g = factor(rep(seq_len(8), length.out = 40)),
                      h = factor(rep(seq_len(5), each = 8)))
  frame$y1 <- 0.3 + 0.4 * frame$x + stats::rnorm(8, 0, 0.6)[as.integer(frame$g)] + stats::rnorm(40, 0, 0.7)
  frame$y2 <- 0.5 + stats::rnorm(5, 0, 0.6)[as.integer(frame$h)] + stats::rnorm(40, 0, 0.7)
  frame
})
shared_nodes_data <- list(y1 = shared_nodes_frame$y1, y2 = shared_nodes_frame$y2, N = nrow(shared_nodes_frame))
shared_nodes_unit     <- prior("normal", list(0, 1))
shared_nodes_positive <- prior("normal", list(0, 1), list(0, Inf))

shared_nodes_fit <- function(formula_list, random, prior_list = NULL, aux_intercept){
  JAGS_fit(
    "model{ for(i in 1:N){ y1[i] ~ dnorm(mu[i], pow(0.7, -2))\n y2[i] ~ dnorm(aux[i], pow(0.7, -2)) } }",
    shared_nodes_data, prior_list = prior_list, formula_list = formula_list,
    formula_data_list = list(mu = shared_nodes_frame, aux = shared_nodes_frame),
    formula_prior_list = list(mu = list(intercept = shared_nodes_unit, x = shared_nodes_unit),
                              aux = list(intercept = aux_intercept)),
    formula_random_prior_list = random, chains = 4, adapt = 1000, burnin = 1000, sample = 5000, seed = 1,
    silent = TRUE
  )
}
shared_nodes_block <- function(source){
  random_block(sd_source = random_sd_source(source, shape = "scalar", positive = TRUE))
}

shared_nodes_reference_syntax <- list(
  coefficient = "model{
    mu_intercept ~ dnorm(0, 1)
    mu_x ~ dnorm(0, 1)
    aux_intercept ~ dnorm(0, 1) T(0, )
    for(j in 1:n_g){
      z[j] ~ dnorm(0, 1)
      u[j] <- aux_intercept * z[j]
    }
    for(i in 1:N){
      y1[i] ~ dnorm(mu_intercept + mu_x * x[i] + u[g[i]], pow(0.7, -2))
      y2[i] ~ dnorm(aux_intercept, pow(0.7, -2))
    }
  }",
  shared = "model{
    mu_intercept ~ dnorm(0, 1)
    mu_x ~ dnorm(0, 1)
    aux_intercept ~ dnorm(0, 1)
    tau ~ dnorm(0, 1) T(0, )
    for(j in 1:n_g){
      z[j] ~ dnorm(0, 1)
      u[j] <- tau * z[j]
    }
    for(k in 1:n_h){
      w[k] ~ dnorm(0, 1)
      v[k] <- tau * w[k]
    }
    for(i in 1:N){
      y1[i] ~ dnorm(mu_intercept + mu_x * x[i] + u[g[i]], pow(0.7, -2))
      y2[i] ~ dnorm(aux_intercept + v[h[i]], pow(0.7, -2))
    }
  }"
)

shared_nodes_reference <- function(name, parameters){
  frame <- shared_nodes_frame
  data  <- list(y1 = frame$y1, y2 = frame$y2, x = frame$x, g = as.integer(frame$g), N = nrow(frame), n_g = 8L)
  if(name == "shared") data <- c(data, list(h = as.integer(frame$h), n_h = 5L))
  model <- rjags::jags.model(textConnection(shared_nodes_reference_syntax[[name]]), data = data, n.chains = 4,
    inits = lapply(1:4, function(i) list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 100 + i)), quiet = TRUE)
  stats::update(model, 2000, progress.bar = "none")
  rjags::coda.samples(model, parameters, n.iter = 20000, progress.bar = "none")
}

# the posterior mean and SD of each parameter with their Monte Carlo SEs
shared_nodes_moments <- function(samples){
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

shared_nodes_gaussian <- function(y, covariance){
  factor <- chol(covariance)
  z <- backsolve(factor, y, transpose = TRUE)
  -0.5 * (length(y) * log(2 * pi) + sum(z^2)) - sum(log(diag(factor)))
}

# the log likelihood of the outcomes given the source s, the coefficients and
# random intercepts integrated out
shared_nodes_log_likelihood <- function(name, s){
  frame <- shared_nodes_frame
  n     <- nrow(frame)
  same_g <- outer(frame$g, frame$g, "==") * 1
  same_h <- outer(frame$h, frame$h, "==") * 1
  out <- shared_nodes_gaussian(frame$y1, matrix(1, n, n) + tcrossprod(frame$x) + s^2 * same_g + 0.49 * diag(n))
  if(name == "coefficient"){
    out + sum(stats::dnorm(frame$y2, s, 0.7, log = TRUE))
  }else{
    out + shared_nodes_gaussian(frame$y2, matrix(1, n, n) + s^2 * same_h + 0.49 * diag(n))
  }
}

# log of the integral of exp(log_f(s)) times the half-normal(0, 1) density,
# split at the mode (the prior mass beyond 10 is below 1e-22), and the
# posterior mean and SD of s
shared_nodes_source_integrals <- function(log_f){
  log_g <- function(s) vapply(s, function(value) log_f(value) + log(2) + stats::dnorm(value, log = TRUE), numeric(1))
  mode  <- stats::optimize(log_g, c(1e-8, 10), maximum = TRUE)
  integral <- function(power){
    g <- function(s) s^power * exp(log_g(s) - mode$objective)
    stats::integrate(g, 0, mode$maximum, rel.tol = 1e-10)$value + stats::integrate(g, mode$maximum, 10, rel.tol = 1e-10)$value
  }
  moments <- vapply(0:2, integral, numeric(1))
  mean <- moments[[2L]] / moments[[1L]]
  list(logml = mode$objective + log(moments[[1L]]), mean = mean, sd = sqrt(moments[[3L]] / moments[[1L]] - mean^2))
}

shared_nodes_log_posterior <- function(parameters, data){
  sum(stats::dnorm(data$y1, parameters$mu, 0.7, log = TRUE)) + sum(stats::dnorm(data$y2, parameters$aux, 0.7, log = TRUE))
}
shared_nodes_log_posterior_marginal <- function(parameters, data, bridge_context){
  random <- bridge_context$marginalized_random
  out <- shared_nodes_gaussian(data$y1 - parameters$mu, random$mu$covariance + 0.49 * diag(length(data$y1)))
  if(is.null(random$aux)){
    out + sum(stats::dnorm(data$y2, parameters$aux, 0.7, log = TRUE))
  }else{
    out + shared_nodes_gaussian(data$y2 - parameters$aux, random$aux$covariance + 0.49 * diag(length(data$y2)))
  }
}

test_that("formulas sharing a random-effect SD source match independent references", {

  models <- list(
    coefficient = list(
      fit = shared_nodes_fit(list(mu = ~ 1 + x + (1 | g), aux = ~ 1),
                             list(mu = prior_random(g = shared_nodes_block("aux_intercept"))),
                             aux_intercept = shared_nodes_positive),
      source = "aux_intercept", marginalize = list(mu = "g")),
    shared = list(
      fit = shared_nodes_fit(list(mu = ~ 1 + x + (1 | g), aux = ~ 1 + (1 | h)),
                             list(mu = prior_random(g = shared_nodes_block("tau")),
                                  aux = prior_random(h = shared_nodes_block("tau"))),
                             prior_list = list(tau = shared_nodes_positive), aux_intercept = shared_nodes_unit),
      source = "tau", marginalize = list(mu = "g", aux = "h"))
  )
  for(name in names(models)){
    fit <- models[[name]]$fit
    source_name <- models[[name]]$source
    expect_s3_class(fit, "BayesTools_fit")
    parameters <- unique(c("mu_intercept", "mu_x", "aux_intercept", source_name))
    # the realized random intercepts: u[j] of 'g' in 'mu' and, in the shared
    # model, v[k] of 'h' in 'aux' (the source times the standardized effect)
    realized <- function(draws){
      out <- draws[, source_name] * draws[, paste0("mu__xREx__g_xRE_Zx[", 1:8, ",1]"), drop = FALSE]
      colnames(out) <- paste0("u[", 1:8, "]")
      if(name == "shared"){
        v <- draws[, source_name] * draws[, paste0("aux__xREx__h_xRE_Zx[", 1:5, ",1]"), drop = FALSE]
        colnames(v) <- paste0("v[", 1:5, "]")
        out <- cbind(out, v)
      }
      out
    }
    # (as the fit's conditional predictors read them)
    first_rows <- match(1:8, as.integer(shared_nodes_frame$g))
    predictor  <- JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "conditional") -
      JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "fixed")
    expect_lt(max(abs(t(predictor[first_rows, , drop = FALSE]) - realized(as.matrix(coda::as.mcmc.list(fit)))[, 1:8])), 1e-10)
    fitted <- shared_nodes_moments(coda::as.mcmc.list(lapply(coda::as.mcmc.list(fit), function(chain){
      draws <- as.matrix(chain)
      coda::mcmc(cbind(draws[, parameters, drop = FALSE], realized(draws)))
    })))
    reference <- shared_nodes_moments(shared_nodes_reference(name, c(parameters, "u", if(name == "shared") "v")))
    for(parameter in names(fitted)){
      a <- fitted[[parameter]]
      b <- reference[[parameter]]
      expect_lt(abs(a[["mean"]] - b[["mean"]]), 4 * sqrt(a[["se_mean"]]^2 + b[["se_mean"]]^2), label = paste(name, parameter, "mean"))
      expect_lt(abs(a[["sd"]] - b[["sd"]]), 4 * sqrt(a[["se_sd"]]^2 + b[["se_sd"]]^2), label = paste(name, parameter, "SD"))
    }
    exact <- shared_nodes_source_integrals(function(s) shared_nodes_log_likelihood(name, s))
    source <- fitted[[models[[name]]$source]]
    expect_lt(abs(source[["mean"]] - exact$mean), 4 * source[["se_mean"]], label = paste(name, "source mean"))
    expect_lt(abs(source[["sd"]] - exact$sd), 4 * source[["se_sd"]], label = paste(name, "source SD"))

    for(seed in 1:3){
      conditional <- JAGS_bridgesampling(fit, log_posterior = shared_nodes_log_posterior, data = shared_nodes_data,
                                         seed = seed)
      marginal <- JAGS_bridgesampling(fit, log_posterior = shared_nodes_log_posterior_marginal,
                                      data = shared_nodes_data, seed = seed, bridge_context = "marginal",
                                      formula_random_effects_marginalize_list = models[[name]]$marginalize)
      for(bridge in list(conditional, marginal)){
        expect_lt(abs(bridge$logml - exact$logml), 4 * bridge$repetitions$mcse, label = paste(name, "logml, seed", seed))
      }
    }
  }
})
