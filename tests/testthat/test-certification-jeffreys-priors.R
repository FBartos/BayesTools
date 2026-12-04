skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")

# The improper Jeffreys priors of the BayesTools JAGS module in hand-written
# models: dbt_jeffreys_location has the log density 0 on the real line and
# dbt_jeffreys_scale the log density -log(x) on the positive half-line. Each
# takes one dummy argument, which is ignored, and has no random draws.

.jeffreys_y <- c(4.9765, 2.101, 4.0312, 4.2662, 2.7318, 0.6181, 3.8379, 3.8986, 1.0609, 0.3713, 3.0863, 2.1737)

.jeffreys_normal_syntax <- "model{
  for(i in 1:N){ y[i] ~ dnorm(mu, 1 / sigma^2) }
  mu ~ dbt_jeffreys_location(0)
  sigma ~ dbt_jeffreys_scale(0)
}"

.jeffreys_model <- function(syntax, data, inits = NULL){

  connection <- textConnection(syntax)
  on.exit(close(connection))
  rjags::jags.model(connection, data = data, inits = inits, n.chains = max(1L, length(inits)),
                    n.adapt = 0L, quiet = TRUE)
}

test_that("the module evaluates both Jeffreys log densities and refuses truncation", {

  expect_true(.BayesTools_load_module(quiet = TRUE))
  rjags::load.module("dic", quiet = TRUE)

  # observed nodes enter the deviance with -2 times their log density; the
  # dummy arguments differ and are ignored
  data <- list(a = c(-3.7, 0, 1e6), b = c(2.5, 0.04, 7e5))
  model <- .jeffreys_model("model{
    a[1] ~ dbt_jeffreys_location(0)
    a[2] ~ dbt_jeffreys_location(-2.5)
    a[3] ~ dbt_jeffreys_location(1e300)
    b[1] ~ dbt_jeffreys_scale(0)
    b[2] ~ dbt_jeffreys_scale(-2.5)
    b[3] ~ dbt_jeffreys_scale(1e300)
  }", data)
  deviance <- as.numeric(rjags::coda.samples(model, "deviance", n.iter = 2L, progress.bar = "none")[[1L]])
  expect_lt(max(abs(deviance - 2 * sum(log(data$b)))), 1e-12)

  # at the boundary of the support the log density is -Inf; JAGS compiles an
  # observed node with constant parents there, as it does for stock laws
  boundary <- .jeffreys_model("model{ b ~ dbt_jeffreys_scale(0) }", list(b = 0))
  expect_identical(as.numeric(rjags::coda.samples(boundary, "deviance", n.iter = 1L, progress.bar = "none")[[1L]]), Inf)

  expect_error(
    .jeffreys_model(sub("dbt_jeffreys_scale(0)", "dbt_jeffreys_scale(0) T(0.1, 10)", .jeffreys_normal_syntax, fixed = TRUE),
                    list(y = .jeffreys_y, N = 12L), list(list(mu = 0, sigma = 1))),
    "Distribution cannot be bounded in distribution dbt_jeffreys_scale", fixed = TRUE
  )
})

test_that("a normal model with both Jeffreys priors reproduces the closed-form posterior quantiles", {

  # p(mu, sigma | y) is proportional to sigma^(-n - 1)
  # exp(-(SS + n (mu - ybar)^2) / (2 sigma^2)), so mu = ybar + s / sqrt(n) t_{n-1}
  # and SS / sigma^2 ~ chi^2_{n-1}. Each of the ten quantile errors must lie
  # within 4 Monte Carlo standard errors: sqrt(p (1 - p) / ESS) over the exact
  # density at the exact quantile, ESS that of the indicator below it. Under a
  # correct sampler all ten hold with probability 0.9994.
  expect_true(.BayesTools_load_module(quiet = TRUE))
  y  <- .jeffreys_y
  n  <- length(y)
  df <- n - 1
  ybar <- mean(y)
  SS   <- sum((y - ybar)^2)
  mu_scale <- sqrt(SS / df / n)
  probs <- c(0.025, 0.25, 0.5, 0.75, 0.975)
  exact <- list(
    mu    = list(quantile = ybar + mu_scale * stats::qt(probs, df),
                 density  = function(q) stats::dt((q - ybar) / mu_scale, df) / mu_scale),
    sigma = list(quantile = sqrt(SS / stats::qchisq(1 - probs, df)),
                 density  = function(q) stats::dchisq(SS / q^2, df) * 2 * SS / q^3)
  )

  inits <- lapply(1:4, function(chain){
    list(mu = ybar + c(-0.3, 0.1, 0.2, -0.1)[chain], sigma = stats::sd(y) * c(0.8, 1.1, 1.3, 0.9)[chain],
         .RNG.name = "base::Mersenne-Twister", .RNG.seed = 100L * chain + 7L)
  })
  model <- .jeffreys_model(.jeffreys_normal_syntax, list(y = y, N = n), inits)
  # the stock scalar slice sampler takes both nodes
  expect_identical(rjags::list.samplers(model),
                   stats::setNames(list("mu", "sigma"), rep("base::RealSlicer", 2L)))
  rjags::adapt(model, n.iter = 500L, end.adaptation = TRUE, progress.bar = "none")
  stats::update(model, n.iter = 1000L, progress.bar = "none")
  draws <- rjags::coda.samples(model, c("mu", "sigma"), n.iter = 25000L, progress.bar = "none")

  z <- unlist(lapply(c("mu", "sigma"), function(parameter){
    chains   <- lapply(draws, function(chain) as.numeric(chain[, parameter]))
    estimate <- stats::quantile(unlist(chains), probs, names = FALSE)
    truth    <- exact[[parameter]]
    ess <- vapply(seq_along(probs), function(k){
      sum(coda::effectiveSize(coda::as.mcmc.list(lapply(chains, function(chain){
        coda::mcmc(as.numeric(chain <= truth$quantile[k]))
      }))))
    }, numeric(1))
    (estimate - truth$quantile) / (sqrt(probs * (1 - probs) / ess) / truth$density(truth$quantile))
  }))
  expect_lt(max(abs(z)), 4)
})

test_that("a Jeffreys node that JAGS would sample from its prior stops with the distribution's error", {

  expect_true(.BayesTools_load_module(quiet = TRUE))
  message <- "The prior is improper and cannot be sampled. Supply an initial value for this node"
  data <- list(y = .jeffreys_y, N = 12L)

  # initialization draws a node without an initial value from its prior
  expect_error(.jeffreys_model(.jeffreys_normal_syntax, data, list(list(sigma = 1))),
               paste0(message, ".*in distribution dbt_jeffreys_location"))
  expect_error(.jeffreys_model(.jeffreys_normal_syntax, data, list(list(mu = 0))),
               paste0(message, ".*in distribution dbt_jeffreys_scale"))

  # a node without data below it is updated only when monitored, by a prior draw
  model <- .jeffreys_model("model{
    for(i in 1:N){ y[i] ~ dnorm(mu, 1 / sigma^2) }
    mu ~ dbt_jeffreys_location(0)
    sigma ~ dbt_jeffreys_scale(0)
    nu ~ dbt_jeffreys_location(0)
  }", data, list(list(mu = 0, sigma = 1, nu = 0)))
  rjags::adapt(model, n.iter = 10L, end.adaptation = TRUE, progress.bar = "none")
  stats::update(model, n.iter = 10L, progress.bar = "none")
  expect_identical(model$state()[[1L]]$nu, 0)
  expect_error(rjags::coda.samples(model, "nu", n.iter = 10L, progress.bar = "none"),
               paste0(message, ".*in distribution dbt_jeffreys_location"))
})
