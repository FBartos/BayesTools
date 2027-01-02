.average_model <- function(y = c(.12, -.3, .04, .26), se = c(.1, .2, .15, .12), mu_sd = .35, pet_sd = 1) {
  model <- bt_model(
    "model {
       label ~ dcat(mass[])
       s1 ~ dt(0, slopePrec, 1) T(0,)
       s2 ~ dt(0, 1, 1) T(0,)
       rho ~ dbeta(1, 1)
       for(j in 1:2){ z[j] ~ dnorm(0, 1) }
       for(i in 1:4){
         location[i] <- mu + tau * sqrt(rho) * z[id[i]] +
                        equals(label, 8) * s1 * se[i] + equals(label, 9) * s2 * se[i]^2
         y[i] ~ dnorm(location[i], 1 / (se[i]^2 + tau^2 * (1-rho)))
       }
     }",
    list(y = y, se = se, slopePrec = 1 / pet_sd^2, id = c(1L, 1L, 2L, 2L),
         mass = c(8, rep(1, 8))),
    list(mu = prior("normal", list(0, mu_sd)), tau = prior("normal", list(0, .25), list(0, Inf))),
    nulls = list(mu = prior("point", list(0)), tau = prior("point", list(0)))
  )
  d <- model$data
  nodes <- c("label", "s1", "s2", "bton1", "btgate1", "bton2", "btgate2", "rho", "z[1]", "z[2]")
  roles <- c("branch", "bias_slope", "bias_slope", "coefficient", "indicator",
             "scale", "indicator", "parameter", "innovation", "innovation")
  sites <- setNames(Map(function(node, role) list(node = node, role = role, scale = 1), nodes, roles), nodes)
  sites$s1$gate <- sites$s2$gate <- "label"
  sites$s1$active <- 8L
  sites$s2$active <- 9L
  sites$bton1$id <- "mu"
  sites$bton2$id <- "tau"
  sites$bton1$gate <- "btgate1"
  sites$bton2$gate <- "btgate2"
  sites$bton1$active <- sites$bton2$active <- 1L
  average <- list(type = "cluster", nodes = nodes, gates = 1L, group = as.integer(d$id),
                  second = integer(), design = cbind(d$y, 1, d$se, d$se^2, 1), variance = d$se^2,
                  diagonal = numeric(), sticks = character(), component = NULL)
  list(model = model, groups = list(list(method = "GatedSlice", nodes = "bton1", coarse = FALSE)),
       sites = sites, branches = 9L, average = average)
}

test_that("a Gaussian average updates a declared mixture and checks its likelihood", {
  args <- .average_model()
  fit <- function(x) bt_fit(do.call(bt_sampler_program, x), chains = 1L, sample = 80L,
                            adapt = 500L, burnin = 20L, seed = 1261L, silent = TRUE)
  chain <- fit(args)$execution$chains[[1L]]
  expect_true(all(is.finite(chain)))
  expect_true(any(chain[, "mu"] == 0) && any(chain[, "mu"] != 0))
  args$average$design[, 1L] <- 100
  expect_error(fit(args), "likelihood differs", class = "bt_engine_backend_error")
})

test_that("an almost collinear PET slope retains positive conditional precision", {
  # With constant SE and an active intercept, the PET information at
  # zero heterogeneity is 1 / (1/n + (mu_sd/SE)^2). A direct difference
  # of the total and fitted sums rounds this positive quantity to zero.
  se <- rep(2^-18, 4L)
  args <- .average_model(se * c(.12, -.3, .04, .26), se, mu_sd = 512, pet_sd = 50000)
  fit <- bt_fit(do.call(bt_sampler_program, args), chains = 1L, sample = 800L,
                adapt = 500L, burnin = 20L, seed = 974557L, silent = TRUE)
  expect_true(all(is.finite(fit$execution$chains[[1L]])))
})

test_that("a nearly collinear PET slope has the correct posterior odds", {
  se <- rep(2^-34, 4L)
  y <- -5 * se
  mu_sd <- 2^-7
  pet_sd <- 2^30
  args <- .average_model(y, se, mu_sd, pet_sd)
  m <- do.call(bt_sampler_program, args)
  fit <- bt_run(m$program, m$data, monitor = c("label", "btgate1", "btgate2"),
                modules = unique(c(m$modules, "BayesTools")), sampler_plan = m$sampler_plan_spec,
                chains = 1L, sample = 1200L, adapt = 500L, burnin = 20L, seed = 974557L)
  x <- fit$chains[[1L]]
  keep <- x[, "btgate1"] == 1 & x[, "btgate2"] == 0 & x[, "label"] %in% c(1, 8)
  expect_gt(sum(keep), 400L)

  # At zero heterogeneity with the intercept on, only the sample mean
  # distinguishes PET from no bias. Integrate its normal density ratio
  # over the standardized half-Cauchy shift. The prior odds are 1 to 8.
  s <- sqrt(mu_sd^2 + se[1]^2 / length(y))
  ratio <- function(z) {
    2 * stats::dcauchy(z, scale = pet_sd * se[1] / s) * exp(z * mean(y) / s - z^2 / 2)
  }
  bf <- stats::integrate(ratio, 0, Inf)$value
  expect_lt(abs(mean(x[keep, "label"] == 8) - bf / (8 + bf)), .03)
})

test_that("incomplete or inconsistent Gaussian declarations fail before compilation", {
  args <- .average_model()
  check <- function(x) expect_error(do.call(bt_sampler_program, x), class = "bt_invalid_model")
  changed <- args
  changed$branches <- 8L
  check(changed)
  changed <- args
  changed$average$nodes[2L] <- "s2"
  check(changed)
  changed <- args
  changed$average$variance[1L] <- 0
  check(changed)
  changed <- args
  changed$sites$s1$active <- 9L
  check(changed)
  changed <- args
  changed$sites$bton1$gate <- "btgate2"
  check(changed)
  changed <- args
  changed$average$type <- "nested"
  changed$average$second <- c(1L, 2L, 1L, 2L)
  expect_error(do.call(bt_sampler_program, changed), "parent group", class = "bt_invalid_model")
})
