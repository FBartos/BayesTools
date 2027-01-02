test_that("a uniform partition retains the coordinates of the random intercepts", {
  design <- bt_design(~ x, data.frame(x = 1:6))
  p <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(), design, c(x = 1),
                         list(g = "random_intercept", h = "random_intercept", i = "random_intercept"))
  ids <- budget$weight_ids$random_intercept
  expect_length(ids, 2L)
  expect_equal(p$priors[[ids[1L]]]$parameters, list(alpha = 1, beta = 2))
  expect_equal(p$priors[[ids[2L]]]$parameters, list(alpha = 1, beta = 1))
  draws <- matrix(c(.4, .3, .25, .6), nrow = 1L, dimnames = list(NULL, c(budget$total, budget$parts, ids)))
  values <- bt_program_values(p, draws)
  fraction <- budget$leaves$fraction[!is.na(budget$leaves$block)]
  expect_equal(vapply(fraction, function(id) values[[id]], 0, USE.NAMES = FALSE), c(.25, .45, .30))
})

test_that("a Bernoulli random intercept is distinct from grouped and weighted terms", {
  d <- data.frame(x = seq_len(8), g = rep(1:4, each = 2))
  design <- bt_design(~ x, d)
  rows <- function(trials = NULL, z = rep(1, 8), family = "logit") {
    bt_latent_gaussian(design, rep(0:1, 4), family, trials = trials,
                       random = list(g = list(Z = matrix(z), group = d$g)))$bernoulli_intercept
  }
  expect_true(rows())
  expect_false(rows(c(2, rep(1, 7))))
  expect_false(rows(z = d$x))
  expect_false(rows(family = "probit"))
})

test_that("a weighted partition keeps its concentrations outside the uniform sampler", {
  design <- bt_design(~ x, data.frame(x = 1:6))
  for (weight in c(.25, 2)) {
    p <- bt_program()
    budget <- bt_r2_budget(p, prior_R2(weights = weight), design, c(x = 1),
                           list(g = "random_intercept", h = "random_intercept"))
    expect_equal(budget$weights, c(g = weight, h = weight))
    expect_null(budget$weight_ids$random_intercept)
  }
})

test_that("a Poisson gate uses the integrated likelihood once during adaptation", {
  skip_if_not_installed("rjags")
  y <- c(1, 3, 1, 1, 0, 2, 0, 1)
  design <- bt_design(~ 1, data.frame(y))
  groups <- list(g = list(Z = matrix(1, 8), group = rep(1:2, each = 4)),
                 h = list(Z = matrix(1, 8), group = rep(1:4, each = 2)))
  p <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(inclusion = .5), design,
                         blocks = list(g = "random_intercept", h = "random_intercept"))
  sd <- vapply(budget$leaves$variance, function(v) p$define(paste0("sqrt(", v, ")")), "")
  p$primitive("intercept", prior("point", list(0)))
  effects <- paste0("z", 1:6)
  model <- bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls,
    auxiliary = stats::setNames(rep(list(prior("normal", list(0, 1))), 6), effects),
    gaussian = list(likelihood = bt_latent_gaussian(design, y, "poisson", random = groups),
      loadings = list(g = matrix(sd[1]), h = matrix(sd[2])), coefficients = "0", effects = effects,
      replay = c(sprintf("u[%d] <- %s", 1:6, effects), sprintf(
        "for (i in 1:N) { y[i] ~ dpois(exp(%s*u[g[i]] + %s*u[h[i]+2])) }", sd[1], sd[2])),
      replay_data = list(y = y, g = groups$g$group, h = groups$h$group)))
  parts <- bt_r2_sampler(model, budget)
  parts$components <- list(unit = 1L, scale = 1, weights = budget$weight_ids$random_intercept)
  sampler <- bt_gaussian_sampler(model, budget = parts)
  model <- .bind_samplers(model, list(gaussian = sampler))

  # Read the first adaptation step before the joint update can change the gates.
  # Start both closed, with total variance one and unit-precision rows centered at zero.
  start <- c(bt_initial(model, c(budgetTotal = .5)), stats::setNames(list(0, 0), model$gates),
             list(btLatent = c(rep(1, 8), numeric(8))))
  initial <- lapply(.engine_seeds(1000L, 10100L), function(seed) c(start, list(.RNG.seed = seed)))
  file <- tempfile(fileext = ".bug")
  on.exit(unlink(file), add = TRUE)
  writeLines(model$program, file)
  .load_jags_packages(c(BayesTools = as.character(getNamespaceVersion("BayesTools"))))
  session <- .engine_jags(C_bt_jags_open, file, .engine_arrays(model$data, "data"), initial,
                          rep("base::Super-Duper", length(initial)), model$sampler_plan_spec)
  on.exit(.Call(C_bt_jags_close, session$handle), add = TRUE)
  .engine_jags(C_bt_jags_update, list(session$handle), 1L, 1L)
  states <- .engine_jags(C_bt_jags_collect, session$handle, 1L)$state

  # At the first gate, h is still closed. Each of the two groups of four
  # gives open/closed odds 1/sqrt(1 + 4v) at its newly drawn variance share v.
  v <- vapply(states, `[[`, 0, sampler$nodes[sampler$plan$components$sticks])
  gate <- vapply(states, `[[`, 0, sampler$nodes[sampler$plan$components$gates[1]])
  prob <- 1 / (2 + 4 * v)
  expect_lt(abs(sum(gate - prob)), 5 * sqrt(sum(prob * (1 - prob))))
})
