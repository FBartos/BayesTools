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

test_that("only plans that own component coordinates require the new schema", {
  ordinary <- list(version = 2L, groups = list(list(reduced = list(joint = TRUE))))
  expect_identical(.engine_sampler_plan(ordinary), ordinary)
  previous <- ordinary
  previous$groups[[1L]]$reduced$components <- list(sticks = 1L, gates = integer())
  current <- previous
  current$version <- 3L
  expect_identical(.engine_sampler_plan(previous), current)
  expect_identical(.engine_sampler_plan(current), current)
  current$groups[[1L]]$reduced$components <- NULL
  expect_error(.engine_sampler_plan(current), "variance component", class = "bt_engine_request_error")
  previous$version <- 99L
  expect_error(.engine_sampler_plan(previous), class = "bt_engine_request_error")
})

test_that("a saved latent sampler without the joint flag still runs", {
  skip_if_not_installed("rjags")
  case <- latent_case("logit")
  model <- latent_model(case)
  unit <- stats::setNames(rep(list(1), length(case$design$ids)), case$design$ids)
  sampler <- bt_gaussian_sampler(model, unit, list(tau = list(rows = list(g = 1))))
  expect_false(any(c("joint", "components") %in% names(sampler$plan)))
  fit <- bt_fit(model, chains = 1, sample = 50, burnin = 100, adapt = 100, seed = 59, silent = TRUE,
                samplers = list(gaussian = sampler))
  saved <- .engine_validate(fit$execution)
  i <- which(vapply(saved$sampler_plan$groups, function(group) !is.null(group$reduced), NA))
  expect_length(i, 1L)
  saved$sampler_plan$groups[[i]]$reduced$joint <- NULL
  extended <- bt_extend(.engine_stamp(saved), sample = 20)
  expect_identical(extended$chains, bt_extend(fit$execution, sample = 20)$chains)
})
