test_that("covratio generic preserves stats::covratio on base models", {
  fit <- stats::lm(mpg ~ wt, data = mtcars)
  expect_equal(covratio(fit), stats::covratio(fit))
  expect_equal(dffits(fit), stats::dffits(fit))
})

test_that("bt_term_id and bt_term_label round-trip interaction identifiers", {
  expect_identical(bt_term_id(c("x", "a:b", "a:b:c")), c("x", "a__xXx__b", "a__xXx__b__xXx__c"))
  expect_identical(bt_term_id(c("x", "a:b"), prefix = "mu"), c("mu_x", "mu_a__xXx__b"))
  expect_identical(bt_term_label(c("mu_x", "mu_a__xXx__b")), c("mu_x", "mu_a:b"))
  expect_error(bt_term_id(1), class = "bt_error")
  expect_error(bt_term_label(NA_character_), class = "bt_error")
})

test_that("bt_regression handles overlapping term and coefficient ID names cleanly", {
  d <- data.frame(x = c(-1, 0, 1, 2), mu_x = c(2, 1, 0, -1), y = c(0.1, 0.2, 0.3, 0.4))
  design <- bt_design(~ x + mu_x, d)
  p <- prior("normal", list(0, 1))
  priors_id <- list(mu_intercept = p, mu_x = p, mu_mu_x = p)
  m_exp <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }",
                         list(y = d$y), priors_id, expanded = TRUE)
  expect_identical(sort(names(m_exp$priors)), sort(c("mu_intercept", "mu_x", "mu_mu_x")))
  m_auto <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }",
                          list(y = d$y), priors_id, expanded = FALSE)
  expect_identical(sort(names(m_auto$priors)), sort(c("mu_intercept", "mu_x", "mu_mu_x")))
  priors_term <- list(intercept = p, x = p, mu_x = p)
  m_term <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }",
                          list(y = d$y), priors_term, expanded = FALSE)
  expect_identical(sort(names(m_term$priors)), sort(c("mu_intercept", "mu_x", "mu_mu_x")))
})

test_that("public BayesTools errors inherit from bt_error", {
  expect_error(prior("normal", list(0, -1)), class = "bt_error")
  expect_error(bt_run("model { x ~ dnorm(0, 1) }", list(), "x", chains = 0), class = "bt_error")
  expect_error(bt_reflect_kde(1, 1), class = "bt_error")
})

test_that("PSOCK worker initializer runs in baseenv before loading BayesTools", {
  init_fn <- get(".engine_worker_init", envir = asNamespace("BayesTools"), inherits = FALSE)
  expect_identical(environment(init_fn), baseenv())
  res <- bt_run("model { theta ~ dnorm(0, 1) }", list(), "theta",
                chains = 2L, cores = 2L, sample = 10L, adapt = 0L, burnin = 0L, seed = 10L)
  expect_identical(vapply(res$chains, nrow, integer(1)), c(10L, 10L))
})

test_that("bt_regression resolves partial nulls jointly with coefficient-keyed priors", {
  d <- data.frame(y = c(0.1, 0.2, -0.1, 0.3), x = 1:4, mu_x = c(2, 1, 3, 2))
  design <- bt_design(~ x + mu_x, d, prefix = "mu")
  p <- prior("normal", list(0, 1))
  p0 <- prior("point", list(0))
  priors_id <- list(mu_intercept = p, mu_x = p, mu_mu_x = p)
  nulls_id <- list(mu_x = p0)
  m_auto <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }",
                          list(y = d$y), priors_id, nulls = nulls_id, expanded = FALSE)
  m_exp <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }",
                         list(y = d$y), priors_id, nulls = nulls_id, expanded = TRUE)
  expect_identical(names(m_auto$nulls), names(m_exp$nulls))
  expect_identical(names(m_auto$nulls), "mu_x")

  priors_term <- list(intercept = p, x = p, mu_x = p)
  m_term <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }",
                          list(y = d$y), priors_term, nulls = list(mu_x = p0), expanded = FALSE)
  expect_identical(names(m_term$nulls), "mu_mu_x")
})
