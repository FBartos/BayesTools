test_that("parallel bt_run aborts healthy sibling chains promptly on worker error", {
  skip_on_cran()
  t0 <- proc.time()[["elapsed"]]
  err <- tryCatch(
    bt_run(
      program = "model { mu ~ dgamma(1, 1); y ~ dnorm(mu, 1) }",
      data = list(y = 1),
      monitor = "mu",
      chains = 2L, adapt = 50000L, burnin = 50000L, sample = 50000L,
      cores = 2L, seed = 1L,
      inits = list(list(mu = -5), list(mu = 1))
    ),
    error = function(e) e
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  expect_s3_class(err, "bt_engine_backend_error")
  expect_lt(elapsed, 15)
})

test_that("shared quadrature, exact sum, and boundary asymptotic exports work", {
  gl <- bt_gl_rule(16L)
  expect_equal(sum(gl$w), 1, tolerance = 1e-14)
  expect_equal(sum(gl$w * gl$x^6), 1 / 7, tolerance = 1e-13)

  bn <- bt_beta_quad_nodes(0.001, 1, n_gl = 16L)
  expect_equal(sum(bn$w), 1, tolerance = 1e-12)
  expect_lt(bn$mass_error, 1e-12)

  expect_equal(bt_exact_sum_prods(c(1, 1e-16, -1), c(1, 1, 1)), 1e-16, tolerance = 1e-30)

  ig_lo <- bt_law_end_asymp(prior("invgamma", list(2, 1)), "lower")
  ln_lo <- bt_law_end_asymp(prior("lognormal", list(0, 1)), "lower")
  expect_true(is.infinite(ig_lo$order))
  expect_true(is.infinite(ln_lo$order))

  expect_error(bt_hypothesis_error("invalid hypothesis"), class = "BayesTools_hypothesis_statement")
})

test_that("bt_ordinate_plan supports direct and stratified plans without attribute side channels", {
  x <- stats::qnorm((seq_len(200L) - 0.5) / 200L)
  direct_inv <- function(i, t_vec) {
    m <- length(i)
    list(
      value = numeric(m),
      log_jacobian = numeric(m),
      log_density = stats::dnorm(t_vec, 0, 1, log = TRUE),
      quadrature_error = 0
    )
  }
  plan <- bt_ordinate_plan(x = x, direct = TRUE, inverse = direct_inv)
  expect_s3_class(plan, "bt_ordinate_plan")
  expect_null(plan$gaussian)
  expect_null(plan$log_kernel)

  res_q <- bt_ordinate(plan, at = c(-1, 0, 1), method = "qCMDE")
  res_i <- bt_ordinate(plan, at = c(-1, 0, 1), method = "IWMDE")
  expect_equal(res_q$values, stats::dnorm(c(-1, 0, 1)), tolerance = 1e-12)
  expect_equal(res_i$values, stats::dnorm(c(-1, 0, 1)), tolerance = 1e-12)
  expect_false(res_q$exact)

  # Mixed direct + exact Gaussian rows across two strata
  direct_mask <- rep(c(TRUE, FALSE), each = 100L)
  g <- matrix(NA_real_, 200L, 2L)
  g[!direct_mask, ] <- cbind(rep(0, 100L), rep(1, 100L))
  mixed_inv <- function(i, t_vec) {
    m <- length(i)
    ld <- rep(NA_real_, m)
    is_d <- direct_mask[i]
    ld[is_d] <- stats::dnorm(t_vec[is_d], 0, 1, log = TRUE)
    list(value = t_vec, log_jacobian = numeric(m), log_density = ld, quadrature_error = 0)
  }
  mixed_plan <- bt_ordinate_plan(
    x = x, gaussian = g, inverse = mixed_inv,
    direct = direct_mask, stratum = rep(1:2, each = 100L)
  )
  res_m <- bt_ordinate(mixed_plan, at = c(0, 0.5), method = "qCMDE")
  expect_equal(res_m$values, stats::dnorm(c(0, 0.5)), tolerance = 1e-12)

  # Contract errors
  expect_error(bt_ordinate_plan(x = x, direct = TRUE), class = "bt_ordinate_error")
  expect_error(bt_ordinate(plan, at = 0, direct = FALSE), class = "bt_ordinate_error")
  bad_inv <- function(i, t_vec) list(value = t_vec, log_jacobian = numeric(length(i)))
  bad_plan <- bt_ordinate_plan(x = x, direct = TRUE, inverse = bad_inv)
  expect_error(bt_ordinate(bad_plan, at = 0), class = "bt_ordinate_error")
})
