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
  expect_equal(bt_exact_sum_prods(50000L, 50000L), 2.5e9, tolerance = 0)
  expect_error(bt_exact_sum_prods(2, c(4, 9)), class = "bt_ordinate_error")
  expect_error(bt_exact_sum_prods(1e308, 1e10), class = "bt_ordinate_error")

  # Partial sub-interval Beta quadrature reports error against P(lo <= U <= hi)
  bn_mid <- bt_beta_quad_nodes(1, 1, lo = 0.2, hi = 0.8, n_gl = 16L)
  expect_equal(sum(bn_mid$w), 0.6, tolerance = 1e-14)
  expect_lt(bn_mid$mass_error, 1e-12)
  bn_hi <- bt_beta_quad_nodes(2, 3, lo = 0.6, hi = 0.95, n_gl = 16L)
  expect_equal(sum(bn_hi$w), stats::pbeta(0.6, 2, 3, lower.tail = FALSE) - stats::pbeta(0.95, 2, 3, lower.tail = FALSE),
               tolerance = 1e-13)
  expect_lt(bn_hi$mass_error, 1e-12)
  expect_error(bt_beta_quad_nodes(1, 1, lo = 0.8, hi = 0.2), class = "bt_ordinate_error")
  expect_error(bt_gl_rule(0), class = "bt_ordinate_error")

  ig_lo <- bt_law_end_asymp(prior("invgamma", list(2, 1)), "lower")
  ln_lo <- bt_law_end_asymp(prior("lognormal", list(0, 1)), "lower")
  expect_true(is.infinite(ig_lo$order))
  expect_true(is.infinite(ln_lo$order))

  # Truncated moment prior at its location has polynomial order 2*r + 1
  for (ord in c(1, 2)) {
    m_pos <- prior("moment", list(tau = 1, order = ord), truncation = list(0, Inf))
    as_pos <- bt_law_end_asymp(m_pos, "lower")
    expect_equal(as_pos$order, 2 * ord + 1)
    ref_lc <- bt_log_density(m_pos, 1e-6) - 2 * ord * log(1e-6)
    expect_equal(as_pos$log_c, ref_lc, tolerance = 1e-5)

    m_neg <- prior("moment", list(tau = 1, order = ord), truncation = list(-Inf, 0))
    as_neg <- bt_law_end_asymp(m_neg, "upper")
    expect_equal(as_neg$order, 2 * ord + 1)
    expect_equal(as_neg$log_c, as_pos$log_c, tolerance = 1e-12)
  }
  expect_error(bt_law_end_asymp(prior("point", list(0)), "lower"), class = "bt_ordinate_error")

  expect_error(bt_hypothesis_error("invalid hypothesis"), class = "BayesTools_hypothesis_statement")
})

test_that("parallel abort checks start with a small calibration chunk even for large budgets", {
  abort_file <- tempfile("bt_abort_test_")
  on.exit(unlink(abort_file), add = TRUE)

  # 1. rjags parallel path
  rjags_steps <- integer()
  fn_rjags <- get(".engine_sample", envir = asNamespace("BayesTools"))
  env_rjags <- new.env(parent = environment(fn_rjags))
  env_rjags[["::"]] <- function(pkg, name) {
    p <- as.character(substitute(pkg))
    n <- as.character(substitute(name))
    if (p == "rjags" && n == "jags.model") return(function(...) structure(list(), class = "mock_jags"))
    if (p == "rjags" && n == "adapt") return(function(m, n.iter, ...) { rjags_steps <<- c(rjags_steps, n.iter); file.create(abort_file); TRUE })
    if (p == "stats" && n == "update") return(function(m, n.iter, ...) { rjags_steps <<- c(rjags_steps, n.iter); file.create(abort_file); NULL })
    getExportedValue(p, n)
  }
  environment(fn_rjags) <- env_rjags
  unlink(abort_file)
  err1 <- tryCatch(
    fn_rjags("model { x ~ dnorm(0, 1) }", list(), "x", list(list()), 100000L, 100000L, 100000L, 1L, TRUE, NULL, abort_file),
    error = function(e) e
  )
  expect_s3_class(err1, "bt_engine_sibling_abort_error")
  expect_length(rjags_steps, 1L)
  expect_lte(rjags_steps[1L], 25L)

  # 2. native parallel path
  native_steps <- integer()
  fn_native <- get(".engine_sample_native", envir = asNamespace("BayesTools"))
  env_native <- new.env(parent = environment(fn_native))
  env_native[[".Call"]] <- function(sym, ...) {
    nm <- as.character(substitute(sym))
    args <- list(...)
    if (identical(nm, "C_bt_jags_open")) return(list(handle = NULL, adapting = TRUE, output = ""))
    if (identical(nm, "C_bt_jags_close")) return(NULL)
    if (identical(nm, "C_bt_jags_update")) {
      native_steps <<- c(native_steps, args[[2L]])
      file.create(abort_file)
      return(NULL)
    }
    stop("unexpected native call: ", nm)
  }
  environment(fn_native) <- env_native
  unlink(abort_file)
  err2 <- tryCatch(
    fn_native("model { x ~ dnorm(0, 1) }", list(), "x", list(list()), 100000L, 100000L, 100000L, 1L, TRUE, list(), abort_file),
    error = function(e) e
  )
  expect_s3_class(err2, "bt_engine_sibling_abort_error")
  expect_length(native_steps, 1L)
  expect_lte(native_steps[1L], 25L)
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
