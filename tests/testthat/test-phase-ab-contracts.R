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
  # Dekker split overflow must fail explicitly instead of silently dropping rounding terms
  w_big <- 2^1000 * (1 + 2^-52)
  x_sml <- 2^-896 * (1 - 2^-52)
  expect_error(bt_exact_sum_prods(c(w_big, -2^104), c(x_sml, 1)), class = "bt_ordinate_error")

  # Partial sub-interval Beta quadrature reports error against P(lo <= U <= hi)
  bn_mid <- bt_beta_quad_nodes(1, 1, lo = 0.2, hi = 0.8, n_gl = 16L)
  expect_equal(sum(bn_mid$w), 0.6, tolerance = 1e-14)
  expect_lt(bn_mid$mass_error, 1e-12)
  bn_hi <- bt_beta_quad_nodes(2, 3, lo = 0.6, hi = 0.95, n_gl = 16L)
  expect_equal(sum(bn_hi$w), stats::pbeta(0.6, 2, 3, lower.tail = FALSE) - stats::pbeta(0.95, 2, 3, lower.tail = FALSE),
               tolerance = 1e-13)
  expect_lt(bn_hi$mass_error, 1e-12)
  # Deep asymmetric Beta tail interval avoids catastrophic cancellation in mass_error
  bn_asym <- bt_beta_quad_nodes(1, 100, lo = 0.4, hi = 0.45, n_gl = 16L)
  expect_lt(bn_asym$mass_error, 1e-30)
  expect_error(bt_beta_quad_nodes(1, 1, lo = 0.8, hi = 0.2), class = "bt_ordinate_error")
  expect_error(bt_gl_rule(0), class = "bt_ordinate_error")
  expect_error(bt_gl_rule(2^31), class = "bt_ordinate_error")
  expect_error(bt_beta_quad_nodes(1, 1, n_gl = 2^31), class = "bt_ordinate_error")
  expect_error(bt_beta_quad_nodes(1, 1, extra = "a"), class = "bt_ordinate_error")
  expect_error(bt_beta_quad_nodes(1, 1, probs = c(-0.1, 1.1)), class = "bt_ordinate_error")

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
  m_huge <- prior("moment", list(tau = 1e308, order = 1), truncation = list(0, Inf))
  as_huge <- bt_law_end_asymp(m_huge, "lower")
  expect_equal(as_huge$order, 3)
  expect_true(is.finite(as_huge$log_c))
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

  # 3. Cross-phase 4x growth cap across adapt -> burnin (both rjags and native),
  # plus 0-iter conjugate rjags::adapt and thin > 1 sampling calibration.
  rjags_phase <- list(adapt = integer(), burn = integer(), sample_raw = integer())
  rjags_iter <- 0L
  fn_rjags2 <- get(".engine_sample", envir = asNamespace("BayesTools"))
  env_rjags2 <- new.env(parent = environment(fn_rjags2))
  env_rjags2[["::"]] <- function(pkg, name) {
    p <- as.character(substitute(pkg))
    n <- as.character(substitute(name))
    if (p == "rjags" && n == "jags.model") {
      return(function(...) structure(list(iter = function() rjags_iter), class = "mock_jags"))
    }
    if (p == "rjags" && n == "adapt") {
      return(function(m, n.iter, ...) {
        rjags_phase$adapt <<- c(rjags_phase$adapt, n.iter)
        rjags_iter <<- rjags_iter + as.integer(n.iter)
        TRUE
      })
    }
    if (p == "stats" && n == "update") {
      return(function(m, n.iter, ...) {
        rjags_phase$burn <<- c(rjags_phase$burn, n.iter)
        file.create(abort_file)
        NULL
      })
    }
    getExportedValue(p, n)
  }
  environment(fn_rjags2) <- env_rjags2
  unlink(abort_file)
  err3 <- tryCatch(
    fn_rjags2("model { x ~ dnorm(0, 1) }", list(), "x", list(list()),
              sample = 50000L, burnin = 50000L, adapt = 26L, thin = 1L,
              silent = TRUE, sampler_plan = NULL, abort_file = abort_file),
    error = function(e) e
  )
  expect_s3_class(err3, "bt_engine_sibling_abort_error")
  expect_identical(rjags_phase$adapt, c(25L, 1L))
  expect_length(rjags_phase$burn, 1L)
  expect_lte(rjags_phase$burn[1L], 100L)

  # 0-iter conjugate rjags::adapt (iter() unchanged) must not accelerate burn-in chunking
  rjags_phase0 <- list(adapt = integer(), burn = integer())
  fn_rjags0 <- get(".engine_sample", envir = asNamespace("BayesTools"))
  env_rjags0 <- new.env(parent = environment(fn_rjags0))
  env_rjags0[["::"]] <- function(pkg, name) {
    p <- as.character(substitute(pkg))
    n <- as.character(substitute(name))
    if (p == "rjags" && n == "jags.model") {
      return(function(...) structure(list(iter = function() 0L), class = "mock_jags"))
    }
    if (p == "rjags" && n == "adapt") {
      return(function(m, n.iter, ...) { rjags_phase0$adapt <<- c(rjags_phase0$adapt, n.iter); TRUE })
    }
    if (p == "stats" && n == "update") {
      return(function(m, n.iter, ...) { rjags_phase0$burn <<- c(rjags_phase0$burn, n.iter); file.create(abort_file); NULL })
    }
    getExportedValue(p, n)
  }
  environment(fn_rjags0) <- env_rjags0
  unlink(abort_file)
  err0 <- tryCatch(
    fn_rjags0("model { x ~ dnorm(0, 1) }", list(), "x", list(list()),
              sample = 50000L, burnin = 50000L, adapt = 2000L, thin = 1L,
              silent = TRUE, sampler_plan = NULL, abort_file = abort_file),
    error = function(e) e
  )
  expect_s3_class(err0, "bt_engine_sibling_abort_error")
  expect_true(all(rjags_phase0$adapt <= 25L))
  expect_length(rjags_phase0$burn, 1L)
  expect_lte(rjags_phase0$burn[1L], 25L)

  # Uncalibrated sampling with thin = 10 uses floor(25 / 10) = 2 draws (20 raw iters <= 25)
  rjags_samp_raw <- integer()
  fn_rjags_thin <- get(".engine_sample", envir = asNamespace("BayesTools"))
  env_rjags_thin <- new.env(parent = environment(fn_rjags_thin))
  env_rjags_thin[["::"]] <- function(pkg, name) {
    p <- as.character(substitute(pkg))
    n <- as.character(substitute(name))
    if (p == "rjags" && n == "jags.model") {
      return(function(...) structure(list(iter = function() 0L), class = "mock_jags"))
    }
    if (p == "rjags" && n == "adapt") return(function(m, n.iter, ...) TRUE)
    if (p == "rjags" && n == "coda.samples") {
      return(function(m, variable.names, n.iter, thin, ...) {
        rjags_samp_raw <<- c(rjags_samp_raw, as.integer(n.iter))
        file.create(abort_file)
        list(coda::mcmc(matrix(0, nrow = as.integer(n.iter / thin), ncol = 1L, dimnames = list(NULL, "x")),
                        start = thin, thin = thin))
      })
    }
    getExportedValue(p, n)
  }
  environment(fn_rjags_thin) <- env_rjags_thin
  unlink(abort_file)
  err_thin <- tryCatch(
    fn_rjags_thin("model { x ~ dnorm(0, 1) }", list(), "x", list(list()),
                  sample = 1000L, burnin = 0L, adapt = 0L, thin = 10L,
                  silent = TRUE, sampler_plan = NULL, abort_file = abort_file),
    error = function(e) e
  )
  expect_s3_class(err_thin, "bt_engine_sibling_abort_error")
  expect_length(rjags_samp_raw, 1L)
  expect_lte(rjags_samp_raw[1L], 25L)

  # Native cross-phase 4x cap across adapt = 26 -> burnin = 50000
  native_phase <- integer()
  fn_native2 <- get(".engine_sample_native", envir = asNamespace("BayesTools"))
  env_native2 <- new.env(parent = environment(fn_native2))
  env_native2[[".Call"]] <- function(sym, ...) {
    nm <- as.character(substitute(sym))
    args <- list(...)
    if (identical(nm, "C_bt_jags_open")) return(list(handle = NULL, adapting = TRUE, output = ""))
    if (identical(nm, "C_bt_jags_adapt_finish")) return(TRUE)
    if (identical(nm, "C_bt_jags_close")) return(NULL)
    if (identical(nm, "C_bt_jags_update")) {
      native_phase <<- c(native_phase, as.integer(args[[2L]]))
      if (length(native_phase) >= 3L) file.create(abort_file)
      return(NULL)
    }
    stop("unexpected native call: ", nm)
  }
  environment(fn_native2) <- env_native2
  unlink(abort_file)
  err4 <- tryCatch(
    fn_native2("model { x ~ dnorm(0, 1) }", list(), "x", list(list()),
               sample = 50000L, burnin = 50000L, adapt = 26L, thin = 1L,
               silent = TRUE, sampler_plan = list(), abort_file = abort_file),
    error = function(e) e
  )
  expect_s3_class(err4, "bt_engine_sibling_abort_error")
  expect_identical(native_phase[1:2], c(25L, 1L))
  expect_lte(native_phase[3L], 100L)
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

test_that("error_measures generic and bridgesampling S3 registration work on bt_bridge_result", {
  fake_bridge <- structure(
    list(cv = 0.012, percentage = "1%", mcse_logml = 0.012, overlap = 0.9),
    class = "bt_bridge_result"
  )
  em <- error_measures(fake_bridge)
  expect_equal(em$cv, 0.012)
  expect_equal(em$re2, 0.012^2)
  expect_identical(em$percentage, "1%")
  expect_error(error_measures(fake_bridge, extra = 1), class = "bt_bridge_error")
  # Verify external bridgesampling::error_measures S3 hook in an isolated subprocess
  # so the main test session does not load bridgesampling.
  if (nzchar(system.file(package = "bridgesampling"))) {
    lp <- paste(deparse(.libPaths()), collapse = "")
    expr <- paste(
      sprintf(".libPaths(%s);", lp),
      "library(BayesTools);",
      "fb <- structure(list(cv=0.012, percentage='1%', mcse_logml=0.012, overlap=0.9), class='bt_bridge_result');",
      "em <- bridgesampling::error_measures(fb);",
      "stopifnot(abs(em$cv - 0.012) < 1e-12, abs(em$re2 - 0.012^2) < 1e-12)"
    )
    rc <- system2(file.path(R.home("bin"), "Rscript"),
                  c("--vanilla", "-e", shQuote(expr)),
                  stdout = FALSE, stderr = FALSE)
    expect_identical(rc, 0L)
  }
})

test_that("composite G7-K15 ordinate integration handles row chunking and narrow spikes", {
  # Large row count (> chunk_size = 2048) matches exact normal density
  set.seed(711L)
  m <- 2500L
  x <- stats::rnorm(m, mean = 0.3, sd = 0.7)
  ctrl <- bt_density_control("qCMDE", list(samples = Inf))
  lk <- function(rows, val) stats::dnorm(val, mean = 0.3, sd = 0.7, log = TRUE)
  res <- BayesTools:::.ordinate_integrate(lk, seq_len(m), x, rep(0.7, m),
                                          rep(-Inf, m), rep(Inf, m), ctrl, "tangent")
  expect_equal(res$log_mass, rep(0, m), tolerance = 1e-4)
  expect_lt(max(res$error), 1e-3)

  # Narrow off-center spike triggers adaptive refinement and resolves accurately
  lk_spike <- function(rows, val) stats::dnorm(val, mean = 0.2, sd = 0.05, log = TRUE)
  res_sp <- BayesTools:::.ordinate_integrate(lk_spike, seq_len(5L), rep(0, 5L), rep(1.0, 5L),
                                             rep(-Inf, 5L), rep(Inf, 5L), ctrl, "tangent")
  expect_equal(res_sp$log_mass, rep(0, 5L), tolerance = 1e-4)
  expect_gt(res_sp$points, 30L)

  # Sharp near-boundary conditional peak (e.g. tau | retained random effects near 0)
  # resolves via local-curvature retry inside bt_ordinate.
  x_nb <- c(seq(0.05, 0.45, length.out = 49L), 0.002)
  chain_nb <- rep(1:2, length.out = 50L)
  lk_nb <- function(rows, val) {
    # Inverse-gamma-like peak centered at x_nb[rows] with narrow SD = 0.15 * x_nb[rows]
    s <- 0.15 * x_nb[rows]
    stats::dnorm(val, mean = x_nb[rows], sd = s, log = TRUE) -
      stats::pnorm(0, mean = x_nb[rows], sd = s, lower.tail = FALSE, log.p = TRUE)
  }
  plan_nb <- bt_ordinate_plan(x = x_nb, log_kernel = lk_nb, lower = 0, upper = Inf)
  ord_nb <- bt_ordinate(plan_nb, at = c(0.1, 0.25, 0.4), chain = chain_nb, ids = seq_along(x_nb),
                        method = "qCMDE", control = list(samples = Inf))
  expect_true(is.finite(ord_nb$normalization_relative_error))
  expect_lt(ord_nb$normalization_relative_error, 1e-4)

  # Separated bimodal conditional density must resolve both modes without silently
  # normalizing only the nearby peak (regression test for narrow bimodal kernels).
  for (sd_bi in c(0.04, 0.01)) {
    set.seed(812L)
    x_bi <- c(stats::rnorm(200L, -1, sd_bi), stats::rnorm(200L, 1, sd_bi))
    chain_bi <- rep(1:2, length.out = length(x_bi))
    lk_bi <- function(rows, val) {
      a1 <- stats::dnorm(val, -1, sd_bi, log = TRUE) + log(0.5)
      a2 <- stats::dnorm(val,  1, sd_bi, log = TRUE) + log(0.5)
      m <- pmax(a1, a2)
      m + log(exp(a1 - m) + exp(a2 - m))
    }
    plan_bi <- bt_ordinate_plan(x = x_bi, log_kernel = lk_bi, lower = -Inf, upper = Inf)
    ord_bi <- bt_ordinate(plan_bi, at = c(-1, 1), chain = chain_bi, ids = seq_along(x_bi),
                          method = "qCMDE")
    exact_bi <- 0.5 * stats::dnorm(1, 1, sd_bi) + 0.5 * stats::dnorm(1, -1, sd_bi)
    expect_equal(unname(ord_bi$values), c(exact_bi, exact_bi), tolerance = 1e-3, info = paste("sd =", sd_bi))
    expect_lt(ord_bi$normalization_relative_error, 0.005)
  }

  # Unequal-width and unequal-weight separated bimodal mixtures (Astra R2 P1 #1 & Fable R2 P2 #5)
  cases_asym <- list(
    list(w = c(0.5, 0.5), m = c(-1, 1), s = c(0.15, 0.01), n = 400L, at = 1),
    list(w = c(0.6, 0.4), m = c(-1, 1), s = c(0.08, 0.005), n = 200L, at = 1),
    list(w = c(0.98, 0.02), m = c(0, 1), s = c(0.02, 0.02), n = 500L, at = 1)
  )
  for (cc in cases_asym) {
    set.seed(814L)
    n1 <- as.integer(round(cc$n * cc$w[1L]))
    n2 <- cc$n - n1
    x_a <- c(stats::rnorm(n1, cc$m[1L], cc$s[1L]), stats::rnorm(n2, cc$m[2L], cc$s[2L]))
    ch_a <- rep(1:2, length.out = cc$n)
    lk_a <- function(rows, val) {
      a1 <- stats::dnorm(val, cc$m[1L], cc$s[1L], log = TRUE) + log(cc$w[1L])
      a2 <- stats::dnorm(val, cc$m[2L], cc$s[2L], log = TRUE) + log(cc$w[2L])
      mx <- pmax(a1, a2)
      mx + log(exp(a1 - mx) + exp(a2 - mx))
    }
    pl_a <- bt_ordinate_plan(x = x_a, log_kernel = lk_a, lower = -Inf, upper = Inf)
    ord_a <- bt_ordinate(pl_a, at = cc$at, chain = ch_a, ids = seq_len(cc$n), method = "qCMDE")
    ex_a <- cc$w[1L] * stats::dnorm(cc$at, cc$m[1L], cc$s[1L]) +
      cc$w[2L] * stats::dnorm(cc$at, cc$m[2L], cc$s[2L])
    expect_equal(unname(ord_a$values), ex_a, tolerance = 1e-3)
    expect_lt(ord_a$normalization_relative_error, 1e-3)
  }

  # Varying-sd unimodal rows must not suffer false mass-drop vetoes (Fable R2 P2 #1)
  set.seed(815L)
  n_v <- 600L
  sd_v <- exp(stats::rnorm(n_v, 0, 2.2))
  x_v <- stats::rnorm(n_v, 0, sd_v)
  ch_v <- rep(1:2, length.out = n_v)
  lk_v <- function(rows, val) stats::dnorm(val, 0, sd_v[rows], log = TRUE)
  pl_v <- bt_ordinate_plan(x = x_v, log_kernel = lk_v, lower = -Inf, upper = Inf)
  ord_v <- bt_ordinate(pl_v, at = 0, chain = ch_v, ids = seq_len(n_v), method = "qCMDE",
                       control = list(samples = Inf))
  expect_lt(ord_v$normalization_relative_error, 0.025)
  expect_equal(unname(ord_v$values), mean(stats::dnorm(0, 0, sd_v)), tolerance = 1e-4)

  # Multi-scale 3-mode and wide-plus-embedded-spike mixtures (Astra R3 P1 #1)
  set.seed(1L)
  ix3 <- sample.int(3L, 300L, replace = TRUE, prob = c(0.5, 0.2, 0.3))
  m3 <- c(-1, -0.6, 1)
  s3 <- c(0.04, 0.005, 0.08)
  w3 <- c(0.5, 0.2, 0.3)
  x3 <- stats::rnorm(300L, m3[ix3], s3[ix3])
  lk3 <- function(rows, val) {
    a1 <- stats::dnorm(val, m3[1L], s3[1L], log = TRUE) + log(w3[1L])
    a2 <- stats::dnorm(val, m3[2L], s3[2L], log = TRUE) + log(w3[2L])
    a3 <- stats::dnorm(val, m3[3L], s3[3L], log = TRUE) + log(w3[3L])
    mx <- pmax(a1, a2, a3)
    mx + log(exp(a1 - mx) + exp(a2 - mx) + exp(a3 - mx))
  }
  ord3 <- bt_ordinate(bt_ordinate_plan(x = x3, log_kernel = lk3, lower = -Inf, upper = Inf),
                      at = m3, chain = rep(1:2, length.out = 300L), ids = seq_len(300L), method = "qCMDE")
  ex3 <- vapply(m3, function(z) sum(w3 * stats::dnorm(z, m3, s3)), numeric(1L))
  expect_equal(unname(ord3$values), ex3, tolerance = 1e-4)
  expect_lt(ord3$normalization_relative_error, 1e-4)

  set.seed(1L)
  ix2 <- sample.int(2L, 300L, replace = TRUE, prob = c(0.6, 0.4))
  m2 <- c(0, 1)
  s2 <- c(0.3, 0.001)
  w2 <- c(0.6, 0.4)
  x2 <- stats::rnorm(300L, m2[ix2], s2[ix2])
  lk2 <- function(rows, val) {
    a1 <- stats::dnorm(val, m2[1L], s2[1L], log = TRUE) + log(w2[1L])
    a2 <- stats::dnorm(val, m2[2L], s2[2L], log = TRUE) + log(w2[2L])
    mx <- pmax(a1, a2)
    mx + log(exp(a1 - mx) + exp(a2 - mx))
  }
  ord2 <- bt_ordinate(bt_ordinate_plan(x = x2, log_kernel = lk2, lower = -Inf, upper = Inf),
                      at = m2, chain = rep(1:2, length.out = 300L), ids = seq_len(300L), method = "qCMDE")
  ex2 <- vapply(m2, function(z) sum(w2 * stats::dnorm(z, m2, s2)), numeric(1L))
  expect_equal(unname(ord2$values), ex2, tolerance = 1e-3)
  expect_lt(ord2$normalization_relative_error, 1e-3)

  # Minority 5-8% and majority 80% embedded sharp spikes (Astra R4 P1 #1 / Fable Group 10)
  # Embedded narrow spikes (small-n, wider-spike, majority-spike) and smooth/heavy-tailed non-regressions
  for (cfg in list(
    list(seed = 3L, n = 300L, w = c(0.92, 0.08), m = c(0, 0.9), s = c(0.3, 0.001)),
    list(seed = 3L, n = 200L, w = c(0.92, 0.08), m = c(0, 0.9), s = c(0.3, 0.001)),
    list(seed = 68L, n = 200L, w = c(0.95, 0.05), m = c(0, 0.9), s = c(0.3, 0.001)),
    list(seed = 94L, n = 200L, w = c(0.95, 0.05), m = c(0, 0.75), s = c(0.3, 0.003)),
    list(seed = 32L, n = 200L, w = c(0.96, 0.04), m = c(0, 0.45), s = c(0.3, 0.002)),
    list(seed = 58L, n = 300L, w = c(0.97, 0.03), m = c(0, 0.9), s = c(0.3, 0.002)),
    list(seed = 14L, n = 300L, w = c(0.97, 0.03), m = c(0, 0.75), s = c(0.3, 0.004)),
    list(seed = 28L, n = 500L, w = c(0.98, 0.02), m = c(0, 0.75), s = c(0.3, 0.002)),
    list(seed = 8L, n = 400L, w = c(0.975, 0.025), m = c(0, 0.45), s = c(0.3, 0.002)),
    list(seed = 31L, n = 400L, w = c(0.975, 0.025), m = c(0, 0.75), s = c(0.3, 0.004)),
    list(seed = 10L, n = 200L, w = c(0.97, 0.03), m = c(0, 0.6), s = c(0.3, 0.002)),
    list(seed = 8L, n = 300L, w = c(0.95, 0.05), m = c(0, 0.9), s = c(0.3, 0.001)),
    list(seed = 31L, n = 500L, w = c(0.98, 0.02), m = c(0, 0.75), s = c(0.3, 0.002)),
    list(seed = 11L, n = 200L, w = c(0.95, 0.05), m = c(0, 0.75), s = c(0.3, 0.0005)),
    list(seed = 11L, n = 200L, w = c(0.95, 0.05), m = c(0, 0.9), s = c(0.3, 0.002)),
    list(seed = 10L, n = 150L, w = c(0.95, 0.05), m = c(0, 0.9), s = c(0.3, 0.001)),
    list(seed = 1L, n = 300L, w = c(0.95, 0.05), m = c(0, 0.9), s = c(0.3, 0.001)),
    list(seed = 1L, n = 300L, w = c(0.95, 0.05), m = c(0, 0.9), s = c(0.3, 0.003)),
    list(seed = 700L, n = 400L, w = c(0.95, 0.05), m = c(0, 3.0), s = c(1.0, 0.02)),
    list(seed = 700L, n = 400L, w = c(0.20, 0.80), m = c(0, 3.0), s = c(1.0, 0.001)),
    list(seed = 700L, n = 400L, w = c(0.20, 0.80), m = c(0, 0.5), s = c(1.0, 0.0002)),
    list(seed = 20L, n = 400L, w = c(0.50, 0.50), m = c(-1, 1.0), s = c(0.15, 0.01))
  )) {
    set.seed(cfg$seed)
    ix_s <- sample.int(2L, cfg$n, replace = TRUE, prob = cfg$w)
    x_s <- stats::rnorm(cfg$n, cfg$m[ix_s], cfg$s[ix_s])
    lk_s <- function(rows, val) {
      a1 <- stats::dnorm(val, cfg$m[1L], cfg$s[1L], log = TRUE) + log(cfg$w[1L])
      a2 <- stats::dnorm(val, cfg$m[2L], cfg$s[2L], log = TRUE) + log(cfg$w[2L])
      mx <- pmax(a1, a2)
      mx + log(exp(a1 - mx) + exp(a2 - mx))
    }
    ord_s <- bt_ordinate(bt_ordinate_plan(x = x_s, log_kernel = lk_s, lower = -Inf, upper = Inf),
                         at = cfg$m, chain = rep(1:2, each = cfg$n / 2L), ids = seq_len(cfg$n), method = "qCMDE")
    ex_s <- vapply(cfg$m, function(z) sum(cfg$w * stats::dnorm(z, cfg$m, cfg$s)), numeric(1L))
    expect_equal(unname(ord_s$values), ex_s, tolerance = 1e-3)
    expect_true(is.finite(ord_s$normalization_relative_error))
    expect_lt(ord_s$normalization_relative_error, 1e-3)
  }

  # Heavy-tailed unimodal Cauchy posterior must not receive spurious tail subdivisions
  set.seed(401L)
  n_c <- 200L
  sc_c <- exp(stats::rnorm(n_c, 0, 0.5))
  x_c <- sc_c * stats::rt(n_c, 1)
  lk_c <- function(rows, val) stats::dt(val / sc_c[rows], 1, log = TRUE) - log(sc_c[rows])
  ord_c <- bt_ordinate(bt_ordinate_plan(x = x_c, log_kernel = lk_c, lower = -Inf, upper = Inf),
                       at = c(0, 2), chain = rep(1:2, length.out = n_c), ids = seq_len(n_c), method = "qCMDE")
  ex_c <- vapply(c(0, 2), function(t) mean(stats::dcauchy(t, scale = sc_c)), numeric(1L))
  expect_equal(unname(ord_c$values), ex_c, tolerance = 1e-3)
  expect_true(is.finite(ord_c$normalization_relative_error))
  expect_lt(ord_c$normalization_relative_error, 0.01)

  # One-sided embedded half-normal spikes at lower = 0 and upper = 0 boundaries (Astra R8 P1)
  for (hb in list(
    list(seed = 11L, n = 200L, w = 0.06, s = 0.0005, upper_side = FALSE),
    list(seed = 11L, n = 200L, w = 0.06, s = 0.0005, upper_side = TRUE),
    list(seed = 11L, n = 200L, w = 0.06, s = 0.00055, upper_side = FALSE)
  )) {
    set.seed(hb$seed)
    ix_h <- sample.int(2L, hb$n, replace = TRUE, prob = c(1 - hb$w, hb$w))
    x_h <- abs(stats::rnorm(hb$n, 0, c(0.3, hb$s)[ix_h]))
    if (hb$upper_side) x_h <- -x_h
    lk_h <- function(rows, val) {
      a <- log(1 - hb$w) + stats::dnorm(val, 0, 0.3, log = TRUE)
      b <- log(hb$w) + stats::dnorm(val, 0, hb$s, log = TRUE)
      log(2) + pmax(a, b) + log1p(exp(-abs(a - b)))
    }
    at_h <- if (hb$upper_side) c(-0.2, 0) else c(0, 0.2)
    ord_h <- bt_ordinate(
      bt_ordinate_plan(
        x = x_h, log_kernel = lk_h,
        lower = if (hb$upper_side) -Inf else 0,
        upper = if (hb$upper_side) 0 else Inf
      ),
      at = at_h, chain = rep(1:2, each = hb$n / 2L), ids = seq_len(hb$n), method = "qCMDE"
    )
    ex_h <- 2 * ((1 - hb$w) * stats::dnorm(at_h, 0, 0.3) + hb$w * stats::dnorm(at_h, 0, hb$s))
    expect_equal(unname(ord_h$values), ex_h, tolerance = 1e-4)
    expect_lt(ord_h$normalization_relative_error, 1e-4)
  }

  # Row-dependent conditional mixtures: continuous Beta weights (seed 13 + aligned
  # row-order rotation check), two-state weights (seed 2), and reflected half-normal
  # boundary spikes (seed 18, lower = 0 and upper = 0) (Astra R9 P1 #1)
  set.seed(13L)
  n_b <- 300L
  w_b <- stats::rbeta(n_b, 0.2, 4.8)
  ix_b <- stats::runif(n_b) < w_b
  x_b <- stats::rnorm(n_b, 0.75 * ix_b, ifelse(ix_b, 0.001, 0.3))
  lk_b <- function(rows, val) {
    a <- log1p(-w_b[rows]) + stats::dnorm(val, 0, 0.3, log = TRUE)
    b <- log(w_b[rows]) + stats::dnorm(val, 0.75, 0.001, log = TRUE)
    pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  at_b <- c(0, 0.15)
  ex_b <- (1 - mean(w_b)) * stats::dnorm(at_b, 0, 0.3) + mean(w_b) * stats::dnorm(at_b, 0.75, 0.001)
  ch_b <- rep(1:2, each = n_b / 2L)
  ord_b <- bt_ordinate(x_b, at_b, lk_b, chain = ch_b, ids = seq_len(n_b), method = "qCMDE")
  expect_equal(unname(ord_b$values), ex_b, tolerance = 1e-6)
  expect_lt(ord_b$normalization_relative_error, 1e-4)
  perm_b <- c(2:n_b, 1L)
  w_bp <- w_b[perm_b]
  lk_bp <- function(rows, val) {
    a <- log1p(-w_bp[rows]) + stats::dnorm(val, 0, 0.3, log = TRUE)
    b <- log(w_bp[rows]) + stats::dnorm(val, 0.75, 0.001, log = TRUE)
    pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  ord_bp <- bt_ordinate(x_b[perm_b], at_b, lk_bp, chain = ch_b[perm_b], ids = seq_len(n_b)[perm_b], method = "qCMDE")
  expect_equal(unname(ord_bp$values), unname(ord_b$values), tolerance = 1e-12)

  set.seed(2L)
  w_j <- ifelse(stats::runif(n_b) < 0.4, 0.1, 0.0001)
  ix_j <- stats::runif(n_b) < w_j
  x_j <- stats::rnorm(n_b, 0.75 * ix_j, ifelse(ix_j, 0.001, 0.3))
  lk_j <- function(rows, val) {
    a <- log1p(-w_j[rows]) + stats::dnorm(val, 0, 0.3, log = TRUE)
    b <- log(w_j[rows]) + stats::dnorm(val, 0.75, 0.001, log = TRUE)
    pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  ex_j <- (1 - mean(w_j)) * stats::dnorm(at_b, 0, 0.3) + mean(w_j) * stats::dnorm(at_b, 0.75, 0.001)
  ord_j <- bt_ordinate(x_j, at_b, lk_j, chain = ch_b, ids = seq_len(n_b), method = "qCMDE")
  expect_equal(unname(ord_j$values), ex_j, tolerance = 1e-6)
  expect_lt(ord_j$normalization_relative_error, 1e-4)

  for (side_h in c(1, -1)) {
    set.seed(18L)
    n_vh <- 200L
    w_vh <- stats::rbeta(n_vh, 0.2, 4.8)
    ix_vh <- stats::runif(n_vh) < w_vh
    x_vh <- side_h * abs(stats::rnorm(n_vh, 0, ifelse(ix_vh, 0.0003, 0.3)))
    lk_vh <- function(rows, val) {
      a <- log1p(-w_vh[rows]) + stats::dnorm(val, 0, 0.3, log = TRUE)
      b <- log(w_vh[rows]) + stats::dnorm(val, 0, 0.0003, log = TRUE)
      log(2) + pmax(a, b) + log1p(exp(-abs(a - b)))
    }
    at_vh <- side_h * c(0.1, 0.2)
    ex_vh <- 2 * ((1 - mean(w_vh)) * stats::dnorm(at_vh, 0, 0.3) + mean(w_vh) * stats::dnorm(at_vh, 0, 0.0003))
    ord_vh <- bt_ordinate(
      x_vh, at_vh, lk_vh,
      lower = if (side_h > 0) 0 else -Inf, upper = if (side_h < 0) 0 else Inf,
      chain = rep(1:2, each = 100L), ids = seq_len(n_vh), method = "qCMDE"
    )
    expect_equal(unname(ord_vh$values), ex_vh, tolerance = 1e-4)
    expect_lt(ord_vh$normalization_relative_error, 1e-3)
  }

  # Integrable boundary singularities Gamma(shape < 1) (both orientations) and Beta(0.15, 0.15) (Astra R9 P1 #2)
  for (g_cfg in list(
    list(seed = 2L, shape = 0.25, upper_side = FALSE),
    list(seed = 46L, shape = 0.25, upper_side = FALSE),
    list(seed = 4L, shape = 0.20, upper_side = FALSE),
    list(seed = 67L, shape = 0.20, upper_side = FALSE),
    list(seed = 8L, shape = 0.15, upper_side = FALSE),
    list(seed = 8L, shape = 0.15, upper_side = TRUE)
  )) {
    set.seed(g_cfg$seed)
    x_g <- stats::rgamma(200L, shape = g_cfg$shape)
    if (g_cfg$upper_side) x_g <- -x_g
    at_g <- if (g_cfg$upper_side) c(-0.2, -0.05) else c(0.05, 0.2)
    lk_g <- if (g_cfg$upper_side) {
      function(r, z) stats::dgamma(-z, shape = g_cfg$shape, log = TRUE)
    } else {
      function(r, z) stats::dgamma(z, shape = g_cfg$shape, log = TRUE)
    }
    ord_g <- bt_ordinate(
      bt_ordinate_plan(
        x = x_g, log_kernel = lk_g,
        lower = if (g_cfg$upper_side) -Inf else 0,
        upper = if (g_cfg$upper_side) 0 else Inf
      ),
      at = at_g, chain = rep(1:2, each = 100L), ids = seq_len(200L), method = "qCMDE"
    )
    ex_g <- stats::dgamma(abs(at_g), shape = g_cfg$shape)
    expect_equal(unname(ord_g$values), ex_g, tolerance = 1e-4)
    expect_lt(ord_g$normalization_relative_error, 5e-3)
  }
  set.seed(7L)
  x_beta <- stats::rbeta(200L, 0.15, 0.15)
  at_beta <- c(0.2, 0.5, 0.8)
  ord_beta <- bt_ordinate(
    x_beta, at_beta, function(r, z) stats::dbeta(z, 0.15, 0.15, log = TRUE),
    lower = 0, upper = 1, chain = rep(1:2, each = 100L), ids = seq_len(200L), method = "qCMDE"
  )
  expect_equal(unname(ord_beta$values), stats::dbeta(at_beta, 0.15, 0.15), tolerance = 5e-3)
  expect_lt(ord_beta$normalization_relative_error, 0.02)

  # Strictly interior Beta(0.15, 0.15) seed 2: initial quadrature must not evaluate
  # exact singular endpoints before log-boundary integration runs (Astra R10 Sec 3.6).
  set.seed(2L)
  x_b2 <- stats::rbeta(200L, 0.15, 0.15)
  expect_true(all(x_b2 > 0 & x_b2 < 1))
  ord_b2 <- bt_ordinate(
    x_b2, at_beta, function(r, z) stats::dbeta(z, 0.15, 0.15, log = TRUE),
    lower = 0, upper = 1, chain = rep(1:2, each = 100L), ids = seq_len(200L), method = "qCMDE"
  )
  expect_equal(unname(ord_b2$values), stats::dbeta(at_beta, 0.15, 0.15), tolerance = 5e-3)
  expect_lt(ord_b2$normalization_relative_error, 0.02)

  # Nonzero singular boundaries with material unrepresentable half-ULP mass must
  # withhold BF-grade approval instead of silently passing (Astra R10 P1 #2).
  set.seed(6L)
  x_b6 <- stats::rbeta(200L, 0.15, 0.10)
  expect_true(all(x_b6 > 0 & x_b6 < 1))
  ord_b6 <- bt_ordinate(
    x_b6, at_beta, function(r, z) stats::dbeta(z, 0.15, 0.10, log = TRUE),
    lower = 0, upper = 1, chain = rep(1:2, each = 100L), ids = seq_len(200L), method = "qCMDE"
  )
  expect_gte(ord_b6$normalization_relative_error, 0.05)

  set.seed(769L)
  x_g769 <- stats::rgamma(200L, shape = 0.10)
  expect_true(all(1 + x_g769 > 1))
  at_g769 <- c(0.05, 0.2)
  ord_g0 <- bt_ordinate(
    x_g769, at_g769, function(r, z) stats::dgamma(z, shape = 0.10, log = TRUE),
    lower = 0, chain = rep(1:2, each = 100L), ids = seq_len(200L), method = "qCMDE"
  )
  expect_equal(unname(ord_g0$values), stats::dgamma(at_g769, shape = 0.10), tolerance = 1e-5)
  expect_lt(ord_g0$normalization_relative_error, 1e-4)
  ord_g1 <- bt_ordinate(
    1 + x_g769, 1 + at_g769, function(r, z) stats::dgamma(z - 1, shape = 0.10, log = TRUE),
    lower = 1, chain = rep(1:2, each = 100L), ids = seq_len(200L), method = "qCMDE"
  )
  expect_gte(ord_g1$normalization_relative_error, 0.05)

  # Moving-location narrow conditional mixtures must never silently drop mass
  # in whole-support retries and pass BF-grade with > 1% error (Astra R10 P1 #1).
  for (m_cfg in list(
    list(seed = 11L, p = 0.04, m = 0.75, s = 0.002),
    list(seed = 11L, p = 0.04, m = 0.45, s = 0.001),
    list(seed = 20L, p = 0.04, m = 0.75, s = 0.001),
    list(seed = 4L,  p = 0.10, m = 0.45, s = 0.0005),
    list(seed = 15L, p = 0.10, m = 0.45, s = 0.001)
  )) {
    set.seed(m_cfg$seed)
    n_mv <- 300L
    mu_mv <- stats::rnorm(n_mv, m_cfg$m, 0.03)
    ix_mv <- stats::runif(n_mv) < m_cfg$p
    x_mv <- stats::rnorm(n_mv, mu_mv * ix_mv, ifelse(ix_mv, m_cfg$s, 0.3))
    lk_mv <- function(rows, val) {
      a <- log1p(-m_cfg$p) + stats::dnorm(val, 0, 0.3, log = TRUE)
      b <- log(m_cfg$p) + stats::dnorm(val, mu_mv[rows], m_cfg$s, log = TRUE)
      pmax(a, b) + log1p(exp(-abs(a - b)))
    }
    at_mv <- c(0, 0.15)
    ex_mv <- vapply(at_mv, function(t) mean((1 - m_cfg$p) * stats::dnorm(t, 0, 0.3) + m_cfg$p * stats::dnorm(t, mu_mv, m_cfg$s)), 0)
    ord_mv <- bt_ordinate(
      x_mv, at_mv, lk_mv,
      chain = rep(1:2, each = n_mv / 2L), ids = seq_len(n_mv), method = "qCMDE"
    )
    rel_mv <- max(abs(unname(ord_mv$values) / ex_mv - 1))
    expect_true(rel_mv < 0.01 || !is.finite(ord_mv$normalization_relative_error) ||
                  ord_mv$normalization_relative_error >= 0.025)
  }

  # Binary-state moving peaks with a single sampled draw in the minority state
  # (Astra R11 P1 #1: seed 19 at 0.45/0.75 and seed 7 at -0.75/0.75).
  for (b_cfg in list(
    list(seed = 19L, other = 0.45),
    list(seed = 7L,  other = -0.75)
  )) {
    set.seed(b_cfg$seed)
    n_bin <- 200L
    st_bin <- stats::runif(n_bin) < 0.25
    mu_bin <- ifelse(st_bin, b_cfg$other, 0.75)
    ix_bin <- stats::runif(n_bin) < 0.05
    x_bin <- stats::rnorm(n_bin, mu_bin * ix_bin, ifelse(ix_bin, 0.001, 0.3))
    lk_bin <- function(rows, val) {
      a <- log(0.95) + stats::dnorm(val, 0, 0.3, log = TRUE)
      b <- log(0.05) + stats::dnorm(val, mu_bin[rows], 0.001, log = TRUE)
      pmax(a, b) + log1p(exp(-abs(a - b)))
    }
    at_bin <- c(0, 0.15)
    ex_bin <- vapply(at_bin, function(t) mean(0.95 * stats::dnorm(t, 0, 0.3) + 0.05 * stats::dnorm(t, mu_bin, 0.001)), 0)
    ord_bin <- bt_ordinate(
      x_bin, at_bin, lk_bin,
      chain = rep(1:2, each = n_bin / 2L), ids = seq_len(n_bin), method = "qCMDE"
    )
    expect_equal(unname(ord_bin$values), ex_bin, tolerance = 1e-5)
    expect_lt(ord_bin$normalization_relative_error, 1e-4)
  }

  # Uniform + singular Beta mixtures at upper = 1 (Astra R11 P1 #2: seeds 577 & 794):
  # half-ULP truncation diagnostic must be preserved even if log-boundary retry is rejected.
  for (ub_seed in c(577L, 794L)) {
    set.seed(ub_seed)
    n_ub <- 200L
    ix_ub <- stats::runif(n_ub) < 0.1
    x_ub <- stats::rbeta(n_ub, 1, ifelse(ix_ub, 0.05, 1))
    expect_true(all(x_ub > 0 & x_ub < 1))
    at_ub <- c(0.25, 0.5, 0.75)
    ord_ub <- bt_ordinate(
      x_ub, at_ub, function(r, z) log(0.9 + 0.1 * stats::dbeta(z, 1, 0.05)),
      lower = 0, upper = 1, chain = rep(1:2, each = n_ub / 2L), ids = seq_len(n_ub), method = "qCMDE"
    )
    expect_gte(ord_ub$normalization_relative_error, 0.05)
    # Reflected to zero boundary: exact double precision resolves cleanly.
    ord_ub0 <- bt_ordinate(
      1 - x_ub, 1 - at_ub, function(r, z) log(0.9 + 0.1 * stats::dbeta(z, 0.05, 1)),
      lower = 0, upper = 1, chain = rep(1:2, each = n_ub / 2L), ids = seq_len(n_ub), method = "qCMDE"
    )
    ex_ub <- 0.9 + 0.005 * (1 - at_ub)^(-0.95)
    expect_equal(unname(ord_ub0$values), ex_ub, tolerance = 1e-3)
    expect_lt(ord_ub0$normalization_relative_error, 0.02)
  }

  # Astra R12/R13 moving-peak cases: low-prevalence minority state (seed 24),
  # screening scale retained in refinement (seed 195), elevated adjacent probe
  # without a minority draw (seed 3), off-center minority draws (seeds 858,
  # 1807, 1522), cross-depth retained elevated probes (seed 2004), and
  # stratified off-center peak (seed 1522 with stratum = state).
  for (r12_cfg in list(
    list(seed = 24L,   q = 0.05, p = 0.25, other = -0.75, s = 0.001,  grouped = FALSE),
    list(seed = 195L,  q = 0.25, p = 0.05, other = 0.45,  s = 0.002,  grouped = FALSE),
    list(seed = 3L,    q = 0.25, p = 0.05, other = 0.45,  s = 0.0005, grouped = FALSE),
    list(seed = 858L,  q = 0.25, p = 0.05, other = 0.45,  s = 0.002,  grouped = FALSE),
    list(seed = 1807L, q = 0.25, p = 0.05, other = 0.45,  s = 0.002,  grouped = FALSE),
    list(seed = 2004L, q = 0.25, p = 0.05, other = 0.30,  s = 0.001,  grouped = FALSE),
    list(seed = 1522L, q = 0.25, p = 0.05, other = 0.30,  s = 0.001,  grouped = FALSE),
    list(seed = 1522L, q = 0.25, p = 0.05, other = 0.30,  s = 0.001,  grouped = TRUE),
    list(seed = 2962L, q = 0.25, p = 0.05, other = 0.30,  s = 0.001,  grouped = TRUE),
    list(seed = 1807L, q = 0.25, p = 0.05, other = 0.30,  s = 0.0005, grouped = FALSE),
    list(seed = 5114L, q = 0.25, p = 0.05, other = 0.30,  s = 0.001,  grouped = TRUE),
    list(seed = 6435L, q = 0.25, p = 0.05, other = 0.10,  s = 0.001,  grouped = TRUE),
    list(seed = 6484L, q = 0.25, p = 0.05, other = 0.10,  s = 0.001,  grouped = TRUE)
  )) {
    set.seed(r12_cfg$seed)
    n_r <- 200L
    st_r <- stats::runif(n_r) < r12_cfg$q
    mu_r <- ifelse(st_r, r12_cfg$other, 0.75)
    ix_r <- stats::runif(n_r) < r12_cfg$p
    x_r <- stats::rnorm(n_r, mu_r * ix_r, ifelse(ix_r, r12_cfg$s, 0.3))
    lk_r <- function(rows, val) {
      a <- log1p(-r12_cfg$p) + stats::dnorm(val, 0, 0.3, log = TRUE)
      b <- log(r12_cfg$p) + stats::dnorm(val, mu_r[rows], r12_cfg$s, log = TRUE)
      pmax(a, b) + log1p(exp(-abs(a - b)))
    }
    at_r <- c(0, 0.15)
    ex_r <- vapply(at_r, function(t) mean((1 - r12_cfg$p) * stats::dnorm(t, 0, 0.3) + r12_cfg$p * stats::dnorm(t, mu_r, r12_cfg$s)), 0)
    ord_r <- bt_ordinate(
      x_r, at_r, lk_r,
      chain = rep(1:2, each = n_r / 2L), ids = seq_len(n_r),
      stratum = if (r12_cfg$grouped) st_r else NULL, method = "qCMDE"
    )
    rel_r <- max(abs(unname(ord_r$values) / ex_r - 1))
    expect_true(rel_r < 1e-4 || !is.finite(ord_r$normalization_relative_error) ||
                  ord_r$normalization_relative_error >= 0.025)
  }

  # Astra R13 weighted seed-22 case: unvisited minority peak encountered during
  # intermediate 8-panel quadrature must be resolved or flagged, never erased.
  set.seed(22L)
  n_w22 <- 200L
  st_w22 <- stats::runif(n_w22) < 0.05
  mu_w22 <- ifelse(st_w22, -0.75, 0.75)
  p_w22 <- ifelse(st_w22, 0.40, 0.25)
  ix_w22 <- stats::runif(n_w22) < p_w22
  x_w22 <- stats::rnorm(n_w22, mu_w22 * ix_w22, ifelse(ix_w22, 0.001, 0.3))
  lk_w22 <- function(rows, val) {
    a <- log1p(-p_w22[rows]) + stats::dnorm(val, 0, 0.3, log = TRUE)
    b <- log(p_w22[rows]) + stats::dnorm(val, mu_w22[rows], 0.001, log = TRUE)
    pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  at_w22 <- c(0, 0.15)
  ex_w22 <- vapply(at_w22, function(t) mean((1 - p_w22) * stats::dnorm(t, 0, 0.3) + p_w22 * stats::dnorm(t, mu_w22, 0.001)), 0)
  ord_w22 <- bt_ordinate(
    x_w22, at_w22, lk_w22,
    chain = rep(1:2, each = n_w22 / 2L), ids = seq_len(n_w22), method = "qCMDE"
  )
  rel_w22 <- max(abs(unname(ord_w22$values) / ex_w22 - 1))
  expect_true(rel_w22 < 1e-4 || !is.finite(ord_w22$normalization_relative_error) ||
                ord_w22$normalization_relative_error >= 0.025)

  # Astra R12/R13/R14 mixed-singularity Beta mixtures at upper = 1 (2-Beta seeds
  # 75 & 13, 3-Beta seed 10, and 4-Beta seed 10) with reflected zero-boundary
  # controls: validated Prony ULP probe must reject at 1 and resolve at 0.
  for (tb_cfg in list(
    list(seed = 75L, w = c(0.025, 0.975), b = c(0.025, 0.16)),
    list(seed = 13L, w = c(0.025, 0.975), b = c(0.020, 0.20)),
    list(seed = 10L, w = c(0.015, 0.300, 0.685), b = c(0.01, 0.15, 0.30)),
    list(seed = 10L, w = c(0.012, 0.150, 0.300, 0.538), b = c(0.008, 0.12, 0.25, 0.50))
  )) {
    set.seed(tb_cfg$seed)
    n_tb <- 200L
    cs_w <- cumsum(tb_cfg$w)[-length(tb_cfg$w)]
    ix_tb <- findInterval(stats::runif(n_tb), cs_w) + 1L
    x_tb <- stats::rbeta(n_tb, 1, tb_cfg$b[ix_tb])
    expect_true(all(x_tb > 0 & x_tb < 1))
    at_tb <- c(0.25, 0.5, 0.75)
    mix_dens <- function(z, flip = FALSE) {
      out <- numeric(length(z))
      for (k in seq_along(tb_cfg$w)) {
        out <- out + tb_cfg$w[k] * if (flip) stats::dbeta(z, tb_cfg$b[k], 1) else stats::dbeta(z, 1, tb_cfg$b[k])
      }
      out
    }
    ord_tb1 <- bt_ordinate(
      x_tb, at_tb, function(r, z) log(mix_dens(z, FALSE)),
      lower = 0, upper = 1, chain = rep(1:2, each = n_tb / 2L), ids = seq_len(n_tb), method = "qCMDE"
    )
    expect_gte(ord_tb1$normalization_relative_error, 0.05)
    ord_tb0 <- bt_ordinate(
      1 - x_tb, 1 - at_tb, function(r, z) log(mix_dens(z, TRUE)),
      lower = 0, upper = 1, chain = rep(1:2, each = n_tb / 2L), ids = seq_len(n_tb), method = "qCMDE"
    )
    ex_tb <- mix_dens(at_tb, FALSE)
    expect_equal(unname(ord_tb0$values), ex_tb, tolerance = 1e-3)
    expect_lt(ord_tb0$normalization_relative_error, 0.02)
  }

  # Astra R13/R14/R15 benign multi-Beta controls (2-Beta seeds 2 & 4, equal-weight
  # 4-Beta seed 1, smooth-factor a = 150 3-Beta seed 32, and smooth-factor a = 2000
  # equal-weight 4-Beta seed 22 with reflected control): validated 1..4-term Prony
  # with closer-ladder fallback recovers exact negligible half-ULP tail without false rejection.
  for (bn_cfg in list(
    list(seed = 2L,  w = c(0.010, 0.990), a = c(1, 1), b = c(0.06, 0.30),
         at = c(0.25, 0.5, 0.75), check_reflected = FALSE),
    list(seed = 4L,  w = c(0.005, 0.995), a = c(1, 1), b = c(0.05, 0.27),
         at = c(0.25, 0.5, 0.75), check_reflected = FALSE),
    list(seed = 1L,  w = rep(0.25, 4L),   a = rep(1, 4L), b = c(0.18, 0.24, 0.30, 0.50),
         at = c(0.25, 0.5, 0.75), check_reflected = FALSE),
    list(seed = 32L, w = c(0.30, 0.30, 0.40), a = rep(150, 3L), b = c(0.15, 0.30, 0.50),
         at = c(0.95, 0.98, 0.99), check_reflected = FALSE),
    list(seed = 22L, w = rep(0.25, 4L),   a = rep(2000, 4L), b = c(0.20, 0.25, 0.30, 0.50),
         at = c(0.999, 0.9995, 0.9999), check_reflected = TRUE)
  )) {
    set.seed(bn_cfg$seed)
    n_bn <- 200L
    cs_bn <- cumsum(bn_cfg$w)[-length(bn_cfg$w)]
    ix_bn <- findInterval(stats::runif(n_bn), cs_bn) + 1L
    x_bn <- stats::rbeta(n_bn, bn_cfg$a[ix_bn], bn_cfg$b[ix_bn])
    expect_true(all(x_bn > 0 & x_bn < 1))
    at_bn <- bn_cfg$at
    bn_dens <- function(z, flip = FALSE) {
      out <- numeric(length(z))
      for (k in seq_along(bn_cfg$w)) {
        out <- out + bn_cfg$w[k] * if (flip) {
          stats::dbeta(z, bn_cfg$b[k], bn_cfg$a[k])
        } else {
          stats::dbeta(z, bn_cfg$a[k], bn_cfg$b[k])
        }
      }
      out
    }
    ord_bn <- bt_ordinate(
      x_bn, at_bn, function(r, z) log(bn_dens(z, FALSE)),
      lower = 0, upper = 1, chain = rep(1:2, each = n_bn / 2L), ids = seq_len(n_bn), method = "qCMDE"
    )
    ex_bn <- bn_dens(at_bn, FALSE)
    expect_equal(unname(ord_bn$values), ex_bn, tolerance = 5e-3)
    expect_lt(ord_bn$normalization_relative_error, 0.02)
    if (isTRUE(bn_cfg$check_reflected)) {
      ord_bn0 <- bt_ordinate(
        1 - x_bn, 1 - at_bn, function(r, z) log(bn_dens(z, TRUE)),
        lower = 0, upper = 1, chain = rep(1:2, each = n_bn / 2L), ids = seq_len(n_bn), method = "qCMDE"
      )
      expect_equal(unname(ord_bn0$values), ex_bn, tolerance = 5e-3)
      expect_lt(ord_bn0$normalization_relative_error, 0.02)
    }
  }

  # Astra R15 larger-sample (n > 500) observed minority-peak regressions: recursive
  # screening must preserve selected estimator draws and corroborated strong-drop
  # candidates across splits under both default (samples = 500) and all-row budgets.
  for (lg_cfg in list(
    list(seed = 855L,   n = 600L, s = 0.0005),
    list(seed = 8869L,  n = 600L, s = 0.001),
    list(seed = 81223L, n = 800L, s = 0.001)
  )) {
    set.seed(lg_cfg$seed)
    n_lg <- lg_cfg$n
    st_lg <- stats::runif(n_lg) < 0.25
    mu_lg <- ifelse(st_lg, -0.75, 0.75)
    nr_lg <- stats::runif(n_lg) < 0.05
    x_lg <- stats::rnorm(n_lg, mu_lg * nr_lg, ifelse(nr_lg, lg_cfg$s, 0.3))
    lk_lg <- function(rows, val) {
      a <- log(0.95) + stats::dnorm(val, 0, 0.3, log = TRUE)
      b <- log(0.05) + stats::dnorm(val, mu_lg[rows], lg_cfg$s, log = TRUE)
      pmax(a, b) + log1p(exp(-abs(a - b)))
    }
    at_lg <- c(0, 0.15)
    for (samp_lg in list(500L, Inf)) {
      sel_lg <- if (is.infinite(samp_lg)) seq_len(n_lg) else BayesTools:::.ordinate_subset(seq_len(n_lg), samp_lg)
      ex_lg <- vapply(at_lg, function(t) {
        mean(0.95 * stats::dnorm(t, 0, 0.3) + 0.05 * stats::dnorm(t, mu_lg[sel_lg], lg_cfg$s))
      }, 0)
      ord_lg <- bt_ordinate(
        x_lg, at_lg, lk_lg,
        chain = rep(1:2, each = n_lg / 2L), ids = seq_len(n_lg),
        method = "qCMDE", control = list(samples = samp_lg)
      )
      rel_lg <- max(abs(unname(ord_lg$values) / ex_lg - 1))
      expect_true(rel_lg < 1e-4 || !is.finite(ord_lg$normalization_relative_error) ||
                    ord_lg$normalization_relative_error >= 0.025)
      expect_lt(rel_lg, 1e-4)
      expect_lt(ord_lg$normalization_relative_error, 0.02)
    }
  }

  # Astra R16 own-row screening regressions:
  # (a) correlated two-chain draws with n = 3000 (samples = Inf, seed 949),
  # (b) forced-single-visit stress with n = 3000 (samples = Inf, seed 5204),
  # (c) default-budget unselected minority visit (n = 800, seed 18195), and
  # (d) shared-kernel unselected narrow visit (n = 600, seed 39582).
  set.seed(949L)
  n_949 <- 3000L
  rf_949 <- stats::runif(n_949) < 0.05
  rf_949[c(1L, n_949 / 2L + 1L)] <- TRUE
  bl_949 <- cumsum(rf_949)
  st_949 <- (stats::runif(sum(rf_949)) < 0.25)[bl_949]
  nr_949 <- (stats::runif(sum(rf_949)) < 0.05)[bl_949]
  mu_949 <- ifelse(st_949, -0.75, 0.75)
  x_949 <- stats::rnorm(n_949, mu_949 * nr_949, ifelse(nr_949, 0.0005, 0.3))
  lk_949 <- function(rows, val) {
    a <- log(0.95) + stats::dnorm(val, 0, 0.3, log = TRUE)
    b <- log(0.05) + stats::dnorm(val, mu_949[rows], 0.0005, log = TRUE)
    pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  at_r16 <- c(0, 0.15)
  ex_949 <- vapply(at_r16, function(t) mean(0.95 * stats::dnorm(t, 0, 0.3) + 0.05 * stats::dnorm(t, mu_949, 0.0005)), 0)
  ord_949 <- bt_ordinate(x_949, at_r16, lk_949, chain = rep(1:2, each = n_949 / 2L),
                         ids = seq_len(n_949), method = "qCMDE", control = list(samples = Inf))
  expect_lt(max(abs(unname(ord_949$values) / ex_949 - 1)), 1e-4)
  expect_lt(ord_949$normalization_relative_error, 0.02)

  set.seed(5204L)
  n_5204 <- 3000L
  st_5204 <- stats::runif(n_5204) < 0.25
  mu_5204 <- ifelse(st_5204, -0.75, 0.75)
  nr_5204 <- stats::runif(n_5204) < 0.05
  min_5204 <- which(st_5204)
  nr_5204[min_5204] <- FALSE
  nr_5204[min_5204[1L]] <- TRUE
  x_5204 <- stats::rnorm(n_5204, mu_5204 * nr_5204, ifelse(nr_5204, 0.0005, 0.3))
  lk_5204 <- function(rows, val) {
    a <- log(0.95) + stats::dnorm(val, 0, 0.3, log = TRUE)
    b <- log(0.05) + stats::dnorm(val, mu_5204[rows], 0.0005, log = TRUE)
    pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  ex_5204 <- vapply(at_r16, function(t) mean(0.95 * stats::dnorm(t, 0, 0.3) + 0.05 * stats::dnorm(t, mu_5204, 0.0005)), 0)
  ord_5204 <- bt_ordinate(x_5204, at_r16, lk_5204, chain = rep(1:2, each = n_5204 / 2L),
                          ids = seq_len(n_5204), method = "qCMDE", control = list(samples = Inf))
  expect_lt(max(abs(unname(ord_5204$values) / ex_5204 - 1)), 1e-4)
  expect_lt(ord_5204$normalization_relative_error, 0.02)

  set.seed(18195L)
  n_18195 <- 800L
  st_18195 <- stats::runif(n_18195) < 0.25
  mu_18195 <- ifelse(st_18195, -0.75, 0.75)
  nr_18195 <- stats::runif(n_18195) < 0.05
  x_18195 <- stats::rnorm(n_18195, mu_18195 * nr_18195, ifelse(nr_18195, 0.0005, 0.3))
  lk_18195 <- function(rows, val) {
    a <- log(0.95) + stats::dnorm(val, 0, 0.3, log = TRUE)
    b <- log(0.05) + stats::dnorm(val, mu_18195[rows], 0.0005, log = TRUE)
    pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  ord_18195 <- bt_ordinate(x_18195, at_r16, lk_18195, chain = rep(1:2, each = n_18195 / 2L),
                           ids = seq_len(n_18195), method = "qCMDE")
  ex_18195 <- vapply(at_r16, function(t) {
    mean(0.95 * stats::dnorm(t, 0, 0.3) + 0.05 * stats::dnorm(t, mu_18195[ord_18195$ids], 0.0005))
  }, 0)
  expect_lt(max(abs(unname(ord_18195$values) / ex_18195 - 1)), 1e-4)
  expect_lt(ord_18195$normalization_relative_error, 0.02)

  set.seed(39582L)
  n_39582 <- 600L
  nr_39582 <- stats::runif(n_39582) < 0.0125
  x_39582 <- stats::rnorm(n_39582, 0.75 * nr_39582, ifelse(nr_39582, 0.0003, 0.3))
  lk_39582 <- function(rows, val) {
    a <- log(0.9875) + stats::dnorm(val, 0, 0.3, log = TRUE)
    b <- log(0.0125) + stats::dnorm(val, 0.75, 0.0003, log = TRUE)
    pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  ex_39582 <- 0.9875 * stats::dnorm(at_r16, 0, 0.3) + 0.0125 * stats::dnorm(at_r16, 0.75, 0.0003)
  ord_39582 <- bt_ordinate(x_39582, at_r16, lk_39582, chain = rep(1:2, each = n_39582 / 2L),
                           ids = seq_len(n_39582), method = "qCMDE")
  expect_lt(max(abs(unname(ord_39582$values) / ex_39582 - 1)), 1e-4)
  expect_lt(ord_39582$normalization_relative_error, 0.02)

  # Astra R17 heterogeneous broad-spread regressions: monotone steep-tail adjacent
  # probes must never outrank or spatially exclude genuine two-sided local peaks.
  for (het_cfg in list(
    list(seed = 2370L,  n = 500L, wide = 0.50, shift = 0),
    list(seed = 2370L,  n = 500L, wide = 0.50, shift = -0.065),
    list(seed = 18195L, n = 800L, wide = 0.25, shift = 0),
    list(seed = 18195L, n = 800L, wide = 0.25, shift = -0.065)
  )) {
    set.seed(het_cfg$seed)
    n_h <- het_cfg$n
    u_h <- stats::runif(n_h)
    min_h <- u_h < 0.25
    nr_h <- stats::runif(n_h) < 0.05
    mu_h <- ifelse(min_h, -0.55, 0.75) + het_cfg$shift
    w_h <- ifelse(u_h < het_cfg$wide, 0.3, 0.03)
    x_h <- stats::rnorm(n_h, ifelse(nr_h, mu_h, het_cfg$shift), ifelse(nr_h, 0.0005, w_h))
    lk_h <- function(rows, val) {
      a <- log(0.95) + stats::dnorm(val, het_cfg$shift, w_h[rows], log = TRUE)
      b <- log(0.05) + stats::dnorm(val, mu_h[rows], 0.0005, log = TRUE)
      pmax(a, b) + log1p(exp(-abs(a - b)))
    }
    at_h <- c(0.065, 0.07) + het_cfg$shift
    ord_h <- bt_ordinate(x_h, at_h, lk_h, chain = rep(1:2, each = n_h / 2L),
                         ids = seq_len(n_h), method = "qCMDE")
    ex_h <- vapply(at_h, function(t) {
      mean(0.95 * stats::dnorm(t, het_cfg$shift, w_h[ord_h$ids]) +
             0.05 * stats::dnorm(t, mu_h[ord_h$ids], 0.0005))
    }, 0)
    expect_lt(max(abs(unname(ord_h$values) / ex_h - 1)), 1e-4)
    expect_lt(ord_h$normalization_relative_error, 0.02)
  }
})

test_that("covariance-adapted PCA block sampler mixes accurately on correlated targets", {
  skip_on_cran()
  # Strongly correlated bivariate regression using explicit FactorSlice (PCA axes)
  set.seed(42L)
  x <- seq(-1, 1, length.out = 20L)
  d <- data.frame(x1 = x, x2 = 0.92 * x + 0.15 * sin(seq_along(x)))
  design <- bt_design(~ x1 + x2, d)
  X_d <- design$matrix
  y <- as.numeric(X_d %*% c(0.2, 0.5, -0.3) + stats::rnorm(20L, 0, 0.3))
  model <- bt_regression(
    design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1 / 0.09) }", list(y = y),
    priors = list(intercept = prior("normal", list(0, 1)),
                  x1 = prior("normal", list(0, 1)),
                  x2 = prior("normal", list(0, 1)))
  )
  # Exact conjugate normal posterior
  P <- diag(ncol(X_d)) + (1 / 0.09) * crossprod(X_d)
  S <- solve(P)
  m_exact <- unname(drop(S %*% ((1 / 0.09) * crossprod(X_d, y))))
  sd_exact <- unname(sqrt(diag(S)))

  ids <- design$ids
  nodes <- vapply(model$sites, `[[`, "", "node")
  sites <- setNames(lapply(model$sites, function(s) {
    list(node = s$node, id = s$id, role = "coefficient", scale = 1, dimension = 1L, distribution = "normal")
  }), nodes)
  mp <- bt_sampler_program(model, list(list(method = "FactorSlice", nodes = nodes, coarse = FALSE)), sites)
  fit <- bt_fit(mp, chains = 2L, adapt = 400L, burnin = 200L, sample = 2000L, seed = 42L)
  expect_true("BayesTools::FactorSlice" %in% names(fit$execution$samplers))
  draws <- as.matrix(fit$population)[, ids, drop = FALSE]
  expect_equal(unname(colMeans(draws)), m_exact, tolerance = 0.04)
  expect_equal(unname(apply(draws, 2L, stats::sd)), sd_exact, tolerance = 0.04)
})
