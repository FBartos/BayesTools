test_that("conditional Gaussian ordinates keep support, identity and RNG", {
  x <- stats::qnorm((1:1200 - .5) / 1200)
  at <- c(-2, -.5, 0, 1, 2)
  set.seed(87L)
  before <- .Random.seed
  rows <- cbind(rep(0, length(x)), 1)
  a <- bt_ordinate(x, at, gaussian = rows, control = list(samples = 60L))
  b <- bt_ordinate(x, at, gaussian = rows, control = list(samples = 120L))
  expect_identical(before, .Random.seed)
  expect_true(all(a$ids %in% b$ids))
  expect_equal(length(unique(a$ids)), 60L)
  expect_equal(a$values, stats::dnorm(at), tolerance = 1e-10)
  expect_true(a$exact)
  half <- bt_ordinate(abs(x), at, gaussian = rows, lower = 0)
  expect_equal(half$values, ifelse(at < 0, 0, 2 * stats::dnorm(at)), tolerance = 1e-10)
  expect_error(bt_ordinate(x, at, gaussian = rows, lower = 0), class = "bt_ordinate_error")
  expect_error(bt_ordinate(x, at, gaussian = rows, ids = rep(1, length(x))), class = "bt_ordinate_error")
})

test_that("the importance-weighted identity uses a fitted proposal and no mass correction", {
  x <- stats::qnorm((1:1000 - .5) / 1000)
  rows <- cbind(rep(0, length(x)), 1)
  result <- bt_ordinate(x, 0, gaussian = rows, method = "IWMDE", control = list(samples = Inf))
  proposal <- stats::dnorm(x, mean(x), stats::sd(x))
  reference <- mean(proposal * stats::dnorm(0) / stats::dnorm(x))
  expect_equal(result$values, reference, tolerance = 1e-10)
  # The error is about 2e-7, so a relative tolerance would compare rounding of the mean.
  expect_lt(abs(result$normalization_relative_error - abs(reference / stats::dnorm(0) - 1)), 1e-12)
  expect_equal(result$sampling_relative_mcse, 0)
  compact <- bt_ordinate(abs(x), 0, gaussian = rows, lower = 0, method = "IWMDE")
  expect_lt(compact$finite_terms, length(x))
  expect_lt(compact$normalization_relative_error, 1e-3)
  expect_length(compact$ids, length(x))
})

test_that("numerical rows agree with full-support analytic calculations", {
  x <- stats::qnorm((1:300 - .5) / 300)
  at <- c(-1, 0, .3)
  result <- bt_ordinate(x, at, function(i, t) -t^2 / 2 + i)
  expect_equal(result$values, stats::dnorm(at), tolerance = 1e-5)
  expect_lt(result$normalization_relative_error, 1e-5)
  expect_false(result$exact)
  tau <- stats::qexp((1:300 - .5) / 300)
  result <- bt_ordinate(tau, 0, function(i, t) -t, lower = 0)
  expect_equal(result$values, 1, tolerance = 1e-5)
  expect_error(bt_ordinate(x, at, function(i, t) list()), class = "bt_ordinate_error")
  expect_error(bt_density_control("IWMDE", list(samples = -1)), class = "bt_ordinate_error")
  expect_error(bt_density_control("qCMDE", list(samples = 70, samples = 50)), class = "bt_ordinate_error")
})

test_that("a mixed prior separates atoms, continuous ordinates and directions", {
  positive <- prior("normal", list(0, .5), list(0, Inf))
  m <- bt_model("model { y ~ dnorm(x,1) }", list(y = 0), list(x = positive),
                nulls = list(x = prior("point", list(0))))
  p <- bt_linear_probability(m, c(x = -2), 0, conditional = FALSE)
  expect_equal(p$atom, .5)
  expect_equal(p$density, stats::dnorm(0))
  expect_equal(p$below, .5)
  expect_equal(p$above, 0)
  p <- bt_linear_probability(m, c(x = -2), -.1)
  expect_equal(p$density, 2 * stats::dnorm(.1))
  expect_equal(p$below, 2 * stats::pnorm(-.1))
  expect_equal(p$above + p$below + p$atom, 1)
  expect_error(bt_linear_probability(m, c(x = 0), 0), class = "BayesTools_linear_target_unavailable")
})

test_that("the continuous ordinate retains its full conditioned mass", {
  active <- rep(c(TRUE, FALSE, TRUE, FALSE), c(50, 25, 50, 25))
  x <- stats::qnorm((1:100 - .5) / 100)
  design <- list(chain = rep(1, 150), active = active)
  d <- bt_ordinate(x, 0, gaussian = cbind(rep(0, 100), 1), population = design)
  expect_equal(d$active_mass, 2 / 3)
  expect_equal(d$values, stats::dnorm(0) * 2 / 3)
  expect_identical(d$uncertainty_scope, "complete_conditioned_chain")
  expect_true(d$relative_mcse > 0)
  s <- bt_ordinate(x, 0, gaussian = cbind(rep(0, 100), 1), population = design,
                   control = list(samples = 60L))
  expect_identical(s$uncertainty_scope, "selected_active_rows_with_mass_bound")
  expect_equal(s$relative_mcse, s$active_mass_relative_mcse + s$active_branch_relative_mcse)
})

test_that("a scalar chart preserves ordered totals, fixed shares and joint gates", {
  d <- bt_design(~ g * x, data.frame(g = ordered(rep(letters[1:3], 4)), x = 1:12),
                 contrast = "cumulative")
  law <- prior_ordered(prior("normal", list(0, .25)), allocation = list(alpha = c(2, 1)), id = "shared")
  fixed <- prior_ordered(prior("normal", list(0, .4)), allocation = c(.25, .75))
  spec <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }",
    list(y = rep(c(0, .1, .2), 4)), priors = list(intercept = prior("normal", list(0, 1)),
      g = law, x = prior_regularized("ridge", .5), "g:x" = fixed),
    nulls = list(g = prior("point", list(0))))
  w <- setNames(c(1, 1, 1, 1, 0), d$ids[-1L])
  coordinates <- bt_linear_coordinates(spec, w)
  expect_length(coordinates$ordered, 2L)
  expect_equal(length(coordinates$weights), 3L)
  open <- stats::dnorm(0, sd = sqrt(.25^2 + .5^2 + (.4 * .25)^2))
  closed <- stats::dnorm(0, sd = sqrt(.5^2 + (.4 * .25)^2))
  expect_equal(bt_linear_probability(spec, w, 0, TRUE, "g")$density, open)
  expect_equal(bt_linear_probability(spec, w, 0, FALSE)$density, mean(c(open, closed)))
  expect_equal(bt_linear_probability(spec, w[1L], 0)$density, 2 * stats::dnorm(0, sd = .25))
  expect_error(bt_linear_coordinates(spec, w[1L]), "random allocation",
               class = "BayesTools_linear_target_unavailable")
})

test_that("a terminal excursion contributes to the batch Monte Carlo error", {
  x <- stats::qnorm((1:103 - .5) / 103)
  law <- cbind(c(rep(0, 102), 3), 1)
  p <- bt_ordinate(x, 0, gaussian = law)
  expect_gt(p$relative_mcse, 0)
})

test_that("a structurally fixed offset contributes no unconditional inclusion gate", {
  m <- bt_model("model { y ~ dnorm(x + offset,1) }", list(y = 0),
                list(x = prior("normal", list(0, 1)), offset = prior("point", list(.2))),
                nulls = list(x = prior("point", list(0))))
  p <- bt_linear_probability(m, c(x = 1, offset = 1), .2, conditional = TRUE)
  expect_equal(p$atom, 0)
  expect_equal(p$density, stats::dnorm(0))
  avg <- bt_linear_probability(m, c(x = 1, offset = 1), .2, conditional = FALSE)
  expect_equal(avg$atom, .5)
  fit <- bt_fit(m, chains = 1L, sample = 300L, burnin = 100L, adapt = 500L, seed = 35L)
  z <- bt_project(fit, rbind(c(x = 1, offset = 1), c(x = 1, offset = 0)), conditional = TRUE)
  expect_equal(z$values[, 1L], z$values[, 2L] + .2)
  expect_identical(z$event, fit$events[, "x"])
})

test_that("a signed affine law keeps transformed atoms and stable tails", {
  x <- bt_law_probability(prior("point", list(.25)), c(0, .5, 1), -2, 1)
  expect_equal(x$atom, c(0, 1, 0))
  p <- bt_law_probability(prior("normal", list(1, .5)), c(-9, 0, 9), -2, 2)
  expect_equal(p$above, stats::pnorm(c(-9, 0, 9), lower.tail = FALSE))
  expect_gt(p$above[3L], 0)
})

test_that("non-Gaussian contrasts use the joint law of their coefficients", {
  model <- bt_model("model { y ~ dnorm(x + z,1) }", list(y = 0),
                    list(x = prior("cauchy", list(0, 1)), z = prior("cauchy", list(.25, .5))))
  p <- bt_linear_probability(model, c(x = 1, z = -2), .3)
  expect_equal(p$density, stats::dcauchy(.3, -.5, 2), tolerance = 1e-5)
  expect_equal(p$below, stats::pcauchy(.3, -.5, 2), tolerance = 1e-5)
  design <- bt_design(~ x + z, data.frame(x = 1:6, z = rep(c(-1, 1), 3)))
  grouped <- prior_regularized("ridge", prior("invchi", list(.5, 4)), terms = c("x", "z"))
  m <- bt_regression(design, "for(i in 1:N) { y[i] ~ dnorm(eta[i],1) }",
                     list(y = 1:6), list(intercept = prior("point", list(0)), pair = grouped))
  result <- bt_linear_probability(m, c(mu_x = 3, mu_z = -4), .3)
  expect_equal(result$density, stats::dt(.3 / 2.5, 4) / 2.5, tolerance = 1e-5)
  expect_equal(result$above, stats::pt(.3 / 2.5, 4, lower.tail = FALSE), tolerance = 1e-5)
})

test_that("a null shrinkage group has its own law and scale owner", {
  d <- bt_design(~ x, data.frame(x = 1:6))
  ridge <- function(s) prior_regularized("ridge", prior("invchi", list(s, 4)))
  model <- bt_regression(d, "for(i in 1:N) { y[i] ~ dnorm(eta[i],1) }", list(y = 1:6),
                         list(intercept = prior("point", list(0)), x = ridge(.6)), list(x = ridge(.1)))
  p <- bt_linear_probability(model, c(mu_x = 1), .2, conditional = FALSE)
  reference <- mean(stats::dt(.2 / c(.6, .1), 4) / c(.6, .1))
  expect_equal(p$density, reference, tolerance = 1e-5)
  chart <- bt_linear_coordinates(model, c(mu_x = 1))
  expect_false(identical(chart$scale_ids, chart$null_scale_ids))
  conditional <- bt_linear_probability(model, c(mu_x = 1), .2)
  expect_equal(conditional$density, stats::dt(.2 / .6, 4) / .6, tolerance = 1e-5)
})

test_that("a row-dependent inverse affects the ordinate and leaves normalization unchanged", {
  x <- stats::qnorm((seq_len(300) - .5) / 300)
  rows <- cbind(rep(0, length(x)), 1)
  scale <- rep(c(1, 2), 150L)
  inverse <- function(i, value) {
    list(value = log(value / scale[i]), log_jacobian = -log(value))
  }
  y <- c(.25, 1, 5)
  result <- bt_ordinate(x, y, gaussian = rows, inverse = inverse)
  expect_equal(result$values, (stats::dlnorm(y) + stats::dlnorm(y, log(2))) / 2)
  expect_equal(result$normalization_relative_error, 0)
  expect_error(bt_ordinate(x, y, gaussian = rows, inverse = function(i, y) list()),
               class = "bt_ordinate_error")
})

test_that("the logistic chart normalizes an unbounded log-link slope", {
  x <- stats::qnorm((1:120 - .5) / 120, 0, .25)
  d <- bt_ordinate(x, 0, log_kernel = function(i, value) stats::dnorm(value, 0, .25, log = TRUE),
                   normalization_chart = "logistic")
  expect_equal(d$values, stats::dnorm(0, 0, .25), tolerance = 1e-5)
  expect_error(bt_ordinate(x, 0, normalization_chart = "other"), class = "bt_ordinate_error")
})

test_that("random-share ordered level priors have exact densities, tails, and partitions", {
  df3 <- data.frame(y = rep(c(0, 0.1, 0.2), 4L),
                    g = ordered(rep(c("lo", "mid", "hi"), 4L), levels = c("lo", "mid", "hi")))
  d3 <- bt_design(~ g, df3, contrast = c(g = "cumulative"))
  mk <- function(d, priors) {
    bt_regression(d, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 25) }",
                  list(y = df3$y[seq_len(nrow(d$matrix))]), priors = priors)
  }
  w_mid <- setNames(c(1, 0), d3$ids[d3$terms == "g"])

  m_flat <- mk(d3, list(intercept = prior("normal", list(0, 1)),
                        g = prior_ordered(prior("normal", list(0, 0.5)))))
  ref_d <- stats::integrate(function(u) stats::dnorm(0.1 / u, 0, 0.5) / u, 0, 1, rel.tol = 1e-12)$value
  ref_p <- stats::integrate(function(u) stats::pnorm(0.1 / u, 0, 0.5), 0, 1, rel.tol = 1e-12)$value
  r_mid <- bt_linear_probability(m_flat, w_mid, 0.1)
  expect_equal(r_mid$density, ref_d, tolerance = 1e-10)
  expect_equal(r_mid$below, ref_p, tolerance = 1e-10)
  expect_equal(r_mid$below + r_mid$above, 1, tolerance = 1e-12)
  r_mid0 <- bt_linear_probability(m_flat, w_mid, 0)
  expect_true(is.infinite(r_mid0$density))
  expect_equal(r_mid0$below, 0.5, tolerance = 1e-12)
  part <- bt_linear_partition(m_flat, w_mid, c(-0.2, 0, 0.1))
  expect_equal(sum(part), 1, tolerance = 1e-12)
  expect_equal(sum(part[1:5]), ref_p, tolerance = 1e-10)

  m_a2 <- mk(d3, list(intercept = prior("normal", list(0, 1)),
                      g = prior_ordered(prior("normal", list(0, 0.5)),
                                        allocation = list(alpha = c(2, 1)))))
  expect_equal(bt_linear_probability(m_a2, w_mid, 0)$density,
               2 * stats::dnorm(0, 0, 0.5), tolerance = 1e-12)

  m_unif <- mk(d3, list(intercept = prior("normal", list(0, 1)),
                        g = prior_ordered(prior("uniform", list(1, 2)))))
  vd <- bt_linear_density(m_unif, w_mid, c(0, 0.5, 1.5))
  expect_equal(vd$density, c(log(2), log(2), log(4 / 3)), tolerance = 1e-11)

  m_gam <- mk(d3, list(intercept = prior("normal", list(0, 1)),
                       g = prior_ordered(prior("gamma", list(2, 1)))))
  expect_equal(bt_linear_probability(m_gam, w_mid, 0)$density, 1, tolerance = 1e-10)

  m_sp <- mk(d3, list(intercept = prior("normal", list(0, 1)),
                      g = prior_ordered(prior("normal", list(0, 0.5)),
                                        allocation = list(alpha = c(0.2, 0.2)))))
  ref_sp <- stats::integrate(function(t) 5 * (1 - t^5)^(-0.8) / beta(0.2, 0.2) *
                               stats::dnorm(0.1 / (1 - t^5), 0, 0.5) / (1 - t^5),
                             0, 0.5^0.2, rel.tol = 1e-13)$value +
            stats::integrate(function(t) 5 * (1 - t^5)^(-0.8) / beta(0.2, 0.2) *
                               stats::dnorm(0.1 / (t^5), 0, 0.5) / (t^5),
                             0, 0.5^0.2, rel.tol = 1e-13)$value
  expect_equal(bt_linear_probability(m_sp, w_mid, 0.1)$density, ref_sp, tolerance = 1e-11)

  df4 <- data.frame(y = rep(0, 8L),
                    g = ordered(rep(c("a", "b", "c", "d"), 2L), levels = c("a", "b", "c", "d")))
  d4 <- bt_design(~ g, df4, contrast = c(g = "cumulative"))
  m4 <- bt_regression(d4, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 25) }", list(y = df4$y),
                      priors = list(intercept = prior("normal", list(0, 1)),
                                    g = prior_ordered(prior("normal", list(0, 0.5)))))
  w_mm4 <- setNames(c(1, 0.75, 0.5, 0.25), d4$ids)
  p4 <- bt_linear_probability(m4, w_mm4, 0.3)
  expect_true(is.finite(p4$density) && p4$density > 0)
  expect_equal(p4$below + p4$above, 1, tolerance = 1e-12)
})

test_that("bt_affine accepts colon-separated per-axis bracket selectors", {
  res <- function(x) list(weights = setNames(1, x), offset = 0)
  p1 <- bt_affine("f[b]:x", res)
  expect_identical(p1$weights, setNames(1, "f[b]:x"))
  p2 <- bt_affine("f[b]:g[v] - f[a]:g[v]", res)
  expect_identical(p2$weights, c("f[b]:g[v]" = 1, "f[a]:g[v]" = -1))
  p3 <- bt_affine("f[dif: b]:x", res)
  expect_identical(p3$weights, setNames(1, "f[dif: b]:x"))
})

test_that("ordered prior projections handle near-singular inverse moments, infinite totals, bounded supports, split ordering, and shared zero boundaries", {
  mk <- function(T, alpha = c(1, 1)) {
    df <- data.frame(g = ordered(rep(seq_len(length(alpha) + 1L), 2L)))
    d <- bt_design(~ g, df, contrast = c(g = "cumulative"))
    m <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }",
                       list(y = rep(0, nrow(df))),
                       priors = list(intercept = prior("normal", list(0, 1)),
                                     g = prior_ordered(T, list(alpha = alpha))))
    list(m = m, ids = d$ids[d$terms == "g"])
  }
  ev <- function(T, w = c(1, 0), alpha = rep(1, length(w)), x = 0) {
    a <- mk(T, alpha)
    bt_linear_density(a$m, setNames(w, a$ids), x)
  }

  # Near-singular Gamma(r, 1) inverse absolute moment as r -> 1+
  for (shape in c(1.01, 1.05, 1.1, 1.5, 2)) {
    expect_equal(ev(prior("gamma", list(shape, 1)))$density, 1 / (shape - 1), tolerance = 1e-10)
  }

  # Infinite total density preserved for affine-Beta and 3-increment simplex
  for (w_t in list(c(1, 2), c(0.5, 1, 1.5), c(0, 0.5, 1))) {
    p_inf <- ev(prior("gamma", list(0.5, 1)), w_t)
    expect_identical(p_inf$density, Inf)
    expect_equal(p_inf$above, 1, tolerance = 1e-12)
  }
  # Simplex-induced singularity on m = 3 when aggregate positive-weight alpha sum <= 1
  expect_identical(ev(prior("normal", list(0, 1)), c(0, 0.5, 1), c(2, 0.5, 0.5))$density, Inf)

  # Moving support boundaries for bounded Uniform total (Irwin-Hall and non-flat 3-Dirichlet)
  for (hi in c(1.05, 1.25)) {
    xv <- c(0.35, 0.4, 0.45, 0.5)
    res_ih <- ev(prior("uniform", list(1, hi)), c(0.75, 0.5, 0.25), x = xv)
    ref_ih <- vapply(xv, function(y0) {
      stats::integrate(function(t) 16 * pmax(y0 / t - 0.25, 0) / t / (hi - 1),
                       1, hi, rel.tol = 1e-10)$value
    }, numeric(1))
    expect_equal(res_ih$density, ref_ih, tolerance = 1e-9)
  }
  res_d3 <- ev(prior("uniform", list(1, 1.1)), c(0.75, 0.5, 0.25), alpha = c(2, 1, 1.5), x = c(0.4, 0.5))
  ref_d3 <- vapply(c(0.4, 0.5), function(y0) {
    sL <- y0 / 1.1; sU <- y0
    stats::integrate(function(u1) {
      vapply(u1, function(a1) {
        shi <- 0.75 - 0.5 * a1; sp <- 0.25 * (1 - a1)
        lo2 <- max(0, (shi - sU) / sp); hi2 <- min(1, (shi - sL) / sp)
        if (!(hi2 > lo2)) return(0)
        stats::dbeta(a1, 1.5, 3) * stats::integrate(function(u2) {
          stats::dbeta(u2, 1, 2) / (0.1 * (shi - sp * u2))
        }, lo2, hi2, rel.tol = 1e-10)$value
      }, numeric(1))
    }, 0, 1, rel.tol = 1e-8, subdivisions = 400L)$value
  }, numeric(1))
  expect_equal(res_d3$density, ref_d3, tolerance = 1e-5)

  # Split-ID ordering does not mismatch total laws (z + a vs a alone)
  d_za <- bt_design(~ z + a,
                    data.frame(z = ordered(rep(1:3, each = 3)), a = ordered(rep(1:3, 3))),
                    contrast = "cumulative")
  m_za <- bt_regression(d_za, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }", list(y = rep(0, 9)),
                        priors = list(intercept = prior("point", list(0)),
                                      z = prior_ordered(prior("point", list(0)), id = "z"),
                                      a = prior_ordered(prior("normal", list(0, 0.5)),
                                                        list(alpha = c(2, 1)), id = "a")))
  w_za <- setNames(c(1, 0, 1, 0), d_za$ids[-1L])
  expect_equal(bt_linear_probability(m_za, w_za, 0)$density,
               bt_linear_probability(m_za, w_za[3L], 0)$density, tolerance = 1e-12)

  # Proportional shared ordered terms reduce analytically (Inf at A = 1, exact at A = 1.1)
  df_sh <- data.frame(g = ordered(rep(letters[1:3], 4L)), x = rep(c(-1, 1), 6L))
  d_sh <- bt_design(~ g * x, df_sh, contrast = c(g = "cumulative"))
  for (A_val in c(1, 1.1, 2)) {
    l_sh <- prior_ordered(prior("normal", list(0, 0.25)), list(alpha = c(A_val, 1)), id = "sh")
    m_sh <- bt_regression(d_sh, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }", list(y = rep(0, 12)),
                          priors = list(intercept = prior("point", list(0)),
                                        x = prior("normal", list(0, 0.5)),
                                        g = l_sh, "g:x" = l_sh))
    w_sh <- setNames(c(1, 0, 1, 0), unlist(lapply(m_sh$structured$units, `[[`, "ids")))
    got <- bt_linear_probability(m_sh, w_sh, 0)$density
    if (A_val == 1) {
      expect_identical(got, Inf)
    } else {
      expect_equal(got, stats::dnorm(0, 0, sqrt(2) * 0.25) * A_val / (A_val - 1), tolerance = 1e-10)
    }
  }

  # Fixed nonzero total + Normal scalar convolution (for marginal_means)
  a_fix <- mk(prior("point", list(0.5)), alpha = c(1, 1))
  w_mm <- setNames(c(1, 1, 0), c("mu_intercept", a_fix$ids))
  got_mm <- bt_linear_probability(a_fix$m, w_mm, 0)$density
  ref_mm <- stats::integrate(function(u) stats::dnorm(0, 0.5 * u, 1), 0, 1, rel.tol = 1e-12)$value
  expect_equal(got_mm, ref_mm, tolerance = 1e-10)

  # Mixed-sign 3-component Dirichlet with middle weight 0 (Dirichlet aggregation)
  for (a_val in c(0.25, 0.5, 0.55, 1)) {
    got_ms <- ev(prior("uniform", list(1, 2)), c(-1, 0, 1), c(a_val, 1, a_val), x = 0)$density
    ref_ms <- if (a_val <= 0.5) Inf else stats::dbeta(0.5, a_val, a_val) / 2 * 2 * a_val / (2 * a_val - 1) * log(2)
    if (is.infinite(ref_ms)) expect_identical(got_ms, Inf) else expect_equal(got_ms, ref_ms, tolerance = 1e-10)
  }

  # Upper bounded product endpoint: Beta(1.5, 0.5) * Beta(1, 0.5) ~ Uniform(0, 1)
  expect_equal(ev(prior("beta", list(1.5, 0.5)), c(1, 0), c(1, 0.5), x = 1)$density, 1, tolerance = 1e-10)
  expect_identical(ev(prior("beta", list(1.5, 0.25)), c(1, 0), c(1, 0.5), x = 1)$density, Inf)

  # Fixed-total convolution with bounded Uniform scalar uses exact bounded support
  df_bu <- data.frame(g = ordered(rep(1:3, 2L)))
  d_bu <- bt_design(~ g, df_bu, contrast = c(g = "cumulative"))
  m_bu <- bt_regression(d_bu, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                        priors = list(intercept = prior("uniform", list(-0.02, 0.02)),
                                      g = prior_ordered(prior("point", list(1)), list(alpha = c(1, 1)))))
  w_bu <- setNames(c(1, 1, 0), d_bu$ids)
  expect_equal(bt_linear_density(m_bu, w_bu, c(0.21, 0.34, 0.5))$density, c(1, 1, 1), tolerance = 1e-10)

  # Shared Normal interior-edge zero variance refuses cleanly
  df_ed <- data.frame(g = ordered(rep(letters[1:4], 2L)), x = rep(c(-1, 1), each = 4L))
  d_ed <- bt_design(~ g * x, df_ed, contrast = c(g = "cumulative"))
  p_ed <- prior_ordered(prior("normal", list(0, 0.25)), list(alpha = c(1, 1, 0.25)), id = "sh")
  m_ed <- bt_regression(d_ed, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 4) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(0)), x = prior("point", list(0)),
                                      g = p_ed, "g:x" = p_ed))
  w_ed <- setNames(c(1, -1, 0, 0, 0, 1), unlist(lapply(m_ed$structured$units, `[[`, "ids")))
  expect_error(bt_linear_probability(m_ed, w_ed, 0), class = "BayesTools_linear_target_unavailable")

  # Empty threshold partition on gated model and unresolved eval_weights refusal
  m_gtn <- bt_regression(d_bu, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("normal", list(0, 1)),
                                       g = prior_ordered(prior("normal", list(0, 0.5)))),
                         nulls = list(intercept = prior("point", list(0)), g = prior("point", list(0))))
  expect_equal(bt_linear_partition(m_gtn, w_bu, numeric(0), conditional = TRUE, separate_atoms = TRUE)$continuous, 1)
  m_gt <- bt_regression(d_bu, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                        priors = list(intercept = prior("point", list(0.5)),
                                      g = prior_ordered(prior("normal", list(0, 0.5)))),
                        nulls = list(intercept = prior("point", list(0)), g = prior("point", list(0))))
  p_empty <- bt_linear_partition(m_gt, w_bu, numeric(0), conditional = TRUE, separate_atoms = TRUE)
  expect_equal(p_empty$continuous, 2 / 3, tolerance = 1e-12)
  expect_error(bt_linear_partition(m_gt, w_bu[2L], numeric(0), conditional = FALSE,
                                   separate_atoms = TRUE, eval_weights = list(w_bu)),
               class = "bt_ordinate_error")

  # P2.8: unresolved gate with equal deterministic alt/null resolves identically for scalar and ordered leaves
  m_eq <- bt_regression(d_bu, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                        priors = list(intercept = prior("point", list(0.5)),
                                      g = prior_ordered(prior("normal", list(0, 0.5)))),
                        nulls = list(intercept = prior("point", list(0.5)), g = prior("point", list(0))))
  p_eq_sc <- bt_linear_partition(m_eq, w_bu[2L], numeric(0), conditional = FALSE,
                                 separate_atoms = TRUE, eval_weights = list(w_bu[1L]))
  p_eq_ord <- bt_linear_partition(m_eq, w_bu[2L], numeric(0), conditional = FALSE,
                                  separate_atoms = TRUE, eval_weights = list(w_bu))
  expect_equal(p_eq_sc$atoms[[1L]]$values, 0.5, tolerance = 1e-12)
  expect_equal(p_eq_ord$atoms[[1L]]$values, 0.5, tolerance = 1e-12)

  # P2.5: interior scaled-Beta product U ~ Beta(1, b), T ~ Beta(1+b, 1-b) => UT ~ Uniform(0, 1)
  for (b_val in c(0.8, 0.9, 0.95)) {
    p_in <- ev(prior("beta", list(1 + b_val, 1 - b_val)), c(1, 0), c(1, b_val), x = c(0.25, 0.5, 0.75, 1))
    expect_equal(p_in$density, rep(1, 4L), tolerance = 1e-5)
    expect_equal(p_in$below, c(0.25, 0.5, 0.75, 1), tolerance = 1e-5)
  }

  # P2.2: Irwin-Hall + bounded Beta(a, 1) scalar convolution matches exact y^(a+1)/(a+1)
  df4 <- data.frame(g = ordered(rep(letters[1:4], 2L)))
  d4 <- bt_design(~ g, df4, contrast = c(g = "cumulative"))
  w4 <- setNames(c(1, 2, 1, 0), d4$ids)
  for (a_val in c(0.5, 0.25, 0.1)) {
    m_b <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                         priors = list(intercept = prior("beta", list(a_val, 1)),
                                       g = prior_ordered(prior("point", list(1)), list(alpha = c(1, 1, 1)))))
    y_grid <- c(0.25, 0.5, 0.75)
    got_b <- bt_linear_density(m_b, w4, y_grid)
    expect_equal(got_b$density, y_grid^(a_val + 1) / (a_val + 1), tolerance = 1e-6)
    expect_equal(got_b$below, y_grid^(a_val + 2) / ((a_val + 1) * (a_val + 2)), tolerance = 1e-6)
  }

  # P2.3: nonuniform 3-share fixed-total + bounded Uniform scalar (inside and boundary-crossing)
  m_u3 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("uniform", list(-2, 2)),
                                      g = prior_ordered(prior("point", list(1)), list(alpha = c(2, 1, 1)))))
  got_u3 <- bt_linear_probability(m_u3, w4, 1)
  expect_equal(got_u3$density, 0.25, tolerance = 1e-10)
  expect_equal(got_u3$below, 0.4375, tolerance = 1e-10)
  expect_equal(bt_linear_density(m_u3, w4, 1)$density, 0.25, tolerance = 1e-10)
  expect_equal(bt_linear_partition(m_u3, w4, 1), c(0.4375, 0, 0.5625), tolerance = 1e-10)

  # Boundary-crossing nonuniform 3-share + Uniform(-0.5, 0.5): cross-check density and CDF
  m_u3c <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                         priors = list(intercept = prior("uniform", list(-0.5, 0.5)),
                                       g = prior_ordered(prior("point", list(1)), list(alpha = c(2, 1, 1)))))
  got_u3c <- bt_linear_probability(m_u3c, w4, 0.5)
  # P(M + S < 0.5) with M ~ Unif(-0.5, 0.5), S = 2*pi1 + pi2 on Dirichlet(2,1,1):
  # Exact density at 0.5 is P(0 <= S <= 1) = P(2*v1 + (1-v1)*z2 <= 1)
  ref_d_u3c <- stats::integrate(function(v1) {
    vapply(v1, function(x) {
      if (2 * x >= 1) return(0)
      stats::dbeta(x, 2, 2) * stats::pbeta(min(1, (1 - 2 * x) / (1 - x)), 1, 1)
    }, numeric(1))
  }, 0, 0.5, rel.tol = 1e-10)$value
  expect_equal(got_u3c$density, ref_d_u3c, tolerance = 1e-6)
  expect_equal(got_u3c$below + got_u3c$above, 1, tolerance = 1e-10)
})

test_that("ordered prior densities handle combined 3-share Beta singularities and interior scaled-Beta products", {
  # P2.5: symmetric 3-share allocation (a, 1, a) + Beta(q, 1) scalar at Y = 1:
  # Exact analytic density: (q/2) * (2*a / (2*a + q - 1)) * B(q/2, a) / B(1/2, a) when 2*a + q > 1, else Inf.
  d4 <- bt_design(~ g, data.frame(g = ordered(rep(letters[1:4], 2L))),
                  contrast = c(g = "cumulative"))
  w4 <- setNames(c(1, 2, 1, 0), d4$ids)
  cases_3s <- list(
    list(a = 0.5, q = 0.5, inf = FALSE),
    list(a = 0.4, q = 0.5, inf = FALSE),
    list(a = 0.4, q = 0.25, inf = FALSE),
    list(a = 0.3, q = 0.5, inf = FALSE),
    list(a = 0.3, q = 0.25, inf = TRUE),
    list(a = 0.25, q = 0.5, inf = TRUE)
  )
  for (cs in cases_3s) {
    a_v <- cs$a; q_v <- cs$q
    m_3s <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                          priors = list(intercept = prior("beta", list(q_v, 1)),
                                        g = prior_ordered(prior("point", list(1)), list(alpha = c(a_v, 1, a_v)))))
    got_p <- bt_linear_probability(m_3s, w4, 1)
    expect_equal(got_p$below + got_p$above, 1, tolerance = 1e-7)
    expect_equal(got_p$density, bt_linear_density(m_3s, w4, 1)$density, tolerance = 1e-12)
    part <- bt_linear_partition(m_3s, w4, 1)
    expect_equal(unname(part), c(got_p$below, 0, got_p$above), tolerance = 1e-12)
    if (cs$inf) {
      expect_equal(got_p$density, Inf)
    } else {
      exact_d <- (q_v / 2) * (2 * a_v / (2 * a_v + q_v - 1)) * exp(lbeta(q_v / 2, a_v) - lbeta(0.5, a_v))
      expect_equal(got_p$density, exact_d, tolerance = 5e-3)
    }
  }

  # Underflowed non-reweighted outer v1 (A1 = 0.001, Uniform(0,1) scalar at Y = 2.5):
  # Exact density at Y = 2.5 is P(1.5 <= 2*pi1 + pi2 <= 2.5) = P(2*pi1 + pi2 >= 1.5).
  m_tiny_v1 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                             priors = list(intercept = prior("uniform", list(0, 1)),
                                           g = prior_ordered(prior("point", list(1)), list(alpha = c(0.001, 1, 1)))))
  got_tv1 <- bt_linear_probability(m_tiny_v1, w4, 2.5)
  # When pi1 ~ 0 (mass ~ 1 - O(0.001)), 2*pi1 + pi2 = pi2 ~ Beta(1, 1) on [0, 1] -> never >= 1.5.
  # Check at Y = 1.5 where exact density is P(0.5 <= 2*pi1 + pi2 <= 1.5) ~ 0.5!
  got_tv1_mid <- bt_linear_probability(m_tiny_v1, w4, 1.5)
  expect_equal(got_tv1$below + got_tv1$above, 1, tolerance = 1e-7)
  expect_equal(got_tv1_mid$below + got_tv1_mid$above, 1, tolerance = 1e-7)
  # Independent finite-difference CDF derivative matches reported density cleanly:
  h_fd <- 1e-5
  d_fd <- (bt_linear_probability(m_tiny_v1, w4, 1.5 + h_fd)$below -
           bt_linear_probability(m_tiny_v1, w4, 1.5 - h_fd)$below) / (2 * h_fd)
  expect_equal(got_tv1_mid$density, d_fd, tolerance = 1e-4)

  # P2.6: Interior scaled-Beta product U ~ Beta(5, 25), T ~ Beta(0.5, q) near zero.
  d3 <- bt_design(~ g, data.frame(g = ordered(rep(letters[1:3], 2L))),
                  contrast = c(g = "cumulative"))
  w3 <- setNames(c(0, 1, 0), d3$ids)
  for (q_val in c(0.5, 0.1)) {
    m_pr <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                          priors = list(intercept = prior("point", list(0)),
                                        g = prior_ordered(prior("beta", list(0.5, q_val)), list(alpha = c(5, 25)))))
    for (x_val in c(0.001, 0.005)) {
      got_d <- bt_linear_density(m_pr, w3, x_val)$density
      # Independent 1D integral in s = (u - x_val)^(q_val) space (exact Beta product density):
      ref_d <- stats::integrate(function(u) {
        stats::dbeta(u, 5, 25) * stats::dbeta(x_val / u, 0.5, q_val) / u
      }, x_val, 1, rel.tol = 1e-10, subdivisions = 500L)$value
      h_x <- 1e-7
      cdf_deriv <- (bt_linear_probability(m_pr, w3, x_val + h_x)$below -
                    bt_linear_probability(m_pr, w3, x_val - h_x)$below) / (2 * h_x)
      expect_equal(got_d, ref_d, tolerance = 1e-4)
      expect_equal(got_d, cdf_deriv, tolerance = 1e-4)
    }
  }
})

test_that("ordered prior densities satisfy Round 5 sign, reflection, endpoint, singular-product, and narrow-Gaussian checks", {
  # P1.1: Sign-reversal invariance on asymmetric mixed-sign 3-share contrast (-1, 1, 2) vs (1, -1, -2)
  d4 <- bt_design(~ g, data.frame(g = ordered(rep(letters[1:4], 2L))),
                  contrast = c(g = "cumulative"))
  w_pos <- setNames(c(0, -1, 1, 2), d4$ids)
  w_neg <- setNames(c(0, 1, -1, -2), d4$ids)
  for (a_v in c(0.5, 0.1, 0.05)) {
    m_sr <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                          priors = list(intercept = prior("point", list(0)),
                                        g = prior_ordered(prior("gamma", list(2, 1)), list(alpha = c(1, a_v, 1 - a_v)))))
    p_pos <- bt_linear_probability(m_sr, w_pos, 0)
    p_neg <- bt_linear_probability(m_sr, w_neg, 0)
    # Exact analytic density: E[1 / (2 + V)] where V ~ Beta(1 - a_v, a_v) and E[1 / T] = 1
    ref_sr <- stats::integrate(function(z) 1 / (2 + stats::qbeta(z, 1 - a_v, a_v)), 0, 1, rel.tol = 1e-12)$value
    expect_equal(p_pos$density, ref_sr, tolerance = 1e-10)
    expect_equal(p_neg$density, ref_sr, tolerance = 1e-10)
    expect_equal(p_pos$density, p_neg$density, tolerance = 1e-12)
  }

  # P2.1: Reflected, contained, and touching 3-share bounded convolutions
  w_210 <- setNames(c(1, 2, 1, 0), d4$ids)
  for (cs in list(
    list(a = 0.4, q = 0.25, inf = FALSE),
    list(a = 0.3, q = 0.5, inf = FALSE),
    list(a = 0.3, q = 0.25, inf = TRUE),
    list(a = 0.25, q = 0.5, inf = TRUE)
  )) {
    m_orig <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                            priors = list(intercept = prior("beta", list(cs$q, 1)),
                                          g = prior_ordered(prior("point", list(1)), list(alpha = c(cs$a, 1, cs$a)))))
    m_refl <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                            priors = list(intercept = prior("beta", list(1, cs$q)),
                                          g = prior_ordered(prior("point", list(1)), list(alpha = c(cs$a, 1, cs$a)))))
    r_orig <- bt_linear_probability(m_orig, w_210, 1)
    r_refl <- bt_linear_probability(m_refl, w_210, 2)
    if (cs$inf) {
      expect_equal(r_orig$density, Inf)
      expect_equal(r_refl$density, Inf)
    } else {
      exact_d <- (cs$q / 2) * (2 * cs$a / (2 * cs$a + cs$q - 1)) * exp(lbeta(cs$q / 2, cs$a) - lbeta(0.5, cs$a))
      expect_equal(r_orig$density, exact_d, tolerance = 1e-4)
      expect_equal(r_refl$density, r_orig$density, tolerance = 1e-7)
    }
  }
  w_150 <- setNames(c(1, 1, 0.5, 0), d4$ids)
  # Contained vertex at y = 1: finite for a = 0.3, q = 0.5; Inf for a = 0.25, q = 0.5
  m_c30 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                         priors = list(intercept = prior("beta", list(0.5, 1)),
                                       g = prior_ordered(prior("point", list(1)), list(alpha = c(1, 0.3, 0.3)))))
  m_c25 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                         priors = list(intercept = prior("beta", list(0.5, 1)),
                                       g = prior_ordered(prior("point", list(1)), list(alpha = c(1, 0.25, 0.25)))))
  expect_equal(bt_linear_density(m_c30, w_150, 1)$density, 3.560950722, tolerance = 1e-3)
  expect_equal(bt_linear_density(m_c25, w_150, 1)$density, Inf)
  # Touching outer boundary at y = 0 and near-boundary singular interior crossings
  E_v <- stats::integrate(function(z) (0.5 + 0.5 * stats::qbeta(z, 0.25, 0.25))^(-0.5), 0, 1, rel.tol = 1e-12)$value
  for (q_v in c(0.5, 0.25, 0.6)) {
    m_touch <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                             priors = list(intercept = prior("beta", list(q_v, 1)),
                                           g = prior_ordered(prior("point", list(1)), list(alpha = c(0.25, 0.25, 1)))))
    for (xv in c(0, 0.001, 0.1)) {
      ref_t <- if (xv == 0 && q_v == 0.25) Inf else if (xv == 0 && q_v == 0.6) 0 else 0.5 * q_v * beta(0.5, q_v) * E_v * xv^(q_v - 0.5)
      got_t <- bt_linear_density(m_touch, w_150, xv)$density
      if (is.infinite(ref_t)) {
        expect_equal(got_t, Inf)
      } else {
        expect_equal(got_t, ref_t, tolerance = 1e-4)
      }
    }
  }

  # P2.2: Finite affine and mixed-sign 2-value product endpoints
  d3 <- bt_design(~ g, data.frame(g = ordered(rep(letters[1:3], 2L))),
                  contrast = c(g = "cumulative"))
  m_end <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0)),
                                       g = prior_ordered(prior("beta", list(1.5, 0.5)), list(alpha = c(1, 0.5)))))
  expect_equal(bt_linear_density(m_end, setNames(c(0, 1, 0), d3$ids), 1)$density, 1, tolerance = 1e-10)
  expect_equal(bt_linear_density(m_end, setNames(c(0, 2, 1), d3$ids), 2)$density, 1 / sqrt(2), tolerance = 1e-10)
  expect_equal(bt_linear_density(m_end, setNames(c(0, 1, -1), d3$ids), 1)$density, 1 / sqrt(2), tolerance = 1e-10)

  # P2.5: Singular Beta total across affine, Irwin-Hall, and 3-value Dirichlet products
  m_aff <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0)),
                                       g = prior_ordered(prior("beta", list(2, 0.1)), list(alpha = c(1, 1)))))
  ref_aff <- stats::integrate(function(z) {
    t <- 1 - z^(1 / 0.1)
    0.5 * (1 + 0.1) * stats::dbeta(0.5 * (0.5 / t + 1), 1, 1) * (t >= 0.5)
  }, 0, (1 - 0.5)^0.1, rel.tol = 1e-11)$value
  expect_equal(bt_linear_density(m_aff, setNames(c(0, -1, 1), d3$ids), 0.5)$density, ref_aff, tolerance = 1e-4)

  m_ih <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(0)),
                                      g = prior_ordered(prior("beta", list(2, 0.1)), list(alpha = c(1, 1, 1)))))
  ref_ih <- stats::integrate(function(z) {
    t <- 1 - z^(1 / 0.1)
    (1 + 0.1) * (2 - 1.5 / t) * (t >= 0.75)
  }, 0, (1 - 0.75)^0.1, rel.tol = 1e-11)$value
  expect_equal(bt_linear_density(m_ih, setNames(c(0, 2, 1, 0), d4$ids), 1.5)$density, ref_ih, tolerance = 1e-4)

  # Exact Dirichlet-augmentation triangular identities: Beta(2.9, 0.1) with (1, 0.9, 1) and (1, 1, 0.9)
  m_tri_s <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                           priors = list(intercept = prior("point", list(0)),
                                         g = prior_ordered(prior("beta", list(2.9, 0.1)), list(alpha = c(1, 0.9, 1)))))
  m_tri_u <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                           priors = list(intercept = prior("point", list(0)),
                                         g = prior_ordered(prior("beta", list(2.9, 0.1)), list(alpha = c(1, 1, 0.9)))))
  expect_equal(bt_linear_density(m_tri_s, setNames(c(0, -1, 0, 1), d4$ids), 0.5)$density, 0.5, tolerance = 1e-4)
  expect_equal(bt_linear_density(m_tri_u, setNames(c(0, 2, 1, 0), d4$ids), 1.0)$density, 1.0, tolerance = 1e-4)

  # P2.6: Narrow Gaussian scalar + fixed-total ordered contrast
  for (sig in c(0.005, 0.002, 0.001)) {
    m_ng2 <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                           priors = list(intercept = prior("normal", list(0, sig)),
                                         g = prior_ordered(prior("point", list(1)), list(alpha = c(1, 1)))))
    for (xv in c(0.3, 0.4, 0.5)) {
      ref_ng <- stats::pnorm(xv / sig) - stats::pnorm((xv - 1) / sig)
      expect_equal(bt_linear_density(m_ng2, setNames(c(1, 1, 0), d3$ids), xv)$density, ref_ng, tolerance = 1e-7)
    }
    m_ng3 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                           priors = list(intercept = prior("normal", list(0, sig)),
                                         g = prior_ordered(prior("point", list(1)), list(alpha = c(1, 1, 1)))))
    # For 2*pi1 + pi2 ~ Triangular(0, 1, 2) + N(0, sig^2), density at y = 0.5 is 0.5 to < 1e-12 for sig <= 0.005
    expect_equal(bt_linear_density(m_ng3, w_210, 0.5)$density, 0.5, tolerance = 1e-6)
  }
})

test_that("ordered-level prior ordinates cover Round 6 exact residuals, narrow random normals, 3-value endpoints, coincident boundaries, and strong singularities", {
  d3 <- bt_design(~ g, data.frame(g = ordered(rep(letters[1:3], 2L))),
                  contrast = c(g = "cumulative"))
  d4 <- bt_design(~ g, data.frame(g = ordered(rep(letters[1:4], 2L))),
                  contrast = c(g = "cumulative"))

  # P1.1: Sub-ULP decimal-rescaling boundary offsets (5*0.3 vs 1.5) fail cleanly; exact binary64 boundaries succeed
  m_low <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0.3)),
                                       g = prior_ordered(prior("beta", list(2, 1)), list(alpha = c(1, 1)))))
  res_ex <- bt_linear_density(m_low, setNames(c(1, 1, 0), d3$ids), 0.3)
  expect_equal(res_ex$density, 2, tolerance = 1e-10)
  expect_equal(res_ex$below, 0)
  expect_error(bt_linear_density(m_low, setNames(c(5, 5, 0), d3$ids), 1.5),
               class = "BayesTools_linear_target_unavailable")
  expect_error(bt_linear_density(m_low, setNames(c(-5, -5, 0), d3$ids), -1.5),
               class = "BayesTools_linear_target_unavailable")
  res_p2 <- bt_linear_density(m_low, setNames(c(2, 2, 0), d3$ids), 0.6)
  expect_equal(2 * res_p2$density, 2, tolerance = 1e-10)

  # P1.2: Sub-ULP upper-endpoint decimal offsets (1.1 - 0.1 - 1, 11 - 10*0.1 - 10) fail cleanly; exact binary64 upper endpoint succeeds
  m_mix <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0.1)),
                                       g = prior_ordered(prior("beta", list(1.25, 0.75)), list(alpha = c(1, 0.25)))))
  expect_error(bt_linear_density(m_mix, setNames(c(1, 1, 0), d3$ids), 1.1),
               class = "BayesTools_linear_target_unavailable")
  expect_error(bt_linear_density(m_mix, setNames(c(10, 10, 0), d3$ids), 11),
               class = "BayesTools_linear_target_unavailable")
  expect_error(bt_linear_density(m_mix, setNames(c(-10, -10, 0), d3$ids), -11),
               class = "BayesTools_linear_target_unavailable")
  m_mix_bin <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                             priors = list(intercept = prior("point", list(0.25)),
                                           g = prior_ordered(prior("beta", list(1.25, 0.75)), list(alpha = c(1, 0.25)))))
  r_ext <- bt_linear_density(m_mix_bin, setNames(c(1, 1, 0), d3$ids), 1.3)
  expect_equal(r_ext$density, 0)
  expect_equal(r_ext$below, 1)
  expect_equal(r_ext$above, 0)
  r_at <- bt_linear_density(m_mix_bin, setNames(c(4, 4, 0), d3$ids), 5)
  expect_equal(4 * r_at$density, 1, tolerance = 1e-8)

  # P1.3: Narrow Normal intercept + random Normal total (closed-form asinh identity and shifted narrow total)
  for (sig in c(0.01, 0.005, 0.002, 0.001)) {
    m_rn <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                          priors = list(intercept = prior("normal", list(0, sig)),
                                        g = prior_ordered(prior("normal", list(0, 1)), list(alpha = c(1, 1)))))
    ref_asinh <- (asinh(2 / sig) + asinh(1 / sig)) / (3 * sqrt(2 * pi))
    got_rn <- bt_linear_density(m_rn, setNames(c(1, -1, 2), d3$ids), 0)$density
    expect_equal(got_rn, ref_asinh, tolerance = 1e-10)
  }
  m_rn_shift <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                              priors = list(intercept = prior("normal", list(0, 0.002)),
                                            g = prior_ordered(prior("normal", list(1, 0.002)), list(alpha = c(1, 1)))))
  ref_shift <- stats::integrate(function(u) stats::dnorm(0.4, u, 0.002 * sqrt(1 + u^2)), 0, 1, rel.tol = 1e-12)$value
  expect_equal(bt_linear_density(m_rn_shift, setNames(c(1, 1, 0), d3$ids), 0.4)$density, ref_shift, tolerance = 1e-8)

  # P2.1: Nonzero mixed-sign 3-share contrast sign invariance approaching 0
  m_mg <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(0)),
                                      g = prior_ordered(prior("gamma", list(2, 1)), list(alpha = c(1, 0.1, 0.9)))))
  w_mg <- setNames(c(0, -1, 1, 2), d4$ids)
  for (xv in c(0.0001, 0.001, 0.01, 0.1)) {
    ref_mg <- stats::integrate(function(z) {
      v <- stats::qbeta(z, 0.9, 0.1)
      exp(-xv / (1 + v)) / (2 + v)
    }, 0, 1, rel.tol = 1e-12)$value
    r_pos <- bt_linear_density(m_mg, w_mg, xv)
    r_neg <- bt_linear_density(m_mg, -w_mg, -xv)
    expect_equal(r_pos$density, ref_mg, tolerance = 1e-10)
    expect_equal(r_neg$density, r_pos$density, tolerance = 1e-12)
    expect_equal(r_neg$below, r_pos$above, tolerance = 1e-7)
  }

  # P2.2: Finite 3-value outer product endpoints (+2 and -2)
  m_e3 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(0)),
                                      g = prior_ordered(prior("beta", list(1.75, 0.25)), list(alpha = c(1, 0.5, 0.25)))))
  w_210 <- setNames(c(0, 2, 1, 0), d4$ids)
  expect_equal(bt_linear_density(m_e3, w_210, 2)$density, 1 / sqrt(2), tolerance = 1e-10)
  expect_equal(bt_linear_density(m_e3, -w_210, -2)$density, 1 / sqrt(2), tolerance = 1e-10)

  # P2.3: Coincident inner product boundaries (Y = T*(1+U) at y = 1) classify Inf vs exact finite limit
  for (case in list(list(a = 0.5, q = 0.5, inf = TRUE),
                    list(a = 0.75, q = 0.25, inf = TRUE),
                    list(a = 0.55, q = 0.5, inf = FALSE),
                    list(a = 0.8, q = 0.25, inf = FALSE))) {
    m_sad <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                           priors = list(intercept = prior("point", list(0)),
                                         g = prior_ordered(prior("beta", list(1 + case$a, case$q)), list(alpha = c(case$a, 1)))))
    w_sad <- setNames(c(0, 2, 1), d3$ids)
    gp <- bt_linear_density(m_sad, w_sad, 1)$density
    gn <- bt_linear_density(m_sad, -w_sad, -1)$density
    if (case$inf) {
      expect_equal(gp, Inf)
      expect_equal(gn, Inf)
    } else {
      ref_s <- case$a * 2^(-(case$a + case$q - 1)) / (beta(1 + case$a, case$q) * (case$a + case$q - 1))
      expect_equal(gp, ref_s, tolerance = 1e-5)
      expect_equal(gn, ref_s, tolerance = 1e-5)
    }
  }

  # P2.4: Strong bounded 3-share singularities (a = q = 0.05) preserve accuracy and reflection symmetry
  m_b1 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("beta", list(0.05, 1)),
                                      g = prior_ordered(prior("point", list(1)), list(alpha = c(0.05, 0.05, 1)))))
  m_b2 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("beta", list(1, 0.05)),
                                      g = prior_ordered(prior("point", list(1)), list(alpha = c(1, 0.05, 0.05)))))
  w_150 <- setNames(c(1, 1, 0.5, 0), d4$ids)
  E_v05 <- stats::integrate(function(z) (0.5 + 0.5 * stats::qbeta(z, 0.05, 0.05))^(-0.1), 0, 1, rel.tol = 1e-12)$value
  ref_b05 <- 2 * 0.05 * 0.05 * beta(0.1, 0.05) * E_v05 * 0.25^(0.1 + 0.05 - 1)
  r_b1 <- bt_linear_density(m_b1, w_150, 0.25)
  r_b2 <- bt_linear_density(m_b2, w_150, 1.75)
  expect_equal(r_b1$density, ref_b05, tolerance = 1e-6)
  expect_equal(r_b2$density, ref_b05, tolerance = 1e-6)
  expect_equal(r_b1$below, r_b2$above, tolerance = 1e-5)
})

test_that("ordered-level prior ordinates refuse sub-ULP boundary/knot proximity cleanly and evaluate exact boundaries, interior knots, and mixed-sign contrasts", {
  d3 <- bt_design(~ g, data.frame(g = ordered(rep(letters[1:3], 2L))),
                  contrast = c(g = "cumulative"))
  d4 <- bt_design(~ g, data.frame(g = ordered(rep(letters[1:4], 2L))),
                  contrast = c(g = "cumulative"))

  # Sub-ULP floating-point proximity to boundaries/knots raises a plain classed error (BayesTools#61 Option A)
  m_f3 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(0.3)),
                                      g = prior_ordered(prior("beta", list(1.75, 0.25)), list(alpha = c(0.5, 0.5, 0.75)))))
  w_f3 <- setNames(c(5, 10, 5, 0), d4$ids)
  expect_error(bt_linear_density(m_f3, w_f3, 1.5), class = "BayesTools_linear_target_unavailable")
  expect_equal(bt_linear_density(m_f3, setNames(c(0, 10, 5, 0), d4$ids), 0)$density * 5, 1 / sqrt(2), tolerance = 1e-8)

  m_gm <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                        priors = list(intercept = prior("point", list(0.3)),
                                      g = prior_ordered(prior("gamma", list(1.1, 1)), list(alpha = c(1, 1)))))
  expect_error(bt_linear_density(m_gm, setNames(c(5, 5, 0), d3$ids), 1.5),
               class = "BayesTools_linear_target_unavailable")
  expect_equal(bt_linear_density(m_gm, setNames(c(0, 1, 0), d3$ids), 0)$density, 1 / 0.1, tolerance = 1e-10)

  m_up <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                        priors = list(intercept = prior("point", list(0.4)),
                                      g = prior_ordered(prior("beta", list(2, 1)), list(alpha = c(1, 1)))))
  expect_error(bt_linear_density(m_up, setNames(c(1, 1, 0), d3$ids), 1.4),
               class = "BayesTools_linear_target_unavailable")
  # Distinct interior point near upper boundary still evaluates cleanly
  expect_equal(bt_linear_density(m_up, setNames(c(0, 1, 0), d3$ids), 1 - 1e-4)$density, 2e-4, tolerance = 1e-8)

  # Sub-ULP proximity to interior knot (2.2 - 1.2 = 1 + 2^-52) raises classed error; +/- 1e-4 succeeds
  m_rk <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(1.2)),
                                      g = prior_ordered(prior("beta", list(1.75, 0.25)), list(alpha = c(0.5, 1, 0.25)))))
  expect_error(bt_linear_density(m_rk, setNames(c(1, 2, 1, 0), d4$ids), 2.2),
               class = "BayesTools_linear_target_unavailable")
  expect_true(is.finite(bt_linear_density(m_rk, setNames(c(0, 2, 1, 0), d4$ids), 1 + 1e-4)$density))
  expect_true(is.finite(bt_linear_density(m_rk, setNames(c(0, 2, 1, 0), d4$ids), 1 - 1e-4)$density))

  # Partition probabilities (need = "probability") remain available at all finite points
  p_part <- bt_linear_partition(m_up, setNames(c(1, 1, 0), d3$ids), 1.4)
  expect_equal(sum(p_part), 1, tolerance = 1e-12)

  # P2.1: 3-share interior knot y = 1 classifies Inf iff A1 + A3 + q <= 1 and evaluates finite limit accurately
  m_m3 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(0)),
                                      g = prior_ordered(prior("beta", list(1.5, 0.5)), list(alpha = c(0.5, 0.5, 0.5)))))
  w_210 <- setNames(c(0, 2, 1, 0), d4$ids)
  expect_equal(bt_linear_density(m_m3, w_210, 1)$density, 1 / sqrt(2), tolerance = 1e-8)
  for (pars in list(c(0.25, 1, 0.25, 0.25), c(0.5, 1, 0.25, 0.25), c(0.5, 1, 0.3, 0.25), c(0.5, 1, 0.5, 0.5))) {
    a <- pars[1L]; b <- pars[2L]; c0 <- pars[3L]; q <- pars[4L]; z <- c0 + q
    m_p <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                         priors = list(intercept = prior("point", list(0)),
                                       g = prior_ordered(prior("beta", list(a + b + c0, q)), list(alpha = c(a, b, c0)))))
    got_p <- bt_linear_density(m_p, w_210, 1)$density
    if (a + z <= 1) {
      expect_equal(got_p, Inf)
    } else {
      ref_p <- beta(a + z - 1, b) / beta(a, b) / beta(a + b, z) * 2^(-a - z + 1)
      expect_equal(got_p, ref_p, tolerance = 1e-5)
    }
  }

  # P2.2: Mixed-sign 3-share contrasts with singular share shapes stay accurate near zero across signs and scales
  m_ms <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(0)),
                                      g = prior_ordered(prior("gamma", list(1.1, 1)), list(alpha = c(0.1, 0.5, 0.5)))))
  w_ms <- setNames(c(0, -1, 1, 2), d4$ids)
  for (xv in c(0.005, 0.01, 0.015)) {
    ref_ms <- stats::integrate(function(z) {
      v <- 1 + sin(pi * z / 2)^2
      exp(-xv / v) / v * (v / (1 + v))^0.1
    }, 0, 1, rel.tol = 1e-12)$value
    for (k_s in c(1, -1, 0.1, 10)) {
      got_ms <- abs(k_s) * bt_linear_density(m_ms, k_s * w_ms, k_s * xv)$density
      expect_equal(got_ms, ref_ms, tolerance = 1e-10)
    }
  }
  m_nm <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(0)),
                                      g = prior_ordered(prior("gamma", list(1.1, 1)), list(alpha = c(1, 0.05, 0.05)))))
  ref_nm <- exp(-0.005) * stats::integrate(function(z) (2 + stats::qbeta(z, 0.05, 0.05))^(-0.1), 0, 1, rel.tol = 1e-12)$value
  expect_equal(bt_linear_density(m_nm, w_ms, -0.005)$density, ref_nm, tolerance = 1e-10)

  # P2.3: Decimal cancellation in middle weight does not recurse infinitely under either sign
  m_cy <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(0)),
                                      g = prior_ordered(prior("gamma", list(3, 1)), list(alpha = c(1, 1, 1)))))
  w_cy <- setNames(c(0, -0.1, 0.3 - (0.1 + 0.2), 0.3), d4$ids)
  r_cy1 <- bt_linear_density(m_cy, w_cy, 0)
  r_cy2 <- bt_linear_density(m_cy, -w_cy, 0)
  expect_equal(r_cy1$density, 2.5, tolerance = 1e-10)
  expect_equal(r_cy2$density, 2.5, tolerance = 1e-10)
  expect_equal(r_cy1$below, 0.25, tolerance = 1e-10)
  expect_equal(r_cy2$above, 0.25, tolerance = 1e-10)

  # Smooth interior zero (neither boundary nor knot) is not refused by Option A guard
  m_sm1 <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0.3)),
                                       g = prior_ordered(prior("normal", list(0, 1)), list(alpha = c(1, 1)))))
  r_sm1 <- bt_linear_density(m_sm1, setNames(c(5, 2, 1), d3$ids), 1.5)
  expect_equal(r_sm1$density, stats::dnorm(0) * log(2), tolerance = 1e-8)

  m_sm2 <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0.3)),
                                       g = prior_ordered(prior("uniform", list(1, 2)), list(alpha = c(1, 1)))))
  r_sm2 <- bt_linear_density(m_sm2, setNames(c(5, 1, -1), d3$ids), 1.5)
  expect_equal(r_sm2$density, log(2) / 2, tolerance = 1e-8)

  # Round 2 regressions: truncated Beta endpoint singularity, concentrated truncated Normal,
  # smooth 3-share Irwin-Hall & general Dirichlet, and truncated Laplace outside support.
  m_tb1 <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0.3)),
                                       g = prior_ordered(prior("beta", list(2, 0.5), list(0.1, 1)), list(alpha = c(1, 1)))))
  expect_equal(bt_linear_density(m_tb1, setNames(c(5, 1, -1), d3$ids), 1.5)$density, 5 / 7, tolerance = 1e-10)
  m_tb2 <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0.3)),
                                       g = prior_ordered(prior("beta", list(2, 0.5), list(0.5, 1)), list(alpha = c(1, 1)))))
  expect_equal(bt_linear_density(m_tb2, setNames(c(5, 1, -1), d3$ids), 1.5)$density, 0.6, tolerance = 1e-10)

  m_tn1 <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0.3)),
                                       g = prior_ordered(prior("normal", list(0.8, 0.1), list(0.02, 1.5)), list(alpha = c(1, 1)))))
  ref_tn1 <- 0.5 * stats::integrate(function(t) stats::dnorm(t, 0.8, 0.1) / t, 0.02, 1.5, rel.tol = 1e-12)$value /
    (stats::pnorm(1.5, 0.8, 0.1) - stats::pnorm(0.02, 0.8, 0.1))
  expect_equal(bt_linear_density(m_tn1, setNames(c(5, 1, -1), d3$ids), 1.5)$density, ref_tn1, tolerance = 1e-8)

  m_tn2 <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0.3)),
                                       g = prior_ordered(prior("normal", list(2, 0.05), list(1, Inf)), list(alpha = c(1, 1)))))
  ref_tn2 <- 0.5 * stats::integrate(function(t) stats::dnorm(t, 2, 0.05) / t, 1, Inf, rel.tol = 1e-12)$value /
    stats::pnorm(1, 2, 0.05, lower.tail = FALSE)
  expect_equal(bt_linear_density(m_tn2, setNames(c(5, 1, -1), d3$ids), 1.5)$density, ref_tn2, tolerance = 1e-10)
  expect_equal(bt_linear_density(m_tn2, setNames(c(0, 1, -1), d3$ids), 1e-9)$density, ref_tn2, tolerance = 1e-10)

  m_s3 <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                        priors = list(intercept = prior("point", list(0.3)),
                                      g = prior_ordered(prior("uniform", list(1, 2)), list(alpha = c(1, 1, 1)))))
  expect_equal(bt_linear_density(m_s3, setNames(c(5, 3, 1, -1), d4$ids), 1.5)$density, log(2) / 4, tolerance = 1e-10)
  expect_equal(bt_linear_density(m_s3, setNames(c(5, 1, 2, -1), d4$ids), 1.5)$density, log(2) / 3, tolerance = 1e-10)

  m_lp1 <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0.3)),
                                       g = prior_ordered(prior("laplace", list(0, 1), list(1, 2)), list(alpha = c(1, 1)))))
  ref_lp <- 0.5 * stats::integrate(function(t) exp(-t) / t, 1, 2, rel.tol = 1e-12)$value / (exp(-1) - exp(-2))
  expect_equal(bt_linear_density(m_lp1, setNames(c(5, 1, -1), d3$ids), 1.5)$density, ref_lp, tolerance = 1e-10)

  m_lp2 <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0.3)),
                                       g = prior_ordered(prior("laplace", list(0.5, 1), list(1, 2)), list(alpha = c(1, 1)))))
  expect_equal(bt_linear_density(m_lp2, setNames(c(5, 1, -1), d3$ids), 2)$density, ref_lp, tolerance = 1e-10)

  # Genuine interior Laplace cusp remains guarded within floating-point rounding.
  m_lp3 <- bt_regression(d3, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 6)),
                         priors = list(intercept = prior("point", list(0)),
                                       g = prior_ordered(prior("laplace", list(1.5, 1), list(1, 2)), list(alpha = c(1, 1)))))
  expect_error(
    bt_linear_density(m_lp3, setNames(c(0, 1, -1), d3$ids), 1.5 + 1e-14),
    class = "BayesTools_linear_target_unavailable"
  )

  # Round 3 regression: small positive upper/lower tail probabilities on skewed 3-share
  # Dirichlet contrasts preserve exact sign-reversal symmetry under both positive and negative totals.
  for (sh in list(c(1, 1.2, 13), c(1, 1.2, 14), c(1, 1.5, 15))) {
    ref_p <- 2^(-sh[2L]) * 4^(-sh[3L])
    m_sk_p <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                            priors = list(intercept = prior("point", list(0)),
                                          g = prior_ordered(prior("uniform", list(1, 2)), list(alpha = sh))))
    w_fwd <- setNames(c(0, 1, -1, -3), d4$ids)
    w_rev <- setNames(c(0, -1, 1, 3), d4$ids)
    p_fwd <- bt_linear_probability(m_sk_p, w_fwd, 0)
    p_rev <- bt_linear_probability(m_sk_p, w_rev, 0)
    expect_gt(p_fwd$above, 0)
    expect_equal(p_fwd$above / ref_p, 1, tolerance = 1e-8)
    expect_gt(p_rev$below, 0)
    expect_equal(p_rev$below / ref_p, 1, tolerance = 1e-8)
    expect_equal(p_fwd$above / p_rev$below, 1, tolerance = 1e-10)
    m_sk_n <- bt_regression(d4, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 25) }", list(y = rep(0, 8)),
                            priors = list(intercept = prior("point", list(0)),
                                          g = prior_ordered(prior("uniform", list(-2, -1)), list(alpha = sh))))
    p_neg <- bt_linear_probability(m_sk_n, w_fwd, 0)
    expect_gt(p_neg$below, 0)
    expect_equal(p_neg$below / ref_p, 1, tolerance = 1e-8)
  }
})

test_that("priors of effects average over the parameter that multiplies them", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, 0, -1, 1)), scale = FALSE)
  unit <- function(law, by) { attr(law, "multiply_by") <- by; law }
  normal <- function(sd) prior("normal", list(0, sd))
  laws <- c(stats::setNames(list(normal(1), unit(normal(.5), "sigma"), unit(normal(.7), 2)), design$ids),
            list(sigma = prior("lognormal", list(0, .5))))
  model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], pow(sigma, -2)) }", list(y = c(0, 1, 0, 1)), laws,
                         stats::setNames(list(prior("point", list(0))), design$ids[2]))
  sd <- function(s, open) sqrt(1 + open * (2 * .5 * s)^2 + (3 * 2 * .7)^2)
  average <- function(f) stats::integrate(function(u) f(stats::qlnorm(u, 0, .5)), 0, 1, rel.tol = 1e-9)$value
  weights <- stats::setNames(c(1, 2, 3), design$ids)
  # Every model includes z, so that conditioning on a term changes nothing.
  mix <- function(f) (average(function(s) f(sd(s, 1))) + f(sd(0, 0))) / 2
  for (conditional in c(TRUE, FALSE)) {
    out <- bt_effect_probability(model, weights, .6, conditional = conditional)
    expect_equal(c(out$density, out$below), c(mix(function(v) stats::dnorm(.6, 0, v)), mix(function(v) stats::pnorm(.6, 0, v))),
                 tolerance = 1e-5)
    expect_equal(out$below + out$above, 1)
  }
  slope <- stats::setNames(1, design$ids[2])
  out <- bt_effect_probability(model, slope, .3)
  expect_equal(out$above, average(function(s) stats::pnorm(.3, 0, .5 * s, lower.tail = FALSE)), tolerance = 1e-5)
  expect_equal(bt_effect_probability(model, slope, .3, conditional = FALSE)$above, out$above / 2)
  # A term outside of the contrast decides about its inclusion.
  gated <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], pow(sigma, -2)) }", list(y = c(0, 1, 0, 1)), laws,
                         stats::setNames(rep(list(prior("point", list(0))), 2), design$ids[2:3]))
  half <- bt_effect_probability(gated, slope, .3, event = gated$groups[[design$ids[3]]])
  expect_equal(half$above, out$above / 2, tolerance = 1e-5)
  expect_equal(half$density, out$density / 2, tolerance = 1e-5)
  expect_equal(half$below + half$above + half$atom, 1)
  expect_equal(bt_effect_probability(gated, slope, .3, conditional = FALSE, event = gated$groups[[design$ids[3]]]),
               bt_effect_probability(gated, slope, .3, conditional = FALSE))
  expect_error(bt_effect_probability(gated, slope, .3, conditional = FALSE, event = "other"), "Unknown inclusion event", class = "bt_error")
  both <- stats::setNames(c(2, 3), design$ids[2:3])
  named <- bt_effect_probability(gated, both, .6, event = gated$groups[[design$ids[2]]])
  tail <- function(sd) average(function(s) stats::pnorm(.6, 0, sqrt(s^2 + sd^2), lower.tail = FALSE))
  expect_equal(named$above, (tail(0) + tail(4.2)) / 2, tolerance = 1e-5)
  # A numerical multiplier needs no average.
  last <- stats::setNames(1, design$ids[3])
  expect_equal(bt_effect_probability(model, last, 1)$below, stats::pnorm(1, 0, 1.4))
  expect_error(bt_effect_probability(model, 1, 0), class = "bt_ordinate_error")
  expect_error(bt_effect_probability(1, slope, 0), "compiled model", class = "bt_error")
  # The ends of a sum are those at the bounds of the multiplier.
  laws[["sigma"]] <- prior("uniform", list(.5, 2))
  laws[design$ids[1:2]] <- list(normal(1), unit(prior("uniform", list(.2, 1)), "sigma"))
  bounded <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], pow(sigma, -2)) }", list(y = c(0, 1, 0, 1)), laws,
                           stats::setNames(list(prior("point", list(0))), design$ids[2]))
  ends <- function(weights, ...) bt_continuous_support(bounded, weights, at = weights[[1L]] / 2, effects = TRUE, ...)
  expect_equal(ends(slope, conditional = TRUE), c(.1, 2))
  expect_equal(ends(-slope, conditional = TRUE), c(-2, -.1))
  expect_equal(ends(c(slope, sigma = 1), conditional = TRUE), c(.5, 4))
  expect_equal(ends(stats::setNames(c(1, 1), design$ids[1:2])), c(-Inf, Inf))
  laws[["sigma"]] <- prior("normal", list(0, 1), list(0, Inf))
  bounded <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], pow(sigma, -2)) }", list(y = c(0, 1, 0, 1)), laws)
  expect_equal(ends(stats::setNames(c(1, 1), design$ids[1:2])), c(-Inf, Inf))
  expect_equal(ends(slope), c(0, Inf))
  # A multiplier with a negative part
  laws[[design$ids[2]]] <- unit(prior("uniform", list(0, 1)), "sigma")
  signs <- list(list(prior("uniform", list(-2, 1)), c(-2, 1)), list(prior("uniform", list(-2, -1)), c(-2, 0)), list(normal(1), c(-Inf, Inf)))
  for (case in signs) {
    laws[["sigma"]] <- case[[1L]]
    bounded <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], pow(sigma, -2)) }", list(y = c(0, 1, 0, 1)), laws)
    expect_equal(bt_continuous_support(bounded, slope, at = -.5, effects = TRUE), case[[2L]])
  }
  # Parts that meet at zero by rounding are connected at every scale.
  laws[["sigma"]] <- prior("normal", list(0, 1), list(.6, Inf))
  laws[design$ids[2:3]] <- list(unit(prior("point", list(.1)), "sigma"), unit(prior("uniform", list(0, .5)), "sigma"))
  bounded <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], pow(sigma, -2)) }", list(y = c(0, 1, 0, 1)), laws,
                           stats::setNames(list(prior("point", list(0))), design$ids[2]))
  for (scale in c(1, 10)) {
    expect_equal(bt_continuous_support(bounded, stats::setNames(scale * c(5, -1), design$ids[2:3]), at = -.01, effects = TRUE), c(-Inf, Inf))
  }
  # The same for the last levels of ordered factors, with a true gap and a crossing as well
  levels <- bt_design(~ x + z, expand.grid(x = ordered(1:3), z = ordered(1:3)), contrast = "cumulative")
  ends <- function(x, z, least, multiple, scale) {
    laws <- list(intercept = prior("point", list(0)), x = unit(prior_ordered(x), "sigma"), z = unit(prior_ordered(z), "sigma"),
                 sigma = prior("normal", list(0, 1), list(least, Inf)))
    model <- bt_regression(levels, "for (i in 1:N) { y[i] ~ dnorm(eta[i], pow(sigma, -2)) }", list(y = 1:9), laws,
                           if (x$distribution == "point") list(x = prior("point", list(0))) else list())
    bt_continuous_support(model, stats::setNames(scale * rep(c(multiple, -1), each = 2L), levels$ids[-1L]), at = -.01, effects = TRUE)
  }
  point <- function(x) prior("point", list(x))
  range <- function(a, b) prior("uniform", list(a, b))
  for (scale in c(1, 10)) {
    expect_equal(ends(point(.1), range(0, .5), .6, 5, scale), c(-Inf, Inf))
    expect_equal(ends(point(.101), range(0, .5), .6, 5, scale), c(-Inf, 0))
    expect_equal(ends(range(0, .1), range(.3, .6), 0, 3, scale), c(-Inf, 0))
    expect_equal(ends(range(0, .1), range(.299, .6), 0, 3, scale), c(-Inf, Inf))
  }
  # An unused coefficient has no influence.
  expect_equal(bt_effect_probability(model, c(slope, stats::setNames(0, design$ids[1])), .3), out)
})

test_that("priors of effects do not depend on the units and have moving points", {
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)), scale = FALSE)
  ids <- design$ids
  effect <- function(at, intercept, slope, scale, weights = c(1, 1), nulls = list(), ...) {
    attr(slope, "multiply_by") <- "s"
    model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 1) }", list(y = c(0, 1, 0, 1)),
                           c(stats::setNames(list(intercept, slope), ids), list(s = scale)), nulls)
    names(weights) <- c(ids, "s")[seq_along(weights)]
    unlist(bt_effect_probability(model, weights, at, ...))
  }
  normal <- function(sd) prior("normal", list(0, sd))
  point <- function(x) prior("point", list(x))
  half <- function(sd) prior("normal", list(0, sd), list(0, Inf))
  # Reference: integration over the multiplier
  multiplier <- prior("t", list(.2, .75, 2), list(0, .5))
  over <- function(f) stats::integrate(function(m) f(sqrt(1 + m^2)) * exp(bt_log_density(multiplier, m)), 0, .5, rel.tol = 1e-10)$value
  expect_equal(unname(effect(.5, normal(1), normal(1), multiplier)[c("density", "below")]),
               c(over(function(s) stats::dnorm(.5, 0, s)), over(function(s) stats::pnorm(.5, 0, s))), tolerance = 1e-6)
  for (unit in c(1e-3, 1, 1e4)) {
    # The far tail, by integration over the residual SD
    exact <- vapply(list(stats::dnorm, function(x, m, s) stats::pnorm(x, m, s, lower.tail = FALSE)), function(f) {
      stats::integrate(function(s) f(10, 0, sqrt(1 + s^2)) * 2 * stats::dnorm(s), 0, 12, rel.tol = 1e-10)$value
    }, 0)
    out <- effect(10 * unit, normal(unit), normal(1), half(unit))
    expect_equal(out[["density"]] * unit / exact[1], 1, tolerance = 1e-4)
    expect_equal(out[["above"]] / exact[2], 1, tolerance = 1e-4)
    # At zero, the density is the mean of 1 / s, which can be infinite.
    expect_equal(effect(0, point(0), normal(1), prior("lognormal", list(log(unit), .5)))[["density"]] * unit, exp(1 / 8) * stats::dnorm(0),
                 tolerance = 1e-4)
    expect_equal(effect(0, point(0), normal(1), half(unit)), c(density = NA, below = .5, above = .5, atom = 0))
    # The density at zero of this multiplier is only 5e-4.
    away <- prior("normal", list(unit, unit / 4), list(0, Inf))
    expect_equal(effect(0, normal(unit), normal(1), away, nulls = stats::setNames(list(point(0)), ids[1])), c(density = NA, below = .5, above = .5, atom = 0))
    expect_true(is.finite(effect(0, normal(unit), normal(1), away)[["density"]]))
  }
  # A constant slope moves with its multiplier and has the density of it.
  uniform <- prior("uniform", list(1, 3))
  expect_equal(effect(2, point(0), point(1), uniform), c(density = .5, below = .5, above = .5, atom = 0))
  both <- bt_mixture(list(prior("normal", list(0, 1), prior_weights = .5), prior("point", list(1), prior_weights = .5)))
  average <- function(f) stats::integrate(function(s) f(s) / 2, 1, 3, rel.tol = 1e-10)$value
  expect_equal(effect(2.5, point(0), both, uniform)[1:3],
               c(density = .25 + average(function(s) stats::dnorm(2.5, 0, s)) / 2, below = .375 + average(function(s) stats::pnorm(2.5, 0, s)) / 2,
                 above = .125 + average(function(s) stats::pnorm(-2.5, 0, s)) / 2), tolerance = 1e-5)
  gated <- effect(2, point(0), point(1), uniform, nulls = stats::setNames(list(point(0)), ids[2]), conditional = FALSE)
  expect_equal(gated, c(density = .25, below = .75, above = .25, atom = 0))
  # Two t priors with the same multiplier
  design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, 0, -1, 1)), scale = FALSE)
  t3 <- prior("t", list(0, 1, 3))
  attr(t3, "multiply_by") <- "s"
  model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 1) }", list(y = c(0, 1, 0, 1)),
                         c(stats::setNames(list(point(0), t3, t3), design$ids), list(s = half(1))))
  out <- unlist(bt_effect_probability(model, stats::setNames(c(1, 1), design$ids[2:3]), 1.5))
  set.seed(1)
  draws <- abs(stats::rnorm(4e5)) * (stats::rt(4e5, 3) + stats::rt(4e5, 3))
  # The multiplier of an unused coefficient has no influence.
  other <- normal(1)
  attr(other, "multiply_by") <- "r"
  two <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 1) }", list(y = c(0, 1, 0, 1)),
                       c(stats::setNames(list(point(0), t3, other), design$ids), list(s = half(1), r = half(1))))
  expect_equal(bt_effect_probability(two, stats::setNames(c(1, 0), design$ids[2:3]), 1),
               bt_effect_probability(model, stats::setNames(1, design$ids[2]), 1))
  expect_error(bt_effect_probability(two, stats::setNames(c(1, 1), design$ids[2:3]), 1), "one multiplier",
               class = "BayesTools_linear_target_unavailable")
  expect_lt(abs(mean(draws > 1.5) - out[["above"]]), 4.5 * sqrt(out[["above"]] / 4e5))
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)), scale = FALSE)
  # A narrow component that moves with the multiplier, and a bound that does
  out <- effect(2, normal(1e-3), both, uniform)
  expect_equal(out[["density"]], .25 + average(function(s) stats::dnorm(2, 0, sqrt(1e-6 + s^2))) / 2, tolerance = 1e-4)
  bounded <- prior("normal", list(0, 1), list(0, 1))
  exact <- stats::integrate(function(s) stats::dnorm(1.6 / s) / (stats::pnorm(1) - .5) / s / 2, 1.6, 3, rel.tol = 1e-10)$value
  expect_equal(effect(1.6, point(0), bounded, uniform)[["density"]], exact, tolerance = 1e-3)
  # The bound is a step for a narrow intercept.
  for (sd in c(.001, .05)) {
    given <- function(s) vapply(s, function(s) stats::integrate(function(e) stats::dnorm((1.6 - sd * e) / s) / (stats::pnorm(1) - .5) / s * stats::dnorm(e),
                                                                max(-8, (1.6 - s) / sd), 8, rel.tol = 1e-9)$value, 0)
    exact <- stats::integrate(function(s) given(s) / 2, max(1, 1.6 - 7 * sd), 3, rel.tol = 1e-8, subdivisions = 1000L)$value
    expect_equal(effect(1.6, normal(sd), bounded, uniform)[["density"]], exact, tolerance = 1e-3)
  }
  at <- c(.001, .005, 1)
  model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 1) }", list(y = c(0, 1, 0, 1)),
                         c(stats::setNames(list(point(0), other), ids), list(r = normal(1))))
  expect_equal(bt_effect_probability(model, stats::setNames(1, ids[2]), at)$density, besselK(at, 0) / pi, tolerance = 1e-4)
  # The product of two Normal variables, whose multiplier has a median of zero
  for (intercept in list(NULL, point(0))) {
    out <- effect(1, point(0), normal(1), normal(1), if (is.null(intercept)) c(0, 1) else c(1, 1))
    expect_equal(out[["density"]], besselK(1, 0) / pi, tolerance = 1e-4)
    expect_equal(out[["above"]], stats::integrate(function(m) 2 * stats::pnorm(-1 / m) * stats::dnorm(m), 0, Inf)$value, tolerance = 1e-4)
  }
  expect_equal(effect(0, point(0), normal(1), point(0), c(0, 1)), c(density = 0, below = 0, above = 0, atom = 1))
  # The multiplier is itself a part of the contrast.
  out <- effect(0, point(0), normal(1), uniform, c(0, 1, 1))
  expect_equal(out[1:2], c(density = stats::dnorm(1) * log(3) / 2, below = stats::pnorm(-1)), tolerance = 1e-5)
  # A multiplier with a point prior is a constant.
  gate <- stats::setNames(list(point(0)), ids[2])
  expect_equal(effect(1, point(0), normal(1), point(1), c(0, 1, 1), gate), c(density = stats::dnorm(0), below = .5, above = .5, atom = 0))
  expect_equal(effect(1, point(0), normal(1), point(1), c(0, 1, 1), gate, conditional = FALSE), c(density = stats::dnorm(0) / 2, below = .25, above = .25, atom = .5))
  expect_equal(effect(0, point(0), point(-1), uniform, c(0, 1, 1)), c(density = 0, below = 0, above = 0, atom = 1))
  # Constants with the same multiplier cancel up to rounding.
  by_s <- function(law) { attr(law, "multiply_by") <- "s"; law }
  design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, 0, -1, 1)), scale = FALSE)
  model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 1) }", list(y = c(0, 1, 0, 1)),
                         c(stats::setNames(list(normal(1), by_s(point(.3)), by_s(point(.1))), design$ids), list(s = uniform)),
                         stats::setNames(list(point(0)), design$ids[1]))
  expect_equal(unlist(bt_effect_probability(model, stats::setNames(c(1, 1, -3), design$ids), 0, conditional = FALSE)),
               c(density = stats::dnorm(0) / 2, below = .25, above = .25, atom = .5))
})

test_that("ordered effects in units of a parameter have their atoms", {
  design <- bt_design(~ g, data.frame(g = factor(rep(c("a", "b", "c"), 2), ordered = TRUE)), contrast = c(g = "cumulative"))
  zero <- prior("point", list(0))
  probability <- function(total, at, ..., allocation = c(.25, .75), nulls = list()) {
    law <- prior_ordered(total, allocation = allocation)
    attr(law, "multiply_by") <- "s"
    model <- bt_regression(design, "for (i in 1:N) { y[i] ~ dnorm(eta[i], 1) }", list(y = numeric(6)),
                           list(intercept = zero, g = law, s = prior("uniform", list(1, 3))), nulls)
    unlist(bt_effect_probability(model, stats::setNames(1, design$ids[2]), at, ...))
  }
  average <- function(f) stats::integrate(function(s) f(s) / 2, 1, 3, rel.tol = 1e-10)$value
  normal <- prior("normal", list(0, 1))
  exact <- c(density = average(function(s) stats::dnorm(.3, 0, .25 * s)), below = average(function(s) stats::pnorm(.3, 0, .25 * s)))
  expect_equal(probability(normal, .3, nulls = list(g = zero))[1:2], exact, tolerance = 1e-5)
  expect_equal(probability(normal, .3, conditional = FALSE, nulls = list(g = zero))[1:2], (exact + 0:1) / 2, tolerance = 1e-5)
  expect_equal(probability(normal, 0, conditional = FALSE, nulls = list(g = zero))[["atom"]], .5)
  expect_equal(probability(prior("point", list(1)), .5), c(density = 2, below = .5, above = .5, atom = 0))
})

test_that("a sample of the rows has its share of every stratum", {
  set.seed(4L)
  n <- 2000L
  rare <- rbinom(n, 1, .001)
  mean <- 3 * rare
  sd <- ifelse(rare == 1, .1, 1)
  x <- rnorm(n, mean, sd)
  exact <- mean(dnorm(3, mean, sd))
  for (method in c("qCMDE", "IWMDE")) {
    result <- bt_ordinate(x, 3, gaussian = cbind(mean, sd), stratum = rare, method = method)
    expect_true(all(which(rare == 1) %in% result$ids))
    expect_equal(result$values, exact, tolerance = .005)
  }

  # The reported error is the one over samples of the rows.
  group <- rep(1:2, c(1800L, 200L))
  mean <- rnorm(n, c(0, 2)[group], .5)
  x <- rnorm(n, mean)
  results <- vapply(1:200, function(i) {
    result <- bt_ordinate(x, 2, gaussian = cbind(mean, 1), stratum = group, control = list(samples = 100L), ids = seq_len(n) + 7L * i)
    c(result$values, result$sampling_relative_mcse)
  }, numeric(2L))
  exact <- mean(dnorm(2, mean))
  expect_equal(mean(results[1L, ]), exact, tolerance = .01)
  expect_equal(mean(results[2L, ]), stats::sd(results[1L, ]) / exact, tolerance = .15)

  # The error includes the frequency of a persistent rare stratum, 7.65% here.
  n <- 10000L
  chain <- rep(1:4, each = n / 4L)
  results <- vapply(1:100, function(i) {
    set.seed(i)
    new <- runif(n) >= .95 | !duplicated(chain)
    rare <- rbinom(sum(new), 1, .005)[cumsum(new)]
    mean <- 2.45 * rare + .03 * rnorm(n)
    sd <- sqrt(1 - .03^2)
    result <- bt_ordinate(rnorm(n, mean, sd), 2.45, gaussian = cbind(mean, sd), stratum = rare, chain = chain, control = list(samples = 200L))
    c(result$values, result$values * result$relative_mcse)
  }, numeric(2L))
  expect_equal(sqrt(mean(results[2L, ]^2)) / mean(results[1L, ]), .0765, tolerance = .2)

  # Strata with the same density add no error.
  result <- bt_ordinate(rnorm(n), 0, gaussian = cbind(rep(0, n), 1), stratum = rep(0:1, c(n - 40L, 40L)), chain = chain)
  expect_equal(c(result$values, result$relative_mcse, result$ess), c(dnorm(0), 0, length(result$ids)))
  set.seed(42)
  group <- sample(rep(1:2, c(3000L, 1000L)))
  result <- bt_ordinate(rnorm(4000), 0, gaussian = cbind(rep(0, 4000), 1), stratum = group, chain = rep(1:2, each = 2000L), control = list(samples = 2000L))
  expect_equal(result$ess, 2000)
})

test_that("a small stratum with a proposal uses the conditional density beside rows without one", {
  set.seed(259)
  st <- rep(1:2, c(2, 998))
  plan <- bt_ordinate_plan(rnorm(1000), gaussian = cbind(rep(0, 1000), 1), stratum = st, proposal = st == 1)
  value <- bt_ordinate(plan, 0, method = "IWMDE", control = list(samples = Inf))
  expect_equal(value$values, dnorm(0), tolerance = 1e-7)
  expect_identical(value$n_proposals, 0L)
})

test_that("IWMDE uses the conditional density of rows without a proposal", {
  # Conditional scales that differ too much for a proposal with one spread
  set.seed(1)
  scale <- exp(rnorm(2000, 0, 1.5))
  x <- scale * rnorm(2000)
  plan <- function(proposal) bt_ordinate_plan(x, function(i, value) dnorm(value, 0, scale[i], log = TRUE), proposal = proposal)
  value <- function(proposal, ...) bt_ordinate(plan(proposal), .1, ..., control = list(samples = Inf))
  expect_equal(value(FALSE, method = "IWMDE")$values, mean(dnorm(.1, 0, scale)), tolerance = 1e-4)
  expect_identical(value(FALSE, method = "IWMDE")$values, value(TRUE)$values)
  some <- seq_along(x) <= 1000
  weight <- dnorm(x, mean(x[some]), sd(x[some])) / dnorm(x, 0, scale)
  expect_equal(value(some, method = "IWMDE")$values, mean(ifelse(some, weight, 1) * dnorm(.1, 0, scale)), tolerance = 1e-4)
  for (wrong in list(NA, 1, c(TRUE, FALSE), cbind(some))) expect_error(plan(wrong), class = "bt_ordinate_error")
})

test_that("three weights with small concentrations keep their whole probability", {
  n <- 2e5
  for (alpha in list(c(1, .01, .01), c(.01, .01, .01), c(1, .1, .1), c(.5, .02, .05))) for (weights in list(c(1, 2, 4), c(-1, 2, 4))) {
    # Gamma variables on the log scale do not underflow.
    draws <- bt_with_seed(1, vapply(alpha, function(a) log(stats::rgamma(n, a + 1)) + log(stats::runif(n)) / a, numeric(n)))
    draws <- exp(draws - apply(draws, 1, max))
    share <- drop(draws %*% weights) / rowSums(draws)
    for (total in list(prior("uniform", list(1, 2)), prior("normal", list(0, 1)))) {
      at <- c(-.7, 1.5)
      own <- .ordered_dirichlet3_product_prob(total, weights, alpha, at)
      expect_equal(own$below + own$above, c(1, 1), tolerance = 1e-6)
      for (i in seq_along(at)) {
        t <- at[i] / share
        probability <- bt_law_probability(total, t)
        below <- ifelse(share > 0, probability$below, probability$above)
        density <- probability$density / abs(share)
        expect_lt(abs(mean(below) - own$below[i]), 4.5 * stats::sd(below) / sqrt(n) + 1e-5)
        expect_lt(abs(mean(density) - own$density[i]), 4.5 * stats::sd(density) / sqrt(n) + 1e-3 * own$density[i] + 1e-12)
      }
    }
  }
})

test_that("three weights keep their density where the first weight reaches a bound of the total", {
  # For a uniform total on [0, 1] the density at y in (0, 1] is E(1 / S), S = 1 + R (1 + 2 Z), with
  # Beta variables R and Z of shapes (.02, 1) and (.01, .01). Substitute R = x^50.
  z <- function(r) vapply(r, function(r) {
    side <- function(f) stats::integrate(function(t) f(t^100) * 100 * exp(-lbeta(.01, .01)) * (1 - t^100)^(-.99), 0, .5^(1/100), rel.tol = 1e-10)$value
    side(function(u) 1 / (1 + r * (1 + 2 * u))) + side(function(u) 1 / (1 + r * (3 - 2 * u)))
  }, 0)
  exact <- stats::integrate(function(x) z(x^50), 0, 1, rel.tol = 1e-9)$value
  at <- c(.5, 1 - 1e-7, 1 - 1e-12, 1)
  own <- .ordered_dirichlet3_product_prob(prior("uniform", list(0, 1)), c(1, 2, 4), c(1, .01, .01), at)
  expect_equal(own$density, rep(exact, 4), tolerance = 1e-6)
  # Just beyond it S has to exceed the threshold, P(R > r) = 1 - r^.02.
  own <- .ordered_dirichlet3_product_prob(prior("uniform", list(0, 1)), c(1, 2, 4), c(1, .01, .01), 1 + 2e-6)
  expect_equal(own$density, exact - mean(c(1e-6, 2e-6, 2e-6/3)^.02), tolerance = .02)

  # Laws that jump, vanish or have a pole at the bound
  n <- 4e5
  alpha <- c(.5, .1, .2)
  draws <- bt_with_seed(1, vapply(alpha, function(a) log(stats::rgamma(n, a + 1)) + log(stats::runif(n)) / a, numeric(n)))
  draws <- exp(draws - apply(draws, 1, max))
  share <- drop(draws %*% c(.3, 1, 2)) / rowSums(draws)
  rest <- drop(draws %*% c(0, .7, 1.7)) / rowSums(draws)
  for (total in list(prior("uniform", list(.1, .7)), prior("beta", list(2, 1.5)), prior("beta", list(2, .9)))) {
    y <- .3 * total$upper
    density <- if (total$distribution == "uniform") (y / share >= .1) / .6 else {
      shape <- total$parameters
      y / share * (rest / share)^(shape$beta - 1) / beta(shape$alpha, shape$beta)
    }
    density <- density / share
    own <- .ordered_dirichlet3_product_prob(total, c(.3, 1, 2), alpha, y)$density
    expect_lt(abs(mean(density) - own), 4.5 * stats::sd(density) / sqrt(n) + 1e-3 * own)
  }
})
