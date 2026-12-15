test_that("BayesTools exposes versioned C ABI v2 metadata", {
  info <- .Call(BayesTools:::C_bt_abi_info)
  expect_identical(info$version, 2L)
  expect_true(is.integer(info$struct_size) && info$struct_size >= 64L)
})

test_that("bt_model_add_monitors extends compiled models safely", {
  m <- bt_model(
    "model { y ~ dnorm(mu, 1); extra <- mu * 2 }",
    list(y = 0.5),
    list(mu = prior("normal", list(0, 1)))
  )
  m2 <- bt_model_add_monitors(m, "extra")
  expect_true(inherits(m2, "bt_model"))
  expect_true(environmentIsLocked(m2))
  expect_true("extra" %in% m2$monitor)
  expect_false("extra" %in% m$monitor)

  expect_error(bt_model_add_monitors(m2, "extra"), class = "bt_invalid_model")
  expect_error(bt_model_add_monitors(m2, "y"), class = "bt_invalid_model")
  expect_error(bt_model_add_monitors(m2, "1bad"), class = "bt_invalid_model")

  fit <- bt_fit(m2, chains = 1L, sample = 20L, adapt = 20L, burnin = 10L, seed = 1L, silent = TRUE)
  expect_true("extra" %in% colnames(fit$execution$chains[[1L]]))
})

test_that("bt_sampler_program encodes custom namespace and validates arguments", {
  m <- bt_model(
    "model { y ~ dnorm(mu, 1) }",
    list(y = 0.2),
    list(mu = prior("normal", list(0, 1))),
    nulls = list(mu = prior("point", list(0)))
  )
  sites <- list(
    bton1 = list(id = "mu", node = "bton1", role = "coefficient",
                 gate = "btgate1", active = 1L, scale = 1)
  )
  groups <- list(list(method = "GatedSlice", nodes = "bton1", coarse = FALSE))

  m_custom <- bt_sampler_program(m, groups, sites, namespace = "CustomPkg")
  fit <- bt_fit(m_custom, chains = 1L, sample = 30L, adapt = 30L, burnin = 10L, seed = 2L, silent = TRUE)
  expect_true("CustomPkg::GatedSlice" %in% names(fit$execution$samplers))

  m_default <- bt_sampler_program(m, groups, sites)
  fit_def <- bt_fit(m_default, chains = 1L, sample = 30L, adapt = 30L, burnin = 10L, seed = 3L, silent = TRUE)
  expect_true("BayesTools::GatedSlice" %in% names(fit_def$execution$samplers))

  expect_error(
    bt_sampler_program(m, groups, sites, namespace = paste(rep("a", 33L), collapse = "")),
    class = "bt_invalid_model"
  )
  expect_error(
    bt_sampler_program(m, groups, sites, namespace = "Bad::NS"),
    class = "bt_invalid_model"
  )
  expect_error(
    bt_sampler_program(m, groups, sites, inactive_likelihood_invariant = NA),
    class = "bt_invalid_model"
  )
})

test_that("Stage B2 sampler plan leaves JAGS program untouched and rejects malformed specs", {
  m <- bt_model(
    "model { y ~ dnorm(mu, 1) }",
    list(y = 0.2),
    list(mu = prior("normal", list(0, 1))),
    nulls = list(mu = prior("point", list(0)))
  )
  sites <- list(
    bton1 = list(id = "mu", node = "bton1", role = "coefficient",
                 gate = "btgate1", active = 1L, scale = 1)
  )
  groups <- list(list(method = "GatedSlice", nodes = "bton1", coarse = FALSE))
  m_marked <- bt_sampler_program(m, groups, sites)

  # Stage B2 never injects synthetic marker nodes or control vectors into JAGS program/data.
  expect_identical(m_marked$program, m$program)
  expect_identical(m_marked$data, m$data)
  expect_identical(m_marked$sampler_plan_spec$version, 2L)

  # Corrupted plan schema version -> clean classed error
  bad_ver <- as.list.environment(m_marked, all.names = TRUE)
  bad_ver$sampler_plan_spec$version <- 99L
  m_bad_ver <- bt_record("bt_model", bad_ver)
  expect_error(
    bt_fit(m_bad_ver, chains = 1L, sample = 10L, adapt = 10L, burnin = 5L, seed = 4L, silent = TRUE),
    class = "bt_engine_request_error"
  )

  # Corrupted method_id -> clean classed backend error
  bad_method <- as.list.environment(m_marked, all.names = TRUE)
  bad_method$sampler_plan_spec$groups[[1L]]$method_id <- 99L
  m_bad_method <- bt_record("bt_model", bad_method)
  expect_error(
    bt_fit(m_bad_method, chains = 1L, sample = 10L, adapt = 10L, burnin = 5L, seed = 5L, silent = TRUE),
    class = "bt_engine_backend_error"
  )

  # Unknown target node -> clean classed backend error
  bad_node <- as.list.environment(m_marked, all.names = TRUE)
  bad_node$sampler_plan_spec$groups[[1L]]$entries[[1L]]$node <- "noSuchNode"
  m_bad_node <- bt_record("bt_model", bad_node)
  expect_error(
    bt_fit(m_bad_node, chains = 1L, sample = 10L, adapt = 10L, burnin = 5L, seed = 6L, silent = TRUE),
    class = "bt_engine_backend_error"
  )

  # Previous errors leave global factory state completely clean
  fit_ok <- bt_fit(m_marked, chains = 1L, sample = 20L, adapt = 20L, burnin = 10L, seed = 7L, silent = TRUE)
  expect_true("BayesTools::GatedSlice" %in% names(fit_ok$execution$samplers))
})

test_that("Stage B2 native JAGS console matches rjags draws, state, extension, and errors", {
  program <- "model {
    for (i in 1:N) {
      theta[i] ~ dnorm(mu, 1)
      y[i] ~ dnorm(theta[i], 1)
    }
    mu ~ dnorm(0, 1)
    contrast <- theta[1] - theta[2]
  }"
  inputs <- list(y = c(0.5, -0.2), N = 2L)
  empty_plan <- list(version = 2L, groups = list())

  r_rjags <- bt_run(program, inputs, c("mu", "theta[1:2]", "contrast"),
                    chains = 2L, sample = 40L, burnin = 10L, adapt = 20L, thin = 2L,
                    seed = 77L, inits = list(list(mu = 0.1), list(mu = -0.1)))
  r_native <- bt_run(program, inputs, c("mu", "theta[1:2]", "contrast"),
                     chains = 2L, sample = 40L, burnin = 10L, adapt = 20L, thin = 2L,
                     seed = 77L, inits = list(list(mu = 0.1), list(mu = -0.1)),
                     sampler_plan = empty_plan)

  expect_identical(r_native$version, 2L)
  expect_identical(colnames(r_native$chains[[1L]]), colnames(r_rjags$chains[[1L]]))
  expect_equal(as.matrix(r_native$chains), as.matrix(r_rjags$chains), tolerance = 0)
  expect_identical(r_native$end_state, r_rjags$end_state)
  expect_identical(r_native$samplers, r_rjags$samplers)

  e_rjags <- bt_extend(r_rjags, 15L)
  e_native <- bt_extend(r_native, 15L)
  expect_equal(as.matrix(e_native$chains), as.matrix(e_rjags$chains), tolerance = 0)
  expect_identical(e_native$end_state, e_rjags$end_state)

  # Rejects version 1 bt_run records
  old_run <- r_native
  old_run$version <- 1L
  expect_error(bt_extend(old_run, 5L), "Refit older models", class = "bt_engine_source_error")

  # Matches rjags unused-data, unused-init, and missing-monitor errors
  expect_error(
    bt_run(program, c(inputs, list(extra_unused = 1)), "mu", chains = 1L, sample = 5L,
           burnin = 0L, adapt = 0L, seed = 1L, sampler_plan = empty_plan),
    "extra_unused", class = "bt_engine_backend_error"
  )
  expect_error(
    bt_run(program, inputs, "mu", chains = 1L, sample = 5L, burnin = 0L, adapt = 0L,
           seed = 1L, inits = list(extra_init = 1), sampler_plan = empty_plan),
    "extra_init", class = "bt_engine_backend_error"
  )
  expect_error(
    bt_run(program, inputs, "no_such_mon", chains = 1L, sample = 5L, burnin = 0L, adapt = 0L,
           seed = 1L, sampler_plan = empty_plan),
    "no_such_mon", class = "bt_engine_monitor_error"
  )
})

test_that("Stage B2 handles prior-only FiniteReadout and rejects mixed informative/prior-only groups", {
  m <- bt_model(
    "model { y ~ dnorm(mu, 1) }",
    list(y = 0.3),
    list(mu = prior("normal", list(0, 1)), unused = prior("normal", list(0, 1))),
    nulls = list(unused = prior("point", list(0)))
  )
  gate_u <- unname(m$gates[["unused"]])
  site_u <- Filter(function(s) identical(s$id, "unused") && identical(s$active, 1L), m$sites)[[1L]]$node
  site_mu <- Filter(function(s) identical(s$id, "mu"), m$sites)[[1L]]$node

  # Pure prior-only FiniteReadout emits exact prior probabilities
  fit_po <- bt_fit(m, samplers = list(gates = TRUE, probabilities = "unused"),
                   chains = 2L, sample = 30L, burnin = 5L, adapt = 10L, seed = 9L)
  recs <- fit_po$execution$reports[[1L]]$workers[[1L]]
  ro_recs <- Filter(function(r) identical(r[[2L]], "FiniteReadout"), recs)
  expect_length(ro_recs, 2L)
  expect_equal(dim(ro_recs[[1L]][[3L]]), c(2L, 30L))
  expect_true(all(abs(ro_recs[[1L]][[3L]] - 0.5) < 1e-12))

  # Mixed informative (mu) and prior-only (unused) in one group fails explicitly
  sites_mix <- list()
  sites_mix[[site_mu]] <- list(id = "mu", node = site_mu, role = "coefficient", scale = 1)
  sites_mix[[site_u]] <- list(id = "unused", node = site_u, role = "coefficient",
                              gate = gate_u, active = 1L, scale = 1)
  m_mix <- bt_sampler_program(m, list(list(method = "FactorSlice", nodes = c(site_mu, site_u), coarse = FALSE)),
                              sites_mix)
  expect_error(
    bt_fit(m_mix, chains = 1L, sample = 10L, burnin = 0L, adapt = 10L, seed = 1L),
    "mixes informative and prior-only", class = "bt_engine_backend_error"
  )
})

test_that("GaussianJoint is usable generically through bt_sampler_program", {
  d <- bt_design(~ 1 + x, data.frame(x = c(-1, 0, 1, 2)))
  m <- bt_regression(
    d,
    "for(i in 1:N){ prec[i] <- 4; y[i] ~ dnorm(eta[i], prec[i]) }",
    list(y = c(0.1, 0.3, 0.9, 1.4)),
    list(mu_intercept = prior("normal", list(0, 1)), mu_x = prior("normal", list(0, 1))),
    nulls = list(mu_x = prior("point", list(0)))
  )
  s_int <- Filter(function(s) identical(s$id, "mu_intercept"), m$sites)[[1L]]
  s_x <- Filter(function(s) identical(s$id, "mu_x") && identical(s$active, 1L), m$sites)[[1L]]
  gate_x <- unname(m$gates[["x"]])
  gaussian <- list(
    ids = c("mu_intercept", "mu_x"),
    nodes = c(s_int$node, s_x$node),
    index = c(1L, 2L),
    X = m$data$X[, 1:2, drop = FALSE],
    y = m$data$y,
    mean = c(0, 0),
    sd = c(1, 1),
    group = c(0L, 1L),
    groups = "x",
    fixed_offset = rep(0, 4L),
    offset = "0"
  )
  sites <- list()
  sites[[s_int$node]] <- list(id = "mu_intercept", node = s_int$node, role = "intercept", scale = 1)
  sites[[s_x$node]] <- list(id = "mu_x", node = s_x$node, role = "coefficient", gate = gate_x, active = 1L, scale = 1)
  sites[[gate_x]] <- list(id = "x", node = gate_x, role = "indicator", scale = 1)
  groups <- list(list(method = "GaussianJoint", nodes = c(s_int$node, s_x$node, gate_x), coarse = FALSE))
  m_gj <- bt_sampler_program(m, groups, sites, gaussian = gaussian, namespace = "GenericPkg")
  fit <- bt_fit(m_gj, chains = 2L, sample = 100L, adapt = 50L, burnin = 50L, seed = 11L, silent = TRUE)
  expect_true("GenericPkg::GaussianJoint" %in% names(fit$execution$samplers))
  expect_true(all(is.finite(as.matrix(fit$population))))
})
