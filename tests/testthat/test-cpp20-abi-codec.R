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

  groups[[1L]]$exchange <- TRUE
  expect_error(bt_sampler_program(m, groups, sites), class = "bt_invalid_model")
  groups[[1L]]$coarse <- TRUE
  plan <- bt_sampler_program(m, groups, sites)
  expect_true(plan$sampler_plan_spec$groups[[1L]]$exchange)
  groups[[1L]]$exchange <- NA
  expect_error(bt_sampler_program(m, groups, sites), class = "bt_invalid_model")
  groups[[1L]]$coarse <- FALSE
  groups[[1L]]$exchange <- NULL

  m_custom <- bt_sampler_program(m, groups, sites, namespace = "CustomPkg")
  fit <- bt_fit(m_custom, chains = 1L, sample = 30L, adapt = 30L, burnin = 10L, seed = 2L, silent = TRUE)
  expect_true("CustomPkg::GatedSlice" %in% names(fit$execution$samplers))
  counts <- fit$execution$reports[[1L]]$workers[[1L]][[1L]][[1L]]
  expect_length(counts, 13L)
  expect_equal(counts[12:13], c(0, 0))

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
  # On macOS every chain is a separate run.
  recs <- do.call(c, fit_po$execution$reports[[1L]]$workers)
  ro_recs <- Filter(function(r) identical(r[[2L]], "FiniteReadout"), recs)
  expect_length(ro_recs, 2L)
  expect_equal(dim(ro_recs[[1L]][[3L]]), c(2L, 30L))
  expect_true(all(abs(ro_recs[[1L]][[3L]] - 0.5) < 1e-12))

  # Astra R2 P2.1: Prior-only FiniteReadout validates actual stochastic support
  m_po_norm <- bt_model("model { y ~ dnorm(mu, 1); z ~ dnorm(0, 1) }", list(y = 0.2),
                        list(mu = prior("normal", list(0, 1))), derived = c(z = "z"))
  m_po_norm_bad <- bt_sampler_program(
    m_po_norm,
    list(list(method = "FiniteReadout", nodes = "z", coarse = FALSE)),
    list(z = list(id = "z", node = "z", role = "branch", scale = 1, prior_probs = c(0.5, 0.5))),
    branches = 2L
  )
  expect_error(
    bt_fit(m_po_norm_bad, chains = 1L, sample = 5L, burnin = 0L, adapt = 0L, seed = 1L),
    "wrong support", class = "bt_engine_backend_error"
  )

  m_po_cat <- bt_model("model { y ~ dnorm(mu, 1); b ~ dcat(p[]) }", list(y = 0.2, p = c(1, 1, 1)),
                       list(mu = prior("normal", list(0, 1))), derived = c(b = "b"))
  m_po_cat_bad <- bt_sampler_program(
    m_po_cat,
    list(list(method = "FiniteReadout", nodes = "b", coarse = FALSE)),
    list(b = list(id = "b", node = "b", role = "branch", scale = 1, prior_probs = c(0.5, 0.5))),
    branches = 2L
  )
  expect_error(
    bt_fit(m_po_cat_bad, chains = 1L, sample = 5L, burnin = 0L, adapt = 0L, seed = 1L),
    "do not match node support", class = "bt_engine_backend_error"
  )
  m_po_cat_ok <- bt_sampler_program(
    m_po_cat,
    list(list(method = "FiniteReadout", nodes = "b", coarse = FALSE)),
    list(b = list(id = "b", node = "b", role = "branch", scale = 1, prior_probs = rep(1 / 3, 3))),
    branches = 3L
  )
  fit_po_cat <- bt_fit(m_po_cat_ok, chains = 1L, sample = 10L, burnin = 0L, adapt = 0L, seed = 1L)
  expect_identical(dim(fit_po_cat$execution$reports[[1L]]$workers[[1L]][[1L]][[3L]]), c(3L, 10L))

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

test_that("Stage B2 binds sampler plans to program/data and enforces FiniteReadout and working-chart invariants", {
  # P1.1: Reusing a sampler plan with changed data or program is rejected
  d <- bt_design(~ 1, data.frame(id = 1:4))
  m <- bt_regression(
    d,
    "for(i in 1:N){ prec[i] <- 4; y[i] ~ dnorm(eta[i], prec[i]) }",
    list(y = rep(-2, 4)),
    list(mu_intercept = prior("normal", list(0, 1)))
  )
  s_int <- m$sites[[1L]]
  gaussian <- list(
    ids = "mu_intercept", nodes = s_int$node, index = 1L,
    X = m$data$X, y = m$data$y, mean = 0, sd = 1,
    group = 0L, groups = character(0), fixed_offset = rep(0, 4L), offset = "0"
  )
  sites <- setNames(list(list(id = "mu_intercept", node = s_int$node, role = "intercept", scale = 1)), s_int$node)
  m_gj <- bt_sampler_program(m, list(list(method = "GaussianJoint", nodes = s_int$node, coarse = FALSE)),
                             sites, gaussian = gaussian)
  changed_data <- m_gj$data
  changed_data$y <- rep(2, 4)
  expect_error(
    bt_run(m_gj$program, changed_data, m_gj$monitor, chains = 1L, sample = 10L, burnin = 0L, adapt = 0L,
           seed = 1L, sampler_plan = m_gj$sampler_plan_spec),
    "does not match", class = "bt_engine_request_error"
  )
  changed_prog <- sub("dnorm\\(0, 1\\)", "dnorm(50, 1)", m_gj$program)
  expect_error(
    bt_run(changed_prog, m_gj$data, m_gj$monitor, chains = 1L, sample = 10L, burnin = 0L, adapt = 0L,
           seed = 1L, sampler_plan = m_gj$sampler_plan_spec),
    "does not match", class = "bt_engine_request_error"
  )

  # P1.2: Multi-target FiniteReadout is refused at both R declaration and native parse
  m_ro <- bt_model(
    "model { y ~ dnorm(a + b, 1) }", list(y = 0.2),
    list(a = prior("normal", list(0, 1)), b = prior("normal", list(0, 1))),
    nulls = list(a = prior("point", list(0)), b = prior("point", list(0)))
  )
  g1 <- unname(m_ro$gates[["a"]])
  g2 <- unname(m_ro$gates[["b"]])
  ro_sites <- list()
  ro_sites[[g1]] <- list(id = "a", node = g1, role = "indicator", scale = 1)
  ro_sites[[g2]] <- list(id = "b", node = g2, role = "indicator", scale = 1)
  expect_error(
    bt_sampler_program(m_ro, list(list(method = "FiniteReadout", nodes = c(g1, g2), coarse = FALSE)), ro_sites),
    "FiniteReadout requires exactly one", class = "bt_invalid_model"
  )

  # Bypassing R declaration directly into native parser also refuses multi-target FiniteReadout
  m_ro_one <- bt_sampler_program(m_ro, list(list(method = "FiniteReadout", nodes = g1, coarse = FALSE)), ro_sites[g1])
  bad_ro <- as.list.environment(m_ro_one, all.names = TRUE)
  e2 <- bad_ro$sampler_plan_spec$groups[[1L]]$entries[[1L]]
  e2$node <- g2
  e2$site_id <- 2L
  bad_ro$sampler_plan_spec$groups[[1L]]$entries[[2L]] <- e2
  expect_error(
    bt_fit(bt_record("bt_model", bad_ro), chains = 1L, sample = 5L, burnin = 0L, adapt = 0L, seed = 1L),
    "FiniteReadout requires exactly one", class = "bt_engine_backend_error"
  )

  # P3-f / P3.1: Out-of-support active level and closure in grid fail cleanly
  bad_act <- as.list.environment(m_ro_one, all.names = TRUE)
  bton_a <- Filter(function(s) identical(s$id, "a") && identical(s$active, 1L), m_ro$sites)[[1L]]$node
  s_a <- list()
  s_a[[bton_a]] <- list(id = "a", node = bton_a, role = "coefficient", gate = g1, active = 9L, scale = 1)
  m_bad_act <- bt_sampler_program(m_ro, list(list(method = "GatedSlice", nodes = bton_a, coarse = FALSE)), s_a)
  expect_error(
    bt_fit(m_bad_act, chains = 1L, sample = 5L, burnin = 0L, adapt = 5L, seed = 1L),
    "outside gate support", class = "bt_engine_backend_error"
  )
  bad_clos <- as.list.environment(m_ro_one, all.names = TRUE)
  bad_clos$sampler_plan_spec$groups[[1L]]$grid <- function() 1
  expect_error(
    bt_fit(bt_record("bt_model", bad_clos), chains = 1L, sample = 5L, burnin = 0L, adapt = 0L, seed = 1L),
    class = "bt_engine_backend_error"
  )
  bad_lvl <- as.list.environment(m_ro_one, all.names = TRUE)
  bad_lvl$sampler_plan_spec$groups[[1L]]$entries[[1L]]$levels <- -1L
  expect_error(
    bt_fit(bt_record("bt_model", bad_lvl), chains = 1L, sample = 5L, burnin = 0L, adapt = 0L, seed = 1L),
    "levels", class = "bt_engine_backend_error"
  )
})

test_that("Stage B2 preserves working predictor slices and permutes fixed-design rows reversibly", {
  # P1.3 & P1.4: Two-observation Gaussian spike-and-slab with analytic inclusion 0.7112346
  y <- c(0.7, -0.8)
  x_col <- c(1, -1)
  exact_p <- stats::plogis(-0.5 * log(9) + (4 * sum(y * x_col))^2 / 18)

  # P1.3: Matrix column slice pred[,2] (where pred[,1] == 0)
  m_slice <- bt_model(
    "model {
      for (i in 1:2) {
        pred[i, 1] <- 0
        pred[i, 2] <- b * X[i]
        y[i] ~ dnorm(pred[i, 2], 4)
      }
    }",
    list(y = y, X = x_col),
    list(b = prior("normal", list(0, 1))),
    nulls = list(b = prior("point", list(0)))
  )
  g <- unname(m_slice$gates[["b"]])
  s_on <- Filter(function(s) identical(s$id, "b") && identical(s$active, 1L), m_slice$sites)[[1L]]$node
  sites_sl <- list()
  sites_sl[[s_on]] <- list(id = "b", node = s_on, role = "coefficient", gate = g, active = 1L,
                           scale = 1, transport = c(0, 1, 1))
  sites_sl[[g]] <- list(id = "b", node = g, role = "indicator", scale = 1,
                        working = list(y = y, X = matrix(x_col, 2, 1), weight = c(1, 1),
                                       blocks = list(1:2), covariance = diag(0.25, 2),
                                       predictor = "pred[,2]"))
  m_sl_plan <- bt_sampler_program(m_slice, list(list(method = "LocationBlock", nodes = c(s_on, g), coarse = FALSE)),
                                  sites_sl)
  expect_identical(m_sl_plan$sampler_plan_spec$groups[[1L]]$entries[[2L]]$working$predictor, "pred[,2]")
  fit_sl <- bt_fit(m_sl_plan, chains = 2L, sample = 2000L, burnin = 200L, adapt = 200L, seed = 41L)
  expect_lt(abs(mean(fit_sl$events[, "b"]) - exact_p), 0.03)

  # P1.4: Fixed-design predictor with reversed row block permutation c(2L, 1L)
  sites_fd <- sites_sl
  sites_fd[[g]]$working <- list(
    y = y, X = matrix(x_col, 2, 1), weight = c(1, 1),
    blocks = list(c(2L, 1L)), covariance = diag(0.25, 2),
    fixed_design = list(X = matrix(x_col, 2, 1),
                        terms = list(list(is_fixed = FALSE, node = unname(m_slice$bindings[["b"]]))))
  )
  m_fd_plan <- bt_sampler_program(m_slice, list(list(method = "LocationBlock", nodes = c(s_on, g), coarse = FALSE)),
                                  sites_fd)
  fit_fd <- bt_fit(m_fd_plan, chains = 2L, sample = 2000L, burnin = 200L, adapt = 200L, seed = 42L)
  expect_lt(abs(mean(fit_fd$events[, "b"]) - exact_p), 0.03)
})

test_that("Stage B2 splits generic automatic factor blocks with prior-only members cleanly", {
  # P2.3: x is observed; v contributes only to derived quantity z <- x + v
  m <- bt_model(
    "model { y ~ dnorm(x, 4); z <- x + v }",
    list(y = 0.5),
    list(x = prior("normal", list(0, 1)), v = prior("normal", list(0, 1))),
    groups = c("grp", "grp"),
    nulls = list(x = prior("point", list(0)), v = prior("point", list(0))),
    derived = c(z = "z")
  )
  for (gated in c(FALSE, TRUE)) {
    fit <- bt_fit(m, samplers = list(blocks = TRUE, gates = gated),
                  chains = 1L, sample = 60L, burnin = 20L, adapt = 40L, seed = 51L)
    expect_true(all(is.finite(as.matrix(fit$population))))
    expect_true("BayesTools::FactorSlice" %in% names(fit$execution$samplers))
  }
})

test_that("Stage B2 matches monitor grammar, preserves error classes of parallel chains, and tests handle lifecycle", {
  program <- "model {
    for (i in 1:3) { x[i] ~ dnorm(0, 1); y[i] ~ dnorm(x[i], 1) }
    for (r in 1:2) { for (c in 1:2) { M[r, c] <- x[r] + c } }
  }"
  inputs <- list(y = c(0.1, 0.2, 0.3))
  empty_plan <- list(version = 2L, groups = list())

  # P2.4 & R2 P2.2: Monitor subset grammar parity (including zero-padded indices)
  r_lit <- bt_run(program, inputs, c("x[2L]", "M[1,1:2]"),
                  chains = 1L, sample = 10L, burnin = 0L, adapt = 0L,
                  seed = 61L, sampler_plan = empty_plan)
  expect_setequal(colnames(r_lit$chains[[1L]]), c("x[2]", "M[1,1]", "M[1,2]"))
  r_pad1 <- bt_run(program, inputs, "x[02]", chains = 1L, sample = 10L, burnin = 0L, adapt = 0L,
                   seed = 61L, sampler_plan = empty_plan)
  expect_identical(colnames(r_pad1$chains[[1L]]), "x[2]")
  r_pad2 <- bt_run(program, inputs, "x[01:03]", chains = 1L, sample = 10L, burnin = 0L, adapt = 0L,
                   seed = 61L, sampler_plan = empty_plan)
  expect_identical(colnames(r_pad2$chains[[1L]]), c("x[1]", "x[2]", "x[3]"))
  for (bad_mon in c("x[2,]", "x[2:]", "x[]", "x[1.9]", "x[1 2]", "x[,2]", "x[0]", "x[00]", "x[99999999999]")) {
    expect_error(
      bt_run(program, inputs, bad_mon, chains = 1L, sample = 5L, burnin = 0L, adapt = 0L,
             seed = 61L, sampler_plan = empty_plan),
      class = "bt_engine_monitor_error"
    )
  }

  # P2.5: parallel chains preserve bt_engine_*_error classes
  expect_error(
    bt_run(program, inputs, "no_such_mon", chains = 2L, cores = 2L, sample = 5L, burnin = 0L, adapt = 0L,
           seed = 62L, sampler_plan = empty_plan),
    "no_such_mon", class = "bt_engine_monitor_error"
  )
  expect_error(
    bt_run(program, c(inputs, list(unused_var = 1)), "x[1]", chains = 2L, cores = 2L, sample = 5L,
           burnin = 0L, adapt = 0L, seed = 62L, sampler_plan = empty_plan),
    "unused_var", class = "bt_engine_backend_error"
  )

  # Fable P2-3 & P3-a: Handle lifecycle (double close, use after close, GC), silent = FALSE, discard_previous
  pf <- tempfile(fileext = ".bug")
  on.exit(unlink(pf), add = TRUE)
  writeLines(program, pf)
  s1 <- .Call(BayesTools:::C_bt_jags_open, pf, inputs, list(list(.RNG.seed = 1L)), "base::Super-Duper", empty_plan)
  expect_null(.Call(BayesTools:::C_bt_jags_close, s1$handle))
  expect_null(.Call(BayesTools:::C_bt_jags_close, s1$handle))
  expect_error(.Call(BayesTools:::C_bt_jags_update, list(s1$handle), 1L, 1L), "closed")
  for (k in 1:5) {
    tmp_s <- .Call(BayesTools:::C_bt_jags_open, pf, inputs, list(list(.RNG.seed = k)), "base::Super-Duper", empty_plan)
    rm(tmp_s)
  }
  gc()

  # silent = FALSE prints JAGS compilation output and progress bars
  loud_out <- capture.output(
    bt_run(program, inputs, "x[1]", chains = 1L, sample = 10L, burnin = 5L, adapt = 5L,
           seed = 63L, silent = FALSE, sampler_plan = empty_plan)
  )
  expect_true(any(grepl("Compiling model graph|Sampling", loud_out)))

  # discard_previous = TRUE on a planned fit retains one report block
  m_dp <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = 0.2), list(mu = prior("normal", list(0, 1))),
                   nulls = list(mu = prior("point", list(0))))
  f_dp <- bt_fit(m_dp, samplers = list(gates = TRUE), chains = 2L, sample = 20L, burnin = 5L, adapt = 20L, seed = 64L)
  f_dp2 <- bt_refit(f_dp, sample = 15L, discard_previous = TRUE)
  expect_identical(f_dp2$execution$sample, 15L)
  expect_length(f_dp2$execution$reports, 1L)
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
