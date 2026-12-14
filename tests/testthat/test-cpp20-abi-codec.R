test_that("BayesTools exposes versioned C ABI v1 metadata", {
  info <- .Call(BayesTools:::C_bt_abi_info)
  expect_identical(info$version, 1L)
  expect_true(is.integer(info$struct_size) && info$struct_size >= 56L)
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

test_that("Stage A sampler codec rejects corrupted version and tag declarations", {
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

  # Corrupt codec version from 1 -> 99
  bad_fields <- as.list.environment(m_marked, all.names = TRUE)
  bad_fields$data$rmControl1[1L] <- 99
  m_bad_ver <- bt_record("bt_model", bad_fields)
  expect_error(bt_fit(m_bad_ver, chains = 1L, sample = 10L, adapt = 10L, burnin = 5L, seed = 4L, silent = TRUE))

  # Corrupt payload tag (GaussianCoef on GatedSlice)
  bad_tag <- as.list.environment(m_marked, all.names = TRUE)
  bad_tag$data$rmControl1[9L] <- 1
  m_bad_tag <- bt_record("bt_model", bad_tag)
  expect_error(bt_fit(m_bad_tag, chains = 1L, sample = 10L, adapt = 10L, burnin = 5L, seed = 5L, silent = TRUE))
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
