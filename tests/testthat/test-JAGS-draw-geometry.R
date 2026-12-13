skip_if_not_test_profile("unit")

test_that("draw geometry records exact chain-major MCMC timing", {

  chains <- coda::mcmc.list(
    coda::mcmc(matrix(1:6, nrow = 3, dimnames = list(NULL, c("theta", "private"))),
               start = 11, thin = 2),
    coda::mcmc(matrix(7:12, nrow = 3, dimnames = list(NULL, c("theta", "private"))),
               start = 11, thin = 2)
  )
  geometry <- .bt_draw_geometry_from_chains(chains)

  expect_s3_class(geometry, "BayesTools_draw_geometry")
  expect_identical(geometry$schema_version, 1L)
  expect_identical(geometry$total_draws, 6L)
  expect_identical(geometry$chain_order, 1:2)
  expect_identical(geometry$chains$iterations, c(3L, 3L))
  expect_identical(geometry$chains$start, c(11L, 11L))
  expect_identical(geometry$chains$end, c(15L, 15L))
  expect_identical(geometry$chains$thin, c(2L, 2L))
  expect_identical(geometry$chains$draw_start, c(1L, 4L))
  expect_identical(geometry$chains$draw_end, c(3L, 6L))

  malformed <- geometry
  malformed$chains$end[1L] <- 16L
  expect_error(
    .bt_validate_draw_geometry(malformed),
    "Refit the model",
    class = "BayesTools_refit_required"
  )
})

test_that("coordinate materialization adds fixed values and removes internals", {

  chains <- coda::mcmc.list(
    coda::mcmc(
      matrix(c(1, 0, 2, 0, 3, 0), ncol = 2, byrow = TRUE,
             dimnames = list(NULL, c("theta", .bt_backend_anchor_name))),
      start = 5,
      thin = 3
    ),
    coda::mcmc(
      matrix(c(4, 0, 5, 0, 6, 0), ncol = 2, byrow = TRUE,
             dimnames = list(NULL, c("theta", .bt_backend_anchor_name))),
      start = 5,
      thin = 3
    )
  )
  fit <- test_fit_from_chains(chains)
  attr(fit, "prior_list") <- list(
    theta = prior("normal", list(0, 1)),
    fixed = prior("point", list(-4)),
    fixed_two = prior("point", list(7))
  )
  attr(fit, "backend_anchor") <- .bt_backend_anchor_name
  attr(fit, "parameter_map") <- .bt_build_parameter_map(
    columns = colnames(chains[[1L]]),
    prior_list = attr(fit, "prior_list"),
    backend_anchor = .bt_backend_anchor_name
  )
  attr(fit, "draw_geometry") <- .bt_draw_geometry_from_chains(chains)
  fit <- .bt_attach_fit_contract(fit)

  materialized <- JAGS_materialize_draws(fit)
  expect_s3_class(materialized, "mcmc.list")
  expect_identical(colnames(materialized[[1L]]), c("theta", "fixed", "fixed_two"))
  expect_identical(as.numeric(materialized[[1L]][, "fixed"]), rep(-4, 3))
  expect_identical(as.numeric(materialized[[2L]][, "fixed_two"]), rep(7, 3))
  expect_identical(attr(materialized[[1L]], "mcpar"), c(5, 11, 3))
  expect_false(.bt_backend_anchor_name %in% colnames(materialized[[1L]]))

  fixed_only <- JAGS_materialize_draws(fit, "fixed")
  expect_identical(dim(fixed_only[[1L]]), c(3L, 1L))
  expect_identical(as.numeric(fixed_only[[2L]][, 1L]), rep(-4, 3))

  reordered <- JAGS_materialize_draws(fit, c("fixed_two", "theta", "fixed"))
  expect_equal(
    as.matrix(reordered[[2L]]),
    cbind(fixed_two = rep(7, 3), theta = 4:6, fixed = rep(-4, 3))
  )
})

test_that("an internal coordinate request names the coordinate", {

  chains <- coda::mcmc.list(coda::mcmc(
    matrix(c(1, 0, 2, 0, 3, 0), ncol = 2, byrow = TRUE,
           dimnames = list(NULL, c("theta", .bt_backend_anchor_name)))
  ))
  fit <- test_fit_from_chains(chains)
  attr(fit, "prior_list") <- list(theta = prior("normal", list(0, 1)))
  attr(fit, "backend_anchor") <- .bt_backend_anchor_name
  attr(fit, "parameter_map") <- .bt_build_parameter_map(
    columns = colnames(chains[[1L]]),
    prior_list = attr(fit, "prior_list"),
    backend_anchor = .bt_backend_anchor_name
  )
  attr(fit, "draw_geometry") <- .bt_draw_geometry_from_chains(chains)
  fit <- .bt_attach_fit_contract(fit)

  expect_error(
    JAGS_materialize_draws(fit, .bt_backend_anchor_name),
    paste0("Requested parameter coordinate '", .bt_backend_anchor_name, "' is unavailable or internal."),
    fixed = TRUE
  )
  expect_identical(
    colnames(JAGS_materialize_draws(fit, .bt_backend_anchor_name, include_internal = TRUE)[[1L]]),
    .bt_backend_anchor_name
  )
})

test_that("replacement draws refresh fitted draw geometry", {

  original <- coda::mcmc.list(coda::mcmc(
    matrix(1:6, ncol = 1L, dimnames = list(NULL, "theta"))
  ))
  fit <- structure(
    list(mcmc = original),
    class = "BayesTools_fit"
  )
  attr(fit, "parameter_map") <- .bt_build_parameter_map(columns = "theta")
  attr(fit, "draw_geometry") <- .bt_draw_geometry_from_chains(original)
  fit$sample <- nrow(original[[1L]])
  fit$end_state <- vector("list", length(original))
  fit <- .bt_seal_source(.bt_attach_fit_contract(fit))
  replacement <- coda::mcmc.list(coda::mcmc(
    matrix(1:4, ncol = 1L, dimnames = list(NULL, "theta"))
  ))

  replaced <- JAGS_with_draws(fit, replacement)

  expect_equal(nrow(replaced[["mcmc"]][[1L]]), 4L)
  expect_equal(JAGS_draw_geometry(replaced)$total_draws, 4L)
  expect_equal(nrow(coda::as.mcmc.list(fit)[[1L]]), 6L)
})

test_that("zero-public materialization retains chain and iteration dimensions", {

  chains <- coda::mcmc.list(coda::mcmc(
    matrix(0, nrow = 4, ncol = 1,
           dimnames = list(NULL, .bt_backend_anchor_name)),
    start = 2,
    thin = 2
  ))
  fit <- test_fit_from_chains(chains)
  attr(fit, "backend_anchor") <- .bt_backend_anchor_name
  attr(fit, "parameter_map") <- .bt_build_parameter_map(
    columns = .bt_backend_anchor_name,
    backend_anchor = .bt_backend_anchor_name
  )
  attr(fit, "draw_geometry") <- .bt_draw_geometry_from_chains(chains)
  fit <- .bt_attach_fit_contract(fit)

  materialized <- JAGS_materialize_draws(fit)
  expect_identical(length(materialized), 1L)
  expect_identical(dim(materialized[[1L]]), c(4L, 0L))
  expect_identical(attr(materialized[[1L]], "mcpar"), c(2, 8, 2))
})

test_that("private backend anchor is inserted only for an empty monitor set", {

  anchored <- .bt_add_backend_anchor(
    "model { theta <- 0 }",
    data = list(),
    prior_list = list(),
    add_parameters = character(),
    monitor = ""
  )
  expect_identical(anchored$backend_anchor, .bt_backend_anchor_name)
  expect_identical(anchored$monitor, .bt_backend_anchor_name)
  expect_match(anchored$model_syntax, .bt_backend_anchor_name, fixed = TRUE)

  ordinary <- .bt_add_backend_anchor(
    "model { theta <- 0 }",
    data = list(),
    prior_list = list(),
    add_parameters = "theta",
    monitor = "theta"
  )
  expect_null(ordinary$backend_anchor)
  expect_identical(ordinary$model_syntax, "model { theta <- 0 }")

  expect_error(
    .bt_add_backend_anchor(
      paste0("model { ", .bt_backend_anchor_name, " <- 1 }"),
      data = list(), prior_list = list(), add_parameters = character(), monitor = ""
    ),
    "reserved BayesTools backend node"
  )
})

test_that("the coda methods of a fit select variables with 'vars'", {

  columns <- c("mu_intercept", "mu_x", "mu_x__xXx__z", "beta[1]", "beta[2]", "beta[3]", "sigma")
  chain <- function(offset) coda::mcmc(matrix(seq_len(3L * length(columns)) + offset, nrow = 3L,
    dimnames = list(NULL, columns)), start = 11, thin = 2)
  fit <- test_fit_from_chains(coda::mcmc.list(chain(0), chain(100)))
  selected <- function(...) coda::varnames(coda::as.mcmc.list(fit, ...))

  # all variables by default, NA, NULL or an empty selection, as for the
  # runjags fits of 0.4.0; other arguments of those methods are ignored
  expect_identical(selected(), columns)
  expect_identical(selected(vars = NA), columns)
  expect_identical(selected(vars = NULL), columns)
  expect_identical(selected(vars = character()), columns)
  expect_identical(selected(vars = NA_character_), columns)
  expect_identical(selected("sigma", add.mutate = FALSE), "sigma")
  expect_identical(colnames(coda::as.mcmc(fit, "sigma", add.mutate = FALSE)), "sigma")
  # a name selects every name that contains it; '^' and '$' anchor it
  expect_identical(selected(vars = "mu_x"), c("mu_x", "mu_x__xXx__z"))
  expect_identical(selected(vars = "mu_x$"), "mu_x")
  expect_identical(selected(vars = "^mu"), c("mu_intercept", "mu_x", "mu_x__xXx__z"))
  expect_identical(selected("sigma"), "sigma")
  # a quoted name selects exactly, a vector name all its elements
  expect_identical(selected(vars = "'mu_x'"), "mu_x")
  expect_identical(selected(vars = "\"beta\""), c("beta[1]", "beta[2]", "beta[3]"))
  # index ranges expand, and the order follows the selectors
  expect_identical(selected(vars = c("sigma", "beta[2:3]")), c("sigma", "beta[2]", "beta[3]"))
  # a logical vector selects by position; a missing value counts as FALSE
  expect_identical(selected(vars = columns == "sigma"), "sigma")
  expect_warning(
    expect_identical(selected(vars = c(NA, columns[-1L] == "sigma")), "sigma"),
    "Missing values in a logical 'vars' are taken as FALSE.", fixed = TRUE
  )
  # a blank name selects nothing
  expect_identical(selected(vars = c("", "sigma")), "sigma")

  # the chains keep their timing and values
  chains <- coda::as.mcmc.list(fit, vars = "mu_x$")
  expect_identical(lapply(chains, attr, "mcpar"), lapply(coda::as.mcmc.list(fit), attr, "mcpar"))
  expect_identical(lapply(chains, as.vector), lapply(coda::as.mcmc.list(fit), function(chain) as.vector(chain[, "mu_x"])))
  # the pooled draws select the same variables
  pooled <- coda::as.mcmc(fit, vars = c("sigma", "'mu_x'"))
  expect_identical(colnames(pooled), c("sigma", "mu_x"))
  expect_identical(as.vector(pooled[, "mu_x"]), c(as.vector(coda::as.mcmc.list(fit)[[1L]][, "mu_x"]), as.vector(coda::as.mcmc.list(fit)[[2L]][, "mu_x"])))

  # unmatched and malformed selectors are refused
  for(coerce in list(coda::as.mcmc.list, coda::as.mcmc)){
    expect_error(coerce(fit, vars = c("mu_x", "absent_variable", "'mu'")),
      "No monitored variable matches the 'vars' element(s): 'absent_variable', ''mu''.", fixed = TRUE)
    expect_error(coerce(fit, vars = TRUE),
      "A logical 'vars' must have one element per monitored variable (7).", fixed = TRUE)
    expect_error(coerce(fit, vars = rep(FALSE, length(columns))),
      "'vars' selects no monitored variable.", fixed = TRUE)
    expect_error(suppressWarnings(coerce(fit, vars = rep(NA, length(columns)))),
      "'vars' selects no monitored variable.", fixed = TRUE)
    expect_error(coerce(fit, vars = 1),
      "'vars' must be NA, NULL, a logical vector, or a character vector of variable names.", fixed = TRUE)
    expect_error(coerce(fit, vars = "beta[1"),
      "The 'vars' element(s) 'beta[1' have an unmatched bracket.", fixed = TRUE)
  }
})
