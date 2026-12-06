skip_if_not_test_profile("unit")

.point_replay_carrier <- function(location = expression(2 * theta),
                                  draws = cbind(theta = c(.25, .75), mu_x = c(.5, 1.5)),
                                  parents = list(theta = prior("normal", list(0, 1))),
                                  model_data = NULL){
  attr(draws, "prior_list") <- parents
  JAGS_formula_draws(draws, ~ x, "mu", data.frame(x = c(-2, -1, 1, 2)),
    list(intercept = prior("point", list(0)), x = prior("point", list(location = location))),
    model_data = model_data)
}

.point_replay_fit <- function(carrier){
  fit <- test_fit_from_chains(coda::mcmc.list(coda::mcmc(as.matrix(carrier))))
  for(name in c("prior_list", "formula_design", "formula_scale")) attr(fit, name) <- attr(carrier, name)
  fit <- .bt_attach_parameter_map(fit)
  fit <- .bt_attach_draw_geometry(fit)
  .bt_attach_fit_contract(fit)
}

# The value of a JAGS text for the parents in 'envir': R evaluates the text with
# each numeric constant replaced by the hexadecimal literal of the double JAGS
# reads from it (.JAGS_read_number()), which R's parser reads exactly.
.point_replay_jags_value <- function(text, envir){
  constants <- gregexpr("[0-9]+(\\.[0-9]*)?(e[-+]?[0-9]+)?", text)
  regmatches(text, constants) <- list(sprintf("%a", .JAGS_read_number(regmatches(text, constants)[[1L]])))
  eval(parse(text = text)[[1L]], envir)
}

# The text BayesTools writes into the JAGS model for a point location.
.point_replay_jags_text <- function(location){
  .prior_expression_to_character(prior("point", list(location = location)))$parameters$location
}

# A carrier whose owner is stored as BayesTools 0.5.0 stored it (version 1):
# the spec of each point holds the deparse() label of its location and R's
# parse of that label.
.point_replay_version_1 <- function(carrier){
  design <- attr(carrier, "formula_design")
  owner <- design$mu$point_expression_owner
  owner$version <- 1L
  for(name in names(owner$points)){
    if(is.null(owner$points[[name]]$spec)) next
    label <- paste(deparse(owner$points[[name]]$location), collapse = " ")
    owner$points[[name]]$spec$label <- label
    owner$points[[name]]$spec$parsed <- parse(text = label)[[1L]]
  }
  design$mu$point_expression_owner <- owner
  attr(carrier, "formula_design") <- design
  carrier
}

.point_replay_coefficient <- function(carrier){
  as.vector(JAGS_predict_formula(carrier, "mu", data = data.frame(x = 1), formula_target = "fixed")$value)
}

.point_replay_owner_reason <- function(carrier){
  tryCatch(JAGS_evaluate_formula(carrier, parameter = "mu"), error = identity)$reason
}

test_that("point coefficients prefer valid monitors and replay declared parents when absent", {
  monitored <- .point_replay_carrier()
  expect_equal(unname(JAGS_evaluate_formula(monitored, parameter = "mu")), outer(c(-2, -1, 1, 2), c(.5, 1.5)))
  parent_only <- .point_replay_carrier(draws = cbind(theta = c(.25, .75)))
  expect_equal(JAGS_evaluate_formula(parent_only, parameter = "mu"), JAGS_evaluate_formula(monitored, parameter = "mu"))
  monitor_only <- .point_replay_carrier(draws = cbind(mu_x = c(.5, 1.5)))
  expect_equal(JAGS_evaluate_formula(monitor_only, parameter = "mu"), JAGS_evaluate_formula(monitored, parameter = "mu"))
  fit <- .point_replay_fit(monitored)
  stale <- cbind(theta = c(1, 2), mu_x = c(.5, 1.5), "mu[1]" = 99, "mu[2]" = 99, "mu[3]" = 99, "mu[4]" = 99)
  expect_equal(as.vector(JAGS_evaluate_formula(fit, parameter = "mu")), as.vector(JAGS_evaluate_formula(monitored, parameter = "mu")))
  rebuilt <- JAGS_evaluate_deterministic(fit, stale, nodes = c("mu_x", "mu"))
  expect_equal(as.numeric(rebuilt[, "mu_x"]), c(2, 4))
  expect_equal(unname(rebuilt[, paste0("mu[", 1:4, "]")]), outer(c(2, 4), c(-2, -1, 1, 2)))
  expect_equal(unname(JAGS_evaluate_deterministic(fit, as.matrix(monitor_only), nodes = "mu")), outer(c(.5, 1.5), c(-2, -1, 1, 2)))
  expect_error(JAGS_evaluate_deterministic(fit, as.matrix(monitor_only), nodes = "mu_x"), class = "BayesTools_formula_point_unavailable")
  table <- JAGS_deterministic_nodes(fit)
  expect_identical(table$dependencies[[match("mu_x", table$node)]], "theta")
  expect_true("mu_x" %in% table$dependencies[[match("mu", table$node)]])
  expect_identical(parameter_coordinates(fit)$convergence_role[parameter_coordinates(fit)$coordinate_name == "mu_x"], "derived")
})

test_that("point replay owns scalar data and array dimensions independently of prediction rows", {
  parents <- list(theta = prior("point", list(2)), delta = prior("point", list(location = expression(theta + 1))))
  carrier <- .point_replay_carrier(expression(delta * model_x[2] + A[2, 1]),
    draws = cbind(unrelated = c(1, 2)), parents = parents,
    model_data = list(model_x = c(7, 11, 13), A = matrix(1:6, 3, 2)))
  expected <- matrix(c(-2, -1, 1, 2) * 35, 4, 2)
  expect_equal(unname(JAGS_evaluate_formula(carrier, parameter = "mu")), expected)
  expect_equal(unname(JAGS_predict_formula(carrier, "mu", data = data.frame(x = c(3, 3, -1)), formula_target = "fixed")$value), matrix(c(105, 105, -35), 3, 2))
  expect_identical(dim(attr(carrier, "formula_design")$mu$point_expression_owner$data$A), c(3L, 2L))
  serialized <- unserialize(serialize(carrier, NULL))
  expect_identical(JAGS_evaluate_formula(serialized, parameter = "mu"), JAGS_evaluate_formula(carrier, parameter = "mu"))
  constant <- .point_replay_carrier(expression(2), cbind(unrelated = 1:2), parents = list())
  expect_equal(unname(JAGS_evaluate_formula(constant, parameter = "mu")), matrix(c(-4, -2, 2, 4), 4, 2))
  fixed <- .point_replay_fit(.point_replay_carrier(expression(2), cbind(mu_x = c(2, 2)), parents = list()))
  expect_identical(parameter_coordinates(fixed)$convergence_role[parameter_coordinates(fixed)$coordinate_name == "mu_x"], "derived")
  indexed <- .point_replay_carrier(expression(theta[2] + delta[2]),
    cbind("theta[2]" = c(2, 4)), parents = list(theta = prior("mnormal", list(mean = 0, sd = 1, K = 3)),
      delta = prior_factor_levels(prior_factor("point", list(2), contrast = "treatment"), 3)))
  expect_equal(unname(JAGS_evaluate_formula(indexed, parameter = "mu")), outer(c(-2, -1, 1, 2), c(4, 6)))
})

test_that("point source, syntax, shape, cycle, and owner refusals remain distinct", {
  missing <- .point_replay_carrier(draws = cbind(unrelated = 1:2))
  condition <- tryCatch(JAGS_evaluate_formula(missing, parameter = "mu"), error = identity)
  expect_s3_class(condition, "BayesTools_formula_point_unavailable")
  expect_identical(condition$reason, "missing_point_parent")
  for(location in list(expression(sin(theta)), expression(theta[i]))){
    monitored <- .point_replay_carrier(location)
    expect_equal(unname(JAGS_evaluate_formula(monitored, parameter = "mu")), outer(c(-2, -1, 1, 2), c(.5, 1.5)))
    fit <- .point_replay_fit(monitored)
    expect_equal(unname(JAGS_evaluate_deterministic(fit, as.matrix(monitored), nodes = "mu")), outer(c(.5, 1.5), c(-2, -1, 1, 2)))
    expect_error(JAGS_evaluate_deterministic(fit, as.matrix(monitored), nodes = "mu_x"), class = "BayesTools_formula_point_unavailable")
    unmonitored <- .point_replay_carrier(location, cbind(theta = c(.25, .75)))
    expect_error(JAGS_evaluate_formula(unmonitored, parameter = "mu"), class = "BayesTools_formula_point_unavailable")
  }
  unresolved <- .point_replay_carrier(expression(syntax_parent), cbind(unrelated = 1:2))
  condition <- tryCatch(JAGS_evaluate_formula(unresolved, parameter = "mu"), error = identity)
  expect_identical(condition$reason, "unresolved_point_parent")
  cycle <- .point_replay_carrier(expression(delta), cbind(unrelated = 1:2),
    list(delta = prior("point", list(location = expression(mu_x)))))
  condition <- tryCatch(JAGS_evaluate_formula(cycle, parameter = "mu"), error = identity)
  expect_identical(condition$reason, "cyclic_point_parent")
  for(location in list(expression(model_x), expression(model_x[0]), expression(model_x[1.5]), expression(model_x[4]), expression(sqrt(-1)))){
    carrier <- .point_replay_carrier(location, cbind(unrelated = 1:2), parents = list(), model_data = list(model_x = 1:3))
    expect_error(suppressWarnings(JAGS_evaluate_formula(carrier, parameter = "mu")), class = "BayesTools_formula_point_unavailable")
  }
  broken <- .point_replay_carrier()
  design <- attr(broken, "formula_design")
  design$mu$point_expression_owner <- NULL
  attr(broken, "formula_design") <- design
  expect_error(JAGS_evaluate_formula(broken, parameter = "mu"), class = "BayesTools_refit_required")
  expect_error(.point_replay_carrier(expression(theta), model_data = list(theta = 3)), class = "BayesTools_formula_point_unavailable")
  expect_error(.point_replay_carrier(expression(1, 2)), class = "BayesTools_formula_point_unavailable")
  unsafe <- .point_replay_carrier()
  design <- attr(unsafe, "formula_design")
  design$mu$point_expression_owner$points$mu_x$spec$parsed <- quote(system("forbidden"))
  attr(unsafe, "formula_design") <- design
  expect_error(JAGS_evaluate_formula(unsafe, parameter = "mu"), class = "BayesTools_formula_point_unavailable")
  expect_error(.bt_JAGS_bridge_compile_parameter_values(prior("point", list(location = expression(theta))), "mu_x"), class = "BayesTools_formula_point_unavailable")
  expect_error(JAGS_bridgesampling_posterior(cbind(mu_x = 1:20), list(mu_x = prior("point", list(location = expression(theta))))), "expression")
})

test_that("an expression-point multiplier is retained in the owner and replayed like a coefficient", {
  x <- c(-2, -1, 1, 2)
  scaled <- prior("normal", list(0, 1))
  attr(scaled, "multiply_by") <- "sigma"
  multiplier_carrier <- function(sigma, with_column){
    draws <- cbind(mu_intercept = c(.1, .2), mu_x = c(.5, -.5), theta = c(1, 3))
    if(with_column) draws <- cbind(draws, sigma = 2 * draws[, "theta"])
    attr(draws, "prior_list") <- list(theta = prior("normal", list(0, 1)), sigma = sigma)
    JAGS_formula_draws(draws, ~ 1 + x, "mu", data.frame(x = x),
      list(intercept = prior("normal", list(0, 1)), x = scaled))
  }
  expected <- function(x_new) vapply(1:2, function(draw){
    c(.1, .2)[draw] + 2 * c(1, 3)[draw] * c(.5, -.5)[draw] * x_new
  }, numeric(length(x_new)))
  for(with_column in c(TRUE, FALSE)){
    carrier <- multiplier_carrier(prior("point", list(location = expression(2 * theta))), with_column)
    owner <- attr(carrier, "formula_design")$mu$point_expression_owner
    expect_identical(owner$targets, "sigma")
    expect_identical(names(owner$points), "sigma")
    expect_identical(owner$points$sigma$parameter_dependencies, "theta")
    expect_equal(unname(JAGS_evaluate_formula(carrier, parameter = "mu")), expected(x))
    predicted <- JAGS_predict_formula(carrier, "mu", data = data.frame(x = c(1, 2)), formula_target = "fixed")
    expect_equal(unname(predicted$value), expected(c(1, 2)))
    fit <- .point_replay_fit(carrier)
    table <- JAGS_deterministic_nodes(fit)
    row <- match("sigma", table$node)
    expect_false(is.na(row))
    expect_identical(table$family[[row]], "point_expression")
    expect_identical(table$dependencies[[row]], "theta")
    expect_true("sigma" %in% table$dependencies[[match("mu", table$node)]])
  }
  # a numeric point multiplier needs no owner
  numeric_multiplier <- multiplier_carrier(prior("point", list(4)), FALSE)
  expect_null(attr(numeric_multiplier, "formula_design")$mu$point_expression_owner)
  # an expression multiplier that the owner lost still asks for a refit
  carrier <- multiplier_carrier(prior("point", list(location = expression(2 * theta))), FALSE)
  design <- attr(carrier, "formula_design")
  design$mu$point_expression_owner <- NULL
  attr(carrier, "formula_design") <- design
  expect_error(JAGS_evaluate_formula(carrier, parameter = "mu"), class = "BayesTools_refit_required")
})

test_that("an expression point replays the text written into JAGS with the constants JAGS reads", {
  theta <- c(-1.3, 0.25, 2.1220703125, 7.77)
  envir <- list(theta = theta)
  # the declared constants are the doubles JAGS reads from the written text
  exact <- list(
    list(location = expression(0.1234567890123456789 * theta), value = 0.1234567890123456789 * theta),
    list(location = expression((1.0000000000000002 - 1) * 1e16 * theta), value = (1.0000000000000002 - 1) * 1e16 * theta),
    list(location = expression(2L * theta), value = 2 * theta),
    list(location = expression(-0.1234567890123456789 * theta), value = -0.1234567890123456789 * theta)
  )
  # constructed calls: a negative and a 17-digit constant, and a negative base
  # whose deparse() text ('-2^2') means another value than the call
  constructed <- list(
    as.expression(bquote(.(-0.1234567890123456789) * theta)),
    as.expression(bquote(.(0.1 + 0.2) * theta)),
    as.expression(call("*", call("^", -2, 2), quote(theta)))
  )
  cases <- c(exact, lapply(constructed, function(location) list(location = location, value = NULL)))
  for(case in cases){
    text <- .point_replay_jags_text(case$location)
    expected <- .point_replay_jags_value(text, envir)
    if(!is.null(case$value)) expect_identical(expected, case$value)
    replayed <- .point_replay_carrier(case$location, cbind(theta = theta))
    owner <- attr(replayed, "formula_design")$mu$point_expression_owner
    expect_identical(owner$version, 2L)
    expect_identical(owner$points$mu_x$spec$label, text)
    expect_identical(.point_replay_coefficient(replayed), expected)
    monitored <- .point_replay_carrier(case$location, cbind(theta = theta, mu_x = expected))
    expect_identical(JAGS_evaluate_formula(replayed, parameter = "mu"), JAGS_evaluate_formula(monitored, parameter = "mu"))
    # the point_expression deterministic node of a fit replays the same values
    fit <- .point_replay_fit(monitored)
    expect_identical(unname(JAGS_evaluate_deterministic(fit, cbind(theta = theta), nodes = "mu_x")[, "mu_x"]), expected)
  }
  expect_identical(.point_replay_jags_text(constructed[[3L]]), "(-2)^2 * theta")
  expect_identical(.point_replay_coefficient(.point_replay_carrier(constructed[[3L]], cbind(theta = theta))), 4 * theta)
})

test_that("owners of fits saved by BayesTools 0.5.0 replay their deparse() text as JAGS read it", {
  theta <- c(-1.3, 0.25, 2.1220703125, 7.77)
  carrier <- function(location) .point_replay_carrier(location, cbind(theta = theta))
  long <- .point_replay_version_1(carrier(expression(0.1234567890123456789 * theta)))
  expect_identical(attr(long, "formula_design")$mu$point_expression_owner$points$mu_x$spec$label, "0.123456789012346 * theta")
  expect_identical(.point_replay_coefficient(long), .JAGS_read_number("0.123456789012346") * theta)
  fit <- .point_replay_fit(long)
  expect_identical(unname(JAGS_evaluate_deterministic(fit, cbind(theta = theta), nodes = "mu_x")[, "mu_x"]),
    .JAGS_read_number("0.123456789012346") * theta)
  # the 0.5.0 fits used the texts '(1 - 1) * 1e+16 * theta' and '-2^2 * theta'
  cancellation <- .point_replay_version_1(carrier(expression((1.0000000000000002 - 1) * 1e16 * theta)))
  expect_identical(.point_replay_coefficient(cancellation), 0 * theta)
  power <- .point_replay_version_1(carrier(as.expression(call("*", call("^", -2, 2), quote(theta)))))
  expect_identical(.point_replay_coefficient(power), -4 * theta)
  # a 15-digit text that R's parser reads as another double than JAGS on
  # Windows x86-64 (0.37896869468968297, JAGS 0.37896869468968303): the
  # version-1 replay uses the double of the fit, the version-2 one the
  # declared double, which the fit now writes exactly
  parser <- expression(0.378968694689683 * theta)
  expect_identical(.point_replay_coefficient(.point_replay_version_1(carrier(parser))),
    .JAGS_read_number("0.378968694689683") * theta)
  expect_identical(.point_replay_coefficient(carrier(parser)), 0.378968694689683 * theta)

  # a stored call or label that is not the parse of the owner's generation, or
  # another version, is malformed
  with_owner <- function(x, edit){
    design <- attr(x, "formula_design")
    design$mu$point_expression_owner <- edit(design$mu$point_expression_owner)
    attr(x, "formula_design") <- design
    x
  }
  exact <- carrier(expression(0.1234567890123456789 * theta))
  exact_parse <- attr(exact, "formula_design")$mu$point_expression_owner$points$mu_x$spec$parsed
  legacy_parse <- attr(long, "formula_design")$mu$point_expression_owner$points$mu_x$spec$parsed
  expect_false(identical(exact_parse, legacy_parse))
  # a version-1 owner replays its label as JAGS reads it: the doubles of the
  # stored call (R's parse of the label on the machine that wrote it) are
  # not compared, only its structure
  for(parsed in list(exact_parse, quote(0.5 * theta))){
    other_doubles <- with_owner(long, function(owner){ owner$points$mu_x$spec$parsed <- parsed; owner })
    expect_identical(.point_replay_coefficient(other_doubles), .JAGS_read_number("0.123456789012346") * theta)
  }
  # a label is replayed as stored when its constants are within the precision
  # of a 15-digit text of the location's (which of those texts the fit wrote
  # is not checked): the 17-digit text of the double R reads from the label
  parser_label <- function(label) with_owner(.point_replay_version_1(carrier(parser)),
    function(owner){ owner$points$mu_x$spec$label <- label; owner })
  expect_identical(.point_replay_coefficient(parser_label("0.378968694689683 * theta")),
    .JAGS_read_number("0.378968694689683") * theta)
  digits17 <- sprintf("%.17g", 0.378968694689683)
  expect_identical(.point_replay_coefficient(parser_label(paste(digits17, "* theta"))),
    .JAGS_read_number(digits17) * theta)
  malformed <- list(
    parser_label("0.378968694689688 * theta"),
    with_owner(long, function(owner){ owner$points$mu_x$spec$label <- "0.5 * theta"; owner }),
    with_owner(long, function(owner){ owner$points$mu_x$spec$label <- "(0.123456789012346) * theta"; owner }),
    with_owner(long, function(owner){ owner$points$mu_x$spec$label <- "0.123456789012346 / theta"; owner }),
    with_owner(long, function(owner){ owner$points$mu_x$spec$parsed <- quote(theta * 0.123456789012346); owner }),
    with_owner(long, function(owner){ owner$points$mu_x$spec$parsed <- quote(0.123456789012346 + theta); owner }),
    with_owner(long, function(owner){ owner$points$mu_x$spec$parsed <- quote(system("forbidden")); owner }),
    with_owner(exact, function(owner){ owner$points$mu_x$spec$parsed <- legacy_parse; owner }),
    with_owner(exact, function(owner){ owner$points$mu_x$spec$label <- "0.123456789012346 * theta"; owner }),
    with_owner(exact, function(owner){ owner$version <- 3L; owner }),
    with_owner(long, function(owner){ owner$version <- 1; owner })
  )
  expect_identical(vapply(malformed, .point_replay_owner_reason, character(1)), rep("malformed_point_owner", length(malformed)))
})

test_that("owners of 0.5.0 fits validate whatever the number formatting options of the writer and the reader", {
  theta <- c(-1.3, 0.25, 2.1220703125, 7.77)
  # 0x1.b96254da9fe8p+42 is written '7.58292122278363e+12' or
  # '7.58292122278362e+12' in scientific and '7582921222783.62' in fixed
  # notation
  location <- as.expression(bquote(.(0x1.b96254da9fe8p+42) / 1e13 * theta))
  fresh <- .point_replay_carrier(location, cbind(theta = theta))
  legacy <- function(scipen) withr::with_options(list(scipen = scipen), .point_replay_version_1(fresh))
  label <- function(carrier) attr(carrier, "formula_design")$mu$point_expression_owner$points$mu_x$spec$label
  written <- list(scientific = legacy(-9), fixed = legacy(999), default = legacy(0))
  labels <- vapply(written, label, character(1))
  # (the double is 7582921222783.625, a tie in the fifteenth digit of the
  # scientific text, which the number formatter of the platform decides: '3'
  # on Windows, '2' on Linux and macOS)
  expect_true(labels[["scientific"]] %in% c("7.58292122278363e+12/1e+13 * theta", "7.58292122278362e+12/1e+13 * theta"))
  expect_identical(labels[c("fixed", "default")], c(
    fixed = "7582921222783.62/10000000000000 * theta",
    default = "7582921222783.62/1e+13 * theta"))
  expected <- lapply(written, function(carrier) .point_replay_jags_value(label(carrier), list(theta = theta)))
  .BayesTools_private$content_memo <- NULL
  withr::defer(.BayesTools_private$content_memo <- NULL)
  for(options in list(list(scipen = 999, OutDec = ",", digits = 3, keep.source = FALSE),
                      list(scipen = -9, OutDec = ".", digits = 22, keep.source = TRUE))){
    withr::with_options(options, {
      for(name in names(written)){
        # a cold memo: the owner is validated under the options of the reader
        .BayesTools_private$content_memo <- NULL
        expect_identical(.point_replay_coefficient(written[[name]]), expected[[name]])
        fit <- .point_replay_fit(written[[name]])
        .BayesTools_private$content_memo <- NULL
        expect_identical(unname(JAGS_evaluate_deterministic(fit, cbind(theta = theta), nodes = "mu_x")[, "mu_x"]),
          expected[[name]])
      }
    })
  }

  # R's number formatter writes the fifteenth digit of 0x1.2768e90a622ddp+39
  # as '6.34387727665089e+11' with an extended long double and as
  # '6.3438772766509e+11' without one: an owner written by either validates
  # on this machine and replays its own text; five units away does not
  other <- as.expression(bquote(.(0x1.2768e90a622ddp+39) / 1e12 * theta))
  relabel <- function(constant, location = other, divisor = "1e+12"){
    carrier <- .point_replay_version_1(.point_replay_carrier(location, cbind(theta = theta)))
    design <- attr(carrier, "formula_design")
    label <- paste0(constant, "/", divisor, " * theta")
    design$mu$point_expression_owner$points$mu_x$spec$label <- label
    design$mu$point_expression_owner$points$mu_x$spec$parsed <- parse(text = label)[[1L]]
    attr(carrier, "formula_design") <- design
    carrier
  }
  for(constant in c("6.34387727665089e+11", "6.3438772766509e+11")){
    .BayesTools_private$content_memo <- NULL
    expect_identical(.point_replay_coefficient(relabel(constant)),
      .point_replay_jags_value(paste0(constant, "/1e+12 * theta"), list(theta = theta)))
  }
  .BayesTools_private$content_memo <- NULL
  expect_identical(.point_replay_owner_reason(relabel("6.34387727665095e+11")), "malformed_point_owner")

  # the tie of the first constant: an owner written on either platform
  # validates on this one and replays its own text
  for(constant in c("7.58292122278363e+12", "7.58292122278362e+12")){
    .BayesTools_private$content_memo <- NULL
    expect_identical(.point_replay_coefficient(relabel(constant, location, "1e+13")),
      .point_replay_jags_value(paste0(constant, "/1e+13 * theta"), list(theta = theta)))
  }

  # the constants of a label are compared with the declared constants, not
  # with a text of them the reading session renders: more than two units of
  # the fifteenth digit away is refused under any options(scipen) of the
  # reader, also for a constant just below a power of ten (whose 15-digit
  # text is the power of ten) and for one whose 15-digit scientific text
  # overflows
  below <- as.expression(bquote(.(9999999999999998) / 1e16 * theta))
  largest <- as.expression(bquote(.(.Machine$double.xmax) / 1e308 * theta))
  for(scipen in c(-9, 0, 999)){
    withr::with_options(list(scipen = scipen), {
      refused <- list(
        relabel("7582921222783.646", location, "1e+13"),
        relabel("1.00000000000001e+16", below, "1e+16"),
        relabel("1", largest, "1e+308"))
      for(carrier in refused){
        .BayesTools_private$content_memo <- NULL
        expect_identical(.point_replay_owner_reason(carrier), "malformed_point_owner")
      }
      .BayesTools_private$content_memo <- NULL
      expect_identical(.point_replay_coefficient(relabel("1e+16", below, "1e+16")),
        .point_replay_jags_value("1e+16/1e+16 * theta", list(theta = theta)))
    })
  }
})

test_that("a point replay computes with integer and logical owned data as JAGS doubles", {
  theta <- c(-1.3, 0.25, 2.1220703125, 7.77)
  carrier <- function(location, model_data, draws = cbind(theta = theta), parents = list(theta = prior("normal", list(0, 1)))){
    .point_replay_carrier(location, draws, parents = parents, model_data = model_data)
  }
  # 46341L * 46341L overflows R's integers, not JAGS's doubles
  overflow <- carrier(expression((u * v / 1e9) * theta), list(u = 46341L, v = 46341L))
  expect_identical(.point_replay_coefficient(overflow), (46341 * 46341 / 1e9) * theta)
  fit <- .point_replay_fit(overflow)
  expect_identical(unname(JAGS_evaluate_deterministic(fit, cbind(theta = theta), nodes = "mu_x")[, "mu_x"]),
    (46341 * 46341 / 1e9) * theta)
  # JAGS reads a logical datum as 0 or 1
  flag <- carrier(expression(flag), list(flag = TRUE), cbind(unrelated = c(1, 2)), list())
  expect_identical(.point_replay_coefficient(flag), c(1, 1))
  expect_identical(unname(JAGS_evaluate_formula(flag, parameter = "mu")), matrix(c(-2, -1, 1, 2), 4, 2))
  # the stored owner keeps the data as they were declared
  expect_identical(attr(overflow, "formula_design")$mu$point_expression_owner$data, list(u = 46341L, v = 46341L))
  # indexed integer data
  expect_identical(.point_replay_coefficient(carrier(expression(u[2] * theta), list(u = c(3L, 5L, 7L)))), 5 * theta)
  expect_identical(.point_replay_coefficient(carrier(expression(A[2, 1] * theta), list(A = matrix(1:6, 3, 2)))), 2 * theta)
  expect_identical(.point_replay_coefficient(carrier(expression(A[3, 2] * theta), list(A = matrix(1:6 > 3, 3, 2)))), theta)
})

test_that("an owner whose data and parameters overlap is contradictory", {
  theta <- c(-1.3, 0.25, 2.1220703125, 7.77)
  edit_point <- function(carrier, edit){
    design <- attr(carrier, "formula_design")
    design$mu$point_expression_owner <- edit(design$mu$point_expression_owner)
    attr(carrier, "formula_design") <- design
    carrier
  }
  reason <- function(carrier) tryCatch(.point_replay_coefficient(carrier), error = identity)
  # the declared parameter 'theta' moved to owned data with a value
  moved <- edit_point(.point_replay_carrier(expression(2 * theta), cbind(theta = theta)), function(owner){
    point <- owner$points$mu_x
    point$parameter_dependencies <- point$spec$parameter_dependencies <- character()
    point$spec$data_dependencies <- "theta"
    owner$points$mu_x <- point
    owner$data$theta <- 5
    owner
  })
  condition <- reason(moved)
  expect_s3_class(condition, "BayesTools_formula_point_unavailable")
  expect_identical(condition$reason, "contradictory_point_owner")
  expect_identical(conditionMessage(condition),
    "Expression point 'theta' is unavailable: a parent is declared as both data and a parameter.")
  # a genuine owner with data and parameter parents, and its spec naming the
  # owned data as a parameter
  genuine <- .point_replay_carrier(expression(model_x[2] * theta), cbind(theta = theta), model_data = list(model_x = c(3, 5)))
  expect_identical(.point_replay_coefficient(genuine), 5 * theta)
  as_parameter <- edit_point(genuine, function(owner){
    owner$points$mu_x$parameter_dependencies <- owner$points$mu_x$spec$parameter_dependencies <- c("model_x", "theta")
    owner
  })
  expect_identical(reason(as_parameter)$reason, "contradictory_point_owner")
})

test_that("a location whose written text loses a nested expression() has no replay", {
  theta <- c(-1.3, 0.25, 2.1220703125, 7.77)
  # the writer removes a nested 'expression(' from the text, as BayesTools
  # 0.5.0 did, so the JAGS model can hold another expression than the declared
  # call (other names, other operands, other parents). The model stays the one
  # it was; R does not replay the location (BayesTools 0.5.0 did not either)
  # and reads its monitored coefficient
  unavailable <- function(location, text, model_data = NULL){
    expect_identical(.point_replay_jags_text(location), text)
    carrier <- .point_replay_carrier(location, cbind(theta = theta), model_data = model_data)
    owner <- attr(carrier, "formula_design")$mu$point_expression_owner
    expect_null(owner$points$mu_x$spec)
    expect_identical(owner$points$mu_x$reason, "unsupported_point_expression")
    expect_identical(.point_replay_owner_reason(carrier), "unsupported_point_expression")
    monitored <- .point_replay_carrier(location, cbind(theta = theta, mu_x = 3 * theta), model_data = model_data)
    expect_identical(.point_replay_coefficient(monitored), 3 * theta)
  }
  unavailable(expression(aexpression(2) * theta), "a2 * theta", list(a2 = 2))
  unavailable(expression(aexpression(b)[1] * theta), "ab[1] * theta", list(ab = c(7, 8, 9)))
  unavailable(expression(expression(0.5 * theta)), "0.5 * theta")
  unavailable(expression(abs(expression(theta)) * 0.5), "abs(theta) * 0.5")
  unavailable(expression(2 * expression(theta + b)), "2 * theta + b", list(b = 2))
  # the written name depends on options(scipen) ('a10000' or 'a1e+04', which
  # JAGS reads as 'a1e + 4'); the rule does not
  for(scipen in c(-9, 999)){
    withr::with_options(list(scipen = scipen), {
      .BayesTools_private$content_memo <- NULL
      unavailable(expression(aexpression(10000) * theta),
        if(scipen < 0) "a1e+04 * theta" else "a10000 * theta", list(a10000 = 2, a1e = 20))
    })
  }
  .BayesTools_private$content_memo <- NULL
  expect_identical(.point_replay_jags_text(expression(max(theta, expression(NULL)))), "max(theta, NULL)")
  # a stored spec for such a location is no spec of the location
  tampered <- .point_replay_carrier(expression(aexpression(2) * theta), cbind(theta = theta), model_data = list(a2 = 2))
  design <- attr(tampered, "formula_design")
  plain <- attr(.point_replay_carrier(expression(a2 * theta), cbind(theta = theta), model_data = list(a2 = 2)),
    "formula_design")$mu$point_expression_owner
  design$mu$point_expression_owner$points$mu_x[c("spec", "reason", "detail")] <- plain$points$mu_x[c("spec", "reason", "detail")]
  design$mu$point_expression_owner$data <- plain$data
  attr(tampered, "formula_design") <- design
  expect_identical(.point_replay_owner_reason(tampered), "malformed_point_owner")
  # an ordinary prior expression, written and printed
  normal <- prior("normal", list(mean = expression(theta), sd = 1))
  expect_identical(.prior_expression_to_character(normal)$parameters$mean, "theta")
  expect_identical(.prior_expression_to_character(normal, jags = FALSE)$parameters$mean, "theta")
})

test_that("a design rebuilt for fitted draws keeps the generation of the owner it carries", {
  theta <- c(-1.3, 0.25, 2.1220703125, 7.77)
  x <- c(-2, -1, 1, 2)
  # JAGS_formula_draws() rebuilding the design carried by draws without the
  # coefficient column
  rebuild <- function(carrier, location){
    draws <- cbind(theta = theta)
    attr(draws, "formula_design") <- attr(carrier, "formula_design")
    attr(draws, "prior_list") <- attr(carrier, "prior_list")
    JAGS_formula_draws(draws, ~ x, "mu", data.frame(x = x),
      list(intercept = prior("point", list(0)), x = prior("point", list(location = location))))
  }
  owner <- function(carrier) attr(carrier, "formula_design")$mu$point_expression_owner
  # the 0.5.0 fits used the texts '0.123456789012346 * theta' and
  # '(1 - 1) * 1e+16 * theta' as JAGS read them
  cases <- list(
    list(location = expression(0.1234567890123456789 * theta), value = .JAGS_read_number("0.123456789012346") * theta),
    list(location = expression((1.0000000000000002 - 1) * 1e16 * theta), value = 0 * theta)
  )
  for(case in cases){
    fresh <- .point_replay_carrier(case$location, cbind(theta = theta))
    expect_identical(owner(fresh)$version, 2L)
    legacy <- .point_replay_version_1(fresh)
    rebuilt <- rebuild(legacy, case$location)
    expect_identical(owner(rebuilt)$version, 1L)
    expect_identical(owner(rebuilt)$points$mu_x$spec, owner(legacy)$points$mu_x$spec)
    expect_identical(.point_replay_coefficient(rebuilt), case$value)
    expect_identical(JAGS_evaluate_formula(rebuilt, parameter = "mu"), JAGS_evaluate_formula(legacy, parameter = "mu"))
    expect_identical(unname(JAGS_evaluate_formula(rebuilt, parameter = "mu")), outer(x, case$value))
    # a carried version-2 owner stays version 2
    exact <- rebuild(fresh, case$location)
    expect_identical(owner(exact), owner(fresh))
    expect_identical(.point_replay_coefficient(exact), .point_replay_coefficient(fresh))
  }
  # a point the carried version-1 owner does not hold gets the deparse() text
  legacy <- .point_replay_version_1(.point_replay_carrier(expression(0.5 * theta), cbind(theta = theta)))
  rebuilt <- rebuild(legacy, expression(0.1234567890123456789 * theta))
  expect_identical(owner(rebuilt)$version, 1L)
  expect_identical(owner(rebuilt)$points$mu_x$spec$label, "0.123456789012346 * theta")
  expect_identical(.point_replay_coefficient(rebuilt), .JAGS_read_number("0.123456789012346") * theta)
  # a rebuilt design without an expression point carries no owner
  numeric <- rebuild(legacy, 2)
  expect_null(owner(numeric))
})

test_that("point owners validate and replay alike under other number formatting options", {
  theta <- c(-1.3, 0.25, 2.1220703125, 7.77)
  carrier <- .point_replay_carrier(expression(0.1234567890123456789 * theta + 1234.5 * 1e-8), cbind(theta = theta))
  fit <- .point_replay_fit(.point_replay_carrier(expression(0.1234567890123456789 * theta + 1234.5 * 1e-8),
    cbind(theta = theta, mu_x = 0)))
  expected <- JAGS_evaluate_formula(carrier, parameter = "mu")
  expected_node <- JAGS_evaluate_deterministic(fit, cbind(theta = theta), nodes = "mu_x")
  expect_identical(.point_replay_coefficient(carrier), 0.1234567890123456789 * theta + 1234.5 * 1e-8)
  # the owners built under the default options are validated again
  .BayesTools_private$content_memo <- NULL
  withr::defer(.BayesTools_private$content_memo <- NULL)
  withr::local_options(OutDec = ",", scipen = -5, digits = 3)
  expect_false(identical(.point_replay_jags_text(expression(1234.5 * theta)), "1234.5 * theta"))
  expect_identical(JAGS_evaluate_formula(carrier, parameter = "mu"), expected)
  expect_identical(JAGS_evaluate_deterministic(fit, cbind(theta = theta), nodes = "mu_x"), expected_node)
  expect_true(length(.BayesTools_private$content_memo$formula_point_owner) > 0L)
})

test_that("bridge sampling names the expression points of the formulas and the model before any evaluation", {
  never <- function(parameters, data) stop("The callback was evaluated.")
  condition <- tryCatch(JAGS_bridgesampling(.point_replay_fit(.point_replay_carrier()), never), error = identity)
  expect_identical(class(condition), c("BayesTools_marglik_prior_expression", "BayesTools_marglik_input", "error", "condition"))
  expect_identical(condition$parameters, c(mu = "x"))
  expect_identical(conditionMessage(condition),
    "Bridge sampling is unavailable for priors with parameter expressions: 'x' of formula 'mu'.")
  # the refusal does not replace the input error of a formula parameter in
  # 'add_parameters'
  condition <- tryCatch(JAGS_bridgesampling(.point_replay_fit(.point_replay_carrier()), never, add_parameters = "mu",
    add_bounds = list(lb = c(mu = -Inf), ub = c(mu = Inf))), error = identity)
  expect_identical(class(condition), c("simpleError", "error", "condition"))
  expect_identical(conditionMessage(condition), "'add_parameters' contains BayesTools-owned formula parameter(s): mu.")
  # an expression-point multiplier of the model priors and a formula point
  scaled <- prior("normal", list(0, 1))
  attr(scaled, "multiply_by") <- "sigma"
  draws <- cbind(mu_intercept = c(.1, .2), mu_x = c(.5, -.5), theta = c(1, 3))
  attr(draws, "prior_list") <- list(theta = prior("normal", list(0, 1)),
    sigma = prior("point", list(location = expression(2 * theta))))
  carrier <- JAGS_formula_draws(draws, ~ 1 + x + z, "mu", data.frame(x = c(-2, -1, 1, 2), z = c(1, 0, 1, 0)),
    list(intercept = prior("normal", list(0, 1)), x = scaled, z = prior("point", list(location = expression(theta / 2)))))
  condition <- tryCatch(JAGS_bridgesampling(.point_replay_fit(carrier), never), error = identity)
  expect_s3_class(condition, "BayesTools_marglik_prior_expression")
  expect_identical(condition$parameters, stats::setNames(c("sigma", "z"), c("", "mu")))
  expect_identical(conditionMessage(condition),
    "Bridge sampling is unavailable for priors with parameter expressions: 'sigma', 'z' of formula 'mu'.")
  # the terms of several formulas, as formula_prior_list declares them
  point <- prior("point", list(location = expression(theta)))
  normal <- prior("normal", list(0, 1))
  data <- data.frame(a = c(-1, -0.5, 0.5, 1), b = c(0, 1, 0, 1))
  draws <- cbind(theta = c(.25, .75), mu_a = c(.1, .2), mu_b = c(.3, .4), mu_x_intercept = c(0, 1))
  attr(draws, "prior_list") <- list(theta = normal)
  carrier <- JAGS_formula_draws(draws, ~ a + b + a:b, "mu", data,
    list(intercept = point, a = normal, b = normal, "a:b" = point))
  carrier <- JAGS_formula_draws(carrier, ~ a, "mu_x", data, list(intercept = normal, a = point))
  condition <- tryCatch(JAGS_bridgesampling(.point_replay_fit(carrier), never), error = identity)
  expect_s3_class(condition, "BayesTools_marglik_prior_expression")
  expect_identical(condition$parameters, c(mu = "intercept", mu = "a:b", mu_x = "a"))
  expect_identical(conditionMessage(condition), paste0("Bridge sampling is unavailable for priors with ",
    "parameter expressions: 'intercept' of formula 'mu', 'a:b' of formula 'mu', 'a' of formula 'mu_x'."))
})
