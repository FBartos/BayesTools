skip_if_not_test_profile("unit")

.ast_prior_fit <- function(formula, priors, random = NULL, scaled = TRUE,
                           extra = list(), monitored = character()){

  d <- data.frame(x = seq(1, 4, length.out = 30), f = factor(rep(letters[1:3], 10)),
                  g = factor(rep(1:6, 5)), z = rep(1:5, 6))
  compiled <- JAGS_formula(formula, "mu", d, priors, formula_scale = scaled, prior_random = random)
  compiled$prior_list$sigma <- prior("gamma", list(2, 2))
  compiled$prior_list <- c(compiled$prior_list, extra)
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 30L, seed = 12L)
  primitives <- unlist(lapply(compiled$formula_design$random_effects, function(term){
    term$correlation$primitive_names
  }), use.names = FALSE)
  .prior_monitor_test_fit(compiled, unique(c(colnames(draws), primitives, monitored)))
}

.ast_multiplier <- function(p, node){
  attr(p, "multiply_by") <- node
  p
}

.ast_owners <- function(fit, text, transform_scaled = TRUE){
  attr(hypothesis_parse(text, fit, transform_scaled = transform_scaled), "prior_parameters")
}

test_that("R2 random SDs and masked correlations retain only participating budget gates", {

  gate <- prior("point", list(.5))
  build <- function(formula, node){
    budget <- prior_R2(random = R2_random(), model = R2_model(sigma = 1),
                       inclusion = stats::setNames(list(gate), node))
    .ast_prior_fit(formula, list(intercept = prior("normal", list(0, 1)), R2 = budget),
                   prior_random(), scaled = FALSE)
  }
  ar <- build(~ x + ar1(f | g), "f | g")
  unrelated <- build(~ x + ar1(f | g), "x")
  lkj <- build(~ x + (1 + x + z | g), "x | g")
  total <- prior_spike_and_slab(prior("beta", list(2, 4)), prior_inclusion = gate)
  budget <- prior_R2(random = R2_random(), model = R2_model(sigma = 1), total = total,
                     inclusion = list("x" = gate))
  shared <- .ast_prior_fit(~ x + (1 + x | g), list(intercept = prior("normal", list(0, 1)), R2 = budget),
                           prior_random(), scaled = FALSE)
  for(scale in c(FALSE, TRUE)){
    values <- .ast_owners(ar, c("(mu) sd > 0", "(mu) cor > 0"), scale)
    expect_setequal(values[[1L]], c("mu_x", "mu_R2"))
    expect_setequal(values[[2L]], c("mu_x", "mu_R2", "mu__xREx__g_rho"))
    expect_identical(.ast_owners(unrelated, "(mu) cor > 0", scale)[[1L]], "mu__xREx__g_rho")
    values <- .ast_owners(lkj, c("cor(1, x | g) > 0", "cor(1, z | g) > 0"), scale)
    expect_true("mu_R2" %in% values[[1L]])
    expect_identical(values[[2L]], "mu__xREx__g_xRE_CORx_lkj_u[2]")
    expect_true("mu_R2" %in% .ast_owners(shared, "cor(1, x | g) > 0", scale)[[1L]])
    parts <- .ast_owners(lkj, c("r2(x) > 0", "r2(x, fixed) > 0", "r2(x, random) > 0", "r2(x | g) > 0"), scale)
    expect_true(all(vapply(parts, function(x) "mu_R2" %in% x && !"sigma" %in% x, logical(1))))
  }
})

test_that("fit-aware parsing follows the declared owners of generated coordinates", {

  p <- prior("normal", list(0, 1))
  inclusion <- prior("beta", list(2, 2))
  budget <- .ast_prior_fit(~ x + z, list(intercept = p,
    R2 = prior_R2(inclusion = inclusion, gate_action = "remove")), scaled = FALSE)
  shared <- .ast_prior_fit(~ x + z, list(intercept = p, JZS = prior_g(inclusion = inclusion)), scaled = FALSE)
  for(scale in c(FALSE, TRUE)){
    totals <- .ast_owners(budget, c("mu_R2_full > 0", "R2{inclusion rate} < 0.5",
                                    "mu_R2_indicator = 1"), scale)
    for(nodes in totals) expect_setequal(nodes, c("mu_R2", "mu_x", "mu_z"))
    gates <- .ast_owners(shared, c("(mu) x (inclusion) = 1", "mu_z_indicator = 1",
                                   "mu_x_inclusion > 0", "mu_z_variable > 0"), scale)
    for(nodes in gates) expect_setequal(nodes, c("mu_JZS", "mu_x", "mu_z"))
  }
})

test_that("fit-aware parsing reports the prior parameters for each input without reading draws", {

  p <- prior("normal", list(0, 1))
  scaled <- function(x){
    attr(x, "multiply_by") <- "sigma"
    x
  }
  factor <- scaled(prior_factor("mnormal", list(0, 1), contrast = "meandif"))
  fit <- .ast_prior_fit(~ x + f, list(intercept = p, x = scaled(p), f = factor))
  only_factor <- .ast_prior_fit(~ f, list(intercept = p, f = factor))
  only_intercept <- .ast_prior_fit(~ 1, list(intercept = p))
  budget <- .ast_prior_fit(~ x + f, list(intercept = p, R2 = prior_R2()))
  testthat::local_mocked_bindings(
    .extract_posterior_samples = function(...) stop("unexpected posterior extraction"),
    .generate_prior_sample_matrix = function(...) stop("unexpected prior draws"),
    .package = "BayesTools")
  inputs <- c("intercept = 0", "x > 0", "f[b] > f[c]", "x < 0 vs x = 0 vs x > 0", "x > 0")
  parsed <- hypothesis_parse(inputs, catalog = fit)
  dependencies <- attr(parsed, "prior_parameters")
  expect_identical(names(dependencies), inputs)
  expect_setequal(dependencies[[1L]], c("mu_intercept", "mu_x", "sigma"))
  expect_identical(dependencies[[2L]], "mu_x")
  expect_identical(dependencies[[3L]], "mu_f")
  expect_identical(dependencies[[4L]], "mu_x")
  expect_identical(dependencies[[5L]], "mu_x")
  expect_length(parsed$statements, 7L)
  ordinary <- hypothesis_parse(inputs, catalog = parameter_catalog(fit))
  expect_null(attr(ordinary, "prior_parameters"))
  expect_identical(hypothesis_render(parsed), hypothesis_render(ordinary))
  expect_null(attr(hypothesis_rewrite(parsed, c(x = "z")), "prior_parameters"))
  for(other in list(only_factor, only_intercept)){
    expect_identical(attr(hypothesis_parse("intercept = 0", other), "prior_parameters")[[1L]], "mu_intercept")
  }
  fitted <- hypothesis_parse("intercept = 0", fit, transform_scaled = FALSE)
  expect_identical(attr(fitted, "prior_parameters")[[1L]], "mu_intercept")
  expect_error(hypothesis_parse("x > 0", fit, transform_scaled = NA), "transform_scaled")
  expect_identical(hypothesis_parse(inputs, parameter_catalog(fit), transform_scaled = FALSE), ordinary)
  union <- hypothesis_parse(c("intercept < 0 vs intercept = 0 vs intercept > 0", "x > 0 & sigma < 1"), fit)
  expect_length(attr(union, "prior_parameters"), 2L)
  expect_setequal(attr(union, "prior_parameters")[[1L]], c("mu_intercept", "mu_x", "sigma"))
  expect_setequal(attr(union, "prior_parameters")[[2L]], c("mu_x", "sigma"))
  deps <- attr(hypothesis_parse(inputs[1:3], budget), "prior_parameters")
  expect_true("sigma" %in% deps[[1L]])
  expect_false("sigma" %in% c(deps[[2L]], deps[[3L]]))
  expect_true(all(c("mu_R2", "mu_R2_allocation") %in% deps[[2L]]))
})

test_that("a monitored multiplier requires declared parents only for rows that read it", {

  p <- prior("normal", list(0, 1))
  fit <- .ast_prior_fit(~ x, list(intercept = p, x = .ast_multiplier(p, "m")), monitored = "m")
  expect_identical(.ast_owners(fit, "x > 0")[[1L]], "mu_x")
  expect_identical(.ast_owners(fit, "intercept > 0", FALSE)[[1L]], "mu_intercept")
  for(text in c("intercept > 0", "m > 0", "intercept < 0 vs intercept = 0 vs intercept > 0")){
    expect_error(.ast_owners(fit, text), "'m'.*register_parameter_relationships",
                 class = "BayesTools_hypothesis_prior_unavailable")
  }
  masked <- .ast_prior_fit(~ x, list(intercept = p, x = .ast_multiplier(prior("point", list(0)), "m")),
                           monitored = "m")
  expect_identical(.ast_owners(masked, "intercept > 0")[[1L]], "mu_intercept")
  partial <- .ast_prior_fit(~ x + z, list(intercept = p, x = .ast_multiplier(p, "m"),
    z = .ast_multiplier(p, "sigma")))
  expect_error(.ast_owners(partial, "intercept > 0"), "'m'", class = "BayesTools_hypothesis_prior_unavailable")
  cancelled <- .ast_prior_fit(~ x * z, list(intercept = p, x = .ast_multiplier(p, "m"),
    z = p, "x:z" = .ast_multiplier(p, "m")))
  expect_setequal(.ast_owners(cancelled, "x > 0")[[1L]], c("mu_x", "mu_x__xXx__z"))
  catalog <- parameter_catalog(fit)
  id <- function(name) parameter_catalog_resolve(catalog, name)$quantity_id
  declared <- register_parameter_relationships(fit,
    data.frame(source_id = id("sigma"), consumer_id = id("m"), relation = "shifted_scale"), "example")
  resolved <- .ast_owners(declared, c("m > 0", "intercept > 0", "x > 0"))
  expect_identical(resolved[[1L]], "sigma")
  expect_setequal(resolved[[2L]], c("mu_intercept", "mu_x", "sigma"))
  expect_identical(resolved[[3L]], "mu_x")
})

test_that("scaled interactions use only the multiplier ratios left after cancellation", {

  p <- prior("normal", list(0, 1))
  inputs <- c("intercept > 0", "x > 0", "z > 0", "x:z > 0")
  interaction <- "mu_x__xXx__z"
  for(node in c("sigma", "q")){
    fit <- .ast_prior_fit(~ x * z, list(intercept = p, x = .ast_multiplier(p, "sigma"),
      z = .ast_multiplier(p, "sigma"), "x:z" = .ast_multiplier(p, node)),
      extra = list(q = prior("gamma", list(2, 2))))
    owners <- .ast_owners(fit, inputs)
    remaining <- if(node != "sigma") c("sigma", "q")
    expect_setequal(owners[[1L]], unique(c("mu_intercept", "mu_x", "mu_z", interaction, "sigma", node)))
    expect_setequal(owners[[2L]], c("mu_x", interaction, remaining))
    expect_setequal(owners[[3L]], c("mu_z", interaction, remaining))
    expect_identical(owners[[4L]], interaction)
    expect_identical(unname(unlist(.ast_owners(fit, inputs, FALSE))), c("mu_intercept", "mu_x", "mu_z", interaction))
  }
})

test_that("random covariance dependencies are limited to the requested rows", {

  p <- prior("normal", list(0, 1))
  sd <- prior("gamma", list(2, 2))
  build <- function(slope) .ast_prior_fit(~ x + z + (1 + x + z | g), list(intercept = p, x = p, z = p),
    prior_random(g = random_block(sd = sd, parameterization = "noncentered", terms = list(
      intercept = .ast_multiplier(sd, "s"), x = .ast_multiplier(sd, slope), z = .ast_multiplier(sd, "q")))),
    scaled = list(x = TRUE), extra = list(s = p, q = sd))
  fit <- build("s")
  term <- attr(fit, "formula_design")$mu$random_effects[[1L]]
  primitive <- term$correlation$primitive_names
  inputs <- c("cor(1, x | g) > 0", "sd(1 | g) > 0", "cor(x, z | g) > 0")
  owners <- .ast_owners(fit, inputs)
  participating <- c(term$sd_parameter_names[1:2], primitive[1L])
  expect_setequal(owners[[1L]], participating)
  expect_setequal(owners[[2L]], participating)
  expect_setequal(owners[[3L]], primitive)
  expect_setequal(.ast_owners(fit, "cor(1, z | g) > 0")[[1L]], c(term$sd_parameter_names[1:2], primitive))
  expect_identical(.ast_owners(fit, inputs[1L], FALSE)[[1L]], primitive[1L])
  expect_identical(.ast_owners(fit, "cor(1, z | g) > 0", FALSE)[[1L]], primitive[2L])
  expect_setequal(.ast_owners(build("sigma"), inputs[1L])[[1L]], c(participating, "s", "sigma"))
})

test_that("correlations read SD ratios and their own zero gates on the requested scale", {

  p <- prior("normal", list(0, 1))
  sd <- prior("gamma", list(2, 2))
  fixed <- list(intercept = p, x = p)
  input <- "cor(1, x | g) > 0"
  budget <- .ast_prior_fit(~ x + (1 + x | g), list(intercept = p, R2 = prior_R2(random = R2_random())),
                           prior_random())
  primitive <- attr(budget, "formula_design")$mu$random_effects[[1L]]$correlation$primitive_names
  expect_identical(.ast_owners(budget, input, FALSE)[[1L]], primitive)
  expect_setequal(.ast_owners(budget, input)[[1L]],
                  c(primitive, "mu_R2", "mu_R2_allocation", "mu_R2_fixed_share_x", "mu_x"))

  spike <- .ast_prior_fit(~ x + (1 + x + z | g), fixed, scaled = list(x = TRUE),
    random = prior_random(g = random_block(sd = sd, terms = list(x = prior_spike_and_slab(sd),
                                                                  z = prior_spike_and_slab(sd)))))
  expect_setequal(.ast_owners(spike, input, FALSE)[[1L]], c(primitive, "mu__xREx__g_x"))
  expect_setequal(.ast_owners(spike, input)[[1L]], c(primitive, "mu__xREx__g_intercept", "mu__xREx__g_x"))

  weight <- prior("dirichlet", list(alpha = c(1, 2)))
  allocation <- .ast_prior_fit(~ x + (1 + x | g), fixed, prior_random(random_variance_allocation(
    name = "gc", terms = "g", target = "sd_component", scale = "mean_variance", sd = sd, weights = weight)))
  expect_identical(.ast_owners(allocation, input, FALSE)[[1L]], primitive)
  expect_setequal(.ast_owners(allocation, input)[[1L]], c(primitive, "mu__xRE_ALLOCx_gc__weight"))

  zero_total <- .ast_prior_fit(~ x + (1 + x | g), fixed, prior_random(random_variance_allocation(
    name = "gc", terms = "g", target = "sd_component", scale = "mean_variance",
    sd = prior_mixture(list(prior("point", list(0)), sd), is_null = c(TRUE, FALSE)), weights = weight)))
  total <- "mu__xRE_ALLOCx_gc__allocation_sd"
  expect_setequal(.ast_owners(zero_total, input, FALSE)[[1L]], c(primitive, total))
  expect_setequal(.ast_owners(zero_total, input)[[1L]], c(primitive, total, "mu__xRE_ALLOCx_gc__weight"))

  nested <- .ast_prior_fit(~ x + (1 + x | g) + (1 | f), fixed, prior_random(
    random_variance_allocation(name = "tot", terms = c(g = "g", d = "f"), scale = "total_variance",
      sd = sd, weights = weight, inclusion = list(g = prior("beta", list(3, 2)))),
    random_variance_allocation(name = "gc", parent = allocation_ref("tot", "g"), terms = "g",
      target = "sd_component", scale = "mean_variance", weights = weight)),
    monitored = "mu__xRE_ALLOCx_tot__include_g_indicator")
  gate <- "mu__xRE_ALLOCx_tot__include_g_prob"
  expect_setequal(.ast_owners(nested, input, FALSE)[[1L]], c(primitive, gate))
  expect_setequal(.ast_owners(nested, input)[[1L]], c(primitive, gate, "mu__xRE_ALLOCx_gc__weight"))
})

test_that("group selectors resolve declared random coefficients and retain ambiguity", {

  p <- prior("normal", list(0, 1))
  priors <- list(intercept = p, x = p)
  random <- prior_random(sd = prior("gamma", list(2, 2)))
  fit <- .ast_prior_fit(~ x + (1 + x | g), priors, random)
  catalog <- parameter_catalog(fit)
  resolve <- function(label) parameter_catalog_resolve(catalog, label)$quantity_id
  expect_identical(resolve("sd(1 | g)"), resolve("(mu) sd(intercept)"))
  expect_identical(resolve("sd(x | g)"), resolve("(mu) sd(x)"))
  expect_identical(resolve("cor(1, x | g)"), resolve("(mu) cor(intercept,x)"))
  expect_identical(resolve("cor(1,x|g)"), resolve("(mu) cor(intercept,x)"))
  parsed <- hypothesis_parse(c("sd(1 | g) > 0.1", "sd(x | g) < 1", "cor(1, x | g) = 0"), fit)
  owners <- attr(parsed, "prior_parameters")
  expect_identical(owners[[2L]], "mu__xREx__g_x")
  expect_true(all(c("mu__xREx__g_intercept", "mu__xREx__g_x") %in% owners[[1L]]))
  expect_true(all(c("mu__xREx__g_intercept", "mu__xREx__g_x") %in% owners[[3L]]))
  primitive <- attr(fit, "formula_design")$mu$random_effects[[1L]]$correlation$primitive_names
  expect_true(primitive %in% owners[[3L]])
  fitted <- hypothesis_parse("cor(1, x | g) > 0", fit, transform_scaled = FALSE)
  expect_identical(attr(fitted, "prior_parameters")[[1L]], unname(primitive))
  expect_equal(length(hypothesis_symbols(parsed)), 3L)
  repeated <- .ast_prior_fit(~ x + (1 | g) + (1 + x | g), priors, random)
  catalog <- parameter_catalog(repeated)
  expect_error(resolve("sd(1 | g)"), class = "BayesTools_parameter_ambiguous")
  expect_error(hypothesis_parse("sd(1 | g) > 0.1", repeated), class = "BayesTools_parameter_ambiguous")
  expect_identical(resolve("sd(1 | g_1)"), resolve("(mu) g_1: sd(intercept)"))
  expect_identical(resolve("sd(x | g)"), resolve("(mu) g_1: sd(x)"))
  expect_identical(parameter_labels(catalog$aliases, style = "table"), catalog$aliases$alias)
})

test_that("escaped literal roots preserve statement grammar on roundtrip", {
  roots <- c("a`b", "a` vs b", "a`=b", "a`>=b", "a`&b", "a`|b",
    "a`<-b", "a\\b", "a`\\ vs b", "a\\`b", "a\\\\`b", "a vs b", "TRUE")
  for(root in roots){
    for(text in c("theta = 0", "theta > 0", "theta > 0 vs theta <= 0")){
      rewritten <- hypothesis_rewrite(hypothesis_parse(text), c(theta = root))
      reparsed <- tryCatch(hypothesis_parse(hypothesis_render(rewritten)), error = identity)
      expect_false(inherits(reparsed, "error"), info = root)
      if(inherits(reparsed, "error")) next
      expect_identical(hypothesis_symbols(reparsed), root)
      expect_identical(hypothesis_render(reparsed), hypothesis_render(rewritten))
      expect_identical(lapply(reparsed$statements, function(x) x$left$expression),
        lapply(rewritten$statements, function(x) x$left$expression))
    }
  }
  expect_identical(hypothesis_symbols(hypothesis_parse("theta[level A] > 0")), "theta")
  for(text in c("theta <- 0", "theta > 0 vs phi <- 1", "sin(theta) > 0",
                "theta + TRUE > 0", "theta + Inf > 0")) expect_error(hypothesis_parse(text))
})

test_that("unconstrained is a model only as one whole side of an explicit comparison", {

  statements <- c("unconstrained vs -1 < b <= 1", "b = 0 vs unconstrained")
  ast <- hypothesis_parse(statements)
  expect_identical(hypothesis_symbols(ast), "b")
  expect_identical(hypothesis_render(hypothesis_parse(hypothesis_render(ast))), hypothesis_render(ast))

  # The keyword takes no entry in the catalog, even when a coefficient shares its name.
  catalog <- .bt_build_parameter_catalog(.bt_build_parameter_coordinates(columns = c("b", "unconstrained")))
  same_name <- "unconstrained > 0 vs unconstrained"
  parsed <- hypothesis_parse(same_name, catalog = catalog)
  expect_identical(hypothesis_symbols(parsed), "unconstrained")
  expect_identical(hypothesis_symbols(hypothesis_rewrite(parsed, c(unconstrained = "b"))), "b")
  expect_identical(hypothesis_render(hypothesis_rewrite(parsed, c(unconstrained = "b"))),
                   "b > 0 vs unconstrained")
  expect_identical(hypothesis_symbols(hypothesis_parse("`unconstrained` > 0 vs unconstrained")),
                   "unconstrained")
  expect_error(hypothesis_parse("unconstrained vs unconstrained"))
  expect_error(hypothesis_parse("unconstrained"))
})

test_that("a symbol named vs is quoted so that rendered hypotheses reparse", {

  # whitespace-delimited 'vs' (any case) is the statement separator, so a
  # parameter with that name must be written with backticks
  for(name in c("vs", "VS", "Vs", "vS")){
    text <- paste0("am = ", name)
    rendered <- hypothesis_render(hypothesis_parse(text))
    expect_identical(rendered, paste0("am - `", name, "` = 0"))
    reparsed <- hypothesis_parse(rendered)
    expect_identical(hypothesis_render(reparsed), rendered)
    expect_identical(hypothesis_symbols(reparsed), c("am", name))
    expect_identical(hypothesis_symbols(hypothesis_parse(text)), c("am", name))
  }
  expect_identical(
    hypothesis_render(hypothesis_parse("am - `vs` > 0 & abs(`vs`) < 2")),
    "am - `vs` > 0 & abs(`vs`) < 2"
  )
  explicit <- hypothesis_render(hypothesis_parse("am = `vs` vs am > `vs`"))
  expect_identical(explicit, "am - `vs` = 0 vs am > `vs`")
  expect_identical(hypothesis_render(hypothesis_parse(explicit)), explicit)
  # an ordinary symbol is not quoted
  expect_identical(hypothesis_render(hypothesis_parse("am = bs")), "am - bs = 0")

})

test_that("a rewrite to the root vs reparses", {

  rewritten <- hypothesis_rewrite(hypothesis_parse("theta > 0 & phi > 0"), c(phi = "vs"))
  rendered <- hypothesis_render(rewritten)
  expect_identical(rendered, "theta > 0 & `vs` > 0")
  reparsed <- hypothesis_parse(rendered)
  expect_identical(hypothesis_symbols(reparsed), c("theta", "vs"))
  expect_identical(hypothesis_render(reparsed), rendered)

})

test_that("a catalog alias named vs is quoted by the catalog-aware parser", {

  catalog <- .bt_build_parameter_catalog(.bt_build_parameter_coordinates(columns = c("am", "vs")))
  ast <- hypothesis_parse("am - vs > 0", catalog = catalog)
  expect_identical(hypothesis_symbols(ast), c("am", "vs"))
  expect_identical(hypothesis_render(ast), "am - `vs` > 0")
  expect_identical(hypothesis_render(hypothesis_parse(hypothesis_render(ast), catalog = catalog)),
                   "am - `vs` > 0")

})

test_that("the statement separator error names the backtick remedy", {

  expect_error(hypothesis_parse("theta = 0 vs "), "Quote a parameter named 'vs' in backticks.", fixed = TRUE)
})

test_that("integer hypothesis literals share double semantic rendering", {
  integer_text <- c("theta = 1L", "theta > 1L", "2L * theta = 0",
    "theta > -1L", "theta / 2L > 0", "theta^2L > 1L")
  double_text <- gsub("L", "", integer_text, fixed = TRUE)
  for(i in seq_along(integer_text)){
    integer_ast <- tryCatch(hypothesis_parse(integer_text[[i]]), error = identity)
    expect_false(inherits(integer_ast, "error"), info = integer_text[[i]])
    if(inherits(integer_ast, "error")) next
    double_ast <- hypothesis_parse(double_text[[i]])
    expect_identical(integer_ast$statements[[1L]]$left$label, integer_text[[i]])
    expect_identical(integer_ast$statements[[1L]]$left$expression,
      double_ast$statements[[1L]]$left$expression)
    expect_identical(hypothesis_render(integer_ast), hypothesis_render(double_ast))
    reparsed <- hypothesis_parse(hypothesis_render(integer_ast))
    expect_identical(reparsed$statements[[1L]]$left$expression,
      double_ast$statements[[1L]]$left$expression)
    expect_identical(reparsed$statements[[1L]]$left$value,
      double_ast$statements[[1L]]$left$value)
  }
})

test_that("hypothesis rendering preserves former codec and placeholder names", {
  hypotheses <- c(".BayesToolsHypothesisLiteral1. + 1 = 0",
    "prefix.BayesToolsHypothesisLiteral1.suffix + 1 = 0",
    ".BayesTools_escaped_constant_Inf = 0",
    "`Inf` + .BayesTools_escaped_constant_Inf + 0.30000000000000004 > `TRUE`",
    "`NA` + `NaN` + `FALSE` > 0")
  for(text in hypotheses){
    ast <- hypothesis_parse(text)
    reparsed <- hypothesis_parse(hypothesis_render(ast))
    expect_identical(hypothesis_symbols(reparsed), hypothesis_symbols(ast))
    expect_identical(reparsed$statements[[1L]]$left$expression, ast$statements[[1L]]$left$expression)
    expect_identical(hypothesis_render(reparsed), hypothesis_render(ast))
  }
  expect_identical(hypothesis_symbols(hypothesis_parse(hypotheses[3L])), ".BayesTools_escaped_constant_Inf")
  expression <- quote(theta[".BayesToolsHypothesisLiteral1."] + 1)
  expect_identical(parse(text = .hypothesis_expression_text(expression))[[1L]], expression)
  expression <- quote(.BayesToolsHypothesisLiteral1.(theta) + 1)
  expect_identical(parse(text = .hypothesis_expression_text(expression))[[1L]], expression)
  expression <- quote(`Inf` + .BayesTools_escaped_constant_Inf + 1)
  expect_identical(.hypothesis_parse_expression(.hypothesis_expression_text(expression)), expression)
  for(text in c("theta + TRUE > 0", "theta + Inf > 0", "theta <- 0", "sin(theta) > 0")) expect_error(hypothesis_parse(text))
})

test_that("quoted reserved names and former aliases retain separate draw values", {
  draws <- data.frame(list("Inf" = c(1, 2), .BayesTools_escaped_constant_Inf = c(3, 4)), check.names = FALSE)
  expression <- .hypothesis_parse_expression(".BayesTools_escaped_constant_Inf - `Inf`")
  expect_identical(.hypothesis_eval_expression(expression, draws), c(2, 2))
  expect_identical(.hypothesis_affine_value(.hypothesis_affine_read(expression, names(draws)), draws), c(2, 2))
  ast <- hypothesis_parse("theta > 0.2")
  from_ast <- hypothesis_BF(c(-1, 1), prior("normal", list(0, 1)), ast, parameter = "theta", seed = 17)
  from_text <- hypothesis_BF(c(-1, 1), prior("normal", list(0, 1)), hypothesis_render(ast), parameter = "theta", seed = 17)
  expect_identical(attr(from_ast, "raw_BF"), attr(from_text, "raw_BF"))
  expect_identical(attr(from_ast, "raw_log_BF"), attr(from_text, "raw_log_BF"))
})

test_that("hypothesis AST preserves structure and quoted symbols", {

  hypothesis <- c(
    "(theta > 0) & (!(phi >= 1) | abs(eta) < 2)",
    "`a vs b` = 0 vs theta != 0",
    "alpha.beta + alpha_beta + `a b` + `TRUE` + `a>=b` > `mu alloc[level A]`"
  )
  ast <- hypothesis_parse(hypothesis)

  expect_s3_class(ast, "BayesTools_hypothesis_ast")
  expect_identical(ast$schema_version, 1L)
  expect_identical(hypothesis_render(hypothesis_parse(hypothesis_render(ast))),
                   hypothesis_render(ast))
  expect_identical(
    hypothesis_symbols(ast),
    c("theta", "phi", "eta", "a vs b", "alpha.beta", "alpha_beta",
      "a b", "TRUE", "a>=b", "mu alloc")
  )

  occurrences <- hypothesis_symbols(ast, occurrences = TRUE)
  level <- occurrences[occurrences$parameter == "mu alloc", , drop = FALSE]
  expect_true(nrow(level) > 0L)
  expect_true(all(level$level == "level A"))
  expect_true(all(level$symbol == "mu alloc[level A]"))
  expect_true(all(c("ast", "statement", "side", "node", "resolution") %in%
                    hypothesis_ast_schema()$object))
})

test_that("hypothesis rendering preserves numeric values exactly", {

  values <- c(0.123456789, 123456789.123, pi, 1 + .Machine$double.eps,
              .Machine$double.xmin, .Machine$double.xmax)
  # Where R's long double is double (Apple silicon), R reads some 17-digit
  # decimal text as a neighbouring double (that of DBL_MAX overflows), so only
  # the literals R reads as the value are written; the hexadecimal literal is
  # read exactly on every platform.
  literals <- unlist(lapply(values, function(value){
    literal <- c(sprintf("%.17g", value), sprintf("%a", value))
    literal[as.numeric(literal) %in% value]
  }))
  expect_true(all(sprintf("%a", values) %in% literals))
  for(literal in literals){
    for(hypothesis in c(paste("theta =", literal),
                        paste("theta >", literal),
                        paste("theta +", literal, "> 0"))){
      ast <- hypothesis_parse(hypothesis)
      reparsed <- hypothesis_parse(hypothesis_render(ast))
      expect_identical(reparsed$statements[[1L]]$left$value,
                       ast$statements[[1L]]$left$value)
      expect_identical(reparsed$statements[[1L]]$left$expression,
                       ast$statements[[1L]]$left$expression)
      expect_identical(hypothesis_render(reparsed), hypothesis_render(ast))
    }
  }

  withr::local_options(OutDec = ",")
  ast <- hypothesis_parse("theta = 0.123456789")
  expect_identical(hypothesis_render(ast), "theta = 0.123456789")
  expect_identical(hypothesis_parse(hypothesis_render(ast)), ast)
})

test_that("hypothesis labels use scientific notation where fixed notation is long", {

  label <- BayesTools:::.hypothesis_number_label
  for(value in c(1e-300, -1e-300, 1e300, 1e22, .Machine$double.xmax, 2.5e-100)){
    expect_lt(nchar(label(value)), 25L)
    expect_identical(as.numeric(label(value)), value)
  }
  expect_identical(label(1e-300), "1e-300")
  expect_identical(label(1e300), "1e+300")

  # short and moderately long values keep their fixed labels
  expected <- c(`0.25` = "0.25", `-0.3` = "-0.3", `1e-10` = "0.0000000001", `1e5` = "100000",
                `1e15` = "1000000000000000", `0.1+0.2` = "0.30000000000000004")
  expect_identical(vapply(c(0.25, -0.3, 1e-10, 1e5, 1e15, 0.1 + 0.2), label, ""),
                   unname(expected))

  # rendered hypotheses and the complement labels of point statements stay short
  for(hypothesis in c("theta = 1e-300", "theta = 1e+300")){
    ast <- hypothesis_parse(hypothesis)
    expect_identical(hypothesis_render(ast), hypothesis)
    expect_lt(nchar(ast$statements[[1L]]$right$label), 25L)
    expect_identical(hypothesis_parse(hypothesis_render(ast)), ast)
  }
})

test_that("labels without a decimal text that reads back use the hexadecimal literal", {

  # Where R's long double is double (Apple silicon), R reads some doubles from
  # no decimal text of up to 17 significant digits; a reader that refuses
  # decimal text makes every value such a double.
  local_mocked_bindings(.hypothesis_read_number = function(text){
    if(grepl("0x", text, fixed = TRUE)) as.numeric(text) else NA_real_
  })
  for(value in c(-0.42 / 3, 0.25, 1e-300, .Machine$double.xmax)){
    label <- .hypothesis_number_label(value)
    expect_identical(label, sprintf("%a", value))
    expect_identical(as.numeric(label), value)
  }
  # R cannot read the hexadecimal literal of a subnormal value, which is refused
  for(value in c(2^-1074, -.Machine$double.xmin / 3)){
    expect_error(.hypothesis_number_label(value), class = "BayesTools_hypothesis_statement")
  }
  expect_error(.hypothesis_number_label(2^-1074), paste0(
    "The hypothesis value 4.9406564584124654e-324 is subnormal, and no text of ",
    "it reads back as the same double on this platform. Restate the hypothesis ",
    "with a value that is 0 or at least '.Machine$double.xmin' in magnitude."),
    fixed = TRUE)
  for(hypothesis in c("theta > 0x1.1eb851eb851ebp-3", "theta = -0x1.1eb851eb851ebp-3",
                      "theta + 0x1.1eb851eb851ebp-3 > 0")){
    ast <- hypothesis_parse(hypothesis)
    rendered <- hypothesis_render(ast)
    expect_match(rendered, "0x", fixed = TRUE)
    reparsed <- hypothesis_parse(rendered)
    expect_identical(reparsed$statements[[1L]]$left$value, ast$statements[[1L]]$left$value)
    expect_identical(reparsed$statements[[1L]]$left$expression, ast$statements[[1L]]$left$expression)
  }
})

test_that("hypothesis labels preserve input notation on each side", {

  sides <- function(text){
    statement <- hypothesis_parse(text)$statements[[1L]]
    c(statement$left$label, statement$right$label)
  }
  expect_identical(sides(" -.10   <=   `mu  vs  x` < 1e-1 "),
    c("-.10 <= `mu  vs  x` < 1e-1", "not (-.10 <= `mu  vs  x` < 1e-1)"))
  # one relation with the constant on the left reads parameter-left
  expect_identical(sides("0.00   ==   f[a  vs  b]"),
    c("f[a  vs  b] == 0.00", "f[a  vs  b] != 0.00"))
  expect_identical(sides("1e-1 < (mu)"), c("(mu) > 1e-1", "(mu) <= 1e-1"))
  expect_identical(sides("0   > `x < y` vs 0 = `x < y`"), c("`x < y` < 0", "`x < y` = 0"))
  expect_identical(sides("unconstrained vs .2 = mu"), c("unconstrained", "mu = .2"))
  expect_identical(sides("mu = nu"), c("mu = nu", "mu != nu"))
  expect_identical(sides("mu - nu < 0"), c("mu - nu < 0", "mu - nu >= 0"))
  expect_identical(sides("((abs(x=mu) < .10))"),
    c("((abs(x=mu) < .10))", "((abs(x=mu) >= .10))"))
  expect_identical(sides("f[a  vs  b] < .10   VS    unconstrained"),
    c("f[a  vs  b] < .10", "unconstrained"))
  expect_identical(sides("mu >= -.10   &   mu <= .10 vs !(-.10 <= mu <= .10)"),
    c("mu >= -.10 & mu <= .10", "!(-.10 <= mu <= .10)"))
})

test_that("expanded factor labels keep the supplied statement around the level", {

  level_label <- .hypothesis_model_level_label
  expect_identical(level_label("not (-.10 <= f <= .10)", "f", "[A]"),
                   "not (-.10 <= f[A] <= .10)")
  expect_identical(level_label("f[a  vs  b] + `f` + f2 + f >= .1", "f", "[A]"),
                   "f[a  vs  b] + `f[A]` + f2 + f[A] >= .1")
  expect_identical(level_label("((log(log)) >= 0.00)", "log", "[A]"),
                   "((log(log[A])) >= 0.00)")
  expect_identical(level_label("abs(x=x) > .1", "x", "[A]"), "abs(x=x[A]) > .1")
})

test_that("hypothesis labels render literals with shortest round-trip text", {

  hypothesis <- c(
    "theta > 0.2",
    "theta - 0.1 > 0.3 vs theta - 0.1 = 0.2",
    "exp(theta) > 1.1",
    "-theta^2 > -0.04",
    "theta > 1e-20",
    "theta > 0.30000000000000004"
  )
  ast <- hypothesis_parse(hypothesis)
  expect_identical(hypothesis_render(ast), hypothesis)
  expect_identical(
    vapply(ast$statements, function(statement) statement$right$label, ""),
    c("theta <= 0.2", "theta - 0.1 = 0.2", "exp(theta) <= 1.1",
      "-theta^2 <= -0.04", "theta <= 1e-20", "theta <= 0.30000000000000004")
  )
  expect_identical(hypothesis_parse(hypothesis_render(ast)), ast)

  # Exact values are retained where labels are shortened or not.
  precise <- hypothesis_parse("theta > 0.30000000000000004")$statements[[1L]]
  expect_identical(precise$left$expression$right$value, 0.1 + 0.2)
  expect_identical(
    .hypothesis_simple_parameter_comparison(precise$left, "theta")$value,
    0.1 + 0.2
  )

  rewritten <- hypothesis_rewrite(
    hypothesis_parse(c("theta > 0.2", "theta = 0.1 vs theta > 0.3")),
    c(theta = "phi")
  )
  expect_identical(
    lapply(rewritten$statements, function(statement){
      c(statement$left$label, statement$right$label)
    }),
    list(c("phi > 0.2", "phi <= 0.2"), c("phi = 0.1", "phi > 0.3"))
  )

  set.seed(1)
  out <- hypothesis_BF(
    stats::rnorm(2000, 0.3, 0.1),
    prior("normal", list(0, 1)),
    hypothesis = "theta > 0.2",
    parameter  = "theta"
  )
  expect_identical(out[["Null"]], "theta <= 0.2")
})

test_that("hypothesis parsing recognizes exact non-syntactic catalog aliases", {

  coordinates <- .bt_build_parameter_coordinates(columns = "theta")
  catalog     <- .bt_build_parameter_catalog(coordinates)
  quantity <- .bt_parameter_catalog_quantity(
    canonical_name = "(mu) random_total: var_prop(study)",
    namespace      = "mu",
    role           = "random_var_prop",
    component      = "random",
    owner_type     = "variance_allocation",
    owner_name     = "random_total",
    quantity       = "var_prop",
    arguments      = "study",
    source_type    = "composite",
    extraction_key = list(type = "test", dependencies = character())
  )
  quantity$provider    <- "RoBMA"
  quantity$quantity_id <- "RoBMA::random_fraction"
  aliases <- data.frame(
    alias       = "random_total: var_prop(study)",
    quantity_id = quantity$quantity_id,
    namespace   = quantity$namespace,
    component   = quantity$component,
    simplified  = FALSE,
    stringsAsFactors = FALSE
  )
  catalog <- parameter_catalog_extend(
    catalog,
    quantities = quantity,
    aliases    = aliases,
    provider   = "RoBMA"
  )
  hypothesis <- c(
    "random_total: var_prop(study) != 0 vs random_total: var_prop(study) = 0",
    "random_total: var_prop(study) != 1 vs random_total: var_prop(study) = 1"
  )

  ast <- hypothesis_parse(
    hypothesis,
    catalog   = catalog,
    component = "random"
  )

  expect_identical(
    hypothesis_symbols(ast),
    "random_total: var_prop(study)"
  )
  expect_identical(
    hypothesis_render(ast),
    gsub(
      "random_total: var_prop(study)",
      "`random_total: var_prop(study)`",
      hypothesis,
      fixed = TRUE
    )
  )
  expect_identical(
    hypothesis_render(hypothesis_parse(
      hypothesis_render(ast),
      catalog   = catalog,
      component = "random"
    )),
    hypothesis_render(ast)
  )
  expect_error(
    hypothesis_parse(hypothesis, component = "random"),
    "require 'catalog'",
    fixed = TRUE
  )
  expect_error(
    hypothesis_parse("theta > 0", simplify_names = TRUE),
    "'simplify_names = TRUE' requires 'catalog'.",
    fixed = TRUE
  )
})

test_that("catalog aliases containing brackets resolve as whole symbols", {

  data <- data.frame(
    f = factor(c("a", "b", "c", "a", "b", "c")),
    g = factor(c("u", "v", "u", "v", "u", "v")),
    x = c(1, 2, 3, 4, 5, 6)
  )
  formula_result <- JAGS_formula(~ f * g + x, "mu", data, list(
    intercept = prior("normal", list(0, 1)),
    f = prior_factor("normal", list(0, 1), contrast = "treatment"),
    g = prior_factor("normal", list(0, 1), contrast = "treatment"),
    x = prior("normal", list(0, 1)),
    "f:g" = prior_factor("normal", list(0, 1), contrast = "treatment")
  ))
  coordinates <- unlist(lapply(names(formula_result$prior_list), function(name){
    prior <- formula_result$prior_list[[name]]
    if(is.prior.factor(prior)){
      .JAGS_prior_factor_names(name, prior)
    }else{
      name
    }
  }), use.names = FALSE)
  coordinates <- .bt_build_parameter_coordinates(
    columns = coordinates,
    prior_list = formula_result$prior_list,
    formula_design = list(mu = formula_result$formula_design)
  )
  catalog <- .bt_build_parameter_catalog(
    coordinates,
    formula_result$prior_list,
    list(mu = formula_result$formula_design)
  )
  resolved_names <- function(hypothesis, ...){
    ast <- hypothesis_parse(hypothesis, catalog = catalog, namespace = "mu")
    unique(hypothesis_resolve(ast, catalog, namespace = "mu", ...)$
             occurrences$canonical_name)
  }

  # Exact aliases with brackets (canonical names and display labels). The
  # bracket holds the level label: `mu_f[b]` is level "b", and the backend
  # coordinate `mu_f[1]` (the same level cell) is not a public selector.
  expect_identical(resolved_names("mu_f[b] > 0"), "mu_f[b]")
  expect_error(resolved_names("mu_f[1] > 0"),
               class = "BayesTools_parameter_not_found")
  expect_identical(resolved_names("(mu) f[b] > 0"), "mu_f[b]")
  expect_identical(resolved_names("mu_f[b] > mu_f[c]"),
                   c("mu_f[b]", "mu_f[c]"))
  expect_identical(resolved_names("(mu) f[b] - (mu) f[c] = 0"),
                   c("mu_f[b]", "mu_f[c]"))
  expect_identical(resolved_names("mu_f[b] > 0", component = "b"), "mu_f[b]")
  # Parameter-level splitting remains available.
  expect_identical(resolved_names("f[c] > 0"), "mu_f[c]")

  # A non-syntactic alias followed by a level is not quoted on its own.
  for(hypothesis in c("f:g[f=b, g=v] > 0", "f:g[ f=b, g=v ] > 0")){
    ast <- hypothesis_parse(hypothesis, catalog = catalog, namespace = "mu")
    expect_identical(hypothesis_render(ast), "`f:g[f=b, g=v]` > 0",
                     info = hypothesis)
    expect_identical(resolved_names(hypothesis), "mu_f__xXx__g[f=b, g=v]",
                     info = hypothesis)
  }
  expect_identical(
    hypothesis_render(hypothesis_parse(
      "f:g[f=b,g=v] > 0", catalog = catalog, namespace = "mu"
    )),
    hypothesis_render(hypothesis_parse("f:g[f=b,g=v] > 0"))
  )
})

test_that("bracketed level names parse without splitting interaction symbols", {

  # Level names containing brackets (cut() intervals) are level references.
  levels <- hypothesis_parse_level_reference(
    c("`mu[(0,1]]`", "`mu[[0,1)]`", "`mu[[0,1]]`")
  )
  expect_identical(levels$parameter, rep("mu", 3L))
  expect_identical(levels$level, c("(0,1]", "[0,1)", "[0,1]"))
  expect_true(all(levels$direct))

  # Interaction names with several bracket groups remain single symbols.
  interactions <- c("mu_f[dif: a]__xXx__g[dif: u]",
                    "mu_a[a1]__xXx__year__xXx__b[b1]")
  ast <- hypothesis_parse(paste0("`", interactions[1L], "` > `",
                                 interactions[2L], "`"))
  expect_identical(hypothesis_symbols(ast), interactions)
  occurrences <- hypothesis_symbols(ast, occurrences = TRUE)
  expect_true(all(is.na(occurrences$level)))
  expect_identical(unique(occurrences$parameter), interactions)
  expect_identical(
    hypothesis_render(hypothesis_rewrite(ast, setNames("z", interactions[1L]))),
    paste0("z > `", interactions[2L], "`")
  )
  expect_false(any(hypothesis_parse_level_reference(
    paste0("`", interactions, "`")
  )$direct))
})

test_that("hypothesis rewriting edits exact symbol roots only", {

  ast <- hypothesis_parse(
    "a + aa + `a b` + abs(theta) > `a[level a]`"
  )
  rewritten <- hypothesis_rewrite(ast, c(a = "new root"))
  rendered <- hypothesis_render(rewritten)

  expect_match(rendered, "`new root` + aa + `a b` + abs(theta)",
               fixed = TRUE)
  expect_match(rendered, "`new root[level a]`", fixed = TRUE)
  expect_identical(
    hypothesis_symbols(rewritten),
    c("new root", "aa", "a b", "theta")
  )
  expect_error(
    hypothesis_rewrite(ast, c(a = "aa")),
    "duplicate or colliding"
  )
  expect_error(
    hypothesis_rewrite(ast, c(missing = "new")),
    "unknown hypothesis symbol"
  )
  expect_error(
    hypothesis_rewrite(ast, c(a = "new[level]")),
    "preserve their exact identity"
  )

  reserved <- hypothesis_rewrite(
    hypothesis_parse("theta > 0"),
    c(theta = "TRUE")
  )
  expect_identical(hypothesis_render(reserved), "`TRUE` > 0")

  qualified <- hypothesis_rewrite(
    hypothesis_parse("mu - fac[A] > 0"),
    c(fac = "mu")
  )
  expect_identical(hypothesis_render(qualified), "mu - `mu[A]` > 0")
  expect_identical(
    unique(hypothesis_symbols(qualified, occurrences = TRUE)$symbol),
    c("mu", "mu[A]")
  )
  expect_error(
    hypothesis_rewrite(hypothesis_parse("mu[A] - fac[A] > 0"),
                       c(fac = "mu")),
    "Rewrite mapping creates duplicate or colliding hypothesis symbols.",
    fixed = TRUE
  )
})

test_that("hypothesis resolution delegates ambiguity to the catalog", {

  coordinates <- .bt_build_parameter_coordinates(columns = "theta")
  catalog <- .bt_build_parameter_catalog(coordinates)
  location <- .bt_parameter_catalog_quantity(
    canonical_name = "effect_location",
    namespace = "location",
    role = "coefficient",
    extraction_key = list(type = "test", dependencies = character())
  )
  scale <- .bt_parameter_catalog_quantity(
    canonical_name = "effect_scale",
    namespace = "scale",
    role = "coefficient",
    extraction_key = list(type = "test", dependencies = character())
  )
  quantities <- rbind(location, scale)
  quantities$provider <- "RoBMA"
  quantities$quantity_id <- c("RoBMA::location", "RoBMA::scale")
  aliases <- data.frame(
    alias = c("effect", "effect"),
    quantity_id = quantities$quantity_id,
    namespace = quantities$namespace,
    component = c("", ""),
    simplified = c(FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  catalog <- parameter_catalog_extend(
    catalog,
    quantities = quantities,
    aliases = aliases,
    provider = "RoBMA"
  )
  ast <- hypothesis_parse("effect > 0")

  condition <- tryCatch(
    hypothesis_resolve(ast, catalog),
    error = identity
  )
  expect_s3_class(condition, "BayesTools_parameter_ambiguous")
  expect_identical(condition$alias, "effect")
  expect_setequal(
    condition$candidates$quantity_id,
    c("RoBMA::location", "RoBMA::scale")
  )

  resolved <- hypothesis_resolve(ast, catalog, namespace = "scale")
  effect <- resolved$occurrences[
    resolved$occurrences$parameter == "effect",
    ,
    drop = FALSE
  ]
  direct <- parameter_catalog_resolve(catalog, "effect", namespace = "scale")
  expect_identical(resolved$schema_version, 1L)
  expect_true(all(effect$quantity_id == direct$quantity_id))
  expect_true(all(effect$canonical_name == "effect_scale"))
  expect_error(
    hypothesis_resolve(hypothesis_parse("missing > 0"), catalog),
    class = "BayesTools_parameter_not_found"
  )
})

test_that("hypothesis resolution classes statements without parameter symbols", {

  catalog <- .bt_build_parameter_catalog(
    .bt_build_parameter_coordinates(columns = "theta")
  )
  for(hypothesis in c("1 > 0", "0 = 0", "2 > 1 & 1 > 0", "1 = 0 vs 2 > 1")){
    condition <- tryCatch(
      hypothesis_resolve(hypothesis_parse(hypothesis), catalog),
      error = identity
    )
    expect_identical(
      class(condition),
      c("BayesTools_hypothesis_no_parameters",
        "BayesTools_parameter_resolution_error", "error", "condition"),
      info = hypothesis
    )
    expect_identical(
      conditionMessage(condition),
      "The hypothesis contains no parameter symbols to resolve.",
      info = hypothesis
    )
  }
})

test_that("public reference helpers agree with AST nodes", {

  hypothesis <- c(
    "theta[level A] = 0",
    "theta + phi != -1",
    "theta = 0 vs phi != 1"
  )
  references <- hypothesis_parse_point_reference(hypothesis)
  ast <- hypothesis_parse(hypothesis)

  expect_identical(references$direct, c(TRUE, FALSE, TRUE, TRUE))
  expect_identical(references$parameter,
                   c("theta", NA_character_, "theta", "phi"))
  expect_identical(references$level,
                   c("level A", NA_character_, NA_character_, NA_character_))
  expect_identical(
    references$operator,
    vapply(
      list(
        ast$statements[[1L]]$left,
        ast$statements[[2L]]$left,
        ast$statements[[3L]]$left,
        ast$statements[[3L]]$right
      ),
      function(side) if(side$type == "point") "=" else "!=",
      character(1)
    )
  )

  precise <- hypothesis_parse("theta = 0.701406683025")
  precise_reference <- hypothesis_parse_point_reference(precise)
  expect_identical(
    precise_reference$value,
    precise$statements[[1L]]$left$value
  )
})

test_that("hypothesis BF consumes validated ASTs without changing results", {

  prior <- seq(-2, 2, length.out = 201)
  posterior <- seq(-1.8, 2.2, length.out = 201)
  text <- "theta = 0"
  ast <- hypothesis_parse(text)
  arguments <- list(
    posterior = posterior,
    prior = prior,
    parameter = "theta",
    density_method = "normal",
    include_densities = TRUE,
    include_method = TRUE
  )

  # raw prior draws: the prior ordinate is an inexact normal estimate
  expect_warning(
    from_text <- do.call(hypothesis_BF, c(arguments, list(hypothesis = text))),
    class = "BayesTools_inexact_ordinate"
  )
  expect_warning(
    from_ast <- do.call(hypothesis_BF, c(arguments, list(hypothesis = ast))),
    class = "BayesTools_inexact_ordinate"
  )
  expect_identical(from_ast, from_text)

  expect_identical(unserialize(serialize(ast, NULL)), ast)
  stale <- ast
  stale$schema_version <- 2L
  expect_error(
    hypothesis_render(stale),
    "missing or unsupported"
  )
  malformed <- unclass(ast)
  expect_error(
    hypothesis_BF(posterior, prior, malformed, parameter = "theta"),
    "'hypothesis'"
  )
})

# Reference: the validator without its memo, which is the pre-memo behaviour.
test_that("an AST is validated once per content and modifications are rechecked", {

  .BayesTools_private$content_memo <- NULL
  withr::defer(.BayesTools_private$content_memo <- NULL)
  original <- .bt_validate_hypothesis_ast_uncached
  calls <- 0L
  testthat::local_mocked_bindings(
    .bt_validate_hypothesis_ast_uncached = function(ast){
      calls <<- calls + 1L
      original(ast)
    },
    .package = "BayesTools"
  )

  # the constructor validates, so the object is known to every later call
  ast <- hypothesis_parse(c("theta > 0", "abs(phi) + 1 = 2 vs phi != 1"))
  expect_identical(calls, 1L)
  for(i in 1:3){
    hypothesis_render(ast)
    hypothesis_symbols(ast, occurrences = TRUE)
  }
  expect_identical(calls, 1L)
  # an equal copy (as after saving and loading) is recognised too
  expect_identical(hypothesis_render(unserialize(serialize(ast, NULL))), hypothesis_render(ast))
  expect_identical(calls, 1L)

  # a modified AST is never covered by the original: invalid ones fail on every
  # call, and the memo and the unmemoized validator agree on the refusal
  wrong_source <- ast
  wrong_source$statements[[1L]]$source <- "phi > 0"
  wrong_side <- ast
  wrong_side$statements[[2L]]$left$label <- ""
  wrong_node <- ast
  wrong_node$statements[[1L]]$left$expression$type <- "unknown"
  wrong_version <- ast
  wrong_version$schema_version <- 2L
  tampered <- list(
    source = wrong_source, side = wrong_side, node = wrong_node,
    version = wrong_version
  )
  for(name in names(tampered)){
    for(i in 1:2){
      memoized <- tryCatch(hypothesis_render(tampered[[name]]), error = identity)
      unmemoized <- tryCatch(original(tampered[[name]]), error = identity)
      expect_s3_class(memoized, "error")
      expect_identical(conditionMessage(memoized), conditionMessage(unmemoized))
    }
  }
  # one check per refusal and repetition (the reference validator is not counted)
  expect_identical(calls, 1L + 2L * length(tampered))
  # the original is still recognised after the refused modifications
  before <- calls
  hypothesis_render(ast)
  expect_identical(calls, before)

  # a valid modification is checked (once) when it is made
  rewritten <- hypothesis_rewrite(ast, c(theta = "eta"))
  before <- calls
  expect_identical(
    hypothesis_render(rewritten),
    c("eta > 0", "abs(phi) + 1 = 2 vs phi != 1")
  )
  expect_identical(calls, before)
})
test_that("empty level references retain the documented column types", {

  result <- hypothesis_parse_level_reference(character())
  expect_identical(result, data.frame(input = character(), symbol = character(),
    parameter = character(), level = character(), direct = logical(), stringsAsFactors = FALSE))
  expect_identical(hypothesis_parse_level_reference("theta[a]")$direct, TRUE)
})


test_that("bracket whitespace is canonical throughout level-reference trees", {

  hypotheses <- c("`mu[ a ]` > 0", "(2 * `mu[ a ]` + 1) > 0",
    "!(`mu[ a ]` <= 0) & (`mu[ b ]` / 2 > -1)")
  canonical <- gsub("[ a ]", "[a]", gsub("[ b ]", "[b]", hypotheses, fixed = TRUE), fixed = TRUE)
  for(i in seq_along(hypotheses)){
    ast <- hypothesis_parse(hypotheses[[i]])
    expect_identical(hypothesis_render(ast), hypothesis_render(hypothesis_parse(canonical[[i]])))
    occurrences <- hypothesis_symbols(ast, occurrences = TRUE)
    expect_true(all(occurrences$level %in% c("a", "b")))
    rewritten <- hypothesis_rewrite(ast, c(mu = "location"))
    expect_identical(hypothesis_symbols(rewritten), "location")
    expect_identical(hypothesis_render(hypothesis_parse(hypothesis_render(rewritten))), hypothesis_render(rewritten))
  }
  reference <- hypothesis_parse_level_reference("`mu[ a ]`")
  canonical_reference <- hypothesis_parse_level_reference("`mu[a]`")
  expect_identical(reference[, setdiff(names(reference), "input")],
    canonical_reference[, setdiff(names(canonical_reference), "input")])
  expect_identical(reference$input, "`mu[ a ]`")
  expect_identical(canonical_reference$input, "`mu[a]`")
  fixture <- ordered_plot_test_fixture(prior("normal", list(0, 1)), c(.25, .75),
    levels = c("a", "b", "c"))
  marginal <- marginal_posterior(fixture$samples, "mu_f", use_formula = FALSE, prior_samples = TRUE)
  run <- function(text) hypothesis_BF(marginal, hypothesis = text, parameter = "mu_f", seed = 17)
  expect_identical(attr(run("`mu_f[ b ]` > 0"), "raw_log_BF"),
    attr(run("`mu_f[b]` > 0"), "raw_log_BF"))
  expect_identical(hypothesis_symbols(hypothesis_parse("ordinary_name > 0")), "ordinary_name")
})

test_that("a leading-dot root is a level-reference root", {

  for(text in c(".mu[A] > 0", ".mu [A] > 0", "`.mu[A]` > 0")){
    ast <- hypothesis_parse(text)
    occurrences <- hypothesis_symbols(ast, occurrences = TRUE)
    expect_identical(unique(occurrences$parameter), ".mu", info = text)
    expect_identical(unique(occurrences$level), "A", info = text)
    expect_identical(hypothesis_render(ast), "`.mu[A]` > 0", info = text)
  }
  ast <- hypothesis_parse(".mu[A] = .mu[B]")
  expect_identical(hypothesis_symbols(ast), ".mu")
  expect_identical(hypothesis_symbols(ast, occurrences = TRUE)$level[1:2], c("A", "B"))
  rewritten <- hypothesis_rewrite(ast, c(.mu = "location"))
  expect_identical(hypothesis_symbols(rewritten), "location")
  expect_identical(hypothesis_normalize_level_references(".mu[A] + x.y[B] > a.mu[C]"),
                   "`.mu[A]` + `x.y[B]` > `a.mu[C]`")
  # a bare dotted name is unchanged
  expect_identical(hypothesis_render(hypothesis_parse(".mu = 0")), ".mu = 0")
})

test_that("white space before the bracket is dropped inside backticks as outside", {

  plain <- hypothesis_parse("mu[A] > 0")
  for(text in c("mu [A] > 0", "`mu [A]` > 0", "`mu  [A]` > 0", "`mu [ A ]` > 0")){
    ast <- hypothesis_parse(text)
    expect_identical(hypothesis_render(ast), hypothesis_render(plain), info = text)
    occurrences <- hypothesis_symbols(ast, occurrences = TRUE)
    expect_identical(unique(occurrences$parameter), "mu", info = text)
  }
  reference <- hypothesis_parse_level_reference(c("mu [A]", "`mu [A]`", "`mu[A]`"))
  expect_identical(reference$parameter, rep("mu", 3L))
  expect_identical(reference$symbol, rep("mu[A]", 3L))
  # a space inside a root stays
  expect_identical(hypothesis_parse_level_reference("`my parameter [A]`")$parameter, "my parameter")
})

test_that("rewrite targets must keep their identity as the root of a level reference", {

  levels <- hypothesis_parse("f[A] > f[B]")
  bare <- hypothesis_parse("f > 0")
  for(root in c("g[h", "mu_f[dif: a]__xXx__g", "g ")){
    expect_error(hypothesis_rewrite(levels, c(f = root)),
                 "preserve their exact identity through rendering and parsing", fixed = TRUE)
  }
  # a bare symbol keeps accepting roots that only round trip as symbols
  expect_identical(hypothesis_symbols(hypothesis_rewrite(bare, c(f = "mu_f[dif: a]__xXx__g"))),
                   "mu_f[dif: a]__xXx__g")
  expect_identical(hypothesis_symbols(hypothesis_rewrite(bare, c(f = "g[h"))), "g[h")
  # ordinary roots are rewritten in both forms
  expect_identical(hypothesis_symbols(hypothesis_rewrite(levels, c(f = "my root"))), "my root")
  expect_identical(hypothesis_render(hypothesis_rewrite(levels, c(f = "g.h"))), "`g.h[A]` > `g.h[B]`")
})

test_that("the AST schema lists the payload fields of every node type", {

  schema <- hypothesis_ast_schema()
  expect_identical(anyDuplicated(schema[c("object", "field")]), 0L)
  node_fields <- schema$field[schema$object == "node"]
  expect_true(all(c("type", "source", "operator", "name", "parameter", "level", "value",
                    "expression", "left", "right", "arguments") %in% node_fields))
  ast <- hypothesis_parse(c("theta + 2 * abs(phi) > 1 & !(mu[a] <= .5)", "mu[a] - theta^2 = 0 vs (theta) > 3"))
  nodes <- list()
  collect <- function(node){
    nodes[[length(nodes) + 1L]] <<- node
    for(field in c("expression", "left", "right")) if(is.list(node[[field]])) collect(node[[field]])
    for(argument in node$arguments) collect(argument)
  }
  for(statement in ast$statements) for(side in c("left", "right")) collect(statement[[side]]$expression)
  types <- unique(vapply(nodes, `[[`, "", "type"))
  expect_true(all(c("literal", "symbol", "level_reference", "parentheses", "arithmetic", "function",
                    "comparison", "boolean", "negation") %in% types))
  expect_true(all(unlist(lapply(nodes, names)) %in% node_fields))
  expect_length(schema$field, length(schema$type))
  expect_length(schema$field, length(schema$description))
})
