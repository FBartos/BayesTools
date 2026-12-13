skip_if_not_test_profile("unit")

# ============================================================================ #
# TEST FILE: JAGS Formula - 'multiply_by' on random-effect SD priors
# ============================================================================ #
#
# PURPOSE:
#   A random-effect SD prior with a 'multiply_by' multiplier m states the
#   prior in units of m: the SD parameter keeps its declared prior and is
#   reported on that scale, while the block's effective SD
#   ('<stem>_xRE_STDx[j] = m * sd') scales the random effects. The tests cover
#   the compiled syntax and stored record of each accepted route, the refused
#   routes, the rebuild of designs saved with and without applied multipliers,
#   the scale identity of a numeric multiplier, and the consumers: every
#   evaluation of the random effects equals that of the model whose SD
#   parameter is the effective SD, while summaries, the catalog and prior
#   densities report the declared SD.
# ============================================================================ #

.rm_data <- function(){

  set.seed(11)
  data <- data.frame(
    x = stats::rnorm(96), g = factor(rep(letters[1:8], each = 12)),
    f = factor(rep(c("p", "q", "r"), length.out = 96)),
    t = factor(rep(1:4, length.out = 96)), time = rep(1:4, length.out = 96),
    h = factor(rep(c("u", "v", "w"), each = 32))
  )
  data$m <- data$f
  stats::contrasts(data$m) <- "contr.meandif"
  data
}

.rm_sd <- function() prior("normal", list(0, 1), list(0, Inf))

.rm_scaled <- function(p, multiplier = "sigma"){

  attr(p, "multiply_by") <- multiplier
  p
}

.rm_compile <- function(formula, specification, data = .rm_data(),
                        priors = list(intercept = prior("normal", list(0, 1)))){

  suppressMessages(JAGS_formula(formula, "mu", data, priors, prior_random = specification))
}

# the assignments of the effective SD vectors of the compiled blocks
.rm_sd_lines <- function(compiled){

  lines <- trimws(strsplit(compiled$formula_syntax, "\n", fixed = TRUE)[[1L]])
  grep("_xRE_STDx\\[[0-9]+\\] = ", lines, value = TRUE)
}

.rm_refusal <- function(expr){

  condition <- tryCatch(expr, error = identity)
  expect_identical(
    class(condition),
    c("BayesTools_random_effects_multiply_by", "BayesTools_random_effects_error",
      "simpleError", "error", "condition")
  )
  condition
}

# A synthetic fit of a compiled formula: prior draws of its priors (and of
# 'extra' priors such as 'sigma') with standard-normal latent effects of its
# sampled blocks, or the supplied 'draws'.
.rm_fit <- function(compiled, extra = list(), draws = NULL, n = 40L, seed = 1L){

  prior_list <- c(compiled$prior_list, extra)
  if(is.null(draws)){
    draws <- .generate_prior_sample_matrix(prior_list, n, seed = seed)
    set.seed(seed)
    for(term in compiled$formula_design$random_effects){
      latent <- as.vector(.bt_random_effect_latent_names(term, term$n_groups, term$n_columns))
      draws <- cbind(draws, matrix(stats::rnorm(n * length(latent)), n, length(latent),
                                   dimnames = list(NULL, latent)))
      if(is.list(term$correlation) && identical(term$correlation$type, "lkj")){
        primitives <- .bt_random_effect_lkj_primitive_names(term, term$n_columns)
        draws <- cbind(draws, matrix(stats::runif(n * length(primitives)), n, length(primitives),
                                     dimnames = list(NULL, primitives)))
      }
    }
  }
  .parameter_catalog_test_fit(
    coda::mcmc.list(coda::mcmc(draws)), prior_list,
    formula_design = list(mu = compiled$formula_design),
    formula_scale = if(length(compiled$formula_scale) > 0L) list(mu = compiled$formula_scale)
  )
}

.rm_draws <- function(fit) as.matrix(coda::as.mcmc.list(fit)[[1L]])

test_that("an SD multiplier multiplies the effective SD of every route that accepts it", {

  sd_prior <- .rm_sd()
  slab <- function(p) prior_spike_and_slab(p, prior_inclusion = prior("beta", list(1, 1)))
  zero_or <- function(p) prior_mixture(list(prior("spike", list(0)), p), is_null = c(TRUE, FALSE))
  terms_block <- function(...) prior_random(g = random_block(sd = sd_prior, terms = list(...)))
  allocation <- function(sd) prior_random(allocation = random_variance_allocation(
    "total", terms = c("g", "h"), sd = sd))
  component_allocation <- function(sd) prior_random(allocation = random_variance_allocation(
    "total", terms = "g", sd = sd, target = "sd_component"))
  structured <- function(structure, index = "t"){
    stats::as.formula(paste0("~ 1 + ", structure, "(", index, " | g)"))
  }
  shared <- function(formula, sd = sd_prior, multiplier = "sigma"){
    list(formula, prior_random(sd = sd), prior_random(sd = .rm_scaled(sd, multiplier)), multiplier)
  }
  # each route: the formula, the specification without and with the
  # multiplier, and the multiplier
  routes <- list(
    "shared sd, (1 | g)"        = shared(~ 1 + (1 | g)),
    "numeric multiplier"        = shared(~ 1 + (1 | g), multiplier = 2.5),
    "shared sd, (0 + x | g)"    = shared(~ 1 + (0 + x | g)),
    "shared sd, (1 + x | g)"    = shared(~ 1 + (1 + x | g)),
    "shared sd, (1 + x || g)"   = shared(~ 1 + (1 + x || g)),
    "factor term, (0 + f | g)"  = shared(~ 1 + (0 + f | g)),
    "factor term, (1 + f || g)" = shared(~ 1 + (1 + f || g)),
    "exchangeable unit"         = shared(~ 1 + diag(1 + m | g)),
    "random_block(sd)"          = list(~ 1 + (1 | g), prior_random(g = random_block(sd = sd_prior)),
                                       prior_random(g = random_block(sd = .rm_scaled(sd_prior))), "sigma"),
    "random_covariance(sd)"     = list(~ 1 + (1 | g), prior_random(covariance = random_covariance(sd = sd_prior)),
                                       prior_random(covariance = random_covariance(sd = .rm_scaled(sd_prior))), "sigma"),
    "id()"                      = shared(~ 1 + id(1 + x | g)),
    "diag(hom = TRUE)"          = shared(~ 1 + diag(1 + x | g, hom = TRUE)),
    "us()"                      = shared(~ 1 + us(1 + x | g)),
    "cs()"                      = shared(structured("cs")),
    "hcs()"                     = shared(structured("hcs")),
    "hcs(), terms"              = list(structured("hcs"), terms_block(t = sd_prior),
                                       terms_block(t = .rm_scaled(sd_prior)), "sigma"),
    "ar1()"                     = shared(structured("ar1")),
    "har()"                     = shared(structured("har")),
    "car()"                     = shared(structured("car", "time")),
    "spike-and-slab"            = shared(~ 1 + (1 | g), sd = slab(sd_prior)),
    "mixture"                   = shared(~ 1 + (1 + x | g), sd = zero_or(sd_prior)),
    "ordered"                   = list(~ 1 + (0 + f || g), terms_block(f = prior_ordered(sd_prior)),
                                       terms_block(f = .rm_scaled(prior_ordered(sd_prior))), "sigma"),
    "allocation total"          = list(~ 1 + (1 | g) + (1 | h), allocation(sd_prior),
                                       allocation(.rm_scaled(sd_prior)), "sigma"),
    "allocation total, slab"    = list(~ 1 + (1 | g) + (1 | h), allocation(slab(sd_prior)),
                                       allocation(.rm_scaled(slab(sd_prior), 3)), 3),
    "sd_component allocation"   = list(~ 1 + (1 + x || g), component_allocation(sd_prior),
                                       component_allocation(.rm_scaled(sd_prior)), "sigma")
  )

  problems <- expectation_problems(for(route in names(routes)){
    case <- routes[[route]]
    plain <- .rm_compile(case[[1L]], case[[2L]])
    scaled <- .rm_compile(case[[1L]], case[[3L]])
    multiplier <- if(is.numeric(case[[4L]])) format(case[[4L]], digits = 17) else case[[4L]]
    # every column's effective SD is the multiplier times its SD parameter
    plain_lines <- .rm_sd_lines(plain)
    expect_gt(length(plain_lines), 0L, label = route)
    expect_identical(
      .rm_sd_lines(scaled),
      sub(" = ", paste0(" = ", multiplier, " * "), plain_lines, fixed = TRUE),
      info = route
    )
    # and nothing else of the model changes
    expect_identical(
      gsub(paste0("= ", multiplier, " * "), "= ", scaled$formula_syntax, fixed = TRUE),
      plain$formula_syntax, info = route
    )
    expect_identical(scaled$data, plain$data, info = route)
    expect_identical(names(scaled$prior_list), names(plain$prior_list), info = route)
    # the block records its multipliers, the plain block none
    for(i in seq_along(scaled$formula_design$random_effects)){
      term <- scaled$formula_design$random_effects[[i]]
      expect_identical(term$sd_multiply_by, rep(list(case[[4L]]), term$n_columns), info = route)
      expect_identical(plain$formula_design$random_effects[[i]]$sd_multiply_by,
                       vector("list", term$n_columns), info = route)
    }
  })
  expect_identical(problems, character())
})

test_that("the SDs of one block may have different multipliers", {

  sd_prior <- .rm_sd()
  compiled <- .rm_compile(~ 1 + (1 + x + f || g), prior_random(g = random_block(
    sd = sd_prior, terms = list(intercept = .rm_scaled(sd_prior, 2), x = .rm_scaled(sd_prior, "sigma")))))
  term <- compiled$formula_design$random_effects[[1L]]
  expect_identical(term$sd_multiply_by, list(2, "sigma", NULL, NULL))
  expect_identical(.rm_sd_lines(compiled), c(
    "mu__xREx__g_xRE_STDx[1] = 2 * mu__xREx__g_intercept",
    "mu__xREx__g_xRE_STDx[2] = sigma * mu__xREx__g_x",
    "mu__xREx__g_xRE_STDx[3] = mu__xREx__g_f[1]",
    "mu__xREx__g_xRE_STDx[4] = mu__xREx__g_f[2]"
  ))
  # the stored SD priors keep their multiplier as metadata
  expect_identical(attr(compiled$prior_list$mu__xREx__g_intercept, "multiply_by"), 2)
  expect_identical(attr(compiled$prior_list$mu__xREx__g_x, "multiply_by"), "sigma")
  expect_identical(.bt_formula_design_random_sd_multiplier_parameters(compiled$formula_design), "sigma")
})

test_that("every compile mode and parameterization reads the effective SD", {

  data <- .rm_data()
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  sd_prior <- .rm_scaled(.rm_sd())
  compile <- function(formula, specification, random_effects_compile = NULL){
    suppressMessages(JAGS_formula(formula, "mu", data, priors, prior_random = specification,
                                  random_effects_compile = random_effects_compile))
  }
  cases <- list(
    noncentered   = compile(~ x + (1 + x | g), prior_random(sd = sd_prior)),
    centered      = compile(~ x + (1 + x || g), prior_random(g = random_block(sd = sd_prior, parameterization = "centered"))),
    mean_centered = compile(~ x + (1 + x || g), prior_random(g = random_block(sd = sd_prior, parameterization = "mean_centered"))),
    marginalized  = compile(~ x + (1 + x || g), prior_random(sd = sd_prior),
                            random_effects_compile = random_effects_compile(marginalized = "g"))
  )
  for(case in names(cases)){
    compiled <- cases[[case]]
    term <- compiled$formula_design$random_effects[[1L]]
    if(!identical(case, "marginalized")){
      expect_identical(term$parameterization_resolved, case, info = case)
    }
    expect_identical(.rm_sd_lines(compiled), c(
      "mu__xREx__g_xRE_STDx[1] = sigma * mu__xREx__g_intercept",
      "mu__xREx__g_xRE_STDx[2] = sigma * mu__xREx__g_x"
    ), info = case)
    # the latent effects, coefficients and covariances (of a marginalized
    # block, the marginal covariance syntax) read only the effective SD
    # vector, never the SD parameters
    syntax <- compiled$formula_syntax
    if(identical(case, "marginalized")){
      syntax <- paste(c(syntax, JAGS_formula_random_marginal_covariance(
        compiled$formula_design, row_blocks = list(seq_len(nrow(data))))$syntax), collapse = "\n")
    }
    lines <- strsplit(syntax, "\n", fixed = TRUE)[[1L]]
    readers <- grep("mu__xREx__g_(intercept|x)\\b", lines, value = TRUE)
    expect_true(all(grepl("_xRE_STDx\\[[0-9]+\\] = ", readers)), info = case)
    expect_true(any(grepl("mu__xREx__g_xRE_STDx[", lines[!grepl("_xRE_STDx\\[[0-9]+\\] = ", lines)], fixed = TRUE)),
                info = case)
  }
})

test_that("multipliers stay refused on correlations, allocation weights and gates, inclusion priors and components", {

  sd_prior <- .rm_sd()
  component <- function(p, i){
    p[[i]] <- .rm_scaled(p[[i]])
    p
  }
  slab <- function(p, inclusion = prior("beta", list(1, 1))) prior_spike_and_slab(p, prior_inclusion = inclusion)
  zero_or <- function(p) prior_mixture(list(prior("spike", list(0)), p), is_null = c(TRUE, FALSE))
  weights <- prior("dirichlet", list(alpha = c(1, 1)))
  allocation <- function(sd = sd_prior, weights = NULL, inclusion = NULL){
    prior_random(allocation = random_variance_allocation(
      "total", terms = c("g", "h"), sd = sd, weights = weights, inclusion = inclusion))
  }
  terms_block <- function(...) prior_random(g = random_block(sd = sd_prior, terms = list(...)))
  rho_prior <- prior("beta", list(2, 2))
  refused <- list(
    "spike-and-slab, slab"      = list(~ 1 + (1 | g), prior_random(sd = component(slab(sd_prior), 1L))),
    "spike-and-slab, spike"     = list(~ 1 + (1 + x | g), prior_random(sd = component(slab(sd_prior), 2L))),
    "spike-and-slab, inclusion" = list(~ 1 + (1 | g), prior_random(sd = slab(sd_prior, .rm_scaled(prior("beta", list(1, 1)))))),
    "mixture, component"        = list(~ 1 + (1 + x | g), prior_random(sd = component(zero_or(sd_prior), 2L))),
    "ordered, total"            = list(~ 1 + (1 + f || g), terms_block(f = prior_ordered(.rm_scaled(sd_prior)))),
    "ordered, allocation"       = list(~ 1 + (1 + f || g), terms_block(f = prior_ordered(sd_prior, allocation = .rm_scaled(weights)))),
    "allocation total, slab"    = list(~ 1 + (1 | g) + (1 | h), allocation(sd = component(slab(sd_prior), 1L))),
    "allocation total, inclusion" = list(~ 1 + (1 | g) + (1 | h), allocation(sd = slab(sd_prior, .rm_scaled(prior("beta", list(1, 1)))))),
    "allocation weights"        = list(~ 1 + (1 | g) + (1 | h), allocation(weights = .rm_scaled(weights))),
    "allocation inclusion"      = list(~ 1 + (1 | g) + (1 | h), allocation(inclusion = list(g = .rm_scaled(prior("spike", list(0.5)))))),
    "sd_component weights"      = list(~ 1 + (1 + x || g), prior_random(allocation = random_variance_allocation(
      "total", terms = "g", sd = sd_prior, weights = .rm_scaled(weights), target = "sd_component"))),
    "LKJ correlation"           = list(~ 1 + us(1 + x | g), prior_random(sd = sd_prior, cor = .rm_scaled(prior_lkj(2)))),
    "cs() correlation"          = list(~ 1 + cs(t | g), prior_random(sd = sd_prior, cor = .rm_scaled(rho_prior))),
    "car() correlation"         = list(~ 1 + car(time | g), prior_random(sd = sd_prior, cor = .rm_scaled(rho_prior)))
  )
  problems <- expectation_problems(for(route in names(refused)){
    refusal <- .rm_refusal(.rm_compile(refused[[route]][[1L]], refused[[route]][[2L]]))
    expect_identical(conditionMessage(refusal), "'multiply_by' attribute is inadmissible for random effects",
                     info = route)
  })
  expect_identical(problems, character())
})

test_that("a multiplier must be a positive number or the name of a parameter", {

  message <- paste0(
    "The 'multiply_by' attribute of the random-effect SD prior must be one ",
    "positive number or the name of a model parameter."
  )
  # a name must reference one scalar node: expressions are refused before
  # any syntax is emitted
  for(multiplier in list(0, -1, NA_real_, Inf, c(1, 2), "", NA_character_, c("a", "b"), TRUE,
                         "sigma + 1", "2 * sigma", "exp(a)", "1sigma", " sigma", "tau[0]", "tau[1:2]",
                         "tau[i]")){
    refusal <- .rm_refusal(.rm_compile(~ 1 + (1 | g), prior_random(sd = .rm_scaled(.rm_sd(), multiplier))))
    expect_identical(conditionMessage(refusal), message, info = deparse(multiplier))
  }
  # a name or an indexed element is written as it is
  for(multiplier in c("sigma", "sigma_e.1", "tau[2]", "tau[1,3]")){
    compiled <- .rm_compile(~ 1 + (1 | g), prior_random(sd = .rm_scaled(.rm_sd(), multiplier)))
    expect_identical(.rm_sd_lines(compiled),
                     paste0("mu__xREx__g_xRE_STDx[1] = ", multiplier, " * mu__xREx__g_intercept"))
  }
  refusal <- .rm_refusal(.rm_compile(~ 1 + (1 | g) + (1 | h), prior_random(allocation = random_variance_allocation(
    "total", terms = c("g", "h"), sd = .rm_scaled(.rm_sd(), -2)))))
  expect_identical(conditionMessage(refusal), sub("random-effect SD", "variance allocation total SD", message))
  # an integer multiplier is stored as a double
  compiled <- .rm_compile(~ 1 + (1 | g), prior_random(sd = .rm_scaled(.rm_sd(), 2L)))
  expect_identical(compiled$formula_design$random_effects[[1L]]$sd_multiply_by, list(2))
})

test_that("a numeric multiplier is written as a JAGS constant whatever options(OutDec)", {

  withr::local_options(OutDec = ",")
  for(multiplier in c(2.5, 0.1 + 0.2, 1e-20, 123456789.125)){
    compiled <- .rm_compile(~ 1 + (1 | g), prior_random(sd = .rm_scaled(.rm_sd(), multiplier)))
    line <- .rm_sd_lines(compiled)
    text <- sub("^mu__xREx__g_xRE_STDx\\[1\\] = (.*) \\* mu__xREx__g_intercept$", "\\1", line)
    expect_false(grepl(",", line, fixed = TRUE), info = line)
    # JAGS reads the constant back as the declared double
    expect_identical(.JAGS_read_number(text), multiplier, info = line)
  }
  expect_identical(.rm_sd_lines(.rm_compile(~ 1 + (1 | g), prior_random(sd = .rm_scaled(.rm_sd(), 2.5)))),
                   "mu__xREx__g_xRE_STDx[1] = 2.5 * mu__xREx__g_intercept")
})

test_that("a numeric multiplier gives the effective SD the law of the rescaled prior", {

  data <- .rm_data()
  multiplied <- .rm_compile(~ 1 + (1 + x || g), prior_random(sd = .rm_scaled(prior("normal", list(0, 1), list(0, Inf)), 2)),
                            data = data)
  rescaled <- .rm_compile(~ 1 + (1 + x || g), prior_random(sd = prior("normal", list(0, 2), list(0, Inf))),
                          data = data)
  # the same design and model, but for the multiplier and the prior
  multiplied_term <- multiplied$formula_design$random_effects[[1L]]
  rescaled_term <- rescaled$formula_design$random_effects[[1L]]
  for(field in c("model_matrix", "group_map", "sd_parameter_names", "structure", "sd_binding")){
    expect_identical(multiplied_term[[field]], rescaled_term[[field]], info = field)
  }
  expect_identical(gsub("= 2 * ", "= ", multiplied$formula_syntax, fixed = TRUE), rescaled$formula_syntax)

  # half-normal(0, 1) times 2 is half-normal(0, 2)
  declared <- prior("normal", list(0, 1), list(0, Inf))
  target <- prior("normal", list(0, 2), list(0, Inf))
  q <- c(0.05, 0.5, 1, 2.5, 6)
  expect_equal(cdf(declared, q / 2), cdf(target, q), tolerance = 1e-12)
  expect_equal(pdf(declared, q / 2) / 2, pdf(target, q), tolerance = 1e-12)

  # prior draws of the effective SD
  draws <- .generate_prior_sample_matrix(multiplied$prior_list, 20000L, seed = 4)
  sd_names <- multiplied_term$sd_parameter_names
  expect_identical(sd_names, c("mu__xREx__g_intercept", "mu__xREx__g_x"))
  effective <- .bt_random_effect_sd_draws(multiplied_term, 2L, draws, multiplied$prior_list, effective = TRUE)
  expect_identical(effective, 2 * unname(draws[, sd_names]))
  expect_identical(
    .bt_random_effect_sd_draws(multiplied_term, 2L, draws, multiplied$prior_list, effective = FALSE),
    unname(draws[, sd_names])
  )
  test <- suppressWarnings(stats::ks.test(effective[, 1L], function(x) cdf(target, x)))
  expect_gt(test$p.value, 0.001)
})

test_that("a design records whether its multipliers are applied, and is rebuilt as it was fitted", {

  data <- .rm_data()
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  formula <- ~ x + (1 | g)
  scaled <- prior_random(sd = .rm_scaled(.rm_sd()))
  plain <- prior_random(sd = .rm_sd())
  draws_of <- function(specification, legacy = FALSE){
    compiled <- .rm_compile(formula, specification, data = data, priors = priors)
    draws <- .generate_prior_sample_matrix(compiled$prior_list, 4L, seed = 1)
    design <- compiled$formula_design
    if(legacy){
      # a design saved before the multipliers were applied records none
      design$random_effects[[1L]]$sd_multiply_by <- NULL
    }
    attr(draws, "formula_design") <- list(mu = design)
    draws
  }

  new_design <- attr(draws_of(scaled), "formula_design")$mu
  legacy_design <- attr(draws_of(scaled, legacy = TRUE), "formula_design")$mu
  expect_identical(new_design$random_effects[[1L]]$sd_multiply_by, list("sigma"))
  expect_true(.bt_formula_design_random_sd_multipliers(new_design))
  expect_true(.bt_formula_rebuild_state(formula, new_design, "test")$random_sd_multipliers)
  expect_false(.bt_formula_design_random_sd_multipliers(legacy_design))
  expect_false(.bt_formula_rebuild_state(formula, legacy_design, "test")$random_sd_multipliers)
  # a design without the multiplier records that it applies none
  expect_true(.bt_formula_design_random_sd_multipliers(attr(draws_of(plain), "formula_design")$mu))

  # the rebuild of a new design applies its multipliers
  rebuilt <- .bt_JAGS_formula_compile(formula, "mu", data, priors, prior_random = scaled,
    rebuild = .bt_formula_rebuild_state(formula, new_design, "test"))
  expect_identical(rebuilt$formula_design$random_effects[[1L]]$sd_multiply_by, list("sigma"))
  expect_match(rebuilt$formula_syntax, "mu__xREx__g_xRE_STDx[1] = sigma * mu__xREx__g_intercept", fixed = TRUE)
  # the rebuild of a design saved without them applies none and records none
  legacy <- .bt_JAGS_formula_compile(formula, "mu", data, priors, prior_random = scaled,
    rebuild = .bt_formula_rebuild_state(formula, legacy_design, "test"))
  expect_false("sd_multiply_by" %in% names(legacy$formula_design$random_effects[[1L]]))
  expect_match(legacy$formula_syntax, "mu__xREx__g_xRE_STDx[1] = mu__xREx__g_intercept", fixed = TRUE)

  # JAGS_formula_draws() keeps the multipliers of the draws' design: the
  # inputs with the multiplier rebuild it, inputs without it would drop it
  redrawn <- JAGS_formula_draws(draws_of(scaled), formula, "mu", data, priors, prior_random = scaled)
  expect_identical(attr(redrawn, "formula_design")$mu$random_effects[[1L]]$sd_multiply_by, list("sigma"))
  # the refusals name the block and the changed multiplier
  dropped <- expect_error(JAGS_formula_draws(draws_of(scaled), formula, "mu", data, priors, prior_random = plain),
                          class = "BayesTools_refit_required")
  expect_match(conditionMessage(dropped), paste0(
    "random-effect block 'g' of 'mu' other 'multiply_by' multipliers of its SDs than the design ",
    "the draws carry (mu__xREx__g_intercept: fitted 'sigma', supplied none)"), fixed = TRUE)
  added <- expect_error(JAGS_formula_draws(draws_of(plain), formula, "mu", data, priors,
                                           prior_random = prior_random(sd = .rm_scaled(.rm_sd(), 2))),
                        class = "BayesTools_refit_required")
  expect_match(conditionMessage(added), "(mu__xREx__g_intercept: fitted none, supplied 2)", fixed = TRUE)
  # draws whose design was saved without applied multipliers rebuild without them
  legacy_redrawn <- JAGS_formula_draws(draws_of(scaled, legacy = TRUE), formula, "mu", data, priors,
                                       prior_random = scaled)
  expect_false("sd_multiply_by" %in% names(attr(legacy_redrawn, "formula_design")$mu$random_effects[[1L]]))

  # bridge sampling compares the multipliers of the rebuilt design
  saved <- JAGS_formula_draws(draws_of(scaled), formula, "mu", data, priors, prior_random = scaled)
  stored_context <- .bt_JAGS_bridge_formula_context(saved, NULL, NULL, NULL, NULL, NULL)
  expect_identical(.bt_JAGS_bridge_formula_context(saved, list(mu = formula), list(mu = data),
                                                   list(mu = priors), NULL, list(mu = scaled)),
                   stored_context)
  mismatch <- expect_error(.bt_JAGS_bridge_formula_context(saved, list(mu = formula), list(mu = data),
                                                           list(mu = priors), NULL, list(mu = plain)),
                           "do not fully match the fitted formula design", fixed = TRUE)
  expect_match(conditionMessage(mismatch), paste0(
    "block 'g': the 'multiply_by' multipliers of its random-effect SDs differ ",
    "(mu__xREx__g_intercept: fitted 'sigma', supplied none)"), fixed = TRUE)
  expect_no_match(conditionMessage(mismatch), "parameter_source", fixed = TRUE)
})

# A fit whose blocks carry multipliers, and the fit of the model whose SD
# parameters are the effective SDs of the first (the same draws otherwise):
# every evaluation of the random effects agrees.
.rm_equivalent_fits <- function(formula, scaled, plain, data, priors, extra, sd_of){

  multiplied <- .rm_compile(formula, scaled, data = data, priors = priors)
  reference <- .rm_compile(formula, plain, data = data, priors = priors)
  fit <- .rm_fit(multiplied, extra = extra)
  draws <- .rm_draws(fit)
  reference_draws <- draws
  for(name in names(sd_of)){
    reference_draws[, name] <- sd_of[[name]](draws)
  }
  list(
    fit = fit,
    reference = .rm_fit(reference, extra = extra, draws = reference_draws),
    declared = .rm_fit(reference, extra = extra, draws = draws),
    draws = draws
  )
}

test_that("conditional and marginal predictions use the effective SDs", {

  data <- .rm_data()[1:48, ]
  data$g <- droplevels(data$g)
  data$h <- droplevels(data$h)
  sd_prior <- .rm_sd()
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  formula <- ~ x + (1 + x || g) + us(1 + x | h)
  scaled <- prior_random(
    g = random_block(sd = sd_prior, terms = list(intercept = .rm_scaled(sd_prior, 2), x = .rm_scaled(sd_prior, "sigma"))),
    h = random_block(sd = .rm_scaled(sd_prior, 0.5))
  )
  plain <- prior_random(g = random_block(sd = sd_prior), h = random_block(sd = sd_prior))
  fits <- .rm_equivalent_fits(formula, scaled, plain, data, priors,
    extra = list(sigma = prior("gamma", list(4, 2))),
    sd_of = list(
      mu__xREx__g_intercept = function(d) 2 * d[, "mu__xREx__g_intercept"],
      mu__xREx__g_x         = function(d) d[, "sigma"] * d[, "mu__xREx__g_x"],
      mu__xREx__h_intercept = function(d) 0.5 * d[, "mu__xREx__h_intercept"],
      mu__xREx__h_x         = function(d) 0.5 * d[, "mu__xREx__h_x"]
    ))
  fit <- fits$fit
  reference <- fits$reference
  draws <- fits$draws

  # the conditional predictor, by hand for the diagonal block
  conditional <- JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "conditional", blocks = "g")
  z_g <- function(column) draws[, sprintf("mu__xREx__g_xRE_Zx[%d,%d]", as.integer(data$g), column)]
  manual <- draws[, "mu_intercept"] + outer(draws[, "mu_x"], data$x) +
    z_g(1L) * (2 * draws[, "mu__xREx__g_intercept"]) +
    z_g(2L) * (draws[, "sigma"] * draws[, "mu__xREx__g_x"]) * rep(data$x, each = nrow(draws))
  expect_equal(unname(conditional), unname(t(manual)), tolerance = 1e-12)
  expect_equal(JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "conditional"),
               JAGS_evaluate_formula(reference, parameter = "mu", formula_target = "conditional"),
               tolerance = 1e-12)

  # the marginal covariance, by hand for the diagonal block
  vcov <- random_effects_marginal_vcov(fit, parameter = "mu", blocks = "g", diagonal_only = TRUE)
  expect_equal(unname(vcov$samples),
               unname((2 * draws[, "mu__xREx__g_intercept"])^2 +
                        outer((draws[, "sigma"] * draws[, "mu__xREx__g_x"])^2, data$x^2)),
               tolerance = 1e-12)
  expect_equal(random_effects_marginal_vcov(fit, parameter = "mu")$samples,
               random_effects_marginal_vcov(reference, parameter = "mu")$samples, tolerance = 1e-12)
  marginal <- JAGS_predict_formula(fit, parameter = "mu", formula_target = "marginal")
  expect_equal(marginal[c("value", "mean")], JAGS_predict_formula(reference, parameter = "mu",
               formula_target = "marginal")[c("value", "mean")], tolerance = 1e-12)
  expect_equal(marginal$vcov$samples, JAGS_predict_formula(reference, parameter = "mu",
               formula_target = "marginal")$vcov$samples, tolerance = 1e-12)
  sampled <- function(object) JAGS_predict_formula(object, parameter = "mu", formula_target = "marginal",
                                                   marginal_method = "sample", seed = 3)$value
  expect_equal(sampled(fit), sampled(reference), tolerance = 1e-12)

  # new levels sampled from the effective SDs
  new_data <- data[c(1, 2, 30), ]
  new_data$g <- factor(c("a", "zz", "zz"), levels = c(levels(data$g), "zz"))
  new_level <- function(object) JAGS_predict_formula(object, parameter = "mu", data = new_data,
                                                     formula_target = "conditional",
                                                     new_levels = "sample", seed = 5)$value
  expect_equal(new_level(fit), new_level(reference), tolerance = 1e-12)

  # the factor states of a marginalized likelihood
  row_blocks <- unname(split(seq_len(nrow(data)), data$g))
  states <- function(object) random_effects_marginal_factor_states(object, parameter = "mu", blocks = "g",
                                                                   row_blocks = row_blocks)
  expect_equal(states(fit)$factor_states, states(reference)$factor_states, tolerance = 1e-12)
})

test_that("an unmonitored expression-point multiplier is replayed from its parents", {

  data <- .rm_data()[1:48, ]
  data$g <- droplevels(data$g)
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  compiled <- .rm_compile(~ x + (1 | g), prior_random(sd = .rm_scaled(.rm_sd(), "scale_node")),
                          data = data, priors = priors)
  extra <- list(scale_node = prior("point", list(expression(1 + sigma))), sigma = prior("gamma", list(3, 2)))
  # the draws hold the parent 'sigma' only
  draws <- .rm_draws(.rm_fit(compiled))
  draws <- cbind(draws, sigma = seq(1, 2, length.out = nrow(draws)))
  fit <- .rm_fit(compiled, extra = extra, draws = draws)
  expect_false("scale_node" %in% colnames(.rm_draws(fit)))
  expect_identical(names(attr(fit, "formula_design")$mu$point_expression_owner$points), "scale_node")

  effective <- (1 + draws[, "sigma"]) * draws[, "mu__xREx__g_intercept"]
  latent <- draws[, sprintf("mu__xREx__g_xRE_Zx[%d,1]", as.integer(data$g))]
  manual <- draws[, "mu_intercept"] + outer(draws[, "mu_x"], data$x) + latent * effective
  expect_equal(unname(JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "conditional")),
               unname(t(manual)), tolerance = 1e-12)
  vcov <- random_effects_marginal_vcov(fit, parameter = "mu", diagonal_only = TRUE)$samples
  expect_equal(unname(vcov), matrix(effective^2, nrow(draws), nrow(data)), tolerance = 1e-12)
})

test_that("bridge-sampling evaluators and contexts use the effective SDs and keep the SD parameters as nodes", {

  data <- .rm_data()[1:48, ]
  data$g <- droplevels(data$g)
  sd_prior <- .rm_sd()
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  formula <- ~ x + (1 + x || g)
  scaled <- prior_random(g = random_block(sd = sd_prior, terms = list(
    intercept = .rm_scaled(sd_prior, 2), x = .rm_scaled(sd_prior, "sigma"))))
  plain <- prior_random(g = random_block(sd = sd_prior))
  fits <- .rm_equivalent_fits(formula, scaled, plain, data, priors,
    extra = list(sigma = prior("gamma", list(4, 2))),
    sd_of = list(
      mu__xREx__g_intercept = function(d) 2 * d[, "mu__xREx__g_intercept"],
      mu__xREx__g_x         = function(d) d[, "sigma"] * d[, "mu__xREx__g_x"]
    ))
  term <- attr(fits$fit, "formula_design")$mu$random_effects[[1L]]
  prior_list <- attr(fits$fit, "prior_list")
  sample <- fits$draws[3L, ]
  declared <- unname(sample[c("mu__xREx__g_intercept", "mu__xREx__g_x")])
  effective <- c(2, sample[["sigma"]]) * declared

  expect_equal(.bt_JAGS_marglik_random_effect_sd_values(sample, term, prior_list, effective = FALSE), declared)
  expect_equal(.bt_JAGS_marglik_random_effect_sd_values(sample, term, prior_list, effective = TRUE), effective)
  # a named multiplier of the natural state takes precedence over the draw
  expect_equal(.bt_JAGS_marglik_random_effect_sd_values(sample, term, prior_list, effective = TRUE,
                                                        parameters = list(sigma = 3)),
               c(2, 3) * declared)
  # a named multiplier missing from the draws is refused
  expect_error(.bt_JAGS_marglik_random_effect_sd_values(sample[names(sample) != "sigma"], term, prior_list,
                                                        effective = TRUE),
               class = "BayesTools_missing_monitored_columns")

  # the bridge context: effective column SDs, the SD parameters as nodes
  context <- .bt_JAGS_bridge_context_random_block(
    samples = sample, random_term = term, prior_list = prior_list,
    formula_prior_parameters = list(), data = NULL, parameters = list()
  )
  expect_equal(unname(context$scale$column_sd), effective)
  expect_equal(unname(context$nodes[c("mu__xREx__g_intercept", "mu__xREx__g_x")]), declared)

  # the covariance of a correlated block is that of the model whose SD
  # parameters are the effective SDs
  correlated <- .rm_equivalent_fits(~ x + (1 + x | g),
    prior_random(g = random_block(sd = sd_prior, terms = list(
      intercept = .rm_scaled(sd_prior, 2), x = .rm_scaled(sd_prior, "sigma")))),
    prior_random(g = random_block(sd = sd_prior)), data, priors,
    extra = list(sigma = prior("gamma", list(4, 2))),
    sd_of = list(
      mu__xREx__g_intercept = function(d) 2 * d[, "mu__xREx__g_intercept"],
      mu__xREx__g_x         = function(d) d[, "sigma"] * d[, "mu__xREx__g_x"]
    ))
  block_context <- function(object){
    .bt_JAGS_bridge_context_random_block(
      samples = .rm_draws(object)[3L, ], random_term = attr(object, "formula_design")$mu$random_effects[[1L]],
      prior_list = attr(object, "prior_list"), formula_prior_parameters = list(), data = NULL,
      parameters = list()
    )
  }
  correlated_context <- block_context(correlated$fit)
  expect_gt(abs(correlated_context$covariance[1L, 2L]), 0)
  expect_equal(correlated_context$covariance, block_context(correlated$reference)$covariance,
               tolerance = 1e-12)

  # the random-effect contribution of a bridge state
  design <- attr(fits$fit, "formula_design")$mu
  reference_design <- attr(fits$reference, "formula_design")$mu
  reference_sample <- .rm_draws(fits$reference)[3L, ]
  expect_equal(
    .bt_JAGS_marglik_random_effects_value(sample, design, prior_list, data = NULL, parameters = list()),
    .bt_JAGS_marglik_random_effects_value(reference_sample, reference_design, attr(fits$reference, "prior_list"),
                                          data = NULL, parameters = list()),
    tolerance = 1e-12
  )

  # the dependencies of the predictor include the multiplier
  dependencies <- JAGS_formula_coordinate_dependencies(fits$fit, "sigma")
  expect_identical(dependencies$dependency_type, "multiplier")
})

test_that("summaries, the catalog, and prior densities report the declared SDs", {

  data <- .rm_data()[1:48, ]
  data$g <- droplevels(data$g)
  data$h <- droplevels(data$h)
  sd_prior <- .rm_sd()
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  cases <- list(
    "per-term multipliers" = list(~ x + (1 + x || g),
      prior_random(g = random_block(sd = sd_prior, terms = list(intercept = .rm_scaled(sd_prior, 2),
                                                               x = .rm_scaled(sd_prior, "sigma")))),
      prior_random(g = random_block(sd = sd_prior))),
    "spike-and-slab"       = list(~ x + (1 | g),
      prior_random(sd = .rm_scaled(prior_spike_and_slab(sd_prior), "sigma")),
      prior_random(sd = prior_spike_and_slab(sd_prior))),
    "allocation total"     = list(~ x + (1 | g) + (1 | h),
      prior_random(allocation = random_variance_allocation("total", terms = c("g", "h"), sd = .rm_scaled(sd_prior, "sigma"))),
      prior_random(allocation = random_variance_allocation("total", terms = c("g", "h"), sd = sd_prior))),
    "sd_component"         = list(~ x + (1 + x || g),
      prior_random(allocation = random_variance_allocation("total", terms = "g", sd = .rm_scaled(sd_prior, 2),
                                                           target = "sd_component")),
      prior_random(allocation = random_variance_allocation("total", terms = "g", sd = sd_prior,
                                                           target = "sd_component")))
  )
  for(case in names(cases)){
    multiplied <- .rm_compile(cases[[case]][[1L]], cases[[case]][[2L]], data = data, priors = priors)
    plain <- .rm_compile(cases[[case]][[1L]], cases[[case]][[3L]], data = data, priors = priors)
    extra <- list(sigma = prior("gamma", list(4, 2)))
    fit <- .rm_fit(multiplied, extra = extra)
    declared <- .rm_fit(plain, extra = extra, draws = .rm_draws(fit))

    for(depth in c("standard", "full", "raw")){
      expect_identical(runjags_estimates_table(fit, random_effects_summary = depth, apply_modifiers = FALSE),
                       runjags_estimates_table(declared, random_effects_summary = depth, apply_modifiers = FALSE),
                       info = paste(case, depth))
    }
    # the mixed posteriors and their prior and posterior plots of the SDs
    sd_names <- unique(unlist(lapply(multiplied$formula_design$random_effects, `[[`, "sd_parameter_names")))
    mixed <- tryCatch(as_mixed_posteriors(fit, sd_names, apply_modifiers = FALSE), error = conditionMessage)
    declared_mixed <- tryCatch(as_mixed_posteriors(declared, sd_names, apply_modifiers = FALSE), error = conditionMessage)
    if(is.character(declared_mixed)){
      # allocation-derived SDs cannot be mixed, with or without the multiplier
      expect_identical(mixed, declared_mixed, info = case)
    }else{
      expect_equal(unclass(mixed), unclass(declared_mixed), ignore_attr = TRUE, info = case)
      for(name in sd_names){
        layers <- function(object) lapply(ggplot2::ggplot_build(
          plot_posterior(object, name, prior = TRUE, plot_type = "ggplot"))$data, function(layer) layer[, c("x", "y")])
        expect_equal(layers(mixed), layers(declared_mixed), info = paste(case, name))
      }
    }
    catalog <- parameter_catalog(fit, apply_modifiers = FALSE)
    plain_catalog <- parameter_catalog(declared, apply_modifiers = FALSE)
    expect_identical(catalog$quantities$canonical_name, plain_catalog$quantities$canonical_name,
                     info = case)
    random <- catalog$quantities$canonical_name[grepl("sd|var|inclusion", catalog$quantities$canonical_name) &
                                                  !catalog$quantities$internal]
    expect_gt(length(random), 0L)
    for(name in random){
      selection <- parameter_catalog_resolve(catalog, alias = name)
      declared_selection <- parameter_catalog_resolve(plain_catalog, alias = name)
      info <- paste(case, name)
      expect_equal(parameter_draws(fit, selection), parameter_draws(declared, declared_selection), info = info)
      expect_identical(parameter_prior_density(fit, selection),
                       parameter_prior_density(declared, declared_selection), info = info)
      # the declared prior has the law of the plain prior and keeps the
      # multiplier of the compiled SD prior
      declared_prior <- parameter_declared_prior(fit, selection)
      expect_identical(.bt_random_effect_prior_declared(declared_prior),
                       parameter_declared_prior(declared, declared_selection), info = info)
      if(!is.null(declared_prior)){
        source_prior <- multiplied$prior_list[[selection$quantities$extraction_key[[1L]]$source_prior]]
        expect_false(is.null(attr(declared_prior, "multiply_by", exact = TRUE)), info = info)
        expect_identical(attr(declared_prior, "multiply_by", exact = TRUE),
                         attr(source_prior, "multiply_by", exact = TRUE), info = info)
      }
      # the covariance update of a selected quantity is not declared
      plan <- random_effects_marginal_update_plan(fit, selection)
      expect_identical(plan$family, "unsupported", info = info)
      expect_identical(plan$reason, "random_sd_multiplier", info = info)
    }
  }
})

test_that("the scalar projections of a declared SD prior keep its multiplier", {

  total <- prior("uniform", list(1, 3))
  cases <- list(
    ordered      = list(prior_ordered(total, allocation = 1), "f", ordered = TRUE),
    point_vector = list(prior("mpoint", list(.5, 1)), "f[high]", ordered = FALSE),
    direct       = list(total, "intercept", ordered = FALSE)
  )
  for(case in names(cases)){
    data <- data.frame(f = factor(rep(c("low", "high"), 4), levels = c("low", "high"), ordered = cases[[case]]$ordered),
                       id = factor(rep(1:4, each = 2L)))
    formula <- if(identical(case, "direct")) ~ 1 + (1 | id) else ~ 1 + (0 + f || id)
    fit_of <- function(sd){
      compiled <- .rm_compile(formula, prior_random(id = random_block(sd = sd)), data = data)
      draws <- .generate_prior_sample_matrix(compiled$prior_list, 12, seed = 4)
      .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
                                  formula_design = list(mu = compiled$formula_design))
    }
    fit <- fit_of(.rm_scaled(cases[[case]][[1L]], 2))
    plain <- fit_of(cases[[case]][[1L]])
    expect_identical(attr(fit, "formula_design")$mu$random_effects[[1L]]$sd_multiply_by[[1L]], 2, info = case)
    label <- paste0("(mu) sd(", cases[[case]][[2L]], ")")
    for(source in c(FALSE, TRUE)){
      catalog <- parameter_catalog(fit, apply_modifiers = FALSE)
      got <- parameter_declared_prior(fit, parameter_catalog_resolve(catalog, label), source = source)
      expected <- parameter_declared_prior(plain, parameter_catalog_resolve(parameter_catalog(plain), label),
                                           source = source)
      info <- paste(case, source)
      expect_false(is.null(expected), info = info)
      expect_identical(attr(got, "multiply_by", exact = TRUE), 2, info = info)
      expect_null(attr(expected, "multiply_by", exact = TRUE), info = info)
      expect_identical(.bt_random_effect_prior_declared(got), expected, info = info)
    }
  }
})

test_that("original-scale correlations are those of the effective covariance", {

  set.seed(5)
  data <- data.frame(x = stats::rnorm(36, mean = 10, sd = 2), g = factor(rep(paste0("g", 1:6), each = 6)))
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  sd_prior <- .rm_sd()
  compile <- function(slope_prior){
    suppressMessages(JAGS_formula(~ x + (1 + x | g), "mu", data, priors, formula_scale = list(x = TRUE),
      prior_random = prior_random(g = random_block(sd = sd_prior, terms = list(x = slope_prior)))))
  }
  plain <- compile(sd_prior)
  term <- plain$formula_design$random_effects[[1L]]
  sd_names <- term$sd_parameter_names
  label <- "(mu) cor(intercept,x)"
  # the original-scale correlation of a draw, transformed by hand from the
  # effective covariance with the fitted-scale correlation 2u - 1
  M <- diag(2)
  M[1L, 2L] <- -mean(data$x) / stats::sd(data$x)
  M[2L, 2L] <- 1 / stats::sd(data$x)
  by_hand <- function(draws){
    vapply(seq_len(nrow(draws)), function(i){
      rho <- 2 * draws[i, .bt_random_effect_lkj_primitive_names(term, 2L)] - 1
      D <- diag(draws[i, sd_names])
      stats::cov2cor(M %*% D %*% matrix(c(1, rho, rho, 1), 2) %*% D %*% t(M))[1L, 2L]
    }, numeric(1))
  }
  table_mean <- function(object, name){
    JAGS_estimates_table(object, transform_scaled = TRUE, random_effects_summary = "standard",
                         remove_diagnostics = TRUE, apply_modifiers = FALSE)[name, "Mean"]
  }
  catalog_draws <- function(object, name){
    catalog <- parameter_catalog(object, apply_modifiers = FALSE)
    as.numeric(as.matrix(parameter_draws(object, parameter_catalog_resolve(catalog, name))))
  }
  extra <- list(sigma = prior("gamma", list(4, 2)))

  for(multiplier in list(3, "sigma")){
    info <- format(multiplier)
    fit <- .rm_fit(compile(.rm_scaled(sd_prior, multiplier)), extra = extra)
    draws <- .rm_draws(fit)
    effective_draws <- draws
    effective_draws[, sd_names[2L]] <- draws[, sd_names[2L]] *
      if(is.numeric(multiplier)) multiplier else draws[, multiplier]
    reference <- .rm_fit(plain, extra = extra, draws = effective_draws)
    expected <- by_hand(effective_draws)
    # the declared covariance gives another correlation
    expect_gt(max(abs(by_hand(draws) - expected)), 1e-3, label = info)

    # every route reports the effective correlation
    expect_equal(catalog_draws(fit, label), expected, tolerance = 1e-10, info = info)
    expect_equal(catalog_draws(fit, label), catalog_draws(reference, label), tolerance = 1e-12, info = info)
    expect_equal(table_mean(fit, label), mean(expected), tolerance = 1e-10, info = info)
    hypothesis <- function(object) as.numeric(hypothesis_BF(object, paste(label, "< -0.9"),
                                                            transform_scaled = TRUE, seed = 1, apply_modifiers = FALSE)$BF)
    if(is.numeric(multiplier)){
      # the effective model: the rescaled slope SD prior with the effective draws
      rescaled <- .rm_fit(compile(prior("normal", list(0, multiplier), list(0, Inf))), extra = extra,
                          draws = effective_draws)
      expect_equal(hypothesis(fit), hypothesis(rescaled), tolerance = 1e-12, info = info)
      expect_equal(catalog_draws(rescaled, label), expected, tolerance = 1e-10, info = info)
    }else{
      expect_true(is.finite(hypothesis(fit)), info = info)
    }

    # the slope SD (its own column) is available, the intercept SD is not
    expect_equal(catalog_draws(fit, "(mu) sd(x)"), draws[, sd_names[2L]] / stats::sd(data$x),
                 tolerance = 1e-12, info = info)
    expect_equal(table_mean(fit, "(mu) sd(x)"), mean(draws[, sd_names[2L]] / stats::sd(data$x)),
                 tolerance = 1e-10, info = info)
    refusal <- expect_error(catalog_draws(fit, "(mu) sd(intercept)"),
                            class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "random_sd_multiplier", info = info)
    expect_true(is.na(table_mean(fit, "(mu) sd(intercept)")), info = info)
  }

  # without the draws of a named multiplier the correlation is unavailable,
  # by the same classed refusal on every route
  fit <- .rm_fit(compile(.rm_scaled(sd_prior, "sigma")))
  expect_false("sigma" %in% colnames(.rm_draws(fit)))
  refusal <- expect_error(catalog_draws(fit, label), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "random_sd_multiplier")
  expect_match(conditionMessage(refusal), "the draws lack the multiplier 'sigma'", fixed = TRUE)
  refusal <- expect_error(hypothesis_BF(fit, paste(label, "< -0.9"), transform_scaled = TRUE, seed = 1,
                                        apply_modifiers = FALSE),
                          class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "random_sd_multiplier")
  expect_true(is.na(table_mean(fit, label)))
  # the slope SD needs no multiplier draws
  expect_equal(catalog_draws(fit, "(mu) sd(x)"), .rm_draws(fit)[, sd_names[2L]] / stats::sd(data$x),
               tolerance = 1e-12)
})

test_that("unscaling commutes with the multiplier and refuses mixing columns of different multipliers", {

  set.seed(5)
  data <- data.frame(x = stats::rnorm(36, mean = 10, sd = 2), g = factor(rep(paste0("g", 1:6), each = 6)))
  s <- stats::sd(data$x)
  sd_prior <- prior("gamma", list(2, 2))
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  compile <- function(formula, specification){
    suppressMessages(JAGS_formula(formula, "mu", data, priors, formula_scale = list(x = TRUE),
                                  prior_random = specification))
  }
  extra <- list(sigma = prior("gamma", list(2, 2)))

  # a slope SD is rescaled as without the multiplier
  slope <- compile(~ x + (0 + x | g), prior_random(sd = .rm_scaled(sd_prior)))
  fit <- .rm_fit(slope, extra = extra)
  unscaled <- as.matrix(transform_scale_samples(fit))
  expect_equal(unname(unscaled[, "mu__xREx__g_x"]), unname(.rm_draws(fit)[, "mu__xREx__g_x"]) / s,
               tolerance = 1e-12)

  # equal multipliers of the columns an original-scale intercept combines
  same <- compile(~ x + diag(1 + x | g), prior_random(sd = .rm_scaled(sd_prior, 2)))
  plain <- compile(~ x + diag(1 + x | g), prior_random(sd = sd_prior))
  fit <- .rm_fit(same, extra = extra)
  expect_equal(as.matrix(transform_scale_samples(fit)),
               as.matrix(transform_scale_samples(.rm_fit(plain, extra = extra, draws = .rm_draws(fit)))))

  # an explicit unit multiplier unscales as an omitted one, and the design
  # keeps it as declared
  unit <- compile(~ x + diag(1 + x | g), prior_random(g = random_block(
    sd = sd_prior, terms = list(x = .rm_scaled(sd_prior, 1)))))
  expect_identical(unit$formula_design$random_effects[[1L]]$sd_multiply_by, list(NULL, 1))
  expect_identical(.rm_sd_lines(unit)[[2L]], "mu__xREx__g_xRE_STDx[2] = 1 * mu__xREx__g_x")
  fit <- .rm_fit(unit, extra = extra)
  expect_equal(as.matrix(transform_scale_samples(fit)),
               as.matrix(transform_scale_samples(.rm_fit(plain, extra = extra, draws = .rm_draws(fit)))))

  # different multipliers: no declared original-scale intercept SD
  mixed <- compile(~ x + diag(1 + x | g), prior_random(g = random_block(
    terms = list(intercept = .rm_scaled(sd_prior, 2), x = .rm_scaled(sd_prior, "sigma")))))
  fit <- .rm_fit(mixed, extra = extra)
  refusal <- expect_error(transform_scale_samples(fit), class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "random_sd_multiplier")
  expect_identical(refusal$coordinates, "mu__xREx__g_intercept")
  # the tables omit that SD and keep the slope SD
  table <- runjags_estimates_table(fit, transform_scaled = TRUE, apply_modifiers = FALSE)
  expect_true(is.na(table["(mu) sd(intercept)", "SD"]))
  expect_equal(table["(mu) sd(x)", "Mean"], mean(.rm_draws(fit)[, "mu__xREx__g_x"] / s), tolerance = 1e-8)
  # a selection of the slope SD is not refused because of the intercept SD
  catalog <- parameter_catalog(fit, apply_modifiers = FALSE)
  expect_equal(as.numeric(as.matrix(parameter_draws(fit, parameter_catalog_resolve(catalog, "(mu) sd(x)")))),
               unname(.rm_draws(fit)[, "mu__xREx__g_x"]) / s, tolerance = 1e-12)
  refusal <- expect_error(parameter_draws(fit, parameter_catalog_resolve(catalog, "(mu) sd(intercept)")),
                          class = "BayesTools_formula_transform_unavailable")
  expect_identical(refusal$reason, "random_sd_multiplier")
  expect_identical(refusal$coordinates, "mu__xREx__g_intercept")
})
