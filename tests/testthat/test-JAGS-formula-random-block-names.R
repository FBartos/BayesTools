skip_if_not_test_profile("unit")

# ============================================================================ #
# TEST FILE: JAGS Formula - automatic names of several unnamed random-effect
# terms on one grouping factor
# ============================================================================ #
#
# Several terms without 'name =' on one grouping factor are named as lme4 names
# them, with '_' for lme4's '.' (block names admit no '.'): 'g', 'g_1', 'g_2',
# ..., when no prior addresses a block by name. The model is the one of the
# blocks named by hand with those names.

block_names_data <- function(){
  data.frame(
    x   = 1 + 2 * sin(1:24),
    z   = cos(1:24),
    t   = rep(1:3, 8),
    g   = factor(rep(c("a", "b", "c", "d"), each = 6)),
    h   = factor(rep(c("u", "v", "w"), 8)),
    g.1 = factor(rep(c("p", "q"), 12))
  )
}

block_names_sd_prior <- function(){
  prior("normal", list(0, 1), list(0, Inf))
}

block_names_prior_list <- function(){
  list(intercept = prior("normal", list(0, 5)), x = prior("normal", list(0, 1)))
}

block_names_compile <- function(formula,
                                random_prior = prior_random(sd = block_names_sd_prior()),
                                data = block_names_data(),
                                prior_list = block_names_prior_list(),
                                ...){
  JAGS_formula(
    formula      = formula,
    parameter    = "mu",
    data         = data,
    prior_list   = prior_list,
    prior_random = random_prior,
    ...
  )
}

block_names_of <- function(result){
  vapply(result$formula_design$random_effects, `[[`, character(1), "block_name")
}

# the compiled model: JAGS syntax, data, and priors
expect_same_compiled_model <- function(automatic, hand, info){
  expect_identical(automatic$formula_syntax, hand$formula_syntax, info = info)
  expect_identical(automatic$data, hand$data, info = info)
  expect_identical(automatic$prior_list, hand$prior_list, info = info)
}

# Compiled output with its block names renamed ('map': the new name of each
# old one) in every string, name, and attribute; calls and formulas are kept.
# The names are distinctive, so a plain substitution renames only them.
block_names_rename <- function(x, map){
  if(is.language(x) || is.function(x) || is.environment(x)){
    return(x)
  }
  attrs <- attributes(x)
  if(is.character(x)){
    for(old in names(map)){
      x <- gsub(old, map[[old]], x, fixed = TRUE)
    }
  }else if(is.list(x)){
    x <- lapply(x, block_names_rename, map = map)
  }
  if(!is.null(attrs)){
    attributes(x) <- lapply(attrs, block_names_rename, map = map)
  }
  x
}

# Draws from the prior of a compiled formula: the fixed effects and SDs from
# their priors, the standardized random effects from the standard normal.
block_names_prior_draws <- function(compiled, n = 50L){
  coordinates <- c(
    JAGS_to_monitor(compiled$prior_list),
    BayesTools:::.bt_JAGS_formula_random_bridge_parameters(
      list(mu = compiled$formula_design)
    )$parameters
  )
  withr::with_seed(1, vapply(coordinates, function(coordinate){
    prior <- compiled$prior_list[[coordinate]]
    if(is.null(prior)) stats::rnorm(n) else rng(prior, n)
  }, numeric(n)))
}

test_that("unnamed terms on one grouping factor compile as the blocks named by hand", {

  sd_prior <- block_names_sd_prior()
  cases <- list(
    list(
      automatic = ~ 1 + x + (1 | g) + (0 + x | g),
      hand      = ~ 1 + x + us(1 | g, name = "g") + us(0 + x | g, name = "g_1"),
      names     = c("g", "g_1")
    ),
    list(
      automatic = ~ 1 + x + (1 | g) + (0 + x | g) + (0 + z | g),
      hand      = ~ 1 + x + us(1 | g, name = "g") + us(0 + x | g, name = "g_1") +
        us(0 + z | g, name = "g_2"),
      names     = c("g", "g_1", "g_2")
    ),
    list(
      automatic = ~ 1 + x + us(1 | g) + diag(0 + x | g),
      hand      = ~ 1 + x + us(1 | g, name = "g") + diag(0 + x | g, name = "g_1"),
      names     = c("g", "g_1")
    ),
    list(
      automatic = ~ 1 + x + (1 + x || g) + (0 + z | g),
      hand      = ~ 1 + x + diag(1 + x | g, name = "g") + us(0 + z | g, name = "g_1"),
      names     = c("g", "g_1")
    ),
    list(
      automatic = ~ 1 + x + random(1 | g) + random(0 + x | g, covariance = "diag"),
      hand      = ~ 1 + x + random(1 | g, name = "g") +
        random(0 + x | g, covariance = "diag", name = "g_1"),
      names     = c("g", "g_1")
    ),
    list(
      automatic = ~ 1 + x + (1 | g) + (1 | h) + (0 + x | g) + (0 + z || h),
      hand      = ~ 1 + x + us(1 | g, name = "g") + us(1 | h, name = "h") +
        us(0 + x | g, name = "g_1") + diag(0 + z | h, name = "h_1"),
      names     = c("g", "h", "g_1", "h_1")
    ),
    list(
      automatic = ~ 1 + x + (1 | g:h) + (0 + x | g:h),
      hand      = ~ 1 + x + us(1 | g:h, name = "g_h") + us(0 + x | g:h, name = "g_h_1"),
      names     = c("g_h", "g_h_1")
    ),
    list(
      automatic = ~ 1 + x + (1 | g) + cs(t | g),
      hand      = ~ 1 + x + us(1 | g, name = "g") + cs(t | g, name = "g_1"),
      names     = c("g", "g_1")
    ),
    # one named and two unnamed terms on 'g': the unnamed ones are named 'g'
    # and 'g_1', the named one keeps its name
    list(
      automatic = ~ 1 + x + (1 | g) + us(0 + z | g, name = "slope_z") + (0 + x | g),
      hand      = ~ 1 + x + us(1 | g, name = "g") + us(0 + z | g, name = "slope_z") +
        us(0 + x | g, name = "g_1"),
      names     = c("g", "slope_z", "g_1")
    )
  )
  for(case in cases){
    info <- deparse(case$automatic)
    automatic <- block_names_compile(case$automatic)
    hand <- block_names_compile(case$hand)
    expect_identical(block_names_of(automatic), case$names, info = info)
    expect_identical(block_names_of(hand), case$names, info = info)
    expect_same_compiled_model(automatic, hand, info)
  }

  # shared settings of 'prior_random()' address no block by name, nor does an
  # allocation without 'terms' (it takes every block, in formula order)
  shared_priors <- list(
    prior_random(sd = sd_prior, cor = prior_lkj(eta = 2)),
    prior_random(covariance = random_covariance(sd = sd_prior, eta = 2)),
    prior_random(sd = sd_prior, parameterization = "centered",
                 monitor = random_monitor(coefficients = TRUE))
  )
  for(i in seq_along(shared_priors)){
    automatic <- block_names_compile(~ 1 + x + (1 + x | g) + (0 + z | g),
                                     random_prior = shared_priors[[i]])
    hand <- block_names_compile(~ 1 + x + us(1 + x | g, name = "g") + us(0 + z | g, name = "g_1"),
                                random_prior = shared_priors[[i]])
    expect_identical(block_names_of(automatic), c("g", "g_1"), info = i)
    expect_same_compiled_model(automatic, hand, i)
  }
  allocation <- prior_random(random_variance_allocation(
    name = "total", sd = sd_prior, weights = prior("dirichlet", list(alpha = c(2, 1)))
  ))
  automatic <- block_names_compile(~ 1 + x + (1 | g) + (0 + x | g), random_prior = allocation)
  hand <- block_names_compile(~ 1 + x + us(1 | g, name = "g") + us(0 + x | g, name = "g_1"),
                              random_prior = allocation)
  expect_identical(block_names_of(automatic), c("g", "g_1"))
  expect_same_compiled_model(automatic, hand, "allocation")

  # 'random_effects_compile()' and formula scaling address the automatic names
  automatic <- block_names_compile(
    ~ 1 + x + (1 | g) + (0 + x | g),
    random_effects_compile = random_effects_compile(marginalized = "g_1"),
    formula_scale = list(x = TRUE)
  )
  hand <- block_names_compile(
    ~ 1 + x + us(1 | g, name = "g") + us(0 + x | g, name = "g_1"),
    random_effects_compile = random_effects_compile(marginalized = "g_1"),
    formula_scale = list(x = TRUE)
  )
  expect_same_compiled_model(automatic, hand, "marginalized g_1")
  expect_identical(automatic$formula_scale, hand$formula_scale)
  expect_identical(
    automatic$formula_design$random_effects_compile$mode,
    c(g = "sampled", g_1 = "marginalized")
  )
})

test_that("nested groupings name their levels per grouping factor as the nested terms named by hand", {

  automatic <- block_names_compile(~ 1 + x + (1 | g/h) + (0 + x | g/h))
  expect_identical(block_names_of(automatic), c("h_g", "g", "h_g_1", "g_1"))

  # Named nested terms keep the nesting ('g' outer, 'h' inner) and give their
  # name to each level with the level appended; no written name gives the
  # levels the automatic names, so the hand-named blocks are renamed to them.
  hand <- block_names_compile(
    ~ 1 + x + us(1 | g/h, name = "nestA") + us(0 + x | g/h, name = "nestB")
  )
  expect_identical(block_names_of(hand), c("nestA_h_g", "nestA_g", "nestB_h_g", "nestB_g"))
  map <- c(nestA_h_g = "h_g", nestA_g = "g", nestB_h_g = "h_g_1", nestB_g = "g_1")
  expect_identical(automatic$formula_syntax, block_names_rename(hand$formula_syntax, map))
  expect_identical(automatic$data, block_names_rename(hand$data, map))
  expect_identical(automatic$prior_list, block_names_rename(hand$prior_list, map))
  expect_identical(
    attr(automatic$prior_list$mu__xREx__h_g_1_x, "random_grouping_factor"),
    "h:g"
  )
  for(i in seq_along(automatic$formula_design$random_effects)){
    term <- automatic$formula_design$random_effects[[i]]
    hand_term <- hand$formula_design$random_effects[[i]]
    for(field in c("group_label", "group_nesting_components", "group_levels", "group_map")){
      expect_identical(term[[field]], hand_term[[field]], info = paste(i, field))
    }
  }
  expect_identical(
    automatic$formula_design$random_effects[[1L]]$group_levels[1:2],
    c("a:u", "a:v")
  )
})

test_that("formulas that compiled before compile as their unnamed blocks named after the grouping factor", {

  # Before automatic names, a block without 'name' was named after its
  # grouping factor (each level of a nested term after its level). Each
  # formula compiles exactly as the formula with those names written by hand:
  # random() keeps the written term in the record, so the records differ only
  # in 'has_explicit_name', in the calls of a written special or double bar,
  # or of a nested level, and in the child label of a random_effects_formula()
  # component, given here as the unnamed terms record them.
  nested_bar <- function(bar, components){
    attr(bar, "BayesTools_group_nesting_components") <- components
    bar
  }
  unnamed <- list(has_explicit_name = FALSE)
  cases <- list(
    list(
      formula = ~ 1 + x + (1 + x | g),
      hand    = ~ 1 + x + random(1 + x | g, name = "g"),
      fields  = list(unnamed)
    ),
    list(
      formula = ~ 1 + x + (1 + x || g),
      hand    = ~ 1 + x + diag(1 + x | g, name = "g"),
      fields  = list(c(unnamed, list(original_call = quote(diag(1 + x | g)))))
    ),
    list(
      formula = ~ 1 + x + (1 | g) + (0 + x || h),
      hand    = ~ 1 + x + random(1 | g, name = "g") + diag(0 + x | h, name = "h"),
      fields  = list(unnamed, c(unnamed, list(original_call = quote(diag(0 + x | h)))))
    ),
    list(
      formula = ~ 1 + x + (1 | g) + us(0 + x | g, name = "slope"),
      hand    = ~ 1 + x + random(1 | g, name = "g") + us(0 + x | g, name = "slope"),
      fields  = list(unnamed, NULL)
    ),
    list(
      formula = ~ 1 + x + (1 | g:h) + us(1 | g, name = "g.1"),
      hand    = ~ 1 + x + random(1 | g:h, name = "g_h") + us(1 | g, name = "g.1"),
      fields  = list(unnamed, NULL)
    ),
    list(
      formula = ~ 1 + x + cs(t | g) + ar1(t | h),
      hand    = ~ 1 + x + cs(t | g, name = "g") + ar1(t | h, name = "h"),
      fields  = list(
        c(unnamed, list(original_call = quote(cs(t | g)))),
        c(unnamed, list(original_call = quote(ar1(t | h))))
      )
    ),
    list(
      formula = ~ 1 + x + (1 | g/h),
      hand    = ~ 1 + x + random(1 | g/h, name = "nest"),
      map     = c(nest_h_g = "h_g", nest_g = "g"),
      fields  = list(
        c(unnamed, list(
          original_call = nested_bar(quote(1 | h:g), c("g", "h")),
          bar_call      = nested_bar(quote(1 | h:g), c("g", "h"))
        )),
        c(unnamed, list(
          original_call = nested_bar(quote(1 | g), "g"),
          bar_call      = nested_bar(quote(1 | g), "g")
        ))
      )
    ),
    list(
      formula = ~ 1 + x + us(1 | g, name = "a") + diag(0 + x | g, name = "b"),
      hand    = ~ 1 + x + us(1 | g, name = "a") + diag(0 + x | g, name = "b"),
      fields  = list(NULL, NULL)
    ),
    list(
      formula = random_effects_formula(list(a = ~ (1 | g), b = ~ (0 + z | g))),
      hand    = random_effects_formula(list(
        a = ~ random(1 | g, name = "a"), b = ~ random(0 + z | g, name = "b")
      )),
      fields  = list(unnamed, unnamed)
    ),
    list(
      formula = random_effects_formula(list(a = ~ (1 | g) + (0 + z | h))),
      hand    = random_effects_formula(list(
        a = ~ random(1 | g, name = "a_g") + random(0 + z | h, name = "a_h")
      )),
      fields  = list(
        c(unnamed, list(component_child_label = "g")),
        c(unnamed, list(component_child_label = "h"))
      )
    )
  )
  for(case in cases){
    formula <- if(inherits(case$formula, "BayesTools_random_effects")) case$formula$formula else case$formula
    info <- paste(deparse(formula), collapse = "")
    prior_list <- if(inherits(case$formula, "BayesTools_random_effects")){
      block_names_prior_list()["intercept"]
    }else{
      block_names_prior_list()
    }
    result <- block_names_compile(case$formula, prior_list = prior_list)
    hand <- block_names_compile(case$hand, prior_list = prior_list)
    map <- if(is.null(case$map)) character() else case$map

    expect_identical(result$formula_syntax, block_names_rename(hand$formula_syntax, map), info = info)
    expect_identical(result$data, block_names_rename(hand$data, map), info = info)
    expect_identical(result$prior_list, block_names_rename(hand$prior_list, map), info = info)
    expected_terms <- block_names_rename(hand$formula_design$random_effects, map)
    expect_length(case$fields, length(expected_terms))
    for(i in seq_along(expected_terms)){
      for(field in names(case$fields[[i]])){
        expected_terms[[i]][field] <- list(case$fields[[i]][[field]])
      }
    }
    expect_identical(result$formula_design$random_effects, expected_terms, info = info)
  }
})

test_that("designs saved before automatic names replay", {

  # Formulas that compiled before automatic names: their fitted designs, as
  # saved, carry no 'automatic_name' or 'name_hint' and replay through the
  # bridge formula context and JAGS_formula_draws().
  data <- block_names_data()
  random_prior <- prior_random(sd = block_names_sd_prior())
  formulas <- list(
    ~ 1 + x + (1 | g) + us(0 + x | g, name = "g_1"),
    ~ 1 + x + (1 | g/h),
    random_effects_formula(list(a = ~ (1 | g), b = ~ (0 + z | g)))
  )
  for(formula in formulas){
    prior_list <- if(inherits(formula, "BayesTools_random_effects")){
      block_names_prior_list()["intercept"]
    }else{
      block_names_prior_list()
    }
    info <- paste(deparse(if(inherits(formula, "BayesTools_random_effects")) formula$formula else formula),
                  collapse = "")
    compiled <- block_names_compile(formula, random_prior = random_prior, prior_list = prior_list)
    draws <- block_names_prior_draws(compiled)
    fit <- .parameter_catalog_test_fit(
      chains         = coda::mcmc.list(coda::mcmc(draws)),
      prior_list     = compiled$prior_list,
      formula_design = list(mu = compiled$formula_design),
      formula_scale  = list(mu = compiled$formula_scale)
    )
    saved <- tempfile(fileext = ".rds")
    saveRDS(fit, saved)
    fit <- readRDS(saved)
    stored <- attr(fit, "formula_design")$mu$random_effects
    expect_false(
      any(vapply(stored, function(term) any(c("automatic_name", "name_hint") %in% names(term)), logical(1))),
      info = info
    )
    expect_no_error(BayesTools:::.bt_JAGS_bridge_formula_context(
      fit = fit,
      formula_list = list(mu = formula),
      formula_data_list = list(mu = data),
      formula_prior_list = list(mu = prior_list),
      formula_scale_list = NULL,
      formula_random_prior_list = list(mu = random_prior)
    ))

    carried <- JAGS_formula_draws(draws, formula, "mu", data, prior_list, prior_random = random_prior)
    saveRDS(carried, saved)
    carried <- readRDS(saved)
    replayed <- JAGS_formula_draws(carried, formula, "mu", data, prior_list, prior_random = random_prior)
    expect_identical(
      attr(replayed, "formula_design")$mu$random_effects,
      attr(carried, "formula_design")$mu$random_effects,
      info = info
    )
    unlink(saved)
  }
})

test_that("random_effects_formula() names unnamed terms within each component", {

  random <- random_effects_formula(list(a = ~ (1 | g) + (0 + x | g), b = ~ (1 | h)))
  expect_identical(
    vapply(random$terms, `[[`, character(1), "block_name"),
    c("a_g", "a_g_1", "b")
  )
  expect_identical(random$components, list(a = c("a_g", "a_g_1"), b = "b"))
  expect_identical(
    random$formula[[2L]],
    quote(us(1 | g, name = "a_g") + us(0 + x | g, name = "a_g_1") + us(1 | h, name = "b"))
  )

  automatic <- block_names_compile(random, prior_list = block_names_prior_list()["intercept"])
  hand <- block_names_compile(
    random_effects_formula(list(
      a = ~ us(1 | g, name = "a_g") + us(0 + x | g, name = "a_g_1"),
      b = ~ us(1 | h, name = "b")
    )),
    prior_list = block_names_prior_list()["intercept"]
  )
  expect_identical(block_names_of(automatic), c("a_g", "a_g_1", "b"))
  expect_same_compiled_model(automatic, hand, "components")

  unnamed <- random_effects_formula(~ (1 | g) + (0 + x | g))
  expect_identical(vapply(unnamed$terms, `[[`, character(1), "block_name"), c("g", "g_1"))
})

test_that("a prior that addresses a block by name keeps the refusal", {

  sd_prior <- block_names_sd_prior()
  condition <- expect_error(
    block_names_compile(
      ~ 1 + x + (1 | g) + random(0 + x | g, covariance = "diag") + (1 | h) + (0 + z || h),
      random_prior = prior_random(sd = sd_prior, study = random_block(sd = sd_prior))
    ),
    class = "BayesTools_random_effect_block_names"
  )
  expect_s3_class(condition, c("BayesTools_random_effects_error", "simpleError"))
  expect_identical(condition$reason, "named_priors")
  expect_identical(condition$blocks, c("g", "g_1", "h", "h_1"))
  expect_identical(
    conditionMessage(condition),
    paste0(
      "Random-effect block names must be unique. Terms without a 'name' that ",
      "share a grouping factor are named automatically only when 'prior_random' ",
      "addresses no block by name, and it addresses 'study'. ",
      "The terms '1 | g' and '0 + x | g' share the grouping factor 'g' ",
      "(automatic names 'g' and 'g_1'); name them, for example ",
      "'us(1 | g, name = \"...\")' and ",
      "'random(0 + x | g, covariance = \"diag\", name = \"...\")'. ",
      "The terms '1 | h' and '0 + z | h' share the grouping factor 'h' ",
      "(automatic names 'h' and 'h_1'); name them, for example ",
      "'us(1 | h, name = \"...\")' and 'diag(0 + z | h, name = \"...\")'."
    )
  )

  # every block-specific entry: a random_block() override (also of an
  # automatic name) and the 'terms' of a variance allocation
  addressing <- list(
    prior_random(sd = sd_prior, g = random_block(sd = sd_prior)),
    prior_random(sd = sd_prior, g_1 = random_block(parameterization = "centered")),
    prior_random(random_variance_allocation(name = "total", terms = c("g", "g_1"), sd = sd_prior))
  )
  for(i in seq_along(addressing)){
    expect_error(
      block_names_compile(~ 1 + x + (1 | g) + (0 + x | g), random_prior = addressing[[i]]),
      "^Random-effect block names must be unique\\. Terms without a 'name'",
      class = "BayesTools_random_effect_block_names",
      info = i
    )
  }
  expect_error(
    block_names_compile(~ 1 + x + (1 | g) + cs(t | g),
                        random_prior = addressing[[1L]]),
    "'cs(t | g, name = \"...\")'",
    fixed = TRUE,
    class = "BayesTools_random_effect_block_names"
  )

  # an allocation without 'terms' takes every block: the names of its
  # 'inclusion' gates are block names; naming the blocks by hand attaches the
  # same gate to the block of that name
  for(gate in c("g", "g_1")){
    gated <- prior_random(random_variance_allocation(
      name = "total", sd = sd_prior,
      inclusion = stats::setNames(list(prior("spike", list(0.25))), gate)
    ))
    condition <- expect_error(
      block_names_compile(~ 1 + x + (1 | g) + (0 + x | g), random_prior = gated),
      paste0("and it addresses '", gate, "'. The terms '1 | g' and '0 + x | g'"),
      fixed = TRUE,
      class = "BayesTools_random_effect_block_names",
      info = gate
    )
    expect_identical(condition$reason, "named_priors", info = gate)
    expect_identical(condition$blocks, c("g", "g_1"), info = gate)

    named <- block_names_compile(~ 1 + x + us(1 | g, name = "g") + us(0 + x | g, name = "g_1"),
                                 random_prior = gated)
    lines <- strsplit(named$formula_syntax, "\n", fixed = TRUE)[[1L]]
    sd_lines <- grep("^mu__xREx__g(_1)?_(intercept|x) = ", lines, value = TRUE)
    expect_length(sd_lines, 2L)
    expect_identical(
      grepl(paste0("mu__xRE_ALLOCx_total__include_", gate, "_indicator"), sd_lines, fixed = TRUE),
      c("g", "g_1") == gate,
      info = gate
    )
  }

  # also for the terms of a random_effects_formula() object
  random <- random_effects_formula(list(a = ~ (1 | g) + (0 + x | g), b = ~ (1 | h)))
  expect_error(
    block_names_compile(
      random,
      prior_list = block_names_prior_list()["intercept"],
      random_prior = prior_random(sd = sd_prior, b = random_block(sd = sd_prior))
    ),
    "(automatic names 'a_g' and 'a_g_1')",
    fixed = TRUE,
    class = "BayesTools_random_effect_block_names"
  )

  # a known group covariance is attached by name as well
  covariance <- diag(4)
  dimnames(covariance) <- list(levels(block_names_data()$g), levels(block_names_data()$g))
  condition <- expect_error(
    random_effects_formula(~ (1 | g) + (0 + x | g), group_covariance = list(g = covariance)),
    class = "BayesTools_random_effect_block_names"
  )
  expect_identical(
    conditionMessage(condition),
    paste0(
      "Random-effect block names must be unique. Terms without a 'name' that ",
      "share a grouping factor are named automatically only when 'group_covariance' ",
      "addresses no block by name, and it addresses 'g'. ",
      "The terms '1 | g' and '0 + x | g' share the grouping factor 'g' ",
      "(automatic names 'g' and 'g_1'); name them, for example ",
      "'us(1 | g, name = \"...\")' and 'us(0 + x | g, name = \"...\")'."
    )
  )

  # naming the terms resolves the refusal
  named <- block_names_compile(
    ~ 1 + x + us(1 | g, name = "g_int") + us(0 + x | g, name = "g_x"),
    random_prior = prior_random(sd = sd_prior, g_x = random_block(sd = prior("gamma", list(2, 2))))
  )
  expect_identical(block_names_of(named), c("g_int", "g_x"))
})

test_that("the naming hint of a nested term names the term as written and keeps its grouping", {

  sd_prior <- block_names_sd_prior()
  condition <- expect_error(
    block_names_compile(
      ~ 1 + x + (1 | g/h) + (0 + x | g/h),
      random_prior = prior_random(sd = sd_prior, g = random_block(sd = sd_prior))
    ),
    class = "BayesTools_random_effect_block_names"
  )
  expect_identical(condition$blocks, c("h_g", "g", "h_g_1", "g_1"))
  hint <- "'us(1 | g/h, name = \"...\")' and 'us(0 + x | g/h, name = \"...\")'"
  expect_identical(
    conditionMessage(condition),
    paste0(
      "Random-effect block names must be unique. Terms without a 'name' that ",
      "share a grouping factor are named automatically only when 'prior_random' ",
      "addresses no block by name, and it addresses 'g'. ",
      "The terms '1 | h:g' and '0 + x | h:g' share the grouping factor 'h:g' ",
      "(automatic names 'h_g' and 'h_g_1'); name them, for example ", hint,
      " (a nested term gives its name to each of its levels with the level appended, ",
      "'<name>_h_g' to the level 'h:g'). ",
      "The terms '1 | g' and '0 + x | g' share the grouping factor 'g' ",
      "(automatic names 'g' and 'g_1'); name them, for example ", hint,
      " (a nested term gives its name to each of its levels with the level appended, ",
      "'<name>_g' to the level 'g')."
    )
  )

  # following the hints literally (a name for each term as written) keeps the
  # grouping of every level: its label, nesting, group order, and group index
  formulas <- list(
    ~ 1 + x + (1 | g/h) + (0 + x | g/h),
    ~ 1 + x + (1 + x || g/h) + (0 + z | g/h),
    ~ 1 + x + random(1 | g/h, covariance = "diag") + (0 + x | g/h) + (1 | h)
  )
  for(formula in formulas){
    info <- deparse(formula)
    automatic <- block_names_compile(formula)$formula_design$random_effects
    hints <- unique(unlist(lapply(automatic, `[[`, "name_hint")))
    expect_length(hints, 2L)
    named_terms <- vapply(seq_along(hints), function(k){
      sub("\"...\"", paste0("\"term", k, "\""), hints[[k]], fixed = TRUE)
    }, character(1))
    rest <- if(length(automatic) > 4L) " + (1 | h)" else ""
    hinted <- block_names_compile(stats::as.formula(paste0(
      "~ 1 + x + ", paste(named_terms, collapse = " + "), rest
    )))$formula_design$random_effects
    expect_identical(
      vapply(hinted, `[[`, character(1), "block_name"),
      c("term1_h_g", "term1_g", "term2_h_g", "term2_g", if(nzchar(rest)) "h"),
      info = info
    )
    for(i in seq_along(automatic)){
      for(field in c("group_label", "group_nesting_components", "group_levels",
                     "group_map", "structure")){
        expect_identical(hinted[[i]][[field]], automatic[[i]][[field]], info = paste(info, i, field))
      }
    }
  }
})

test_that("automatic names that collide with another block name are refused", {

  condition <- expect_error(
    block_names_compile(~ 1 + x + (1 | g) + (0 + x | g) + us(1 | h, name = "g_1")),
    class = "BayesTools_random_effect_block_names"
  )
  expect_s3_class(condition, c("BayesTools_random_effects_error", "simpleError"))
  expect_identical(condition$reason, "name_collision")
  expect_identical(condition$blocks, "g_1")
  expect_identical(
    conditionMessage(condition),
    paste0(
      "Random-effect block names must be unique. Block name 'g_1' is the automatic ",
      "name of the term '0 + x | g' and the name of the term '1 | h'. Name the terms ",
      "so that every block name is unique, for example 'us(0 + x | g, name = \"...\")'."
    )
  )

  # a grouping factor called 'g.1' (sanitized to 'g_1'), and a first automatic
  # name taken by an explicit name
  expect_error(
    block_names_compile(~ 1 + x + (1 | g) + (0 + x | g) + (1 | g.1)),
    paste0(
      "Block name 'g_1' is the automatic name of the term '0 + x | g' and the ",
      "name of the term '1 | g.1'."
    ),
    fixed = TRUE,
    class = "BayesTools_random_effect_block_names"
  )
  expect_error(
    block_names_compile(~ 1 + x + (1 | g) + (0 + x | g) + us(1 | h, name = "g")),
    "Block name 'g' is the automatic name of the term '1 | g' and the name of the term '1 | h'.",
    fixed = TRUE,
    class = "BayesTools_random_effect_block_names"
  )
  expect_error(
    random_effects_formula(~ (1 | g) + (0 + x | g) + us(1 | h, name = "g_1")),
    class = "BayesTools_random_effect_block_names"
  )

  # a nested level is named through the nested term as written
  condition <- expect_error(
    block_names_compile(~ 1 + x + (1 | g/h) + (0 + x | g/h) + us(1 | h, name = "h_g_1")),
    class = "BayesTools_random_effect_block_names"
  )
  expect_identical(condition$blocks, "h_g_1")
  expect_identical(
    conditionMessage(condition),
    paste0(
      "Random-effect block names must be unique. Block name 'h_g_1' is the automatic ",
      "name of the term '0 + x | h:g' and the name of the term '1 | h'. Name the terms ",
      "so that every block name is unique, for example 'us(0 + x | g/h, name = \"...\")' ",
      "(a nested term gives its name to each of its levels with the level appended, ",
      "'<name>_h_g' to the level 'h:g')."
    )
  )

  # duplicated explicit names keep the released refusal
  condition <- expect_error(
    block_names_compile(~ 1 + x + us(1 | g, name = "a") + us(1 | h, name = "a")),
    "^Random-effect block names must be unique\\.$"
  )
  expect_false(inherits(condition, "BayesTools_random_effect_block_names"))
})

test_that("automatically named blocks keep their names in labels, prediction, bridge sampling, and replay", {

  data <- block_names_data()
  prior_list <- block_names_prior_list()
  random_prior <- prior_random(sd = block_names_sd_prior())
  automatic_formula <- ~ 1 + x + (1 | g) + (0 + x | g)
  hand_formula <- ~ 1 + x + us(1 | g, name = "g") + us(0 + x | g, name = "g_1")
  compile <- function(formula){
    block_names_compile(formula, random_prior = random_prior, formula_scale = list(x = TRUE))
  }
  automatic <- compile(automatic_formula)
  hand <- compile(hand_formula)

  draws <- block_names_prior_draws(automatic)
  fit_of <- function(result){
    .parameter_catalog_test_fit(
      chains         = coda::mcmc.list(coda::mcmc(draws)),
      prior_list     = result$prior_list,
      formula_design = list(mu = result$formula_design),
      formula_scale  = list(mu = result$formula_scale)
    )
  }
  automatic_fit <- fit_of(automatic)
  hand_fit <- fit_of(hand)

  # labels: the parameter catalog and the summary table, also on the original scale
  catalog <- parameter_catalog(automatic_fit)$quantities
  expect_identical(
    catalog$canonical_name[!catalog$internal],
    c("mu_intercept", "mu_x", "(mu) g: sd(intercept)", "(mu) g: var(intercept)",
      "(mu) g_1: sd(x)", "(mu) g_1: var(x)")
  )
  expect_identical(catalog, parameter_catalog(hand_fit)$quantities)
  for(transform_scaled in c(FALSE, TRUE)){
    table <- JAGS_estimates_table(automatic_fit, transform_scaled = transform_scaled)
    expect_identical(
      rownames(table),
      c("(mu) intercept", "(mu) x", "(mu) g: sd(intercept)", "(mu) g_1: sd(x)"),
      info = transform_scaled
    )
    expect_identical(
      as.data.frame(table),
      as.data.frame(JAGS_estimates_table(hand_fit, transform_scaled = transform_scaled)),
      info = transform_scaled
    )
  }
  expect_identical(
    vapply(JAGS_formula_design(automatic_fit, "mu")$random_effects, `[[`, character(1), "block_name"),
    c("g", "g_1")
  )

  # prediction selects the blocks by their automatic names, also through the
  # random-effect terms of the supplied formula
  new_data <- data[c(1, 7, 13), ]
  for(target in c("conditional", "marginal")){
    predicted <- JAGS_predict_formula(automatic_fit, "mu", formula = automatic_formula,
                                      data = new_data, formula_target = target, blocks = "g_1")
    expected <- JAGS_predict_formula(hand_fit, "mu", formula = hand_formula,
                                     data = new_data, formula_target = target, blocks = "g_1")
    expect_identical(predicted$value, expected$value, info = target)
    expect_identical(predicted$vcov, expected$vcov, info = target)
    expect_identical(predicted$metadata$blocks, "g_1", info = target)
  }
  expect_identical(
    JAGS_predict_formula(automatic_fit, "mu", formula = automatic_formula, data = new_data)$value,
    JAGS_predict_formula(automatic_fit, "mu", data = new_data, blocks = c("g", "g_1"))$value
  )

  # bridge sampling: the stochastic coordinates and the reconstructed parameter
  bridge <- BayesTools:::.bt_JAGS_formula_random_bridge_parameters(
    list(mu = automatic$formula_design)
  )$parameters
  expect_true(all(startsWith(bridge, "mu__xREx__g_xRE_Zx[") | startsWith(bridge, "mu__xREx__g_1_xRE_Zx[")))
  expect_identical(
    JAGS_marglik_parameters_formula(
      samples = draws[1L, ], formula_list = NULL, formula_data_list = NULL,
      formula_prior_list = list(mu = automatic$prior_list), prior_list_parameters = list(),
      formula_design_list = list(mu = attr(automatic_fit, "formula_design")$mu)
    ),
    JAGS_marglik_parameters_formula(
      samples = draws[1L, ], formula_list = NULL, formula_data_list = NULL,
      formula_prior_list = list(mu = hand$prior_list), prior_list_parameters = list(),
      formula_design_list = list(mu = attr(hand_fit, "formula_design")$mu)
    )
  )

  # replay: bridge sampling with the supplied formula inputs rebuilds the fitted
  # design, and so do draws that carry it
  expect_no_error(BayesTools:::.bt_JAGS_bridge_formula_context(
    fit = automatic_fit,
    formula_list = list(mu = automatic_formula),
    formula_data_list = list(mu = data),
    formula_prior_list = list(mu = prior_list),
    formula_scale_list = list(mu = list(x = TRUE)),
    formula_random_prior_list = list(mu = random_prior)
  ))
  carried <- JAGS_formula_draws(draws, automatic_formula, "mu", data, prior_list,
                                formula_scale = list(x = TRUE), prior_random = random_prior)
  replayed <- JAGS_formula_draws(carried, automatic_formula, "mu", data, prior_list,
                                 formula_scale = list(x = TRUE), prior_random = random_prior)
  expect_identical(
    vapply(attr(replayed, "formula_design")$mu$random_effects, `[[`, character(1), "block_name"),
    c("g", "g_1")
  )
})
