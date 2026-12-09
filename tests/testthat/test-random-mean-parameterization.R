skip_if_not_test_profile("unit")

.mean_parameterization_compile <- function(mode = "mean_centered",
                                           effect = prior("t", list(0, .7, 3)),
                                           sd = prior("cauchy", list(0, .4), list(0, Inf)),
                                           formula = ~ 1 + x + id(1 | study),
                                           marginalized = NULL, random = NULL){

  data <- data.frame(study = factor(rep(c("a", "b"), each = 4L)),
                     site = factor(rep(c("one", "two"), 4L)), x = rep(-1:2, 2L))
  if(is.null(random)){
    random <- prior_random(study = random_block(sd = sd, parameterization = mode,
      monitor = random_monitor(latent = TRUE, coefficients = TRUE)))
  }
  JAGS_formula(formula, "mu", data,
    prior_list = list(intercept = effect, x = prior("normal", list(0, .5))),
    prior_random = random, random_effects_compile = random_effects_compile(marginalized))
}

# four groups observed on a three-level factor twice, a row-level covariate,
# and a group-level covariate
.mean_design_data <- function(){

  data <- expand.grid(rep = 1:2, f = factor(c("a", "b", "c")), g = factor(1:4))
  data$x <- rep(c(-1, 0.5, 1.5), length.out = nrow(data)) + as.integer(data$g) / 10
  data$w <- c(-0.4, 0.1, 0.3, 0.6)[as.integer(data$g)]
  data
}

.mean_design_compile <- function(formula, random, data = .mean_design_data(), ...){

  unit <- prior("normal", list(0, 1))
  priors <- list(intercept = unit, x = unit, w = unit, v = unit,
                 f = prior_factor("normal", list(0, 1), contrast = "treatment"))
  terms <- c("intercept", attr(stats::terms(formula), "term.labels"))
  terms <- terms[!grepl("|", terms, fixed = TRUE)]
  JAGS_formula(formula, "mu", data, prior_list = priors[intersect(names(priors), terms)],
               prior_random = random, ...)
}

# The location maps reproduce the absorbed fixed columns on the fitted rows:
# Z A plus the stored residual = X_a for constant maps, the group values for
# group maps, and Z P = Z_p for a linked parent.
.expect_mean_translation_identity <- function(result){

  design <- result$formula_design
  X <- design$model_matrix
  blocks <- stats::setNames(design$random_effects,
                            vapply(design$random_effects, `[[`, character(1), "block_name"))
  for(term in blocks){
    spec <- term$mean_translation
    if(is.null(spec)) next
    Z <- term$model_matrix
    if(!is.null(spec$constant)){
      residual <- if(is.null(spec$constant$residual)) 0 else spec$constant$residual
      expect_lt(max(abs(Z %*% spec$constant$map + residual - X[, spec$constant$columns, drop = FALSE])), 1e-15)
      expect_identical(is.null(spec$residual_term), is.null(spec$constant$residual))
    }
    if(!is.null(spec$group)){
      expect_true(all(Z[, spec$group$column] == 1))
      expect_identical(unname(X[, spec$group$columns, drop = FALSE]),
                       spec$group$values[term$group_map, , drop = FALSE])
    }
    if(!is.null(spec$parent)){
      parent <- blocks[[spec$parent$block]]
      expect_identical(spec$parent$index[term$group_map], parent$group_map)
      expect_lt(max(abs(Z %*% spec$parent$map - parent$model_matrix)), 1e-12)
      expect_identical(parent$mean_translation$child, term$block_name)
    }
  }
}

test_that("mean centering retains arbitrary effect priors and residual moderators", {

  for(case in c("student", "point", "log")){
    formula <- ~ 1 + x + id(1 | study)
    effect <- switch(case, student = prior("t", list(0, .7, 3)),
      point = prior("point", list(0)), log = prior("gamma", list(2, 1)))
    if(case == "log") attr(formula, "log(intercept)") <- TRUE
    translated <- .mean_parameterization_compile(effect = effect, formula = formula)
    centered <- .mean_parameterization_compile("centered", effect = effect, formula = formula)
    term <- translated$formula_design$random_effects[[1L]]
    plan <- term$mean_translation
    contribution <- if(case == "log") "log(mu_intercept)" else "mu_intercept"
    expect_identical(plan$absorbed_terms, "intercept")
    expect_identical(plan$constant$expressions, contribution)
    expect_match(translated$formula_syntax,
      paste0(plan$location_name, "[g,1] ~ dnorm(", contribution, ","), fixed = TRUE)
    expect_match(translated$formula_syntax,
      paste0(plan$coefficient_name, "[g,1] <- ", plan$location_name, "[g,1] - ", contribution),
      fixed = TRUE)
    expect_match(translated$formula_syntax,
      paste0("mu[i] = mu_x * mu_data_x[i] + ", plan$location_name,
        "[", plan$group_map_name, "[i],1]"), fixed = TRUE)
    # the scalar block reads no design columns
    expect_false(any(grepl("_xRE_DATAx", names(translated$data), fixed = TRUE)))
    prior_fields <- function(priors) lapply(priors, function(prior){

      prior[c("distribution", "parameters", "truncation", "prior_weights")]
    })
    expect_equal(prior_fields(translated$prior_list), prior_fields(centered$prior_list))
    expect_identical(translated$add_parameters, centered$add_parameters)
    expect_identical(centered$formula_design$random_effects[[1L]]$parameterization_resolved,
      "centered")
  }
})

test_that("mean centering keeps semantic deviations and the canonical bridge measure", {

  translated <- .mean_parameterization_compile()
  centered <- .mean_parameterization_compile("centered")
  design <- translated$formula_design
  term <- design$random_effects[[1L]]
  z_names <- as.vector(.bt_random_effect_latent_names(term, term$n_groups, term$n_columns))
  coef_names <- as.vector(.bt_random_effect_coefficient_names(term, term$n_groups, term$n_columns))
  location_names <- paste0(term$mean_translation$location_name, "[", seq_len(term$n_groups), ",1]")
  map <- .bt_build_parameter_map(c(names(translated$prior_list), z_names, coef_names, location_names),
    prior_list = translated$prior_list, formula_design = list(mu = design))
  location <- match(location_names, map$coordinates$coordinate_name)
  expect_false(anyNA(location))
  expect_true(all(map$coordinates$internal[location]))
  expect_identical(map$coordinates$role[location], rep("random_mean_coordinate", 2L))
  expect_false(any(grepl("_xRE_MEANx", map$quantities$canonical_name, fixed = TRUE)))
  expect_false(any(grepl("_xRE_MEANx", map$aliases$alias, fixed = TRUE)))
  translated_bridge <- .bt_JAGS_formula_random_bridge_parameters(list(mu = design))
  expect_identical(translated_bridge,
    .bt_JAGS_formula_random_bridge_parameters(list(mu = centered$formula_design)))
  expect_identical(translated_bridge$parameters, z_names)

  # The actual compiler metadata, with deterministic parameter values rather
  # than a fabricated fit object, must reconstruct the original deviations.
  values <- matrix(c(.2, -.1, .6, -.3, .4), 1L,
    dimnames = list(NULL, c("mu_intercept", "mu_x", term$sd_parameter_names, z_names)))
  deviation <- .bt_try_random_effect_contribution_from_latent(term,
    term$model_matrix, term$group_map, values, translated$prior_list)
  expect_equal(as.numeric(deviation), .6 * c(-.3, .4)[term$group_map], tolerance = 1e-14)

  changed <- design
  changed$random_effects[[1L]]$mean_translation$constant$expressions <- "mu_x"
  condition <- tryCatch(.bt_JAGS_bridge_validate_formula_random_design("mu", design, changed),
    error = identity)
  expect_identical(conditionMessage(condition), paste0(
    "JAGS_bridgesampling() rebuilt formula random-effect design does not match the fitted design for parameter 'mu', ",
    "block 'study': random-effect parameterization differs. ",
    "Supply the same formula, data, scaling, and prior_random() metadata used to fit the model."))
  expect_null(conditionCall(condition))
})

test_that("mean centering absorbs the fixed terms that a multi-column block spans", {

  sd <- prior("normal", list(0, 1), list(0, Inf))
  block <- function(...) prior_random(g = random_block(sd = sd, parameterization = "mean_centered", ...))

  # indicator columns of f span the intercept and the treatment-coded f
  us <- .mean_design_compile(~ f + us(0 + f | g),
    block(cor = prior_lkj(eta = 1), contrasts = c(f = "independent")))
  spec <- us$formula_design$random_effects[[1L]]$mean_translation
  expect_identical(spec$absorbed_terms, c("intercept", "f"))
  expect_equal(spec$constant$map, rbind(c(1, 0, 0), c(1, 1, 0), c(1, 0, 1)))
  expect_identical(spec$constant$expressions, c("mu_intercept", "mu_f[1]", "mu_f[2]"))
  expect_match(us$formula_syntax, "mu__xREx__g_xRE_LOCx[2] <- mu_intercept + mu_f[1]", fixed = TRUE)
  # sequential conditionals through the LKJ factor
  expect_match(us$formula_syntax, paste0(
    "mu__xREx__g_xRE_MEANx[g,2] ~ dnorm(mu__xREx__g_xRE_LOCx[2] + mu__xREx__g_xRE_STDx[2] * ",
    "(mu__xREx__g_xRE_CORx_L[2,1] * mu__xREx__g_xRE_Zx[g,1]), ",
    "pow(mu__xREx__g_xRE_STDx[2] * mu__xREx__g_xRE_CORx_L[2,2], -2))"), fixed = TRUE)
  expect_match(us$formula_syntax, paste0(
    "mu[i] = inprod(mu__xREx__g_xRE_MEANx[mu__xREx__g_xRE_MAPx[i],1:3], ",
    "mu__xREx__g_xRE_DATAx[i,1:3])"), fixed = TRUE)
  expect_false(grepl("dmnorm", us$formula_syntax, fixed = TRUE))
  expect_false("mu_data_f" %in% names(us$data))
  expect_null(us$formula_design$jags_data_names[["f"]])
  .expect_mean_translation_identity(us)

  # a random intercept and slope span the intercept and the slope of x, also
  # when x is scaled (both parts read the same scaled column)
  for(scale in list(NULL, list(x = TRUE))){
    slope <- .mean_design_compile(~ x + (1 + x | g), block(cor = prior_lkj(eta = 1)), formula_scale = scale)
    spec <- slope$formula_design$random_effects[[1L]]$mean_translation
    expect_identical(spec$absorbed_terms, c("intercept", "x"))
    expect_equal(spec$constant$map, diag(2))
    .expect_mean_translation_identity(slope)
  }

  # independent and structured blocks: scalar conditionals, an indicator
  # layout reads the column of each row
  diag_block <- .mean_design_compile(~ f + diag(0 + f | g), block(contrasts = c(f = "independent")))
  expect_match(diag_block$formula_syntax,
    "mu__xREx__g_xRE_MEANx[g,3] ~ dnorm(mu__xREx__g_xRE_LOCx[3], pow(mu__xREx__g_xRE_STDx[3], -2))",
    fixed = TRUE)
  .expect_mean_translation_identity(diag_block)
  cs <- .mean_design_compile(~ f + cs(f | g), block())
  expect_match(cs$formula_syntax,
    "mu[i] = mu__xREx__g_xRE_MEANx[mu__xREx__g_xRE_MAPx[i],mu__xREx__g_xRE_COLx[i]]", fixed = TRUE)
  # the compound-symmetry prefix recurrence of the noncentered transform
  expect_match(cs$formula_syntax, paste0(
    "mu__xREx__g_xRE_MEANx[g,3] ~ dnorm(mu__xREx__g_xRE_LOCx[3] + mu__xREx__g_xRE_STDx[3] * ",
    "(mu__xREx__g_xRE_CS_PREFIXx[g,2]), pow(mu__xREx__g_xRE_STDx[3] * mu__xREx__g_xRE_CS_DIAGx[3], -2))"),
    fixed = TRUE)
  expect_false(grepl("_xRE_CORx_L", cs$formula_syntax, fixed = TRUE))
  ar1 <- .mean_design_compile(~ f + ar1(f | g), block())
  expect_match(ar1$formula_syntax, paste0(
    "mu__xREx__g_xRE_MEANx[g,2] ~ dnorm(mu__xREx__g_xRE_LOCx[2] + mu__xREx__g_xRE_STDx[2] * ",
    "(mu__xREx__g_rho * mu__xREx__g_xRE_UNIT_COEFx[g,1]), ",
    "pow(mu__xREx__g_xRE_STDx[2] * mu__xREx__g_xRE_AR_INNOVx, -2))"), fixed = TRUE)
  .expect_mean_translation_identity(ar1)
  .expect_mean_translation_identity(cs)

  # terms outside the span, and a term only partly in it (a random slope on
  # one indicator of f), stay in the predictor
  partial <- .mean_design_compile(~ x + f + (1 + x | g), block(cor = prior_lkj(eta = 1)))
  spec <- partial$formula_design$random_effects[[1L]]$mean_translation
  expect_identical(spec$absorbed_terms, c("intercept", "x"))
  expect_match(partial$formula_syntax, "mu[i] = inprod(mu_f, mu_data_f[i,]) + inprod(", fixed = TRUE)
  .expect_mean_translation_identity(partial)
  data <- .mean_design_data()
  data$b <- as.numeric(data$f == "b")
  indicator <- .mean_design_compile(~ f + (1 + b | g), block(cor = prior_lkj(eta = 1)), data = data)
  expect_identical(indicator$formula_design$random_effects[[1L]]$mean_translation$absorbed_terms, "intercept")

  # a map that reproduces its columns only up to rounding (mean-difference
  # random contrasts against treatment-coded fixed effects) keeps the residual
  # in the predictor
  meandif <- .mean_design_compile(~ f + (1 + f | g), block(cor = prior_lkj(eta = 1), contrasts = c(f = "meandif")))
  spec <- meandif$formula_design$random_effects[[1L]]$mean_translation
  expect_identical(spec$absorbed_terms, c("intercept", "f"))
  design <- meandif$formula_design
  residual <- design$model_matrix[, spec$constant$columns] - design$random_effects[[1L]]$model_matrix %*% spec$constant$map
  if(any(residual != 0)){
    expect_equal(meandif$data$mu__xREx__g_xRE_RESIDx, unname(residual))
    expect_match(meandif$formula_syntax,
      "+ inprod(mu__xREx__g_xRE_ACOEFx[1:3], mu__xREx__g_xRE_RESIDx[i,1:3])", fixed = TRUE)
  }else{
    expect_null(spec$constant$residual)
  }
  .expect_mean_translation_identity(meandif)
})

test_that("mean centering absorbs group-level terms and links nested blocks", {

  sd <- prior("normal", list(0, 1), list(0, Inf))
  centered <- function() random_block(sd = sd, parameterization = "mean_centered")

  # a group-level covariate enters the location of the random intercept
  moderator <- .mean_design_compile(~ x + w + (1 | g), prior_random(g = centered()))
  spec <- moderator$formula_design$random_effects[[1L]]$mean_translation
  expect_identical(spec$absorbed_terms, c("intercept", "w"))
  expect_identical(spec$group$expressions, "mu_w")
  expect_match(moderator$formula_syntax, paste0(
    "mu__xREx__g_xRE_LOCx[g,1] <- mu_intercept + inprod(mu__xREx__g_xRE_GLEVx[g,1:1], ",
    "mu__xREx__g_xRE_GCOEFx[1:1])"), fixed = TRUE)
  expect_equal(moderator$data$mu__xREx__g_xRE_GLEVx, matrix(c(-0.4, 0.1, 0.3, 0.6), ncol = 1L))
  expect_false("mu_data_w" %in% names(moderator$data))
  .expect_mean_translation_identity(moderator)

  # nested blocks: the coarser block takes the intercept, the finer one f
  # (constant within its groups) and the coarser block's locations
  nested <- .mean_design_compile(~ f + (1 | g/f),
    prior_random(sd = sd, g = centered(), f_g = centered()))
  blocks <- stats::setNames(nested$formula_design$random_effects,
    vapply(nested$formula_design$random_effects, `[[`, character(1), "block_name"))
  expect_identical(blocks$g$mean_translation$absorbed_terms, "intercept")
  expect_identical(blocks$g$mean_translation$child, "f_g")
  expect_identical(blocks$f_g$mean_translation$absorbed_terms, "f")
  expect_identical(blocks$f_g$mean_translation$parent$block, "g")
  expect_match(nested$formula_syntax, "mu[i] = mu__xREx__f_g_xRE_MEANx[mu__xREx__f_g_xRE_MAPx[i],1]", fixed = TRUE)
  expect_match(nested$formula_syntax,
    "mu__xREx__g_xRE_MEANx[mu__xREx__f_g_xRE_PARENTx[g],1]", fixed = TRUE)
  # the parent's rows enter only through its child's locations
  expect_false("mu__xREx__g_xRE_MAPx" %in% names(nested$data))
  .expect_mean_translation_identity(nested)

  # a parent whose map reproduces a nearly constant column only up to a
  # residual keeps that residual in the predictor when its child absorbs its
  # locations
  data <- .mean_design_data()
  data$v <- 1 + rep(c(-1e-10, 1e-10), length.out = nrow(data))
  residual <- .mean_design_compile(~ v + (1 | g/f),
    prior_random(sd = sd, g = centered(), f_g = centered()), data = data)
  blocks <- stats::setNames(residual$formula_design$random_effects,
    vapply(residual$formula_design$random_effects, `[[`, character(1), "block_name"))
  expect_identical(blocks$g$mean_translation$absorbed_terms, c("intercept", "v"))
  expect_identical(blocks$g$mean_translation$child, "f_g")
  expect_match(residual$formula_syntax, paste0(
    "mu[i] = mu__xREx__f_g_xRE_MEANx[mu__xREx__f_g_xRE_MAPx[i],1] + ",
    "inprod(mu__xREx__g_xRE_ACOEFx[1:2], mu__xREx__g_xRE_RESIDx[i,1:2])"), fixed = TRUE)
  .expect_mean_translation_identity(residual)

  # a declared but unobserved level has no group value and no parent: the
  # group-level term stays in the predictor and the blocks are not linked
  data <- .mean_design_data()
  data$g <- factor(data$g, levels = c(levels(data$g), "unused"))
  unused <- .mean_design_compile(~ x + w + (1 | g), prior_random(g = centered()), data = data)
  spec <- unused$formula_design$random_effects[[1L]]$mean_translation
  expect_identical(unused$formula_design$random_effects[[1L]]$n_groups, 5L)
  expect_identical(spec$absorbed_terms, "intercept")
  expect_null(spec$group)
  .expect_mean_translation_identity(unused)
})

test_that("mean centering requires an eligible block with something to translate", {

  expect_error(.mean_parameterization_compile(sd = prior("point", list(0))),
    "Mean-centered parameterization is unavailable for random-effect block 'study': SD prior with an atom at zero.",
    fixed = TRUE)
  expect_error(.mean_parameterization_compile(marginalized = "study"),
    "Mean-centered parameterization is unavailable for marginalized random-effect blocks.", fixed = TRUE)
  sd <- prior("normal", list(0, 1), list(0, Inf))
  # crossed blocks: the second has no fixed term left and no parent
  expect_error(.mean_parameterization_compile(formula = ~ 1 + x + id(1 | study) + id(1 | site),
    random = prior_random(study = random_block(sd = sd, parameterization = "mean_centered"),
      site = random_block(sd = sd, parameterization = "mean_centered"))),
    paste0("Mean-centered parameterization is unavailable for random-effect block 'site': its random-effect ",
      "design spans no fixed term that another mean-centered block does not already absorb, and no ",
      "mean-centered parent block."), fixed = TRUE)

  centered <- prior_random(g = random_block(sd = sd, parameterization = "mean_centered"))
  data <- .mean_design_data()
  # collinear random-effect columns
  data$x2 <- 2 * data$x
  expect_error(.mean_design_compile(~ x + (1 + x + x2 | g), centered, data = data),
    "Mean-centered parameterization is unavailable for random-effect block 'g': its random-effect design is rank deficient.",
    fixed = TRUE)
})

# The parameterization record of every block of a compiled formula, by block.
.mean_resolutions <- function(result){

  blocks <- result$formula_design$random_effects
  stats::setNames(lapply(blocks, function(term){
    c(requested = term$parameterization_requested, resolved = term$parameterization_resolved,
      reason = term$parameterization_reason)
  }), vapply(blocks, `[[`, character(1), "block_name"))
}

.mean_default_reason <- "default hierarchical centering around absorbed fixed terms"
.mean_absorbs_nothing <- paste0(
  "mean centering unavailable: its random-effect design spans no fixed term that an earlier ",
  "mean-centered block does not already absorb, and it has no mean-centered parent block")

# The same JAGS model: syntax, data, priors, and monitored nodes.
.expect_same_mean_model <- function(default, explicit){

  expect_identical(default$formula_syntax, explicit$formula_syntax)
  expect_identical(default$data, explicit$data)
  expect_identical(default$prior_list, explicit$prior_list)
  expect_identical(default$add_parameters, explicit$add_parameters)
}

# A rescue of an explicit mean-centering request compiles the model of
# explicit noncentered requests on the default blocks it leaves out
# ('fallen_back'): the same compilation, syntax, data, priors, monitored
# nodes, and block records, apart from the requested parameterization, the
# reason, and the origin of those blocks.
.expect_rescue_identity <- function(rescue, explicit, fallen_back, label = NULL){

  records <- function(result) stats::setNames(result$formula_design$random_effects,
    vapply(result$formula_design$random_effects, `[[`, character(1), "block_name"))
  for(name in fallen_back){
    expect_identical(unlist(records(rescue)[[name]][c("parameterization_requested", "parameterization_resolved",
      "parameterization_origin")]), c(parameterization_requested = "mean_centered",
      parameterization_resolved = "noncentered", parameterization_origin = "default"), label = label)
    expect_identical(unlist(records(explicit)[[name]][c("parameterization_requested", "parameterization_origin")]),
      c(parameterization_requested = "noncentered", parameterization_origin = "explicit"), label = label)
  }
  without <- function(result){
    result$formula_design$random_effects <- lapply(result$formula_design$random_effects, function(term){
      if(term$block_name %in% fallen_back){
        term[c("parameterization_requested", "parameterization_reason", "parameterization_origin")] <- NULL
      }
      term
    })
    result
  }
  expect_identical(without(rescue), without(explicit), label = label)
}

# Each block's resolved parameterization, with the fixed terms that a
# mean-centered block absorbs and the block it links to as its parent.
.mean_block_summary <- function(result){

  blocks <- result$formula_design$random_effects
  stats::setNames(vapply(blocks, function(term){
    spec <- term$mean_translation
    if(is.null(spec)){
      return(term$parameterization_resolved)
    }
    paste0(term$parameterization_resolved, "[", paste(spec$absorbed_terms, collapse = " + "), "]",
           if(!is.null(spec$parent)) paste0(" < ", spec$parent$block))
  }, character(1)), vapply(blocks, `[[`, character(1), "block_name"))
}

# crossed groupings g (four levels) and h (three levels), three rows per cell
.mean_crossed_data <- function(){

  data <- expand.grid(rep = 1:3, g = factor(1:4), h = factor(c("a", "b", "c")))
  data$x <- rep(c(-1, 0.5, 1.5), length.out = nrow(data)) + as.integer(data$g) / 10
  data
}

test_that("the top-level mean-centering default compiles the model of explicit requests", {

  sd <- prior("normal", list(0, 1), list(0, Inf))
  centered <- function() random_block(parameterization = "mean_centered")

  # two nested blocks: the coarser takes the intercept, the finer f and the
  # locations of the coarser
  default <- .mean_design_compile(~ f + (1 | g/f), prior_random(sd = sd, parameterization = "mean_centered"))
  explicit <- .mean_design_compile(~ f + (1 | g/f), prior_random(sd = sd, g = centered(), f_g = centered()))
  .expect_same_mean_model(default, explicit)
  resolutions <- .mean_resolutions(default)
  expect_identical(resolutions$g, c(requested = "mean_centered", resolved = "mean_centered",
                                    reason = .mean_default_reason))
  expect_identical(resolutions$f_g, resolutions$g)
  expect_identical(.mean_resolutions(explicit)$g[["reason"]],
                   "explicit hierarchical centering around absorbed fixed terms")
  expect_identical(lapply(default$formula_design$random_effects, `[[`, "mean_translation"),
                   lapply(explicit$formula_design$random_effects, `[[`, "mean_translation"))
  .expect_mean_translation_identity(default)

  # one correlated block of a random intercept and slope
  default <- .mean_design_compile(~ x + (1 + x | g),
    prior_random(sd = sd, cor = prior_lkj(eta = 1), parameterization = "mean_centered"))
  explicit <- .mean_design_compile(~ x + (1 + x | g),
    prior_random(sd = sd, cor = prior_lkj(eta = 1), g = centered()))
  .expect_same_mean_model(default, explicit)
  expect_identical(default$formula_design$random_effects[[1L]]$mean_translation$absorbed_terms,
                   c("intercept", "x"))

  # automatic block names stay available: two unnamed terms on g are named g
  # and g_1, and each takes its own fixed term
  automatic <- .mean_design_compile(~ x + (1 | g) + (0 + x | g),
                                    prior_random(sd = sd, parameterization = "mean_centered"))
  resolutions <- .mean_resolutions(automatic)
  expect_named(resolutions, c("g", "g_1"))
  expect_identical(unname(vapply(resolutions, `[[`, character(1), "resolved")), rep("mean_centered", 2L))
  absorbed <- lapply(automatic$formula_design$random_effects, function(term) term$mean_translation$absorbed_terms)
  expect_identical(absorbed, list("intercept", "x"))
  .expect_mean_translation_identity(automatic)
})

test_that("the top-level mean-centering default compiles noncentered the blocks that cannot be mean-centered", {

  sd <- prior("normal", list(0, 1), list(0, Inf))
  data <- .mean_crossed_data()
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  compile <- function(random, formula = ~ x + (1 | g) + (1 | h), ...){
    JAGS_formula(formula, "mu", data, prior_list = priors, prior_random = random, ...)
  }

  # crossed blocks: the first takes the intercept, the second has nothing
  # left to absorb and no parent, and is noncentered with the reason
  default <- compile(prior_random(sd = sd, parameterization = "mean_centered"))
  resolutions <- .mean_resolutions(default)
  expect_identical(resolutions$g, c(requested = "mean_centered", resolved = "mean_centered",
                                    reason = .mean_default_reason))
  expect_identical(resolutions$h, c(requested = "mean_centered", resolved = "noncentered",
                                    reason = .mean_absorbs_nothing))
  expect_null(default$formula_design$random_effects[[2L]]$mean_translation)
  # the model of an explicit request on g, with h noncentered
  .expect_same_mean_model(default, compile(prior_random(sd = sd, g = random_block(parameterization = "mean_centered"))))
  .expect_mean_translation_identity(default)

  # an explicit request on the second block outranks the top-level default:
  # g is compiled noncentered (the model of its explicit noncentered request)
  # and h takes the intercept; with explicit requests on both, h is refused
  crossed <- ~ x + (1 | g) + (1 | h)
  requested <- compile(prior_random(sd = sd, parameterization = "mean_centered",
    h = random_block(parameterization = "mean_centered")), formula = crossed)
  expect_identical(.mean_resolutions(requested)$g, c(requested = "mean_centered", resolved = "noncentered",
    reason = paste0("mean centering unavailable: mean-centering it as well would leave the block 'h', which ",
                    "requests mean centering, no fixed term to absorb and no mean-centered parent block")))
  expect_identical(requested$formula_design$random_effects[[2L]]$mean_translation$absorbed_terms, "intercept")
  .expect_rescue_identity(requested, compile(prior_random(sd = sd, parameterization = "mean_centered",
    g = random_block(parameterization = "noncentered"), h = random_block(parameterization = "mean_centered")),
    formula = crossed), "g")
  refusal <- paste0("Mean-centered parameterization is unavailable for random-effect block 'h': its random-effect ",
    "design spans no fixed term that another mean-centered block does not already absorb, and no ",
    "mean-centered parent block. Use parameterization = \"centered\" or \"noncentered\" for this block.")
  expect_error(compile(prior_random(sd = sd, g = random_block(parameterization = "mean_centered"),
    h = random_block(parameterization = "mean_centered"))), refusal, fixed = TRUE)

  # an explicit parameterization of a block wins: with g noncentered, h takes
  # the intercept
  override <- .mean_resolutions(compile(prior_random(sd = sd, parameterization = "mean_centered",
    g = random_block(parameterization = "noncentered"))))
  expect_identical(override$g, c(requested = "noncentered", resolved = "noncentered",
                                 reason = "explicit noncentered parameterization"))
  expect_identical(override$h[["resolved"]], "mean_centered")

  # blocks whose SDs cannot be positive, marginalized blocks, CAR blocks, and
  # rank-deficient designs
  point <- .mean_resolutions(compile(prior_random(sd = sd, parameterization = "mean_centered",
    h = random_block(sd = prior("point", list(0))))))
  expect_identical(point$g[["resolved"]], "mean_centered")
  expect_identical(point$h, c(requested = "mean_centered", resolved = "noncentered",
                              reason = "mean centering unavailable: SD prior with an atom at zero"))
  marginalized <- .mean_resolutions(compile(prior_random(sd = sd, parameterization = "mean_centered"),
    random_effects_compile = random_effects_compile("g")))
  expect_identical(marginalized$g, c(requested = "mean_centered", resolved = "marginalized",
                                     reason = "random effect is analytically marginalized"))
  # the marginalized block absorbs nothing, so h takes the intercept
  expect_identical(marginalized$h[["resolved"]], "mean_centered")
  car_data <- data.frame(id = factor(rep(1:4, each = 3L)), t = rep(c(0, 0.5, 1.5), 4L))
  car <- .mean_resolutions(JAGS_formula(~ 1 + car(t | id), "mu", car_data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(sd = sd, parameterization = "mean_centered")))
  expect_identical(car$id, c(requested = "mean_centered", resolved = "noncentered",
                             reason = "mean centering unavailable: continuous-time AR(1) structure"))
  levels <- c("s1", "s2", "s3")
  kernel <- matrix(c(1, .2, .1, .2, 1.5, .15, .1, .15, 2), 3L, 3L, dimnames = list(levels, levels))
  known <- data.frame(study = factor(rep(levels, each = 4L), levels = levels))
  covariance <- .mean_resolutions(JAGS_formula(
    random_effects_formula(~ 1 | study, group_covariance = random_group_covariance(kernel, scale = "none")),
    "mu", known, prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(sd = sd, parameterization = "mean_centered")))
  expect_identical(covariance$study, c(requested = "mean_centered", resolved = "noncentered",
                                       reason = "mean centering unavailable: known between-group covariance"))
  data$x2 <- 2 * data$x
  rank <- .mean_resolutions(compile(prior_random(sd = sd, parameterization = "mean_centered"),
    formula = ~ x + (1 + x + x2 | g)))
  expect_identical(rank$g, c(requested = "mean_centered", resolved = "noncentered",
                             reason = "mean centering unavailable: rank-deficient random-effect design"))

  # the cells of h and g nest in h, which absorbs nothing after g took the
  # intercept, and in g, whose locations they absorb
  nested <- compile(prior_random(sd = sd, parameterization = "mean_centered"), formula = ~ x + (1 | g) + (1 | h/g))
  resolutions <- .mean_resolutions(nested)
  expect_identical(vapply(resolutions, `[[`, character(1), "resolved"),
                   c(g = "mean_centered", g_h = "mean_centered", h = "noncentered"))
  expect_identical(resolutions$h[["reason"]], .mean_absorbs_nothing)
  expect_identical(nested$formula_design$random_effects[[2L]]$mean_translation$parent$block, "g")
  .expect_mean_translation_identity(nested)

  # the mean-centered set does not depend on the order of crossed blocks: g
  # comes before its cells g:h and takes the intercept, the cells take the
  # locations of g, and k (crossed) is noncentered whether it comes before g
  # in formula order (it would take the intercept and leave g nothing) or
  # after it (nothing left to absorb); the blocks left out once are added
  # back, so k first leaving g out and the cells then leaving k out ends with
  # g and the cells as well
  data$k <- factor(data$rep)
  centered <- function() random_block(parameterization = "mean_centered")
  formulas <- list(k_first = ~ x + (1 | g:h) + (1 | k) + (1 | g), k_last = ~ x + (1 | g:h) + (1 | g) + (1 | k))
  k_reasons <- list(
    k_first = paste0("mean centering unavailable: mean-centering it as well would leave the mean-centered ",
                     "block 'g' no fixed term to absorb and no mean-centered parent block"),
    k_last = .mean_absorbs_nothing)
  for(case in names(formulas)){
    order <- compile(prior_random(sd = sd, parameterization = "mean_centered"), formula = formulas[[case]])
    resolutions <- .mean_resolutions(order)
    expect_identical(vapply(resolutions, `[[`, character(1), "resolved")[c("g_h", "g", "k")],
                     c(g_h = "mean_centered", g = "mean_centered", k = "noncentered"), label = case)
    expect_identical(resolutions$g[["reason"]], .mean_default_reason, label = case)
    expect_identical(resolutions$k[["reason"]], k_reasons[[case]], label = case)
    blocks <- stats::setNames(order$formula_design$random_effects,
                              vapply(order$formula_design$random_effects, `[[`, character(1), "block_name"))
    expect_identical(blocks$g$mean_translation$absorbed_terms, "intercept", label = case)
    expect_identical(blocks$g_h$mean_translation$parent$block, "g", label = case)
    .expect_mean_translation_identity(order)
    # the model of explicit requests on g and its cells, with k noncentered
    .expect_same_mean_model(order, compile(prior_random(sd = sd, g_h = centered(), g = centered()),
                                           formula = formulas[[case]]))
  }
})

# groups g observed at four ordered indices h 'reps' times, a crossed factor
# f, a row-level covariate, and an outcome with correlated group effects
.mean_structured_data <- function(n_groups = 6L, reps = 2L){

  data <- expand.grid(h = 1:4, g = factor(seq_len(n_groups)), rep = seq_len(reps))
  data$f <- factor(c("a", "b", "c")[(seq_len(nrow(data)) %% 3L) + 1L])
  data$x <- ((seq_len(nrow(data)) * 7L) %% 11L - 5) / 5
  group <- as.integer(data$g)
  data$y <- 0.4 + 0.3 * data$x + 0.8 * sin(group * 1.7) + 0.3 * cos(group * 2.3 + data$h) +
    ((seq_len(nrow(data)) * 5L) %% 7L - 3) / 10
  data
}

# The reason that the top-level mean-centering default records for a
# structured block that it compiles noncentered.
.mean_structured_reason <- function(structure){
  paste0("default noncentered parameterization: ", c(
    cs = "compound-symmetry structure", hcs = "heterogeneous compound-symmetry structure",
    ar1 = "AR(1) structure", har = "heterogeneous AR(1) structure")[[structure]])
}

test_that("the top-level mean-centering default compiles structured blocks noncentered", {

  sd <- prior("normal", list(0, 1), list(0, Inf))
  unit <- prior("normal", list(0, 1))
  data <- .mean_structured_data()
  compile <- function(formula, random){
    JAGS_formula(formula, "mu", data, prior_list = list(intercept = unit, x = unit), prior_random = random)
  }
  default <- prior_random(sd = sd, parameterization = "mean_centered")
  explicit <- function(g, parameterization = "mean_centered"){
    prior_random(sd = sd, parameterization = parameterization, g = random_block(parameterization = g))
  }
  mean_default <- c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason)
  for(structure in c("cs", "hcs", "ar1", "har")){
    structured <- c(requested = "mean_centered", resolved = "noncentered",
                    reason = .mean_structured_reason(structure))

    # crossed with an unstructured block, in either formula order: the
    # unstructured block takes the intercept, and the structured block
    # compiles the model of its explicit noncentered request
    for(shape in c("~ x + (1 | f) + %s(h | g)", "~ x + %s(h | g) + (1 | f)")){
      formula <- stats::as.formula(sprintf(shape, structure))
      label <- paste(structure, shape)
      result <- compile(formula, default)
      resolutions <- .mean_resolutions(result)
      expect_identical(resolutions$f, mean_default, label = label)
      expect_identical(resolutions$g, structured, label = label)
      blocks <- stats::setNames(result$formula_design$random_effects,
                                vapply(result$formula_design$random_effects, `[[`, character(1), "block_name"))
      expect_identical(blocks$g$parameterization_origin, "default", label = label)
      expect_null(blocks$g$mean_translation, label = label)
      expect_identical(blocks$f$mean_translation$absorbed_terms, "intercept", label = label)
      .expect_same_mean_model(result, compile(formula, explicit("noncentered")))
      .expect_mean_translation_identity(result)
    }

    # alone: the model of the top-level "noncentered"; an explicit request
    # mean-centers it around the intercept, under either top-level value
    formula <- stats::as.formula(sprintf("~ x + %s(h | g)", structure))
    result <- compile(formula, default)
    expect_identical(.mean_resolutions(result)$g, structured, label = structure)
    .expect_same_mean_model(result, compile(formula, prior_random(sd = sd, parameterization = "noncentered")))
    requested <- compile(formula, explicit("mean_centered"))
    expect_identical(.mean_resolutions(requested)$g, c(requested = "mean_centered", resolved = "mean_centered",
      reason = "explicit hierarchical centering around absorbed fixed terms"), label = structure)
    expect_identical(requested$formula_design$random_effects[[1L]]$mean_translation$absorbed_terms, "intercept",
                     label = structure)
    .expect_mean_translation_identity(requested)
    .expect_same_mean_model(requested, compile(formula, explicit("mean_centered", parameterization = "noncentered")))
    expect_false(identical(requested$formula_syntax, result$formula_syntax), label = structure)
  }

  # a structured and an unstructured block on the same grouping factor, in
  # either formula order: the unstructured block takes the intercept
  for(formula in list(~ x + (1 | g) + hcs(h | g), ~ x + hcs(h | g) + (1 | g))){
    label <- deparse(formula)
    result <- compile(formula, default)
    resolutions <- .mean_resolutions(result)
    structures <- vapply(result$formula_design$random_effects, `[[`, character(1), "formula_structure")
    expect_identical(unname(resolutions[structures == "hcs"]), list(c(requested = "mean_centered",
      resolved = "noncentered", reason = .mean_structured_reason("hcs"))), label = label)
    expect_identical(unname(resolutions[structures != "hcs"]), list(mean_default), label = label)
    translations <- lapply(result$formula_design$random_effects, `[[`, "mean_translation")
    expect_null(translations[[which(structures == "hcs")]], label = label)
    expect_identical(translations[[which(structures != "hcs")]]$absorbed_terms, "intercept", label = label)
    .expect_mean_translation_identity(result)
  }

  # the heterogeneous aliases of re() resolve to hcs and har
  for(alias in c("cs", "ar1")){
    aliased <- compile(stats::as.formula(sprintf("~ x + re(h | g, covariance = '%s', hom = FALSE)", alias)), default)
    expect_identical(.mean_resolutions(aliased)$g[["reason"]],
                     .mean_structured_reason(if(alias == "cs") "hcs" else "har"), label = alias)
  }

  # an explicit top-level value covers structured blocks as before
  expect_identical(.mean_resolutions(compile(~ x + hcs(h | g), prior_random(sd = sd, parameterization = "centered")))$g,
                   c(requested = "centered", resolved = "centered", reason = "explicit centered parameterization"))
})

test_that("a structured block under the top-level mean-centering default keeps the reason that mean centering is unavailable", {

  # these reasons come before that of the structure
  sd <- prior("normal", list(0, 1), list(0, Inf))
  unit <- prior("normal", list(0, 1))
  data <- .mean_structured_data()
  compile <- function(random, model_prior_list = NULL){
    BayesTools:::.bt_JAGS_formula_compile(~ x + (1 | f) + cs(h | g), "mu", data,
      prior_list = list(intercept = unit, x = unit), prior_random = random, model_prior_list = model_prior_list)
  }
  scaled <- sd
  attr(scaled, "multiply_by") <- "tau"
  cases <- list(
    zero_atom = list(prior_random(sd = sd, parameterization = "mean_centered",
      g = random_block(sd = prior("point", list(0)))), NULL, "SD prior with an atom at zero"),
    external_sd = list(prior_random(sd = sd, parameterization = "mean_centered",
      g = random_block(sd_source = random_sd_source("tau"))), NULL,
      "external SD source without a positive-support contract"),
    gated_allocation = list(prior_random(random_variance_allocation(name = "total", sd = sd,
      inclusion = list(g = prior("spike", list(0.25)))), parameterization = "mean_centered"), NULL,
      "variance-allocation inclusion gate"),
    zero_multiplier = list(prior_random(sd = sd, parameterization = "mean_centered", g = random_block(sd = scaled)),
      list(tau = prior("point", list(0))),
      "the prior of its SD multiplier 'tau' ('multiply_by') has an atom at zero, so its SDs can be exactly zero"),
    unknown_multiplier = list(prior_random(sd = sd, parameterization = "mean_centered", g = random_block(sd = scaled)),
      NULL, paste0("the support of its SD multiplier 'tau' ('multiply_by') could not be established, so its SDs ",
                   "may be exactly zero")))
  for(case in names(cases)){
    result <- compile(cases[[case]][[1L]], cases[[case]][[2L]])
    expect_identical(.mean_resolutions(result)$g, c(requested = "mean_centered", resolved = "noncentered",
      reason = paste0("mean centering unavailable: ", cases[[case]][[3L]])), label = case)
  }
})

# groups g observed at three ordered indices t four times, the halves h of
# each group's observations (nested in g), and the crossed factors k and q
.mean_nested_crossed_data <- function(){

  data <- expand.grid(t = 1:3, rep = 1:4, g = factor(1:4))
  data$h <- interaction(data$g, (data$rep - 1L) %% 2L, drop = TRUE)
  data$k <- factor((data$rep - 1L) %% 3L)
  data$q <- factor((data$t + data$rep) %% 2L)
  data$x <- ((seq_len(nrow(data)) * 7L) %% 11L - 5) / 5
  data
}

test_that("an explicit mean-centering request outranks blocks that only the top-level default mean-centers", {

  sd <- prior("normal", list(0, 1), list(0, Inf))
  unit <- prior("normal", list(0, 1))
  data <- .mean_nested_crossed_data()
  compile <- function(formula, random){
    JAGS_formula(formula, "mu", data, prior_list = list(intercept = unit, x = unit), prior_random = random)
  }
  block <- function(parameterization) random_block(parameterization = parameterization)
  requested <- prior_random(sd = sd, parameterization = "mean_centered", h = block("mean_centered"))
  refusal <- function(name) paste0("Mean-centered parameterization is unavailable for random-effect block '", name,
    "': its random-effect design spans no fixed term that another mean-centered block does not already ",
    "absorb, and no mean-centered parent block. Use parameterization = \"centered\" or \"noncentered\" for ",
    "this block.")

  # h (nested in the structured g, crossed with k) requests mean centering;
  # the default block k comes first and would take the intercept (and x), so
  # it is compiled noncentered, with or without g, and h takes the intercept
  formulas <- list(~ x + ar1(t | g) + (1 | k) + ar1(t | h), ~ x + ar1(t | g) + us(1 + x | k) + ar1(t | h),
                   ~ x + ar1(t | g) + (1 | k) + hcs(t | h), ~ x + (1 | k) + ar1(t | h))
  for(formula in formulas){
    label <- deparse(formula)
    result <- compile(formula, requested)
    resolutions <- .mean_resolutions(result)
    expect_identical(resolutions$h, c(requested = "mean_centered", resolved = "mean_centered",
      reason = "explicit hierarchical centering around absorbed fixed terms"), label = label)
    expect_identical(resolutions$k, c(requested = "mean_centered", resolved = "noncentered", reason = paste0(
      "mean centering unavailable: mean-centering it as well would leave the block 'h', which requests mean ",
      "centering, no fixed term to absorb and no mean-centered parent block")), label = label)
    if(!is.null(resolutions$g)){
      expect_identical(resolutions$g[["reason"]], .mean_structured_reason("ar1"), label = label)
    }
    blocks <- stats::setNames(result$formula_design$random_effects,
                              vapply(result$formula_design$random_effects, `[[`, character(1), "block_name"))
    expect_identical(blocks$k$parameterization_origin, "default", label = label)
    expect_null(blocks$k$mean_translation, label = label)
    expect_identical(blocks$h$mean_translation$absorbed_terms, "intercept", label = label)
    .expect_mean_translation_identity(result)
    # the model of an explicit noncentered request on k
    .expect_rescue_identity(result, compile(formula, prior_random(sd = sd, parameterization = "mean_centered",
      h = block("mean_centered"), k = block("noncentered"))), "k", label = label)
  }

  # leaving out k lets q take the intercept and x, and leaving out q lets k
  # take the intercept: no single default block helps, and h is refused
  expect_error(compile(~ x + (1 | k) + us(1 + x | q) + ar1(t | h), requested), refusal("h"), fixed = TRUE)
  # explicit requests on k and h: q takes the intercept first, and leaving q
  # out lets k take it but leaves h nothing, so k is refused as before
  expect_error(compile(~ x + (1 | q) + (1 | k) + ar1(t | h), prior_random(sd = sd, parameterization = "mean_centered",
    k = block("mean_centered"), h = block("mean_centered"))), refusal("k"), fixed = TRUE)
})

# The reason of a structured block that the default mean-centers for the
# explicit request of the block 'refused'.
.mean_structured_yield_reason <- function(structure, refused){
  paste0(.mean_default_reason, "; the default noncentered parameterization of its ",
         sub("^default noncentered parameterization: ", "", .mean_structured_reason(structure)),
         " yields to the block '", refused, "', which requests mean centering")
}

test_that("the noncentered default of structured blocks yields to an explicit request that it would refuse", {

  unit <- prior("normal", list(0, 1))
  data <- .mean_nested_crossed_data()
  # s: the groups of g at each repetition (nested in h and in k); m: crossed
  # with every other grouping
  data$s <- interaction(data$g, data$rep, drop = TRUE)
  data$m <- factor((data$t + 2L * data$rep + as.integer(data$g)) %% 3L)
  data$u <- data$rep
  compile <- function(formula, mean_centered, prior_list = list(intercept = unit, x = unit)){
    JAGS_formula(formula, "mu", data, prior_list = prior_list,
      prior_random = do.call(prior_random, c(list(sd = prior("normal", list(0, 1), list(0, Inf)),
        parameterization = "mean_centered"), lapply(stats::setNames(nm = mean_centered), function(name){
          random_block(parameterization = "mean_centered")
        }))))
  }
  # the same compilation, but for the reason and origin of the blocks 'named'
  without <- function(result, named){
    result$formula_design$random_effects <- lapply(result$formula_design$random_effects, function(term){
      if(term$block_name %in% named){
        term[c("parameterization_reason", "parameterization_origin")] <- NULL
      }
      term
    })
    result
  }

  # with the structured g noncentered, the request on h is refused (leaving
  # out k lets q take the intercept, and leaving out q lets k take it); planned
  # again with g as any default block, g takes the intercept and is the parent
  # of h: the model of explicit requests on g and h. A structured block that
  # this plan leaves out (m) keeps the structured default. With the structured
  # h noncentered, the request on s is refused; h then takes the intercept and
  # is the parent of s.
  cases <- list(
    list(formula = ~ x + ar1(t | g) + (1 | k) + (1 | q) + ar1(t | h), explicit = "h", refused = "h",
         structured = c(g = "ar1"), summary = c(g = "mean_centered[intercept]", k = "noncentered",
                                                q = "noncentered", h = "mean_centered[] < g")),
    list(formula = ~ x + ar1(t | g) + (1 | k) + (1 | q) + ar1(t | h) + ar1(t | m), explicit = "h", refused = "h",
         structured = c(g = "ar1"), summary = c(g = "mean_centered[intercept]", k = "noncentered",
                                                q = "noncentered", h = "mean_centered[] < g", m = "noncentered")),
    list(formula = ~ x + hcs(t | h) + hcs(t | s) + us(1 + x | k), explicit = c("s", "k"), refused = "s",
         structured = c(h = "hcs"), summary = c(h = "mean_centered[intercept]", s = "mean_centered[] < h",
                                                k = "mean_centered[x]")))
  for(case in cases){
    label <- deparse(case$formula)
    result <- compile(case$formula, case$explicit)
    expect_identical(.mean_block_summary(result), case$summary, label = label)
    yielded <- names(case$structured)
    expect_identical(.mean_resolutions(result)[[yielded]][["reason"]],
                     .mean_structured_yield_reason(case$structured[[1L]], case$refused), label = label)
    .expect_mean_translation_identity(result)
    explicit <- compile(case$formula, c(yielded, case$explicit))
    .expect_same_mean_model(result, explicit)
    expect_identical(without(result, yielded), without(explicit, yielded), label = label)
  }
  expect_identical(.mean_resolutions(compile(cases[[2L]]$formula, "h"))$m,
                   c(requested = "mean_centered", resolved = "noncentered", reason = .mean_structured_reason("ar1")))

  # the second plan also mean-centers m around the index u: m is no parent
  # that the request on h needs, and its reason says that it follows the
  # default; the model of explicit requests on g, m, and h
  formula <- ~ x + u + ar1(t | g) + (1 | k) + (1 | q) + ar1(t | h) + ar1(u | m)
  priors <- list(intercept = unit, x = unit, u = unit)
  result <- compile(formula, "h", priors)
  expect_identical(.mean_block_summary(result), c(g = "mean_centered[intercept]", k = "noncentered",
    q = "noncentered", h = "mean_centered[] < g", m = "mean_centered[u]"))
  expect_identical(.mean_resolutions(result)$g[["reason"]], .mean_structured_yield_reason("ar1", "h"))
  expect_identical(.mean_resolutions(result)$m[["reason"]], paste0(.mean_default_reason,
    "; it follows the default because the block 'h' requests mean centering"))
  .expect_same_mean_model(result, compile(formula, c("g", "m", "h"), priors))

  # when the second plan refuses a request too, the refusal of the first
  # stands: with requests on k and h, g would take the intercept and leave k
  # nothing
  expect_error(compile(~ x + ar1(t | g) + (1 | k) + ar1(t | h), c("k", "h")), paste0(
    "Mean-centered parameterization is unavailable for random-effect block 'h': its random-effect design spans no ",
    "fixed term that another mean-centered block does not already absorb, and no mean-centered parent block. Use ",
    "parameterization = \"centered\" or \"noncentered\" for this block."), fixed = TRUE)
})

test_that("an error in the second plan of the structured default leaves the first refusal standing", {

  # with the dense compiler limits scaled down, the first plan compiles the
  # structured h group-local and refuses the request on m; the second plan's
  # dense mean-centered compilation of h exceeds the limits
  withr::local_options(BayesTools.random_effects_complexity_multiplier = 0.001)
  unit <- prior("normal", list(0, 1))
  data <- .mean_nested_crossed_data()
  data$s <- interaction(data$g, data$rep, drop = TRUE)
  data$m <- factor((data$t + 2L * data$rep + as.integer(data$g)) %% 3L)
  data$w <- c(-0.4, 0.1, 0.3, 0.6)[as.integer(data$g)]
  data$v <- c(0.2, -0.3, 0.5)[as.integer(data$k)]
  data <- data[data$t != ((as.integer(data$g) + (data$rep - 1L) %% 2L) %% 3L) + 1L, ]
  quiet <- random_monitor(latent = FALSE)
  random <- prior_random(sd = prior("normal", list(0, 1), list(0, Inf)), parameterization = "mean_centered",
    s = random_block(parameterization = "mean_centered", monitor = quiet),
    m = random_block(parameterization = "mean_centered", monitor = quiet),
    q = random_block(monitor = quiet), g = random_block(monitor = quiet))
  expect_error(JAGS_formula(~ x + w + v + us(1 + x | s) + (0 + v | q) + (0 + v | g) + us(0 + x + v | m) + hcs(t | h),
                            "mu", data, list(intercept = unit, x = unit, w = unit, v = unit), prior_random = random),
    paste0("Mean-centered parameterization is unavailable for random-effect block 'm': its random-effect design ",
           "spans no fixed term that another mean-centered block does not already absorb, and no mean-centered ",
           "parent block. Use parameterization = \"centered\" or \"noncentered\" for this block."), fixed = TRUE)
})

# crossed groupings k (three levels), q (two), and g (three), the halves h of
# each group of g (nested in g, crossed with k and q), the grouping p that
# merges two levels of k (k nested in p), an index t, and covariates x and v
.mean_rescue_data <- function(){

  data <- expand.grid(t = 1:3, k = factor(1:3), q = factor(1:2), g = factor(1:3), sub = factor(1:2))
  data$h <- interaction(data$g, data$sub, drop = TRUE)
  data$p <- factor(as.integer(data$k) %% 2L)
  data$x <- ((seq_len(nrow(data)) * 11L) %% 17L - 8L) / 8
  data$v <- data$x^2
  data
}

# Compile 'formula' on .mean_rescue_data() under the top-level
# mean-centering default, with explicit requests on the blocks named in
# 'mean_centered' and 'noncentered'.
.mean_rescue_compile <- function(formula, mean_centered, noncentered = character(), data = .mean_rescue_data()){

  unit <- prior("normal", list(0, 1))
  request <- function(names, parameterization){
    lapply(stats::setNames(nm = names), function(name) random_block(parameterization = parameterization))
  }
  random <- do.call(prior_random, c(list(sd = prior("normal", list(0, 1), list(0, Inf)),
    parameterization = "mean_centered"), request(mean_centered, "mean_centered"), request(noncentered, "noncentered")))
  terms <- stats::terms(formula)
  fixed <- intersect(c(if(attr(terms, "intercept") == 1L) "intercept", attr(terms, "term.labels")), c("intercept", "x", "v"))
  JAGS_formula(formula, "mu", data, prior_list = stats::setNames(rep(list(unit), length(fixed)), fixed),
               prior_random = random)
}

.mean_yield_reason <- function(explicit, blocker){
  if(identical(explicit, blocker)){
    return(paste0("mean centering unavailable: mean-centering it as well would leave the block '", explicit,
                  "', which requests mean centering, no fixed term to absorb and no mean-centered parent block"))
  }
  paste0("mean centering unavailable: it yields to the block '", explicit, "', which requests mean centering; ",
         "mean-centering it as well would leave the mean-centered block '", blocker, "' no fixed term to absorb ",
         "and no mean-centered parent block")
}

# Compile 'formula' with explicit mean-centering requests on 'explicit' and
# check the rescue: the block summary, the reason of the block that falls
# back (naming the explicit block 'yields_to' and the block 'blocker' that
# mean-centering it as well would leave without a term), and the model of an
# explicit noncentered request on that block.
.expect_rescue <- function(formula, explicit, fallen_back, summary, blocker = explicit, yields_to = explicit){

  label <- deparse(formula)
  result <- .mean_rescue_compile(formula, explicit)
  expect_identical(.mean_block_summary(result), summary, label = label)
  expect_identical(.mean_resolutions(result)[[fallen_back]][["reason"]], .mean_yield_reason(yields_to, blocker),
                   label = label)
  .expect_mean_translation_identity(result)
  .expect_rescue_identity(result, .mean_rescue_compile(formula, explicit, fallen_back), fallen_back, label = label)
  invisible(result)
}

test_that("a rescue leaves out the first default block in translation order that lets the request be met", {

  # either removal works: the first in translation order before the explicit
  # block falls back, in both written orders, and where k is nested in p, p
  # comes first though k is written first
  .expect_rescue(~ 0 + x + v + (0 + x | k) + (0 + v | q) + us(0 + x + v | g), "g", "k",
                 c(k = "noncentered", q = "mean_centered[v]", g = "mean_centered[x]"))
  expect_identical(.mean_block_summary(.mean_rescue_compile(~ 0 + x + v + (0 + x | k) + (0 + v | q) +
    us(0 + x + v | g), "g", "q")), c(k = "mean_centered[x]", q = "noncentered", g = "mean_centered[v]"))
  .expect_rescue(~ 0 + x + v + (0 + v | q) + (0 + x | k) + us(0 + x + v | g), "g", "q",
                 c(q = "noncentered", k = "mean_centered[x]", g = "mean_centered[v]"))
  .expect_rescue(~ 0 + x + v + (0 + x | k) + (0 + v | p) + us(0 + x + v | g), "g", "p",
                 c(k = "mean_centered[x]", p = "noncentered", g = "mean_centered[v]"))
  expect_identical(.mean_block_summary(.mean_rescue_compile(~ 0 + x + v + (0 + x | k) + (0 + v | p) +
    us(0 + x + v | g), "g", "k")), c(k = "noncentered", p = "mean_centered[v]", g = "mean_centered[x]"))
})

test_that("a rescue tries the next default block when leaving out the first does not meet the request", {

  # without g, k takes the intercept and h has nothing; without k, g takes v
  # and h the intercept
  .expect_rescue(~ x + v + (0 + v | g) + (1 | k) + ar1(t | h), "h", "k",
                 c(g = "mean_centered[v]", k = "noncentered", h = "mean_centered[intercept]"))
})

test_that("a rescue tries each default block against all blocks, as an explicit noncentered request on it", {

  # without k, q takes v before h can, and h falls back
  .expect_rescue(~ 0 + x + v + us(0 + x + v | k) + (0 + v | q) + (0 + x | g) + (0 + v | h), "g", "k",
                 c(k = "noncentered", q = "mean_centered[v]", g = "mean_centered[x]", h = "noncentered"), blocker = "q")
  # q falls back while k owns x; retrying without k lets q absorb x, and
  # mean-centering k as well would leave q nothing
  .expect_rescue(~ 0 + x + v + us(0 + x + v | k) + (0 + x | q) + (0 + v | g), "g", "k",
                 c(k = "noncentered", q = "mean_centered[x]", g = "mean_centered[v]"), blocker = "q")

  # no single default block helps (without k, q takes the intercept and g
  # takes x): the request on sub is refused, and so it is with k explicitly
  # noncentered; there is no joint search
  refusal <- paste0("Mean-centered parameterization is unavailable for random-effect block 'sub': its random-effect ",
    "design spans no fixed term that another mean-centered block does not already absorb, and no mean-centered ",
    "parent block. Use parameterization = \"centered\" or \"noncentered\" for this block.")
  crossed <- ~ x + (1 + x | k) + (1 | q) + (1 + x | g) + (1 | sub)
  expect_error(.mean_rescue_compile(crossed, "sub"), refusal, fixed = TRUE)
  expect_error(.mean_rescue_compile(crossed, "sub", "k"), refusal, fixed = TRUE)
  expect_identical(.mean_block_summary(.mean_rescue_compile(crossed, "sub", c("k", "q", "g"))),
                   c(k = "noncentered", q = "noncentered", g = "noncentered", sub = "mean_centered[intercept]"))

  # the translation stops at h after g fell back while k held the intercept;
  # without k, g takes the intercept, q takes x, and h links to g, and
  # mean-centering k as well would leave g nothing
  .expect_rescue(~ x + ar1(t | sub) + (1 | k) + (1 | g) + us(1 + x | q) + ar1(t | h), c("q", "h"), "k",
                 c(sub = "noncentered", k = "noncentered", g = "mean_centered[intercept]", q = "mean_centered[x]",
                   h = "mean_centered[] < g"), blocker = "g", yields_to = "h")
})

test_that("a rescued block is added back when every block can be mean-centered with it", {

  # without a, b takes the intercept, x, and v, and c0 has nothing to absorb;
  # then a returns, takes x, and becomes the parent of e: the model of an
  # explicit noncentered request on c0 (and not on a)
  addback <- ~ x + v + re(0 + x | g, name = "a") + re(1 + x | h, name = "e") + re(1 + x + v | k, name = "b") +
    re(0 + x + v | g, name = "c0")
  result <- .mean_rescue_compile(addback, "e")
  expect_identical(.mean_block_summary(result), c(a = "mean_centered[x]", e = "mean_centered[intercept] < a",
                                                  b = "mean_centered[v]", c0 = "noncentered"))
  expect_identical(.mean_resolutions(result)$a[["reason"]], .mean_default_reason)
  .expect_mean_translation_identity(result)
  .expect_rescue_identity(result, .mean_rescue_compile(addback, "e", "c0"), "c0")
  expect_identical(.mean_block_summary(.mean_rescue_compile(addback, "e", "a")),
                   c(a = "noncentered", e = "mean_centered[intercept + x]", b = "mean_centered[v]", c0 = "noncentered"))
})

test_that("a block left out for having nothing to absorb is added back before the rescued block", {

  # k is rescued for the request on kq; q (left out with nothing to absorb)
  # is tried first, takes the intercept, and becomes the parent of kq, so k
  # stays out (trying k first would give k the intercept and leave q out)
  data <- .mean_rescue_data()
  data$gk <- interaction(data$g, data$k, drop = TRUE)
  data$kq <- interaction(data$k, data$q, drop = TRUE)
  formula <- ~ 1 + (1 | gk) + (1 | kq) + (1 | k) + (1 + x | g) + (1 | q)
  result <- .mean_rescue_compile(formula, "kq", data = data)
  expect_identical(.mean_block_summary(result), c(gk = "noncentered", kq = "mean_centered[] < q", k = "noncentered",
                                                  g = "noncentered", q = "mean_centered[intercept]"))
  expect_identical(.mean_resolutions(result)$k[["reason"]], .mean_yield_reason("kq", "q"))
  .expect_mean_translation_identity(result)
  .expect_rescue_identity(result, .mean_rescue_compile(formula, "kq", c("gk", "k", "g"), data = data),
                          c("gk", "k", "g"))
})

test_that("the reason of a block that yields to an explicit request survives a saved-fit replay", {

  skip_if_not_installed("rjags")
  data <- .mean_rescue_data()
  data$y <- data$x / 3 + cos(seq_len(nrow(data)))
  unit <- prior("normal", list(0, 1))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  formula <- ~ x + (1 | k) + (1 | g) + (1 | h)
  priors <- list(intercept = unit, x = unit)
  request <- random_block(parameterization = "mean_centered")
  fit <- JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 4) } }", list(y = data$y, N = nrow(data)),
    formula_list = list(mu = formula), formula_data_list = list(mu = data), formula_prior_list = list(mu = priors),
    formula_random_prior_list = list(mu = prior_random(sd = sd, parameterization = "mean_centered", h = request)),
    chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 91, silent = TRUE)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(fit, path)
  fit <- readRDS(path)

  # k yields to the request on h, and mean-centering it as well would leave
  # g, the parent of h, nothing to absorb
  design <- attr(fit, "formula_design")
  expect_identical(.mean_block_summary(list(formula_design = design$mu)),
                   c(k = "noncentered", g = "mean_centered[intercept]", h = "mean_centered[] < g"))
  expect_identical(.mean_resolutions(list(formula_design = design$mu))$k[["reason"]], .mean_yield_reason("h", "g"))
  draws <- suppressWarnings(as.matrix(coda::as.mcmc(fit)))
  attr(draws, "formula_design") <- design
  attr(draws, "prior_list") <- attr(fit, "prior_list")
  for(top in list("mean_centered", NULL)){
    label <- if(is.null(top)) "undeclared" else top
    random <- prior_random(sd = sd, parameterization = top, h = request)
    replayed <- JAGS_formula_draws(draws, formula, "mu", data, priors, prior_random = random)
    expect_identical(.mean_resolutions(list(formula_design = attr(replayed, "formula_design")$mu))$k[["reason"]],
                     .mean_yield_reason("h", "g"), label = label)
    expect_identical(attr(replayed, "formula_design")$mu, design$mu, label = label)
  }
})

# A small hcs fit, whose block 'g' takes 'parameterization' (NULL: the
# top-level mean-centering default). The default data inform the group
# effects well enough that the mean-centered block mixes too.
.mean_structured_fit <- function(parameterization = NULL, chains = 2, sample = 2000,
                                 data = .mean_structured_data(12L, 6L)){

  unit <- prior("normal", list(0, 1))
  JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 4) } }", list(y = data$y, N = nrow(data)),
    formula_list = list(mu = ~ x + hcs(h | g)), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = unit, x = unit)),
    formula_random_prior_list = list(mu = prior_random(sd = prior("normal", list(0, 1), list(0, Inf)),
      parameterization = "mean_centered", g = random_block(parameterization = parameterization))),
    chains = chains, adapt = 500, burnin = 500, sample = sample, seed = 11, silent = TRUE)
}

test_that("a structured block under the top-level mean-centering default samples its noncentered model", {

  skip_if_not_installed("rjags")
  draws <- function(fit) suppressWarnings(as.matrix(coda::as.mcmc.list(fit)))
  default <- .mean_structured_fit()
  noncentered <- .mean_structured_fit("noncentered")
  mean_centered <- .mean_structured_fit("mean_centered")
  expect_identical(.mean_resolutions(list(formula_design = attr(default, "formula_design")$mu))$g,
                   c(requested = "mean_centered", resolved = "noncentered", reason = .mean_structured_reason("hcs")))

  # the same model text and draws as the explicit noncentered request
  expect_identical(attr(default, "model_syntax"), attr(noncentered, "model_syntax"))
  expect_identical(draws(default), draws(noncentered))

  # the posterior of the explicit mean-centered request, within Monte Carlo
  # error: the means of the fixed effects, the four SDs, and the correlation
  # agree within four standard errors (from the effective sample sizes)
  expect_false(identical(attr(default, "model_syntax"), attr(mean_centered, "model_syntax")))
  shared <- intersect(colnames(draws(default)), colnames(draws(mean_centered)))
  shared <- shared[!grepl("xRE_", shared, fixed = TRUE)]
  expect_identical(shared, c("mu_intercept", "mu_x", paste0("mu__xREx__g_h[", 1:4, "]"), "mu__xREx__g_rho"))
  standard_error <- function(fit){
    chains <- coda::as.mcmc.list(fit)
    apply(draws(fit)[, shared, drop = FALSE], 2L, stats::sd) / sqrt(coda::effectiveSize(chains[, shared]))
  }
  difference <- abs(colMeans(draws(default)[, shared]) - colMeans(draws(mean_centered)[, shared]))
  expect_true(all(difference < 4 * sqrt(standard_error(default)^2 + standard_error(mean_centered)^2)),
              info = paste(shared, signif(difference, 3), collapse = "; "))
})

test_that("the top-level mean-centering default follows the budget of blocks whose SDs an R-squared budget owns", {

  data <- .mean_crossed_data()
  # the budget multiplies the SDs by the residual SD 'sigma', whose prior
  # among the priors of the model's parameters (JAGS_fit()) excludes zero
  compile <- function(budget, random, model_prior_list = list(sigma = prior("normal", list(0, 1), list(0, Inf)))){
    BayesTools:::.bt_JAGS_formula_compile(~ x + (1 + x | g), "mu", data,
      prior_list = list(intercept = prior("normal", list(0, 1)), R2 = budget), prior_random = random,
      model_prior_list = model_prior_list)
  }
  default <- prior_random(parameterization = "mean_centered")
  explicit <- prior_random(g = random_block(parameterization = "mean_centered"))
  owned <- compile(prior_R2(random = R2_random()), default)
  expect_identical(.mean_resolutions(owned)$g, c(requested = "mean_centered", resolved = "mean_centered",
                                                 reason = .mean_default_reason))
  .expect_same_mean_model(owned, compile(prior_R2(random = R2_random()), explicit))
  # without that prior (JAGS_formula() alone), whether 'sigma' can be zero is
  # not established: noncentered under the default, and an explicit request
  # proceeds
  alone <- .mean_resolutions(compile(prior_R2(random = R2_random()), default, NULL))$g
  expect_identical(alone, c(requested = "mean_centered", resolved = "noncentered", reason = paste0(
    "mean centering unavailable: the support of its SD multiplier 'sigma' ('multiply_by') could not be ",
    "established, so its SDs may be exactly zero")))
  .expect_same_mean_model(compile(prior_R2(random = R2_random()), explicit, NULL), owned)

  # a fixed share at one makes an SD exactly zero: noncentered under the
  # default, refused when the block requests mean centering
  zero <- prior_R2(random = R2_random(fixed_share = prior("spike", list(1))))
  resolution <- .mean_resolutions(compile(zero, default))$g
  expect_identical(resolution[c("requested", "resolved")], c(requested = "mean_centered", resolved = "noncentered"))
  expect_match(resolution[["reason"]],
    "^mean centering unavailable: the fixed share of .* is fixed at one, so its random-effect SD is exactly zero$")
  .expect_same_mean_model(compile(zero, default), compile(zero, prior_random()))
  expect_error(compile(zero, prior_random(g = random_block(parameterization = "mean_centered"))),
               "fixed at one", class = "BayesTools_R2_random_unavailable")
})

test_that("the top-level mean-centering default adds left-out blocks back one at a time and breaks ties in translation order", {

  sd <- prior("normal", list(0, 1), list(0, Inf))
  unit <- prior("normal", list(0, 1))
  data <- expand.grid(t = seq_len(6), g = factor(1:4), h = factor(1:3), j = factor(1:2))
  data$x <- c(-1, -0.4, -0.1, 0.2, 0.5, 1)[data$t]
  data$v <- data$x^2
  data$w <- data$x^3
  centered <- function(blocks){
    do.call(prior_random, c(list(sd = sd), stats::setNames(
      rep(list(random_block(parameterization = "mean_centered")), length(blocks)), blocks)))
  }
  absorbed <- function(result){
    lapply(stats::setNames(result$formula_design$random_effects,
                           vapply(result$formula_design$random_effects, `[[`, character(1), "block_name")),
           function(term) term$mean_translation[c("absorbed_terms", "parent")])
  }

  # no joint search: c0, d0, and e cannot be added to {a, b} one at a time,
  # but c0 and e together can (c0 takes x and v and becomes the parent of a,
  # e takes w and becomes the parent of b), as explicit requests compile
  five <- ~ 0 + x + v + w + re(0 + x + v | g:h, name = "a") + re(0 + x + v + w | g:j, name = "b") +
    re(0 + x + v | h, name = "c0") + re(0 + x + v + w | h, name = "d0") + re(0 + x + v + w | g, name = "e")
  compile <- function(random){
    JAGS_formula(five, "mu", data, prior_list = list(x = unit, v = unit, w = unit), prior_random = random)
  }
  default <- compile(prior_random(sd = sd, parameterization = "mean_centered"))
  expect_identical(vapply(.mean_resolutions(default), `[[`, character(1), "resolved"),
                   c(a = "mean_centered", b = "mean_centered", c0 = "noncentered", d0 = "noncentered",
                     e = "noncentered"))
  .expect_same_mean_model(default, compile(centered(c("a", "b"))))
  for(blocks in list(c("a", "b", "c0"), c("a", "b", "d0"), c("a", "b", "e"))){
    expect_error(compile(centered(blocks)), "Mean-centered parameterization is unavailable for random-effect block",
                 label = paste(blocks, collapse = ", "))
  }
  joint <- compile(centered(c("a", "b", "c0", "e")))
  expect_identical(vapply(.mean_resolutions(joint), `[[`, character(1), "resolved"),
                   c(a = "mean_centered", b = "mean_centered", c0 = "mean_centered", d0 = "noncentered",
                     e = "mean_centered"))
  translations <- absorbed(joint)
  expect_identical(translations$c0$absorbed_terms, c("x", "v"))
  expect_identical(translations$e$absorbed_terms, "w")
  expect_identical(translations$a$parent$block, "c0")
  expect_identical(translations$b$parent$block, "e")
  .expect_mean_translation_identity(joint)

  # a parent links one child, the first in translation order: g takes the
  # intercept in both orders, and the other child records that its parent is
  # already linked
  priors <- list(intercept = unit, x = unit)
  orders <- list(h_first = c(~ x + (1 | g) + (1 | g:h) + (1 | g:j), "g_h", "g_j"),
                 j_first = c(~ x + (1 | g) + (1 | g:j) + (1 | g:h), "g_j", "g_h"))
  for(case in names(orders)){
    formula <- orders[[case]][[1L]]
    linked <- orders[[case]][[2L]]
    other <- orders[[case]][[3L]]
    result <- JAGS_formula(formula, "mu", data, prior_list = priors,
                           prior_random = prior_random(sd = sd, parameterization = "mean_centered"))
    resolutions <- .mean_resolutions(result)
    expect_identical(resolutions$g, c(requested = "mean_centered", resolved = "mean_centered",
                                      reason = .mean_default_reason), label = case)
    expect_identical(resolutions[[linked]][["resolved"]], "mean_centered", label = case)
    expect_identical(resolutions[[other]], c(requested = "mean_centered", resolved = "noncentered", reason = paste0(
      "mean centering unavailable: its random-effect design spans no fixed term that an earlier mean-centered ",
      "block does not already absorb, and its parent block 'g' is already linked to the mean-centered block '",
      linked, "'")), label = case)
    translations <- absorbed(result)
    expect_identical(translations$g$absorbed_terms, "intercept", label = case)
    expect_identical(translations[[linked]]$parent$block, "g", label = case)
    .expect_same_mean_model(result, JAGS_formula(formula, "mu", data, prior_list = priors,
                                                 prior_random = centered(c("g", linked))))
  }
})

test_that("the top-level mean-centering default resolves every block of the study designs it refused", {

  # the structures of the mixed battery cases where explicit mean centering of
  # every block was refused (research/glmmBMA-verification/parameterization in
  # BayesToolsVerse), with small simulated data: crossed and several blocks,
  # and several unnamed terms on one grouping factor
  sd <- prior("normal", list(0, 1), list(0, Inf))
  unit <- prior("normal", list(0, 1))
  treatment <- prior_factor("normal", list(0, 1), contrast = "treatment")
  default <- prior_random(sd = sd, parameterization = "mean_centered")
  types <- c("R", "R", "R", "W", "W", "W")
  salamander <- expand.grid(Female = factor(1:6), Male = factor(1:6))
  salamander$Cross <- factor(paste0(types[salamander$Female], "/", types[salamander$Male]))
  tvbo <- expand.grid(Repeat = factor(1:2), TVset = factor(c("A", "B", "C")), Picture = factor(1:2),
                      Assessor = factor(1:3))
  orthodont <- expand.grid(age = c(8, 10, 12, 14), Subject = factor(1:6))
  orthodont$nsex <- as.numeric(as.integer(orthodont$Subject) > 3L)
  orthodont$nsexage <- orthodont$nsex * orthodont$age
  pixel <- expand.grid(day = c(0, 1, 2, 4, 6), Side = factor(c("L", "R")), Dog = factor(1:5))
  pixel$day2 <- pixel$day^2
  cases <- list(
    `glmer-salamander-crossed` = list(~ Cross + (1 | Female) + (1 | Male), salamander,
      list(intercept = unit, Cross = treatment), "Female"),
    `lmer-tvbo-full-random-structure` = list(~ TVset * Picture + (1 | Assessor:TVset) + (1 | Assessor:Picture) +
      (1 | Assessor:Picture:TVset) + (1 | Repeat) + (1 | Repeat:Picture) + (1 | Repeat:TVset) +
      (1 | Repeat:TVset:Picture) + (1 | Assessor), tvbo,
      list(intercept = unit, TVset = treatment, Picture = treatment, `TVset:Picture` = treatment),
      # Assessor (last in formula order) is added back as the parent of
      # Assessor:TVset, and takes the intercept
      c("Assessor_TVset", "Assessor_Picture", "Assessor_Picture_TVset", "Assessor")),
    `lmer-orthodont-sex-specific-slopes` = list(~ age + (age | Subject) + (0 + nsex | Subject) +
      (0 + nsexage | Subject), orthodont, list(intercept = unit, age = unit), "Subject"),
    `lmer-pixel-dog-side-slope` = list(~ day + day2 + (day | Dog) + (1 | Dog:Side), pixel,
      list(intercept = unit, day = unit, day2 = unit), "Dog"),
    `lmer-penicillin-crossed` = list(~ 1 + (1 | plate) + (1 | sample),
      expand.grid(plate = factor(1:6), sample = factor(c("A", "B", "C", "D"))), list(intercept = unit), "plate"),
    `lmer-pastes-batch-cask-crossed` = list(~ 1 + (1 | batch) + (1 | cask),
      expand.grid(rep = 1:2, cask = factor(c("a", "b", "c")), batch = factor(1:5)), list(intercept = unit), "batch")
  )
  for(case in names(cases)){
    spec <- cases[[case]]
    result <- JAGS_formula(spec[[1L]], "mu", spec[[2L]], prior_list = spec[[3L]], prior_random = default)
    resolutions <- .mean_resolutions(result)
    resolved <- vapply(resolutions, `[[`, character(1), "resolved")
    expect_true(all(vapply(resolutions, `[[`, character(1), "requested") == "mean_centered"), label = case)
    expect_true(all(resolved %in% c("mean_centered", "noncentered")), label = case)
    expect_true(any(resolved == "mean_centered") && any(resolved == "noncentered"), label = case)
    # nothing left to absorb, or taking the terms another mean-centered block
    # needs
    expect_true(all(vapply(resolutions[resolved == "noncentered"], `[[`, character(1), "reason") %in%
                      c(.mean_absorbs_nothing, paste0("mean centering unavailable: mean-centering it as well would ",
                        "leave the mean-centered block '", names(resolved)[resolved == "mean_centered"],
                        "' no fixed term to absorb and no mean-centered parent block"))), label = case)
    if(!is.null(spec[[4L]])){
      expect_identical(names(resolved)[resolved == "mean_centered"], spec[[4L]], label = case)
    }
    .expect_mean_translation_identity(result)
    # explicit requests on the mean-centered blocks compile the same model
    # (the automatic names of the several-terms case cannot be addressed)
    if(case != "lmer-orthodont-sex-specific-slopes"){
      mean_centered <- names(resolved)[resolved == "mean_centered"]
      explicit <- do.call(prior_random, c(
        stats::setNames(rep(list(random_block(parameterization = "mean_centered")), length(mean_centered)),
                        mean_centered),
        list(sd = sd)))
      .expect_same_mean_model(result, JAGS_formula(spec[[1L]], "mu", spec[[2L]], prior_list = spec[[3L]],
                                                   prior_random = explicit))
    }
  }
})

test_that("the top-level mean-centering default compiles noncentered a block whose SD multiplier can be zero", {

  skip_if_not_installed("rjags")
  data <- .mean_crossed_data()
  data$y <- 0.3 + 0.5 * data$x + c(-0.2, 0.1, 0.3, -0.1)[as.integer(data$g)] +
    c(0.2, -0.1, 0)[as.integer(data$h)] + rep(c(-0.05, 0.05, 0, 0.1), length.out = nrow(data))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  scaled <- sd
  attr(scaled, "multiply_by") <- "tau"
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  formula <- ~ x + (1 | g) + (1 | h)
  # the SDs of g are multiplied by 'tau', a parameter of the model
  random <- function(...) prior_random(sd = sd, parameterization = "mean_centered", g = random_block(sd = scaled, ...))
  fit <- function(tau, random){
    JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 4) } }", list(y = data$y, N = nrow(data)),
      prior_list = list(tau = tau), formula_list = list(mu = formula), formula_data_list = list(mu = data),
      formula_prior_list = list(mu = priors), formula_random_prior_list = list(mu = random),
      chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 5, silent = TRUE)
  }
  resolved <- function(fit){
    vapply(.mean_resolutions(list(formula_design = attr(fit, "formula_design")$mu)), `[[`, character(1), "resolved")
  }
  zero <- prior("point", list(0))

  # a point at zero makes the SDs of g zero: g is noncentered with the
  # reason, and h takes the intercept
  fallback <- fit(zero, random())
  resolutions <- .mean_resolutions(list(formula_design = attr(fallback, "formula_design")$mu))
  expect_identical(resolutions$g, c(requested = "mean_centered", resolved = "noncentered", reason = paste0(
    "mean centering unavailable: the prior of its SD multiplier 'tau' ('multiply_by') has an atom at zero, ",
    "so its SDs can be exactly zero")))
  expect_identical(resolutions$h, c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason))
  expect_identical(attr(fallback, "formula_design")$mu$random_effects[[2L]]$mean_translation$absorbed_terms, "intercept")
  # a spike and slab with its spike at zero, from the model's prior list
  slab <- prior_spike_and_slab(prior("normal", list(0, 1), list(0, Inf)),
                               prior_inclusion = prior("beta", list(1, 1)))
  compiled <- BayesTools:::.bt_JAGS_formula_compile(formula, "mu", data, priors, prior_random = random(),
                                                    model_prior_list = list(tau = slab))
  expect_identical(.mean_resolutions(compiled)$g[["resolved"]], "noncentered")
  # without the model's priors (JAGS_formula() alone), whether the multiplier
  # can be zero is not established: noncentered under the default, and an
  # explicit request proceeds
  alone <- .mean_resolutions(JAGS_formula(formula, "mu", data, priors, prior_random = random()))
  expect_identical(alone$g, c(requested = "mean_centered", resolved = "noncentered", reason = paste0(
    "mean centering unavailable: the support of its SD multiplier 'tau' ('multiply_by') could not be ",
    "established, so its SDs may be exactly zero")))
  expect_identical(.mean_resolutions(JAGS_formula(formula, "mu", data, priors,
    prior_random = random(parameterization = "mean_centered")))$g[["resolved"]], "mean_centered")

  # a positive point: g is mean-centered and takes the intercept
  positive <- fit(prior("point", list(0.8)), random())
  expect_identical(resolved(positive), c(g = "mean_centered", h = "noncentered"))

  # an explicit request is refused before JAGS, naming the block and the
  # multiplier
  refusal <- tryCatch(fit(zero, random(parameterization = "mean_centered")), error = identity)
  expect_s3_class(refusal, "BayesTools_random_effects_mean_centered_unavailable")
  expect_s3_class(refusal, "BayesTools_random_effects_error")
  expect_identical(refusal$block, "g")
  expect_identical(refusal$source, "tau")
  expect_identical(conditionMessage(refusal), paste0(
    "Mean-centered parameterization is unavailable for random-effect block 'g': the prior of its SD multiplier ",
    "'tau' ('multiply_by') has an atom at zero, so its SDs can be exactly zero. Set 'parameterization' to ",
    "'noncentered' for this block, or use a multiplier whose prior has no point mass at zero."))

  # a refit, an extension, and a bridge rebuild resolve the fallback fit
  # identically
  refit <- fit(zero, random())
  expect_identical(attr(refit, "formula_design"), attr(fallback, "formula_design"))
  expect_identical(attr(refit, "model_syntax"), attr(fallback, "model_syntax"))
  extended <- JAGS_extend(fallback, autofit_control = list(
    max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL,
    max_time = list(time = 30, unit = "secs"), sample_extend = 100, restarts = 1, max_extend = 1), silent = TRUE)
  expect_identical(attr(extended, "formula_design"), attr(fallback, "formula_design"))
  expect_identical(nrow(suppressWarnings(coda::as.mcmc(extended))), 300L)
  log_posterior <- function(parameters, data) sum(stats::dnorm(data$y, parameters[["mu"]], 0.5, log = TRUE))
  stored <- JAGS_bridgesampling(fallback, log_posterior = log_posterior, data = list(y = data$y),
                                prior_list = list(tau = zero), seed = 1)
  rebuilt <- JAGS_bridgesampling(fallback, log_posterior = log_posterior, data = list(y = data$y),
                                 prior_list = list(tau = zero), formula_list = list(mu = formula),
                                 formula_data_list = list(mu = data), formula_prior_list = list(mu = priors),
                                 formula_random_prior_list = list(mu = random()), seed = 1)
  expect_true(is.finite(rebuilt$logml))
  expect_identical(rebuilt$logml, stored$logml)
})

# The fits of a crossed model whose block g has its SDs multiplied by
# 'multiplier', a parameter of the model (with the model syntax 'syntax'),
# under the top-level mean-centering default, which g overrides with its own
# request 'parameterization' (h keeps the default).
.mean_multiplier_fit <- function(model_priors, parameterization = NULL, multiplier = "tau", syntax = ""){

  data <- .mean_crossed_data()
  data$y <- 0.3 + 0.5 * data$x + c(-0.2, 0.1, 0.3, -0.1)[as.integer(data$g)] +
    c(0.2, -0.1, 0)[as.integer(data$h)] + rep(c(-0.05, 0.05, 0, 0.1), length.out = nrow(data))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  scaled <- sd
  attr(scaled, "multiply_by") <- multiplier
  random <- prior_random(sd = sd, parameterization = "mean_centered",
                         g = random_block(sd = scaled, parameterization = parameterization))
  JAGS_fit(paste0("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 4) } ", syntax, " }"), list(y = data$y, N = nrow(data)),
    prior_list = model_priors, formula_list = list(mu = ~ x + (1 | g) + (1 | h)),
    formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))),
    formula_random_prior_list = list(mu = random),
    chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 5, silent = TRUE)
}

.mean_multiplier_resolution <- function(fit){
  .mean_resolutions(list(formula_design = attr(fit, "formula_design")$mu))$g
}

test_that("the top-level mean-centering default follows the support of the prior of an SD multiplier", {

  skip_if_not_installed("rjags")
  sd <- prior("normal", list(0, 1), list(0, Inf))
  tau_draws <- function(fit) suppressWarnings(as.matrix(coda::as.mcmc(fit)))[, "tau"]

  # zero has positive probability under Bernoulli(0.5): the default compiles
  # g noncentered (h takes the intercept), so the posterior keeps its mass at
  # zero (the fit of an explicit noncentered request on g), and an explicit
  # request is refused
  bernoulli <- list(tau = prior("bernoulli", list(0.5)))
  fallback <- .mean_multiplier_fit(bernoulli)
  expect_identical(.mean_multiplier_resolution(fallback), c(requested = "mean_centered", resolved = "noncentered",
    reason = paste0("mean centering unavailable: the prior of its SD multiplier 'tau' ('multiply_by') has an atom ",
                    "at zero, so its SDs can be exactly zero")))
  noncentered <- .mean_multiplier_fit(bernoulli, "noncentered")
  expect_identical(attr(fallback, "model_syntax"), attr(noncentered, "model_syntax"))
  expect_gt(sum(tau_draws(fallback) == 0), 0L)
  expect_identical(tau_draws(fallback), tau_draws(noncentered))
  expect_error(.mean_multiplier_fit(bernoulli, "mean_centered"),
               class = "BayesTools_random_effects_mean_centered_unavailable")

  # zero has no probability: g is mean-centered under both request styles,
  # which fit the same model (an inclusion fixed at one by Bernoulli(1) was
  # refused)
  positive <- list(
    bernoulli_one       = list(tau = prior("bernoulli", list(1))),
    inclusion_one       = list(tau = prior_spike_and_slab(sd, prior_inclusion = prior("point", list(1)))),
    inclusion_bernoulli_one = list(tau = prior_spike_and_slab(sd, prior_inclusion = prior("bernoulli", list(1)))))
  for(case in names(positive)){
    default <- .mean_multiplier_fit(positive[[case]])
    explicit <- .mean_multiplier_fit(positive[[case]], "mean_centered")
    expect_identical(.mean_multiplier_resolution(default),
                     c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason),
                     label = case)
    expect_identical(.mean_multiplier_resolution(explicit)[["resolved"]], "mean_centered", label = case)
    expect_identical(attr(default, "model_syntax"), attr(explicit, "model_syntax"), label = case)
  }
})

test_that("an SD multiplier with a continuous prior is atom-free whatever values its parameters take", {

  skip_if_not_installed("rjags")
  # Gamma(2, rate) with a declared rate, a Gamma with an expression shape, a
  # truncated Cauchy and a PET prior (its node is 'PET'): no continuous law
  # has an atom at zero, so g is mean-centered under both request styles,
  # which fit the same model
  rate <- list(rate = prior("point", list(2)))
  continuous <- list(
    expression_rate  = c(list(tau = prior("gamma", list(shape = 2, rate = expression(rate)))), rate),
    expression_shape = c(list(tau = prior("gamma", list(shape = expression(rate + 1), rate = 2))), rate),
    cauchy           = list(tau = prior("cauchy", list(0, 1), list(0, Inf))),
    pet              = list(PET = prior_PET("normal", list(0, 1))))
  for(case in names(continuous)){
    multiplier <- names(continuous[[case]])[[1L]]
    default <- .mean_multiplier_fit(continuous[[case]], multiplier = multiplier)
    explicit <- .mean_multiplier_fit(continuous[[case]], "mean_centered", multiplier = multiplier)
    expect_s3_class(default, "BayesTools_fit")
    expect_s3_class(explicit, "BayesTools_fit")
    expect_identical(.mean_multiplier_resolution(default),
                     c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason),
                     label = case)
    expect_identical(.mean_multiplier_resolution(explicit)[["resolved"]], "mean_centered", label = case)
    expect_identical(attr(default, "model_syntax"), attr(explicit, "model_syntax"), label = case)
  }

  # a point whose location is an expression can still be zero, and a
  # Bernoulli prior with an expression probability can put mass on zero
  for(tau in list(prior("point", list(expression(rate - 2))), prior("bernoulli", list(expression(rate / 4))))){
    expect_error(.mean_multiplier_fit(c(list(tau = tau), rate), "mean_centered"),
                 class = "BayesTools_random_effects_mean_centered_unavailable")
  }
})

test_that("an SD multiplier that no declared prior owns falls back under the default and proceeds under an explicit request", {

  skip_if_not_installed("rjags")
  sd <- prior("normal", list(0, 1), list(0, Inf))
  unknown_reason <- function(multiplier) paste0(
    "mean centering unavailable: the support of its SD multiplier '", multiplier, "' ('multiply_by') ",
    "could not be established, so its SDs may be exactly zero")
  # a node of the model text (prior_none() writes no node of its name, so
  # 'tau' is the model's), fitted with the model syntax 'syntax': the
  # default compiles g noncentered, and an explicit request fits as before the
  # multiplier check (prior_none() with 'tau' defined in the model was refused)
  undeclared <- list(
    none = list(priors = list(tau = prior_none()), syntax = "tau <- 0.8"),
    not_found = list(priors = NULL, syntax = "kappa <- 0.8", multiplier = "kappa"))
  compile <- function(priors, parameterization = NULL, multiplier = "tau"){
    scaled <- sd
    attr(scaled, "multiply_by") <- multiplier
    compiled <- BayesTools:::.bt_JAGS_formula_compile(~ x + (1 | g) + (1 | h), "mu", .mean_crossed_data(),
      list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
      prior_random = prior_random(sd = sd, parameterization = "mean_centered",
                                  g = random_block(sd = scaled, parameterization = parameterization)),
      model_prior_list = priors)
    # read as the formula design of a fit
    structure(list(), formula_design = list(mu = compiled$formula_design))
  }
  for(case in names(undeclared)){
    spec <- undeclared[[case]]
    multiplier <- if(is.null(spec$multiplier)) "tau" else spec$multiplier
    default <- .mean_multiplier_fit(spec$priors, multiplier = multiplier, syntax = spec$syntax)
    expect_identical(.mean_multiplier_resolution(default), c(
      requested = "mean_centered", resolved = "noncentered", reason = unknown_reason(multiplier)), label = case)
    explicit <- .mean_multiplier_fit(spec$priors, "mean_centered", multiplier = multiplier, syntax = spec$syntax)
    expect_identical(.mean_multiplier_resolution(explicit), c(requested = "mean_centered", resolved = "mean_centered",
      reason = "explicit hierarchical centering around absorbed fixed terms"), label = case)
  }

  # a declared prior decides: the states a truncated Bernoulli keeps and the
  # location of a vector point exclude zero (mean-centered under both request
  # styles; JAGS refuses a truncated Bernoulli prior at run time under any
  # parameterization, so these are compiled only)
  for(case in list(list(priors = list(tau = prior("bernoulli", list(0.5), list(0.5, 1))), multiplier = "tau"),
                   list(priors = list(tau = prior("mpoint", list(location = 0.8, K = 2))), multiplier = "tau[2]"))){
    expect_identical(.mean_multiplier_resolution(compile(case$priors, multiplier = case$multiplier)),
                     c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason))
    expect_identical(.mean_multiplier_resolution(compile(case$priors, "mean_centered", case$multiplier))[["resolved"]],
                     "mean_centered")
  }
  # a declared prior whose zero mass is not established (a prior with its own
  # multiplier): noncentered under the default, and an explicit request is
  # refused before JAGS with the reason in the condition
  own_multiplier <- list(tau = structure(prior("point", list(0.8)), multiply_by = "kappa"))
  expect_identical(.mean_multiplier_resolution(compile(own_multiplier)),
                   c(requested = "mean_centered", resolved = "noncentered", reason = unknown_reason("tau")))
  refusal <- tryCatch(compile(own_multiplier, "mean_centered"), error = identity)
  expect_s3_class(refusal, "BayesTools_random_effects_mean_centered_unavailable")
  expect_identical(refusal$source, "tau")
  expect_identical(refusal$reason, sub("^mean centering unavailable: ", "", unknown_reason("tau")))

  # a point location that is an expression is not evaluated in R: JAGS
  # evaluates the emitted text, and this constant, 3.31 in R, is exactly 0
  # there; the default compiles g noncentered, which starts and keeps the
  # SDs of g at zero (mean-centered, the fit could not start)
  expression_reason <- paste0("mean centering unavailable: the prior of its SD multiplier 'tau' ('multiply_by') ",
                              "has an atom at an expression, which can be zero, so its SDs can be exactly zero")
  cancelling <- list(tau = prior("point", list(expression(((.0491767068273092^3)^2 - .0491767068273092^6) * 1e24))))
  fallback <- .mean_multiplier_fit(cancelling)
  expect_identical(.mean_multiplier_resolution(fallback), c(requested = "mean_centered", resolved = "noncentered",
    reason = expression_reason))
  expect_true(all(suppressWarnings(as.matrix(coda::as.mcmc(fallback)))[, "tau"] == 0))
  # so a point at any expression, and a mixture with a point component at
  # zero (whose prior weight may underflow), can be zero: noncentered under
  # the default, and an explicit request is refused (compiled only)
  can_be_zero <- list(
    constant_expression = list(priors = list(tau = prior("point", list(expression(0.8)))), reason = expression_reason),
    expression = list(priors = list(tau = prior("point", list(expression(1 + floor0))), floor0 = sd),
                      reason = expression_reason),
    mixture = list(priors = list(tau = prior_mixture(list(prior("point", list(0), prior_weights = 1e-300),
                                                          prior("point", list(0.8), prior_weights = 1e300)))),
                   reason = sub("has an atom at an expression, which can be zero", "has an atom at zero",
                                expression_reason, fixed = TRUE)))
  for(case in names(can_be_zero)){
    default <- compile(can_be_zero[[case]]$priors)
    expect_identical(.mean_multiplier_resolution(default), c(requested = "mean_centered", resolved = "noncentered",
      reason = can_be_zero[[case]]$reason), label = case)
    expect_error(compile(can_be_zero[[case]]$priors, "mean_centered"),
                 class = "BayesTools_random_effects_mean_centered_unavailable", label = case)
  }
})

test_that("a fit whose mean-centered block cannot start names the block", {

  skip_if_not_installed("rjags")
  # a Gamma(0.0001, 1) multiplier is continuous, so the default mean-centers
  # g, but JAGS represents most of its draws as exactly 0: the SDs of g start
  # at zero in every attempt, and the error names the block; noncentered,
  # the model fits (after restarts from a start at tau = 0)
  gamma <- list(tau = prior("gamma", list(.0001, 1)))
  sentence <- paste0(
    " The SDs of the mean-centered random-effect block 'g' were zero, too close to zero or not finite ",
    "at the start; set 'parameterization' to 'noncentered' for this block (random_block()), or use an SD prior ",
    "and multiplier that stay away from zero.")
  failed <- .mean_multiplier_fit(gamma)
  expect_s3_class(failed, "BayesTools_fit_error")
  expect_identical(failed$phase, "initialize")
  expect_identical(failed$block, "g")
  expect_true(endsWith(conditionMessage(failed), sentence))
  expect_true(startsWith(conditionMessage(failed), failed$jags_message))
  expect_match(failed$jags_message, "mu__xREx__g_xRE_STDx", fixed = TRUE)
  noncentered <- .mean_multiplier_fit(gamma, "noncentered")
  expect_s3_class(noncentered, "BayesTools_fit")
  expect_identical(.mean_multiplier_resolution(noncentered)[["resolved"]], "noncentered")

  # the block comes from the records of the fitted design: the SDs, their
  # precision, or the group effects (whose precision an SD too close to zero
  # makes infinite); a node of a block recorded noncentered, another node, or
  # a failure outside the initialization adds nothing
  failure <- function(message, phase = "initialize"){
    structure(class = c("simpleError", "error", "condition"),
              list(message = message, call = NULL, bt_fit_phase = phase))
  }
  sd <- prior("normal", list(0, 1), list(0, Inf))
  scaled <- sd
  attr(scaled, "multiply_by") <- "tau"
  compiled <- BayesTools:::.bt_JAGS_formula_compile(~ x + (1 | g) + (1 | h), "mu", .mean_crossed_data(),
    list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))),
    prior_random = prior_random(sd = sd, parameterization = "mean_centered", g = random_block(sd = scaled)),
    model_prior_list = gamma)
  centered <- list(mu = compiled$formula_design)
  expect_identical(vapply(compiled$formula_design$random_effects, `[[`, character(1), "parameterization_resolved"),
                   c("mean_centered", "noncentered"))
  block_of <- function(message, designs, phase = "initialize"){
    BayesTools:::.bt_fit_error(failure(message, phase), 1L, formula_design = designs)$block
  }
  precision <- "Error in node (mu__xREx__g_xRE_STDx^(-2))\nInvalid parent values at model initialization\n"
  expect_identical(block_of(precision, centered), "g")
  expect_identical(block_of("Error in node mu__xREx__g_xRE_STDx[1]\nInvalid parent values\n", centered), "g")
  expect_null(block_of(precision, attr(noncentered, "formula_design")))
  expect_null(block_of("Error in node (mu__xREx__h_xRE_STDx^(-2))\nInvalid parent values\n", centered))
  effects <- "Error in node mu__xREx__g_xRE_MEANx[1,1]\nNode inconsistent with parents\n"
  expect_identical(block_of(effects, centered), "g")
  expect_null(block_of(effects, attr(noncentered, "formula_design")))
  expect_null(block_of("Error in node mu__xREx__h_xRE_MEANx[1,1]\nNode inconsistent with parents\n", centered))
  expect_null(block_of("Error in node mu_intercept\nNode inconsistent with parents\n", centered))
  expect_null(block_of(precision, centered, phase = "sample"))
  plain <- BayesTools:::.bt_fit_error(failure(precision), 1L, formula_design = attr(noncentered, "formula_design"))
  expect_false(grepl("mean-centered random-effect block", conditionMessage(plain), fixed = TRUE))
})

test_that("the prior of an SD multiplier is found under its exact node name and among the priors of other formulas", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  data <- .mean_crossed_data()
  data$y <- 0.3 + 0.5 * data$x + c(-0.2, 0.1, 0.3, -0.1)[as.integer(data$g)] +
    rep(c(-0.05, 0.05, 0, 0.1), length.out = nrow(data))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  unit <- prior("normal", list(0, 1))
  zero <- prior("point", list(0))
  positive <- prior("point", list(0.8))
  zero_reason <- function(multiplier) paste0("mean centering unavailable: the prior of its SD multiplier '",
    multiplier, "' ('multiply_by') has an atom at zero, so its SDs can be exactly zero")
  # the SDs of g are multiplied by 'multiplier'; 'eta' adds a second formula
  # whose intercept has the prior 'eta_intercept'
  random <- function(multiplier, parameterization = NULL){
    scaled <- sd
    attr(scaled, "multiply_by") <- multiplier
    prior_random(sd = sd, parameterization = "mean_centered",
                 g = random_block(sd = scaled, parameterization = parameterization))
  }
  formula_args <- function(multiplier, parameterization = NULL, eta_intercept = NULL){
    list(formula_list = c(list(mu = ~ x + (1 | g)), if(!is.null(eta_intercept)) list(eta = ~ x)),
         formula_data_list = c(list(mu = data), if(!is.null(eta_intercept)) list(eta = data)),
         formula_prior_list = c(list(mu = list(intercept = unit, x = unit)),
                                if(!is.null(eta_intercept)) list(eta = list(intercept = eta_intercept, x = unit))),
         formula_random_prior_list = list(mu = random(multiplier, parameterization)))
  }
  fit <- function(model_priors, args){
    do.call(JAGS_fit, c(list(
      model_syntax = paste0("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i]",
                            if(length(args$formula_list) > 1L) " + eta[i]", ", 4) } }"),
      data = list(y = data$y, N = nrow(data)), prior_list = model_priors), args,
      list(chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 5, silent = TRUE)))
  }

  # a prior under the exact name of the indexed node 'tau[1]'
  indexed <- function(first) stats::setNames(list(first, positive), c("tau[1]", "tau[2]"))
  fallback <- fit(indexed(zero), formula_args("tau[1]"))
  expect_identical(.mean_multiplier_resolution(fallback),
                   c(requested = "mean_centered", resolved = "noncentered", reason = zero_reason("tau[1]")))
  expect_error(fit(indexed(zero), formula_args("tau[1]", "mean_centered")),
               class = "BayesTools_random_effects_mean_centered_unavailable")
  expect_identical(.mean_multiplier_resolution(fit(indexed(positive), formula_args("tau[1]")))[["resolved"]],
                   "mean_centered")
  # a coordinate of a prior declared on a vector is read from the marginal
  # of that prior: a point at zero has an atom at zero, and the elements of a
  # continuous vector prior have none
  compile_with <- function(model_prior_list){
    .mean_resolutions(BayesTools:::.bt_JAGS_formula_compile(~ x + (1 | g), "mu", data, list(intercept = unit, x = unit),
      prior_random = random("tau[2]"), model_prior_list = model_prior_list))$g
  }
  expect_identical(compile_with(list(tau = prior("mpoint", list(location = 0, K = 2)))),
                   c(requested = "mean_centered", resolved = "noncentered", reason = zero_reason("tau[2]")))
  expect_identical(compile_with(list(tau = prior("mnormal", list(mean = 0, sd = 1, K = 2)))),
    c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason))

  # the intercept of a second formula, a point at zero
  fallback <- fit(NULL, formula_args("eta_intercept", eta_intercept = zero))
  expect_identical(.mean_multiplier_resolution(fallback),
                   c(requested = "mean_centered", resolved = "noncentered", reason = zero_reason("eta_intercept")))
  expect_error(fit(NULL, formula_args("eta_intercept", "mean_centered", eta_intercept = zero)),
               class = "BayesTools_random_effects_mean_centered_unavailable")
  # a positive point: mean-centered, also when a bridge rebuild recompiles
  # the formulas
  args <- formula_args("eta_intercept", eta_intercept = positive)
  centered <- fit(NULL, args)
  expect_identical(.mean_multiplier_resolution(centered)[["resolved"]], "mean_centered")
  log_posterior <- function(parameters, data){
    sum(stats::dnorm(data$y, parameters[["mu"]] + parameters[["eta"]], 0.5, log = TRUE))
  }
  stored <- JAGS_bridgesampling(centered, log_posterior = log_posterior, data = list(y = data$y), seed = 1)
  rebuilt <- do.call(JAGS_bridgesampling, c(list(fit = centered, log_posterior = log_posterior,
                                                 data = list(y = data$y), seed = 1), args))
  expect_true(is.finite(stored$logml))
  expect_identical(rebuilt$logml, stored$logml)
})

# The log marginal likelihood that JAGS_bridgesampling() estimates for 'fit'
# from its stored design (or, with 'formula_args', from the supplied formula
# inputs): y ~ Normal(mean, residual_sd), conditional on the random effects or
# with block 'marginalized' of 'mu' marginalized.
.mean_bridge_logml <- function(fit, y, formula_args = NULL, marginal = FALSE,
                               mean = function(parameters) parameters[["mu"]],
                               residual_sd = function(parameters) 0.5, marginalized = "g"){

  log_posterior <- function(parameters, data, bridge_context = NULL){
    location <- mean(parameters)
    scale <- residual_sd(parameters)
    if(!marginal){
      return(sum(stats::dnorm(data$y, location, scale, log = TRUE)))
    }
    factor <- chol(diag(scale^2, length(data$y)) + bridge_context$marginalized_random$mu$covariance)
    z <- backsolve(factor, data$y - location, transpose = TRUE)
    -sum(log(diag(factor))) - 0.5 * (length(z) * log(2 * pi) + sum(z^2))
  }
  args <- list(fit = fit, log_posterior = log_posterior, data = list(y = y), seed = 1)
  if(marginal){
    args$bridge_context <- "marginal"
    args$formula_random_effects_marginalize_list <- list(mu = marginalized)
  }

  do.call(JAGS_bridgesampling, c(args, formula_args))$logml
}

test_that("a bridge rebuild reads a fit whose single formula design is saved as the attribute itself", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  data <- .mean_crossed_data()
  data$y <- 0.3 + 0.5 * data$x + c(-0.2, 0.1, 0.3, -0.1)[as.integer(data$g)] +
    rep(c(-0.05, 0.05, 0, 0.1), length.out = nrow(data))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  scaled <- sd
  attr(scaled, "multiply_by") <- "tau"
  formula <- ~ x + (1 | g)
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  # g is mean-centered because the prior of 'tau' (a positive point) excludes
  # zero, which only JAGS_fit() sees; the rebuild replays the fitted
  # resolution
  random <- prior_random(sd = sd, parameterization = "mean_centered", g = random_block(sd = scaled))
  fit <- JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 4) } }", list(y = data$y, N = nrow(data)),
    prior_list = list(tau = prior("point", list(0.8))), formula_list = list(mu = formula),
    formula_data_list = list(mu = data), formula_prior_list = list(mu = priors),
    formula_random_prior_list = list(mu = random),
    chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 5, silent = TRUE)
  expect_identical(.mean_multiplier_resolution(fit)[["resolved"]], "mean_centered")
  # the design of the single formula saved as the attribute, not in a list
  # named by the parameter (accepted by the bridge of BayesTools 0.5.0)
  flat <- fit
  attr(flat, "formula_design") <- attr(fit, "formula_design")$mu
  formula_args <- list(formula_list = list(mu = formula), formula_data_list = list(mu = data),
                       formula_prior_list = list(mu = priors), formula_random_prior_list = list(mu = random))
  for(marginal in c(FALSE, TRUE)){
    stored <- .mean_bridge_logml(flat, data$y, marginal = marginal)
    expect_true(is.finite(stored), label = paste("marginal", marginal))
    expect_identical(.mean_bridge_logml(flat, data$y, formula_args, marginal = marginal), stored,
                     label = paste("marginal", marginal))
  }
})

test_that("a rebuild against a fitted design replays the parameterizations of the top-level mean-centering default", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  data <- .mean_crossed_data()
  data$y <- 0.3 + 0.5 * data$x + c(-0.2, 0.1, 0.3, -0.1)[as.integer(data$g)] +
    c(0.2, -0.1, 0)[as.integer(data$h)] + rep(c(-0.05, 0.05, 0, 0.1), length.out = nrow(data))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  unit <- prior("normal", list(0, 1))
  scaled <- sd
  attr(scaled, "multiply_by") <- "tau"
  # the planner sees the model's priors only in JAGS_fit(): there, g is
  # mean-centered because the prior of its multiplier 'tau' (a positive
  # point) or of the residual SD 'sigma' by which the R-squared budget
  # multiplies its SDs (half-normal) excludes zero, and h, with nothing left
  # to absorb, is noncentered; run again without them, the planner would
  # compile g noncentered and h mean-centered
  cases <- list(
    crossed = list(formula = ~ x + (1 | g) + (1 | h), priors = list(intercept = unit, x = unit),
                   random = prior_random(sd = sd, parameterization = "mean_centered", g = random_block(sd = scaled)),
                   model_priors = list(tau = prior("point", list(0.8))), precision = "4",
                   residual_sd = function(parameters) 0.5),
    R2 = list(formula = ~ x + (1 + x | g) + (1 | h), priors = list(intercept = unit, R2 = prior_R2(random = R2_random())),
              random = prior_random(parameterization = "mean_centered"),
              model_priors = list(sigma = sd), precision = "pow(sigma, -2)",
              residual_sd = function(parameters) parameters[["sigma"]]))
  # the compilations of the formula: by JAGS_fit() and by the rebuilds
  original <- BayesTools:::.bt_JAGS_formula_compile
  compiled <- list()
  testthat::local_mocked_bindings(
    .bt_JAGS_formula_compile = function(...){
      output <- original(...)
      compiled[[length(compiled) + 1L]] <<- output
      output
    },
    .package = "BayesTools"
  )
  conditional <- function(fit) JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "conditional")

  fits <- list()
  for(case in names(cases)){
    spec <- cases[[case]]
    formula_args <- list(formula_list = list(mu = spec$formula), formula_data_list = list(mu = data),
                         formula_prior_list = list(mu = spec$priors), formula_random_prior_list = list(mu = spec$random))
    compiled <- list()
    fit <- do.call(JAGS_fit, c(list(
      model_syntax = paste0("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], ", spec$precision, ") } }"),
      data = list(y = data$y, N = nrow(data)), prior_list = spec$model_priors), formula_args,
      list(chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 5, silent = TRUE)))
    fits[[case]] <- fit
    fitted <- compiled[[1L]]
    design <- attr(fit, "formula_design")$mu
    expect_identical(vapply(.mean_resolutions(list(formula_design = design)), `[[`, character(1), "resolved"),
                     c(g = "mean_centered", h = "noncentered"), label = case)
    expect_identical(.mean_resolutions(list(formula_design = design))$g[["reason"]], .mean_default_reason,
                     label = case)

    # draws that carry the fitted design rebuild it with the fitted
    # resolutions: the same syntax, data, and design, and the same predictions
    draws <- suppressWarnings(as.matrix(coda::as.mcmc(fit)))
    attr(draws, "formula_design") <- attr(fit, "formula_design")
    attr(draws, "prior_list") <- attr(fit, "prior_list")
    compiled <- list()
    carrier <- JAGS_formula_draws(draws, spec$formula, "mu", data, spec$priors, prior_random = spec$random)
    expect_identical(compiled[[1L]]$formula_syntax, fitted$formula_syntax, label = case)
    expect_identical(compiled[[1L]]$data, fitted$data, label = case)
    expect_identical(.mean_resolutions(compiled[[1L]]), .mean_resolutions(fitted), label = case)
    expect_identical(attr(carrier, "formula_design")$mu, design, label = case)
    expect_identical(conditional(carrier), conditional(fit), label = case)

    # an extension keeps the fitted model
    extended <- JAGS_extend(fit, autofit_control = list(
      max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL,
      max_time = list(time = 30, unit = "secs"), sample_extend = 100, restarts = 1, max_extend = 1), silent = TRUE)
    expect_identical(attr(extended, "formula_design"), attr(fit, "formula_design"), label = case)
    expect_identical(attr(extended, "model_syntax"), attr(fit, "model_syntax"), label = case)

    # bridge sampling with the supplied formula inputs gives the estimate of
    # the stored design, conditional on the random effects and with g
    # marginalized
    for(marginal in c(FALSE, TRUE)){
      label <- paste(case, if(marginal) "marginal" else "conditional")
      stored <- .mean_bridge_logml(fit, data$y, marginal = marginal, residual_sd = spec$residual_sd)
      compiled <- list()
      rebuilt <- .mean_bridge_logml(fit, data$y, formula_args, marginal = marginal, residual_sd = spec$residual_sd)
      expect_true(is.finite(stored), label = label)
      expect_identical(rebuilt, stored, label = label)
      expect_identical(compiled[[1L]]$formula_syntax, fitted$formula_syntax, label = label)
    }
  }

  # a supplied explicit setting that differs from the fitted request is
  # refused
  differing <- list(formula_list = list(mu = cases$crossed$formula), formula_data_list = list(mu = data),
                    formula_prior_list = list(mu = cases$crossed$priors),
                    formula_random_prior_list = list(mu = prior_random(sd = sd, parameterization = "mean_centered",
                      g = random_block(sd = scaled, parameterization = "noncentered"))))
  expect_error(.mean_bridge_logml(fits$crossed, data$y, differing), "random-effect parameterization differs",
               fixed = TRUE)
})

test_that("a rebuild refuses a block sampled in the fit and marginalized in the supplied inputs, or the reverse", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  data <- .mean_crossed_data()
  data$y <- 0.3 + 0.5 * data$x + c(-0.2, 0.1, 0.3, -0.1)[as.integer(data$g)] +
    rep(c(-0.05, 0.05, 0, 0.1), length.out = nrow(data))
  unit <- prior("normal", list(0, 1))
  priors <- list(intercept = unit, x = unit)
  random <- prior_random(sd = prior("point", list(0.4)), parameterization = "mean_centered")
  marginalized <- random_effects_compile("g")
  formula_args <- function(compile){
    c(list(formula_list = list(mu = ~ x + (1 | g)), formula_data_list = list(mu = data),
           formula_prior_list = list(mu = priors), formula_random_prior_list = list(mu = random)),
      if(!is.null(compile)) list(formula_random_effects_compile_list = list(mu = compile)))
  }
  # g sampled (mean-centered by the default), and g marginalized (its known
  # covariance in the likelihood)
  group <- as.integer(data$g)
  fits <- list(
    sampled = do.call(JAGS_fit, c(list(model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 4) } }",
      data = list(y = data$y, N = nrow(data))), formula_args(NULL),
      list(chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 5, silent = TRUE))),
    marginalized = do.call(JAGS_fit, c(list(model_syntax = "model{ y[1:N] ~ dmnorm(mu[1:N], precision[1:N,1:N]) }",
      data = list(y = data$y, N = nrow(data),
                  precision = solve(diag(0.25, nrow(data)) + 0.4^2 * outer(group, group, "==")))),
      formula_args(marginalized), list(chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 5, silent = TRUE))))
  expect_identical(.mean_multiplier_resolution(fits$sampled)[["resolved"]], "mean_centered")
  expect_identical(.mean_multiplier_resolution(fits$marginalized)[["resolved"]], "marginalized")

  original <- BayesTools:::.bt_random_effect_resolve_parameterization
  planned <- 0L
  testthat::local_mocked_bindings(
    .bt_random_effect_resolve_parameterization = function(...){
      planned <<- planned + 1L
      original(...)
    },
    .package = "BayesTools"
  )
  carry <- function(fit, compile){
    draws <- suppressWarnings(as.matrix(coda::as.mcmc(fit)))
    attr(draws, "formula_design") <- attr(fit, "formula_design")
    attr(draws, "prior_list") <- attr(fit, "prior_list")
    JAGS_formula_draws(draws, ~ x + (1 | g), "mu", data, priors, prior_random = random,
                       random_effects_compile = compile)
  }
  refusal <- function(route) paste0(route, " rebuilt formula random-effect design does not match the fitted ",
    "design for parameter 'mu': random-effect compile metadata differ. Supply the same formula, data, scaling, ",
    "and prior_random() metadata used to fit the model.")
  # the draw carrier refuses before any block is compiled, with the refusal
  # of the bridge
  for(case in list(list(fit = fits$marginalized, compile = NULL), list(fit = fits$sampled, compile = marginalized))){
    planned <- 0L
    condition <- tryCatch(carry(case$fit, case$compile), error = identity)
    expect_identical(conditionMessage(condition), refusal("JAGS_formula_draws()"))
    expect_null(conditionCall(condition))
    expect_identical(planned, 0L)
  }
  planned <- 0L
  expect_error(.mean_bridge_logml(fits$sampled, data$y, formula_args(marginalized)),
               refusal("JAGS_bridgesampling()"), fixed = TRUE)
  expect_identical(planned, 0L)
  # matching compilations rebuild the carried design
  for(case in names(fits)){
    carrier <- carry(fits[[case]], if(case == "marginalized") marginalized)
    expect_identical(attr(carrier, "formula_design")$mu, attr(fits[[case]], "formula_design")$mu, label = case)
  }
})

test_that("a rebuild decides the replay from the origin recorded for each block", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  data <- .mean_crossed_data()
  data$y <- 0.3 + 0.5 * data$x + c(-0.2, 0.1, 0.3, -0.1)[as.integer(data$g)] +
    c(0.2, -0.1, 0)[as.integer(data$h)] + rep(c(-0.05, 0.05, 0, 0.1), length.out = nrow(data))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  unit <- prior("normal", list(0, 1))
  priors <- list(intercept = unit, x = unit)
  scaled <- sd
  attr(scaled, "multiply_by") <- "tau"
  # the SDs of g are multiplied by 'tau', whose positive point prior only
  # JAGS_fit() and the draw carrier (from the priors the draws carry) see:
  # the planner of a bridge rebuild, which has no model priors, would compile
  # g noncentered and h mean-centered
  formula_args <- function(g = NULL){
    list(formula_list = list(mu = ~ x + (1 | g) + (1 | h)), formula_data_list = list(mu = data),
         formula_prior_list = list(mu = priors), formula_random_prior_list = list(mu = prior_random(
           sd = sd, parameterization = "mean_centered", g = random_block(sd = scaled, parameterization = g))))
  }
  fit_with <- function(args){
    do.call(JAGS_fit, c(list(model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 4) } }",
      data = list(y = data$y, N = nrow(data)), prior_list = list(tau = prior("point", list(0.8)))), args,
      list(chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 5, silent = TRUE)))
  }
  field <- function(fit, name){
    blocks <- attr(fit, "formula_design")$mu$random_effects
    stats::setNames(lapply(blocks, `[[`, name), vapply(blocks, `[[`, character(1), "block_name"))
  }
  # the fit with the record of block 'block' edited (NULL removes the field)
  edit <- function(fit, block, name, value){
    design <- attr(fit, "formula_design")
    i <- match(block, vapply(design$mu$random_effects, `[[`, character(1), "block_name"))
    design$mu$random_effects[[i]][[name]] <- value
    attr(fit, "formula_design") <- design
    fit
  }
  # the resolutions of the design that the draw carrier rebuilds
  carried <- function(fit, args){
    draws <- suppressWarnings(as.matrix(coda::as.mcmc(fit)))
    attr(draws, "formula_design") <- attr(fit, "formula_design")
    attr(draws, "prior_list") <- attr(fit, "prior_list")
    carrier <- JAGS_formula_draws(draws, args$formula_list$mu, "mu", data, priors,
                                  prior_random = args$formula_random_prior_list$mu)
    unlist(field(carrier, "parameterization_resolved"))
  }
  differs <- "random-effect parameterization differs"

  default <- fit_with(formula_args())
  explicit <- fit_with(formula_args("mean_centered"))
  expect_identical(field(default, "parameterization_origin"), list(g = "default", h = "default"))
  expect_identical(field(explicit, "parameterization_origin"), list(g = "explicit", h = "default"))
  expect_identical(unlist(field(default, "parameterization_resolved")), c(g = "mean_centered", h = "noncentered"))
  stored <- .mean_bridge_logml(default, data$y)
  expect_true(is.finite(stored))

  # an edited reason does not change the replay: it is replayed as recorded
  edited <- edit(default, "g", "parameterization_reason", "an edited reason")
  expect_identical(carried(edited, formula_args()), c(g = "mean_centered", h = "noncentered"))
  expect_identical(.mean_bridge_logml(edited, data$y, formula_args()), stored)

  # an explicit record without the field rebuilds as explicit: with the
  # explicit request supplied, the fit; leaving g to the default, g is not
  # replayed (h, recorded as default, keeps its replayed resolution): the
  # planner of the draw carrier, with the priors of the draws, compiles g
  # mean-centered as the fit did, and that of the bridge, without them,
  # noncentered, which the bridge refuses
  unrecorded <- edit(explicit, "g", "parameterization_origin", NULL)
  expect_null(field(unrecorded, "parameterization_origin")$g)
  expect_identical(.mean_bridge_logml(unrecorded, data$y, formula_args("mean_centered")),
                   .mean_bridge_logml(explicit, data$y))
  expect_identical(carried(unrecorded, formula_args()), c(g = "mean_centered", h = "noncentered"))
  expect_error(.mean_bridge_logml(unrecorded, data$y, formula_args()), differs, fixed = TRUE)

  # a default record without the field is not replayed either: the planner
  # runs again, as for a design saved before the default existed; the draw
  # carrier, with the priors of the draws, attaches the resolutions of the
  # fit, and the bridge, without them (g noncentered and h mean-centered),
  # refuses
  unrecorded <- edit(edit(default, "g", "parameterization_origin", NULL), "h", "parameterization_origin", NULL)
  expect_identical(carried(unrecorded, formula_args()), c(g = "mean_centered", h = "noncentered"))
  expect_error(.mean_bridge_logml(unrecorded, data$y, formula_args()), differs, fixed = TRUE)
})

test_that("a bridge rebuild replays the fitted parameterization with either spelling of another formula's priors", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  data <- .mean_crossed_data()
  data$y <- 0.3 + 0.5 * data$x + c(-0.2, 0.1, 0.3, -0.1)[as.integer(data$g)] +
    rep(c(-0.05, 0.05, 0, 0.1), length.out = nrow(data))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  unit <- prior("normal", list(0, 1))
  positive <- prior("point", list(0.8))
  scaled <- sd
  attr(scaled, "multiply_by") <- "eta_x"
  # the SDs of g are multiplied by the slope 'eta_x' of a second formula,
  # whose prior comes from the default of the formula's priors: the compiled
  # prior of the slope (a positive point) has no atom at zero, so g is
  # mean-centered; the rebuilds replay that resolution also when the slope's
  # prior is spelled out
  declared <- list(intercept = unit, "__default_continuous" = positive)
  formula_args <- function(eta_priors){
    list(formula_list = list(mu = ~ x + (1 | g), eta = ~ x), formula_data_list = list(mu = data, eta = data),
         formula_prior_list = list(mu = list(intercept = unit, x = unit), eta = eta_priors),
         formula_random_prior_list = list(mu = prior_random(sd = scaled, parameterization = "mean_centered")))
  }
  fit <- do.call(JAGS_fit, c(list(model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i] + eta[i], 4) } }",
    data = list(y = data$y, N = nrow(data))), formula_args(declared),
    list(chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 5, silent = TRUE)))
  expect_identical(.mean_multiplier_resolution(fit), c(requested = "mean_centered", resolved = "mean_centered",
    reason = .mean_default_reason))
  mean <- function(parameters) parameters[["mu"]] + parameters[["eta"]]
  for(marginal in c(FALSE, TRUE)){
    stored <- .mean_bridge_logml(fit, data$y, marginal = marginal, mean = mean)
    expect_true(is.finite(stored))
    for(eta_priors in list(declared, list(intercept = unit, x = positive))){
      expect_identical(.mean_bridge_logml(fit, data$y, formula_args(eta_priors), marginal = marginal, mean = mean),
                       stored, label = paste("marginal", marginal, paste(names(eta_priors), collapse = ", ")))
    }
  }
})

test_that("a rebuild replays the resolution saved for a structured block under the top-level mean-centering default", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  data <- .mean_structured_data(4L, 2L)
  unit <- prior("normal", list(0, 1))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  formula <- ~ x + hcs(h | g)
  priors <- list(intercept = unit, x = unit)
  default <- prior_random(sd = sd, parameterization = "mean_centered")
  inputs <- list(default = default, undeclared = prior_random(sd = sd))
  compile <- function(random) JAGS_formula(formula, "mu", data, prior_list = priors, prior_random = random)
  model <- function(parameterization){
    compile(prior_random(sd = sd, g = random_block(parameterization = parameterization)))$formula_syntax
  }
  # a fresh compilation of the default is noncentered
  expect_identical(.mean_resolutions(compile(default))$g[["resolved"]], "noncentered")

  # the record of a fit saved before the default compiled structured blocks
  # noncentered (BayesTools 0.5.0.9037): the default mean-centered the block,
  # in the model of an explicit request; and a fit saved now, whose record
  # carries a reason that no compilation gives, so that only a replay of the
  # saved record returns it
  legacy <- .mean_structured_fit("mean_centered", chains = 1, sample = 200, data = data)
  design <- attr(legacy, "formula_design")
  design$mu$random_effects[[1L]]$parameterization_origin <- "default"
  design$mu$random_effects[[1L]]$parameterization_reason <- .mean_default_reason
  attr(legacy, "formula_design") <- design
  current <- .mean_structured_fit(chains = 1, sample = 200, data = data)
  design <- attr(current, "formula_design")
  expect_identical(design$mu$random_effects[[1L]]$parameterization_reason, .mean_structured_reason("hcs"))
  saved_reason <- paste0(.mean_structured_reason("hcs"), " (as saved)")
  design$mu$random_effects[[1L]]$parameterization_reason <- saved_reason
  attr(current, "formula_design") <- design
  records <- list(
    legacy = list(fit = legacy, syntax = model("mean_centered"),
                  resolution = c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason)),
    current = list(fit = current, syntax = model("noncentered"),
                   resolution = c(requested = "mean_centered", resolved = "noncentered", reason = saved_reason)))

  original <- BayesTools:::.bt_JAGS_formula_compile
  compiled <- list()
  testthat::local_mocked_bindings(
    .bt_JAGS_formula_compile = function(...){
      output <- original(...)
      compiled[[length(compiled) + 1L]] <<- output
      output
    },
    .package = "BayesTools"
  )
  for(record in names(records)){
    fit <- records[[record]]$fit
    design <- attr(fit, "formula_design")
    expect_identical(.mean_resolutions(list(formula_design = design$mu))$g, records[[record]]$resolution,
                     label = record)
    expect_identical(design$mu$random_effects[[1L]]$parameterization_origin, "default", label = record)

    # the draw carrier, with the default or an undeclared parameterization,
    # replays the saved resolution and reason: the saved syntax and design,
    # and the same predictions
    draws <- suppressWarnings(as.matrix(coda::as.mcmc(fit)))
    attr(draws, "formula_design") <- design
    attr(draws, "prior_list") <- attr(fit, "prior_list")
    for(input in names(inputs)){
      label <- paste(record, input)
      compiled <- list()
      carrier <- JAGS_formula_draws(draws, formula, "mu", data, priors, prior_random = inputs[[input]])
      expect_identical(compiled[[1L]]$formula_syntax, records[[record]]$syntax, label = label)
      expect_identical(.mean_resolutions(compiled[[1L]])$g, records[[record]]$resolution, label = label)
      expect_identical(attr(carrier, "formula_design")$mu, design$mu, label = label)
      expect_identical(JAGS_evaluate_formula(carrier, parameter = "mu", formula_target = "conditional"),
                       JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "conditional"), label = label)
    }

    # bridge sampling with the supplied formula inputs rebuilds the saved
    # design and gives the estimate of the stored one, conditional on the
    # random effects and with g marginalized
    for(marginal in c(FALSE, TRUE)){
      stored <- .mean_bridge_logml(fit, data$y, marginal = marginal)
      expect_true(is.finite(stored), label = paste(record, marginal))
      for(input in names(inputs)){
        label <- paste(record, input, if(marginal) "marginal" else "conditional")
        compiled <- list()
        rebuilt <- .mean_bridge_logml(fit, data$y, list(
          formula_list = list(mu = formula), formula_data_list = list(mu = data),
          formula_prior_list = list(mu = priors), formula_random_prior_list = list(mu = inputs[[input]])),
          marginal = marginal)
        expect_identical(rebuilt, stored, label = label)
        expect_identical(compiled[[1L]]$formula_syntax, records[[record]]$syntax, label = label)
        expect_identical(.mean_resolutions(compiled[[1L]])$g, records[[record]]$resolution, label = label)
        # the rebuilt block records and design (JAGS_fit() completes the
        # formula scaling of the stored design afterwards)
        expect_identical(compiled[[1L]]$formula_design$random_effects, design$mu$random_effects, label = label)
        expect_identical(compiled[[1L]]$formula_design$model_matrix, design$mu$model_matrix, label = label)
      }
    }
  }
})

test_that("a rebuild replays a structured block that the default mean-centers for an explicit request", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  data <- .mean_nested_crossed_data()
  data$y <- 0.2 + 0.4 * data$x + c(-0.3, 0.1, 0.4, -0.2)[as.integer(data$g)] + cos(seq_len(nrow(data))) / 4
  unit <- prior("normal", list(0, 1))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  formula <- ~ x + ar1(t | g) + (1 | k) + (1 | q) + ar1(t | h)
  priors <- list(intercept = unit, x = unit)
  request <- random_block(parameterization = "mean_centered")
  inputs <- list(default = prior_random(sd = sd, parameterization = "mean_centered", h = request),
                 undeclared = prior_random(sd = sd, h = request))
  fit <- JAGS_fit("model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 4) } }", list(y = data$y, N = nrow(data)),
    formula_list = list(mu = formula), formula_data_list = list(mu = data), formula_prior_list = list(mu = priors),
    formula_random_prior_list = list(mu = inputs$default),
    chains = 1, adapt = 100, burnin = 100, sample = 200, seed = 7, silent = TRUE)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(fit, path)
  fit <- readRDS(path)

  # g yields to the request on h; the saved reason is marked, so that only a
  # replay of the saved record returns it
  design <- attr(fit, "formula_design")
  expect_identical(.mean_block_summary(list(formula_design = design$mu)),
                   c(g = "mean_centered[intercept]", k = "noncentered", q = "noncentered", h = "mean_centered[] < g"))
  expect_identical(design$mu$random_effects[[1L]]$parameterization_reason, .mean_structured_yield_reason("ar1", "h"))
  saved_reason <- paste0(.mean_structured_yield_reason("ar1", "h"), " (as saved)")
  design$mu$random_effects[[1L]]$parameterization_reason <- saved_reason
  attr(fit, "formula_design") <- design
  resolution <- c(requested = "mean_centered", resolved = "mean_centered", reason = saved_reason)
  # the model of explicit requests on g and h
  syntax <- JAGS_formula(formula, "mu", data, prior_list = priors,
                         prior_random = prior_random(sd = sd, g = request, h = request))$formula_syntax

  original <- BayesTools:::.bt_JAGS_formula_compile
  compiled <- list()
  testthat::local_mocked_bindings(
    .bt_JAGS_formula_compile = function(...){
      output <- original(...)
      compiled[[length(compiled) + 1L]] <<- output
      output
    },
    .package = "BayesTools"
  )
  draws <- suppressWarnings(as.matrix(coda::as.mcmc(fit)))
  attr(draws, "formula_design") <- design
  attr(draws, "prior_list") <- attr(fit, "prior_list")
  for(input in names(inputs)){
    compiled <- list()
    carrier <- JAGS_formula_draws(draws, formula, "mu", data, priors, prior_random = inputs[[input]])
    expect_identical(compiled[[1L]]$formula_syntax, syntax, label = input)
    expect_identical(.mean_resolutions(compiled[[1L]])$g, resolution, label = input)
    expect_identical(attr(carrier, "formula_design")$mu, design$mu, label = input)
    expect_identical(JAGS_evaluate_formula(carrier, parameter = "mu", formula_target = "conditional"),
                     JAGS_evaluate_formula(fit, parameter = "mu", formula_target = "conditional"), label = input)
  }

  # bridge sampling with the supplied formula inputs rebuilds the saved design
  # and gives the estimate of the stored one, conditional on the random
  # effects and with the noncentered k marginalized
  for(marginal in c(FALSE, TRUE)){
    stored <- .mean_bridge_logml(fit, data$y, marginal = marginal, marginalized = "k")
    expect_true(is.finite(stored), label = paste("marginal", marginal))
    for(input in names(inputs)){
      label <- paste(input, if(marginal) "marginal" else "conditional")
      compiled <- list()
      rebuilt <- .mean_bridge_logml(fit, data$y, list(
        formula_list = list(mu = formula), formula_data_list = list(mu = data),
        formula_prior_list = list(mu = priors), formula_random_prior_list = list(mu = inputs[[input]])),
        marginal = marginal, marginalized = "k")
      expect_identical(rebuilt, stored, label = label)
      expect_identical(.mean_resolutions(compiled[[1L]])$g, resolution, label = label)
      expect_identical(compiled[[1L]]$formula_design$random_effects, design$mu$random_effects, label = label)
    }
  }
})

test_that("a block compiled again for the top-level mean-centering default warns once, and with new warnings", {

  # an ar1 block indexed by a factor whose numeric labels are out of order,
  # with a raw correlation prior wider than the correlation range: both warn
  # on its compilation, which compiles it noncentered (a structured block),
  # so it is compiled once
  data <- expand.grid(h = factor(1:2), g = factor(1:3), k = factor(1:2),
                      t = factor(c("1", "10", "2"), levels = c("1", "10", "2")))
  data$x <- c(-1, 0, 1)[data$t]
  unit <- prior("normal", list(0, 1))
  sd <- prior("normal", list(0, 0.7), list(0, Inf))
  structured <- prior_random(sd = sd, parameterization = "mean_centered",
    g = random_block(covariance = random_covariance(cor = prior("normal", list(0, 1), list(-2, 2)),
                                                    cor_scale = "cor")))
  compile <- function(formula = ~ x + (1 + x | h) + ar1(t | g), random = structured){
    warnings <- character()
    result <- withCallingHandlers(
      JAGS_formula(formula, "mu", data, list(intercept = unit, x = unit), prior_random = random),
      warning = function(condition){
        warnings <<- c(warnings, conditionMessage(condition))
        invokeRestart("muffleWarning")
      })
    list(result = result, warnings = warnings)
  }
  # the warnings each compilation of a block raises
  original_block <- BayesTools:::.JAGS_random_effect_formula
  raised <- character()
  testthat::local_mocked_bindings(
    .JAGS_random_effect_formula = function(...){
      withCallingHandlers(original_block(...), warning = function(condition){
        raised <<- c(raised, conditionMessage(condition))
      })
    },
    .package = "BayesTools"
  )
  shown <- compile()
  expect_identical(vapply(.mean_resolutions(shown$result), `[[`, character(1), "resolved"),
                   c(h = "mean_centered", g = "noncentered"))
  expect_identical(.mean_resolutions(shown$result)$g[["reason"]], .mean_structured_reason("ar1"))
  expect_length(shown$warnings, 2L)
  expect_identical(sum(grepl("The 'ar1' index variable 't' uses declared factor level order: 1, 10, 2.",
                             shown$warnings, fixed = TRUE)), 1L)
  expect_identical(sum(shown$warnings == "ar1 raw correlation prior was truncated to the valid correlation range."), 1L)
  expect_identical(raised, shown$warnings)

  # h takes the intercept and x, so the crossed block k falls back and is
  # compiled again: a warning that its first compilation raised is shown
  # once, and a warning that only its second compilation raises is shown
  original <- BayesTools:::.bt_random_effect_resolve_parameterization
  testthat::local_mocked_bindings(
    .bt_random_effect_resolve_parameterization = function(...){
      if(identical(list(...)$block_name, "k")){
        warning("raised by every compilation of k", call. = FALSE)
      }
      if(!is.null(list(...)$mean_centering_fallback)){
        warning("raised by the second compilation only", call. = FALSE)
      }
      original(...)
    },
    .package = "BayesTools"
  )
  raised <- character()
  shown_again <- compile(~ x + (1 + x | h) + (1 | k), prior_random(sd = sd, parameterization = "mean_centered"))
  expect_identical(vapply(.mean_resolutions(shown_again$result), `[[`, character(1), "resolved"),
                   c(h = "mean_centered", k = "noncentered"))
  expect_identical(.mean_resolutions(shown_again$result)$k[["reason"]], .mean_absorbs_nothing)
  expect_identical(raised, c("raised by every compilation of k", "raised by every compilation of k",
                             "raised by the second compilation only"))
  expect_identical(shown_again$warnings, c("raised by every compilation of k", "raised by the second compilation only"))
})

test_that("the second plan of the structured default raises the warnings of the compilations it uses", {

  unit <- prior("normal", list(0, 1))
  data <- .mean_nested_crossed_data()
  data$m <- factor((data$t + 2L * data$rep + as.integer(data$g)) %% 3L)
  data$x2 <- data$x
  compile <- function(formula, mean_centered){
    warnings <- character()
    result <- tryCatch(withCallingHandlers(
      JAGS_formula(formula, "mu", data, prior_list = list(intercept = unit, x = unit),
        prior_random = do.call(prior_random, c(list(sd = prior("normal", list(0, 1), list(0, Inf)),
          parameterization = "mean_centered"), lapply(stats::setNames(nm = mean_centered), function(name){
            random_block(parameterization = "mean_centered")
          })))),
      warning = function(condition){
        warnings <<- c(warnings, conditionMessage(condition))
        invokeRestart("muffleWarning")
      }), error = conditionMessage)
    list(result = result, warnings = warnings)
  }
  # a warning that only the second-plan compilation of a block raises
  original <- BayesTools:::.bt_random_effect_resolve_parameterization
  compiled_again <- character()
  testthat::local_mocked_bindings(
    .bt_random_effect_resolve_parameterization = function(...){
      if(!is.null(list(...)$mean_centering_serves)){
        compiled_again <<- c(compiled_again, list(...)$block_name)
        warning("second-plan compilation of ", list(...)$block_name, call. = FALSE)
      }
      original(...)
    },
    .package = "BayesTools"
  )

  # the kept plan mean-centers g
  kept <- compile(~ x + ar1(t | g) + (1 | k) + (1 | q) + ar1(t | h), "h")
  expect_identical(compiled_again, "g")
  expect_identical(.mean_block_summary(kept$result)[["g"]], "mean_centered[intercept]")
  expect_identical(kept$warnings, "second-plan compilation of g")
  # it leaves out m, which keeps its first compilation, and raises its warning
  # of g only
  compiled_again <- character()
  restored <- compile(~ x + ar1(t | g) + (1 | k) + (1 | q) + ar1(t | h) + ar1(t | m), "h")
  expect_identical(compiled_again, c("g", "m"))
  expect_identical(.mean_block_summary(restored$result)[c("g", "m")],
                   c(g = "mean_centered[intercept]", m = "noncentered"))
  expect_identical(restored$warnings, "second-plan compilation of g")
  # a discarded plan raises none
  compiled_again <- character()
  discarded <- compile(~ x + ar1(t | g) + (1 | k) + ar1(t | h), c("k", "h"))
  expect_identical(compiled_again, "g")
  expect_match(discarded$result, "random-effect block 'h': its random-effect design spans no fixed term", fixed = TRUE)
  expect_identical(discarded$warnings, character())
  # a rank-deficient request starts no second plan
  compiled_again <- character()
  rank <- compile(~ x + ar1(t | g) + us(1 + x + x2 | h), "h")
  expect_identical(compiled_again, character())
  expect_identical(rank$result, paste0("Mean-centered parameterization is unavailable for random-effect block 'h': ",
                                       "its random-effect design is rank deficient."))
})

test_that("SD multipliers whose prior can reach an exact zero follow the zero-atom rules", {

  data <- .mean_crossed_data()
  sd <- prior("normal", list(0, 1), list(0, Inf))
  priors <- list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1)))
  formula <- ~ x + (1 | g) + (1 | h)
  random <- function(multiplier, ...){
    scaled <- sd
    attr(scaled, "multiply_by") <- multiplier
    prior_random(sd = sd, parameterization = "mean_centered", g = random_block(sd = scaled, ...))
  }
  compile <- function(model_prior_list, multiplier = "tau", ...){
    BayesTools:::.bt_JAGS_formula_compile(formula, "mu", data, priors, prior_random = random(multiplier, ...),
                                          model_prior_list = model_prior_list)
  }
  at_zero <- paste0("mean centering unavailable: the prior of its SD multiplier '%s' ('multiply_by') has an ",
                    "atom at zero, so its SDs can be exactly zero")
  at_expression <- paste0("mean centering unavailable: the prior of its SD multiplier '%s' ('multiply_by') has ",
                          "an atom at an expression, which can be zero, so its SDs can be exactly zero")
  continuous <- prior("gamma", list(2, 2))
  # each kind that the rules did not list before: the default compiles the
  # block noncentered with the reason, and an explicit request is refused
  cases <- list(
    mixture_point = list(priors = list(tau = prior_mixture(list(continuous, prior("point", list(0))))),
                         reason = at_zero),
    mixture_expression = list(priors = list(tau = prior_mixture(list(continuous,
                                prior("point", list(location = expression(a + 1)))))), reason = at_expression),
    point_expression = list(priors = list(tau = prior("point", list(location = expression(a + 1)))),
                            reason = at_expression),
    bernoulli_expression = list(priors = list(tau = prior("bernoulli", list(probability = expression(p)))),
                                reason = at_zero),
    bernoulli_truncated = list(priors = list(tau = prior("bernoulli", list(probability = 0.3), list(0, 0.5))),
                               reason = at_zero),
    slab_expression_inclusion = list(priors = list(tau = prior_spike_and_slab(continuous,
                                       prior_inclusion = prior("beta", list(alpha = expression(a), beta = 1)))),
                                     reason = at_zero),
    vector_point = list(priors = list(tau = prior("mpoint", list(location = 0, K = 2))), multiplier = "tau[2]",
                        reason = at_zero),
    factor_spike_and_slab = list(priors = list(tau = prior_spike_and_slab(
                                   prior_factor("mnormal", list(0, 1), contrast = "orthonormal"),
                                   prior_inclusion = prior("beta", list(1, 1)))),
                                 multiplier = "tau[1]", reason = at_zero)
  )
  for(case in names(cases)){
    multiplier <- if(is.null(cases[[case]]$multiplier)) "tau" else cases[[case]]$multiplier
    resolutions <- .mean_resolutions(compile(cases[[case]]$priors, multiplier))
    expect_identical(resolutions$g, c(requested = "mean_centered", resolved = "noncentered",
      reason = sprintf(cases[[case]]$reason, multiplier)), info = case)
    expect_identical(resolutions$h, c(requested = "mean_centered", resolved = "mean_centered",
      reason = .mean_default_reason), info = case)
    refusal <- tryCatch(compile(cases[[case]]$priors, multiplier, parameterization = "mean_centered"),
                        error = identity)
    expect_s3_class(refusal, "BayesTools_random_effects_mean_centered_unavailable")
    expect_identical(refusal$block, "g", info = case)
    expect_identical(refusal$source, multiplier, info = case)
    expect_identical(conditionMessage(refusal), paste0(
      "Mean-centered parameterization is unavailable for random-effect block 'g': ",
      sub("^mean centering unavailable: ", "", sprintf(cases[[case]]$reason, multiplier)),
      ". Set 'parameterization' to 'noncentered' for this block, or use a multiplier whose prior has no ",
      "point mass at zero."), info = case)
  }

  # continuous multipliers mean-center under both request styles: a
  # continuous prior, a spike and slab whose inclusion is certainly one, a
  # mixture of continuous priors, an element of a continuous vector, factor
  # or Dirichlet prior, and a factor spike and slab whose inclusion is
  # certainly one
  continuous_cases <- list(
    list(priors = list(tau = continuous)),
    list(priors = list(tau = prior_spike_and_slab(continuous, prior_inclusion = prior("point", list(1))))),
    list(priors = list(tau = prior_mixture(list(continuous, prior("lognormal", list(0, 1)))))),
    list(priors = list(tau = prior("mnormal", list(mean = 0, sd = 1, K = 2))), multiplier = "tau[2]"),
    list(priors = list(tau = prior("dirichlet", list(alpha = c(1, 2)))), multiplier = "tau[1]"),
    list(priors = list(tau = prior_factor("gamma", list(2, 2), contrast = "treatment")), multiplier = "tau[1]"),
    list(priors = list(tau = prior_spike_and_slab(prior_factor("mnormal", list(0, 1), contrast = "orthonormal"),
                                                  prior_inclusion = prior("point", list(1)))), multiplier = "tau[1]")
  )
  for(case in continuous_cases){
    multiplier <- if(is.null(case$multiplier)) "tau" else case$multiplier
    expect_identical(.mean_resolutions(compile(case$priors, multiplier))$g,
                     c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason),
                     info = multiplier)
    expect_identical(.mean_resolutions(compile(case$priors, multiplier,
      parameterization = "mean_centered"))$g[["resolved"]], "mean_centered")
  }
})

test_that("the zero mass of an SD multiplier is decided from the compiled prior that owns it", {

  skip_if_not_installed("rjags")
  data <- .mean_crossed_data()
  data$o <- ordered(data$h)
  data$y <- 0.3 + 0.5 * data$x + c(-0.2, 0.1, 0.3, -0.1)[as.integer(data$g)] +
    rep(c(-0.05, 0.05, 0, 0.1), length.out = nrow(data))
  sd <- prior("normal", list(0, 1), list(0, Inf))
  unit <- prior("normal", list(0, 1))
  gamma <- prior("gamma", list(2, 2))
  random <- function(multiplier, parameterization = NULL){
    scaled <- sd
    attr(scaled, "multiply_by") <- multiplier
    prior_random(sd = sd, parameterization = "mean_centered",
                 g = random_block(sd = scaled, parameterization = parameterization))
  }
  at_zero <- function(multiplier) paste0("mean centering unavailable: the prior of its SD multiplier '", multiplier,
                                         "' ('multiply_by') has an atom at zero, so its SDs can be exactly zero")
  # the block g of 'mu' as JAGS_fit() compiles it: after the formula 'eta'
  # whose coefficient it names, reading that formula's compiled priors
  compile_mu <- function(eta_term, eta_prior, multiplier, parameterization = NULL){
    eta <- BayesTools:::.bt_JAGS_formula_compile(stats::as.formula(paste("~", eta_term)), "eta", data,
      stats::setNames(list(unit, eta_prior), c("intercept", eta_term)))
    .mean_resolutions(BayesTools:::.bt_JAGS_formula_compile(~ x + (1 | g) + (1 | h), "mu", data,
      list(intercept = unit, x = unit), prior_random = random(multiplier, parameterization),
      model_prior_list = eta$prior_list))$g
  }
  expect_identical(BayesTools:::.bt_formula_compile_order(c("mu", "eta"), list(mu = random("eta_o[1]"))),
                   c("eta", "mu"))
  expect_identical(BayesTools:::.bt_formula_compile_order(c("mu", "eta"), list(mu = random("tau"))), c("mu", "eta"))

  # zero mass: an ordered coordinate whose total is a spike and slab or whose
  # fixed share is zero, a coefficient whose prior_none() compiles to a point
  # at zero; the default compiles g noncentered, and an explicit request is
  # refused before JAGS with the reason in the condition
  zero_cases <- list(
    total_spike = list(term = "o", prior = prior_ordered(prior_spike_and_slab(gamma, prior("beta", list(1, 1))),
                                                         c(0.5, 0.5)), multiplier = "eta_o[1]"),
    zero_share = list(term = "o", prior = prior_ordered(gamma, c(0, 1)), multiplier = "eta_o[1]"),
    none = list(term = "x", prior = prior_none(), multiplier = "eta_x")
  )
  for(case in names(zero_cases)){
    spec <- zero_cases[[case]]
    expect_identical(compile_mu(spec$term, spec$prior, spec$multiplier),
                     c(requested = "mean_centered", resolved = "noncentered", reason = at_zero(spec$multiplier)),
                     info = case)
    refusal <- tryCatch(compile_mu(spec$term, spec$prior, spec$multiplier, "mean_centered"), error = identity)
    expect_s3_class(refusal, "BayesTools_random_effects_mean_centered_unavailable")
    expect_identical(refusal$reason, sub("^mean centering unavailable: ", "", at_zero(spec$multiplier)), info = case)
  }
  # no zero mass: an ordered coordinate of a continuous total with positive
  # fixed or Dirichlet shares (the other coordinate of the zero share)
  continuous_cases <- list(
    fixed = list(prior = prior_ordered(gamma, c(0.5, 0.5)), multiplier = "eta_o[1]"),
    dirichlet = list(prior = prior_ordered(gamma), multiplier = "eta_o[2]"),
    other_share = list(prior = prior_ordered(gamma, c(0, 1)), multiplier = "eta_o[2]")
  )
  for(case in names(continuous_cases)){
    spec <- continuous_cases[[case]]
    expect_identical(compile_mu("o", spec$prior, spec$multiplier),
                     c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason),
                     info = case)
    expect_identical(compile_mu("o", spec$prior, spec$multiplier, "mean_centered")[["resolved"]], "mean_centered",
                     info = case)
  }

  # a coefficient of the block's own formula: a spike and slab has an atom at
  # zero (JAGS_formula() alone reads it too), a continuous prior none
  compile_own <- function(x_prior, parameterization = NULL){
    .mean_resolutions(BayesTools:::.bt_JAGS_formula_compile(~ x + (1 | g) + (1 | h), "mu", data,
      list(intercept = unit, x = x_prior), prior_random = random("mu_x", parameterization)))$g
  }
  expect_identical(compile_own(prior_spike_and_slab(gamma, prior("beta", list(1, 1)))),
                   c(requested = "mean_centered", resolved = "noncentered", reason = at_zero("mu_x")))
  expect_error(compile_own(prior_spike_and_slab(gamma, prior("beta", list(1, 1))), "mean_centered"),
               class = "BayesTools_random_effects_mean_centered_unavailable")
  expect_identical(compile_own(gamma), c(requested = "mean_centered", resolved = "mean_centered",
                                         reason = .mean_default_reason))

  # nodes that a prior generates are decided by their laws: the global and
  # local scales and the coefficients of a regularized prior (continuous
  # given a continuous positive scale), the Gamma variables of a Dirichlet
  # prior
  support <- function(multipliers, prior_list){
    BayesTools:::.bt_random_effect_sd_multiplier_support(as.list(multipliers), prior_list)[c("zero", "unknown")]
  }
  decided <- list(zero = character(), unknown = character())
  horseshoe <- BayesTools:::.bt_JAGS_formula_compile(~ x + rep, "mu", data,
    list(intercept = unit, x_g = prior_regularized("horseshoe", sd, terms = c("x", "rep"))))
  expect_identical(support(c("mu_x_g_global", "mu_x_local_1", "mu_x", "mu_rep"), horseshoe$prior_list), decided)
  expect_identical(support("prior_par_eta_p", list(p = prior("dirichlet", list(alpha = c(1, 2, 3))))), decided)

  # through JAGS_fit(), which compiles 'eta' first although it is listed
  # second: an explicit request is refused before JAGS (these were sampled:
  # the spike-and-slab total lost the zero draws of the multiplier, and the
  # prior_none() coefficient failed when JAGS started)
  fit_args <- function(eta_term, eta_prior, multiplier){
    list(model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i] + eta[i], 4) } }",
         data = list(y = data$y, N = nrow(data)),
         formula_list = list(mu = ~ x + (1 | g) + (1 | h), eta = stats::as.formula(paste("~", eta_term))),
         formula_data_list = list(mu = data, eta = data),
         formula_prior_list = list(mu = list(intercept = unit, x = unit),
                                   eta = stats::setNames(list(unit, eta_prior), c("intercept", eta_term))),
         formula_random_prior_list = list(mu = random(multiplier, "mean_centered")),
         chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 1, silent = TRUE)
  }
  for(case in c("total_spike", "none")){
    spec <- zero_cases[[case]]
    refusal <- tryCatch(do.call(JAGS_fit, fit_args(spec$term, spec$prior, spec$multiplier)), error = identity)
    expect_s3_class(refusal, "BayesTools_random_effects_mean_centered_unavailable")
    expect_identical(refusal$source, spec$multiplier, info = case)
  }
})

test_that("formulas whose blocks name each other's coefficients decide alike in either order", {

  skip_if_not_installed("rjags")
  data <- data.frame(x = seq_len(8), g = factor(rep(1:4, each = 2)), f = ordered(rep(letters[1:4], 2)),
                     y = c(0.1, 0.5, 0.2, 0.3, 1, 1.2, 0.7, 1.6))
  unit <- prior("normal", list(0, 1))
  ordered_prior <- prior_ordered(prior("gamma", list(2, 2)), c(0.2, 0.3, 0.5))
  scaled <- function(prior, multiplier){
    attr(prior, "multiply_by") <- multiplier
    prior
  }
  random <- function(multiplier, parameterization){
    sd <- scaled(prior("normal", list(0, 1), list(0, Inf)), multiplier)
    if(identical(parameterization, "default")){
      prior_random(parameterization = "mean_centered", g = random_block(sd = sd))
    }else{
      prior_random(g = random_block(sd = sd, parameterization = parameterization))
    }
  }
  # the random intercepts of 'mu' and 'eta' are scaled by the first ordered
  # coefficient of the other formula
  fit <- function(order, parameterization){
    JAGS_fit("model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i] + eta[i], 1) } }", data = list(y = data$y),
             formula_list = list(mu = ~ f + (1 | g), eta = ~ f + (1 | g))[order],
             formula_data_list = list(mu = data, eta = data)[order],
             formula_prior_list = list(mu = list(intercept = unit, f = ordered_prior),
                                       eta = list(intercept = unit, f = ordered_prior))[order],
             formula_random_prior_list = list(mu = random("eta_f[1]", parameterization),
                                              eta = random("mu_f[1]", parameterization))[order],
             chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 854, silent = TRUE)
  }
  resolutions <- function(fit){
    lapply(JAGS_formula_design(fit)[c("mu", "eta")], function(design){
      unlist(design$random_effects[[1L]][c("parameterization_resolved", "parameterization_reason")])
    })
  }
  lines <- function(fit) sort(strsplit(attr(fit, "model_syntax"), "\n", fixed = TRUE)[[1L]])
  # (at 4c80dce2 the formula compiled first read the declared ordered prior
  # of the other, without its bound metadata: the default compiled its block
  # noncentered, and an explicit request was refused, in either order)
  for(parameterization in c("mean_centered", "default", "noncentered")){
    forward <- fit(c("mu", "eta"), parameterization)
    backward <- fit(c("eta", "mu"), parameterization)
    expect_identical(names(JAGS_formula_design(forward)), c("mu", "eta"))
    expect_identical(names(JAGS_formula_design(backward)), c("eta", "mu"))
    expect_identical(resolutions(backward), resolutions(forward), info = parameterization)
    expect_identical(unname(vapply(resolutions(forward), `[[`, character(1), "parameterization_resolved")),
                     rep(if(parameterization == "noncentered") "noncentered" else "mean_centered", 2L),
                     info = parameterization)
    # the model text has the sections of the formulas in the given order
    expect_identical(lines(backward), lines(forward), info = parameterization)
  }

  # the fixed-term priors of a formula are bound after those of the formulas
  # its term multipliers name; the formulas of a cycle in one wave, whatever
  # their order
  references <- BayesTools:::.bt_formula_fixed_references(c("a", "b", "c"), list(
    a = list(x = scaled(unit, "2 * b_x")), b = list(x = scaled(unit, "a_x")), c = list(x = scaled(unit, "a_x[1]"))))
  expect_identical(references, list(a = "b", b = "a", c = "a"))
  expect_identical(BayesTools:::.bt_formula_fixed_waves(references), list(c("a", "b"), "c"))
  expect_identical(BayesTools:::.bt_formula_fixed_waves(references[c("c", "b", "a")]), list(c("b", "a"), "c"))
  expect_identical(BayesTools:::.bt_formula_fixed_waves(list(a = character(), b = "a")), list("a", "b"))
})

test_that("the nodes of an R-squared budget have the laws of their emitter as SD multipliers and SD sources", {

  skip_if_not_installed("rjags")
  set.seed(8)
  data <- data.frame(x = stats::rnorm(12), w = stats::rnorm(12), z = stats::rnorm(12))
  unit <- prior("normal", list(0, 1))
  half <- prior("point", list(0.5))
  law_of <- function(budget, formula, nodes){
    compiled <- JAGS_formula(formula, "eta", data, list(intercept = unit, R2 = budget))
    t(vapply(nodes, function(node){
      owner <- BayesTools:::.bt_prior_node_owner(node, compiled$prior_list)
      support <- BayesTools:::.bt_prior_node_support(owner)
      c(kind = owner$kind, zero = format(BayesTools:::.bt_random_effect_node_zero_mass(owner)),
        lower = format(support$bounds[[1L]]), points = paste(support$points, collapse = ","))
    }, character(4)))
  }
  expect_law <- function(laws, node, zero, lower = "0", points = ""){
    expect_identical(laws[node, ], c(kind = "law", zero = zero, lower = lower, points = points), label = node)
  }

  # one gated term of two, no spike: the gate and its open flag are 0/1, the
  # allocation of the gated term can be zero and that of the ungated one not,
  # the total of a budget with an always-open term never is; the allocation
  # of the gated term is 0 or in (0, 1), that of the ungated one 1 (alone
  # open) or in (0, 1)
  laws <- law_of(prior_R2(terms = c("x", "w"), inclusion = list(x = half), model = R2_model(sigma = 1)), ~ x + w,
                 c("eta_R2_gate", "eta_R2_open", "eta_R2", "eta_R2_variable", "eta_R2_allocation[1]",
                   "eta_R2_allocation[2]", "prior_par_eta_eta_R2_allocation[2]"))
  expect_law(laws, "eta_R2_gate", "TRUE", points = "0,1")
  expect_law(laws, "eta_R2_open", "TRUE", points = "0,1")
  expect_law(laws, "eta_R2", "FALSE")
  expect_law(laws, "eta_R2_variable", "FALSE")
  expect_law(laws, "eta_R2_allocation[1]", "TRUE", points = "0")
  expect_law(laws, "eta_R2_allocation[2]", "FALSE", points = "1")
  expect_law(laws, "prior_par_eta_eta_R2_allocation[2]", "FALSE")

  # every term gated under a shared rate, linked (a convention of
  # gate_action = "redistribute"): the empty configuration
  # closes the budget, so the total, the linked slab variable and the
  # indicator can be zero; the rate, its uniform and H are continuous; a
  # coordinate outside the node is not established
  laws <- law_of(prior_R2(inclusion = prior("beta", list(1, 1)), total = prior("beta", list(3, 1)),
                          gate_action = "redistribute",
                          model = R2_model(sigma = 1, convention = "linked")), ~ x + w + z,
                 c("eta_R2_gate[3]", "eta_R2", "eta_R2_variable", "eta_R2_indicator", "eta_R2_rate",
                   "eta_R2_rate_u", "prior_par_H_eta_R2"))
  expect_law(laws, "eta_R2_gate[3]", "TRUE", points = "0,1")
  expect_law(laws, "eta_R2", "TRUE")
  expect_law(laws, "eta_R2_variable", "TRUE")
  expect_law(laws, "eta_R2_indicator", "TRUE", points = "0,1")
  expect_law(laws, "eta_R2_rate", "FALSE")
  expect_law(laws, "eta_R2_rate_u", "FALSE")
  expect_law(laws, "prior_par_H_eta_R2", "FALSE")
  compiled <- JAGS_formula(~ x + w + z, "eta", data, list(intercept = unit, R2 = prior_R2(
    inclusion = prior("beta", list(1, 1)), total = prior("beta", list(3, 1)), gate_action = "redistribute",
    model = R2_model(sigma = 1, convention = "linked"))))
  expect_identical(BayesTools:::.bt_random_effect_node_zero_mass(
    BayesTools:::.bt_prior_node_owner("eta_R2_gate[4]", compiled$prior_list)), NA)

  # a spike and slab total over one gated term: the gate is truncated to the
  # nonempty configuration (always 1), but the spike closes the open flag,
  # the indicator and the total; the same with a diluted budget
  spike <- prior_spike_and_slab(prior("beta", list(1, 1)), prior_inclusion = half)
  for(dilution in list(NULL, 1)){
    budget <- if(is.null(dilution)) prior_R2(terms = "x", inclusion = half, total = spike, model = R2_model(sigma = 1)) else
      prior_R2(terms = "x", inclusion = half, total = spike, dilution = dilution, model = R2_model(sigma = 1))
    laws <- law_of(budget, ~ x, c("eta_R2_gate", "eta_R2_open", "eta_R2_indicator", "eta_R2", "eta_R2_variable"))
    expect_law(laws, "eta_R2_gate", "FALSE", lower = "1", points = "1")
    expect_law(laws, "eta_R2_open", "TRUE", points = "0,1")
    expect_law(laws, "eta_R2_indicator", "TRUE", points = "0,1")
    expect_law(laws, "eta_R2", "TRUE")
    expect_law(laws, "eta_R2_variable", "FALSE")
  }

  # in a fit: a gate as an SD multiplier is refused under an explicit
  # mean-centering request and compiled noncentered under the default, whose
  # SDs keep their zeros; a Gamma coordinate of the allocation is
  # mean-centered; a gate is accepted as an SD source
  data$g <- factor(rep(1:4, each = 3))
  data$y <- c(0.1, 0.5, 0.2, 0.3, 1, 1.2, 0.7, 1.6, 0.4, 0.9, 1.1, 0.3)
  budget <- prior_R2(terms = "x", inclusion = half, model = R2_model(sigma = 1))
  fit <- function(random){
    suppressWarnings(JAGS_fit("model{ for(i in 1:N_mu){ y[i] ~ dnorm(mu[i] + eta[i], 1) } }", data = list(y = data$y),
      formula_list = list(mu = ~ 1 + (1 | g), eta = ~ x), formula_data_list = list(mu = data, eta = data),
      formula_prior_list = list(mu = list(intercept = unit), eta = list(intercept = unit, R2 = budget)),
      formula_random_prior_list = list(mu = random),
      chains = 1, adapt = 100, burnin = 100, sample = 100, seed = 854, silent = TRUE))
  }
  multiplied <- function(node, parameterization = NULL, default = NULL){
    sd <- prior("normal", list(0, 1), list(0, Inf))
    attr(sd, "multiply_by") <- node
    prior_random(parameterization = default, g = random_block(sd = sd, parameterization = parameterization))
  }
  refusal <- tryCatch(fit(multiplied("eta_R2_gate", "mean_centered")), error = identity)
  expect_s3_class(refusal, "BayesTools_random_effects_mean_centered_unavailable")
  expect_identical(refusal$source, "eta_R2_gate")
  fallback <- fit(multiplied("eta_R2_gate", default = "mean_centered"))
  block <- JAGS_formula_design(fallback)$mu$random_effects[[1L]]
  expect_identical(c(block$parameterization_resolved, block$parameterization_reason), c("noncentered", paste0(
    "mean centering unavailable: the prior of its SD multiplier 'eta_R2_gate' ('multiply_by') has an atom at ",
    "zero, so its SDs can be exactly zero")))
  draws <- suppressWarnings(as.matrix(coda::as.mcmc.list(fallback)))
  expect_gt(sum(draws[, "eta_R2_gate"] == 0), 0L)
  centered <- fit(multiplied("prior_par_eta_eta_R2_allocation", "mean_centered"))
  expect_identical(JAGS_formula_design(centered)$mu$random_effects[[1L]]$parameterization_resolved, "mean_centered")
  sourced <- fit(prior_random(g = random_block(sd_source = random_sd_source("eta_R2_gate"))))
  expect_s3_class(sourced, "BayesTools_fit")
})

test_that("an SD multiplier that a prior generates with a known law is decided by its coordinate", {

  skip_if_not_installed("rjags")
  multivariate <- list(tau = prior("mt", list(0, 1, 5, 3)), beta = prior("mnormal", list(1, 2, 3)))
  weights <- list(w = prior_weightfunction("one-sided", c(.05, .1, .2), wf_cumulative(c(2, 2, 2, 2))))
  # the Gamma scale and the Normal latent coordinates of a t prior, the
  # positive mean and precision of a normal prior, a cumulative weight and
  # the p-hacking severity have no atom at zero: mean-centered under both
  # request styles, which fit the same model
  atom_free <- list(
    list(multivariate, "prior_par_s_tau"), list(multivariate, "prior_par_z_tau[1]"),
    list(multivariate, "prior_par1_beta[2]"), list(multivariate, "prior_par2_beta[1,1]"),
    list(weights, "omega[2]"), list(list(bias = prior_phacking(form = "linear")), "alpha"))
  for(case in atom_free){
    default <- .mean_multiplier_fit(case[[1L]], multiplier = case[[2L]])
    explicit <- .mean_multiplier_fit(case[[1L]], "mean_centered", multiplier = case[[2L]])
    expect_identical(.mean_multiplier_resolution(default),
                     c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason),
                     label = case[[2L]])
    expect_identical(attr(default, "model_syntax"), attr(explicit, "model_syntax"), label = case[[2L]])
  }
  # an off-diagonal precision is the constant zero (JAGS failed to start the
  # mean-centered block before this was decided): refused under an explicit
  # request, noncentered under the default
  refusal <- tryCatch(.mean_multiplier_fit(multivariate, "mean_centered", multiplier = "prior_par2_beta[1,2]"),
                      error = identity)
  expect_s3_class(refusal, "BayesTools_random_effects_mean_centered_unavailable")
  expect_identical(refusal$source, "prior_par2_beta[1,2]")
  # the diagonal precision 1 / pow(s, 2) of an expression scale is positive on
  # its domain (development 14e9cbfb fitted the explicit request; be444773
  # gave it an atom at zero and refused it)
  expression_scale <- list(beta = prior("mnormal", list(0, expression(s), 3)), s = prior("gamma", list(2, 2)))
  explicit <- .mean_multiplier_fit(expression_scale, "mean_centered", multiplier = "prior_par2_beta[1,1]")
  default <- .mean_multiplier_fit(expression_scale, multiplier = "prior_par2_beta[1,1]")
  expect_s3_class(explicit, "BayesTools_fit")
  expect_s3_class(default, "BayesTools_fit")
  expect_identical(.mean_multiplier_resolution(default),
                   c(requested = "mean_centered", resolved = "mean_centered", reason = .mean_default_reason))
  expect_identical(attr(default, "model_syntax"), attr(explicit, "model_syntax"))
})
