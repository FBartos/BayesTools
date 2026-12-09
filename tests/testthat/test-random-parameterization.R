skip_if_not_test_profile("unit")

.parameterization_sd_prior <- function(){

  prior(
    "normal",
    list(mean = 0, sd = 1),
    truncation = list(lower = 0, upper = Inf)
  )
}

.parameterization_compile <- function(parameterization, data,
                                      formula = ~ 1 + random(
                                        1 | study,
                                        name = "study",
                                        covariance = "diag"
                                      ),
                                      sd = .parameterization_sd_prior()){

  JAGS_formula(
    formula = formula,
    parameter = "mu",
    data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      study = random_block(
        sd = sd,
        parameterization = parameterization
      )
    )
  )
}

test_that("random-effect parameterization validates public values", {

  # the top-level default declares no parameterization: "noncentered"
  # without a sampler policy (test-JAGS-sampler-policy.R)
  expect_null(prior_random()$parameterization)
  expect_identical(
    prior_random(parameterization = "noncentered")$parameterization,
    "noncentered"
  )
  expect_identical(
    prior_random(parameterization = "centered")$parameterization,
    "centered"
  )
  expect_identical(
    prior_random(parameterization = "auto")$parameterization,
    "auto"
  )
  expect_null(random_block()$parameterization)
  expect_identical(
    random_block(parameterization = "centered")$parameterization,
    "centered"
  )

  expect_null(prior_random(parameterization = NULL)$parameterization)
  expect_error(
    prior_random(parameterization = "adaptive"),
    "parameterization"
  )
  expect_error(
    prior_random(parameterization = c("centered", "auto")),
    "parameterization"
  )
  expect_error(
    random_block(parameterization = NA_character_),
    "parameterization"
  )
})

test_that("block parameterization inherits and overrides top-level policy", {

  specification <- prior_random(
    parameterization = "auto",
    study = random_block(parameterization = "centered"),
    site = random_block()
  )

  expect_identical(
    .bt_random_prior_for_block(specification, "study")$parameterization,
    "centered"
  )
  expect_identical(
    .bt_random_prior_for_block(specification, "site")$parameterization,
    "auto"
  )
  expect_identical(
    .bt_random_prior_for_block(specification, "unlisted")$parameterization,
    "auto"
  )
  expect_identical(specification$parameterization, "auto")
  expect_null(specification$blocks$site$parameterization)
})

test_that("block SD overrides replace SDs inherited through the other slot", {

  data <- data.frame(
    g = factor(rep(1:5, each = 4L)),
    h = factor(rep(1:4, 5L))
  )
  top_sd   <- .parameterization_sd_prior()
  block_sd <- prior("gamma", list(2, 2))
  sd_distributions <- function(specification){
    result <- JAGS_formula(
      formula = ~ 1 + (1 | g) + (1 | h),
      parameter = "mu",
      data = data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = specification
    )
    terms <- result$formula_design$random_effects
    stats::setNames(
      vapply(terms, function(term){
        result$prior_list[[term$sd_parameter_names[[1L]]]]$distribution
      }, character(1)),
      vapply(terms, `[[`, character(1), "block_name")
    )
  }

  covariance_override <- prior_random(
    sd = top_sd,
    g = random_block(covariance = random_covariance(sd = block_sd))
  )
  resolved <- .bt_random_prior_for_block(covariance_override, "g")
  expect_null(resolved$sd)
  expect_identical(resolved$covariance$sd, block_sd)
  expect_identical(
    sd_distributions(covariance_override),
    c(g = "gamma", h = "normal")
  )

  sd_override <- prior_random(
    covariance = random_covariance(sd = block_sd),
    g = random_block(sd = top_sd)
  )
  resolved <- .bt_random_prior_for_block(sd_override, "g")
  expect_identical(resolved$sd, top_sd)
  expect_null(resolved$covariance$sd)
  expect_identical(
    sd_distributions(sd_override),
    c(g = "normal", h = "gamma")
  )

  expect_error(
    sd_distributions(prior_random(
      sd = top_sd,
      g = random_block(sd = top_sd, covariance = random_covariance(sd = block_sd))
    )),
    "SD prior was supplied both",
    fixed = TRUE
  )
})

test_that("a block controlled by an SD source has no SD prior and prints none", {

  tau <- random_sd_source("tau")
  top_sd <- prior("gamma", list(1, 1))
  resolved_block <- function(specification){
    .bt_random_prior_for_block(specification, "study")
  }

  # `block$sd` must not partially match `sd_source`, with or without a
  # top-level default SD.
  without_default <- prior_random(study = random_block(sd_source = tau))
  with_default <- prior_random(sd = top_sd, study = random_block(sd_source = tau))
  for(specification in list(without_default, with_default)){
    block <- resolved_block(specification)
    expect_null(block$sd)
    expect_null(block[["sd", exact = TRUE]])
    expect_identical(block$sd_source, tau)
    expect_identical(.bt_random_prior_terms_to_prior_list(block, "intercept"), list())
    expect_identical(
      .bt_random_prior_terms_to_prior_list(block, c("intercept", "x"), homogeneous_sd = TRUE),
      list()
    )
  }
  expect_identical(
    print(without_default, silent = TRUE),
    c("block: study", "  sigma = tau")
  )
  expect_identical(
    print(with_default, silent = TRUE),
    c("defaults", "  sigma ~ Gamma(1, 1)", "block: study", "  sigma = tau")
  )

  # A block without any SD still refuses, and an own SD still overrides the default.
  expect_error(
    .bt_random_prior_terms_to_prior_list(resolved_block(prior_random()), "intercept"),
    "Random-effect SD prior is missing",
    fixed = TRUE
  )
  own_sd <- prior("normal", list(0, 1), truncation = list(0, Inf))
  own <- .bt_random_prior_terms_to_prior_list(
    resolved_block(prior_random(sd = top_sd, study = random_block(sd = own_sd))),
    "intercept"
  )
  expect_identical(own, list(intercept = own_sd))
})

test_that("supplied block covariance replaces the shared object with constructor defaults", {
  sd <- prior("gamma", list(2, 2))
  local_cor <- prior("normal", list(0, .5))
  shared_covariance <- random_covariance(cor = prior("normal", list(0, 1)), cor_scale = "logit")
  data <- data.frame(g = factor(rep(c("a", "b"), each = 3)), index = factor(rep(1:3, 2)))
  compile <- function(specification){
    JAGS_formula(~ cs(index | g), "mu", data,
      list(intercept = prior("point", list(0))), prior_random = specification)
  }
  for(local in list(random_block(cor = local_cor),
                   random_block(covariance = random_covariance(cor = local_cor)))){
    specification <- prior_random(sd = sd, covariance = shared_covariance, g = local)
    block <- .bt_random_prior_for_block(specification, "g")
    expect_identical(block$covariance$cor_scale, "fisher_z")
    expect_identical(attr(block$covariance, "explicit_fields"), "cor")
    expect_false(.bt_random_block_has_inherited_correlation(block))
    result <- compile(specification)
    expect_true("mu__xREx__g_rho_z" %in% names(result$prior_list))
    expect_match(result$formula_syntax, "tanh(mu__xREx__g_rho_z)", fixed = TRUE)
    expect_true("  cor_scale: fisher_z" %in% print(specification, silent = TRUE))
  }
  for(covariance in list(random_covariance(), random_covariance(structure = "CS"),
                         random_covariance(sd = sd), random_covariance(cor_scale = "cor"))){
    specification <- prior_random(sd = sd, covariance = shared_covariance,
      g = random_block(covariance = covariance))
    block <- .bt_random_prior_for_block(specification, "g")
    expect_identical(block$covariance, covariance)
    expect_false(.bt_random_block_has_inherited_correlation(block))
    result <- compile(specification)
    rho <- result$prior_list$mu__xREx__g_rho
    expect_identical(rho$distribution, "uniform")
    expect_equal(rho$parameters, list(a = -.5, b = 1))
    expect_false(grepl("rho_z", result$formula_syntax, fixed = TRUE))
  }
  missing <- prior_random(sd = sd, covariance = shared_covariance, g = random_block())
  inherited <- .bt_random_prior_for_block(missing, "g")
  expect_identical(inherited$covariance$cor_scale, "logit")
  expect_true(.bt_random_block_has_inherited_correlation(inherited))
  expect_true("mu__xREx__g_rho_logit" %in% names(compile(missing)$prior_list))
  expect_true(any(grepl("(when the formula block has a correlation parameter)",
    print(missing, silent = TRUE), fixed = TRUE)))
  for(scale in c("fisher_z", "logit")){
    expect_error(compile(prior_random(sd = sd, covariance = shared_covariance,
      g = random_block(covariance = random_covariance(cor_scale = scale)))),
      "requires an explicit", fixed = TRUE)
  }
  explicit <- prior_random(sd = sd, covariance = shared_covariance,
    g = random_block(covariance = random_covariance(cor = local_cor, cor_scale = "logit")))
  expect_true("mu__xREx__g_rho_logit" %in% names(compile(explicit)$prior_list))
  doubled <- prior_random(sd = sd, covariance = random_covariance(sd = prior("point", list(2))),
    g = random_block(cor = local_cor))
  expect_identical(.bt_random_prior_for_block(doubled, "g")$sd, sd)
  expect_null(.bt_random_prior_for_block(doubled, "g")$covariance$sd)
  # the block's own SD is compiled; the shared covariance SD it replaces is not
  compiled <- compile(doubled)
  sd_priors <- Filter(function(p) identical(p$distribution, "gamma"),
                      compiled$prior_list)
  expect_length(sd_priors, 1L)
  expect_identical(sd_priors[[1L]]$parameters, sd$parameters)
  expect_false(any(vapply(compiled$prior_list, function(p){
    is.prior.point(p) && identical(p$parameters[["location"]], 2)
  }, logical(1))))
  expect_error(compile(prior_random(sd = sd, covariance = random_covariance(sd = sd))),
    "SD prior was supplied both", fixed = TRUE)
  expect_error(compile(prior_random(covariance = random_covariance(sd = sd),
    g = random_block(cor = local_cor))), "Random-effect SD prior is missing.", fixed = TRUE)
  malformed <- missing
  malformed$blocks$g$covariance <- list(cor = local_cor)
  expect_error(.bt_random_prior_for_block(malformed, "g"),
    "'covariance' must be created with random_covariance().", fixed = TRUE)
})

test_that("multivariate SD laws refuse before constructor and late compiler mutation", {
  for(distribution in c("mnormal", "mt")){
    parameters <- if(distribution == "mnormal") list(mean = 0, sd = 1) else
      list(location = 0, scale = 1, df = 5)
    for(contrast in c("meandif", "orthonormal")){
      sd <- prior_factor(distribution, parameters, contrast = contrast)
      original <- sd
      expect_error(random_block(sd = sd),
        "Unsupported multivariate random-effect SD prior. Use nonnegative scalar SD priors.", fixed = TRUE)
      expect_error(.bt_random_effect_force_nonnegative_prior_component(sd, "'sd'"),
        "Unsupported multivariate random-effect SD prior. Use nonnegative scalar SD priors.", fixed = TRUE)
      expect_identical(sd, original)
    }
  }
  data <- data.frame(g = factor(rep(c("a", "b"), each = 3)), f = factor(rep(letters[1:3], 2)))
  result <- JAGS_formula(~ diag(0 + f | g), "mu", data,
    list(intercept = prior("point", list(0))),
    prior_random = prior_random(g = random_block(sd = prior("gamma", list(2, 2)),
      contrasts = c(f = "orthonormal"))))
  expect_identical(result$formula_design$random_effects[[1]]$n_columns, 2L)
  expect_match(JAGS_add_priors("model{}", result$prior_list), "dgamma", fixed = TRUE)
  expect_silent(random_block(sd = prior("point", list(0))))
  point_vector <- prior("mpoint", list(location = 0, K = 2))
  expect_silent(random_block(sd = point_vector))
  expect_identical(.bt_random_effect_force_nonnegative_prior_component(point_vector, "'sd'"), point_vector)
  vector_slab <- prior_spike_and_slab(prior_factor("mnormal", list(0, 1), contrast = "orthonormal"))
  expect_error(random_block(sd = vector_slab), "Unsupported multivariate random-effect SD prior", fixed = TRUE)
  expect_silent(random_block(sd = prior_mixture(list(prior("gamma", list(2, 2)), prior("point", list(0))))))
})

test_that("top-level correlation priors apply only to correlated blocks", {

  sd_prior <- .parameterization_sd_prior()
  lkj <- prior_lkj(eta = 2)
  rho <- prior("normal", list(0, 0.5))

  inherited <- .bt_random_prior_for_block(
    prior_random(sd = sd_prior, cor = lkj),
    "g1"
  )
  expect_true(.bt_random_block_has_inherited_correlation(inherited))
  for(case in list(list("us", 1L), list("diag", 3L), list("id", 2L))){
    resolved <- .bt_random_block_resolve_correlation(
      inherited, case[[1L]], case[[2L]]
    )
    expect_null(resolved$covariance$cor, info = case[[1L]])
    expect_false(.bt_random_block_has_inherited_correlation(resolved))
    expect_silent(.bt_validate_random_block_for_structure(
      resolved, case[[1L]], "g1"
    ))
  }
  resolved <- .bt_random_block_resolve_correlation(inherited, "us", 2L)
  expect_identical(resolved$covariance$cor, lkj)
  expect_false(.bt_random_block_has_inherited_correlation(resolved))
  expect_error(
    .bt_random_block_resolve_correlation(inherited, "cs", 3L, "g2"),
    "random-effect block 'g2' supplies an LKJ correlation prior, but structure 'cs' uses a scalar correlation prior",
    fixed = TRUE
  )

  scalar <- .bt_random_prior_for_block(
    prior_random(sd = sd_prior, cor = rho),
    "g1"
  )
  expect_silent(.bt_validate_random_block_for_structure(scalar, "us", "g1"))
  expect_null(.bt_random_block_resolve_correlation(scalar, "us", 1L)$covariance$cor)
  expect_null(.bt_random_block_resolve_correlation(scalar, "cs", 1L)$covariance$cor)
  expect_identical(
    .bt_random_block_resolve_correlation(scalar, "cs", 3L)$covariance$cor,
    rho
  )
  expect_error(
    .bt_random_block_resolve_correlation(scalar, "us", 2L, "g1"),
    "random-effect block 'g1' supplies a scalar correlation prior, but structure 'us' uses an LKJ correlation prior",
    fixed = TRUE
  )

  # A block-explicit correlation prior is not a default and is kept, so it is
  # still rejected where the block has no correlation parameter.
  explicit <- .bt_random_prior_for_block(
    prior_random(sd = sd_prior, g1 = random_block(cor = lkj)),
    "g1"
  )
  expect_false(.bt_random_block_has_inherited_correlation(explicit))
  expect_identical(
    .bt_random_block_resolve_correlation(explicit, "us", 1L)$covariance$cor,
    lkj
  )
  expect_error(
    .bt_validate_random_block_for_structure(explicit, "diag", "g1"),
    "structure 'diag' has no correlation parameter",
    fixed = TRUE
  )
})

test_that("block overrides can remove an inherited correlation prior", {

  set.seed(1)
  data <- data.frame(
    g1 = factor(rep(1:5, each = 6L)),
    g2 = factor(rep(1:6, 5L)),
    t  = factor(rep(1:3, 10L)),
    x  = stats::rnorm(30L)
  )
  sd_prior <- .parameterization_sd_prior()
  compile <- function(formula, specification){
    JAGS_formula(
      formula = formula,
      parameter = "mu",
      data = data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = specification
    )
  }
  cleared <- prior_random(
    sd = sd_prior,
    cor = prior_lkj(eta = 2),
    g1 = random_block(covariance = random_covariance(cor = NULL))
  )
  expect_null(.bt_random_prior_for_block(cleared, "g1")$covariance$cor)
  # The parent-resolved print lists no correlation prior for the block.
  expect_identical(
    utils::tail(utils::capture.output(print(cleared)), 2L),
    c("block: g1", "  sigma ~ Normal(0, 1)[0, Inf]")
  )
  expect_identical(
    utils::capture.output(print(random_block(covariance = random_covariance(cor = NULL)))),
    c("block", "  cor: structure default")
  )
  result <- compile(~ 1 + (1 | g1) + (1 + x | g2), cleared)
  terms <- result$formula_design$random_effects
  names(terms) <- vapply(terms, `[[`, character(1), "block_name")
  expect_null(terms$g1$correlation)
  expect_identical(terms$g2$correlation$eta, 2)

  # A top-level cor is not applied to a diag() block.
  result <- compile(
    ~ 1 + diag(1 | g1) + (1 + x | g2),
    prior_random(sd = sd_prior, cor = prior_lkj(eta = 2))
  )
  terms <- result$formula_design$random_effects
  names(terms) <- vapply(terms, `[[`, character(1), "block_name")
  expect_null(terms$g1$correlation)
  expect_identical(terms$g2$correlation$eta, 2)

  # Removing the inherited scalar prior also removes its inherited scale, so
  # the structure default (uniform on the raw correlation) applies.
  result <- compile(
    ~ 1 + cs(t | g2),
    prior_random(
      sd = sd_prior,
      covariance = random_covariance(
        cor = prior("normal", list(0, 0.5)),
        cor_scale = "logit"
      ),
      g2 = random_block(covariance = random_covariance(cor = NULL))
    )
  )
  rho_priors <- result$prior_list[grepl("_rho", names(result$prior_list))]
  expect_identical(names(rho_priors), "mu__xREx__g2_rho")
  expect_identical(rho_priors[[1L]]$distribution, "uniform")
})

test_that("mutated random parameterization metadata are rejected", {

  malformed <- prior_random(study = random_block())
  malformed$parameterization <- "adaptive"
  expect_error(.bt_check_prior_random(malformed), "parameterization")

  malformed <- prior_random(study = random_block())
  malformed$blocks$study$parameterization <- "adaptive"
  expect_error(.bt_check_prior_random(malformed), "parameterization")
})

test_that("random parameterization printing omits only the default", {

  expect_equal(
    utils::capture.output(print(prior_random())),
    "no random-effect priors specified"
  )
  expect_equal(
    utils::capture.output(print(prior_random(parameterization = "auto"))),
    c("settings", "  parameterization: auto")
  )
  expect_equal(
    utils::capture.output(print(random_block(parameterization = "centered"))),
    c("block", "  parameterization: centered")
  )

  specification <- prior_random(
    parameterization = "centered",
    study = random_block(parameterization = "noncentered")
  )
  expect_equal(utils::capture.output(print(specification)), c(
    "block: study",
    "  parameterization: noncentered",
    "settings",
    "  parameterization: centered"
  ))
})

test_that("centered and noncentered compilers preserve the same public scale", {

  data <- data.frame(
    study = factor(rep(c("a", "b"), each = 5L))
  )
  noncentered <- .parameterization_compile("noncentered", data)
  centered    <- .parameterization_compile("centered", data)
  noncentered_term <- noncentered$formula_design$random_effects[[1L]]
  centered_term    <- centered$formula_design$random_effects[[1L]]

  expect_identical(noncentered_term$parameterization_resolved, "noncentered")
  expect_identical(centered_term$parameterization_resolved, "centered")
  expect_equal(noncentered_term$sd_parameter_names,
               centered_term$sd_parameter_names)
  expect_equal(names(noncentered$prior_list), names(centered$prior_list))
  expect_match(
    noncentered$formula_syntax,
    "mu__xREx__study_xRE_Zx[i,j] ~ dnorm(0, 1)",
    fixed = TRUE
  )
  expect_match(
    centered$formula_syntax,
    "mu__xREx__study_xRE_COEFx[g,i] ~ dnorm",
    fixed = TRUE
  )
  expect_match(
    centered$formula_syntax,
    "mu__xREx__study_xRE_Zx[g,i] <- mu__xREx__study_xRE_COEFx[g,i] /",
    fixed = TRUE
  )
})

test_that("auto parameterization uses deterministic design diagnostics", {

  informative <- data.frame(
    study = factor(rep(c("a", "b"), each = 5L))
  )
  weak <- data.frame(
    study = factor(rep(c("a", "b"), each = 4L))
  )
  informative_result <- .parameterization_compile("auto", informative)
  weak_result        <- .parameterization_compile("auto", weak)
  informative_term <- informative_result$formula_design$random_effects[[1L]]
  weak_term        <- weak_result$formula_design$random_effects[[1L]]

  expect_identical(informative_term$parameterization_resolved, "centered")
  expect_identical(
    informative_term$parameterization_policy,
    BayesTools:::.bt_random_effect_auto_parameterization_policy()
  )
  expect_match(
    informative_term$parameterization_reason,
    "replication and conditioning"
  )
  expect_identical(weak_term$parameterization_resolved, "noncentered")
  expect_identical(
    weak_term$parameterization_policy,
    BayesTools:::.bt_random_effect_auto_parameterization_policy()
  )
  expect_identical(
    weak_term$parameterization_reason,
    "insufficient within-group information"
  )

  rank_deficient <- cbind(1, 1)
  expect_false(BayesTools:::.bt_random_effect_auto_centered_design(
    model_matrix = rank_deficient,
    group_map = rep(1L, nrow(rank_deficient))
  )$ok)

  unused_level <- data.frame(
    study = factor(rep(c("a", "b"), each = 5L), levels = c("a", "b", "c"))
  )
  unused_result <- .parameterization_compile("auto", unused_level)
  unused_term   <- unused_result$formula_design$random_effects[[1L]]
  expect_identical(unused_term$parameterization_resolved, "noncentered")
  expect_identical(
    unused_term$parameterization_reason,
    "one or more grouping levels are unobserved"
  )

  overflow_safe <- BayesTools:::.bt_random_effect_auto_centered_design(
    model_matrix = matrix(1e200, nrow = 5L, ncol = 1L),
    group_map = rep(1L, 5L)
  )
  expect_true(overflow_safe$ok)
})

test_that("centered parameterization rejects degenerate scale contracts", {

  data <- data.frame(study = factor(rep(c("a", "b"), each = 5L)))
  expect_error(
    .parameterization_compile(
      "centered",
      data,
      sd = prior("point", list(location = 0))
    ),
    "atom at zero",
    fixed = TRUE
  )

  block <- random_block(
    sd = .parameterization_sd_prior(),
    parameterization = "centered"
  )
  gated_binding <- BayesTools:::.bt_random_sd_binding(
    source = BayesTools:::.bt_prior_owned_sd_source("sd"),
    application = "block",
    factors = list(BayesTools:::.bt_random_variance_allocation_factor(
      weight_name = "allocation_weight",
      index = 1L,
      scale = "total_variance",
      n_targets = 2L,
      inclusion_name = "include_study"
    ))
  )
  eligibility <- BayesTools:::.bt_random_effect_centered_eligibility(
    block_prior = block,
    prior_list = list(sd = .parameterization_sd_prior()),
    sd_binding = gated_binding,
    row_indexed_external_sd = FALSE
  )
  expect_false(eligibility$ok)
  expect_identical(eligibility$reason, "variance-allocation inclusion gate")

  block$sd_source <- list(name = "external_sd")
  eligibility <- BayesTools:::.bt_random_effect_centered_eligibility(
    block_prior = block,
    prior_list = list(),
    sd_binding = NULL,
    row_indexed_external_sd = FALSE
  )
  expect_false(eligibility$ok)
  expect_match(eligibility$reason, "external SD source", fixed = TRUE)

  expect_true(BayesTools:::.bt_random_effect_prior_has_zero_atom(
    prior_spike_and_slab(.parameterization_sd_prior())
  ))
  expect_true(BayesTools:::.bt_random_effect_prior_has_zero_atom(
    prior_ordered(
      .parameterization_sd_prior(),
      allocation = c(1, 0)
    )
  ))

  external_block <- random_block(
    sd_source = random_sd_source("tau"),
    parameterization = "centered"
  )
  expect_error(
    JAGS_formula(
      formula = ~ 1 + diag(1 | study),
      parameter = "mu",
      data = data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(study = external_block)
    ),
    "external SD source",
    fixed = TRUE
  )
})

test_that("centered eligibility includes structure-specific compiler contracts", {

  # Five groups with six replicates of four time indicators: the design
  # diagnostics alone favor centering.
  n_groups <- 5L
  car_matrix <- do.call(rbind, rep(list(diag(4L)[rep(1:4, times = 6L), ]), n_groups))
  car_groups <- rep(seq_len(n_groups), each = 24L)
  slope_matrix <- cbind(1, rep(c(-1, 1), length.out = 24L))
  slope_groups <- rep(1:3, each = 8L)
  resolve <- function(parameterization, prior_list, structure,
                      group_covariance = NULL, model_matrix = car_matrix,
                      group_map = car_groups){
    .bt_random_effect_resolve_parameterization(
      block_prior = random_block(parameterization = parameterization),
      prior_list = prior_list,
      sd_binding = NULL,
      row_indexed_external_sd = FALSE,
      model_matrix = model_matrix,
      group_map = group_map,
      compile_mode = "sampled",
      block_name = "id",
      structure = structure,
      group_covariance = group_covariance
    )
  }
  # The reasons mirror the centered CAR compiler checks of the SD support.
  zero_reason <- paste0(
    "centered CAR SD prior has an unrepresentable initial JAGS precision ",
    "at the lower centered SD support 0e+00; its support must be bounded ",
    "away from zero and infinity"
  )
  unbounded <- list(
    half_normal = list(sd = .parameterization_sd_prior()),
    gamma = list(sd = prior("gamma", list(2, 2))),
    tiny_point = list(sd = prior("point", list(location = 1e-200))),
    allocation = list()
  )
  car_reasons <- list(
    half_normal = zero_reason,
    gamma = zero_reason,
    tiny_point = paste0(
      "centered CAR SD prior has an unrepresentable initial JAGS precision ",
      "at the lower centered SD support ",
      format(1e-200, digits = 17, scientific = TRUE),
      "; its support must be bounded away from zero and infinity"
    ),
    allocation = paste0(
      "centered CAR requires one prior-owned block SD prior, which a ",
      "variance allocation does not provide"
    )
  )
  for(case in names(unbounded)){
    auto <- resolve("auto", unbounded[[case]], "car")
    expect_identical(auto$resolved, "noncentered", info = case)
    expect_identical(auto$reason, car_reasons[[case]], info = case)
    expect_error(
      resolve("centered", unbounded[[case]], "car"),
      paste0(
        "Centered parameterization is not available for random-effect ",
        "block 'id': ", car_reasons[[case]], "."
      ),
      fixed = TRUE
    )
  }
  bounded <- list(sd = prior("uniform", list(0.1, 2)))
  expect_identical(resolve("auto", bounded, "car")$resolved, "centered")
  expect_identical(resolve("centered", bounded, "car")$resolved, "centered")
  expect_identical(
    resolve("centered", list(sd = prior("point", list(location = 1))), "car")$resolved,
    "centered"
  )
  expect_identical(
    resolve("auto", unbounded$half_normal, "cs")$resolved,
    "centered"
  )

  kernel <- random_group_covariance(
    matrix(c(1, .2, .1, .2, 1, .15, .1, .15, 1), 3L, 3L,
           dimnames = rep(list(c("s1", "s2", "s3")), 2L))
  )
  covariance_reason <- paste0(
    "known group covariance with multiple random-effect columns requires ",
    "the exact noncentered parameterization"
  )
  auto <- resolve("auto", unbounded$half_normal, "us", kernel,
                  slope_matrix, slope_groups)
  expect_identical(auto$resolved, "noncentered")
  expect_identical(auto$reason, covariance_reason)
  expect_error(
    resolve("centered", unbounded$half_normal, "us", kernel,
            slope_matrix, slope_groups),
    covariance_reason,
    fixed = TRUE
  )
  expect_identical(
    resolve("auto", unbounded$half_normal, "us", NULL,
            slope_matrix, slope_groups)$resolved,
    "centered"
  )
  expect_identical(
    resolve("auto", unbounded$half_normal, "us", kernel,
            slope_matrix[, 1L, drop = FALSE], slope_groups)$resolved,
    "centered"
  )
})

test_that("centered scalar structures materialize covariance only internally", {

  data <- data.frame(
    study = factor(rep(c("a", "b"), each = 3L)),
    index = factor(rep(c("i1", "i2", "i3"), 2L)),
    time = rep(c(0, 0.5, 2), 2L)
  )
  formulas <- list(
    cs = ~ 1 + cs(index | study),
    hcs = ~ 1 + hcs(index | study),
    ar1 = ~ 1 + ar1(index | study),
    har = ~ 1 + har(index | study),
    car = ~ 1 + car(time | study)
  )

  for(structure in names(formulas)){
    result <- JAGS_formula(
      formula = formulas[[structure]],
      parameter = "mu",
      data = data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(
        study = random_block(
          sd = if(identical(structure, "car")){
            prior("point", list(location = 1))
          }else{
            .parameterization_sd_prior()
          },
          cor = prior("normal", list(0, 0.5)),
          monitor = random_monitor(correlation = FALSE),
          parameterization = "centered"
        )
      )
    )
    term <- result$formula_design$random_effects[[1L]]

    expect_identical(term$parameterization_resolved, "centered",
                     info = structure)
    if(identical(structure, "car")){
      expect_false(grepl("~ dmnorm.vcov", result$formula_syntax, fixed = TRUE),
                   info = structure)
      expect_false(grepl("_xRE_COVx", result$formula_syntax, fixed = TRUE),
                   info = structure)
      expect_false(grepl("_xRE_CORx_R", result$formula_syntax, fixed = TRUE),
                   info = structure)
      expect_match(
        result$formula_syntax,
        paste0(
          "mu__xREx__study_xRE_CAR_INNOV_VARx[2] <- ",
          "pexp(-2 * mu__xREx__study_xRE_CAR_LOG_PHIX[2], 1)"
        ),
        fixed = TRUE,
        info = structure
      )
      expect_match(
        result$formula_syntax,
        paste0(
          "mu__xREx__study_xRE_COEFx[g,i] ~ dnorm(",
          "mu__xREx__study_xRE_STDx[i] * ",
          "mu__xREx__study_xRE_CAR_PHIX[i]"
        ),
        fixed = TRUE,
        info = structure
      )
      expect_false(
        grepl(
          "pow(mu__xREx__study_rho",
          result$formula_syntax,
          fixed = TRUE
        ),
        info = structure
      )
    }else{
      expect_match(result$formula_syntax, "~ dmnorm.vcov", fixed = TRUE,
                   info = structure)
    }
    expect_false(any(grepl("_xRE_CORx_L", result$add_parameters, fixed = TRUE)),
                 info = structure)
    expect_false(any(grepl("_xRE_CORx_R", result$add_parameters, fixed = TRUE)),
                 info = structure)
    expect_true(term$correlation$rho_name %in% result$add_parameters,
                info = structure)
  }
})

test_that("marginalized random effects record backend-independent resolution", {

  block <- random_block(parameterization = "centered")
  resolved <- BayesTools:::.bt_random_effect_resolve_parameterization(
    block_prior = block,
    prior_list = list(),
    sd_binding = NULL,
    row_indexed_external_sd = FALSE,
    model_matrix = matrix(1, nrow = 2L),
    group_map = c(1L, 2L),
    compile_mode = "marginalized",
    block_name = "study"
  )

  expect_identical(resolved$requested, "centered")
  expect_identical(resolved$resolved, "marginalized")
})

test_that("random-effect SD priors must have nonnegative support", {

  expect_error(
    prior_random(sd = prior("normal", list(0, 1))),
    "The 'sd' prior must have nonnegative support.",
    fixed = TRUE
  )
  expect_error(
    prior_random(sd = prior("normal", list(0, 1),
                            truncation = list(-1, Inf))),
    "The 'sd' prior must have nonnegative support.",
    fixed = TRUE
  )
  expect_error(
    random_block(sd = prior("cauchy", list(0, 1))),
    "The 'sd' prior must have nonnegative support.",
    fixed = TRUE
  )
  expect_error(
    random_covariance(sd = prior("normal", list(0, 1))),
    "The 'sd' prior must have nonnegative support.",
    fixed = TRUE
  )
  expect_error(
    prior_random(sd = prior("point", list(location = -1))),
    "The 'sd' prior must have nonnegative support.",
    fixed = TRUE
  )
  # A component of a mixture is checked like any other SD prior.
  expect_error(
    prior_random(sd = prior_spike_and_slab(
      prior_parameter = prior("normal", list(0, 1)),
      prior_inclusion = prior("beta", list(1, 1))
    )),
    "The 'sd' prior must have nonnegative support.",
    fixed = TRUE
  )

  # Families whose support is already nonnegative are accepted unchanged.
  expect_s3_class(
    prior_random(sd = prior("normal", list(0, 1),
                            truncation = list(0, Inf))),
    "prior_random"
  )
  expect_s3_class(prior_random(sd = prior("lognormal", list(0, 1))),
                  "prior_random")
  expect_s3_class(prior_random(sd = prior("invgamma", list(2, 1))),
                  "prior_random")
  expect_s3_class(prior_random(sd = prior("point", list(location = 0))),
                  "prior_random")
})

test_that("term-specific SD overrides are validated at construction", {

  # A bare prior and random_block(sd = ...) are equivalent term overrides;
  # both must be rejected before the backend could silently truncate them.
  expect_error(
    random_block(terms = list(intercept = prior("normal", list(0, 1)))),
    "The 'sd' prior must have nonnegative support.",
    fixed = TRUE
  )
  expect_error(
    random_block(terms = list(
      intercept = random_block(sd = prior("normal", list(0, 1)))
    )),
    "The 'sd' prior must have nonnegative support.",
    fixed = TRUE
  )
  expect_error(
    prior_random(study = random_block(terms = list(
      x = prior_mixture(list(prior("point", list(-1)), prior("gamma", list(2, 2))))
    ))),
    "The 'sd' prior must have nonnegative support.",
    fixed = TRUE
  )
  expect_s3_class(
    random_block(terms = list(
      intercept = .parameterization_sd_prior(),
      x = prior("gamma", list(2, 2))
    )),
    "random_block"
  )
})

test_that("term-specific SD overrides can cover every SD of a block without 'sd'", {

  set.seed(1)
  data <- data.frame(
    g = factor(rep(1:6, each = 4L)),
    t = factor(rep(1:4, 6L)),
    x = stats::rnorm(24L)
  )
  sd_prior <- .parameterization_sd_prior()
  slab_prior <- prior_spike_and_slab(prior_parameter = sd_prior)
  compile <- function(block, formula = ~ x + (1 + x | g),
                      prior_list = list(intercept = prior("normal", list(0, 1)),
                                        x = prior("normal", list(0, 1)))){
    JAGS_formula(formula, "mu", data, prior_list,
      prior_random = prior_random(g = block))
  }

  # Full coverage resolves to the same JAGS priors as 'sd' plus the overrides.
  covered <- compile(random_block(
    cor = prior_lkj(eta = 1),
    terms = list(intercept = sd_prior, x = slab_prior)
  ))
  with_sd <- compile(random_block(
    sd = sd_prior,
    cor = prior_lkj(eta = 1),
    terms = list(x = slab_prior)
  ))
  expect_identical(covered$prior_list, with_sd$prior_list)
  expect_identical(covered$formula_syntax, with_sd$formula_syntax)
  expect_true(is.prior.spike_and_slab(covered$prior_list$mu__xREx__g_x))

  # A per-level SD structure is covered by its index term.
  for(structure in c("hcs", "har")){
    formula <- stats::as.formula(paste0("~ 1 + ", structure, "(t | g)"))
    intercept_only <- list(intercept = prior("normal", list(0, 1)))
    covered <- compile(random_block(terms = list(t = sd_prior)),
      formula = formula, prior_list = intercept_only)
    with_sd <- compile(random_block(sd = sd_prior),
      formula = formula, prior_list = intercept_only)
    expect_identical(covered$prior_list, with_sd$prior_list)
    expect_identical(covered$formula_syntax, with_sd$formula_syntax)
  }

  # Uncovered terms are named; unknown names and shared-SD blocks refuse as before.
  expect_error(
    compile(random_block(cor = prior_lkj(eta = 1), terms = list(intercept = sd_prior))),
    "Random-effect SD prior is missing for term(s) 'x' in block 'g'. Supply 'sd' or cover them in 'terms'.",
    fixed = TRUE
  )
  expect_error(
    compile(random_block(terms = list(intercept = sd_prior, z = sd_prior))),
    "Unknown random-effect term override(s): z.",
    fixed = TRUE
  )
  expect_error(
    compile(random_block(terms = list(intercept = sd_prior)),
      formula = ~ 1 + cs(t | g),
      prior_list = list(intercept = prior("normal", list(0, 1)))),
    "Random-effect SD prior is missing. Supply 'sd' in prior_random() or random_block().",
    fixed = TRUE
  )
})

test_that("compiled blocks apply inherited correlation priors by dimension", {

  set.seed(1)
  data <- data.frame(
    g1 = factor(rep(1:5, each = 6L)),
    g2 = factor(rep(1:6, 5L)),
    t  = factor(rep(1:3, 10L)),
    x  = stats::rnorm(30L)
  )
  sd_prior <- .parameterization_sd_prior()
  compile <- function(formula, specification){
    JAGS_formula(
      formula = formula,
      parameter = "mu",
      data = data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = specification
    )
  }
  block_terms <- function(result){
    terms <- result$formula_design$random_effects
    names(terms) <- vapply(terms, `[[`, character(1), "block_name")
    terms
  }

  lkj <- compile(
    ~ 1 + (1 | g1) + (1 + x | g2),
    prior_random(sd = sd_prior, cor = prior_lkj(eta = 2))
  )
  expect_null(block_terms(lkj)$g1$correlation)
  expect_identical(block_terms(lkj)$g2$correlation$eta, 2)

  scalar <- compile(
    ~ 1 + (1 | g1) + cs(t | g2),
    prior_random(sd = sd_prior, cor = prior("normal", list(0, 0.5)))
  )
  expect_null(block_terms(scalar)$g1$correlation)
  expect_true("mu__xREx__g2_rho_z" %in% names(scalar$prior_list))

  expect_error(
    compile(
      ~ 1 + (1 | g1) + (1 + x | g2),
      prior_random(sd = sd_prior, g1 = random_block(cor = prior_lkj(eta = 2)))
    ),
    "Single-column random-effect structure 'us' has no correlation parameter",
    fixed = TRUE
  )
  expect_error(
    compile(
      ~ 1 + (1 + x | g1),
      prior_random(sd = sd_prior, cor = prior("normal", list(0, 0.5)))
    ),
    "random-effect block 'g1' supplies a scalar correlation prior, but structure 'us' uses an LKJ correlation prior",
    fixed = TRUE
  )
  expect_error(
    compile(
      ~ 1 + cs(t | g2),
      prior_random(sd = sd_prior, cor = prior_lkj(eta = 2))
    ),
    "random-effect block 'g2' supplies an LKJ correlation prior, but structure 'cs' uses a scalar correlation prior",
    fixed = TRUE
  )
})

test_that("compiled auto parameterization falls back for structure contracts", {

  data <- expand.grid(rep = 1:6, lev = 1:4, g = 1:5)
  data$id   <- factor(paste0("g", data$g))
  data$t    <- c(0, 0.5, 2, 3.7)[data$lev]
  data$site <- factor(paste0("s", data$rep %% 2L))
  compile <- function(formula, specification, data){
    term <- JAGS_formula(
      formula = formula,
      parameter = "mu",
      data = data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = specification
    )$formula_design$random_effects[[1L]]
    c(resolved = term$parameterization_resolved,
      reason = term$parameterization_reason)
  }
  car_reason <- paste0(
    "centered CAR SD prior has an unrepresentable initial JAGS precision ",
    "at the lower centered SD support 0e+00; its support must be bounded ",
    "away from zero and infinity"
  )
  allocation_reason <- paste0(
    "centered CAR requires one prior-owned block SD prior, which a ",
    "variance allocation does not provide"
  )
  car_block <- function(sd, parameterization){
    prior_random(id = random_block(sd = sd, parameterization = parameterization))
  }

  expect_identical(
    compile(~ 1 + car(t | id), car_block(.parameterization_sd_prior(), "auto"), data),
    c(resolved = "noncentered", reason = car_reason)
  )
  expect_error(
    compile(~ 1 + car(t | id), car_block(prior("gamma", list(2, 2)), "centered"), data),
    paste0("Centered parameterization is not available for random-effect block 'id': ",
           car_reason, "."),
    fixed = TRUE
  )
  expect_identical(
    compile(~ 1 + car(t | id), car_block(prior("uniform", list(0.1, 2)), "auto"), data)[["resolved"]],
    "centered"
  )
  allocation <- prior_random(
    allocation = random_variance_allocation(
      name = "a",
      terms = c(id = "id", site = "site"),
      sd = prior("uniform", list(0.1, 2))
    ),
    parameterization = "auto"
  )
  expect_identical(
    compile(~ 1 + car(t | id) + diag(1 | site), allocation, data),
    c(resolved = "noncentered", reason = allocation_reason)
  )

  levels <- c("s1", "s2", "s3")
  kernel <- matrix(c(1, .2, .1, .2, 1.5, .15, .1, .15, 2), 3L, 3L,
                   dimnames = list(levels, levels))
  known <- expand.grid(rep = 1:8, study = levels)
  known$study <- factor(known$study, levels = levels)
  known$x <- rep(c(-1, 1), length.out = nrow(known))
  formula <- random_effects_formula(
    ~ x | study,
    group_covariance = random_group_covariance(kernel, scale = "none")
  )
  study_block <- function(parameterization){
    prior_random(study = random_block(
      sd = .parameterization_sd_prior(),
      parameterization = parameterization
    ))
  }
  covariance_reason <- paste0(
    "known group covariance with multiple random-effect columns requires ",
    "the exact noncentered parameterization"
  )
  expect_identical(
    compile(formula, study_block("auto"), known),
    c(resolved = "noncentered", reason = covariance_reason)
  )
  expect_error(
    compile(formula, study_block("centered"), known),
    covariance_reason,
    fixed = TRUE
  )
})

test_that("random-effect specifications name allocations, contrasts and SDs consistently", {

  # An allocation is printed and reported under its own name, not the name of
  # the list entry that holds it.
  allocation <- random_variance_allocation(
    "bar", terms = c("g1", "g2"), sd = prior("gamma", list(2, 2)),
    weights = prior("dirichlet", list(alpha = c(1, 1)))
  )
  printed <- print(prior_random(allocation = list(foo = allocation)), silent = TRUE)
  expect_true("allocation: bar" %in% printed)
  expect_false(any(grepl("foo", printed, fixed = TRUE)))
  expect_identical(
    BayesTools:::.bt_random_allocation_display_label(list(foo = allocation), 1L),
    "'bar'"
  )

  # The documented `contr.` spellings of every contrast family are accepted.
  expect_identical(
    random_block(contrasts = c(a = "contr.cumulative", b = "contr.cumulative_levels",
                               c = "contr.dummy", d = "dummy"))$contrasts,
    c(a = "contr.ordered_cumulative", b = "contr.ordered_cumulative_levels",
      c = "contr.treatment", d = "contr.treatment")
  )

  # SDs: an expression point, a doubled specification, a gate-only inclusion
  # that is not a list.
  expect_error(
    random_block(sd = prior("point", list(location = expression(tau)))),
    "The 'sd' prior cannot be an expression point",
    fixed = TRUE
  )
  expect_error(
    random_block(sd = prior("gamma", list(2, 2)),
                 covariance = random_covariance(sd = prior("gamma", list(3, 3)))),
    "Random-effect SD prior was supplied both as 'sd' and 'covariance = random_covariance(sd = ...)'.",
    fixed = TRUE
  )
  expect_error(
    random_variance_allocation("a", terms = "g", sd = prior("gamma", list(2, 2)),
                               inclusion = prior("beta", list(1, 1))),
    "'inclusion' must be a named list of scalar probability priors.",
    fixed = TRUE
  )

  # One shared SD cannot take term-specific overrides.
  data <- data.frame(g = factor(rep(c("a", "b"), each = 3)), index = factor(rep(1:3, 2)))
  expect_error(
    JAGS_formula(~ cs(index | g), "mu", data,
      list(intercept = prior("point", list(0))),
      prior_random = prior_random(g = random_block(
        sd = prior("gamma", list(2, 2)),
        terms = list(x = prior("gamma", list(2, 2)))))),
    "Term-specific SD overrides in 'terms' (x) are not available for a covariance structure with one shared SD. Supply a single 'sd'.",
    fixed = TRUE
  )

  # Small LKJ concentrations are not printed as 0.
  expect_identical(print(prior_lkj(eta = 0.001), silent = TRUE), "R ~ LKJ(eta = 0.001)")

  # A negative SD support is rejected at construction; the compiler never
  # corrects it silently.
  expect_error(
    BayesTools:::.bt_random_effect_force_nonnegative_prior_component(
      prior("normal", list(0, 1)), "'sd'"
    ),
    "Random-effect SD prior 'sd' has support below 0.",
    fixed = TRUE
  )

  # An integer truncation equal to the valid range is no truncation.
  expect_no_warning(BayesTools:::.bt_random_effect_bound_scalar_prior(
    prior("normal", list(0, 1), truncation = list(lower = -1L, upper = 1L)),
    lower = -1, upper = 1, label = "AR1 raw correlation prior"
  ))

  # A prior without a truncation list (built by hand or deserialized) is
  # unbounded: it is truncated to the valid range, not an error.
  bare <- prior("normal", list(0, 1))
  bare$truncation <- NULL
  expect_warning(
    bounded <- BayesTools:::.bt_random_effect_bound_scalar_prior(
      bare, lower = -1, upper = 1, label = "AR1 raw correlation prior"
    ),
    "AR1 raw correlation prior was truncated to the valid correlation range.",
    fixed = TRUE
  )
  expect_identical(bounded$truncation, list(lower = -1, upper = 1))
  expect_no_warning(only_lower <- BayesTools:::.bt_random_effect_bound_scalar_prior(
    bare, lower = -Inf, upper = Inf, label = "AR1 raw correlation prior"
  ))
  expect_null(only_lower$truncation)
  half <- prior("normal", list(0, 1))
  half$truncation <- list(lower = 0)
  expect_identical(
    BayesTools:::.bt_random_effect_bound_scalar_prior(
      half, lower = -1, upper = 1, label = "AR1 raw correlation prior", warn = FALSE
    )$truncation,
    list(lower = 0, upper = 1)
  )
})

test_that("a correlation prior restricted to the valid range must keep enough mass", {

  # four compound-symmetry columns admit correlations above -1/3
  data <- data.frame(id = factor(rep(1:3, each = 4)), group = factor(rep(letters[1:4], 3)))
  compile <- function(cor){
    JAGS_formula(~ 1 + cs(group | id), "mu", data, list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(sd = prior("exp", list(1)),
        covariance = random_covariance(cor = cor, cor_scale = "cor")))
  }
  # N(-0.8, 0.05) keeps 5.1e-21 above -1/3
  expect_warning(
    expect_error(compile(prior("normal", list(-.8, .05))),
                 "The truncation [-0.333333333333333, 1] of the 'normal' prior distribution (mean = -0.8, sd = 0.05) keeps 5.13e-21",
                 fixed = TRUE, class = "BayesTools_prior_truncation_mass"),
    "raw correlation prior was truncated to the valid correlation range.", fixed = TRUE)
  # N(-0.3, 0.05) keeps 0.75
  expect_warning(compiled <- compile(prior("normal", list(-.3, .05))),
                 "raw correlation prior was truncated to the valid correlation range.", fixed = TRUE)
  rho <- compiled$prior_list[[grep("_rho$", names(compiled$prior_list))]]
  expect_equal(unlist(rho$truncation), c(lower = -1 / 3, upper = 1))
})

test_that("an expression point cannot exclude a zero atom", {

  has_zero_atom <- BayesTools:::.bt_random_effect_prior_has_zero_atom
  expression_point <- prior("point", list(location = expression(a * 2)))
  expect_true(has_zero_atom(expression_point))
  expect_true(has_zero_atom(prior_mixture(
    list(expression_point, prior("gamma", list(2, 2))), is_null = c(TRUE, FALSE)
  )))
  expect_true(has_zero_atom(prior("point", list(0))))
  expect_false(has_zero_atom(prior("point", list(2))))
  expect_false(has_zero_atom(prior("gamma", list(2, 2))))
})
