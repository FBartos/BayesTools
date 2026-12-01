skip_if_not_test_profile("unit")

# Design-based dilution of the inclusion gates of R-squared budgets
# (R/priors-R2-dilution.R): the configuration table against the independent
# reference of helper-R2-dilution.R (residual Gram determinant ratios via
# lm.fit and pivoted QR, not the package's SVD route), the sampler constants,
# the prior laws and draws, the diagnostics, and the unchanged undiluted path.

.dil_bind <- function(formula, data, budget, priors = list(intercept = prior("normal", list(0, 1))),
                      formula_scale = NULL){
  JAGS_formula(formula, "mu", data, c(priors, list(R2 = budget)), formula_scale = formula_scale)
}
.dil_budget <- function(inclusion = prior("spike", list(0.5)), dilution = 1, total = prior("beta", list(1.5, 2)),
                        terms = NULL, allocation = R2_dirichlet(), ...){
  prior_R2(terms = terms, total = total, allocation = allocation, inclusion = inclusion,
           model = R2_model(sigma = 1, ...), dilution = dilution)
}
.dil_spike <- function(p = 0.5, slab = prior("beta", list(1.5, 2))){
  prior_spike_and_slab(slab, prior_inclusion = prior("spike", list(p)))
}
.dil_table <- function(output) output$prior_list$mu_R2$gates$dilution
# the model matrix and the column blocks of the formula terms, coded by the
# default contrasts of stats::model.matrix() (D does not depend on the coding)
.dil_design <- function(formula, data){
  X <- stats::model.matrix(formula, data)
  assign <- attr(X, "assign")
  labels <- attr(stats::terms(formula), "term.labels")
  list(X = X, intercept = which(assign == 0L),
       columns = lapply(stats::setNames(seq_along(labels), labels), function(i) which(assign == i)))
}
.dil_max_abs <- function(a, b) max(abs(a - b))
# the components and normalized weights of a mixture law
.dil_components <- function(law){
  components <- if(is.prior.mixture(law)) lapply(seq_along(law), function(i) law[[i]]) else list(law)
  weights <- vapply(components, function(component) component$prior_weights, numeric(1))
  list(components = components, weights = weights / sum(weights))
}
.dil_mixture_cdf <- function(law, q){
  parts <- .dil_components(law)
  sum(parts$weights * vapply(parts$components, mcdf, numeric(1), q = q))
}
.dil_beta_mixture_mean <- function(law){
  parts <- .dil_components(law)
  sum(parts$weights * vapply(parts$components, function(component){
    component$parameters$alpha / (component$parameters$alpha + component$parameters$beta)
  }, numeric(1)))
}

test_that("D is the determinant of the selected residual blocks: correlated predictors, factors, interactions", {

  # two scalar predictors and a free intercept: D = 1 - r^2
  d <- R2_oracle_pair(60, 0.6, seed = 11)
  table <- .dil_table(.dil_bind(~ x1 + x2, d, .dil_budget()))
  expect_identical(table$log_D[1:3], c(0, 0, 0))
  expect_lt(abs(exp(table$log_D[[4L]]) - (1 - 0.6^2)), 1e-12)
  design <- .dil_design(~ x1 + x2, d)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 1, pi = c(0.5, 0.5))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
  expect_identical(table$gated, c("x1", "x2"))

  # three predictors with per-term probabilities (a Beta prior is its mean)
  set.seed(12)
  d$x3 <- 0.5 * d$x1 - 0.3 * d$x2 + stats::rnorm(60)
  output <- .dil_bind(~ x1 + x2 + x3, d, .dil_budget(dilution = 2,
    inclusion = list(x1 = prior("spike", list(0.3)), x2 = prior("beta", list(2, 2)), x3 = prior("spike", list(0.7)))))
  design <- .dil_design(~ x1 + x2 + x3, d)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 2, pi = c(0.3, 0.5, 0.7))
  table <- .dil_table(output)
  expect_lt(.dil_max_abs(table$log_D, log(reference$D)), 1e-10)
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)

  # a four-level factor and a covariate: the same law under every contrast
  set.seed(13)
  f <- factor(sample(c("a", "b", "c", "d"), 80, replace = TRUE))
  d <- data.frame(f = f, x = as.numeric(f) + stats::rnorm(80))
  design <- .dil_design(~ f + x, d)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 2, pi = c(0.3, 0.3))
  slabs <- lapply(c("orthonormal", "meandif", "treatment"), function(contrast){
    exp(.dil_table(.dil_bind(~ f + x, d, .dil_budget(prior("spike", list(0.3)), dilution = 2,
                                                     contrast = contrast)))$log_slab)
  })
  expect_lt(max(vapply(slabs, .dil_max_abs, numeric(1), b = reference$slab)), 1e-12)
  table <- .dil_table(.dil_bind(~ f + x, d, .dil_budget(prior("spike", list(0.3)), dilution = 2)))
  expect_identical(table$geometry$blocks$rank, c(3, 1))

  # an interaction: the compiled model-matrix column of x:z is its own block
  set.seed(14)
  d <- data.frame(x = stats::rnorm(50, 1), z = stats::rnorm(50, -0.5))
  d$z <- d$z + 0.4 * d$x
  table <- .dil_table(.dil_bind(~ x + z + x:z, d, .dil_budget()))
  design <- .dil_design(~ x + z + x:z, d)
  expect_identical(table$geometry$blocks$term, c("x", "z", "x:z"))
  expect_lt(.dil_max_abs(design$X[, design$columns[["x:z"]]], d$x * d$z), 1e-12)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 1, pi = rep(0.5, 3))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
})

test_that("mutually orthogonal blocks keep the undiluted law", {

  d <- R2_oracle_pair(60, 0, seed = 21)
  for(inclusion in list(prior("spike", list(0.3)), prior("beta", list(2, 3)))){
    diluted <- .dil_bind(~ x1 + x2, d, .dil_budget(inclusion, dilution = 3, total = .dil_spike(0.4)))$prior_list$mu_R2
    plain <- .dil_bind(~ x1 + x2, d, .dil_budget(inclusion, dilution = 0, total = .dil_spike(0.4)))$prior_list$mu_R2
    grid <- as.matrix(expand.grid(c(FALSE, TRUE), c(FALSE, TRUE)))
    expect_lt(.dil_max_abs(.bt_R2_gate_configuration_probability(diluted$gates, grid),
                           .bt_R2_gate_configuration_probability(plain$gates, grid)), 1e-14)
    expect_lt(.dil_max_abs(.bt_R2_gate_marginals(diluted$gates, diluted$terms)$open,
                           .bt_R2_gate_marginals(plain$gates, plain$terms)$open), 1e-14)
  }
})

test_that("the compulsory design: covariates, ungated terms, intercepts and point priors", {

  set.seed(31)
  d <- R2_oracle_pair(70, 0.5, seed = 31, means = c(1, 2))
  d$c <- 0.6 * d$x1 + stats::rnorm(70)
  d$w <- 0.7 * d$x2 + stats::rnorm(70)

  # a covariate with its own prior is projected out
  table <- .dil_table(.dil_bind(~ x1 + x2 + c, d, .dil_budget(terms = c("x1", "x2")),
                                priors = list(intercept = prior("normal", list(0, 1)), c = prior("normal", list(0, 1)))))
  design <- .dil_design(~ x1 + x2 + c, d)
  reference <- R2_oracle_law(design$X, design$columns[1:2], c(design$intercept, design$columns$c), omega = 1, pi = c(0.5, 0.5))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
  expect_identical(table$geometry$compulsory_terms, "c")
  expect_true(table$geometry$intercept)

  # an ungated term of a budget without a spike is projected out
  table <- .dil_table(.dil_bind(~ x1 + x2 + c, d, .dil_budget(list(x1 = prior("spike", list(0.5)), x2 = prior("spike", list(0.5))))))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
  expect_identical(table$geometry$compulsory_terms, "c")

  # a known nonzero point coefficient contributes no direction (an offset)
  table <- .dil_table(.dil_bind(~ x1 + x2 + w, d, .dil_budget(terms = c("x1", "x2")),
                                priors = list(intercept = prior("normal", list(0, 1)), w = prior("spike", list(0.3)))))
  design <- .dil_design(~ x1 + x2 + w, d)
  reference <- R2_oracle_law(design$X, design$columns[1:2], design$intercept, omega = 1, pi = c(0.5, 0.5))
  projected <- R2_oracle_law(design$X, design$columns[1:2], c(design$intercept, design$columns$w), omega = 1, pi = c(0.5, 0.5))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
  expect_gt(.dil_max_abs(reference$slab, projected$slab), 1e-3)

  # without a free intercept the geometry is uncentered: '0 +' and a point intercept
  design <- .dil_design(~ x1 + x2, d)
  uncentered <- R2_oracle_law(design$X, design$columns, integer(), omega = 1, pi = c(0.5, 0.5))
  centered <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 1, pi = c(0.5, 0.5))
  expect_gt(.dil_max_abs(uncentered$slab, centered$slab), 1e-3)
  no_intercept <- .dil_table(.dil_bind(~ 0 + x1 + x2, d, .dil_budget(), priors = list()))
  point <- .dil_table(.dil_bind(~ x1 + x2, d, .dil_budget(), priors = list(intercept = prior("spike", list(0.5)))))
  expect_lt(.dil_max_abs(exp(no_intercept$log_slab), uncentered$slab), 1e-12)
  expect_lt(.dil_max_abs(exp(point$log_slab), uncentered$slab), 1e-12)
  expect_false(point$geometry$intercept)
  # a spike-and-slab intercept is uncertain in every configuration
  spiked <- .dil_table(.dil_bind(~ x1 + x2, d, .dil_budget(),
    priors = list(intercept = prior_spike_and_slab(prior("normal", list(0, 1))))))
  expect_lt(.dil_max_abs(exp(spiked$log_slab), centered$slab), 1e-12)

  # formula_scale changes nothing with a free intercept
  scaled <- .dil_table(.dil_bind(~ x1 + x2, d, .dil_budget(), formula_scale = TRUE))
  expect_lt(.dil_max_abs(exp(scaled$log_slab), centered$slab), 1e-12)
})

test_that("an ungated term of a spiked budget is selected in every slab configuration", {

  # one fair gate x1 and an ungated u with residual correlation 0.9:
  # P(x1 open | slab) = 0.19 / 1.19, not 1/2
  d <- R2_oracle_pair(60, 0.9, seed = 41)
  names(d) <- c("x1", "u")
  output <- .dil_bind(~ x1 + u, d, .dil_budget(list(x1 = prior("spike", list(0.5))), total = .dil_spike(0.5)))
  table <- .dil_table(output)
  expect_identical(table$always_open, "u")
  expect_lt(abs(exp(table$log_slab[[2L]]) - 0.19 / 1.19), 1e-12)
  design <- .dil_design(~ x1 + u, d)
  reference <- R2_oracle_law(design$X, design$columns["x1"], design$intercept, always = design$columns["u"],
                             omega = 1, pi = 0.5)
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
  core <- output$prior_list$mu_R2
  expect_equal(unname(.bt_R2_gate_marginals(core$gates, core$terms)$open), c(0.5 * 0.19 / 1.19, 0.5), tolerance = 1e-12)

  # a partly absorbed factor keeps its reduced residual subspace
  set.seed(42)
  f <- factor(sample(c("a", "b", "c", "d"), 80, replace = TRUE))
  d <- data.frame(f = f, x = stats::rnorm(80) + (f == "b"), fa = as.numeric(f == "a"))
  table <- .dil_table(.dil_bind(~ f + x + fa, d, .dil_budget(terms = c("f", "x")),
                                priors = list(intercept = prior("normal", list(0, 1)), fa = prior("normal", list(0, 1)))))
  expect_identical(table$geometry$blocks$rank, c(2, 1))
  expect_identical(table$geometry$blocks$columns, c(3L, 1L))
  design <- .dil_design(~ f + x + fa, d)
  reference <- R2_oracle_law(design$X, design$columns[c("f", "x")], c(design$intercept, design$columns$fa),
                             omega = 1, pi = c(0.5, 0.5))
  expect_lt(.dil_max_abs(exp(table$log_slab), reference$slab), 1e-12)
})

test_that("base laws: fixed, per-term and shared-rate configuration masses, sizes and marginals", {

  set.seed(51)
  d <- R2_oracle_pair(60, 0.7, seed = 51)
  d$x3 <- stats::rnorm(60) + 0.4 * d$x2
  design <- .dil_design(~ x1 + x2 + x3, d)
  grid <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), 3)))
  cases <- list(
    list(inclusion = prior("spike", list(0.4)), reference = list(pi = rep(0.4, 3))),
    list(inclusion = list(x1 = prior("spike", list(0.2)), x2 = prior("spike", list(0.6)), x3 = prior("spike", list(0.9))),
         reference = list(pi = c(0.2, 0.6, 0.9))),
    list(inclusion = prior("beta", list(2, 3)), reference = list(a = 2, b = 3))
  )
  for(case in cases){
    core <- .dil_bind(~ x1 + x2 + x3, d, .dil_budget(case$inclusion, dilution = 1.5))$prior_list$mu_R2
    reference <- do.call(R2_oracle_law, c(list(design$X, design$columns, design$intercept, omega = 1.5), case$reference))
    # configuration mass B(a + k, b + K - k) / B(a, b) D^omega (or the
    # Bernoulli product), normalized
    expect_lt(.dil_max_abs(.bt_R2_gate_configuration_probability(core$gates, grid), reference$slab), 1e-12)
    expect_lt(.dil_max_abs(.bt_R2_gate_marginals(core$gates, core$terms)$open, colSums(grid * reference$slab)), 1e-12)
    # no spike and every term gated: the budget is on in a nonempty configuration
    expect_lt(abs(.bt_R2_gate_marginals(core$gates, core$terms)$budget - (1 - reference$slab[[1L]])), 1e-12)
    states <- .bt_R2_core_states(core, concentrations = FALSE)
    expect_lt(abs(states$empty - reference$slab[[1L]]), 1e-12)
  }
  # the model-size law of the shared rate: the weights of its Beta mixture
  rate <- .bt_R2_core_rate_law(core)
  size <- tapply(reference$slab, rowSums(grid), sum)
  expect_lt(abs(.dil_beta_mixture_mean(rate) - sum(size * (2 + 0:3) / (2 + 3 + 3))), 1e-12)
})

test_that("the protected spike: normalizer 0.73, budget odds and the laws of the total, shares, coefficients and rate", {

  d <- R2_oracle_pair(60, 0.9, seed = 61)
  output <- .dil_bind(~ x1 + x2, d, .dil_budget(total = .dil_spike(0.5)))
  priors <- output$prior_list
  core <- priors$mu_R2
  table <- core$gates$dilution
  expect_true(core$gates$truncated)
  # nonempty-slab normalizer (1 + 1 + 0.19) / 3
  expect_lt(abs(sum(exp(table$log_base + table$log_D)) - 0.73), 1e-12)
  expect_identical(.bt_R2_gate_marginals(core$gates, core$terms)$budget, 0.5)
  slab <- c(0, 1, 1, 0.19) / 3 / 0.73

  # the total: an atom at zero with the spike weight and Beta(1.5, 2) in every model
  expect_lt(abs(mcdf(core, 0.3) - (0.5 + 0.5 * stats::pbeta(0.3, 1.5, 2))), 1e-12)
  expect_lt(abs(mcdf(core, 0) - 0.5), 1e-12)

  # the share of x1 given that it is open: 1 alone, Beta(1, 1) with x2
  share <- .bt_R2_core_share_law(core, "x1")
  alone <- slab[[2L]] / (slab[[2L]] + slab[[4L]])
  expect_lt(abs(.dil_mixture_cdf(share, 0.25) - (1 - alone) * 0.25), 1e-12)
  expect_lt(abs(.dil_mixture_cdf(share, 1) - .dil_mixture_cdf(share, 1 - 1e-12) - alone), 1e-9)

  # the coefficient: closed with probability 0.5 + 0.5 P(x2 alone | slab), and
  # given each configuration the law of that model as a separate fit
  x1 <- priors$mu_x1
  closed <- 0.5 + 0.5 * slab[[3L]]
  expect_lt(abs(.bt_R2_term_states(x1)$atom - closed), 1e-14)
  submodel <- function(formula){
    .dil_bind(formula, d, .dil_budget(terms = c("x1", "x2"), inclusion = NULL, dilution = 0))$prior_list$mu_x1
  }
  q <- c(-0.8, -0.1, 0.2, 0.9)
  expected <- closed * (q >= 0) + 0.5 * slab[[2L]] * mcdf(submodel(~ x1), q) + 0.5 * slab[[4L]] * mcdf(submodel(~ x1 + x2), q)
  expect_lt(.dil_max_abs(mcdf(x1, q), expected), 1e-8)
})

test_that("the shared rate mixes the base size law under the spike and the tilted one under the slab", {

  set.seed(62)
  d <- data.frame(x = stats::rnorm(60))
  d$xd <- d$x
  core <- .dil_bind(~ x + xd, d, .dil_budget(prior("beta", list(1, 1)), total = .dil_spike(0.5)))$prior_list$mu_R2
  table <- core$gates$dilution
  # duplicates: no mass on both under the slab
  expect_identical(exp(table$log_slab), c(0, 0.5, 0.5, 0))
  # rate means: 0.625 under the spike (base masks 10, 01, 11: 1/4, 1/4, 1/2),
  # 0.5 under the slab
  rate <- .bt_R2_core_rate_law(core)
  expect_lt(abs(.dil_beta_mixture_mean(rate) - (0.5 * 0.625 + 0.5 * 0.5)), 1e-12)
  draws <- .bt_R2_core_draws(core, 40000)
  off <- draws[, "mu_R2_indicator"] == 0
  standard_error <- sqrt(stats::var(draws[off, "mu_R2_rate"]) / sum(off))
  expect_lt(abs(mean(draws[off, "mu_R2_rate"]) - 0.625), 5 * standard_error)
})

test_that("states, condition events, draws and pattern draws follow the table", {

  set.seed(71)
  d <- R2_oracle_pair(60, 0.8, seed = 71)
  d$x3 <- stats::rnorm(60) - 0.5 * d$x1
  budget <- .dil_budget(prior("beta", list(1.5, 1)), total = .dil_spike(0.6), dilution = 1,
                        terms = c("x1", "x2", "x3"), allocation = R2_dirichlet(c(x1 = 1, x2 = 0.5, x3 = 2)))
  output <- .dil_bind(~ x1 + x2 + x3, d, budget)
  core <- output$prior_list$mu_R2
  design <- .dil_design(~ x1 + x2 + x3, d)
  reference <- R2_oracle_law(design$X, design$columns, design$intercept, omega = 1, a = 1.5, b = 1,
                             nonempty = TRUE, on = 0.6)
  alpha <- c(x1 = 1, x2 = 0.5, x3 = 2)
  open <- as.matrix(reference[, c("x1", "x2", "x3")])

  # brute force: the states of the slab configurations with fixed gates and
  # a target term, aggregated by (open concentration, units, terms)
  brute <- function(fixed = NULL, target = NULL, rows = rep(TRUE, nrow(open)), mass = 1){
    keep <- rows
    for(term in names(fixed)) keep <- keep & open[, term] == fixed[[term]]
    A <- as.vector(open %*% replace(alpha, names(alpha) %in% target, 0))
    terms <- pmin(2, rowSums(open))
    prob <- reference$on / mass
    key <- paste(format(A, digits = 15), terms)
    nonempty <- keep & terms > 0 & prob > 0
    list(states = tapply(prob[nonempty], key[nonempty], sum), empty = sum(prob[keep & terms == 0]))
  }
  package <- function(states){
    key <- paste(format(states$A, digits = 15), states$terms)
    tapply(states$prob, key, sum)
  }
  for(spec in list(list(), list(fixed = c(x2 = TRUE), target = "x2"), list(fixed = c(x1 = FALSE, x3 = TRUE)))){
    states <- .bt_R2_core_states(core, fixed = spec$fixed, target = spec$target)
    expected <- brute(spec$fixed, spec$target)
    expect_identical(names(package(states)), names(expected$states))
    expect_lt(.dil_max_abs(package(states), expected$states), 1e-12)
    expect_lt(abs(states$off - 0.4), 1e-15)
  }

  # condition events: the probability of a pattern and the states given it
  mass <- .bt_R2_pattern_mass(core, c(x1 = TRUE, x2 = FALSE))
  expect_lt(abs(mass - sum(reference$on[open[, 1] & !open[, 2]])), 1e-12)
  conditioned <- .bt_R2_core_states(.bt_R2_condition_core(core, c(x1 = TRUE, x2 = FALSE)))
  expected <- brute(rows = open[, 1] & !open[, 2], mass = mass)
  expect_lt(.dil_max_abs(package(conditioned), expected$states), 1e-12)
  expect_identical(conditioned$off, 0)
  null <- .bt_R2_pattern_mass(core, c(x1 = FALSE), total = FALSE)
  expect_lt(abs(null - 0.4), 1e-15)

  # draws: joint (B, G) frequencies within five binomial standard errors
  n <- 40000
  set.seed(72)
  draws <- .bt_R2_core_draws(core, n)
  code <- draws[, c("mu_R2_gate[1]", "mu_R2_gate[2]", "mu_R2_gate[3]")] %*% c(1, 2, 4)
  joint <- c(reference$off, reference$on)
  cell <- 1 + code + 8 * draws[, "mu_R2_indicator"]
  frequency <- tabulate(cell, 16) / n
  expect_true(all(abs(frequency - joint) <= 5 * sqrt(joint * (1 - joint) / n)))
  expect_identical(unname(draws[, "mu_R2_open[2]"]), unname(draws[, "mu_R2_gate[2]"] * draws[, "mu_R2_indicator"]))

  # pattern draws: the rows of the pattern, sampled directly
  set.seed(73)
  pattern <- .bt_R2_condition_core(core, c(x1 = TRUE, x2 = FALSE))
  draws <- .bt_R2_core_draws(pattern, n)
  expect_true(all(draws[, "mu_R2_indicator"] == 1 & draws[, "mu_R2_gate[1]"] == 1 & draws[, "mu_R2_gate[2]"] == 0))
  p3 <- reference$on[[6L]] / mass
  expect_lt(abs(mean(draws[, "mu_R2_gate[3]"]) - p3), 5 * sqrt(p3 * (1 - p3) / n))
})

test_that("the sampler constants reproduce the table and the spike keeps the base expression", {

  set.seed(81)
  d <- R2_oracle_pair(60, 0.5, seed = 81)
  d$x3 <- d$x1
  check <- function(output){
    core <- output$prior_list$mu_R2
    table <- core$gates$dilution
    syntax <- .JAGS_add_priors.fun(output$prior_list)
    first <- regmatches(syntax, regexec("mu_R2_gate\\[1\\] ~ dbern\\((mu_R2_indicator \\* )?([^ ()+]+)", syntax))[[1L]][[3L]]
    conditional <- c(list(.JAGS_read_number(first)), lapply(table$data_names[-1L], function(name) output$data[[name]]))
    expect_identical(conditional[-1L], table$conditional[-1L])
    expect_identical(conditional[[1L]], table$conditional[[1L]])
    G <- table$gates
    product <- vapply(seq_len(nrow(G)), function(r){
      prefix <- 0
      prob <- 1
      for(t in seq_len(ncol(G))){
        p <- conditional[[t]][[1L + prefix]]
        prob <- prob * if(G[r, t]) p else 1 - p
        prefix <- prefix + G[r, t] * 2^(t - 1)
      }
      prob
    }, numeric(1))
    slab <- exp(table$log_slab)
    # every configuration keeps its mass, and the zero-mass ones stay zero
    # (absolutely within a few ulps of one: K factors and the exp/log of the
    # table; relatively within the rounding of a complement 1 - p near 1e-12)
    expect_identical(product > 0, slab > 0)
    expect_lt(.dil_max_abs(product, slab), 1e-14)
    expect_lt(max(abs(log(product[slab > 0]) - log(slab[slab > 0]))), 1e-3)
    list(table = table, syntax = syntax)
  }

  # duplicates x1 and x3: the prefix (1, *, 1) has no mass under the slab,
  # and the prefix (x1, x2) = (1, 1) of the last gate is reachable
  result <- check(.dil_bind(~ x1 + x2 + x3, d, .dil_budget()))
  expect_identical(result$table$conditional[[3L]][c(2L, 4L)], c(0, 0))
  unreachable <- .dil_bind(~ x1 + x3 + x2, d, .dil_budget())
  expect_identical(.dil_table(unreachable)$conditional[[3L]][[4L]], 0)
  expect_match(result$syntax, "mu_R2_gate[3] ~ dbern(mu_R2_gate_slab3[1 + mu_R2_gate[1] + 2 * mu_R2_gate[2]])", fixed = TRUE)

  # extreme base probabilities
  check(.dil_bind(~ x1 + x2 + x3, d, .dil_budget(list(x1 = prior("spike", list(1e-12)),
    x2 = prior("spike", list(1 - 1e-12)), x3 = prior("spike", list(0.5))))))
  check(.dil_bind(~ x1 + x2, d, .dil_budget(list(x1 = prior("spike", list(1 - 1e-12)),
    x2 = prior("spike", list(1e-12))), dilution = 3)))

  # under the spike: the expression of the undiluted law
  spiked <- .dil_bind(~ x1 + x2, d, .dil_budget(prior("beta", list(1, 1)), total = .dil_spike(0.5)))
  plain <- .dil_bind(~ x1 + x2, d, .dil_budget(prior("beta", list(1, 1)), total = .dil_spike(0.5), dilution = 0))
  result <- check(spiked)
  plain_syntax <- .JAGS_add_priors.fun(plain$prior_list)
  base <- regmatches(plain_syntax, regexec("mu_R2_gate\\[2\\] ~ dbern\\(([^\n]*)\\)\n", plain_syntax))[[1L]][[2L]]
  expect_match(result$syntax, paste0("mu_R2_gate[2] ~ dbern(mu_R2_indicator * mu_R2_gate_slab2[1 + mu_R2_gate[1]] + ",
                                     "(1 - mu_R2_indicator) * (", base, "))"), fixed = TRUE)
  expect_identical(spiked$data$mu_R2_gate_slab2, .dil_table(spiked)$conditional[[2L]])
  expect_identical(.bt_R2_core_inits(spiked$prior_list$mu_R2)[["mu_R2_gate"]], c(1, 1))
  expect_identical(setdiff(names(spiked$data), names(plain$data)), "mu_R2_gate_slab2")
})

test_that("exact duplicates get zero mass, a zero mean and a share of one; near aliases are refused", {

  set.seed(91)
  d <- data.frame(x = stats::rnorm(60))
  d$xd <- d$x
  for(omega in c(1, 0.5)){
    table <- .dil_table(.dil_bind(~ x + xd, d, .dil_budget(dilution = omega)))
    expect_identical(table$status[[4L]], "singular")
    expect_identical(exp(table$log_slab[[4L]]), 0)
  }
  # the conditioning convention: the impossible full model has the second shape
  # 0.25, every supported singleton 1.25
  output <- .dil_bind(~ x + xd, d, .dil_budget(total = prior("beta", list(2, 0.25)), convention = "conditioning"))
  priors <- output$prior_list
  expect_identical(mean(priors$mu_x), 0)
  share <- .bt_R2_core_share_law(priors$mu_R2, "x")
  expect_true(is.prior.point(share) && identical(share$parameters$location, 1))
  support <- .bt_R2_quantity_support(structure(list(), prior_list = priors), list(type = "R2_share", total = "mu_R2", term = "mu_x"))
  expect_identical(support$points, 1)
  expect_identical(support$bounds, c(1, 1))
  expect_identical(.bt_R2_core_inits(priors$mu_R2)[["mu_R2_gate"]], c(1, 0))

  # at a small exponent the weight of the alias is not determined
  error <- expect_error(.dil_bind(~ x + xd, d, .dil_budget(dilution = 0.01)), class = "BayesTools_R2_dilution_ambiguous_rank")
  expect_s3_class(error, "BayesTools_R2_condition")
  expect_match(conditionMessage(error), "was rejected by diagnostics: the design of the terms 'x', 'xd' has the smallest singular value", fixed = TRUE)
  expect_match(conditionMessage(error), "under 'dilution' = 0.01 is not determined", fixed = TRUE)

  # a nearly parallel pair (sigma_min about 7e-14, D about 1e-26) is never
  # silently given zero mass at a small exponent: with n = 60 its singular
  # value is resolved but its log D error bound is wide, with n = 200 it is
  # within the error bound (D := 0, with the upper bound of D judged)
  for(n in c(60, 200)){
    set.seed(92)
    z <- matrix(stats::rnorm(2 * n), n)
    z <- scale(z, scale = FALSE)
    z <- z %*% solve(chol(crossprod(z) / n))
    near <- data.frame(x = z[, 1], xn = z[, 1] + 1e-13 * z[, 2])
    error <- expect_error(.dil_bind(~ x + xn, near, .dil_budget(dilution = 0.01)),
                          class = "BayesTools_R2_dilution_ambiguous_rank")
    expect_match(conditionMessage(error), "has the smallest singular value 7.0[78]e-14", perl = TRUE)
    table <- .dil_table(.dil_bind(~ x + xn, near, .dil_budget(dilution = 1)))
    expect_identical(table$status[[4L]], if(n == 60) "resolved" else "singular")
    expect_lt(exp(table$log_slab[[4L]]), 1e-20)
  }
})

test_that("diluted budgets refuse invalid and unavailable specifications with classed conditions", {

  set.seed(101)
  d <- R2_oracle_pair(60, 0.4, seed = 101)
  d$u <- d$x1
  d$x3 <- stats::rnorm(60)
  d$f <- ordered(rep(c("lo", "mid", "hi"), 20), levels = c("lo", "mid", "hi"))
  normal <- prior("normal", list(0, 1))

  # invalid exponents
  for(value in list(-1, NA_real_, Inf, "a", c(1, 2), NULL)){
    expect_error(.dil_budget(dilution = value), class = "BayesTools_R2_invalid")
  }
  # nothing to dilute: no gates, or no gated term in this formula
  expect_error(.dil_bind(~ x1 + x2, d, .dil_budget(inclusion = NULL)), "there is nothing to dilute",
               class = "BayesTools_R2_invalid")
  expect_error(.dil_bind(~ x1 + x2, d, .dil_budget(list(x3 = prior("spike", list(0.5))), terms = c("x1", "x2", "x3"))),
               "no gated term in this formula", class = "BayesTools_R2_invalid")
  # a gated term absorbed by a compulsory term
  expect_error(.dil_bind(~ x1 + x2 + u, d, .dil_budget(terms = c("x1", "x2")), priors = list(intercept = normal, u = normal)),
               "The term 'x1' of the R-squared budget 'R2' has no design direction outside the compulsory terms",
               class = "BayesTools_R2_invalid")
  # every slab configuration singular: aliased ungated terms of a spiked budget
  expect_error(.dil_bind(~ x2 + x1 + u, d, .dil_budget(list(x2 = prior("spike", list(0.5))), total = .dil_spike())),
               "has no configuration whose design blocks are linearly independent", class = "BayesTools_R2_invalid")
  # more gated terms than the table supports
  wide <- as.data.frame(matrix(stats::rnorm(60 * 13), 60, dimnames = list(NULL, paste0("v", 1:13))))
  error <- expect_error(.dil_bind(stats::reformulate(names(wide)), wide, .dil_budget()), class = "BayesTools_R2_unavailable")
  expect_match(conditionMessage(error), "unavailable for 13 gated terms: its exact configuration table supports at most 12", fixed = TRUE)

  # another inclusion owner of the formula
  owners <- list(
    gated_budget = list(Other = prior_R2(terms = "x3", inclusion = prior("spike", list(0.5)))),
    spiked_budget = list(Other = prior_R2(terms = "x3", total = .dil_spike())),
    spike_and_slab = list(x3 = prior_spike_and_slab(normal)),
    zero_mixture = list(x3 = prior_mixture(list(normal, prior("spike", list(0))), is_null = c(FALSE, TRUE))),
    ordered = list(f = prior_ordered(prior_spike_and_slab(prior("normal", list(0, 1)), prior("spike", list(0.5)))))
  )
  for(name in names(owners)){
    formula <- if(identical(name, "ordered")) ~ x1 + x2 + f else ~ x1 + x2 + x3
    error <- expect_error(.dil_bind(formula, d, .dil_budget(terms = c("x1", "x2")),
                                    priors = c(list(intercept = normal), owners[[name]])), class = "BayesTools_R2_unavailable")
    expect_match(conditionMessage(error), "is not yet available in a formula with another inclusion owner", fixed = TRUE)
  }
  # always-present terms are compulsory: a plain budget, a mixture of
  # nonzero slabs, a spike-and-slab intercept
  compulsory <- list(
    list(Other = prior_R2(terms = "x3")),
    list(x3 = prior_mixture(list(normal, prior("normal", list(1, 1))), is_null = c(FALSE, FALSE)))
  )
  for(priors in compulsory){
    table <- .dil_table(.dil_bind(~ x1 + x2 + x3, d, .dil_budget(terms = c("x1", "x2")), priors = c(list(intercept = normal), priors)))
    expect_identical(table$geometry$compulsory_terms, "x3")
  }
})

test_that("dilution = 0, explicit or omitted, leaves objects, syntax and laws unchanged", {

  set.seed(111)
  d <- R2_oracle_pair(60, 0.6, seed = 111)
  build <- function(...) prior_R2(total = .dil_spike(0.6), inclusion = prior("beta", list(1, 1)), model = R2_model(sigma = 1), ...)
  omitted <- build()
  explicit <- build(dilution = 0)
  expect_false("dilution" %in% names(omitted))
  expect_identical(explicit$dilution, 0)
  plain <- .dil_bind(~ x1 + x2, d, omitted)
  zero <- .dil_bind(~ x1 + x2, d, explicit)
  expect_identical(.JAGS_add_priors.fun(zero$prior_list), .JAGS_add_priors.fun(plain$prior_list))
  expect_identical(zero$data, plain$data)
  expect_identical(zero$prior_list$mu_R2, plain$prior_list$mu_R2)
  expect_null(plain$prior_list$mu_R2$gates$dilution)
  strip <- function(prior){
    prior$budget$dilution <- NULL
    prior
  }
  expect_identical(strip(zero$prior_list$mu_x1), plain$prior_list$mu_x1)
  set.seed(1)
  a <- .bt_R2_core_draws(zero$prior_list$mu_R2, 100)
  set.seed(1)
  b <- .bt_R2_core_draws(plain$prior_list$mu_R2, 100)
  expect_identical(a, b)
  expect_identical(mcdf(zero$prior_list$mu_x1, 0.2), mcdf(plain$prior_list$mu_x1, 0.2))
})

test_that("prints name the base law and the exponent", {

  budget <- .dil_budget(prior("beta", list(1, 1)), dilution = 0.5, total = .dil_spike(0.5))
  expect_output(print(budget), "inclusion:  base law: every term with a shared rate ~ Beta(1, 1)", fixed = TRUE)
  expect_output(print(budget), "dilution:   0.5 (the base law is tilted", fixed = TRUE)
  expect_false(any(grepl("dilution", capture.output(print(.dil_budget(dilution = 0))), fixed = TRUE)))
  d <- R2_oracle_pair(60, 0.9, seed = 121)
  core <- .dil_bind(~ x1 + x2, d, budget)$prior_list$mu_R2
  expect_identical(print(core, silent = TRUE), "R2 gated budget 'R2': R2 = 0 with probability 0.5, R2 ~ Beta(1.5, 2) in the full model, dilution 0.5")
})
