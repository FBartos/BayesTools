skip_if_not_test_profile("unit")

.R2_parts_fit <- function(budget, formula = ~ x + z + f, random = NULL){

  set.seed(12)
  d <- data.frame(x = rnorm(80), z = rnorm(80), f = factor(rep(1:4, 20)),
                  g = factor(rep(1:8, each = 10)), h = factor(rep(1:10, 8)))
  info <- JAGS_formula(formula, "mu", d, list(intercept = prior("normal", list(0, 2)), R2 = budget),
                       prior_random = random)
  draws <- .generate_prior_sample_matrix(info$prior_list, 2000, seed = 12)
  if(!is.null(random)){
    draws <- cbind(draws, sigma = 1)
    nodes <- Filter(function(node) identical(node$family, "R2_random_sd"),
                    .bt_deterministic_nodes(info$prior_list, info$formula_design))
    lookup <- .bt_deterministic_lookup(draws, info$prior_list)
    draws <- cbind(draws, do.call(cbind, lapply(nodes, .bt_deterministic_node_evaluate, lookup = lookup)))
  }
  .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), info$prior_list,
                              formula_design = list(mu = info$formula_design))
}

.R2_parts_select <- function(fit, name){
  parameter_catalog_resolve(parameter_catalog(fit), name)
}

.R2_parts_draws <- function(fit, name){
  as.numeric(as.matrix(parameter_draws(fit, .R2_parts_select(fit, name))))
}

test_that("a term tests allocated R-squared, including intervals and points", {

  fit <- .R2_parts_fit(prior_R2())
  y <- .R2_parts_draws(fit, "R2{total}") * .R2_parts_draws(fit, "R2[share: f]")
  expect_equal(.R2_parts_draws(fit, "r2(f)"), y)
  expect_equal(.R2_parts_draws(fit, "r2(f, fixed)"), y)
  # Uniform times Beta(1,2), independently integrated over the first factor.
  F <- function(q) q^2 - 2 * q * log(q)
  density <- function(q) 2 * (q - 1 - log(q))
  odds <- function(p) p / (1 - p)
  h <- hypothesis_BF(fit, "r2(f) > 0.005 & r2(f) < 0.05", seed = 1)
  expect_equal(as.numeric(h$BF), odds(mean(y > .005 & y < .05)) / odds(F(.05) - F(.005)), tolerance = 1e-6)
  d <- parameter_prior_density(fit, .R2_parts_select(fit, "r2(f)"))
  o <- prior_density_ordinate(d, .05)
  expect_true(o$exact)
  expect_equal(exp(o$log_density), density(.05), tolerance = 1e-7)
  expect_true(is.finite(hypothesis_BF(fit, "r2(f) = 0.05", seed = 1)$BF))
})

test_that("an excluded term contributes zero and its conditional law mixes only open states", {

  odds <- function(p) p / (1 - p)
  for(action in c("remove", "redistribute")){
    # With a = sum(alpha) = 3, under removal, given k active terms the
    # realized total is Beta(k,2). Multiplying by the within-state share
    # Beta(1,k-1) gives Beta(1,k+1). Under redistribution integrate directly.
    budget <- prior_R2(total = prior("beta", list(3, 2)), gate_action = action,
                       inclusion = prior("spike", list(.5)))
    fit <- .R2_parts_fit(budget)
    y <- .R2_parts_draws(fit, "r2(z)")
    open <- .R2_parts_draws(fit, "mu_R2_open[z]") == 1
    expect_true(any(open) && any(!open))
    expect_true(all(y[!open] == 0))
    expected <- .R2_parts_draws(fit, "R2{total}") * .R2_parts_draws(fit, "R2[share: z]")
    expect_equal(y[open], expected[open])
    d <- parameter_prior_density(fit, .R2_parts_select(fit, "r2(z)"))
    expect_equal(d$points$p, .5)
    expect_equal(d$points$x, 0)
    q <- .01
    active <- sum(c(.25, .5, .25) * vapply(1:3, function(k){
      if(action == "remove") return(stats::pbeta(q, 1, k + 1))
      base <- stats::pbeta(q, 3, 2)
      if(k == 1) return(base)
      base + stats::integrate(function(t) stats::dbeta(t, 3, 2) * stats::pbeta(q / t, 1, k - 1), q, 1)$value
    }, numeric(1)))
    for(cond in c(TRUE, FALSE)){
      h <- hypothesis_BF(fit, "r2(z) < 0.01", conditional = cond, seed = 1)
      p <- if(cond) active else .5 + .5 * active
      expect_equal(as.numeric(h$BF), odds(mean(y[open | !cond] < q)) / odds(p), tolerance = 1e-6)
    }
  }
})

test_that("a default test mixes conditional products for either gate action", {

  set.seed(173)
  n <- 100000L
  # Independent uniform total, three exponential allocations and two
  # independent peer gates, conditional on inclusion of the tested term.
  r <- runif(n)
  x <- rexp(n)
  z <- rexp(n)
  f <- rexp(n)
  active <- x + z * rbinom(n, 1, .5) + f * rbinom(n, 1, .5)
  for(action in c("remove", "redistribute")){
    fit <- .R2_parts_fit(prior_R2(inclusion = prior("spike", list(.5)), gate_action = action))
    quantity <- if(action == "remove") r * x / ((1 - r) * (x + z + f) + r * active) else r * x / active
    test <- function(...) hypothesis_BF(fit, "r2(x) < 0.1", include_probabilities = TRUE, seed = 1, ...)
    result <- test()
    expect_equal(result$BF, test(conditional = TRUE)$BF)
    p <- mean(quantity < .1)
    expect_lt(abs(result$prior_prob_alt - p), 5 * sqrt(p * (1 - p) / n))
  }
})

test_that("a partially open configuration uses its own total before averaging", {

  # With a uniform full total, a flat three-term allocation and two
  # terms open, condition on their combined share s ~ Beta(2,1). Given
  # s the target is uniform from zero to r*s/(1-r+r*s). Integrating
  # first over r gives the tail and density below.
  component <- .bt_R2_part_component(list(name = "R2", total_name = "mu_R2"),
    list(c(1, 1)), total = .bt_R2_total_state(1, 1, 2, 3))
  for(q in c(.01, .25, .6)){
    lower <- function(s) q / (q + (1 - q) * s)
    tail <- stats::integrate(function(s) 2 * (s * (1 - q) + q * log(lower(s))), 0, 1, rel.tol = 1e-10)$value
    density <- stats::integrate(function(s) 2 * (-log(lower(s)) - (1 - s) * (1 - lower(s))),
                                0, 1, rel.tol = 1e-10)$value
    expect_equal(cdf(component, q), 1 - tail, tolerance = 1e-6)
    expect_equal(pdf(component, q), density, tolerance = 1e-6)
  }
})

test_that("random and fixed parts sum to the term and block allocations split the random part", {

  fit <- .R2_parts_fit(prior_R2(random = R2_random()), ~ x + z + (1 + x | g) + (1 + x | h), prior_random())
  value <- function(name) .R2_parts_draws(fit, name)
  expect_equal(value("r2(x, fixed)") + value("r2(x,random)"), value("r2(x)"))
  expect_equal(value("r2(x|g)") + value("r2(x | h)"), value("r2(x, random)"))
  expect_equal(value("r2(1 | g)") + value("r2(1|h)"), value("r2(1)"))
  expect_equal(value("r2(x)") + value("r2(z)") + value("r2(1)"), value("R2{total}"))
  expect_equal(value("r2(x, fixed)") + value("r2(z)"), value("mu_R2_marginal"))
  for(name in c("r2(1)", "r2(1 | g)", "r2(x, fixed)", "r2(x, random)", "r2(x | g)")){
    expect_no_error(hypothesis_BF(fit, paste0(name, " < 0.01"), seed = 1))
    expect_no_error(hypothesis_BF(fit, paste0(name, " = 0.01"), seed = 1))
  }
  # For three uniforms times a Beta(1, 2), condition on the latter.
  d <- parameter_prior_density(fit, .R2_parts_select(fit, "r2(x | g)"))
  q <- .05
  ref <- stats::integrate(function(t) log(t / q)^2 * (1 - t) / t, q, 1, rel.tol = 1e-10)$value
  expect_equal(exp(prior_density_ordinate(d, q)$log_density), ref, tolerance = 1e-6)

  fit <- .R2_parts_fit(prior_R2(random = R2_random(weights = c(h = 3, g = 1))),
                       ~ x + z + (1 + x | g) + (1 + x | h), prior_random())
  below <- function(group){
    hypothesis_BF(fit, paste0("r2(x | ", group, ") < 0.05"), include_probabilities = TRUE)$prior_prob_alt
  }
  expect_gt(below("g"), below("h"))
  for(group in c("g", "h")){
    for(term in c("x", "1")){
      owner <- if(term == "1") "random_intercept" else "x"
      amount <- if(term == "1") value("r2(1)") else value("r2(x, random)")
      weight <- value(paste0("mu_R2_children_", owner, "[", group, "]"))
      expect_equal(value(paste0("r2(", term, " | ", group, ")")), amount * weight)
    }
  }
})

test_that("a partially gated split allocates its realized total only to open leaves", {

  for(action in c("remove", "redistribute")){
    budget <- prior_R2(random = R2_random(), inclusion = prior("spike", list(.4)), gate_action = action)
    fit <- .R2_parts_fit(budget, ~ x + z + (1 + x | g) + (1 + x | h), prior_random())
    value <- function(name) .R2_parts_draws(fit, name)
    expect_equal(value("r2(1)") + value("r2(x)") + value("r2(z)"), value("R2{total}"))
    expect_equal(value("r2(x, fixed)") + value("r2(x, random)"), value("r2(x)"))
    expect_equal(value("r2(x | g)") + value("r2(x | h)"), value("r2(x, random)"))
    expect_equal(value("r2(1 | g)") + value("r2(1 | h)"), value("r2(1)"))
    expect_true(any(value("r2(x, fixed)") == 0 & value("r2(x, random)") > 0))
    expect_error(parameter_prior_density(fit, .R2_parts_select(fit, "r2(x)")),
                 class = "BayesTools_R2_density_unavailable")
  }
})

test_that("a point split scales the realized total even when the other term is removed", {
  budget <- prior_R2(random = R2_random(fixed_share = prior("point", list(.5))),
                     inclusion = list(z = prior("point", list(.5))))
  fit <- .R2_parts_fit(budget, ~ x + z + (0 + x | g), prior_random())
  # With independent uniform full total T and share S, the contribution
  # before splitting is T*S when z is open and T*S/(1-T+T*S) otherwise.
  # At 1/2 their CDFs are (1+log(2))/2 and log(2), respectively.
  for(name in c("r2(x, fixed)", "r2(x, random)")){
    expect_equal(.R2_parts_draws(fit, name), .5 * .R2_parts_draws(fit, "r2(x)"))
    h <- hypothesis_BF(fit, paste0(name, " < .25"), include_probabilities = TRUE)
    expect_equal(h$prior_prob_alt, .25 + .75 * log(2), tolerance = 1e-6)
    d <- parameter_prior_density(fit, .R2_parts_select(fit, name))
    expect_equal(exp(prior_density_ordinate(d, .25)$log_density), 5 * log(2) - 2, tolerance = 1e-6)
  }
})

test_that("point splits bound the allocated support and retain structural zero parts", {

  for(p in c(0, .3, 1)){
    budget <- prior_R2(random = R2_random(fixed_share = prior("spike", list(p))))
    fit <- .R2_parts_fit(budget, ~ x + z + (1 + x | g), prior_random())
    term <- .R2_parts_draws(fit, "r2(x)")
    for(side in c("fixed", "random")){
      amount <- if(side == "fixed") p else 1 - p
      name <- paste0("r2(x, ", side, ")")
      sel <- .R2_parts_select(fit, name)
      expect_equal(.R2_parts_draws(fit, name), amount * term)
      expect_equal(sel$quantities$support[[1L]]$bounds, c(0, amount))
      if(p == .3){
        q <- amount / 5
        h <- hypothesis_BF(fit, paste0(name, " < ", q), include_probabilities = TRUE)
        expect_equal(h$prior_prob_alt, .2^2 - .4 * log(.2), tolerance = 1e-6)
        ordinate <- prior_density_ordinate(parameter_prior_density(fit, sel), q)
        expect_equal(exp(ordinate$log_density), 2 * (.2 - 1 - log(.2)) / amount, tolerance = 1e-6)
      }
      if(amount == 0) expect_error(hypothesis_BF(fit, paste0(name, " > 0")), class = "BayesTools_hypothesis_fixed")
    }
  }
})
