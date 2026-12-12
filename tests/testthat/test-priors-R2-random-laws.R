skip_if_not_test_profile("unit")

.R2_law_fit <- function(inclusion = NULL, action = "remove", multiplier = 1, scale = FALSE,
                        fixed = prior("beta", list(1, 1))){

  # The design has mean 0, variance and second moment 1 before the unit
  # change. W ~ BetaPrime(3,b), phi_x ~ Beta(2,1) and lambda ~ Beta(1,1)
  # so both the fixed and random slope variances are BetaPrime(1,b).
  set.seed(17)
  n <- 60L
  data <- data.frame(x = multiplier * rep(c(-1, 1), n / 2), g = factor(rep(1:6, each = 10)))
  y <- 0.2 * data$x / multiplier + stats::rnorm(n)
  priors <- list(intercept = prior("normal", list(0, 1)),
    R2 = prior_R2(terms = "x", allocation = R2_dirichlet(c(x = 2, random_intercept = 1)),
                  total = prior("beta", list(3, 3.5)), random = R2_random(fixed_share = fixed),
                  model = R2_model(sigma = 1), inclusion = inclusion, gate_action = action))
  JAGS_fit(
    "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }",
    data = list(y = y, N = n), formula_list = list(mu = ~ x + (1 + x | g)),
    formula_data_list = list(mu = data), formula_scale_list = list(mu = scale),
    formula_prior_list = list(mu = priors), formula_random_prior_list = list(mu = prior_random()),
    chains = 1, adapt = 500, burnin = 200, sample = 1000, seed = 3, parallel = FALSE)
}

test_that("a Gaussian mixed budget has the analytic split coefficient, SD and variance laws", {

  skip_if_not_installed("rjags")
  b <- 3.5
  for(gated in c(FALSE, TRUE)){
    fit <- .R2_law_fit(inclusion = if(gated) prior("spike", list(0.35)))
    p <- attr(fit, "prior_list")$mu_x
    mass <- if(gated) 0.35 else 1
    expect_equal(var(p), mass / (b - 1), tolerance = 1e-10)
    expect_equal(mpdf(p, 0.4), mass * b * 0.4 / (1 + 0.4^2)^(b + 1), tolerance = 1e-10)
    expect_equal(mcdf(p, 0.4), 1 - mass / 2 / (1 + 0.4^2)^b, tolerance = 1e-10)
    expect_equal(mquant(p, 0.95), sqrt((mass / 0.1)^(1 / b) - 1), tolerance = 1e-8)
    catalog <- parameter_catalog(fit)
    for(name in c("mu_x", "(mu) sd(x)", "(mu) var(x)")){
      selected <- parameter_catalog_resolve(catalog, name)
      density <- parameter_prior_density(fit, selected)
      x <- 0.25
      square <- name == "(mu) var(x)"
      factor <- if(square) 1 else if(name == "mu_x") x else 2 * x
      power <- if(square) x else x^2
      height <- mass * factor * b / (1 + power)^(b + 1)
      ordinate <- prior_density_ordinate(density, x)
      expect_true(ordinate$exact)
      expect_equal(exp(ordinate$log_density), height, tolerance = 1e-9)
      zero <- prior_density_ordinate(density, 0)
      expect_identical(zero$behavior, if(gated) "point_mass" else if(square) "regular" else "zero")
      if(gated) expect_equal(density$points$p, 1 - mass)
      if(name != "mu_x"){
        if(gated){
          open <- parameter_mixed_posterior(fit, selected, conditional = TRUE)
          expect_length(.bt_meta_get(open, "support")$points, 0)
          expect_equal(selected$quantities$support[[1L]]$points, 0)
        }
        # Under removal the open leaf has the same BetaPrime law as the
        # ungated leaf. Its SD is the square root of that variable.
        key <- selected$quantities$extraction_key[[1L]]
        law <- .bt_R2_random_sd_law(fit, key, conditional = TRUE)
        exponent <- if(square) 1 else 0.5
        moment <- function(k) beta(1 + exponent * k, b - exponent * k) / beta(1, b)
        expect_equal(mean(law), moment(1), tolerance = 1e-10)
        expect_equal(var(law), moment(2) - moment(1)^2, tolerance = 1e-10)
        probs <- c(0, 0.05, 0.5, 0.95, 1)
        q <- mquant(law, probs)
        expect_equal(q, ((1 - probs)^(-1 / b) - 1)^exponent, tolerance = 1e-8)
        expect_equal(mcdf(law, q), probs, tolerance = 1e-8)
        expect_equal(mccdf(law, q), 1 - probs, tolerance = 1e-8)
        set.seed(257)
        n <- 30000L
        draws <- rng(law, n)
        expect_true(all(draws >= 0))
        expect_lt(abs(mean(draws <= q[3L]) - 0.5), 4 * sqrt(0.25 / n))
        # At b = 2 * exponent the second moment diverges, while at
        # b = exponent even the mean is undefined.
        law$total_state$leaf$b <- 2 * exponent
        expect_true(is.finite(mean(law)))
        expect_true(is.nan(var(law)))
        law$total_state$leaf$b <- exponent
        expect_true(is.nan(mean(law)))
        expect_true(is.nan(var(law)))
      }
      values <- as.numeric(as.matrix(parameter_draws(fit, selected)))
      for(conditional in c(FALSE, TRUE)){
        statement <- paste0("`", name, "` < 0.25")
        result <- hypothesis_BF(fit, statement, conditional = conditional, seed = 1, include_probabilities = TRUE)
        tail <- (if(name == "mu_x") 0.5 else 1) * (if(conditional) 1 else mass) / (1 + power)^b
        expect_equal(result$prior_prob_alt, 1 - tail, tolerance = 1e-9)
        included <- if(conditional && gated) values != 0 else rep(TRUE, length(values))
        expect_equal(result$posterior_prob_alt, mean(values[included] < x))
      }
    }
  }
})

test_that("a slope SD rescales with its predictor and a variance takes the squared Jacobian", {

  skip_if_not_installed("rjags")
  fit <- .R2_law_fit(multiplier = 3, scale = TRUE)
  catalog <- parameter_catalog(fit)
  for(square in c(FALSE, TRUE)){
    name <- if(square) "(mu) var(x)" else "(mu) sd(x)"
    density <- parameter_prior_density(fit, parameter_catalog_resolve(catalog, name))
    x <- 0.2
    reference <- if(square) 9 * 3.5 / (1 + 9 * x)^4.5 else 18 * x * 3.5 / (1 + 9 * x^2)^4.5
    expect_equal(exp(prior_density_ordinate(density, x)$log_density), reference, tolerance = 1e-9)
  }
})

test_that("point splits retain the zero atom and redistribution refuses a partial unit law", {

  skip_if_not_installed("rjags")
  for(p in c(0, 1)){
    fit <- .R2_law_fit(fixed = prior("spike", list(p)))
    zero <- if(p == 0) "mu_x" else "(mu) sd(x)"
    selected <- parameter_catalog_resolve(parameter_catalog(fit), zero)
    expect_equal(selected$quantities$support[[1L]]$points, 0)
    density <- parameter_prior_density(fit, selected)
    expect_equal(density$points$x, 0)
    expect_equal(density$points$p, 1)
    if(p == 0) expect_equal(var(attr(fit, "prior_list")$mu_x), 0)
  }
  fit <- .R2_law_fit(inclusion = prior("spike", list(0.4)), action = "redistribute")
  for(name in c("mu_x", "(mu) sd(x)", "(mu) var(intercept)")){
    expect_error(parameter_prior_density(fit, parameter_catalog_resolve(parameter_catalog(fit), name)),
                 class = "BayesTools_R2_density_unavailable")
  }
})

test_that("a split factor has structural zeros and the full fixed-share contrast under removal", {

  # Synthetic posterior columns, using the declared gate states. The
  # reference probability below comes from independent primitive draws.
  set.seed(17)
  data <- data.frame(f = factor(sample(rep(c("a", "b", "c"), c(9, 19, 32)))),
                     g = factor(rep(1:6, each = 10)))
  factor_fit <- function(coding, fixed, inclusion = NULL){
    budget <- prior_R2(random = R2_random(fixed_share = fixed),
      model = R2_model(sigma = 1, contrast = coding), inclusion = inclusion, gate_action = "remove")
    compiled <- JAGS_formula(~ f + diag(1 + f | g), "mu", data,
      list(intercept = prior("normal", list(0, 1)), R2 = budget),
      prior_random = prior_random(g = random_block(contrasts = c(f = coding))))
    draws <- .generate_prior_sample_matrix(compiled$prior_list, 1000L, seed = 3)
    .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
                                list(mu = compiled$formula_design))
  }
  for(coding in c("treatment", "orthonormal")){
    fit <- factor_fit(coding, prior("spike", list(0)))
    catalog <- parameter_catalog(fit)
    for(name in c("f[a]", "f[b]", "f[c]")){
      level <- parameter_catalog_resolve(catalog, name)
      support <- level$quantities$support[[1L]]
      expect_identical(support$type, "points")
      expect_equal(support$bounds, c(0, 0))
      expect_equal(support$points, 0)
      expect_equal(parameter_prior_density(fit, level)$points$p, 1)
    }
  }

  # The contrast of cells b and c has squared scale 1/p_b + 1/p_c.
  # Its direction is a projection of the uniform circle. The signal
  # multiplies the full-model factor share and the independent fixed
  # fraction, including when the random slope's gate is closed.
  set.seed(324)
  n <- 160000L
  r <- stats::runif(n)
  scale <- sqrt(60 / 19 + 60 / 32)
  signal <- r / (1 - r) * stats::runif(n) * stats::rbeta(n, 2, 4)
  contrast <- scale * sqrt(signal) * cos(2 * pi * stats::runif(n))
  open <- stats::runif(n) < 0.35
  cases <- list(
    ungated = NULL,
    closed_child = list("f | g" = prior("point", list(0))),
    gated = list(f = prior("point", list(0.35)), "f | g" = prior("point", list(0.7)))
  )
  for(case in names(cases)){
    gated <- case == "gated"
    fit <- factor_fit("treatment", prior("beta", list(2, 4)), cases[[case]])
    catalog <- parameter_catalog(fit)
    level <- function(name) parameter_catalog_resolve(catalog, name)
    draws <- function(name) as.numeric(as.matrix(parameter_draws(fit, level(name))))
    difference <- draws("f[b]") - draws("f[c]")
    if(case == "closed_child"){
      expect_true(all(draws("(mu) sd(f[b])") == 0))
      expect_true(all(draws("(mu) sd(f[c])") == 0))
    }
    # The first monitored indicator is the fixed gate. The second is
    # independent and controls only the random slope.
    included <- if(gated) as.matrix(.fit_to_posterior(fit))[, "mu_R2_open[1]"] == 1 else rep(TRUE, length(difference))
    expect_true(all((difference != 0) == included))
    for(conditional in c(TRUE, FALSE)){
      result <- hypothesis_BF(fit, "f[b] - f[c] > 0.35", conditional = conditional,
                              n_samples = 2, seed = 1, include_probabilities = TRUE)
      reference <- if(!gated) contrast else if(conditional) contrast[open] else contrast * open
      p <- mean(reference > 0.35)
      expect_lt(abs(result$prior_prob_alt - p), 4 * sqrt(p * (1 - p) / length(reference)))
      if(case == "ungated") ungated <- result$prior_prob_alt
      if(case == "closed_child") expect_equal(result$prior_prob_alt, ungated, tolerance = 1e-8)
      expect_identical(result$posterior_prob_alt, mean(difference[!conditional | included] > 0.35))
    }
  }
})

test_that("three Beta shrinkers agree with a single Gamma integral and independent prior draws", {

  # The negative log product of three Uniform(0,1) variables is Gamma(3,1).
  # log(W) for a uniform total is logistic. The test uses neither the
  # angular quadrature nor the upper bound of the production method.
  spec <- .bt_R2_functional_spec("exact", a = 1, b = 1, alpha = 1, A = 2, n_units = 2L)
  spec <- .bt_R2_split_functional(spec, prior("beta", list(1, 1)), random = TRUE, weight = c(1, 1))
  x <- c(0.001, 0.1, 0.4, 1, 3)
  reference <- vapply(x, function(y){
    stats::integrate(function(w) stats::dlogis(2 * log(y) + w) * stats::dgamma(w, 3) / y,
                     0, Inf, rel.tol = 1e-10)$value
  }, numeric(1))
  expect_equal(.bt_R2_functional_pdf(spec, x), reference, tolerance = 1e-8)
  expect_equal(.bt_R2_density_zero(spec), 0)
  expect_equal(.bt_R2_density_signal_zero(spec), Inf)

  # Asymmetric shapes, including one singular beta end.
  spec <- .bt_R2_functional_spec("exact", a = 1.5, b = 2.5, alpha = 0.7, A = 2, n_units = 2L)
  spec <- .bt_R2_split_functional(spec, prior("beta", list(0.8, 0.4)), random = TRUE, weight = c(2.4, 1.2))
  set.seed(78)
  n <- 150000L
  r <- stats::rbeta(n, 1.5, 2.5)
  variance <- r / (1 - r) * stats::rbeta(n, 0.7, 1.3) * (1 - stats::rbeta(n, 0.8, 0.4)) * stats::rbeta(n, 2.4, 1.2)
  for(y in c(0.03, 0.12, 0.6)){
    p <- 2 * .bt_R2_functional_cdf(spec, y) - 1
    expect_lt(abs(mean(variance <= y^2) - p) / sqrt(p * (1 - p) / n), 4)
  }
  expect_equal(.bt_R2_density_zero(spec), Inf)
})

test_that("a standalone variance grid retains the split density near a singular endpoint", {

  # With independent uniform lambda and phi the density of the allocated
  # variance diverges at zero. The display has no finite ordinate there.
  spec <- .bt_R2_functional_spec("exact", a = 1, b = 1, alpha = 1, A = 2, n_units = 2L)
  spec <- .bt_R2_split_functional(spec, prior("beta", list(1, 1)), random = TRUE, weight = c(1, 1))
  state <- list(leaf = spec, square = TRUE)
  law <- .bt_R2_total_state_prior(list(name = "R2", total_name = "mu_R2"), state)
  law$truncation$upper <- Inf
  for(weight in c(1, 0.6)){
    prior <- .bt_R2_mixture(list(prior("point", list(0)), law), c(1 - weight, weight), c(TRUE, FALSE))
    density <- .bt_parameter_prior_density_scalar(.bt_R2_grid_law(prior), 256L, 1e-4)
    grid <- density$density
    expect_true(all(grid$x > 0))
    expect_true(all(is.finite(grid$y)))
    expect_equal(grid$mass, weight)
    for(i in c(1L, 10L, length(grid$x))){
      height <- exp(prior_density_ordinate(density, grid$x[i])$log_density)
      expect_lt(abs(grid$y[i] * weight / height - 1), 2e-6)
    }
  }
})
