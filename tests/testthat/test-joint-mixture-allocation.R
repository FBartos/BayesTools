skip_if_not_test_profile("unit")

source(testthat::test_path("common-functions.R"))

# Each row identifies its source model and position independently of metadata.
.joint_mixture_model <- function(model, n, weight){

  x <- model * 100 + seq_len(n)
  values <- cbind(x = x, y = 2 * x + 3, "v[1]" = -x, "v[2]" = x + 9)
  if(model == 2L) values <- values[, 4:1, drop = FALSE]
  fit <- test_fit_from_chains(values)
  attr(fit, "prior_list") <- list(x = prior("normal", list(0, 1)),
                                   y = prior("normal", list(0, 1)),
                                   v = prior("mnormal", list(mean = 0, sd = 1, K = 2)))
  list(fit = attach_test_parameter_map(fit), marglik = bridgesampling_object(0),
       prior_weights = weight)
}

test_that("a single model allocation drives all scalar and vector occurrences", {

  models <- list(.joint_mixture_model(1L, 3L, .4), .joint_mixture_model(2L, 7L, .6))
  # Independent reconstruction of the established model-block sampling order.
  set.seed(53)
  counts <- stats::rmultinom(1L, 80L, c(.4, .6))[, 1L]
  model <- rep.int(1:2, counts)
  index <- c(sample.int(3L, counts[1L], replace = TRUE),
             sample.int(7L, counts[2L], replace = TRUE))
  expected <- 100 * model + index

  # Equal RNG seeds alone could accidentally reproduce these numbers. Count
  # allocations too, so independent resampling per parameter fails the test.
  count <- 0L
  allocate <- BayesTools:::.posterior_mixture_sample_counts
  testthat::local_mocked_bindings(
    .posterior_mixture_sample_counts = function(post_probs, n_samples){
      count <<- count + 1L
      allocate(post_probs, n_samples)
    },
    .package = "BayesTools"
  )
  state <- .Random.seed
  out <- mix_posteriors(models, c("v", "x", "y"), rep(list(c(FALSE, FALSE)), 3L),
                        seed = 53, n_samples = 80L)
  expect_identical(count, 1L)
  expect_identical(.Random.seed, state)
  expect_equal(as.numeric(out$x), expected)
  expect_equal(as.numeric(out$y), 2 * expected + 3)
  expect_equal(as.numeric(out$v[, 1L]), -expected)
  expect_equal(as.numeric(out$v[, 2L]), expected + 9)
  for(block in out){
    expect_identical(.bt_draws_model_component(block), model)
    expect_identical(.bt_meta_get(block, "draw_index"), index)
  }
})

test_that("unseeded mixtures consume a single seed and failures leave no partial allocation", {

  models <- list(.joint_mixture_model(1L, 3L, .4), .joint_mixture_model(2L, 7L, .6))
  set.seed(801)
  seed <- sample(.Machine$integer.max, 1L)
  expected <- .Random.seed
  set.seed(801)
  out <- mix_posteriors(models, c("x", "y"), rep(list(c(FALSE, FALSE)), 2L), n_samples = 50L)
  expect_identical(.Random.seed, expected)
  reversed <- mix_posteriors(models, c("y", "x"), rep(list(c(FALSE, FALSE)), 2L),
                             seed = seed, n_samples = 50L)
  expect_identical(as.numeric(out$x), as.numeric(reversed$x))
  expect_identical(as.numeric(out$y), as.numeric(reversed$y))
  expect_error(mix_posteriors(models, c("x", "y"), list(c(FALSE, TRUE), c(TRUE, FALSE)),
                              conditional = TRUE), "identical posterior model probabilities")
  expect_identical(.Random.seed, expected)
})

test_that("single-column chains retain their owned coordinate in full-population atom laws", {

  budget <- prior_R2(inclusion = list(x = prior("point", list(.5))), model = R2_model(sigma = 1))
  formula <- JAGS_formula(~ x, "mu", data.frame(x = 1:6),
                           list(intercept = prior("point", list(0)), R2 = budget),
                           formula_scale = list(x = TRUE))
  term <- formula$prior_list$mu_x
  gate <- term$gating$gate_names[[1L]]
  binary <- prior("bernoulli", list(.5))
  pair <- .model_probability_pair(1, 0, "posterior", "ordinary")
  values <- c(0, 1, 1, 1, 0, 0, 1, 1)
  chains <- coda::mcmc.list(lapply(list(1:4, 5:8), function(i){
    coda::mcmc(matrix(values[i], ncol = 1L, dimnames = list(NULL, gate)))
  }))
  fit <- .parameter_catalog_test_fit(chains, stats::setNames(list(binary), gate))
  expect_null(fit[["monitor"]])
  raw <- .extract_posterior_samples(fit)
  expect_identical(dim(raw), c(8L, 1L))
  expect_identical(colnames(raw), gate)
  check_atoms <- function(){
    read <- .mix_posteriors_reader(list(fit))
    expect_identical(colnames(read(1L)), gate)
    bernoulli <- .mix_posteriors_bernoulli_atoms(list(fit), list(binary), gate, gate, pair, read)[[1L]]
    closed <- .posterior_atoms_R2_gate_components(list(term), list(fit), 1L, "mu_x", 0, read)[[1L]]
    expect_equal(bernoulli$mass, c(mean(values == 0), mean(values == 1)))
    expect_equal(closed$mass, mean(values == 0))
  }
  check_atoms()
  testthat::with_mocked_bindings(
    check_atoms(),
    .extract_posterior_samples = function(fit) values,
    .package = "BayesTools"
  )
})
