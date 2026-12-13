skip_if_not_test_profile("unit")

test_that("a single population owns aligned quantities, source rows and masks", {

  chain <- cbind(a = c(1, 2, 3), b = c(10, 20, 30))
  chains <- coda::mcmc.list(coda::mcmc(chain, start = 7, thin = 3),
                           coda::mcmc(chain * 2, start = 7, thin = 3))
  population <- bt_population(chains, generation = "fit")
  views <- bt_samples(population, c("b", "a"))
  info <- bt_sample_info(views)
  expect_equal(info$chain, rep(1:2, each = 3))
  expect_equal(info$iteration, rep(c(7, 10, 13), 2))
  expect_equal(info$source, 1:6)
  expect_equal(exp(info$log_weight), rep(1/6, 6))
  expect_identical(attr(info, "kind"), "posterior")
  expect_true(all(bt_sample_masks(views)$defined))
  expect_true(all(is.na(bt_sample_masks(views)$atom)))
  expect_equal(as.matrix(views)[, "b"], as.matrix(views)[, "a"] * 10)
  expect_identical(colnames(as.matrix(views)), c("b", "a"))
  chain[1, 1] <- 100
  expect_equal(unname(as.matrix(views)[1, "a"]), 1)
  expect_error(population$values[1, 1] <- 0)
  expect_error(views$rows <- 1L)

  prior <- bt_population(chain, generation = 1, kind = "prior")
  prior_info <- bt_sample_info(bt_samples(prior, "a"))
  expect_true(all(is.na(prior_info$chain)) && all(is.na(prior_info$iteration)))
  expect_error(bt_ensemble(list(population, prior), c(0, 0)), class = "BayesTools_population_error")

  no_columns <- matrix(numeric(), 2, 0)
  empty <- bt_samples(bt_population(no_columns, 1), character())
  expect_identical(dim(as.matrix(empty)), c(2L, 0L))
  fixed <- bt_population(matrix(numeric(), 1, 0), 2, constants = c(df = Inf, b = 0),
                         positive_infinite = "df")
  expect_equal(as.numeric(as.matrix(bt_samples(fixed, c("b", "df")))), c(0, Inf))
  expect_true(all(bt_sample_masks(bt_samples(fixed, c("df", "b")))$atom))
})

test_that("constant declarations extend chain masks without inferring atoms from repeated draws", {

  chains <- list(cbind(x = c(0, NA_real_)), cbind(x = c(0, 0)))
  p <- bt_population(chains, "source", constants = c(fixed = 0, scale = 2),
                     defined = cbind(x = c(TRUE, FALSE, TRUE, TRUE)),
                     included = cbind(x = c(TRUE, FALSE, FALSE, TRUE)),
                     atom = cbind(x = c(FALSE, NA, TRUE, FALSE)))
  s <- bt_samples(p, c("fixed", "x", "scale"), rows = c(3, 2, 1))
  masks <- bt_sample_masks(s)
  expect_identical(masks$defined[, "x"], c(TRUE, FALSE, TRUE))
  expect_identical(masks$included[, "x"], c(FALSE, FALSE, TRUE))
  expect_identical(masks$atom[, "x"], c(TRUE, NA, FALSE))
  expect_true(all(masks$defined[, c("fixed", "scale")]))
  expect_true(all(masks$atom[, c("fixed", "scale")]))
  expect_true(all(is.na(masks$included[, c("fixed", "scale")])))
  expect_identical(as.matrix(s)[, "scale"], rep(2, 3))
  p <- bt_population(cbind(x = c(0, 0)), 1, constants = c(z = 0))
  flags <- bt_sample_masks(bt_samples(p, c("z", "x")))$atom
  expect_true(all(flags[, "z"]))
  expect_true(all(is.na(flags[, "x"])))
  expect_error(bt_population(cbind(x = 1), 1, constants = c(z = 0), atom = cbind(x = TRUE, z = FALSE)),
               class = "BayesTools_population_error")
})

test_that("a joint event is applied before projection and excludes no arbitrary values", {

  gates <- cbind(left = c(TRUE, FALSE, TRUE, FALSE), right = c(FALSE, TRUE, TRUE, FALSE))
  x <- cbind(a = c(10, 0, 30, 0), b = c(0, 20, 40, 0))
  source <- bt_population(x, 1, events = cbind(gates, both = gates[, 1] & gates[, 2],
                                              never = rep(FALSE, 4)))
  left <- bt_samples(source, "a", "left")
  right <- bt_samples(source, "b", "right")
  expect_error(bt_join_samples(left, right), class = "BayesTools_incompatible_population")
  joint <- bt_samples(source, c("a", "b"), "both")
  expect_equal(sum(as.matrix(joint)), 70)
  expect_equal(bt_sample_info(joint)$source, 3L)
  expect_equal(exp(attr(bt_sample_info(joint), "log_event_mass")), .25)
  expect_error(bt_samples(source, "a", "never"), class = "BayesTools_empty_population")
  expect_error(bt_samples(source, "a", "unknown"), class = "BayesTools_population_error")
  expect_error(bt_samples(left, "b"), class = "BayesTools_population_error")

  y <- cbind(x = c(0, NA_real_, 0))
  p <- bt_population(y, 3, defined = !is.na(y), included = cbind(x = c(TRUE, TRUE, FALSE)),
                     atom = cbind(x = c(FALSE, NA, TRUE)))
  selected <- bt_samples(p, "x", rows = c(3, 2, 1))
  masks <- bt_sample_masks(selected)
  expect_identical(masks$atom[, 1], c(TRUE, NA, FALSE))
  expect_identical(masks$included[, 1], c(FALSE, TRUE, TRUE))
  expect_identical(masks$defined[, 1], c(TRUE, FALSE, TRUE))
  expect_equal(bt_sample_info(selected)$occurrence, 3:1)
})

test_that("projections require shared lineage and order even if numeric values agree", {

  x <- cbind(a = rep(1, 3), b = rep(2, 3))
  p <- bt_population(x, 1, cbind(all = rep(TRUE, 3)))
  a <- bt_samples(p, "a")
  b <- bt_samples(p, "b")
  pair <- unserialize(serialize(list(a, b), NULL))
  expect_equal(as.matrix(bt_join_samples(pair[[1]], pair[[2]])), x)
  expect_error(bt_join_samples(a, pair[[2]]), class = "BayesTools_incompatible_population")
  expect_error(bt_join_samples(a, bt_samples(p, "b", "all")), class = "BayesTools_incompatible_population")
  expect_error(bt_join_samples(a, bt_samples(p, "b", rows = 3:1)), class = "BayesTools_incompatible_population")
  expect_error(bt_join_samples(a, as.matrix(b)), class = "BayesTools_incompatible_population")
  expect_error(bt_join_samples(a, a), class = "BayesTools_population_error")
  expect_error(bt_samples(cbind(a = 1, b = 2), "a"), class = "BayesTools_incompatible_population")
})

test_that("log model masses, event reweighting and display allocations are separate", {

  p <- bt_population(cbind(a = 1:2, b = 11:12), "p", cbind(open = c(FALSE, TRUE)),
                     log_weights = log(c(1, 3)))
  q <- bt_population(cbind(b = 19, a = 9), "q", cbind(open = TRUE))
  absent <- bt_population(cbind(z = 0), 1)
  e <- bt_ensemble(list(p = p, q = q, unused = absent), c(log(.4), log(.6), -Inf))
  full <- bt_samples(e, c("a", "b"), event = "open")
  info <- bt_sample_info(full)
  expect_equal(exp(attr(info, "log_model_mass")), c(p = 1/3, q = 2/3, unused = 0))
  expect_equal(exp(attr(info, "log_event_mass")), .9)
  expect_equal(info$model, c(1L, 2L))
  expect_equal(info$source, c(2L, 1L))
  expect_equal(exp(info$log_weight), c(1/3, 2/3))

  set.seed(74)
  old <- .Random.seed
  draw <- function() bt_samples(e, c("a", "b"), "open", n = 20, seed = 59)
  s <- draw()
  expect_identical(.Random.seed, old)
  expect_identical(as.matrix(s), as.matrix(draw()))
  expect_equal(as.matrix(s)[, "b"] - as.matrix(s)[, "a"], rep(10, 20))
  expect_equal(bt_sample_info(s)$occurrence, 1:20)
  expect_true(attr(bt_sample_info(s), "resampled"))
  expect_equal(exp(bt_sample_info(s)$log_weight), rep(.05, 20))
  a <- bt_samples(s, "a")
  b <- bt_samples(s, "b")
  expect_identical(as.matrix(bt_join_samples(a, b)), as.matrix(s))
  expect_error(bt_join_samples(a, bt_samples(draw(), "b")), class = "BayesTools_incompatible_population")
  models <- bt_sample_info(s)$model
  indices <- which(models == models[which(duplicated(models))[1L]])
  perm <- seq_len(20)
  perm[indices[1:2]] <- indices[2:1]
  expect_identical(as.matrix(bt_samples(b, "b", rows = perm)), as.matrix(b))
  expect_error(bt_join_samples(a, bt_samples(b, "b", rows = perm)), class = "BayesTools_incompatible_population")

  short <- bt_sample_info(bt_samples(e, "a", n = 1, seed = 1))
  expect_equal(exp(attr(short, "log_model_mass")), c(p = .4, q = .6, unused = 0))
  tiny <- bt_ensemble(list(p, q), c(0, -1000))
  expect_equal(attr(bt_sample_info(bt_samples(tiny, "a")), "log_model_mass"), c(0, -1000))
  expect_error(bt_samples(tiny, "a", n = 1), class = "BayesTools_population_error")
  closed <- bt_population(cbind(a = 0), 4, cbind(open = FALSE))
  weighted <- bt_population(cbind(a = 1:2), 5, cbind(open = c(TRUE, TRUE)),
                            log_weights = log(c(1, 3)))
  rare <- bt_ensemble(list(closed, weighted), c(0, -1e20))
  rare_info <- bt_sample_info(bt_samples(rare, "a", "open"))
  expect_equal(attr(rare_info, "log_event_mass"), -1e20)
  expect_equal(exp(rare_info$log_weight), c(.25, .75))
  expect_error(bt_samples(bt_ensemble(list(p, absent), c(0, -100)), "a", n = 1),
               class = "BayesTools_population_error")
})

test_that("invalid bindings are rejected at ingestion and projection", {

  x <- cbind(a = 1:3, b = 4:6)
  reject <- function(expr) expect_error(force(expr), class = "BayesTools_population_error")
  reject(bt_population(list(x, x[, 2:1]), 1))
  reject(bt_population(list(a = 1:3, b = 4:6), 1))
  reject(bt_population(matrix(1:4, 2, 2), 1))
  reject(bt_population(x, NA_integer_))
  reject(bt_population(x, 1, defined = matrix(TRUE, 3, 2)))
  reject(bt_population(cbind(a = NA_real_), 1))
  incomplete <- x
  incomplete[2L, "b"] <- NA_real_
  expect_error(bt_population(incomplete, 1),
               "posterior draws of 'b'.*first missing draw is 2",
               class = "BayesTools_population_error")
  reject(bt_population(cbind(a = NaN), 1))
  reject(bt_population(cbind(a = Inf), 1))
  reject(bt_population(x, 1, events = cbind(e = c(TRUE, NA, FALSE))))
  reject(bt_population(x, 1, log_weights = c(-Inf, -Inf, -Inf)))
  reject(bt_population(x, 1, iterations = c(1, 2, 2)))
  p <- bt_population(x, 1)
  reject(bt_samples(p, "unknown"))
  set.seed(789)
  old <- .Random.seed
  reject(bt_samples(p, "unknown", n = 5))
  reject(bt_samples(p, "a", n = 5, rows = 6))
  expect_identical(.Random.seed, old)
  reject(bt_samples(p, c("a", "a")))
  reject(bt_samples(p, "a", rows = c(1, 1)))
  reject(bt_samples(p, "a", rows = 4))
  reject(bt_samples(p, "a", seed = 1))
  reject(bt_ensemble(list(p), Inf))
  reject(bt_ensemble(list(first = p), c(second = 0)))
})

test_that("a class change cannot convert one population record to another", {

  p <- bt_population(cbind(x = 1:3), 1)
  s <- bt_samples(p, "x")
  class(s) <- "bt_population"
  expect_error(bt_samples(s, "x"), class = "BayesTools_incompatible_population")
  class(p) <- "bt_samples"
  expect_error(as.matrix(p), class = "BayesTools_incompatible_population")
  class(p) <- "bt_population"
  unlockBinding("values", p)
  expect_error(bt_samples(p, "x"), class = "BayesTools_incompatible_population")
})
