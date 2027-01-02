test_that("a transformed scalar prior has one physical coordinate", {
  Z <- diag(3)
  colnames(Z) <- letters[1:3]
  base <- prior("normal", list(.4, .6))
  for (link in c("fisher_z", "logit")) {
    plan <- bt_covariance(Z, matrix(1,3,3), "ar", base, cor_scale = link)
    law <- plan$laws$correlation
    rho <- c(-.8, 0, .6)
    mult <- if (link == "logit") 2 else 1
    expect_equal(bt_cdf(law, rho), pnorm(mult * atanh(rho), .4, .6))
    expect_equal(bt_quantile(law, bt_cdf(law, rho)), rho, tolerance = 1e-5)
    expect_equal(bt_log_density(law, rho),
                 dnorm(mult * atanh(rho), .4, .6, log = TRUE) + log(mult / (1 - rho^2)))
    draws <- cbind(correlation = rho)
    expect_equal(bt_covariance_at(plan, draws)$weights[, 4L], rho^2)
  }
})

test_that("LKJ partial correlations reconstruct a normalized covariance", {
  Z <- diag(3)
  colnames(Z) <- letters[1:3]
  plan <- bt_covariance(Z, matrix(1,3,3), "us", prior_lkj(2))
  draws <- cbind(share1 = .1, share2 = .5, cpc2x1 = .4, cpc3x1 = .8, cpc3x2 = .3)
  result <- bt_covariance_at(plan, draws)
  L <- rbind(c(1,0,0), c(-.2,sqrt(.96),0), c(.6,-.4*.8,sqrt(.84)*.8))
  s <- sqrt(3 * c(.1,.45,.45))
  expect_equal(sum(result$sd^2), 3)
  actual <- Reduce("+", Map("*", plan$kernels, result$weights[1,]))
  expect_equal(actual, tcrossprod(L * s), tolerance = 1e-5)
  expect_error(bt_covariance(Z, diag(3), "id", weights = rep(1,3)), "shares")
})

test_that("Fisher coordinates retain the lower CAR density", {
  Z <- diag(2)
  colnames(Z) <- letters[1:2]
  p <- bt_covariance(Z, matrix(1,2,2), "car", prior("normal", list(0,1), list(0,Inf)),
                     index = c(1,3), cor_scale = "fisher_z")
  expect_equal(exp(bt_log_density(p$laws$correlation, 0)), 2 * dnorm(0))
})

test_that("the Fisher prior has the correct limiting CS density", {
  Z <- diag(3)
  colnames(Z) <- letters[1:3]
  base <- prior("normal", list(0, 1), list(atanh(-.5), Inf))
  law <- bt_covariance(Z, matrix(1,3,3), "cs", base, cor_scale = "fisher_z")$laws$correlation
  expect_equal(bt_log_density(law, -.5), bt_log_density(base, atanh(-.5)) - log(.75))
  expect_identical(bt_quantile(law, 0), -.5)
  invalid <- prior("normal", list(0, 1), list(atanh(-.5) - 1e-10, Inf))
  expect_error(bt_covariance(Z, matrix(1,3,3), "cs", invalid, cor_scale = "fisher_z"),
               class = "BayesTools_invalid_law")
})

test_that("the correlation factor of a program reproduces the correlations", {
  Z <- diag(4)
  colnames(Z) <- letters[1:4]
  groups <- matrix(1, 4, 4)
  unit <- list(list(columns = c(2L, 4L), label = "f", cells = c("b", "d"), weights = diag(2)))
  plans <- list(us = bt_covariance(Z, groups, "us", prior_lkj(2)), unit = bt_covariance(Z, groups, "us", units = unit),
                cs = bt_covariance(Z, groups, "cs"), ar = bt_covariance(Z, groups, "ar"),
                car = bt_covariance(Z, groups, "car", index = c(1, 2, 4, 7)), diag = bt_covariance(Z, groups, "diag"),
                hcs = bt_covariance(Z, groups, "hcs", prior("normal", list(0, .3)), cor_scale = "logit"),
                har = bt_covariance(Z, groups, "har", prior("normal", list(0, .5)), cor_scale = "fisher_z"))
  for (type in names(plans)) {
    plan <- plans[[type]]
    p <- bt_program()
    factor <- bt_correlation_factor(p, plan, "ran1")
    ids <- names(p$priors)
    expect_identical(unname(p$priors), unname(plan$laws[sub("^ran1", "", ids)]))
    expect_false(any(grepl("share", ids)))
    expect_true(all(factor[upper.tri(factor)] == "0"))
    set.seed(3)
    draws <- matrix(vapply(p$priors, bt_rng, 0, n = 1), 1, dimnames = list(NULL, ids))
    values <- bt_program_values(p, draws)
    L <- matrix(vapply(factor, function(id) if (id == "0") 0 else values[[id]], 0), 4)
    # All coordinates of the plan, with arbitrary variance shares
    all <- vapply(names(plan$laws), function(id) if (paste0("ran1", id) %in% ids) draws[, paste0("ran1", id)] else .5, 0)
    cor <- diag(4)
    cor[plan$pairs] <- cor[plan$pairs[, 2:1]] <- bt_covariance_at(plan, matrix(all, 1, dimnames = list(NULL, names(all))))$cor
    expect_equal(tcrossprod(L), cor, tolerance = 1e-10, info = type)
    expect_true(all(diag(L) > 0))
  }
  expect_error(bt_correlation_factor(list(), plans$us, "a"), "Supply a program")
  # One gate for the correlations of an unrestricted matrix
  plans$two <- bt_covariance(Z[, 1:2], groups, "us")
  for (type in c("us", "unit", "two")) {
    free <- bt_program()
    p <- bt_program()
    factors <- list(bt_correlation_factor(free, plans[[type]], "ran1"),
                    bt_correlation_factor(p, plans[[type]], "ran1", inclusion = .5, label = "correlated effects"))
    expect_identical(p$events, c(ran1correlated = "correlated effects"))
    expect_identical(p$priors[names(free$priors)], free$priors)
    draws <- cbind(vapply(free$priors, bt_rng, numeric(2), n = 2), ran1correlated = c(1, 0))
    L <- lapply(list(bt_program_values(free, draws), bt_program_values(p, draws)), function(values) values)
    for (k in seq_along(factors[[1L]])) if (factors[[1L]][k] != "0") {
      value <- L[[2L]][[factors[[2L]][k]]]
      expect_equal(value[1L], L[[1L]][[factors[[1L]][k]]][1L])
      expect_identical(value[2L], (row(factors[[1L]])[k] == col(factors[[1L]])[k]) + 0)
    }
  }
  p <- bt_program()
  bt_correlation_factor(p, plans$two, "a", inclusion = .5)
  expect_identical(p$events, c(acorrelated = "acorrelated"))
  p <- bt_program()
  expect_error(bt_correlation_factor(p, plans$cs, "a", inclusion = .5), "unrestricted")
  expect_error(bt_correlation_factor(p, plans$two, "a", inclusion = .5, label = c("a", "b")), "label")
  expect_error(bt_correlation_factor(p, plans$two, "school group"), "syntactic", class = "bt_invalid_model")
  expect_length(p$priors, 0L)
  p$primitive("acorrelated", prior("normal", list(0, 1)))
  expect_error(bt_correlation_factor(p, plans$two, "a", inclusion = .5), "new in the program", class = "bt_invalid_model")
  expect_length(p$priors, 1L)
  expect_error(bt_correlation_factor(bt_program(), plans$us, "a", inclusion = 0), "positive probability")
  # A structure without correlations has no names of its own.
  p <- bt_program(list(ran1 = prior("normal", list(0, 1))))
  expect_identical(names(p$priors), "ran1")
  expect_type(bt_correlation_factor(p, plans$diag, "ran1"), "character")
  # A factor of a structured matrix exists at every correlation that rounds
  # to a bound, and gives the covariance there.
  index <- c(0, .5, 2, 3)
  target <- list(cs = function(r) `diag<-`(matrix(r, 4, 4), 1), ar = function(r) r^abs(outer(1:4, 1:4, "-")),
                 car = function(r) r^abs(outer(index, index, "-")))
  for (type in names(target)) {
    p <- bt_program()
    plan <- bt_covariance(matrix(1, 1, 4), matrix(1), type, labels = letters[1:4], index = if (type == "car") index)
    factor <- bt_correlation_factor(p, plan, "a")
    for (r in c(switch(type, cs = -1 / 3, ar = -1, car = 0), .4, 1 - 1e-15, 1)) {
      values <- bt_program_values(p, matrix(r, 1, dimnames = list(NULL, "acorrelation")))
      L <- matrix(vapply(factor, function(id) if (id == "0") 0 else values[[id]], 0), 4)
      expect_lt(max(abs(tcrossprod(L) - target[[type]](r))), 1e-14, label = paste(type, r))
    }
  }
})

test_that("the correlation with a factor of two levels needs a symmetric prior", {
  data <- data.frame(f = factor(c("a", "b", "a")))
  plan <- function(law, contrast, scale = "cor") {
    design <- bt_design(~ f, data, contrast = contrast, random = TRUE)
    bt_covariance(design$matrix, matrix(1, 3, 3), "us", law, design = design, cor_scale = scale)
  }
  skewed <- prior("beta", list(3, 1), list(0, 1))
  expect_error(plan(skewed, "meandif"), "order of the two levels", class = "bt_invalid_model")
  expect_error(plan(prior("normal", list(.5, 1)), "orthonormal", "fisher_z"), "treatment contrasts")
  expect_identical(plan(skewed, "treatment")$cor_id, "correlation")
  expect_identical(plan(prior("normal", list(0, 1)), "meandif", "fisher_z")$cor_id, "correlation")
})

test_that("the correlation of a factor with two levels needs a prior that is symmetric around zero", {
  data <- data.frame(h = factor(rep(c("u", "v"), 4)))
  design <- bt_design(~ h, data, contrast = "meandif", random = TRUE)
  build <- function(correlation, ...) bt_covariance(design$matrix, diag(8), "us", correlation = correlation, labels = design$ids, units = bt_random_units(design), ...)
  point <- function(at) prior("point", list(at))
  accepted <- list(point(0), prior("uniform", list(-.5, .5)), prior("normal", list(0, .3), list(-1, 1)), bt_mixture(list(point(-.03), point(.03))),
                   bt_mixture(list(prior("uniform", list(-1, 0)), prior("uniform", list(0, 1)), point(0))))
  for (law in accepted) expect_s3_class(build(law), "bt_covariance")
  weighted <- function(a, b) bt_mixture(list(prior("point", list(-.03), prior_weights = a), prior("point", list(.03), prior_weights = b)))
  refused <- list(point(.02), prior("uniform", list(0, .02)), prior("uniform", list(0, 1)), bt_mixture(list(point(-.5), point(.48))), weighted(1, 2))
  for (law in refused) expect_error(build(law), "symmetric around zero", class = "bt_invalid_model")
  expect_error(build(prior("normal", list(.1, 1)), cor_scale = "fisher_z"), "symmetric around zero")
  expect_s3_class(build(prior("normal", list(0, 1)), cor_scale = "fisher_z"), "bt_covariance")
  # The sign of the correlation with a treatment difference has a meaning.
  design <- bt_design(~ h, data, contrast = "treatment", random = TRUE)
  expect_s3_class(build(point(.4), design = design), "bt_covariance")
})
