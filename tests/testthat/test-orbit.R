.orbit_model <- function(a = 3, b = 1.5, alpha = c(.5, 1, 1.5), first = NULL, total = NULL) {
  if (is.null(total)) total <- prior("beta", list(a, b))
  amounts <- lapply(alpha, function(shape) prior("gamma", list(shape, 1)))
  if (!is.null(first)) amounts[[1L]] <- first
  priors <- list(total = total, A = amounts[[1L]], B = amounts[[2L]], C = amounts[[3L]],
                 first = prior("point", list(1)), rest = prior("point", list(1)))
  bt_model("model {
    T <- u + v + w
    S <- (one * u + both * (v + w)) / T
    hit ~ dbern(0.15 + 0.7 * r * S)
    count ~ dpois(T)
  }", data = list(hit = 1L, count = 4L), priors = priors,
  nodes = c("r", "u", "v", "w", "one", "both"),
  groups = c("budget", "raw", "raw", "raw", "single", "shared"),
  nulls = list(first = prior("point", list(0)), rest = prior("point", list(0))))
}

test_that("R2Orbit resolves primitive prior IDs and gate keys without parsing names", {
  m <- .orbit_model()
  ids <- c("A", "B", "C")
  d <- bt_r2_orbit(m, "total", ids, c(C = "shared", A = "single", B = "shared"))
  expect_identical(d, list(r2 = "total", amounts = ids, gates = c("single", "shared", "shared"),
                           a = 3, b = 1.5, alpha = c(.5, 1, 1.5)))
  expect_identical(bt_r2_orbit(m, "total", ids)$gates, rep(NA_character_, 3L))
  expect_identical(bt_r2_orbit(m, "total", ids, c(NA, NA, NA))$gates, rep(NA_character_, 3L))
  bad <- "BayesTools_sampler_declaration_error"
  expect_error(bt_r2_orbit(NULL, "total", ids), class = bad)
  expect_error(bt_r2_orbit(m, "r", ids), class = bad)
  expect_error(bt_r2_orbit(m, "first", ids), class = bad)
  expect_error(bt_r2_orbit(m, "total", "A"), class = bad)
  expect_error(bt_r2_orbit(m, "total", c("A", "A")), class = bad)
  expect_error(bt_r2_orbit(m, "total", c("A", "total")), class = bad)
  expect_error(bt_r2_orbit(m, "total", ids, "single"), class = bad)
  expect_error(bt_r2_orbit(m, "total", ids, c("single", NA, "rest")), class = bad)
  expect_error(bt_r2_orbit(m, "total", ids, c(C = "shared", C = NA, B = NA)), class = bad)
  wrong <- .orbit_model(first = prior("gamma", list(1, 2)))
  expect_error(bt_r2_orbit(wrong, "total", ids), "unit-rate", class = bad)
  truncated <- .orbit_model(total = prior("beta", list(3, 1.5), list(lower = .1, upper = .9)))
  expect_error(bt_r2_orbit(truncated, "total", ids), "untruncated", class = bad)
  changed <- .orbit_model(a = 2)
  expect_error(bt_fit(changed, samplers = list(orbit = d)), class = "bt_error")
})

# Conditional on each gate pattern, the Bernoulli success probability is
# a sum of a constant and r*p[j] terms for open j, p = (u,v,w)/T. Each
# such term increments a and alpha[j] by one. The independent count gives
# T | count ~ Gamma(sum(alpha)+4, 2). Both observations change along the
# orbit, so dropping either likelihood contribution biases these moments.
.orbit_moments <- function(a, b, alpha) {
  terms <- list()
  mass <- numeric()
  shape <- sum(alpha)
  for (g in 0:3) {
    open <- c(g %% 2L == 1L, g >= 2L, g >= 2L)
    for (j in c(0L, which(open))) {
      w <- if (!j) .15 else .7 * a / (a + b) * alpha[j] / shape
      mass <- c(mass, w)
      post <- alpha
      if (j) post[j] <- post[j] + 1
      p <- post / sum(post)
      r <- (a + (j > 0L)) / (a + b + (j > 0L))
      r2 <- r * (a + 1 + (j > 0L)) / (a + b + 1 + (j > 0L))
      terms[[length(mass)]] <- c(r, r2, p, p * (post + 1) / (sum(post) + 1),
                                 r * sum(p[open]), (shape + 4) / 2, (shape + 4) * (shape + 5) / 4,
                                 g == 0:3)
    }
  }
  colSums(do.call(rbind, terms) * mass) / sum(mass)
}

test_that("R2Orbit preserves the exact posterior with shared and changing gates", {
  # Exercise the beta identity at equality, then both unequal-shape regimes.
  cases <- list(list(a = 3, b = 1.5, alpha = c(.5, 1, 1.5)),
                list(a = .6, b = 2.3, alpha = c(.125, .875, 1)),
                list(a = 4, b = 1.4, alpha = c(.25, .75, .5)))
  for (i in seq_along(cases)) {
    m <- do.call(.orbit_model, cases[[i]])
    d <- bt_r2_orbit(m, "total", c("A", "B", "C"), c("single", "shared", "shared"))
    fit <- bt_fit(m, samplers = list(orbit = d), chains = 2L, sample = 3000L, burnin = 500L,
                  adapt = 500L, cores = 1L, seed = 431L + i, silent = TRUE)
    key <- "BayesTools::R2Orbit"
    expect_identical(fit$execution$samplers[[key]], c("r", "u", "v", "w"))
    report <- fit$execution$reports[[1L]]$workers[[1L]][[1L]][[1L]]
    expect_true(report[7L] > 0 && report[7L] < report[6L])
    x <- as.matrix(bt_samples(fit$population))
    r <- x[, "total"]
    amounts <- x[, c("A", "B", "C")]
    expect_true(all(amounts > 0 & is.finite(amounts)) && all(r > 0 & r < 1))
    total <- rowSums(amounts)
    p <- amounts / total
    g <- x[, "first"] + 2 * x[, "rest"]
    s <- x[, "first"] * p[, 1L] + x[, "rest"] * (p[, 2L] + p[, 3L])
    values <- cbind(r, r^2, p, p^2, r * s, total, total^2, outer(g, 0:3, "=="))
    target <- do.call(.orbit_moments, cases[[i]])
    # Contiguous, equal-sized batches stay within each of the two chains.
    groups <- (seq_len(nrow(values)) - 1L) %/% 50L
    batches <- rowsum(values, groups, reorder = FALSE) / 50
    mcse <- apply(batches, 2L, stats::sd) / sqrt(nrow(batches))
    errors <- abs(colMeans(values) - target) / mcse
    expect_true(all(errors < 6), info = paste("case", i, "MCSE units", paste(round(errors, 2), collapse = ", ")))
    if (i == 1L) {
      extended <- bt_refit(fit, sample = 20L, cores = 1L)
      expect_identical(extended$execution$samplers[[key]], c("r", "u", "v", "w"))
    }
  }
})

test_that("R2Orbit retains both the active budget and the relative active shares", {
  for (a in c(1, 2)) {
    m <- bt_model(
      "model {
        s <- (u + v + z*w)/(u + v + w)
        budget <- s * r / (1 - r)
        y ~ dnorm(u/(u+v), 1/(1 + budget))
      }",
      data = list(y = 1.4),
      priors = list(r = prior("beta", list(a, 2)),
                    u = prior("gamma", list(.25, 1)),
                    v = prior("gamma", list(.5, 1)),
                    w = prior("gamma", list(.25, 1)),
                    z = prior("point", list(1))),
      nulls = list(z = prior("point", list(0)))
    )
    d <- bt_r2_orbit(m, "r", c("u", "v", "w"), gates = c(NA, NA, "z"))
    fit <- bt_fit(m, samplers = list(orbit = d), chains = 1L, sample = 500L,
                  burnin = 100L, adapt = 500L, cores = 1L, seed = 891L, silent = TRUE)
    z <- as.matrix(bt_samples(fit$population))[, "z"]
    expect_equal(sort(unique(z)), 0:1)
    report <- fit$execution$reports[[1L]]$workers[[1L]][[1L]]
    expect_identical(report[[2L]], "R2Orbit")
    # Proposal and acceptance counts after adaptation. If the likelihood
    # sees only the invariant every proposal has unit acceptance.
    expect_equal(report[[1L]][6:7], c(600, 600))
  }
})
