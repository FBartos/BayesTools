skip_if_not_test_profile("unit")

.fi_normal <- function() prior("normal", list(0, 1))
.fi_point <- function(x) prior("point", list(x))
.fi_spike <- function(p) prior_spike_and_slab(prior("beta", list(1.5, 2)), .fi_point(p))

.fi_cdf <- function(law, x){
  if(!is.prior.mixture(law)) return(mcdf(law, x))
  weights <- vapply(law, .prior_model_weight, numeric(1))
  sum(weights * vapply(law, mcdf, numeric(1), q = x)) / sum(weights)
}

test_that("a declaration supplies whole-term gates without replacing the coefficient priors", {

  set.seed(440)
  d <- data.frame(x = rnorm(70), y = rnorm(70), z = rnorm(70), f = factor(rep(1:3, length.out = 70)))
  common <- prior("beta", list(2, 3))
  select <- formula_inclusion(c("x", "f", "f:x", "poly(y,2)"), common)
  expect_output(print(select), "Shared rate")
  expect_output(print(formula_inclusion(dilution = 1)), "existing gates")
  p <- list(intercept = .fi_normal(), x = .fi_normal(), "poly(y, 2)" = prior("mnormal", list(0, 2, 2)),
            "__default_factor" = prior_factor("mnormal", list(0, 1), contrast = "meandif"), choose = select)
  bound <- JAGS_formula(~ x * f + poly(y, 2), "mu", d, p)
  priors <- bound$prior_list
  joint <- .bt_fi_record(priors)
  expect_identical(joint$mode, "base")
  expect_length(joint$gated, 4L)
  expect_equal(length(.JAGS_prior_coefficient_names("mu_f", .get_spike_and_slab_variable(priors$mu_f))), 2L)
  basis <- grep("BTxFORMx", names(priors), value = TRUE)
  expect_length(basis, 1L)
  expect_equal(.get_spike_and_slab_variable(priors[[basis]])$parameters, p[["poly(y, 2)"]]$parameters)
  draws <- .generate_prior_sample_matrix(priors, 7000L, seed = 6)
  expect_equal(draws[, "mu_x_inclusion"], draws[, "mu_f_inclusion"])
  expect_equal(draws[, paste0(basis, "_inclusion")], draws[, "mu_f_inclusion"])
  for(name in c("mu_f", "mu_x__xXx__f", basis)){
    flags <- draws[, paste0(name, "_indicator")]
    columns <- draws[, .JAGS_prior_coefficient_names(name, .get_spike_and_slab_variable(priors[[name]])), drop = FALSE]
    expect_true(all((rowSums(abs(columns)) == 0) == (flags == 0)))
  }
  expect_lt(abs(mean(draws[, "mu_x_indicator"] * draws[, "mu_f_indicator"]) - 2 * 3 / (5 * 6)), 0.035)
  event <- .condition_event(priors, c("mu_f", "mu_x"), "AND")
  conditioned <- .condition_event_model_options(priors, event)
  expect_equal(conditioned$event_probability, 2 * 3 / (5 * 6))
  expect_equal(.bt_fi_probability(conditioned$prior_lists[[1]][[basis]]), 4 / 7)
  p$choose <- formula_inclusion(c("x", "f"), list(f = .fi_point(0.7), x = .fi_point(0.2)))
  priors <- JAGS_formula(~ x * f + poly(y, 2), "mu", d, p)$prior_list
  expect_equal(.bt_fi_probability(priors$mu_x), 0.2)
  expect_equal(.bt_fi_probability(priors$mu_f), 0.7)
})

test_that("existing owners preserve their label weights and omitted exponents inherit", {

  set.seed(991)
  d <- data.frame(x = rnorm(40), y = rnorm(40), z = rnorm(40))
  d$y <- d$y + 3 * d$x
  p <- list(intercept = .fi_normal(),
            x = prior_spike_and_slab(.fi_normal(), .fi_point(0.4)),
            y = prior_mixture(list(.fi_point(0), .fi_normal(), prior("normal", list(0, 2), prior_weights = 2)),
                              components = c("null", "alternative", "alternative")),
            selection = formula_inclusion(dilution = 1))
  bound <- JAGS_formula(~ x + y, "mu", d, p)
  D <- 1 - cor(d$x, d$y)^2
  Z <- 1 - 0.4 * 0.75 * (1 - D)
  py <- 0.75 * (0.6 + 0.4 * D) / Z
  expect_equal(attr(bound$prior_list$mu_y, "prior_weights"), c(1 - py, py / 3, 2 * py / 3))
  components <- .plot_prior_mixture_components(bound$prior_list$mu_y)
  expect_equal(vapply(components, .prior_model_weight, numeric(1)), c(1 - py, py / 3, 2 * py / 3))
  expect_equal(.bt_fi_probability(bound$prior_list$mu_x), 0.4 * (0.25 + 0.75 * D) / Z)
  expect_match(print(bound$prior_list$mu_x, silent = TRUE), "inclusion probability")
  alt <- p
  alt$y <- prior_mixture(list(.fi_point(0), prior("normal", list(0, 2), prior_weights = 2), .fi_normal()),
                         components = c("alternative", "null", "alternative"))
  priors <- JAGS_formula(~ x + y, "mu", d, alt)$prior_list
  event <- .condition_event(priors, "mu_y", "AND")
  conditioned <- .condition_event_model_options(priors, event)
  expect_equal(conditioned$event_probability, (1 - py) + py / 3)
  expect_identical(.bt_fi_info(conditioned$prior_lists[[1]]$mu_y)$source_labels, c(1L, 3L))
  sampled <- .generate_prior_sample_matrix(conditioned$prior_lists[[1]], 4000L, seed = 984)
  expect_true(all(sampled[, "mu_y_indicator"] %in% 1:2))
  expect_true(all((sampled[, "mu_y_indicator"] == 2) == (sampled[, "mu_y"] != 0)))
  expect_lt(abs(mean(sampled[, "mu_y"] != 0 & sampled[, "mu_x_indicator"] == 1) -
                (0.4 * 0.25 * D / Z) / conditioned$event_probability), 0.05)
  p$R2 <- prior_R2(terms = "z", inclusion = .fi_point(0.3), model = R2_model(sigma = 1))
  joint <- .bt_fi_record(JAGS_formula(~ x + y + z, "mu", d, p)$prior_list)
  p$R2$dilution <- 0
  expect_error(JAGS_formula(~ x + y + z, "mu", d, p), "conflicting", class = "BayesTools_formula_inclusion_invalid")
  p$R2$dilution <- 1
  p$selection <- NULL
  inherited <- .bt_fi_record(JAGS_formula(~ x + y + z, "mu", d, p)$prior_list)
  expect_equal(joint$log_prob, inherited$log_prob)
  for(term in c("x", "y", "z")){
    p$selection <- formula_inclusion(term, .fi_point(0.1))
    expect_error(JAGS_formula(~ x + y + z, "mu", d, p), "owned by both", class = "BayesTools_formula_inclusion_invalid")
  }
  expect_error(formula_inclusion("x"), class = "BayesTools_formula_inclusion_invalid")
  expect_error(formula_inclusion(c("x", "z"), list(x = .fi_point(0.5))), class = "BayesTools_formula_inclusion_invalid")
  expect_error(formula_inclusion(c("poly(x,2)", "poly(x, 2)"), .fi_point(0.5)),
               class = "BayesTools_formula_inclusion_invalid")
  aliased <- list(intercept = .fi_normal(), z = .fi_normal(),
                  selection = formula_inclusion("z", .fi_point(0.5), 1),
                  R2 = prior_R2(terms = c("x", "y"), total = .fi_spike(0.5),
                                inclusion = list(x = .fi_point(0.5)), model = R2_model(sigma = 1)))
  expect_error(JAGS_formula(~ x + y + z, "mu", transform(d, y = x), aliased),
               "cannot be included under the slab", class = "BayesTools_R2_invalid")
})

test_that("the joint table protects two spikes with weighted geometry and partial budget gating", {

  set.seed(441)
  d <- as.data.frame(matrix(rnorm(500), 100, 5, dimnames = list(NULL, c("u", "v", "x", "y", "z"))))
  d$x <- d$x + 3 * d$u
  d$z <- d$z - 2 * d$v
  d$w <- rep(1:4, 25)
  model <- R2_model(weights = "w", sigma = 1)
  for(action in c("remove", "redistribute")){
    p <- list(intercept = .fi_normal(), u = .fi_normal(),
              selection = formula_inclusion("u", .fi_point(0.5), 1.5),
              first = prior_R2(terms = c("x", "y"), inclusion = .fi_point(0.3), total = .fi_spike(0.4),
                               gate_action = action, model = model),
              second = prior_R2(terms = c("v", "z"), inclusion = list(z = .fi_point(0.6)),
                                total = .fi_spike(0.7), gate_action = action, model = model))
    bound <- JAGS_formula(~ u + v + x + y + z, "mu", d, p)
    priors <- bound$prior_list
    joint <- .bt_fi_record(priors)
    expect_equal(nrow(joint$G), 64L)
    C <- cor(d[rep(seq_len(nrow(d)), d$w), 1:5])
    G <- joint$G
    B <- joint$B
    on <- cbind(u = G[, "u"], v = B[, "second"], x = G[, "x"] & B[, "first"],
                y = G[, "y"] & B[, "first"], z = G[, "z"] & B[, "second"])
    D <- apply(on, 1L, function(g) if(any(g)) det(C[g, g, drop = FALSE]) else 1)
    count <- G[, "x"] + G[, "y"]
    raw <- (count > 0) * 0.3^count * 0.7^(2 - count) * ifelse(G[, "z"], 0.6, 0.4)
    q <- raw * D^1.5
    for(first in c(TRUE, FALSE)) for(second in c(TRUE, FALSE)){
      keep <- B[, "first"] == first & B[, "second"] == second
      mass <- (if(first) 0.4 else 0.6) * (if(second) 0.7 else 0.3)
      q[keep] <- mass * q[keep] / sum(q[keep])
    }
    expect_equal(exp(joint$log_prob), q, tolerance = 1e-12)
    expect_equal(.bt_fi_probability(priors$mu_u), sum(q[on[, "u"]]))
    # Conditional on x being open, its share is one if y is closed and
    # Uniform(0,1) if both are open. Under removal, with just one open
    # term its full-model share S is Uniform(0,1), and the realized total
    # is r*S / (1-r+r*S). Under redistribution it stays r.
    core <- priors$mu_first
    x <- on[, "x"]
    y <- on[, "y"]
    cut <- 0.3
    share_cdf <- cut * sum(q[x & y]) / sum(q[x])
    expect_equal(.fi_cdf(.bt_R2_core_share_law(core, "x"), cut), share_cdf, tolerance = 1e-10)
    full <- pbeta(cut, 1.5, 2)
    single <- if(action == "redistribute") full else integrate(function(S){
      pbeta(cut / (cut + (1 - cut) * S), 1.5, 2)
    }, 0, 1, rel.tol = 1e-11)$value
    expected <- sum(q[!x & !y]) + sum(q[x & y]) * full + sum(q[x != y]) * single
    expect_equal(.fi_cdf(.bt_R2_core_total_law(core), cut), expected, tolerance = 1e-8)
    for(rule in c("AND", "OR")){
      event <- .condition_event(priors, c("mu_u", "mu_x"), rule)
      conditioned <- .condition_event_model_options(priors, event)
      keep <- if(rule == "AND") on[, "u"] & on[, "x"] else on[, "u"] | on[, "x"]
      expect_equal(conditioned$event_probability, sum(q[keep]))
    }
    draws <- .generate_prior_sample_matrix(priors, 5000L, seed = 45)
    expect_lt(abs(mean(draws[, "mu_first"] <= cut) - expected), 0.04)
    records <- .bt_R2_budget_records(priors)
    record <- Filter(function(record) record$name == "first", records)[[1L]]
    shares <- .bt_R2_share_values(record, draws)
    expect_equal(is.na(shares[, 1]), draws[, "mu_first_open[1]"] == 0)
    expect_lt(abs(mean(shares[, 1] <= cut, na.rm = TRUE) - share_cdf), 0.08)
    expect_true(all(draws[, "mu_first_gate[1]"] + draws[, "mu_first_gate[2]"] > 0))
    expect_lt(abs(mean(draws[, "mu_first_indicator"] * draws[, "mu_second_indicator"]) - 0.28), 0.04)
    expect_lt(abs(mean(draws[, "mu_u_indicator"] * draws[, "mu_first_open[1]"]) -
                    sum(q[on[, "u"] & on[, "x"]])), 0.04)
  }
})

test_that("large protected formula laws match independent configuration probabilities", {

  set.seed(69)
  d <- as.data.frame(matrix(rnorm(100 * 13), 100, 13, dimnames = list(NULL, paste0("x", 1:13))))
  d$x12 <- d$x12 + 2 * d$x1
  p <- list(intercept = .fi_normal(), "__default_continuous" = .fi_normal(),
            selection = formula_inclusion(names(d)[1:10], prior("beta", list(2, 3)), 1),
            signal = prior_R2(terms = names(d)[11:13], inclusion = prior("beta", list(1, 2)),
                              total = .fi_spike(0.4), model = R2_model(sigma = 1)))
  f <- reformulate(names(d))
  bound <- JAGS_formula(f, "mu", d, p)
  priors <- bound$prior_list
  core <- priors$mu_signal
  joint <- .bt_fi_record(priors)
  expect_identical(joint$mode, "active")
  expect_equal(bound$data$mu_selection_gate_tilt, 0)
  G <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), 13L)))
  s <- rowSums(G[, 1:10])
  t <- rowSums(G[, 11:13])
  raw <- exp(lbeta(2 + s, 13 - s) - lbeta(2, 3) + lbeta(1 + t, 5 - t) - lbeta(1, 2)) * (t > 0)
  raw <- raw / sum(raw)
  C <- cor(d)
  det_active <- function(g) if(any(g)) det(C[g, g, drop = FALSE]) else 1
  slab <- raw * apply(G, 1, det_active)
  off <- raw * apply(G, 1, function(g) det_active(g & seq_len(13) <= 10))
  expect_equal(exp(joint$normalizers), c(sum(off), sum(slab)), tolerance = 1e-10)
  slab <- slab / sum(slab)
  off <- off / sum(off)
  prob <- 0.4 * slab + 0.6 * off
  expect_equal(.bt_fi_probability(priors$mu_x1), sum(prob[G[, 1]]), tolerance = 1e-10)
  expect_equal(unname(.bt_R2_gate_marginals(core$gates, core$terms)$open),
               unname(0.4 * colSums(G[, 11:13] * slab)), tolerance = 1e-10)
  expect_equal(.bt_R2_large_rate_weights(core), vapply(0:3, function(k) sum(prob[t == k]), numeric(1)))
  states <- .bt_R2_core_states(core)
  expect_equal(sum(states$A * states$prob), 0.4 * sum(slab * t))
  event <- .condition_event(priors, c("mu_x1", "mu_x12"), "AND")
  conditioned <- .condition_event_model_options(priors, event)
  active <- G[, 1] & G[, 12]
  expect_equal(conditioned$event_probability, 0.4 * sum(slab[active]))
  expect_equal(.bt_fi_probability(conditioned$prior_lists[[1]]$mu_x2), sum(slab[active & G[, 2]]) / sum(slab[active]))
  draws <- .generate_prior_sample_matrix(priors, 2000L, seed = 49)
  expect_lt(abs(mean(draws[, "mu_x1_indicator"] * draws[, "mu_signal_open[2]"]) -
                  conditioned$event_probability), 0.07)
  p$selection$dilution <- 0.5
  expect_error(JAGS_formula(f, "mu", d, p), "exact normalizers", class = "BayesTools_formula_inclusion_unavailable")
  p$signal <- NULL
  p$selection <- formula_inclusion(names(d), .fi_point(0.3), 0.5)
  priors <- JAGS_formula(f, "mu", d, p)$prior_list
  expect_match(print(priors$mu_x1, silent = TRUE), "unavailable")
  expect_error(.generate_prior_sample_matrix(priors, 5L), class = "BayesTools_formula_inclusion_unavailable")
})

test_that("a fitted formula keeps its gate law and rejects a different joint design", {

  set.seed(785)
  d <- data.frame(x = rnorm(40), y = rnorm(40))
  p <- list(intercept = .fi_normal(), x = .fi_normal(), y = .fi_normal(),
            membership = formula_inclusion(c("x", "y"), .fi_point(0.5), 1))
  bound <- JAGS_formula(~ x + y, "mu", d, p)
  draws <- .generate_prior_sample_matrix(bound$prior_list, 20L, seed = 49)
  first <- JAGS_formula_draws(draws, ~ x + y, "mu", d, p)
  carried <- unserialize(serialize(first, NULL))
  expect_no_error(JAGS_formula_draws(carried, ~ x + y, "mu", d[40:1, ], p))
  changed <- transform(d, x = x + 3 * y)
  expect_error(JAGS_formula_draws(carried, ~ x + y, "mu", changed, p), class = "BayesTools_refit_required")
  expect_error(.prior_linear_combination_density(bound$prior_list, c(mu_x = 1, mu_y = 1)),
               class = "BayesTools_formula_inclusion_unavailable")
  p$membership$dilution <- 1e308
  expect_error(JAGS_formula(~ x + y, "mu", transform(d, y = x + 0.1 * y), p),
               class = "BayesTools_formula_inclusion_unavailable")
})

test_that("a protected budget selects its own columns, irrespective of declaration order", {

  set.seed(91)
  Q <- qr.Q(qr(cbind(1, matrix(rnorm(90), 30, 3))))[, -1L]
  d <- data.frame(x = Q[, 1L], y = Q[, 2L], z = 0.8 * Q[, 1L] + 0.6 * Q[, 3L])
  p <- list(intercept = .fi_normal(), z = .fi_normal(), selection = formula_inclusion("z", .fi_point(0.5), 1),
            second = prior_R2(terms = "y", total = .fi_spike(0.4), model = R2_model(sigma = 1)),
            first = prior_R2(terms = "x", total = .fi_spike(0.4), model = R2_model(sigma = 1)))
  for(spec in list(p, rev(p))){
    joint <- .bt_fi_record(JAGS_formula(~ x + y + z, "mu", d, spec)$prior_list)
    keep <- joint$B[, "first"] & !joint$B[, "second"]
    q <- exp(joint$log_prob)
    expect_equal(sum(q[keep & joint$G[, "z"]]) / sum(q[keep]), 0.36 / 1.36)
    keep <- !joint$B[, "first"] & joint$B[, "second"]
    expect_equal(sum(q[keep & joint$G[, "z"]]) / sum(q[keep]), 0.5)
  }
})

test_that("all four large protected normalizers include the ungated slab directions", {

  set.seed(856)
  d <- as.data.frame(matrix(rnorm(1300), 100, 13, dimnames = list(NULL, paste0("x", 1:13))))
  d$x11 <- d$x11 - 1.3 * d$x1
  d$x13 <- d$x13 + 1.7 * d$x11
  p <- list(intercept = .fi_normal(), "__default_continuous" = .fi_normal(),
            selection = formula_inclusion(names(d)[1:9], .fi_point(0.5), 1),
            second = prior_R2(terms = c("x12", "x13"), inclusion = list(x12 = .fi_point(0.6)),
                              total = .fi_spike(0.7), model = R2_model(sigma = 1)),
            first = prior_R2(terms = c("x10", "x11"), inclusion = list(x10 = .fi_point(0.3)),
                             total = .fi_spike(0.4), model = R2_model(sigma = 1)))
  o <- JAGS_formula(reformulate(names(d)), "mu", d, p)
  joint <- .bt_fi_record(o$prior_list)
  expect_identical(joint$mode, "active")
  C <- cor(d)
  G <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), 11L)))
  raw <- 0.5^9 * ifelse(G[, 10], 0.3, 0.7) * ifelse(G[, 11], 0.6, 0.4)
  expected <- numeric(4L)
  p1 <- p10 <- 0
  for(first in c(FALSE, TRUE)) for(second in c(FALSE, TRUE)){
    flags <- cbind(G[, 1:9], first & G[, 10], first, second & G[, 11], second)
    D <- apply(flags, 1, function(g) if(any(g)) det(C[g, g, drop = FALSE]) else 1)
    i <- 1 + sum(c(first = first, second = second)[joint$protected] * c(1, 2))
    expected[i] <- sum(raw * D)
    mass <- (if(first) 0.4 else 0.6) * (if(second) 0.7 else 0.3)
    conditional <- mass * raw * D / expected[i]
    p1 <- p1 + sum(conditional[flags[, 1]])
    p10 <- p10 + sum(conditional[flags[, 10]])
  }
  expect_equal(exp(joint$normalizers), expected, tolerance = 1e-10)
  expect_equal(o$data$mu_selection_gate_offset, 1 + log(expected) - min(log(expected)))
  expect_equal(.bt_fi_probability(o$prior_list$mu_x1), p1)
  core <- o$prior_list$mu_first
  expect_equal(.bt_R2_gate_marginals(core$gates, core$terms)$open[["x10"]], p10)
})

test_that("a regularized factor uses the joint gates in draws and projected measures", {

  set.seed(917)
  d <- data.frame(f = factor(rep(c("A", "B", "C"), 10)))
  d$x <- as.integer(d$f) + 0.3 * rnorm(30)
  pool <- prior_regularized("lasso", scale = 0.4, contrast = "orthonormal")
  slope <- JAGS_formula(~ f, "mu", d, list(intercept = .fi_point(0), pool = pool))$prior_list$mu_f
  for(gated in list(prior_spike_and_slab(slope, .fi_point(0.5)),
                    prior_mixture(list(slope, .fi_point(0)), is_null = c(FALSE, TRUE)))){
    p <- list(intercept = .fi_normal(), f = gated, x = .fi_normal(), choose = formula_inclusion("x", .fi_point(0.5), 1))
    o <- JAGS_formula(~ f + x, "mu", d, p)
    # The squared residual length after projecting x on the factor is
    # the determinant penalty for including both terms.
    D <- sum((d$x - ave(d$x, d$f))^2) / sum((d$x - mean(d$x))^2)
    both <- D / (3 + D)
    included <- (1 + D) / (3 + D)
    s <- .generate_prior_sample_matrix(o$prior_list, 5000L, seed = 441)
    f <- s[, "mu_f_indicator"] == 1
    expect_lt(abs(mean(f) - included), 0.04)
    expect_lt(abs(mean(f & s[, "mu_x_indicator"] == 1) - both), 0.025)
    expect_true(all(s[!f, c("mu_f[1]", "mu_f[2]")] == 0))
    direction <- c("mu_f[1]" = -1, "mu_f[2]" = 1)
    context <- .prior_density_context(o$prior_list, names(direction), n_grid = 32L)
    measure <- .prior_density_from_context(context, direction)
    expect_equal(measure$points, data.frame(x = 0, p = 1 - included))
    projected <- .bt_regularized_project_component(o$prior_list$mu_f, 1:2, c(-1, 1))
    expect_equal(.bt_fi_info(projected)$prob, included)
  }
})

test_that("an OR hypothesis keeps all the indexed zero columns of a closed polynomial", {

  set.seed(917)
  d <- data.frame(x = rnorm(30), z = rnorm(30))
  for(omega in c(0, 1)){
    p <- list(intercept = .fi_normal(), z = .fi_normal(), "poly(x, 2)" = prior("mnormal", list(0, 1, 2)),
              choose = formula_inclusion(c("poly(x, 2)", "z"), .fi_point(0.5), omega))
    bound <- JAGS_formula(~ poly(x, 2) + z, "mu", d, p)
    basis <- grep("BTxFORMx", names(bound$prior_list), value = TRUE)
    indexed <- paste0(basis, "[", 1:2, "]")
    columns <- c(indexed, "mu_z")
    context <- .prior_density_conditional_context(bound$prior_list, columns, c(basis, "mu_z"), "OR")
    closed <- Filter(function(priors) is.prior.point(priors[[basis]]), context$prior_lists)
    expect_length(closed, 1L)
    expect_identical(.bt_prior_sample_names(closed[[1L]][[basis]], basis), indexed)
    samples <- .hypothesis_prior_samples_from_conditional_context(context, 1000L)
    expect_identical(colnames(samples), columns)
    expect_true(all(is.finite(samples)))
    off <- samples[, indexed[1L]] == 0
    expect_true(any(off) && any(!off))
    expect_identical(samples[, indexed[2L]] == 0, off)
    expect_true(all(samples[off, "mu_z"] != 0))
  }
})
