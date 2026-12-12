skip_if_not_test_profile("unit")

.large_design <- function(K = 13L){

  set.seed(732)
  x <- matrix(stats::rnorm(90 * K), 90, K, dimnames = list(NULL, paste0("x", seq_len(K))))
  x[, 2] <- x[, 2] * 0.6 + x[, 1]
  as.data.frame(x)
}

.large_priors <- function(omega = 1, shared = TRUE, spike = FALSE, inclusion = NULL, weights = NULL){

  total <- prior("beta", list(1.5, 2))
  if(spike) total <- prior_spike_and_slab(total, prior_inclusion = prior("spike", list(0.4)))
  if(is.null(inclusion)){
    inclusion <- if(shared) prior("beta", list(1.3, 2.4)) else prior("spike", list(0.45))
  }
  list(intercept = prior("normal", list(0, 1)),
       R2 = prior_R2(total = total, inclusion = inclusion, dilution = omega,
                     model = R2_model(sigma = 1, weights = weights)))
}

.large_fit <- function(d, priors, n = 300L){

  JAGS_fit(model_syntax = "model{ }", data = list(), prior_list = list(),
           formula_list = list(mu = stats::reformulate(names(d))), formula_data_list = list(mu = d),
           formula_prior_list = list(mu = priors), parallel = FALSE, chains = 2,
           adapt = 100, burnin = 150, sample = n, seed = 198)
}

test_that("a large scalar tilt gives the exact size, event, and shared-rate laws", {

  d <- .large_design()
  K <- ncol(d)
  G <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), K)))
  size <- rowSums(G)
  # An independent determinant of each residual correlation submatrix.
  C <- stats::cor(d)
  D <- apply(G, 1L, function(g) if(any(g)) det(C[g, g, drop = FALSE]) else 1)
  for(shared in c(TRUE, FALSE)) for(spike in c(TRUE, FALSE)){
    p <- .large_priors(shared = shared, spike = spike)
    result <- JAGS_formula(stats::reformulate(names(d)), "mu", d, p)
    core <- result$prior_list$mu_R2
    expect_null(core$gates$dilution$gates)
    expect_true(.JAGS_prior_list_uses_BayesTools_module(result$prior_list))
    expect_equal(result$data$mu_R2_gate_tilt, 0)
    base <- if(shared) exp(lbeta(1.3 + size, 2.4 + K - size) - lbeta(1.3, 2.4)) else
      0.45^size * 0.55^(K - size)
    if(spike) base[size == 0] <- 0
    q <- base * D / sum(base * D)
    on <- if(spike) 0.4 else 1
    expect_lt(max(abs(.bt_R2_gate_configuration_probability(core$gates, G) - q)), 1e-12)
    marginals <- .bt_R2_gate_marginals(core$gates, core$terms)
    expect_lt(max(abs(marginals$open - on * colSums(G * q))), 1e-12)
    expect_equal(marginals$budget, on * sum(q[size > 0]), tolerance = 1e-12)
    event <- G[, 1] & !G[, 2]
    pattern <- .bt_R2_condition_core(core, c(x1 = TRUE, x2 = FALSE))
    expect_equal(pattern$pattern$mass, on * sum(q[event]), tolerance = 1e-12)
    states <- .bt_R2_core_states(pattern)
    expect_equal(sum(states$prob), 1, tolerance = 1e-12)
    expect_equal(sum(states$prob * states$A), sum(q[event] * size[event]) / sum(q[event]), tolerance = 1e-12)
    if(shared){
      sizes <- vapply(0:K, function(k) sum(q[size == k]), numeric(1))
      expect_equal(.bt_R2_large_rate_weights(core), sizes, tolerance = 1e-12)
      rate <- .bt_R2_dilution_rate_law(core)
      weights <- vapply(rate, function(x) x$prior_weights, numeric(1))
      expect_equal(sum(weights * vapply(rate, mean, numeric(1))) / sum(weights),
                   sum(sizes * (1.3 + 0:K) / (1.3 + 2.4 + K)), tolerance = 1e-12)
    }
    # The spike leaves the tilted raw gates intact even when every
    # realized flag is closed. Six binomial SE for the independent draws.
    if(spike){
      closed <- .bt_R2_condition_core(core, logical(), FALSE)
      sampled <- .bt_R2_core_draws(closed, 500L)
      nodes <- .bt_R2_core_nodes(core)
      expect_true(all(sampled[, nodes$open] == 0))
      expect_true(all(rowSums(sampled[, nodes$gates]) > 0))
      expect_lt(max(abs(colMeans(sampled[, nodes$gates]) - colSums(G * q))), 6 * 0.5 / sqrt(500))
    }
    selected <- .bt_R2_core_draws(pattern, 100L)
    expect_true(all(selected[, "mu_R2_open[1]"] == 1 & selected[, "mu_R2_open[2]"] == 0))
  }
})

test_that("a spiked budget projects out always-open terms without renormalizing", {

  d <- .large_design(14L)
  inclusion <- stats::setNames(lapply(seq_len(13L), function(i) prior("spike", list(0.5))), names(d)[1:13])
  p <- .large_priors(spike = TRUE, inclusion = inclusion)
  core <- JAGS_formula(stats::reformulate(names(d)), "mu", d, p)$prior_list$mu_R2
  S <- core$gates$dilution$gram
  expect_equal(diag(S), unname(1 - stats::cor(d)[1:13, 14]^2), tolerance = 1e-12)
  mass <- .bt_R2_gate_configuration_probability(core$gates, rbind(rep(FALSE, 13), diag(13) > 0))
  expect_equal(mass[-1] / mass[1], diag(S), tolerance = 1e-12)
  expect_equal(.bt_R2_gate_marginals(core$gates, core$terms)$open[["x14"]], 0.4)
})

test_that("mutually orthogonal groups combine before integrating a shared rate", {

  d <- .large_design()
  columns <- qr.Q(qr(cbind(1, as.matrix(d))))[, -1L]
  columns[, 2] <- 2 * columns[, 1] + columns[, 2]
  columns[, 4] <- columns[, 4] + columns[, 3]
  d[] <- as.data.frame(columns)
  core <- JAGS_formula(stats::reformulate(names(d)), "mu", d, .large_priors(omega = 2.4))$prior_list$mu_R2
  expect_equal(length(core$gates$dilution$groups), 11)
  G <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), 13L)))
  D <- 0.2^(G[, 1] * G[, 2]) * 0.5^(G[, 3] * G[, 4])
  w <- exp(lbeta(1.3 + rowSums(G), 2.4 + 13 - rowSums(G))) * D^2.4
  expect_lt(max(abs(.bt_R2_gate_configuration_probability(core$gates, G) - w / sum(w))), 1e-12)
  q <- colSums(G * w) / sum(w)
  expect_lt(max(abs(.bt_R2_gate_marginals(core$gates, core$terms)$open - q)), 1e-12)
  sampled <- .bt_R2_core_draws(core, 1000L)
  expect_lt(max(abs(colMeans(sampled[, .bt_R2_core_nodes(core)$open]) - q)), 6 * 0.5 / sqrt(1000))
})

test_that("posterior-only calls work without an exact prior provider", {

  skip_if_not_installed("rjags")
  d <- .large_design()
  p <- .large_priors(omega = 0.5)
  fit <- .large_fit(d, p)
  expect_s3_class(fit, "BayesTools_fit")
  catalog <- parameter_catalog(fit)
  selection <- parameter_catalog_resolve(catalog, "mu_x1")
  states <- parameter_gate_states(fit, selection)
  expect_true(states$known)
  expect_null(states$prior_atoms)
  draws <- as.matrix(parameter_draws(fit, selection))
  expect_true(all(draws[!states$event, ] == 0))
  estimates <- JAGS_estimates_table(fit)
  diagnostics <- attr(estimates, "dilution_diagnostics")
  expect_equal(nrow(diagnostics), 2 * ncol(d))
  for(i in 1:2){
    chain <- as.matrix(fit$mcmc[[i]])[, "mu_R2_open[1]"]
    row <- diagnostics[diagnostics$term == "x1" & diagnostics$chain == i, ]
    expect_equal(row$occupancy, mean(chain))
    expect_equal(row$transitions, sum(diff(chain) != 0))
  }
  expect_no_error(JAGS_estimates_table(fit, conditional = TRUE))
  expect_error(JAGS_inference_table(fit), class = "BayesTools_R2_dilution_prior_unavailable")
  expect_error(parameter_prior_density(fit, selection), class = "BayesTools_R2_dilution_prior_unavailable")
  expect_error(.bt_R2_core_draws(attr(fit, "prior_list")$mu_R2, 1L),
               class = "BayesTools_R2_dilution_prior_unavailable")
})

test_that("a weighted large budget replays the projected design and refuses changed redundancy", {

  d <- .large_design()
  f <- stats::reformulate(names(d))
  d$w <- rep(1:3, length.out = nrow(d))
  p <- .large_priors(weights = "w")
  fit <- JAGS_formula(f, "mu", d, p)
  core <- fit$prior_list$mu_R2
  rows <- d[rep(seq_len(nrow(d)), d$w), ]
  repeated <- JAGS_formula(f, "mu", rows, .large_priors())$prior_list$mu_R2
  expect_equal(.bt_R2_gate_marginals(core$gates, core$terms),
               .bt_R2_gate_marginals(repeated$gates, repeated$terms), tolerance = 1e-12)
  raw <- .generate_prior_sample_matrix(fit$prior_list, 20L, seed = 41L)
  carry <- function(draws, data) JAGS_formula_draws(draws, f, "mu", data, p)
  first <- carry(raw, d)
  expect_no_error(carry(first, d[nrow(d):1, ]))
  changed <- d
  # The same weighted marginal of each term, a different cross-correlation.
  same <- which(d$w == 1L)
  changed$x2[same] <- rev(d$x2[same])
  expect_error(carry(first, changed), class = "BayesTools_refit_required")
  for(name in core$gates$dilution$data_names){
    expect_error(.bt_R2_dilution_check_fit_names(list(mu = fit), stats::setNames(list(1), name), "model{ }"),
                 class = "BayesTools_R2_invalid")
  }
})

test_that("a multi-column block enters a component as one gate", {

  set.seed(561)
  f <- factor(rep(1:3, each = 30))
  B <- qr.Q(qr(cbind(stats::model.matrix(~ f), matrix(stats::rnorm(90 * 12), 90))))
  d <- data.frame(f = f, B[, 4:15])
  d[, 2] <- d[, 2] + B[, 2]
  p <- .large_priors(omega = 2, shared = FALSE)
  x <- JAGS_formula(stats::reformulate(names(d)), "mu", d, p)
  core <- x$prior_list$mu_R2
  expect_equal(length(core$gates$dilution$owner), 14L)
  # Half of the first slope's squared length belongs to the factor.
  # Their joint state weighs (1/2)^2 times the independent mass.
  q <- .45
  ref <- (q * (1 - q) + q^2 / 4) / (1 - q^2 + q^2 / 4)
  m <- .bt_R2_gate_marginals(core$gates, core$terms)$open
  expect_equal(unname(m), c(ref, ref, rep(q, 11)), tolerance = 1e-12)
})

test_that("many simultaneous inclusion conditions do not enumerate a full table", {

  d <- .large_design(20L)
  p <- JAGS_formula(stats::reformulate(names(d)), "mu", d, .large_priors(spike = TRUE))$prior_list
  terms <- paste0("mu_", names(d))
  core <- p$mu_R2
  mass <- function(rule) .condition_event_model_options(p, .condition_event(p, terms, rule))
  both <- mass("AND")
  expect_equal(both$event_probability, 0.4 * .bt_R2_gate_configuration_probability(core$gates, rep(TRUE, 20)),
               tolerance = 1e-12)
  expect_length(both$prior_lists, 1)
  either <- mass("OR")
  expect_equal(either$event_probability, 0.4, tolerance = 1e-12)
  expect_length(either$prior_lists, 20)
})

test_that("a redistributing total with a common law does not need the free concentration sums", {

  d <- .large_design()
  budget <- prior_R2(terms = names(d), total = prior("beta", list(1.5, 2)),
                     allocation = R2_dirichlet(seq(1, 2, length.out = ncol(d))),
                     inclusion = prior("beta", list(1.3, 2.4)), gate_action = "redistribute",
                     dilution = 1, model = R2_model(sigma = 1))
  result <- JAGS_formula(stats::reformulate(names(d)), "mu", d,
                         list(intercept = prior("normal", list(0, 1)), R2 = budget))
  core <- result$prior_list$mu_R2
  m <- .bt_R2_gate_marginals(core$gates, core$terms)
  expect_equal(mcdf(core, 0.3), m$null + m$budget * stats::pbeta(0.3, 1.5, 2), tolerance = 1e-12)
  expect_error(.bt_R2_core_share_law(core, "x1"), class = "BayesTools_R2_dilution_prior_unavailable")
})

test_that("a live active-Gram fit keeps both the spike rate and the raw tilted gates", {

  skip_if_not_installed("rjags")
  d <- .large_design()
  fit <- .large_fit(d, .large_priors(shared = FALSE, spike = TRUE), n = 1500L)
  expect_s3_class(fit, "BayesTools_fit")
  draws <- as.matrix(fit$mcmc)
  indicator <- draws[, "mu_R2_indicator"]
  raw <- draws[, paste0("mu_R2_gate[", 1:13, "]")]
  realized <- draws[, paste0("mu_R2_open[", 1:13, "]")]
  expect_true(all(rowSums(raw) > 0))
  expect_true(all(realized == indicator * raw))
  # Independent reference from det(I - P + sqrt(P) C sqrt(P)).
  C <- stats::cor(d)
  p <- rep(0.45, 13)
  Z <- function(q) det(diag(1 - q) + tcrossprod(sqrt(q)) * C)
  ref <- p[1L] * Z(replace(p, 1L, 1)) / (Z(p) - prod(1 - p))
  expect_equal(JAGS_inference_table(fit)["(mu) x1", "prior_prob"], 0.4 * ref, tolerance = 1e-12)
  # Batch-means uncertainty for the spike and each joint event.
  event <- cbind(indicator, (1 - indicator) * raw[, 1L], indicator * raw[, 1L])
  means <- rowsum(event, rep(1:30, each = 100)) / 100
  se <- apply(means, 2, stats::sd) / sqrt(30)
  expect_true(all(abs(colMeans(event) - c(0.4, 0.6 * ref, 0.4 * ref)) < 6 * se))
})
