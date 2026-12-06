skip_if_not_test_profile("unit")

# gate_action of R-squared budgets: under "remove" (the default) a model that
# lacks some units of the budget (closed gates, the spike of the total, terms
# that the formula lacks or excludes) keeps the prior of the full model, the
# open units holding W phi_u of the full-model allocation; "redistribute" is
# the model of BayesTools 0.5.0 (the shares of the missing units are
# redistributed over the units of the model).

.R2_action_fit_data <- function(){
  set.seed(11)
  data <- data.frame(x = stats::rnorm(60), z = stats::rnorm(60), f = factor(rep(c("a", "b", "c"), 20)),
                     w = stats::rnorm(60))
  data$y <- 0.5 * data$x + 0.4 * (data$f == "b") + stats::rnorm(60)
  data
}
.R2_action_bind <- function(budget, formula = ~ x + z + f, extra = list(), data = .R2_action_fit_data()){
  JAGS_formula(formula, "mu", data, c(list(intercept = prior("normal", list(0, 1)), R2 = budget), extra))$prior_list
}
# Joint prior draws of a bound budget with its coefficients (the registered
# nodes evaluated on the draws of the core).
.R2_action_prior_draws <- function(prior_list, n){
  core_name <- names(Filter(is.prior.R2_budget, prior_list))[[1L]]
  draws <- .bt_R2_budget_registry_draws(new.env(), prior_list, core_name, n)
  for(term in names(prior_list)[vapply(prior_list, is.prior.R2, logical(1))]){
    node <- .bt_dnode_R2_coefficient(term, prior_list[[term]])
    values <- .bt_deterministic_node_evaluate(node, .bt_deterministic_lookup(draws, list()))
    values <- matrix(values, nrow = n, dimnames = list(NULL, .bt_R2_coefficient_names(prior_list[[term]], term)))
    draws <- cbind(draws, values)
  }
  draws
}

test_that("prior_R2() stores, prints and validates gate_action; a budget without the field redistributes", {

  default <- prior_R2()
  expect_identical(default$gate_action, "remove")
  expect_identical(.bt_R2_gate_action(default), "remove")
  # "redistribute" leaves the budget as before the option (no field)
  redistribute <- prior_R2(gate_action = "redistribute")
  expect_false("gate_action" %in% names(redistribute))
  expect_identical(.bt_R2_gate_action(redistribute), "redistribute")
  stripped <- default
  stripped$gate_action <- NULL
  expect_identical(.bt_R2_gate_action(stripped), "redistribute")
  expect_identical(stripped, redistribute)

  expect_output(print(default), "gate action: remove (a model without some terms keeps the prior of the full model",
                fixed = TRUE)
  expect_output(print(redistribute), "gate action: redistribute", fixed = TRUE)
  expect_error(prior_R2(gate_action = "drop"), class = "BayesTools_R2_invalid")
  expect_error(prior_R2(gate_action = c("redistribute", "remove")), class = "BayesTools_R2_invalid")
  expect_error(prior_R2(gate_action = NA_character_), class = "BayesTools_R2_invalid")
})

test_that("'redistribute' compiles the model text of BayesTools 48862e58 bit for bit; a complete ungated budget is the same under both actions", {

  # the references hold the numbers of the design maps as printed on Windows
  skip_on_os(c("mac", "linux", "solaris"))
  reference <- function(name){
    paste(readLines(test_path("..", "results", "R2-gate-action", paste0(name, ".txt")), warn = FALSE), collapse = "\n")
  }
  for(name in names(.R2_action_cases)){
    text <- .R2_action_model_text(.R2_action_cases[[name]]("redistribute"))
    expect_identical(text, reference(name), info = name)
  }
  for(name in c("ungated_full", "ungated_full_normal")){
    expect_identical(.R2_action_model_text(.R2_action_cases[[name]]("remove")), reference(name), info = name)
    expect_identical(.R2_action_model_text(.R2_action_cases[[name]](NULL)), reference(name), info = name)
  }
  # the default compiles as "remove": every other case differs from its reference
  for(name in setdiff(names(.R2_action_cases), c("ungated_full", "ungated_full_normal", "gated_linked",
                                                  "gated_conditioning", "gated_fixed_total"))){
    expect_false(identical(.R2_action_model_text(.R2_action_cases[[name]](NULL)), reference(name)), info = name)
  }
})

test_that("'remove' compiles the full-model allocation, the full-model total and the realized total", {

  # x and f gated, z ungated, w absent from the formula (a unit never open)
  prior_list <- .R2_action_bind(prior_R2(terms = c("x", "z", "f", "w"), allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2, w = 1.5)),
    inclusion = list(x = prior("spike", list(0.3)), f = prior("spike", list(0.6)))))
  core <- prior_list$mu_R2
  expect_identical(core$gate_action, "remove")
  expect_identical(core$unit_term, c("x", "z", "f", "w"))
  expect_identical(core$unit_alpha, c(1, 0.5, 2, 1.5))
  syntax <- .bt_R2_core_syntax(core)
  all_eta <- "(prior_par_eta_mu_R2_allocation[1] + prior_par_eta_mu_R2_allocation[2] + prior_par_eta_mu_R2_allocation[3] + prior_par_eta_mu_R2_allocation[4])"
  expect_match(syntax, paste0("mu_R2_allocation[1] <- mu_R2_gate[1] * prior_par_eta_mu_R2_allocation[1] / (", all_eta), fixed = TRUE)
  expect_match(syntax, "mu_R2_allocation[4] <- 0\n", fixed = TRUE)
  expect_match(syntax, "prior_par_eta_mu_R2_allocation[4] ~ dgamma(1.5, 1)", fixed = TRUE)
  expect_match(syntax, "mu_R2_variable ~ dbeta(1, 1)\nmu_R2_full <- mu_R2_variable\n", fixed = TRUE)
  expect_match(syntax, "mu_R2 <- mu_R2_variable * (", fixed = TRUE)
  # the coefficients read the full-model total and the full-model allocation
  expect_match(.JAGS_prior.R2(prior_list$mu_x, "mu_x"),
               "mu_x <- sqrt(mu_R2_variable / (1 - mu_R2_variable) * mu_R2_allocation[1])", fixed = TRUE)
  expect_true("mu_R2_full" %in% .bt_R2_core_monitor(core))

  # with a spike the full-model total is zero where the spike is selected
  spiked <- .R2_action_bind(prior_R2(total = prior_spike_and_slab(prior("beta", list(1, 1)),
    prior_inclusion = prior("spike", list(0.7)))))$mu_R2
  expect_match(.bt_R2_core_syntax(spiked), "mu_R2_full <- mu_R2_variable * mu_R2_indicator\n", fixed = TRUE)
})

test_that("prior draws and fitted draws hold W phi_u for open units, zero for closed units, and the realized total", {

  check <- function(draws, prior_list){
    core <- Filter(is.prior.R2_budget, prior_list)[[1L]]
    nodes <- .bt_R2_core_nodes(core)
    r <- draws[, nodes$variable]
    allocation <- draws[, nodes$allocation, drop = FALSE]
    # every unit holds open_u eta_u / sum(eta); the absent units are zero
    eta <- draws[, nodes$eta, drop = FALSE]
    open <- matrix(.bt_R2_unit_open_values(prior_list$mu_x$gating, .bt_deterministic_lookup(draws, list()), nrow(draws)),
                   nrow = nrow(draws))
    expect_lt(max(abs(allocation - open * eta / rowSums(eta))), 1e-14)
    for(term in c("mu_x", "mu_z", "mu_f")){
      prior <- prior_list[[term]]
      beta <- draws[, .bt_R2_coefficient_names(prior, term), drop = FALSE]
      signal <- rowSums((beta %*% prior$metric) * beta)
      expected <- r / (1 - r) * rowSums(allocation[, prior$units, drop = FALSE])
      expect_lt(max(abs(signal - expected) / pmax(expected, 1e-300)), 1e-12)
      expect_true(all(signal[expected == 0] == 0))
    }
    S <- rowSums(allocation)
    expect_lt(max(abs(draws[, nodes$total] - r * S / (1 - r + r * S))), 1e-14)
    indicator <- if(!is.null(core$gates$spike)) draws[, nodes$indicator] else 1
    expect_identical(unname(draws[, nodes$full]), unname(r * indicator))
    expect_true(any(S < 1 - 1e-8))
  }
  budget <- prior_R2(terms = c("x", "z", "f", "w"), total = prior_spike_and_slab(prior("beta", list(1, 1)),
    prior_inclusion = prior("spike", list(0.7))), inclusion = prior("beta", list(1, 1)), model = R2_model(contrast = "meandif"))
  prior_list <- .R2_action_bind(budget)
  set.seed(3)
  check(.R2_action_prior_draws(prior_list, 4000), prior_list)

  skip_if_not_installed("rjags")
  data <- .R2_action_fit_data()
  fit <- JAGS_fit(
    model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
    data = list(y = data$y, N = nrow(data)), prior_list = list(sigma = prior("invgamma", list(1, 1))),
    formula_list = list(mu = ~ x + z + f), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 5)), R2 = budget)),
    chains = 1, adapt = 100, burnin = 100, sample = 400, seed = 3, silent = TRUE)
  draws <- as.matrix(coda::as.mcmc.list(fit))
  check(draws, attr(fit, "prior_list"))

  # the catalog: {full} after {total}, shares of the full-model allocation
  catalog <- parameter_catalog(fit)$quantities
  owned <- catalog[catalog$owner_type == "r2_budget", ]
  expect_identical(owned$quantity[match(c("mu_R2", "mu_R2_full"), owned$canonical_name)], c("total", "full"))
  expect_identical(unique(owned$definedness[owned$quantity == "share"]), "always")
  estimates <- JAGS_estimates_table(fit)
  rows <- rownames(estimates)
  expect_identical(rows[match("(mu) R2{total}", rows) + 1L], "(mu) R2{full}")
  expect_identical(rows[match("(mu) R2{full}", rows) + 1L], "(mu) R2[share: x]")
  # {full} follows its total in the display filters, as the shares do
  hidden <- rownames(JAGS_estimates_table(fit, remove_parameters = "mu_R2"))
  expect_false(any(c("(mu) R2{total}", "(mu) R2{full}", "(mu) R2[share: x]") %in% hidden))
  share_z <- .bt_parameter_draw_R2_share(fit, owned$extraction_key[[match("mu_R2_allocation[z]", owned$canonical_name)]], draws)
  expect_equal(share_z, unname(draws[, "mu_R2_allocation[2]"]), tolerance = 1e-14)
  expect_true(any(share_z == 0))
})

test_that("the laws under 'remove' are the full-model laws with the atom of the inclusion", {

  budget <- function(inclusion, terms = c("x", "z", "f", "w")){
    prior_R2(terms = terms, total = prior_spike_and_slab(prior("beta", list(2, 3)), prior_inclusion = prior("spike", list(0.7))),
             allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2, w = 1.5)[terms]), inclusion = inclusion)
  }
  gated <- .R2_action_bind(budget(prior("beta", list(1, 1))))
  # the full-model law of x: every term in the formula, no gates, no spike
  full <- .R2_action_bind(prior_R2(terms = c("x", "z", "f", "w"), total = prior("beta", list(2, 3)),
    allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2, w = 1.5))), formula = ~ x + z + f + w)
  core <- gated$mu_R2
  inclusion <- .bt_R2_gate_marginals(core$gates, core$terms)$open[["x"]]
  # the spike makes the slab's gate law conditional on a nonempty configuration
  # of the three gated terms: P(x open | slab) = (1 / 2) / (3 / 4)
  expect_equal(inclusion, 0.7 * (1 / 2) / (3 / 4))

  # coefficient: the atom at zero and the continuous ordinates of the full model
  spec <- .bt_R2_marginal_spec(gated$mu_x)
  expect_equal(spec$atom, 1 - inclusion, tolerance = 1e-14)
  v <- c(-1.3, -0.4, 0.05, 0.3, 0.9)
  expect_equal(mpdf(gated$mu_x, v), inclusion * mpdf(full$mu_x, v), tolerance = 1e-10)
  expect_equal(mcdf(gated$mu_x, v), inclusion * mcdf(full$mu_x, v) + (1 - inclusion) * (v >= 0), tolerance = 1e-10)

  # draws: the atom and the regions
  set.seed(5)
  draws <- .R2_action_prior_draws(gated, 40000)
  x <- draws[, "mu_x"]
  se <- function(p) sqrt(p * (1 - p) / length(x))
  expect_lt(abs(mean(x == 0) - (1 - inclusion)), 4 * se(1 - inclusion))
  for(q in c(-0.5, -0.1, 0.2, 0.6)){
    expect_lt(abs(mean(x <= q) - mcdf(gated$mu_x, q)), 4 * se(mcdf(gated$mu_x, q)))
  }

  # the share: atom at zero, Beta(alpha_x, A - alpha_x) of the full model
  share <- .bt_R2_core_share_law(core, "x")
  weights <- vapply(share, `[[`, numeric(1), "prior_weights")
  expect_equal(weights / sum(weights), c(1 - inclusion, inclusion), tolerance = 1e-14)
  expect_identical(unname(unlist(share[[2L]]$parameters)), c(1, 4))
  share_draws <- draws[, "mu_R2_allocation[1]"]
  expect_lt(abs(mean(share_draws == 0) - (1 - inclusion)), 4 * se(1 - inclusion))
  for(q in c(0.05, 0.2, 0.5)){
    p <- (1 - inclusion) + inclusion * stats::pbeta(q, 1, 4)
    expect_lt(abs(mean(share_draws <= q) - p), 4 * se(p))
  }

  # {full}: Beta(2, 3) with the atom of the spike; the realized total has no
  # law when terms can close
  full_law <- .bt_R2_core_full_law(core)
  expect_equal(vapply(full_law, `[[`, numeric(1), "prior_weights") / sum(vapply(full_law, `[[`, numeric(1), "prior_weights")),
               c(0.3, 0.7), tolerance = 1e-14)
  expect_identical(unname(unlist(.bt_R2_core_full_law(core, conditional = TRUE)$parameters)), c(2, 3))
  expect_lt(abs(mean(draws[, "mu_R2_full"] == 0) - 0.3), 4 * se(0.3))
  expect_lt(abs(mean(draws[, "mu_R2_full"] <= 0.4) - (0.3 + 0.7 * stats::pbeta(0.4, 2, 3))), 4 * se(0.5))
  expect_error(mcdf(core, 0.2), class = "BayesTools_R2_density_unavailable")
  # with the spike only (every term open in the slab) the realized total is
  # the full-model total
  spike_only <- .R2_action_bind(budget(NULL, terms = c("x", "z", "f")))$mu_R2
  expect_equal(mcdf(spike_only, c(0, 0.3)), c(0.3, 0.3 + 0.7 * stats::pbeta(0.3, 2, 3)), tolerance = 1e-12)
})

test_that("a model without some terms of the budget keeps the full-model prior: an absent term follows gate_action", {

  # w is not in the formula, z is excluded by a point prior at zero
  remove <- .R2_action_bind(prior_R2(terms = c("x", "z", "f", "w"), allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2, w = 1.5))),
                            extra = list(z = prior("spike", list(0))))
  core <- remove$mu_R2
  expect_true(is.prior.R2_budget(core))
  expect_identical(core$unit_term, c("x", "f", "z", "w"))
  expect_identical(core$gates$K, 0L)
  expect_identical(core$n_units, 4L)
  # the coefficient of x has the law of the full model (no atom)
  full <- .R2_action_bind(prior_R2(terms = c("x", "z", "f", "w"), allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2, w = 1.5))),
                          formula = ~ x + z + f + w)
  v <- c(-0.8, 0.1, 0.5)
  expect_equal(mpdf(remove$mu_x, v), mpdf(full$mu_x, v), tolerance = 1e-10)
  expect_identical(.bt_R2_marginal_spec(remove$mu_x)$atom, 0)
  # "redistribute" deletes the absent terms (the model of BayesTools 0.5.0)
  redistribute <- .R2_action_bind(prior_R2(terms = c("x", "z", "f", "w"), allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2, w = 1.5)),
                                           gate_action = "redistribute"), extra = list(z = prior("spike", list(0))))
  expect_null(redistribute$mu_R2$gates)
  expect_identical(redistribute$mu_R2_allocation$parameters$alpha, c(1, 2))

  # a kernel aggregates the coded coefficients of an absent factor: d * alpha
  kernel <- .R2_action_bind(prior_R2(terms = c("x", "f"), allocation = R2_dirichlet(c(x = 1, f = 2)), model = R2_model(law = "normal")),
                            formula = ~ x)$mu_R2
  expect_identical(kernel$unit_alpha, c(1, 4))
  expect_error(.R2_action_bind(prior_R2(terms = c("x", "v"), model = R2_model(law = "normal")), formula = ~ x),
               "with a kernel law", class = "BayesTools_R2_invalid")

  # an external total keeps the absent units in its allocation
  source <- .R2_action_bind(prior_R2(terms = c("x", "z", "w"), total = parameter_source("tau")), formula = ~ x + z)
  expect_identical(source$mu_R2_allocation$parameters$alpha, c(1, 1, 1))
  expect_false("mu_R2" %in% names(source))
})

test_that("non-default conventions and concentrations, and random splits with absent terms, are refused under 'remove'", {

  conflict <- "BayesTools_R2_gate_action_conflict"
  for(model in list(R2_model(convention = "linked"), R2_model(convention = "conditioning"),
                    R2_model(concentration = "fixed_total"))){
    expect_error(prior_R2(inclusion = prior("spike", list(0.5)), model = model), class = conflict)
    expect_error(prior_R2(total = prior_spike_and_slab(prior("beta", list(1, 1)), prior_inclusion = prior("spike", list(0.5))),
                          model = model), class = conflict)
    # accepted under "redistribute"
    expect_s3_class(prior_R2(inclusion = prior("spike", list(0.5)), model = model, gate_action = "redistribute"),
                    "BayesTools_R2_budget")
  }
  condition <- tryCatch(prior_R2(inclusion = prior("spike", list(0.5)), model = R2_model(convention = "linked")),
                        error = identity)
  expect_s3_class(condition, "BayesTools_R2_invalid")
  for(text in c("convention = \"linked\"", "gate_action = \"remove\"", "R2_model(convention = \"common\", concentration = \"inherited\")",
                "prior_R2(gate_action = \"redistribute\")")){
    expect_match(conditionMessage(condition), text, fixed = TRUE)
  }
  # an absent term: refused when the formula binds the budget
  expect_error(.R2_action_bind(prior_R2(terms = c("x", "z", "f", "w"), total = prior("beta", list(4, 2)),
                                        model = R2_model(convention = "linked"))),
               "this formula lacks or excludes its term 'w'", class = conflict)
  expect_error(.R2_action_bind(prior_R2(terms = c("x", "z", "f"), model = R2_model(concentration = "fixed_total")),
                               extra = list(z = prior("spike", list(0)))), class = conflict)
  # every term in the formula: "linked" keeps its first-shape check
  expect_error(.R2_action_bind(prior_R2(terms = c("x", "z", "f"), model = R2_model(convention = "linked"))),
               "first shape of 'total' must equal", class = "BayesTools_R2_invalid")
  expect_true(is.prior.R2(.R2_action_bind(prior_R2(terms = c("x", "z", "f"), total = prior("beta", list(3, 2)),
                                                   model = R2_model(convention = "linked")))$mu_x))

  # a random-effect split with an absent term
  data <- .R2_action_fit_data()
  data$g <- factor(rep(1:6, 10))
  expect_error(JAGS_formula(~ x + (1 | g), "mu", data, list(intercept = prior("normal", list(0, 1)),
                 R2 = prior_R2(terms = c("x", "z"), random = R2_random())), prior_random = prior_random()),
               class = "BayesTools_R2_random_unavailable")
})

test_that("dilution tilts the same gate law under both actions; 'remove' keeps its shares", {

  set.seed(17)
  data <- data.frame(x = stats::rnorm(40), z = stats::rnorm(40))
  data$w <- data$x + 0.3 * stats::rnorm(40)
  core_of <- function(action){
    budget <- prior_R2(inclusion = prior("spike", list(0.5)), gate_action = action, dilution = 1)
    JAGS_formula(~ x + z + w, "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = budget))$prior_list$mu_R2
  }
  remove <- core_of("remove")
  redistribute <- core_of("redistribute")
  expect_identical(remove$gates$dilution, redistribute$gates$dilution)
  open <- .bt_R2_gate_marginals(remove$gates, remove$terms)$open
  expect_identical(open, .bt_R2_gate_marginals(redistribute$gates, redistribute$terms)$open)
  # the share of w under "remove" is zero exactly where its tilted gate closes
  found <- .bt_R2_core_term_inclusion(remove, "w")
  expect_equal(found$open, open[["w"]], tolerance = 1e-14)
  set.seed(18)
  draws <- .bt_R2_core_draws(remove, 20000)
  share_w <- draws[, .bt_R2_core_nodes(remove)$allocation[[3L]]]
  expect_lt(abs(mean(share_w == 0) - found$closed), 4 * sqrt(found$closed * (1 - found$closed) / 20000))
  eta <- draws[, .bt_R2_core_nodes(remove)$eta, drop = FALSE]
  expect_lt(max(abs(share_w - draws[, "mu_R2_gate[3]"] * eta[, 3L] / rowSums(eta))), 1e-14)
})

test_that("bridge sampling of a single model without some terms follows 'remove'; a gated core stays unavailable", {

  absent <- .R2_action_bind(prior_R2(terms = c("x", "z", "f", "w")))
  info <- .JAGS_bridgesampling_posterior_info(absent["mu_R2"])
  expect_identical(as.character(info), c("mu_R2_variable", paste0("prior_par_eta_mu_R2_allocation[", 1:4, "]")))
  expect_identical(unname(attr(info, "ub")), c(1, rep(Inf, 4)))
  row <- c(mu_R2_variable = 0.4, stats::setNames(c(0.5, 1, 2, 0.5), paste0("prior_par_eta_mu_R2_allocation[", 1:4, "]")))
  expect_equal(unname(.JAGS_marglik_priors.R2_budget(as.list(row), absent$mu_R2)),
               stats::dbeta(0.4, 1, 1, log = TRUE) + sum(stats::dgamma(row[-1], 1, log = TRUE)))
  values <- .JAGS_marglik_parameters.R2_budget(as.list(row), absent$mu_R2)
  S <- 3.5 / 4
  expect_equal(unname(values$mu_R2), 0.4 * S / (1 - 0.4 + 0.4 * S))
  expect_equal(unname(values$mu_R2_full), 0.4)

  gated <- .R2_action_bind(prior_R2(inclusion = prior("spike", list(0.5))))
  expect_error(.JAGS_bridgesampling_posterior_info(gated["mu_R2"]), class = "BayesTools_R2_gated_unavailable")
})

test_that("a gated fit and bridge-sampled single models agree on the configuration probabilities", {

  skip_if_not_installed("rjags")
  skip_if_not_installed("bridgesampling")
  # x always included, z gated with probability 0.4, w absent: the two
  # configurations {x} and {x, z}
  data <- .R2_action_fit_data()
  syntax <- "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }"
  prior_list <- list(sigma = prior("lognormal", list(0, 1)))
  budget <- function(inclusion = NULL) prior_R2(terms = c("x", "z", "w"), total = prior("beta", list(1.5, 2)),
    allocation = R2_dirichlet(c(x = 1, z = 0.5, w = 1)), inclusion = inclusion)
  fit_model <- function(priors, chains, sample, seed){
    JAGS_fit(model_syntax = syntax, data = list(y = data$y, N = nrow(data)), prior_list = prior_list,
             formula_list = list(mu = ~ x + z), formula_data_list = list(mu = data),
             formula_prior_list = list(mu = priors), chains = chains, adapt = 500, burnin = 500, sample = sample,
             seed = seed, silent = TRUE)
  }
  gated <- fit_model(list(intercept = prior("normal", list(0, 5)), R2 = budget(list(z = prior("spike", list(0.4))))),
                     chains = 2, sample = 4000, seed = 1)
  gate <- coda::as.mcmc.list(lapply(coda::as.mcmc.list(gated), function(chain) chain[, "mu_R2_gate"]))
  observed <- mean(unlist(gate))
  se_observed <- sqrt(observed * (1 - observed) / sum(coda::effectiveSize(gate)))

  logml <- se <- numeric(2)
  for(k in 1:2){
    priors <- list(intercept = prior("normal", list(0, 5)), R2 = budget())
    if(k == 1L) priors$z <- prior("spike", list(0))
    fit <- fit_model(priors, chains = 2, sample = 2000, seed = 10 + k)
    marglik <- JAGS_bridgesampling(fit,
      log_posterior = function(parameters, data) sum(stats::dnorm(data$y, parameters[["mu"]], parameters[["sigma"]], log = TRUE)),
      data = list(y = data$y, N = nrow(data)), prior_list = prior_list, formula_list = list(mu = ~ x + z),
      formula_data_list = list(mu = data), formula_prior_list = list(mu = priors), seed = 20 + k)
    logml[k] <- marglik$logml
    se[k] <- marglik$repetitions$mcse
  }
  # P({x, z} | y) from the single models
  log_odds <- log(0.4) - log(0.6) + logml[2] - logml[1]
  expected <- stats::plogis(log_odds)
  se_expected <- expected * (1 - expected) * sqrt(sum(se^2))
  expect_lt(abs(observed - expected) / sqrt(se_observed^2 + se_expected^2), 4)
})
