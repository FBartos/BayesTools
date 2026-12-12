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
# A fit whose draws are joint prior draws of a bound budget (no JAGS): the
# public functions of a fit read its draws, its prior list and its design
# ('parameters': model parameters drawn along, such as an external total).
.R2_action_prior_fit <- function(budget, formula = ~ x + z + f, extra = list(), n = 20000L, seed = 1L,
                                 parameters = list()){
  info <- JAGS_formula(formula, "mu", .R2_action_fit_data(), c(list(intercept = prior("normal", list(0, 1)), R2 = budget), extra))
  draws <- .generate_prior_sample_matrix(c(parameters, info$prior_list), n, seed = seed)
  list(draws = draws, prior_list = info$prior_list,
       fit = .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), info$prior_list,
                                         formula_design = list(mu = info$formula_design)))
}
.R2_action_probabilities <- function(fit, hypothesis, conditional){
  table <- hypothesis_BF(fit, hypothesis, conditional = conditional, include_probabilities = TRUE)
  c(prior = table$prior_prob_alt, posterior = table$posterior_prob_alt)
}

test_that("a budget coefficient uses its own law at nonzero thresholds on either predictor scale", {

  check_region <- function(h){
    diagnostics <- attr(h, "prior_numerical_diagnostics")[[1L]]$left
    expect_identical(diagnostics$method, "quadrature")
    expect_true(diagnostics$convergence)
    expect_gt(diagnostics$evaluations, 0)
  }
  data <- .R2_action_fit_data()
  data$x <- 5 + 2 * data$x
  for(gated in c(FALSE, TRUE)){
    budget <- prior_R2(model = R2_model(sigma = 1), inclusion = if(gated) prior("spike", list(.5)))
    info <- JAGS_formula(~ x + f, "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = budget),
                         formula_scale = TRUE)
    samples <- .generate_prior_sample_matrix(info$prior_list, 3000, seed = 43)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(samples)), info$prior_list,
                                       formula_design = list(mu = info$formula_design))
    plan <- .hypothesis_model_plan(hypothesis_provider(fit), "x = 0.1", conditional = FALSE)
    expect_match(plan$method_refusals$ordinate$reason, "joint R-squared budget")
    for(original in c(FALSE, TRUE)){
      # For the uniform total r and independent uniform allocation s,
      # x = +/- sqrt(s r/(1-r)) / scale when included. Integrate over s.
      scale <- sqrt(mean((data$x - mean(data$x))^2)) / if(original) 1 else stats::sd(data$x)
      for(q in c(.5, 1, 2)){
        upper <- stats::integrate(function(s) .5 * s / (s + (q * scale)^2), 0, 1)$value
        h <- hypothesis_BF(fit, paste("x >", q), transform_scaled = original,
                           include_probabilities = TRUE, seed = 1)
        expect_equal(h$prior_prob_alt, upper, tolerance = 1e-6)
        check_region(h)
        if(gated){
          averaged <- hypothesis_BF(fit, paste("x >", q), conditional = FALSE, transform_scaled = original,
                                    include_probabilities = TRUE, seed = 1)
          expect_equal(averaged$prior_prob_alt, .5 * upper, tolerance = 1e-6)
          check_region(averaged)
        }
      }
      selected <- parameter_catalog_resolve(parameter_catalog(fit, transform_scaled = original, apply_modifiers = FALSE), "mu_x")
      values <- parameter_plot_samples(fit, selected, transform_scaled = original, conditional = gated, apply_modifiers = FALSE)
      d <- posterior_metadata(values[[1]], "prior_density")
      ref <- stats::integrate(function(s) s * scale^2 / (s + scale^2)^2, 0, 1)$value
      ordinate <- prior_density_ordinate(d, 1)
      expect_true(ordinate$exact)
      expect_equal(exp(ordinate$log_density), ref, tolerance = 1e-6)
      integration <- .prior_density_ordinate_integration(ordinate$provenance)
      expect_false(integration$exact)
      expect_true(integration$converged)
      expect_gt(integration$evaluations, 0)
      if(gated){
        averaged <- parameter_plot_samples(fit, selected, transform_scaled = original, conditional = FALSE, apply_modifiers = FALSE)
        marginal <- posterior_metadata(averaged[[1]], "prior_density")
        expect_equal(exp(prior_density_ordinate(marginal, 1)$log_density), ref / 2, tolerance = 1e-6)
        expect_no_error(hypothesis_BF(fit, "x = 0.1", conditional = FALSE, transform_scaled = original))
        expect_error(hypothesis_BF(fit, "x = 0", conditional = FALSE, transform_scaled = original),
                     class = "BayesTools_point_mass_at_null")
      }
    }
  }
})
# The realized shares of draws, from the allocation nodes and the open flags:
# the allocation of a retained term over that of all retained terms where the
# term is open, NA where it is closed. 'units': the allocation columns of each
# retained term (an absent term's columns are left out); 'open': the open-flag
# column of each term that can close (the others are always open).
.R2_action_realized_shares <- function(draws, units, open){
  column <- function(u) paste0("mu_R2_allocation[", u, "]")
  retained <- rowSums(draws[, column(unlist(units)), drop = FALSE])
  shares <- vapply(names(units), function(term){
    value <- rowSums(draws[, column(units[[term]]), drop = FALSE]) / retained
    flag <- if(is.null(open[[term]])) rep(1, nrow(draws)) else draws[, open[[term]]]
    ifelse(flag == 1, value, NA_real_)
  }, numeric(nrow(draws)))
  matrix(shares, nrow = nrow(draws), dimnames = list(NULL, names(units)))
}
# The CDF at 'q' of the share of 'term' given that it is open, by enumeration
# of the configurations of the gated terms 'gated': 'alpha', the
# concentrations of the retained terms; 'weight', the unnormalized
# probability of the open flags of the gated terms. A configuration gives
# Beta(alpha_term, sum of the other open alpha), or one when the term is
# alone.
.R2_action_share_cdf <- function(q, term, alpha, gated, weight){
  configurations <- as.matrix(expand.grid(rep(list(0:1), length(gated))))
  cdf <- mass <- 0
  for(i in seq_len(nrow(configurations))){
    open <- stats::setNames(rep(1, length(alpha)), names(alpha))
    open[gated] <- configurations[i, ]
    w <- weight(configurations[i, ])
    if(open[[term]] == 0 || w == 0){
      next
    }
    others <- sum((alpha * open)[names(alpha) != term])
    cdf <- cdf + w * (if(others == 0) as.numeric(q >= 1) else stats::pbeta(q, alpha[[term]], others))
    mass <- mass + w
  }
  cdf / mass
}
# The CDF of a law of spikes and Beta components (a prior or a mixture).
.R2_action_law_cdf <- function(law, q){
  components <- if(is.prior.mixture(law)) lapply(seq_along(law), function(i) law[[i]]) else list(law)
  weights <- vapply(components, function(component) component$prior_weights, numeric(1))
  sum(weights / sum(weights) * vapply(components, mcdf, numeric(1), q = q))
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
  # the Beta law of the total is that of the full model under "remove"
  expect_output(print(default), "total:      Beta(1, 1) of the full model, kept in every model", fixed = TRUE)
  expect_output(print(redistribute), "total:      Beta(1, 1) in every model", fixed = TRUE)
  expect_error(prior_R2(gate_action = "drop"), class = "BayesTools_R2_invalid")
  expect_error(prior_R2(gate_action = c("redistribute", "remove")), class = "BayesTools_R2_invalid")
  expect_error(prior_R2(gate_action = NA_character_), class = "BayesTools_R2_invalid")
})

test_that("positional calls of the earlier prior_R2() signatures name the argument order", {

  beta <- prior("beta", list(2, 3))
  gates <- prior("spike", list(0.4))
  # BayesTools 0.5.0: terms, total, allocation, inclusion, model
  expect_error(prior_R2(c("x", "z"), beta, R2_dirichlet(), NULL, R2_model(sigma = 1)),
               "An R2_model() specification was passed to 'gate_action': prior_R2() takes 'gate_action' and 'dilution' before 'model'. Pass 'model =' by name.",
               fixed = TRUE, class = "BayesTools_R2_invalid")
  # the development signature: ..., inclusion, dilution, model
  expect_error(prior_R2(c("x", "z"), beta, R2_dirichlet(), gates, 0.5, R2_model(sigma = 1)),
               "An R2_model() specification was passed to 'dilution': prior_R2() takes 'gate_action' and 'dilution' before 'model'. Pass 'model =' by name.",
               fixed = TRUE, class = "BayesTools_R2_invalid")
  expect_error(prior_R2(c("x", "z"), beta, R2_dirichlet(), gates, 0.5),
               "A number was passed to 'gate_action': prior_R2() takes 'gate_action' before 'dilution'. Pass 'dilution =' by name.",
               fixed = TRUE, class = "BayesTools_R2_invalid")
  # the named calls
  released <- prior_R2(c("x", "z"), beta, R2_dirichlet(), NULL, model = R2_model(sigma = 1))
  expect_identical(released$sigma, 1)
  development <- prior_R2(c("x", "z"), beta, R2_dirichlet(), gates, dilution = 0.5, model = R2_model(sigma = 1))
  expect_identical(c(development$dilution, development$sigma), c(0.5, 1))
  expect_identical(development$gate_action, "remove")
})

test_that("a complete ungated budget compiles the same model text under both actions", {

  # two texts of one session (no stored reference): on every platform
  for(name in c("ungated_full", "ungated_full_normal")){
    redistribute <- .R2_action_model_text(.R2_action_cases[[name]]("redistribute"))
    expect_identical(.R2_action_model_text(.R2_action_cases[[name]]("remove")), redistribute, info = name)
    expect_identical(.R2_action_model_text(.R2_action_cases[[name]](NULL)), redistribute, info = name)
  }
})

test_that("'redistribute' compiles the model text of BayesTools 48862e58 bit for bit; a complete ungated budget is the same under both actions", {

  # the references hold the numbers of the design maps as printed on Windows
  skip_on_os(c("mac", "linux", "solaris"))
  # each reference is a model text as writeLines() stored it: the text ends
  # with a newline, so the file ends with an empty line; readLines() reads
  # either line ending of a checkout, and joining the lines with "\n"
  # restores the text with its final newline
  reference <- function(name){
    lines <- readLines(test_path("..", "results", "R2-gate-action", paste0(name, ".txt")), warn = FALSE)
    expect_identical(lines[[length(lines)]], "", info = name)
    paste(lines, collapse = "\n")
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
  # the coefficients read the full-model total and the full-model allocation;
  # the ratio of a unit that can close is guarded where it is closed (a total
  # that rounds to 1 there gives zero coefficients), that of the always-open z
  # is not
  expect_match(.JAGS_prior.R2(prior_list$mu_x, "mu_x"),
               "mu_x <- sqrt(mu_R2_variable / (1 - mu_R2_variable + step(-(mu_R2_gate[1]))) * mu_R2_allocation[1])",
               fixed = TRUE)
  expect_match(.JAGS_prior.R2(prior_list$mu_z, "mu_z"),
               "mu_z <- sqrt(mu_R2_variable / (1 - mu_R2_variable) * mu_R2_allocation[2])", fixed = TRUE)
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

  # the catalog: {full} after {total}, then the shares of the realized total,
  # undefined where their terms are closed
  catalog <- parameter_catalog(fit)$quantities
  owned <- catalog[catalog$owner_type == "r2_budget", ]
  expect_identical(owned$quantity[match(c("mu_R2", "mu_R2_full"), owned$canonical_name)], c("total", "full"))
  expect_identical(unique(owned$definedness[owned$quantity == "share"]), "term_included")
  estimates <- JAGS_estimates_table(fit)
  rows <- rownames(estimates)
  expect_identical(rows[match("(mu) R2{total}", rows) + 1L], "(mu) R2{full}")
  expect_identical(rows[match("(mu) R2{full}", rows) + 1L], "(mu) R2[share: x]")
  # {full} follows its total in the display filters, as the shares do
  hidden <- rownames(JAGS_estimates_table(fit, remove_parameters = "mu_R2"))
  expect_false(any(c("(mu) R2{total}", "(mu) R2{full}", "(mu) R2[share: x]") %in% hidden))
  realized <- .R2_action_realized_shares(draws, list(x = 1L, z = 2L, f = 3L),
    list(x = "mu_R2_open[1]", z = "mu_R2_open[2]", f = "mu_R2_open[3]"))
  for(term in c("x", "z", "f")){
    name <- paste0("mu_R2_allocation[", term, "]")
    share <- .bt_parameter_draw_R2_share(fit, owned$extraction_key[[match(name, owned$canonical_name)]], draws)
    expect_identical(is.na(share), is.na(realized[, term]))
    expect_lt(max(abs(share - realized[, term]), na.rm = TRUE), 1e-12)
    expect_equal(estimates[paste0("(mu) R2[share: ", term, "]"), "Mean"], mean(realized[, term], na.rm = TRUE),
                 tolerance = 1e-12)
  }
  # the shares of the open terms sum to one on every draw with an open term
  open_any <- rowSums(!is.na(realized)) > 0
  expect_true(any(open_any) && any(!open_any))
  expect_lt(max(abs(rowSums(realized[open_any, ], na.rm = TRUE) - 1)), 1e-12)
})

test_that("the share of a term is its share of the realized total under 'remove': gated, partial and external totals", {

  # each case: the budget, the formula, the allocation columns of the
  # retained terms (the absent w holds the fourth), and the open flags of the
  # terms that can close
  partial <- c(x = 1, z = 0.5, f = 2, w = 1.5)
  cases <- list(
    ungated = list(prior_R2(), list(x = 1L, z = 2L, f = 3L), list()),
    gated = list(prior_R2(inclusion = prior("beta", list(1, 1)), total = .R2_action_spike(0.7, prior("beta", list(2, 3)))),
                 list(x = 1L, z = 2L, f = 3L), list(x = "mu_R2_open[1]", z = "mu_R2_open[2]", f = "mu_R2_open[3]")),
    partial = list(prior_R2(terms = names(partial), allocation = R2_dirichlet(partial)), list(x = 1L, z = 2L, f = 3L), list()),
    gated_partial = list(prior_R2(terms = names(partial), allocation = R2_dirichlet(partial),
                                  inclusion = list(x = prior("spike", list(0.4)), f = prior("spike", list(0.6)))),
                         list(x = 1L, z = 2L, f = 3L), list(x = "mu_R2_open[1]", f = "mu_R2_open[2]")),
    ungated_source = list(prior_R2(total = parameter_source("tau")), list(x = 1L, z = 2L, f = 3L), list()),
    partial_source = list(prior_R2(terms = names(partial), allocation = R2_dirichlet(partial), total = parameter_source("tau")),
                          list(x = 1L, z = 2L, f = 3L), list())
  )
  for(case in names(cases)){
    budget <- cases[[case]][[1L]]
    stub <- .R2_action_prior_fit(budget, n = 4000L, parameters = list(tau = prior("normal", list(0, 1), list(0, Inf))))
    allocation <- stub$draws[, grepl("^mu_R2_allocation\\[", colnames(stub$draws)), drop = FALSE]
    expect_identical(ncol(allocation), if(grepl("partial", case)) 4L else 3L, info = case)
    realized <- .R2_action_realized_shares(stub$draws, cases[[case]][[2L]], cases[[case]][[3L]])
    catalog <- parameter_catalog(stub$fit)
    estimates <- JAGS_estimates_table(stub$fit, apply_modifiers = FALSE)
    for(term in c("x", "z", "f")){
      label <- paste0("(mu) R2[share: ", term, "]")
      selection <- parameter_catalog_resolve(catalog, alias = label)
      expect_identical(selection$quantities$definedness, if(term %in% names(cases[[case]][[3L]])) "term_included" else "always",
                       info = paste(case, term))
      share <- .bt_parameter_draw_R2_share(stub$fit, selection$quantities$extraction_key[[1L]], stub$draws)
      expect_identical(is.na(share), is.na(realized[, term]), info = paste(case, term))
      expect_lt(max(abs(share - realized[, term]), na.rm = TRUE), 1e-12)
      expect_equal(estimates[label, "Mean"], mean(realized[, term], na.rm = TRUE), tolerance = 1e-12, info = paste(case, term))
    }
    open_any <- rowSums(!is.na(realized)) > 0
    expect_lt(max(abs(rowSums(realized[open_any, , drop = FALSE], na.rm = TRUE) - 1)), 1e-12)
  }

  # a single retained term holds the whole realized total: no share quantity
  for(total in list(prior("beta", list(1, 1)), parameter_source("tau"))){
    stub <- .R2_action_prior_fit(prior_R2(terms = c("x", "w"), total = total), formula = ~ x, n = 200L,
                                 parameters = list(tau = prior("normal", list(0, 1), list(0, Inf))))
    quantities <- parameter_catalog(stub$fit)$quantities
    expect_false(any(quantities$quantity == "share" & quantities$owner_type == "r2_budget"))
    expect_false(any(grepl("share", rownames(JAGS_estimates_table(stub$fit, apply_modifiers = FALSE)), fixed = TRUE)))
  }
})

test_that("fresh 'remove' fits of partial budgets, with an external total and with gated and ungated terms: the shares partition the realized total", {

  skip_if_not_installed("rjags")
  # x, z and f retained, the absent w holds the fourth allocation unit
  alpha <- c(x = 1, z = 2, f = 3, w = 4)
  retained <- c("x", "z", "f")
  data <- .R2_action_fit_data()
  fit <- function(budget, prior_list = list()){
    JAGS_fit(
      model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
      data = list(y = data$y, N = nrow(data)), prior_list = c(list(sigma = prior("invgamma", list(1, 1))), prior_list),
      formula_list = list(mu = ~ x + z + f), formula_data_list = list(mu = data),
      formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 5)), R2 = budget)),
      chains = 1, adapt = 100, burnin = 100, sample = 400, seed = 5, silent = TRUE)
  }
  # the signal variance of each retained term on each draw, from its
  # coefficients (zero where the term is closed)
  signals <- function(fit, draws){
    prior_list <- attr(fit, "prior_list")
    vapply(retained, function(term){
      prior <- prior_list[[paste0("mu_", term)]]
      beta <- draws[, .bt_R2_coefficient_names(prior, paste0("mu_", term)), drop = FALSE]
      rowSums((beta %*% prior$metric) * beta)
    }, numeric(nrow(draws)))
  }
  selection <- function(fit, label) parameter_catalog_resolve(parameter_catalog(fit), alias = label)
  reader <- function(fit, label) as.numeric(as.matrix(parameter_draws(fit, selection(fit, label)))[, 1L])
  shares <- function(fit) vapply(retained, function(term) reader(fit, paste0("(mu) R2[share: ", term, "]")), numeric(400L))
  ordinate <- function(fit, term, q){
    exp(prior_density_ordinate(parameter_prior_density(fit, selection(fit, paste0("(mu) R2[share: ", term, "]"))), q)$log_density)
  }
  q <- c(0.05, 0.3, 0.8)

  # an external total: the variance tau^2 S of the retained units S, divided
  # by the shares over the retained units only
  external <- fit(prior_R2(terms = names(alpha), total = parameter_source("tau"), allocation = R2_dirichlet(alpha),
                           gate_action = "remove"), list(tau = prior("normal", list(0, 1), list(0, Inf))))
  draws <- as.matrix(coda::as.mcmc.list(external))
  signal <- signals(external, draws)
  realized <- rowSums(signal)
  share <- shares(external)
  allocation <- draws[, paste0("mu_R2_allocation[", 1:4, "]")]
  expect_lt(max(abs(realized / (draws[, "tau"]^2 * rowSums(allocation[, 1:3])) - 1)), 1e-12)
  expect_false(anyNA(share))
  expect_lt(max(abs(share - signal / realized)), 1e-12)
  expect_lt(max(abs(rowSums(realized * share) / realized - 1)), 1e-12)
  # the absent unit holds a share of the backend allocation that no share uses
  expect_true(all(allocation[, 4L] > 0))
  # the prior law of a share: Beta(alpha_t, the other retained alpha)
  for(term in retained){
    expect_equal(vapply(q, ordinate, numeric(1), fit = external, term = term),
                 stats::dbeta(q, alpha[[term]], sum(alpha[retained]) - alpha[[term]]), tolerance = 1e-12, info = term)
  }

  # x and f gated, z always open: the shares of the open terms partition the
  # realized total, a closed term contributes zero
  gated <- fit(prior_R2(terms = names(alpha), allocation = R2_dirichlet(alpha), gate_action = "remove",
                        inclusion = list(x = prior("spike", list(0.4)), f = prior("spike", list(0.6)))))
  draws <- as.matrix(coda::as.mcmc.list(gated))
  signal <- signals(gated, draws)
  share <- shares(gated)
  total <- reader(gated, "(mu) R2{total}")
  open <- cbind(x = draws[, "mu_R2_open[1]"], z = 1, f = draws[, "mu_R2_open[2]"]) == 1
  expect_true(any(!open[, "x"]) && any(!open[, "f"]) && any(open[, "x"] & open[, "f"]))
  expect_identical(is.na(share), !open)
  expect_true(all(signal[!open] == 0))
  expect_lt(max(abs(share - signal / rowSums(signal)), na.rm = TRUE), 1e-12)
  expect_lt(max(abs(total - rowSums(signal) / (1 + rowSums(signal)))), 1e-12)
  expect_lt(max(abs(rowSums(total * share, na.rm = TRUE) - total)), 1e-12)
  # the prior law of a share given its term open, by enumeration of the gates
  # (z alone carries an atom at one, which adds no density)
  gate <- c(x = 0.4, f = 0.6)
  configurations <- as.matrix(expand.grid(x = 0:1, f = 0:1))
  for(term in retained){
    weights <- apply(configurations, 1L, function(open) prod(ifelse(open == 1, gate, 1 - gate)))
    term_open <- if(term == "z") rep(TRUE, 4L) else configurations[, term] == 1
    others <- apply(configurations, 1L, function(open){
      sum(alpha[c("x", "z", "f")] * c(open[["x"]], 1, open[["f"]])) - alpha[[term]]
    })
    expected <- vapply(q, function(value){
      sum((weights * ifelse(others > 0, stats::dbeta(value, alpha[[term]], pmax(others, 1)), 0))[term_open]) / sum(weights[term_open])
    }, numeric(1))
    expect_equal(vapply(q, ordinate, numeric(1), fit = gated, term = term), expected, tolerance = 1e-12, info = term)
  }
})

test_that("the share law under 'remove' is its law given the term open, against exact enumeration of the gate configurations", {

  alpha <- c(x = 1, z = 0.5, f = 2)
  fixed <- c(x = 0.3, z = 0.6, f = 0.45)
  shared_weight <- function(open) beta(2 + sum(open), 3 + length(open) - sum(open))
  # the dilution determinant D(G) of the centered design blocks (all terms
  # gated, a free intercept)
  data <- .R2_action_fit_data()
  X <- scale(stats::model.matrix(~ x + z + f, data)[, -1L], center = TRUE, scale = FALSE)
  Q <- cbind(qr.Q(qr(X[, 1L, drop = FALSE])), qr.Q(qr(X[, 2L, drop = FALSE])), qr.Q(qr(X[, 3:4])))
  D <- function(open){
    keep <- rep(open == 1, c(1L, 1L, 2L))
    if(!any(keep)) 1 else det(crossprod(Q[, keep, drop = FALSE]))
  }
  cases <- list(
    fixed = list(budget = prior_R2(allocation = R2_dirichlet(alpha), inclusion = lapply(fixed, function(p) prior("spike", list(p)))),
                 alpha = alpha, gated = names(alpha), weight = function(open) prod(ifelse(open == 1, fixed, 1 - fixed))),
    shared_spike = list(budget = prior_R2(allocation = R2_dirichlet(alpha), inclusion = prior("beta", list(2, 3)),
                                          total = .R2_action_spike(0.7, prior("beta", list(2, 3)))),
                        alpha = alpha, gated = names(alpha), weight = shared_weight),
    # x gated, z ungated, f gated, w absent: no Beta component for w
    partial = list(budget = prior_R2(terms = c("x", "z", "f", "w"), allocation = R2_dirichlet(c(alpha, w = 1.5)),
                                     inclusion = list(x = prior("spike", list(0.4)), f = prior("spike", list(0.6)))),
                   alpha = alpha, gated = c("x", "f"), weight = function(open) prod(ifelse(open == 1, c(0.4, 0.6), c(0.6, 0.4)))),
    diluted = list(budget = prior_R2(allocation = R2_dirichlet(alpha), inclusion = prior("spike", list(0.45)), dilution = 1),
                   alpha = alpha, gated = names(alpha), weight = function(open) prod(ifelse(open == 1, 0.45, 0.55)) * D(open))
  )
  q <- c(0.05, 0.3, 0.6, 0.9, 1 - 1e-9)
  for(case in names(cases)){
    spec <- cases[[case]]
    stub <- .R2_action_prior_fit(spec$budget, n = 20000L)
    core <- stub$prior_list$mu_R2
    expect_true(.bt_R2_removes(core))
    open_column <- function(term) paste0("mu_R2_open[", match(term, spec$gated), "]")
    for(term in c("x", "z")){
      expected <- vapply(q, .R2_action_share_cdf, numeric(1), term = term, alpha = spec$alpha, gated = spec$gated,
                         weight = spec$weight)
      law <- .bt_R2_core_share_law(core, term)
      expect_lt(max(abs(vapply(q, .R2_action_law_cdf, numeric(1), law = law) - expected)), 1e-10)
      # the public region probabilities, with and without conditioning
      for(conditional in c(FALSE, TRUE)){
        probabilities <- .R2_action_probabilities(stub$fit, paste0("R2[share: ", term, "] > 0.3"), conditional = conditional)
        expect_equal(probabilities[["prior"]], 1 - expected[[2L]], tolerance = 1e-10, info = paste(case, term))
      }
      # the realized draws within Monte Carlo error
      units <- list(x = 1L, z = 2L, f = 3L)
      open <- stats::setNames(lapply(names(units), function(name) if(name %in% spec$gated) open_column(name)), names(units))
      realized <- .R2_action_realized_shares(stub$draws, units, Filter(Negate(is.null), open))[, term]
      realized <- realized[!is.na(realized)]
      for(i in 2:3){
        p <- expected[[i]]
        expect_lt(abs(mean(realized <= q[[i]]) - p), 4 * sqrt(p * (1 - p) / length(realized)), label = paste(case, term, q[[i]]))
      }
    }
  }
})

test_that("a 'remove' share has the support and hypotheses of its law given the term open", {

  # every term gated: x can be the only open term (an atom at one)
  gated <- .R2_action_prior_fit(prior_R2(inclusion = prior("spike", list(0.5))), n = 4000L)
  realized <- .R2_action_realized_shares(gated$draws, list(x = 1L, z = 2L, f = 3L),
    list(x = "mu_R2_open[1]", z = "mu_R2_open[2]", f = "mu_R2_open[3]"))[, "x"]
  selection <- parameter_catalog_resolve(parameter_catalog(gated$fit), alias = "R2[share: x]")
  mixed <- parameter_mixed_posterior(gated$fit, selection)
  support <- posterior_metadata(mixed, "support")
  expect_identical(support$type, "mixed")
  expect_identical(support$points, 1)
  expect_equal(posterior_metadata(mixed, "omitted_undefined_draws"), sum(is.na(realized)))
  expect_equal(sort(as.numeric(mixed)), sort(realized[!is.na(realized)]), tolerance = 1e-12)
  expect_false(any(as.numeric(mixed) == 0))
  # the share is already defined only where its term is open: no further
  # inclusion event, as under "redistribute"
  expect_error(parameter_mixed_posterior(gated$fit, selection, conditional = TRUE),
               "no inclusion gate", class = "BayesTools_no_inclusion_event")
  # zero is a bound of the support; the atom at one is tested as a region
  for(conditional in c(FALSE, TRUE)){
    expect_error(hypothesis_BF(gated$fit, "R2[share: x] = 0", conditional = conditional),
                 "is a bound of its support", fixed = TRUE)
    expect_error(hypothesis_BF(gated$fit, "R2[share: x] = 1", conditional = conditional),
                 "the region hypothesis '(mu) R2[share: x] >= 1'", fixed = TRUE, class = "BayesTools_point_mass_at_null")
  }
  # the atom at one: z and f closed given x open
  atom <- .R2_action_probabilities(gated$fit, "R2[share: x] >= 1", conditional = FALSE)
  expect_equal(atom[["prior"]], 0.25, tolerance = 1e-12)
  expect_equal(atom[["posterior"]], mean(realized[!is.na(realized)] == 1), tolerance = 1e-12)

  # a partial budget without gates: every retained term open, no atom
  partial <- .R2_action_prior_fit(prior_R2(terms = c("x", "z", "f", "w")), n = 2000L)
  selection <- parameter_catalog_resolve(parameter_catalog(partial$fit), alias = "R2[share: x]")
  mixed <- parameter_mixed_posterior(partial$fit, selection)
  expect_identical(posterior_metadata(mixed, "support")$type, "interval")
  expect_length(posterior_metadata(mixed, "support")$points, 0L)
  expect_identical(length(as.numeric(mixed)), 2000L)
  expect_error(hypothesis_BF(partial$fit, "R2[share: x] = 1", conditional = FALSE), "is a bound of its support", fixed = TRUE)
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

  # the share given x open, its share of the realized total: the shared rate
  # Beta(1, 1) gives the configurations {x}, {x, z}, {x, f}, {x, z, f} of the
  # formula the weights 1/6, 1/6, 1/6, 1/2 (w is absent, never open)
  share <- .bt_R2_core_share_law(core, "x")
  realized <- .R2_action_realized_shares(draws, list(x = 1L, z = 2L, f = 3L),
    list(x = "mu_R2_open[1]", z = "mu_R2_open[2]", f = "mu_R2_open[3]"))[, "x"]
  realized <- realized[!is.na(realized)]
  expect_lt(abs(length(realized) / nrow(draws) - inclusion), 4 * se(inclusion))
  for(q in c(0.05, 0.2, 0.5)){
    p <- (stats::pbeta(q, 1, 0.5) + stats::pbeta(q, 1, 2)) / 6 + stats::pbeta(q, 1, 2.5) / 2
    expect_equal(.R2_action_law_cdf(share, q), p, tolerance = 1e-12)
    expect_lt(abs(mean(realized <= q) - p), 4 * sqrt(p * (1 - p) / length(realized)))
  }
  # the atom at one: x alone
  parts <- lapply(seq_along(share), function(i) share[[i]])
  weights <- vapply(parts, `[[`, numeric(1), "prior_weights")
  at_one <- vapply(parts, function(part) is.prior.point(part) && part$parameters$location == 1, logical(1))
  expect_equal(sum(weights[at_one]) / sum(weights), 1 / 6, tolerance = 1e-12)

  # {full}: Beta(2, 3) with the atom of the spike; the realized total is the
  # atom of the spike and the realized totals of the open sets, none of them
  # full as w is absent (test-priors-R2-total-law.R tests the law)
  full_law <- .bt_R2_core_full_law(core)
  expect_equal(vapply(full_law, `[[`, numeric(1), "prior_weights") / sum(vapply(full_law, `[[`, numeric(1), "prior_weights")),
               c(0.3, 0.7), tolerance = 1e-14)
  expect_identical(unname(unlist(.bt_R2_core_full_law(core, conditional = TRUE)$parameters)), c(2, 3))
  expect_lt(abs(mean(draws[, "mu_R2_full"] == 0) - 0.3), 4 * se(0.3))
  expect_lt(abs(mean(draws[, "mu_R2_full"] <= 0.4) - (0.3 + 0.7 * stats::pbeta(0.4, 2, 3))), 4 * se(0.5))
  expect_equal(mcdf(core, 0), 0.3, tolerance = 1e-14)
  expect_length(.bt_R2_core_total_components(core)$weights, 0L)
  expect_lt(abs(mean(draws[, "mu_R2"] <= 0.2) - mcdf(core, 0.2)), 4 * se(mcdf(core, 0.2)))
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

test_that("non-default conventions and concentrations are refused under 'remove'", {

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
  expect_identical(conditionMessage(condition), paste0(
    "R2_model(convention = 'linked') derives the prior of a model with fewer terms, but gate_action = 'remove' ",
    "keeps the prior of the full model in every model, and inclusion gates close terms. Use ",
    "R2_model(convention = 'common', concentration = 'inherited') (the defaults) or prior_R2(gate_action = 'redistribute')."))
  # an absent term: refused when the formula binds the budget
  expect_error(.R2_action_bind(prior_R2(terms = c("x", "z", "f", "w"), total = prior("beta", list(4, 2)),
                                        model = R2_model(convention = "linked"))),
               "this formula lacks or excludes its term 'w'", class = conflict)
  expect_error(.R2_action_bind(prior_R2(terms = c("x", "z", "f"), model = R2_model(concentration = "fixed_total")),
                               extra = list(z = prior("spike", list(0)))), class = conflict)
  # 'fixed_total' is refused for what it does, also under the kernel laws
  # (which rescale the coded coefficients of the full model)
  condition <- tryCatch(prior_R2(inclusion = prior("spike", list(0.5)),
                                 model = R2_model(law = "normal", concentration = "fixed_total")), error = identity)
  expect_s3_class(condition, conflict)
  expect_identical(conditionMessage(condition), paste0(
    "R2_model(concentration = 'fixed_total') rescales the concentrations of the allocation units of a model (under ",
    "the kernel laws, whose units are coded coefficients, also of the full model), but gate_action = 'remove' keeps ",
    "the prior of the full model with the declared concentrations of the allocation in every model, and inclusion ",
    "gates close terms. Use R2_model(convention = 'common', concentration = 'inherited') (the defaults) or ",
    "prior_R2(gate_action = 'redistribute')."))
  expect_match(conditionMessage(tryCatch(prior_R2(inclusion = prior("spike", list(0.5)),
    model = R2_model(convention = "linked", concentration = "fixed_total")), error = identity)),
    "R2_model(convention = 'linked', concentration = 'fixed_total') derives the prior of a model with fewer terms and rescales",
    fixed = TRUE)
  # every term in the formula: "linked" keeps its first-shape check
  expect_error(.R2_action_bind(prior_R2(terms = c("x", "z", "f"), model = R2_model(convention = "linked"))),
               "first shape of 'total' must equal", class = "BayesTools_R2_invalid")
  expect_true(is.prior.R2(.R2_action_bind(prior_R2(terms = c("x", "z", "f"), total = prior("beta", list(3, 2)),
                                                   model = R2_model(convention = "linked")))$mu_x))

  # A split with an absent fixed term keeps its unused allocation unit.
  data <- .R2_action_fit_data()
  data$g <- factor(rep(1:6, 10))
  result <- JAGS_formula(~ x + (1 | g), "mu", data, list(intercept = prior("normal", list(0, 1)),
                 R2 = prior_R2(terms = c("x", "z"), random = R2_random())), prior_random = prior_random())
  expect_identical(.bt_R2_core_unit_absent(result$prior_list$mu_R2), c(FALSE, FALSE, TRUE))
})

test_that("dilution tilts the same gate law under both actions; 'remove' keeps its full-model allocation node", {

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
  # the allocation node of w under "remove" is zero exactly where its tilted
  # gate closes
  found <- .bt_R2_core_term_inclusion(remove, "w")
  expect_equal(found$open, open[["w"]], tolerance = 1e-14)
  set.seed(18)
  draws <- .bt_R2_core_draws(remove, 20000)
  allocation_w <- draws[, .bt_R2_core_nodes(remove)$allocation[[3L]]]
  expect_lt(abs(mean(allocation_w == 0) - found$closed), 4 * sqrt(found$closed * (1 - found$closed) / 20000))
  eta <- draws[, .bt_R2_core_nodes(remove)$eta, drop = FALSE]
  expect_lt(max(abs(allocation_w - draws[, "mu_R2_gate[3]"] * eta[, 3L] / rowSums(eta))), 1e-14)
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

test_that("conditional statements under 'remove' use the full-model laws within the inclusion events", {

  budget <- function(gate_action){
    .R2_action_budget(gate_action, terms = c("x", "z", "f"), allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2)),
                      total = .R2_action_spike(0.7, prior("beta", list(2, 3))), inclusion = prior("spike", list(0.5)),
                      model = R2_model(sigma = 1))
  }
  remove <- .R2_action_prior_fit(budget(NULL))
  draws <- remove$draws
  # the prior draws stand in for the posterior: within an event, the prior
  # probability of the law and the share of the draws agree within Monte
  # Carlo error
  within_error <- function(probability, hits){
    expect_lt(abs(mean(hits) - probability), 4 * sqrt(probability * (1 - probability) / length(hits)))
  }
  # x is open with probability 0.7 * 0.5 / (1 - 0.5^3) = 0.4
  open <- draws[, "mu_R2_allocation[1]"] > 0
  expect_lt(abs(mean(open) - 0.4), 4 * sqrt(0.4 * 0.6 / nrow(draws)))

  # the share of x given x open, its share of the realized total: z and f
  # open independently with probability 1/2 given x open (x alone, with z,
  # with f, with both); the share is undefined where x is closed, so the
  # model-averaged statement is the same
  share <- .R2_action_realized_shares(draws, list(x = 1L, z = 2L, f = 3L),
    list(x = "mu_R2_open[1]", z = "mu_R2_open[2]", f = "mu_R2_open[3]"))[, "x"]
  expect_identical(unname(!is.na(share)), unname(open))
  expected <- (1 + stats::pbeta(0.25, 1, 0.5, lower.tail = FALSE) + stats::pbeta(0.25, 1, 2, lower.tail = FALSE) +
                 stats::pbeta(0.25, 1, 2.5, lower.tail = FALSE)) / 4
  for(conditional in c(TRUE, FALSE)){
    probabilities <- .R2_action_probabilities(remove$fit, "R2[share: x] > 0.25", conditional = conditional)
    expect_equal(probabilities[["prior"]], expected, tolerance = 1e-10)
    expect_equal(probabilities[["posterior"]], mean(share[open] > 0.25), tolerance = 1e-12)
  }
  within_error(expected, share[open] > 0.25)

  # {full} given the budget included: the Beta(2, 3) total without the spike
  full <- draws[, "mu_R2_full"]
  included <- draws[, "mu_R2_indicator"] == 1
  conditional <- .R2_action_probabilities(remove$fit, "R2{full} > 0.4", conditional = TRUE)
  expect_equal(conditional[["prior"]], stats::pbeta(0.4, 2, 3, lower.tail = FALSE), tolerance = 1e-10)
  within_error(conditional[["prior"]], full[included] > 0.4)
  averaged <- .R2_action_probabilities(remove$fit, "R2{full} > 0.4", conditional = FALSE)
  expect_equal(averaged[["prior"]], 0.7 * stats::pbeta(0.4, 2, 3, lower.tail = FALSE), tolerance = 1e-10)

  # the coefficient of x given x open: the coefficient of the full model
  complete <- .R2_action_bind(prior_R2(terms = c("x", "z", "f"), allocation = R2_dirichlet(c(x = 1, z = 0.5, f = 2)),
                                       total = prior("beta", list(2, 3)), model = R2_model(sigma = 1)))
  conditional <- .R2_action_probabilities(remove$fit, "x > 0.1", conditional = TRUE)
  expect_equal(conditional[["prior"]], 1 - mcdf(complete$mu_x, 0.1), tolerance = 1e-5)
  within_error(conditional[["prior"]], draws[open, "mu_x"] > 0.1)

  # "redistribute": the share given x open follows its draws as before
  redistribute <- .R2_action_prior_fit(budget("redistribute"))
  share <- redistribute$draws[, "mu_R2_allocation[1]"]
  conditional <- .R2_action_probabilities(redistribute$fit, "R2[share: x] > 0.25", conditional = TRUE)
  within_error(conditional[["prior"]], share[share > 0] > 0.25)
})

test_that("conditional {full} under 'remove' reads the draws in which the budget is on, also when it closes without a spike", {

  # The draws keep {full} above 0.6 where the budget is on (its slab and at
  # least one retained unit open) and below 0.4 elsewhere: within the event,
  # {full} exceeds 0.5 in every draw, while its law is the declared Beta(2, 3).
  # The budget closes by fixed gates, by gates of a shared rate, by diluted
  # gates, with an absent term, and (control) by the spike of its total.
  beta <- prior("beta", list(2, 3))
  fixed <- prior("spike", list(0.35))
  cases <- list(
    fixed   = list(budget = prior_R2(c("x", "z", "f"), total = beta, inclusion = fixed)),
    shared  = list(budget = prior_R2(c("x", "z", "f"), total = beta, inclusion = prior("beta", list(2, 3)))),
    diluted = list(budget = prior_R2(c("x", "z", "f"), total = beta, inclusion = fixed, dilution = 1)),
    absent  = list(budget = prior_R2(c("x", "z", "f"), total = beta, inclusion = fixed), formula = ~ x + z),
    spiked  = list(budget = prior_R2(c("x", "z", "f"), total = .R2_action_spike(0.7, beta), inclusion = fixed))
  )
  for(name in names(cases)){
    formula <- if(is.null(cases[[name]]$formula)) ~ x + z + f else cases[[name]]$formula
    info <- JAGS_formula(formula, "mu", .R2_action_fit_data(),
                         list(intercept = prior("normal", list(0, 1)), R2 = cases[[name]]$budget))
    draws <- .generate_prior_sample_matrix(info$prior_list, 3000L, seed = 92L)
    on <- draws[, "mu_R2_indicator"] == 1
    full <- draws[, "mu_R2_full"]
    keep <- (on & full > 0.6) | (!on & full < 0.4)
    draws <- draws[keep, , drop = FALSE]
    on <- on[keep]
    full <- full[keep]
    expect_true(any(on) && any(!on), info = name)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), info$prior_list,
                                       formula_design = list(mu = info$formula_design))

    # hypothesis_BF(): the Beta(2, 3) law and the included draws
    conditional <- .R2_action_probabilities(fit, "R2{full} > 0.5", conditional = TRUE)
    expect_equal(conditional[["prior"]], stats::pbeta(0.5, 2, 3, lower.tail = FALSE), tolerance = 1e-10, info = name)
    expect_identical(conditional[["posterior"]], 1, info = name)
    # (the model-averaged statement reads every draw)
    averaged <- .R2_action_probabilities(fit, "R2{full} > 0.5", conditional = FALSE)
    expect_equal(averaged[["posterior"]], mean(full > 0.5), tolerance = 1e-12, info = name)
    # the conditional estimates table
    estimates <- JAGS_estimates_table(fit, conditional = TRUE, apply_modifiers = FALSE)
    expect_equal(unname(estimates["(mu) R2{full}", "Mean"]), mean(full[on]), tolerance = 1e-12, info = name)
    # parameter_mixed_posterior(): the included draws, without an atom
    selection <- parameter_catalog_resolve(parameter_catalog(fit), "R2{full}")
    mixed <- parameter_mixed_posterior(fit, selection, conditional = TRUE)
    expect_identical(sort(as.vector(mixed)), sort(unname(full[on])), info = name)
    expect_identical(sum(posterior_metadata(mixed, "atoms")$mass), 0, info = name)
  }

  # a budget with an always-open retained unit and no spike is never closed:
  # conditional and model-averaged {full} agree
  open <- .R2_action_prior_fit(prior_R2(c("x", "z", "f"), total = beta, inclusion = list(x = fixed)), n = 2000L)
  expect_identical(.R2_action_probabilities(open$fit, "R2{full} > 0.5", conditional = TRUE),
                   .R2_action_probabilities(open$fit, "R2{full} > 0.5", conditional = FALSE))
  # (the conditional table has no MCMC error columns)
  columns <- c("Mean", "SD", "0.025", "0.5", "0.975")
  expect_identical(unlist(JAGS_estimates_table(open$fit, conditional = TRUE, apply_modifiers = FALSE)["(mu) R2{full}", columns]),
                   unlist(JAGS_estimates_table(open$fit, conditional = FALSE, apply_modifiers = FALSE)["(mu) R2{full}", columns]))
})

test_that("replay from the primitive coordinates closes the coefficient of a closed gate, with one unit or several", {

  for(formula in list(~ x, ~ x + z + f)){
    replay <- .R2_action_prior_fit(prior_R2(inclusion = prior("spike", list(0.5)), model = R2_model(sigma = 1)),
                                   formula = formula, n = 200L)
    draws <- replay$draws
    gate <- grep("^mu_R2_gate", colnames(draws), value = TRUE)[[1L]]
    label <- paste(deparse(formula), collapse = "")
    # the replay of every draw gives its coefficient
    expect_equal(unname(JAGS_evaluate_deterministic(replay$fit, draws, nodes = "mu_x")[, "mu_x"]),
                 unname(draws[, "mu_x"]), tolerance = 1e-14, info = label)
    # closing only the gate of an open draw closes the coefficient
    open <- which(draws[, gate] == 1 & draws[, "mu_x"] != 0)[[1L]]
    closed <- draws[open, , drop = FALSE]
    closed[, gate] <- 0
    expect_identical(unname(JAGS_evaluate_deterministic(replay$fit, closed, nodes = "mu_x")[, "mu_x"]), 0, info = label)
  }
})

test_that("{full} and the coefficients keep the open weight of a slab with a tiny probability", {

  # the slab of the total has probability 1e-20: P(R2{full} > 0.25) = 1e-20 * 0.75
  tiny <- .R2_action_prior_fit(prior_R2(total = .R2_action_spike(1e-20, prior("beta", list(1, 1))), model = R2_model(sigma = 1)),
                               formula = ~ x + z, n = 500L)
  prior_probability <- function(fit, hypothesis){
    .R2_action_probabilities(fit, hypothesis, conditional = FALSE)[["prior"]]
  }
  expect_lt(abs(prior_probability(tiny$fit, "R2{full} > 0.25") / 7.5e-21 - 1), 1e-12)
  # the coefficient: 1e-20 times the tail of the coefficient of the full model,
  # under both actions
  complete <- .R2_action_bind(prior_R2(total = prior("beta", list(1, 1)), model = R2_model(sigma = 1)), formula = ~ x + z)
  tail <- 1e-20 * (1 - mcdf(complete$mu_x, 0.1))
  expect_lt(abs(prior_probability(tiny$fit, "x > 0.1") / tail - 1), 1e-4)
  tiny <- .R2_action_prior_fit(prior_R2(total = .R2_action_spike(1e-20, prior("beta", list(1, 1))), model = R2_model(sigma = 1),
                                        gate_action = "redistribute"), formula = ~ x + z, n = 500L)
  expect_lt(abs(prior_probability(tiny$fit, "x > 0.1") / tail - 1), 1e-4)

  # also under a condition pattern: given x closed, two gates of probability
  # 1/2 under the slab put 1/3 on {z}, so the slab has 1e-20 / 3 of the mass
  core <- .R2_action_bind(prior_R2(total = .R2_action_spike(1e-20, prior("beta", list(1, 1))),
                                   inclusion = prior("spike", list(0.5))), formula = ~ x + z)$mu_R2
  law <- .bt_R2_core_full_law(.bt_R2_condition_core(core, c(x = FALSE)))
  weights <- vapply(law, `[[`, numeric(1), "prior_weights")
  expect_lt(abs(weights[[2L]] / sum(weights) / (1e-20 / 3) - 1), 1e-12)
})

test_that("inclusion laws carry their probability and its complement from closed forms: Beta(3, 2) and Beta(1, 4)", {

  weights_of <- function(law) if(is.prior.mixture(law)) vapply(unclass(law)[seq_along(law)], `[[`, numeric(1), "prior_weights") else 1
  for(shapes in list(c(3, 2), c(1, 4))){
    label <- paste0("Beta(", shapes[[1L]], ", ", shapes[[2L]], ")")
    on  <- shapes[[1L]] / sum(shapes)
    off <- shapes[[2L]] / sum(shapes)
    # the spike-and-slab total: {full} and {total} have the atom 'off' at zero
    total <- prior_spike_and_slab(prior("beta", list(2, 3)), prior_inclusion = prior("beta", as.list(shapes)))
    fit <- .R2_action_prior_fit(prior_R2(c("x", "z"), total = total, model = R2_model(sigma = 1)), formula = ~ x + z, n = 200L)$fit
    catalog <- parameter_catalog(fit)
    for(target in c("R2{full}", "R2{total}")){
      density <- parameter_prior_density(fit, parameter_catalog_resolve(catalog, target))
      expect_identical(density$points$x, 0, info = paste(label, target))
      expect_identical(density$points$p, off, info = paste(label, target))
      expect_identical(.R2_action_probabilities(fit, paste(target, "<= 0"), conditional = FALSE)[["prior"]], off,
                       info = paste(label, target))
    }
    core <- attr(fit, "prior_list")$mu_R2
    expect_identical(weights_of(.bt_R2_core_full_law(core)), c(off, on), info = label)
    marginals <- .bt_R2_gate_marginals(core$gates, core$terms)
    expect_identical(c(marginals$null, marginals$budget), c(off, on), info = label)
    expect_identical(unname(marginals$closed), c(off, off), info = label)
    expect_identical(weights_of(.bt_R2_quantity_law(fit, list(type = "coordinate", dependencies = "mu_R2_indicator"))),
                     c(off, on), info = label)

    # a gated coefficient: its atom is the closed side of its gate law
    gated <- .R2_action_bind(prior_R2(c("x", "z"), inclusion = list(x = prior("beta", as.list(shapes))),
                                      model = R2_model(sigma = 1)), formula = ~ x + z)
    law <- .bt_R2_gated_coefficient_law(gated, list(type = "coordinate", dependencies = "mu_x"))
    expect_identical(weights_of(law), c(off, on), info = label)
    marginals <- .bt_R2_gate_marginals(gated$mu_R2$gates, gated$mu_R2$terms)
    expect_identical(c(marginals$closed[["x"]], marginals$open[["x"]]), c(off, on), info = label)
    # (log1p(-p) for p <= 1/2, log(q) otherwise)
    expect_identical(.bt_R2_gate_log_closed_from(gated$mu_R2$gates$law, 1L), if(on > 1 / 2) log(off) else log1p(-on),
                     info = label)
  }

  # a fixed probability: the pair is (p, 1 - p)
  law <- .bt_R2_probability_law(prior("spike", list(0.6)), "p")
  expect_identical(c(law$p, law$q), c(0.6, 1 - 0.6))
})

test_that("the conditioned law of a term keeps a slab with a tiny open probability", {

  # x is open with probability 1e-20; given z open the law of x has its slab
  prior_list <- .R2_action_bind(prior_R2(c("x", "z"), inclusion = list(x = prior("spike", list(1e-20)), z = prior("spike", list(0.5))),
                                         model = R2_model(sigma = 1)), formula = ~ x + z)
  event <- .condition_event(prior_list, "mu_z", "AND")
  law <- .bt_R2_conditioned_law(prior_list, event, "mu_x")
  expect_true(is.prior.mixture(law))
  weights <- vapply(unclass(law)[seq_along(law)], `[[`, numeric(1), "prior_weights")
  expect_identical(weights, c(1 - 1e-20, 1e-20))
  expect_true(isTRUE(unclass(law)[[2L]]$gated_slab))
})

test_that("a budget whose terms are all absent or excluded is the empty configuration under 'remove'", {

  extra <- list(x = prior("normal", list(0, 1)))
  # f and z absent from the formula: the budget is bound, its total is zero
  empty <- .R2_action_bind(prior_R2(terms = c("f", "z")), formula = ~ x, extra = extra)
  core <- empty$mu_R2
  expect_true(is.prior.R2_budget(core))
  expect_identical(core$unit_term, c("f", "z"))
  syntax <- .bt_R2_core_syntax(core)
  expect_match(syntax, "mu_R2 <- 0 * mu_R2_variable", fixed = TRUE)
  expect_match(syntax, "mu_R2_allocation[1] <- 0", fixed = TRUE)
  expect_match(syntax, "mu_R2_allocation[2] <- 0", fixed = TRUE)
  # all terms excluded by point priors at zero
  zeros <- .R2_action_bind(prior_R2(terms = c("x", "z")), formula = ~ x + z,
                           extra = list(x = prior("spike", list(0)), z = prior("spike", list(0))))
  expect_true(is.prior.R2_budget(zeros$mu_R2))
  # the conflict check of convention and concentration applies
  expect_error(.R2_action_bind(prior_R2(terms = "f", model = R2_model(concentration = "fixed_total")), formula = ~ x, extra = extra),
               "this formula lacks or excludes its term 'f'", class = "BayesTools_R2_gate_action_conflict")
  # "redistribute" drops the budget, as before
  dropped <- .R2_action_bind(prior_R2(terms = c("f", "z"), gate_action = "redistribute"), formula = ~ x, extra = extra)
  expect_identical(names(dropped), c("mu_intercept", "mu_x"))

  # its quantities: {total} is zero in every draw, {full} has the declared law
  prior_fit <- .R2_action_prior_fit(prior_R2(terms = c("f", "z"), total = prior("beta", list(2, 3))),
                                    formula = ~ x, extra = extra, n = 4000L)
  draws <- prior_fit$draws
  expect_true(all(draws[, "mu_R2"] == 0))
  expect_identical(unname(draws[, "mu_R2_full"]), unname(draws[, "mu_R2_variable"]))
  estimates <- JAGS_estimates_table(prior_fit$fit)
  expect_identical(unname(estimates["(mu) R2{total}", "Mean"]), 0)
  expect_true("(mu) R2{full}" %in% rownames(estimates))
  full <- .R2_action_probabilities(prior_fit$fit, "R2{full} > 0.4", conditional = FALSE)
  expect_equal(full[["prior"]], stats::pbeta(0.4, 2, 3, lower.tail = FALSE), tolerance = 1e-10)
  expect_lt(abs(full[["posterior"]] - full[["prior"]]), 4 * sqrt(full[["prior"]] * (1 - full[["prior"]]) / nrow(draws)))

  # print(): the realized total is zero with probability 1, also with a spike
  # (the Beta law is then the law given that the budget is included, with the
  # spike probability beside it); lpdf() has no continuous part and no warning
  spiked <- ", R2 ~ Beta(2, 3) in the full model given that the budget is included (excluded by the spike with probability 0.65),"
  for(total in list(prior("beta", list(2, 3)), .R2_action_spike(0.35, prior("beta", list(2, 3))))){
    core <- .R2_action_bind(prior_R2(terms = c("f", "z"), total = total), formula = ~ x, extra = extra)$mu_R2
    expect_output(print(core), paste0("R2 = 0 with probability 1 (no declared term of the budget is in the formula)",
                                      if(is.prior.spike_and_slab(total)) spiked else ", R2 ~ Beta(2, 3) in the full model,",
                                      " the shares of closed and absent terms removed"), fixed = TRUE)
    expect_no_warning(value <- lpdf(core, c(0.3, NA)))
    expect_identical(value, c(-Inf, NA_real_))
  }
  # the complete spiked core
  core <- .R2_action_bind(prior_R2(terms = c("x", "z"), total = .R2_action_spike(0.35, prior("beta", list(2, 3)))),
                          formula = ~ x + z)$mu_R2
  expect_output(print(core), paste0("R2 gated budget 'R2': R2 = 0 with probability 0.65", spiked,
                                    " the shares of closed and absent terms removed"), fixed = TRUE)
})

test_that("a full-model total of 1 gives zero where no unit is open and a classed error where one is open", {

  budget <- prior_R2(c("x", "z"), total = prior("beta", list(1, 0.1)), inclusion = prior("spike", list(0.005)),
                     model = R2_model(law = "normal", sigma = 1))
  prior_list <- .R2_action_bind(budget, formula = ~ x + z)
  zero_where <- function(draws, rows) all(draws[rows, c("mu_x", "mu_z", "mu_R2")] == 0)
  closed_at_1 <- function(draws){
    draws[, "mu_R2_variable"] == 1 & draws[, "mu_R2_gate[1]"] == 0 & draws[, "mu_R2_gate[2]"] == 0
  }
  # prior draws: Beta(1, 0.1) returns 1 on about 2.5% of the draws
  draws <- .generate_prior_sample_matrix(prior_list, 1000L, seed = 812L)
  expect_gt(sum(closed_at_1(draws)), 0L)
  expect_true(all(is.finite(draws)))
  expect_true(zero_where(draws, closed_at_1(draws)))
  # the replay of the coefficient nodes on hand-built states at r = 1: every
  # unit closed, then the unit of x open
  state <- draws[rep(which(closed_at_1(draws))[1L], 2L), , drop = FALSE]
  state[2L, c("mu_R2_gate[1]", "mu_R2_open[1]")] <- 1
  replay <- function(term, row){
    as.vector(.bt_deterministic_node_evaluate(.bt_dnode_R2_coefficient(term, prior_list[[term]]),
                                              .bt_deterministic_lookup(state[row, , drop = FALSE], list())))
  }
  expect_identical(c(replay("mu_x", 1L), replay("mu_z", 1L), replay("mu_z", 2L)), c(0, 0, 0))
  expect_error(replay("mu_x", 2L), "or equal 1 only where every unit of the term is closed",
               class = "BayesTools_R2_invalid_state")
  # the JAGS text guards the scale of a closable unit where it is closed
  skip_if_not_installed("rjags")
  fit <- JAGS_fit("model { y ~ dnorm(0, 1) }", data = list(y = 0), prior_list = list(),
                  formula_list = list(mu = ~ x + z), formula_data_list = list(mu = .R2_action_fit_data()),
                  formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), R2 = budget)),
                  chains = 1L, adapt = 100L, burnin = 100L, sample = 1800L, seed = 539L, silent = TRUE)
  draws <- as.matrix(coda::as.mcmc.list(fit))
  expect_gt(sum(closed_at_1(draws)), 0L)
  expect_true(all(is.finite(draws[, c("mu_x", "mu_z", "mu_R2", "mu_R2_full")])))
  expect_true(zero_where(draws, closed_at_1(draws)))
  expect_true(all(is.finite(JAGS_estimates_table(fit)[, "Mean"])))
})

test_that("the bridge values of a core follow the rule of the compiled nodes and refuse states outside the model", {

  absent <- .R2_action_bind(prior_R2(terms = c("x", "z", "f", "w")))$mu_R2
  values <- .bt_R2_core_bridge_values(absent)
  state <- function(core, r, eta){
    matrix(c(r, eta), nrow = 1L, dimnames = list(NULL, .bt_R2_core_bridge_coordinates(core)))
  }
  # the compiled node: r E_open / ((1 - r) E + r E_open + step(-E_open)), with
  # E_open the Gamma coordinates of the retained x, z and f
  jags <- function(r, eta){
    open <- sum(eta[1:3])
    r * open / ((1 - r) * sum(eta) + r * open + (open == 0))
  }
  for(case in list(list(0.4, c(0.5, 1, 2, 0.5)), list(1, c(0.5, 1, 2, 0.5)), list(0, c(0.5, 1, 2, 0.5)),
                   list(1, c(0, 0, 0, 2)), list(0.4, c(0, 0, 0, 2)))){
    out <- values(state(absent, case[[1L]], case[[2L]]))
    expect_identical(unname(out$mu_R2), jags(case[[1L]], case[[2L]]))
    expect_identical(unname(out$mu_R2_full), case[[1L]])
    expect_identical(.JAGS_marglik_parameters.R2_budget(as.list(state(absent, case[[1L]], case[[2L]])[1L, ]), absent), out)
  }
  expect_identical(unname(values(state(absent, 1, c(0, 0, 0, 2)))$mu_R2), 0)
  for(case in list(list(1.5, c(1, 1, 1, 1)), list(-0.1, c(1, 1, 1, 1)), list(NaN, c(1, 1, 1, 1)),
                   list(0.4, c(-1, 1, 1, 1)), list(0.4, c(Inf, 1, 1, 1)), list(0.4, c(NA, 1, 1, 1)),
                   list(0.4, c(0, 0, 0, 0)))){
    expect_error(values(state(absent, case[[1L]], case[[2L]])), class = "BayesTools_R2_invalid_state")
  }
  # the empty core: the realized total is zero
  empty <- .R2_action_bind(prior_R2(terms = c("f", "z")), formula = ~ x, extra = list(x = prior("normal", list(0, 1))))$mu_R2
  out <- .bt_R2_core_bridge_values(empty)(state(empty, 0.4, c(1, 2)))
  expect_identical(unname(out$mu_R2), 0)
  expect_identical(unname(out$mu_R2_full), 0.4)
})

test_that("the empty configuration: {total} is a point at zero, no inclusion row, {full} keeps its law, conditional requests are refused", {

  extra <- list(x = prior("normal", list(0, 1)))
  beta <- prior("beta", list(2, 3))
  for(slab in c(1, 0.35)){
    label <- paste("slab probability", slab)
    total <- if(slab == 1) beta else .R2_action_spike(slab, beta)
    empty <- .R2_action_prior_fit(prior_R2(terms = c("f", "z"), total = total), formula = ~ x, extra = extra, n = 4000L)
    fit <- empty$fit
    full_draws <- unname(empty$draws[, "mu_R2_full"])
    catalog <- parameter_catalog(fit)
    total_selection <- parameter_catalog_resolve(catalog, "R2{total}")
    full_selection <- parameter_catalog_resolve(catalog, "R2{full}")

    # {total}: structural point support at zero with atom mass one
    mixed <- parameter_mixed_posterior(fit, total_selection)
    support <- posterior_metadata(mixed, "support")
    expect_identical(support$type, "points", info = label)
    expect_identical(as.vector(support$points), 0, info = label)
    expect_identical(posterior_metadata(mixed, "atoms")$mass, 1, info = label)
    density <- parameter_prior_density(fit, total_selection)
    expect_identical(density$points$x, 0, info = label)
    expect_identical(density$points$p, 1, info = label)
    # (a posterior hypothesis about a fixed quantity is undefined)
    expect_error(hypothesis_BF(fit, "R2{total} > 0.1", conditional = FALSE), "is fixed by the fitted model",
                 class = "BayesTools_hypothesis_fixed", info = label)

    # no inclusion row: the budget is never on (no row rather than zeros)
    expect_identical(nrow(JAGS_inference_table(fit)), 0L, info = label)
    expect_false(any(grepl("inclusion", rownames(JAGS_estimates_table(fit)), fixed = TRUE)), info = label)
    owned <- catalog$quantities[catalog$quantities$owner_type == "r2_budget", ]
    expect_false("budget_inclusion" %in% owned$quantity, info = label)

    # unconditional {full}: the declared law (with the atom of the spike) and its draws
    mixed <- parameter_mixed_posterior(fit, full_selection)
    expect_identical(sort(as.vector(mixed)), sort(full_draws), info = label)
    expect_equal(sum(posterior_metadata(mixed, "atoms")$mass), mean(full_draws == 0), tolerance = 1e-12, info = label)
    probabilities <- .R2_action_probabilities(fit, "R2{full} > 0.4", conditional = FALSE)
    expect_equal(probabilities[["prior"]], slab * stats::pbeta(0.4, 2, 3, lower.tail = FALSE), tolerance = 1e-10, info = label)
    expect_equal(probabilities[["posterior"]], mean(full_draws > 0.4), tolerance = 1e-12, info = label)
    expect_equal(unname(JAGS_estimates_table(fit)["(mu) R2{full}", "Mean"]), mean(full_draws), tolerance = 1e-12, info = label)

    # conditional requests: the inclusion event has probability zero
    for(selection in list(total_selection, full_selection)){
      expect_error(parameter_mixed_posterior(fit, selection, conditional = TRUE),
                   "it has prior probability zero in this model", class = "BayesTools_no_inclusion_event", info = label)
    }
    for(hypothesis in c("R2{total} > 0.1", "R2{full} > 0.4")){
      expect_error(hypothesis_BF(fit, hypothesis, conditional = TRUE),
                   "it has prior probability zero in this model", class = "BayesTools_no_inclusion_event", info = label)
    }
    estimates <- JAGS_estimates_table(fit, conditional = TRUE)
    expect_true(all(is.na(unlist(estimates[c("(mu) R2{total}", "(mu) R2{full}"), c("Mean", "SD")]))), info = label)
    expect_match(paste(attr(estimates, "warnings"), collapse = " "), "could not be computed due to no posterior samples",
                 fixed = TRUE, info = label)
  }
})

test_that("the realized total of the empty configuration and the allocation of absent units are structural constants of a fit", {

  skip_if_not_installed("rjags")
  data <- .R2_action_fit_data()
  # w has its own prior; x and z, the terms of the budget, are absent
  fit <- JAGS_fit(
    model_syntax = "model { for(i in 1:N){ y[i] ~ dnorm(mu[i], pow(sigma, -2)) } }",
    data = list(y = data$y, N = nrow(data)), prior_list = list(sigma = prior("exponential", list(1))),
    formula_list = list(mu = ~ w), formula_data_list = list(mu = data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), w = prior("normal", list(0, 1)),
      R2 = prior_R2(c("x", "z"), total = prior("beta", list(2, 3)), model = R2_model(sigma = "sigma")))),
    chains = 2, adapt = 200, burnin = 200, sample = 1000, seed = 1, silent = TRUE)
  coordinates <- parameter_coordinates(fit)
  role <- function(names) coordinates$convergence_role[match(names, coordinates$coordinate_name)]
  expect_identical(role(c("mu_R2", "mu_R2_allocation[1]", "mu_R2_allocation[2]", "mu_R2_full")),
                   c("structural", "structural", "structural", "sampled"))
  converged <- JAGS_check_convergence(fit, max_Rhat = 1.1, min_ESS = 100, max_error = 0.1, max_SD_error = 0.2)
  expect_true(converged)
  diagnostics <- attr(converged, "diagnostics")
  # the default leaves out the full-model R-squared; a monitor that names it
  # checks it
  expect_identical(diagnostics$state[match(c("mu_R2", "mu_R2_full"), diagnostics$parameter)],
                   c("structural_constant", "not_requested"))
  requested <- attr(JAGS_check_convergence(fit, max_Rhat = 1.1, min_ESS = 100, max_error = 0.1, max_SD_error = 0.2,
                                           monitor = "mu_R2_full"), "diagnostics")
  expect_identical(requested$state[requested$parameter == "mu_R2_full"], "assessable")
  # the estimates table shows no MCMC diagnostics for a structural constant
  estimates <- JAGS_estimates_table(fit)
  expect_identical(unname(estimates["(mu) R2{total}", "Mean"]), 0)
  expect_true(all(is.na(unlist(estimates["(mu) R2{total}", c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat")]))))
  expect_false(anyNA(unlist(estimates["(mu) R2{full}", c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat")])))
  expect_message(density <- JAGS_diagnostics(fit, parameter = "mu_R2", type = "density", plot_type = "ggplot"),
                 "No diagnostic plots are produced", fixed = TRUE)
  expect_null(density)

  # a partial core: the allocation of its absent unit is structural, the
  # realized total is sampled
  core <- .R2_action_bind(prior_R2(c("x", "z"), model = R2_model(sigma = 1)), formula = ~ x)$mu_R2
  roles <- .bt_convergence_role_prior("mu_R2", core)
  expect_identical(roles$role[match(c("mu_R2", "mu_R2_allocation[1]", "mu_R2_allocation[2]"), roles$name)],
                   c("sampled", "derived", "structural"))
})

test_that("a term with a core that cannot close plots as its continuous law and is no conditional parameter", {

  binds <- list(
    partial_remove           = list(.R2_action_bind(prior_R2(c("x", "z"), model = R2_model(sigma = 1)), formula = ~ x), "mu_x"),
    partially_gated_remove   = list(.R2_action_bind(prior_R2(c("x", "z"), inclusion = list(x = prior("spike", list(0.5))),
                                                             model = R2_model(sigma = 1)), formula = ~ x + z), "mu_z"),
    partially_gated_redistribute = list(.R2_action_bind(prior_R2(c("x", "z"), inclusion = list(x = prior("spike", list(0.5))),
                                                                 gate_action = "redistribute", model = R2_model(sigma = 1)),
                                                        formula = ~ x + z), "mu_z"))
  for(case in names(binds)){
    prior_list <- binds[[case]][[1L]]
    term <- prior_list[[binds[[case]][[2L]]]]
    components <- .bt_R2_gated_plot_components(term)
    expect_length(components, 1L)
    expect_true(isTRUE(components[[1L]]$gated_slab), info = case)
    expect_identical(components[[1L]]$prior_weights, 1, info = case)
    expect_s3_class(plot(term, plot_type = "ggplot"), "ggplot")
    expect_s3_class(plot_prior_list(list(term), plot_type = "ggplot"), "ggplot")
    expect_false(.condition_label_has_event(prior_list, binds[[case]][[2L]]), info = case)
  }
  # the gated term keeps its atom
  gated <- binds$partially_gated_remove[[1L]]$mu_x
  expect_identical(vapply(.bt_R2_gated_plot_components(gated), `[[`, numeric(1), "prior_weights"), c(0.5, 0.5))
  expect_true(.condition_label_has_event(binds$partially_gated_remove[[1L]], "mu_x"))

  # a term open with probability 1e-20 keeps its slab
  tiny <- .R2_action_bind(prior_R2(c("x", "z"), inclusion = list(x = prior("spike", list(1e-20)), z = prior("spike", list(0.5))),
                                   model = R2_model(sigma = 1)), formula = ~ x + z)$mu_x
  components <- .bt_R2_gated_plot_components(tiny)
  expect_identical(vapply(components, `[[`, numeric(1), "prior_weights"), c(1e-20, 1))
  expect_true(isTRUE(components[[1L]]$gated_slab))
  expect_s3_class(plot(tiny, plot_type = "ggplot"), "ggplot")

  # the always open term of a partial fit: a conditional hypothesis is the
  # unconditional one, and its model average plots with its prior
  budget <- prior_R2(c("x", "z"), model = R2_model(sigma = 1))
  partial <- .R2_action_prior_fit(budget, formula = ~ x, n = 1000L, seed = 1234L)$fit
  complete <- .R2_action_prior_fit(budget, formula = ~ x + z, n = 1000L, seed = 1234L)$fit
  expect_identical(.R2_action_probabilities(partial, "x > 0", conditional = TRUE),
                   .R2_action_probabilities(partial, "x > 0", conditional = FALSE))
  models <- lapply(list(complete, partial), function(fit) list(fit = fit, marglik = bridgesampling_object(0), prior_weights = 1))
  mixed <- mix_posteriors(models, "mu_x", list(mu_x = c(FALSE, FALSE)), seed = 1L, n_samples = 200L)
  expect_s3_class(plot_posterior(mixed, parameter = "mu_x", prior = TRUE, plot_type = "ggplot"), "ggplot")
})

test_that("the total of a core plots by its law on every route", {

  extra <- list(x = prior("normal", list(0, 1)))
  empty <- .R2_action_bind(prior_R2(c("f", "z")), formula = ~ x, extra = extra)$mu_R2
  partial <- .R2_action_bind(prior_R2(c("x", "z"), model = R2_model(sigma = 1)), formula = ~ x)$mu_R2
  expect_s3_class(plot(empty, plot_type = "ggplot"), "ggplot")
  expect_s3_class(plot_prior_list(list(empty), plot_type = "ggplot"), "ggplot")
  # a gated core with a law (its atom at zero and the Beta slab): the same
  # plot on both routes
  spiked <- .R2_action_bind(prior_R2(c("x", "z"), total = .R2_action_spike(0.6), model = R2_model(sigma = 1)), formula = ~ x + z)$mu_R2
  layers <- function(plot) lapply(ggplot2::ggplot_build(plot)$data, function(layer) layer[, intersect(c("x", "y"), names(layer))])
  expect_equal(layers(plot_prior_list(list(spiked), plot_type = "ggplot", n_points = 500)),
               layers(plot(spiked, plot_type = "ggplot", n_points = 500)), tolerance = 1e-12)
  # a partial core, the realized total of its open set: the same curve inside
  # the support (at zero, where its density diverges, plot() draws the point
  # (0, 0) and plot_prior_list() starts inside, as for a Beta(0.5, 1) prior)
  inside <- function(plot){
    curve <- layers(plot)[[1L]]
    curve <- curve[curve$x > 0, ]
    rownames(curve) <- NULL
    curve
  }
  expect_equal(inside(plot_prior_list(list(partial), plot_type = "ggplot", n_points = 500)),
               inside(plot(partial, plot_type = "ggplot", n_points = 500)), tolerance = 1e-12)
  expect_equal(inside(plot(partial, plot_type = "ggplot", n_points = 500))$y[1:3],
               mpdf(partial, inside(plot(partial, plot_type = "ggplot", n_points = 500))$x[1:3]), tolerance = 1e-12)

  # the mixed posterior of a partial fit's total carries the law of the
  # realized total and plots with it
  fit <- .R2_action_prior_fit(prior_R2(c("x", "z"), model = R2_model(sigma = 1)), formula = ~ x, n = 1000L)$fit
  mixed <- as_mixed_posteriors(fit, parameters = "mu_R2")
  expect_true(.bt_R2_is_total_state(attr(mixed$mu_R2, "prior_list")))
  # its prior overlay: the curve of the law (drawn first), mpdf() of the core
  # to 1e-6 (the display interpolates its log density to 1e-6), then the
  # posterior curve (that of the plot without the prior), and no spike
  # (the open set {x} has no atom at zero, nor do the draws)
  overlay <- plot_posterior(mixed, parameter = "mu_R2", prior = TRUE, plot_type = "ggplot")
  posterior_only <- plot_posterior(mixed, parameter = "mu_R2", prior = FALSE, plot_type = "ggplot")
  built <- ggplot2::ggplot_build(overlay)$data
  expect_false(any(vapply(built, function(layer) "yend" %in% names(layer), logical(1))))
  posterior_curve <- ggplot2::ggplot_build(posterior_only)$data
  expect_length(posterior_curve, 1L)
  expect_length(built, 2L)
  expect_equal(built[[2L]][, c("x", "y")], posterior_curve[[1L]][, c("x", "y")])
  prior_curve <- built[[1L]]
  prior_curve <- prior_curve[prior_curve$x > 0 & prior_curve$x < 1, ]
  expect_gt(nrow(prior_curve), 100L)
  expect_lt(max(abs(prior_curve$y / mpdf(attr(fit, "prior_list")$mu_R2, prior_curve$x) - 1)), 1e-6)
})

test_that("mix_posteriors() mixes the zero total of the empty configuration as a model without the budget", {

  # a model that excludes both terms and the complete model, of equal
  # probability: under "remove" the first has the empty configuration (its
  # total is zero), under "redistribute" no budget
  mix <- function(gate_action){
    budget <- prior_R2(c("x", "z"), gate_action = gate_action)
    excluded <- .R2_action_prior_fit(budget, formula = ~ x + z, n = 1000L, seed = 1234L,
                                     extra = list(x = prior("spike", list(0)), z = prior("spike", list(0))))
    complete <- .R2_action_prior_fit(budget, formula = ~ x + z, n = 1000L, seed = 1234L)
    models <- list(list(fit = excluded$fit, marglik = bridgesampling_object(0), prior_weights = 1),
                   list(fit = complete$fit, marglik = bridgesampling_object(0), prior_weights = 1))
    mix_posteriors(models, "mu_R2", list(mu_R2 = c(FALSE, FALSE)), seed = 4L, n_samples = 100L)$mu_R2
  }
  remove <- mix("remove")
  redistribute <- mix("redistribute")
  component <- .bt_draws_component(remove)
  # the draws of the first model are zeros, those of the second are not
  expect_true(any(component == 1L) && any(component == 2L))
  expect_identical(sum(remove == 0), sum(component == 1L))
  expect_identical(as.vector(remove), as.vector(redistribute))
  expect_identical(component, .bt_draws_component(redistribute))
  # the declared model probabilities and the atom at zero
  probabilities <- .bt_meta_get(remove, "model_probabilities")
  expect_equal(probabilities$prior$probabilities, c(0.5, 0.5), tolerance = 1e-15)
  expect_equal(probabilities$posterior$probabilities, c(0.5, 0.5), tolerance = 1e-15)
  expect_identical(probabilities, .bt_meta_get(redistribute, "model_probabilities"))
  expect_identical(.posterior_atoms_get(remove)$mass, .posterior_atoms_get(redistribute)$mass)
  expect_equal(sum(.posterior_atoms_get(remove)$mass), 0.5, tolerance = 1e-15)
})

test_that("mix_posteriors() refuses the realized total of a partial or gated core with a classed error, unless its model is inactive", {

  budget <- function(gate_action, ...) prior_R2(c("x", "z"), gate_action = gate_action, ...)
  models <- function(fits, weights){
    Map(function(fit, weight) list(fit = fit, marglik = bridgesampling_object(0), prior_weights = weight), fits, weights)
  }
  fits <- function(gate_action, ...){
    list(partial  = .R2_action_prior_fit(budget(gate_action, ...), formula = ~ x, n = 1000L, seed = 1234L)$fit,
         complete = .R2_action_prior_fit(budget(gate_action, ...), formula = ~ x + z, n = 1000L, seed = 1235L)$fit)
  }
  remove <- fits("remove")
  # a model whose formula lacks z under "remove": the realized total has no
  # prior distribution for the mixture
  error <- tryCatch(mix_posteriors(models(remove, c(1, 1)), "mu_R2", list(mu_R2 = c(FALSE, FALSE)), seed = 4L, n_samples = 100L),
                    error = identity)
  expect_s3_class(error, c("BayesTools_R2_unavailable", "BayesTools_R2_condition"))
  expect_match(conditionMessage(error), "The posterior samples of 'mu_R2' cannot be mixed: under gate_action = 'remove'", fixed = TRUE)
  expect_match(conditionMessage(error), "Use prior_R2(gate_action = 'redistribute')", fixed = TRUE)
  expect_match(conditionMessage(error), "or one fit with inclusion gates on these terms", fixed = TRUE)
  # "redistribute" gives each model its Beta total
  redistribute <- mix_posteriors(models(fits("redistribute"), c(1, 1)), "mu_R2", list(mu_R2 = c(FALSE, FALSE)),
                                 seed = 4L, n_samples = 100L)$mu_R2
  expect_setequal(unique(.bt_draws_component(redistribute)), 1:2)

  # a partial model with neither prior nor posterior probability takes no
  # part: prior weight zero, or masked by conditional averaging
  complete_draws <- as.matrix(coda::as.mcmc.list(remove$complete))[, "mu_R2"]
  zero <- mix_posteriors(models(remove, c(0, 1)), "mu_R2", list(mu_R2 = c(FALSE, FALSE)), seed = 4L, n_samples = 100L)$mu_R2
  masked <- mix_posteriors(models(remove, c(1, 1)), "mu_R2", list(mu_R2 = c(TRUE, FALSE)), conditional = TRUE,
                           seed = 4L, n_samples = 100L)$mu_R2
  for(mixed in list(zero, masked)){
    expect_true(all(.bt_draws_component(mixed) == 2L))
    expect_true(all(as.vector(mixed) %in% complete_draws))
    expect_equal(unname(.bt_meta_get(mixed, "model_probabilities")$prior$probabilities), c(0, 1), tolerance = 1e-15)
    expect_equal(sum(.posterior_atoms_get(mixed)$mass), 0)
  }
  # the inactive partial core keeps the total declared: with only an active
  # model without the budget, the total is zero, as when the inactive model
  # declares a complete budget
  info <- JAGS_formula(~ x, "mu", .R2_action_fit_data(), list(intercept = prior("normal", list(0, 1)), x = prior("normal", list(0, 1))))
  without <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(.generate_prior_sample_matrix(info$prior_list, 1000L, seed = 1236L))),
                                         info$prior_list, formula_design = list(mu = info$formula_design))
  zero <- mix_posteriors(models(list(remove$partial, without), c(0, 1)), "mu_R2", list(mu_R2 = c(FALSE, FALSE)),
                         seed = 4L, n_samples = 100L)$mu_R2
  masked <- mix_posteriors(models(list(remove$partial, without), c(1, 1)), "mu_R2", list(mu_R2 = c(TRUE, FALSE)),
                           conditional = TRUE, seed = 4L, n_samples = 100L)$mu_R2
  complete <- mix_posteriors(models(list(remove$complete, without), c(0, 1)), "mu_R2", list(mu_R2 = c(FALSE, FALSE)),
                             seed = 4L, n_samples = 100L)$mu_R2
  for(mixed in list(zero, masked, complete)){
    expect_identical(as.vector(mixed), rep(0, 100L))
    expect_true(all(.bt_draws_component(mixed) == 2L))
    expect_equal(unname(.bt_meta_get(mixed, "model_probabilities")$prior$probabilities), c(0, 1), tolerance = 1e-15)
    expect_equal(sum(.posterior_atoms_get(mixed)$mass), 1)
  }
  # a parameter that no model declares stays unavailable
  expect_error(mix_posteriors(models(list(without, without), c(1, 1)), "mu_R2", list(mu_R2 = c(FALSE, FALSE)),
                              seed = 4L, n_samples = 100L),
               "The parameter 'mu_R2' is not available in any model prior list.", fixed = TRUE)

  # a gated budget averages over its models within its fit, under either action
  for(gate_action in c("remove", "redistribute")){
    gated <- fits(gate_action, inclusion = prior("spike", list(0.5)))
    expect_error(mix_posteriors(models(gated, c(1, 1)), "mu_R2", list(mu_R2 = c(FALSE, FALSE)), seed = 4L, n_samples = 100L),
                 "has inclusion gates or a spike-and-slab total, so that one fit averages over its models", fixed = TRUE,
                 class = "BayesTools_R2_unavailable")
  }
})

test_that("mix_posteriors() refuses the shares of a budget, catalog quantities, with a classed error; the allocation vector mixes as the backend allocation", {

  partial <- c(x = 1, z = 0.5, f = 2, w = 1.5)
  tau <- list(tau = prior("normal", list(0, 1), list(0, Inf)))
  mix <- function(fit, parameter){
    models <- rep(list(list(fit = fit, marglik = bridgesampling_object(0), prior_weights = 1)), 2L)
    mix_posteriors(models, parameter, stats::setNames(list(c(FALSE, FALSE)), parameter), seed = 4L, n_samples = 100L)
  }
  for(gate_action in c("remove", "redistribute")){
    budgets <- list(
      ungated = prior_R2(gate_action = gate_action),
      gated = prior_R2(gate_action = gate_action, inclusion = prior("spike", list(0.5))),
      partial_source = prior_R2(terms = names(partial), allocation = R2_dirichlet(partial), total = parameter_source("tau"),
                                gate_action = gate_action)
    )
    for(case in names(budgets)){
      fit <- .R2_action_prior_fit(budgets[[case]], n = 200L, parameters = tau)$fit
      for(name in c("R2[share: x]", "(mu) R2[share: x]", "mu_R2_allocation[x]")){
        label <- paste(gate_action, case, name)
        error <- tryCatch(mix(fit, name), error = identity)
        expect_s3_class(error, c("BayesTools_R2_unavailable", "BayesTools_R2_condition"))
        expect_match(conditionMessage(error), paste0("The posterior samples of '", name, "' cannot be mixed: it is the share ",
                     "of the term 'x' in the realized R-squared of the budget 'R2' (the parameter catalog quantity"),
                     fixed = TRUE, info = label)
        expect_match(conditionMessage(error), "not a prior-list parameter, and mix_posteriors() mixes prior-list parameters",
                     fixed = TRUE, info = label)
        expect_match(conditionMessage(error), "The estimates tables (JAGS_estimates_table()) and parameter_mixed_posterior()",
                     fixed = TRUE, info = label)
      }
    }
    # the vector of a partial budget with an external total: the backend
    # allocation over the units of the fit, the absent w included under "remove"
    mixed <- mix(fit, "mu_R2_allocation")$mu_R2_allocation
    expect_identical(ncol(mixed), if(gate_action == "remove") 4L else 3L)
  }
  # other names that no prior list holds keep the generic error
  error <- tryCatch(mix(fit, "mu_R2_allocation[1]"), error = identity)
  expect_false(inherits(error, "BayesTools_R2_condition"))
  expect_identical(conditionMessage(error), "The parameter 'mu_R2_allocation[1]' is not available in any model prior list.")
})

test_that("the share refusal of mix_posteriors() reads the catalogs of the models that take part and names a share only when they agree", {

  data <- .R2_action_fit_data()
  prior_fit <- function(namespace, formula, priors){
    info  <- JAGS_formula(formula, namespace, data, c(list(intercept = prior("normal", list(0, 1))), priors))
    draws <- .generate_prior_sample_matrix(info$prior_list, 200L, seed = 1L)
    .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), info$prior_list,
                                formula_design = stats::setNames(list(info$formula_design), namespace))
  }
  budget_fit <- function(namespace){
    prior_fit(namespace, ~ x + z, list(R2 = prior_R2(c("x", "z"), model = R2_model(sigma = 1))))
  }
  mix <- function(fits, weights, parameter){
    models <- lapply(seq_along(fits), function(i){
      list(fit = fits[[i]], marglik = bridgesampling_object(0), prior_weights = weights[[i]])
    })
    tryCatch(mix_posteriors(models, parameter, stats::setNames(list(rep(FALSE, length(fits))), parameter),
                            seed = 4L, n_samples = 100L), error = identity)
  }
  generic <- function(parameter){
    paste0("The parameter '", parameter, "' is not available in any model prior list.")
  }
  mu <- budget_fit("mu")
  nu <- budget_fit("nu")

  # one alias, a share of a different formula parameter in each fit: the same
  # refusal in either order, listing both quantities
  mu_first <- mix(list(mu, nu), c(1, 1), "R2[share: x]")
  nu_first <- mix(list(nu, mu), c(1, 1), "R2[share: x]")
  expect_s3_class(mu_first, c("BayesTools_R2_unavailable", "BayesTools_R2_condition"))
  expect_s3_class(nu_first, "BayesTools_R2_unavailable")
  expect_identical(conditionMessage(nu_first), conditionMessage(mu_first))
  expect_match(conditionMessage(mu_first), paste0(
    "The posterior samples of 'R2[share: x]' cannot be mixed: the name refers to different shares in the fits of the ",
    "mixture (the parameter catalog quantities '(mu) R2[share: x]', '(nu) R2[share: x]')"), fixed = TRUE)
  expect_match(conditionMessage(mu_first), "The estimates tables (JAGS_estimates_table()) and parameter_mixed_posterior()",
               fixed = TRUE)
  expect_match(conditionMessage(mu_first),
               "Where the prior lists hold the vectors 'mu_R2_allocation', 'nu_R2_allocation', they mix as", fixed = TRUE)

  # three fits, two of them the same share under different display labels:
  # the same refusal in every order, listing every distinct label
  local_mocked_s3_method("parameter_catalog", "bt_test_share_label", function(object, ...){
    catalog <- NextMethod()
    i <- match(attr(object, "bt_test_target"), catalog$quantities$canonical_name)
    label <- attr(object, "bt_test_label")
    if(!is.null(label)){
      parts <- catalog$quantities$label_parts[[i]]
      parts$components <- label
      catalog$quantities$label_parts[[i]] <- parts
      catalog$quantities$display_label[[i]] <- paste0("(mu) ", label)
    }
    alias <- data.frame(alias = "labelled_share", quantity_id = catalog$quantities$quantity_id[[i]],
                        namespace = catalog$quantities$namespace[[i]], component = catalog$quantities$component[[i]],
                        simplified = FALSE)
    parameter_catalog_extend(catalog, catalog$quantities[0, , drop = FALSE], alias, "bttest")
  })
  labelled <- function(term, label = NULL){
    fit <- mu
    class(fit) <- c("bt_test_share_label", class(fit))
    attr(fit, "bt_test_target") <- paste0("mu_R2_allocation[", term, "]")
    attr(fit, "bt_test_label") <- label
    fit
  }
  three <- list(labelled("x"), labelled("x", "Display label for x"), labelled("z"))
  messages <- vapply(list(c(1, 2, 3), c(2, 1, 3), c(3, 2, 1)), function(order){
    conditionMessage(mix(three[order], c(1, 1, 1), "labelled_share"))
  }, character(1))
  expect_identical(messages[[2L]], messages[[1L]])
  expect_identical(messages[[3L]], messages[[1L]])
  expect_match(messages[[1L]], paste0(
    "the name refers to different shares in the fits of the mixture (the parameter catalog quantities ",
    "'(mu) Display label for x', '(mu) R2[share: x]', '(mu) R2[share: z]')"), fixed = TRUE)
  # one share under two display labels names both
  expect_match(conditionMessage(mix(three[1:2], c(1, 1), "labelled_share")), paste0(
    "it is the share of the term 'x' in the realized R-squared of the budget 'R2' (the parameter catalog quantities ",
    "'(mu) Display label for x', '(mu) R2[share: x]')"), fixed = TRUE)

  # a model with neither prior nor posterior probability does not name the share
  inactive_mu <- mix(list(mu, nu), c(0, 1), "R2[share: x]")
  expect_s3_class(inactive_mu, "BayesTools_R2_unavailable")
  expect_match(conditionMessage(inactive_mu), paste0(
    "it is the share of the term 'x' in the realized R-squared of the budget 'R2' (the parameter catalog quantity ",
    "'(nu) R2[share: x]')"), fixed = TRUE)
  expect_false(grepl("(mu)", conditionMessage(inactive_mu), fixed = TRUE))
  expect_match(conditionMessage(inactive_mu),
               "Where the prior lists hold the vector 'nu_R2_allocation', it mixes as the backend allocation", fixed = TRUE)

  # a downstream catalog alias naming a share in an inactive fit and another
  # quantity in the active fit keeps the generic error
  local_mocked_s3_method("parameter_catalog", "bt_test_share_alias", function(object, ...){
    catalog  <- NextMethod()
    quantity <- catalog$quantities[match(attr(object, "bt_test_target"), catalog$quantities$canonical_name), , drop = FALSE]
    alias    <- data.frame(alias = "target_share", quantity_id = quantity$quantity_id, namespace = quantity$namespace,
                           component = quantity$component, simplified = FALSE)
    parameter_catalog_extend(catalog, catalog$quantities[0, , drop = FALSE], alias, "bttest")
  })
  with_alias <- function(fit, target){
    class(fit) <- c("bt_test_share_alias", class(fit))
    attr(fit, "bt_test_target") <- target
    fit
  }
  share_alias <- with_alias(mu, "mu_R2_allocation[x]")
  other_alias <- with_alias(mu, "mu_intercept")
  for(fit in list(share_alias, other_alias)){
    expect_identical(parameter_catalog_resolve(parameter_catalog(fit), "target_share")$quantities$canonical_name,
                     attr(fit, "bt_test_target"))
  }
  expect_identical(conditionMessage(mix(list(share_alias, other_alias), c(0, 1), "target_share")), generic("target_share"))
  expect_false(inherits(mix(list(share_alias, other_alias), c(0, 1), "target_share"), "BayesTools_R2_condition"))
  expect_s3_class(mix(list(share_alias, other_alias), c(1, 0), "target_share"), "BayesTools_R2_unavailable")

  # a fit whose catalog is unavailable is skipped
  local_mocked_s3_method("parameter_catalog", "bt_test_no_catalog", function(object, ...){
    stop("The catalog of this test fit is unavailable.")
  })
  no_catalog <- prior_fit("mu", ~ x, list(x = prior("normal", list(0, 1))))
  class(no_catalog) <- c("bt_test_no_catalog", class(no_catalog))
  expect_error(parameter_catalog(no_catalog), "The catalog of this test fit is unavailable.", fixed = TRUE)
  share <- mix(list(no_catalog, mu), c(0, 1), "R2[share: x]")
  expect_s3_class(share, c("BayesTools_R2_unavailable", "BayesTools_R2_condition"))
  expect_match(conditionMessage(share), "(the parameter catalog quantity '(mu) R2[share: x]')", fixed = TRUE)
  unknown <- mix(list(no_catalog, mu), c(0, 1), "absent_everywhere")
  expect_false(inherits(unknown, "BayesTools_R2_condition"))
  expect_identical(conditionMessage(unknown), generic("absent_everywhere"))
})

test_that("an external total whose terms the formula all lacks stays unbound after the declaration checks", {

  extra <- list(x = prior("normal", list(0, 1)))
  external <- function(...) prior_R2(c("f", "z"), total = parameter_source("tau"), ...)
  # refused as with one term retained
  fixed_total <- R2_model(concentration = "fixed_total")
  expect_error(.R2_action_bind(external(model = fixed_total), formula = ~ x + z, extra = extra),
               "this formula lacks or excludes its term 'f'", class = "BayesTools_R2_gate_action_conflict")
  expect_error(.R2_action_bind(external(model = fixed_total), formula = ~ x, extra = extra),
               "this formula lacks or excludes its terms 'f', 'z'", class = "BayesTools_R2_gate_action_conflict")
  # otherwise unbound under both actions
  expect_identical(names(.R2_action_bind(external(), formula = ~ x, extra = extra)), c("mu_intercept", "mu_x"))
  expect_identical(names(.R2_action_bind(external(gate_action = "redistribute", model = fixed_total), formula = ~ x,
                                         extra = extra)), c("mu_intercept", "mu_x"))
})

test_that("the node <budget>_full is reserved only where 'remove' emits it", {

  data <- .R2_action_fit_data()
  data$R2_full <- data$w
  bind <- function(budget, formula = ~ x + z, name = "R2"){
    names(JAGS_formula(formula, "mu", data, c(list(intercept = prior("normal", list(0, 1))),
                                              stats::setNames(list(budget), name)))$prior_list)
  }
  gated <- function(...) prior_R2(inclusion = prior("spike", list(0.5)), ...)
  # names that BayesTools 48862e58 accepted, where no node <budget>_full is
  # emitted: "redistribute" and complete ungated budgets
  expect_identical(bind(prior_R2(gate_action = "redistribute"), name = "signal_full"),
                   c("mu_intercept", "mu_x", "mu_z", "mu_signal_full", "mu_signal_full_allocation"))
  expect_identical(bind(prior_R2(), name = "signal_full"),
                   c("mu_intercept", "mu_x", "mu_z", "mu_signal_full", "mu_signal_full_allocation"))
  expect_true("mu_R2_full" %in% bind(prior_R2(gate_action = "redistribute"), formula = ~ x + R2_full))
  expect_true("mu_R2_full" %in% bind(prior_R2(), formula = ~ x + R2_full))
  expect_true("mu_R2_full" %in% bind(gated(gate_action = "redistribute"), formula = ~ x + R2_full))
  # refused where "remove" emits it: gates, or an absent term, beside a term
  # or a budget of that name
  expect_error(bind(gated(), formula = ~ x + R2_full), paste0(
    "The nodes of the R-squared budget 'R2' would be named like the formula term 'R2_full' (the full-model ",
    "R-squared under gate_action = 'remove'); rename the budget."), fixed = TRUE, class = "BayesTools_R2_invalid")
  expect_error(bind(prior_R2(terms = c("x", "R2_full", "f")), formula = ~ x + R2_full), "rename the budget.",
               fixed = TRUE, class = "BayesTools_R2_invalid")
  expect_error(JAGS_formula(~ x + z, "mu", data, list(intercept = prior("normal", list(0, 1)),
                 R2 = prior_R2("x", inclusion = prior("spike", list(0.5))), R2_full = prior_R2("z"))),
               "rename one of the budgets.", fixed = TRUE, class = "BayesTools_R2_invalid")
  expect_error(bind(prior_R2(c("x", "R2_full", "z")), formula = ~ x + R2_full), "rename the budget.",
               fixed = TRUE, class = "BayesTools_R2_invalid")
  # a term that the budget declares and the formula lacks has no node: no clash
  declared <- JAGS_formula(~ x, "mu", data, list(intercept = prior("normal", list(0, 1)),
                           R2 = prior_R2(c("x", "R2_full"), model = R2_model(sigma = 1))))
  expect_identical(names(declared$prior_list), c("mu_intercept", "mu_x", "mu_R2"))
  draws <- .generate_prior_sample_matrix(declared$prior_list, 200, seed = 41L)
  expect_true(all(is.finite(draws[, c("mu_x", "mu_R2_full")])))
})

test_that("{full} of a complete ungated budget under 'remove' is the total", {

  remove <- .R2_action_prior_fit(prior_R2(model = R2_model(sigma = 1)), formula = ~ x + z, n = 2000L)
  quantities <- parameter_catalog(remove$fit)$quantities
  owned <- quantities[quantities$owner_type == "r2_budget", ]
  expect_identical(owned$quantity[match(c("mu_R2", "mu_R2{full}"), owned$canonical_name)], c("total", "full"))
  catalog <- parameter_catalog(remove$fit)
  draws_of <- function(name) unlist(parameter_draws(remove$fit, parameter_catalog_resolve(catalog, name)))
  expect_identical(unname(draws_of("R2{full}")), unname(draws_of("R2{total}")))
  expect_identical(.R2_action_probabilities(remove$fit, "R2{full} > 0.3", conditional = FALSE),
                   .R2_action_probabilities(remove$fit, "R2{total} > 0.3", conditional = FALSE))
  estimates <- JAGS_estimates_table(remove$fit)
  rows <- rownames(estimates)
  expect_identical(rows[match("(mu) R2{total}", rows) + 1L], "(mu) R2{full}")
  expect_identical(unname(unlist(estimates["(mu) R2{full}", ])), unname(unlist(estimates["(mu) R2{total}", ])))
  # "redistribute" has no {full}
  redistribute <- .R2_action_prior_fit(prior_R2(model = R2_model(sigma = 1), gate_action = "redistribute"), formula = ~ x + z, n = 200L)
  expect_false("(mu) R2{full}" %in% rownames(JAGS_estimates_table(redistribute$fit)))
})

test_that("candidate designs under 'remove': R-coded columns of a retained term, and designs that cannot be built", {

  data <- .R2_action_fit_data()
  data$one <- factor(rep("a", nrow(data)))
  bind <- function(budget, formula, coding = NULL){
    if(!is.null(coding)) attr(formula, "coding") <- coding
    JAGS_formula(formula, "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = budget))$prior_list
  }
  budget <- function(law, ...) prior_R2(c("f", "x", "x:f"), model = R2_model(law = law, contrast = "treatment", sigma = 1), ...)
  for(law in c("exact", "normal", "laplace")){
    # without its margins, R codes f in x:f by its three levels instead of two contrasts
    expect_error(bind(budget(law), ~ x:f, coding = "R"), paste0(
      "The R-squared budget 'R2' under gate_action = 'remove' keeps the prior of the full candidate model for its term 'x:f', ",
      "but under R coding the term has 3 design columns in this formula and 2 in the full candidate model, because R codes ",
      "its factors by the terms present ('f', 'x' absent here). Declare the coding so that the term has the same columns in ",
      "every candidate formula (attr(formula, 'coding') <- 'declared', the default), or use prior_R2(gate_action = 'redistribute')."),
      fixed = TRUE, class = "BayesTools_R2_coding_conflict", info = law)
    # no absent term, the same columns, declared coding, or "redistribute": bound
    expect_true(is.prior.R2(bind(budget(law), ~ x + f + x:f, coding = "R")$mu_x__xXx__f), info = law)
    expect_true(is.prior.R2(bind(budget(law), ~ x + x:f, coding = "R")$mu_x__xXx__f), info = law)
    expect_true(is.prior.R2(bind(budget(law, gate_action = "redistribute"), ~ x:f, coding = "R")$mu_x__xXx__f), info = law)
  }
  expect_true(is.prior.R2(suppressMessages(bind(budget("exact"), ~ x:f))$mu_x__xXx__f))

  # an absent factor with one level has no design: a classed refusal
  expect_error(bind(prior_R2(c("x", "one"), model = R2_model(law = "normal")), ~ x), paste0(
    "The R-squared budget 'R2' keeps the share of 'one', which this formula lacks or excludes, under gate_action = 'remove' ",
    "with a kernel law, but the design of the candidate model ~x + one cannot be built for the term 'one' (contrasts can be ",
    "applied only to factors with 2 or more levels). Supply data in which this term has a design (e.g., a factor with at ",
    "least two levels), or use prior_R2(gate_action = 'redistribute')."), fixed = TRUE, class = "BayesTools_R2_invalid")
  expect_identical(names(bind(prior_R2(c("x", "one"), model = R2_model(law = "normal"), gate_action = "redistribute"), ~ x)),
                   c("mu_intercept", "mu_x", "mu_R2"))
})

test_that("the Bayes factor of a marginal of a formula at a level, which adds an R-squared term to the intercept, is refused with a classed condition", {

  # (the refusal is the same under every law; the exact law keeps the
  # marginal's grid density fast)
  stub <- .R2_action_prior_fit(prior_R2(c("x", "z"), total = prior("beta", list(2, 3)), model = R2_model(sigma = 1)),
                               formula = ~ x + z, n = 500L)
  marginal <- function(compute_BF){
    tryCatch(as_marginal_inference(stub$fit, marginal_parameters = "mu_x", parameters = c("mu_intercept", "mu_x"),
                                   conditional_list = list(mu_x = NULL), conditional_rule = "AND", formula = ~ x,
                                   n_samples = 200L, compute_BF = compute_BF), error = identity)
  }
  condition <- marginal(TRUE)
  expect_s3_class(condition, c("BayesTools_R2_density_unavailable", "BayesTools_R2_condition"))
  expect_identical(conditionMessage(condition), paste0(
    "The prior density ordinate of a combination of the term 'x' of the R-squared budget 'R2' with other parameters ",
    "(such as a marginal of the formula at a level, which adds the intercept) is unavailable: its numerical route does ",
    "not evaluate the marginal law of a budget term. Test the coefficient of the term itself (hypothesis_BF()), or use ",
    "prior draws."))
  # the marginal itself, without the Bayes factor, is served: its draws (the
  # intercept plus the coefficient at +1 SD) and its prior density (at 0.3,
  # the quadrature of the intercept N(0, 1) and the exact law of x, with
  # R2_x ~ Beta(1, 3), within the grid error)
  served <- marginal(FALSE)
  expect_false(inherits(served, "error"))
  expect_equal(as.numeric(served$averaged$mu_x[["1SD"]]), unname(stub$draws[, "mu_intercept"] + stub$draws[, "mu_x"]),
               tolerance = 1e-14)
  metric <- stub$prior_list$mu_x$metric[1L, 1L]
  quadrature <- stats::integrate(function(u){
    delta <- sqrt(u / ((1 - u) * metric))
    0.5 * (stats::dnorm(0.3 - delta) + stats::dnorm(0.3 + delta)) * stats::dbeta(u, 1, 3)
  }, 0, 1, rel.tol = 1e-10)$value
  density <- posterior_metadata(served$averaged$mu_x[["1SD"]], "prior_density")$density
  expect_identical(density$mass, 1)
  expect_lt(abs(stats::approx(density$x, density$y, 0.3)$y - quadrature), 2e-3)
})

test_that("a saved gate law without the carried complement takes 1 - pi, as the build that fitted it sampled it", {

  # a fit saved before the complement was carried, as 180a6e60 persisted it:
  # x gated by a Beta(1e17, 1) law (stored probability 1; binding now refuses
  # it), z by 0.25, under a total with slab probability 0.8, with the draws
  # of that law (x open whenever the budget is included)
  budget <- prior_R2(c("x", "z"), total = .R2_action_spike(0.8, prior("beta", list(2, 3))),
                     inclusion = list(x = prior("spike", list(0.5)), z = prior("spike", list(0.25))), model = R2_model(sigma = 1))
  info <- JAGS_formula(~ x + z, "mu", .R2_action_fit_data(), list(intercept = prior("normal", list(0, 1)), R2 = budget))
  legacy_gates <- function(gates){
    gates$law <- list(type = "fixed", pi = c(1, 0.25))
    gates$spike$q <- NULL
    gates$p_trunc <- c(1, 1)
    gates
  }
  legacy <- lapply(info$prior_list, function(prior){
    if(is.prior.R2_budget(prior)) prior$gates <- legacy_gates(prior$gates)
    if(is.prior.R2(prior)){
      prior$core$gates <- legacy_gates(prior$core$gates)
      prior$budget$inclusion$laws <- list(x = list(type = "beta", a = 1e17, b = 1, p = 1), z = list(type = "spike", p = 0.25))
      prior$budget$total_inclusion$q <- NULL
    }
    prior
  })
  expect_null(legacy$mu_R2$gates$law$pi_closed)
  draws <- .generate_prior_sample_matrix(legacy, 1000L, seed = 502L)
  expect_true(all(draws[, "mu_R2_gate[1]"] == 1))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), legacy, formula_design = list(mu = info$formula_design))

  # the tables of the fitting build: the closed sides 1 - pi of the gates
  # (x never closed, so every configuration is nonempty)
  open <- 0.8 * c(1, 0.25)
  marginals <- .bt_R2_gate_marginals(legacy$mu_R2$gates, legacy$mu_R2$terms)
  expect_equal(unname(marginals$closed), 1 - open, tolerance = 1e-14)
  table <- as.data.frame(JAGS_inference_table(fit))
  expect_identical(rownames(table), c("(mu) R2{total}", "(mu) x", "(mu) z"))
  expect_equal(table$prior_prob, c(0.8, open), tolerance = 1e-14)
  expect_true(all(is.finite(table$post_prob)))
  expect_lt(abs(table$post_prob[[2L]] - table$post_prob[[1L]]), 1e-12)
  density <- parameter_prior_density(fit, parameter_catalog_resolve(parameter_catalog(fit), "mu_R2_open[x]"))$points
  expect_identical(density$x, c(0, 1))
  expect_equal(density$p, c(1 - open[[1L]], open[[1L]]), tolerance = 1e-14)
})

test_that("conditioning on a term that no gate or spike closes takes every draw with a warning, under both actions", {

  warned <- function(fit, term){
    messages <- character()
    mixed <- withCallingHandlers(as_mixed_posteriors(fit, term, conditional = term),
      warning = function(w){
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    list(n = length(mixed[[term]]), messages = messages)
  }
  always_open <- paste0("is not a conditional parameter. All samples are assumed to come from the conditional posterior distribution.")
  cases <- list(
    partial_remove = list(prior_R2(c("x", "z"), model = R2_model(sigma = 1)), ~ x, "mu_x"),
    partially_gated_remove = list(prior_R2(c("x", "z"), inclusion = list(x = prior("spike", list(0.4))), model = R2_model(sigma = 1)),
                                  ~ x + z, "mu_z"),
    partially_gated_redistribute = list(prior_R2(c("x", "z"), inclusion = list(x = prior("spike", list(0.4))),
                                                 gate_action = "redistribute", model = R2_model(sigma = 1)), ~ x + z, "mu_z"))
  for(case in names(cases)){
    fit <- .R2_action_prior_fit(cases[[case]][[1L]], formula = cases[[case]][[2L]], n = 1000L, seed = 1234L)$fit
    result <- warned(fit, cases[[case]][[3L]])
    expect_identical(result$n, 1000L, info = case)
    expect_identical(result$messages, paste0("The parameter '", cases[[case]][[3L]], "' ", always_open), info = case)
  }
  # a closable term still conditions: the draws where it is open
  for(action in c("remove", "redistribute")){
    stub <- .R2_action_prior_fit(prior_R2(c("x", "z"), inclusion = list(x = prior("spike", list(0.4))), gate_action = action,
                                          model = R2_model(sigma = 1)), formula = ~ x + z, n = 1000L, seed = 1234L)
    result <- warned(stub$fit, "mu_x")
    expect_identical(result$messages, character(), info = action)
    expect_identical(result$n, sum(stub$draws[, "mu_R2_gate"] == 1), info = action)
    expect_lt(result$n, 1000L)
  }
})

test_that("the print label marks a term as gated only where a gate or the spike closes it, under both actions", {

  for(action in c("remove", "redistribute")){
    prior_list <- .R2_action_bind(prior_R2(c("x", "z"), inclusion = list(x = prior("spike", list(0.5))), gate_action = action,
                                           model = R2_model(sigma = 1)), formula = ~ x + z)
    expect_identical(print(prior_list$mu_z, short_name = TRUE, silent = TRUE), "R2 exact(1, 1; 1 of 2)", info = action)
    expect_identical(print(prior_list$mu_x, short_name = TRUE, silent = TRUE), "R2 exact(1, 1; 1 of 2) gated", info = action)
    expect_false(grepl("included with probability", print(prior_list$mu_z, silent = TRUE), fixed = TRUE), info = action)
    expect_true(grepl("included with probability 0.5", print(prior_list$mu_x, silent = TRUE), fixed = TRUE), info = action)
  }
})

test_that("the averaged prior density of a marginal at a level keeps the atom of a closable term, under both actions", {

  # mu at a level of x is the intercept N(0, 1) plus the level times the
  # coefficient of x; given that x is open, R2_x / (1 - R2_x) with
  # R2_x ~ Beta(1, 3) is its signal-to-noise ratio (the total Beta(2, 3) and
  # the allocation Dirichlet(1, 1)); the term is open with probability 0.3
  # through a gate, the spike of the total, or both
  x0 <- 0.3
  open_density <- function(level, metric, a, b){
    stats::integrate(function(u){
      delta <- level * sqrt(u / ((1 - u) * metric))
      0.5 * (stats::dnorm(x0 - delta) + stats::dnorm(x0 + delta)) * stats::dbeta(u, a, b)
    }, 0, 1, rel.tol = 1e-10)$value
  }
  grid_density <- function(marginal){
    density <- posterior_metadata(marginal, "prior_density")$density
    stats::approx(density$x, density$y, x0)$y * density$mass
  }
  # the predictors of the reviewer's reference case (0.3621255 at x0 for the
  # inclusion probability 0.3); a fit whose draws are joint prior draws
  set.seed(20261207)
  data <- data.frame(x = stats::rnorm(90), z = stats::rnorm(90))
  prior_fit <- function(budget){
    info <- JAGS_formula(~ x + z, "mu", data, list(intercept = prior("normal", list(0, 1)), R2 = budget))
    draws <- .generate_prior_sample_matrix(info$prior_list, 2000L, seed = 1L)
    list(draws = draws, prior_list = info$prior_list,
         fit = .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), info$prior_list,
                                           formula_design = list(mu = info$formula_design)))
  }
  configurations <- list(
    gate  = list(total = prior("beta", list(2, 3)), inclusion = list(x = prior("spike", list(0.3)))),
    spike = list(total = .R2_action_spike(0.3, prior("beta", list(2, 3))), inclusion = NULL),
    both  = list(total = .R2_action_spike(0.6, prior("beta", list(2, 3))), inclusion = list(x = prior("spike", list(0.5)))),
    ungated = list(total = prior("beta", list(2, 3)), inclusion = NULL))
  for(configuration in names(configurations)){
    for(action in c("remove", "redistribute")){
      label <- paste(configuration, action)
      budget <- prior_R2(c("x", "z"), total = configurations[[configuration]]$total, inclusion = configurations[[configuration]]$inclusion,
                         gate_action = action, model = R2_model(sigma = 1))
      stub <- prior_fit(budget)
      closable <- configuration != "ungated"
      marginal <- as_marginal_inference(stub$fit, marginal_parameters = "mu_x", parameters = c("mu_intercept", "mu_x"),
                                        conditional_list = list(mu_x = if(closable) "mu_x"), conditional_rule = "AND",
                                        formula = ~ x, n_samples = 3000L, compute_BF = FALSE)
      metric <- stub$prior_list$mu_x$metric[1L, 1L]
      on <- if(closable) 0.3 else 1
      open <- stub$draws[, "mu_x"] != 0
      expect_identical(sum(!open) > 0, closable, info = label)
      for(level in c(-1, 0, 1)){
        name <- paste0(level, "SD")
        # the draws: the intercept plus the level times the coefficient, all of
        # them averaged, those with x open conditionally (all of them at the
        # mean of x, to which x contributes nothing)
        values <- stub$draws[, "mu_intercept"] + level * stub$draws[, "mu_x"]
        expect_equal(as.numeric(marginal$averaged$mu_x[[name]]), unname(values), tolerance = 1e-14, info = label)
        expect_equal(as.numeric(marginal$conditional$mu_x[[name]]), unname(if(level == 0) values else values[open]),
                     tolerance = 1e-14, info = paste(label, level))
        # the densities: the mixture with the atom, and the slab given x open
        averaged <- on * open_density(level, metric, 1, 3) + (1 - on) * stats::dnorm(x0)
        expect_lt(abs(grid_density(marginal$averaged$mu_x[[name]]) - averaged), 5e-4, label = paste(label, level, "averaged"))
        expect_lt(abs(grid_density(marginal$conditional$mu_x[[name]]) - open_density(level, metric, 1, 3)), 5e-4,
                  label = paste(label, level, "conditional"))
      }
      # the reference case of the averaged density at 0.3 (quadrature), and
      # prior draws of the coefficient
      if(closable){
        expect_equal(on * open_density(1, metric, 1, 3) + (1 - on) * stats::dnorm(x0), 0.3621255, tolerance = 1e-6)
      }
      set.seed(927)
      coefficient <- as.numeric(rng(stub$prior_list$mu_x, 40000L))
      ordinates <- stats::dnorm(x0 - coefficient)
      expect_lt(abs(grid_density(marginal$averaged$mu_x[["1SD"]]) - mean(ordinates)),
                4 * stats::sd(ordinates) / sqrt(length(ordinates)) + 5e-4, label = paste(label, "prior draws"))
    }
  }

  # an always open term (z, partially gated): no atom; under "redistribute"
  # its law mixes the states of x (R2_z ~ Beta(1, 3) with x open, the total
  # Beta(2, 3) with x closed)
  for(action in c("remove", "redistribute")){
    budget <- prior_R2(c("x", "z"), total = prior("beta", list(2, 3)), inclusion = list(x = prior("spike", list(0.3))),
                       gate_action = action, model = R2_model(sigma = 1))
    stub <- prior_fit(budget)
    marginal <- as_marginal_inference(stub$fit, marginal_parameters = "mu_z", parameters = c("mu_intercept", "mu_z"),
                                      conditional_list = list(mu_z = NULL), conditional_rule = "AND",
                                      formula = ~ z, n_samples = 3000L, compute_BF = FALSE)
    metric <- stub$prior_list$mu_z$metric[1L, 1L]
    expected <- if(action == "remove") open_density(1, metric, 1, 3) else
      0.3 * open_density(1, metric, 1, 3) + 0.7 * open_density(1, metric, 2, 3)
    expect_lt(abs(grid_density(marginal$averaged$mu_z[["1SD"]]) - expected), 5e-4, label = paste("always open", action))
  }
})

test_that("the linear predictor replays from monitored coefficients and from all primitives alike, under both actions", {

  skip_if_not_installed("rjags")
  data <- .R2_action_fit_data()
  for(action in c("remove", "redistribute")){
    budget <- prior_R2(c("x", "z"), inclusion = list(x = prior("spike", list(0.4))), gate_action = action, model = R2_model(sigma = 1))
    fit <- JAGS_fit("model { for(i in 1:N){ y[i] ~ dnorm(mu[i], 1) } }", data = list(y = data$w, N = nrow(data)),
                    prior_list = list(), formula_list = list(mu = ~ x + z), formula_data_list = list(mu = data),
                    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)), R2 = budget)),
                    chains = 1L, adapt = 100L, burnin = 100L, sample = 100L, seed = 421L, silent = TRUE)
    nodes <- JAGS_deterministic_nodes(fit)
    predictor <- nodes$node[nodes$family == "linear_predictor"]
    draws <- as.matrix(coda::as.mcmc.list(fit))
    primitives <- JAGS_evaluate_deterministic(fit, draws = draws, nodes = predictor)
    expect_identical(dim(primitives), c(100L, nrow(data)), info = action)
    monitored <- draws[, c("mu_intercept", "mu_x", "mu_z"), drop = FALSE]
    for(select in list(predictor, NULL)){
      replayed <- JAGS_evaluate_deterministic(fit, draws = monitored, nodes = select)
      expect_equal(replayed, primitives, tolerance = 1e-12, info = action)
    }
  }
})

test_that("the realized total under 'remove' is the open share S first, r S / (1 - r + r S), invariant under a common scale", {

  # a gated x and an absent z: S = gate * eta_x / (eta_x + eta_z)
  core <- .R2_action_bind(prior_R2(c("x", "z"), allocation = R2_dirichlet(c(x = 0.01, z = 0.01)), total = prior("beta", list(0.03, 1)),
                                   inclusion = list(x = prior("spike", list(0.5))), model = R2_model(sigma = 1)), formula = ~ x)$mu_R2
  # the states (r, eta_x, eta_z, gate): open shares between 0.1 and 0.9, r = 1
  # with x open and closed, a closed gate
  states <- rbind(c(0.2, 1, 1, 1), c(0.5, 0.3, 0.7, 1), c(0.9, 0.1, 0.9, 1), c(1, 0.25, 0.75, 1), c(1, 0.25, 0.75, 0),
                  c(0.5, 0.6, 0.4, 0), c(0.9, 3, 1, 1))
  share <- states[, 4] * states[, 2] / (states[, 2] + states[, 3])
  expected <- ifelse(share == 0, 0, states[, 1] * share / (1 - states[, 1] + states[, 1] * share))
  expect_identical(expected[[1L]], 0.1 / (1 - 0.2 + 0.1))
  for(scale in c(2^-20, 1, 2^20)){
    eta <- scale * states[, 2:3]
    expect_identical(.bt_R2_remove_realized_total(states[, 1], states[, 4] * eta[, 1], eta[, 1] + eta[, 2]), expected,
                     info = format(scale))
  }

  # the emitted JAGS expression, evaluated by JAGS
  skip_if_not_installed("rjags")
  line <- grep("^mu_R2 <- ", strsplit(.bt_R2_core_syntax(core), "\n", fixed = TRUE)[[1L]], value = TRUE)
  eta <- "(prior_par_eta_mu_R2_allocation[1] + prior_par_eta_mu_R2_allocation[2])"
  share <- paste0("((mu_R2_gate * prior_par_eta_mu_R2_allocation[1]) / (", eta, " + step(-", eta, ")))")
  expect_identical(line, paste0("mu_R2 <- mu_R2_variable * ", share, " / (1 - mu_R2_variable + mu_R2_variable * ", share,
                                " + step(-", share, "))"))
  # (the line as a deterministic node of a model whose only stochastic node is
  # observed; its inputs are data, so every draw is the same value)
  evaluate <- function(state, scale){
    fit <- JAGS_fit(paste0("model {\n  y ~ dnorm(0, 1)\n  ", line, "\n}"), prior_list = list(), add_parameters = "mu_R2",
                    data = list(y = 0, mu_R2_variable = state[[1L]], prior_par_eta_mu_R2_allocation = scale * state[2:3],
                                mu_R2_gate = state[[4L]]),
                    chains = 1L, adapt = 50L, burnin = 50L, sample = 100L, seed = 1L, silent = TRUE)
    value <- unique(as.numeric(as.matrix(coda::as.mcmc.list(fit))[, "mu_R2"]))
    expect_length(value, 1L)
    value
  }
  for(scale in c(2^-20, 1, 2^20)){
    jags <- apply(states, 1L, evaluate, scale = scale)
    expect_equal(jags, expected, tolerance = 4 * .Machine$double.eps, info = format(scale))
    expect_identical(jags == 0, expected == 0, info = format(scale))
  }
})
