skip_if_not_test_profile("certification")
skip_if_not_installed("rjags")

# Gated variance allocations with gate_action = "redistribute" fitted in JAGS:
# (a) the monitored SD nodes and linear predictor equal the R reconstruction
#     from the primitive draws (weights, gates, scale or row source);
# (b) prior-only fits of both actions follow the enumerated multiplier law
#     (its atoms read from the gates), also at the admitted Dirichlet
#     concentration 0.01, where JAGS equals(s, 0) is true for small positive
#     active weights;
#     conditional summaries of the 0.01 fit, whose draws include open
#     components of weight exactly 0, return;
# (c) one normal observation of a component of a two-component allocation
#     reproduces the first-gate inclusion Bayes factors recomputed here by
#     quadrature, under both actions;
# (d) a removal fit whose design was built before the gate action (no
#     gate_action field) bridge-samples alike with its stored design and with
#     its formula inputs supplied again.
# The references are base-R enumeration and quadrature. The Monte Carlo bound
# of every tested indicator uses the effective sample size of that
# indicator's own 0/1 series.

.cert_ga_allocation <- function(action, alpha = c(2, 3), p = c(.3, .7), sd = prior("gamma", list(2, 2)),
                                sd_source = NULL, terms = c(g = "g", s = "s")){
  random_variance_allocation(
    name = "tot", terms = terms, sd = if(is.null(sd_source)) sd, sd_source = sd_source,
    weights = prior("dirichlet", list(alpha = alpha)),
    inclusion = stats::setNames(lapply(p, function(probability) prior("spike", list(probability))), names(terms)),
    gate_action = action
  )
}

.cert_ga_data <- local({
  set.seed(20261201)
  data <- expand.grid(g = factor(paste0("g", 1:6)), s = factor(paste0("s", 1:4)))
  data$z <- stats::rnorm(nrow(data))
  data$y <- stats::rnorm(nrow(data), 0.3 * as.numeric(data$g) / 6, 1)
  data
})

# The multiplier law of component j of one node (Dirichlet(alpha), gates p):
# masses at 0 and 1 and the Beta components of the squared multiplier.
.cert_ga_law <- function(alpha, p, j, action){
  others <- setdiff(seq_along(alpha), j)
  law <- list(zero = 1 - p[[j]], one = 0, beta = list())
  if(identical(action, "remove")){
    law$beta <- list(list(prob = p[[j]], shape2 = sum(alpha[others])))
    return(law)
  }
  sets <- as.matrix(expand.grid(rep(list(0:1), length(others))))
  for(row in seq_len(nrow(sets))){
    open <- sets[row, ] == 1
    prob <- p[[j]] * prod(ifelse(open, p[others], 1 - p[others]))
    if(!any(open)){
      law$one <- law$one + prob
    }else{
      law$beta[[length(law$beta) + 1L]] <- list(prob = prob, shape2 = sum(alpha[others][open]))
    }
  }
  law
}

.cert_ga_law_cdf <- function(law, alpha_j, m){
  vapply(m, function(value){
    law$zero + law$one * (value >= 1) + sum(vapply(law$beta, function(term){
      term$prob * stats::pbeta(value^2, alpha_j, term$shape2)
    }, numeric(1)))
  }, numeric(1))
}

.cert_ga_ess <- function(fit, column){
  chains <- lapply(coda::as.mcmc.list(fit), function(chain) as.numeric(chain[, column]))
  if(all(vapply(chains, function(x) length(unique(x)) == 1L, logical(1)))) return(Inf)
  sum(vapply(chains, function(x) coda::effectiveSize(coda::mcmc(x)), numeric(1)))
}

# The effective sample size of a tested indicator, a 0/1 series over the
# chain-major posterior rows of 'fit': the ESS of each chain's series, summed.
# A chain on which the indicator is constant has no autocorrelation to
# estimate and contributes its length.
.cert_ga_indicator_ess <- function(fit, indicator){
  lengths <- vapply(coda::as.mcmc.list(fit), nrow, integer(1))
  stopifnot(length(indicator) == sum(lengths))
  chains <- split(as.numeric(indicator), rep(seq_along(lengths), lengths))
  sum(vapply(chains, function(x){
    if(length(unique(x)) == 1L) length(x) else unname(coda::effectiveSize(coda::mcmc(x)))
  }, numeric(1)))
}

# The design without the fields the gate action added: 'gate_action' on any
# record and the redistribution fields of a factor record.
.cert_ga_strip_gate_action <- function(x){
  if(!is.list(x)) return(x)
  out <- lapply(x, .cert_ga_strip_gate_action)
  attributes(out) <- attributes(x)
  fields <- if(all(c("weight_name", "index", "scale", "n_targets") %in% names(out))){
    BayesTools:::.bt_random_variance_allocation_redistribution_fields
  }else{
    "gate_action"
  }
  out[intersect(names(out), fields)] <- NULL
  out
}

.cert_ga_switch_rate <- function(fit, column){
  mean(vapply(coda::as.mcmc.list(fit), function(chain) mean(diff(as.numeric(chain[, column])) != 0), numeric(1)))
}

test_that("JAGS monitors equal the R reconstruction of redistributed allocations", {

  for(case in c("scalar", "row")){
    allocation <- if(identical(case, "scalar")){
      .cert_ga_allocation("redistribute", alpha = c(.5, 2), p = c(.6, .4))
    }else{
      .cert_ga_allocation("redistribute", alpha = c(.5, 2), p = c(.6, .4),
                          sd_source = random_sd_source("tau", shape = "row"))
    }
    fit <- suppressWarnings(JAGS_fit(
      model_syntax = paste0(
        "model{\n  for(i in 1:N_mu){\n",
        if(identical(case, "row")) "    tau[i] <- tau_scale * exp(0.3 * w[i])\n",
        "    y[i] ~ dnorm(mu[i], 1)\n  }\n}"
      ),
      data = c(list(y = .cert_ga_data$y), if(identical(case, "row")) list(w = .cert_ga_data$z)),
      prior_list = if(identical(case, "row")) list(tau_scale = prior("normal", list(0, .5), list(0, Inf))),
      formula_list = list(mu = ~ 1 + random(1 | g, name = "g", covariance = "diag") +
                            random(1 | s, name = "s", covariance = "diag")),
      formula_data_list = list(mu = .cert_ga_data),
      formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)))),
      formula_random_prior_list = list(mu = prior_random(allocation)),
      add_parameters = c("mu", if(identical(case, "row")) "tau"),
      chains = 2, adapt = 200, burnin = 300, sample = 1000, seed = 11, silent = TRUE
    ))
    posterior <- as.matrix(.fit_to_posterior(fit))
    gates <- paste0("mu__xRE_ALLOCx_tot__include_", c("g", "s"), "_indicator")
    states <- table(paste(posterior[, gates[1L]], posterior[, gates[2L]]))
    cat("\n", case, "gate states:", paste(names(states), states, sep = ": ", collapse = ", "), "\n")
    expect_gt(length(states), 2L)
    nodes <- JAGS_deterministic_nodes(fit)
    coordinates <- unlist(nodes$coordinates[nodes$node %in% c(
      "mu", "mu__xREx__g_intercept", "mu__xREx__s_intercept")])
    reduced <- posterior[, setdiff(colnames(posterior), coordinates), drop = FALSE]
    rebuilt <- JAGS_evaluate_deterministic(fit, draws = reduced)
    common <- intersect(coordinates, colnames(rebuilt))
    expect_true(all(c(paste0("mu[", seq_len(nrow(.cert_ga_data)), "]"),
                      if(identical(case, "scalar")) c("mu__xREx__g_intercept", "mu__xREx__s_intercept")) %in% common),
                label = case)
    difference <- max(abs(rebuilt[, common] - posterior[, common]))
    cat(case, "largest JAGS - R difference:", format(difference, digits = 3), "\n")
    expect_lt(difference, 1e-10, label = case)
    if(identical(case, "scalar")){
      # the SDs by hand from the primitive draws
      w <- posterior[, paste0("mu__xRE_ALLOCx_tot__weight[", 1:2, "]")]
      I <- posterior[, gates]
      s <- rowSums(w * I)
      T <- posterior[, "mu__xRE_ALLOCx_tot__allocation_sd"]
      by_hand <- T * I * sqrt(w / ifelse(s > 0, s, 1))
      expect_lt(max(abs(by_hand - posterior[, c("mu__xREx__g_intercept", "mu__xREx__s_intercept")])), 1e-10)
    }
  }
})

test_that("prior-only fits follow the enumerated multiplier law of both actions", {

  cases <- list(
    list(alpha = c(2, 3), p = c(.3, .7)),
    list(alpha = c(.01, 1), p = c(.5, .5))
  )
  for(case in cases){
    for(action in c("remove", "redistribute")){
      info <- paste0(action, ", alpha = (", paste(case$alpha, collapse = ", "), ")")
      fit <- suppressWarnings(JAGS_fit(
        model_syntax = "model{\n  dummy ~ dnorm(0, 1)\n}",
        data = NULL,
        formula_list = list(mu = ~ 1 + random(1 | g, name = "g", covariance = "diag") +
                              random(1 | s, name = "s", covariance = "diag")),
        formula_data_list = list(mu = .cert_ga_data),
        formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)))),
        formula_random_prior_list = list(mu = prior_random(
          .cert_ga_allocation(action, alpha = case$alpha, p = case$p)
        )),
        chains = 2, adapt = 200, burnin = 500, sample = 10000, seed = 21, silent = TRUE
      ))
      posterior <- as.matrix(.fit_to_posterior(fit))
      source <- posterior[, "mu__xRE_ALLOCx_tot__allocation_sd"]
      gate <- "mu__xRE_ALLOCx_tot__include_g_indicator"
      multiplier <- posterior[, "mu__xREx__g_intercept"] / source
      law <- .cert_ga_law(case$alpha, case$p, 1L, action)
      cat("\n", info, ": gate switching rate", format(.cert_ga_switch_rate(fit, gate), digits = 3),
          ", gate ESS", format(.cert_ga_ess(fit, gate), digits = 4), "and",
          format(.cert_ga_ess(fit, "mu__xRE_ALLOCx_tot__include_s_indicator"), digits = 4), "\n")
      # 5 standard errors of the indicator's mean, from its own ESS
      expect_indicator <- function(indicator, probability, label){
        ess <- .cert_ga_indicator_ess(fit, indicator)
        bound <- 5 * sqrt(max(probability * (1 - probability), 1e-4) / ess)
        cat(label, ": frequency", format(mean(indicator), digits = 4), "expected",
            format(probability, digits = 4), "indicator ESS", format(ess, digits = 4), "\n")
        expect_lt(abs(mean(indicator) - probability), bound, label = label)
      }
      # the atoms are gate events (a continuous multiplier may also round to
      # an endpoint): 0 where the own gate is closed, 1 under redistribution
      # where the component is the sole open one
      own <- posterior[, gate] == 1
      sole <- own & posterior[, "mu__xRE_ALLOCx_tot__include_s_indicator"] == 0
      expect_indicator(!own, law$zero, paste(info, "at 0"))
      expect_indicator(if(identical(action, "redistribute")) sole else rep(FALSE, length(own)),
                       law$one, paste(info, "at 1"))
      # the evaluator: a closed component is exactly 0
      expect_true(all(multiplier[!own] == 0), label = info)
      if(identical(action, "redistribute")){
        # a sole survivor of positive weight passes its incoming SD exactly, at
        # every concentration (JAGS equals(s, 0) would give sqrt(w) there)
        w_g <- posterior[, "mu__xRE_ALLOCx_tot__weight[1]"]
        cat(info, ": sole-survivor draws", sum(sole), "of which with weight below 1e-15:",
            sum(sole & w_g < 1e-15), "and exactly 0:", sum(sole & w_g == 0), "\n")
        expect_gt(sum(sole), 100L)
        if(identical(case$alpha, c(.01, 1))){
          # the fit exercises sole survivors of weight exactly 0
          expect_gt(sum(sole & w_g == 0), 0L)
        }
        expect_true(all(multiplier[sole & w_g > 0] == 1), label = info)
        # an open component of weight exactly 0 (s = 0 when it is the only
        # open one) is continuous: the conditional summaries of the SD and the
        # total and a conditional hypothesis return
        catalog <- parameter_catalog(fit)
        component <- parameter_mixed_posterior(
          fit, parameter_catalog_resolve(catalog, "(mu) g: sd(intercept)"), conditional = TRUE)
        expect_identical(length(component), sum(posterior[, gate] == 1), label = info)
        total <- parameter_mixed_posterior(
          fit, parameter_catalog_resolve(catalog, "(mu) tot: sd_total"), conditional = TRUE)
        expect_identical(length(total), sum(rowSums(
          posterior[, c(gate, "mu__xRE_ALLOCx_tot__include_s_indicator")]) > 0), label = info)
        expect_no_error(hypothesis_BF(fit, "(mu) g: sd(intercept) > 1", conditional = TRUE, seed = 1))
      }
      for(m in c(.2, .5, .8)){
        expected <- .cert_ga_law_cdf(law, case$alpha[[1L]], m)
        expect_indicator(multiplier <= m, expected, paste(info, "CDF at", m))
      }
      # the realized total: the incoming SD unless every gate is off
      # (redistribution), the retained sqrt(s) (removal)
      total <- as.numeric(as.matrix(parameter_draws(
        fit, parameter_catalog_resolve(parameter_catalog(fit), "(mu) tot: sd_total")
      )))
      open <- posterior[, c(gate, "mu__xRE_ALLOCx_tot__include_s_indicator")]
      w <- posterior[, paste0("mu__xRE_ALLOCx_tot__weight[", 1:2, "]")]
      retained <- if(identical(action, "redistribute")) as.numeric(rowSums(open * w) > 0) else rowSums(open * w)
      expect_lt(max(abs(total - source * sqrt(retained))), 1e-12, label = info)
    }
  }
})

test_that("first-gate inclusion Bayes factors of one normal observation match quadrature", {

  # y = 2 with residual variance 1 loads on the one group of component 'a'
  # (variance 10 I_a w_a or 10 I_a w_a / s) and not on component 'b';
  # Dirichlet(2, 3) weights and gates p = (0.3, 0.7)
  p <- c(.3, .7)
  likelihood <- function(v) stats::dnorm(2, sd = sqrt(1 + v))
  both_open <- stats::integrate(function(w) stats::dbeta(w, 2, 3) * likelihood(10 * w), 0, 1,
                                rel.tol = 1e-12)$value
  states <- expand.grid(a = 0:1, b = 0:1)
  prior_states <- ifelse(states$a == 1, p[1], 1 - p[1]) * ifelse(states$b == 1, p[2], 1 - p[2])
  reference <- vapply(c("remove", "redistribute"), function(action){
    sole <- if(identical(action, "remove")) both_open else likelihood(10)
    marginal <- ifelse(states$a == 0, likelihood(0), ifelse(states$b == 0, sole, both_open))
    posterior <- prior_states * marginal / sum(prior_states * marginal)
    (sum(posterior[states$a == 1]) / sum(posterior[states$a == 0])) / (p[1] / (1 - p[1]))
  }, numeric(1))
  expect_lt(max(abs(reference - c(2.12856179835, 2.04724475460))), 1e-9)

  data <- data.frame(y = 2, a = factor("a1"), b = factor("b1"), x = 0)
  for(action in c("remove", "redistribute")){
    fit <- suppressWarnings(JAGS_fit(
      model_syntax = "model{\n  y ~ dnorm(mu[1], 1)\n}",
      data = list(y = 2),
      formula_list = list(mu = ~ 1 + random(1 | a, name = "a", covariance = "diag") +
                            random(0 + x | b, name = "b", covariance = "diag")),
      formula_data_list = list(mu = data),
      formula_prior_list = list(mu = list(intercept = prior("point", list(0)))),
      formula_random_prior_list = list(mu = prior_random(random_variance_allocation(
        name = "tot", terms = c(a = "a", b = "b"), sd = prior("point", list(sqrt(10))),
        weights = prior("dirichlet", list(alpha = c(2, 3))),
        inclusion = list(a = prior("spike", list(p[1])), b = prior("spike", list(p[2]))),
        gate_action = action
      ))),
      chains = 4, adapt = 500, burnin = 2000, sample = 25000, seed = 31, silent = TRUE
    ))
    gate <- "mu__xRE_ALLOCx_tot__include_a_indicator"
    posterior <- as.matrix(.fit_to_posterior(fit))
    probability <- mean(posterior[, gate])
    ess <- .cert_ga_ess(fit, gate)
    bf <- probability / (1 - probability) / (p[1] / (1 - p[1]))
    se_log_bf <- sqrt(probability * (1 - probability) / ess) / (probability * (1 - probability))
    cat("\n", action, ": first-gate BF", format(bf, digits = 6), "quadrature", format(reference[[action]], digits = 12),
        "SE(log BF)", format(se_log_bf, digits = 3), "switching rate", format(.cert_ga_switch_rate(fit, gate), digits = 3),
        "ESS", format(ess, digits = 5), "\n")
    expect_lt(abs(log(bf) - log(reference[[action]])), 5 * se_log_bf, label = action)
  }
})

test_that("a removal fit saved before the gate action bridge-samples with its formula inputs", {

  formula_inputs <- list(
    formula_list = list(mu = ~ 1 + random(1 | g, name = "g", covariance = "diag") +
                          random(1 | s, name = "s", covariance = "diag")),
    formula_data_list = list(mu = .cert_ga_data),
    formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)))),
    formula_random_prior_list = list(mu = prior_random(random_variance_allocation(
      name = "tot", terms = c(g = "g", s = "s"), sd = prior("gamma", list(2, 2)),
      weights = prior("dirichlet", list(alpha = c(2, 3)))
    )))
  )
  data <- list(y = .cert_ga_data$y)
  fit <- suppressWarnings(do.call(JAGS_fit, c(list(
    model_syntax = "model{\n  for(i in 1:N_mu){\n    y[i] ~ dnorm(mu[i], 1)\n  }\n}",
    data = data, chains = 2, adapt = 200, burnin = 300, sample = 1000, seed = 41, silent = TRUE
  ), formula_inputs)))
  # the design as the base revision's binder built it: without the fields the
  # gate action added, which a removal design no longer carries (so the
  # fixture cannot drift from what the branch produces); saved and read back
  legacy <- fit
  attr(legacy, "formula_design") <- .cert_ga_strip_gate_action(attr(fit, "formula_design"))
  expect_identical(attr(legacy, "formula_design"), attr(fit, "formula_design"))
  path <- tempfile(fileext = ".rds")
  saveRDS(legacy, path)
  legacy <- readRDS(path)
  log_posterior <- function(parameters, data) sum(stats::dnorm(data$y, parameters$mu, 1, log = TRUE))
  bridge <- function(...){
    JAGS_bridgesampling(legacy, log_posterior = log_posterior, data = data, seed = 42, ...)$logml
  }
  stored <- bridge()
  supplied <- do.call(bridge, formula_inputs)
  cat("\nlog marginal likelihood: stored design", format(stored, digits = 10),
      ", formula inputs supplied", format(supplied, digits = 10), "\n")
  expect_true(is.finite(stored))
  expect_identical(supplied, stored)
})
