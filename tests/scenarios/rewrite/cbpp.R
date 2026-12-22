# Binomial incidence, including separate herd and observation effects.
library(BayesTools)
data("cbpp", package = "lme4")
cbpp$obs <- factor(seq_len(nrow(cbpp)))
herd <- as.integer(cbpp$herd)
h <- seq_len(nlevels(cbpp$herd))
o <- seq_len(nrow(cbpp))
h_id <- paste0("zHerd", h)
o_id <- paste0("zObs", o)
incidence <- cbpp$incidence
size <- cbpp$size

herd_fit <- function(type) {
  design <- bt_design(if (type == "no_period") ~ 1 else ~ period, cbpp, contrast = "treatment")
  unit <- prior("normal", list(0, 1))
  half <- prior("normal", list(0, 1), list(0, Inf))
  laws <- setNames(rep(list(unit), length(design$ids)), design$ids)
  laws[[1]] <- prior("normal", list(0, 2.5))
  data <- list(y = incidence, size = size)
  nulls <- list()
  extra <- character()
  predictor <- "eta[i]"
  if (type != "no_herd") {
    laws$tau <- half
    if (type == "spike") nulls$tau <- prior("point", list(0))
    data$herd <- herd
    laws[h_id] <- rep(list(unit), length(h))
    extra <- sprintf("z[%d] <- %s", h, h_id)
    predictor <- paste(predictor, "+ tau * z[herd[i]]")
  }
  if (type == "overdispersion") {
    laws$obsSD <- half
    laws[o_id] <- rep(list(unit), length(o))
    extra <- c(extra, sprintf("u[%d] <- %s", o, o_id))
    predictor <- paste(predictor, "+ obsSD * u[i]")
  }
  code <- c(extra, sprintf("for (i in 1:N) { y[i] ~ dbin(ilogit(%s), size[i]) }", predictor))
  fit <- bt_fit(bt_regression(design, code, data, laws, nulls),
                chains = 4L, adapt = 1000L, burnin = 1000L,
                sample = if (type == "spike") 10000L else 5000L, seed = 1L)
  x <- as.matrix(fit$population)
  if (type == "spike") {
    inclusion <- fit$events[, "tau"]
    stopifnot(all(inclusion == (x[, "tau"] > 0)))
    return(list(included = sum(inclusion), excluded = sum(!inclusion), tau = x[, "tau"]))
  }
  score <- function(theta) {
    eta <- drop(design$matrix %*% theta[design$ids])
    if (type != "no_herd") eta <- eta + theta[["tau"]] * theta[h_id][herd]
    if (type == "overdispersion") eta <- eta + theta[["obsSD"]] * theta[o_id]
    sum(dbinom(incidence, size, plogis(eta), log = TRUE))
  }
  estimate <- bt_bridge(fit, score, seed = 1L)
  list(fit = fit, logml = estimate$logml, estimates = colMeans(x[, setdiff(names(laws), c(h_id, o_id)), drop = FALSE]))
}

types <- c("herd", "no_period", "no_herd", "overdispersion", "spike")
models <- lapply(setNames(types, types), herd_fit)
log_bf <- function(a, b) models[[a]]$logml - models[[b]]$logml
evidence <- data.frame(test = c("period", "herd", "observation"),
  bridge = c(log_bf("herd", "no_period"), log_bf("herd", "no_herd"), log_bf("overdispersion", "herd")),
  brms_historical = c(7.368, 7.273, 4.550))
print(evidence, row.names = FALSE)
print(models$spike[c("included", "excluded")])

# Saved comparisons use the same fixed and random-effect priors in
# tests/scenarios/results/cbpp. Sparse mass at zero can leave very few
# excluded draws or a noisy point-null ordinate. Report the counts and MCSE.
spike <- models$spike
if (spike$included && spike$excluded) print(c(gate_log_bf = log(spike$included / spike$excluded)))
fit <- models$herd$fit
draws <- as.matrix(fit$population)
fixed <- bt_formula_at(fit)
z <- draws[, h_id, drop = FALSE]
effects <- draws[, "tau"] * z
kernel <- function(i, tau) {
  eta <- fixed[i, , drop = FALSE] + tau * z[i, herd, drop = FALSE]
  logp <- -pmax(-eta, 0) - log1p(exp(-abs(eta)))
  logq <- -pmax(eta, 0) - log1p(exp(-abs(eta)))
  drop(logp %*% incidence + logq %*% (size - incidence)) - .5 * tau^2
}
density <- bt_ordinate(draws[, "tau"], 0, log_kernel = kernel, lower = 0,
  chain = bt_sample_info(fit$population)$chain, control = list(normalization_points = 2048L))
print(c(Savage_Dickey = log(2 * dnorm(0)) - density$log_values, relative_mcse = density$relative_mcse,
        largest_contribution = density$max_weight_share, discrepancy = density$normalization_relative_error))

if (!is.finite(density$relative_mcse) || density$relative_mcse > .05 || density$normalization_relative_error > 1e-4) {
  message("The herd ordinate is too imprecise for the model comparison. Use the separate bridge estimates.")
}

full <- cbind(incidence, size - incidence) ~ period + (1 | herd)
ml <- lme4::glmer(full, cbpp, family = binomial)
agq <- lme4::glmer(full, cbpp, family = binomial, nAGQ = 25L)
obs <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd) + (1 | obs),
                   cbpp, family = binomial)
estimates <- function(model) {
  vc <- lme4::VarCorr(model)
  c(unname(lme4::fixef(model)), sqrt(vc$herd[1, 1]), if ("obs" %in% names(vc)) sqrt(vc$obs[1, 1]))
}
herd_estimates <- rbind(BayesTools = models$herd$estimates, Laplace = estimates(ml), AGQ = estimates(agq),
                        brms_historical = c(-1.479, -.859, -.982, -1.339, .744))
overdispersed <- rbind(BayesTools = models$overdispersion$estimates, Laplace = estimates(obs),
                       brms_historical = c(-1.771, -.837, -.945, -1.298, .410, .915))
print(herd_estimates)
print(overdispersed)
herd_effects <- data.frame(herd = levels(cbpp$herd), BayesTools = colMeans(effects),
                           glmer = lme4::ranef(ml)$herd[levels(cbpp$herd), 1])
predictions <- data.frame(BayesTools = colMeans(plogis(fixed + effects[, herd])), glmer = unname(fitted(ml)))
new <- data.frame(period = factor(levels(cbpp$period)), herd = factor("new"), size = 1)
eta <- bt_formula_at(fit, new)
set.seed(1L)
sampled <- plogis(eta + rnorm(nrow(eta)) * draws[, "tau"])
new$glmer <- predict(ml, newdata = new, re.form = NA, type = "response")
new$population <- colMeans(plogis(eta))
new$population_sd <- apply(plogis(eta), 2, sd)
new$sampled <- colMeans(sampled)
new$sampled_sd <- apply(sampled, 2, sd)
new$brms_historical <- c(.212, .110, .100, .075)
new$brms_historical_sd <- c(.127, .086, .080, .066)
print(new, row.names = FALSE)
stopifnot(cor(herd_effects$BayesTools, herd_effects$glmer) > .95,
          cor(predictions$BayesTools, predictions$glmer) > .98,
          max(abs(new$sampled - new$brms_historical)) < .02,
          max(abs(new$sampled_sd - new$brms_historical_sd)) < .02,
          max(abs(herd_estimates[1, ] - herd_estimates[4, ])) < .06,
          max(abs(overdispersed[1, ] - overdispersed[3, ])) < .08,
          max(abs(evidence$bridge - evidence$brms_historical)) < .25)
