# Centered brood effects under Poisson and negative-binomial likelihoods.
# Standardization and the year contrast remain bound to the fitted design.
library(BayesTools)
data("grouseticks", package = "lme4")
gt <- grouseticks
gt$BROOD <- factor(gt$BROOD)
index <- as.integer(gt$BROOD)
broods <- seq_len(nlevels(gt$BROOD))
z_id <- paste0("zBrood", broods)
y <- gt$TICKS

count_fit <- function(nb, with_year) {
  design <- bt_design(if (with_year) ~ HEIGHT + YEAR else ~ HEIGHT, gt,
                      contrast = "meandif", scale = TRUE)
  unit <- prior("normal", list(0, 1))
  laws <- setNames(rep(list(unit), length(design$ids)), design$ids)
  laws[[1]] <- prior("normal", list(0, 2.5))
  laws$tau <- prior("normal", list(0, 1), list(0, Inf))
  if (nb) laws$phi <- prior("gamma", list(2, .5))
  likelihood <- if (nb) "y[i] ~ dnegbin(phi / (phi + lambda[i]), phi)" else "y[i] ~ dpois(lambda[i])"
  # Monitor standardized draws while sampling the centered effects.
  # The bridge uses a unit Normal prior per standardized coordinate.
  code <- c("for (j in 1:J) { brood[j] ~ dnorm(0, pow(tau, -2)) }",
    sprintf("%s <- brood[%d] / tau", z_id, broods),
    "for (i in 1:N) { lambda[i] <- exp(eta[i] + brood[group[i]])", likelihood, "}")
  model <- bt_regression(design, code, list(y = y, J = length(broods), group = index),
                         laws, derived = setNames(z_id, z_id))
  # A raw default close to zero can trap all 118 centered brood effects.
  starts <- lapply(c(.5, .8, 1, 1.2), function(v) list(tau = v))
  fit <- bt_fit(model, chains = 4L, adapt = 1000L, burnin = 5000L, sample = 20000L,
                seed = 1L, inits = starts)
  extra <- function(draws) list(values = draws[, z_id, drop = FALSE],
                               laws = setNames(rep(list(unit), length(z_id)), z_id))
  score <- function(theta) {
    fixed <- drop(design$matrix %*% theta[design$ids])
    mu <- exp(fixed + theta[["tau"]] * theta[z_id][index])
    if (nb) sum(dnbinom(y, size = theta[["phi"]], mu = mu, log = TRUE)) else sum(dpois(y, mu, log = TRUE))
  }
  estimate <- bt_bridge(fit, score, extra = extra, seed = 1L)
  draws <- as.matrix(fit$population)
  z <- draws[1, z_id]
  tau <- draws[1, "tau"]
  stopifnot(abs(sum(dnorm(z*tau, sd = tau, log = TRUE)) + length(z)*log(tau) -
                sum(dnorm(z, log = TRUE))) < 1e-5)
  means <- colMeans(draws[, z_id] * draws[, "tau"])
  print(data.frame(nb, with_year, logml = estimate$logml))
  list(logml = estimate$logml, design = design, draws = draws[, names(laws), drop = FALSE],
       brood_mean = setNames(unname(means), levels(gt$BROOD)))
}

models <- list(poisson = count_fit(FALSE, TRUE), poisson_reduced = count_fit(FALSE, FALSE),
               nb = count_fit(TRUE, TRUE), nb_reduced = count_fit(TRUE, FALSE))

# Frozen external checks from tests/scenarios/results/grouseticks. The
# importance reference used 20-node adaptive Gauss-Hermite integration
# within brood and 10,000 multivariate-t draws (relative SEs 0.6 to 0.8%).
log_bf <- function(a, b) models[[a]]$logml - models[[b]]$logml
evidence <- data.frame(test = c("year, Poisson", "year, negative binomial", "negative binomial vs Poisson"),
  bridge = c(log_bf("poisson", "poisson_reduced"), log_bf("nb", "nb_reduced"), log_bf("nb", "poisson")),
  importance_historical = c(24.890, 24.542, 97.954), brms_historical = c(24.858, 24.503, 97.933))
print(evidence, row.names = FALSE)
design <- models$nb$design
gt$height <- as.numeric(scale(gt$HEIGHT))
gt$year1 <- design$matrix[, 3]
gt$year2 <- design$matrix[, 4]
stopifnot(max(abs(gt$height - design$matrix[, 2])) < 1e-5)
form <- TICKS ~ height + year1 + year2 + (1 | BROOD)
poisson_ml <- lme4::glmer(form, data = gt, family = poisson, nAGQ = 25L)
nb_ml <- lme4::glmer.nb(form, data = gt)
fixed <- function(model) c(unname(lme4::fixef(model)), sqrt(lme4::VarCorr(model)$BROOD[1, 1]))
pois <- rbind(BayesTools = colMeans(models$poisson$draws), AGQ = fixed(poisson_ml),
              brms_historical = c(.545, -.853, .652, -1.026, .986))
nb <- rbind(BayesTools = colMeans(models$nb$draws),
            glmer.nb = c(fixed(nb_ml), lme4::getME(nb_ml, "glmer.nb.theta")),
            brms_historical = c(.604, -.857, .648, -1.026, .941, 3.367))
print(pois)
print(nb)
grid <- expand.grid(YEAR = levels(gt$YEAR), HEIGHT = c(420, 480, 540))
grid$YEAR <- factor(grid$YEAR, levels = levels(gt$YEAR))
X <- bt_design_at(design, grid)
newdata <- data.frame(height = X[, 2], year1 = X[, 3], year2 = X[, 4])
prediction <- models$nb$draws[, design$ids] %*% t(X)
grid$BayesTools <- colMeans(prediction)
grid$SD <- apply(prediction, 2, sd)
grid$glmer.nb <- predict(nb_ml, newdata, re.form = NA)
grid$brms_historical <- c(1.563, 2.685, .584, .133, 1.255, -.846, -1.297, -.175, -2.275)
grid$brms_historical_sd <- c(.231, .205, .236, .204, .178, .219, .313, .300, .331)
print(grid, row.names = FALSE)
brood_intercepts <- data.frame(brood = levels(gt$BROOD), BayesTools = models$nb$brood_mean,
                               glmer.nb = lme4::ranef(nb_ml)$BROOD[levels(gt$BROOD), 1])
stopifnot(max(abs(evidence$bridge - evidence$importance_historical)) < .3,
          max(abs(pois[1, ] - pois[3, ])) < .08, max(abs(nb[1, ] - nb[3, ])) < .08,
          max(abs(grid$BayesTools - grid$brms_historical)) < .08,
          max(abs(grid$SD - grid$brms_historical_sd)) < .05,
          cor(brood_intercepts$BayesTools, brood_intercepts$glmer.nb) > .95)
