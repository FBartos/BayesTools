# Ordered predictors in two Gaussian mixed models. The independent targets
# are the original quadrature and brms summaries in tests/scenarios/results.
library(BayesTools)
results <- "tests/scenarios/results/ordinal"
data("Gun", package = "nlme")
teams <- as.data.frame(Gun)
teams$y <- as.numeric(scale(teams$rounds))
teams$Physique <- factor(as.character(teams$Physique), levels = c("Slight", "Average", "Heavy"))
teams$Team <- factor(as.character(teams$Team))
data("cake", package = "lme4")
cake$y <- as.numeric(scale(cake$angle))
cake$block <- interaction(cake$recipe, cake$replicate, drop = TRUE)
cake$temperature_f <- factor(as.character(cake$temperature), levels = levels(cake$temperature))

fit_block <- function(dat, treatment, trend, group, type, mean_centered = FALSE) {
  unit <- prior("normal", list(0, 1))
  half <- prior("normal", list(0, 1), list(0, Inf))
  terms <- c(treatment, if (type == "linear") "temp" else if (type != "null") trend)
  codes <- if (type %in% c("ordered", "spike")) {
    setNames(c("meandif", "cumulative"), c(treatment, trend))
  } else "meandif"
  design <- bt_design(reformulate(terms, intercept = !mean_centered), dat, scale = TRUE, contrast = codes)
  laws <- c(setNames(rep(list(unit), 1 + length(terms)), c("intercept", terms)),
            list(sigma = half, tau = half))
  laws[setdiff(terms, "temp")] <- list(prior_factor("mnormal", list(0, 1), contrast = "meandif"))
  if (type %in% c("ordered", "spike")) laws[[trend]] <- prior_ordered(unit)
  absent <- if (type == "spike") setNames(list(prior("point", list(0))), trend) else list()
  groups <- as.integer(group)
  ids <- paste0("z", seq_len(nlevels(group)))
  index <- seq_along(ids)
  likelihood <- "for(i in 1:N){ y[i] ~ dnorm(eta[i] + u[block[i]], pow(sigma, -2)) }"
  inputs <- list(y = dat$y, block = groups)
  if (mean_centered) {
    # The intercept is the population mean of the block means. Expose
    # their standardized residuals for evidence calculations.
    code <- c(sprintf("u[%d] ~ dnorm(intercept, pow(tau,-2))", index),
              sprintf("%s <- (u[%d] - intercept) / tau", ids, index), likelihood)
    model <- bt_regression(design, code, inputs, laws, derived = setNames(ids, ids))
  } else {
    code <- c(sprintf("u[%d] <- tau * auxiliary%d", index, index), likelihood)
    model <- bt_regression(design, code, inputs, laws, absent,
                           auxiliary = setNames(rep(list(unit), length(ids)), ids))
  }
  bt_fit(model, chains = 4L, adapt = 1000L, burnin = 2000L,
    sample = if (type == "spike") 20000L else 10000L, seed = 1L)
}

block_bridge <- function(fit, dat, group, mean_centered = FALSE) {
  design <- fit$model$design
  index <- as.integer(group)
  ids <- paste0("z", seq_len(nlevels(group)))
  # The centered model monitors the same independent standard normals.
  extra <- if (mean_centered) function(draws) {
    laws <- setNames(rep(list(prior("normal", list(0, 1))), length(ids)), ids)
    list(laws = laws, values = draws[, ids, drop = FALSE])
  }
  score <- function(theta) {
    mu <- as.vector(design$matrix %*% theta[design$ids])
    if (mean_centered) mu <- mu + theta[["intercept"]]
    mean <- mu + theta[["tau"]] * theta[ids][index]
    sum(dnorm(dat$y, mean, theta[["sigma"]], log = TRUE))
  }
  bt_bridge(fit, score, seed = 1L, extra = extra)$logml
}

# Retained reference rows are printed tables, including labels with spaces.
reference_rows <- function(file, pattern, n) {
  lines <- grep(pattern, readLines(file.path(results, file))[-1L], value = TRUE, fixed = TRUE)
  values <- vapply(strsplit(trimws(lines), " +"), function(line) as.numeric(tail(line, n)), numeric(n))
  if (n == 1L) matrix(values, nrow = 1L) else t(values)
}

# Compare a monotone factor with an unordered factor and a reduced model.
teams_fit <- list()
teams_logml <- numeric()
for (type in c("ordered", "unordered", "null", "spike")) {
  fit <- fit_block(teams, "Method", "Physique", teams$Team, type)
  teams_fit[[type]] <- fit
  if (type != "spike") teams_logml[type] <- block_bridge(fit, teams, teams$Team)
}
teams_logbf <- unname(c(teams_logml["ordered"] - teams_logml["null"],
                        teams_logml["unordered"] - teams_logml["null"],
                        teams_logml["ordered"] - teams_logml["unordered"]))
teams_reference <- data.frame(
  contrast = c("ordered vs null", "unordered vs null", "ordered vs unordered"),
  bridge = teams_logbf, quadrature = reference_rows("bayes-factor-gun.txt", "quadrature", 1L)[1L, ],
  brms = reference_rows("bayes-factor-gun.txt", "bridge sampling (brms)", 1L)[1L, ],
  spike = c(qlogis(mean(teams_fit$spike$events[, "Physique"])), NA, NA)
)
print(teams_reference)
stopifnot(max(abs(teams_logbf - teams_reference$quadrature)) < .1,
          abs(teams_reference$spike[1] - teams_reference$quadrature[1]) < .16)

# Under the monotone model, the highest level is the signed total.
ordered <- bt_structured_draws(teams_fit$ordered, "Physique", "levels")
share <- bt_structured_draws(teams_fit$ordered, "Physique", "allocation")[, 1L]
observed <- cbind(ordered[, 2:3], share)
reference <- reference_rows("comparison-gun-physique.txt", "brms mo()", 4L)
fit <- teams_fit$unordered
design <- fit$model$design
rows <- design$terms == "Physique"
factor_effects <- as.matrix(bt_samples(fit$population, design$ids[rows])) %*% t(design$contrasts$Physique)
unordered <- factor_effects[, 2:3] - factor_effects[, 1L]
teams_lme <- lme4::lmer(y ~ Method + Physique + (1 | Team), teams, REML = FALSE)
comparison <- cbind(ordered = colMeans(observed), brms = reference[, 1L],
                    unordered = c(colMeans(unordered), NA),
                    lme4 = c(lme4::fixef(teams_lme)[c("PhysiqueAverage", "PhysiqueHeavy")], NA))
print(round(comparison, 3))
stopifnot(max(abs(comparison[,1] - comparison[,2])) < .035)
grid <- expand.grid(Method = levels(teams$Method), Physique = levels(teams$Physique))
expected <- bt_formula_at(teams_fit$ordered, grid)
predictions <- cbind(grid, BayesTools = colMeans(expected), sd = apply(expected, 2, sd),
                     brms = reference_rows("predictions-gun.txt", " M", 2L)[, 1L])
print(predictions)
stopifnot(max(abs(predictions$BayesTools - predictions$brms)) < .035)

# Evaluate the Savage-Dickey ratio using the full conditional Normal
# density of the total. The middle level falls below the last
# level exactly when the total is positive.
fit <- teams_fit$ordered
posterior <- as.matrix(fit$population)
D <- fit$model$design
fixed <- D$terms != "Physique"
residual <- matrix(teams$y, nrow(posterior), nrow(teams), byrow = TRUE) -
  posterior[, D$ids[fixed]] %*% t(D$matrix[, fixed]) -
  posterior[, paste0("z", as.integer(teams$Team))] * posterior[, "tau"]
x <- cbind(0, share, 1)[, as.integer(teams$Physique)]
variance <- 1 / (1 + rowSums(x^2) / posterior[, "sigma"]^2)
center <- variance * rowSums(x * residual) / posterior[, "sigma"]^2
log_bf <- log(dnorm(0) / mean(dnorm(0, center, sqrt(variance))))
p <- mean(ordered[, 3L] < 0)
stopifnot(abs(log_bf - teams_reference$quadrature[1L]) < .12,
          all((ordered[, 2L] < ordered[, 3L]) == (ordered[, 3L] > 0)))
print(c(total_vs_zero = exp(log_bf), total_negative = p / (1 - p),
        intermediate_below_total = (1 - p) / p))

# Six temperatures crossed with three recipes and random block means.
# The linear slope is per SD of temperature. In all three fits the
# population intercept is the mean of the block-specific intercepts.
cakes <- list()
cake_logml <- numeric()
for (type in c("ordered", "unordered", "linear")) {
  fit <- fit_block(cake, "recipe", "temperature_f", cake$block, type, mean_centered = TRUE)
  cakes[[type]] <- fit
  cake_logml[type] <- block_bridge(fit, cake, cake$block, mean_centered = TRUE)
}
cake_logbf <- cake_logml["ordered"] - cake_logml[c("linear", "unordered")]
cake_reference <- reference_rows("bayes-factor-cake.txt", "bridge sampling (brms)", 1L)[1L, ]
print(cbind(ordered_vs = cake_logbf, brms = cake_reference))
stopifnot(max(abs(cake_logbf - cake_reference)) < .12)
effects <- bt_structured_draws(cakes$ordered, "temperature_f", "levels")[, -1L]
cake_reference <- reference_rows("comparison-cake-temperature.txt", "brms mo()", 4L)
cake_lme <- lme4::lmer(y ~ recipe + temperature_f + (1 | block), cake, REML = FALSE,
                       contrasts = list(temperature_f = "contr.treatment"))
print(round(cbind(BayesTools = colMeans(effects), brms = cake_reference[, 1L],
                  lme4 = tail(lme4::fixef(cake_lme), 5L)), 3))
stopifnot(max(abs(colMeans(effects) - cake_reference[, 1L])) < .025)

level_comparison <- function(draws, reference, labels) {
  q <- t(apply(draws, 2, quantile, probs = c(.025, .975)))
  rbind(data.frame(label = labels, source = "BayesTools", mean = colMeans(draws),
                   lower = q[, 1L], upper = q[, 2L], row.names = NULL),
        data.frame(label = labels, source = "brms", mean = reference[, 1L],
                   lower = reference[, 3L], upper = reference[, 4L], row.names = NULL))
}
level_intervals <- list(
  "Difference from first level" = level_comparison(ordered[, 2:3], reference[1:2, ],
                                                   levels(teams$Physique)[-1L]),
  "Difference from 175 degrees" = level_comparison(effects, cake_reference, levels(cake$temperature_f)[-1L])
)
plot_levels <- function(panels) {
  old <- par(mfrow = c(1, 2), mar = c(4,4,3,1))
  on.exit(par(old))
  for (name in names(panels)) {
    x <- panels[[name]]
    labels <- unique(x$label)
    palette <- c(BayesTools = "#0072B2", brms = "#D55E00")
    position <- match(x$label, labels) + ifelse(x$source == "brms", .075, -.075)
    plot(position, x$mean, xlim = c(.5, length(labels) + .5),
         ylim = range(x$lower, x$upper, 0), type = "n", xaxt = "n",
         xlab = "", ylab = "Standardized response", main = name)
    axis(1, at = seq_along(labels), labels = labels)
    abline(h = 0, lty = 3)
    segments(position, x$lower, position, x$upper, col = palette[x$source], lwd = 2)
    points(position, x$mean, col = palette[x$source], pch = 16)
    legend("topleft", names(palette), col = palette, pch = 16, bty = "n")
  }
}
if (interactive()) plot_levels(level_intervals)
