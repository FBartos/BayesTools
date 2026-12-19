# Both regressions use an independent unit-normal intercept, known residual
# SD of one and a common half-Cauchy(.2) slope scale. The reference columns
# are the retained results of the independent programs in tests/scenarios/stan.
shrinkage_fit <- function(design, y, family, seed) {
  global <- prior("cauchy", list(0, .2), list(0, Inf))
  slopes <- if (family == "regularized_horseshoe") {
    prior_regularized("horseshoe", global, slab_scale = 2, slab_df = 4)
  } else prior_regularized(family, global)
  model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i],1) }",
    list(y = y), list(intercept = prior("normal", list(0,1)), shrinkage = slopes))
  bt_fit(model, chains = 3L, adapt = 1500L, burnin = 3000L, sample = 15000L, seed = seed)
}

shrinkage_bridge <- function(fit, y, seed) {
  design <- fit$model$design
  score <- function(theta) {
    mean <- as.vector(design$matrix %*% theta[design$ids])
    sum(dnorm(y, mean, 1, log = TRUE))
  }
  bt_bridge(fit, score, seed = seed)$logml
}

# Read only the independent engine's rows. Some effect names contain spaces.
stan_intervals <- function(path) {
  lines <- grep("^ *[0-9]+ +RStan +", readLines(path), value = TRUE)
  rows <- strsplit(sub("^ *[0-9]+ +RStan +", "", lines), " +")
  values <- t(vapply(rows, function(row) as.numeric(tail(row, 4L)), numeric(4)))
  colnames(values) <- c("mean", "median", "lower", "upper")
  rownames(values) <- vapply(rows, function(row) paste(head(row, -4L), collapse = " "), "")
  values
}

compare_shrinkage <- function(name, draws, prior_draws, reference) {
  stopifnot(identical(colnames(draws), rownames(reference)))
  estimates <- t(apply(draws, 2, function(x) {
    c(mean(x), quantile(x, c(.5, .025, .975), names = FALSE))
  }))
  colnames(estimates) <- colnames(reference)
  cat("\n", name, "\n")
  print(round(cbind(BayesTools = estimates[,1L], RStan = reference[,1L],
                    lower = estimates[,3L], Stan_lower = reference[,3L],
                    upper = estimates[,4L], Stan_upper = reference[,4L]), 3))
  # Comparisons of the global scale are more sensitive to tail draws.
  slopes <- !rownames(estimates) %in% c("Intercept", "Global scale")
  stopifnot(max(abs(estimates[slopes, 1L] - reference[slopes, 1L])) < .035,
            max(abs(estimates[slopes, 3:4] - reference[slopes, 3:4])) < .08)
  effects <- colnames(prior_draws)
  to_frame <- function(source, x) {
    data.frame(model = name, source, effect = effects,
      median = x[effects, "median"], lower = x[effects, "lower"], upper = x[effects, "upper"],
      row.names = NULL)
  }
  prior <- t(apply(prior_draws, 2, quantile, probs = c(.5, .025, .975), names = FALSE))
  colnames(prior) <- c("median", "lower", "upper")
  rbind(to_frame("Prior", prior), to_frame("BayesTools", estimates), to_frame("RStan", reference))
}

plot_shrinkage <- function(data) {
  effects <- unique(data$effect)
  old <- par(mar = c(4, 9, 3, 1))
  on.exit(par(old))
  for (model in unique(data$model)) {
    block <- data[data$model == model, ]
    palette <- c(Prior = "grey55", BayesTools = "#0072B2", RStan = "#D55E00")
    # Use a monotone signed log scale to display heavy-tailed prior intervals.
    y <- match(block$effect, effects) + (2 - match(block$source, names(palette))) * .19
    plot(asinh(block$median), y, xlim = asinh(range(block$lower, block$upper)),
         ylim = c(.5, length(effects) + 1), axes = FALSE, type = "n", xlab = "Standardized effect",
         ylab = "", main = gsub("_", " ", model))
    ticks <- pretty(par("usr")[1:2])
    axis(1, at = ticks, labels = signif(sinh(ticks), 2))
    axis(2, at = seq_along(effects), labels = effects, las = 1)
    segments(0, .5, 0, length(effects) + .4, lty = 3)
    segments(asinh(block$lower), y, asinh(block$upper), y, col = palette[block$source], lwd = 2)
    points(asinh(block$median), y, col = palette[block$source], pch = 16)
    legend("top", names(palette), col = palette, lwd = 2, horiz = TRUE, bty = "n", cex = .85)
  }
}

compare_evidence <- function(logml, path) {
  rows <- grep(" +RStan +", readLines(path), value = TRUE)
  stan <- as.numeric(sub(" +.*$", "", sub("^.* +RStan +", "", rows)))
  probability <- function(x) {
    weights <- exp(x - max(x))
    weights / sum(weights)
  }
  stopifnot(length(stan) == length(logml), max(abs(logml - stan)) < .1)
  print(round(cbind(BayesTools = logml, RStan = stan,
    log_BF = logml - logml[1L], Stan_log_BF = stan - stan[1L],
    probability = probability(logml), Stan_probability = probability(stan)), 3))
}

compare_predictions <- function(expected, path) {
  # The final two fields are the Stan mean and SD for each prediction.
  reference <- t(vapply(strsplit(trimws(readLines(path)[-1L]), " +"),
                        function(row) as.numeric(tail(row, 2L)), numeric(2)))
  stopifnot(nrow(reference) == ncol(expected),
            max(abs(cbind(colMeans(expected), apply(expected, 2, sd)) - reference)) < .025)
  print(round(cbind(BayesTools = colMeans(expected), RStan = reference[,1L],
                    sd = apply(expected, 2, sd), Stan_sd = reference[,2L]), 3))
}
