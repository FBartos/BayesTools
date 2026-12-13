# Two independently indexed intercepts. An index can be a composite
# factor, so repeated cask labels in separate batches remain distinct.
two_intercepts <- function(y, groups, centered, ml, allocation, warmup, seed) {
  stopifnot(length(groups) == 2L, centered %in% 1:2, all(lengths(groups) == length(y)))
  half <- prior("normal", list(0, 1), list(0, Inf))
  laws <- list(alpha = prior("normal", list(0, 1)), sigma = half)
  code <- character()
  extra <- character()
  if (allocation) {
    # Two Dirichlet(1,1) shares have a single independent Beta(1,1) coordinate.
    laws$total <- half
    laws$share <- prior("beta", list(1, 1))
    code <- c("sd1 <- total * sqrt(share)", "sd2 <- total * sqrt(1 - share)")
    extra <- c(sd1 = "sd1", sd2 = "sd2")
  } else {
    laws$sd1 <- laws$sd2 <- half
  }
  data <- list(y = y, N = length(y))
  ids <- list()
  for (j in 1:2) {
    index <- seq_len(nlevels(groups[[j]]))
    data[[paste0("group", j)]] <- as.integer(groups[[j]])
    ids[[j]] <- paste0("effect", j, "n", index)
    extra <- c(extra, setNames(ids[[j]], ids[[j]]))
    if (j == centered) {
      statement <- sprintf("location%d[g] ~ dnorm(alpha, pow(sd%d,-2))", j, j)
      effect <- sprintf("%s <- location%d[%d] - alpha", ids[[j]], j, index)
    } else {
      statement <- sprintf("z[g] ~ dnorm(0,1)
                            location%d[g] <- sd%d * z[g]", j, j)
      effect <- sprintf("%s <- location%d[%d]", ids[[j]], j, index)
    }
    code <- c(code, sprintf("for (g in 1:%d) { %s }", length(index), statement), effect)
  }
  sampling <- "for (i in 1:N) { y[i] ~ dnorm(location1[group1[i]] + location2[group2[i]], pow(sigma, -2)) }"
  model <- bt_model(paste(c("model {", code, sampling, "}"), collapse = "\n"), data, laws, derived = extra)
  fit <- bt_fit(model, chains = 4L, adapt = warmup, burnin = warmup, sample = 4000L, seed = seed)
  draws <- as.matrix(fit$population)
  total <- sqrt(draws[, "sd1"]^2 + draws[, "sd2"]^2)
  share <- (draws[, "sd1"] / total)^2
  if (allocation) {
    stopifnot(max(abs(total - draws[, "total"])) < 1e-5, max(abs(share - draws[, "share"])) < 1e-5)
  }
  posterior <- cbind(draws[, c("alpha", "sigma", "sd1", "sd2")], total, share)
  by_group <- lme4::ranef(ml)
  effects <- lapply(1:2, function(j) {
    label <- names(groups)[j]
    levels <- levels(groups[[j]])
    coefficients <- colMeans(draws[, ids[[j]], drop = FALSE])
    data.frame(group = label, level = levels, BayesTools = unname(coefficients), lme4 = by_group[[label]][levels, 1])
  })
  names(effects) <- names(groups)
  predicted <- mean(draws[, "alpha"]) +
    effects[[1]]$BayesTools[groups[[1]]] + effects[[2]]$BayesTools[groups[[2]]]
  predictions <- data.frame(BayesTools = predicted, lme4 = unname(fitted(ml)))
  stopifnot(all(vapply(effects, function(df) cor(df$BayesTools, df$lme4) > .95, TRUE)),
            cor(predictions$BayesTools, predictions$lme4) > .99)
  list(posterior = posterior, effects = effects, predictions = predictions)
}

compare_intercepts <- function(fits, ml, labels) {
  sd <- vapply(lme4::VarCorr(ml)[labels], function(x) sqrt(x[1, 1]), 0)
  total <- sqrt(sum(sd^2))
  estimates <- rbind(lme4 = c(lme4::fixef(ml)[[1]], sigma(ml), unname(sd), total, (sd[[1]] / total)^2),
                     do.call(rbind, lapply(fits, function(x) colMeans(x$posterior))))
  colnames(estimates)[c(3, 4, 6)] <- c(paste0("sd_", labels), paste0("var_prop_", labels[1]))
  print(estimates)
  print(vapply(fits, function(x) {
    c(vapply(x$effects, function(data) cor(data$BayesTools, data$lme4), 0),
      fitted = cor(x$predictions$BayesTools, x$predictions$lme4))
  }, numeric(3)))
}
