# The joint sampler and the separate samplers have the same posterior.
expect_same_posterior <- function(model, joint) {
  run <- function(gaussian, sample) {
    fit <- bt_fit(model, chains = 2, sample = sample, burnin = 1000, adapt = 1000, seed = 2, silent = TRUE,
                  samplers = c(list(gates = TRUE, blocks = TRUE), gaussian))
    x <- as.matrix(fit$population)
    scales <- grep("sigma|scale|local", colnames(x))
    x[, scales] <- log(x[, scales])
    x[, -scales] <- tanh(x[, -scales])
    x <- cbind(x, fit$events[, names(model$gates)], x[, 2L] * x[, 3L])
    batch <- rowsum(unname(x), rep(seq_len(40), each = nrow(x) / 40)) / (nrow(x) / 40)
    list(mean = colMeans(x), error = apply(batch, 2, stats::var) / 40)
  }
  new <- run(list(gaussian = joint), 10000)
  old <- run(NULL, 40000)
  expect_lt(max(abs(new$mean - old$mean) / sqrt(new$error + old$error)), 4.5)
}
