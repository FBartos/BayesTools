# Eight covariance specifications on six workers, three machines and
# three replicate scores per cell. Fit all worker coefficients centered on
# the population mean in their own basis. Only population laws enter the
# bridge, with a Gaussian marginal over all worker effects.
library(BayesTools)
data("Machines", package = "nlme")
d <- as.data.frame(Machines)
d$Worker <- factor(as.character(d$Worker), levels = as.character(1:6))
d$y <- as.numeric(scale(d$score))
d <- d[order(d$Worker, d$Machine), ]
J <- nlevels(d$Worker)
K <- nlevels(d$Machine)
n <- 3L
stopifnot(K == 3L, all(table(d$Worker, d$Machine) == n))
workers <- as.integer(d$Worker)
machines <- as.integer(d$Machine)
new <- data.frame(Machine = factor(levels(d$Machine)), Worker = factor("new"))
design <- bt_design(~ Machine, d, contrast = "treatment")
X <- unname(bt_design_at(design, new))
Z_mean <- unname(bt_design_at(bt_design(~ Machine, d, contrast = "meandif"), new))
cells <- matrix(d$y, nrow = n)
averages <- matrix(colMeans(cells), K, J)
within <- sum(sweep(cells, 2, colMeans(cells))^2)
residual_df <- J*K*(n-1L)
fixed <- c("alpha", "betaB", "betaC")
unit <- prior("normal", list(0, 1))
half <- prior("normal", list(0, 1), list(0, Inf))
cell_id <- paste0("cell", seq_len(J*K))

machine_plan <- function(type) {
  laws <- list(alpha = unit, betaB = unit, betaC = unit, sigma = half)
  Z <- switch(type, slope = X, meandif = Z_mean, diag(K))
  if (type == "nested") {
    laws$sdWorker <- laws$sdCell <- half
    code <- c("for (j in 1:J) {
      worker[j] ~ dnorm(alpha, pow(sdWorker, -2))
      for (k in 1:3) {
        mu[j,k] ~ dnorm(worker[j] + effect[k], pow(sdCell, -2))
      }
    }")
    shape <- function(theta) matrix(theta[["sdWorker"]]^2, K, K) + diag(theta[["sdCell"]]^2, K)
    return(list(laws = laws, code = code, covariance = shape, Z = Z))
  }
  sd_names <- switch(type, id = , cs = rep("sd1", K), meandif = c("sd1", "sd2", "sd2"),
                     paste0("sd", seq_len(K)))
  laws[unique(sd_names)] <- rep(list(half), length(unique(sd_names)))
  lkj <- type %in% c("us", "slope", "meandif")
  symmetric <- type %in% c("cs", "hcs")
  code <- character()
  if (lkj) {
    # LKJ(1) on three dimensions in canonical partial correlations.
    laws$c21 <- laws$c31 <- prior("beta", list(1.5, 1.5))
    laws$c32 <- prior("beta", list(1, 1))
    code <- c("r21 <- 2*c21 - 1", "r31 <- 2*c31 - 1",
              "r32 <- r21*r31 + (2*c32-1)*sqrt((1-r21*r21)*(1-r31*r31))")
  } else if (symmetric) {
    laws$rho <- prior("uniform", list(-.5, 1))
  }
  for (i in seq_len(K)) for (j in seq_len(K)) {
    r <- if (i == j) "1" else if (lkj) paste0("r", max(i,j), min(i,j)) else if (symmetric) "rho" else "0"
    code <- c(code, sprintf("G[%d,%d] <- %s * %s * %s", i, j, sd_names[i], sd_names[j], r))
  }
  code <- c(code,
    "precision[1:3,1:3] <- inverse(G[1:3,1:3])",
    "for (k in 1:3) { center[k] <- inprod(A[k,1:3], beta[1:3]) }",
    "for (j in 1:J) {
      coefficient[j,1:3] ~ dmnorm(center[1:3], precision[1:3,1:3])
      for (k in 1:3) { mu[j,k] <- inprod(Z[k,1:3], coefficient[j,1:3]) }
    }")
  shape <- function(theta) {
    if (lkj) {
      r <- 2 * theta[c("c21", "c31", "c32")] - 1
      L <- diag(K)
      L[2, 1:2] <- c(r[1], sqrt(1 - r[1]^2))
      L[3, ] <- c(r[2], sqrt(1 - r[2]^2) * c(r[3], sqrt(1 - r[3]^2)))
      R <- tcrossprod(L)
    } else {
      R <- if (symmetric) matrix(theta[["rho"]], K, K) else diag(K)
      diag(R) <- 1
    }
    Z %*% (tcrossprod(theta[sd_names]) * R) %*% t(Z)
  }
  list(laws = laws, code = code, covariance = shape, Z = Z)
}

fit_machine <- function(type) {
  plan <- machine_plan(type)
  data <- list(y = d$y, workerID = workers, machineID = machines, N = nrow(d), J = J)
  if (type != "nested") {
    data$Z <- plan$Z
    data$A <- solve(plan$Z, X)
  }
  location <- if (type == "nested") c("effect[1] <- 0", "effect[2] <- betaB", "effect[3] <- betaC") else
    c("beta[1] <- alpha", "beta[2] <- betaB", "beta[3] <- betaC")
  monitors <- sprintf("%s <- mu[%d,%d]", cell_id, rep(seq_len(J), each = K), rep(seq_len(K), J))
  code <- c("model {", location, plan$code, monitors,
    "for (i in 1:N) { y[i] ~ dnorm(mu[workerID[i], machineID[i]], pow(sigma, -2)) }", "}")
  model <- bt_model(paste(code, collapse = "\n"), data, plan$laws, derived = setNames(cell_id, cell_id))
  scales <- grep("^sd", names(plan$laws), value = TRUE)
  starts <- setNames(rep(list(.5), length(scales)), scales)
  fit <- bt_fit(model, chains = 4L, adapt = 1000L, burnin = 2000L, sample = 4000L,
                seed = 1L, inits = starts)
  # Rotate the three replicates into their scaled mean and two residual
  # contrasts. Residual contrasts have variance sigma^2 under every model.
  score <- function(theta) {
    variance <- theta[["sigma"]]^2
    U <- chol(n * plan$covariance(theta) + diag(variance, K))
    r <- sqrt(n) * (averages - drop(X %*% theta[fixed]))
    -.5 * (nrow(d)*log(2*pi) + residual_df * log(variance) + within / variance +
             2*J*sum(log(diag(U))) + sum(backsolve(U, r, transpose = TRUE)^2))
  }
  draws <- as.matrix(fit$population)
  coordinates <- draws[, names(plan$laws), drop = FALSE]
  for (i in 1:4) {
    theta <- coordinates[i, ]
    G <- plan$covariance(theta)
    V <- G[machines, machines] * outer(workers, workers, "==") + diag(theta[["sigma"]]^2, nrow(d))
    r <- d$y - drop(design$matrix %*% theta[fixed])
    direct <- -.5 * (length(r)*log(2*pi) + as.numeric(determinant(V)$modulus) + sum(r * solve(V,r)))
    stopifnot(abs(direct - score(theta)) < 1e-5)
  }
  bridge <- bt_bridge(fit, score, seed = 1L)
  print(data.frame(type, logml = bridge$logml), row.names = FALSE)
  conditional <- colMeans(draws[, cell_id])[(workers-1L)*K + machines]
  list(logml = bridge$logml, fitted = conditional, draws = coordinates)
}
types <- c("us", "slope", "meandif", "diag", "id", "cs", "hcs", "nested")
fits <- lapply(setNames(types, types), fit_machine)

# Structured maximum likelihood comparisons and saved matched brms runs.
ml <- list(
  us = lme4::lmer(y ~ Machine + (0 + Machine | Worker), d, REML = FALSE),
  slope = lme4::lmer(y ~ Machine + (1 + Machine | Worker), d, REML = FALSE),
  diag = lme4::lmer(y ~ Machine + diag(0 + Machine | Worker), d, REML = FALSE),
  id = lme4::lmer(y ~ Machine + diag(0 + Machine | Worker, hom = TRUE), d, REML = FALSE),
  cs = lme4::lmer(y ~ Machine + cs(0 + Machine | Worker, hom = TRUE), d, REML = FALSE),
  hcs = lme4::lmer(y ~ Machine + cs(0 + Machine | Worker), d, REML = FALSE),
  nested = lme4::lmer(y ~ Machine + (1 | Worker/Machine), d, REML = FALSE))
ll <- vapply(ml, function(model) as.numeric(logLik(model)), 0)
stopifnot(abs(ll["us"] - ll["slope"]) < 1e-4, abs(ll["cs"] - ll["nested"]) < 1e-4)
# References in tests/scenarios/results/machines/structure-comparison.txt.
# The independent importance estimates integrate out the fixed effects too.
logml <- vapply(fits, function(x) x$logml, 0)
reference <- c(diag = -14.094, id = -13.935, cs = -12.400, hcs = -11.886, nested = -12.266)
brms <- c(us = -13.323, slope = -12.349, diag = -14.081, id = -13.995, nested = -11.671)
comparison <- data.frame(structure = types, ML = ll[types], bridge = logml,
  importance_historical = reference[types], brms_historical = brms[types],
  versus_us = logml - logml[["us"]], brms_versus_us = brms[types] - brms[["us"]], row.names = NULL)
print(comparison, row.names = FALSE)
stopifnot(max(abs(logml[names(reference)] - reference)) < .15)

recorded <- list(
  us = c(-.751, .752, 1.461, .124, .647, 1.132, .684, .447, .238, .449),
  slope = c(-.826, .856, 1.575, .124, .671, .913, .638, .280, -.238, .205),
  diag = c(-.701, .646, 1.400, .123, .663, 1.138, .684),
  nested = c(-.691, .791, 1.493, .123, .664, .550),
  id = c(-.617, .622, 1.294, .123, .816))
parameters <- lapply(names(ml), function(type) {
  draws <- fits[[type]]$draws
  estimate <- colMeans(draws)
  if (type == "nested") estimate <- estimate[c(fixed, "sigma", "sdWorker", "sdCell")]
  model <- ml[[type]]
  worker <- lme4::VarCorr(model)$Worker
  sd <- attr(worker, "stddev")
  corr <- attr(worker, "correlation")
  if (type %in% c("slope", "us")) {
    p <- 2 * draws[, c("c21", "c31", "c32")] - 1
    rBC <- p[, 1]*p[, 2] + p[, 3] * sqrt((1-p[, 1]^2)*(1-p[, 2]^2))
    estimate <- c(estimate[c(fixed, "sigma", "sd1", "sd2", "sd3")], rAB = mean(p[, 1]), rAC = mean(p[, 2]), rBC = mean(rBC))
  }
  random <- switch(type, nested = c(sd, sqrt(lme4::VarCorr(model)[["Machine:Worker"]][1, 1])),
    id = sd[1], diag = sd, cs = c(sd[1], corr[2, 1]), hcs = c(sd, corr[2, 1]),
    c(sd, corr[lower.tri(corr)]))
  values <- data.frame(model = type, parameter = names(estimate), BayesTools = unname(estimate),
                       ML = unname(c(lme4::fixef(model), sigma(model), random)))
  values$brms_historical <- if (is.null(recorded[[type]])) NA_real_ else recorded[[type]]
  if (!is.null(recorded[[type]])) stopifnot(max(abs(estimate - recorded[[type]])) < .08)
  if (type == "cs") {
    # Archived direct quadrature over the scales and common correlation.
    stopifnot(max(abs(estimate - c(-.706, .798, 1.498, .123, .827, .532))) < .05)
  }
  values
})
print(do.call(rbind, parameters), row.names = FALSE)

# Draw one three-dimensional vector per new worker. Each machine uses its
# own component of that vector for every replicate.
new_worker <- function(type) {
  draws <- fits[[type]]$draws
  plan <- machine_plan(type)
  zero <- draws[, fixed] %*% t(X)
  set.seed(1L)
  random <- t(vapply(seq_len(nrow(draws)), function(i) {
    drop(rnorm(K) %*% chol(plan$covariance(draws[i, ])))
  }, numeric(K)))
  cbind(population = colMeans(zero), population_sd = apply(zero, 2, sd),
        sampled = colMeans(zero + random), sampled_sd = apply(zero + random, 2, sd))
}
predictions <- cbind(data.frame(Machine = new$Machine, ML = predict(ml$us, new, allow.new.levels = TRUE)),
  us = as.data.frame(new_worker("us")), cs = as.data.frame(new_worker("cs")),
  nested = as.data.frame(new_worker("nested")))
predictions$brms_us <- c(-.753, -.004, .704)
predictions$brms_us_sd <- c(.751, 1.260, .798)
predictions$brms_nested <- c(-.693, .107, .802)
predictions$brms_nested_sd <- c(.997, 1.007, 1.008)
print(predictions, row.names = FALSE)
stopifnot(max(abs(predictions$us.sampled - predictions$brms_us)) < .08,
          max(abs(predictions$us.sampled_sd - predictions$brms_us_sd)) < .08,
          max(abs(predictions$nested.sampled - predictions$brms_nested)) < .08,
          max(abs(predictions$nested.sampled_sd - predictions$brms_nested_sd)) < .08)
agreement <- lapply(names(ml), function(type) {
  estimate <- fits[[type]]$fitted
  target <- fitted(ml[[type]])
  stopifnot(cor(estimate, target) > .99)
  data.frame(structure = type, BayesTools = estimate, lme4 = target)
})
