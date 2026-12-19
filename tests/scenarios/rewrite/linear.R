# Port of the seven Gaussian fits and the interaction gate in test-linear.R.
# The historical sampling controls and model priors are retained.
library(BayesTools)
tg <- datasets::ToothGrowth
tg$len_z <- as.numeric(scale(tg$len))
tg$dose_f <- factor(tg$dose)
y <- tg$len_z
forms <- list(null = ~1, supp = ~supp, dose = ~dose, add = ~supp + dose,
              full = ~supp * dose, factor_add = ~supp + dose_f, factor_full = ~supp * dose_f,
              spike = ~supp * dose)
unit <- prior("normal", list(0, 1))
sigma <- prior("normal", list(0, 1), list(0, Inf))
fit_one <- function(name) {
  design <- bt_design(forms[[name]], tg, contrast = if (startsWith(name, "factor")) "orthonormal" else "meandif")
  laws <- c(setNames(rep(list(unit), length(design$ids)), design$ids), list(sigma = sigma))
  gate <- if (name == "spike") {
    setNames(list(prior("point", list(0))), design$ids[design$terms == "supp:dose"])
  } else list()
  model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i],1/(sigma^2)) }",
                         list(y = y), laws, gate)
  fit <- bt_fit(model, chains = 4L, adapt = 1000L, burnin = 1000L,
                sample = if (name == "spike") 20000L else 10000L, seed = 1L)
  x <- as.matrix(fit$population)
  # Integrate beta first, then integrate the scale over its full support.
  reference <- function(X) {
    eg <- eigen(tcrossprod(X), symmetric = TRUE)
    z <- drop(crossprod(eg$vectors, y))
    lambda <- pmax(0, eg$values)
    log_kernel <- function(s) {
      v <- s^2 + lambda
      -.5 * sum(log(2 * pi * v) + z^2/v) + log(2) + dnorm(s, log = TRUE)
    }
    peak <- optimize(log_kernel, c(.001, 3), maximum = TRUE)$objective
    integral <- function(k) integrate(function(s) vapply(s, function(v) {
      v^k * exp(log_kernel(v) - peak)
    }, numeric(1)), 0, Inf, rel.tol = 1e-8)$value
    mass <- integral(0)
    c(logml = peak + log(mass), sigma = integral(1) / mass)
  }
  exact <- reference(design$matrix)
  if (name == "spike") {
    absent <- reference(design$matrix[, design$terms != "supp:dose", drop = FALSE])
    probability <- plogis(exact["logml"] - absent["logml"])
    stopifnot(abs(mean(fit$events[, "supp:dose"]) - probability) < .02)
    exact["sigma"] <- probability * exact["sigma"] + (1 - probability) * absent["sigma"]
  }
  stopifnot(abs(mean(x[, "sigma"]) - exact["sigma"]) < .01)
  subset <- x[1:20, design$ids, drop = FALSE]
  stopifnot(max(abs(bt_formula_at(fit, tg, subset) - subset %*% t(design$matrix))) < 1e-5)
  data.frame(model = name, estimated_sigma = mean(x[, "sigma"]), reference_sigma = unname(exact["sigma"]))
}
print(do.call(rbind, lapply(names(forms), fit_one)), row.names = FALSE)
