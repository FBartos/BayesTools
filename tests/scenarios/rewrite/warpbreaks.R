# Can wool type and loom tension explain variation in log yarn breaks?
# The two tension contrasts share one gate. All active coefficients have
# conditional variance sigma^2, including the intercept.
library(BayesTools)
data <- datasets::warpbreaks
y <- log(data$breaks / 25)
design <- bt_design(~ wool + tension, data, contrast = c(wool = "treatment", tension = "orthonormal"))
unit <- prior("normal", list(0, 1))
zero <- prior("point", list(0))
laws <- c(setNames(rep(list(unit), 4L), design$ids), list(precision = prior("gamma", list(2, .5))))
model <- bt_regression(design,
  "for(i in 1:N){ y[i] ~ dnorm(eta[i] / sqrt(precision), precision) }",
  list(y = y), laws, nulls = list(wool = zero, tension = zero))
fit <- bt_fit(model, chains = 4L, adapt = 1000L, burnin = 1000L, sample = 20000L, seed = 1L)

# Compare with an independent conjugate calculation on physical coefficients.
helmert <- contr.helmert(levels(data$tension))
basis <- sweep(helmert, 2L, sqrt(colSums(helmert^2)), "/")
X <- model.matrix(~wool + tension, data,
                  contrasts.arg = list(wool = "contr.treatment", tension = basis))
models <- expand.grid(wool = c(FALSE, TRUE), tension = c(FALSE, TRUE))
labels <- c("Neither", "Wool", "Tension", "Wool and tension")
reference <- t(vapply(seq_len(nrow(models)), function(i) {
  on <- c(TRUE, models$wool[i], rep(models$tension[i], 2L))
  V <- diag(length(y)) + tcrossprod(X[, on, drop = FALSE])
  score <- solve(V, y)
  rate <- .5 + sum(y * score) / 2
  logml <- -sum(log(diag(chol(V)))) - (2 + length(y) / 2) * log(rate)
  mean <- as.vector(crossprod(X, score)) * on
  c(logml, mean[2L], basis %*% mean[3:4])
}, numeric(5)))
mass <- exp(reference[, 1L] - max(reference[, 1L]))
exact <- mass / sum(mass)
state <- 1L + fit$events[, "wool"] + 2L * fit$events[, "tension"]
probability <- tabulate(state, nbins = 4L) / length(state)
index <- order(probability, decreasing = TRUE)
print(data.frame(model = labels[index], BayesTools = probability[index], exact = exact[index]))
stopifnot(max(abs(probability - exact)) < .018)

# Transform individual draws before taking conditional medians.
weights <- matrix(0, 4L, 3L)
weights[1L, 1L] <- 1
weights[2:4, 2:3] <- design$contrasts$tension
colnames(weights) <- design$ids[-1L]
rownames(weights) <- c("Wool B - A", paste("Tension", levels(data$tension)))
draws <- bt_project(fit, weights)$values / sqrt(as.matrix(fit$population)[, "precision"])
within_model <- function(fun) {
  t(vapply(seq_along(labels), function(i) apply(draws[state == i, , drop = FALSE], 2L, fun),
           numeric(ncol(draws))))
}
effects <- within_model(mean)
stopifnot(max(abs(effects - reference[, -1L])) < .035)
for (i in index) {
  cat("\n", labels[i], "\n")
  print(round(cbind(BayesTools = effects[i, ], exact = reference[i, -1L]), 3))
}

# Each rectangle's width equals posterior model probability.
medians <- within_model(median)
inclusion <- cbind(Wool = models$wool, Tension = models$tension)
selected <- inclusion[, c(1L, 2L, 2L, 2L)]
signed <- ifelse(medians > 0, "Positive", ifelse(medians < 0, "Negative", "Included"))
signed[!selected] <- "Excluded"
colnames(signed) <- colnames(draws)
warp_cells <- list(probability = setNames(probability[index], labels[index]),
                   terms = ifelse(inclusion, "Included", "Excluded")[index, ],
                   levels = signed[index, ])
plot_warp <- function(x) {
  palette <- c(Included = "#46557a", Positive = "#0072B2", Negative = "#D55E00", Excluded = "#f3f3f3")
  old <- par(mfrow = c(2, 1), mar = c(4, 8, 3, 1))
  on.exit(par(old))
  for (states in list(x$terms, x$levels)) {
    ends <- c(0, cumsum(x$probability))
    plot(NA, xlim = c(0, 1), ylim = c(0, ncol(states)), axes = FALSE,
         xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    for (j in seq_len(ncol(states))) {
      rect(head(ends, -1L), j - 1L, tail(ends, -1L), j, col = palette[states[, j]], border = "white")
    }
    axis(2, at = seq_len(ncol(states)) - .5, labels = colnames(states), las = 1)
    axis(1)
    mtext("Cumulative model probability", side = 1, line = 2)
    keys <- names(palette)[names(palette) %in% states]
    legend("top", inset = c(0, -.13), xpd = NA, legend = keys,
           fill = palette[keys], bty = "n", horiz = TRUE)
  }
}
if (interactive()) plot_warp(warp_cells)
