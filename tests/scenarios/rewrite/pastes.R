# Casks are nested within batches. Absorb the intercept into the batch block.
library(BayesTools)
source("tests/scenarios/rewrite/helpers/two-intercepts.R", local = TRUE)
data("Pastes", package = "lme4")
Pastes$y <- as.numeric(scale(Pastes$strength))
ml <- lme4::lmer(y ~ 1 + (1 | batch/cask), data = Pastes, REML = FALSE)
groups <- list(batch = Pastes$batch, "cask:batch" = interaction(Pastes$cask, Pastes$batch, sep = ":", drop = TRUE))
nested <- list(
  allocation = two_intercepts(Pastes$y, groups, 1L, ml, TRUE, 1000L, 41L),
  independent = two_intercepts(Pastes$y, groups, 1L, ml, FALSE, 1000L, 42L))
compare_intercepts(nested, ml, names(groups))

# A balanced nested design allows a second calculation of the batch
# posterior mean, integrating out the casks conditional on each SD draw.
sizes <- table(groups[[2]])
casks <- tapply(groups[[2]], groups$batch, function(x) length(unique(x)))
stopifnot(length(unique(sizes)) == 1L, length(unique(casks)) == 1L)
means <- tapply(Pastes$y, groups$batch, mean)
for (fit in nested) {
  x <- fit$posterior
  noise <- (x[, "sd2"]^2 + x[, "sigma"]^2 / sizes[[1]]) / casks[[1]]
  shrink <- x[, "sd1"]^2 / (x[, "sd1"]^2 + noise)
  expected <- mean(shrink) * means - mean(shrink * x[, "alpha"])
  stopifnot(max(abs(expected - fit$effects$batch$BayesTools)) < .04)
}
