# Does higher education predict lower Swiss fertility, holding other
# standardized predictors at their means? Compare four shrinkage priors.
library(BayesTools)
source("tests/scenarios/rewrite/helpers/shrinkage.R", local = TRUE)
results <- "tests/scenarios/results/regularized"
swiss <- as.data.frame(scale(datasets::swiss))
design <- bt_design(~ Agriculture + Examination + Education + Catholic + Infant.Mortality,
                    swiss, scale = FALSE)

seeds <- c(ridge = 238354864L, lasso = 256602512L, horseshoe = 104941567L,
           regularized_horseshoe = 152666980L)
logml <- seeds
intervals <- list()
for (family in names(seeds)) {
  fit <- shrinkage_fit(design, swiss$Fertility, family, 89211L)
  logml[family] <- shrinkage_bridge(fit, swiss$Fertility, seeds[[family]])
  samples <- as.matrix(fit$population)
  draws <- samples[, c(design$ids, "regularization_scale[1]")]
  colnames(draws) <- c("Intercept", design$variables, "Global scale")
  set.seed(89211L)
  prior_draws <- as.matrix(bt_structured_rng(design, fit$model$priors, 45000L))[, design$ids[-1L]]
  colnames(prior_draws) <- design$variables
  reference <- stan_intervals(file.path(results, paste0("comparison-", family, ".txt")))
  intervals[[family]] <- compare_shrinkage(family, draws, prior_draws, reference)
  if (family == "lasso") {
    grid <- data.frame(Agriculture = 0, Examination = 0, Education = -1:1, Catholic = 0,
                       Infant.Mortality = 0)
    expected <- bt_formula_at(fit, grid)
    colnames(expected) <- paste("Education", grid$Education)
    compare_predictions(expected, file.path(results, "fertility-by-education.txt"))
    # Equal prior direction odds. A small positive tail makes BF sensitive.
    p <- mean(draws[, "Education"] < 0)
    other <- read.table(file.path(results, "education-direction-comparison.txt"), header = TRUE)
    stan <- other[other$engine == "RStan", ]
    print(data.frame(engine = c("BayesTools", "RStan"),
                     Pr_lower = c(p, stan$Pr_lower), BF = c(p / (1 - p), stan$BF)))
    stopifnot(abs(p - stan$Pr_lower) < .01)
  }
}
compare_evidence(logml, file.path(results, "model-comparison.txt"))
swiss_intervals <- do.call(rbind, intervals)
if (interactive()) plot_shrinkage(swiss_intervals)
