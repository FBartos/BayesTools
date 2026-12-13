# Are July ozone levels higher than May levels at average wind? Estimate
# month deviations under both centered contrast bases, keeping each month's
# term in one local shrinkage group and wind in a second group.
library(BayesTools)
source("tests/scenarios/rewrite/helpers/shrinkage.R", local = TRUE)
results <- "tests/scenarios/results/regularized-contrasts"
ozone <- na.omit(datasets::airquality[c("Ozone", "Month", "Wind")])
ozone$Month <- factor(ozone$Month, labels = month.abb[5:9])
ozone[c("Ozone", "Wind")] <- scale(ozone[c("Ozone", "Wind")])

months <- levels(ozone$Month)
seeds <- list(
  meandif = c(ridge = 53214280L, lasso = 55271485L, horseshoe = 148854667L,
              regularized_horseshoe = 1086261L),
  orthonormal = c(ridge = 109793227L, lasso = 230491521L, horseshoe = 99242205L,
                  regularized_horseshoe = 190355105L)
)
intervals <- differences <- list()
for (coding in names(seeds)) {
  design <- bt_design(~ Month + Wind, ozone, scale = FALSE, contrast = coding)
  logml <- seeds[[coding]]
  for (family in names(logml)) {
    name <- paste(coding, family, sep = "_")
    fit <- shrinkage_fit(design, ozone$Ozone, family, 73429L)
    logml[family] <- shrinkage_bridge(fit, ozone$Ozone, seeds[[coding]][[family]])
    draws <- cbind(bt_structured_draws(fit, "Month", "levels"),
                   bt_structured_draws(fit, "Wind"))
    colnames(draws) <- c(months, "Wind")
    stopifnot(max(abs(rowSums(draws[, months]))) < 1e-8)
    set.seed(73429L)
    prior_samples <- as.matrix(bt_structured_rng(design, fit$model$priors, 45000L))
    prior_draws <- cbind(prior_samples[, design$ids[design$terms == "Month"]] %*% t(design$contrasts$Month),
                         prior_samples[, design$ids[design$terms == "Wind"]])
    colnames(prior_draws) <- colnames(draws)
    reference <- stan_intervals(file.path(results, paste0("comparison-", name, ".txt")))
    intervals[[name]] <- compare_shrinkage(name, draws, prior_draws, reference)
    if (family == "horseshoe") {
      differences[[coding]] <- draws[, "Jul"] - draws[, "May"]
      if (coding == "meandif") {
        expected <- bt_formula_at(fit, data.frame(Month = months, Wind = 0))
        colnames(expected) <- months
        compare_predictions(expected, file.path(results, "ozone-at-average-wind.txt"))
        p <- mean(differences[[coding]] > 0)
        stan <- read.table(file.path(results, "july-versus-may-comparison.txt"), header = TRUE)
        print(data.frame(BayesTools_BF = p / (1 - p), RStan_BF = stan$RStan_BF))
        stopifnot(abs(p - stan$RStan_BF / (1 + stan$RStan_BF)) < .02)
      }
    }
  }
  compare_evidence(logml, file.path(results, paste0("model-comparison-", coding, ".txt")))
}
july_may <- stan_intervals(file.path(results, "july-may-by-coding.txt"))
print(cbind(BayesTools = vapply(differences, mean, numeric(1)), RStan = july_may[,1L]))
stopifnot(max(abs(vapply(differences, mean, numeric(1)) - july_may[,1L])) < .035)
ozone_intervals <- do.call(rbind, intervals)
if (interactive()) plot_shrinkage(ozone_intervals)
