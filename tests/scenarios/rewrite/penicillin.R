# Crossed intercepts, with the sample effects centered on the intercept.
library(BayesTools)
source("tests/scenarios/rewrite/helpers/two-intercepts.R", local = TRUE)
data("Penicillin", package = "lme4")
Penicillin$y <- as.numeric(scale(Penicillin$diameter))
ml <- lme4::lmer(y ~ 1 + (1 | plate) + (1 | sample), data = Penicillin, REML = FALSE)
groups <- list(plate = Penicillin$plate, sample = Penicillin$sample)
crossed <- list(
  independent = two_intercepts(Penicillin$y, groups, 2L, ml, FALSE, 2000L, 2L),
  allocation = two_intercepts(Penicillin$y, groups, 2L, ml, TRUE, 2000L, 3L))
compare_intercepts(crossed, ml, names(groups))
