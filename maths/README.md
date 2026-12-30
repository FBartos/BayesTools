<!-- Generated from the code by maths-pages.R. -->
# Models, estimands and derivations of doc-b5

The text of each page stands above its function in the code. Edit it there.

## R/gaussian.R

| Function | Computes |
| --- | --- |
| [`bt_gaussian()`](functions/bt_gaussian.md) | Reduction of Gaussian observations |
| [`bt_latent_gaussian()`](functions/bt_latent_gaussian.md) | Conditional Gaussian likelihoods for non-Gaussian observations |
| [`bt_gaussian_loglik()`](functions/bt_gaussian_loglik.md) | Normalized Gaussian log likelihood |
| [`bt_gaussian_effects()`](functions/bt_gaussian_effects.md) | Joint conditional draws of Gaussian innovations |
| [`bt_shape_ordinate()`](functions/bt_shape_ordinate.md) | Posterior ordinate of the likelihood shape |
| [`.hermite_rule()`](functions/hermite_rule.md) | Standard normal quadrature |
| [`bt_group_loglik()`](functions/bt_group_loglik.md) | Marginal log likelihood of a whole group |

## src/gaussian-nodes.cpp

| Function | Computes |
| --- | --- |
| [`Gram::evaluate()`](functions/Gram__evaluate.md) | Normal coordinates of an active g prior |
| [`LatentSampler::update()`](functions/LatentSampler__update.md) | Update of the latent rows and their shape |
| [`BetaLogit::randomSample()`](functions/BetaLogit__randomSample.md) | Draw on the logit scale of a beta law |
| [`bt_gaussian_conditional()`](functions/bt_gaussian_conditional.md) | Conditional coefficient contrasts and configuration weights |

## src/gaussian_reduced.h

| Function | Computes |
| --- | --- |
| [`reduce()`](functions/reduce.md) | Integration of the Gaussian group effects |
| [`quadratic()`](functions/quadratic.md) | Gaussian information in coefficient coordinates |
