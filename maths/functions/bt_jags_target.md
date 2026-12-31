<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Observed log likelihood at physical parameters

Builds a reusable score for [`bt_bridge()`](bt_bridge.md). The internal
`.jags_physical_target()` uses the observation graph of a product-space model.

| | |
| --- | --- |
| Function | `bt_jags_target()` in [R/jags-target.R](../../R/jags-target.R) |
| Refers to | [`bt_bridge()`](bt_bridge.md) |
| Referred to by | [`Likelihood::evaluate()`](Likelihood__evaluate.md) |
| Name also occurs in | `bt_bridge()`, `src/jags-target.cpp` |

## Model and estimand of the likelihood of the observed graph

For each supplied physical parameter row $`\theta`$, let $`O`$
be the fully observed stochastic nodes and $`p_v`$ the normalized
conditional law of node $`v`$. The target is

```math
\ell(\theta)=\sum_{v\in O}\log p_v(y_v\mid\mathrm{pa}_v(\theta,y)).
```

This conditions on the supplied coordinates, including stochastic
auxiliaries. It includes the constants of any auxiliary observations.

## Derivation

1. Collect each source once. `fixed` holds point values and `free`
   the remaining inputs. Aliases agree with their owner. In physical
   replay only a point common to both branches can stay fixed for a
   gated input. The supplied values already select physical parameters.
2. `bt_jags_target()` rejects gates and mixtures and checks declared
   bounds. Product-space replay imposes no branch bounds on finite
   free inputs. Both require fully observed likelihood nodes and
   a binding for every unobserved stochastic node.
3. `.target_values()` orders columns by `recipe$free`. `.open_target()`
   binds these to `nodes` in a private graph initialized from a fitted
   row. For transformed priors use the replay graph with the original
   predictor and observations.
4. For each row the native evaluator refreshes deterministic parents
   and adds each observed node's full log density once. This follows
   by factoring the joint density and removing all input factors.
   A multivariate observation contributes one joint term.

## What must not change

No prior, input-node density, selector probability or coordinate
Jacobian enters this score. The bridge handles those separately.
Keep all normalization constants of the observation model.

## Decisions

None recorded

## Checks

`tests/testthat/test-jags-target.R`, `tests/testthat/test-product-space-bridge.R`
