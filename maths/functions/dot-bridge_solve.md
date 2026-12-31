<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Report a bridge root and its relative error

Passes held-out and proposal scores to [`solve_bridge_core()`](bt__solve_bridge_core.md) for one repetition.

| | |
| --- | --- |
| Function | `.bridge_solve()` in [R/bridge-root.R](../../R/bridge-root.R) |
| Refers to | [`bt::solve_bridge_core()`](bt__solve_bridge_core.md) |
| Referred to by | [`.bridge_estimate()`](dot-bridge_estimate.md), [`.bridge_scores()`](dot-bridge_scores.md), [`bt::solve_bridge_core()`](bt__solve_bridge_core.md), [`bt_bridge_error_measures()`](bt_bridge_error_measures.md) |
| Name also occurs in | `.bridge_estimate()`, `.bridge_product_estimate()` |

## Model and estimand of relative evidence error

For a model with marginal likelihood $`Z=\int p(y\mid x)\pi(x)\,dx`$,
the normal bridge reports $`\mathrm{SD}(\widehat Z)/Z`$ to first order,
conditional on the trained proposal.

## Derivation

1. The native solver returns `mcse_logml` for $`\log\widehat Z`$.
   Since $`d\log Z/dZ=1/Z`$, use this error as `cv` and multiply
   by 100 for `percentage`. Warp-III exposes only the log error of these three.
2. `.bridge_balance()` expresses one logistic mean, normalized scores,
   mean transition and log slope in R. `.bridge_uncertainty()` combines
   the two normalized score variances as in [`solve_bridge_core()`](bt__solve_bridge_core.md) for
   samples of at least two rows each.

## What must not change

A missing overlap gives no estimate. A failed sampling check can leave a
converged root that comparisons must reject.

## Decisions

None recorded

## Checks

* `tests/testthat/test-bridge-native.R`
* `tests/testthat/test-maths-evidence.R`
