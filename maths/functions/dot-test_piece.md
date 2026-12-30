<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence for a constraint against the encompassing model

Supplies the scores compared by [`bt_hypothesis()`](bt_hypothesis.md).

| | |
| --- | --- |
| Function | `.test_piece()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.region_expression()`](dot-region_expression.md), [`bt_density_ratio()`](bt_density_ratio.md), [`bt_hypothesis()`](bt_hypothesis.md) |
| Referred to by | [`.region_expression()`](dot-region_expression.md), [`.test_partition()`](dot-test_partition.md), [`bt_hypothesis()`](bt_hypothesis.md), [`bt_on_bounds()`](bt_on_bounds.md) |
| Name also occurs in | `.region_expression()`, `bt_hypothesis()` |

## Model and estimand of the encompassing score

Use the provider's prior and likelihood under one inclusion event.
For constraint $`A`$, target $`s_A=\log[p(y\mid A)/p(y)]`$.
A positive-mass restriction uses the normalized prior on $`A`$.
A continuous point fixes the contrast and retains the conditional
nuisance prior.

## Derivation

**Step 1.** Move `target`'s offset to the bounds. For a difference
$`w^\top X+b`$ compare $`w^\top X`$ to $`-b`$. Preserve
`raw_range` and `raw_inclusive`. Divide weights by the largest
absolute weight signed like the first nonzero named weight (`pivot`)
to compare directions. Reverse endpoints for negative pivots.

**Step 2.** For a region or atom, integration of the restricted likelihood gives

```math
p(y\mid A)=\frac{\int_A p(y\mid x)\,dP(x)}{P(A)}=p(y)\frac{P(A\mid y)}{P(A)}.
```

Sum prior cells selected by the operators for `p`. `.in_region()`
tests both raw endpoints, aligning only marked posterior atoms.
Use the mean retained indicator for `q` and `log(q) - log(p)`
for `score`. [`.region_expression()`](dot-region_expression.md) combines logical leaves.

**Step 3.** A point with an indicator uses the same mass rule. Otherwise the
density ratio of [`bt_density_ratio()`](bt_density_ratio.md) gives the score on the log
scale. Negate the provider's `log_bf` against the point. The
unconstrained score is zero.

## What must not change

Strict comparisons omit the endpoint. Positive point probability calls for a mass update.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis.R`
* `tests/testthat/test-maths-t8.R`
