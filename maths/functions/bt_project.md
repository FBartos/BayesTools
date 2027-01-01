<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Contrasts of common posterior rows

| | |
| --- | --- |
| Function | `bt_project()` in [R/model.R](../../R/model.R) |
| Refers to | [`.exact_dot_matrix()`](dot-exact_dot_matrix.md), [`.structured_projection()`](dot-structured_projection.md), [`bt_samples()`](bt_samples.md) |
| Referred to by | [`.exact_dot_matrix()`](dot-exact_dot_matrix.md), [`.structured_projection()`](dot-structured_projection.md), [`bt_effect_draws()`](bt_effect_draws.md), [`bt_structured_draws()`](bt_structured_draws.md), [`bt_test()`](bt_test.md) |
| Name also occurs in | `bt_effect_draws()`, `bt_structured_draws()`, `bt_test()` |

## Model and estimand of a fitted projection

Given joint coefficient draws $`\theta_r`$ and contrast rows $`w_j`$,
return the empirical law of $`T_{rj}=w_j^\top\theta_r`$ and its point
membership, optionally conditional on inclusion. Inclusion is the union
of the raw events for the resolved groups $`K_j`$.

```math
E_{rj}=\bigvee_{k\in K_j}(G_{rk}=1).
```

An ungated contributor or an empty group set selects all rows.

## Derivation

**Step 1.** `.fold_aliases()` sums weights by owner. By default use the groups
of nonzero sums from `.linear_contributors()`. For explicit `event`,
`.event_groups()` instead maps named aliases to their owners' groups.
Discard ungated groups containing only constants before the union.
Gated points count under either rule.

**Step 2.** Form `inclusion` by testing for a positive sum of the gate indicators.
Conditional contrasts must specify the same event. Keep the matching
rows together with [`bt_samples()`](bt_samples.md) and compute `values` as
$`\mathrm{raw}\,W^\top`$ with contrast matrix $`W`$.

**Step 3.** With point flags $`A_{rk}`$, a sum of independent scalar sources
within the branch is fixed exactly when

```math
\sum_k (1-A_{rk})\,\mathbf{1}\{W_{jk}\ne0\}=0.
```

Recompute these point values with [`.exact_dot_matrix()`](dot-exact_dot_matrix.md).
[`.structured_projection()`](dot-structured_projection.md) also resolves cancellations of ordered
increments with a shared allocation.

## What must not change

Keep the original row identities. Equal observed event masks cannot
establish equality of the conditioning events.

## Decisions

None recorded

## Checks

`tests/testthat/test-projection.R` and `tests/testthat/test-maths-regression.R`
