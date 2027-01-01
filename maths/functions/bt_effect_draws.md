<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior draws of an applied contrast

Projects fitted draws in the effect units of [`bt_effect_probability()`](bt_effect_probability.md).

| | |
| --- | --- |
| Function | `bt_effect_draws()` in [R/prior-draws.R](../../R/prior-draws.R) |
| Refers to | [`bt_effect_probability()`](bt_effect_probability.md), [`bt_project()`](bt_project.md) |
| Referred to by | [`bt_effect_probability()`](bt_effect_probability.md) |
| Name also occurs in | none |

## Model and estimand of the posterior effect contrast

Given data $`y`$ and inclusion event $`E`$, take the joint
posterior of coordinates and multipliers. Project it to
$`T=\sum_j w_j m_j X_j`$ and retain structural atom membership.

## Derivation

1. [`bt_project()`](bt_project.md) selects rows using coefficient weights before scaling.
   A zero multiplier can therefore leave a gate in the default event
   that [`bt_effect_probability()`](bt_effect_probability.md) drops. Combine aliases, absorb numeric
   multipliers into `weights` and group the others by source.
2. If a multiplier $`S_k`$ also enters with weight $`d_k`$,
   collect that term inside the same product. In aligned row $`i`$ use
   $`T_i=A_i+\sum_k S_{ik}\left(d_k+\sum_{j\in J_k}w_j X_{ij}\right)`$.
   Here $`A_i`$ collects unmultiplied terms. Evaluate each bracket
   with [`bt_project()`](bt_project.md) and `own` before multiplying, allowing for
   rounding when fixed terms cancel.
3. A fixed multiplier gives a fixed product if zero or if the bracket
   is fixed. With a varying multiplier only a fixed zero bracket stays
   fixed. Intersect these masks with that of $`A_i`$ and subset by `event`.

## What must not change

Use the multiplier draw from the same row. A nonzero constant times a continuous multiplier moves.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-draws.R`
