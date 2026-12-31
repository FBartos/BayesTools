<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior gate states of a contrast

Selects the population used by the prior laws and support calculations.

| | |
| --- | --- |
| Function | `.linear_states()` in [R/linear.R](../../R/linear.R) |
| Refers to | [`.gate_log_mass()`](dot-gate_log_mass.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`bt_continuous_support()`](bt_continuous_support.md), [`bt_linear_density()`](bt_linear_density.md), [`bt_linear_law()`](bt_linear_law.md), [`bt_linear_probability()`](bt_linear_probability.md) |
| Name also occurs in | `bt_continuous_support()`, `bt_linear_density()`, `bt_linear_law()`, `bt_linear_partition()`, `bt_linear_probability()` |

## Model and estimand of inclusion after cancellation

Let $`G`$ have the model's joint gate prior. The target is its law
given inclusion of at least one requested group. By default these are the
groups contributing to $`T=\sum_j w_j X_j`$ after cancellation.

## Derivation

1. `.fold_aliases()` adds the weights of each source. Drop zero sums.
   `.event_groups()` uses `event` if supplied. Otherwise `.linear_contributors()`
   keeps variable terms and gated points. An ungated constant only shifts the sum.
2. Enumerate at most 14 gates, including event-only gates when
   conditioning. Ungated groups are always open. Let $`E(g)`$ be the
   union of the openings in `opens`, or the whole space if none remain
   or `conditional` is false.
   A closed total of [`bt_total_budget()`](bt_total_budget.md) closes its terms, whose states are then
   alike and pooled. A term of it without a gate opens with the total
   (`.deciding_gates()`). With `range`, add the gates of its other terms, which
   change the range of a coordinate if the total has a positive lower bound.
3. Exponentiate the marginal log masses from [`.gate_log_mass()`](dot-gate_log_mass.md) and normalize.
   $`\mathrm{probability}_g=\frac{P(G=g)1_{E(g)}}{\sum_h P(G=h)1_{E(h)}}`$.

## What must not change

Count shared gates once. A specified event may include groups outside the sum.

## Decisions

None recorded

## Checks

* `tests/testthat/test-term-identity.R`
* `tests/testthat/test-gate-prior.R`
* `tests/testthat/test-projection.R`
