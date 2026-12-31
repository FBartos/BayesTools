<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Structural atoms of a budget

Classifies gate configurations for the quantities reported by [`bt_r2_law()`](bt_r2_law.md).

| | |
| --- | --- |
| Function | `bt_r2_atoms()` in [R/r2-budget.R](../../R/r2-budget.R) |
| Refers to | [`bt_r2_budget()`](bt_r2_budget.md), [`bt_r2_law()`](bt_r2_law.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of point masses given the gates

Given the gates of [`bt_r2_budget()`](bt_r2_budget.md), determine whether the selected
quantity is supported on points. Closure or a total or share fixed
at zero gives a point at zero. With a fixed
total, fixed fractions can also give nonzero points. A scalar exact
coefficient with fixed magnitude has two possible signs.

## Derivation

1. `bt_r2_states()` identifies closed selections. The code does not
   check for fixed zero multipliers, so it can miss these atoms when
   another factor varies. For positive multipliers,
   an active continuous total, varying extra share or continuous
   direction leaves a continuous component. For a contrast across
   terms require atomic contributions from each.
2. For each distinct pattern `fraction` computes the selected fraction
   $`a_u`$ within each unit. A partial continuous split or a proper
   subset of competing random blocks can vary. Whole halves with a
   point split contribute their declared fractions.
3. A linear combination $`\sum_u a_u\phi_u`$ of Dirichlet shares is
   constant exactly when all $`a_u`$ agree, by taking limits at the
   simplex vertices. Under redistribution restrict to open units and
   their open children. Under removal also check the retained fraction
   for a realized ratio since it enters the denominator.

## What must not change

Use the declared supports and gate pattern, never repeated numerical
values. Fixed magnitude permits a random sign.

## Decisions

None recorded

## Checks

* `tests/testthat/test-r2-budget.R`
