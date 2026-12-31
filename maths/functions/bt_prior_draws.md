<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint prior draws with stratified scalar coordinates

Supplies gates and coordinates to [`bt_program_law()`](bt_program_law.md) and joint simulations.

| | |
| --- | --- |
| Function | `bt_prior_draws()` in [R/prior-draws.R](../../R/prior-draws.R) |
| Refers to | [`bt_program_law()`](bt_program_law.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`bt_program_law()`](bt_program_law.md), [`bt_structured_rng()`](bt_structured_rng.md) |
| Name also occurs in | `bt_program_law()`, `bt_total_budget_part()` |

## Model and estimand of the simulated prior

Draw a row with distribution $`P(G)\,P(dX\mid G)`$ from the
compiled model. Each gate selects its open or null prior. Include the
structural point indicator of each coordinate.

## Derivation

1. Draw independent Bernoulli gates with their inclusion probabilities.
   Replace joint blocks by `bt_gate_draws()` in sampler states, retaining
   the other gates even when their total closes.
2. Use `.structured_simulation()` for joint terms, preserving common
   scales and shares. For a scalar mixture draw its component by its
   weights within the open or closed rows.
3. For each scalar branch of size $`n`$, `.stratified_rng()` uses
   a uniform permutation $`\pi`$ and independent unit uniforms $`U_i`$
   to form $`X_i=F^{-1}((\pi(i)-U_i)/n)`$.
   Each row mixes all equal-probability strata uniformly, while the
   sample visits each once. For a point return its location and mark `points`.
4. `.budget_simulation()` draws the coordinates of [`bt_total_budget()`](bt_total_budget.md) jointly from
   the total, the share, its division and the directions. Divide the residual
   SD by the root of the unit variance of the same row.
5. Copy each owner's values and indicators to all its aliases.

## What must not change

Keep dependence within a row. Stratification also makes rows dependent.

## Decisions

None recorded

## Checks

* `tests/testthat/test-prior-draws.R`
