<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior coordinates and factor cells of a structured term

Extracts aligned rows for one location or scale term.

| | |
| --- | --- |
| Function | `bt_structured_draws()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Uses | `.design_wide()`, `.require_fit()`, `.structured_sd()`, `.structured_stop()`, `bt_project()`, `bt_sample_info()`, [`bt_samples()`](bt_samples.md) |
| Used by | none |

## Model and estimand of structured term draws

For each posterior row, optionally conditional on the term gate $`D=1`$,
return its coefficients, cell effects, gated totals, allocations or
alternative conditional SDs. A factor cell is the term contribution per
selected numeric coordinate, before applying other terms or multipliers.

## Derivation

**Step 1.** For factor levels $`\ell`$, multi-column indices $`q`$ and design
positions $`r_{ja}`$, form the contrast and project the fitted vector:

```math
W_{(\ell,q),j}=\prod_{a\in F} C_a[\ell_a,r_{ja}]\prod_{a\in M}1[q_a=r_{ja}],\qquad f=W\beta.
```

`axes` lists factors $`F`$ and `wide` lists numeric axes $`M`$.
`bt_project()` preserves cancellation. Without factors read the coordinates.

**Step 2.** Read the stored totals and random shares, repeating fixed shares for each row.
For regularized units `.structured_sd()` gives $`s`$ from the scale
monitors. The reported alternative SD is $`Ds`$.

## What must not change

Condition on inclusion through the event. A closed gate leaves fractions
defined even though its ordered coefficients vanish.

## Decisions

None recorded

## Checks

`tests/testthat/test-design-transforms.R` and `tests/testthat/test-joint-design.R`.
