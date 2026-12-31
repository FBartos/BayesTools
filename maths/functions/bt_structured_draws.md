<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior coordinates and factor cells of a structured term

Extracts aligned rows for one location or scale term.

| | |
| --- | --- |
| Function | `bt_structured_draws()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | [`bt_project()`](bt_project.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of structured term draws

For each posterior row, optionally conditional on the term gate $`D=1`$,
return its coefficients, cell effects, gated totals, allocations or
alternative conditional SDs. Cells use unshifted contrasts per numeric
coordinate. To obtain the predictor contribution, apply the formula
multipliers and subtract the column shifts times the effective coefficients.

## Derivation

**Step 1.** For factor levels $`\ell`$, multi-column indices $`q`$ and design
positions $`r_{ja}`$, form the contrast and project the fitted vector:

```math
W_{(\ell,q),j}=\prod_{a\in F} C_a[\ell_a,r_{ja}]\prod_{a\in M}1[q_a=r_{ja}],\qquad f=W\beta.
```

`axes` lists factors $`F`$ and `wide` lists numeric axes $`M`$.
[`bt_project()`](bt_project.md) evaluates the contrast. Splitting a joined term label can
miss a prefixed factor and return increments instead of level effects.

**Step 2.** Read the stored totals and random shares, repeating fixed shares for each row.
For ridge, lasso or horseshoe alternatives, `.structured_sd()` gives
$`s`$ from the scale monitors. Report $`s`$ on inclusion and $`Ds`$
unconditionally. With only a regularized null, no alternative SD exists
and extraction fails while naming an empty matrix.

## What must not change

Condition on inclusion through the event. A closed gate leaves fractions
defined even though its ordered coefficients vanish.

## Decisions

None recorded

## Checks

`tests/testthat/test-design-transforms.R` and `tests/testthat/test-joint-design.R`.
