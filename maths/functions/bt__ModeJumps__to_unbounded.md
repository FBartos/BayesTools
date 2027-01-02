<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Unbounded coordinates of active parameters

Transform from graph values to the space of the fitted normal.

| | |
| --- | --- |
| Function | `bt::ModeJumps::to_unbounded()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | [`bt::ModeJumps::jacobian()`](bt__ModeJumps__jacobian.md) |
| Referred to by | none |
| Name also occurs in | `src/mode-jumps.cpp` |

## Model and estimand of unbounded coordinates of active parameters

Given the cell, `u` is an unconstrained chart of its active values `x`. For
scalar bounds $`a,b`$, a single bound gives a log distance and two bounds
give log odds. A simplex uses its last entry as the reference.

## Derivation

1. Keep real values. Use $`\log(x-a)`$, $`\log(b-x)`$ or
   $`\log((x-a)/(b-x))`$ for the three bounded cases.
2. On the simplex take $`u_i=\log(x_i/x_k)`$ for $`i<k`$.
   `ModeJumps::to_values()` appends zero and normalizes exponentials. Its
   scalar inverses use signed exponentials or $`x=a+(b-a)/(1+\exp(-u))`$.
3. Use [`ModeJumps::jacobian()`](bt__ModeJumps__jacobian.md) to express the target in this chart.

## What must not change

An unrepresentable chart leaves the current state intact. Do not shift the
support or move an endpoint into the interior.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
