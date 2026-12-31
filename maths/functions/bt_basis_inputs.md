<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Original units with slope multipliers

Recover coefficients for unscaled predictors while retaining each
slope's declared units.

| | |
| --- | --- |
| Function | `bt_basis_inputs()` in [R/regression.R](../../R/regression.R) |
| Refers to | [`bt_basis()`](bt_basis.md), [`bt_contributions()`](bt_contributions.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the original coefficient inputs

For one draw let $`b`$ be the raw coefficients, $`D`$ the diagonal
matrix of their multipliers and $`X`$ the fitted design. With original
design $`X_0`$, seek inputs $`a`$ such that
$`X_0 D_0 a=XDb`$, where $`D_0`$ keeps the slope multipliers and
uses one for an induced constant.

## Derivation

**Step 1.** [`bt_basis()`](bt_basis.md) gives `basis` $`M`$ with $`X=X_0 M`$.
Form `effective` by [`bt_contributions()`](bt_contributions.md) and start `result` at
$`MDb`$. This supplies all rows without a multiplier.

**Step 2.** On a modified row $`j`$, all incoming terms must share its
declared multiplier. Factor it out before evaluation.

```math
(MDb)_j=m_j\sum_k M_{jk}b_k,\qquad a_j=\sum_k M_{jk}b_k.
```

For example, $`m b(x-c)/s`$ gives slope input $`b/s`$ and
intercept shift $`-m b c/s`$.

## What must not change

Use `raw` for the factored sum even at $`m_j=0`$. Equality of two
sampled values does not establish a shared multiplier.

## Decisions

None recorded

## Checks

`maths/checks/regression-inputs.wl` and `tests/testthat/test-joint-design.R`
