<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of the residual SD in its own unit

| | |
| --- | --- |
| Function | `bt_total_budget_part()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | none |
| Name also occurs in | `.compile_model()` |

## Model and estimand of a residual SD with a unit variance

In [`bt_total_budget()`](bt_total_budget.md) with unit variance $`c(\psi)`$, return the prior of
$`h(\psi)\tau=h(\psi)T_*\sqrt{1-R^*}/\sqrt{c(\psi)}`$, where $`T_*`$ and $`R^*`$ are the
realized total and share of the open terms and $`h`$ an optional factor.

## Derivation

$`\psi`$ is independent of $`(T_*,R^*)`$. Given $`\psi`$ the SD is
$`T_*\sqrt{1-R^*}`$ times the constant $`h(\psi)/\sqrt{c(\psi)}`$. Average over
40,000 prior draws of $`\psi`$, whose multiples `.group_multiples()` pools.

## What must not change

Use the same draw of $`\psi`$ in $`h`$ and $`c`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-budget.R`
