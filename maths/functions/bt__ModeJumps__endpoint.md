<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Target corrected for a conditional proposal

Evaluate the same endpoint function for the current and proposed states.

| | |
| --- | --- |
| Function | `bt::ModeJumps::endpoint()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | [`bt::ModeJumps::evaluate()`](bt__ModeJumps__evaluate.md), [`bt::ModeJumps::innovation_proposal()`](bt__ModeJumps__innovation_proposal.md) |
| Referred to by | [`bt::ModeJumps::evaluate()`](bt__ModeJumps__evaluate.md), [`bt::ModeJumps::update()`](bt__ModeJumps__update.md) |
| Name also occurs in | `bt_column_spec()`, `inst/include/BayesTools_api.h`, `src/bt_allocation_conv.h`, `src/budget_sweep.h`, `src/mode-jumps.cpp`, `src/samplers.cpp` |

## Model and estimand of target corrected for a conditional proposal

For cell $`c`$, global coordinates $`u`$ and innovations $`z`$, the
sampling value is the log posterior density in these coordinates minus
$`\log h(z\mid c,u)`$ up to a common constant.

## Derivation

1. `ModeJumps::innovations()` installs the endpoint and adds the log
   innovation prior to the negative log density from
   [`ModeJumps::innovation_proposal()`](bt__ModeJumps__innovation_proposal.md). Omit both terms without innovations.
2. Add [`ModeJumps::evaluate()`](bt__ModeJumps__evaluate.md) at that graph value. Only preparation
   substitutes a Gaussian height at the center.
3. Refuse an unavailable endpoint. Restore the current state immediately if
   its reverse construction failed. The caller restores a rejected draw.

## What must not change

Do not use the preparation approximation for acceptance. Each endpoint needs
its own conditional law.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R`
