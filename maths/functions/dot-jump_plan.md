<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Parameters of a model jump

Bind switch ownership before resolving the graph nodes.

| | |
| --- | --- |
| Function | `.jump_plan()` in [R/sampler-program.R](../../R/sampler-program.R) |
| Refers to | [`bt::ModeJumps::update()`](bt__ModeJumps__update.md) |
| Referred to by | none |
| Name also occurs in | `bt_sampler_program()` |

## Model and estimand of parameters of a model jump

Each switch setting determines the active coordinates of a product of priors
times the observation likelihood. Optional independent standard normal
innovations have their own conditional proposal.

## Derivation

1. Read the declared nodes and separate any cluster innovations. Match each
   gated coordinate to its switch and active levels.
2. Keep vectors with a declared sampler. Omit jumps requiring a draw from an
   improper one-sided prior.
3. Supply the switch order, widths and active sets to [`ModeJumps::update()`](bt__ModeJumps__update.md). The
   graph supplies the target at both endpoints.

## What must not change

Inactive coordinates must leave the likelihood unchanged. Include every study
innovation once, outside the global chart.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R`
