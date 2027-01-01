<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Declaration of the joint location proposal

Resolves gate and innovation coordinates against the compiled graph.

| | |
| --- | --- |
| Function | `.joint_gate_plan()` in [R/sampler-program.R](../../R/sampler-program.R) |
| Refers to | [`bt::JointGates::propose()`](bt__JointGates__propose.md) |
| Referred to by | none |
| Name also occurs in | `bt_sampler_program()` |

## Model and estimand of the joint gate declaration

Each fitted location column has an independent zero-centred normal
slab and a fair switch to zero. Sampled intercepts have standard normal
innovations. The observation design is the fitted matrix.

## Derivation

1. Check that the `p` design identifiers and the `p` groups align with
   distinct raw coefficient sites and switches.
2. Match the retained rows and append the innovation sites after the raw
   coefficients and gates. Store `X` by column for [`JointGates::propose()`](bt__JointGates__propose.md).

## What must not change

The same raw nodes and fitted design must enter both directions.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-gates.R` and `maths/checks/joint-gates.py`.
