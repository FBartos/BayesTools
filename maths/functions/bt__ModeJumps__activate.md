<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Active coordinates in a cell

Partition the free parameters for one setting of the switches.

| | |
| --- | --- |
| Function | `bt::ModeJumps::activate()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | [`bt::ModeJumps::proposal()`](bt__ModeJumps__proposal.md) |
| Referred to by | none |
| Name also occurs in | `src/mode-jumps.cpp` |

## Model and estimand of active coordinates in a cell

A cell is a joint branch and inclusion state `state`. At that state the
conditional prior of every omitted parameter integrates to one and its value
is absent from the likelihood.

## Derivation

1. Read the switches by `state_of()`. Keep a coordinate when it has no owner
   or the owner's level is active.
2. Number its unbounded entries consecutively. Put the entries with one
   finite bound in `half` and the remainder in `rest` for
   [`ModeJumps::proposal()`](bt__ModeJumps__proposal.md).

## What must not change

Count a simplex of length k as k minus one entries. The owner is a switch
index, independent of the order of graph values.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R`
