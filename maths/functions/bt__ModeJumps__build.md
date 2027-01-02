<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Proposal probabilities of the cells

Set a common, fixed distribution over configurations of the switches.

| | |
| --- | --- |
| Function | `bt::ModeJumps::build()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | [`bt::ModeJumps::condition()`](bt__ModeJumps__condition.md), [`bt::ModeJumps::fit()`](bt__ModeJumps__fit.md) |
| Referred to by | none |
| Name also occurs in | `bt_bridge()`, `bt_original_design()`, `src/bt_allocation_conv.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp` |

## Model and estimand of proposal probabilities of the cells

Each state of the switches is a cell. On the set of usable approximations
with log integral estimates $`\ell_c`$, the proposal mass is proportional
to $`\exp(0.9(\ell_c-\max_k\ell_k))`$.

## Derivation

1. Count all cells. For unclustered binary gates controlling only real slabs,
   start with the gate open. Count every clustered state separately.
   Exceeding `max_cells` or `max_fits` leaves the jump idle.
2. Start a real coordinate at its prior location when the prior declares one,
   otherwise at zero, and an interval at its midpoint. If a switch enters a
   location or the bounds, install the switches of the cell before reading
   them and retain the same interval for both directions of the jump.
   These starts do not use the state of a chain. Fit each full cell with
   [`ModeJumps::fit()`](bt__ModeJumps__fit.md). Obtain reduced fits by
   [`ModeJumps::condition()`](bt__ModeJumps__condition.md) and try refitting the most heavily weighted ones.
   Restore the saved graph.
3. Drop unavailable approximations or those below the proposal weight cutoff.
   Save `log_weight`, `index_` and unnormalized `cumulative_` for exactly the
   same retained cells.

## What must not change

A cell outside the proposal keeps its ordinary updates, which then have to
reach it. A jump there is the identity in both directions, so no weight
threshold truncates the posterior.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R`
