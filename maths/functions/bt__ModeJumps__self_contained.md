<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Closure of a jump proposal

Check the graph before fitting a common proposal for the chains.

| | |
| --- | --- |
| Function | `bt::ModeJumps::self_contained()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/mode-jumps.cpp` |

## Model and estimand of closure of a jump proposal

Given the switches, each active prior must factor independently. The
likelihood must be determined by the declared coordinates, any cluster
innovations and fixed values. Only active parameters can affect it.

## Derivation

1. `sources()` follows deterministic parents to the first nonfixed stochastic
   nodes. Every switch needs a fixed prior, so that its levels are the same in
   all chains. Allow only switches as sampled parents of coordinate priors.
2. Add the coordinates and declared unit normals. Check every stochastic
   child is fixed with all sources in this set.
3. Construction separately checks that one-sided priors have fixed parents and
   that no switch enters a location or a bound. The start of a fit is then the
   same in all states, and every state has the same transformation. A switch
   may enter the shape of a prior. Use the other samplers when one of these
   conditions fails.

## What must not change

An omitted sampled parent could change a fitted proposal between chains. The
caller must guarantee likelihood invariance for inactive coordinates.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R`
