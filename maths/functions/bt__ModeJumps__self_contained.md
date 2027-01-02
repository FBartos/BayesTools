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
   nodes. Allow only switches as sampled parents of the switches and
   coordinate priors.
2. Add the coordinates and declared unit normals. Check every stochastic
   child is fixed with all sources in this set.
3. Construction separately checks that one-sided priors have fixed parents.
   Use the other samplers when one of these conditions fails.
4. The levels of a switch, the bounds of a prior and the location of an
   unbounded normal, t, logistic or Laplace prior are read once for all chains.
   `build()` stops if one of them depends on a switch. Beside clusters it also
   stops if the probabilities of a switch do.

## What must not change

An omitted sampled parent could change a fitted proposal between chains. The
caller must guarantee likelihood invariance for inactive coordinates.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R`
