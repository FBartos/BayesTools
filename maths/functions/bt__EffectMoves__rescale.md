<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Log variance at fixed realized effects

Move one leaf while keeping its contribution and all other variances fixed.

| | |
| --- | --- |
| Function | `bt::EffectMoves::rescale()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::tree_position()`](bt__tree_position.md) |
| Referred to by | [`bt::EffectMoves::update()`](bt__EffectMoves__update.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of log variance at fixed realized effects

Conditional on the realized visible effects, let `projected` be the
projection of all innovations onto their observed row spaces. Their total
dimension is `rank` and their squared norm is `length`.

## Derivation

**Step 1.** Apply each loading and lift the result from zero. For log variance
increment `step` $`t`$, scale only this projection by $`e^{-t/2}`$ to
leave the effect fixed.

**Step 2.** In addition to root and share log priors, [`tree_position()`](bt__tree_position.md) and the log
variance Jacobian $`t`$, include the innovation Jacobian and normal
kernel

```math
-\mathrm{rank}\,t/2-\mathrm{length}\,\exp(-t)/2.
```

**Step 3.** Slice from zero and add `change` times the original projection. Components
outside the observed subspace keep their values.

## What must not change

Use the observed rank even when some groups do not use every coefficient. The
data must see no changing parent.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
