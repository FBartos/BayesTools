<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sweep of joint random effect moves

Compose the available conditional and Metropolis updates after the primary
sweep.

| | |
| --- | --- |
| Function | `bt::EffectMoves::update()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::EffectMoves::covariance()`](bt__EffectMoves__covariance.md), [`bt::EffectMoves::exchange()`](bt__EffectMoves__exchange.md), [`bt::EffectMoves::redraw()`](bt__EffectMoves__redraw.md), [`bt::EffectMoves::replace()`](bt__EffectMoves__replace.md), [`bt::EffectMoves::rescale()`](bt__EffectMoves__rescale.md), [`bt::EffectMoves::trade()`](bt__EffectMoves__trade.md), [`bt::EffectMoves::transfer()`](bt__EffectMoves__transfer.md), [`bt::EffectMoves::translate()`](bt__EffectMoves__translate.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_ordinate()`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_average.h`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of sweep of joint random effect moves

The target is the joint graph posterior including every unit innovation,
inclusion gate and covariance parameter. Each additional kernel preserves
this distribution given the remaining coordinates.

## Derivation

1. For usable loadings apply [`EffectMoves::translate()`](bt__EffectMoves__translate.md),
   [`EffectMoves::rescale()`](bt__EffectMoves__rescale.md) and [`EffectMoves::covariance()`](bt__EffectMoves__covariance.md). Check the
   observed parents during early likelihood-invariant moves.
2. Rotate through pairs using [`EffectMoves::exchange()`](bt__EffectMoves__exchange.md) or
   [`EffectMoves::transfer()`](bt__EffectMoves__transfer.md). Schedule [`EffectMoves::replace()`](bt__EffectMoves__replace.md) and
   [`EffectMoves::trade()`](bt__EffectMoves__trade.md) separately since they evaluate the likelihood.
3. Apply [`EffectMoves::redraw()`](bt__EffectMoves__redraw.md) last. A fixed sequence of invariant updates
   is invariant, including identity steps for missing views.

## What must not change

Keep ordinary updates. Freeze widths after adaptation and keep scheduling
independent of the outcomes of proposed moves.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R`
