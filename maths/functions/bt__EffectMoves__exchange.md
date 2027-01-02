<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Exchange of effects on the same groups

Move two variances and gates conditional on the sum of the effects.

| | |
| --- | --- |
| Function | `bt::EffectMoves::exchange()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::EffectMoves::pair_prior()`](bt__EffectMoves__pair_prior.md) |
| Referred to by | [`bt::EffectMoves::update()`](bt__EffectMoves__update.md) |
| Name also occurs in | `.sampler_components()`, `bt_sampler_program()`, `inst/include/BayesTools_api.h`, `src/bt_sampler_plan.h`, `src/effect-moves.cpp`, `src/jags-console.cpp`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of exchange of effects on the same groups

After orthogonal projection the two independent standard normals
$`a_i,c_i`$ contribute `s` $`s_i=r a_i+t_i c_i`$, with the first included
SD $`r`$ and the second multiplied by `size` to give $`t_i`$. Hence
$`s_i\sim N(0,D_i)`$ for $`D_i=r^2+t_i^2`$. Inside `density`, `r` and
`t` denote the two included variances before the second is multiplied
by the square of `size`.

## Derivation

**Step 1.** Add gate log odds and $`-\sum_i(\log D_i+s_i^2/D_i)/2`$ to
[`EffectMoves::pair_prior()`](bt__EffectMoves__pair_prior.md). Slice the variances at fixed gates.

**Step 2.** Choose uniformly among other admissible nonempty gate settings. A swap
exchanges log variances. A single toggle shifts both by the old minus new
log included fraction, preserving their difference. The inverse uses the
opposite shift. Both absolute determinants are one and the available
counts agree.

**Step 3.** Accept by the difference of these log densities. Given the retained sum
draw $`e_i\sim N(0,1/D_i)`$ and set

```math
a_i=r s_i/D_i+t_i e_i,\qquad c_i=t_i s_i/D_i-r e_i.
```

**Step 4.** Rotate both vectors back. An inactive side has its prior.

## What must not change

The fixed sum must still reproduce the same predictor. Hold gates reserved
for readout.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
