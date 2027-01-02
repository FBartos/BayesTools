<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inverse variance tree and its Jacobian

Recover the original parameters and their volume element from component
variances.

| | |
| --- | --- |
| Function | `bt::tree_position()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | none |
| Referred to by | [`bt::ComponentSampler::update()`](bt__ComponentSampler__update.md), [`bt::EffectMoves::pair_prior()`](bt__EffectMoves__pair_prior.md), [`bt::EffectMoves::redraw()`](bt__EffectMoves__redraw.md), [`bt::EffectMoves::rescale()`](bt__EffectMoves__rescale.md) |
| Name also occurs in | `src/effect-moves.cpp` |

## Model and estimand of inverse variance tree and its Jacobian

For leaf variances `v` with total $`T`$, return the root SD and each
first-child share in `x`. Let $`A_s`$ be the sum of variances below split
$`s`$.

## Derivation

1. Set `x[0]` to $`\sqrt{T}`$. Find `first` and `all` by the signs of each
   column of `paths` and divide.
2. The map from child variances $`a,b`$ to $`(a+b,a/(a+b))`$ has absolute
   determinant $`1/(a+b)`$. The last square root contributes $`1/(2\sqrt T)`$.
3. Drop the common factor one half. Return $`-\log(T)/2-\sum_s\log A_s`$. A
   log variance change additionally contributes its own log derivative.

## What must not change

The share floor only disables this change of coordinates outside its working
region. The original updates must retain the full support.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
