<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Variance transfer between different groupings

Integrate common directions of two included blocks.

| | |
| --- | --- |
| Function | `bt::EffectMoves::transfer()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::EffectMoves::pair_prior()`](bt__EffectMoves__pair_prior.md) |
| Referred to by | [`bt::EffectMoves::update()`](bt__EffectMoves__update.md) |
| Name also occurs in | `src/effect-moves.cpp` |

## Model and estimand of variance transfer between different groupings

Write the scaled innovations as $`a,c`$. Their likelihood is invariant to
$`a+Ud,c-Vd`$, where `left` and `right` have orthogonal columns with
squared norms one and `size` respectively. Both effects must be active.

## Derivation

1. At precisions $`r,t`$, expand the independent normal quadratics along a
   shift. With `p` equal to $`U^\top a`$ and `q` equal to $`V^\top c`$,
   obtain `precision` $`H_i=r+t\,\mathrm{size}_i`$ and `linear` $`l_i=t q_i-r p_i`$.
2. Add the scaled normal log densities and $`\sum_i(l_i^2/H_i-\log H_i)/2`$
   from integrating out each shift to [`EffectMoves::pair_prior()`](bt__EffectMoves__pair_prior.md). Slice both
   log variances.
3. Draw independent $`d_i\sim N(l_i/H_i,1/H_i)`$, add and subtract the
   corresponding shifts and divide each block by its new SD.

## What must not change

The dimension terms in the scaled normal densities depend on both group
counts. The two shift signs are opposite.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
