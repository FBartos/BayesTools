<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Toggle of an effect beside an included block

Propose one gate change and transport the shared part of its effects.

| | |
| --- | --- |
| Function | `bt::EffectMoves::replace()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::EffectMoves::remainder()`](bt__EffectMoves__remainder.md) |
| Referred to by | [`bt::EffectMoves::update()`](bt__EffectMoves__update.md) |
| Name also occurs in | `.column_axes()`, `.complete_designs()`, `.design_shift()`, `.linear_limits()`, `.ordered_share_rows()`, `bt_design()`, `bt_effect_probability()`, `bt_gaussian_ordinate()`, `bt_program_law()`, `inst/include/BayesTools_windows_math.h`, `src/effect-moves.cpp`, `src/reduced-sampler.cpp`, `src/row_families.h`, `src/row_updates.h` |

## Model and estimand of toggle of an effect beside an included block

Block `A` remains active and `B` changes inclusion. In scaled innovation
coordinates the model with both effects has $`a=a_0+sLd`$ and
$`c=c_\perp-sRd`$. The sign `sign` is $`s`$, and `without` is $`a_0`$.
The target includes the actual observed likelihood.

## Derivation

1. Shift both log variances by the signed log fraction of A. This preserves
   the difference and has unit determinant. On closing, recover
   $`d_i=-s(R^\top c)_i/\|R_i\|^2`$ and install the model without B.
2. Always read the working residuals there. Draw or score $`c_\perp`$ by
   [`EffectMoves::remainder()`](bt__EffectMoves__remainder.md). In the open state each independent shift has
   precision $`\|L_i\|^2/v_A+\|R_i\|^2/v_B`$ and mean $`-s(L^\top a_0)_i/(v_A\,\mathrm{precision}_i)`$ by completing the two prior squares.
3. The volume from shifts to B contributes $`\sum_i\log\|R_i\|`$. Add gate
   log odds and the open minus closed scaled normal log priors. Subtract the
   joint log proposal of shifts and remainder. This is `change` for opening
   and its negative for closing.
4. Add the proposed minus old pair log prior and full log likelihood. Accept
   by this log ratio or restore `old`. A closed innovation is redrawn from
   its prior, which cancels.

## What must not change

The working model is read without B in both directions. Preserve the shift
Jacobian even when the groups have unequal sizes.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
