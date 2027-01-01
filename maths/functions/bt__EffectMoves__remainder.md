<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Proposal for directions outside a shared effect

Draw or score the orthogonal remainder for an inclusion change.

| | |
| --- | --- |
| Function | `bt::EffectMoves::remainder()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | none |
| Referred to by | [`bt::EffectMoves::replace()`](bt__EffectMoves__replace.md) |
| Name also occurs in | `bt_covariance()`, `bt_program()`, `src/bt_allocation_conv.h`, `src/bt_sampler_plan.h`, `src/effect-moves.cpp`, `src/gaussian_reduced.h`, `src/mode-jumps.cpp` |

## Model and estimand of proposal for directions outside a shared effect

Given the working residuals without the proposed block, `P` collects group
precisions and `E` weighted residual products. The proposal is the working
Gaussian posterior of the component orthogonal to the common shifts. Its
prior variance is $`v=\exp(\mathrm{log\_variance})`$.

## Derivation

1. With diagonal group factors $`f_h`$ the unconstrained normals have
   precision $`D_h=P_hf_h^2+1/v`$ and mean $`m_h=E_h f_h/D_h`$. For each
   set condition on $`l^\top c=0`$, where $`l`$ is `along`.
2. Subtract $`D^{-1}l(l^\top c)/(l^\top D^{-1}l)`$ from a fresh draw. To
   score, project the old value orthogonally. Divide by the density of the
   normalized projection at zero, adding
   $`[\log(\mathrm{spread}/\mathrm{square})+\mathrm{at}^2/\mathrm{spread}]/2`$
   with `spread` equal to $`l^\top D^{-1}l`$, `square` to $`l^\top l`$
   and `at` to $`l^\top m`$.
3. For a supplied orthonormal basis with effect matrix $`F`$, use
   $`CC^\top=F^\top\mathrm{diag}(P)F+I/v`$ and $`m=C^{-1}F^\top E`$. Draw
   or score `b` through $`C^\top b-m`$, including $`\log|\det C|`$.
   Restore the vector in the original basis.

## What must not change

Use the same subspace measure in both directions. Omit only the normal
constants that cancel against the additional prior coordinates.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
