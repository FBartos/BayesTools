<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Invariance of priors on centered factor coordinates

`.check_basis_invariance()` screens term declarations in `bt_expand_priors()`.

| | |
| --- | --- |
| Function | `.basis_invariant()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | [`bt_regression()`](bt_regression.md) |
| Referred to by | none |
| Name also occurs in | `.check_basis_invariance()` |

## Model and estimand of basis invariance

Exchangeability means that permuting levels preserves the law of the
effects $`B\beta`$. For a centered basis $`B`$, the package uses a
stronger sufficient condition, invariance under every orthogonal change
$`B\mapsto BQ`$. A lone binary factor may have a directional prior.

## Derivation

1. In one dimension the only change is a sign. `.symmetric_law()` reflects
   locations and support endpoints and compares summed mixture weights by
   component key. Mirrored components can therefore balance.
2. In higher dimensions $`\|Q\beta\|^2=\|\beta\|^2`$ and
   $`|\det Q|=1`$. An isotropic normal, a common scale mixture, zero
   point mass and constant measure are invariant. Independent copies of
   a nondegenerate scalar law require a centered normal for full rotational
   symmetry (Maxwell's characterization).
3. `two_levels` reduces the test to sign symmetry when all centered axes
   are binary. Joint centered laws share the rotation. An ordered law
   imposes an orientation.

## What must not change

Independent component choices per coordinate do not give a common scale.
`bt_expand_priors()` checks scalar term assignments. Direct expansion in
[`bt_regression()`](bt_regression.md) checks only laws with a declared contrast. Conditional
laws of variance budgets follow their own contrast rules.

## Decisions

`2026-10-31-centered-contrasts-have-a-fixed-basis`

## Checks

`tests/testthat/test-structured-laws.R`.
