<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Trade of sampled and integrated variances

Move the variance allocation while keeping the standardized working residual
fixed.

| | |
| --- | --- |
| Function | `bt::EffectMoves::trade()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::EffectMoves::slice_pair()`](bt__EffectMoves__slice_pair.md) |
| Referred to by | [`bt::EffectMoves::update()`](bt__EffectMoves__update.md) |
| Name also occurs in | `src/effect-moves.cpp` |

## Model and estimand of trade of sampled and integrated variances

Given other blocks, the sampled component has realized effect
$`u_g=f_g\sqrt{v_1}z_g`$ with known factor $`f_g`$ and unit normal
$`z_g`$. The other component with variance $`v_2`$ is integrated in the
likelihood. The target uses the full fitted observation density.

## Derivation

**Step 1.** Read the working means with the sampled effects removed. For design `x`,
row precision $`p_i`$ and residual `base`, compute

```math
P_g=(f_g^2v_1)^{-1}+\sum_{i\in g}p_ix_i^2,\qquad E_g=P_g^{-1}\sum_{i\in g}p_ix_i\,\mathrm{base}_i.
```

**Step 2.** Fix $`q_g=(u_g-E_g)\sqrt{P_g}`$. Recompute the working moments at each
candidate, then recover `u` and `z`. For nonzero factors the absolute
derivative of $`z_g`$ with respect to $`q_g`$ is
$`1/(|f_g|\sqrt{v_1P_g})`$. Leave zero factors alone.

**Step 3.** Add the full log likelihood, gate log odds when open, tree log prior in
log variances and $`-\sum_g(z_g^2+\log v_1+\log P_g)/2`$, omitting fixed
factors.

**Step 4.** The gate toggle shifts both log variances at fixed difference, with
opposite shift on reversal. The normal step in logit share at fixed total
is symmetric with unit absolute determinant as in
[`EffectMoves::slice_pair()`](bt__EffectMoves__slice_pair.md). Accept each by the new minus old log density.
Restore the last accepted graph on rejection.

## What must not change

Use the correct sampled leaf and recompute the reverse working moments. The
selection normalizer remains part of the full likelihood.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
