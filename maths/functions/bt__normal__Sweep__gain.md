<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Collapsed odds of a coefficient unit

Computes the likelihood part of the gate update in [`Sweep::run()`](bt__normal__Sweep__run.md).

| | |
| --- | --- |
| Function | `bt::normal::Sweep::gain()` in [src/normal_sweep.h](../../src/normal_sweep.h) |
| Refers to | [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md) |
| Referred to by | [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md), [`bt::normal::Sweep::swap()`](bt__normal__Sweep__swap.md) |
| Name also occurs in | `src/gaussian_joint.h`, `src/latent_rows.h`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of a gate

Given scales and other gates, compare opening all columns $`C`$ of
unit `j` with closing them at zero. Integrate every open coefficient,
including the other open columns $`S`$ in both models. With marginal
likelihood $`M`$, the target log odds are

```math
\mathrm{odds}+\log M(S\cup C)-\log M(S).
```

`Laws` supplies prior log odds, including any change in the budget law.

## Derivation

**Step 1.** Use posterior precision $`A`$ and score $`b`$ from [`Sweep::run()`](bt__normal__Sweep__run.md).
Completing the square for an open set $`U`$ gives, up to common terms,

```math
2\log M(U)=\log|H_{UU}|-2\sum_{i\in U}\log D_i-\log|A_{UU}|+b_U^\top A_{UU}^{-1}b_U-m_U^\top J_U m_U.
```

The Gaussian integral cancels the normal density's power of $`2\pi`$.
For flat columns omit their $`\log D_i`$ and keep their common
integral factor $`\sqrt{2\pi}`$ implicit in both models.

**Step 2.** Sweeping $`S`$ in `T_` leaves the Schur complement and score

```math
W=A_{CC}-A_{CS}A_{SS}^{-1}A_{SC},\qquad v=b_C-A_{CS}A_{SS}^{-1}b_S.
```

Thus the determinant ratio is $`|W|`$ and the quadratic increment
is $`v^\top W^{-1}v`$. Apply the same determinant rule to `H_`.

**Step 3.** If already open, the stored block and score are $`-W^{-1}`$
and $`W^{-1}v`$. `sign` negates the block and its log determinant.
Either way `forward` gives a vector with the required squared norm.
Only independent columns have nonzero means, so subtract
$`\sum_{i\in C}(m_i/D_i)^2`$ from the quadratic increment.

**Step 4.** `gate` uses the inverse logit of `change` and toggles the whole unit.

## What must not change

Use the active Gram determinant even for a single proposed column.
A fixed flat column stays in both integrals with the same prior constant.

## Decisions

None recorded

## Checks

* `tests/testthat/test-normal-sweep.R`
* `tests/testthat/test-shared-g.R`
* `maths/checks/normal-sweep.wl`
