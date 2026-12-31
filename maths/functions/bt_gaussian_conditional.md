<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional coefficient contrasts and configuration weights

Computes the normal law and integrated likelihood used by
[`.configuration_laws()`](dot-configuration_laws.md) for [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) and [`bt_gaussian_inclusion()`](bt_gaussian_inclusion.md).

| | |
| --- | --- |
| Function | `bt_gaussian_conditional()` in [src/gaussian-nodes.cpp](../../src/gaussian-nodes.cpp) |
| Refers to | [`.configuration_laws()`](dot-configuration_laws.md), [`bt::reduced::quadratic()`](bt__reduced__quadratic.md), [`bt_gaussian_inclusion()`](bt_gaussian_inclusion.md), [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) |
| Referred to by | [`.configuration_laws()`](dot-configuration_laws.md), [`bt::reduced::quadratic()`](bt__reduced__quadratic.md) |
| Name also occurs in | `.configuration_laws()`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/jags-target.cpp` |

## Model and estimand of a conditional contrast

For each draw, condition on scales, other gate states, any latent rows
and held coefficients. Write $`\beta_j=m_j\theta_j`$. In each configuration
$`c`$, let $`u`$ contain the free coordinates of $`\theta`$, with
normal prior $`N(\mu,Q^{-1})`$, allowing separate flat directions.
Use the Gaussian likelihood $`L`$ with group innovations integrated out.
As in `man/bt_gaussian_ordinate.Rd`, the targets are the conditional
mean and SD of $`v^\top\theta`$ under the normalized product and
the native relative log mass before gate probabilities. With unit density
on each of $`d_c`$ free flat coordinates, the latter is

```math
\log\int L(y\mid\beta)\pi_c(u)\,du-\tfrac{d_c}{2}\log(2\pi),
```

up to terms common to all configurations. For a contrast of products
use $`v_j=m_j w_j`$, otherwise $`v_j=w_j`$. A single non-normal prior
can be applied later to a normalized likelihood.

## Derivation

**Step 1.** For latent rows, reconstruct `eta` from the draw including `effects`,
draw `omega` conditional on it, then integrate the effects anew.
For supplied Gaussian rows `given` contains $`w_i,k_i=w_i y_i`$
with $`w_i`$ equal to the row precision times $`s^2`$.
[`quadratic()`](bt__reduced__quadratic.md) supplies `P` and `h`. For an additional offset in a
model without random terms subtract `shift` $`=X^\top W o_{\rm extra}`$
from `h`. Set `score` $`d=(h-\mathrm{shift})/s`$.

**Step 2.** `states` selects current, closed or open priors. Missing `precision`
holds the coordinate at `value`. Write $`\beta/s=f+D u`$, with
`held` $`f`$ zero on `moving` and columns of $`D`$ the corresponding
coordinate vectors times `a` $`=m/s`$. Expanding
$`d^\top(f+Du)-(f+Du)^\top P(f+Du)/2`$ gives the likelihood terms.

**Step 3.** Add the prior. `Q` for a joint block uses `scale` times the active
principal submatrix of `gram` plus diagonal precisions. Joint priors
are centered. Independent normals contribute `linear` $`=Q\mu`$.
Before factorization the posterior precision and score are

```math
A=D^\top P D+Q,\qquad b=D^\top(d-Pf)+Q\mu.
```

**Step 4.** Factor $`A=LL^\top`$. `forward` overwrites `b` with
$`t=L^{-1}b`$ and `x` with $`L^{-1}v_{\rm moving}`$.
Completing the square gives $`u\sim N(L^{-\top}t,A^{-1})`$.
Thus `mean` adds $`x^\top t`$ to the held contrast and `square`
is $`x^\top x`$. The integration Jacobian is $`|L|^{-1}`$.

**Step 5.** The proper normal constants cancel the corresponding factors
of $`\sqrt{2\pi}`$. With $`Q_+`$ restricted to proper directions,
`log_mass` minus `log_det` is

```math
f^\top d-\tfrac12 f^\top Pf+\tfrac12[\log|Q_+|-\mu^\top Q\mu+\|t\|^2]-\log|L|.
```

For a temporary flat coordinate [`.configuration_laws()`](dot-configuration_laws.md) restores
$`\log(2\pi)/2`$ when integrating against its actual prior. With
a zero multiplier it supplies unit precision instead, the correction
cancels and the coordinate retains its prior.

## What must not change

* Compare configurations within the same draw. Keep the held likelihood
  terms and both determinants. The gate prior enters in R.
* Integrate in coordinate units. The multiplier acts on the likelihood
  and optionally the contrast. It contributes no extra density factor.
* A held contrast has SD zero. Unresolved joint prior or posterior
  pivots give missing results. A nonfinite reduced constant raises an error.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian.wl`
* Numerical: `tests/testthat/test-maths-gaussian.R`
