<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint update of Gaussian gates and slabs

Complete the collapsed sweep in `gaussian()` of `src/samplers.cpp`.

| | |
| --- | --- |
| Function | `bt::gaussian_joint_update()` in [src/gaussian_joint.h](../../src/gaussian_joint.h) |
| Refers to | [`bt::gaussian_collapsed()`](bt__gaussian_collapsed.md), [`bt::gaussian_slope()`](bt__gaussian_slope.md), [`bt_gaussian_inclusion()`](bt_gaussian_inclusion.md), [`bt_model()`](bt_model.md) |
| Referred to by | none |
| Name also occurs in | `src/gaussian_joint.h`, `src/samplers.cpp` |

## Model and estimand of the joint Gaussian update

Preserve the conditional posterior of [`bt_model()`](bt_model.md) given all other nodes.
Independent gates $`G_g\sim\mathrm{Bernoulli}(p_g)`$ have probabilities
`inclusion`. A column is active if `group` is zero or its gate is open.
With independent raw slabs $`\beta_j\sim N(m_j,s_j^2)`$, the likelihood
uses only active columns as in [`gaussian_collapsed()`](bt__gaussian_collapsed.md). Write $`\lambda`$
for the scale and slope state and $`q`$ for its prior factors. Integrating
clusters and slabs gives the target

```math
\pi(G,\lambda\mid y)\propto q(\lambda)\exp\{\ell(G,\lambda)\} \prod_g p_g^{G_g}(1-p_g)^{1-G_g}.
```

## Derivation

**Step 1.** Before this call, `gaussian()` enumerates scale indicators by their two
log masses and samples active continuous coordinates by slice sampling.
For an increment $`t`$, use the new integral or [`gaussian_slope()`](bt__gaussian_slope.md)
and all changing log priors. For log target $`f`$ and uniform $`U`$,
`line()` accepts within the slice
$`f(\lambda+t)-f(\lambda)\ge\log U`$, shrinking on rejection.
The fixed direction scale contributes a constant Jacobian.

**Step 2.** Here `log_ratio()` gives $`\Delta=\ell_{\rm trial}-\ell_{\rm current}`$
by differencing penalties and factoring each difference of squares.
With gate state `old` $`a`$, the conditional log odds are

```math
\log(p_g/(1-p_g))+(1-2a)\Delta.
```

**Step 3.** Compare a fresh uniform logit to these log odds. The probabilities
are those of [`bt_gaussian_inclusion()`](bt_gaussian_inclusion.md). In this Gibbs step the posterior
and reverse proposal ratios cancel. Update `current` immediately.

**Step 4.** For the final gates, draw $`\xi\sim N(0,I)`$. With the factor and
mode of [`gaussian_collapsed()`](bt__gaussian_collapsed.md), `noise` is $`F^{-\top}\xi`$ and

```math
\beta_{\rm active}=m+DH^{-1}(\hat v+F^{-\top}\xi).
```

Refresh dormant slabs independently from their priors. The caller
restores cluster innovations last.

## What must not change

Integrate every slab for each gate, even those belonging to other terms.
A closed gate suppresses the physical contribution only.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-gaussian-joint.R` and `tests/testthat/test-generic-samplers.R`.
