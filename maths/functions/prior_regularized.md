<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Shared shrinkage within a coefficient group

`.structured_sd()` computes the conditional scale also used by
`.structured_plan()` and [`.structured_bridge()`](dot-structured_bridge.md).

| | |
| --- | --- |
| Function | `prior_regularized()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | [`.structured_bridge()`](dot-structured_bridge.md) |
| Referred to by | [`.structured_bridge()`](dot-structured_bridge.md), [`.structured_recipe()`](dot-structured_recipe.md) |
| Name also occurs in | `prior_factor()` |

## Model and estimand of regularized coefficients

Given a positive group scale $`\tau`$ (fixed or drawn from `scale`),
a unit of dimension $`d`$ has coefficients $`\beta=s z`$, with
independent standard normal entries in $`z`$. Write $`m`$ for the
law's `multiplier` (initially one). The density in fitted coordinates is

```math
p(\beta\mid s)=(2\pi s^2)^{-d/2}\exp[-\|\beta\|^2/(2s^2)].
```

Ridge has $`s=m\tau`$. Group lasso has marginal density conditional on
$`\tau`$ proportional to $`\exp[-\|\beta\|/(m\tau)]`$. A horseshoe
uses a local half-Cauchy scale and optionally a shared Student slab.

## Derivation

**Step 1.** For lasso let `local` be $`V>0`$ with density
$`2^{-a}V^{a-1}e^{-V/2}/\Gamma(a)`$, $`a=(d+1)/2`$.
With $`s=m\tau\sqrt V`$ the Gaussian Jacobian leaves the power
$`a-1-d/2=-1/2`$. Writing $`r=\|\beta\|/(m\tau)`$ gives

```math
\int_0^\infty v^{-1/2}e^{-(v+r^2/v)/2}\,dv=\sqrt{2\pi}e^{-r}.
```

Hence the normalized density is

```math
p(\beta\mid\tau)=\frac{e^{-r}}{2^d\pi^{(d-1)/2}\Gamma((d+1)/2)(m\tau)^d}.
```

**Step 2.** For horseshoe `local` is $`\lambda>0`$ with density
$`2/[\pi(1+\lambda^2)]`$. Set $`u=\tau\lambda`$.
With slab degrees of freedom $`\nu`$ and scale $`c`$, the group
draws one variance $`H>0`$ with inverse gamma density

```math
p(H)=b^a H^{-a-1}e^{-b/H}/\Gamma(a),\qquad a=\nu/2,\quad b=\nu c^2/2.
```

Adding precisions gives $`s=m(u^{-2}+H^{-1})^{-1/2}`$.
Without a slab, $`s=m\,u`$.

**Step 3.** Each treatment or indicator column combination defines a unit.
Centered factor and polynomial coordinates within it share `local`.
Conditional Gaussian normalization follows from $`|d\beta/dz|=s^d`$.

## What must not change

Keep the gamma rate one half, the slab on the variance scale and the
multiplier outside the slab adjustment. Different units share their
group's global draws.

## Decisions

None recorded

## Checks

`maths/checks/factor-maps-structured.wl` and `tests/testthat/test-structured-laws.R`.
