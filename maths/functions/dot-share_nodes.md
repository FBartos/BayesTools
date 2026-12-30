<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Quadrature for independent variance shares

Builds probability weights for [`.variance_law()`](dot-variance_law.md) and inverse moments for [`.coefficient_at_zero()`](dot-coefficient_at_zero.md).

| | |
| --- | --- |
| Function | `.share_nodes()` in [R/r2-law.R](../../R/r2-law.R) |
| Refers to | [`.coefficient_at_zero()`](dot-coefficient_at_zero.md), [`.variance_law()`](dot-variance_law.md) |
| Referred to by | [`.coefficient_at_zero()`](dot-coefficient_at_zero.md), [`.variance_law()`](dot-variance_law.md) |
| Name also occurs in | `.coefficient_at_zero()`, `.pair_factor()`, `.variance_law()` |

## Model and estimand of integration over a share

For a continuous factor $`X`$ with normalized density $`f`$ on a subset
of the unit interval, approximate the contribution

```math
\int_l^h H(g(x))f(x)\,dx,
```

where $`g(x)=\log x`$ or $`\log[x/(1-x)]`$. The integration measure
remains that of $`X`$ in either case.

## Derivation

**Step 1.** `.de_rule()` maps an equally spaced grid $`t`$ by
$`u=(1+\exp[-\pi\sinh t])^{-1}`$. Then

```math
x=l+(h-l)u,\qquad dx/dt=(h-l)\pi\cosh(t)u(1-u).
```

`log_low` and `log_high` store the logs of $`u`$ and $`1-u`$,
preserving endpoint distances. `weight` multiplies the derivative
by `step` and $`f(x)`$. A full Beta uses
$`x^{a-1}(1-x)^{b-1}/\mathrm B(a,b)`$. Other laws retain their
own truncation normalizers. Empty intervals contribute zero.

**Step 2.** `.share_factor()` records endpoint orders. For density of order
$`x^{p-1}`$ the omitted lower mass scales as $`x^p`$. Thus `.de_reach()`
targets $`\pi|\sinh t|\ge40/\min(p,1)`$ at each end and at least
`span` plus five on the lower side. This is a grid heuristic.

**Step 3.** For independent full Betas with shapes $`(a,b)`$ and $`(a+b,c)`$,
splitting three Gamma amounts shows their product is the first
amount divided by the total, $`\mathrm{Beta}(a,b+c)`$.
`.absorb_shares()` matches shapes within relative $`10^{-12}`$.

**Step 4.** Otherwise `.pair_factor()` can cache one rule for two full Betas.
For $`Y=X_1X_2`$, condition on $`X_1=s`$ and change $`X_2`$ to $`y/s`$:

```math
f_Y(y)=\int_y^1 f_1(s) f_2(y/s)\frac{ds}{s}.
```

Using $`s=y+(1-y)u`$ gives $`1-y/s=(1-y)u/s`$ for `log_rest`.
Multiply this density by the outer quadrature weights.

## What must not change

Every integrated factor needs its own density and interval Jacobian.
Use the odds only in the integrand when integrating on the original scale.

## Decisions

None recorded

## Checks

* `tests/testthat/test-r2-law.R`
* `tests/testthat/test-maths-t3.R`
