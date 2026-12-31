<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integration with respect to a Beta share

[`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md) and the product integrals use this rule
through `.beta_quad_nodes()`.

| | |
| --- | --- |
| Function | `bt_beta_quad_nodes()` in [R/ordered-rules.R](../../R/ordered-rules.R) |
| Refers to | [`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md), [`bt_gl_rule()`](bt_gl_rule.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the Beta integral

For $`U\sim\mathrm{Beta}(A,B)`$ with positive shapes integrate

```math
E[g(U)1_{\ell\le U\le h}]=\int_\ell^h g(u)\frac{u^{A-1}(1-u)^{B-1}}{B(A,B)}\,du.
```

The subinterval retains its prior mass.

## Derivation

**Step 1.** Split at one half, extra knots and available quantiles. On an
ordinary panel multiply the [`bt_gl_rule()`](bt_gl_rule.md) weights by panel length
and the Beta density, with `log_norm` equal to $`-\log B(A,B)`$.

**Step 2.** On the left if $`A<1`$, set $`s=u^A`$. On the right if
$`B<1`$, set $`s=(1-u)^B`$ and reverse the bounds. The two
transformed measures, respectively, are

```math
\frac{(1-u)^{B-1}}{A B(A,B)}\,ds,\qquad \frac{u^{A-1}}{B B(A,B)}\,ds.
```

Apply the rule on `s_pts`, using `lu` or `l1` from the inverse
transformation to retain small endpoint distances.

**Step 3.** Compare the weight sum with `target_mass` from Beta tails. For
two small probabilities $`p\ge q`$ on one side evaluate
$`p-q=-p\,\mathrm{expm1}(\log q-\log p)`$. An empty interval
has zero mass and the public rule returns zero error.

## What must not change

Each substitution removes just one endpoint power. The mass diagnostic
checks the constant integrand only.

## Decisions

None recorded

## Checks

`tests/testthat/test-phase-ab-contracts.R` and `tests/testthat/test-maths-contrasts.R`.
