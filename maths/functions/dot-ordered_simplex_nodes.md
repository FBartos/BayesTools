<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Distribution of a linear combination of simplex shares

Builds integration rules for [`.ordered_eval_component()`](dot-ordered_eval_component.md).

| | |
| --- | --- |
| Function | `.ordered_simplex_nodes()` in [R/ordered-simplex.R](../../R/ordered-simplex.R) |
| Refers to | [`.irwin_hall_density()`](dot-irwin_hall_density.md), [`.ordered_eval_component()`](dot-ordered_eval_component.md) |
| Referred to by | [`.irwin_hall_density()`](dot-irwin_hall_density.md), [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_eval_component()`](dot-ordered_eval_component.md), [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md), [`.ordered_smooth_t_prob()`](dot-ordered_smooth_t_prob.md), [`bt_beta_quad_nodes()`](bt_beta_quad_nodes.md) |
| Name also occurs in | `.ordered_eval_component()` |

## Model and estimand of a projected allocation

For an ordered prior with random fractions $`W`$ and positive
concentrations $`\alpha`$, the density in the first $`K-1`$ fractions is

```math
p(w)=\frac{\Gamma(\sum_j\alpha_j)}{\prod_j\Gamma(\alpha_j)}\prod_{j=1}^K w_j^{\alpha_j-1},\qquad w_K=1-\sum_{j<K}w_j,\quad w_j>0.
```

The default has every $`\alpha_j=1`$. For increment weights $`c`$,
integrate $`E[g(S)]`$ with $`S=c^\top W`$, for example a conditional
density or a tail probability given the shares.

## Derivation

**Step 1.** Independent unit-rate gamma variables of shapes $`\alpha_j`$ divided
by their sum give this density. The transformation from sum $`r`$
and shares to gamma variables has Jacobian $`r^{K-1}`$ and integrates
out $`r`$ with factor $`\Gamma(\sum_j\alpha_j)`$. Add gammas with
equal weights. For distinct sorted `vals` $`v_i`$ their shapes are

```math
A_i=\sum_{j:c_j=v_i}\alpha_j,\qquad S=\sum_{i=1}^m v_i V_i,\qquad V\sim\mathrm{Dirichlet}(A).
```

**Step 2.** One value gives a constant. With two, the upper share is
$`U\sim\mathrm{Beta}(A_2,A_1)`$. Map `.beta_quad_nodes()` to
$`v_1+(v_2-v_1)U`$, retaining the probability weights.

**Step 3.** For unit shapes and distinct equally spaced values with step $`h`$,
the decreasing tail sums $`D_k=\sum_{j>k}W_j`$ have triangular
Jacobian of absolute value one. Their density is $`(m-1)!`$ on the
ordered unit cube, that of sorted independent uniforms. Sorting
preserves the sum, so [`.irwin_hall_density()`](dot-irwin_hall_density.md) supplies the rule for

```math
S=v_1+h\sum_{k=1}^{m-1}D_k.
```

**Step 4.** Otherwise for three values set $`V_1=u,V_2=(1-u)z,V_3=(1-u)(1-z)`$.
The Jacobian $`1-u`$ gives the product density

```math
\frac{u^{A_1-1}(1-u)^{A_2+A_3-1}}{B(A_1,A_2+A_3)}\frac{z^{A_2-1}(1-z)^{A_3-1}}{B(A_2,A_3)}.
```

Cross `n1` and `n2`, multiply their weights and evaluate the dot product.

## What must not change

Repeated values add concentrations. Only uniform spacings of a flat
simplex give the stated sum of independent uniforms.

## Decisions

None recorded

## Checks

`maths/checks/ordered-contrast.wl` checks the stick Jacobian and projected
moment. `tests/testthat/test-maths-contrasts.R` checks the projection laws
through specialized product integrals that bypass this helper.
