<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint prior for the included continuous predictors

`.shared_gram()` supplies the metric for simulation, JAGS and the bridge.

| | |
| --- | --- |
| Function | `prior_g()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | none |
| Referred to by | [`.structured_bridge()`](dot-structured_bridge.md), [`.structured_recipe()`](dot-structured_recipe.md), [`bt::normal::whiten()`](bt__normal__whiten.md), [`bt_structured_rng()`](bt_structured_rng.md) |
| Name also occurs in | `src/normal_sweep.h` |

## Model and estimand of the shared g prior

Condition on included indices $`S`$, positive $`g`$ and residual SD
unit $`\sigma`$. For their fitted design $`X_S`$ with $`n`$ rows set

```math
X_c=(I-\mathbf1\mathbf1^\top/n)X_S,\quad G=X_c^\top X_c/n.
```

In residual units the active vector has law
$`\beta_S\sim N_d(0,s^2 G^{-1})`$ with $`d=|S|`$,
$`s=m\sqrt g`$ and rescaling multiplier $`m=1`$ by default.
Other members are zero. The slope contribution uses $`\sigma\beta_S`$.

## Derivation

**Step 1.** `.shared_gram()` subtracts column means before the cross-product.
Taking the principal submatrix for `use` gives exactly the Gram matrix
of this model because centering acts separately on each column.

**Step 2.** Write $`G=R^\top R`$ for the upper Cholesky factorization.
`.gram_whiten()` solves $`R\beta_S=sz`$ for standard normal $`z`$.
Thus $`\mathrm{Cov}(\beta_S)=s^2R^{-1}R^{-\top}`$. The inverse
`.gram_color()` acts on $`\beta_S/s`$. Its change of variables gives

```math
p(\beta_S\mid g,S)=\frac{|G|^{1/2}}{(2\pi s^2)^{d/2}}\exp[-\beta_S^\top G\beta_S/(2s^2)].
```

In contribution units replace $`s`$ by $`\sigma s`$.

**Step 3.** For the default inverse gamma law $`a=1/2,b=1/16`$, multiply by
$`b^a g^{-a-1}\exp(-b/g)/\Gamma(a)`$. Substituting
$`t=(b+\beta_S^\top G\beta_S/(2m^2))/g`$ integrates out $`g`$:

```math
p(\beta_S\mid S)=\frac{|G|^{1/2}\Gamma(a+d/2)}{(2\pi m^2 b)^{d/2}\Gamma(a)}\left[1+\frac{\beta_S^\top G\beta_S}{2m^2 b}\right]^{-a-d/2}.
```

This is multivariate Cauchy with scale factor $`m\sqrt{2}/4`$.

## What must not change

Use the row divisor $`n`$. Invert after selecting the included columns.
The monitored global is $`\sqrt g`$. Regression applies `sigma` separately.
JAGS selects nonzero gated innovations in `btgram`, so an exactly zero
innovation drops an included index, a probability-zero event under this law.

## Decisions

None recorded

## Checks

`tests/testthat/test-shared-g.R` and `tests/testthat/test-maths-factor-maps.R`.
