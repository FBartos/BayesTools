<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional laws of distributional regression

Shared by [`bt_row_loglik()`](bt_row_loglik.md), the JAGS graph and predictor updates.

| | |
| --- | --- |
| Function | `bt::rows::log_density()` in [src/row_families.h](../../src/row_families.h) |
| Refers to | [`bt_row_loglik()`](bt_row_loglik.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md), [`bt::rows::Conditional::sum()`](bt__rows__Conditional__sum.md), [`bt::rows::Density::logDensity()`](bt__rows__Density__logDensity.md), [`bt_row_loglik()`](bt_row_loglik.md), [`bt_rows()`](bt_rows.md) |
| Name also occurs in | `.odds_law()`, `.ordinate_integrate()`, `.pair_factor()`, `.variance_law()`, `bt_ordinate()`, `src/deleted_rows.h`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/latent_rows.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h` |

## Model and estimand of a normalized observation

Condition on one row's parameters in [`bt_rows()`](bt_rows.md). The target is its
log density or mass on the original response scale. Return the part
that remains after removing the data term `constant` $`C`$.
Write $`m`$ for the location, mean or base count mean and $`a`$
for `shape`. Gaussian and Student responses use identity location
and scale $`\sigma`$. Positive responses and base counts use
$`m=e^{x_0}`$. Beta proportions use $`m=\mathrm{logit}^{-1}(x_0)`$.
The binomial with complementary log-log link has
$`p=1-\exp(-e^{x_0})`$. Ordinal location is $`x_0`$.
Predictors for positive parameters use log links except that Student
$`\nu=1+e^{x_2}`$. A scalar $`\nu>0`$ admits $`\nu\le1`$,
where the mean is undefined. Extra zero probabilities use log odds.
`Positive` and `Probability` read non-threshold scalars as logarithms.

## Derivation

**Step 1.** For Gaussian weight $`d`$, standardize by $`\sigma/\sqrt d`$.
For Student errors standardize by $`\sigma`$. With
$`z=(y-m)/\sigma`$ and $`R(a,b)=\log\Gamma(a+b)-\log\Gamma(a)`$,
the full scores including the scale Jacobians are

```math
\ell_N=\underbrace{\tfrac12\log[d/(2\pi)]}_{C}-\log\sigma-dz^2/2,
```

```math
\ell_t=\underbrace{-\tfrac12\log\pi}_{C}+R(\nu/2,1/2)-\tfrac12\log\nu-\log\sigma-\tfrac{\nu+1}{2}\log(1+z^2/\nu).
```

**Step 2.** Gamma shape $`a`$ and rate $`a/m`$ give density
$`(a/m)^a y^{a-1}\exp(-ay/m)/\Gamma(a)`$. With `r`
$`=\log(y/m)`$, collect terms as

```math
\ell=\underbrace{-\log y}_{C}+[a\log a-a-\log\Gamma(a)]+a[r-(e^r-1)].
```

For the inverse Gaussian of mean $`m`$ and variance $`m^3/a`$,
replace $`(y-m)^2/m^2`$ by the square of `r` $`=y/m-1`$:

```math
\ell=\underbrace{-\tfrac12\log(2\pi y^3)}_{C}+\tfrac12\log a-ar^2/(2y).
```

**Step 3.** Put $`\alpha=m\phi,\ \beta=(1-m)\phi`$. The beta density
$`y^{\alpha-1}(1-y)^{\beta-1}/B(\alpha,\beta)`$ gives

```math
\ell=\underbrace{-\log y-\log(1-y)}_{C}+\alpha\log y+\beta\log(1-y)-\log B(\alpha,\beta).
```

For beta-binomial data integrate the binomial mass over that beta
probability. The resulting beta function ratio gives, for `size` $`n`$,

```math
\ell=\underbrace{\log\binom{n}{y}}_{C}+R(\alpha,y)+R(\beta,n-y)-R(\phi,n).
```

The complementary log-log binomial has the same $`C`$ plus
$`y\log p-(n-y)e^{x_0}`$ since $`\log(1-p)=-e^{x_0}`$.
Direct exponentiation can give `NaN` on overflow when $`y=n`$
or $`-\infty`$ on underflow when $`y>0`$, even though the
failure term vanishes for $`y=n`$ and $`\log p\sim x_0`$ as
$`x_0\to-\infty`$.

**Step 4.** Write $`f`$ for the base count mass. Poisson gives
$`\log f(y)=-\log(y!)+yx_0-m`$. Negative binomial has
variance $`m+m^2/a`$. Its count and shape factors are
$`[m/(m+a)]^y[a/(m+a)]^a`$. Thus for `z` $`=x_0-\log a`$
and `up` $`=\log(1+e^z)`$,

```math
\log f(y)=\underbrace{-\log(y!)}_{C}+R(a,y)+y(z-\mathrm{up})-a\,\mathrm{up}.
```

`inflated` mixes a point mass at zero with this Poisson or negative
binomial law. `hurdle` conditions the base count on being positive.
For probability $`p`$ (`zi` or `hu`) their masses are

```math
p\,1_{y=0}+(1-p)f(y),\qquad p\,1_{y=0}+(1-p)1_{y>0}f(y)/[1-f(0)].
```

The omitted factorial is one at zero. `log_complement` computes
$`\log(1-e^{-x})`$ and `softplus` computes $`\log(1+e^x)`$.

**Step 5.** For ordered categories set $`\tau_0=-\infty,\tau_K=\infty`$.
The cumulative probability uses logistic or normal CDF $`F`$
at $`h_k=\mathrm{disc}(\tau_k-x_0)`$ with $`\mathrm{disc}=e^{x_1}`$.
Subtraction gives $`F(h_k)-F(h_{k-1})`$ and $`C=0`$.
For `low` $`=l`$ and `high` $`=h`$, the logistic difference
factors as $`F(h)F(-l)(1-e^{l-h})`$. For probit, reflect a
positive interval before subtracting CDFs on the log scale.

**Step 6.** `log_rising` and `gamma_kernel` use Stirling's expansion from
$`a=1000`$. Insert
$`\log\Gamma(a)\simeq(a-1/2)\log a-a+\log(2\pi)/2+1/(12a)`$
and collect the log ratio as $`\log(1+b/a)`$ in $`R`$.

## What must not change

Add $`C`$ exactly once. Out-of-order thresholds give zero likelihood
for the whole model. Hurdle normalization applies only to positive counts.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-likelihood-kernels.R`
