<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional Gaussian likelihoods for non-Gaussian observations

Stores the rows for [`bt_regression()`](bt_regression.md), [`bt_shape_ordinate()`](bt_shape_ordinate.md) and [`bt_group_loglik()`](bt_group_loglik.md).
The sampler rebuilds the Gaussian statistics when the latent variables change.

| | |
| --- | --- |
| Function | `bt_latent_gaussian()` in [R/gaussian.R](../../R/gaussian.R) |
| Refers to | [`bt::reduced::reduce()`](bt__reduced__reduce.md), [`bt_gaussian()`](bt_gaussian.md), [`bt_gaussian_effects()`](bt_gaussian_effects.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md), [`bt_group_loglik()`](bt_group_loglik.md), [`bt_regression()`](bt_regression.md), [`bt_shape_ordinate()`](bt_shape_ordinate.md) |
| Referred to by | [`.likelihood_draws()`](dot-likelihood_draws.md), [`LatentSampler::update()`](LatentSampler__update.md), [`bt::ReducedSampler::latent_update()`](bt__ReducedSampler__latent_update.md), [`bt::ShapeStep::draw()`](bt__ShapeStep__draw.md), [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md), [`bt::reduced::Surrogate::fit()`](bt__reduced__Surrogate__fit.md), [`bt::reduced::linear_predictor()`](bt__reduced__linear_predictor.md), [`bt::reduced::reduce()`](bt__reduced__reduce.md), [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md), [`bt::reduced::row_slopes()`](bt__reduced__row_slopes.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md), [`bt_group_loglik()`](bt_group_loglik.md), [`bt_regression()`](bt_regression.md), [`bt_shape_ordinate()`](bt_shape_ordinate.md) |
| Name also occurs in | `.latent_check()`, `.likelihood_draws()`, `src/deleted_rows.h`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/reduced-sampler.cpp` |

## Model and estimand of the latent Gaussian form

With independent $`z\sim N(0,I)`$ across groups and terms, let
$`\eta=o+X\beta+sZA z`$. Use $`s=1`$ except for Student errors.
Given this predictor, rows are independent with the laws in `man/bt_latent_gaussian.Rd`.
For $`\mu=e^\eta`$, trials $`m`$, shape $`a>0`$ and
$`p=(1+e^{-\eta})^{-1}`$ or $`p=\Phi(\eta)`$, the row densities are

```math
f_B(y)=\binom{m}{y}p^y(1-p)^{m-y},\qquad f_P(y)=e^{-\mu}\mu^y/y!,
```

```math
f_N(y)=\frac{\Gamma(y+a)}{\Gamma(a)y!}\frac{(\mu/a)^y}{(1+\mu/a)^{y+a}},
```

```math
f_T(y)=\frac{\Gamma((a+1)/2)}{\Gamma(a/2)s\sqrt{\pi a}}\left[1+\frac{(y-\eta)^2}{a s^2}\right]^{-(a+1)/2}.
```

The target for fitting is the posterior under these laws and the declared
priors. Given the augmentation, the parameter update integrates all
innovations against their normal prior. Latent draws can be approximate.

## Derivation

**Step 1.** `bt_latent_rows()` retains the original rows. `start` supplies initial
weights $`w`$ followed by linear terms $`k`$, replaced on update.
The discrete families use the kernel

```math
\exp(k^\top\eta-\eta^\top W\eta/2),\qquad W=\mathrm{diag}(w).
```

For logit, write $`1+e^x=2e^{x/2}\cosh(x/2)`$. The Polya-Gamma
identity replaces $`\cosh^{-b}(x/2)`$ by the expectation of
$`\exp(-w x^2/2)`$ under $`PG(b,0)`$. Thus `RowLaw` draws
$`w\mid x\sim PG(b,x)`$. For $`(x,b)=(\eta,m)`$, $`k=y-m/2`$.
For negative binomial rows with $`a\le 4\max(y,1)`$, use
$`(x,b)=(\eta-\log a,y+a)`$. Expanding the shifted square gives
$`k=(y-a)/2+w\log a`$. For $`b\le 4`$, draw whole units exactly.
Approximate the fraction left over, or all of $`b>4`$, by a gamma
series with a matched tail or an inverse Gaussian for large $`|x|`$.

**Step 2.** For probit, condition independent $`N(\eta,1)`$ responses on their
signs. Expanding their squared residuals gives $`w=m`$ and `k`
equal to their sum. Sum successes and failures separately. Above 100
of either outcome, approximate its sum by a shifted, scaled gamma
matching three moments, or a normal if the gamma shape reaches $`10^8`$.
For Student errors mix $`N(\eta,s^2/w)`$
over $`\mathrm{Gamma}(a/2,a/2)`$ in shape-rate form. The conditional
shape and rate are $`(a+1)/2`$ and $`[a+(y-\eta)^2/s^2]/2`$.
Use $`k=wy`$ and retain the whole square and $`1/s`$ per row.

**Step 3.** For $`a>4\max(y,1)`$, the negative binomial route mixes a Poisson mean $`\mu h`$
over $`h\sim\mathrm{Gamma}(a,a)`$, giving
$`h\mid y\sim\mathrm{Gamma}(a+y,a+\mu)`$. For Poisson take $`h=1`$.
Split the intensity into `parts` $`P`$ processes with shift
$`d=\log(h/P)`$. Using count $`c`$ per process leaves the linear
correction $`(y-Pc)\eta`$. `CountMemory` adjusts $`c,P`$ to cover
the log means seen in the chain. For each part draw independent
$`U\sim U(0,1)`$ and $`E\sim\mathrm{Exp}(1)`$. For $`c>0`$ the
last arrival is $`T=U^{1/c}`$ and contributes $`v=-\log T`$.
Otherwise set $`T=0`$ and skip that contribution. In both cases use
the next gap $`v=-\log(1-T+E e^{-\eta-d})`$. For each $`v`$, draw
component $`j`$ of the normal mixture approximating the log-gamma
error given $`v-\eta-d`$. Its mean $`m_j`$ and precision $`p_j`$
give increments $`p_j`$ to `w` and $`p_j(v-d-m_j)`$ to `k`.

**Step 4.** `btweigh` expands about `offset` $`o`$. With $`d=k-Wo`$,
the plan for [`reduce()`](bt__reduced__reduce.md) has $`R=I`$, $`q=0`$, $`\gamma=\beta`$ and

```math
G=X^\top WX,\quad c=X^\top d,\quad S=Z^\top WZ,\quad T=Z^\top[d,WX].
```

The constant `rss` is $`o^\top Wo-2k^\top o`$ plus $`k^\top y`$
for Student errors. The exponent uses denominator $`2s^2`$.
`log_weight` is zero. Only Student rows retain
$`-n\log(s\sqrt{2\pi})`$. The omitted $`\sum_i\log w_i/2`$
is constant in this update. Discrete plans set the normal row count to zero.

**Step 5.** `.gaussian_code()` binds `btBeta`, `btScale` and lower triangles
`btLoading` to `btreduce` and the observed `dbtreduced` factor.
For random terms, `LatentSampler` draws $`z`$ with the precision in
[`bt_gaussian_effects()`](bt_gaussian_effects.md) and score $`A^\top Z^\top[k-W(o+X\beta)]/s`$.
Only Student rows use $`k=Wy`$. The sampler updates any free shape
given $`\eta,s,y`$ with the old augmentation integrated out, then
refreshes `btLatent`. With random terms, `dbteffects` redraws $`z`$
for reporting. Supply `effects` in term order, then coefficient order,
with group varying fastest.

**Step 6.** The `bernoulli_intercept` flag records logit rows with one trial each
and one independent intercept block with a column of ones. Pass it
through `.gaussian_code()` to [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) without inferring
trial counts from the observed successes.

## What must not change

* Use the original row likelihoods for shape updates and replay. The
  Gaussian kernel alone cannot score different augmentations.
* Integrate the innovations once. A monitored innovation contributes no
  second likelihood. Student loadings are relative to the error scale.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian.wl`
* Numerical: `tests/testthat/test-maths-gaussian.R`
