<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Savage-Dickey evidence for a point null

Compares a posterior estimate with the exact continuous prior height.

| | |
| --- | --- |
| Function | `bt_density_ratio()` in [R/density-ratio.R](../../R/density-ratio.R) |
| Refers to | none |
| Referred to by | [`bt_draws_log_density()`](bt_draws_log_density.md), [`bt_test()`](bt_test.md) |
| Name also occurs in | none |

## Model and estimand of the null against the encompassing model

Let $`T`$ have continuous prior density contribution $`f`$ and
posterior contribution $`f_y`$ under the encompassing model. At an
atom-free point $`t`$ with positive finite prior height, use the same
likelihood and nuisance prior conditional on $`T=t`$ under the null.
The target is $`BF_{01}=p(y\mid T=t)/p(y)`$.

## Derivation

1. Integrate the likelihood over that conditional nuisance prior. Bayes'
   rule gives $`f_y(t)=f(t)p(y\mid T=t)/p(y)`$. Thus `height` is
   `prior(at)`, including any prior weight of the continuous part.
   A declared law must be atom-free. For atoms away from the null
   use a density callback and a posterior `continuous` mask.
2. For KDE select the connected support around `at`. With only a density
   callback, `.density_interval()` probes eight distances on each side
   within four bandwidths and bisects the first observed zero crossing.
   This can miss gaps. Use the original bandwidth for searched bounds
   and recompute it on `inside` draws for known bounds. Pooling draws
   across an interior component boundary can smooth a jump and give
   a different height from the prior's one-sided component convention
   even when prior and posterior laws coincide.
3. For $`n`$ draws, $`n_c`$ continuous and $`n_I`$ of those inside,
   the posterior height estimate is
   $`\widehat f_y(t)=\frac{n_c}{n}\frac{n_I}{n_c}\widehat f_{I}(t)`$.
   `.kernel_log_density()` gives the last factor on the log scale. Warn
   if original kernel weights give $`(\sum_i K_i)^2\le 10\sum_i K_i^2`$.
   The normal option uses all continuous draws and refuses a nearby bound.
4. Exponentiate the log height difference. The outer call supplies
   `mean(continuous)` when a mask is present.

## What must not change

Keep prior and posterior in the same units. Smoothing the denominator changes the ratio. An atom at the null needs a mass comparison.

## Decisions

None recorded

## Checks

* `tests/testthat/test-density-ratio.R`
* `tests/testthat/test-maths-hypotheses.R`
