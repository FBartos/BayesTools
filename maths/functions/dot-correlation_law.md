<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior on the physical correlation

Maps a primitive prior for covariance declarations, likelihoods and bridges.

| | |
| --- | --- |
| Function | `.correlation_law()` in [R/laws.R](../../R/laws.R) |
| Refers to | none |
| Referred to by | [`bt_covariance()`](bt_covariance.md), [`bt_initial()`](bt_initial.md), [`bt_law_jags()`](bt_law_jags.md), [`bt_log_density()`](bt_log_density.md) |
| Name also occurs in | `bt_covariance()` |

## Model and estimand of a correlation on its admissible interval

For a primitive $`Z`$ with the declared `base` law and minimum
$`m<1`$, Fisher specifies $`Z=\mathrm{atanh}(\rho)`$.
The bounded logit specifies $`Z=\log[(\rho-m)/(1-\rho)]`$.
We need the induced law of $`\rho`$.

## Derivation

**Step 1.** Solving gives $`\rho=\tanh Z`$ or
$`\rho=m+(1-m)\mathrm{logistic}(Z)`$. Both increase, so map
both bounds and all quantiles forward and evaluate the base CDF
at the inverse. A mapped point retains its mass.

**Step 2.** Differentiating gives the density in `.law_log_density()`,

```math
f_\rho(r)=f_Z(z(r))J(r),\qquad J(r)=\frac{1}{1-r^2}\quad\text{or}\quad\frac{1-m}{(r-m)(1-r)}.
```

For $`m=-1`$ the logit equals $`2\mathrm{atanh}(r)`$.
Near the midpoint use $`2\mathrm{logistic}(z)-1=\tanh(z/2)`$.

**Step 3.** For moments integrate $`\rho(z)^k`$ against the normalized base
density. Boundedness gives finite positive absolute moments.

## What must not change

Use the actual admissible lower bound in the logit. A finite Fisher
endpoint retains its one-sided density. Reject a base law extending
outside the admissible range.

## Decisions

None recorded

## Checks

`tests/testthat/test-covariance.R`, `tests/testthat/test-numerical-ownership.R`, `maths/checks/scalar-laws.wl`
