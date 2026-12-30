<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Quadratic proposal and likelihood correction

The joint sampler uses this fit for discrete [`bt_latent_gaussian()`](bt_latent_gaussian.md) rows.

| | |
| --- | --- |
| Function | `bt::reduced::Surrogate::fit()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Uses | none |
| Used by | none |

## Model and estimand of the proposal correction

The posterior uses the true conditional likelihood
$`\exp[\sum_i\ell_i(x_i)]`$ of [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md).
A proposal reversible for the same prior times
$`\exp[\sum_i q_i(x_i)]`$, $`q_i(x)=k_i x-w_i x^2/2`$,
needs the log correction $`D(x')-D(x)`$ with
$`D(x)=\sum_i[\ell_i(x_i)-q_i(x_i)]`$. This is the change in `excess`.

## Derivation

**Step 1.** Under a normal reference for one predictor with mean $`m`$
and variance $`v`$, regress the log likelihood on a constant,
$`x-m`$ and $`(x-m)^2-v`$. Integration by parts gives
$`E[(x-m)\ell]=vE[\ell']`$ and
$`E[((x-m)^2-v)\ell]=v^2E[\ell'']`$.
The basis variances are $`v,2v^2`$, giving
$`k-wm=E[\ell']`$ and $`w=-E[\ell'']`$.

**Step 2.** `add` accumulates window means after division by `count_`:
predictor $`m`$, score $`g`$, information $`h`$ and gap
$`d=\overline{\sup\ell-\ell(x)}`$. The gain to the quadratic
maximum is $`g^2/(2w)`$. For $`d>0`$ limit it to $`d`$:

```math
w=\max(h,g^2/(2d)),\qquad k=g+wm.
```

Otherwise use $`w=h`$. `information` caps the ratio of summed
observed to complete information at one before the curvature adjustment.

**Step 3.** Detailed balance for the proposal cancels its prior and quadratic
factors in the Metropolis ratio, leaving the difference of `excess`.

## What must not change

Only the proposal uses the fitted curvature. Correct with the original
row law at the same shape on both sides.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-sampler.R`
