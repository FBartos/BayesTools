<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Continuous posterior density from conditional rows

Evaluates a scalar density by qCMDE or IWMDE. A plan from
`bt_ordinate_plan()` can also supply normalized densities directly.

| | |
| --- | --- |
| Function | `bt_ordinate()` in [R/ordinate-evaluate.R](../../R/ordinate-evaluate.R) |
| Refers to | [`.chen_weight()`](dot-chen_weight.md), [`.log_normal_interval()`](dot-log_normal_interval.md), [`.ordinate_integrate()`](dot-ordinate_integrate.md), [`.ordinate_precision()`](dot-ordinate_precision.md), [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) |
| Referred to by | [`.chen_weight()`](dot-chen_weight.md), [`.log_normal_interval()`](dot-log_normal_interval.md), [`.ordinate_integrate()`](dot-ordinate_integrate.md), [`.ordinate_precision()`](dot-ordinate_precision.md) |
| Name also occurs in | none |

## Model and estimand of the continuous posterior ordinate

Given data $`y`$ and the selected event $`E`$, let $`A`$ denote
the continuous branch with mass $`m=P(A\mid y,E)`$. On this branch
the joint posterior of focal coordinate $`X`$ and remaining state
$`U`$ is proportional to likelihood times prior, with conditional
kernel $`q_u(x)`$ zero outside the row support. Write

```math
Z_u=\int q_u(x)\,dx,\qquad 0<Z_u<\infty,\qquad p_u(x)=q_u(x)/Z_u.
```

For a one-to-one report $`T=g_u(X)`$ with inverse $`h_u`$, the target
at $`t`$ is the continuous density in the selected population,

```math
f(t)=m\,\mathrm E[p_U(h_U(t))\,|h'_U(t)|\mid y,E,A].
```

An impossible inverse contributes zero. Atoms retain their probability
but contribute no density. With only continuous rows supplied, $`m=1`$.

## Derivation

**Step 1.** Use aligned posterior draws $`(x_i,u_i)`$ on $`A`$. The row must
retain the same nuisance state, branch and kernel constant at every
replacement. `.ordinate_subset()` takes a reproducible prefix of
a permutation seeded by `ids` and restores row order. Estimate $`m`$
by the full fraction `mass` of active rows before this selection.

**Step 2.** qCMDE averages conditional densities. With $`z_i=h_{u_i}(t)`$
and $`J_i=|h'_{u_i}(t)|`$, its contribution is

```math
D_i=q_{u_i}(z_i)J_i/Z_{u_i}.
```

For an exact Gaussian kernel, [`.log_normal_interval()`](dot-log_normal_interval.md) gives the log
support mass by differencing Normal probabilities, reflecting right
tails. Otherwise [`.ordinate_integrate()`](dot-ordinate_integrate.md) estimates $`Z_i`$ for each
row. An error $`\widehat Z_i=Z_i(1+e_i)`$ changes that contribution
by the factor $`1/(1+e_i)`$.

**Step 3.** IWMDE replaces the reciprocal mass by a density ratio. For a fixed
working density $`w_u`$ of integral one supported where $`q_u>0`$,

```math
\mathrm E\left[\frac{w_u(X)}{q_u(X)}\mid u,y,E,A\right]=\int\frac{w_u(x)}{q_u(x)}\frac{q_u(x)}{Z_u}\,dx=\frac1{Z_u}.
```

Thus `adjustment` is log proposal minus log sampled kernel and

```math
D_i=q_{u_i}(z_i)J_i\,w_{u_i}(x_i)/q_{u_i}(x_i).
```

The conditional second moment is the squared qCMDE contribution
times $`\int w_u^2/p_u`$. Poor overlap can make it infinite.
[`.chen_weight()`](dot-chen_weight.md) fits on all non-direct draws, including the ones
evaluated. The fixed-proposal identity gives no finite-sample
unbiasedness guarantee for this fit. Its uncertainty is omitted.

**Step 4.** Only evaluation changes coordinates. `inverse` may supply the kernel
at $`z_i`$. Add the log Jacobian once. A direct `log_density`
already gives $`\log D_i`$ on the reported scale and replaces
both steps. With $`b=\max_i\log D_i`$ (`peak`) and
$`v_i=D_i e^{-b}`$ (`scaled`), average all selected rows:

```math
\log\widehat f(t)=\log\widehat m+b+\log\bar v.
```

All zero terms give zero density and undefined relative precision.

**Step 5.** For numerical masses pool scales within `stratum`. Split support at
gaps or around peaks found by local drops in the log kernel.
Sum piece masses, weighting their discrepancies by their mass shares,
with a separate flag for a piece of share at least $`0.01`$ and
discrepancy at least $`0.05`$. For a finite piece $`(a,b)`$
near a singular end, retry with $`v>0`$ and

```math
x=a+(b-a)e^{-v}\quad\text{or}\quad x=b-(b-a)e^{-v},\qquad |dx/dv|=(b-a)e^{-v}.
```

Unresolved rows can use wider scales or a central interval about
the draw with both tails integrated separately. Positive curvature
$`c\approx-(\log q)''`$ gives local scale $`1/\sqrt c`$.
Compare retry masses to guard against losing a resolved peak.

**Step 6.** Near a nonzero finite endpoint let $`d`$ be distance to it and
$`\delta`$ half the inward floating-point spacing. If
$`q(d)\approx C d^{\alpha-1}`$, the slope of
$`\log[dq(d)]`$ against $`\log d`$ estimates $`\alpha`$.
`probe_ulp_side` estimates unresolved mass as

```math
\int_0^\delta C v^{\alpha-1}dv=\frac{d q(d)}{\alpha}(\delta/d)^\alpha.
```

This increases the error diagnostic only. A narrow unseen mode
or several powers at one end can defeat these checks.

**Step 7.** qCMDE is the default when row masses can be resolved. IWMDE can
use reliable kernel ratios with a well matched proposal. It still
computes masses to check, over selected non-direct rows,

```math
\left|\operatorname{mean}_i[w_{u_i}(x_i)\widehat Z_i/q_{u_i}(x_i)]-1\right|.
```

Never divide by this diagnostic. qCMDE checks the largest row error.
Both also report the largest quadrature discrepancy, including
`inverse` errors. Inspect these separately from sampling precision.
For a supported reduced regression, [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) can
integrate coefficients and sum gate states within each draw.

**Step 8.** [`.ordinate_precision()`](dot-ordinate_precision.md) uses $`v_i`$ and the original chain labels.
With all active rows, insert zeros for inactive draws to include
covariance with the mass estimate. With a subset, the first-order
relative error of a product is a sum, so add the two relative
standard errors as a conservative bound. Variances scale by
$`e^{2b}`$ for the full sequence or $`(\widehat m e^b)^2`$
for selected active rows. For $`k`$ of $`n`$ active draws,
sampling without replacement contributes the separate diagnostic

```math
\sqrt{(1-k/n)s_v^2/k}/\bar v.
```

The largest share is $`\max v_i/\sum v_i`$.

## What must not change

* Normalize each row on the original support. Keep zero contributions
  in the average and the same rows at every evaluation point.
* The `exact` flag describes Gaussian normalization of selected rows.
  It does not certify the posterior average or the importance weights.

## Decisions

None recorded

## Checks

* `maths/checks/conditional-ordinates.wl`
* `tests/testthat/test-maths-t10.R`
* `tests/testthat/test-phase-ab-contracts.R`
