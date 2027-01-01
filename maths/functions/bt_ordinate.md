<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Continuous posterior density from conditional rows

Evaluates a scalar density by qCMDE or IWMDE. A plan from
`bt_ordinate_plan()` can also supply normalized densities directly.

| | |
| --- | --- |
| Function | `bt_ordinate()` in [R/ordinate-evaluate.R](../../R/ordinate-evaluate.R) |
| Refers to | [`.chen_weight()`](dot-chen_weight.md), [`.log_normal_interval()`](dot-log_normal_interval.md), [`.ordinate_integrate()`](dot-ordinate_integrate.md), [`.ordinate_precision()`](dot-ordinate_precision.md), [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) |
| Referred to by | [`.chen_weight()`](dot-chen_weight.md), [`.log_normal_interval()`](dot-log_normal_interval.md), [`.ordinate_integrate()`](dot-ordinate_integrate.md), [`.ordinate_precision()`](dot-ordinate_precision.md), [`bt_total_budget_plan()`](bt_total_budget_plan.md), [`bt_total_budget_polar()`](bt_total_budget_polar.md) |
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
a permutation seeded by `ids` and restores row order. If a `stratum` has
fewer than 50 rows in it, add its next rows up to 50 or all of them, because
the other rows do not show that a rare stratum is missing. Estimate $`m`$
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
\mathrm E\left[\frac{w_u(X)}{q_u(X)}\mid u,y,E,A\right]=\frac{1}{Z_u}\int_{\{x:q_u(x)>0\}}w_u(x)\,dx=\frac1{Z_u}.
```

The code sets `adjustment` to log proposal minus log sampled kernel, giving

```math
D_i=q_{u_i}(z_i)J_i\,w_{u_i}(x_i)/q_{u_i}(x_i).
```

The proposal uses the bounds alone to describe support, so mass
in an interior gap reduces the expected contribution proportionally.
The conditional second moment is the squared qCMDE contribution
times $`\int w_u^2/p_u`$. Poor overlap can make it infinite.
[`.chen_weight()`](dot-chen_weight.md) fits on all non-direct draws, including the ones
evaluated. The fixed-proposal identity gives no finite-sample
unbiasedness guarantee for this fit. Its uncertainty is omitted.
Without a fitted proposal, because of `proposal` or in a small stratum, use
the conditional density itself, $`w_u=q_u/Z_u`$, which gives step 2
and the smallest variance.

**Step 4.** The `direct` mask skips normalization and proposal fitting. At a
finite log Jacobian, a nonmissing `log_density` from `inverse` gives
$`\log D_i`$ on the reported scale even for unmarked rows, and is
required for marked rows. For other feasible inverses add the log
Jacobian once to the log kernel plus the adjustment. The inverse
may supply the log kernel at $`z_i`$.
With $`b=\max_i\log D_i`$ (`peak`) and $`v_i=D_i e^{-b}`$
(`scaled`), average all selected rows:

```math
\log\widehat f(t)=\log\widehat m+b+\log\bar v.
```

All zero terms give zero density and undefined relative precision.
If stratum $`g`$ has $`N_g`$ of the $`n`$ active rows and $`k_g`$ of the
$`k`$ selected ones, multiply its $`D_i`$ by $`(N_g/k_g)(k/n)`$
(`row_weight`). The average is then $`\sum_g(N_g/n)\bar D_g`$, the
stratified estimate of the average of all rows.

**Step 5.** Pool scales within `stratum`. Initially integrate the whole support
unless gaps or peaks suggest cuts. Only this partitioned pass
retries finite pieces on log distance to an end. The error must be
nonfinite or at least 0.005 and the support boundary within 0.05
piece widths. Bisect if both ends qualify. For each such interval
$`(a,b)`$ use $`v>0`$ and

```math
x=a+(b-a)e^{-v}\quad\text{or}\quad x=b-(b-a)e^{-v},\qquad |dx/dv|=(b-a)e^{-v}.
```

Sum masses and weight errors by mass share, flagging pieces with
share at least 0.01 and error at least 0.05. Further retries can
widen the scale or separate the peak from its tails. Compare masses
to guard against losing a resolved peak.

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
computes masses to check, over the selected rows with a fitted proposal
and with the weights of step 4,

```math
\left|\operatorname{mean}_i[w_{u_i}(x_i)\widehat Z_i/q_{u_i}(x_i)]-1\right|.
```

This diagnostic never rescales the estimate. qCMDE checks the
largest row error, and so does IWMDE for its rows without a fitted
proposal, taking the larger of both checks. Both methods report the largest quadrature
discrepancy and raise both diagnostics to at least the largest
`quadrature_error` from `inverse`.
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

With strata it is the root of $`\sum_gN_g^2(1-k_g/N_g)s_g^2/k_g`$
relative to $`\sum_gN_g\bar v_g`$. The frequencies of the strata vary along the
whole chains. So apply [`.ordinate_precision()`](dot-ordinate_precision.md) to a sequence of all
rows (`sequence`) with the mean of its stratum in each row, plus
$`N_g/k_g`$ times the deviation in the selected rows. Its effective
size cannot exceed $`k`$.
The largest share is $`\max v_i/\sum v_i`$.

## What must not change

* Normalize kernels on the original support. Keep zero contributions
  in the average and the same rows at every evaluation point.
* `exact` requires Gaussian normalization for every selected row and
  no use of a direct density. It does not certify the posterior average.

## Decisions

None recorded

## Checks

* `maths/checks/conditional-ordinates.wl`
* `tests/testthat/test-maths-draws.R`
* `tests/testthat/test-phase-ab-contracts.R`
