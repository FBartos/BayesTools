<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Bridge fixed point and uncertainty of log evidence

Solves the normal or symmetrized bridge equation for [`.bridge_solve()`](dot-bridge_solve.md).
See Gronau et al. (2017), A tutorial on bridge sampling, equations 12 and 13.

| | |
| --- | --- |
| Function | `bt::solve_bridge_core()` in [src/bt_bridge_core.h](../../src/bt_bridge_core.h) |
| Refers to | [`.bridge_solve()`](dot-bridge_solve.md) |
| Referred to by | [`.bridge_product_estimate()`](dot-bridge_product_estimate.md), [`.bridge_solve()`](dot-bridge_solve.md) |
| Name also occurs in | `src/api.cpp`, `src/bt_bridge_core.h` |

## Model and estimand of the marginal likelihood and its Monte Carlo error

For data $`y`$, let $`f`$ be the joint density of data and parameters
after transformation, $`Z=\int f`$ the marginal likelihood, and
$`p=f/Z`$ the posterior. Integration includes summation over states.
Given $`n`$ held-out posterior rows and $`m`$ independent rows from
a trained proposal $`q`$, estimate $`\log Z`$ and its sampling SD
conditional on that proposal. The distributions must overlap.

## Derivation

**Step 1.** For a common bridge function $`h`$, both expectations integrate
the same product up to $`Z`$. With trial evidence $`t=e^B`$ use

```math
Z=\frac{E_q[fh]}{E_p[qh]},\qquad h_t=(nf+mtq)^{-1}.
```

The sample fixed point sets $`t=\overline{fh_t}_q/\overline{qh_t}_p`$.

**Step 2.** Write $`c=\log(n/m)`$, $`\ell=\log(f/q)`$ and $`S`$ for the logistic
function. The proposal and posterior terms are respectively

```math
A=nfh_t=S(\ell-B+c),\qquad D=mtqh_t=S(B-\ell-c).
```

Thus solve $`r(B)=\log\bar A_q-\log\bar D_p-c=0`$.
A proposal where $`f=0`$ contributes zero to $`\bar A_q`$.
A posterior row where $`q=0`$ contributes zero to $`\bar D_p`$.
Both still count in the means.

**Step 3.** Set $`B=\mathrm{offset}+b`$, centering on the covered posterior median.
Each side subtracts its peak log weight before exponentiating. Adding
the peak back to the log mean recovers `log_mean`. Differentiating gives

```math
-r'(B)=\frac{\overline{A(1-A)}_q}{\bar A_q}+\frac{\overline{D(1-D)}_p}{\bar D_p}=s.
```

Update `b` by $`r/s`$ inside the bracket, otherwise bisect.

**Step 4.** Linearize the root, $`\delta B\simeq\delta r/s`$. Linearizing each
log mean gives normalized scores $`U=D/\bar D_p`$ and $`V=A/\bar A_q`$.
For `first` $`=a=\mathrm{MCSE}(\bar U)^2`$ from `chain_mean_mcse()`
with the observed normalization held fixed, independent sampling gives

```math
\widehat{\mathrm{SE}}(B)=\sqrt{a+\mathrm{var}(V)/m}/s,\qquad N_{\mathrm{eff}}=\min(n,\mathrm{var}(U)/a).
```

Use sample variances, ESS $`n`$ when $`a=0`$, and zero proposal
contribution for a singleton. No uncertainty in the fitted map is included.

**Step 5.** The pooled mean `overlap` and effective crossover count are

```math
O=4\frac{m\overline{A(1-A)}_q+n\overline{D(1-D)}_p}{m+n},\qquad C=\min(n,m)O/2.
```

At equal sizes and the population root, $`A=p/(p+q)`$. Require
$`C\ge1`$ and $`s>0`$ for a log estimate, and $`|r|\le\mathrm{tol}`$
for convergence. Usability also needs finite error, positive posterior
score mass in each chain and finite ESS at least $`\min(10,n/4)`$.

## What must not change

Keep the sign and both occurrences of the sample size correction.
Keep uncovered rows in `right.score` on the original timeline. A finite
iterate alone does not establish convergence or adequate sampling.

## Decisions

None recorded

## Checks

* `maths/checks/bridge-identities.wl`
* `tests/testthat/test-maths-evidence.R`
* `tests/testthat/test-bridge-native.R`
* `tests/testthat/test-product-space-bridge.R`
