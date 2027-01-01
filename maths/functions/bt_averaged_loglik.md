<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integration over shared normal effects

Averages a likelihood supplied by a package at values of the effects.

| | |
| --- | --- |
| Function | `bt_averaged_loglik()` in [R/averaged-loglik.R](../../R/averaged-loglik.R) |
| Refers to | none |
| Referred to by | [`bt_deleted_loglik()`](bt_deleted_loglik.md) |
| Name also occurs in | none |

## Model and estimand of the averages

At each draw let $`z\sim N(0,I_r)`$ and let $`l_s(z)`$ be the log likelihoods of `log_lik`. The target is

```math
I_s=\log\int\varphi_r(z)\,e^{l_s(z)}\,dz.
```

## Derivation

**Step 1.** The Gaussian working model $`r_i=w_i^\top z+\epsilon_i`$ with $`\epsilon_i\sim N(0,1)`$ and powers $`p_i`$ gives

```math
P=I+\sum_i p_iw_iw_i^\top,\qquad c=P^{-1}\sum_i p_iw_ir_i.
```

It only places the nodes.

**Step 2.** One effect: the trapezoidal rule with nodes $`c+kh`$. For an integrand analytic in a strip of half width $`d`$ its
error is of order $`e^{-2\pi d/h}`$, and for a normal factor of SD $`\sigma`$ of order
$`e^{-2\pi^2\sigma^2/h^2}`$. Normal probabilities of row $`i`$ change on the scale $`1/|w_i|`$. Therefore

```math
h=\min\{.84P^{-1/2},.7/\max_i|w_i|\}.
```

`.line_average()` adds nodes on each side until every integrand decreases and is below
$`e^{-20}`$ of its maximum.

**Step 3.** Several effects: $`w_i^\top z`$ depends on the projection of $`z`$ on the span of the rows. `.effect_basis()` has its
orthonormal basis $`B`$, and the other directions integrate to one. With nodes $`u_t`$ of the standard normal and
$`z=c+Lu`$, $`LL^\top=P^{-1}`$, `.lattice_average()` averages the importance ratios

```math
e^{l_s(z_t)}|L|\,\varphi(z_t)/\varphi(u_t).
```

The probabilities of $`u_t`$ are the fractional parts of $`t\sqrt{p_j}`$ with primes $`p_j`$, shifted by draw. After
the first 64 nodes $`c`$ and $`LL^\top`$ are the weighted moments of the nodes, unless more than half of them
are effective. Four interleaved parts of the nodes
give the standard error, and draws with an error above .05 double their nodes up to 4096.

## What must not change

All columns of `log_lik` use the same nodes. The nodes never use or change the random number generator of the session.

## Decisions

`2027-01-01-loo-averages-over-effects`

## Checks

`tests/testthat/test-averaged-loglik.R`
