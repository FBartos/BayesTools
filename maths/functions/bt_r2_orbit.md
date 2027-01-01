<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coordinates of an R-squared orbit

Binds primitive prior IDs to the joint proposal in [`orbit_proposal()`](bt__orbit_proposal.md).

| | |
| --- | --- |
| Function | `bt_r2_orbit()` in [R/orbit.R](../../R/orbit.R) |
| Refers to | [`bt::orbit_proposal()`](bt__orbit_proposal.md) |
| Referred to by | [`bt::orbit_proposal()`](bt__orbit_proposal.md) |
| Name also occurs in | `bt_sampler_program()`, `src/orbit.h` |

## Model and estimand of the declared orbit

Given the gates and other coordinates, let $`r\sim\mathrm{Beta}(a,b)`$
be independent of the mutually independent amounts
$`X_j\sim\mathrm{Gamma}(\alpha_j,1)`$. For open indicators $`z_j`$
the proposal preserves the active variance

```math
W=\frac{r}{1-r}\frac{\sum_j z_j X_j}{\sum_j X_j},
```

and the relative open amounts when any are open. The corrected step
must preserve the product of those priors times the full likelihood.

## Derivation

1. Read `a` and `b` from the direct `r2` site and `alpha` from the
   unit-rate Gamma sites in `amounts` order. Resolve `gates` in that
   order. A missing key means always open and a repeated key gives
   the same indicator to several amounts.
2. The conditional law and Jacobian in [`orbit_proposal()`](bt__orbit_proposal.md) give prior
   reversibility at fixed $`W`$. Only the common scale changes if
   all are open. With none open redraw the independent priors.

## What must not change

The sites themselves stay ungated. Other observations may depend on
individual amounts or on $`r`$, so keep the full likelihood ratio.

## Decisions

None recorded

## Checks

* `tests/testthat/test-orbit.R`
* `maths/checks/covariance-orbit.wl`
