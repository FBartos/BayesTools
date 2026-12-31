<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Calibrated effect and heterogeneity priors

Retrieves the scalar calibration named in the informed prior help.

| | |
| --- | --- |
| Function | `prior_informed()` in [R/informed.R](../../R/informed.R) |
| Refers to | [`prior()`](prior.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of a prior conditional on field and measure

The target is the stored prior for a meta-analytic effect $`\delta`$
or between-study SD $`\tau`$ on the specified measure. Medicine uses
the Cochrane calibrations of Bartos and colleagues for standardized
differences or binary and time-to-event outcomes. Psychology uses
the van Erp heterogeneity or Oosterwijk effect calibration.

## Derivation

1. For medicine select `row` by `name` and `type`. With entries
   $`(s,\nu,a,b)`$ in order, the effect is $`\delta=sT_\nu`$
   for a standard Student variable. For risk differences the
   heterogeneity law is $`N(a,b^2)`$ conditioned on nonnegative
   values. Otherwise $`1/\tau\sim\mathrm{Gamma}(a,\mathrm{rate}=b)`$.
2. For psychology use $`1/\tau\sim\mathrm{Gamma}(1,\mathrm{rate}=0.15)`$
   or the law of $`0.35+0.102T_3`$ conditional on being positive.
   [`prior()`](prior.md) supplies the corresponding truncation normalizer.
3. Record the canonical role, metric, source key and revision in
   `provenance`. The lookup does not estimate parameters from new data.

## What must not change

Medicine uses the requested metric and role. A psychology name fixes
both the SMD metric and the role, overriding `type` and `parameter`.
Missing calibrations cannot be replaced by pooled estimates.

## Decisions

None recorded

## Checks

`tests/testthat/test-informed.R`
