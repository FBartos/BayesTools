<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Beta density on the logit scale

Provides a primitive for [`bt_model()`](bt_model.md) when an untruncated Beta shape
is below one half.

| | |
| --- | --- |
| Function | `.beta_logit_code()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`bt_model()`](bt_model.md) |
| Referred to by | [`.compile_model()`](dot-compile_model.md), [`bt_law_jags()`](bt_law_jags.md) |
| Name also occurs in | `.compile_model()`, `.structured_plan()` |

## Model and estimand of the sampled log odds

For $`P\sim\mathrm{Beta}(a,b)`$ sample $`Z=\log[P/(1-P)]`$
and expose $`P=\mathrm{logistic}(Z)`$.

## Derivation

**Step 1.** Multiplying the Beta density by $`dP/dZ=P(1-P)`$ increments
both exponents. The `dbtbetalogit` node uses `alpha` and `beta` in

```math
\log f_Z(z)=a\log P+b\log(1-P)-\log B(a,b).
```

**Step 2.** Its second derivative is $`-(a+b)P(1-P)`$. The density is
log-concave even when the Beta density diverges at an endpoint.
For independent unit-rate Gamma draws of shapes $`a,b`$, the log
ratio gives the same draw since their first share is Beta.

## What must not change

Keep both shape increments and the beta constant. Preserve the logit
itself when the probability rounds to an endpoint.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`, `maths/checks/scalar-laws.wl`
