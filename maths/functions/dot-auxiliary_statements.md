<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Centered sampling of a normal innovation

| | |
| --- | --- |
| Function | `.auxiliary_statements()` in [R/regression.R](../../R/regression.R) |
| Refers to | [`.bridge_binding()`](dot-bridge_binding.md), [`bt_law_jags()`](bt_law_jags.md) |
| Referred to by | [`bt_regression()`](bt_regression.md) |
| Name also occurs in | `bt_regression()` |

## Model and estimand of a centered auxiliary

Conditional on the model parameters, let $`z\sim N(0,1)`$ and
$`u=\mu+s z`$ for $`s>0`$. Sample the physical value $`u`$
while retaining the standard normal innovation for output and evidence.

## Derivation

**Step 1.** The inverse is $`z=(u-\mu)/s`$ with derivative $`1/s`$.
Thus the density at `chart$node` is

```math
p(u\mid\mu,s)=\frac{1}{s\sqrt{2\pi}}\exp[-(u-\mu)^2/(2s^2)].
```

Emit `dnorm` with mean `chart$mean` and precision $`s^{-2}`$.

**Step 2.** Store the inverse in `nodes[i]`. Replay reconstructs $`u`$.
In innovation coordinates $`du=s\,dz`$ cancels the density's
$`1/s`$, leaving the standard normal law for [`.bridge_binding()`](dot-bridge_binding.md).

## What must not change

The center and scale cannot depend on this innovation. An uncharted
auxiliary keeps its law from [`bt_law_jags()`](bt_law_jags.md).

## Decisions

None recorded

## Checks

`maths/checks/regression-inputs.wl` and `tests/testthat/test-auxiliary-charts.R`
