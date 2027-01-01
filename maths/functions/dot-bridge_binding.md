<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Free coordinates of a fitted model

Bind the posterior rows and prior measures for one continuous model.

| | |
| --- | --- |
| Function | `.bridge_binding()` in [R/bridge.R](../../R/bridge.R) |
| Refers to | [`.bridge_log_target()`](dot-bridge_log_target.md), [`.structured_bridge()`](dot-structured_bridge.md), [`bt_regression()`](bt_regression.md) |
| Referred to by | [`.auxiliary_statements()`](dot-auxiliary_statements.md), [`bt_bridge()`](bt_bridge.md) |
| Name also occurs in | `bt_bridge()` |

## Model and estimand of the bridge coordinates

Let $`x`$ contain one free variable per stochastic source and
$`h(x)`$ the physical parameters. For auxiliaries $`v`$ marginalized
by the caller, the joint density to integrate over $`x`$ is

```math
f(x)=\prod_j\pi_j(x_j)\int L(y\mid h(x),v)F(y,x,v)\,\pi(v\mid x)\,dv.
```

Here $`L`$ is the observation likelihood and $`F`$ the product of
replacement factors in [`bt_regression()`](bt_regression.md) (one if absent).

## Derivation

1. Take one column of `physical` per owner and retained auxiliary. Append
   `extra` on those same rows. For structured terms [`.structured_bridge()`](dot-structured_bridge.md)
   replaces dependent columns by their generating variables. Evaluate the
   likelihood at the reconstructed values without a second density for them.
2. Integrating a point law gives $`\int g(t)\,d\delta_c(t)=g(c)`$.
   Move its value to `constants` and omit its column from `block`.
3. For beta log odds $`x=\log(u/(1-u))`$, the derivative
   $`du/dx=u(1-u)`$ turns the beta law into
   $`u^a(1-u)^b/B(a,b)`$. Use the saved log odds with infinite bounds.
   [`.bridge_log_target()`](dot-bridge_log_target.md) scores these separately from `groups`, which
   collect identical laws while retaining every independent factor.

## What must not change

Omit both draws and prior factors of `integrated_auxiliary`. The callback
supplies their full integral. Restore aliases from their owners.

## Decisions

None recorded

## Checks

`tests/testthat/test-bridge.R` and `tests/testthat/test-structured-bridge.R`
