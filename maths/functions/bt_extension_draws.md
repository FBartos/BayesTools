<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Additional draws per chain

Convert the growth request into an automatic extension.

| | |
| --- | --- |
| Function | `bt_extension_draws()` in [R/autofit.R](../../R/autofit.R) |
| Refers to | [`bt_autofit()`](bt_autofit.md), [`bt_check_convergence()`](bt_check_convergence.md) |
| Referred to by | [`bt_autoextend()`](bt_autoextend.md) |
| Name also occurs in | `bt_autoextend()` |

## Model and estimand of the extension size

With $`n`$ retained draws per chain and `growth` $`g\ge1`$ from
[`bt_check_convergence()`](bt_check_convergence.md), aim for $`gn`$ draws in total per chain.
Return an increment with a ten percent margin subject to the limits
in [`bt_autofit()`](bt_autofit.md).

## Derivation

**Step 1.** Inflate the shortfall $`n(g-1)`$. Round `target` to six decimal
places before rounding up to hundreds.

**Step 2.** Round the cap down to hundreds and apply the minimum last.

```math
t=\mathrm{round}(1.1 n(g-1),6),\qquad \Delta n=\max(1000,100\min(\lceil t/100\rceil,\lfloor 2n/100\rfloor)).
```

## What must not change

The minimum takes precedence even when $`2n<1000`$.
An infinite request still gives a finite increment.

## Decisions

None recorded

## Checks

`tests/testthat/test-autofit.R`.
