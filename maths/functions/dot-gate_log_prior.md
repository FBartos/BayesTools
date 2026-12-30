<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior factors for changing gates

Weights configurations in [`.configuration_laws()`](dot-configuration_laws.md).

| | |
| --- | --- |
| Function | `.gate_log_prior()` in [R/gaussian-ordinate.R](../../R/gaussian-ordinate.R) |
| Refers to | [`.configuration_laws()`](dot-configuration_laws.md), [`.gate_log_mass()`](dot-gate_log_mass.md) |
| Referred to by | [`.configuration_laws()`](dot-configuration_laws.md) |
| Name also occurs in | `.configuration_laws()` |

## Model and estimand of gate weights

Given the remaining gates $`r`$ in a draw, the prior weight of a
candidate $`c`$ is proportional to $`P(C=c,R=r)`$. Only log
differences for the same set of changed gates are required.

## Derivation

**Step 1.** Independent gates of probability $`p_j`$ contribute to `own`

```math
\sum_{j\ \mathrm{set}}[c_j\log p_j+(1-c_j)\log(1-p_j)].
```

**Step 2.** For shared priors overwrite only the specified gates in `states`.
Add the log joint mass from [`.gate_log_mass()`](dot-gate_log_mass.md) once per distinct
state. The conditional denominator $`P(R=r)`$ cancels in ratios.

## What must not change

Keep the observed states of other gates, including the total gate.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-ordinate.R`
