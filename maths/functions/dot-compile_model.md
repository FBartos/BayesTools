<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint prior and observation program

Compile the model sampled by [`bt_fit()`](bt_fit.md) and the observation equations
needed to score physical parameter values.

| | |
| --- | --- |
| Function | `.compile_model()` in [R/model.R](../../R/model.R) |
| Refers to | [`.beta_logit_code()`](dot-beta_logit_code.md), [`bt_bridge()`](bt_bridge.md), [`bt_fit()`](bt_fit.md), [`bt_gate_prior()`](bt_gate_prior.md), [`bt_law_jags()`](bt_law_jags.md), [`prior_jeffreys()`](prior_jeffreys.md) |
| Referred to by | [`bt_fit()`](bt_fit.md), [`bt_gate_prior()`](bt_gate_prior.md), [`bt_model()`](bt_model.md), [`bt_regression()`](bt_regression.md) |
| Name also occurs in | `bt_model()`, `bt_regression()` |

## Model and estimand of the compiled posterior

Write $`g`$ for the raw gate pattern and $`u`$ for the selected
prior sources, including auxiliary variables. Let $`h_g(u)`$ give
the model parameters. Conditional on the supplied data and design,
the target with respect to gate masses and source measures is

```math
p(g,u\mid y)\propto p(g)\,\pi_g(u)\,F(y,g,u)\,L(y\mid h_g(u)).
```

Here $`\pi_g`$ contains the declared priors, including any joint
structured laws. $`F=1`$ unless `improper` replaces a prior statement.
The observation score for replay is $`\log L`$, with its constants.

## Derivation

**Step 1.** For a scalar group with alternative and null weights $`a,b`$,
solve $`p/(1-p)=a/b`$. Store
$`p=\mathrm{logit}^{-1}(\log a-\log b)`$ in `mass` once per
group. Set $`p=1`$ without a null. `.structured_plan()` supplies
the gates and joint sources for structured groups.

**Step 2.** Draw both proper branches and set
$`\theta_j=g_k u_{j1}+(1-g_k)u_{j0}`$. Integrating the unused
branch gives one. `declare` uses [`bt_law_jags()`](bt_law_jags.md) or `.mixture_code()`,
whose component index selects a law within the branch.
[`.beta_logit_code()`](dot-beta_logit_code.md) supplies saved log odds for sparse beta laws.
An alias simply copies its owner.

**Step 3.** For each joint gate prior, let $`r(g)`$ be the product of reference
Bernoulli masses and $`p(g)`$ the desired raw mass on its gates.
Without `stride`, [`bt_gate_prior()`](bt_gate_prior.md) leaves the independent reference
unchanged. Otherwise read `ratio` at cell $`1+g^\top\mathrm{stride}`$.
Observing `btGateAccepted` equal to one changes the program mass to

```math
r(g)\frac{p(g)}{M r(g)}=p(g)/M,\qquad M=\max_g p(g)/r(g).
```

The common constant cancels in the posterior. Replay omits this
artificial observation and evidence uses the normalized gate prior.

**Step 4.** For an ungated improper source $`x`$, [`prior_jeffreys()`](prior_jeffreys.md) declares
$`k(x)=1`$ on the line for location, or $`1/x`$ for scale and
$`\sqrt{\psi_1(x)-1/x}`$ for gamma shape on $`x>0`$, where
$`\psi_1`$ is trigamma. Replace the JAGS statement by one of
density $`k(x)F_j`$. For example `dbtreciprocal(c)` contributes
$`-\log x+\log c`$ for positive $`c`$. Thus
$`F=\prod_j F_j`$. The [`bt_bridge()`](bt_bridge.md) callback must include $`F`$
inside any integral over variables on which it depends.

**Step 5.** Prepend `code` to the supplied model body. When a separate graph is
needed, `replay` or `physical_replay` binds the physical inputs and
reconstructs any centered auxiliaries. The writable normal nodes
contribute no density to the observation score.

## What must not change

A group's reference odds enter once regardless of its dimension.
Keep prior factors separate from observed data and preserve the original
observation equations when the sampling likelihood uses latent variables.

## Decisions

None recorded

## Checks

`tests/testthat/test-gate-prior.R`, `tests/testthat/test-jeffreys.R`
and `tests/testthat/test-maths-regression.R`
