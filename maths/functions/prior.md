<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scalar priors and their parameters

Defines the base laws for [`bt_log_density()`](bt_log_density.md), [`bt_cdf()`](bt_cdf.md), [`bt_quantile()`](bt_quantile.md) and
[`bt_law_jags()`](bt_law_jags.md). The parameter order is that of `prior()` in the scalar law help.

| | |
| --- | --- |
| Function | `prior()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`.moment_density()`](dot-moment_density.md), [`bt_cdf()`](bt_cdf.md), [`bt_law_jags()`](bt_law_jags.md), [`bt_log_density()`](bt_log_density.md), [`bt_mixture()`](bt_mixture.md), [`bt_quantile()`](bt_quantile.md), [`prior_jeffreys()`](prior_jeffreys.md) |
| Referred to by | [`.law_context()`](dot-law_context.md), [`.moment_density()`](dot-moment_density.md), [`bt::normal::Rescaled::operator()`](bt__normal__Rescaled__operator.md), [`bt::normal::Scale::log_density()`](bt__normal__Scale__log_density.md), [`bt_law_info()`](bt_law_info.md), [`bt_law_jags()`](bt_law_jags.md), [`bt_log_density()`](bt_log_density.md), [`bt_tail_index()`](bt_tail_index.md), [`prior_informed()`](prior_informed.md) |
| Name also occurs in | `.absorb_shares()`, `.atom_mixture()`, `.auxiliary_statements()`, `.bridge_log_target()`, `.bridge_state_binding()`, `.bt_apply_style_overrides()`, `.bt_build_gg_layers()`, `.bt_render_base()`, `.budget_simulation()`, `.check_gaussian_model()`, `.complement_law()`, `.configuration_laws()`, `.correlation_law()`, `.gate_check()`, `.gate_log_mass()`, `.gate_open_cells()`, `.gate_pattern_mass()`, `.gate_priors()`, `.gate_table_mass()`, `.hold_draws()`, `.joint_region()`, `.lattice_average()`, `.log_smoothed_density()`, `.model_space()`, `.ordered_eval_component()`, `.ordered_sum_law()`, `.reduce_linear_component()`, `.region_expression()`, `.sampler_normal()`, `.share_factor()`, `.share_law()`, `.simulate_budget_contrast()`, `.structured_bridge()`, `.structured_plan()`, `.structured_simulation()`, `.test_partition()`, `.test_piece()`, `as_bt_plot_spec.bt_law()`, `bt_correlation_factor()`, `bt_covariance()`, `bt_density_ratio()`, `bt_gate_draws()`, `bt_gate_inclusion()`, `bt_gate_probability()`, `bt_gate_sum()`, `bt_gaussian_sampler()`, `bt_hypothesis_source()`, `bt_linear_coordinates()`, `bt_node_law()`, `bt_prepare_plot.bt_law()`, `bt_program()`, `bt_program_law()`, `bt_r2_budget()`, `bt_r2_coefficients()`, `bt_r2_law()`, `bt_r2_probability()`, `bt_r2_sds()`, `bt_random_law()`, `bt_regression()`, `bt_resolve_layout()`, `bt_shape_ordinate()`, `bt_test()`, `bt_total_budget()`, `bt_total_budget_plan()`, `bt_total_budget_polar()`, `bt_variance_allocation()`, `combine_plots()`, `lines.bt_law()`, `plot.bt_law()`, `prior_R2()`, `prior_factor()`, `prior_g()`, `prior_informed()`, `prior_jeffreys()`, `src/bt_sampler_plan.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/effect_moves.h`, `src/gate-dilution.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of a prior before observing data

Let $`X_0`$ have density $`f`$ and CDF $`F`$. For effective limits
$`L,U`$ the declared law is $`X_0\mid L\le X_0\le U`$. Its moments, when
finite, follow from the incomplete raw moments

```math
M_k=\int_L^U x^k f(x)\,dx,\qquad E[X^k]=M_k/M_0,\qquad \mathrm{Var}(X)=M_2/M_0-(M_1/M_0)^2.
```

For a point at $`m`$ use unit mass there, with moment $`m^k`$.
The weight belongs to model comparisons and component choice in [`bt_mixture()`](bt_mixture.md).
It does not enter $`M_0`$. Improper densities are defined by [`prior_jeffreys()`](prior_jeffreys.md).

## Derivation

**Step 1.** Intersect `truncation` with `support` to get `lower` and `upper`.
The registry supplies the following untruncated laws. Write
$`z=(x-m)/s`$, with location $`m`$ and scale $`s>0`$.
For a standardized density $`h`$, substitution gives

```math
f(x)=h(z)/s,\quad F(x)=H(z),\quad Q(p)=m+sH^{-1}(p).
```

For integer $`k\ge0`$, expand $`(m+sz)^k`$ and integrate each power
between the standardized limits. The next formulas give full moments.

**Step 2.** Normal (`mean`, `sd`) uses $`h(z)=\exp(-z^2/2)/\sqrt{2\pi}`$ and
$`H=\Phi`$. Student (`location`, `scale`, `df` $`\nu`$) uses

```math
h(z)=\frac{\Gamma((\nu+1)/2)}{\sqrt{\nu\pi}\Gamma(\nu/2)}(1+z^2/\nu)^{-(\nu+1)/2}.
```

`pt` and `qt` integrate and invert this density. The Cauchy has
$`\nu=1`$, so $`H(z)=1/2+\arctan(z)/\pi`$.
Laplace uses $`h(z)=e^{-|z|}/2`$. Integration on the negative side gives
$`H(z)=e^z/2`$, hence $`H^{-1}(p)=\log(2p)`$ for $`p\le1/2`$.
Reflect for the other half. Symmetry gives mean $`m`$ when it exists.
Substituting $`z^2/2`$, $`z^2/\nu`$ and $`|z|`$ respectively yields

```math
E|Z|^k=\frac{2^{k/2}\Gamma((k+1)/2)}{\sqrt\pi},\quad \frac{\nu^{k/2}B((k+1)/2,(\nu-k)/2)}{B(1/2,\nu/2)}\ (k<\nu),\quad \Gamma(k+1).
```

Thus the variances are $`s^2`$, $`s^2\nu/(\nu-2)`$ for $`\nu>2`$,
and $`2s^2`$. For nonlocal laws see [`.moment_density()`](dot-moment_density.md).

**Step 3.** For Gamma shape $`a`$ and rate $`b`$ (`rate` or reciprocal `scale`),
write $`P_a`$ for the unit-rate Gamma CDF.

```math
f(x)=b^a x^{a-1}e^{-bx}/\Gamma(a),\quad F(x)=P_a(bx),\quad Q(p)=P_a^{-1}(p)/b,\quad x>0.
```

Multiplication by $`x^k`$ raises the shape. Hence

```math
M_k=b^{-k}\frac{\Gamma(a+k)}{\Gamma(a)}[P_{a+k}(bU)-P_{a+k}(bL)]\quad(a+k>0).
```

Exponential sets $`a=1`$, giving $`F(x)=1-e^{-bx}`$.

**Step 4.** For inverse gamma set $`c=1`$, $`a`$ to `shape` and $`b`$ to `scale`.
For inverse chi set $`c=2`$, $`a=\nu/2`$, $`b=\nu s^2/2`$.
Then $`G=X_0^{-c}`$ has the preceding Gamma law. The map decreases with
derivative $`-cx^{-c-1}`$, so for $`x>0`$

```math
f(x)=\frac{c b^a}{\Gamma(a)}x^{-ca-1}e^{-b/x^c},\quad F(x)=1-P_a(b/x^c),\quad Q(p)=[b/P_a^{-1}(1-p)]^{1/c}.
```

Use the Gamma moment of order $`-k/c`$ from $`U^{-c}`$ to $`L^{-c}`$.

**Step 5.** For Beta shapes `alpha`, `beta` denoted by $`a,b`$, write $`I_x(a,b)`$
for the regularized incomplete beta function. On $`0<x<1`$,

```math
f(x)=x^{a-1}(1-x)^{b-1}/B(a,b),\quad F(x)=I_x(a,b),\quad Q(p)=I^{-1}_p(a,b).
```

Beta prime multiplies the odds by `scale` $`s`$. For $`x>0`$, the inverse
$`u=x/(s+x)`$ has derivative $`s/(s+x)^2`$. Thus

```math
f(x)=\frac{(x/s)^{a-1}}{s B(a,b)(1+x/s)^{a+b}},\quad F(x)=I_u(a,b),\quad Q(p)=sQ_B(p)/(1-Q_B(p)),
```

with Beta quantile $`Q_B`$. `far` uses $`1-u\sim\mathrm{Beta}(b,a)`$.
Multiplication by $`x^k`$ shifts the Beta shapes to $`a+k,b`$ or,
for scaled odds, $`a+k,b-k`$. Integrate between the corresponding
Beta limits and multiply the probability by the new beta constant
divided by the old one and, for odds, by $`s^k`$. These shifted-law
formulas require positive shapes. Otherwise use the defining integral.

**Step 6.** Uniform on $`[l,u]`$ has constant density $`1/(u-l)`$, linear
CDF $`(x-l)/(u-l)`$ inside and quantile $`l+p(u-l)`$.
After truncation its moment is $`(U^{k+1}-L^{k+1})/[(k+1)(U-L)]`$.
Lognormal takes $`z=(\log x-m)/s`$ with `meanlog`, `sdlog`.

```math
f(x)=\Phi'(z)/(sx),\quad F(x)=\Phi(z),\quad Q(p)=\exp(m+s\Phi^{-1}(p)).
```

Completing the square in $`k\log x-z^2/2`$ gives $`M_k`$ as
$`e^{km+k^2s^2/2}`$ times the normal probability between the log
bounds with mean $`m+ks^2`$ and SD $`s`$.

**Step 7.** A Dirichlet declaration instead records `alpha` for a simplex.
With $`A=\sum_i a_i`$, its density in the first $`d-1`$ shares is

```math
\Gamma(A)\prod_{i=1}^d [u_i^{a_i-1}/\Gamma(a_i)],\qquad u_d=1-\sum_{i<d}u_i.
```

Each share for $`d>1`$ has Beta shapes $`a_i,A-a_i`$. The compiler
binds the joint allocation, for example with `ddirch` for ordered
increments. There is no scalar CDF for the declaration.

## What must not change

Use the stated scale or rate in each family. Apply the truncation once,
including when a latent variable reverses the order of the bounds.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`, `tests/testthat/test-nonlocal-laws.R`, `tests/testthat/test-maths-laws.R`, `maths/checks/scalar-laws.wl`
