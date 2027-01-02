<!-- Generated from the code by maths-pages.R. -->
# Models, estimands and derivations of BayesTools

Edit the documentation above each definition in the source files.

**Refers to** and **Referred to by** link functions and descriptors named in documentation.
**Name also occurs in** searches by name. It does not identify calls.
It lists R functions whose bodies or defaults contain the symbol or exact string
(also with a `C_` prefix) and native files containing the unqualified word.

## R/allocation.R

| Name | Computes |
| --- | --- |
| [`bt_variance_allocation()`](functions/bt_variance_allocation.md) | Nested allocations of random-effect variance |

## R/autofit.R

| Name | Computes |
| --- | --- |
| [`bt_check_convergence()`](functions/bt_check_convergence.md) | Failure and growth of the retained sample |
| [`bt_extension_draws()`](functions/bt_extension_draws.md) | Additional draws per chain |
| [`bt_autoextend()`](functions/bt_autoextend.md) | Stopping rule for sample extension |
| [`bt_autofit()`](functions/bt_autofit.md) | Warm-up screening before posterior sampling |

## R/averaged-loglik.R

| Name | Computes |
| --- | --- |
| [`bt_averaged_loglik()`](functions/bt_averaged_loglik.md) | Integration over shared normal effects |

## R/bridge-product.R

| Name | Computes |
| --- | --- |
| [`.bridge_discrete_partition()`](functions/dot-bridge_discrete_partition.md) | Discrete prior mass of each visited model |
| [`.bridge_declared_states()`](functions/dot-bridge_declared_states.md) | Size and support of the declared state space |
| [`.bridge_discrete_diagnostics()`](functions/dot-bridge_discrete_diagnostics.md) | Exploration of discrete posterior states |
| [`.bridge_state_binding()`](functions/dot-bridge_state_binding.md) | Integration measure within one state |
| [`.bridge_product_estimate()`](functions/dot-bridge_product_estimate.md) | Marginal likelihood over a union of model states |

## R/bridge-root.R

| Name | Computes |
| --- | --- |
| [`.bridge_solve()`](functions/dot-bridge_solve.md) | Report a bridge root and its relative error |

## R/bridge-score.R

| Name | Computes |
| --- | --- |
| [`.bridge_log_target()`](functions/dot-bridge_log_target.md) | Joint density in free model coordinates |
| [`.bridge_scores()`](functions/dot-bridge_scores.md) | Normal and Warp-III log density ratios |

## R/bridge-space.R

| Name | Computes |
| --- | --- |
| [`.bridge_forward()`](functions/dot-bridge_forward.md) | Unconstrained bridge coordinates |
| [`.bridge_space()`](functions/dot-bridge_space.md) | Gaussian proposal from the training draws |

## R/bridge.R

| Name | Computes |
| --- | --- |
| [`.bridge_binding()`](functions/dot-bridge_binding.md) | Free coordinates of a fitted model |
| [`bt_bridge()`](functions/bt_bridge.md) | Evidence of a declared model |
| [`bt_bridge_draws()`](functions/bt_bridge_draws.md) | Evidence from external chains |
| [`.bridge_estimate()`](functions/dot-bridge_estimate.md) | Bridge integral in unconstrained coordinates |

## R/budget.R

| Name | Computes |
| --- | --- |
| [`bt_gate_mean()`](functions/bt_gate_mean.md) | Marginal inclusion probability |
| [`bt_gate()`](functions/bt_gate.md) | Prior for an optional term |
| [`bt_rescale()`](functions/bt_rescale.md) | Change the scale of a prior |
| [`prior_R2()`](functions/prior_R2.md) | Prior allocation of explained variance |

## R/cells.R

| Name | Computes |
| --- | --- |
| [`bt_term_cells()`](functions/bt_term_cells.md) | Contrasts of the cells of one term |

## R/coefficient-coding.R

| Name | Computes |
| --- | --- |
| [`bt_coefficients()`](functions/bt_coefficients.md) | Reported coefficients of a design |
| [`bt_random_coefficients()`](functions/bt_random_coefficients.md) | Reported SDs and correlations of random coefficients |
| [`bt_random_law()`](functions/bt_random_law.md) | Priors of reported random coefficients |

## R/covariance.R

| Name | Computes |
| --- | --- |
| [`bt_covariance()`](functions/bt_covariance.md) | Covariance of random coefficients in observation order |
| [`.structured_factor()`](functions/dot-structured_factor.md) | Triangular factor of a one-parameter correlation |
| [`bt_correlation_factor()`](functions/bt_correlation_factor.md) | Correlation loadings with a shared switch |

## R/deleted-loglik.R

| Name | Computes |
| --- | --- |
| [`bt_deleted_loglik()`](functions/bt_deleted_loglik.md) | Density of an observation given the others with the same effect |

## R/density-ratio.R

| Name | Computes |
| --- | --- |
| [`bt_draws_log_density()`](functions/bt_draws_log_density.md) | Posterior height from continuous draws |
| [`bt_density_ratio()`](functions/bt_density_ratio.md) | Savage-Dickey evidence for a point null |

## R/derived-law.R

| Name | Computes |
| --- | --- |
| [`bt_derived_law()`](functions/bt_derived_law.md) | Prior of a function of independent coordinates |

## R/design-R.R

| Name | Computes |
| --- | --- |
| [`.r_coding()`](functions/dot-r_coding.md) | Term-specific factor columns in R formulas |
| [`.r_shift()`](functions/dot-r_shift.md) | Expressing a lower product across R contrast bases |
| [`bt_factor_contrasts()`](functions/bt_factor_contrasts.md) | Contrasts of the factors of a formula |

## R/design-smooths.R

| Name | Computes |
| --- | --- |
| [`.smooth_basis()`](functions/dot-smooth_basis.md) | Penalized and unpenalized spline coordinates |

## R/design-transforms.R

| Name | Computes |
| --- | --- |
| [`.transform_bind()`](functions/dot-transform_bind.md) | Predictor calls conditional on the training data |

## R/design.R

| Name | Computes |
| --- | --- |
| [`.design_codes()`](functions/dot-design_codes.md) | Factor coefficients in the declared basis |
| [`.design_matrix()`](functions/dot-design_matrix.md) | Product columns and averages over factor levels |
| [`.design_moments()`](functions/dot-design_moments.md) | Training means and sample standard deviations |
| [`bt_design()`](functions/bt_design.md) | Training basis for a regression predictor |
| [`bt_grid()`](functions/bt_grid.md) | Reference rows for a term |
| [`bt_basis()`](functions/bt_basis.md) | Coefficients in original predictor units |
| [`bt_restrictions()`](functions/bt_restrictions.md) | Effects that a formula fixes at zero |
| [`bt_original_design()`](functions/bt_original_design.md) | Completion of the original predictor basis |

## R/evidence.R

| Name | Computes |
| --- | --- |
| [`logml.bt_bridge_result()`](functions/logml.bt_bridge_result.md) | Scalar log evidence across repetitions |
| [`bt_bridge_error_measures()`](functions/bt_bridge_error_measures.md) | Precision of individual bridge estimates |
| [`bf.bt_bridge_result()`](functions/bf.bt_bridge_result.md) | Bayes factors from paired evidence estimates |
| [`post_prob.bt_bridge_result()`](functions/post_prob.bt_bridge_result.md) | Posterior model probabilities by repetition |
| [`as.data.frame.bt_bf_repetitions()`](functions/as.data.frame.bt_bf_repetitions.md) | Spread of repeated Bayes factors |

## R/expressions.R

| Name | Computes |
| --- | --- |
| [`bt_affine()`](functions/bt_affine.md) | Affine coordinates of a hypothesis |

## R/gate-prior.R

| Name | Computes |
| --- | --- |
| [`bt_gate_prior()`](functions/bt_gate_prior.md) | Joint prior on inclusion configurations |
| [`bt_gate_probability()`](functions/bt_gate_probability.md) | Marginal probabilities of effective switches |
| [`.gate_log_mass()`](functions/dot-gate_log_mass.md) | Prior log mass on sampler states |
| [`bt_gate_sum()`](functions/bt_gate_sum.md) | Distribution of a sum over open gates |
| [`bt_model_inclusion()`](functions/bt_model_inclusion.md) | Prior inclusion of the gates of a model |
| [`bt_gate_dilution()`](functions/bt_gate_dilution.md) | Determinant dilution by predictor group |

## R/gaussian-ordinate.R

| Name | Computes |
| --- | --- |
| [`.mixture_precision()`](functions/dot-mixture_precision.md) | Conditional precision in a Normal scale mixture |
| [`.conditional_priors()`](functions/dot-conditional_priors.md) | Coefficient priors under each gate state |
| [`.singular_scales()`](functions/dot-singular_scales.md) | Shared scales that can cause a pole |
| [`.gate_log_prior()`](functions/dot-gate_log_prior.md) | Prior factors for changing gates |
| [`.likelihood_draws()`](functions/dot-likelihood_draws.md) | Conditional observation weights and offsets |
| [`.configuration_laws()`](functions/dot-configuration_laws.md) | Integrated likelihood and contrast law for each configuration |
| [`bt_gaussian_ordinate()`](functions/bt_gaussian_ordinate.md) | Rao-Blackwell estimate of a regression contrast density |
| [`bt_gaussian_inclusion()`](functions/bt_gaussian_inclusion.md) | Rao-Blackwell estimate of posterior inclusion odds |

## R/gaussian-sampler.R

| Name | Computes |
| --- | --- |
| [`bt_gaussian_sampler()`](functions/bt_gaussian_sampler.md) | Posterior updates for a reduced regression |
| [`.sampler_components()`](functions/dot-sampler_components.md) | Ownership of a random variance |
| [`.sampler_intercept()`](functions/dot-sampler_intercept.md) | Direct normal intercept |
| [`.sampler_power()`](functions/dot-sampler_power.md) | Exponent of a scale primitive |
| [`.sampler_unit()`](functions/dot-sampler_unit.md) | Unit of a scale primitive |
| [`.sampler_link()`](functions/dot-sampler_link.md) | Links of scalar coefficients |
| [`.sampler_linked()`](functions/dot-sampler_linked.md) | Graph coordinates of linked coefficients |
| [`.sampler_spreads()`](functions/dot-sampler_spreads.md) | Random SDs outside the budget |
| [`.sampler_correlations()`](functions/dot-sampler_correlations.md) | Declared random correlations |
| [`.sampler_normal()`](functions/dot-sampler_normal.md) | Conditional normal declarations |
| [`.sampler_budget()`](functions/dot-sampler_budget.md) | Variance budget in sampler coordinates |

## R/gaussian.R

| Name | Computes |
| --- | --- |
| [`bt_gaussian()`](functions/bt_gaussian.md) | Reduction of Gaussian observations |
| [`bt_latent_gaussian()`](functions/bt_latent_gaussian.md) | Conditional Gaussian likelihoods for non-Gaussian observations |
| [`bt_gaussian_loglik()`](functions/bt_gaussian_loglik.md) | Normalized Gaussian log likelihood |
| [`bt_gaussian_effects()`](functions/bt_gaussian_effects.md) | Joint conditional draws of Gaussian innovations |
| [`bt_shape_ordinate()`](functions/bt_shape_ordinate.md) | Posterior ordinate of the likelihood shape |
| [`.hermite_rule()`](functions/dot-hermite_rule.md) | Standard normal quadrature |
| [`bt_group_loglik()`](functions/bt_group_loglik.md) | Marginal log likelihood of a whole group |

## R/groups.R

| Name | Computes |
| --- | --- |
| [`bt_match_groups()`](functions/bt_match_groups.md) | Shared random effects in prediction |

## R/hypothesis.R

| Name | Computes |
| --- | --- |
| [`bt_on_bounds()`](functions/bt_on_bounds.md) | Point membership at a rounded bound |
| [`.region_expression()`](functions/dot-region_expression.md) | Probability of a Boolean region |
| [`.test_piece()`](functions/dot-test_piece.md) | Evidence for a constraint against the encompassing model |
| [`.test_partition()`](functions/dot-test_partition.md) | One hypothesis against a mixture of the others |
| [`.evidence_error_pct()`](functions/dot-evidence_error_pct.md) | Relative Monte Carlo error of a Bayes factor |
| [`bt_hypothesis()`](functions/bt_hypothesis.md) | Bayes factors for point and region statements |

## R/informed.R

| Name | Computes |
| --- | --- |
| [`prior_informed()`](functions/prior_informed.md) | Calibrated effect and heterogeneity priors |

## R/jags-target.R

| Name | Computes |
| --- | --- |
| [`bt_jags_target()`](functions/bt_jags_target.md) | Observed log likelihood at physical parameters |

## R/law-display.R

| Name | Computes |
| --- | --- |
| [`bt_law_info()`](functions/bt_law_info.md) | Effective support and declared density poles |
| [`bt_transform_poles()`](functions/bt_transform_poles.md) | One-sided poles after a monotone transformation |
| [`bt_prepare_plot.bt_law()`](functions/bt_prepare_plot.bt_law.md) | Continuous and atomic parts of a prior curve |

## R/laws.R

| Name | Computes |
| --- | --- |
| [`.moment_density()`](functions/dot-moment_density.md) | Moment and inverse-moment laws |
| [`.law_context()`](functions/dot-law_context.md) | Retained probability of a truncated law |
| [`prior()`](functions/prior.md) | Scalar priors and their parameters |
| [`prior_jeffreys()`](functions/prior_jeffreys.md) | Conditional Jeffreys priors |
| [`prior_factor()`](functions/prior_factor.md) | Joint law of a factor term |
| [`bt_law_jags()`](functions/bt_law_jags.md) | JAGS representation of scalar laws |
| [`bt_log_density()`](functions/bt_log_density.md) | Log density or log mass in physical units |
| [`bt_cdf()`](functions/bt_cdf.md) | Conditional cumulative probability and both tails |
| [`bt_zero_order()`](functions/bt_zero_order.md) | Order of prior mass near zero |
| [`bt_tail_index()`](functions/bt_tail_index.md) | Existence of absolute prior moments |
| [`bt_quantile()`](functions/bt_quantile.md) | Inverse conditional CDF |
| [`bt_rng()`](functions/bt_rng.md) | Independent prior draws |
| [`.correlation_law()`](functions/dot-correlation_law.md) | Prior on the physical correlation |
| [`bt_sampler_scale()`](functions/bt_sampler_scale.md) | Normal-equivalent proposal width |
| [`bt_initial()`](functions/bt_initial.md) | Initial values of stochastic prior nodes |
| [`.beta_logit_code()`](functions/dot-beta_logit_code.md) | Beta density on the logit scale |

## R/linear-convolution.R

| Name | Computes |
| --- | --- |
| [`.convolve_pair()`](functions/dot-convolve_pair.md) | Convolution of two weighted prior coordinates |

## R/linear-coordinates.R

| Name | Computes |
| --- | --- |
| [`bt_linear_coordinates()`](functions/bt_linear_coordinates.md) | Scalar prior coordinates of a contrast |
| [`bt_law_probability()`](functions/bt_law_probability.md) | Density, strict tails and mass of an affine law |

## R/linear-exact.R

| Name | Computes |
| --- | --- |
| [`.exact_dot_matrix()`](functions/dot-exact_dot_matrix.md) | Projection of structural atoms |
| [`bt_exact_sum_prods()`](functions/bt_exact_sum_prods.md) | Signed sums of products at support boundaries |
| [`bt_law_end_asymp()`](functions/bt_law_end_asymp.md) | Leading density at a support end |

## R/linear-probability.R

| Name | Computes |
| --- | --- |
| [`bt_linear_probability()`](functions/bt_linear_probability.md) | Mixed prior law at a contrast threshold |
| [`bt_partition_cells()`](functions/bt_partition_cells.md) | Disjoint cells of a scalar law |
| [`bt_linear_partition()`](functions/bt_linear_partition.md) | Prior cells and separated structural atoms |
| [`bt_effect_probability()`](functions/bt_effect_probability.md) | Contrast prior with a shared multiplier |

## R/linear.R

| Name | Computes |
| --- | --- |
| [`.linear_states()`](functions/dot-linear_states.md) | Prior gate states of a contrast |
| [`bt_continuous_support()`](functions/bt_continuous_support.md) | Connected support of a continuous contrast |
| [`bt_linear_law()`](functions/bt_linear_law.md) | Gaussian mixture prior of a contrast |
| [`bt_test()`](functions/bt_test.md) | Point and directional tests of Gaussian contrasts |

## R/mcse.R

| Name | Computes |
| --- | --- |
| [`.long_run_variance()`](functions/dot-long_run_variance.md) | Long-run variance of a chain average |
| [`bt_mean_mcse()`](functions/bt_mean_mcse.md) | Monte Carlo standard error of the pooled mean |
| [`bt_chain_stats()`](functions/bt_chain_stats.md) | Spectral error, effective sample size and potential scale reduction |

## R/mixture.R

| Name | Computes |
| --- | --- |
| [`bt_mixture()`](functions/bt_mixture.md) | Prior components within one inclusion state |
| [`bt_spike_gate()`](functions/bt_spike_gate.md) | Inclusion implied by a zero spike |
| [`bt_components()`](functions/bt_components.md) | Joint component probabilities |
| [`.mixture_cdf_eval()`](functions/dot-mixture_cdf_eval.md) | Weighted CDF including point masses |
| [`.mixture_cdf_sign()`](functions/dot-mixture_cdf_sign.md) | Compare a mixture probability with the quantile level |
| [`.mixture_quantile()`](functions/dot-mixture_quantile.md) | Generalized inverse across jumps and gaps |

## R/model-space.R

| Name | Computes |
| --- | --- |
| [`.model_space()`](functions/dot-model_space.md) | Gate inclusion and posterior model frequencies |

## R/model.R

| Name | Computes |
| --- | --- |
| [`bt_model()`](functions/bt_model.md) | Model with shared inclusion indicators |
| [`.compile_model()`](functions/dot-compile_model.md) | Joint prior and observation program |
| [`bt_fit()`](functions/bt_fit.md) | Posterior chains of a compiled model |
| [`.bind_fit()`](functions/dot-bind_fit.md) | Inclusion and point masses of sampled rows |
| [`bt_project()`](functions/bt_project.md) | Contrasts of common posterior rows |
| [`bt_frozen()`](functions/bt_frozen.md) | Constant sampled coordinates |

## R/native-kernels.R

| Name | Computes |
| --- | --- |
| [`bt_reflect_kde()`](functions/bt_reflect_kde.md) | Reflected Gaussian kernel on a grid |
| [`bt_beta_product_log_pdf()`](functions/bt_beta_product_log_pdf.md) | Log densities of nested beta shares |

## R/orbit.R

| Name | Computes |
| --- | --- |
| [`bt_r2_orbit()`](functions/bt_r2_orbit.md) | Coordinates of an R-squared orbit |

## R/ordered-beta.R

| Name | Computes |
| --- | --- |
| [`.ordered_scaled_beta_prob()`](functions/dot-ordered_scaled_beta_prob.md) | A total multiplied by an allocation subset |
| [`.ordered_product_s_density()`](functions/dot-ordered_product_s_density.md) | Density integral on one side of zero |
| [`.ordered_affine_beta_prob()`](functions/dot-ordered_affine_beta_prob.md) | Product of a total and a shifted Beta share |

## R/ordered-boundaries.R

| Name | Computes |
| --- | --- |
| [`.ordered_law_zero_asymp()`](functions/dot-ordered_law_zero_asymp.md) | One-sided orders of a continuous total at zero |
| [`.ordered_inv_abs_moment()`](functions/dot-ordered_inv_abs_moment.md) | Reciprocal moment on one side of zero |
| [`.ordered_zero_density_onesign()`](functions/dot-ordered_zero_density_onesign.md) | Product density at zero for shares of one sign |

## R/ordered-dirichlet3.R

| Name | Computes |
| --- | --- |
| [`.ordered_dirichlet3_product_prob()`](functions/dot-ordered_dirichlet3_product_prob.md) | A total times a Dirichlet contrast with three distinct weights |

## R/ordered-eval.R

| Name | Computes |
| --- | --- |
| [`.ordered_eval_component()`](functions/dot-ordered_eval_component.md) | Prior law within one ordered gate and mixture case |
| [`.sum_ends()`](functions/dot-sum_ends.md) | Infinite densities and jumps of a sum over allocations |

## R/ordered-probability.R

| Name | Computes |
| --- | --- |
| [`.ordered_linear_probability()`](functions/dot-ordered_linear_probability.md) | Average an ordered contrast over gates and mixture components |
| [`.ordered_linear_partition()`](functions/dot-ordered_linear_partition.md) | Prior cells and point states of an ordered contrast |
| [`bt_linear_density()`](functions/bt_linear_density.md) | Prior density and probabilities of a linear contrast |

## R/ordered-rules.R

| Name | Computes |
| --- | --- |
| [`.irwin_hall_density()`](functions/dot-irwin_hall_density.md) | Density, nodes and tails for equally spaced weights |
| [`bt_gl_rule()`](functions/bt_gl_rule.md) | Gauss-Legendre integration on the unit interval |
| [`bt_beta_quad_nodes()`](functions/bt_beta_quad_nodes.md) | Integration with respect to a Beta share |

## R/ordered-simplex.R

| Name | Computes |
| --- | --- |
| [`.ordered_normal_mixture_prob()`](functions/dot-ordered_normal_mixture_prob.md) | Conditional normal integrals for ordered contrasts |
| [`.ordered_simplex_nodes()`](functions/dot-ordered_simplex_nodes.md) | Distribution of a linear combination of simplex shares |
| [`.linear_projection_plan()`](functions/dot-linear_projection_plan.md) | Ordered contributions to a prior contrast |
| [`.ordered_smooth_t_prob()`](functions/dot-ordered_smooth_t_prob.md) | Product integral near zero for a total separated from zero |
| [`.ordered_irwin_hall_product_prob()`](functions/dot-ordered_irwin_hall_product_prob.md) | Product integral for equally spaced weights |

## R/ordinate-control.R

| Name | Computes |
| --- | --- |
| [`.log_normal_interval()`](functions/dot-log_normal_interval.md) | Normal mass between support limits |
| [`.chen_weight()`](functions/dot-chen_weight.md) | Conditional working density for IWMDE |
| [`.ordinate_integrate()`](functions/dot-ordinate_integrate.md) | Full or partial conditional kernel mass |
| [`.ordinate_precision()`](functions/dot-ordinate_precision.md) | Precision of an average of posterior contributions |

## R/ordinate-evaluate.R

| Name | Computes |
| --- | --- |
| [`bt_ordinate()`](functions/bt_ordinate.md) | Continuous posterior density from conditional rows |

## R/plot-axes.R

| Name | Computes |
| --- | --- |
| [`bt_transform_support()`](functions/bt_transform_support.md) | Support and Jacobian of a display transformation |
| [`.bt_curve_quantiles()`](functions/dot-bt_curve_quantiles.md) | Approximate quartiles of a displayed curve |
| [`bt_distribution_range()`](functions/bt_distribution_range.md) | Quantiles for a display window |
| [`.bt_excess_metrics()`](functions/dot-bt_excess_metrics.md) | Area hidden above a display cap |

## R/prior-draws.R

| Name | Computes |
| --- | --- |
| [`bt_prior_draws()`](functions/bt_prior_draws.md) | Joint prior draws with stratified scalar coordinates |
| [`bt_effect_draws()`](functions/bt_effect_draws.md) | Posterior draws of an applied contrast |
| [`bt_program_law()`](functions/bt_program_law.md) | Prior of a derived multiple of a positive coordinate |

## R/program.R

| Name | Computes |
| --- | --- |
| [`bt_program()`](functions/bt_program.md) | Prior coordinates and Dirichlet shares |

## R/r2-budget.R

| Name | Computes |
| --- | --- |
| [`bt_r2_budget()`](functions/bt_r2_budget.md) | Variance assigned to each leaf of a regression |
| [`bt_explained_variance()`](functions/bt_explained_variance.md) | Variance explained by the terms of a design |
| [`.r2_basis()`](functions/dot-r2_basis.md) | Metric of a fixed term |
| [`bt_r2_coefficients()`](functions/bt_r2_coefficients.md) | Coefficients for a fixed leaf |
| [`bt_r2_sds()`](functions/bt_r2_sds.md) | Random slope scales from an assigned variance |
| [`bt_r2_gate_prior()`](functions/bt_r2_gate_prior.md) | Joint inclusion of budget leaves |
| [`bt_r2_draws()`](functions/bt_r2_draws.md) | Realized explained fractions by draw |
| [`bt_r2_law()`](functions/bt_r2_law.md) | Prior mixture over the open parts of a budget |
| [`bt_r2_atoms()`](functions/bt_r2_atoms.md) | Structural atoms of a budget |

## R/r2-law.R

| Name | Computes |
| --- | --- |
| [`.share_nodes()`](functions/dot-share_nodes.md) | Quadrature for independent variance shares |
| [`.variance_law()`](functions/dot-variance_law.md) | Density and lower tail of the variance product |
| [`.coefficient_at_zero()`](functions/dot-coefficient_at_zero.md) | Central density of a budget coefficient |
| [`bt_r2_probability()`](functions/bt_r2_probability.md) | Induced laws of a continuous or fixed budget |
| [`bt_r2_average()`](functions/bt_r2_average.md) | Average conditional laws over paired share draws |

## R/regression.R

| Name | Computes |
| --- | --- |
| [`bt_contributions()`](functions/bt_contributions.md) | Location coefficients in predictor units |
| [`bt_basis_inputs()`](functions/bt_basis_inputs.md) | Original units with slope multipliers |
| [`bt_regression()`](functions/bt_regression.md) | Regression likelihood and prior coordinates |
| [`bt_formula_at()`](functions/bt_formula_at.md) | Formula contribution at supplied settings |
| [`bt_component_scales()`](functions/bt_component_scales.md) | Component standard deviations at predictor settings |
| [`.auxiliary_statements()`](functions/dot-auxiliary_statements.md) | Centered sampling of a normal innovation |

## R/rows.R

| Name | Computes |
| --- | --- |
| [`bt_rows()`](functions/bt_rows.md) | Predictors and data of a distributional mixed model |
| [`.rows_code()`](functions/dot-rows_code.md) | Joint density and replay of a row model |
| [`.threshold_orders()`](functions/dot-threshold_orders.md) | Normalization of ordered thresholds |
| [`bt_row_loglik()`](functions/bt_row_loglik.md) | Conditional log likelihood by observation and draw |

## R/samples.R

| Name | Computes |
| --- | --- |
| [`bt_draws()`](functions/bt_draws.md) | Joint empirical law of retained rows |
| [`bt_ensemble()`](functions/bt_ensemble.md) | Mixture of empirical model posteriors |
| [`.draw_condition()`](functions/dot-draw_condition.md) | Conditioning joint model and row masses |
| [`bt_samples()`](functions/bt_samples.md) | Joint projection and optional resampling |

## R/selection.R

| Name | Computes |
| --- | --- |
| [`selection_model()`](functions/selection_model.md) | Population and weighting rule for publication |

## R/smoothed-density.R

| Name | Computes |
| --- | --- |
| [`.log_smoothed_density()`](functions/dot-log_smoothed_density.md) | Prior density after Gaussian noise |

## R/structured-bridge.R

| Name | Computes |
| --- | --- |
| [`.structured_bridge()`](functions/dot-structured_bridge.md) | Independent prior coordinates for a structured bridge |

## R/structured-laws.R

| Name | Computes |
| --- | --- |
| [`prior_ordered()`](functions/prior_ordered.md) | Signed totals and monotone increments |
| [`prior_regularized()`](functions/prior_regularized.md) | Shared shrinkage within a coefficient group |
| [`prior_g()`](functions/prior_g.md) | Joint prior for the included continuous predictors |
| [`.check_term_priors()`](functions/dot-check_term_priors.md) | Priors that fit the contrasts of a term |
| [`.structured_recipe()`](functions/dot-structured_recipe.md) | Shared sources and inclusion gates for structured terms |
| [`bt_structured_rng()`](functions/bt_structured_rng.md) | Joint prior draws of structured terms |
| [`bt_structured_draws()`](functions/bt_structured_draws.md) | Posterior coordinates and factor cells of a structured term |
| [`.structured_projection()`](functions/dot-structured_projection.md) | Point masses of ordered projections |
| [`bt_ordered_contrast()`](functions/bt_ordered_contrast.md) | Reduction of a contrast over ordered increments |
| [`.structured_limits()`](functions/dot-structured_limits.md) | Support endpoints for ordered terms |

## R/total-budget.R

| Name | Computes |
| --- | --- |
| [`bt_total_budget()`](functions/bt_total_budget.md) | Division of a total variance between regression terms and a residual |
| [`.budget_range()`](functions/dot-budget_range.md) | Range of a contrast of coordinates of a divided total |
| [`bt_total_budget_part()`](functions/bt_total_budget_part.md) | Prior of the residual SD in its own unit |
| [`bt_total_budget_share()`](functions/bt_total_budget_share.md) | Prior of the realized share of the regression terms |
| [`bt_total_budget_total()`](functions/bt_total_budget_total.md) | Prior of the realized total |
| [`.budget_factor()`](functions/dot-budget_factor.md) | Priors of the coordinates of a divided total |
| [`.realized_share_density()`](functions/dot-realized_share_density.md) | Density of the realized share over sets of open terms |
| [`.realized_total_density()`](functions/dot-realized_total_density.md) | Density of the realized total with and without open terms |
| [`.budget_density_at_zero()`](functions/dot-budget_density_at_zero.md) | Limit of the prior density at zero in a divided total |
| [`.simulate_budget_contrast()`](functions/dot-simulate_budget_contrast.md) | Prior of a contrast with coordinates of a divided total |
| [`bt_total_budget_draws()`](functions/bt_total_budget_draws.md) | Total, explained and residual SD of draws of a divided total |
| [`bt_total_budget_density()`](functions/bt_total_budget_density.md) | Joint prior density of coefficients and residual SD |
| [`bt_total_budget_line()`](functions/bt_total_budget_line.md) | Center, scale and limits of a divided total along a line |
| [`bt_total_budget_plan()`](functions/bt_total_budget_plan.md) | Conditional densities along a line through a divided total |
| [`bt_total_budget_polar()`](functions/bt_total_budget_polar.md) | Conditional densities of the total and of its share |
| [`.budget_share_density()`](functions/dot-budget_share_density.md) | Density of the share of a set of open terms |
| [`.removed_density()`](functions/dot-removed_density.md) | Joint density of the realized total and share if closed terms remove their shares |
| [`.removed_residual()`](functions/dot-removed_residual.md) | Density of the residual SD without open terms under removal |

## R/weighted.R

| Name | Computes |
| --- | --- |
| [`bt_model_weights()`](functions/bt_model_weights.md) | Posterior model probabilities from log evidence |
| [`bt_quantiles()`](functions/bt_quantiles.md) | Interpolated quantiles of unweighted draws |
| [`bt_summary()`](functions/bt_summary.md) | Posterior moments and quantiles by column |

## src/bt_allocation_conv.h

| Name | Computes |
| --- | --- |
| [`bt::beta_product_log_pdf()`](functions/bt__beta_product_log_pdf.md) | Convolution of negative log beta shares |

## src/bt_bridge_core.h

| Name | Computes |
| --- | --- |
| [`bt::solve_bridge_core()`](functions/bt__solve_bridge_core.md) | Bridge fixed point and uncertainty of log evidence |

## src/bt_covariance_factors.h

| Name | Computes |
| --- | --- |
| [`bt::evaluate_covariance_factors()`](functions/bt__evaluate_covariance_factors.md) | Random coefficient covariance factors for one draw |

## src/bt_summaries.h

| Name | Computes |
| --- | --- |
| [`bt::weighted_summaries()`](functions/bt__weighted_summaries.md) | Moments and inverse CDF of a discrete population |

## src/budget-sweep.cpp

| Name | Computes |
| --- | --- |
| [`bt_budget_chain()`](functions/bt_budget_chain.md) | Standalone Gaussian budget chain |

## src/budget_sweep.h

| Name | Computes |
| --- | --- |
| [`bt::budget::Envelope::build()`](functions/bt__budget__Envelope__build.md) | Piecewise exponential proposal for a length |
| [`bt::budget::log_half_moment()`](functions/bt__budget__log_half_moment.md) | Gaussian integral along a ray |
| [`bt::budget::conditional()`](functions/bt__budget__conditional.md) | Conditional log length of one variance part |
| [`bt::budget::Directions::prepare()`](functions/bt__budget__Directions__prepare.md) | Proposal density for a vector direction |
| [`bt::budget::update_fixed()`](functions/bt__budget__update_fixed.md) | Fixed gate, direction and length under a Gaussian likelihood |
| [`bt::budget::refresh_closed()`](functions/bt__budget__refresh_closed.md) | Joint update of units with no open part |
| [`bt::budget::log_parts()`](functions/bt__budget__log_parts.md) | Joint prior of the log variances in a budget |
| [`bt::budget::slice()`](functions/bt__budget__slice.md) | Slice update on a line |
| [`bt::budget::independent()`](functions/bt__budget__independent.md) | Independent Student proposal for one coordinate |
| [`bt::budget::rescale()`](functions/bt__budget__rescale.md) | Joint change of scale of coefficients and variances |

## src/effect-moves.cpp

| Name | Computes |
| --- | --- |
| [`bt::prior_density()`](functions/bt__prior_density.md) | Scalar prior factor in an effect move |
| [`bt::slice()`](functions/bt__slice.md) | Slice update along one coordinate |
| [`bt::leaf_variances()`](functions/bt__leaf_variances.md) | Variances along a tree of shares |
| [`bt::tree_position()`](functions/bt__tree_position.md) | Inverse variance tree and its Jacobian |
| [`bt::Loading::set()`](functions/bt__Loading__set.md) | Observed part of a random coefficient vector |
| [`bt::Loading::lift()`](functions/bt__Loading__lift.md) | Minimum length change of an innovation |
| [`bt::EffectMoves::loadings()`](functions/bt__EffectMoves__loadings.md) | Loading factors at the current scale |
| [`bt::EffectMoves::translate()`](functions/bt__EffectMoves__translate.md) | Location coefficients given the predictor |
| [`bt::EffectMoves::rescale()`](functions/bt__EffectMoves__rescale.md) | Log variance at fixed realized effects |
| [`bt::EffectMoves::covariance()`](functions/bt__EffectMoves__covariance.md) | Covariance parameters at fixed effects |
| [`bt::EffectMoves::read_pair()`](functions/bt__EffectMoves__read_pair.md) | Paired component state |
| [`bt::EffectMoves::pair_prior()`](functions/bt__EffectMoves__pair_prior.md) | Prior of two log variances |
| [`bt::EffectMoves::slice_pair()`](functions/bt__EffectMoves__slice_pair.md) | Three slice directions for two log variances |
| [`bt::EffectMoves::exchange()`](functions/bt__EffectMoves__exchange.md) | Exchange of effects on the same groups |
| [`bt::EffectMoves::transfer()`](functions/bt__EffectMoves__transfer.md) | Variance transfer between different groupings |
| [`bt::EffectMoves::remainder()`](functions/bt__EffectMoves__remainder.md) | Proposal for directions outside a shared effect |
| [`bt::EffectMoves::replace()`](functions/bt__EffectMoves__replace.md) | Toggle of an effect beside an included block |
| [`bt::EffectMoves::trade()`](functions/bt__EffectMoves__trade.md) | Trade of sampled and integrated variances |
| [`bt::EffectMoves::redraw()`](functions/bt__EffectMoves__redraw.md) | Conditional variance of an excluded component |
| [`bt::EffectMoves::update()`](functions/bt__EffectMoves__update.md) | Sweep of joint random effect moves |
| [`bt::ComponentSampler::update()`](functions/bt__ComponentSampler__update.md) | Marginal variance component updates |

## src/gate-dilution.cpp

| Name | Computes |
| --- | --- |
| [`Orthogonal::sum()`](functions/Orthogonal__sum.md) | Log determinant contributed by a group of terms |

## src/gaussian-average.cpp

| Name | Computes |
| --- | --- |
| [`bt::tail()`](functions/bt__tail.md) | Normal integral over a positive slope |
| [`bt::positive()`](functions/bt__positive.md) | Positive conditional normal draw |
| [`bt::Cell::backsolve()`](functions/bt__Cell__backsolve.md) | Triangular solve for a gate pattern |
| [`bt::GaussianAverage::refresh()`](functions/bt__GaussianAverage__refresh.md) | Row variances for diagonal random effects |
| [`bt::GaussianAverage::share()`](functions/bt__GaussianAverage__share.md) | Which component receives the share |
| [`bt::GaussianAverage::integrate()`](functions/bt__GaussianAverage__integrate.md) | Marginal rows after eliminating group effects |
| [`bt::GaussianAverage::row_quadratic()`](functions/bt__GaussianAverage__row_quadratic.md) | Sufficient statistics of the transformed rows |
| [`bt::GaussianAverage::loading()`](functions/bt__GaussianAverage__loading.md) | Random coefficient loadings |
| [`bt::GaussianAverage::cells()`](functions/bt__GaussianAverage__cells.md) | Integrated regression scores for the Gaussian branches |
| [`bt::GaussianAverage::choose()`](functions/bt__GaussianAverage__choose.md) | Masses of labels and gate patterns |
| [`bt::GaussianAverage::draw()`](functions/bt__GaussianAverage__draw.md) | Sampling a Gaussian branch and mask |
| [`bt::GaussianAverage::coefficients()`](functions/bt__GaussianAverage__coefficients.md) | Conditional coefficients of a Gaussian mixture cell |
| [`bt::GaussianAverage::scales()`](functions/bt__GaussianAverage__scales.md) | Conditional SD, share and correlation |
| [`bt::GaussianAverage::restore()`](functions/bt__GaussianAverage__restore.md) | Reverse draw of group innovations |
| [`bt::GaussianAverage::full()`](functions/bt__GaussianAverage__full.md) | Conditional likelihood on declared rows |
| [`bt::GaussianAverage::evaluate()`](functions/bt__GaussianAverage__evaluate.md) | Density correction for the sampled component |
| [`bt::GaussianAverage::scale()`](functions/bt__GaussianAverage__scale.md) | Effective SD multiplier |
| [`bt::GaussianAverage::propose()`](functions/bt__GaussianAverage__propose.md) | Trading a sampled component against the total SD |
| [`bt::GaussianAverage::update()`](functions/bt__GaussianAverage__update.md) | Joint update of Gaussian mixture branches |

## src/gaussian-nodes.cpp

| Name | Computes |
| --- | --- |
| [`Gram::evaluate()`](functions/Gram__evaluate.md) | Normal coordinates of an active g prior |
| [`LatentSampler::update()`](functions/LatentSampler__update.md) | Update of the latent rows and their shape |
| [`BetaLogit::randomSample()`](functions/BetaLogit__randomSample.md) | Draw on the logit scale of a beta law |
| [`bt_gaussian_conditional()`](functions/bt_gaussian_conditional.md) | Conditional coefficient contrasts and configuration weights |

## src/gaussian_joint.h

| Name | Computes |
| --- | --- |
| [`bt::GaussianWhitening::apply()`](functions/bt__GaussianWhitening__apply.md) | Whitening a Gaussian proposal |
| [`bt::GaussianClusters::integrate()`](functions/bt__GaussianClusters__integrate.md) | Integrating one shared innovation per cluster |
| [`bt::gaussian_collapsed()`](functions/bt__gaussian_collapsed.md) | Gaussian likelihood conditional on the gates |
| [`bt::gaussian_slope()`](functions/bt__gaussian_slope.md) | Score and information for an additive slope |
| [`bt::gaussian_joint_update()`](functions/bt__gaussian_joint_update.md) | Joint update of Gaussian gates and slabs |

## src/gaussian_reduced.h

| Name | Computes |
| --- | --- |
| [`bt::reduced::reduce()`](functions/bt__reduced__reduce.md) | Integration of the Gaussian group effects |
| [`bt::reduced::resolved()`](functions/bt__reduced__resolved.md) | Remaining coefficient precision |
| [`bt::reduced::quadratic()`](functions/bt__reduced__quadratic.md) | Gaussian information in coefficient coordinates |

## src/group_quadrature.h

| Name | Computes |
| --- | --- |
| [`bt::reduced::GroupQuadrature::integrate()`](functions/bt__reduced__GroupQuadrature__integrate.md) | Integrated likelihood of one group |

## src/jags-target.cpp

| Name | Computes |
| --- | --- |
| [`Likelihood::evaluate()`](functions/Likelihood__evaluate.md) | Observed likelihood of a private JAGS graph |

## src/joint_gates.h

| Name | Computes |
| --- | --- |
| [`bt::JointGates::directions()`](functions/bt__JointGates__directions.md) | Compensating directions for the group intercepts |
| [`bt::JointGates::row()`](functions/bt__JointGates__row.md) | Local derivatives of a selected normal observation |
| [`bt::JointGates::condition()`](functions/bt__JointGates__condition.md) | Probability of a location mask in the proposal |
| [`bt::JointGates::solve()`](functions/bt__JointGates__solve.md) | Normal proposal conditional on a gate mask |
| [`bt::JointGates::propose()`](functions/bt__JointGates__propose.md) | Joint Metropolis move for location gates and group intercepts |
| [`bt::JointGates::update()`](functions/bt__JointGates__update.md) | Selection labels for the location move |

## src/latent_rows.h

| Name | Computes |
| --- | --- |
| [`bt::reduced::weigh()`](functions/bt__reduced__weigh.md) | Reduction of conditionally Gaussian rows |
| [`bt::reduced::linear_predictor()`](functions/bt__reduced__linear_predictor.md) | Linear predictor given standard normal innovations |
| [`bt::reduced::truncated_sum()`](functions/bt__reduced__truncated_sum.md) | Sum of truncated standard normals |
| [`bt::reduced::row_log_likelihood()`](functions/bt__reduced__row_log_likelihood.md) | Observation likelihood in one linear predictor |
| [`bt::reduced::ShapeProfile::operator()`](functions/bt__reduced__ShapeProfile__operator.md) | Conditional likelihood of size or degrees of freedom |
| [`bt::reduced::row_slopes()`](functions/bt__reduced__row_slopes.md) | Score and observed information of discrete rows |
| [`bt::reduced::RowLaw::arrivals()`](functions/bt__reduced__RowLaw__arrivals.md) | Poisson process representation of a count |
| [`bt::reduced::RowLaw::draw()`](functions/bt__reduced__RowLaw__draw.md) | Gaussian augmentation given a predictor |
| [`bt::reduced::Surrogate::fit()`](functions/bt__reduced__Surrogate__fit.md) | Quadratic proposal and likelihood correction |

## src/latent_shape.h

| Name | Computes |
| --- | --- |
| [`bt::ShapeStep::change()`](functions/bt__ShapeStep__change.md) | Likelihood ratio for a changed shape |
| [`bt::ShapeStep::draw()`](functions/bt__ShapeStep__draw.md) | Conditional shape draw |

## src/log_gamma_mixture.h

| Name | Computes |
| --- | --- |
| [`bt::log_gamma::Mixture::draw()`](functions/bt__log_gamma__Mixture__draw.md) | Normal component of a negative log gamma error |

## src/mode-jumps.cpp

| Name | Computes |
| --- | --- |
| [`bt::Normal::set()`](functions/bt__Normal__set.md) | Normal proposal with a precision factor |
| [`bt::ModeJumps::self_contained()`](functions/bt__ModeJumps__self_contained.md) | Closure of a jump proposal |
| [`bt::ModeJumps::to_unbounded()`](functions/bt__ModeJumps__to_unbounded.md) | Unbounded coordinates of active parameters |
| [`bt::ModeJumps::jacobian()`](functions/bt__ModeJumps__jacobian.md) | Jacobian of a jump coordinate |
| [`bt::ModeJumps::conditional()`](functions/bt__ModeJumps__conditional.md) | Conditional mode of a study innovation |
| [`bt::ModeJumps::innovation_proposal()`](functions/bt__ModeJumps__innovation_proposal.md) | Joint proposal of the study innovations |
| [`bt::ModeJumps::endpoint()`](functions/bt__ModeJumps__endpoint.md) | Target corrected for a conditional proposal |
| [`bt::ModeJumps::evaluate()`](functions/bt__ModeJumps__evaluate.md) | Graph density of active jump parameters |
| [`bt::ModeJumps::proposal()`](functions/bt__ModeJumps__proposal.md) | Mixture density of global parameters |
| [`bt::ModeJumps::fit()`](functions/bt__ModeJumps__fit.md) | Normal approximation within a cell |
| [`bt::ModeJumps::condition()`](functions/bt__ModeJumps__condition.md) | Conditional approximation for a closed gate |
| [`bt::ModeJumps::set_others()`](functions/bt__ModeJumps__set_others.md) | Marginal approximation beside prior draws |
| [`bt::ModeJumps::build()`](functions/bt__ModeJumps__build.md) | Proposal probabilities of the cells |
| [`bt::ModeJumps::update()`](functions/bt__ModeJumps__update.md) | Acceptance of a model jump |

## src/nested_intercepts.h

| Name | Computes |
| --- | --- |
| [`bt::reduced::NestedIntercepts::Score::eliminate()`](functions/bt__reduced__NestedIntercepts__Score__eliminate.md) | Nested Gaussian messages |
| [`bt::reduced::RowTransport::warp()`](functions/bt__reduced__RowTransport__warp.md) | Negative binomial innovation map |
| [`bt::reduced::RowTransport::invert()`](functions/bt__reduced__RowTransport__invert.md) | Inverse row transport |

## src/normal-sweep.cpp

| Name | Computes |
| --- | --- |
| [`bt_normal_chain()`](functions/bt_normal_chain.md) | Standalone chain for a fixed Gaussian likelihood |

## src/normal_sweep.h

| Name | Computes |
| --- | --- |
| [`bt::normal::Scale::log_density()`](functions/bt__normal__Scale__log_density.md) | Mixing precision of a Student or Laplace coefficient |
| [`bt::normal::whiten()`](functions/bt__normal__whiten.md) | Coordinates of a shared g prior |
| [`bt::normal::ScaleDensity::operator()`](functions/bt__normal__ScaleDensity__operator.md) | Integrated likelihood of a scale |
| [`bt::normal::Rescaled::operator()`](functions/bt__normal__Rescaled__operator.md) | Coefficient density at fixed physical effects |
| [`bt::normal::Sweep::gain()`](functions/bt__normal__Sweep__gain.md) | Collapsed odds of a coefficient unit |
| [`bt::normal::Sweep::swap()`](functions/bt__normal__Sweep__swap.md) | Exchange of two inclusion units |
| [`bt::normal::Sweep::scale()`](functions/bt__normal__Sweep__scale.md) | Conditional density of a log scale |
| [`bt::normal::Sweep::run()`](functions/bt__normal__Sweep__run.md) | Joint sweep of conditionally normal coefficients |

## src/orbit.h

| Name | Computes |
| --- | --- |
| [`bt::orbit_detail::log_gamma()`](functions/bt__orbit_detail__log_gamma.md) | Unit-rate Gamma draws on the log scale |
| [`bt::orbit_proposal()`](functions/bt__orbit_proposal.md) | Reversible proposal at fixed active variance |

## src/polya_gamma.h

| Name | Computes |
| --- | --- |
| [`bt::polya::unit()`](functions/bt__polya__unit.md) | Alternating series sampler for one Polya-Gamma unit |
| [`bt::polya::gamma()`](functions/bt__polya__gamma.md) | Unit-rate gamma variates |
| [`bt::polya::draw()`](functions/bt__polya__draw.md) | Polya-Gamma weights for log odds |

## src/reduced-sampler.cpp

| Name | Computes |
| --- | --- |
| [`bt::ReducedSampler::Approximation::fit()`](functions/bt__ReducedSampler__Approximation__fit.md) | Fitting the working likelihood |
| [`bt::ReducedSampler::adaptOff()`](functions/bt__ReducedSampler__adaptOff.md) | Freezing the working proposals |
| [`bt::ReducedSampler::fraction()`](functions/bt__ReducedSampler__fraction.md) | Primitive budget fractions |
| [`bt::ReducedSampler::coordinate()`](functions/bt__ReducedSampler__coordinate.md) | Coordinates of a split |
| [`bt::ReducedSampler::halves()`](functions/bt__ReducedSampler__halves.md) | Fixed and random halves |
| [`bt::ReducedSampler::decode()`](functions/bt__ReducedSampler__decode.md) | Reading an allocated variance |
| [`bt::ReducedSampler::encode()`](functions/bt__ReducedSampler__encode.md) | Restoring graph coordinates |
| [`bt::ReducedSampler::rescale()`](functions/bt__ReducedSampler__rescale.md) | Standardized Gaussian score |
| [`bt::ReducedSampler::log_odds()`](functions/bt__ReducedSampler__log_odds.md) | Conditional gate odds |
| [`bt::ReducedSampler::read_cells()`](functions/bt__ReducedSampler__read_cells.md) | Allocations as normal scales |
| [`bt::ReducedSampler::read()`](functions/bt__ReducedSampler__read.md) | Initial state of a Gaussian sweep |
| [`bt::ReducedSampler::write()`](functions/bt__ReducedSampler__write.md) | Committing the Gaussian state |
| [`bt::ReducedSampler::update()`](functions/bt__ReducedSampler__update.md) | Conditional Gaussian sampler |
| [`bt::ReducedSampler::predictor_update()`](functions/bt__ReducedSampler__predictor_update.md) | One distributional predictor |
| [`bt::ReducedSampler::positive_steps()`](functions/bt__ReducedSampler__positive_steps.md) | Positive scalar conditional |
| [`bt::ReducedSampler::threshold_steps()`](functions/bt__ReducedSampler__threshold_steps.md) | Ordered threshold conditionals |
| [`bt::ReducedSampler::condition()`](functions/bt__ReducedSampler__condition.md) | Working Gaussian reduction |
| [`bt::ReducedSampler::gaussian_update()`](functions/bt__ReducedSampler__gaussian_update.md) | Gaussian conditional predictor |
| [`bt::ReducedSampler::log_prior()`](functions/bt__ReducedSampler__log_prior.md) | Prior score of a group state |
| [`bt::ReducedSampler::gate_steps()`](functions/bt__ReducedSampler__gate_steps.md) | Exact conditional inclusion |
| [`bt::ReducedSampler::approximate_update()`](functions/bt__ReducedSampler__approximate_update.md) | Corrected predictor sweep |
| [`bt::ReducedSampler::coefficient_slices()`](functions/bt__ReducedSampler__coefficient_slices.md) | Single coefficient given innovations |
| [`bt::ReducedSampler::loading_steps()`](functions/bt__ReducedSampler__loading_steps.md) | Two conditionings for the loadings |
| [`bt::ReducedSampler::gate_proposals()`](functions/bt__ReducedSampler__gate_proposals.md) | Random term gate proposals |
| [`bt::ReducedSampler::sweep()`](functions/bt__ReducedSampler__sweep.md) | Forward and backward Gaussian sweeps |
| [`bt::ReducedSampler::adapt_partition()`](functions/bt__ReducedSampler__adapt_partition.md) | Poisson shares during adaptation |
| [`bt::ReducedSampler::component_slice()`](functions/bt__ReducedSampler__component_slice.md) | Log variance and optional indicator |
| [`bt::ReducedSampler::component_step()`](functions/bt__ReducedSampler__component_step.md) | Integrated intercept and slope moves |
| [`bt::ReducedSampler::latent_update()`](functions/bt__ReducedSampler__latent_update.md) | Latent rows and a corrected Gaussian proposal |
| [`bt::ReducedSampler::joint_coefficients()`](functions/bt__ReducedSampler__joint_coefficients.md) | Bernoulli coefficient proposal |
| [`bt::ReducedSampler::dispersion()`](functions/bt__ReducedSampler__dispersion.md) | Negative binomial dispersion exchange |
| [`bt::ReducedSampler::stretch()`](functions/bt__ReducedSampler__stretch.md) | Common scale of the variance budget |
| [`bt::ReducedSampler::log_density_at()`](functions/bt__ReducedSampler__log_density_at.md) | Primitive prior score |
| [`bt::ReducedSampler::coefficient_density()`](functions/bt__ReducedSampler__coefficient_density.md) | Prior of a linked coefficient |
| [`bt::ReducedSampler::log_density()`](functions/bt__ReducedSampler__log_density.md) | Log scale prior |
| [`bt::ReducedSampler::own_log()`](functions/bt__ReducedSampler__own_log.md) | Relative random effect scale |
| [`bt::ReducedSampler::prior_draw()`](functions/bt__ReducedSampler__prior_draw.md) | Inactive log scale |
| [`bt::ReducedSampler::coefficients()`](functions/bt__ReducedSampler__coefficients.md) | Conditionally Gaussian coefficient block |
| [`bt::ReducedSampler::coefficient()`](functions/bt__ReducedSampler__coefficient.md) | Direct coefficient update |
| [`bt::ReducedSampler::coefficient_prior()`](functions/bt__ReducedSampler__coefficient_prior.md) | Fixed physical coefficient prior |
| [`bt::ReducedSampler::keep_coefficients()`](functions/bt__ReducedSampler__keep_coefficients.md) | Physical coefficients across residual scales |
| [`bt::ReducedSampler::Factor::norms()`](functions/bt__ReducedSampler__Factor__norms.md) | Marginal relative standard deviations |
| [`bt::ReducedSampler::Factor::evaluate()`](functions/bt__ReducedSampler__Factor__evaluate.md) | Correlation factor at a trial coordinate |
| [`bt::ReducedSampler::Factor::scale()`](functions/bt__ReducedSampler__Factor__scale.md) | Loading factor at specified marginal scales |
| [`bt::ReducedSampler::correlation_slice()`](functions/bt__ReducedSampler__correlation_slice.md) | Scalar correlation slice |
| [`bt::ReducedSampler::correlation_step()`](functions/bt__ReducedSampler__correlation_step.md) | Correlation at fixed marginal scales |
| [`bt::ReducedSampler::correlation()`](functions/bt__ReducedSampler__correlation.md) | Integrated correlation update |
| [`bt::ReducedSampler::correlation_with_sd()`](functions/bt__ReducedSampler__correlation_with_sd.md) | Joint correlation and SD curve |
| [`bt::ReducedSampler::integrated()`](functions/bt__ReducedSampler__integrated.md) | Integrated loading likelihood |
| [`bt::ReducedSampler::scale()`](functions/bt__ReducedSampler__scale.md) | Residual scale conditionals |
| [`bt::ReducedSampler::random_steps()`](functions/bt__ReducedSampler__random_steps.md) | Random variance slices |

## src/row-families.cpp

| Name | Computes |
| --- | --- |
| [`bt_row_draws()`](functions/bt_row_draws.md) | Conditional Gaussian coefficients on the response scale |

## src/row_families.h

| Name | Computes |
| --- | --- |
| [`bt::rows::Data::gather()`](functions/bt__rows__Data__gather.md) | Parameters of each observation |
| [`bt::rows::log_density()`](functions/bt__rows__log_density.md) | Conditional laws of distributional regression |

## src/row_nodes.h

| Name | Computes |
| --- | --- |
| [`bt::rows::Predict::evaluate()`](functions/bt__rows__Predict__evaluate.md) | Realized predictor in the row graph |
| [`bt::rows::Density::logDensity()`](functions/bt__rows__Density__logDensity.md) | Joint log likelihood of the observed rows |
| [`bt::rows::Normals::logDensity()`](functions/bt__rows__Normals__logDensity.md) | Joint prior of the group innovations |

## src/row_updates.h

| Name | Computes |
| --- | --- |
| [`bt::rows::Conditional::sum()`](functions/bt__rows__Conditional__sum.md) | Likelihood of a single predictor |
| [`bt::rows::Conditional::gaussian_rows()`](functions/bt__rows__Conditional__gaussian_rows.md) | Exact Gaussian block for location |
| [`bt::rows::Approximation::excess()`](functions/bt__rows__Approximation__excess.md) | Correction of a quadratic proposal |
| [`bt::rows::Approximation::fit()`](functions/bt__rows__Approximation__fit.md) | Adaptation of the proposal rows |
| [`bt::rows::Effects::center()`](functions/bt__rows__Effects__center.md) | Moving coefficients at fixed group predictors |
| [`bt::rows::Effects::update()`](functions/bt__rows__Effects__update.md) | One group given all other effects |
| [`bt::rows::Effects::elliptical()`](functions/bt__rows__Effects__elliptical.md) | Elliptical slice update of a group |
| [`bt::rows::Effects::propose()`](functions/bt__rows__Effects__propose.md) | Joint gate and innovation proposal |
| [`bt::rows::Effects::approximate()`](functions/bt__rows__Effects__approximate.md) | Density correction for the gate proposal |
| [`bt::rows::Effects::log_prior()`](functions/bt__rows__Effects__log_prior.md) | Scale and correlation updates in two coordinate systems |

## src/samplers.cpp

| Name | Computes |
| --- | --- |
| [`bt::ExchangeStep::finish()`](functions/bt__ExchangeStep__finish.md) | Direction of the auxiliary correction |
| [`bt::eval_likelihood()`](functions/bt__eval_likelihood.md) | Child likelihoods and the domain correction |
| [`bt::eval_full_conditional()`](functions/bt__eval_full_conditional.md) | Full conditional used in a proposal |
| [`bt::Kernel::state_to_tangent()`](functions/bt__Kernel__state_to_tangent.md) | Tangent coordinates for adapting a block |
| [`bt::Kernel::tangent_dir_to_step()`](functions/bt__Kernel__tangent_dir_to_step.md) | Lift a direction to a simplex |
| [`bt::Kernel::fit_pca()`](functions/bt__Kernel__fit_pca.md) | Learning slice directions during adaptation |
| [`bt::Kernel::line()`](functions/bt__Kernel__line.md) | Stepping out and shrinking on a line |
| [`bt::Kernel::gaussian()`](functions/bt__Kernel__gaussian.md) | Collapsed Gaussian sweep and conditional restoration |
| [`bt::Kernel::finite()`](functions/bt__Kernel__finite.md) | Finite conditional with optional location transport |
| [`bt::Kernel::fit_working_chart()`](functions/bt__Kernel__fit_working_chart.md) | Gaussian coordinates for transporting location coefficients |
| [`bt::Kernel::joint_branch_gate()`](functions/bt__Kernel__joint_branch_gate.md) | Joint branch and gate update |
| [`bt::Kernel::sweep()`](functions/bt__Kernel__sweep.md) | Reversible sweep over a declared group |
| [`bt::Kernel::exchange_move()`](functions/bt__Kernel__exchange_move.md) | Paired correction for an additional Metropolis move |
| [`bt::Kernel::likelihood_move()`](functions/bt__Kernel__likelihood_move.md) | Likelihood check for a prior-reversible move |
| [`bt::Kernel::shift_intercept()`](functions/bt__Kernel__shift_intercept.md) | Moving the intercept and innovations together |
| [`bt::Kernel::rescale()`](functions/bt__Kernel__rescale.md) | Scale and innovation moves |
| [`bt::Kernel::orbit()`](functions/bt__Kernel__orbit.md) | Likelihood correction for a variance budget |
| [`bt::Kernel::elliptical()`](functions/bt__Kernel__elliptical.md) | Elliptical slice for Gaussian innovations |
| [`bt::Kernel::update()`](functions/bt__Kernel__update.md) | Full-target correction of a surrogate sweep |

## inst/include/BayesTools_cpp20.hpp

| Name | Computes |
| --- | --- |
| [`bt::log_sum_exp()`](functions/bt__log_sum_exp.md) | Sum of masses on the log scale |
| [`bt::logistic()`](functions/bt__logistic.md) | Logistic probability and its logarithm |
| [`bt::normal_cdf()`](functions/bt__normal_cdf.md) | Standard normal probability and density |
| [`bt::cholesky_lower()`](functions/bt__cholesky_lower.md) | Lower covariance factor |
