# BayesTools 1.0.0.9000

- Refit analyses with the matching BayesTools and RoBMA releases.

- Specify models, joint draws and contrasts using the new BayesTools interfaces.
- Fit ordered predictors and shared shrinkage priors and evaluate their marginal likelihoods.

- Estimate marginal likelihoods with built-in normal and Warp-III bridges, including product-space bridges for gated and mixture models, and a direct JAGS likelihood for eligible models.
- Export `contr.orthonormal()`, `contr.meandif()`, `contr.independent()`, `contr.cumulative()`, and `contr.monotonic()` contrast helpers.
- Evaluate exact prior densities and probabilities for random-share ordered-level contrasts.
- Fit Gaussian mixed models with integrated group effects using `bt_gaussian()`.
- Estimate posterior densities of regression coefficients with the other coefficients and group effects integrated using `bt_gaussian_ordinate()`, and posterior inclusion odds using `bt_gaussian_inclusion()`.
- Sample logistic, probit, Poisson, negative binomial and Student-t mixed models with integrated group effects using `bt_latent_gaussian()`.
- Fit Gaussian, Student-t and negative binomial mixed models with linear predictors for the residual SD, the degrees of freedom and the shape using `bt_rows()`.
- Fit gamma, inverse Gaussian, beta, beta-binomial, zero-inflated and hurdle count models, and binomial models with a complementary log-log link, using `bt_rows()`.
- Fit cumulative logit and probit models of ordered categories with a linear predictor for the discrimination using `bt_rows()`.
- Integrate group effects out of the log-likelihood of these models for leave-one-group-out cross-validation using `bt_group_loglik()`.
- Estimate the posterior density of the shape of negative binomial and Student-t likelihoods using `bt_shape_ordinate()`.
- Look up which moments of a prior law are finite using `bt_tail_index()`.
- Sample coefficients, their inclusion, prior scales and R-squared budgets of these models jointly with `bt_gaussian_sampler()`.
- Declare Zellner-Siow, hyper-g and fixed g priors shared by continuous predictors with `prior_g()`.
- Compute prior densities and probabilities of coefficients, SDs and R-squared shares under a `bt_r2()` budget with `bt_r2_probability()`, and from draws of the shares with `bt_r2_average()`.
- Let the included terms of a `bt_r2()` budget divide the whole R-squared with `gate_action = "redistribute"`, as in a model without the excluded terms.
- Use penalized splines `s(x)` of mgcv in formulas, as a linear and a smooth term, in `bt_design()`.
- Compile `bt_r2()` budgets of fixed and random effects with `bt_program()` and `bt_r2_budget()`, and compute their prior laws with `bt_r2_law()`.
- Compute the realized R-squared of posterior draws under a `bt_r2()` budget with `bt_r2_draws()`.
- Divide a `bt_r2()` budget with normal or Laplace coefficients among all coefficients and all SDs of random effects (R2D2M2).
- Exclude interactions without their lower-order terms from a joint prior of inclusion with `bt_gate_heredity()`
- Dilute the prior probabilities of models of up to 20 correlated predictors with `bt_r2(inclusion = 0.5, dilution = 1)`, counting the terms of one predictor, such as `x`, `I(x^2)` and `(x | g)`, once.
- Declare the correlation factor of random effects in a program with `bt_correlation_factor()`.
- Compile nested `random_variance_allocation()` declarations of random effects in a program with `bt_variance_allocation()`.
- Express coefficients in original units when the formula omits lower-order terms of an interaction with `bt_original_design()`.
- Transform predictors in formulas, as in `~ log(x) + poly(z, 2) + ns(t, 3)`, with the training basis for new data in `bt_design()`.
- Scale the predictors of a design without centering them with `bt_design(center = FALSE)`.
- Draw the coordinates and gates of a model from their priors with `bt_prior_draws()`, compute posterior draws of contrasts of effects with `bt_effect_draws()`, and compute the prior of a share of an SD with `bt_program_law()`.
- Evaluate an expression with a seed and keep the random numbers of the session with `bt_with_seed()`.
- Compute Monte Carlo errors, effective sample sizes and R-hat of posterior draws with `bt_chain_stats()`.
- Compute prior densities and probabilities of coefficients in units of another parameter with `bt_effect_probability()`.
- Summarize the inclusion of gates and the models that a model-averaged fit visited with `bt_model_space()`.
- Find coordinates that never moved during sampling with `bt_frozen()`.
- Declare a shared inclusion rate, a gate that closes others or model weights for the gates of `bt_regression()` with `bt_gate_prior()`.
- Average priors over a Normal window with `bt_smoothed_density()` and compare posterior and prior densities at a null value with `bt_density_ratio()`.
- Add the `betaprime` prior distribution.
- Select gated, factor, indicator and R-squared budget samplers when fitting a declared model.
- Add `bt_model_add_monitors()`, `bt_reflect_kde()`, `bt_beta_product_log_pdf()`, `bt_ordinate_plan()`, and shared quadrature/boundary helpers, and expose a versioned C++20 native API (`BayesTools_api.h`) for downstream packages.

- Evaluate bridge evidence directly from continuous posterior draws with a full log density.
- Declare scalar mixtures, inclusion probabilities and explained-variance budgets.
- Use frequency-weighted design moments and summarize weighted sample populations.
- Prepare and render domain plots through a shared declarative plotting core (`bt_plot_spec()`, `bt_pretty_axes()`, `combine_plots()`, `bt_plot_collection()`, `theme_bayestools()`, and `bt_law_info()`).
