<!-- Generated from the code by maths-pages.R. -->
# Models, estimands and derivations of RoBMA

Edit the documentation above each definition in the source files.

**Refers to** and **Referred to by** link functions and descriptors named in documentation.
**Name also occurs in** searches by name. It does not identify calls.
It lists R functions whose bodies or defaults contain the symbol or exact string
(also with a `C_` prefix) and native files containing the unqualified word.

## R/allocation.R

| Name | Computes |
| --- | --- |
| [`.split_variance()`](functions/dot-split_variance.md) | Variance shares of siblings |
| [`.allocation_tree()`](functions/dot-allocation_tree.md) | Variance from root to block |
| [`.kernel_plan()`](functions/dot-kernel_plan.md) | Covariance terms for several random blocks |
| [`.evaluate_components()`](functions/dot-evaluate_components.md) | Block and kernel weights at each draw |
| [`.bind_allocation_gates()`](functions/dot-bind_allocation_gates.md) | Inclusion along an allocation path |

## R/bias.R

| Name | Computes |
| --- | --- |
| [`prior_none()`](functions/prior_none.md) | No publication bias |
| [`prior_PET()`](functions/prior_PET.md) | PET slope prior |
| [`prior_PEESE()`](functions/prior_PEESE.md) | PEESE slope prior |
| [`wf_cumulative()`](functions/wf_cumulative.md) | Cumulative relative publication weights |
| [`wf_fixed()`](functions/wf_fixed.md) | Fixed relative publication weights |
| [`wf_independent()`](functions/wf_independent.md) | Independent relative publication weights |
| [`prior_weightfunction()`](functions/prior_weightfunction.md) | Step selection by significance |
| [`.psma()`](functions/dot-psma.md) | Default alternative publication-bias mixture |
| [`.bias_plan()`](functions/dot-bias_plan.md) | Common significance partition and prior branch probabilities |
| [`.bias_code()`](functions/dot-bias_code.md) | Gated slopes and publication weights |
| [`.observation_code()`](functions/dot-observation_code.md) | Independent and conditionally independent selected normals |

## R/cluster.R

| Name | Computes |
| --- | --- |
| [`.effect_scores()`](functions/dot-effect_scores.md) | Averaging scores over the random effects of deleted estimates |

## R/coefficient-coding.R

| Name | Computes |
| --- | --- |
| [`.reported_terms()`](functions/dot-reported_terms.md) | Draws of the reported regression coefficients |

## R/comparison.R

| Name | Computes |
| --- | --- |
| [`.score_target()`](functions/dot-score_target.md) | Deletion units and conditioning for predictive comparisons |
| [`.psis_result()`](functions/dot-psis_result.md) | Predictive criteria from posterior log scores |
| [`loo_model_weights.brma()`](functions/loo_model_weights.brma.md) | Predictive weights across models |
| [`bf.brma()`](functions/bf.brma.md) | Bayes factors and posterior probabilities of fitted models |

## R/component-scale.R

| Name | Computes |
| --- | --- |
| [`.explicit_scale_plan()`](functions/dot-explicit_scale_plan.md) | Independently specified random-effect scales |
| [`.component_scales()`](functions/dot-component_scales.md) | Scale multipliers of multivariate random blocks |
| [`.component_scale_display()`](functions/dot-component_scale_display.md) | Reporting the component scale intercept |

## R/converted-effects.R

| Name | Computes |
| --- | --- |
| [`.converted_parts()`](functions/dot-converted_parts.md) | Prior and posterior of converted random-effect quantities |

## R/density-chart.R

| Name | Computes |
| --- | --- |
| [`.posterior_direction()`](functions/dot-posterior_direction.md) | Direction for a conditional contrast |
| [`.ordinate_plan()`](functions/dot-ordinate_plan.md) | Conditional posterior of a linear or ordered contrast |

## R/density-control.R

| Name | Computes |
| --- | --- |
| [`.robma_ordinate_plan()`](functions/dot-robma_ordinate_plan.md) | Conditional coordinates for a posterior density |
| [`.shared_sd_likelihood()`](functions/dot-shared_sd_likelihood.md) | Joint likelihood with a shared moderator and SD |

## R/density-evaluate.R

| Name | Computes |
| --- | --- |
| [`.ordinate_result()`](functions/dot-ordinate_result.md) | Marginal posterior density for a point test or a curve |
| [`.density_check_curve()`](functions/dot-density_check_curve.md) | Precision of a posterior density curve |
| [`.density_diagnostics_row()`](functions/dot-density_diagnostics_row.md) | Reliability of a likelihood-aware point ordinate |
| [`.posterior_density()`](functions/dot-posterior_density.md) | Posterior curves and structural spikes |
| [`.transform_posterior()`](functions/dot-transform_posterior.md) | Density in displayed units |

## R/density-joint-tu.R

| Name | Computes |
| --- | --- |
| [`.ordered_joint_tu_plan()`](functions/dot-ordered_joint_tu_plan.md) | Ordered density integrated over total and share |

## R/density-joint-uv.R

| Name | Computes |
| --- | --- |
| [`.ordered_joint_uv_zero_plan()`](functions/dot-ordered_joint_uv_zero_plan.md) | Ordered density with three groups of increments |

## R/density-joint-wu.R

| Name | Computes |
| --- | --- |
| [`.ordered_joint_wu_zero_eval()`](functions/dot-ordered_joint_wu_zero_eval.md) | Zero density for ordered effects sharing an allocation |

## R/density-merge.R

| Name | Computes |
| --- | --- |
| [`.merge_ordinate_plans()`](functions/dot-merge_ordinate_plans.md) | One posterior population across disjoint density plans |
| [`.ordered_share_chart_plan()`](functions/dot-ordered_share_chart_plan.md) | Ordered density conditional on the totals |
| [`.ordered_special_point_groups()`](functions/dot-ordered_special_point_groups.md) | Support points requiring separate ordered density calculations |

## R/density-ordered-support.R

| Name | Computes |
| --- | --- |
| [`.ordered_unit_proj()`](functions/dot-ordered_unit_proj.md) | Projection of ordered increments |
| [`.coordinate_row_laws()`](functions/dot-coordinate_row_laws.md) | Active prior law of a coordinate |
| [`.ordered_2val_endpoint_corners()`](functions/dot-ordered_2val_endpoint_corners.md) | Limiting density at a product extreme |
| [`.ordered_2val_target_t_nodes()`](functions/dot-ordered_2val_target_t_nodes.md) | Integration along a nonzero product level |
| [`.ordered_inv_t_nodes()`](functions/dot-ordered_inv_t_nodes.md) | One-sided inverse moment of an ordered total |
| [`.ordered_prior_t_nodes()`](functions/dot-ordered_prior_t_nodes.md) | Integration with respect to the total prior |
| [`.row_pure_gaussian_info()`](functions/dot-row_pure_gaussian_info.md) | Gaussian likelihood along ordered directions |
| [`.ordered_shared_zero_log_ratio()`](functions/dot-ordered_shared_zero_log_ratio.md) | Ratio of two allocation averages |

## R/density-scalar.R

| Name | Computes |
| --- | --- |
| [`.split_oriented_law()`](functions/dot-split_oriented_law.md) | Prior probability coordinate of a variance share |
| [`.split_log_density_combined()`](functions/dot-split_log_density_combined.md) | Jacobian from a component size to a prior probability |
| [`.select_varying_split()`](functions/dot-select_varying_split.md) | Choice of coordinate at a zero endpoint |
| [`.scalar_plan()`](functions/dot-scalar_plan.md) | Conditional posterior coordinates for a scalar test |

## R/estimates.R

| Name | Computes |
| --- | --- |
| [`.estimate_rows()`](functions/dot-estimate_rows.md) | Posterior rows for effect estimates |
| [`.mixture_intervals()`](functions/dot-mixture_intervals.md) | Quantiles of a predictive mixture |
| [`.pooled_scale()`](functions/dot-pooled_scale.md) | Total SD at the pooled random design |
| [`pooled_effect.brma()`](functions/pooled_effect.brma.md) | Pooled effect and new true effect |
| [`pooled_heterogeneity.brma()`](functions/pooled_heterogeneity.brma.md) | Arithmetic pooled heterogeneity |
| [`.covariance_frame()`](functions/dot-covariance_frame.md) | Weighted Gaussian system for diagnostics |
| [`.mv_random_shifts()`](functions/dot-mv_random_shifts.md) | Joint Gaussian projection of random blocks |
| [`.blup_draws()`](functions/dot-blup_draws.md) | Fitted conditional means |
| [`.effect_draws()`](functions/dot-effect_draws.md) | Posterior draws of the fitted random effects |
| [`fitted.brma()`](functions/fitted.brma.md) | Posterior means for the fitted rows |
| [`ranef.brma()`](functions/ranef.brma.md) | Fitted contributions by random source |
| [`.reference_variance()`](functions/dot-reference_variance.md) | Typical sampling variance |
| [`.random_measures()`](functions/dot-random_measures.md) | Coefficient SDs, correlations and variance shares |
| [`summary_heterogeneity.brma()`](functions/summary_heterogeneity.brma.md) | Absolute and relative heterogeneity |

## R/evaluate.R

| Name | Computes |
| --- | --- |
| [`.location()`](functions/dot-location.md) | Location on the fitted scale |
| [`.bias_shift()`](functions/dot-bias_shift.md) | Location with the PET or PEESE term |
| [`.within()`](functions/dot-within.md) | Conditional heterogeneity and cluster location |
| [`.selection_parts()`](functions/dot-selection_parts.md) | Publication correction and conditional CDF |
| [`.normal_log_rows()`](functions/dot-normal_log_rows.md) | Gaussian likelihood given retained effects |
| [`.pair_log_rows()`](functions/dot-pair_log_rows.md) | Paired likelihood at sampled local effects |
| [`.mv_terms()`](functions/dot-mv_terms.md) | Joint density and conditional moments with known sampling covariance |
| [`.target_log_lik()`](functions/dot-target_log_lik.md) | Joint likelihood in the fitted coordinates |
| [`.conditional_loglik()`](functions/dot-conditional_loglik.md) | Proposal-dependent part of the conditional target |
| [`.cluster_terms()`](functions/dot-cluster_terms.md) | Deletion scores of a clustered Gaussian model |
| [`.loo_predictive_normal()`](functions/dot-loo_predictive_normal.md) | Observation law for deletion diagnostics |
| [`log_lik.brma()`](functions/log_lik.brma.md) | Deletion factors for estimates and clusters |

## R/evidence.R

| Name | Computes |
| --- | --- |
| [`.gaussian_evidence()`](functions/dot-gaussian_evidence.md) | Gaussian evidence conditional on heterogeneity |
| [`.integrate_heterogeneity()`](functions/dot-integrate_heterogeneity.md) | Evidence averaged over the heterogeneity SD |
| [`.gaussian_state_log_evidence()`](functions/dot-gaussian_state_log_evidence.md) | Evidence at specified gates and mixture choices |
| [`.log_evidence()`](functions/dot-log_evidence.md) | Evidence across Gaussian inclusion states |
| [`.bias_branch_spec()`](functions/dot-bias_branch_spec.md) | Prior coordinates for a publication branch |
| [`.bias_bridge_coordinates()`](functions/dot-bias_bridge_coordinates.md) | Recover prior-scale publication draws |
| [`.bridge_likelihood()`](functions/dot-bridge_likelihood.md) | Joint factor at a bridge proposal |
| [`.bridge_estimate()`](functions/dot-bridge_estimate.md) | Bind the fitted model to joint evidence estimation |
| [`logml.brma()`](functions/logml.brma.md) | Reported log evidence |
| [`add_marglik.brma()`](functions/add_marglik.brma.md) | Store fitted-model evidence |
| [`.refresh_evidence()`](functions/dot-refresh_evidence.md) | Recompute saved results after chain extension |

## R/fit.R

| Name | Computes |
| --- | --- |
| [`.compile()`](functions/dot-compile.md) | Observation graph for the fitted posterior |
| [`.count_graph()`](functions/dot-count_graph.md) | Conditional observation nodes for the count models |
| [`.dependency_blocks()`](functions/dot-dependency_blocks.md) | Independent Gaussian blocks |
| [`.mv_kernel()`](functions/dot-mv_kernel.md) | Covariance basis and its coefficients |
| [`.mv_covariance()`](functions/dot-mv_covariance.md) | Covariance on a subset of rows |
| [`.multivariate_graph()`](functions/dot-multivariate_graph.md) | Gaussian likelihood with correlated sampling errors |
| [`.grouped_graph()`](functions/dot-grouped_graph.md) | Gaussian blocks with crossed group memberships |
| [`.covariance_tree()`](functions/dot-covariance_tree.md) | Shared branch representation of a group covariance |
| [`.eig2_fixed_graph()`](functions/dot-eig2_fixed_graph.md) | Blocks without random covariance |
| [`.eig2_graph()`](functions/dot-eig2_graph.md) | Diagonal plus shared-intercept likelihood after rotation |
| [`.covariance_graph()`](functions/dot-covariance_graph.md) | Cholesky likelihood for general Gaussian blocks |
| [`.new_analysis()`](functions/dot-new_analysis.md) | Inclusion events in the posterior sample |
| [`.fit_request()`](functions/dot-fit_request.md) | Posterior population of the resolved analysis |
| [`update.brma()`](functions/update.brma.md) | Extension of a fitted analysis |
| [`.rotated_graph()`](functions/dot-rotated_graph.md) | Gaussian likelihood in transformed coordinates |
| [`.sampling_factor()`](functions/dot-sampling_factor.md) | Latent representation of known sampling error |
| [`.gaussian_intercept_monitors()`](functions/dot-gaussian_intercept_monitors.md) | Conditional draws of a monitored random intercept |

## R/formula-parsing.R

| Name | Computes |
| --- | --- |
| [`.factor_contrasts()`](functions/dot-factor_contrasts.md) | Contrasts of the factors of a formula |
| [`.original_record()`](functions/dot-original_record.md) | Coefficients in original units |

## R/gaussian-average.R

| Name | Computes |
| --- | --- |
| [`.average_bias_nodes()`](functions/dot-average_bias_nodes.md) | Labels and slopes of the Gaussian mixture |
| [`.average_scale_nodes()`](functions/dot-average_scale_nodes.md) | Heterogeneity switches of the Gaussian mixture |
| [`.average_layout()`](functions/dot-average_layout.md) | Sampling coordinates of a Gaussian average |
| [`.average_resolved()`](functions/dot-average_resolved.md) | Resolution of Gaussian gate scores |
| [`.average_blocks()`](functions/dot-average_blocks.md) | Independent blocks of sampling covariance |

## R/gaussian-joint.R

| Name | Computes |
| --- | --- |
| [`.gaussian_joint_plan()`](functions/dot-gaussian_joint_plan.md) | Gaussian regression with an optional bias slope |
| [`.gaussian_location()`](functions/dot-gaussian_location.md) | Location columns of the fitted regression |
| [`.default_bias_set()`](functions/dot-default_bias_set.md) | Common graph for the bias updates |
| [`.average_location()`](functions/dot-average_location.md) | Switchable location terms of a bias average |

## R/hypothesis-allocation.R

| Name | Computes |
| --- | --- |
| [`.component_scale_local_target()`](functions/dot-component_scale_local_target.md) | Local shares of a shared component scale |
| [`.allocation_cases()`](functions/dot-allocation_cases.md) | SDs and shares after allocation gates |
| [`.beta_product_interval_mass()`](functions/dot-beta_product_interval_mass.md) | Probability in an interval of a product of fractions |
| [`.beta_product_probability()`](functions/dot-beta_product_probability.md) | Prior probabilities of a nested SD |
| [`.deep_probability()`](functions/dot-deep_probability.md) | Region tests with general allocation fractions |
| [`.block_correlation()`](functions/dot-block_correlation.md) | Correlation in a named covariance block |

## R/hypothesis.R

| Name | Computes |
| --- | --- |
| [`.share_target()`](functions/dot-share_target.md) | Target of a share of an ordered factor |
| [`.declared_operand()`](functions/dot-declared_operand.md) | Quantity named by a hypothesis |
| [`.affine()`](functions/dot-affine.md) | Affine contrast and its inclusion event |
| [`.project_target()`](functions/dot-project_target.md) | Prior and posterior of the same projected quantity |
| [`.point_masses()`](functions/dot-point_masses.md) | Grouped spike masses for display |
| [`.prior_partition_masses()`](functions/dot-prior_partition_masses.md) | Prior probabilities of intervals and boundary points |
| [`.point_evidence()`](functions/dot-point_evidence.md) | Evidence against a continuous point null |
| [`.hypothesis_source()`](functions/dot-hypothesis_source.md) | Point, region and multiple hypothesis comparisons |
| [`.hypothesis_table()`](functions/dot-hypothesis_table.md) | Populations and orientation of hypothesis tables |
| [`.several_values()`](functions/dot-several_values.md) | Support checks for candidate hypotheses |

## R/influence.R

| Name | Computes |
| --- | --- |
| [`.gls_geometry()`](functions/dot-gls_geometry.md) | GLS leverage and internally standardized residuals |
| [`residuals.brma()`](functions/residuals.brma.md) | Outcome and Pearson residuals |
| [`.log_interval_mass()`](functions/dot-log_interval_mass.md) | Gaussian interval log probability |
| [`.studentized()`](functions/dot-studentized.md) | Leave-one-out predictive residuals |
| [`.deletion_moments()`](functions/dot-deletion_moments.md) | Posterior changes after deleting one estimate |
| [`.cook_value()`](functions/dot-cook_value.md) | Cook's distance for fixed locations |
| [`.coefficient_block()`](functions/dot-coefficient_block.md) | Coordinates of posterior influence diagnostics |
| [`.covratio_values()`](functions/dot-covratio_values.md) | Change in posterior covariance determinant |
| [`influence.brma()`](functions/influence.brma.md) | Influence table and remaining heterogeneity |
| [`.vif_draws()`](functions/dot-vif_draws.md) | Generalized variance inflation by posterior draw |

## R/introspection.R

| Name | Computes |
| --- | --- |
| [`.interpret_effect()`](functions/dot-interpret_effect.md) | Posterior summaries in interpretation records |
| [`.context_distances()`](functions/dot-context_distances.md) | Sensitivity to conditioning on reporting context |

## R/jeffreys.R

| Name | Computes |
| --- | --- |
| [`.check_improper()`](functions/dot-check_improper.md) | Flat coefficients and powers of a normal likelihood |
| [`.check_informed()`](functions/dot-check_informed.md) | Scale regressions with flat effects |
| [`.selection_propriety()`](functions/dot-selection_propriety.md) | Propriety under publication selection |
| [`.jeffreys_rank()`](functions/dot-jeffreys_rank.md) | Rank for the Jeffreys constant |
| [`.jeffreys_code()`](functions/dot-jeffreys_code.md) | Jeffreys SD in the fitted graph |
| [`.jeffreys_factor()`](functions/dot-jeffreys_factor.md) | Jeffreys correction in posterior calculations |
| [`.positive_scale()`](functions/dot-positive_scale.md) | Right limit of a scale density |
| [`.check_point_null()`](functions/dot-check_point_null.md) | Propriety under a point restriction |

## R/marginal.R

| Name | Computes |
| --- | --- |
| [`.map_contributions()`](functions/dot-map_contributions.md) | Coefficient products in a location projection |
| [`.grid()`](functions/dot-grid.md) | Location at a marginal grid cell |
| [`.term_matrix()`](functions/dot-term_matrix.md) | A coefficient or factor cell in the requested basis |
| [`.transformed_correlation()`](functions/dot-transformed_correlation.md) | Correlation coordinates and defined draws |
| [`.marginal_design_matrix()`](functions/dot-marginal_design_matrix.md) | Scale and random design rows at a location setting |
| [`.marginal_design_sd()`](functions/dot-marginal_design_sd.md) | Mean heterogeneity SD over nuisance levels |
| [`.marginal_plan_q()`](functions/dot-marginal_plan_q.md) | Random coefficient weights for a marginal setting |
| [`.marginal_scale()`](functions/dot-marginal_scale.md) | Heterogeneity of one new true effect |
| [`summary.marginal_means.brma()`](functions/summary.marginal_means.brma.md) | Marginal estimates, predictive limits and row hypotheses |

## R/nested-weights.R

| Name | Computes |
| --- | --- |
| [`.nested_graph()`](functions/dot-nested_graph.md) | Shared coordinates for two cumulative weight priors |

## R/outcomes.R

| Name | Computes |
| --- | --- |
| [`.count_data()`](functions/dot-count_data.md) | Raw arm data and descriptive effect sizes |
| [`.midpoint()`](functions/dot-midpoint.md) | Priors for arm midpoints |
| [`known_v_factor()`](functions/known_v_factor.md) | Sampling error from independent and shared sources |
| [`.group_priors()`](functions/dot-group_priors.md) | One prior declaration per formula term |
| [`.scale_plan()`](functions/dot-scale_plan.md) | Heterogeneity regression and prior groups |

## R/paired.R

| Name | Computes |
| --- | --- |
| [`.hermite_rule()`](functions/dot-hermite_rule.md) | Standard normal integration nodes and log offsets |
| [`.midpoint_rule()`](functions/dot-midpoint_rule.md) | Integration over the midpoint prior |
| [`.pair_marginal()`](functions/dot-pair_marginal.md) | Deletion score for a pair of counts |
| [`.pair_profile()`](functions/dot-pair_profile.md) | Likelihood of a pair of counts as a function of the log ratio |

## R/plot-selectors.R

| Name | Computes |
| --- | --- |
| [`.selector_display()`](functions/dot-selector_display.md) | Variance allocation in a plot |
| [`.random_display()`](functions/dot-random_display.md) | Posterior masses for random coordinates |
| [`.plot_values()`](functions/dot-plot_values.md) | Posterior projections for parameter plots |
| [`.plot_prior_overlay()`](functions/dot-plot_prior_overlay.md) | Matching prior overlays |

## R/plots-core.R

| Name | Computes |
| --- | --- |
| [`.chart_probs()`](functions/dot-chart_probs.md) | Equal-tail interval probabilities |
| [`.chart_hd()`](functions/dot-chart_hd.md) | Pointwise posterior bands |

## R/plots-forest.R

| Name | Computes |
| --- | --- |
| [`.forest_mixture()`](functions/dot-forest_mixture.md) | Forest predictive density and output scale |
| [`.chart_forest()`](functions/dot-chart_forest.md) | Observed intervals and forest overlays |

## R/plots-funnel.R

| Name | Computes |
| --- | --- |
| [`.chart_quantile()`](functions/dot-chart_quantile.md) | Quantiles for weighted Gaussian contours |
| [`.chart_conditioned()`](functions/dot-chart_conditioned.md) | Contours with a retained Gaussian context |
| [`.chart_funnel_bands()`](functions/dot-chart_funnel_bands.md) | Outcome funnel contours |
| [`.chart_funnel()`](functions/dot-chart_funnel.md) | Residual and outcome funnel coordinates |

## R/plots-radial.R

| Name | Computes |
| --- | --- |
| [`.chart_qq()`](functions/dot-chart_qq.md) | Normal order-statistic reference |
| [`.chart_radial()`](functions/dot-chart_radial.md) | Radial precision and effect slopes |

## R/plots-regplot.R

| Name | Computes |
| --- | --- |
| [`.chart_regplot()`](functions/dot-chart_regplot.md) | Regression predictions at moderator settings |

## R/predict-groups.R

| Name | Computes |
| --- | --- |
| [`.linked_effects()`](functions/dot-linked_effects.md) | Effects of fitted groups at new rows |

## R/predict.R

| Name | Computes |
| --- | --- |
| [`.prediction_geometry()`](functions/dot-prediction_geometry.md) | Random design and marginal SDs |
| [`.block_active()`](functions/dot-block_active.md) | Inclusion and positive variance |
| [`.prediction_random()`](functions/dot-prediction_random.md) | Joint Gaussian innovations |
| [`.gaussian_update()`](functions/dot-gaussian_update.md) | Conditional Gaussian innovation |
| [`.conditional_effect_moments()`](functions/dot-conditional_effect_moments.md) | Latent uncertainty at fitted rows |
| [`.reconstruct_selection()`](functions/dot-reconstruct_selection.md) | Reconstruction after publication |
| [`.selection_predict()`](functions/dot-selection_predict.md) | Joint selected prediction |
| [`predict.brma()`](functions/predict.brma.md) | Prediction by design and conditioning depth |
| [`.public_draws()`](functions/dot-public_draws.md) | Reported joint posterior coordinates |
| [`.count_response()`](functions/dot-count_response.md) | Two-arm response prediction |
| [`.selected_prediction()`](functions/dot-selected_prediction.md) | Independent publication intervals |

## R/prior-allocation.R

| Name | Computes |
| --- | --- |
| [`.allocated_sd()`](functions/dot-allocated_sd.md) | Prior of an SD allocated along a path |
| [`.allocation_prior_cases()`](functions/dot-allocation_prior_cases.md) | Displayed prior conditional on allocation events |
| [`.random_prior()`](functions/dot-random_prior.md) | Marginal prior of a random component |
| [`.axis_prior()`](functions/dot-axis_prior.md) | Prior projections of independent SD declarations |

## R/prior-display.R

| Name | Computes |
| --- | --- |
| [`.prior_request()`](functions/dot-prior_request.md) | Prior measure requested by a parameter label |
| [`.prior_quantiles_of()`](functions/dot-prior_quantiles_of.md) | Source quantiles for a continuous prior curve |
| [`.prior_poles_of()`](functions/dot-prior_poles_of.md) | Support and singularities on the displayed scale |
| [`.prior_density_parts()`](functions/dot-prior_density_parts.md) | Prior curve and point probabilities |
| [`.prior_panel()`](functions/dot-prior_panel.md) | Prior band for a publication bias mechanism |

## R/prior-projection.R

| Name | Computes |
| --- | --- |
| [`.integrated_values()`](functions/dot-integrated_values.md) | A continuous prior mixed over scales and locations |
| [`.beta_product_scale_upper_density()`](functions/dot-beta_product_scale_upper_density.md) | Upper limit of an allocated SD density |
| [`.beta_product_scale_density()`](functions/dot-beta_product_scale_density.md) | Continuous density of an allocated scale |
| [`.curve_range()`](functions/dot-curve_range.md) | Working interval for a projected prior |
| [`.project_shrinkage()`](functions/dot-project_shrinkage.md) | Prior contrast within a shrinkage unit |
| [`.linear_prior()`](functions/dot-linear_prior.md) | Prior law of a reported contrast |
| [`.mapped_density()`](functions/dot-mapped_density.md) | Density under a monotone prior transformation |
| [`.scale_prior()`](functions/dot-scale_prior.md) | Displayed law of an SD or log SD intercept |
| [`.dynamic_prior()`](functions/dot-dynamic_prior.md) | Prior of a contrast with one stochastic multiplier |

## R/prior-weights.R

| Name | Computes |
| --- | --- |
| [`.prior_weight_components()`](functions/dot-prior_weight_components.md) | Marginal prior of a publication weight |
| [`.weight_expectation()`](functions/dot-weight_expectation.md) | Mean of a prior weight component |
| [`.prior_weights()`](functions/dot-prior_weights.md) | Pointwise prior band for the weight function |

## R/random-graph.R

| Name | Computes |
| --- | --- |
| [`.random_graph()`](functions/dot-random_graph.md) | Gaussian random blocks in the observation graph |
| [`.selection_coordinates()`](functions/dot-selection_coordinates.md) | Coordinates of retained selection intercepts |

## R/rank-one.R

| Name | Computes |
| --- | --- |
| [`.rank_one_terms()`](functions/dot-rank_one_terms.md) | Normal scores with one shared sampling error |

## R/request.R

| Name | Computes |
| --- | --- |
| [`.unit_sd()`](functions/dot-unit_sd.md) | Unit information for prior scales |
| [`.resolve()`](functions/dot-resolve.md) | Analysis model and default priors |
| [`.improper_redundancy()`](functions/dot-improper_redundancy.md) | Redundant estimates at zero heterogeneity |
| [`.sampling_eigen()`](functions/dot-sampling_eigen.md) | Sampling constraints by covariance block |
| [`.random_constraints()`](functions/dot-random_constraints.md) | Random variation in sampling constraints |
| [`.improper_state()`](functions/dot-improper_state.md) | Constraints remaining after integration over effects |
| [`.check_redundant()`](functions/dot-check_redundant.md) | Support with singular sampling covariance |
| [`.unit_variance()`](functions/dot-unit_variance.md) | Mean marginal variance of the random effects for a unit SD |
| [`.total_division()`](functions/dot-total_division.md) | Division of the total heterogeneity by `prior_R2()` |
| [`.take_spikes()`](functions/dot-take_spikes.md) | Term inclusion from a spike prior |
| [`.nonnegative_law()`](functions/dot-nonnegative_law.md) | Restriction of an SD prior |
| [`.scalar_mixture()`](functions/dot-scalar_mixture.md) | Scalar prior alternatives |

## R/rows.R

| Name | Computes |
| --- | --- |
| [`.gaussian_inputs()`](functions/dot-gaussian_inputs.md) | Sampling covariance on retained Gaussian rows |

## R/sampler-plan.R

| Name | Computes |
| --- | --- |
| [`.sampler_sites()`](functions/dot-sampler_sites.md) | Coordinates of a sampler declaration |
| [`.location_transport()`](functions/dot-location_transport.md) | Transport of a gated location term |
| [`.dense_selection_exchange()`](functions/dot-dense_selection_exchange.md) | When to use auxiliary observations for selection |
| [`.effect_moves_supported()`](functions/dot-effect_moves_supported.md) | Direct random effect coordinates |
| [`.paired_effect()`](functions/dot-paired_effect.md) | Study deviations in paired counts |
| [`.sampler_groups()`](functions/dot-sampler_groups.md) | Conditional updates of the fitted graph |
| [`.variance_tree()`](functions/dot-variance_tree.md) | Variance shares for joint moves |
| [`.marginal_components()`](functions/dot-marginal_components.md) | Integrated variance components |
| [`.sampled_effects()`](functions/dot-sampled_effects.md) | Retained multivariate selection effects |
| [`.random_effect_moves()`](functions/dot-random_effect_moves.md) | Study effects and the variance allocation |
| [`.bias_model_jumps()`](functions/dot-bias_model_jumps.md) | Independent and clustered bias models |
| [`.declare_samplers()`](functions/dot-declare_samplers.md) | Composition of posterior updates |

## R/scalar-blocks.R

| Name | Computes |
| --- | --- |
| [`.independent_share()`](functions/dot-independent_share.md) | Shares from independently declared coefficient SDs |
| [`.block_target()`](functions/dot-block_target.md) | Scalar hypotheses within a named random block |
| [`.secondary_probability()`](functions/dot-secondary_probability.md) | Two fractions of a fixed variance |

## R/scalar-case.R

| Name | Computes |
| --- | --- |
| [`.divided_part()`](functions/dot-divided_part.md) | Prior of an allocated part of a divided total |
| [`.scalar_prior_cases()`](functions/dot-scalar_prior_cases.md) | Prior mixture for a scalar hypothesis |
| [`.allocation_share()`](functions/dot-allocation_share.md) | A share within a retained set of components |

## R/scalar-correlations.R

| Name | Computes |
| --- | --- |
| [`.cpc_target()`](functions/dot-cpc_target.md) | Pairwise correlation in an unrestricted random block |
| [`.rotation_probability()`](functions/dot-rotation_probability.md) | Correlation after moving the intercept |

## R/scalar-evaluate.R

| Name | Computes |
| --- | --- |
| [`.division_target()`](functions/dot-division_target.md) | Tests of the total heterogeneity and of the share of the moderators |
| [`.share_loglik()`](functions/dot-share_loglik.md) | Conditional density of a share that changes the scale regression |
| [`.scalar_target()`](functions/dot-scalar_target.md) | Scalar test branches and their inclusion events |
| [`.split_values()`](functions/dot-split_values.md) | Realized fraction of retained variance |
| [`.law_inv_moment()`](functions/dot-law_inv_moment.md) | Inverse moment of a positive root |
| [`.law_variance_zero_density()`](functions/dot-law_variance_zero_density.md) | Right limit of a variance density |
| [`.split_zero_asymptotic()`](functions/dot-split_zero_asymptotic.md) | Leading power and coefficient of a share near zero |
| [`.split_zero_density()`](functions/dot-split_zero_density.md) | Density at zero after a variance split |
| [`.multi_split_zero_density()`](functions/dot-multi_split_zero_density.md) | Zero limit along a nested variance path |
| [`.scalar_probability()`](functions/dot-scalar_probability.md) | Prior density and strict tails within a scalar branch |
| [`.scalar_prior()`](functions/dot-scalar_prior.md) | Prior law on the reported test scale |
| [`.scalar_projection()`](functions/dot-scalar_projection.md) | Posterior draws of a reported scalar |
| [`.scalar_bounds()`](functions/dot-scalar_bounds.md) | Bounds of a continuous scalar projection |

## R/scalar-scale.R

| Name | Computes |
| --- | --- |
| [`.scale_target()`](functions/dot-scale_target.md) | Heterogeneity at the predictor origin |
| [`.scale_shift_law_prob()`](functions/dot-scale_shift_law_prob.md) | Prior at the original scale intercept |

## R/selected-joint-rng.R

| Name | Computes |
| --- | --- |
| [`.publication_anchor()`](functions/dot-publication_anchor.md) | Joint publication sampling from a selected anchor |
| [`.publication_tilt_nested()`](functions/dot-publication_tilt_nested.md) | Tilting common and group factors for product selection |
| [`.selected_joint_rng()`](functions/dot-selected_joint_rng.md) | Replicating a Gaussian publication event |

## R/selection-cluster.R

| Name | Computes |
| --- | --- |
| [`.cluster_sampling_score()`](functions/dot-cluster_sampling_score.md) | Deleting sampling errors from a publication event |
| [`.selection_cluster_score()`](functions/dot-selection_cluster_score.md) | Joint deletion of a cluster given sampled errors |

## R/selection-delete.R

| Name | Computes |
| --- | --- |
| [`.selection_step()`](functions/dot-selection_step.md) | Mass, moments and tails of a weighted normal row |
| [`.sampling_deletion()`](functions/dot-sampling_deletion.md) | Estimate deletion with retained sampling errors |
| [`.selection_deletion()`](functions/dot-selection_deletion.md) | Predictive law for one deleted estimate |

## R/selection-evaluate.R

| Name | Computes |
| --- | --- |
| [`.selection_frame()`](functions/dot-selection_frame.md) | Gaussian sources inside and outside publication selection |
| [`.selection_joint()`](functions/dot-selection_joint.md) | Joint likelihood of selected Gaussian blocks |
| [`.selection_repetitions()`](functions/dot-selection_repetitions.md) | Additional repetitions of weighted selected estimates |

## R/selection-gates.R

| Name | Computes |
| --- | --- |
| [`.selection_gates()`](functions/dot-selection_gates.md) | Moderator gates under selection |

## R/selection-plan.R

| Name | Computes |
| --- | --- |
| [`.selection_plan()`](functions/dot-selection_plan.md) | Sources and independent blocks of a selection model |
| [`.used_coefficients()`](functions/dot-used_coefficients.md) | Reduced design for exchangeable random coefficients |
| [`.selection_latent()`](functions/dot-selection_latent.md) | Gaussian auxiliary coordinates |
| [`.selection_graph()`](functions/dot-selection_graph.md) | Gaussian graph with vector selection |

## R/selection-projection.R

| Name | Computes |
| --- | --- |
| [`.project_event()`](functions/dot-project_event.md) | Projecting a complete publication event onto one z score |
| [`.selection_z_density()`](functions/dot-selection_z_density.md) | Selected predictive z curves at three conditioning depths |

## R/summary-R2.R

| Name | Computes |
| --- | --- |
| [`.heterogeneity_split()`](functions/dot-heterogeneity_split.md) | Variance of the true effects explained by moderators and random effects |

## R/summary.R

| Name | Computes |
| --- | --- |
| [`.model_states()`](functions/dot-model_states.md) | Joint posterior model membership |
| [`.assess_chains()`](functions/dot-assess_chains.md) | Convergence of sampled coordinates and indicators |
| [`.summary_blocks()`](functions/dot-summary_blocks.md) | Posterior values and conditioning events |
| [`coef.brma()`](functions/coef.brma.md) | Posterior means and gate frequencies |
| [`.estimate_bt_table()`](functions/dot-estimate_bt_table.md) | Posterior summaries of a reported block |
| [`.inclusion_scope()`](functions/dot-inclusion_scope.md) | Models that an inclusion probability counts |
| [`.inclusion_row()`](functions/dot-inclusion_row.md) | Evidence for a model event |
| [`summary.brma()`](functions/summary.brma.md) | Component and parameter summaries |
| [`summary_models.RoBMA()`](functions/summary_models.RoBMA.md) | Declared marginal and individual models |
| [`.scale_coordinates()`](functions/dot-scale_coordinates.md) | SD at the intercept of a scale formula |

## R/transform.R

| Name | Computes |
| --- | --- |
| [`.effect_transform()`](functions/dot-effect_transform.md) | Effect measures and their density Jacobians |

## R/variance.R

| Name | Computes |
| --- | --- |
| [`.group_kernel()`](functions/dot-group_kernel.md) | Known covariance between grouping levels |
| [`.random_design()`](functions/dot-random_design.md) | Random coefficient and index designs |
| [`.mv_plan()`](functions/dot-mv_plan.md) | Random covariance with known sampling error |
| [`.attach_variance()`](functions/dot-attach_variance.md) | Priors of a shared scale and variance fraction |
| [`.latent_plan()`](functions/dot-latent_plan.md) | Independent coordinates of latent effects |
| [`.study_scales()`](functions/dot-study_scales.md) | Heterogeneity SD by row |
| [`.tau_draws()`](functions/dot-tau_draws.md) | Mean of the row scales |
| [`.sampling_cov()`](functions/dot-sampling_cov.md) | Sampling covariance of the retained estimates |
| [`.latent_cov()`](functions/dot-latent_cov.md) | Random-effect covariance before observing the estimates |
| [`.component_switches()`](functions/dot-component_switches.md) | Formula inclusion in an averaged model |
| [`.between_share()`](functions/dot-between_share.md) | Between and within variance multipliers |
| [`.total_sd()`](functions/dot-total_sd.md) | Realized aggregate SD |

## R/zplot.R

| Name | Computes |
| --- | --- |
| [`.z_population()`](functions/dot-z_population.md) | Gaussian prediction on the z scale |
| [`.z_cluster()`](functions/dot-z_cluster.md) | Integrating selected z densities |
| [`.z_conducted()`](functions/dot-z_conducted.md) | Studies conducted behind the published ones |
| [`.z_unit()`](functions/dot-z_unit.md) | Conducted estimates of one publication unit |
| [`as_zplot.brma()`](functions/as_zplot.brma.md) | Discovery probability in the reference literature |
| [`summary.zplot_brma()`](functions/summary.zplot_brma.md) | Discovery and missing-count summaries |
| [`.chart_hist()`](functions/dot-chart_hist.md) | Observed z histogram |
| [`.z_slices()`](functions/dot-z_slices.md) | Fitted and extrapolated z curves |

## src/jeffreys.h

| Name | Computes |
| --- | --- |
| [`jeffreys::clustered()`](functions/jeffreys__clustered.md) | Information from independent clusters |
| [`jeffreys::dense()`](functions/jeffreys__dense.md) | Information from a correlated block |
| [`jeffreys::log_density()`](functions/jeffreys__log_density.md) | Conditional Jeffreys prior for the heterogeneity SD |

## src/mv_postfit.cpp

| Name | Computes |
| --- | --- |
| [`log_norm_tail_neg()`](functions/log_norm_tail_neg.md) | A small normal tail |
| [`log_norm_interval()`](functions/log_norm_interval.md) | A normal log interval probability |
| [`assemble_block_cov()`](functions/assemble_block_cov.md) | The post-fit block covariance |
| [`block_rcond1()`](functions/block_rcond1.md) | The precision availability diagnostic |
| [`rm_mv_terms()`](functions/rm_mv_terms.md) | The joint Gaussian score and deletion moments |
| [`rm_mv_gls_geometry()`](functions/rm_mv_gls_geometry.md) | The GLS leverage and residual sums |
| [`rm_mv_cond_moments()`](functions/rm_mv_cond_moments.md) | The conditional latent moments |
| [`rm_mixture_intervals()`](functions/rm_mixture_intervals.md) | Equal-mass predictive intervals |
| [`eval_selection_log_norm()`](functions/eval_selection_log_norm.md) | The post-fit row log normalizer |
| [`rm_normal_selection_loglik()`](functions/rm_normal_selection_loglik.md) | The conditional Gaussian row log likelihood |
| [`rm_normal_selection_cond_loglik()`](functions/rm_normal_selection_cond_loglik.md) | The conditional ordinate likelihood |
| [`rm_mv_block_score()`](functions/rm_mv_block_score.md) | The Gaussian block location score |
| [`solve_selected_quantiles()`](functions/solve_selected_quantiles.md) | The selected mixture inverse |
| [`rm_selected_mixture_quantiles()`](functions/rm_selected_mixture_quantiles.md) | The precomputed selected quantiles |
| [`rm_selected_chart_quantiles()`](functions/rm_selected_chart_quantiles.md) | The predictive chart quantiles |
| [`rm_z_slices()`](functions/rm_z_slices.md) | The row-averaged z ordinates |
| [`rm_mv_gaussian_normal_eq()`](functions/rm_mv_gaussian_normal_eq.md) | The likelihood terms of a Gaussian coordinate |
| [`rng_sel_intervals()`](functions/rng_sel_intervals.md) | The selected row innovation |
| [`rng_item_box_bound()`](functions/rng_item_box_bound.md) | The rejection bound for a Gaussian row |
| [`rng_sample_r1()`](functions/rng_sample_r1.md) | The one-factor publication draw |
| [`rng_sample_nested()`](functions/rng_sample_nested.md) | The nested publication draw |
| [`rm_selected_joint_rng_block()`](functions/rm_selected_joint_rng_block.md) | The product publication block |
| [`zcl_add_gaussian_grid()`](functions/zcl_add_gaussian_grid.md) | A Gaussian grid contribution |
| [`zcl_sel_norm()`](functions/zcl_sel_norm.md) | The conditional z normalizer |
| [`zcl_integrate_1d()`](functions/zcl_integrate_1d.md) | The inverse reporting mass and discovery integral |
| [`zcl_integrate_density()`](functions/zcl_integrate_density.md) | The reporting density integral |
| [`rm_z_cluster()`](functions/rm_z_cluster.md) | The clustered z curve |
| [`rm_selection_step()`](functions/rm_selection_step.md) | The step-weighted moments and tails |
| [`rm_mv_vif()`](functions/rm_mv_vif.md) | Draw-specific generalized variance inflation |
| [`rm_jeffreys_cov()`](functions/rm_jeffreys_cov.md) | The multivariate Jeffreys replay factor |

## src/pair_profile.h

| Name | Computes |
| --- | --- |
| [`rm::pair_profile_integral()`](functions/rm__pair_profile_integral.md) | Normal average of a pair likelihood profile |

## src/paired.cpp

| Name | Computes |
| --- | --- |
| [`Pair::evaluate()`](functions/Pair__evaluate.md) | Log integrand for a pair of arms |
| [`Pair::integrate()`](functions/Pair__integrate.md) | Adaptive integration of the pair |
| [`rm_pair_scores()`](functions/rm_pair_scores.md) | Draw by estimate matrix of paired scores |

## src/projection.h

| Name | Computes |
| --- | --- |
| [`rm::sel::Projection::run()`](functions/rm__sel__Projection__run.md) | Gaussian factor projection of a publication event |

## src/rm_selection_batch.h

| Name | Computes |
| --- | --- |
| [`rm::reconstruct_retained_block_batch()`](functions/rm__reconstruct_retained_block_batch.md) | Gaussian deviations for retained random sources |
| [`rm::reconstruct_sampling_block_batch()`](functions/rm__reconstruct_sampling_block_batch.md) | Reconstructing the sampling error in a selected block |

## src/selection_event.h

| Name | Computes |
| --- | --- |
| [`rm::sel::Event::observed()`](functions/rm__sel__Event__observed.md) | Observed publication weight |
| [`rm::sel::Event::r1_logpdf()`](functions/rm__sel__Event__r1_logpdf.md) | Gaussian density with one common factor |
| [`rm::sel::Event::normal_integral()`](functions/rm__sel__Event__normal_integral.md) | Split integration over one standard normal |
| [`rm::sel::Event::evaluate()`](functions/rm__sel__Event__evaluate.md) | Selected Gaussian likelihood with retained sampling errors |

## src/selection_exchange.h

| Name | Computes |
| --- | --- |
| [`rm::sel::ExchangeLaw::score()`](functions/rm__sel__ExchangeLaw__score.md) | Publication score at a shared residual |
| [`rm::sel::ExchangeLaw::propose()`](functions/rm__sel__ExchangeLaw__propose.md) | Direct draw from a selected Gaussian block |
| [`rm::sel::ExchangeEnvelope::build()`](functions/rm__sel__ExchangeEnvelope__build.md) | Half-space envelope for rare publication events |
| [`rm::sel::ExchangeEnvelope::propose()`](functions/rm__sel__ExchangeEnvelope__propose.md) | Draw from the envelope and test all cuts |
| [`rm::sel::exchange_correction()`](functions/rm__sel__exchange_correction.md) | Exchange correction for a reversible proposal |

## src/selection_integrals.cpp

| Name | Computes |
| --- | --- |
| [`rm::sel::Event::conditional_ac()`](functions/rm__sel__Event__conditional_ac.md) | Publication weight conditional on a common factor |
| [`rm::sel::Event::full_factor()`](functions/rm__sel__Event__full_factor.md) | Recovery of a diagonal plus rank-one covariance |
| [`rm::sel::Event::factor_integral_ptr()`](functions/rm__sel__Event__factor_integral_ptr.md) | One-factor publication normalizer |
| [`rm::sel::Event::sequence()`](functions/rm__sel__Event__sequence.md) | Sequential integration of a Gaussian product |
| [`rm::sel::Event::shifts()`](functions/rm__sel__Event__shifts.md) | Centers for sampling rare common bins |
| [`rm::sel::Event::mixture()`](functions/rm__sel__Event__mixture.md) | Importance weight under a mixture of shifted proposals |
| [`rm::sel::Event::dense()`](functions/rm__sel__Event__dense.md) | Shifted Halton integration for dependent estimates |
| [`rm::sel::Event::nested()`](functions/rm__sel__Event__nested.md) | Nested Gaussian integration by publication group or product |
| [`rm::sel::Event::proposal_dense()`](functions/rm__sel__Event__proposal_dense.md) | Fixed dense rule for a proposal |
| [`rm::sel::projected_log_mass()`](functions/rm__sel__projected_log_mass.md) | Sequential Gaussian approximation of a publication probability |
| [`rm::sel::Event::proposal()`](functions/rm__sel__Event__proposal.md) | Coarse normalizer for a corrected transition |
| [`rm::sel::Event::normalizer_cov()`](functions/rm__sel__Event__normalizer_cov.md) | Gaussian publication normalizer |
| [`rm::sel::Event::sampling_error()`](functions/rm__sel__Event__sampling_error.md) | Conditional realization of a retained sampling error |

## src/selection_jags.cpp

| Name | Computes |
| --- | --- |
| [`Selected::logDensity()`](functions/Selected__logDensity.md) | The selected JAGS observation block |
| [`Project::evaluate()`](functions/Project__evaluate.md) | A Gaussian random effect |
| [`BlockChol::evaluate()`](functions/BlockChol__evaluate.md) | The retained covariance factor |
| [`ApplyChol::evaluate()`](functions/ApplyChol__evaluate.md) | The retained Gaussian innovation |
| [`uni_active_normalizer()`](functions/uni_active_normalizer.md) | The active step normalizer |
| [`UniSelected::logDensity()`](functions/UniSelected__logDensity.md) | The independent selected JAGS rows |
| [`MvEig2::logDensity()`](functions/MvEig2__logDensity.md) | The rotated Gaussian likelihood |
| [`MvGrouped::logDensity()`](functions/MvGrouped__logDensity.md) | The crossed Gaussian likelihood |
| [`MvTree::logDensity()`](functions/MvTree__logDensity.md) | The tree Gaussian likelihood |
| [`BlockCovChol::evaluate()`](functions/BlockCovChol__evaluate.md) | The total covariance factor |
| [`MvChol::logDensity()`](functions/MvChol__logDensity.md) | The factored JAGS likelihood |
| [`BlockCov::evaluate()`](functions/BlockCov__evaluate.md) | The candidate covariance matrix |
| [`JeffreysClustered::logDensity()`](functions/JeffreysClustered__logDensity.md) | The clustered Jeffreys prior |
| [`JeffreysCov::logDensity()`](functions/JeffreysCov__logDensity.md) | The block Jeffreys prior |
| [`PairRepetitions::logDensity()`](functions/PairRepetitions__logDensity.md) | Additional repetitions of a pair of counts |
| [`SelectedRepetitions::logDensity()`](functions/SelectedRepetitions__logDensity.md) | Additional repetitions of a selected estimate |
| [`rm_jeffreys()`](functions/rm_jeffreys.md) | The clustered Jeffreys replay factor |
| [`rm_eval_selection_proposal()`](functions/rm_eval_selection_proposal.md) | The selection proposal score |

## src/selection_paths.h

| Name | Computes |
| --- | --- |
| [`rm::sel::paths::sum()`](functions/rm__sel__paths__sum.md) | Batched Gaussian importance contributions |

## src/selection_r.cpp

| Name | Computes |
| --- | --- |
| [`rm_project()`](functions/rm_project.md) | Gaussian deviation from supplied noise |

## src/selection_repeat.h

| Name | Computes |
| --- | --- |
| [`rm::selected_repetition()`](functions/rm__selected_repetition.md) | Selected estimate averaged over its estimate-level effect |

## src/selection_types.h

| Name | Computes |
| --- | --- |
| [`rm::sel::eval_active_row()`](functions/rm__sel__eval_active_row.md) | Mean weight of one Gaussian row |
| [`rm::sel::Gaussian::logpdf()`](functions/rm__sel__Gaussian__logpdf.md) | Joint Gaussian density from a triangular factor |

## src/tiled_matrix.h

| Name | Computes |
| --- | --- |
| [`robma::tiled::cholesky()`](functions/robma__tiled__cholesky.md) | Determinant and quadratic correction for grouped normals |
