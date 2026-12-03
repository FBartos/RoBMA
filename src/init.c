/*
    This file is based on file in the runjags package (version 2.0)
    The previous version of the file is Copyright (C) Matthew Denwood, licensed under GPL-2.
*/

#include <stdlib.h>
#include <R_ext/Rdynload.h>
#include <Rinternals.h> // for SEXP

#include "glmm-aghq.h"

extern void getjagsversions(int *forced, int *assumed, int *detected, int *used);
extern SEXP RoBMA_outcome_hash_raw(SEXP payload);
extern SEXP RoBMA_native_unwind_probe(SEXP action, SEXP callback, SEXP threads);
extern SEXP RoBMA_native_thread_probe(SEXP action, SEXP rows, SEXP threads);
extern void RoBMA_native_threads_init(void);
extern SEXP RoBMA_selnorm_cache_control(SEXP capacity_bytes, SEXP clear);
extern SEXP RoBMA_selnorm_normal_upper_tail(SEXP x, SEXP scalar);
extern SEXP RoBMA_selnorm_star_lanes(SEXP cap);
extern SEXP RoBMA_selnorm_star_requirements(SEXP features);
extern SEXP RoBMA_selnorm_linear_plan(SEXP mean, SEXP coefficient, SEXP settings);
extern SEXP RoBMA_selnorm_star_node_cache(SEXP input);
extern SEXP RoBMA_selnorm_star_grid(SEXP z, SEXP weight, SEXP settings, SEXP coefficient, SEXP accum, SEXP lane);
extern SEXP RoBMA_selnorm_star_normalizers(SEXP nodes, SEXP settings, SEXP omega, SEXP lower, SEXP upper, SEXP lane);
extern SEXP RoBMA_selnorm_star_emit(SEXP scale, SEXP product, SEXP factor, SEXP lane);
extern SEXP RoBMA_selnorm_star_ordinates(SEXP z, SEXP settings, SEXP lane);
extern SEXP RoBMA_selnorm_set_native_threads(SEXP threads);
extern SEXP RoBMA_selnorm_row_schedule(SEXP rows, SEXP work_per_row);
extern SEXP RoBMA_selnorm_qmc_z(void);
extern SEXP RoBMA_selnorm_tail_lanes_check(SEXP locations, SEXP offset, SEXP inverse_sd, SEXP last, SEXP step);
extern SEXP RoBMA_selnorm_rule_weights_check(SEXP log_weights);
extern SEXP RoBMA_selnorm_double_rule_weights_check(SEXP nodes, SEXP log_weights, SEXP shift, SEXP evict);
extern SEXP RoBMA_selnorm_certificate_probe(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
  SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP RoBMA_selnorm_certificate_gap(SEXP nodes, SEXP mean);
extern SEXP RoBMA_selnorm_cache_snapshot(void);
extern SEXP RoBMA_selnorm_cache_restore(SEXP snapshots);
extern SEXP RoBMA_selnorm_sampler_control(SEXP enabled, SEXP settings, SEXP clear);
extern SEXP RoBMA_selnorm_sampler_report(SEXP clear);
extern SEXP RoBMA_corrected_block_test(SEXP fixed_order, SEXP trace);
extern SEXP RoBMA_corrected_sampler_test(SEXP flags, SEXP clear, SEXP scores);
extern SEXP RoBMA_step_row_cache_test(SEXP flags, SEXP clear, SEXP probe);
extern SEXP RoBMA_location_block_report(SEXP clear);
extern SEXP RoBMA_location_block_evidence(SEXP clear);
extern SEXP RoBMA_location_block_test(SEXP mutant, SEXP probe);
extern SEXP RoBMA_location_block_test_config(SEXP config);
extern SEXP RoBMA_location_block_test_trace(void);
extern SEXP RoBMA_location_block_test_sequence(void);
extern SEXP RoBMA_location_block_test_numeric(SEXP what, SEXP a, SEXP b);
extern SEXP RoBMA_location_bias_evidence(SEXP clear);
extern SEXP RoBMA_location_scale_report(SEXP clear);
extern SEXP RoBMA_location_scale_test_config(SEXP config);
extern SEXP RoBMA_location_scale_test(SEXP what, SEXP index, SEXP chain, SEXP values);
extern SEXP RoBMA_step_row_derivative_probe(SEXP y, SEXP mean, SEXP row, SEXP omega, SEXP lower, SEXP upper, SEXP means);
extern SEXP RoBMA_selnorm_factor_rule_affordable(SEXP order, SEXP rank);
extern SEXP RoBMA_selnorm_surrogate_probe(SEXP kind, SEXP x, SEXP parameters, SEXP settings,
                                          SEXP unchecked);
extern SEXP RoBMA_glmm_binom_marginal_loglik(SEXP ai, SEXP ci,
                                             SEXP n1i, SEXP n2i,
                                             SEXP mu_samples,
                                             SEXP tau_within,
                                             SEXP weights,
                                             SEXP theta_grid,
                                             SEXP log_theta_weights,
                                             SEXP logit_pi_grid,
                                             SEXP log_pi_weights);
extern SEXP RoBMA_glmm_binom_marginal_loglik_row_sum(SEXP ai, SEXP ci,
                                                     SEXP n1i, SEXP n2i,
                                                     SEXP mu_samples,
                                                     SEXP tau_within,
                                                     SEXP weights,
                                                     SEXP theta_grid,
                                                     SEXP log_theta_weights,
                                                     SEXP logit_pi_grid,
                                                     SEXP log_pi_weights);
extern SEXP RoBMA_glmm_pois_marginal_loglik(SEXP x1i, SEXP x2i,
                                            SEXP t1i, SEXP t2i,
                                            SEXP mu_samples,
                                            SEXP tau_within,
                                            SEXP weights,
                                            SEXP theta_grid,
                                            SEXP log_theta_weights,
                                            SEXP log_phi_grid,
                                            SEXP log_phi_weights);
extern SEXP RoBMA_glmm_pois_marginal_loglik_row_sum(SEXP x1i, SEXP x2i,
                                                    SEXP t1i, SEXP t2i,
                                                    SEXP mu_samples,
                                                    SEXP tau_within,
                                                    SEXP weights,
                                                    SEXP theta_grid,
                                                    SEXP log_theta_weights,
                                                    SEXP log_phi_grid,
                                                    SEXP log_phi_weights);
extern SEXP RoBMA_glmm_binom_conditional_loglik_sum(SEXP ai, SEXP ci,
                                                    SEXP n1i, SEXP n2i,
                                                    SEXP mu_samples,
                                                    SEXP logit_baserate,
                                                    SEXP weights);
extern SEXP RoBMA_glmm_pois_conditional_loglik_sum(SEXP x1i, SEXP x2i,
                                                   SEXP t1i, SEXP t2i,
                                                   SEXP mu_samples,
                                                   SEXP log_phi,
                                                   SEXP weights);
extern SEXP RoBMA_plot_normal_mixture_quantiles(SEXP mean, SEXP sd,
                                                SEXP probs, SEXP weights);
extern SEXP RoBMA_plot_selnorm_mixture_quantiles(SEXP mean, SEXP sd,
                                                 SEXP se, SEXP probs,
                                                 SEXP weights, SEXP selected,
                                                 SEXP omega, SEXP alpha,
                                                 SEXP phack_kind,
                                                 SEXP kernel_mode,
                                                 SEXP z_lower, SEXP z_upper,
                                                 SEXP sign, SEXP q,
                                                 SEXP phack_z_source,
                                                 SEXP phack_z_dest,
                                                 SEXP segment_bounds,
                                                 SEXP segment_step_bin,
                                                 SEXP segment_phack_region,
                                                 SEXP telescope_probabilities);
extern SEXP RoBMA_selnorm_kernel_loglik_matrix(SEXP yi, SEXP mu_num,
                                               SEXP sigma_num, SEXP mu_norm,
                                               SEXP sigma_norm, SEXP sei,
                                               SEXP weights, SEXP omega,
                                               SEXP alpha, SEXP phack_kind,
                                               SEXP kernel_mode,
                                               SEXP z_lower, SEXP z_upper,
                                               SEXP obs_bin, SEXP sign,
                                               SEXP q,
                                               SEXP phack_z_source,
                                                   SEXP phack_z_dest,
                                                   SEXP segment_bounds,
                                                   SEXP segment_step_bin,
                                                   SEXP segment_phack_region,
                                                   SEXP telescope_probabilities, SEXP bias_exempt);
extern SEXP RoBMA_selnorm_mnorm_step_loglik_batch(
    SEXP yi, SEXP means, SEXP covariance_lower, SEXP sei, SEXP omega,
    SEXP z_lower, SEXP z_upper, SEXP obs_bin, SEXP sign,
    SEXP telescope_probabilities, SEXP kernel_mode, SEXP qmc,
    SEXP points, SEXP scrambles, SEXP relative_tolerance,
    SEXP return_normalizer, SEXP vector_rule, SEXP normalizer_quadrature);
extern SEXP RoBMA_selnorm_sampling_conditioned_batch(
    SEXP yi, SEXP means, SEXP sampling_lower, SEXP diagonal, SEXP loading,
    SEXP rank, SEXP sampling_auxiliary, SEXP random_auxiliary, SEXP sei,
    SEXP omega, SEXP z_lower, SEXP z_upper, SEXP obs_bin, SEXP sign,
    SEXP kernel_mode, SEXP telescope_probabilities, SEXP vector_rule,
    SEXP group_index, SEXP qmc, SEXP initial_points, SEXP max_points,
    SEXP scrambles, SEXP relative_tolerance,
    SEXP cluster_nodes, SEXP cluster_log_weights, SEXP cluster_orders,
    SEXP factor_nodes, SEXP factor_log_weights, SEXP factor_orders);
extern SEXP RoBMA_selnorm_sampling_deletion_loglik_batch(
    SEXP yi, SEXP means, SEXP sampling_variances, SEXP integrated_variances,
    SEXP total_variances, SEXP sei, SEXP omega, SEXP z_lower, SEXP z_upper,
    SEXP obs_bin, SEXP kernel_mode, SEXP telescope_probabilities,
    SEXP nodes, SEXP log_weights, SEXP orders, SEXP relative_tolerance);
extern SEXP RoBMA_selnorm_conditioned_normalizer_batch(
    SEXP means, SEXP diagonal, SEXP loading, SEXP rank, SEXP sei, SEXP omega,
    SEXP z_lower, SEXP z_upper, SEXP sign, SEXP kernel_mode,
    SEXP telescope_probabilities, SEXP vector_rule, SEXP group_index, SEXP qmc,
    SEXP initial_points, SEXP max_points, SEXP scrambles, SEXP relative_tolerance,
    SEXP cluster_nodes, SEXP cluster_log_weights, SEXP cluster_orders,
    SEXP factor_nodes, SEXP factor_log_weights, SEXP factor_orders, SEXP obs_bin);
extern SEXP RoBMA_selnorm_factor_projection_batch(
    SEXP means, SEXP diagonal, SEXP loading, SEXP rank, SEXP sei, SEXP omega,
    SEXP z_lower, SEXP z_upper, SEXP sign, SEXP kernel_mode,
    SEXP telescope_probabilities, SEXP vector_rule, SEXP group_index, SEXP qmc,
    SEXP initial_points, SEXP max_points, SEXP scrambles, SEXP relative_tolerance,
    SEXP cluster_nodes, SEXP cluster_log_weights, SEXP cluster_orders,
    SEXP factor_nodes, SEXP factor_log_weights, SEXP factor_orders,
    SEXP z, SEXP kind, SEXP obs_bin);
extern SEXP RoBMA_selnorm_mnorm_zplot_batch(
    SEXP yi, SEXP means, SEXP covariance_lower, SEXP sei, SEXP omega,
    SEXP z_lower, SEXP z_upper, SEXP obs_bin, SEXP sign,
    SEXP telescope_probabilities, SEXP kernel_mode, SEXP qmc,
    SEXP points, SEXP scrambles, SEXP relative_tolerance,
    SEXP z, SEXP probability, SEXP factors, SEXP vector_rule);
extern SEXP RoBMA_selnorm_cluster_step_loglik_batch(
    SEXP yi, SEXP means, SEXP residual_sd, SEXP loading, SEXP sei, SEXP omega,
    SEXP z_lower, SEXP z_upper, SEXP obs_bin, SEXP sign,
    SEXP telescope_probabilities, SEXP kernel_mode, SEXP quadrature_nodes,
    SEXP quadrature_log_weights, SEXP quadrature_orders, SEXP qmc,
    SEXP initial_points, SEXP max_points, SEXP scrambles,
    SEXP relative_tolerance, SEXP return_normalizer, SEXP vector_rule);
extern SEXP RoBMA_selnorm_factor_step_loglik_batch(
    SEXP yi, SEXP means, SEXP residual_sd, SEXP loading, SEXP sei, SEXP omega,
    SEXP z_lower, SEXP z_upper, SEXP obs_bin, SEXP sign,
    SEXP telescope_probabilities, SEXP kernel_mode, SEXP quadrature_nodes,
    SEXP quadrature_log_weights, SEXP quadrature_orders, SEXP qmc,
    SEXP initial_points, SEXP max_points, SEXP scrambles,
    SEXP relative_tolerance, SEXP return_normalizer, SEXP vector_rule);
extern SEXP RoBMA_selnorm_mnorm_step_rng_batch(
    SEXP means, SEXP covariance, SEXP sei, SEXP omega,
    SEXP z_lower, SEXP z_upper, SEXP sign, SEXP kernel_mode,
    SEXP dependency_blocks, SEXP max_attempts, SEXP vector_rule);
extern SEXP RoBMA_selnorm_gaussian_event_mass_batch(
    SEXP means, SEXP covariance_lower, SEXP sei, SEXP omega,
    SEXP z_lower, SEXP z_upper, SEXP sign, SEXP kernel_mode,
    SEXP vector_rule, SEXP lower, SEXP upper, SEXP qmc,
    SEXP points, SEXP scrambles, SEXP rank_one_loading,
    SEXP normalizer_quadrature, SEXP relative_tolerance, SEXP bias_exempt);
extern SEXP RoBMA_norm_loglik_row_sum(SEXP yi, SEXP mu_samples,
                                      SEXP tau_within, SEXP sei,
                                      SEXP weights);
extern SEXP RoBMA_norm_predictor_grid_loglik(SEXP yi, SEXP sei, SEXP weights,
                                             SEXP mu, SEXP mu_basis, SEXP tau,
                                             SEXP log_tau_basis, SEXP current,
                                             SEXP values, SEXP scale_update_tau,
                                             SEXP log_tau_delta_log);
extern SEXP RoBMA_known_v_covariance_plan_create(SEXP y,
                                                  SEXP sampling_covariance,
                                                  SEXP random_covariance_factors,
                                                  SEXP block_indices);
extern SEXP RoBMA_known_v_covariance_plan_loglik(SEXP pointer, SEXP mean,
                                                  SEXP random_covariance_factors,
                                                  SEXP extra_variance);
extern SEXP RoBMA_known_v_covariance_plan_loglik_batch(
    SEXP pointer, SEXP means, SEXP random_covariance_states,
    SEXP extra_variances);
extern SEXP RoBMA_known_v_covariance_plan_group_iid_variance_grid_loglik(
    SEXP pointer, SEXP means, SEXP group_variances,
    SEXP diagonal_variances);
extern SEXP RoBMA_known_v_covariance_plan_affine_grid_loglik(
    SEXP pointer, SEXP means, SEXP base_covariances,
    SEXP update_covariances, SEXP reference_coefficient,
    SEXP coefficients);
extern SEXP RoBMA_known_v_covariance_plan_factor_grid_loglik(
    SEXP pointer, SEXP means, SEXP random_covariance_states,
    SEXP extra_variances, SEXP update_grid);
extern SEXP RoBMA_known_v_covariance_plan_location_quadratic_batch(
    SEXP pointer, SEXP means, SEXP bases,
    SEXP random_covariance_states, SEXP extra_variances);
extern SEXP RoBMA_known_v_covariance_plan_conditional_loglik_batch(
    SEXP pointer, SEXP means, SEXP random_covariance_states,
    SEXP extra_variances);
extern SEXP RoBMA_known_v_covariance_plan_conditional_loglik(
    SEXP pointer, SEXP mean, SEXP random_covariance_states,
    SEXP extra_variance);
extern SEXP RoBMA_known_v_covariance_plan_conditional_summary_batch(
    SEXP pointer, SEXP means, SEXP random_covariance_states,
    SEXP extra_variances);
extern SEXP RoBMA_known_v_covariance_plan_precision_residual_batch(
    SEXP pointer, SEXP means, SEXP random_covariance_states,
    SEXP extra_variances);
extern SEXP RoBMA_selnorm_kernel_loglik_row_sum(SEXP yi, SEXP mu_num,
                                                SEXP sigma_num,
                                                SEXP mu_norm,
                                                SEXP sigma_norm,
                                                SEXP sei, SEXP weights,
                                                SEXP omega, SEXP alpha,
                                                SEXP phack_kind,
                                                SEXP kernel_mode,
                                                SEXP z_lower,
                                                SEXP z_upper,
                                                SEXP obs_bin, SEXP sign,
                                                SEXP q,
                                                SEXP phack_z_source,
                                                SEXP phack_z_dest,
                                                SEXP segment_bounds,
                                                SEXP segment_step_bin,
                                                SEXP segment_phack_region,
                                                SEXP telescope_probabilities, SEXP bias_exempt);
extern SEXP RoBMA_norm_cluster_analytic_loglik(SEXP yi, SEXP sei,
                                               SEXP mu_samples,
                                               SEXP tau_within,
                                               SEXP tau_between,
                                               SEXP cluster_index,
                                               SEXP cluster_size,
                                               SEXP weights);
extern SEXP RoBMA_norm_cluster_analytic_loglik_row_sum(SEXP yi, SEXP sei,
                                                       SEXP mu_samples,
                                                       SEXP tau_within,
                                                       SEXP tau_between,
                                                       SEXP cluster_index,
                                                       SEXP cluster_size,
                                                       SEXP weights);
extern SEXP RoBMA_norm_cluster_analytic_rho_grid_loglik(
    SEXP yi, SEXP sei, SEXP mu_samples, SEXP tau_total, SEXP rho,
    SEXP cluster_index, SEXP cluster_size, SEXP weights);
extern SEXP RoBMA_selnorm_kernel_log_norm_matrix(SEXP mean, SEXP sd,
                                                 SEXP sei, SEXP omega,
                                                 SEXP alpha,
                                                 SEXP phack_kind,
                                                 SEXP kernel_mode,
                                                 SEXP z_lower,
                                                 SEXP z_upper,
                                                 SEXP sign, SEXP q,
                                                 SEXP phack_z_source,
                                                 SEXP phack_z_dest,
                                                 SEXP segment_bounds,
                                                 SEXP segment_step_bin,
                                                 SEXP segment_phack_region,
                                                 SEXP telescope_probabilities, SEXP bias_exempt);
extern SEXP RoBMA_selnorm_kernel_log_norm_delta_grid(SEXP mean, SEXP sd,
                                                     SEXP basis,
                                                     SEXP current_log_norm,
                                                     SEXP current,
                                                     SEXP values, SEXP sei,
                                                     SEXP weights,
                                                     SEXP omega, SEXP alpha,
                                                     SEXP phack_kind,
                                                     SEXP kernel_mode,
                                                     SEXP z_lower,
                                                     SEXP z_upper,
                                                     SEXP sign, SEXP q,
                                                     SEXP phack_z_source,
                                                     SEXP phack_z_dest,
                                                     SEXP segment_bounds,
                                                     SEXP segment_step_bin,
                                                     SEXP segment_phack_region,
                                                     SEXP telescope_probabilities, SEXP bias_exempt);
extern SEXP RoBMA_selnorm_kernel_cdf_matrix(SEXP x, SEXP mean, SEXP sd,
                                            SEXP sei, SEXP omega,
                                            SEXP alpha, SEXP phack_kind,
                                            SEXP kernel_mode,
                                            SEXP z_lower,
                                            SEXP z_upper, SEXP sign,
                                            SEXP q, SEXP phack_z_source,
                                            SEXP phack_z_dest,
                                            SEXP segment_bounds,
                                            SEXP segment_step_bin,
                                            SEXP segment_phack_region,
                                            SEXP lower_tail,
                                            SEXP telescope_probabilities, SEXP bias_exempt);
extern SEXP RoBMA_selnorm_kernel_predictive_summary_matrix(SEXP x, SEXP mean,
                                                           SEXP sd, SEXP sei,
                                                           SEXP omega, SEXP alpha,
                                                           SEXP phack_kind,
                                                           SEXP kernel_mode,
                                                           SEXP z_lower,
                                                           SEXP z_upper, SEXP sign,
                                                           SEXP q,
                                                           SEXP phack_z_source,
                                                           SEXP phack_z_dest,
                                                           SEXP segment_bounds,
                                                           SEXP segment_step_bin,
                                                           SEXP segment_phack_region,
                                                           SEXP telescope_probabilities, SEXP bias_exempt);
extern SEXP RoBMA_selnorm_kernel_moments_matrix(SEXP mean, SEXP sd,
                                                SEXP sei, SEXP omega,
                                                SEXP alpha,
                                                SEXP phack_kind,
                                                SEXP kernel_mode,
                                                SEXP z_lower,
                                                SEXP z_upper,
                                                SEXP sign, SEXP q,
                                                SEXP phack_z_source,
                                                SEXP phack_z_dest,
                                                SEXP segment_bounds,
                                                SEXP segment_step_bin,
                                                SEXP segment_phack_region,
                                                SEXP telescope_probabilities, SEXP bias_exempt);
extern SEXP RoBMA_selnorm_kernel_rng_matrix(SEXP mean, SEXP sd,
                                            SEXP sei, SEXP omega,
                                            SEXP alpha,
                                            SEXP phack_kind,
                                            SEXP kernel_mode,
                                            SEXP z_lower,
                                            SEXP z_upper,
                                            SEXP sign, SEXP q,
                                            SEXP phack_z_source,
                                            SEXP phack_z_dest,
                                            SEXP segment_bounds,
                                            SEXP segment_step_bin,
                                            SEXP segment_phack_region,
                                            SEXP telescope_probabilities, SEXP bias_exempt);
extern SEXP RoBMA_selnorm_kernel_weighted_summary(SEXP yi, SEXP mean,
                                                  SEXP sd, SEXP sei,
                                                  SEXP psis_weights,
                                                  SEXP omega, SEXP alpha,
                                                  SEXP phack_kind,
                                                  SEXP kernel_mode,
                                                  SEXP z_lower,
                                                  SEXP z_upper,
                                                  SEXP sign, SEXP q,
                                                  SEXP phack_z_source,
                                                  SEXP phack_z_dest,
                                                  SEXP segment_bounds,
                                                  SEXP segment_step_bin,
                                                  SEXP segment_phack_region,
                                                  SEXP telescope_probabilities, SEXP bias_exempt);
extern SEXP RoBMA_zcurve_normal_density_matrix(SEXP z_sequence,
                                               SEXP mean, SEXP sd,
                                               SEXP sei);
extern SEXP RoBMA_selnorm_zcurve_threshold_summary(SEXP z_threshold,
                                                   SEXP mean, SEXP sd,
                                                   SEXP sei, SEXP omega,
                                                   SEXP alpha,
                                                   SEXP phack_kind,
                                                   SEXP kernel_mode,
                                                   SEXP z_lower,
                                                   SEXP z_upper,
                                                   SEXP sign, SEXP q,
                                                   SEXP phack_z_source,
                                                   SEXP phack_z_dest,
                                                   SEXP segment_bounds,
                                                   SEXP segment_step_bin,
                                                   SEXP segment_phack_region,
                                                   SEXP extrapolate,
                                                   SEXP telescope_probabilities);
extern SEXP RoBMA_selnorm_zcurve_threshold_quadrature(
  SEXP z_threshold, SEXP mean, SEXP sd, SEXP sei, SEXP omega, SEXP alpha,
  SEXP phack_kind, SEXP kernel_mode, SEXP z_lower, SEXP z_upper,
  SEXP sign, SEXP q, SEXP phack_z_source, SEXP phack_z_dest,
  SEXP segment_bounds, SEXP segment_step_bin, SEXP segment_phack_region,
  SEXP extrapolate, SEXP telescope_probabilities, SEXP mean_extrapolated,
  SEXP latent_sd, SEXP nodes, SEXP node_weights, SEXP fitted_only);
extern SEXP RoBMA_selnorm_zcurve_density_matrix(SEXP z_sequence,
                                                SEXP mean, SEXP sd,
                                                SEXP sei, SEXP omega,
                                                SEXP alpha,
                                                SEXP phack_kind,
                                                SEXP kernel_mode,
                                                SEXP z_lower,
                                                SEXP z_upper,
                                                SEXP sign, SEXP q,
                                                SEXP phack_z_source,
                                                SEXP phack_z_dest,
                                                SEXP segment_bounds,
                                                SEXP segment_step_bin,
                                                SEXP segment_phack_region,
                                                SEXP extrapolate,
                                                SEXP telescope_probabilities,
                                                SEXP latent_sd,
                                                SEXP quadrature);

static R_NativePrimitiveArgType getjagsversions_t[] = {
    INTSXP, INTSXP, INTSXP, INTSXP
};

static const R_CMethodDef cMethods[] = {
    {"getjagsversions", (DL_FUNC) &getjagsversions, 4, getjagsversions_t},
    {NULL, NULL, 0, NULL}
};

extern SEXP RoBMA_selnorm_covariance_envelope_components(SEXP, SEXP, SEXP);
extern SEXP RoBMA_selnorm_context_star_zplot(
  SEXP means, SEXP covariance_lower, SEXP selection_se, SEXP omega,
  SEXP lower, SEXP upper, SEXP sign, SEXP telescope, SEXP log_normalizers,
  SEXP context_log_weights, SEXP nodes, SEXP log_weights, SEXP z, SEXP allowance);
extern SEXP RoBMA_zplot_context_projection_batch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
  SEXP, SEXP, SEXP, SEXP);


static const R_CallMethodDef callMethods[] = {
    {"RoBMA_native_unwind_probe", (DL_FUNC) &RoBMA_native_unwind_probe, 3},
    {"RoBMA_native_thread_probe", (DL_FUNC) &RoBMA_native_thread_probe, 3},
    {"RoBMA_outcome_hash_raw", (DL_FUNC) &RoBMA_outcome_hash_raw, 1},
    {"RoBMA_selnorm_covariance_envelope_components", (DL_FUNC) &RoBMA_selnorm_covariance_envelope_components, 3},
    {"RoBMA_selnorm_context_star_zplot", (DL_FUNC) &RoBMA_selnorm_context_star_zplot, 14},
    {"RoBMA_zplot_context_projection_batch", (DL_FUNC) &RoBMA_zplot_context_projection_batch, 11},
    {"RoBMA_selnorm_cache_control", (DL_FUNC) &RoBMA_selnorm_cache_control, 2},
    {"RoBMA_selnorm_normal_upper_tail", (DL_FUNC) &RoBMA_selnorm_normal_upper_tail, 2},
    {"RoBMA_selnorm_star_lanes", (DL_FUNC) &RoBMA_selnorm_star_lanes, 1},
    {"RoBMA_selnorm_star_requirements", (DL_FUNC) &RoBMA_selnorm_star_requirements, 1},
    {"RoBMA_selnorm_linear_plan", (DL_FUNC) &RoBMA_selnorm_linear_plan, 3},
    {"RoBMA_selnorm_star_node_cache", (DL_FUNC) &RoBMA_selnorm_star_node_cache, 1},
    {"RoBMA_selnorm_star_grid", (DL_FUNC) &RoBMA_selnorm_star_grid, 6},
    {"RoBMA_selnorm_star_normalizers", (DL_FUNC) &RoBMA_selnorm_star_normalizers, 6},
    {"RoBMA_selnorm_star_emit", (DL_FUNC) &RoBMA_selnorm_star_emit, 4},
    {"RoBMA_selnorm_star_ordinates", (DL_FUNC) &RoBMA_selnorm_star_ordinates, 3},
    {"RoBMA_selnorm_set_native_threads", (DL_FUNC) &RoBMA_selnorm_set_native_threads, 1},
    {"RoBMA_selnorm_row_schedule", (DL_FUNC) &RoBMA_selnorm_row_schedule, 2},
    {"RoBMA_selnorm_qmc_z", (DL_FUNC) &RoBMA_selnorm_qmc_z, 0},
    /* Private test hooks, not package interface. */
    {"RoBMA_selnorm_tail_lanes_check", (DL_FUNC) &RoBMA_selnorm_tail_lanes_check, 5},
    {"RoBMA_selnorm_rule_weights_check", (DL_FUNC) &RoBMA_selnorm_rule_weights_check, 1},
    {"RoBMA_selnorm_double_rule_weights_check", (DL_FUNC) &RoBMA_selnorm_double_rule_weights_check, 4},
    {"RoBMA_selnorm_certificate_probe", (DL_FUNC) &RoBMA_selnorm_certificate_probe, 20},
    {"RoBMA_selnorm_certificate_gap", (DL_FUNC) &RoBMA_selnorm_certificate_gap, 2},
    {"RoBMA_selnorm_cache_snapshot", (DL_FUNC) &RoBMA_selnorm_cache_snapshot, 0},
    {"RoBMA_selnorm_cache_restore", (DL_FUNC) &RoBMA_selnorm_cache_restore, 1},
    {"RoBMA_selnorm_sampler_control", (DL_FUNC) &RoBMA_selnorm_sampler_control, 3},
    {"RoBMA_selnorm_sampler_report", (DL_FUNC) &RoBMA_selnorm_sampler_report, 1},
    {"RoBMA_corrected_block_test", (DL_FUNC) &RoBMA_corrected_block_test, 2},
    {"RoBMA_corrected_sampler_test", (DL_FUNC) &RoBMA_corrected_sampler_test, 3},
    {"RoBMA_step_row_cache_test", (DL_FUNC) &RoBMA_step_row_cache_test, 3},
    {"RoBMA_location_block_report", (DL_FUNC) &RoBMA_location_block_report, 1},
    {"RoBMA_location_block_evidence", (DL_FUNC) &RoBMA_location_block_evidence, 1},
    {"RoBMA_location_block_test", (DL_FUNC) &RoBMA_location_block_test, 2},
    {"RoBMA_location_block_test_config", (DL_FUNC) &RoBMA_location_block_test_config, 1},
    {"RoBMA_location_block_test_trace", (DL_FUNC) &RoBMA_location_block_test_trace, 0},
    {"RoBMA_location_block_test_sequence", (DL_FUNC) &RoBMA_location_block_test_sequence, 0},
    {"RoBMA_location_block_test_numeric", (DL_FUNC) &RoBMA_location_block_test_numeric, 3},
    {"RoBMA_location_bias_evidence", (DL_FUNC) &RoBMA_location_bias_evidence, 1},
    {"RoBMA_location_scale_report", (DL_FUNC) &RoBMA_location_scale_report, 1},
    {"RoBMA_location_scale_test_config", (DL_FUNC) &RoBMA_location_scale_test_config, 1},
    {"RoBMA_location_scale_test", (DL_FUNC) &RoBMA_location_scale_test, 4},
    {"RoBMA_step_row_derivative_probe", (DL_FUNC) &RoBMA_step_row_derivative_probe, 7},
    {"RoBMA_selnorm_factor_rule_affordable", (DL_FUNC) &RoBMA_selnorm_factor_rule_affordable, 2},
    /* Test hook: surrogate and exact density of a cluster or factor block. */
    {"RoBMA_selnorm_surrogate_probe", (DL_FUNC) &RoBMA_selnorm_surrogate_probe, 5},
    {"RoBMA_glmm_binom_aghq", (DL_FUNC) &RoBMA_glmm_binom_aghq, 14},
    {"RoBMA_glmm_binom_aghq_row_sum", (DL_FUNC) &RoBMA_glmm_binom_aghq_row_sum, 14},
    {"RoBMA_glmm_pois_aghq", (DL_FUNC) &RoBMA_glmm_pois_aghq, 14},
    {"RoBMA_glmm_pois_aghq_row_sum", (DL_FUNC) &RoBMA_glmm_pois_aghq_row_sum, 14},
    {"RoBMA_glmm_binom_marginal_loglik", (DL_FUNC) &RoBMA_glmm_binom_marginal_loglik, 11},
    {"RoBMA_glmm_pois_marginal_loglik",  (DL_FUNC) &RoBMA_glmm_pois_marginal_loglik,  11},
    {"RoBMA_glmm_binom_marginal_loglik_row_sum", (DL_FUNC) &RoBMA_glmm_binom_marginal_loglik_row_sum, 11},
    {"RoBMA_glmm_pois_marginal_loglik_row_sum",  (DL_FUNC) &RoBMA_glmm_pois_marginal_loglik_row_sum,  11},
    {"RoBMA_glmm_binom_conditional_loglik_sum", (DL_FUNC) &RoBMA_glmm_binom_conditional_loglik_sum, 7},
    {"RoBMA_glmm_pois_conditional_loglik_sum",  (DL_FUNC) &RoBMA_glmm_pois_conditional_loglik_sum,  7},
    {"RoBMA_plot_normal_mixture_quantiles", (DL_FUNC) &RoBMA_plot_normal_mixture_quantiles, 4},
    {"RoBMA_plot_selnorm_mixture_quantiles", (DL_FUNC) &RoBMA_plot_selnorm_mixture_quantiles, 20},
    {"RoBMA_selnorm_kernel_loglik_matrix", (DL_FUNC) &RoBMA_selnorm_kernel_loglik_matrix, 23},
    {"RoBMA_selnorm_mnorm_step_loglik_batch", (DL_FUNC) &RoBMA_selnorm_mnorm_step_loglik_batch, 18},
    {"RoBMA_selnorm_sampling_conditioned_batch", (DL_FUNC) &RoBMA_selnorm_sampling_conditioned_batch, 29},
    {"RoBMA_selnorm_sampling_deletion_loglik_batch", (DL_FUNC) &RoBMA_selnorm_sampling_deletion_loglik_batch, 16},
    {"RoBMA_selnorm_conditioned_normalizer_batch", (DL_FUNC) &RoBMA_selnorm_conditioned_normalizer_batch, 25},
    {"RoBMA_selnorm_factor_projection_batch", (DL_FUNC) &RoBMA_selnorm_factor_projection_batch, 27},
    {"RoBMA_selnorm_mnorm_zplot_batch", (DL_FUNC) &RoBMA_selnorm_mnorm_zplot_batch, 19},
    {"RoBMA_selnorm_cluster_step_loglik_batch", (DL_FUNC) &RoBMA_selnorm_cluster_step_loglik_batch, 22},
    {"RoBMA_selnorm_factor_step_loglik_batch", (DL_FUNC) &RoBMA_selnorm_factor_step_loglik_batch, 22},
    {"RoBMA_selnorm_mnorm_step_rng_batch", (DL_FUNC) &RoBMA_selnorm_mnorm_step_rng_batch, 11},
    {"RoBMA_selnorm_gaussian_event_mass_batch", (DL_FUNC) &RoBMA_selnorm_gaussian_event_mass_batch, 18},
    {"RoBMA_norm_loglik_row_sum", (DL_FUNC) &RoBMA_norm_loglik_row_sum, 5},
    {"RoBMA_norm_predictor_grid_loglik", (DL_FUNC) &RoBMA_norm_predictor_grid_loglik, 11},
    {"RoBMA_known_v_covariance_plan_create", (DL_FUNC) &RoBMA_known_v_covariance_plan_create, 4},
    {"RoBMA_known_v_covariance_plan_loglik", (DL_FUNC) &RoBMA_known_v_covariance_plan_loglik, 4},
    {"RoBMA_known_v_covariance_plan_loglik_batch", (DL_FUNC) &RoBMA_known_v_covariance_plan_loglik_batch, 4},
    {"RoBMA_known_v_covariance_plan_group_iid_variance_grid_loglik", (DL_FUNC) &RoBMA_known_v_covariance_plan_group_iid_variance_grid_loglik, 4},
    {"RoBMA_known_v_covariance_plan_affine_grid_loglik", (DL_FUNC) &RoBMA_known_v_covariance_plan_affine_grid_loglik, 6},
    {"RoBMA_known_v_covariance_plan_factor_grid_loglik", (DL_FUNC) &RoBMA_known_v_covariance_plan_factor_grid_loglik, 5},
    {"RoBMA_known_v_covariance_plan_location_quadratic_batch", (DL_FUNC) &RoBMA_known_v_covariance_plan_location_quadratic_batch, 5},
    {"RoBMA_known_v_covariance_plan_conditional_loglik", (DL_FUNC) &RoBMA_known_v_covariance_plan_conditional_loglik, 4},
    {"RoBMA_known_v_covariance_plan_conditional_loglik_batch", (DL_FUNC) &RoBMA_known_v_covariance_plan_conditional_loglik_batch, 4},
    {"RoBMA_known_v_covariance_plan_conditional_summary_batch", (DL_FUNC) &RoBMA_known_v_covariance_plan_conditional_summary_batch, 4},
    {"RoBMA_known_v_covariance_plan_precision_residual_batch", (DL_FUNC) &RoBMA_known_v_covariance_plan_precision_residual_batch, 4},
    {"RoBMA_selnorm_kernel_loglik_row_sum", (DL_FUNC) &RoBMA_selnorm_kernel_loglik_row_sum, 23},
    {"RoBMA_norm_cluster_analytic_loglik", (DL_FUNC) &RoBMA_norm_cluster_analytic_loglik, 8},
    {"RoBMA_norm_cluster_analytic_loglik_row_sum", (DL_FUNC) &RoBMA_norm_cluster_analytic_loglik_row_sum, 8},
    {"RoBMA_norm_cluster_analytic_rho_grid_loglik", (DL_FUNC) &RoBMA_norm_cluster_analytic_rho_grid_loglik, 8},
    {"RoBMA_selnorm_kernel_log_norm_matrix", (DL_FUNC) &RoBMA_selnorm_kernel_log_norm_matrix, 18},
    {"RoBMA_selnorm_kernel_log_norm_delta_grid", (DL_FUNC) &RoBMA_selnorm_kernel_log_norm_delta_grid, 23},
    {"RoBMA_selnorm_kernel_cdf_matrix", (DL_FUNC) &RoBMA_selnorm_kernel_cdf_matrix, 20},
    {"RoBMA_selnorm_kernel_predictive_summary_matrix", (DL_FUNC) &RoBMA_selnorm_kernel_predictive_summary_matrix, 19},
    {"RoBMA_selnorm_kernel_moments_matrix", (DL_FUNC) &RoBMA_selnorm_kernel_moments_matrix, 18},
    {"RoBMA_selnorm_kernel_rng_matrix", (DL_FUNC) &RoBMA_selnorm_kernel_rng_matrix, 18},
    {"RoBMA_selnorm_kernel_weighted_summary", (DL_FUNC) &RoBMA_selnorm_kernel_weighted_summary, 20},
    {"RoBMA_zcurve_normal_density_matrix", (DL_FUNC) &RoBMA_zcurve_normal_density_matrix, 4},
    {"RoBMA_selnorm_zcurve_threshold_summary", (DL_FUNC) &RoBMA_selnorm_zcurve_threshold_summary, 19},
    {"RoBMA_selnorm_zcurve_threshold_quadrature", (DL_FUNC) &RoBMA_selnorm_zcurve_threshold_quadrature, 24},
    {"RoBMA_selnorm_zcurve_density_matrix", (DL_FUNC) &RoBMA_selnorm_zcurve_density_matrix, 21},
    {NULL, NULL, 0}
};

void
R_init_RoBMA(DllInfo *dll)
{
    R_registerRoutines(dll, cMethods, callMethods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    RoBMA_native_threads_init();
}
