static SelNormDenseIntegration validate_dense_integration(
  SEXP normalizer_quadrature, SEXP relative_tolerance,
  std::vector<double> &normalizer_orders)
{
  check_real(relative_tolerance, "relative_tolerance");
  if (Rf_length(relative_tolerance) != 1 ||
      !std::isfinite(REAL(relative_tolerance)[0]) ||
      REAL(relative_tolerance)[0] <= 0.0) {
    Rf_error("'relative_tolerance' must be one finite positive value.");
  }

  SelNormDenseIntegration integration_rules;
  if (normalizer_quadrature != R_NilValue) {
    if (TYPEOF(normalizer_quadrature) != VECSXP || Rf_length(normalizer_quadrature) != 3) {
      Rf_error("'normalizer_quadrature' must contain orders, nodes, and log weights.");
    }
    SEXP orders = VECTOR_ELT(normalizer_quadrature, 0);
    SEXP nodes = VECTOR_ELT(normalizer_quadrature, 1);
    SEXP log_weights = VECTOR_ELT(normalizer_quadrature, 2);
    if (TYPEOF(orders) != INTSXP && TYPEOF(orders) != REALSXP) {
      Rf_error("'normalizer_quadrature' orders must be numeric.");
    }
    check_real(nodes, "normalizer_quadrature nodes");
    check_real(log_weights, "normalizer_quadrature log weights");
    if (Rf_length(orders) < 3 || Rf_length(nodes) != Rf_length(log_weights)) {
      Rf_error("'normalizer_quadrature' dimensions are invalid.");
    }
  }
  if (normalizer_quadrature != R_NilValue) {
    SEXP orders = VECTOR_ELT(normalizer_quadrature, 0);
    SEXP nodes = VECTOR_ELT(normalizer_quadrature, 1);
    SEXP log_weights = VECTOR_ELT(normalizer_quadrature, 2);
    int previous = 0;
    int total = 0;
    for (int i = 0; i < Rf_length(orders); ++i) {
      const double raw = TYPEOF(orders) == INTSXP ? INTEGER(orders)[i] : REAL(orders)[i];
      if (!std::isfinite(raw) || raw != std::floor(raw) || raw <= previous ||
          raw > Rf_length(nodes) - total) {
        Rf_error("'normalizer_quadrature' orders are invalid.");
      }
      previous = static_cast<int>(raw);
      total += previous;
      normalizer_orders.push_back(raw);
    }
    if (total != Rf_length(nodes)) Rf_error("'normalizer_quadrature' orders do not match its nodes.");
    for (int i = 0; i < total; ++i) {
      if (!std::isfinite(REAL(nodes)[i]) || std::isnan(REAL(log_weights)[i]) ||
          REAL(log_weights)[i] == R_PosInf) {
        Rf_error("'normalizer_quadrature' nodes or log weights are invalid.");
      }
    }
    integration_rules.nodes = REAL(nodes);
    integration_rules.log_weights = REAL(log_weights);
    integration_rules.orders = normalizer_orders.data();
    integration_rules.rule_count = normalizer_orders.size();
    integration_rules.tolerance = REAL(relative_tolerance)[0];
    SEXP bounded_cdf = Rf_getAttrib(normalizer_quadrature, Rf_install("bounded_cdf"));
    if (bounded_cdf != R_NilValue) {
      if (TYPEOF(bounded_cdf) != LGLSXP || Rf_length(bounded_cdf) != 1 ||
          LOGICAL(bounded_cdf)[0] == NA_LOGICAL) {
        Rf_error("'bounded_cdf' must be one nonmissing logical value.");
      }
      integration_rules.bounded_cdf = LOGICAL(bounded_cdf)[0] == TRUE;
    }
  }

  return integration_rules;
}

static int validate_vector_rule(SEXP vector_rule, int samples)
{
  check_integer(vector_rule, "vector_rule");
  const int length = Rf_length(vector_rule);
  if (length != 1 && length != samples) {
    Rf_error("'vector_rule' must have length 1 or one value per posterior sample.");
  }
  for (int i = 0; i < length; ++i) {
    if (INTEGER(vector_rule)[i] < SELVECTOR_PRODUCT ||
        INTEGER(vector_rule)[i] > SELVECTOR_BEST_TWO_SIDED) {
      Rf_error("'vector_rule' must identify product, one-sided best, or two-sided best weights.");
    }
  }
  return length;
}

extern "C" SEXP RoBMA_selnorm_gaussian_event_mass_batch(
  SEXP means, SEXP covariance_lower, SEXP sei, SEXP omega,
  SEXP z_lower, SEXP z_upper, SEXP sign, SEXP kernel_mode,
  SEXP vector_rule, SEXP lower, SEXP upper, SEXP qmc,
  SEXP points, SEXP scrambles, SEXP rank_one_loading,
  SEXP normalizer_quadrature, SEXP relative_tolerance, SEXP bias_exempt)
{
  ROBMA_NATIVE_BEGIN(means, covariance_lower, sei, omega, z_lower, z_upper, sign, kernel_mode, vector_rule, lower, upper, qmc, points, scrambles, rank_one_loading, normalizer_quadrature, relative_tolerance, bias_exempt)
  check_real(means, "means");
  if (rank_one_loading == R_NilValue) {
    check_real(covariance_lower, "covariance_lower");
  } else {
    check_real(rank_one_loading, "rank_one_loading");
    if (covariance_lower != R_NilValue) {
      Rf_error("'rank_one_loading' and 'covariance_lower' are alternative Gaussian covariance representations.");
    }
  }
  check_real(sei, "sei");
  check_real(omega, "omega");
  check_real(z_lower, "z_lower");
  check_real(z_upper, "z_upper");
  check_integer(sign, "sign");
  check_integer(kernel_mode, "kernel_mode");
  check_real(lower, "lower");
  check_real(upper, "upper");
  check_real(qmc, "qmc");
  check_integer(points, "points");
  check_integer(scrambles, "scrambles");
  const int S = matrix_nrow(means, "means");
  const int K = matrix_ncol(means, "means");
  const int B = matrix_ncol(omega, "omega");
  std::vector<int> routing_bins;
  if (bias_exempt != R_NilValue) {
    if (TYPEOF(bias_exempt) != LGLSXP || Rf_length(bias_exempt) != K) {
      Rf_error("'bias_exempt' must have one logical value per outcome.");
    }
    routing_bins.resize(K);
    for (int k = 0; k < K; ++k) {
      if (LOGICAL(bias_exempt)[k] == NA_LOGICAL) Rf_error("'bias_exempt' must not contain missing values.");
      routing_bins[k] = LOGICAL(bias_exempt)[k] ? 0 : 1;
    }
  }
  const R_xlen_t packed = static_cast<R_xlen_t>(K) *
    (static_cast<R_xlen_t>(K) + 1) / 2;
  if (packed > std::numeric_limits<int>::max() ||
      (K > 0 && K > std::numeric_limits<int>::max() / K)) {
    Rf_error("Selection covariance exceeds the native integer indexing limit.");
  }
  const int L = static_cast<int>(packed);
  const int rule_length = validate_vector_rule(vector_rule, S);
  const int mode_length = Rf_length(kernel_mode);
  if (S < 1 || K < 1 || B < 1 || Rf_length(sei) != K ||
      Rf_length(z_lower) != B || Rf_length(z_upper) != B ||
      (mode_length != 1 && mode_length != S)) {
    Rf_error("Gaussian selection event inputs have invalid dimensions.");
  }
  if (rank_one_loading == R_NilValue) {
    validate_matrix_dims_named(covariance_lower, "covariance_lower", S, L, "means");
  } else {
    validate_matrix_dims_named(rank_one_loading, "rank_one_loading", S, K, "means");
    for (R_xlen_t i = 0; i < XLENGTH(rank_one_loading); ++i) {
      if (!std::isfinite(REAL(rank_one_loading)[i])) {
        Rf_error("'rank_one_loading' must contain finite values.");
      }
    }
  }
  validate_matrix_dims_named(omega, "omega", S, B, "means");
  validate_matrix_dims_named(lower, "lower", S, K, "means");
  validate_matrix_dims_named(upper, "upper", S, K, "means");
  if (Rf_length(sign) != 1 || (INTEGER(sign)[0] != 1 && INTEGER(sign)[0] != -1) ||
      Rf_length(points) != 1 || INTEGER(points)[0] < 1 ||
      Rf_length(scrambles) != 1 || INTEGER(scrambles)[0] < 2) {
    Rf_error("Gaussian selection event controls are invalid.");
  }
  if (!selnorm_is_descending_step_partition(REAL(z_lower), REAL(z_upper), B)) {
    Rf_error("Selection bounds do not define a descending step partition.");
  }
  validate_omega_matrix(REAL(omega), S, B);
  const int n_points = INTEGER(points)[0];
  const int n_scrambles = INTEGER(scrambles)[0];
  const R_xlen_t qmc_dimensions = static_cast<R_xlen_t>(2) * K;
  if (rank_one_loading == R_NilValue && K > 1 &&
      (n_points > XLENGTH(qmc) / qmc_dimensions ||
       XLENGTH(qmc) % (qmc_dimensions * n_points) != 0 ||
       XLENGTH(qmc) / (qmc_dimensions * n_points) != n_scrambles)) {
    Rf_error("'qmc' dimensions do not match the integration settings.");
  }
  for (R_xlen_t i = 0; i < XLENGTH(qmc); ++i) {
    if (!(REAL(qmc)[i] > 0.0 && REAL(qmc)[i] < 1.0)) {
      Rf_error("'qmc' must contain finite values strictly between zero and one.");
    }
  }
  for (int i = 0; i < K; ++i) {
    if (!(REAL(sei)[i] > 0.0) || !std::isfinite(REAL(sei)[i])) {
      Rf_error("'sei' must contain finite positive values.");
    }
  }
  for (R_xlen_t i = 0; i < XLENGTH(means); ++i) {
    if (!std::isfinite(REAL(means)[i]) || std::isnan(REAL(lower)[i]) ||
        std::isnan(REAL(upper)[i])) {
      Rf_error("Gaussian selection event locations or limits are invalid.");
    }
  }
  std::vector<double> normalizer_orders;
  SelNormDenseIntegration integration_rules;
  if (normalizer_quadrature != R_NilValue) {
    integration_rules = validate_dense_integration(
      normalizer_quadrature, relative_tolerance, normalizer_orders);
  }
  SEXP quadrature_error = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP log_mass = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP mcse = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP cdf_error = PROTECT(integration_rules.bounded_cdf ? Rf_allocVector(REALSXP, S) : R_NilValue);
  SEXP cdf_log_error = PROTECT(integration_rules.bounded_cdf ? Rf_allocVector(REALSXP, S) : R_NilValue);
  // Kernel modes are validated before the row loop so parallel workers never
  // raise R errors from a worker thread.
  for (int s = 0; s < S; ++s) {
    const int mode = scalar_or_row_int(INTEGER(kernel_mode), mode_length, s, "kernel_mode");
    if (mode != SELKERNEL_NORMAL && mode != SELKERNEL_STEP) {
      Rf_error("Gaussian selection events require a normal or step selection kernel.");
    }
  }
  // A scalar event costs one pass over its bins, a rank-one event a pass over
  // the coordinates' bins for each of its cut intervals, and a dense
  // multivariate event one pass per QMC point. Cheap rows stay serial or
  // few-threaded instead of opening a parallel region per chunk.
  const double coordinate_bins = static_cast<double>(K) * B;
  const double work_per_row = rank_one_loading != R_NilValue ?
    coordinate_bins * coordinate_bins :
    K > 1 ? coordinate_bins * n_points * n_scrambles : coordinate_bins;
  const RobmaRowSchedule schedule = robma_row_schedule(S, work_per_row);
  // Workers read only these pointers and scalars, resolved here on the main
  // thread; they never touch an R object.
  const int *kernel_mode_data = INTEGER(kernel_mode), *vector_rule_data = INTEGER(vector_rule);
  const double *means_data = REAL(means), *lower_data = REAL(lower), *upper_data = REAL(upper);
  const double *covariance_data = rank_one_loading == R_NilValue ? REAL(covariance_lower) : nullptr;
  const double *loading_data = rank_one_loading == R_NilValue ? nullptr : REAL(rank_one_loading);
  const double *omega_data = REAL(omega), *sei_data = REAL(sei), *qmc_data = REAL(qmc);
  const double *z_lower_data = REAL(z_lower), *z_upper_data = REAL(z_upper);
  const int effect_sign = INTEGER(sign)[0];
  double *log_mass_data = REAL(log_mass), *mcse_data = REAL(mcse);
  double *quadrature_error_data = REAL(quadrature_error);
  double *cdf_error_data = integration_rules.bounded_cdf ? REAL(cdf_error) : nullptr;
  double *cdf_log_error_data = integration_rules.bounded_cdf ? REAL(cdf_log_error) : nullptr;
  robma_parallel::for_rows(S, schedule, [&](int s) {
    std::vector<double> row_mean(static_cast<std::size_t>(K));
    std::vector<double> row_covariance(static_cast<std::size_t>(L));
    std::vector<double> row_weights(static_cast<std::size_t>(B));
    std::vector<double> row_lo(static_cast<std::size_t>(K));
    std::vector<double> row_hi(static_cast<std::size_t>(K));
    std::vector<double> row_loading(static_cast<std::size_t>(K));
    const int mode = scalar_or_row_int(kernel_mode_data, mode_length, s, "kernel_mode");
    for (int i = 0; i < K; ++i) {
      row_mean[i] = means_data[s + S * i];
      row_lo[i] = lower_data[s + S * i];
      row_hi[i] = upper_data[s + S * i];
    }
    if (loading_data == nullptr) {
      for (int i = 0; i < L; ++i) row_covariance[i] = covariance_data[s + S * i];
    } else {
      for (int i = 0; i < K; ++i) row_loading[i] = loading_data[s + S * i];
    }
    for (int i = 0; i < B; ++i) row_weights[i] = omega_data[s + S * i];
    SelNormDenseIntegration integration = integration_rules;
    log_mass_data[s] = cpp_selnorm_gaussian_event_log_mass(row_mean.data(),
      row_covariance.data(), K, sei_data, row_weights.data(), B, z_lower_data,
      z_upper_data, effect_sign, mode,
      scalar_or_row_int(vector_rule_data, rule_length, s, "vector_rule"),
      row_lo.data(), row_hi.data(), qmc_data, n_points, n_scrambles, mcse_data + s,
      loading_data == nullptr ? nullptr : row_loading.data(),
      normalizer_quadrature == R_NilValue ? nullptr : &integration,
      routing_bins.empty() ? nullptr : routing_bins.data());
    // This combines covariance/exterior bounds with estimated interior error;
    // it is not a Monte Carlo standard error or a rigorous total error bound.
    quadrature_error_data[s] = integration.used_envelope ?
      integration.covariance_width + 2.0 * integration.quadrature_change +
      integration.tail_bound + integration.cdf_relative_error : integration.rank_one_relative_error;
    if (integration_rules.bounded_cdf) {
      cdf_error_data[s] = integration.cdf_relative_error;
      cdf_log_error_data[s] = integration.cdf_log_error;
    }
  });
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
  SET_VECTOR_ELT(out, 0, log_mass);
  SET_VECTOR_ELT(out, 1, mcse);
  SET_VECTOR_ELT(out, 2, quadrature_error);
  SET_STRING_ELT(names, 0, Rf_mkChar("log_mass"));
  SET_STRING_ELT(names, 1, Rf_mkChar("relative_mcse"));
  SET_STRING_ELT(names, 2, Rf_mkChar("relative_quadrature_error"));
  if (integration_rules.bounded_cdf) {
    Rf_setAttrib(quadrature_error, Rf_install("cdf_relative_error"), cdf_error);
    Rf_setAttrib(quadrature_error, Rf_install("cdf_log_error"), cdf_log_error);
  }
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(7);
  return out;
  ROBMA_NATIVE_END
}

static SEXP selnorm_mnorm_step_batch(
  SEXP yi, SEXP means, SEXP covariance_lower, SEXP sei, SEXP omega,
  SEXP z_lower, SEXP z_upper, SEXP obs_bin, SEXP sign,
  SEXP telescope_probabilities, SEXP kernel_mode, SEXP qmc,
  SEXP points, SEXP scrambles, SEXP relative_tolerance,
  SEXP z, SEXP probability, SEXP factors, bool return_normalizer,
  SEXP vector_rule, SEXP normalizer_quadrature)
{
  check_real(yi, "yi");
  check_real(means, "means");
  check_real(covariance_lower, "covariance_lower");
  check_real(sei, "sei");
  check_real(omega, "omega");
  check_real(z_lower, "z_lower");
  check_real(z_upper, "z_upper");
  check_integer(obs_bin, "obs_bin");
  check_integer(sign, "sign");
  check_logical(telescope_probabilities, "telescope_probabilities");
  check_integer(kernel_mode, "kernel_mode");
  check_real(qmc, "qmc");
  check_integer(points, "points");
  check_integer(scrambles, "scrambles");

  const int S = matrix_nrow(means, "means");
  const int vector_length = validate_vector_rule(vector_rule, S);
  const int K = matrix_ncol(means, "means");
  const R_xlen_t packed = static_cast<R_xlen_t>(K) *
    (static_cast<R_xlen_t>(K) + 1) / 2;
  if (packed > std::numeric_limits<int>::max() ||
      (K > 0 && K > std::numeric_limits<int>::max() / K)) {
    Rf_error("Selection covariance exceeds the native integer indexing limit.");
  }
  const int L = static_cast<int>(packed);
  const int B = matrix_ncol(omega, "omega");
  if (S < 1 || K < 1) {
    Rf_error("'means' must have positive dimensions.");
  }
  int rank = 0;
  int loading_columns = 0;
  if (factors != R_NilValue) {
    if (TYPEOF(factors) != VECSXP ||
        (Rf_length(factors) != 2 && Rf_length(factors) != 5)) {
      Rf_error("'factors' must contain residual SDs and loadings.");
    }
    check_real(VECTOR_ELT(factors, 0), "residual_sd");
    check_real(VECTOR_ELT(factors, 1), "loading");
    validate_matrix_dims_named(VECTOR_ELT(factors, 0), "residual_sd", S, K, "means");
    const int columns = matrix_ncol(VECTOR_ELT(factors, 1), "loading");
    if (columns % K != 0 || columns == 0 || columns / K > K ||
        matrix_nrow(VECTOR_ELT(factors, 1), "loading") != S) {
      Rf_error("'loading' has invalid dimensions.");
    }
    rank = columns / K;
    loading_columns = columns;
  }
  validate_matrix_dims_named(
    covariance_lower, "covariance_lower", S, L, "means"
  );
  if (matrix_nrow(omega, "omega") != S || B < 1) {
    Rf_error("'omega' must have one row per posterior sample.");
  }
  if (Rf_length(yi) != K || Rf_length(sei) != K ||
      Rf_length(obs_bin) != K) {
    Rf_error("'yi', 'sei', and 'obs_bin' must have one value per observation.");
  }
  if (Rf_length(z_lower) != B || Rf_length(z_upper) != B) {
    Rf_error("Selection bounds must have one value per selection bin.");
  }
  if (Rf_length(sign) != 1 ||
      (INTEGER(sign)[0] != -1 && INTEGER(sign)[0] != 1)) {
    Rf_error("'sign' must be either -1 or 1.");
  }
  const int kernel_length = Rf_length(kernel_mode);
  if (kernel_length != 1 && kernel_length != S) {
    Rf_error("'kernel_mode' must have length 1 or one value per posterior sample.");
  }
  for (int i = 0; i < kernel_length; ++i) {
    if (INTEGER(kernel_mode)[i] != SELKERNEL_NORMAL &&
        INTEGER(kernel_mode)[i] != SELKERNEL_STEP) {
      Rf_error("Multivariate selection requires a normal or step kernel.");
    }
  }
  if (Rf_length(points) != 1 || INTEGER(points)[0] < 1 ||
      Rf_length(scrambles) != 1 || INTEGER(scrambles)[0] < 2) {
    Rf_error("'points' and 'scrambles' contain invalid integration settings.");
  }
  int n_points          = INTEGER(points)[0];
  const int n_scrambles = INTEGER(scrambles)[0];
  const bool quadrature = factors != R_NilValue && Rf_length(factors) == 5;
  const int *loading_support = nullptr;
  if (quadrature) {
    check_real(VECTOR_ELT(factors, 2), "nodes");
    check_real(VECTOR_ELT(factors, 3), "log_weights");
    // The projection integrates a forest support one axis per tree level, so
    // its cost is not a tensor size and 'points' carries the rule order itself.
    // A support the nested rule declines falls back to the tensor loop, whose
    // size is derived here and bounded by the same node budget.
    const int order = Rf_length(VECTOR_ELT(factors, 2));
    if (order < 1 || rank > SELNORM_FACTOR_MAX_RANK ||
        Rf_length(VECTOR_ELT(factors, 3)) != order || n_points != order) {
      Rf_error("'factors' quadrature dimensions are invalid.");
    }
    if (selnorm_factor_rule_affordable(order, rank)) {
      double tensor = 1.0;
      for (int factor = 0; factor < rank; ++factor) tensor *= order;
      n_points = static_cast<int>(tensor);
    } else {
      // No affordable tensor rule. The nested rule still runs; if it declines,
      // an empty point set declines the rung and the caller refines or falls
      // back rather than spending an unbounded tensor.
      n_points = 0;
    }
    SEXP support = VECTOR_ELT(factors, 4);
    if (rank > 2 || support != R_NilValue) {
      if (TYPEOF(support) != LGLSXP) {
        Rf_error("'loading_support' must be a logical matrix.");
      }
      if (matrix_nrow(support, "loading_support") != K ||
          matrix_ncol(support, "loading_support") != rank) {
        Rf_error("'loading_support' has invalid dimensions.");
      }
      loading_support = LOGICAL(support);
      for (int index = 0; index < loading_columns; ++index) {
        if (loading_support[index] == NA_LOGICAL) {
          Rf_error("'loading_support' must not contain missing values.");
        }
      }
    }
  }
  const R_xlen_t qmc_dimensions = static_cast<R_xlen_t>(2) * K;
  if (!quadrature && K > 1 &&
      (n_points > XLENGTH(qmc) / qmc_dimensions ||
       XLENGTH(qmc) % (qmc_dimensions * n_points) != 0 ||
       XLENGTH(qmc) / (qmc_dimensions * n_points) != n_scrambles)) {
    Rf_error("'qmc' dimensions do not match the integration settings.");
  }
  std::vector<double> normalizer_orders;
  SelNormDenseIntegration integration_rules = validate_dense_integration(
    normalizer_quadrature, relative_tolerance, normalizer_orders);
  // The dense R interface approximates only post-fit log densities.
  // Its existing projected-outcome path retains the original primitive.
  if (z != R_NilValue) integration_rules.bounded_cdf = false;
  if (!selnorm_is_descending_step_partition(REAL(z_lower), REAL(z_upper), B)) {
    Rf_error("Selection bounds do not define a descending step partition.");
  }

  validate_omega_matrix(REAL(omega), S, B);
  for (int k = 0; k < K; ++k) {
    if (!std::isfinite(REAL(yi)[k]) || !std::isfinite(REAL(sei)[k]) ||
        REAL(sei)[k] <= 0.0 || INTEGER(obs_bin)[k] < (z == R_NilValue ? 0 : 1) ||
        INTEGER(obs_bin)[k] > B) {
      Rf_error("Observed selection inputs are invalid.");
    }
  }

  SEXP log_density = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP relative_mcse = PROTECT(Rf_allocVector(REALSXP, S));
  const bool project = z != R_NilValue;
  SEXP log_normalizer = PROTECT(Rf_allocVector(REALSXP, project ? 0 : S));
  std::fill_n(REAL(log_normalizer), project ? 0 : S, NA_REAL);
  const int Z = project ? Rf_length(z) : 0;
  if (project) {
    check_real(z, "z");
    check_logical(probability, "probability");
    if (Rf_length(probability) != 1 || LOGICAL(probability)[0] == NA_LOGICAL) {
      Rf_error("'probability' must be one logical value.");
    }
    for (int j = 0; j < Z; ++j) {
      if (!std::isfinite(REAL(z)[j])) Rf_error("'z' must be finite.");
      if (LOGICAL(probability)[0] && REAL(z)[j] < 0) {
        Rf_error("Z thresholds must be non-negative.");
      }
    }
  }
  SEXP density = PROTECT(allocate_selnorm_matrix(REALSXP, S, Z));
  SEXP integration_diagnostics = PROTECT(project ? R_NilValue : allocate_selnorm_matrix(REALSXP, S, 4));
  SEXP triple_radius = PROTECT(!project && K >= 3 ? Rf_allocVector(REALSXP, S) : R_NilValue);
  SEXP cdf_error = PROTECT(integration_rules.bounded_cdf ? Rf_allocVector(REALSXP, S) : R_NilValue);
  SEXP cdf_log_error = PROTECT(integration_rules.bounded_cdf ? Rf_allocVector(REALSXP, S) : R_NilValue);
  if (!project) {
    SEXP diagnostic_names = PROTECT(Rf_allocVector(STRSXP, 4));
    SEXP diagnostic_dimnames = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_STRING_ELT(diagnostic_names, 0, Rf_mkChar("used_covariance_envelope"));
    SET_STRING_ELT(diagnostic_names, 1, Rf_mkChar("quadrature_change"));
    SET_STRING_ELT(diagnostic_names, 2, Rf_mkChar("covariance_width"));
    SET_STRING_ELT(diagnostic_names, 3, Rf_mkChar("tail_bound"));
    SET_VECTOR_ELT(diagnostic_dimnames, 1, diagnostic_names);
    Rf_setAttrib(integration_diagnostics, R_DimNamesSymbol, diagnostic_dimnames);
    UNPROTECT(2);
  }
  std::vector<double> projected(static_cast<std::size_t>(Z));
  std::vector<double> mean(static_cast<std::size_t>(K));
  std::vector<double> lower(static_cast<std::size_t>(L));
  std::vector<double> omega_row(static_cast<std::size_t>(B));
  std::vector<double> residual_sd(static_cast<std::size_t>(K));
  std::vector<double> loading(static_cast<std::size_t>(loading_columns));
  CompactStepPartition partition;

  // Per-row factor inputs are validated before the row loop so the parallel
  // workers below never need to raise R errors from a worker thread.
  if (rank) {
    for (int s = 0; s < S; ++s) {
      for (int i = 0; i < K; ++i) {
        const double value = REAL(VECTOR_ELT(factors, 0))[s + S * i];
        if (!(value > 0) || !std::isfinite(value)) {
          Rf_error("'residual_sd' must be finite and positive.");
        }
      }
      for (int j = 0; j < loading_columns; ++j) {
        const double value = REAL(VECTOR_ELT(factors, 1))[s + S * j];
        if (!std::isfinite(value)) Rf_error("'loading' must be finite.");
        if (loading_support != nullptr && !loading_support[j] && value != 0.0) {
          Rf_error("'loading' contains nonzero values outside 'loading_support'.");
        }
      }
    }
  }

  // The existing owned row buffers are also the previous physical key.
  // Only this call's non-projected dense likelihood can reuse a completed row;
  // static observations, selection controls and quadrature/QMC are call-common.
  const int threads = robma_batch_threads(S);
  const bool adjacent_dense = !project && factors == R_NilValue && threads == 1;
  bool previous_accepted = false;
  int previous_kernel = 0, previous_rule = 0;
  const auto same_double = [](const double &left, const double &right) {
    return std::memcmp(&left, &right, sizeof(double)) == 0;
  };
  // Rows read only these pointers and scalars, resolved here on the main
  // thread (nested list members included); workers never touch an R object.
  const int *kernel_mode_data = INTEGER(kernel_mode), *vector_rule_data = INTEGER(vector_rule);
  const double *means_data = REAL(means), *covariance_data = REAL(covariance_lower);
  const double *omega_data = REAL(omega), *yi_data = REAL(yi), *sei_data = REAL(sei);
  const double *z_lower_data = REAL(z_lower), *z_upper_data = REAL(z_upper);
  const double *qmc_data = REAL(qmc);
  const int *obs_bin_data = INTEGER(obs_bin);
  const int effect_sign = INTEGER(sign)[0], telescope = LOGICAL(telescope_probabilities)[0];
  const double *z_data = project ? REAL(z) : nullptr;
  const bool probability_scale = project && LOGICAL(probability)[0];
  const double *residual_sd_data = rank ? REAL(VECTOR_ELT(factors, 0)) : nullptr;
  const double *loading_data = rank ? REAL(VECTOR_ELT(factors, 1)) : nullptr;
  const int quadrature_order = quadrature ? Rf_length(VECTOR_ELT(factors, 2)) : 0;
  const double *factor_nodes_data = quadrature ? REAL(VECTOR_ELT(factors, 2)) : nullptr;
  const double *factor_log_weights_data = quadrature ? REAL(VECTOR_ELT(factors, 3)) : nullptr;
  double *log_density_data = REAL(log_density), *relative_mcse_data = REAL(relative_mcse);
  double *log_normalizer_data = return_normalizer ? REAL(log_normalizer) : nullptr;
  double *diagnostics_data = project ? nullptr : REAL(integration_diagnostics);
  double *triple_radius_data = triple_radius != R_NilValue ? REAL(triple_radius) : nullptr;
  double *cdf_error_data = integration_rules.bounded_cdf ? REAL(cdf_error) : nullptr;
  double *cdf_log_error_data = integration_rules.bounded_cdf ? REAL(cdf_log_error) : nullptr;
  double *density_data = REAL(density);
  const auto compute_row = [&](int s, std::vector<double> &row_mean,
      std::vector<double> &row_lower, std::vector<double> &row_omega,
      std::vector<double> &row_residual_sd, std::vector<double> &row_loading,
      std::vector<double> &row_projected, CompactStepPartition &row_partition) {
    const int row_kernel = scalar_or_row_int(kernel_mode_data, kernel_length, s, "kernel_mode");
    const int row_rule = scalar_or_row_int(vector_rule_data, vector_length, s, "vector_rule");
    for (int k = 0; k < K; ++k) {
      row_mean[static_cast<std::size_t>(k)] = means_data[s + S * k];
    }
    for (int l = 0; l < L; ++l) {
      row_lower[static_cast<std::size_t>(l)] = covariance_data[s + S * l];
    }
    for (int b = 0; b < B; ++b) {
      row_omega[static_cast<std::size_t>(b)] = omega_data[s + S * b];
    }
    if (rank) {
      for (int i = 0; i < K; ++i) {
        row_residual_sd[i] = residual_sd_data[s + S * i];
      }
      for (int j = 0; j < loading_columns; ++j) {
        row_loading[j] = loading_data[s + S * j];
      }
    }

    double error = 0.0;
    SelNormZProjection projection;
    projection.z = z_data;
    projection.size = Z;
    projection.density = row_projected.data();
    projection.relative_error = std::numeric_limits<double>::infinity();
    projection.probability = probability_scale;
    projection.rank = rank;
    projection.factor_loading = rank ? row_loading.data() : nullptr;
    projection.loading_support = loading_support;
    projection.residual_sd = rank ? row_residual_sd.data() : nullptr;
    projection.order = quadrature_order;
    projection.nodes = factor_nodes_data;
    projection.log_weights = factor_log_weights_data;
    SelNormDenseIntegration integration = integration_rules;
    const bool compact = !project && integration_rules.bounded_cdf &&
      row_kernel == SELKERNEL_STEP && row_rule == SELVECTOR_PRODUCT &&
      telescope && row_partition.prepare(row_omega.data(),
        z_lower_data, z_upper_data, B, obs_bin_data, K);
    log_density_data[s] = cpp_selnorm_mnorm_step_lpdf(
      yi_data, row_mean.data(), row_lower.data(), K, sei_data,
      compact ? row_partition.omega.data() : row_omega.data(),
      compact ? static_cast<int>(row_partition.omega.size()) : B,
      compact ? row_partition.lower.data() : z_lower_data,
      compact ? row_partition.upper.data() : z_upper_data,
      compact ? row_partition.obs_bin.data() : obs_bin_data, effect_sign,
      telescope,
      row_kernel,
      qmc_data, n_points, n_scrambles, &error,
      project ? &projection : nullptr,
      return_normalizer ? log_normalizer_data + s : nullptr,
      row_rule,
      normalizer_quadrature != R_NilValue ? &integration : nullptr
    );
    relative_mcse_data[s] = project ? std::max(error, projection.relative_error) : error;
    if (!project) {
      diagnostics_data[s] = integration.used_envelope;
      diagnostics_data[s + S] = integration.quadrature_change;
      diagnostics_data[s + 2 * S] = integration.covariance_width;
      diagnostics_data[s + 3 * S] = integration.tail_bound;
      if (triple_radius_data != nullptr) triple_radius_data[s] = integration.rank_one_relative_error;
      if (integration_rules.bounded_cdf) {
        cdf_error_data[s] = integration.cdf_relative_error;
        cdf_log_error_data[s] = integration.cdf_log_error;
      }
    }
    for (int j = 0; j < Z; ++j) density_data[s + S * j] = row_projected[j];
    return std::pair<int, SelNormDenseIntegration>(row_kernel, integration);
  };
  if (threads == 1) {
    for (int s = 0; s < S; ++s) {
      const int row_kernel = scalar_or_row_int(INTEGER(kernel_mode), kernel_length, s, "kernel_mode");
      const int row_rule = scalar_or_row_int(INTEGER(vector_rule), vector_length, s, "vector_rule");
      bool same_row = adjacent_dense && previous_accepted &&
        row_kernel == previous_kernel && row_rule == previous_rule;
      for (int k = 0; k < K; ++k) {
        same_row = same_row && same_double(mean[static_cast<std::size_t>(k)], REAL(means)[s + S * k]);
        mean[static_cast<std::size_t>(k)] = REAL(means)[s + S * k];
      }
      for (int l = 0; l < L; ++l) {
        same_row = same_row && same_double(lower[static_cast<std::size_t>(l)], REAL(covariance_lower)[s + S * l]);
        lower[static_cast<std::size_t>(l)] =
          REAL(covariance_lower)[s + S * l];
      }
      for (int b = 0; b < B; ++b) {
        same_row = same_row && same_double(omega_row[static_cast<std::size_t>(b)], REAL(omega)[s + S * b]);
        omega_row[static_cast<std::size_t>(b)] = REAL(omega)[s + S * b];
      }
      if (same_row) {
        REAL(log_density)[s] = REAL(log_density)[s - 1];
        REAL(relative_mcse)[s] = REAL(relative_mcse)[s - 1];
        REAL(log_normalizer)[s] = REAL(log_normalizer)[s - 1];
        for (int column = 0; column < 4; ++column)
          REAL(integration_diagnostics)[s + S * column] = REAL(integration_diagnostics)[s - 1 + S * column];
        if (triple_radius != R_NilValue) REAL(triple_radius)[s] = REAL(triple_radius)[s - 1];
        if (integration_rules.bounded_cdf) {
          REAL(cdf_error)[s] = REAL(cdf_error)[s - 1];
          REAL(cdf_log_error)[s] = REAL(cdf_log_error)[s - 1];
        }
        R_CheckUserInterrupt();
        continue;
      }

      auto row_result = compute_row(s, mean, lower, omega_row, residual_sd,
                                    loading, projected, partition);
      previous_kernel = row_result.first;
      previous_rule = scalar_or_row_int(INTEGER(vector_rule), vector_length, s, "vector_rule");
      const SelNormDenseIntegration &integration = row_result.second;
      previous_accepted = adjacent_dense && std::isfinite(REAL(log_density)[s]) &&
        std::isfinite(REAL(relative_mcse)[s]) && REAL(relative_mcse)[s] >= 0.0 &&
        selnorm_qmc_z * REAL(relative_mcse)[s] <= REAL(relative_tolerance)[0] &&
        (!return_normalizer || std::isfinite(REAL(log_normalizer)[s]));
      if (previous_accepted) {
        for (int column = 0; column < 4; ++column) {
          const double diagnostic = REAL(integration_diagnostics)[s + S * column];
          if (!std::isfinite(diagnostic) || diagnostic < 0.0) previous_accepted = false;
        }
        if (integration_rules.bounded_cdf &&
            (!std::isfinite(integration.cdf_relative_error) || integration.cdf_relative_error < 0.0 ||
             !std::isfinite(integration.cdf_log_error) || integration.cdf_log_error < 0.0)) previous_accepted = false;
      }
      R_CheckUserInterrupt();
    }
  } else {
    // Rows are independent: each writes only its own output slots. Workers
    // own their buffers and partitions, so results match the serial rows.
    robma_parallel::for_rows(S, threads, [&](int s) {
      std::vector<double> row_mean(static_cast<std::size_t>(K));
      std::vector<double> row_lower(static_cast<std::size_t>(L));
      std::vector<double> row_omega(static_cast<std::size_t>(B));
      std::vector<double> row_residual_sd(static_cast<std::size_t>(K));
      std::vector<double> row_loading(static_cast<std::size_t>(loading_columns));
      std::vector<double> row_projected(static_cast<std::size_t>(Z));
      CompactStepPartition row_partition;
      compute_row(s, row_mean, row_lower, row_omega, row_residual_sd,
                  row_loading, row_projected, row_partition);
    });
  }

  SEXP output = PROTECT(Rf_allocVector(VECSXP, project ? 3 : 4));
  SEXP names  = PROTECT(Rf_allocVector(STRSXP, project ? 3 : 4));
  SET_VECTOR_ELT(output, 0, log_density);
  SET_VECTOR_ELT(output, 1, relative_mcse);
  SET_STRING_ELT(names, 0, Rf_mkChar("log_density"));
  SET_STRING_ELT(names, 1, Rf_mkChar("relative_mcse"));
  if (project) {
    SET_VECTOR_ELT(output, 2, density);
    SET_STRING_ELT(names, 2, Rf_mkChar("density"));
  } else {
    SET_VECTOR_ELT(output, 2, log_normalizer);
    SET_STRING_ELT(names, 2, Rf_mkChar("log_normalizer"));
    SET_VECTOR_ELT(output, 3, integration_diagnostics);
    SET_STRING_ELT(names, 3, Rf_mkChar("integration_diagnostics"));
    if (triple_radius != R_NilValue &&
        std::any_of(REAL(triple_radius), REAL(triple_radius) + S, [](double x) { return x > 0; })) {
      Rf_setAttrib(integration_diagnostics, Rf_install("rank_one_relative_error"), triple_radius);
    }
    if (integration_rules.bounded_cdf) {
      Rf_setAttrib(integration_diagnostics, Rf_install("cdf_relative_error"), cdf_error);
      Rf_setAttrib(integration_diagnostics, Rf_install("cdf_log_error"), cdf_log_error);
    }
  }
  Rf_setAttrib(output, R_NamesSymbol, names);

  UNPROTECT(10);
  return output;
}

extern "C" SEXP RoBMA_selnorm_mnorm_step_loglik_batch(
  SEXP yi, SEXP means, SEXP covariance_lower, SEXP sei, SEXP omega,
  SEXP z_lower, SEXP z_upper, SEXP obs_bin, SEXP sign,
  SEXP telescope_probabilities, SEXP kernel_mode, SEXP qmc,
  SEXP points, SEXP scrambles, SEXP relative_tolerance,
  SEXP return_normalizer, SEXP vector_rule, SEXP normalizer_quadrature)
{
  ROBMA_NATIVE_BEGIN(yi, means, covariance_lower, sei, omega, z_lower, z_upper, obs_bin, sign, telescope_probabilities, kernel_mode, qmc, points, scrambles, relative_tolerance, return_normalizer, vector_rule, normalizer_quadrature)
  check_logical(return_normalizer, "return_normalizer");
  if (LOGICAL(return_normalizer)[0] == NA_LOGICAL) {
    Rf_error("'return_normalizer' must not be missing.");
  }
  return selnorm_mnorm_step_batch(yi, means, covariance_lower, sei, omega,
    z_lower, z_upper, obs_bin, sign, telescope_probabilities, kernel_mode,
    qmc, points, scrambles, relative_tolerance, R_NilValue, R_NilValue,
    R_NilValue, LOGICAL(return_normalizer)[0], vector_rule, normalizer_quadrature);
  ROBMA_NATIVE_END
}

extern "C" SEXP RoBMA_selnorm_mnorm_zplot_batch(
  SEXP yi, SEXP means, SEXP covariance_lower, SEXP sei, SEXP omega,
  SEXP z_lower, SEXP z_upper, SEXP obs_bin, SEXP sign,
  SEXP telescope_probabilities, SEXP kernel_mode, SEXP qmc,
  SEXP points, SEXP scrambles, SEXP relative_tolerance,
  SEXP z, SEXP probability, SEXP factors, SEXP vector_rule)
{
  ROBMA_NATIVE_BEGIN(yi, means, covariance_lower, sei, omega, z_lower, z_upper, obs_bin, sign, telescope_probabilities, kernel_mode, qmc, points, scrambles, relative_tolerance, z, probability, factors, vector_rule)
  return selnorm_mnorm_step_batch(yi, means, covariance_lower, sei, omega,
    z_lower, z_upper, obs_bin, sign, telescope_probabilities, kernel_mode,
    qmc, points, scrambles, relative_tolerance, z, probability, factors, false,
    vector_rule, R_NilValue);
  ROBMA_NATIVE_END
}

extern "C" SEXP RoBMA_selnorm_cluster_step_loglik_batch(
  SEXP yi, SEXP means, SEXP residual_sd, SEXP loading, SEXP sei, SEXP omega,
  SEXP z_lower, SEXP z_upper, SEXP obs_bin, SEXP sign,
  SEXP telescope_probabilities, SEXP kernel_mode, SEXP quadrature_nodes,
  SEXP quadrature_log_weights, SEXP quadrature_orders, SEXP qmc,
  SEXP initial_points, SEXP max_points, SEXP scrambles,
  SEXP relative_tolerance, SEXP return_normalizer, SEXP vector_rule)
{
  ROBMA_NATIVE_BEGIN(yi, means, residual_sd, loading, sei, omega, z_lower, z_upper, obs_bin, sign, telescope_probabilities, kernel_mode, quadrature_nodes, quadrature_log_weights, quadrature_orders, qmc, initial_points, max_points, scrambles, relative_tolerance, return_normalizer, vector_rule)
  check_logical(return_normalizer, "return_normalizer");
  if (LOGICAL(return_normalizer)[0] == NA_LOGICAL) {
    Rf_error("'return_normalizer' must not be missing.");
  }
  check_real(yi, "yi");
  check_real(means, "means");
  check_real(residual_sd, "residual_sd");
  check_real(loading, "loading");
  check_real(sei, "sei");
  check_real(omega, "omega");
  check_real(z_lower, "z_lower");
  check_real(z_upper, "z_upper");
  check_integer(obs_bin, "obs_bin");
  check_integer(sign, "sign");
  check_logical(telescope_probabilities, "telescope_probabilities");
  check_integer(kernel_mode, "kernel_mode");
  check_real(quadrature_nodes, "quadrature_nodes");
  check_real(quadrature_log_weights, "quadrature_log_weights");
  check_real(quadrature_orders, "quadrature_orders");
  check_real(qmc, "qmc");
  check_integer(initial_points, "initial_points");
  check_integer(max_points, "max_points");
  check_integer(scrambles, "scrambles");
  check_real(relative_tolerance, "relative_tolerance");

  const int S = matrix_nrow(means, "means");
  const int vector_length = validate_vector_rule(vector_rule, S);
  const int K = matrix_ncol(means, "means");
  const int B = matrix_ncol(omega, "omega");
  validate_matrix_dims_named(residual_sd, "residual_sd", S, K, "means");
  validate_matrix_dims_named(loading, "loading", S, K, "means");
  if (S < 1 || K < 1 || B < 1 || matrix_nrow(omega, "omega") != S ||
      Rf_length(yi) != K || Rf_length(sei) != K || Rf_length(obs_bin) != K ||
      Rf_length(z_lower) != B || Rf_length(z_upper) != B) {
    Rf_error("Cluster selection inputs have invalid dimensions.");
  }
  if (Rf_length(sign) != 1 ||
      (INTEGER(sign)[0] != -1 && INTEGER(sign)[0] != 1) ||
      Rf_length(telescope_probabilities) != 1 ||
      Rf_length(quadrature_nodes) < 1 ||
      Rf_length(quadrature_log_weights) != Rf_length(quadrature_nodes) ||
      Rf_length(quadrature_orders) < 2 ||
      Rf_length(initial_points) != 1 || INTEGER(initial_points)[0] < 4 ||
      Rf_length(max_points) != 1 ||
      INTEGER(max_points)[0] < INTEGER(initial_points)[0] ||
      Rf_length(scrambles) != 1 || INTEGER(scrambles)[0] < 2 ||
      Rf_length(relative_tolerance) != 1 ||
      !std::isfinite(REAL(relative_tolerance)[0]) ||
      REAL(relative_tolerance)[0] <= 0.0) {
    Rf_error("Cluster selection controls are invalid.");
  }
  int quadrature_length = 0;
  int previous_order = 0;
  for (int rule = 0; rule < Rf_length(quadrature_orders); ++rule) {
    const double raw_order = REAL(quadrature_orders)[rule];
    if (!std::isfinite(raw_order) || raw_order != std::floor(raw_order) ||
        raw_order <= previous_order || raw_order > std::numeric_limits<int>::max() ||
        raw_order > Rf_length(quadrature_nodes) - quadrature_length ||
        raw_order > Rf_length(quadrature_log_weights) - quadrature_length) {
      Rf_error("'quadrature_orders' must contain increasing positive integers matching the quadrature rules.");
    }
    const int order = static_cast<int>(raw_order);
    quadrature_length += order;
    previous_order = order;
  }
  if (quadrature_length != Rf_length(quadrature_nodes)) {
    Rf_error("'quadrature_orders' do not match the quadrature rules.");
  }
  const int n_initial_points = INTEGER(initial_points)[0];
  const int n_max_points = INTEGER(max_points)[0];
  const int n_scrambles = INTEGER(scrambles)[0];
  const R_xlen_t qmc_dimensions = 2;
  if (n_max_points > XLENGTH(qmc) / qmc_dimensions ||
      XLENGTH(qmc) % (qmc_dimensions * n_max_points) != 0 ||
      XLENGTH(qmc) / (qmc_dimensions * n_max_points) != n_scrambles) {
    Rf_error("'qmc' dimensions do not match the cluster integration settings.");
  }
  const int kernel_length = Rf_length(kernel_mode);
  if (kernel_length != 1 && kernel_length != S) {
    Rf_error("'kernel_mode' must have length 1 or one value per posterior sample.");
  }
  for (int i = 0; i < kernel_length; ++i) {
    if (INTEGER(kernel_mode)[i] != SELKERNEL_NORMAL &&
        INTEGER(kernel_mode)[i] != SELKERNEL_STEP) {
      Rf_error("Multivariate selection requires a normal or step kernel.");
    }
  }
  if (!selnorm_is_descending_step_partition(REAL(z_lower), REAL(z_upper), B)) {
    Rf_error("Selection bounds do not define a descending step partition.");
  }
  validate_omega_matrix(REAL(omega), S, B);
  for (int k = 0; k < K; ++k) {
    if (!std::isfinite(REAL(yi)[k]) || !std::isfinite(REAL(sei)[k]) ||
        !(REAL(sei)[k] > 0.0) || INTEGER(obs_bin)[k] < 0 ||
        INTEGER(obs_bin)[k] > B) {
      Rf_error("Observed selection inputs are invalid.");
    }
  }

  for (R_xlen_t i = 0; i < XLENGTH(means); ++i) {
    if (!std::isfinite(REAL(means)[i]) ||
        !(REAL(residual_sd)[i] > 0.0) || !std::isfinite(REAL(residual_sd)[i])) {
      Rf_error("Cluster selection location inputs are invalid.");
    }
    if (!std::isfinite(REAL(loading)[i])) {
      Rf_error("Cluster selection loadings must be finite.");
    }
  }

  SEXP log_density = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP relative_mcse = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP relative_change = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP log_normalizer = PROTECT(Rf_allocVector(REALSXP, S));
  std::fill_n(REAL(log_normalizer), S, NA_REAL);
  // Whether each row is a deterministic result (attribute "deterministic" of the output).
  SEXP deterministic = PROTECT(Rf_allocVector(LGLSXP, S));
  std::fill_n(LOGICAL(deterministic), S, 0);
  // These rule weights are invariant across posterior draws and observations,
  // and a one-row call must not pay for the whole rule before any model work.
  const SelNormRuleWeights quadrature_weights = selnorm_rule_weights(
    REAL(quadrature_log_weights), quadrature_length);
  const int threads = robma_batch_threads(S);
  // Workers read only these pointers and scalars, resolved here on the main
  // thread; they never touch an R object.
  const double *means_data = REAL(means), *residual_sd_data = REAL(residual_sd);
  const double *loading_data = REAL(loading), *omega_data = REAL(omega);
  const double *yi_data = REAL(yi), *sei_data = REAL(sei);
  const double *z_lower_data = REAL(z_lower), *z_upper_data = REAL(z_upper);
  const int *obs_bin_data = INTEGER(obs_bin);
  const int effect_sign = INTEGER(sign)[0], telescope = LOGICAL(telescope_probabilities)[0];
  const int *kernel_mode_data = INTEGER(kernel_mode), *vector_rule_data = INTEGER(vector_rule);
  const double *nodes_data = REAL(quadrature_nodes), *log_weights_data = REAL(quadrature_log_weights);
  const double *orders_data = REAL(quadrature_orders);
  const int orders_length = Rf_length(quadrature_orders);
  const double *qmc_data = REAL(qmc);
  const double tolerance = REAL(relative_tolerance)[0];
  double *log_density_data = REAL(log_density);
  double *log_normalizer_data = LOGICAL(return_normalizer)[0] ? REAL(log_normalizer) : nullptr;
  double *relative_mcse_data = REAL(relative_mcse), *relative_change_data = REAL(relative_change);
  int *deterministic_data = LOGICAL(deterministic);
  robma_parallel::for_rows(S, threads, [&](int s) {
    std::vector<double> row_mean(static_cast<std::size_t>(K));
    std::vector<double> row_sd(static_cast<std::size_t>(K));
    std::vector<double> row_coefficient(static_cast<std::size_t>(K));
    std::vector<double> row_omega(static_cast<std::size_t>(B));
    for (int k = 0; k < K; ++k) {
      row_mean[static_cast<std::size_t>(k)] = means_data[s + S * k];
      row_sd[static_cast<std::size_t>(k)] = residual_sd_data[s + S * k];
      row_coefficient[static_cast<std::size_t>(k)] = loading_data[s + S * k];
    }
    for (int b = 0; b < B; ++b) {
      row_omega[static_cast<std::size_t>(b)] = omega_data[s + S * b];
    }
    double mcse = 0.0;
    double error = 0.0;
    bool row_deterministic = false;
    log_density_data[s] = cpp_selnorm_cluster_step_lpdf(
      yi_data, row_mean.data(), row_sd.data(), row_coefficient.data(), K, sei_data,
      row_omega.data(), B, z_lower_data, z_upper_data, obs_bin_data,
      effect_sign, telescope,
      scalar_or_row_int(kernel_mode_data, kernel_length, s, "kernel_mode"),
      nodes_data, log_weights_data, orders_data, orders_length,
      qmc_data, n_initial_points, n_max_points, n_scrambles,
      tolerance, &mcse, &error, quadrature_weights->data(),
      log_normalizer_data != nullptr ? log_normalizer_data + s : nullptr,
      scalar_or_row_int(vector_rule_data, vector_length, s, "vector_rule"),
      &row_deterministic, nullptr, threads <= 1 ? robma_native::check_interrupt : nullptr
    );
    relative_mcse_data[s] = mcse;
    relative_change_data[s] = error;
    deterministic_data[s] = row_deterministic;
  });

  SEXP output = PROTECT(Rf_allocVector(VECSXP, 4));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));
  SET_VECTOR_ELT(output, 0, log_density);
  SET_VECTOR_ELT(output, 1, relative_mcse);
  SET_VECTOR_ELT(output, 2, relative_change);
  SET_VECTOR_ELT(output, 3, log_normalizer);
  SET_STRING_ELT(names, 0, Rf_mkChar("log_density"));
  SET_STRING_ELT(names, 1, Rf_mkChar("relative_mcse"));
  SET_STRING_ELT(names, 2, Rf_mkChar("relative_change"));
  SET_STRING_ELT(names, 3, Rf_mkChar("log_normalizer"));
  Rf_setAttrib(output, R_NamesSymbol, names);
  Rf_setAttrib(output, Rf_install("deterministic"), deterministic);
  UNPROTECT(7);
  return output;
  ROBMA_NATIVE_END
}

extern "C" SEXP RoBMA_selnorm_factor_step_loglik_batch(
  SEXP yi, SEXP means, SEXP residual_sd, SEXP loading, SEXP sei, SEXP omega,
  SEXP z_lower, SEXP z_upper, SEXP obs_bin, SEXP sign,
  SEXP telescope_probabilities, SEXP kernel_mode, SEXP quadrature_nodes,
  SEXP quadrature_log_weights, SEXP quadrature_orders, SEXP qmc,
  SEXP initial_points, SEXP max_points, SEXP scrambles,
  SEXP relative_tolerance, SEXP return_normalizer, SEXP vector_rule)
{
  ROBMA_NATIVE_BEGIN(yi, means, residual_sd, loading, sei, omega, z_lower, z_upper, obs_bin, sign, telescope_probabilities, kernel_mode, quadrature_nodes, quadrature_log_weights, quadrature_orders, qmc, initial_points, max_points, scrambles, relative_tolerance, return_normalizer, vector_rule)
  check_logical(return_normalizer, "return_normalizer");
  if (LOGICAL(return_normalizer)[0] == NA_LOGICAL) {
    Rf_error("'return_normalizer' must not be missing.");
  }
  check_real(yi, "yi");
  check_real(means, "means");
  check_real(residual_sd, "residual_sd");
  check_real(loading, "loading");
  check_real(sei, "sei");
  check_real(omega, "omega");
  check_real(z_lower, "z_lower");
  check_real(z_upper, "z_upper");
  check_integer(obs_bin, "obs_bin");
  check_integer(sign, "sign");
  check_logical(telescope_probabilities, "telescope_probabilities");
  check_integer(kernel_mode, "kernel_mode");
  check_real(quadrature_nodes, "quadrature_nodes");
  check_real(quadrature_log_weights, "quadrature_log_weights");
  check_real(quadrature_orders, "quadrature_orders");
  check_real(qmc, "qmc");
  check_integer(initial_points, "initial_points");
  check_integer(max_points, "max_points");
  check_integer(scrambles, "scrambles");
  check_real(relative_tolerance, "relative_tolerance");

  const int S = matrix_nrow(means, "means");
  const int vector_length = validate_vector_rule(vector_rule, S);
  const int K = matrix_ncol(means, "means");
  const int loading_columns = matrix_ncol(loading, "loading");
  const int B = matrix_ncol(omega, "omega");
  if (S < 1 || K < 1 || loading_columns % K != 0) {
    Rf_error("Exact factor selection inputs have invalid dimensions.");
  }
  const int rank = loading_columns / K;
  validate_matrix_dims_named(residual_sd, "residual_sd", S, K, "means");
  if (matrix_nrow(loading, "loading") != S || rank < 2 ||
      rank > SELNORM_FACTOR_MAX_RANK ||
      B < 1 || matrix_nrow(omega, "omega") != S ||
      Rf_length(yi) != K || Rf_length(sei) != K ||
      Rf_length(obs_bin) != K || Rf_length(z_lower) != B ||
      Rf_length(z_upper) != B) {
    Rf_error("Exact factor selection inputs have invalid dimensions.");
  }
  if (Rf_length(sign) != 1 ||
      (INTEGER(sign)[0] != -1 && INTEGER(sign)[0] != 1) ||
      Rf_length(telescope_probabilities) != 1 ||
      Rf_length(quadrature_nodes) < 1 ||
      Rf_length(quadrature_log_weights) != Rf_length(quadrature_nodes) ||
      Rf_length(quadrature_orders) < 3 ||
      Rf_length(initial_points) != 1 || INTEGER(initial_points)[0] < 4 ||
      Rf_length(max_points) != 1 ||
      INTEGER(max_points)[0] < INTEGER(initial_points)[0] ||
      Rf_length(scrambles) != 1 || INTEGER(scrambles)[0] < 2 ||
      Rf_length(relative_tolerance) != 1 ||
      !std::isfinite(REAL(relative_tolerance)[0]) ||
      REAL(relative_tolerance)[0] <= 0.0) {
    Rf_error("Exact factor selection controls are invalid.");
  }
  int quadrature_length = 0;
  int previous_order = 0;
  for (int rule = 0; rule < Rf_length(quadrature_orders); ++rule) {
    const double raw_order = REAL(quadrature_orders)[rule];
    if (!std::isfinite(raw_order) || raw_order != std::floor(raw_order) ||
        raw_order <= previous_order || raw_order > std::numeric_limits<int>::max() ||
        raw_order > Rf_length(quadrature_nodes) - quadrature_length ||
        raw_order > Rf_length(quadrature_log_weights) - quadrature_length) {
      Rf_error("'quadrature_orders' must contain increasing positive integers matching the quadrature rules.");
    }
    const int order = static_cast<int>(raw_order);
    quadrature_length += order;
    previous_order = order;
  }
  if (quadrature_length != Rf_length(quadrature_nodes)) {
    Rf_error("'quadrature_orders' do not match the quadrature rules.");
  }
  const int n_initial_points = INTEGER(initial_points)[0];
  const int n_max_points = INTEGER(max_points)[0];
  const int n_scrambles = INTEGER(scrambles)[0];
  const R_xlen_t qmc_dimensions = static_cast<R_xlen_t>(2) * rank;
  if (n_max_points > XLENGTH(qmc) / qmc_dimensions ||
      XLENGTH(qmc) % (qmc_dimensions * n_max_points) != 0 ||
      XLENGTH(qmc) / (qmc_dimensions * n_max_points) != n_scrambles) {
    Rf_error("'qmc' dimensions do not match the factor integration settings.");
  }
  const int kernel_length = Rf_length(kernel_mode);
  if (kernel_length != 1 && kernel_length != S) {
    Rf_error("'kernel_mode' must have length 1 or one value per posterior sample.");
  }
  for (int i = 0; i < kernel_length; ++i) {
    if (INTEGER(kernel_mode)[i] != SELKERNEL_NORMAL &&
        INTEGER(kernel_mode)[i] != SELKERNEL_STEP) {
      Rf_error("Multivariate selection requires a normal or step kernel.");
    }
  }
  if (!selnorm_is_descending_step_partition(REAL(z_lower), REAL(z_upper), B)) {
    Rf_error("Selection bounds do not define a descending step partition.");
  }
  validate_omega_matrix(REAL(omega), S, B);
  for (int i = 0; i < K; ++i) {
    if (!std::isfinite(REAL(yi)[i]) || !std::isfinite(REAL(sei)[i]) ||
        REAL(sei)[i] <= 0.0 || INTEGER(obs_bin)[i] < 0 ||
        INTEGER(obs_bin)[i] > B) {
      Rf_error("Observed selection inputs are invalid.");
    }
  }
  // The execution plan validates this fixed design at construction. As in
  // JAGS, the shared evaluator checks coordinates only if QMC consumes them;
  // quadrature-only evaluations must not rescan the unused maximum budget.

  SEXP log_density = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP relative_mcse = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP relative_change = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP log_normalizer = PROTECT(Rf_allocVector(REALSXP, S));
  std::fill_n(REAL(log_normalizer), S, NA_REAL);
  // Whether each row is a deterministic result (attribute "deterministic" of the output).
  SEXP deterministic = PROTECT(Rf_allocVector(LGLSXP, S));
  std::fill_n(LOGICAL(deterministic), S, 0);
  // Per-row location and loading inputs are validated before the row loop so
  // parallel workers never raise R errors from a worker thread.
  for (int s = 0; s < S; ++s) {
    for (int i = 0; i < K; ++i) {
      if (!std::isfinite(REAL(means)[s + S * i]) ||
          !(REAL(residual_sd)[s + S * i] > 0.0) ||
          !std::isfinite(REAL(residual_sd)[s + S * i])) {
        Rf_error("Exact factor selection location inputs are invalid.");
      }
    }
    for (int column = 0; column < loading_columns; ++column) {
      if (!std::isfinite(REAL(loading)[s + S * column])) {
        Rf_error("Exact factor selection loadings must be finite.");
      }
    }
  }
  const int threads = robma_batch_threads(S);
  // Workers read only these pointers and scalars, resolved here on the main
  // thread; they never touch an R object.
  const double *means_data = REAL(means), *residual_sd_data = REAL(residual_sd);
  const double *loading_data = REAL(loading), *omega_data = REAL(omega);
  const double *yi_data = REAL(yi), *sei_data = REAL(sei);
  const double *z_lower_data = REAL(z_lower), *z_upper_data = REAL(z_upper);
  const int *obs_bin_data = INTEGER(obs_bin);
  const int effect_sign = INTEGER(sign)[0], telescope = LOGICAL(telescope_probabilities)[0];
  const int *kernel_mode_data = INTEGER(kernel_mode), *vector_rule_data = INTEGER(vector_rule);
  const double *nodes_data = REAL(quadrature_nodes), *log_weights_data = REAL(quadrature_log_weights);
  const double *orders_data = REAL(quadrature_orders);
  const int orders_length = Rf_length(quadrature_orders);
  const double *qmc_data = REAL(qmc);
  const double tolerance = REAL(relative_tolerance)[0];
  double *log_density_data = REAL(log_density);
  double *log_normalizer_data = LOGICAL(return_normalizer)[0] ? REAL(log_normalizer) : nullptr;
  double *relative_mcse_data = REAL(relative_mcse), *relative_change_data = REAL(relative_change);
  int *deterministic_data = LOGICAL(deterministic);
  robma_parallel::for_rows(S, threads, [&](int s) {
    std::vector<double> row_mean(static_cast<std::size_t>(K));
    std::vector<double> row_sd(static_cast<std::size_t>(K));
    std::vector<double> row_coefficient(
      static_cast<std::size_t>(loading_columns)
    );
    std::vector<double> row_omega(static_cast<std::size_t>(B));
    for (int i = 0; i < K; ++i) {
      row_mean[i] = means_data[s + S * i];
      row_sd[i] = residual_sd_data[s + S * i];
    }
    for (int column = 0; column < loading_columns; ++column) {
      row_coefficient[column] = loading_data[s + S * column];
    }
    for (int bin = 0; bin < B; ++bin) {
      row_omega[bin] = omega_data[s + S * bin];
    }
    double mcse = 0.0;
    double change = 0.0;
    bool row_deterministic = false;
    log_density_data[s] = cpp_selnorm_factor_step_lpdf(
      yi_data, row_mean.data(), row_sd.data(), row_coefficient.data(), K, rank,
      sei_data, row_omega.data(), B, z_lower_data, z_upper_data,
      obs_bin_data, effect_sign, telescope,
      scalar_or_row_int(kernel_mode_data, kernel_length, s, "kernel_mode"),
      nodes_data, log_weights_data, orders_data, orders_length,
      qmc_data, n_initial_points, n_max_points, n_scrambles,
      tolerance, &mcse, &change,
      log_normalizer_data != nullptr ? log_normalizer_data + s : nullptr,
      scalar_or_row_int(vector_rule_data, vector_length, s, "vector_rule"),
      nullptr, &row_deterministic, nullptr, threads <= 1 ? robma_native::check_interrupt : nullptr
    );
    relative_mcse_data[s] = mcse;
    relative_change_data[s] = change;
    deterministic_data[s] = row_deterministic;
  });

  SEXP output = PROTECT(Rf_allocVector(VECSXP, 4));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));
  SET_VECTOR_ELT(output, 0, log_density);
  SET_VECTOR_ELT(output, 1, relative_mcse);
  SET_VECTOR_ELT(output, 2, relative_change);
  SET_VECTOR_ELT(output, 3, log_normalizer);
  SET_STRING_ELT(names, 0, Rf_mkChar("log_density"));
  SET_STRING_ELT(names, 1, Rf_mkChar("relative_mcse"));
  SET_STRING_ELT(names, 2, Rf_mkChar("relative_change"));
  SET_STRING_ELT(names, 3, Rf_mkChar("log_normalizer"));
  Rf_setAttrib(output, R_NamesSymbol, names);
  Rf_setAttrib(output, Rf_install("deterministic"), deterministic);
  UNPROTECT(7);
  return output;
  ROBMA_NATIVE_END
}

// Development hook for the shift-amplitude certificate: one rung of the factor
// or rank-one cluster rule on the routines the kernels use, with its tilted
// means, shifted values (reusing the unshifted messages and recomputed afresh),
// per-axis amplitudes and decisions. `rule` is the 1-based rung and
// `shift_axis` the 1-based loading columns of the requested shifts.
extern "C" SEXP RoBMA_selnorm_certificate_probe(
  SEXP cluster, SEXP mean, SEXP residual_sd, SEXP loading, SEXP rank, SEXP sei,
  SEXP omega, SEXP z_lower, SEXP z_upper, SEXP sign, SEXP telescope,
  SEXP quadrature_nodes, SEXP quadrature_log_weights, SEXP quadrature_orders,
  SEXP rule, SEXP tolerance, SEXP shift_axis, SEXP shift_delta,
  SEXP precomputed_weights, SEXP refinement)
{
  ROBMA_NATIVE_BEGIN(cluster, mean, residual_sd, loading, rank, sei, omega, z_lower, z_upper, sign, telescope, quadrature_nodes, quadrature_log_weights, quadrature_orders, rule, tolerance, shift_axis, shift_delta, precomputed_weights, refinement)
  check_logical(cluster, "cluster");
  check_real(mean, "mean");
  check_real(residual_sd, "residual_sd");
  check_real(loading, "loading");
  check_integer(rank, "rank");
  check_real(sei, "sei");
  check_real(omega, "omega");
  check_real(z_lower, "z_lower");
  check_real(z_upper, "z_upper");
  check_integer(sign, "sign");
  check_logical(telescope, "telescope");
  check_real(quadrature_nodes, "quadrature_nodes");
  check_real(quadrature_log_weights, "quadrature_log_weights");
  check_real(quadrature_orders, "quadrature_orders");
  check_integer(rule, "rule");
  check_real(tolerance, "tolerance");
  check_integer(shift_axis, "shift_axis");
  check_real(shift_delta, "shift_delta");
  check_logical(precomputed_weights, "precomputed_weights");
  check_logical(refinement, "refinement");
  const int dimension = Rf_length(mean);
  const int columns = INTEGER(rank)[0];
  const int bins = Rf_length(omega);
  int total = 0;
  for (int k = 0; k < Rf_length(quadrature_orders); ++k) {
    total += static_cast<int>(REAL(quadrature_orders)[k]);
  }
  if (Rf_length(cluster) != 1 || Rf_length(rank) != 1 || Rf_length(rule) != 1 ||
      Rf_length(sign) != 1 || Rf_length(telescope) != 1 ||
      Rf_length(tolerance) != 1 || Rf_length(precomputed_weights) != 1 ||
      Rf_length(refinement) != 1 || dimension < 1 || columns < 1 || Rf_length(residual_sd) != dimension ||
      Rf_length(sei) != dimension || Rf_length(loading) != dimension * columns ||
      Rf_length(z_lower) != bins || Rf_length(z_upper) != bins ||
      total != Rf_length(quadrature_nodes) ||
      total != Rf_length(quadrature_log_weights) ||
      Rf_length(shift_axis) != Rf_length(shift_delta) ||
      INTEGER(rule)[0] < 1 || INTEGER(rule)[0] > Rf_length(quadrature_orders)) {
    Rf_error("Certificate probe inputs have invalid dimensions.");
  }
  std::vector<int> axes(static_cast<std::size_t>(Rf_length(shift_axis)));
  for (std::size_t k = 0; k < axes.size(); ++k) {
    axes[k] = INTEGER(shift_axis)[k] - 1;
  }

  SelNormCertificateProbe probe;
  if (!cpp_selnorm_certificate_probe(
        LOGICAL(cluster)[0], REAL(mean), REAL(residual_sd), REAL(loading),
        dimension, columns, REAL(sei), REAL(omega), bins, REAL(z_lower),
        REAL(z_upper), INTEGER(sign)[0], LOGICAL(telescope)[0],
        REAL(quadrature_nodes), REAL(quadrature_log_weights),
        REAL(quadrature_orders), Rf_length(quadrature_orders),
        INTEGER(rule)[0] - 1, REAL(tolerance)[0], axes.data(),
        REAL(shift_delta), static_cast<int>(axes.size()),
        LOGICAL(precomputed_weights)[0], LOGICAL(refinement)[0], &probe)) {
    Rf_error("Certificate probe inputs are invalid.");
  }

  const int slots = 33;
  SEXP output = PROTECT(Rf_allocVector(VECSXP, slots));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, slots));
  int slot = 0;
  const auto add_scalar = [&](const char *name, double value) {
    SET_VECTOR_ELT(output, slot, Rf_ScalarReal(value));
    SET_STRING_ELT(names, slot, Rf_mkChar(name));
    ++slot;
  };
  const auto add_flag = [&](const char *name, bool value) {
    SET_VECTOR_ELT(output, slot, Rf_ScalarLogical(value));
    SET_STRING_ELT(names, slot, Rf_mkChar(name));
    ++slot;
  };
  const auto add_vector = [&](const char *name, const std::vector<double> &values) {
    SEXP vector = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(values.size())));
    std::copy(values.begin(), values.end(), REAL(vector));
    SET_VECTOR_ELT(output, slot, vector);
    UNPROTECT(1);
    SET_STRING_ELT(names, slot, Rf_mkChar(name));
    ++slot;
  };
  SET_VECTOR_ELT(output, slot, Rf_ScalarInteger(probe.path));
  SET_STRING_ELT(names, slot, Rf_mkChar("path"));
  ++slot;
  add_flag("transitions", probe.transitions);
  add_flag("resolves_ladder", probe.resolves_ladder);
  add_flag("resolves_tier", probe.resolves_tier);
  add_scalar("tier_width_scale", probe.tier_width_scale);
  add_scalar("log_normalizer", probe.log_normalizer);
  add_scalar("reference_log_normalizer", probe.reference_log_normalizer);
  add_scalar("tail_bound", probe.tail_bound);
  add_scalar("amplitude_sum", probe.amplitude_sum);
  add_flag("finite", probe.finite);
  add_flag("early_reject", probe.early_reject);
  add_flag("accepted", probe.accepted);
  add_flag("accepted_without_early_exit", probe.accepted_without_early_exit);
  std::vector<double> column(probe.column.begin(), probe.column.end());
  for (double &value : column) value += 1.0;
  add_vector("column", column);
  add_vector("mean", probe.mean);
  add_vector("gap", probe.gap);
  add_vector("half", probe.half);
  add_vector("quarter", probe.quarter);
  add_vector("amplitude", probe.amplitude);
  add_vector("reuse_value", probe.reuse_value);
  add_vector("full_value", probe.full_value);
  add_flag("lean", probe.lean);
  add_vector("reference_value", probe.reference_value);
  add_flag("refined", probe.refined);
  add_scalar("refined_2", probe.refined_2);
  add_scalar("refined_4", probe.refined_4);
  add_flag("has_moments", probe.has_moments);
  add_vector("moment_mean", probe.moment_mean);
  add_vector("moment_covariance", probe.moment_covariance);
  add_vector("shifted_moment_mean", probe.shifted_moment_mean);
  add_vector("shifted_moment_variance", probe.shifted_moment_variance);
  add_vector("reference_shifted_moment_mean", probe.reference_shifted_moment_mean);
  add_vector("reference_shifted_moment_variance", probe.reference_shifted_moment_variance);
  Rf_setAttrib(output, R_NamesSymbol, names);
  UNPROTECT(2);
  return output;
  ROBMA_NATIVE_END
}

// The node gap the certificate shifts by, for each requested mean.
extern "C" SEXP RoBMA_selnorm_certificate_gap(SEXP nodes, SEXP mean)
{
  ROBMA_NATIVE_BEGIN(nodes, mean)
  check_real(nodes, "nodes");
  check_real(mean, "mean");
  if (Rf_length(nodes) < 2) Rf_error("'nodes' must hold at least two nodes.");
  const R_xlen_t count = XLENGTH(mean);
  SEXP gap = PROTECT(Rf_allocVector(REALSXP, count));
  for (R_xlen_t i = 0; i < count; ++i) {
    REAL(gap)[i] = cpp_selnorm_certificate_node_gap(
      REAL(nodes), Rf_length(nodes), REAL(mean)[i]);
  }
  UNPROTECT(1);
  return gap;
  ROBMA_NATIVE_END
}

namespace {

bool selnorm_mvn_exact_rank_one_factor(const std::vector<double> &covariance,
                                       int n, double *factor,
                                       double *rank_one)
{
  int pivot = 0;
  double largest = -1.0;
  for (int i = 0; i < n; ++i) {
    const double diagonal = covariance[static_cast<std::size_t>(i + n * i)];
    if (!(diagonal > 0.0)) return false;
    const double magnitude = std::sqrt(diagonal);
    if (magnitude > largest) {
      largest = magnitude;
      pivot = i;
    }
  }

  for (int i = 0; i < n; ++i) {
    const double pivot_value = covariance[static_cast<std::size_t>(pivot + n * i)];
    if (pivot_value == 0.0) return false;
    const double direction = i == pivot ? 1.0 : (pivot_value > 0.0 ? 1.0 : -1.0);
    rank_one[i] =
      direction * std::sqrt(covariance[static_cast<std::size_t>(i + n * i)]);
  }
  for (int column = 0; column < n; ++column) {
    for (int row = 0; row < n; ++row) {
      if (rank_one[row] * rank_one[column] !=
          covariance[static_cast<std::size_t>(row + n * column)]) {
        return false;
      }
    }
  }

  std::fill(factor, factor + static_cast<std::size_t>(n * n), 0.0);
  for (int column = 0; column < n; ++column) {
    factor[n * column] = rank_one[column];
  }
  return true;
}

bool selnorm_mvn_sampling_factor(const std::vector<double> &covariance,
                                 int n, double *factor,
                                 double *eigenvalues, double *work,
                                 int work_length, double *rank_one,
                                 double *cholesky, double *eigenvectors,
                                 bool *positive_definite)
{
  *positive_definite = false;
  // These are exact PSD necessities, independent of eigensolver sign error.
  for (int row = 0; row < n; ++row) {
    const double diagonal = covariance[row + n * row];
    if (diagonal < 0.0) return false;
    if (diagonal == 0.0) {
      for (int column = 0; column < n; ++column) {
        if (covariance[row + n * column] != 0.0 ||
            covariance[column + n * row] != 0.0) return false;
      }
    }
  }
  // Preserve the established one-direction representation before a rounded
  // positive Cholesky pivot can add a spurious direction. Singletons use chol.
  if (n > 1 && selnorm_mvn_exact_rank_one_factor(
        covariance, n, factor, rank_one)) {
    return true;
  }

  int info = 0;
  // Apply the existing numerical PSD roundoff policy in correlation units,
  // so another coordinate's large variance cannot erase a small marginal SD.
  // The exact zero rows were checked above. Reuse existing scratch only.
  int positive = 0;
  for (int row = 0; row < n; ++row) {
    rank_one[row] = std::sqrt(covariance[row + n * row]);
    if (rank_one[row] > 0.0) ++positive;
  }
  std::fill(factor, factor + static_cast<std::size_t>(n * n), 0.0);
  if (positive == 0) return true;
  int scaled_column = 0;
  for (int column = 0; column < n; ++column) {
    if (rank_one[column] == 0.0) continue;
    int scaled_row = 0;
    for (int row = 0; row < n; ++row) {
      if (rank_one[row] == 0.0) continue;
      const double denominator = rank_one[row] * rank_one[column];
      if (!(denominator > 0.0) || !std::isfinite(denominator)) return false;
      const double correlation = row == column ? 1.0 :
        covariance[row + n * column] / denominator;
      if (!std::isfinite(correlation)) return false;
      eigenvectors[scaled_row + positive * scaled_column] = correlation;
      ++scaled_row;
    }
    ++scaled_column;
  }
  F77_CALL(dsyev)("V", "U", &positive, eigenvectors, &positive, eigenvalues,
                  work, &work_length, &info FCONE FCONE);
  if (info != 0) return false;

  double scale = 0.0;
  for (int i = 0; i < positive; ++i) {
    if (!std::isfinite(eigenvalues[i])) return false;
    scale = std::max(scale, std::abs(eigenvalues[i]));
  }
  const double operations = 4.0 * static_cast<double>(positive);
  const double scaled_epsilon = operations * std::numeric_limits<double>::epsilon();
  const double tolerance = scaled_epsilon / (1.0 - scaled_epsilon) * scale;
  if (eigenvalues[0] < -tolerance) return false;

  int numerical_rank = 0;
  for (int i = 0; i < positive; ++i) {
    if (std::abs(eigenvalues[i]) <= tolerance) eigenvalues[i] = 0.0;
    if (eigenvalues[i] < 0.0) return false;
    if (eigenvalues[i] > 0.0) ++numerical_rank;
  }
  std::fill(eigenvalues + positive, eigenvalues + n, 0.0);
  // A rounded positive Cholesky pivot cannot establish a new direction.
  // Reuse its original factor only after the existing SRS policy retains all
  // n directions; otherwise the spectral factor below owns the support.
  if (numerical_rank == n) {
    std::copy(covariance.begin(), covariance.end(), cholesky);
    F77_CALL(dpotrf)("U", &n, cholesky, &n, &info FCONE);
    if (info == 0) {
      std::fill(factor, factor + static_cast<std::size_t>(n * n), 0.0);
      for (int column = 0; column < n; ++column) {
        for (int row = 0; row <= column; ++row) {
          factor[row + n * column] =
            cholesky[row + n * column];
        }
      }
      *positive_definite = true;
      return true;
    }
  }
  scaled_column = 0;
  for (int column = 0; column < n; ++column) {
    if (rank_one[column] == 0.0) continue;
    for (int component = 0; component < positive; ++component) {
      factor[component + n * column] = std::sqrt(eigenvalues[component]) *
        eigenvectors[scaled_column + positive * component] * rank_one[column];
    }
    ++scaled_column;
  }
  return true;
}

int selnorm_mvn_step_bin(double value, double sei, int sign,
                         const double *z_lower, int n_bins)
{
  const double score = static_cast<double>(sign) * value / sei;
  for (int bin = 0; bin < n_bins; ++bin) {
    if (score >= z_lower[bin]) return bin;
  }
  return -1;
}

// The selected-response covariance, in either of the two calling forms: a
// dense draw x row x row array, or the block-diagonal form - a list of one
// draw x row x row array per storage block (with one draw when the block does
// not vary over draws) and the observation indices of each block. The block
// form carries no cross-block element, so nothing has to be scanned to
// establish that they are zero; the reader below returns that zero.
struct SelNormCovarianceInput {
  bool blocked = false;
  const double *dense = nullptr;
  std::vector<const double *> values;
  std::vector<int> value_draws;
  std::vector<int> value_size;
  std::vector<int> storage_block;
  std::vector<int> storage_position;
  int samples = 0;
  int outcomes = 0;

  double at(int draw, int row, int column) const {
    if (!blocked) {
      return dense[draw + static_cast<R_xlen_t>(samples) *
                     (row + static_cast<R_xlen_t>(outcomes) * column)];
    }
    const int block = storage_block[static_cast<std::size_t>(row)];
    if (block != storage_block[static_cast<std::size_t>(column)]) return 0.0;
    const int draws = value_draws[static_cast<std::size_t>(block)];
    const int size = value_size[static_cast<std::size_t>(block)];
    const int i = storage_position[static_cast<std::size_t>(row)];
    const int j = storage_position[static_cast<std::size_t>(column)];
    return values[static_cast<std::size_t>(block)][
      (draws == 1 ? 0 : draw) +
      static_cast<R_xlen_t>(draws) * (i + static_cast<R_xlen_t>(size) * j)];
  }
};

// Read and validate the block-diagonal calling form.
SelNormCovarianceInput selnorm_mvn_block_covariance(SEXP covariance, int S, int K)
{
  SelNormCovarianceInput input;
  input.blocked = true;
  input.samples = S;
  input.outcomes = K;
  if (Rf_length(covariance) != 2) {
    Rf_error("'covariance' must pair block values with block indices.");
  }
  SEXP values = VECTOR_ELT(covariance, 0);
  SEXP blocks = VECTOR_ELT(covariance, 1);
  if (TYPEOF(values) != VECSXP || TYPEOF(blocks) != VECSXP ||
      Rf_length(values) != Rf_length(blocks) || Rf_length(blocks) < 1) {
    Rf_error("'covariance' must pair one value array per block.");
  }
  const int n_blocks = Rf_length(blocks);
  input.storage_block.assign(static_cast<std::size_t>(K), -1);
  input.storage_position.assign(static_cast<std::size_t>(K), -1);
  for (int block_index = 0; block_index < n_blocks; ++block_index) {
    SEXP block = VECTOR_ELT(blocks, block_index);
    SEXP value = VECTOR_ELT(values, block_index);
    if (TYPEOF(block) != INTSXP || Rf_length(block) < 1) {
      Rf_error("'covariance' contains an invalid block.");
    }
    if (TYPEOF(value) != REALSXP) {
      Rf_error("'covariance' block values must be numeric.");
    }
    const int n = Rf_length(block);
    SEXP value_dim = Rf_getAttrib(value, R_DimSymbol);
    if (TYPEOF(value_dim) != INTSXP || Rf_length(value_dim) != 3 ||
        (INTEGER(value_dim)[0] != 1 && INTEGER(value_dim)[0] != S) ||
        INTEGER(value_dim)[1] != n || INTEGER(value_dim)[2] != n) {
      Rf_error("'covariance' block values must be draw x row x row arrays.");
    }
    for (R_xlen_t i = 0; i < XLENGTH(value); ++i) {
      if (!std::isfinite(REAL(value)[i])) {
        Rf_error("'covariance' must contain finite values.");
      }
    }
    for (int j = 0; j < n; ++j) {
      const int index = INTEGER(block)[j];
      if (index < 1 || index > K ||
          input.storage_block[static_cast<std::size_t>(index - 1)] != -1) {
        Rf_error("'covariance' blocks must partition the observations.");
      }
      input.storage_block[static_cast<std::size_t>(index - 1)] = block_index;
      input.storage_position[static_cast<std::size_t>(index - 1)] = j;
    }
    input.values.push_back(REAL(value));
    input.value_draws.push_back(INTEGER(value_dim)[0]);
    input.value_size.push_back(n);
  }
  for (int k = 0; k < K; ++k) {
    if (input.storage_block[static_cast<std::size_t>(k)] == -1) {
      Rf_error("'covariance' blocks must partition the observations.");
    }
  }
  return input;
}

}

extern "C" SEXP RoBMA_selnorm_mnorm_step_rng_batch(
  SEXP means, SEXP covariance, SEXP sei, SEXP omega,
  SEXP z_lower, SEXP z_upper, SEXP sign, SEXP kernel_mode,
  SEXP dependency_blocks, SEXP max_attempts, SEXP vector_rule)
{
  ROBMA_NATIVE_BEGIN(means, covariance, sei, omega, z_lower, z_upper, sign, kernel_mode, dependency_blocks, max_attempts, vector_rule)
  check_real(means, "means");
  const bool blocked_covariance = TYPEOF(covariance) == VECSXP;
  if (!blocked_covariance) check_real(covariance, "covariance");
  check_real(sei, "sei");
  check_real(omega, "omega");
  check_real(z_lower, "z_lower");
  check_real(z_upper, "z_upper");
  check_integer(sign, "sign");
  check_integer(kernel_mode, "kernel_mode");
  check_integer(max_attempts, "max_attempts");

  const int S = matrix_nrow(means, "means");
  const int vector_length = validate_vector_rule(vector_rule, S);
  const int K = matrix_ncol(means, "means");
  const int B = matrix_ncol(omega, "omega");
  if (S < 1 || K < 1 || B < 1 || matrix_nrow(omega, "omega") != S) {
    Rf_error("Selected response inputs have invalid dimensions.");
  }
  SelNormCovarianceInput covariance_input;
  if (blocked_covariance) {
    covariance_input = selnorm_mvn_block_covariance(covariance, S, K);
  } else {
    SEXP covariance_dim = Rf_getAttrib(covariance, R_DimSymbol);
    if (TYPEOF(covariance_dim) != INTSXP || Rf_length(covariance_dim) != 3 ||
        INTEGER(covariance_dim)[0] != S ||
        INTEGER(covariance_dim)[1] != K ||
        INTEGER(covariance_dim)[2] != K) {
      Rf_error("'covariance' dimensions must match 'means'.");
    }
    covariance_input.dense = REAL(covariance);
    covariance_input.samples = S;
    covariance_input.outcomes = K;
  }
  if (Rf_length(sei) != K || Rf_length(z_lower) != B ||
      Rf_length(z_upper) != B) {
    Rf_error("Selected response vectors have invalid dimensions.");
  }
  if (Rf_length(sign) != 1 ||
      (INTEGER(sign)[0] != -1 && INTEGER(sign)[0] != 1)) {
    Rf_error("'sign' must be either -1 or 1.");
  }
  const int mode_length = Rf_length(kernel_mode);
  if (mode_length != 1 && mode_length != S) {
    Rf_error("'kernel_mode' must have length 1 or one value per posterior sample.");
  }
  if (Rf_length(max_attempts) != 1 || INTEGER(max_attempts)[0] < 1) {
    Rf_error("'max_attempts' must be one positive integer.");
  }
  if (TYPEOF(dependency_blocks) != VECSXP || Rf_length(dependency_blocks) < 1) {
    Rf_error("'dependency_blocks' must be a non-empty list.");
  }
  if (!selnorm_is_descending_step_partition(
        REAL(z_lower), REAL(z_upper), B)) {
    Rf_error("Selection bounds do not define a descending step partition.");
  }

  validate_omega_matrix(REAL(omega), S, B);
  std::vector<int> seen(static_cast<std::size_t>(K), 0);
  int maximum_block_size = 0;
  for (int block_index = 0;
       block_index < Rf_length(dependency_blocks); ++block_index) {
    SEXP block = VECTOR_ELT(dependency_blocks, block_index);
    if (TYPEOF(block) != INTSXP || Rf_length(block) < 1) {
      Rf_error("'dependency_blocks' contains an invalid block.");
    }
    maximum_block_size = std::max(maximum_block_size, Rf_length(block));
    for (int j = 0; j < Rf_length(block); ++j) {
      const int index = INTEGER(block)[j];
      if (index < 1 || index > K || seen[static_cast<std::size_t>(index - 1)] != 0) {
        Rf_error("'dependency_blocks' must partition the observations.");
      }
      seen[static_cast<std::size_t>(index - 1)] = block_index + 1;
    }
  }
  for (int k = 0; k < K; ++k) {
    if (seen[static_cast<std::size_t>(k)] == 0) {
      Rf_error("'dependency_blocks' must partition the observations.");
    }
    if (!std::isfinite(REAL(sei)[k]) || REAL(sei)[k] <= 0.0) {
      Rf_error("'sei' must contain finite positive values.");
    }
  }
  for (R_xlen_t i = 0; i < XLENGTH(means); ++i) {
    if (!std::isfinite(REAL(means)[i])) {
      Rf_error("'means' must contain finite values.");
    }
  }
  if (blocked_covariance) {
    // The block form carries no cross-block element at all, so the only thing
    // left to establish is that its own blocks do not straddle two dependency
    // blocks. Its values were checked finite when they were read.
    for (int k = 0; k < K; ++k) {
      const int storage = covariance_input.storage_block[static_cast<std::size_t>(k)];
      for (int j = 0; j < K; ++j) {
        if (covariance_input.storage_block[static_cast<std::size_t>(j)] == storage &&
            seen[j] != seen[k]) {
          Rf_error("'dependency_blocks' must include all observations with nonzero covariance.");
        }
      }
    }
  } else {
    for (int column = 0; column < K; ++column) {
      for (int row = 0; row < K; ++row) {
        const bool cross_block = seen[row] != seen[column];
        const R_xlen_t offset = static_cast<R_xlen_t>(S) *
          (row + static_cast<R_xlen_t>(K) * column);
        for (int s = 0; s < S; ++s) {
          const double value = REAL(covariance)[offset + s];
          if (!std::isfinite(value)) Rf_error("'covariance' must contain finite values.");
          if (cross_block && value != 0.0) {
            Rf_error("'dependency_blocks' must include all observations with nonzero covariance.");
          }
        }
      }
    }
  }
  for (int s = 0; s < S; ++s) {
    const int mode = scalar_or_row_int(
      INTEGER(kernel_mode), mode_length, s, "kernel_mode"
    );
    if (mode != SELKERNEL_NORMAL && mode != SELKERNEL_STEP) {
      Rf_error("Exact selected response simulation requires a step selection kernel.");
    }
  }

  SEXP draws = PROTECT(allocate_selnorm_matrix(REALSXP, S, K));
  std::fill(REAL(draws), REAL(draws) + static_cast<R_xlen_t>(S) * K,
            NA_REAL);
  const R_xlen_t block_cells = static_cast<R_xlen_t>(maximum_block_size) *
    maximum_block_size;
  const R_xlen_t block_work = static_cast<R_xlen_t>(3) * maximum_block_size - 1;
  if (block_cells > std::numeric_limits<int>::max() ||
      block_work > std::numeric_limits<int>::max()) {
    Rf_error("Selected response workspace exceeds the native integer indexing limit.");
  }
  std::vector<double> block_covariance(static_cast<std::size_t>(block_cells));
  std::vector<double> factor(
    static_cast<std::size_t>(block_cells)
  );
  std::vector<double> eigenvalues(static_cast<std::size_t>(maximum_block_size));
  const int work_length = static_cast<int>(std::max<R_xlen_t>(1, block_work));
  std::vector<double> work(static_cast<std::size_t>(work_length));
  std::vector<double> rank_one(static_cast<std::size_t>(maximum_block_size));
  std::vector<double> cholesky(
    static_cast<std::size_t>(block_cells)
  );
  std::vector<double> eigenvectors(
    static_cast<std::size_t>(block_cells)
  );
  std::vector<double> normal(static_cast<std::size_t>(maximum_block_size));
  std::vector<double> candidate(static_cast<std::size_t>(maximum_block_size));
  std::vector<double> log_weights(static_cast<std::size_t>(B));
  std::vector<double> pivot_log_mass(static_cast<std::size_t>(maximum_block_size) * B);
  std::vector<double> pivot_log_normalizer(static_cast<std::size_t>(maximum_block_size));
  std::vector<double> mixture_log_terms(static_cast<std::size_t>(maximum_block_size));

  int failure_code  = 0;
  int failure_size  = 0;

  std::vector<double> scalar_mass(B), scalar_lower(B), scalar_upper(B);
  SelNormKernelData diagonal_selection = {};
  diagonal_selection.n_bins = B;
  diagonal_selection.effect_sign = INTEGER(sign)[0];
  diagonal_selection.q = 1;
  diagonal_selection.z_lower = REAL(z_lower);
  diagonal_selection.z_upper = REAL(z_upper);
  diagonal_selection.trusted_step_partition = true;
  diagonal_selection.telescope_probabilities = true;

  GetRNGstate();
  for (int s = 0; s < S && failure_code == 0; ++s) {
    R_CheckUserInterrupt();
    const int mode = scalar_or_row_int(
      INTEGER(kernel_mode), mode_length, s, "kernel_mode"
    );
    double maximum_weight = 0.0;
    for (int b = 0; b < B; ++b) {
      maximum_weight = std::max(maximum_weight, REAL(omega)[s + S * b]);
    }
    if (mode == SELKERNEL_STEP && !(maximum_weight > 0.0)) {
      failure_code = 3;
      break;
    }
    const int rule = scalar_or_row_int(INTEGER(vector_rule), vector_length, s, "vector_rule");
    bool constant_weights = true;
    for (int b = 0; b < B; ++b) {
      log_weights[b] = mode == SELKERNEL_NORMAL ? 0.0 :
        std::log(REAL(omega)[s + S * b]) - std::log(maximum_weight);
      constant_weights = constant_weights && REAL(omega)[s + S * b] == maximum_weight;
    }

    for (int block_index = 0;
         block_index < Rf_length(dependency_blocks) && failure_code == 0;
         ++block_index) {
      SEXP block = VECTOR_ELT(dependency_blocks, block_index);
      const int n = Rf_length(block);
      block_covariance.resize(static_cast<std::size_t>(n * n));
      for (int column = 0; column < n; ++column) {
        const int source_column = INTEGER(block)[column] - 1;
        for (int row = 0; row < n; ++row) {
          const int source_row = INTEGER(block)[row] - 1;
          const double a = covariance_input.at(s, source_row, source_column);
          const double b = covariance_input.at(s, source_column, source_row);
          if (a != b) {
            failure_code  = 4;
            failure_size  = n;
            break;
          }
          block_covariance[static_cast<std::size_t>(row + n * column)] =
            a;
        }
        if (failure_code != 0) break;
      }
      if (failure_code != 0) break;
      bool independent_positive = mode == SELKERNEL_STEP && rule == SELVECTOR_PRODUCT;
      for (int column = 0; column < n && independent_positive; ++column) {
        for (int row = 0; row < n; ++row) {
          const double value = block_covariance[row + n * column];
          if (row == column ? !(value > 0.0) : value != 0.0) {
            independent_positive = false;
            break;
          }
        }
      }
      if (independent_positive) {
        // An exactly diagonal Gaussian product law consists of independent
        // scalar selected laws. It needs neither Holder nor factor rejection.
        for (int row = 0; row < n; ++row) {
          const int observation = INTEGER(block)[row] - 1;
          const double bin_uniform = unif_rand();
          const double interval_uniform = unif_rand();
          candidate[row] = cpp_selnorm_kernel_rng_workspace(
            REAL(means)[s + S * observation], std::sqrt(block_covariance[row + n * row]),
            REAL(sei)[observation], REAL(omega) + s, bin_uniform, interval_uniform,
            0.0, 0, SELKERNEL_STEP, diagonal_selection,
            scalar_mass.data(), scalar_lower.data(), scalar_upper.data(), S, false);
          if (!std::isfinite(candidate[row])) {
            failure_code = 6;
            failure_size = n;
            break;
          }
        }
        if (failure_code != 0) break;
        for (int row = 0; row < n; ++row) {
          REAL(draws)[s + S * (INTEGER(block)[row] - 1)] = candidate[row];
        }
        continue;
      }
      const bool deterministic = std::all_of(block_covariance.begin(),
        block_covariance.end(), [](double value) { return value == 0.0; });
      bool positive_definite = false;
      if (!deterministic && !selnorm_mvn_sampling_factor(
            block_covariance, n, factor.data(), eigenvalues.data(),
            work.data(), work_length, rank_one.data(), cholesky.data(),
            eigenvectors.data(), &positive_definite)) {
        failure_code  = 1;
        failure_size  = n;
        break;
      }

      // Holder's inequality bounds the product event by a mixture of n
      // powered marginal weights. Its rejection constant is GM(L_i), where
      // L_i=E[(w_i/max(w))^n], no larger than the old constant one.
      bool holder = positive_definite && n > 1 &&
        mode == SELKERNEL_STEP && rule == SELVECTOR_PRODUCT && !constant_weights;
      for (int row = 0; row < n && holder; ++row) {
        const int observation = INTEGER(block)[row] - 1;
        const double mean = REAL(means)[s + S * observation];
        const double sd = std::sqrt(block_covariance[row + n * row]);
        double total = -std::numeric_limits<double>::infinity();
        for (int bin = 0; bin < B; ++bin) {
          const double lower = REAL(sei)[observation] *
            (INTEGER(sign)[0] > 0 ? REAL(z_lower)[bin] : -REAL(z_upper)[bin]);
          const double upper = REAL(sei)[observation] *
            (INTEGER(sign)[0] > 0 ? REAL(z_upper)[bin] : -REAL(z_lower)[bin]);
          const double mass = n * log_weights[bin] +
            cpp_selnorm_normal_interval_log_prob(lower, upper, mean, sd);
          pivot_log_mass[row * B + bin] = mass;
          total = logspace_add(total, mass);
        }
        pivot_log_normalizer[row] = total;
        if (!std::isfinite(total)) holder = false;
      }

      bool accepted = false;
      for (int attempt = 0;
           attempt < (deterministic ? 1 : INTEGER(max_attempts)[0]) && !accepted; ++attempt) {
        if (holder && attempt == 128) {
          // The preceding Holder attempts have all completed. This optional
          // branch owns the remaining attempts without redrawing the context.
          int status = -2;
          try {
            std::vector<double> box_mean(n), box_se(n), box_omega(B);
            std::vector<double> box_covariance(static_cast<std::size_t>(n) * n);
            for (int row = 0; row < n; ++row) {
              const int observation = INTEGER(block)[row] - 1;
              box_mean[row] = REAL(means)[s + S * observation];
              box_se[row] = REAL(sei)[observation];
              for (int column = 0; column < n; ++column) {
                box_covariance[row + n * column] = block_covariance[
                  std::min(row, column) + n * std::max(row, column)];
              }
            }
            for (int bin = 0; bin < B; ++bin) box_omega[bin] = REAL(omega)[s + S * bin];
            status = cpp_selnorm_factor_box_rng(box_mean.data(), box_covariance.data(), n,
              box_se.data(), box_omega.data(), B, REAL(z_lower), REAL(z_upper), INTEGER(sign)[0],
              INTEGER(max_attempts)[0] - attempt, unif_rand, candidate.data());
          } catch (const std::bad_alloc &) {
            status = -3;
          } catch (const std::exception &) {
            status = -2;
          }
          if (status != -1) {
            accepted = status == 1;
            if (accepted) {
              for (int row = 0; row < n; ++row) {
                REAL(draws)[s + S * (INTEGER(block)[row] - 1)] = candidate[row];
              }
            } else {
              failure_code = status == 0 ? 2 : (status == -3 ? 7 : 6);
              failure_size = n;
            }
            break;
          }
        }
        if (!deterministic) {
          for (int row = 0; row < n; ++row) normal[row] = norm_rand();
        }
        for (int column = 0; column < n; ++column) {
          double value = REAL(means)[
            s + S * (INTEGER(block)[column] - 1)
          ];
          if (!deterministic) {
            const int active_rows = positive_definite ? column + 1 : n;
            for (int row = 0; row < active_rows; ++row) {
              value += normal[row] * factor[row + n * column];
            }
          }
          candidate[column] = value;
        }
        if (holder) {
          const int pivot = static_cast<int>(unif_rand() * n);
          const double log_uniform = std::log(unif_rand()) + pivot_log_normalizer[pivot];
          double cumulative = -std::numeric_limits<double>::infinity();
          int chosen_bin = -1;
          for (int bin = 0; bin < B; ++bin) {
            const double mass = pivot_log_mass[pivot * B + bin];
            if (!std::isfinite(mass)) continue;
            chosen_bin = bin;
            cumulative = logspace_add(cumulative, mass);
            if (log_uniform <= cumulative) break;
          }
          const int observation = INTEGER(block)[pivot] - 1;
          const double lower = REAL(sei)[observation] *
            (INTEGER(sign)[0] > 0 ? REAL(z_lower)[chosen_bin] : -REAL(z_upper)[chosen_bin]);
          const double upper = REAL(sei)[observation] *
            (INTEGER(sign)[0] > 0 ? REAL(z_upper)[chosen_bin] : -REAL(z_lower)[chosen_bin]);
          const double selected_pivot = cpp_selnorm_normal_interval_quantile(
            lower, upper, REAL(means)[s + S * observation],
            std::sqrt(block_covariance[pivot + n * pivot]), unif_rand());
          if (!std::isfinite(selected_pivot)) {
            failure_code = 6;
            failure_size = n;
            break;
          }
          const double displacement = selected_pivot - candidate[pivot];
          for (int row = 0; row < n; ++row) {
            // Match the authoritative triangle used by the existing U-Cholesky
            // of this transposed block (the original input's lower triangle).
            const double covariance_with_pivot = block_covariance[
              std::min(row, pivot) + n * std::max(row, pivot)];
            candidate[row] += covariance_with_pivot /
              block_covariance[pivot + n * pivot] * displacement;
            if (!std::isfinite(candidate[row])) {
              failure_code = 6;
              failure_size = n;
              break;
            }
          }
          if (failure_code != 0) break;
          // Keep the sampled marginal value, including its boundary bin.
          candidate[pivot] = selected_pivot;
        }

        accepted = mode == SELKERNEL_NORMAL;
        if (!accepted) {
          double log_acceptance = 0.0;
          int best_bin = B;
          bool valid_best = true;
          for (int row = 0; row < n; ++row) {
            const int observation = INTEGER(block)[row] - 1;
            if (rule != SELVECTOR_PRODUCT) {
              const double value = rule == SELVECTOR_BEST_TWO_SIDED ?
                std::fabs(candidate[row]) : INTEGER(sign)[0] * candidate[row];
              int bin = 0;
              while (bin < B && !(value >= REAL(sei)[observation] * REAL(z_lower)[bin])) ++bin;
              if (bin == B) { valid_best = false; break; }
              best_bin = std::min(best_bin, bin);
              continue;
            }
            const int bin = selnorm_mvn_step_bin(
              candidate[row], REAL(sei)[observation], INTEGER(sign)[0],
              REAL(z_lower), B
            );
            if (bin < 0 || (holder && !std::isfinite(log_weights[bin]))) {
              log_acceptance = -std::numeric_limits<double>::infinity();
              break;
            }
            log_acceptance += log_weights[bin];
            if (holder) mixture_log_terms[row] = n * log_weights[bin] - pivot_log_normalizer[row];
          }
          if (holder && std::isfinite(log_acceptance)) {
            const double maximum = *std::max_element(mixture_log_terms.begin(),
              mixture_log_terms.begin() + n);
            long double sum = 0.0L;
            long double sum_expm1 = 0.0L;
            for (int row = 0; row < n; ++row) {
              const long double centered = static_cast<long double>(mixture_log_terms[row]) - maximum;
              sum += centered;
              sum_expm1 += std::expm1(centered);
            }
            // mean(t)-log(mean(exp(t))) is stable after centering; Jensen's
            // inequality supplies the rejection bound without clamping.
            log_acceptance = static_cast<double>(sum / n - std::log1p(sum_expm1 / n));
          }
          if (rule != SELVECTOR_PRODUCT) {
            log_acceptance = valid_best ?
              std::log(REAL(omega)[s + S * best_bin]) - std::log(maximum_weight) :
              -std::numeric_limits<double>::infinity();
          }
          accepted = deterministic ? std::isfinite(log_acceptance) :
            std::log(unif_rand()) <= log_acceptance;
        }
        if (accepted) {
          for (int row = 0; row < n; ++row) {
            REAL(draws)[s + S * (INTEGER(block)[row] - 1)] = candidate[row];
          }
        }
      }
      if (!accepted && failure_code == 0) {
        failure_code  = deterministic ? 5 : 2;
        failure_size  = n;
      }
    }
  }
  PutRNGstate();
  if (failure_code == 7) {
    Rf_error("Selected response simulation could not allocate its proposal workspace.");
  }

  if (failure_code == 5) {
    Rf_error("Selected response simulation is unavailable because a fully retained outcome has zero acceptance probability. Use strictly positive selection weights or integrate an outcome-generating source.");
  }

  SEXP output = PROTECT(Rf_allocVector(VECSXP, 3));
  SEXP names  = PROTECT(Rf_allocVector(STRSXP, 3));
  SET_VECTOR_ELT(output, 0, draws);
  SET_VECTOR_ELT(output, 1, Rf_ScalarInteger(failure_code));
  SET_VECTOR_ELT(output, 2, Rf_ScalarInteger(failure_size));
  SET_STRING_ELT(names, 0, Rf_mkChar("draws"));
  SET_STRING_ELT(names, 1, Rf_mkChar("failure_code"));
  SET_STRING_ELT(names, 2, Rf_mkChar("failure_size"));
  Rf_setAttrib(output, R_NamesSymbol, names);

  UNPROTECT(3);
  return output;
  ROBMA_NATIVE_END
}

extern "C" SEXP RoBMA_selnorm_covariance_envelope_components(
    SEXP covariance_lower, SEXP selection_se, SEXP upper)
{
  ROBMA_NATIVE_BEGIN(covariance_lower, selection_se, upper)
  check_real(covariance_lower, "covariance_lower");
  check_real(selection_se, "selection_se");
  check_logical(upper, "upper");
  const int k = Rf_length(selection_se);
  if (k < 1 || k > 46340 ||
      XLENGTH(covariance_lower) != static_cast<R_xlen_t>(k) * (k + 1) / 2 ||
      XLENGTH(upper) != 1 || LOGICAL(upper)[0] == NA_LOGICAL) {
    Rf_error("Compact envelope dimensions or side are invalid.");
  }
  SEXP result = PROTECT(Rf_allocVector(VECSXP, 10));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 10));
  const char *labels[] = {"available", "reason", "residual_variance", "residual_sd",
    "loading", "covariance_residual", "groups", "type_index", "upper",
    "covariance_residual_radius"};
  for (int i = 0; i < 10; ++i) SET_STRING_ELT(names, i, Rf_mkChar(labels[i]));
  Rf_setAttrib(result, R_NamesSymbol, names);
  // The shared core is also what the native zplot controller calls.
  ZplotEnvelopeComponents components;
  std::string failure;
  try {
    zplot_covariance_envelope_components(REAL(covariance_lower), k, REAL(selection_se),
      LOGICAL(upper)[0], &components);
  } catch (const ZplotNativeFailure &error) {
    failure = error.what();
  }
  if (!failure.empty()) Rf_error("%s", failure.c_str());
  SET_VECTOR_ELT(result, 0, Rf_ScalarLogical(components.available));
  SET_VECTOR_ELT(result, 8, upper);
  if (!components.available) {
    SET_VECTOR_ELT(result, 1, Rf_mkString(
      "No admissible positive-residual covariance envelope is available."));
    UNPROTECT(2);
    return result;
  }
  const int rank = components.rank;
  SEXP sd = PROTECT(Rf_allocVector(REALSXP, k));
  SEXP types = PROTECT(Rf_allocVector(INTSXP, k));
  SEXP variance = PROTECT(Rf_allocVector(REALSXP, k));
  SEXP loading = PROTECT(allocate_selnorm_matrix(REALSXP, k, rank));
  SEXP residual = PROTECT(allocate_selnorm_matrix(REALSXP, k, k));
  SEXP radius = PROTECT(allocate_selnorm_matrix(REALSXP, k, k));
  std::copy(components.residual_sd.begin(), components.residual_sd.end(), REAL(sd));
  std::copy(components.type_index.begin(), components.type_index.end(), INTEGER(types));
  std::copy(components.residual_variance.begin(), components.residual_variance.end(), REAL(variance));
  std::copy(components.loading.begin(), components.loading.end(), REAL(loading));
  std::copy(components.covariance_residual.begin(), components.covariance_residual.end(), REAL(residual));
  std::copy(components.covariance_residual_radius.begin(), components.covariance_residual_radius.end(),
    REAL(radius));
  SET_VECTOR_ELT(result, 2, variance);
  SET_VECTOR_ELT(result, 3, sd);
  SET_VECTOR_ELT(result, 4, loading);
  SET_VECTOR_ELT(result, 5, residual);
  SET_VECTOR_ELT(result, 6, Rf_ScalarInteger(components.groups));
  SET_VECTOR_ELT(result, 7, types);
  SET_VECTOR_ELT(result, 9, radius);
  UNPROTECT(8);
  return result;
  ROBMA_NATIVE_END
}

extern "C" SEXP RoBMA_selnorm_context_star_zplot(
  SEXP means, SEXP covariance_lower, SEXP selection_se, SEXP omega,
  SEXP lower, SEXP upper, SEXP sign, SEXP telescope, SEXP log_normalizers,
  SEXP context_log_weights, SEXP nodes, SEXP log_weights, SEXP z, SEXP allowance)
{
  ROBMA_NATIVE_BEGIN(means, covariance_lower, selection_se, omega, lower, upper, sign, telescope, log_normalizers, context_log_weights, nodes, log_weights, z, allowance)
  check_real(means, "means"); check_real(covariance_lower, "covariance_lower");
  check_real(selection_se, "selection_se"); check_real(omega, "omega");
  check_real(lower, "lower"); check_real(upper, "upper"); check_integer(sign, "sign");
  check_logical(telescope, "telescope");
  if (log_normalizers != R_NilValue) check_real(log_normalizers, "log_normalizers");
  check_real(context_log_weights, "context_log_weights"); check_real(nodes, "nodes");
  check_real(log_weights, "log_weights"); check_real(z, "z"); check_real(allowance, "allowance");
  const int contexts = matrix_nrow(means, "means");
  const int k = matrix_ncol(means, "means");
  const int bins = Rf_length(omega), order = Rf_length(nodes), size = Rf_length(z);
  if (contexts < 1 || k < 1 || bins < 1 || order < 1 || size < 1 ||
      XLENGTH(covariance_lower) != static_cast<R_xlen_t>(k) * (k + 1) / 2 ||
      Rf_length(selection_se) != k || Rf_length(lower) != bins || Rf_length(upper) != bins ||
      Rf_length(sign) != 1 || (INTEGER(sign)[0] != -1 && INTEGER(sign)[0] != 1) ||
      Rf_length(telescope) != 1 || LOGICAL(telescope)[0] == NA_LOGICAL ||
      (log_normalizers != R_NilValue && Rf_length(log_normalizers) != contexts) ||
      Rf_length(context_log_weights) != contexts ||
      Rf_length(log_weights) != order || Rf_length(allowance) != 1) {
    Rf_error("Deterministic star projection dimensions or controls are invalid.");
  }
  // The value checks and the computation are shared with the native zplot
  // controller (selnorm/zplot-context.cc), which calls the same core.
  ZplotStarCall call;
  call.means = REAL(means);
  call.contexts = contexts;
  call.k = k;
  call.covariance_lower = REAL(covariance_lower);
  call.selection_se = REAL(selection_se);
  call.omega = REAL(omega);
  call.bins = bins;
  call.lower = REAL(lower);
  call.upper = REAL(upper);
  call.effect_sign = INTEGER(sign)[0];
  call.telescope = LOGICAL(telescope)[0];
  call.log_normalizers = log_normalizers == R_NilValue ? nullptr : REAL(log_normalizers);
  call.context_log_weights = REAL(context_log_weights);
  call.nodes = REAL(nodes);
  call.log_weights = REAL(log_weights);
  call.order = order;
  call.z = REAL(z);
  call.size = size;
  call.allowance = REAL(allowance)[0];
  std::string failure;
  try {
    zplot_star_validate(call);
  } catch (const ZplotNativeFailure &error) {
    failure = error.what();
  }
  if (!failure.empty()) Rf_error("%s", failure.c_str());
  SEXP cdf_policy = Rf_getAttrib(nodes, Rf_install("bounded_cdf"));
  bool bounded_cdf = false;
  if (cdf_policy != R_NilValue) {
    if (TYPEOF(cdf_policy) != LGLSXP || Rf_length(cdf_policy) != 1 ||
        LOGICAL(cdf_policy)[0] == NA_LOGICAL) {
      Rf_error("'bounded_cdf' must be one nonmissing logical value.");
    }
    bounded_cdf = LOGICAL(cdf_policy)[0] == TRUE;
  }
  // Internal test switch: lean = FALSE keeps the original log-scale path.
  SEXP lean_policy = Rf_getAttrib(nodes, Rf_install("lean"));
  if (lean_policy != R_NilValue) {
    if (TYPEOF(lean_policy) != LGLSXP || Rf_length(lean_policy) != 1 ||
        LOGICAL(lean_policy)[0] == NA_LOGICAL) {
      Rf_error("'lean' must be one nonmissing logical value.");
    }
    call.lean = LOGICAL(lean_policy)[0] == TRUE;
  }
  // Internal test switch: a node cache from RoBMA_selnorm_star_node_cache,
  // as the native controller keeps one per draw.
  SEXP node_cache = Rf_getAttrib(nodes, Rf_install("node_cache"));
  if (node_cache != R_NilValue) {
    if (TYPEOF(node_cache) != EXTPTRSXP || R_ExternalPtrTag(node_cache) != Rf_install("RoBMA_star_node_cache") ||
        R_ExternalPtrAddr(node_cache) == nullptr) {
      Rf_error("'node_cache' must be a star node cache.");
    }
    call.node_cache = static_cast<SelNormStarNodeCache *>(R_ExternalPtrAddr(node_cache));
  }
  // Optional R-owned raw-rule storage. Copy bare numeric key values so node
  // attributes cannot retain the cache recursively or mutate its identity.
  SEXP input_cache = Rf_getAttrib(nodes, Rf_install("context_rule_cache"));
  SEXP cache_budget = Rf_getAttrib(nodes, Rf_install("context_rule_cache_budget"));
  SEXP output_cache = R_NilValue;
  int cache_protect = 0;
  const double *cached_rules = nullptr;
  double *saved_rules = nullptr;
  if (input_cache != R_NilValue || cache_budget != R_NilValue) {
    double budget = 0.0;
    if (cache_budget != R_NilValue) {
      if (TYPEOF(cache_budget) != REALSXP || XLENGTH(cache_budget) != 1 ||
          !std::isfinite(REAL(cache_budget)[0]) || REAL(cache_budget)[0] < 0) {
        Rf_error("Context rule cache budget must be finite and nonnegative.");
      }
      budget = std::min(REAL(cache_budget)[0], 128.0 * 1024 * 1024);
    }
    SEXP inputs[] = {means, covariance_lower, selection_se, omega, lower, upper,
      context_log_weights, nodes, log_weights};
    double key_count = 8;
    for (SEXP input : inputs) key_count += XLENGTH(input);
    const double count = static_cast<double>(contexts) *
      (1.0 + static_cast<double>(k) * order * (static_cast<double>(order) + 1.0));
    // Include conservative structural overhead before copying even the key.
    // An exhausted budget without a candidate uses the original workspace.
    const bool can_store = (count + key_count) * sizeof(double) + 1024 <= budget;
    std::vector<double> key;
    if (input_cache != R_NilValue || can_store) {
      // Version two includes bounded far tails; older primitive caches miss.
      key = {2.0, static_cast<double>(contexts), static_cast<double>(k),
        static_cast<double>(bins), static_cast<double>(order), static_cast<double>(INTEGER(sign)[0]),
        static_cast<double>(LOGICAL(telescope)[0]), static_cast<double>(bounded_cdf)};
      key.reserve(static_cast<std::size_t>(key_count));
      for (SEXP input : inputs) key.insert(key.end(), REAL(input), REAL(input) + XLENGTH(input));
    }
    if (input_cache != R_NilValue) {
      if (TYPEOF(input_cache) != VECSXP || XLENGTH(input_cache) != 2 ||
          TYPEOF(VECTOR_ELT(input_cache, 0)) != REALSXP ||
          TYPEOF(VECTOR_ELT(input_cache, 1)) != REALSXP) {
        Rf_error("Context rule cache must contain numeric key and payload vectors.");
      }
      SEXP old_key = VECTOR_ELT(input_cache, 0), values = VECTOR_ELT(input_cache, 1);
      // A valid cache from another shape is simply a miss. Only a matching
      // key permits interpretation of its payload in the current layout.
      if (XLENGTH(old_key) == static_cast<R_xlen_t>(key.size()) &&
          std::memcmp(REAL(old_key), key.data(), key.size() * sizeof(double)) == 0) {
        if (static_cast<double>(XLENGTH(values)) != count) {
          Rf_error("Context rule cache payload is invalid.");
        }
        // A zero raw row probability has log -Inf. Keep it rather than
        // rescaling or dropping that component; every complete raw A is finite.
        for (R_xlen_t index = 0; index < XLENGTH(values); ++index) {
          if (std::isnan(REAL(values)[index]) || REAL(values)[index] == R_PosInf)
            Rf_error("Context rule cache payload is invalid.");
        }
        const R_xlen_t stride = XLENGTH(values) / contexts;
        for (int context = 0; context < contexts; ++context) {
          if (!std::isfinite(REAL(values)[context * stride]))
            Rf_error("Context rule cache raw normalizers are invalid.");
        }
        cached_rules = REAL(values);
        output_cache = input_cache;
      }
    }
    // The extra 1024 bytes cover list/vector headers and returned attributes;
    // the R owner also checks actual object.size before retaining the entry.
    if (cached_rules == nullptr && can_store) {
      SEXP key_values = PROTECT(Rf_allocVector(REALSXP, key.size())); ++cache_protect;
      SEXP values = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(count))); ++cache_protect;
      output_cache = PROTECT(Rf_allocVector(VECSXP, 2)); ++cache_protect;
      std::copy(key.begin(), key.end(), REAL(key_values));
      std::fill_n(REAL(values), static_cast<std::size_t>(count), 0.0);
      SET_VECTOR_ELT(output_cache, 0, key_values);
      SET_VECTOR_ELT(output_cache, 1, values);
      saved_rules = REAL(values);
    }
  }
  call.bounded_cdf = bounded_cdf;
  call.cached_rules = cached_rules;
  call.saved_rules = saved_rules;
  ZplotStarResult value;
  try {
    zplot_star_evaluate(call, zplot_star_threads(call), &value);
  } catch (const ZplotNativeFailure &error) {
    failure = error.what();
  }
  if (!failure.empty()) Rf_error("%s", failure.c_str());
  const bool available = value.available;
  SEXP result = PROTECT(Rf_allocVector(VECSXP, 6));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 6));
  SEXP density = PROTECT(Rf_allocVector(REALSXP, size));
  SEXP compact = PROTECT(Rf_allocVector(REALSXP, contexts));
  SEXP cdf_factor = PROTECT(Rf_allocVector(REALSXP, contexts));
  SEXP cdf_mass = PROTECT(Rf_allocVector(REALSXP, contexts));
  SEXP cdf_numerator = PROTECT(Rf_allocVector(REALSXP, contexts));
  std::copy(value.density.begin(), value.density.end(), REAL(density));
  std::copy(value.compact_log_normalizers.begin(), value.compact_log_normalizers.end(), REAL(compact));
  std::copy(value.cdf_factor_log_error.begin(), value.cdf_factor_log_error.end(), REAL(cdf_factor));
  std::copy(value.cdf_log_error.begin(), value.cdf_log_error.end(), REAL(cdf_mass));
  std::copy(value.cdf_numerator_log_error.begin(), value.cdf_numerator_log_error.end(), REAL(cdf_numerator));
  const char *labels[] = {"available", "density", "mass", "compression_error", "mixture_components", "compact_log_normalizers"};
  for (int i = 0; i < 6; ++i) SET_STRING_ELT(names, i, Rf_mkChar(labels[i]));
  Rf_setAttrib(result, R_NamesSymbol, names);
  SET_VECTOR_ELT(result, 0, Rf_ScalarLogical(available));
  if (available) SET_VECTOR_ELT(result, 1, density);
  SET_VECTOR_ELT(result, 2, Rf_ScalarReal(value.mass));
  SEXP compression = PROTECT(Rf_ScalarReal(value.compression_error));
  SEXP omission = PROTECT(Rf_ScalarReal(value.omitted_mass_error));
  Rf_setAttrib(compression, Rf_install("omitted_mass_error"), omission);
  SET_VECTOR_ELT(result, 3, compression);
  SET_VECTOR_ELT(result, 4, Rf_ScalarReal(value.components));
  SET_VECTOR_ELT(result, 5, compact);
  // These describe this rule's own raw-A and numerator primitives only.
  // Supplied-denominator uncertainty belongs to the R controller. Attributes
  // remain available for complete mass-only tables with available == FALSE.
  Rf_setAttrib(compact, Rf_install("cdf_factor_log_error"), cdf_factor);
  Rf_setAttrib(compact, Rf_install("cdf_log_error"), cdf_mass);
  Rf_setAttrib(compact, Rf_install("cdf_numerator_log_error"), cdf_numerator);
  SEXP lean_status = PROTECT(Rf_ScalarInteger(value.lean_status));
  Rf_setAttrib(result, Rf_install("lean_status"), lean_status);
  // Private diagnostic: each row's evaluator on the double path (0 no
  // components or another path, 1 linear plan, 2 original row evaluator).
  SEXP lean_rows = PROTECT(Rf_allocVector(INTSXP, static_cast<R_xlen_t>(value.lean_rows.size())));
  std::copy(value.lean_rows.begin(), value.lean_rows.end(), INTEGER(lean_rows));
  Rf_setAttrib(result, Rf_install("lean_rows"), lean_rows);
  UNPROTECT(2);
  if (available && output_cache != R_NilValue) {
    Rf_setAttrib(result, Rf_install("context_rule_cache"), output_cache);
    SEXP hit = PROTECT(Rf_ScalarLogical(cached_rules != nullptr));
    Rf_setAttrib(result, Rf_install("context_rule_cache_hit"), hit);
    UNPROTECT(1);
  }
  UNPROTECT(9 + cache_protect);
  return result;
  ROBMA_NATIVE_END
}

// .zplot_context_projection() for every posterior draw of one block, in one
// call (see selnorm/zplot-context.h). R checks the arguments that do not depend
// on the draw and replays each draw's status in draw order: an error message,
// NULL (the caller's full-event fallback) or the projected density with the
// diagnostics the R controller returns.
extern "C" SEXP RoBMA_zplot_context_projection_batch(
  SEXP z, SEXP sei, SEXP means, SEXP covariance, SEXP context_factor, SEXP omega,
  SEXP selection, SEXP tolerance, SEXP absolute_tolerance, SEXP rules, SEXP point_means)
{
  ROBMA_NATIVE_BEGIN(z, sei, means, covariance, context_factor, omega, selection, tolerance,
    absolute_tolerance, rules, point_means)
  check_real(z, "z");
  check_real(sei, "sei");
  check_real(means, "means");
  check_real(covariance, "covariance");
  check_real(context_factor, "context_factor");
  check_real(omega, "omega");
  check_real(tolerance, "tolerance");
  const int S = matrix_nrow(means, "means");
  const int k = matrix_ncol(means, "means");
  const int size = Rf_length(z);
  const int bins = matrix_ncol(omega, "omega");
  if (S < 1 || k < 1 || size < 1 || bins < 1 || Rf_length(sei) != k ||
      matrix_nrow(omega, "omega") != S ||
      XLENGTH(covariance) != static_cast<R_xlen_t>(k) * k * S ||
      XLENGTH(context_factor) % (static_cast<R_xlen_t>(k) * S) != 0 ||
      XLENGTH(context_factor) == 0 || Rf_length(tolerance) != 1) {
    Rf_error("Batched zplot context projection inputs are invalid.");
  }
  const int factor_rows = static_cast<int>(XLENGTH(context_factor) / (static_cast<R_xlen_t>(k) * S));
  if (absolute_tolerance != R_NilValue) {
    check_real(absolute_tolerance, "absolute_tolerance");
    if (Rf_length(absolute_tolerance) != 1) Rf_error("Batched zplot context projection inputs are invalid.");
  }
  int point_rows = 0;
  if (point_means != R_NilValue) {
    check_real(point_means, "point_means");
    point_rows = matrix_nrow(point_means, "point_means");
    if (S != 1 || matrix_ncol(point_means, "point_means") != k || point_rows < 1) {
      Rf_error("Batched zplot context projection inputs are invalid.");
    }
  }
  // selection: list(z_lower, z_upper, sign, telescope_probabilities,
  // rule_z_lower, rule_sign) from BayesTools::selection_native_static_args()
  // and the selection context.
  if (TYPEOF(selection) != VECSXP || Rf_length(selection) != 6) {
    Rf_error("Batched zplot context projection selection inputs are invalid.");
  }
  SEXP z_lower = VECTOR_ELT(selection, 0), z_upper = VECTOR_ELT(selection, 1);
  SEXP sign = VECTOR_ELT(selection, 2), telescope = VECTOR_ELT(selection, 3);
  SEXP rule_z_lower = VECTOR_ELT(selection, 4), rule_sign = VECTOR_ELT(selection, 5);
  check_real(z_lower, "z_lower");
  check_real(z_upper, "z_upper");
  check_integer(sign, "sign");
  check_logical(telescope, "telescope_probabilities");
  check_real(rule_z_lower, "rule_z_lower");
  check_real(rule_sign, "rule_sign");
  if (Rf_length(z_lower) != bins || Rf_length(z_upper) != bins || Rf_length(sign) != 1 ||
      (INTEGER(sign)[0] != -1 && INTEGER(sign)[0] != 1) || Rf_length(telescope) != 1 ||
      LOGICAL(telescope)[0] == NA_LOGICAL || Rf_length(rule_sign) != 1) {
    Rf_error("Batched zplot context projection selection inputs are invalid.");
  }
  // rules: list(context_orders, inner_orders, list(list(order, nodes,
  // log_weights, nodes_only), ...)) covering every order of both ladders.
  if (TYPEOF(rules) != VECSXP || Rf_length(rules) != 3) Rf_error("Batched zplot quadrature rules are invalid.");
  SEXP context_orders = VECTOR_ELT(rules, 0), inner_orders = VECTOR_ELT(rules, 1);
  SEXP tables = VECTOR_ELT(rules, 2);
  check_integer(context_orders, "context_orders");
  check_integer(inner_orders, "inner_orders");
  if (Rf_length(context_orders) < 2 || Rf_length(inner_orders) < 3 || TYPEOF(tables) != VECSXP) {
    Rf_error("Batched zplot quadrature rules are invalid.");
  }
  std::vector<ZplotGaussHermiteRule> quadrature(Rf_length(tables));
  for (int index = 0; index < Rf_length(tables); ++index) {
    SEXP rule = VECTOR_ELT(tables, index);
    if (TYPEOF(rule) != VECSXP || Rf_length(rule) != 4) Rf_error("Batched zplot quadrature rules are invalid.");
    SEXP order = VECTOR_ELT(rule, 0), nodes = VECTOR_ELT(rule, 1);
    SEXP log_weights = VECTOR_ELT(rule, 2), nodes_only = VECTOR_ELT(rule, 3);
    check_integer(order, "order");
    check_real(nodes, "nodes");
    check_real(log_weights, "log_weights");
    check_real(nodes_only, "nodes_only");
    if (Rf_length(order) != 1 || Rf_length(nodes) != INTEGER(order)[0] ||
        Rf_length(log_weights) != INTEGER(order)[0] || Rf_length(nodes_only) != INTEGER(order)[0]) {
      Rf_error("Batched zplot quadrature rules are invalid.");
    }
    quadrature[index].order = INTEGER(order)[0];
    quadrature[index].nodes.assign(REAL(nodes), REAL(nodes) + Rf_length(nodes));
    quadrature[index].log_weights.assign(REAL(log_weights), REAL(log_weights) + Rf_length(log_weights));
    quadrature[index].nodes_only.assign(REAL(nodes_only), REAL(nodes_only) + Rf_length(nodes_only));
  }
  ZplotProjectionSetup setup;
  setup.z = REAL(z);
  setup.size = size;
  setup.sei = REAL(sei);
  setup.k = k;
  setup.z_lower = REAL(z_lower);
  setup.z_upper = REAL(z_upper);
  setup.bins = bins;
  setup.effect_sign = INTEGER(sign)[0];
  setup.telescope = LOGICAL(telescope)[0];
  setup.rule_z_lower = REAL(rule_z_lower);
  setup.rule_z_lower_length = Rf_length(rule_z_lower);
  setup.rule_sign = REAL(rule_sign)[0];
  setup.tolerance = REAL(tolerance)[0];
  setup.has_absolute_tolerance = absolute_tolerance != R_NilValue;
  setup.absolute_tolerance = setup.has_absolute_tolerance ? REAL(absolute_tolerance)[0] : 0.0;
  setup.rules = &quadrature;
  setup.context_orders.assign(INTEGER(context_orders), INTEGER(context_orders) + Rf_length(context_orders));
  setup.inner_orders.assign(INTEGER(inner_orders), INTEGER(inner_orders) + Rf_length(inner_orders));
  for (int order : setup.context_orders) {
    bool found = false;
    for (const ZplotGaussHermiteRule &rule : quadrature) found = found || rule.order == order;
    if (!found) Rf_error("Batched zplot quadrature rules are invalid.");
  }
  for (int order : setup.inner_orders) {
    bool found = false;
    for (const ZplotGaussHermiteRule &rule : quadrature) found = found || rule.order == order;
    if (!found) Rf_error("Batched zplot quadrature rules are invalid.");
  }
  // Draw-major copies: each worker reads its own contiguous inputs.
  const std::size_t K = static_cast<std::size_t>(k);
  std::vector<double> draw_means(K * S), draw_omega(static_cast<std::size_t>(bins) * S);
  for (int s = 0; s < S; ++s) {
    for (std::size_t j = 0; j < K; ++j) draw_means[K * s + j] = REAL(means)[s + static_cast<std::size_t>(S) * j];
    for (int b = 0; b < bins; ++b) {
      draw_omega[static_cast<std::size_t>(bins) * s + b] = REAL(omega)[s + static_cast<std::size_t>(S) * b];
    }
  }
  const double *covariance_p = REAL(covariance);
  const double *factor_p = REAL(context_factor);
  const double *point_p = point_means == R_NilValue ? nullptr : REAL(point_means);
  std::vector<ZplotProjectionDraw> draws(S);
  for (int s = 0; s < S; ++s) {
    draws[s].mean = draw_means.data() + K * s;
    draws[s].covariance = covariance_p + K * K * s;
    draws[s].context_factor = factor_p + static_cast<std::size_t>(factor_rows) * K * s;
    draws[s].factor_rows = factor_rows;
    draws[s].point_means = point_p;
    draws[s].point_rows = point_rows;
    draws[s].omega = draw_omega.data() + static_cast<std::size_t>(bins) * s;
  }
  // A draw runs a handful of star kernel calls, each about contexts x k x
  // order^2 node probabilities; draws are uneven (some climb the ladder), so
  // a region holds sixteen of them per thread to balance the dynamic schedule
  // while the main thread still checks for interrupts between regions.
  const RobmaRowSchedule schedule = robma_row_schedule(S, 2.0e4 * k);
  const int chunk_rows = schedule.threads > 1 ? static_cast<int>(std::min<long long>(S,
    std::max(16LL * schedule.threads, static_cast<long long>(schedule.chunk_rows)))) : 0;
  std::vector<ZplotProjectionOutcome> outcomes;
  zplot_context_projection_batch(setup, draws, schedule.threads, chunk_rows, &outcomes);

  const char *labels[] = {"status", "message", "uniform", "density", "relative_error", "mass_error",
    "mass_omission_error", "integration_error", "quadrature", "bounded_cdf", "trace"};
  SEXP result = PROTECT(Rf_allocVector(VECSXP, 11));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 11));
  for (int i = 0; i < 11; ++i) SET_STRING_ELT(names, i, Rf_mkChar(labels[i]));
  SEXP traces = PROTECT(Rf_allocVector(VECSXP, S));
  for (int s = 0; s < S; ++s) {
    const std::vector<int> &steps = outcomes[s].trace;
    SEXP steps_r = Rf_allocVector(INTSXP, static_cast<R_xlen_t>(steps.size()));
    SET_VECTOR_ELT(traces, s, steps_r);
    std::copy(steps.begin(), steps.end(), INTEGER(steps_r));
  }
  SET_VECTOR_ELT(result, 10, traces);
  Rf_setAttrib(result, R_NamesSymbol, names);
  SEXP status = PROTECT(Rf_allocVector(INTSXP, S));
  SEXP message = PROTECT(Rf_allocVector(STRSXP, S));
  SEXP uniform = PROTECT(Rf_allocVector(LGLSXP, S));
  SEXP density = PROTECT(allocate_selnorm_matrix(REALSXP, S, size));
  SEXP relative_error = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP mass_error = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP mass_omission_error = PROTECT(Rf_allocVector(REALSXP, S));
  SEXP integration_error = PROTECT(allocate_selnorm_matrix(REALSXP, S, 8));
  SEXP orders = PROTECT(allocate_selnorm_matrix(INTSXP, S, 3));
  SEXP bounded_cdf = PROTECT(Rf_allocVector(LGLSXP, S));
  for (int s = 0; s < S; ++s) {
    const ZplotProjectionOutcome &outcome = outcomes[s];
    INTEGER(status)[s] = outcome.status;
    SET_STRING_ELT(message, s, outcome.status == ZplotProjectionOutcome::failed ?
      Rf_mkChar(outcome.message.c_str()) : NA_STRING);
    LOGICAL(uniform)[s] = outcome.uniform;
    const bool accepted = outcome.status == ZplotProjectionOutcome::accepted;
    for (int point = 0; point < size; ++point) {
      REAL(density)[s + static_cast<std::size_t>(S) * point] = accepted ? outcome.density[point] : NA_REAL;
    }
    REAL(relative_error)[s] = accepted ? outcome.relative_error : NA_REAL;
    REAL(mass_error)[s] = accepted ? outcome.mass_error : NA_REAL;
    REAL(mass_omission_error)[s] = accepted ? outcome.mass_omission_error : NA_REAL;
    for (int column = 0; column < 8; ++column) {
      REAL(integration_error)[s + static_cast<std::size_t>(S) * column] =
        accepted ? outcome.integration_error[column] : NA_REAL;
    }
    for (int column = 0; column < 3; ++column) {
      INTEGER(orders)[s + static_cast<std::size_t>(S) * column] =
        accepted ? outcome.quadrature[column] : NA_INTEGER;
    }
    LOGICAL(bounded_cdf)[s] = accepted ? outcome.bounded_cdf : NA_LOGICAL;
  }
  SET_VECTOR_ELT(result, 0, status);
  SET_VECTOR_ELT(result, 1, message);
  SET_VECTOR_ELT(result, 2, uniform);
  SET_VECTOR_ELT(result, 3, density);
  SET_VECTOR_ELT(result, 4, relative_error);
  SET_VECTOR_ELT(result, 5, mass_error);
  SET_VECTOR_ELT(result, 6, mass_omission_error);
  SET_VECTOR_ELT(result, 7, integration_error);
  SET_VECTOR_ELT(result, 8, orders);
  SET_VECTOR_ELT(result, 9, bounded_cdf);
  UNPROTECT(13);
  return result;
  ROBMA_NATIVE_END
}
