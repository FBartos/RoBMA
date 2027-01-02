test_that("drmunisel matches exact univariate selected-normal likelihood for independent, clustered, and weighted models", {
  set.seed(42)
  n <- 32L
  df <- data.frame(y = rnorm(n, 0.2, 0.3), se = runif(n, 0.1, 0.25),
                   cl = rep(seq_len(8L), each = 4L))
  fit_ind <- RoBMA(yi = y, sei = se, data = df, measure = "SMD",
                   chains = 2, sample = 300, burnin = 150, adapt = 150, seed = 1,
                   silent = TRUE, convergence_checks = NULL)
  expect_true(grepl("drmunisel", fit_ind$analysis$model$program))
  expect_true("RoBMA" %in% fit_ind$analysis$model$modules)
  fit_ext <- update(fit_ind, sample_extend = 100, silent = TRUE, convergence_checks = NULL)
  expect_equal(nrow(fit_ext$analysis$draws), nrow(fit_ind$analysis$draws) + 200L)

  # Clustered contiguous and interleaved + weighted + exempt
  fit_cl <- RoBMA(yi = y, sei = se, cluster = cl, data = df[sample(n), ], measure = "SMD",
                  chains = 1, sample = 200, burnin = 100, adapt = 100, seed = 2,
                  silent = TRUE, convergence_checks = NULL)
  expect_true(grepl("drmunisel", fit_cl$analysis$model$program))
  ll_cl <- .joint_log_lik(fit_cl$analysis, fit_cl$analysis$draws[1:5, , drop = FALSE])
  expect_true(all(is.finite(ll_cl)))

  fit_w <- RoBMA(yi = y, sei = se, weight = rep(c(0.5, 1), n / 2L),
                 bias_exempt = c(rep(TRUE, 4L), rep(FALSE, n - 4L)),
                 data = df, measure = "SMD",
                 chains = 1, sample = 200, burnin = 100, adapt = 100, seed = 3,
                 silent = TRUE, convergence_checks = NULL)
  expect_true(grepl("drmunisel", fit_w$analysis$model$program))
  ll_w <- .joint_log_lik(fit_w$analysis, fit_w$analysis$draws[1:5, , drop = FALSE])
  expect_true(all(is.finite(ll_w)))
})

test_that("partitioned retained selection (rmchol/rmapply) and CorrectedSlice innovations work cleanly", {
  set.seed(11)
  n_st <- 12L
  df <- data.frame(
    study = factor(rep(seq_len(n_st), each = 2L)),
    arm = factor(rep(c("a", "b"), n_st)),
    y = rnorm(2L * n_st, 0.2, 0.3),
    se = runif(2L * n_st, 0.12, 0.25)
  )
  fit_cs <- bselmodel.mv(yi = y, sei = se, random = ~ cs(arm | study), data = df[sample(nrow(df)), ],
                         measure = "SMD", steps = c(0.05),
                         chains = 1, sample = 100, burnin = 50, adapt = 100, seed = 1,
                         silent = TRUE, convergence_checks = NULL)
  expect_true(grepl("rmchol", fit_cs$analysis$model$program))
  expect_true(grepl("rmapply", fit_cs$analysis$model$program))
  ll <- .joint_log_lik(fit_cs$analysis, fit_cs$analysis$draws[1:5, , drop = FALSE])
  expect_true(all(is.finite(ll)))

  # Correlated V CCI assigns CorrectedSlice to retained innovations
  V <- matrix(0, nrow(df), nrow(df))
  for (s in seq_len(n_st)) {
    r <- (2L * s - 1L):(2L * s)
    V[r, r] <- 0.5 * tcrossprod(df$se[r])
    diag(V[r, r]) <- df$se[r]^2
  }
  df$es <- factor(seq_len(nrow(df)))
  fit_cci <- bselmodel.mv(yi = y, V = V, random = list(~ 1 | es, ~ 1 | study), data = df,
                          measure = "SMD", steps = c(0.05),
                          selection = BayesTools::selection_model(estimate_random_effects = "condition",
                                                                  other_random_effects = "condition",
                                                                  known_sampling_variance = "integrate"),
                          only_priors = TRUE, silent = TRUE)
  methods <- vapply(fit_cci$analysis$sampler_plan, `[[`, "", "method")
  expect_gt(sum(methods == "CorrectedSlice"), 20L)
})

test_that("covariance kernels with the same coefficient are merged", {
  levels <- 5L
  df <- data.frame(study = factor(rep(1:3, each = levels)), arm = factor(rep(letters[1:levels], 3)),
                   y = seq(-.2, .5, length.out = 3L * levels), se = .2)
  graph <- function(random, k = nrow(df)) {
    fit <- bselmodel.mv(yi = y, sei = se, random = random, data = df[seq_len(k), ], measure = "SMD",
                        steps = .05, only_priors = TRUE, silent = TRUE)
    list(analysis = fit$analysis, graph = .selection_graph(fit$analysis))
  }
  cs <- graph(~ cs(arm | study))
  selection <- cs$analysis$selection
  kernels <- selection$coef_factor[[1L]]$C_basis
  weight <- c("1" = 1, "0.4" = .4)
  same <- match(selection$expressions, unique(selection$expressions))
  expect_length(kernels, levels * (levels + 1L) / 2L)
  expect_equal(max(same), 2L)

  # The merged kernels give the covariance of all separate kernels.
  merged <- array(cs$graph$data$contextCK1, c(levels, levels, 2L))
  separate <- Reduce("+", Map(`*`, kernels, weight[same]))
  expect_equal(weight[[1L]] * merged[, , 1L] + weight[[2L]] * merged[, , 2L], separate, tolerance = 1e-15)

  # Coefficients that differ keep their own kernels.
  un <- graph(~ un(arm | study))
  expect_length(un$graph$data$contextCK1, levels^2 * levels * (levels + 1L) / 2L)
})

test_that("exchangeable coefficients that a group does not observe need no innovations", {
  df <- data.frame(study = factor(c(1, 1, 2, 2, 3, 3, 3, 3)), arm = factor(c("a", "b", "c", "e", "b", "d", "e", "e"), letters[1:5]),
                   y = seq(-.2, .5, length.out = 8L), se = .2)
  plan <- function(random, studies = diag(3), ...) {
    analysis <- bselmodel.mv(yi = y, sei = se, random = random, data = df, measure = "SMD", steps = .05,
                             only_priors = TRUE, silent = TRUE, ...)$analysis
    s <- analysis$selection
    local <- s$coef_factor[[1L]]
    weight <- seq(1, .4, length.out = length(unique(s$expressions)))[match(s$expressions, unique(s$expressions))]
    total <- function(kernels) Reduce("+", Map(`*`, kernels, weight))
    expect_equal(tcrossprod(local$Z %*% total(local$C_basis), local$Z) * studies[local$index, local$index],
                 total(s$kernels), tolerance = 1e-14, ignore_attr = TRUE)
    c(local$p, length(analysis$latent$indices$context1))
  }
  # The third study observes three of the five arms
  expect_equal(plan(~ cs(arm | study)), c(3, 9))
  # Arms with their own standard deviations or an order keep their places
  expect_equal(plan(~ hcs(arm | study)), c(5, 15))
  expect_equal(plan(~ un(arm | study)), c(5, 15))
  # Correlated studies share the coefficients of each arm
  R <- .3 + .7 * diag(3)
  dimnames(R) <- list(1:3, 1:3)
  expect_equal(plan(~ cs(arm | study), R, R = list(study = R))[1L], 5)
})

test_that("drmmv_eig2, drmmv_grouped, and rmblockchol/drmmvchol match exact multivariate normal targets", {
  set.seed(5)
  sizes <- c(4L, 5L, 3L, 4L)
  study <- factor(rep(seq_along(sizes), sizes))
  es <- factor(seq_len(sum(sizes)))
  n <- length(es)
  se <- runif(n, 0.1, 0.25)
  V <- matrix(0, n, n)
  idx <- 0L
  for (sz in sizes) {
    r <- (idx + 1L):(idx + sz)
    V[r, r] <- 0.6 * tcrossprod(se[r])
    diag(V[r, r]) <- se[r]^2
    idx <- idx + sz
  }
  df <- data.frame(y = rnorm(n, 0.2, 0.3), se = se, study = study, es = es,
                   x = rnorm(n), arm = factor(rep(c("a", "b"), length.out = n)))

  # drmmv_eig2 + kBlockEig2 on BMA.mv + fixed-V bPET.mv
  f_bma <- BMA.mv(yi = y, V = V, random = list(~ 1 | es, ~ 1 | study), data = df, measure = "SMD",
                  chains = 1, sample = 300, burnin = 150, adapt = 150, seed = 1,
                  silent = TRUE, convergence_checks = NULL)
  expect_true(grepl("drmmv_eig2", f_bma$analysis$model$program))
  expect_true(all(is.finite(.joint_log_lik(f_bma$analysis, f_bma$analysis$draws[1:5, , drop = FALSE]))))

  f_pet <- bPET.mv(yi = y, V = V, data = df, measure = "SMD",
                   chains = 1, sample = 300, burnin = 150, adapt = 150, seed = 1,
                   silent = TRUE, convergence_checks = NULL)
  expect_true(grepl("drmmv_eig2", f_pet$analysis$model$program))

  # rmblockchol + drmmvchol + kBlockDynamicChol on scale=~x + us(arm|study)
  f_sc <- BMA.mv(yi = y, V = V, mods = ~ x, scale = ~ x, random = ~ 1 | study/es, data = df, measure = "SMD",
                 chains = 1, sample = 300, burnin = 150, adapt = 150, seed = 1,
                 silent = TRUE, convergence_checks = NULL)
  expect_true(grepl("drmmvchol", f_sc$analysis$model$program))
  expect_true(all(is.finite(.joint_log_lik(f_sc$analysis, f_sc$analysis$draws[1:5, , drop = FALSE]))))

  f_us <- brma.mv(yi = y, V = V, random = ~ us(arm | study), data = df, measure = "SMD",
                  chains = 1, sample = 300, burnin = 150, adapt = 150, seed = 1,
                  silent = TRUE, convergence_checks = NULL)
  expect_true(grepl("drmmvchol", f_us$analysis$model$program))

  # drmmv_grouped on crossed + phylogenetic R, verifying exact JAGS log-posterior vs dense R .joint_log_lik!
  species <- factor(c(1:5, sample(1:5, n - 5L, replace = TRUE)))
  A <- stats::cov2cor(crossprod(matrix(rnorm(25), 5, 5)) + diag(5))
  dimnames(A) <- list(levels(species), levels(species))
  df_p <- data.frame(y = df$y, vi = se^2, study = study, es = es, species = species, phylo = species)
  f_grp <- brma.mv(yi = y, vi = vi,
                   random = list(~ 1 | study, ~ 1 | es, ~ 1 | species, ~ 1 | phylo),
                   R = list(phylo = A), data = df_p, measure = "SMD",
                   chains = 1, sample = 300, burnin = 150, adapt = 150, seed = 1,
                   silent = TRUE, convergence_checks = NULL)
  expect_true(grepl("drmmv_grouped", f_grp$analysis$model$program))
  expect_true(all(is.finite(.joint_log_lik(f_grp$analysis, f_grp$analysis$draws[1:5, , drop = FALSE]))))
})

test_that("native JAGS likelihoods match independent dense R references and respect structural cache and signed kernels", {
  dll_dir <- dirname(getLoadedDLLs()[["RoBMA"]][["path"]])
  if (!("RoBMA" %in% rjags::list.modules())) {
    rjags::load.module("RoBMA", path = dll_dir, quiet = TRUE)
  }
  eval_jags <- function(code, dat) {
    jm <- rjags::jags.model(textConnection(paste0("model{", code, "}")),
                            data = dat, n.adapt = 0, quiet = TRUE)
    as.numeric(rjags::coda.samples(jm, "l", 1, progress.bar = "none")[[1L]][1L])
  }
  mv_ref <- function(y, M) {
    -0.5 * (length(y) * log(2 * pi) + as.numeric(determinant(M, logarithm = TRUE)$modulus) +
              sum(y * solve(M, y)))
  }

  y <- c(0.6, 0.4, 0.7, 0.5)
  z <- c(1, 2, 1, 2)
  s <- c(1, 1, 2, 2)
  v <- c(0.1, 0.13, 0.17, 0.12)
  m0 <- numeric(4)
  A_mat <- outer(s, s, "==") * 1
  B_mat <- outer(z, z, "==") * 1

  # 1. drmmv_grouped: consecutive opposite-sign R with identical eigenvalues (cache identity!)
  for (r in c(0.8, -0.8)) {
    R <- matrix(c(1, r, r, 1), 2L, dimnames = list(1:2, 1:2))
    df_r <- data.frame(y = y, vi = 0.1, study = factor(z), species = factor(s))
    a_r <- brma.mv(yi = y, vi = vi, random = list(~ 1 | study, ~ 1 | species),
                   R = list(species = R), data = df_r, measure = "SMD", only_priors = TRUE)$analysis
    p <- a_r$model$data
    native <- eval_jags("l <- logdensity.rmmv_grouped(y[],m[],v[],z[],s[],U[],lam[],0,.1,0,.4)",
                        list(y = y, m = m0, v = p$grpV1, z = p$grpZ1, s = p$grpS1,
                             U = p$grpUR1, lam = p$grpLamR1))
    ref <- mv_ref(y, diag(0.1, 4) + 0.1 * B_mat + 0.4 * R[s, s])
    expect_equal(native, ref, tolerance = 1e-11)
  }

  # 2. drmmv_grouped: all 16 zero/positive weight patterns on PD and singular R
  for (r in c(0.6, 1)) {
    R <- matrix(c(1, r, r, 1), 2L)
    e <- eigen(R, symmetric = TRUE)
    grid_w <- expand.grid(w0 = c(0, 0.3), w1 = c(0, 0.3), w2 = c(0, 0.3), w3 = c(0, 0.3))
    for (ri in seq_len(nrow(grid_w))) {
      wv <- as.numeric(grid_w[ri, ])
      native <- eval_jags("l <- logdensity.rmmv_grouped(y[],m[],v[],z[],s[],U[],lam[],w[1],w[2],w[3],w[4])",
                          list(y = y, m = m0, v = v, z = z, s = s,
                               U = as.numeric(e$vectors), lam = pmax(e$values, 0), w = wv))
      ref <- mv_ref(y, diag(v + wv[1L]) + wv[2L] * B_mat + wv[3L] * A_mat + wv[4L] * R[s, s])
      expect_equal(native, ref, tolerance = 1e-11)
    }
  }

  # Group counts around the 4 x 4 tiles, with weights in a sequence that reuses the
  # stored inverse (same share of w[3], another total) and that replaces it
  weights <- rbind(c(0.1, 0.2, 0.1, 0.3), c(0.1, 0.2, 0.3, 0.9), c(0.2, 0, 0.3, 0.9), c(0.1, 0.2, 0.3, 0.1),
                   c(0.1, 0.2, 0, 0.4), c(0.1, 0.2, 0.4, 0), c(0.1, 0.2, 0.1, 0.3))
  for (G in c(1L, 2L, 3L, 4L, 5L, 8L, 30L)) {
    s_g <- rep(seq_len(G), 2L)
    z_g <- rep(seq_len(G), each = 2L)
    y_g <- sin(seq_along(s_g))
    v_g <- 0.1 + 0.05 * cos(seq_along(s_g))
    R_g <- exp(-abs(outer(seq_len(G), seq_len(G), "-")) / 3)
    e_g <- eigen(R_g, symmetric = TRUE)
    native <- vapply(seq_len(nrow(weights)), function(i) {
      eval_jags("l <- logdensity.rmmv_grouped(y[],m[],v[],z[],s[],U[],lam[],w[1],w[2],w[3],w[4])",
                list(y = y_g, m = 0 * y_g, v = v_g, z = z_g, s = s_g,
                     U = as.numeric(e_g$vectors), lam = e_g$values, w = weights[i, ]))
    }, numeric(1))
    ref <- apply(weights, 1L, function(w) {
      mv_ref(y_g, diag(v_g + w[1L]) + w[2L] * outer(z_g, z_g, "==") + w[3L] * outer(s_g, s_g, "==") +
               w[4L] * R_g[s_g, s_g])
    })
    expect_lt(max(abs(native - ref)), 1e-10)
  }

  # 3. drmmv_eig2 & rmblockchol/drmmvchol & rmchol/rmapply exact density agreement
  V <- diag(v) + tcrossprod(c(0.1, 0.15, -0.1, 0.12))
  eV <- eigen(V, symmetric = TRUE)
  for (aa in c(0, 0.2)) for (bb in c(0, 0.1)) {
    native <- eval_jags("l <- logdensity.rmmv_eig2(y[],m[],U[],lam[],u[],a,b)",
                        list(y = y, m = m0, U = as.numeric(eV$vectors), lam = eV$values,
                             u = colSums(eV$vectors), a = aa, b = bb))
    expect_equal(native, mv_ref(y, V + diag(aa, 4) + bb), tolerance = 1e-11)
  }
  h_sd <- (1:4) / 10
  k_sd <- rev(h_sd)
  native_ch <- eval_jags("L[1:10] <- rmblockchol(v[], w[], K[], sd[]) l <- logdensity.rmmvchol(y[],m[],L[])",
                         list(y = y, m = m0, v = as.numeric(V), w = c(0.4, 0.6),
                              K = c(as.numeric(A_mat), as.numeric(B_mat)), sd = c(h_sd, k_sd)))
  expect_equal(native_ch, mv_ref(y, V + 0.4 * A_mat * tcrossprod(h_sd) + 0.6 * B_mat * tcrossprod(k_sd)),
               tolerance = 1e-11)
  native_rm <- eval_jags("L[1:10] <- rmchol(w[],K[]) u[1:4] <- rmapply(L[],y[]) l <- sum(u[])",
                         list(y = y, w = c(0.4, 0.6), K = c(as.numeric(A_mat), as.numeric(diag(4)))))
  expect_equal(native_rm, sum(t(chol(0.4 * A_mat + 0.6 * diag(4))) %*% y), tolerance = 1e-11)

  # 4. drmunisel: exact agreement with R reference including underflow, exempt, all-ones, power
  native_u <- eval_jags("l <- logdensity.rmunisel(y[],loc[],prec[],se[],cut[],w[],reg[],elig[],pw[])",
                        list(y = c(0.2, 0.1), loc = c(-4, 1), prec = c(100, 100), se = c(0.1, 0.1),
                             cut = 1.96, w = c(1, 0), reg = 1:2, elig = c(1, 1), pw = c(1, 0)))
  expect_equal(native_u, stats::dnorm(0.2, -4, 0.1, log = TRUE) - stats::pnorm(-41.96, log.p = TRUE),
               tolerance = 1e-10)

  # Logarithms are taken of products over rows: many rows whose products leave
  # the range of doubles, very unlikely selection, and powers other than one
  k <- 300L
  set.seed(6)
  z_u <- rep(c(-20, -1, 0, 1), length.out = k)
  y_z <- z_u + rnorm(k)
  w_u <- c(1, 0.3, 0.05)
  cut_u <- c(1.96, 0)
  reg_u <- 1 + (y_z < cut_u[1L]) + (y_z < cut_u[2L])
  tail_u <- cbind(stats::pnorm(cut_u[1L] - z_u, lower.tail = FALSE), stats::pnorm(cut_u[2L] - z_u, lower.tail = FALSE))
  mass_u <- w_u[1L] * tail_u[, 1L] + w_u[2L] * (tail_u[, 2L] - tail_u[, 1L]) + w_u[3L] * (1 - tail_u[, 2L])
  for (scale in c(0.01, 1, 100)) for (power in list(rep(1, k), rep(c(1, 0, 0.5, 2), length.out = k))) {
    se_u <- rep(scale, k)
    row_u <- stats::dnorm(y_z, z_u, log = TRUE) - log(scale) + log(w_u[reg_u]) - log(mass_u)
    native_k <- eval_jags("l <- logdensity.rmunisel(y[],loc[],prec[],se[],cut[],w[],reg[],elig[],pw[])",
                          list(y = scale * y_z, loc = scale * z_u, prec = 1 / se_u^2, se = se_u, cut = cut_u, w = w_u,
                               reg = reg_u, elig = rep(1, k), pw = power))
    expect_equal(native_k, sum(power * row_u), tolerance = 1e-12)
  }

  # 5. Signed random-slope and compound-symmetry models stay on general covariance route
  d_us <- data.frame(y = c(y, 0.4, 0.5, 0.3, 0.2), vi = 0.1,
                     study = factor(rep(z, 2L)), g = factor(rep(1:4, each = 2L)),
                     x = rep(c(-1, 1), each = 4L))
  f_us <- brma.mv(yi = y, vi = vi, random = list(~ 1 | study, ~ us(1 + x | g)), data = d_us,
                  measure = "SMD", standardize_continuous_predictors = FALSE,
                  chains = 1, sample = 200, burnin = 50, adapt = 200, seed = 12,
                  silent = TRUE, convergence_checks = NULL)
  expect_false(grepl("drmmv_grouped", f_us$analysis$model$program))
  expect_true(grepl("drmmvchol", f_us$analysis$model$program))
  expect_lt(min(f_us$analysis$draws[, "block2_correlation"]), 0)

  d_cs <- data.frame(study = factor(rep(1:4, each = 2L)), arm = factor(rep(c("a", "b"), 4L)),
                     y = c(0.1, -0.2, 0.3, -0.1, 0.2, -0.3, 0.0, 0.1), vi = 0.05)
  f_cs <- brma.mv(yi = y, vi = vi, random = ~ cs(arm | study), data = d_cs, measure = "SMD",
                  chains = 1, sample = 200, burnin = 50, adapt = 100, seed = 7,
                  silent = TRUE, convergence_checks = NULL)
  expect_false(grepl("drmmv_eig2", f_cs$analysis$model$program))
  expect_lt(min(f_cs$analysis$draws[, f_cs$analysis$mv$structure$cor_id]), 0)

  # 6. Prediction with changed newdata geometry rebuilds retained selection blocks
  set.seed(11)
  d_sel <- data.frame(study = factor(rep(1:4, each = 2L)), arm = factor(rep(c("a", "b"), 4L)),
                      y = rnorm(8, 0.2, 0.3), se = 0.15)
  fit_sel <- bselmodel.mv(yi = y, sei = se, random = ~ cs(arm | study), data = d_sel,
                          measure = "SMD", steps = 0.05,
                          chains = 1, sample = 80, burnin = 40, adapt = 80, seed = 1,
                          silent = TRUE, convergence_checks = NULL)
  for (n_new in c(4L, 8L, 10L)) {
    nd <- d_sel[rep(1:8, length.out = n_new), ]
    nd$study <- factor(rep(seq_len(n_new / 2L), each = 2L))
    pr <- predict(fit_sel, type = "response", newdata = nd, V_new = diag(0.15^2, n_new),
                  bias_adjusted = FALSE, conditioning_depth = "marginal", quiet = TRUE)
    expect_identical(dim(pr), c(80L, n_new))
  }
  nd10 <- d_sel[rep(1:8, length.out = 10L), ]
  nd10$study <- factor(rep(1:5, each = 2L))
  est10 <- as.matrix(predict(fit_sel, type = "estimate", newdata = nd10,
                             V_new = diag(0.15^2, 10L), bias_adjusted = FALSE, quiet = TRUE,
                             conditioning_depth = "marginal"))
  sds10 <- apply(est10 - fit_sel$analysis$draws[, "mu_intercept"], 2L, stats::sd)
  expect_true(all(sds10 > 0.1))
})

test_that("rmblockcov, rank-1 drmselected, cache snapshots, and symmetry rejection are exact", {
  dll_dir <- dirname(getLoadedDLLs()[["RoBMA"]][["path"]])
  if (!("RoBMA" %in% rjags::list.modules())) {
    rjags::load.module("RoBMA", path = dll_dir, quiet = TRUE)
  }
  eval_jags_vec <- function(code, dat, var = "M") {
    jm <- rjags::jags.model(textConnection(paste0("model{", code, "}")),
                            data = dat, n.adapt = 0, quiet = TRUE)
    as.numeric(rjags::coda.samples(jm, var, 1, progress.bar = "none")[[1L]][1L, ])
  }

  # 1. rmblockcov exact agreement for scalar tau, per-row sd, and per-kernel component sd
  m <- 3L
  V <- matrix(c(0.04, 0.015, 0.01, 0.015, 0.05, 0.012, 0.01, 0.012, 0.06), m, m)
  K1 <- diag(m)
  K2 <- matrix(c(1, 0.5, 0.5, 0.5, 1, 0.5, 0.5, 0.5, 1), m, m)
  M_sc <- eval_jags_vec("M[1:9] <- rmblockcov(v[], w[], K[], tau)",
                        list(v = as.numeric(V), w = c(0.4, 0.6), K = c(as.numeric(K1), as.numeric(K2)), tau = 0.3))
  expect_equal(matrix(M_sc, m, m), V + 0.09 * (0.4 * K1 + 0.6 * K2), tolerance = 1e-13)
  sd_row <- c(0.2, 0.3, 0.4)
  M_rw <- eval_jags_vec("M[1:9] <- rmblockcov(v[], w[], K[], sd[])",
                        list(v = as.numeric(V), w = c(0.4, 0.6), K = c(as.numeric(K1), as.numeric(K2)), sd = sd_row))
  expect_equal(matrix(M_rw, m, m), V + (0.4 * K1 + 0.6 * K2) * tcrossprod(sd_row), tolerance = 1e-13)
  sd_comp <- c(0.2, 0.3, 0.4, 0.5, 0.25, 0.15)
  M_cp <- eval_jags_vec("M[1:9] <- rmblockcov(v[], w[], K[], sd[])",
                        list(v = as.numeric(V), w = c(0.4, 0.6), K = c(as.numeric(K1), as.numeric(K2)), sd = sd_comp))
  expect_equal(matrix(M_cp, m, m),
               V + 0.4 * K1 * tcrossprod(sd_comp[1:3]) + 0.6 * K2 * tcrossprod(sd_comp[4:6]),
               tolerance = 1e-13)

  # 2. Rank-1 drmselected exact agreement vs independent 1D quadrature (2-bin & 4-bin non-monotone)
  se <- c(0.18, 0.22, 0.25, 0.16)
  y <- c(0.42, 0.10, -0.05, 0.35)
  mu <- c(0.15, 0.12, 0.18, 0.14)
  load <- sqrt(0.6) * se
  sd_res <- sqrt(0.4 * se^2 + 0.15^2)
  cov_r1 <- diag(sd_res^2) + tcrossprod(load)
  cuts <- c(1.96, 1.28, 0.0)
  weights <- c(1.0, 0.4, 0.7, 0.2)
  # Non-monotone 4-bin selection normalizer by independent 1D numerical integration
  norm_ref <- stats::integrate(function(z) {
    vapply(z, function(zi) {
      pr <- 1.0
      for (i in seq_along(se)) {
        m_i <- mu[i] + load[i] * zi
        p1 <- stats::pnorm((m_i - cuts[1L] * se[i]) / sd_res[i])
        p2 <- stats::pnorm((m_i - cuts[2L] * se[i]) / sd_res[i]) - p1
        p3 <- stats::pnorm((m_i - cuts[3L] * se[i]) / sd_res[i]) - p1 - p2
        p4 <- 1.0 - p1 - p2 - p3
        pr <- pr * (weights[1L] * p1 + weights[2L] * p2 + weights[3L] * p3 + weights[4L] * p4)
      }
      stats::dnorm(zi) * pr
    }, numeric(1))
  }, -10, 10, rel.tol = 1e-10)$value
  args_r1 <- list(mu, as.numeric(cov_r1), se, cuts, weights, c(1, 2, 3, 4), c(1, 2, 4, 1),
                  c(1, 0, 512, 8192, 8, 0.005, 1), c(0, 0, 0))
  old_cache <- RoBMA.get_option("selection.cache_max_bytes")
  on.exit(RoBMA.options(selection.cache_max_bytes = old_cache), add = TRUE)
  RoBMA.options(selection.cache_max_bytes = 65536)
  selection_cache_info(clear = TRUE)
  log_norm_r1 <- .selection_native(y, args_r1, normalizer = TRUE)
  expect_equal(log_norm_r1, log(norm_ref), tolerance = 1e-6)
  # Exact full logpdf matches MVN + log observed weight - log normalizer
  log_mvn <- -0.5 * (length(y) * log(2 * pi) + as.numeric(determinant(cov_r1, logarithm = TRUE)$modulus) +
                     sum((y - mu) * solve(cov_r1, y - mu)))
  log_obs <- sum(log(weights[c(1, 2, 4, 1)]))
  expect_equal(.selection_native(y, args_r1, normalizer = FALSE), log_mvn + log_obs - log(norm_ref),
               tolerance = 1e-6)
  # Snapshot/restore round-trip on rank-1 keys
  snap <- .Call(C_rm_selection_snapshot, NULL)
  expect_gt(length(snap), 0L)
  selection_cache_info(clear = TRUE)
  .Call(C_rm_selection_snapshot, snap)
  expect_equal(selection_cache_info(component = "exact")$entries, 1)
  expect_identical(.selection_native(y, args_r1, normalizer = TRUE), log_norm_r1)
  expect_equal(selection_cache_info(component = "exact")$hits, 1)

  # Asymmetric covariance bypasses rank-1 shortcut (falls through to dense Gaussian check)
  cov_nonpd <- cov_r1
  cov_nonpd[2L, 1L] <- 10
  args_nonpd <- args_r1
  args_nonpd[[2L]] <- as.numeric(cov_nonpd)
  expect_error(.selection_native(y, args_nonpd, normalizer = FALSE), class = "RoBMA_selection_integration_error")
})

test_that("multi-level drmunisel, compact group_factor (SPD & singular PSD R), EllipticalSlice, and cluster-block LocationBlock work cleanly", {
  set.seed(19)
  # 1. 3-level diagonal-V selection model routes to drmunisel partitioned by finest pure-membership cluster
  n3 <- 24L
  d3 <- data.frame(
    yi = rnorm(n3, 0.25, 0.35),
    vi = runif(n3, 0.02, 0.06),
    lab = factor(rep(1:3, each = 8L)),
    study = factor(rep(1:6, each = 4L)),
    es = factor(seq_len(n3))
  )
  f3 <- suppressWarnings(bselmodel.mv(yi = yi, V = vi, random = list(~ 1 | lab, ~ 1 | study, ~ 1 | es),
                     data = d3, measure = "SMD", steps = 0.05,
                     chains = 1L, adapt = 40L, burnin = 20L, sample = 40L, seed = 1L,
                     silent = TRUE, convergence_checks = NULL))
  expect_true(grepl("drmunisel", f3$analysis$model$program))
  expect_false(grepl("drmselected", f3$analysis$model$program))
  expect_true(all(is.finite(.joint_log_lik(f3$analysis, f3$analysis$draws[1:5, , drop = FALSE]))))

  # 2. Compact group_factor on SPD R with G = 16 attaches RoBMA::EllipticalSlice and supports newdata predict()
  G <- 16L
  N <- 32L
  sp <- factor(paste0("sp", rep(seq_len(G), each = 2L)))
  R_spd <- outer(seq_len(G), seq_len(G), function(i, j) 0.7^abs(i - j))
  dimnames(R_spd) <- list(levels(sp), levels(sp))
  d_phy <- data.frame(yi = rnorm(N, 0.2, 0.3), vi = runif(N, 0.02, 0.06),
                      sp = sp, es = factor(seq_len(N)))
  f_phy <- suppressWarnings(bselmodel.mv(yi = yi, V = vi, random = list(~ 1 | es, ~ 1 | sp), R = list(sp = R_spd),
                        data = d_phy, measure = "SMD", steps = 0.05,
                        chains = 1L, adapt = 40L, burnin = 20L, sample = 40L, seed = 2L,
                        silent = TRUE, convergence_checks = NULL))
  expect_true("RoBMA::EllipticalSlice" %in% names(f_phy$analysis$fit$execution$samplers))
  expect_false(is.null(f_phy$analysis$selection$group_factor[[2L]]))
  expect_equal(f_phy$analysis$selection$group_factor[[2L]]$G, G)
  expect_true(all(is.finite(.joint_log_lik(f_phy$analysis, f_phy$analysis$draws[1:5, , drop = FALSE]))))
  pr_phy <- predict(f_phy, type = "response", newdata = d_phy[1:10, ], V_new = diag(d_phy$vi[1:10]),
                    bias_adjusted = FALSE, quiet = TRUE)
  expect_identical(dim(as.matrix(pr_phy)), c(40L, 10L))
  expect_true(all(is.finite(as.matrix(pr_phy))))

  # 3. Rank-deficient (singular) PSD R uses unpivoted PSD Cholesky cleanly without row permutation
  R_sing <- matrix(c(1, 1, 0.5, 0.5,
                     1, 1, 0.5, 0.5,
                     0.5, 0.5, 1, 0.2,
                     0.5, 0.5, 0.2, 1), 4L, 4L)
  sp4 <- factor(paste0("g", rep(1:4, each = 2L)))
  dimnames(R_sing) <- list(levels(sp4), levels(sp4))
  d_sing <- data.frame(yi = rnorm(8, 0.2, 0.3), vi = rep(0.04, 8), sp = sp4, es = factor(1:8))
  f_sing <- suppressWarnings(bselmodel.mv(yi = yi, V = vi, random = list(~ 1 | es, ~ 1 | sp), R = list(sp = R_sing),
                         data = d_sing, measure = "SMD", steps = 0.05,
                         chains = 1L, adapt = 30L, burnin = 20L, sample = 30L, seed = 3L,
                         silent = TRUE, convergence_checks = NULL))
  gf_sing <- f_sing$analysis$selection$group_factor[[2L]]
  expect_false(is.null(gf_sing))
  expect_equal(tcrossprod(gf_sing$L), unname(R_sing), tolerance = 1e-11)
  expect_true(all(is.finite(.joint_log_lik(f_sing$analysis, f_sing$analysis$draws[1:5, , drop = FALSE]))))

  # 4. Correlated-V RoBMA.mv activates LocationBlock with WorkingChartKind::kClusterBlockCov (kind == 9L)
  n_st <- 6L
  st <- factor(rep(seq_len(n_st), each = 3L))
  es_id <- factor(seq_len(3L * n_st))
  se_v <- runif(3L * n_st, 0.14, 0.24)
  V_blk <- matrix(0, 3L * n_st, 3L * n_st)
  for (s in seq_len(n_st)) {
    r <- (3L * s - 2L):(3L * s)
    V_blk[r, r] <- 0.6 * tcrossprod(se_v[r])
    diag(V_blk[r, r]) <- se_v[r]^2
  }
  d_blk <- data.frame(yi = rnorm(3L * n_st, 0.2, 0.35), study = st, esid = es_id)
  f_blk <- suppressWarnings(RoBMA.mv(yi = yi, V = V_blk, random = ~ 1 | study / esid, data = d_blk, measure = "SMD",
                    chains = 1L, adapt = 40L, burnin = 20L, sample = 40L, seed = 4L,
                    silent = TRUE, autofit = FALSE, convergence_checks = NULL))
  expect_true("RoBMA::LocationBlock" %in% names(f_blk$analysis$fit$execution$samplers))
  expect_true(grepl("rmblockcov", f_blk$analysis$model$program))
  g1 <- f_blk$analysis$model$sampler_plan_spec$groups[[1L]]
  expect_true(g1$scale_share_mode %in% c(1L, 2L))
  kinds <- unlist(lapply(g1$entries, function(e) if (!is.null(e$working)) e$working$kind))
  expect_true(9L %in% kinds)
  expect_true(all(is.finite(as.matrix(f_blk$analysis$draws))))
})

test_that("Workstream B Round 1 regressions: scale-equivariant PSD/diagonal, Hermite tolerance, singular V, symmetry, extreme tails, rmblockcov, and diagnostics", {
  pt <- function(x) prior("point", list(x))

  # P1.1: Scale-equivariant compact PSD factorization under Rscale = "none"
  A <- matrix(c(1, 1, 0.5, 0.5,
                1, 1, 0.5, 0.5,
                0.5, 0.5, 1, 0.2,
                0.5, 0.5, 0.2, 1), 4L, 4L)
  g_fac <- factor(paste0("g", rep(1:4, each = 2L)))
  dimnames(A) <- list(levels(g_fac), levels(g_fac))
  d_psd <- data.frame(y = c(0.2, -0.1, 0.3, 0.1, 0.0, 0.2, -0.2, 0.1) * 1e-6,
                      se = rep(1.5e-6, 8L), g = g_fac)
  fit_p1 <- suppressWarnings(bselmodel.mv(
    yi = y, sei = se, data = d_psd, random = ~ 1 | g, R = list(g = A), Rscale = "none",
    measure = "GEN", prior_effect = pt(0), prior_heterogeneity = pt(3e-6),
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5))),
    effect_direction = "positive", chains = 1L, adapt = 0L, burnin = 5L, sample = 4L,
    seed = 1L, silent = TRUE, convergence_checks = NULL))
  fit_p2 <- suppressWarnings(bselmodel.mv(
    yi = y, sei = se, data = d_psd, random = ~ 1 | g, R = list(g = 1e-12 * A), Rscale = "none",
    measure = "GEN", prior_effect = pt(0), prior_heterogeneity = pt(3),
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5))),
    effect_direction = "positive", chains = 1L, adapt = 0L, burnin = 5L, sample = 4L,
    seed = 1L, silent = TRUE, convergence_checks = NULL))
  expect_equal(tcrossprod(fit_p2$analysis$selection$group_factor[[1L]]$L), 1e-12 * unname(A), tolerance = 1e-12)
  t1 <- BayesTools::bt_jags_target(fit_p1$analysis$fit)
  t2 <- BayesTools::bt_jags_target(fit_p2$analysis$fit)
  x1 <- fit_p1$analysis$draws[1L, unique(c(names(fit_p1$analysis$model$priors), names(fit_p1$analysis$model$auxiliary))), drop = FALSE]
  x2 <- fit_p2$analysis$draws[1L, unique(c(names(fit_p2$analysis$model$priors), names(fit_p2$analysis$model$auxiliary))), drop = FALSE]
  aux_cols <- names(fit_p1$analysis$model$auxiliary)
  expect_length(aux_cols, 4L)
  x1[, aux_cols] <- c(1, 0, 0, 0)
  x2[, aux_cols] <- c(1, 0, 0, 0)
  expect_equal(as.numeric(t2(x2)), as.numeric(t1(x1)), tolerance = 1e-10)
  expect_equal(as.numeric(.joint_log_lik(fit_p2$analysis, fit_p2$analysis$draws)),
               as.numeric(t2(fit_p2$analysis$draws[, colnames(x2), drop = FALSE])), tolerance = 1e-10)

  # P1.2: Scale-equivariant integrated diagonal fast path does not collapse distinct small variances
  obs_f <- factor(paste0("o", 1:8))
  R_diag <- diag(c(1, 2, 4, 8, 1, 2, 4, 8))
  dimnames(R_diag) <- list(levels(obs_f), levels(obs_f))
  d_diag <- data.frame(y = c(0.4, -0.2, 0.5, 0.1, -0.3, 0.2, 0.6, 0.0) * 1e-6,
                       se = rep(1.5e-6, 8L), obs = obs_f)
  fit_d1 <- suppressWarnings(bselmodel.mv(
    yi = y, sei = se, data = d_diag, random = ~ 1 | obs, R = list(obs = R_diag), Rscale = "none",
    measure = "GEN", prior_effect = pt(0), prior_heterogeneity = pt(1e-6),
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5))),
    effect_direction = "positive", chains = 1L, adapt = 0L, burnin = 5L, sample = 4L,
    seed = 2L, silent = TRUE, convergence_checks = NULL))
  fit_d2 <- suppressWarnings(bselmodel.mv(
    yi = y, sei = se, data = d_diag, random = ~ 1 | obs, R = list(obs = 1e-14 * R_diag), Rscale = "none",
    measure = "GEN", prior_effect = pt(0), prior_heterogeneity = pt(10),
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5))),
    effect_direction = "positive", chains = 1L, adapt = 0L, burnin = 5L, sample = 4L,
    seed = 2L, silent = TRUE, convergence_checks = NULL))
  ll_d1 <- rowSums(log_lik(fit_d1))
  ll_d2 <- rowSums(log_lik(fit_d2))
  expect_equal(ll_d2, ll_d1, tolerance = 1e-10)
  expect_equal(as.numeric(.joint_log_lik(fit_d2$analysis, fit_d2$analysis$draws)), ll_d2, tolerance = 1e-10)
  td2 <- BayesTools::bt_jags_target(fit_d2$analysis$fit)
  xd2 <- fit_d2$analysis$draws[, unique(c(names(fit_d2$analysis$model$priors), names(fit_d2$analysis$model$auxiliary))), drop = FALSE]
  expect_equal(as.numeric(td2(xd2)), ll_d2, tolerance = 1e-10)

  # Fable N1: tiny unscaled diagonal (1e-18) normalized against JAGS constant merging
  fit_d3 <- suppressWarnings(bselmodel.mv(
    yi = y, sei = se, data = d_diag, random = ~ 1 | obs, R = list(obs = 1e-18 * R_diag), Rscale = "none",
    measure = "GEN", prior_effect = pt(0), prior_heterogeneity = pt(1000),
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5))),
    effect_direction = "positive", chains = 1L, adapt = 0L, burnin = 5L, sample = 4L,
    seed = 2L, silent = TRUE, convergence_checks = NULL))
  ll_d3 <- rowSums(log_lik(fit_d3))
  expect_equal(ll_d3, ll_d1, tolerance = 1e-10)
  td3 <- BayesTools::bt_jags_target(fit_d3$analysis$fit)
  xd3 <- fit_d3$analysis$draws[, unique(c(names(fit_d3$analysis$model$priors), names(fit_d3$analysis$model$auxiliary))), drop = FALSE]
  expect_equal(as.numeric(td3(xd3)), ll_d3, tolerance = 1e-10)

  # P2.1: 22-observation rho = 0.67 cluster normalizer avoids gh9/gh15 coincident crossing
  m22 <- 22L
  se22 <- rep(0.05, m22)
  v22 <- 0.05^2 + 0.1^2
  load22 <- rep(sqrt(0.67 * v22), m22)
  sd22 <- rep(sqrt(0.33 * v22), m22)
  cov22 <- diag(sd22^2) + tcrossprod(load22)
  z_ref22 <- stats::integrate(function(z) {
    stats::dnorm(z) * (0.1 + 0.9 * stats::pnorm(z * load22[1L] / sd22[1L]))^m22
  }, -12, 12, rel.tol = 1e-12)$value
  args22 <- list(rep(0, m22), as.numeric(cov22), se22, 0.0, c(1, 0.1), c(1, 2), rep(1, m22),
                 c(1, 0, 512, 8192, 8, 0.005, 1), 0)
  expect_equal(.selection_native(rep(0.05, m22), args22, normalizer = TRUE), log(z_ref22), tolerance = 1e-8)

  # P2.2: selection_sampler_info() uses effective dimension 1 for EllipticalSlice
  set.seed(100)
  G16 <- 16L
  d_ess <- data.frame(y = rnorm(2L * G16, 0.2, 0.17),
                      sp = factor(rep(seq_len(G16), each = 2L)))
  V_ess <- kronecker(diag(G16), matrix(c(0.04, 0.018, 0.018, 0.04), 2L, 2L))
  R_ess <- outer(seq_len(G16), seq_len(G16), function(i, j) 0.55^abs(i - j))
  dimnames(R_ess) <- list(levels(d_ess$sp), levels(d_ess$sp))
  old_opt <- RoBMA.options()
  on.exit(do.call(RoBMA.options, old_opt), add = TRUE)
  RoBMA.options(selection.coarse_grid = c(mean = 0.5, variance = 0.05, log_weight = 0.01))
  w_low <- NULL
  fit_ess <- withCallingHandlers(
    bselmodel.mv(
      yi = y, V = V_ess, data = d_ess, random = ~ 1 | sp, R = list(sp = R_ess),
      measure = "SMD", prior_effect = pt(0.1), prior_heterogeneity = pt(0.15),
      prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.15))),
      effect_direction = "positive", chains = 1L, adapt = 25L, burnin = 10L, sample = 1100L,
      seed = 711L, silent = TRUE, convergence_checks = NULL),
    RoBMA_selection_sampler_low_acceptance = function(w) { w_low <<- w; invokeRestart("muffleWarning") },
    warning = function(w) invokeRestart("muffleWarning")
  )
  info_ess <- selection_sampler_info(fit = fit_ess)
  det_ess <- attr(info_ess, "details")
  es_row <- det_ess[det_ess$method == "EllipticalSlice", , drop = FALSE]
  expect_equal(nrow(es_row), 1L)
  expect_equal(es_row$dimension, 16L)
  expect_gte(es_row$proposed, 1000L)
  expect_equal(info_ess$acceptance_rate, es_row$accepted / es_row$proposed, tolerance = 1e-12)
  expect_equal(info_ess$min_sampler_rate, es_row$accepted / es_row$proposed, tolerance = 1e-12)
  expect_false(is.null(w_low))
  do.call(RoBMA.options, old_opt)

  # P2.3: Singular sampling covariance without restoring integrated variance fails cleanly pre-sampling and natively
  d_sv <- data.frame(y = c(0.12, 0.07, 0.27, 0.25), g = factor(c(1, 1, 2, 2)), id = factor(1:4))
  for (v0 in c(0.04, 0.0625)) {
    V_sv <- kronecker(diag(2), matrix(v0, 2L, 2L))
    expect_error(
      bselmodel.mv(yi = y, V = V_sv, data = d_sv, random = ~ 1 | g,
                   prior_effect = pt(0.1), prior_heterogeneity = pt(0.2), measure = "SMD",
                   prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5))),
                   chains = 1L, adapt = 0L, burnin = 5L, sample = 4L, seed = 1L,
                   silent = TRUE, convergence_checks = NULL),
      class = "RoBMA_input_error"
    )
    args_sv <- list(c(0.1, 0.1), as.numeric(matrix(v0, 2L, 2L)), c(sqrt(v0), sqrt(v0)),
                    1.96, c(1, 0.5), c(1, 2), c(1, 1), c(1, 0, 512, 8192, 8, 0.005, 1), 0)
    expect_error(.selection_native(c(0.12, 0.07), args_sv, normalizer = FALSE),
                 class = "RoBMA_selection_integration_error")
  }
  # Singular V WITH integrated estimate-level component restores full support cleanly
  V_sv_ok <- kronecker(diag(2), matrix(0.04, 2L, 2L))
  fit_sv_ok <- suppressWarnings(bselmodel.mv(
    yi = y, V = V_sv_ok, data = d_sv, random = ~ 1 | g / id,
    prior_effect = pt(0.1), prior_heterogeneity = pt(0.2), measure = "SMD",
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5))),
    chains = 1L, adapt = 10L, burnin = 10L, sample = 10L, seed = 1L,
    silent = TRUE, convergence_checks = NULL))
  expect_true(all(is.finite(.joint_log_lik(fit_sv_ok$analysis, fit_sv_ok$analysis$draws))))

  # Round 2 P2: Scale-aware singular V support check (accepts scale-restored support, rejects scale-aligned singular)
  d_sv$x <- c(0, 1, 0, 1)
  fit_sv_sc <- suppressWarnings(bselmodel.mv(
    yi = y, V = V_sv_ok, data = d_sv, random = ~ 1 | g, scale = ~ x,
    prior_effect = pt(0.1), prior_heterogeneity = pt(0.2), prior_scale = pt(log(2)),
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5)),
                                      model = selection_model(other_random_effects = "integrate")),
    measure = "SMD", effect_direction = "positive", standardize_continuous_predictors = FALSE,
    chains = 1L, adapt = 0L, burnin = 5L, sample = 4L, seed = 12L,
    silent = TRUE, convergence_checks = NULL))
  ll_sv_sc <- as.numeric(.joint_log_lik(fit_sv_sc$analysis, fit_sv_sc$analysis$draws))
  expect_equal(ll_sv_sc, rep(1.13709855668578, 4L), tolerance = 1e-10)
  x_sc <- fit_sv_sc$analysis$draws[, unique(c(names(fit_sv_sc$analysis$model$priors),
                                              names(fit_sv_sc$analysis$model$auxiliary))), drop = FALSE]
  expect_equal(as.numeric(BayesTools::bt_jags_target(fit_sv_sc$analysis$fit)(x_sc)), ll_sv_sc, tolerance = 1e-10)
  fit_sv_sc_u <- suppressWarnings(bselmodel.mv(
    yi = y, V = V_sv_ok, data = d_sv, random = ~ 1 | g, scale = ~ x,
    prior_effect = pt(0.1), prior_heterogeneity = pt(0.2), prior_scale = prior("uniform", list(0.5, 1)),
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5)),
                                      model = selection_model(other_random_effects = "integrate")),
    measure = "SMD", effect_direction = "positive", standardize_continuous_predictors = FALSE,
    chains = 1L, adapt = 10L, burnin = 10L, sample = 6L, seed = 12L,
    silent = TRUE, convergence_checks = NULL))
  expect_true(all(is.finite(.joint_log_lik(fit_sv_sc_u$analysis, fit_sv_sc_u$analysis$draws))))
  V_sv_aligned <- 0.04 * kronecker(diag(2), tcrossprod(c(1, 2)))
  expect_error(
    bselmodel.mv(
      yi = y, V = V_sv_aligned, data = d_sv, random = ~ 1 | g, scale = ~ x,
      prior_effect = pt(0.1), prior_heterogeneity = pt(0.2), prior_scale = pt(log(2)),
      prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5)),
                                        model = selection_model(other_random_effects = "integrate")),
      measure = "SMD", effect_direction = "positive", standardize_continuous_predictors = FALSE,
      chains = 1L, adapt = 0L, burnin = 5L, sample = 4L, seed = 12L,
      silent = TRUE, convergence_checks = NULL),
    class = "RoBMA_input_error"
  )
  fit_sv_const <- suppressWarnings(bselmodel.mv(
    yi = y, V = V_sv_aligned, data = d_sv, random = ~ 1 | g,
    prior_effect = pt(0.1), prior_heterogeneity = pt(0.2),
    prior_bias = prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.5)),
                                      model = selection_model(other_random_effects = "integrate")),
    measure = "SMD", effect_direction = "positive",
    chains = 1L, adapt = 0L, burnin = 5L, sample = 4L, seed = 12L,
    silent = TRUE, convergence_checks = NULL))
  expect_equal(as.numeric(.joint_log_lik(fit_sv_const$analysis, fit_sv_const$analysis$draws)),
               rep(1.51430192498933, 4L), tolerance = 1e-10)

  # P3.1: >256 clusters with singleton best-rule publication (prec_blocks without prec) fits cleanly
  k_big <- 257L
  d_big <- data.frame(y = rep(c(0.1, 0.3), k_big), se = 0.15,
                      g = rep(seq_len(k_big), each = 2L), study = seq_len(2L * k_big))
  p_best <- prior_weightfunction("one-sided", 0.05, wf_fixed(c(1, 0.4)),
                                 model = selection_model(weight_rule = "best", group = "study"))
  old_pm <- getOption("warnPartialMatchDollar")
  options(warnPartialMatchDollar = TRUE)
  on.exit(options(warnPartialMatchDollar = old_pm), add = TRUE)
  fit_big <- suppressWarnings(RoBMA(
    yi = y, sei = se, cluster = g, data = d_big, measure = "SMD", effect_direction = "positive",
    prior_bias = p_best, prior_bias_null = prior_none(),
    chains = 1L, adapt = 5L, burnin = 5L, sample = 4L, seed = 12L,
    autofit = FALSE, silent = TRUE, convergence_checks = NULL))
  options(warnPartialMatchDollar = old_pm)
  expect_false(grepl("prec[", fit_big$analysis$model$program, fixed = TRUE))
  expect_equal(nrow(fit_big$analysis$draws), 4L)

  # P3.2: Triangular asymmetric covariance rejected in both orientations (both logpdf and normalizer)
  for (asym in list(matrix(c(0.04, 0.02, 0.0, 0.04), 2L, 2L),
                    matrix(c(0.04, 0.0, 0.02, 0.04), 2L, 2L))) {
    args_a <- list(c(0.1, 0.1), as.numeric(asym), c(0.2, 0.2), 1.96, c(1, 0.5), c(1, 2),
                   c(1, 1), c(1, 0, 512, 8192, 8, 0.005, 1), 0)
    expect_error(.selection_native(c(0.2, 0.1), args_a, normalizer = FALSE),
                 class = "RoBMA_selection_integration_error")
    expect_error(.selection_native(c(0.2, 0.1), args_a, normalizer = TRUE),
                 class = "RoBMA_selection_integration_error")
  }

  # P3.3: Extreme tail agreement across drmunisel, bt_jags_target, joint replay, and log_lik()
  d_tail <- data.frame(y = rep(0.02, 8L), se = rep(0.01, 8L),
                       g = rep(1:4, 2L), h = rep(1:2, 4L), obs = 1:8)
  fit_tail <- suppressWarnings(bselmodel.mv(
    yi = y, sei = se, data = d_tail, random = ~ 1 | h / g / obs, measure = "SMD",
    prior_heterogeneity = pt(0), prior_effect = pt(-0.4),
    prior_bias = prior_weightfunction("one-sided", 0.025, wf_fixed(c(1, 0))),
    effect_direction = "positive", chains = 1L, adapt = 0L, burnin = 5L, sample = 4L,
    seed = 12L, silent = TRUE, convergence_checks = NULL))
  ref_tail <- sum(stats::dnorm(d_tail$y, -0.4, 0.01, log = TRUE) -
                  stats::pnorm(-40 - stats::qnorm(0.975), log.p = TRUE))
  expect_equal(rowSums(log_lik(fit_tail)), rep(ref_tail, 4L), tolerance = 1e-8)
  expect_equal(as.numeric(.joint_log_lik(fit_tail$analysis, fit_tail$analysis$draws)),
               rep(ref_tail, 4L), tolerance = 1e-8)
  xt <- fit_tail$analysis$draws[, unique(c(names(fit_tail$analysis$model$priors), names(fit_tail$analysis$model$auxiliary))), drop = FALSE]
  expect_equal(as.numeric(BayesTools::bt_jags_target(fit_tail$analysis$fit)(xt)),
               rep(ref_tail, 4L), tolerance = 1e-8)

  # Singleton best extreme tail matches product rule
  fit_tail_best <- suppressWarnings(bselmodel.mv(
    yi = y, sei = se, data = d_tail, random = ~ 1 | h / g / obs, measure = "SMD",
    prior_heterogeneity = pt(0), prior_effect = pt(-0.4),
    prior_bias = prior_weightfunction("one-sided", 0.025, wf_fixed(c(1, 0)),
                                      model = selection_model(weight_rule = "best", group = "obs")),
    effect_direction = "positive", chains = 1L, adapt = 0L, burnin = 5L, sample = 4L,
    seed = 12L, silent = TRUE, convergence_checks = NULL))
  expect_equal(as.numeric(.joint_log_lik(fit_tail_best$analysis, fit_tail_best$analysis$draws)),
               rep(ref_tail, 4L), tolerance = 1e-8)

  # P3.4: rmblockcov rejects negative SD while accepting signed w and K
  dll_dir <- dirname(getLoadedDLLs()[["RoBMA"]][["path"]])
  if (!("RoBMA" %in% rjags::list.modules())) rjags::load.module("RoBMA", path = dll_dir, quiet = TRUE)
  expect_error({
    jm_neg <- rjags::jags.model(
      textConnection("model{ M[1:4] <- rmblockcov(v[], w[], K[], sd) }"),
      data = list(v = c(0.04, 0.01, 0.01, 0.04), w = 1, K = c(1, 0.3, 0.3, 1), sd = -0.2),
      n.adapt = 0, quiet = TRUE)
    rjags::coda.samples(jm_neg, "M", 1, progress.bar = "none")
  })
  jm_signed <- rjags::jags.model(
    textConnection("model{ M[1:4] <- rmblockcov(v[], w[], K[], sd) }"),
    data = list(v = c(0.04, 0.01, 0.01, 0.04), w = -0.5, K = c(0, 0.2, 0.2, 0), sd = 0.2),
    n.adapt = 0, quiet = TRUE)
  m_signed <- as.numeric(rjags::coda.samples(jm_signed, "M", 1, progress.bar = "none")[[1L]][1L, ])
  expect_equal(m_signed, c(0.04, 0.01 - 0.5 * 0.04 * 0.2, 0.01 - 0.5 * 0.04 * 0.2, 0.04), tolerance = 1e-13)
})

test_that("phylogenetic correlations use the tree and match the dense covariance", {
  set.seed(3)
  G <- 9L
  # Shared path lengths of a dated tree, of a tree with two joint splits and of
  # one with species at different depths and a stem below the root
  height <- stats::cophenetic(stats::hclust(stats::dist(matrix(stats::rnorm(3L * G), G))))
  dated <- 1 - as.matrix(height) / max(height)
  joint <- .1 + .4 * outer(rep(1:3, 3L), rep(1:3, 3L), "==") + .5 * diag(G)
  uneven <- dated + .2 + diag(stats::runif(G))
  y <- stats::rnorm(24L)
  v <- stats::runif(24L, .02, .1)
  species <- c(1:9, sample(G, 15L, replace = TRUE))
  study <- match(k <- sample(6L, 24L, replace = TRUE), unique(k))
  weights <- as.matrix(expand.grid(c(0, .1), c(0, .2), c(0, .3), c(0, .4)))
  if (!("RoBMA" %in% rjags::list.modules())) {
    rjags::load.module("RoBMA", path = dirname(getLoadedDLLs()[["RoBMA"]][["path"]]), quiet = TRUE)
  }
  for (R in list(dated, joint, uneven)) {
    tree <- .covariance_tree(R)
    for (z in list(study, numeric(24L))) {
      model <- "model{ for(i in 1:16){ l[i] <- logdensity.rmmv_tree(y[],m[],v[],z[],s[],a[],b[],w[i,1],w[i,2],w[i,3],w[i,4]) } }"
      jags <- rjags::jags.model(textConnection(model), quiet = TRUE, n.adapt = 0,
                                data = list(y = y, m = numeric(24L), v = v, z = z, s = species,
                                            a = tree$parent, b = tree$length, w = unname(weights)))
      native <- as.numeric(rjags::coda.samples(jags, "l", 1, progress.bar = "none")[[1L]])
      dense <- apply(weights, 1L, function(w) {
        M <- diag(v + w[1L]) + w[2L] * outer(z, z, "==") * (z > 0) + w[3L] * outer(species, species, "==") +
          w[4L] * R[species, species]
        -.5 * (24 * log(2 * pi) + as.numeric(determinant(M)$modulus) + sum(y * solve(M, y)))
      })
      expect_equal(native, dense, tolerance = 1e-10)
    }
  }
  # Correlations by distance or equal to one are not a tree of separate species
  expect_null(.covariance_tree(exp(-abs(outer(1:G, 1:G, "-")) / 3)))
  expect_null(.covariance_tree(matrix(1, G, G)))

  data <- data.frame(y, v, study, id = 1:24, species, phylo = species)
  program <- function(R) {
    dimnames(R) <- list(1:9, 1:9)
    brma.mv(yi = y, V = v, random = list(~ 1 | study, ~ 1 | id, ~ 1 | species, ~ 1 | phylo), R = list(phylo = R),
            data = data, measure = "SMD", only_priors = TRUE, silent = TRUE)$analysis$model$program
  }
  expect_match(program(dated), "drmmv_tree")
  expect_match(program(exp(-abs(outer(1:G, 1:G, "-")) / 3)), "drmmv_grouped")
  # Without study effects the tree is never filled; crossed studies fill it
  work <- function(study) .Call(C_rm_tree_work, as.integer(study), species, .covariance_tree(dated)$parent, 1e6)
  expect_identical(work(numeric(24L)), 0)
  expect_gt(work(study), 0)
  expect_identical(.Call(C_rm_tree_work, study, species, .covariance_tree(dated)$parent, work(study) - 1), NA_real_)
})
