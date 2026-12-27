# One compiler maps the declared scale, latent sources and observation block.
# Parameter names in the public record are independent of JAGS array names.
.compile <- function(spec) {
  aliases <- if (!is.null(spec$mv$shared_sd)) c(tau=spec$mv$shared_sd)
  bias <- spec$bias_graph
  latent <- spec$latent
  code <- bias$code
  data <- bias$data
  for (key in names(latent$indices)) {
    ids <- latent$indices[[key]]
    code <- c(code, sprintf("%s[%d] <- auxiliary%d", key, seq_along(ids), ids))
  }
  scalar_fast <- is.null(spec$scale) && is.null(spec$component_scale) &&
    spec$family == "normal" && is.null(spec$weights) && !length(spec$random_monitors) &&
    is.null(spec$selection) &&
    !(!.selected(spec) && !is.null(spec$V) && (length(spec$mv$blocks) || any(spec$V[row(spec$V) != col(spec$V)] != 0)))
  if (!is.null(spec$selection)) {
    graph <- .selection_graph(spec)
    coordinates <- spec$selection$coordinates
    sel_code <- c(coordinates$code, graph$code)
    if (is.null(spec$scale) && is.null(spec$component_scale) && any(grepl("\\bspread\\b", sel_code))) {
      code <- c(code, "for(i in 1:N){ spread[i] <- tau }")
    }
    model <- BayesTools::bt_regression(spec$design, c(code, sel_code), c(data, graph$data),
      spec$priors, spec$nulls, c(bias$monitor, coordinates$monitor), scale = spec$scale,
      auxiliary = latent$laws, component_scales = spec$component_scale$roots,
      auxiliary_charts = coordinates$charts, aliases = aliases, expanded = TRUE)
    model <- BayesTools::bt_model_modules(model, "RoBMA")
    return(list(model=model, working=graph$working))
  }
  if (is.null(spec$scale) && is.null(spec$component_scale) && !scalar_fast) {
    code <- c(code, "for(i in 1:N){ spread[i] <- tau }")
  }
  working <- NULL
  if (!is.null(spec$component_scale)) {
    code <- c(code, "for(i in 1:N){ linear[i] <- eta[i] }")
  } else if (spec$multilevel) {
    data$membership <- spec$cluster
    between <- "rho"
    within <- "1 - rho"
    if (!is.null(spec$mv$between)) {
      between <- spec$mv$expr[spec$mv$between]
      within <- if (length(spec$mv$blocks) == 1L) "0" else spec$mv$expr[3L - spec$mv$between]
    }
    ssm <- if (!is.null(spec$scale)) -1L else if (identical(between, "rho")) 1L else if (identical(between, "1 - rho")) 2L else if (length(spec$mv$blocks) == 1L) 0L else -1L
    pred_node <- if (spec$family == "normal" && !is.null(spec$bias)) "obsMean" else "linear"
    if (scalar_fast) {
      working <- list(predictor=pred_node, loading="clusterLoadingScalar", membership=spec$cluster,
                      innovations=paste0("auxiliary",latent$indices$gamma), scale_share_mode=ssm)
      code <- c(code,
        sprintf("clusterLoadingScalar <- tau * sqrt(%s)", between),
        sprintf("withinVarScalar <- pow(tau, 2) * (%s)", within),
        "for(i in 1:N){ linear[i] <- eta[i] + clusterLoadingScalar * gamma[membership[i]] }")
    } else {
      loading <- sprintf("spread[i] * sqrt(%s)", between)
      working <- list(predictor=pred_node, loading="clusterLoading[]", membership=spec$cluster,
                      innovations=paste0("auxiliary",latent$indices$gamma), scale_share_mode=ssm)
      code <- c(code, "for(i in 1:N){",
        sprintf("  clusterLoading[i] <- %s", loading),
        "  linear[i] <- eta[i] + clusterLoading[i] * gamma[membership[i]]",
        sprintf("  within[i] <- spread[i] * sqrt(%s)", within), "}")
    }
  } else if (scalar_fast) {
    code <- c(code, "withinVarScalar <- pow(tau, 2)", "for(i in 1:N){ linear[i] <- eta[i] }")
  } else {
    code <- c(code, "for(i in 1:N){ linear[i] <- eta[i]; within[i] <- spread[i] }")
  }
  if (spec$family != "normal") {
    if (!is.null(spec$weights)) {
      data$power <- spec$weights
      data$zeros <- numeric(length(spec$y))
    }
    data <- c(data, as.list(spec$counts))
    code <- c(code, .count_graph(spec$family, !is.null(spec$weights)))
  } else if (!.selected(spec) && !is.null(spec$V) && (length(spec$mv$blocks) || any(spec$V[row(spec$V) != col(spec$V)] != 0))) {
    graph <- if (!is.null(spec$random_backend)) {
      if (!is.null(spec$.cached_random_graph)) spec$.cached_random_graph else .random_graph(spec)
    } else .multivariate_graph(spec)
    working <- graph$working
    bias$monitor <- c(bias$monitor, graph$monitor)
    code <- c(code, graph$code)
    data <- c(data, graph$data)
  } else {
    data$se <- spec$se
    if (scalar_fast) {
      code <- c(code, "for(i in 1:N){ prec[i] <- 1 / (se[i]^2 + withinVarScalar) }")
    } else {
      code <- c(code, "for(i in 1:N){ prec[i] <- 1 / (se[i]^2 + within[i]^2) }")
    }
    obs_cluster <- if (spec$multilevel) spec$cluster else NULL
    if (!is.null(spec$weights) && .selected(spec) && !all(spec$bias$exempt)) {
      obs <- .observation_code(spec$bias, spec$y, spec$se, power = spec$weights, cluster = obs_cluster)
      data <- c(data, obs$data)
      code <- c(code, obs$code)
    } else if (!is.null(spec$weights)) {
      data$power <- spec$weights
      data$zeros <- numeric(length(spec$y))
      data$y <- spec$y
      mean <- "linear[i]"
      mean_node <- "weightedMean"
      if (!is.null(spec$bias)) {
        data$eligible <- as.numeric(!spec$bias$exempt)
        mean <- sprintf("linear[i] + %d * eligible[i] * (PET * se[i] + PEESE * se[i]^2)", spec$bias$sign)
        mean_node <- "obsMean"
      }
      # Relative to the known upper bound 1/(sqrt(2*pi)*se_i).
      code <- c(code, "for(i in 1:N){", paste0(mean_node, "[i] <- ", mean),
        sprintf("zeros[i] ~ dpois(0.5 * power[i] * (log(1 + (within[i]/se[i])^2) + (y[i] - %s[i])^2 * prec[i]))", mean_node), "}")
    } else {
      obs <- .observation_code(spec$bias, spec$y, spec$se, cluster = obs_cluster)
      data <- c(data, obs$data)
      code <- c(code, obs$code)
    }
  }
  if (is.null(spec$random_backend) && length(spec$random_monitors)) {
    # Normalized conditional children do not change the marginal law.
    # Retain their actual sampled values for auxiliary draw consumers.
    group <- as.integer(spec$mv$terms[[1L]])
    data$monitorResidual <- spec$y
    data$monitorPrecision <- 1 / spec$se^2
    code <- c(code, "for(i in 1:N){",
      "  randomInfo[i] <- spread[i]^2 * monitorPrecision[i]",
      "  randomScore[i] <- (monitorResidual[i]-meanY[i])*spread[i]*monitorPrecision[i]", "}")
    for (j in seq_along(spec$random_monitors)) {
      rows <- which(group == j)
      sum_rows <- function(x) paste0(x, "[", rows, "]", collapse = " + ")
      code <- c(code, sprintf("randomPrecision%d <- 1 + %s",j,sum_rows("randomInfo")),
        sprintf("%s ~ dnorm((%s)/randomPrecision%d,randomPrecision%d)",
                spec$random_monitors[[j]],sum_rows("randomScore"),j,j))
    }
    bias$monitor <- c(bias$monitor, spec$random_monitors)
  }
  model <- BayesTools::bt_regression(spec$design, code, data, spec$priors, spec$nulls, bias$monitor,
                            scale = spec$scale, auxiliary = latent$laws, component_scales = spec$component_scale$roots,
                            aliases = aliases, expanded = TRUE)
  if (any(grepl("\\b(drm[a-z0-9_]*|rm[a-z0-9_]*)\\(", code))) {
    model <- BayesTools::bt_model_modules(model, "RoBMA")
  }
  list(model=model, working=working)
}

.count_graph <- function(family, weighted) {
  bin <- family == "binomial"
  code <- c("for(i in 1:N){", "half[i] <- (linear[i] + within[i] * theta[i]) / 2")
  terms <- character()
  for (j in 1:2) {
    location <- paste(if (bin) "logit(pi[i])" else "phi[i]", if (j == 1) "+" else "-", "half[i]")
    parameter <- if (bin) sprintf("ilogit(%s)", location) else sprintf("n%d[i] * exp(%s)", j, location)
    parameters <- if (bin) sprintf("%s, n%d[i]", parameter, j) else parameter
    family_name <- if (bin) "bin" else "pois"
    if (!weighted) code <- c(code, sprintf("x%d[i] ~ d%s(%s)", j, family_name, parameters))
    else terms <- c(terms, sprintf("logdensity.%s(x%d[i], %s)", family_name, j, parameters))
  }
  if (weighted) code <- c(code, sprintf("zeros[i] ~ dpois(-power[i] * (%s))", paste(terms, collapse = " + ")))
  c(code, "}")
}

# Sparsity follows from the declared covariance kernels, including terms
# with zero occupancy in the current chain.
.dependency_blocks <- function(M) {
  n <- nrow(M)
  left <- seq_len(n)
  sets <- list()
  while (length(left)) {
    part <- left[1L]
    repeat {
      next_part <- union(part, which(colSums(M[part,,drop=FALSE] != 0)>0))
      if (length(next_part)==length(part)) break
      part <- next_part
    }
    sets[[length(sets)+1L]] <- sort(part)
    left <- setdiff(left,part)
  }
  sets
}

.mv_kernel <- function(spec) {
  plan <- spec$mv$component_plan
  if (!is.null(plan)) {
    text <- vapply(plan$expressions, function(x) paste(deparse(x, width.cutoff=500L, control="keepNA"), collapse=" "), "")
    return(list(kernel = plan$kernels, expr = text))
  }
  blocks <- spec$mv$blocks
  structure <- spec$mv$structure
  if (!is.null(structure)) {
    return(list(kernel=structure$kernels, expr=BayesTools::bt_covariance_code(structure)))
  }
  if (!length(blocks)) return(list(kernel=list(), expr=character()))
  list(kernel = blocks, expr = if (length(blocks)==1L) "1" else c("1-rho","rho"))
}

.mv_weights <- function(a, draws) {
  if (!is.null(a$mv$component_plan)) return(.evaluate_components(a$mv, draws, TRUE))
  if (!is.null(a$mv$structure)) return(BayesTools::bt_covariance_at(a$mv$structure, draws)$weights)
  .mv_shares(a, draws)
}

.mv_shares <- function(a, draws) {
  if (!is.null(a$mv$component_plan)) return(.evaluate_components(a$mv, draws, FALSE))
  if (length(a$mv$blocks) == 2L) {
    shares <- cbind(1 - draws[, "rho"], draws[, "rho"])
    if (length(a$mv$switches)) shares <- shares * draws[, a$mv$switches, drop = FALSE]
    return(shares)
  }
  matrix(as.numeric(length(a$mv$blocks)>0),nrow(draws),1L)
}

.mv_covariance <- function(a, tau, weights, rows, sampling = TRUE) {
  M <- if (sampling) a$V[rows,rows,drop=FALSE] else matrix(0,length(rows),length(rows))
  kernels <- a$mv$kernel
  if (!length(kernels)) return(M)
  if (is.list(tau)) {
    for (j in seq_along(kernels)) {
      sd <- tau[[a$mv$owner[j]]][rows]
      M <- M + weights[j] * kernels[[j]][rows,rows,drop=FALSE] * tcrossprod(sd)
    }
    return(M)
  }
  shape <- weights[1L] * kernels[[1L]][rows, rows, drop=FALSE]
  if (length(kernels)>1L) for (j in 2:length(kernels)) {
    shape <- shape + weights[j] * kernels[[j]][rows, rows, drop=FALSE]
  }
  M + tcrossprod(tau[rows]) * shape
}

.multivariate_graph <- function(spec) {
  data <- list()
  code <- "for(i in 1:N){ meanY[i] <- linear[i] }"
  if (!is.null(spec$bias)) {
    data$se <- spec$se
    data$eligible <- as.numeric(!spec$bias$exempt)
    code <- sprintf("for(i in 1:N){ meanY[i] <- linear[i] + %d * eligible[i] * (PET * se[i] + PEESE * se[i]^2) }", spec$bias$sign)
  }
  if (!is.null(spec$mv$rank_one) && spec$mv$mode == "auto") return(.rank_one_graph(spec, code, data))
  if (spec$mv$mode == "whitened" && any(spec$V[row(spec$V)!=col(spec$V)]!=0)) {
    if (!is.null(spec$component_scale) || !is.null(spec$scale)) {
      .invalid("Whitening correlated sampling errors requires constant row scales. Use block_mvn for a scale regression.")
    }
    return(.rotated_graph(spec, code, data))
  }
  if (spec$mv$mode == "latent") {
    decomposition <- .sampling_factor(spec)
    data$loadings <- decomposition$loading
    q <- ncol(data$loadings)
    if (!q) .invalid("Latent sampling requires a nonempty loading matrix.")
    code <- c(sub("meanY", "fixedY", code, fixed = TRUE),
              sprintf("for(j in 1:%d){ sharedNoise[j] ~ dnorm(0,1) }", q),
              "for(i in 1:N){ meanY[i] <- fixedY[i] + inprod(loadings[i,], sharedNoise[]) }")
    spec$V <- diag(decomposition$diagonal, length(spec$y))
  }
  if (!length(spec$mv$kernel)) {
    return(.eig2_fixed_graph(spec, code, data))
  }
  if (spec$mv$mode %in% c("auto", "marginal", "block_mvn")) {
    eig2 <- .eig2_graph(spec, code, data)
    if (!is.null(eig2)) return(eig2)
    grouped <- .grouped_graph(spec, code, data)
    if (!is.null(grouped)) return(grouped)
  }
  .covariance_graph(spec, code, data)
}

# Exact compact Schur-Woodbury fast path for crossed / phylogenetic random
# effects with diagonal V:
#   M_h = diag(v_h + w0) + w1 Z_h Z_h^T + S_h (w2 I_G + w3 R_G) S_h^T
# Avoids passing observation-level m x m matrices into JAGS (eliminating OOM on
# large phylogenetic/crossed datasets such as dat.moura2021).
.grouped_graph <- function(spec, code, data) {
  if (!is.null(spec$scale) || isTRUE(spec$mv$singular) || !is.null(spec$mv$structure) ||
      any(!vapply(spec$mv$components, is.null, logical(1)))) return(NULL)
  if (!is.null(spec$component_scale)) {
    if (any(vapply(spec$component_scale$roots, function(r) length(r$ids) > 0L, logical(1)))) return(NULL)
    root_node <- vapply(spec$component_scale$roots, function(r) r$node, "")
    k_node <- root_node[spec$component_scale$kernel_root]
    sd_sq <- sprintf("pow(%s[1], 2)", k_node)
  } else {
    sd_sq <- rep("pow(spread[1], 2)", length(spec$mv$kernel))
  }
  # Require strictly positive diagonal V.
  v_diag <- diag(spec$V)
  if (any(v_diag <= 0) || sum(abs(spec$V)) > sum(abs(v_diag)) * (1 + 1e-13)) return(NULL)
  n <- length(v_diag)
  kernels <- spec$mv$kernel
  expr <- spec$mv$expr
  terms <- spec$mv$terms
  owners <- if (!is.null(spec$mv$owner)) spec$mv$owner else seq_along(kernels)
  if (length(owners) != length(kernels) || length(kernels) < 2L) return(NULL)

  # Classify each kernel algebraically: identity, pure membership, or known-R group.
  w0_terms <- character()
  group_info <- list()
  for (q in seq_along(kernels)) {
    K <- kernels[[q]]
    if (nrow(K) != n || ncol(K) != n) return(NULL)
    dK <- diag(K)
    if (sum(abs(K)) <= sum(abs(dK)) * (1 + 1e-13) && max(abs(dK - dK[1L])) <= 1e-13 * max(1, abs(dK[1L]))) {
      c0 <- dK[1L]
      if (c0 < 0) return(NULL)
      if (c0 > 0) {
        w0_terms <- c(w0_terms, if (abs(c0 - 1) <= 1e-13) sprintf("%s * kernelWeight[%d]", sd_sq[q], q) else {
          sprintf("%.17g * %s * kernelWeight[%d]", c0, sd_sq[q], q)
        })
      }
      next
    }
    grp_fac <- terms[[owners[q]]]
    if (is.null(grp_fac)) return(NULL)
    g_raw <- as.integer(grp_fac)
    canon <- match(g_raw, unique(g_raw))
    first_occ <- match(seq_len(max(canon)), canon)
    R_small <- K[first_occ, first_occ, drop = FALSE]
    # Verify K is exact symmetric block expansion R_small[canon, canon].
    if (max(abs(K - R_small[canon, canon, drop = FALSE])) > 1e-12 * max(1, max(abs(R_small)))) return(NULL)
    if (max(abs(R_small - t(R_small))) > 1e-12 * max(1, max(abs(R_small)))) return(NULL)
    is_id <- max(abs(R_small - diag(R_small[1L, 1L], nrow(R_small)))) <= 1e-12 * max(1, abs(R_small[1L, 1L]))
    if (is_id && R_small[1L, 1L] < 0) return(NULL)
    if (!is_id) {
      ev_check <- eigen(R_small, symmetric = TRUE, only.values = TRUE)$values
      if (min(ev_check) < -1e-10 * max(1, max(abs(ev_check)))) return(NULL)
    }
    group_info[[length(group_info) + 1L]] <- list(
      q = q, canon = canon, G = nrow(R_small), is_id = is_id,
      c0 = if (is_id) R_small[1L, 1L] else 1,
      R_small = R_small,
      expr = if (is_id && abs(R_small[1L, 1L] - 1) > 1e-13) {
        sprintf("%.17g * %s * kernelWeight[%d]", R_small[1L, 1L], sd_sq[q], q)
      } else sprintf("%s * kernelWeight[%d]", sd_sq[q], q)
    )
  }
  if (!length(group_info)) return(NULL)

  # Partition group_info by identical grouping partition (e.g., species.id & species.id.phy).
  part_id <- integer(length(group_info))
  uniq_parts <- list()
  for (i in seq_along(group_info)) {
    found <- 0L
    for (p in seq_along(uniq_parts)) {
      if (identical(group_info[[i]]$canon, uniq_parts[[p]])) { found <- p; break }
    }
    if (found == 0L) {
      uniq_parts[[length(uniq_parts) + 1L]] <- group_info[[i]]$canon
      found <- length(uniq_parts)
    }
    part_id[i] <- found
  }
  if (length(uniq_parts) > 2L) return(NULL)

  # Identify which partition carries known-R (must be S) and which is pure membership (Z).
  has_non_id <- vapply(seq_along(uniq_parts), function(p) {
    any(!vapply(group_info[part_id == p], `[[`, logical(1), "is_id"))
  }, logical(1))
  if (sum(has_non_id) > 1L) return(NULL)
  if (length(uniq_parts) == 1L) {
    s_part <- 1L
    z_part <- 0L
  } else if (any(has_non_id)) {
    s_part <- which(has_non_id)
    z_part <- 3L - s_part
  } else {
    # Both pure membership: put the smaller-G factor on S for tiny Schur complement.
    g_sizes <- vapply(uniq_parts, max, integer(1))
    s_part <- which.min(g_sizes)
    z_part <- 3L - s_part
  }

  s_entries <- group_info[part_id == s_part]
  s_non_id <- Filter(function(e) !e$is_id, s_entries)
  if (length(s_non_id) > 1L) return(NULL)
  z_entries <- if (z_part > 0L) group_info[part_id == z_part] else list()

  w1_terms <- vapply(z_entries, `[[`, "", "expr")
  w2_terms <- vapply(Filter(function(e) e$is_id, s_entries), `[[`, "", "expr")
  w3_terms <- if (length(s_non_id) == 1L) s_non_id[[1L]]$expr else character()
  R_full <- if (length(s_non_id) == 1L) s_non_id[[1L]]$R_small else NULL
  z_canon <- if (z_part > 0L) uniq_parts[[z_part]] else rep(1L, n)
  s_canon <- uniq_parts[[s_part]]

  code <- c(code, sprintf("kernelWeight[%d] <- %s", seq_along(expr), expr))
  make_w <- function(nm, terms_vec) {
    if (!length(terms_vec)) return("0")
    code <<- c(code, sprintf("%s <- %s", nm, paste(terms_vec, collapse = " + ")))
    nm
  }
  w0_node <- make_w("grpW0", w0_terms)
  w1_node <- make_w("grpW1", w1_terms)
  w2_node <- make_w("grpW2", w2_terms)
  w3_node <- make_w("grpW3", w3_terms)

  part <- spec$mv$partition
  # Element updates that the trees of this model may still use, for memory
  tree_work <- 1e7
  for (h in seq_along(part)) {
    rows <- part[[h]]
    m <- length(rows)
    if (m == 1L) {
      data[[paste0("obs", h)]] <- as.numeric(spec$y[rows])
      r_diag <- if (!is.null(R_full)) R_full[s_canon[rows], s_canon[rows]] else 1
      v_terms <- c(sprintf("%.17g", v_diag[rows]),
                   if (w0_node != "0") w0_node,
                   if (w1_node != "0") w1_node,
                   if (w2_node != "0") w2_node,
                   if (w3_node != "0") sprintf("%.17g * %s", r_diag, w3_node))
      code <- c(code, sprintf("obs%d ~ dnorm(meanY[%d], 1 / (%s))", h, rows[1L], paste(v_terms, collapse = " + ")))
      next
    }
    zh <- match(z_canon[rows], unique(z_canon[rows]))
    s_uniq <- unique(s_canon[rows])
    sh <- match(s_canon[rows], s_uniq)
    data[[paste0("obs", h)]] <- as.numeric(spec$y[rows])
    data[[paste0("grpV", h)]] <- as.numeric(v_diag[rows])
    data[[paste0("grpZ", h)]] <- as.numeric(zh)
    data[[paste0("grpS", h)]] <- as.numeric(sh)
    tree <- if (!is.null(R_full)) .covariance_tree(R_full[s_uniq, s_uniq, drop = FALSE])
    if (!is.null(tree)) {
      # Studies of many distant species fill the factor. The dense form is then
      # faster, in timings from about G^3 / 16 updates and never below 2000.
      study <- if (z_part == 0L) integer(m) else zh
      work <- .Call(C_rm_tree_work, study, sh, tree$parent, min(tree_work, 2000 + length(s_uniq)^3 / 16))
      if (is.na(work)) tree <- NULL else tree_work <- tree_work - work
    }
    if (!is.null(tree)) {
      data[[paste0("grpZ", h)]] <- as.numeric(study)
      data[[paste0("grpParent", h)]] <- as.numeric(tree$parent)
      data[[paste0("grpLength", h)]] <- as.numeric(tree$length)
    } else if (!is.null(R_full)) {
      Rh <- R_full[s_uniq, s_uniq, drop = FALSE]
      eR <- eigen(Rh, symmetric = TRUE)
      data[[paste0("grpUR", h)]] <- as.numeric(eR$vectors)
      data[[paste0("grpLamR", h)]] <- pmax(as.numeric(eR$values), 0)
    } else {
      data[[paste0("grpUR", h)]] <- 0
      data[[paste0("grpLamR", h)]] <- -1
    }
    if (identical(rows, seq.int(rows[1L], rows[m]))) {
      center <- sprintf("meanY[%d:%d]", rows[1L], rows[m])
    } else {
      data[[paste0("idx", h)]] <- as.integer(rows)
      code <- c(code, sprintf("for(i in 1:%d){ center%d[i] <- meanY[idx%d[i]] }", m, h, h))
      center <- sprintf("center%d[]", h)
    }
    law <- if (is.null(tree)) c("drmmv_grouped", "grpUR", "grpLamR") else c("drmmv_tree", "grpParent", "grpLength")
    code <- c(code, sprintf(
      "obs%d[1:%d] ~ %s(%s, grpV%d[], grpZ%d[], grpS%d[], %s%d[], %s%d[], %s, %s, %s, %s)",
      h, m, law[1L], center, h, h, h, law[2L], h, law[3L], h, w0_node, w1_node, w2_node, w3_node))
  }
  list(data = data, code = code, working = NULL)
}

# A phylogenetic covariance holds the length that two species share on their
# paths from the root. Return the parent and branch length of every node, tips
# first and children before their parents, or NULL when R is not such a matrix.
.covariance_tree <- function(R) {
  G <- nrow(R)
  size <- max(diag(R))
  if (G < 3L || size <= 0 || min(R) < 0) return(NULL)
  merged <- stats::hclust(stats::as.dist(size - R), method = "single")
  depth <- c(diag(R), size - merged$height)
  parent <- integer(2L * G - 1L)
  for (i in seq_len(G - 1L)) {
    child <- merged$merge[i, ]
    parent[ifelse(child < 0, -child, G + child)] <- G + i
  }
  # Drop the root and inner nodes that lie on top of their parent.
  length <- depth - c(depth, 0)[ifelse(parent > 0, parent, 2L * G)]
  keep <- length > 1e-10 * size
  if (!all(keep[seq_len(G)] & length[seq_len(G)] > 1e-8 * size)) return(NULL)
  for (i in rev(which(!keep))) {
    parent[parent == i] <- parent[i]
  }
  kept <- which(keep)
  parent <- c(0L, match(seq_along(keep), kept))[parent + 1L][kept]
  tree <- list(parent = parent, length = length[kept])
  path <- diag(length(kept))
  for (i in rev(seq_along(kept))) if (parent[i] > 0L) path[i, ] <- path[i, ] + path[parent[i], ]
  tips <- path[seq_len(G), , drop = FALSE]
  if (max(abs(tcrossprod(sweep(tips, 2L, tree$length, "*"), tips) - R)) > 1e-9 * size) return(NULL)
  tree
}

# Fixed-V multivariate likelihood partitioned by connected blocks of V.
# Avoids dense N x N dmnorm when V is block-diagonal or diagonal.
.eig2_fixed_graph <- function(spec, code, data) {
  part <- spec$mv$partition
  if (length(part) == 1L && length(part[[1L]]) == length(spec$y) &&
      any(spec$V[row(spec$V) != col(spec$V)] != 0)) {
    e <- eigen(spec$V, symmetric = TRUE)
    m <- length(spec$y)
    data$obs1 <- as.numeric(spec$y)
    data$eigQ1 <- as.numeric(e$vectors)
    data$eigLam1 <- pmax(as.numeric(e$values), 0)
    data$eigU1 <- rep(0, m)
    code <- c(code, sprintf("obs1[1:%d] ~ drmmv_eig2(meanY[1:%d], eigQ1[], eigLam1[], eigU1[], 0, 0)", m, m))
    return(list(data = data, code = code,
                working = list(blocks = list(seq_along(spec$y)), covariance = spec$V, predictor = "meanY")))
  }
  has_Q <- integer(length(part))
  Q_all <- lam_all <- u_all <- numeric(0)
  for (h in seq_along(part)) {
    rows <- part[[h]]
    m <- length(rows)
    Vh <- spec$V[rows, rows, drop = FALSE]
    if (m == 1L) {
      data[[paste0("obs", h)]] <- as.numeric(spec$y[rows])
      code <- c(code, sprintf("obs%d ~ dnorm(meanY[%d], %.17g)", h, rows[1L], 1 / Vh[1L, 1L]))
      has_Q[h] <- 0L
      lam_all <- c(lam_all, Vh[1L, 1L])
      u_all <- c(u_all, 0)
      next
    }
    diag_V <- max(abs(Vh - diag(diag(Vh), m))) == 0
    if (diag_V) {
      Q_h <- 0
      lam_h <- diag(Vh)
      has_Q[h] <- 0L
    } else {
      e <- eigen(Vh, symmetric = TRUE)
      Q_h <- as.numeric(e$vectors)
      lam_h <- pmax(as.numeric(e$values), 0)
      has_Q[h] <- 1L
      Q_all <- c(Q_all, Q_h)
    }
    u_h <- numeric(m)
    lam_all <- c(lam_all, lam_h)
    u_all <- c(u_all, u_h)
    data[[paste0("obs", h)]] <- as.numeric(spec$y[rows])
    data[[paste0("eigQ", h)]] <- Q_h
    data[[paste0("eigLam", h)]] <- lam_h
    data[[paste0("eigU", h)]] <- u_h
    if (identical(rows, seq.int(rows[1L], rows[m]))) {
      rng <- sprintf("%d:%d", rows[1L], rows[m])
      code <- c(code, sprintf("obs%d[1:%d] ~ drmmv_eig2(meanY[%s], eigQ%d[], eigLam%d[], eigU%d[], 0, 0)",
                              h, m, rng, h, h, h))
    } else {
      data[[paste0("idx", h)]] <- as.integer(rows)
      code <- c(code,
        sprintf("for(i in 1:%d){ center%d[i] <- meanY[idx%d[i]] }", m, h, h),
        sprintf("obs%d[1:%d] ~ drmmv_eig2(center%d[], eigQ%d[], eigLam%d[], eigU%d[], 0, 0)",
                h, m, h, h, h, h))
    }
  }
  eig2_w <- list(has_Q = has_Q, Q = Q_all, lam = lam_all, u = u_all,
                 a = rep("", length(part)), b = rep("", length(part)))
  list(data = data, code = code,
       working = list(blocks = part, predictor = "meanY", eig2 = eig2_w))
}

# Exact rotated eigen-Woodbury fast path when every block satisfies
# M_h = V_h + a_h * I_m + b_h * 1_m 1_m^T with constant within-block scale,
# nonnegative intercept-only kernel weights, and positive-definite V_h.
# O(m) per block for diagonal V_h; O(m^2) when rotating dense V_h (zero Cholesky/inverse).
# Covers standard 2-component multilevel MV models (brma.mv, BMA.mv, bPET.mv, bPEESE.mv, BMA.mv_bycomp).
.eig2_graph <- function(spec, code, data) {
  if (!is.null(spec$scale) || isTRUE(spec$mv$singular) || !is.null(spec$mv$structure) ||
      any(!vapply(spec$mv$components, is.null, logical(1)))) return(NULL)
  if (!is.null(spec$component_scale)) {
    if (any(vapply(spec$component_scale$roots, function(r) length(r$ids) > 0L, logical(1)))) return(NULL)
    root_node <- vapply(spec$component_scale$roots, function(r) r$node, "")
    k_node <- root_node[spec$component_scale$kernel_root]
    sd_sq <- sprintf("pow(%s[1], 2)", k_node)
  } else {
    sd_sq <- rep("pow(spread[1], 2)", length(spec$mv$kernel))
  }
  part <- spec$mv$partition
  kernels <- spec$mv$kernel
  expr <- spec$mv$expr
  n_k <- length(kernels)
  a_exprs <- b_exprs <- character(length(part))
  for (h in seq_along(part)) {
    rows <- part[[h]]
    m <- length(rows)
    a_terms <- b_terms <- character()
    for (q in seq_len(n_k)) {
      K_sub <- kernels[[q]][rows, rows, drop = FALSE]
      mx <- max(abs(K_sub))
      if (mx == 0) next
      c0 <- K_sub[1L, 1L]
      tol <- 1e-13 * max(1, abs(c0))
      if (m == 1L || max(abs(K_sub - diag(c0, m))) <= tol) {
        if (c0 < 0) return(NULL)
        term <- if (abs(c0 - 1) <= tol) sprintf("%s * kernelWeight[%d]", sd_sq[q], q) else {
          sprintf("%.17g * %s * kernelWeight[%d]", c0, sd_sq[q], q)
        }
        a_terms <- c(a_terms, term)
      } else if (max(abs(K_sub - c0)) <= tol) {
        if (c0 < 0) return(NULL)
        term <- if (abs(c0 - 1) <= tol) sprintf("%s * kernelWeight[%d]", sd_sq[q], q) else {
          sprintf("%.17g * %s * kernelWeight[%d]", c0, sd_sq[q], q)
        }
        b_terms <- c(b_terms, term)
      } else {
        return(NULL)
      }
    }
    a_exprs[h] <- if (length(a_terms)) paste(a_terms, collapse = " + ") else "0"
    b_exprs[h] <- if (length(b_terms)) paste(b_terms, collapse = " + ") else "0"
  }

  code <- c(code, sprintf("kernelWeight[%d] <- %s", seq_along(expr), expr))
  uniq_a <- setdiff(unique(a_exprs), "0")
  uniq_b <- setdiff(unique(b_exprs), "0")
  a_node <- rep("0", length(part))
  b_node <- rep("0", length(part))
  a_ref <- rep("", length(part))
  b_ref <- rep("", length(part))
  for (i in seq_along(uniq_a)) {
    nm <- paste0("eigA", i)
    code <- c(code, sprintf("%s <- %s", nm, uniq_a[i]))
    hit <- a_exprs == uniq_a[i]
    a_node[hit] <- nm
    a_ref[hit] <- nm
  }
  for (i in seq_along(uniq_b)) {
    nm <- paste0("eigB", i)
    code <- c(code, sprintf("%s <- %s", nm, uniq_b[i]))
    hit <- b_exprs == uniq_b[i]
    b_node[hit] <- nm
    b_ref[hit] <- nm
  }

  has_Q <- integer(length(part))
  Q_all <- lam_all <- u_all <- numeric(0)
  for (h in seq_along(part)) {
    rows <- part[[h]]
    m <- length(rows)
    Vh <- spec$V[rows, rows, drop = FALSE]
    if (m == 1L) {
      data[[paste0("obs", h)]] <- as.numeric(spec$y[rows])
      var_expr <- sprintf("%.17g%s%s", Vh[1L, 1L],
                          if (a_node[h] == "0") "" else paste0(" + ", a_node[h]),
                          if (b_node[h] == "0") "" else paste0(" + ", b_node[h]))
      code <- c(code, sprintf("obs%d ~ dnorm(meanY[%d], 1 / (%s))", h, rows[1L], var_expr))
      has_Q[h] <- 0L
      lam_all <- c(lam_all, Vh[1L, 1L])
      u_all <- c(u_all, if (b_node[h] == "0") 0 else 1)
      next
    }
    diag_V <- max(abs(Vh - diag(diag(Vh), m))) == 0
    if (diag_V) {
      Q_h <- 0
      lam_h <- diag(Vh)
      u_h <- rep(1, m)
      has_Q[h] <- 0L
    } else {
      e <- eigen(Vh, symmetric = TRUE)
      Q_h <- as.numeric(e$vectors)
      lam_h <- pmax(as.numeric(e$values), 0)
      u_h <- as.numeric(crossprod(e$vectors, rep(1, m)))
      has_Q[h] <- 1L
      Q_all <- c(Q_all, Q_h)
    }
    lam_all <- c(lam_all, lam_h)
    u_all <- c(u_all, u_h)
    data[[paste0("obs", h)]] <- as.numeric(spec$y[rows])
    data[[paste0("eigQ", h)]] <- Q_h
    data[[paste0("eigLam", h)]] <- lam_h
    data[[paste0("eigU", h)]] <- u_h
    if (identical(rows, seq.int(rows[1L], rows[m]))) {
      rng <- sprintf("%d:%d", rows[1L], rows[m])
      code <- c(code, sprintf("obs%d[1:%d] ~ drmmv_eig2(meanY[%s], eigQ%d[], eigLam%d[], eigU%d[], %s, %s)",
                              h, m, rng, h, h, h, a_node[h], b_node[h]))
    } else {
      data[[paste0("idx", h)]] <- as.integer(rows)
      code <- c(code,
        sprintf("for(i in 1:%d){ center%d[i] <- meanY[idx%d[i]] }", m, h, h),
        sprintf("obs%d[1:%d] ~ drmmv_eig2(center%d[], eigQ%d[], eigLam%d[], eigU%d[], %s, %s)",
                h, m, h, h, h, h, a_node[h], b_node[h]))
    }
  }
  eig2_w <- list(has_Q = has_Q, Q = Q_all, lam = lam_all, u = u_all, a = a_ref, b = b_ref)
  list(data = data, code = code,
       working = list(blocks = part, predictor = "meanY", eig2 = eig2_w))
}

.covariance_graph <- function(spec, code, data) {
  expr <- spec$mv$expr
  kernels <- spec$mv$kernel
  comp_nodes <- if (!is.null(spec$component_scale)) {
    vapply(spec$component_scale$roots, function(root) root$node, "")[spec$component_scale$kernel_root]
  }
  # Deduplicate kernels sharing identical expression and scale node so structured
  # models (e.g. cs, ar, id) emit only unique weights instead of O(p^2) nodes.
  g_key <- if (is.null(comp_nodes)) expr else paste(comp_nodes, expr, sep = "\r")
  uniq_keys <- unique(g_key)
  gid <- match(g_key, uniq_keys)
  first_u <- match(uniq_keys, g_key)
  u_expr <- expr[first_u]
  u_comp <- if (!is.null(comp_nodes)) comp_nodes[first_u] else NULL
  M_u <- length(u_expr)
  u_members <- split(seq_along(expr), factor(gid, levels = seq_len(M_u)))

  code <- c(code, sprintf("kernelWeight[%d] <- %s", seq_len(M_u), u_expr))
  for (h in seq_along(spec$mv$partition)) {
    rows <- spec$mv$partition[[h]]
    size <- length(rows)
    key <- function(prefix) paste0(prefix, h)
    data[[key("obs")]] <- as.numeric(spec$y[rows])
    if (size == 1L) {
      r0 <- rows[1L]
      k_vals <- vapply(u_members, function(idx) {
        sum(vapply(kernels[idx], function(M) M[r0, r0], numeric(1)))
      }, numeric(1))
      if (is.null(u_comp)) {
        terms <- vapply(seq_len(M_u), function(u) {
          if (k_vals[u] == 0) "" else sprintf("pow(spread[%d], 2) * kernelWeight[%d] * %.17g", r0, u, k_vals[u])
        }, "")
      } else {
        terms <- vapply(seq_len(M_u), function(u) {
          if (k_vals[u] == 0) "" else sprintf("pow(%s[%d], 2) * kernelWeight[%d] * %.17g", u_comp[u], r0, u, k_vals[u])
        }, "")
      }
      terms <- terms[nzchar(terms)]
      var_expr <- paste(c(sprintf("%.17g", spec$V[r0, r0]), terms), collapse = " + ")
      code <- c(code,
        sprintf("cholBlock%d[1] <- sqrt(%s)", h, var_expr),
        sprintf("obs%d[1] ~ dnorm(meanY[%d], 1 / pow(cholBlock%d[1], 2))", h, r0, h))
      next
    }
    sub_u <- vector("list", M_u)
    active_u <- integer()
    for (u in seq_len(M_u)) {
      acc <- matrix(0, size, size)
      for (q in u_members[[u]]) {
        sub <- kernels[[q]][rows, rows, drop = FALSE]
        if (any(sub != 0)) acc <- acc + sub
      }
      if (any(acc != 0)) {
        sub_u[[u]] <- acc
        active_u <- c(active_u, u)
      }
    }
    contig <- identical(rows, seq.int(rows[1L], rows[size]))
    l_size <- as.integer(size * (size + 1L) / 2L)
    if (!length(active_u)) {
      L_v <- t(chol(spec$V[rows, rows, drop = FALSE]))
      Lt_v <- t(L_v)
      data[[paste0("cholBlock", h)]] <- as.numeric(Lt_v[row(Lt_v) <= col(Lt_v)])
    } else {
      data[[key("known")]] <- as.numeric(spec$V[rows, rows, drop = FALSE])
      data[[key("kernel")]] <- as.numeric(unlist(sub_u[active_u], use.names = FALSE))
      if (!contig || !is.null(u_comp)) {
        data[[key("idx")]] <- as.integer(rows)
      }
      if (length(active_u) == 1L) {
        w_arg <- sprintf("kernelWeight[%d]", active_u)
      } else if (identical(active_u, seq_len(M_u))) {
        w_arg <- "kernelWeight[]"
      } else if (identical(active_u, seq.int(active_u[1L], active_u[length(active_u)]))) {
        w_arg <- sprintf("kernelWeight[%d:%d]", active_u[1L], active_u[length(active_u)])
      } else {
        for (p_idx in seq_along(active_u)) {
          code <- c(code, sprintf("blkW%d[%d] <- kernelWeight[%d]", h, p_idx, active_u[p_idx]))
        }
        w_arg <- sprintf("blkW%d[]", h)
      }
      if (is.null(u_comp)) {
        if (contig) {
          sd_arg <- sprintf("spread[%d:%d]", rows[1L], rows[size])
        } else {
          code <- c(code, sprintf("for(i in 1:%d){ sdBlock%d[i] <- spread[idx%d[i]] }", size, h, h))
          sd_arg <- sprintf("sdBlock%d[]", h)
        }
      } else {
        for (p_idx in seq_along(active_u)) {
          off <- as.integer((p_idx - 1L) * size)
          code <- c(code, sprintf("for(i in 1:%d){ sdBlock%d[i + %d] <- %s[idx%d[i]] }",
                                  size, h, off, u_comp[active_u[p_idx]], h))
        }
        sd_arg <- sprintf("sdBlock%d[]", h)
      }
      code <- c(code, sprintf("cholBlock%d[1:%d] <- rmblockchol(known%d[], %s, kernel%d[], %s)",
                              h, l_size, h, w_arg, h, sd_arg))
    }
    if (contig) {
      rng <- sprintf("%d:%d", rows[1L], rows[size])
      code <- c(code, sprintf("obs%d[1:%d] ~ drmmvchol(meanY[%s], cholBlock%d[])", h, size, rng, h))
    } else {
      if (is.null(data[[key("idx")]])) data[[key("idx")]] <- as.integer(rows)
      code <- c(code,
        sprintf("for(i in 1:%d){ center%d[i] <- meanY[idx%d[i]] }", size, h, h),
        sprintf("obs%d[1:%d] ~ drmmvchol(center%d[], cholBlock%d[])", h, size, h, h))
    }
  }
  working <- list(blocks = spec$mv$partition, predictor = "meanY", rotation = data$rotate,
                  covariance = sprintf("cholBlock%d[]", seq_along(spec$mv$partition)), cholesky = TRUE)
  list(data = data, code = code, working = working)
}

.classes <- function(spec) {
  if (spec$constructor == "RoBMA") return(c("RoBMA", "brma"))
  base <- if (spec$family != "normal") "brma.glmm" else "brma.norm"
  name <- if (spec$constructor %in% c("BMA","brma")) paste0(spec$kind,".norm") else spec$constructor
  unique(c(name, if (spec$averaged) "RoBMA", if (!is.null(spec$mv)) "brma.mv", base, "brma"))
}

.new_analysis <- function(spec, fit, results = list()) {
  population <- BayesTools::bt_samples(fit$population)
  draws <- as.matrix(population)
  info <- bt_sample_info(population)
  events <- fit$events
  if (!is.null(spec$bias)) {
    branch <- draws[, "bias_indicator"]
    if (!all(branch %in% seq_along(spec$bias$kind))) .invalid("Invalid fitted bias indicator.")
    events <- cbind(events, bias = spec$bias$alternative[branch])
  }
  record <- bt_record("analysis_record", c(spec, list(fit = fit, spec = spec, population = population, draws = draws, events = events,
    source = fit$source, chain = info$chain, iteration = info$iteration, results = results)))
  classes <- .classes(spec)
  out <- bt_record(classes[1L], list(schema = 2L, analysis = record))
  class(out) <- classes
  out
}

.analysis <- function(object, allow_prior = FALSE) {
  if (!is.environment(object) || !environmentIsLocked(object) || !identical(object$schema, 2L) ||
      !inherits(object$analysis, "analysis_record") || !environmentIsLocked(object$analysis) ||
      is.null(object$analysis$layout) || !identical(object$analysis$source, object$analysis$fit$source)) {
    stop(errorCondition("Refit this analysis with the matched BayesTools and RoBMA builds.",
                        class = "RoBMA_refit_required", call = NULL))
  }
  if (is.null(object$analysis$fit) && !allow_prior) .invalid("Fit the model before requesting posterior results.")
  object$analysis
}

.fit_request <- function(kind, call, env) {
  spec <- .resolve(kind, call, env)
  if (spec$only_data) return(structure(spec$raw_data, class = c("RoBMA_data","data.frame")))
  spec$sampler_policy <- .sampler_policy(spec)
  spec$bias_graph <- .bias_code(spec$bias,spec$sampler_policy)
  spec$random_backend <- .random_backend(spec)
  if (!is.null(spec$selection) && !is.null(spec$random_backend)) {
    spec$selection$coordinates <- .selection_coordinates(spec)
    spec$random_monitors <- spec$selection$coordinates$monitor
  } else {
    spec$random_monitors <- if (!is.null(spec$random_backend)) {
      spec$.cached_random_graph <- .random_graph(spec)
      spec$.cached_random_graph$monitor
    } else .gaussian_intercept_monitors(spec)
  }
  graph <- .compile(spec)
  spec$.cached_random_graph <- NULL
  spec$model <- graph$model
  if (length(spec$bias_graph$odds)) {
    spec$bias$odds <- spec$bias_graph$odds
    spec$bias$odds_by_branch <- spec$bias_graph$odds_by_branch
    spec$model <- BayesTools::bt_model_add_monitors(spec$model, spec$bias$odds)
  }
  spec <- .declare_samplers(spec, graph$working)
  spec$nested_weights <- spec$bias_graph$nested_weights
  spec$bias_graph <- NULL
  spec$layout <- .draw_layout(spec, spec$model)
  if (spec$only_priors) {
    a <- bt_record("analysis_record", c(spec, list(fit = NULL, source = NULL)))
    out <- bt_record("only_priors.brma", list(schema = 2L, analysis = a))
    class(out) <- c("only_priors.brma", .classes(spec))
    return(out)
  }
  controls <- spec$controls
  if (length(spec$random_backend)) controls$inits <- .centered_starts(spec)
  controls$worker_output <- RoBMA.get_option("jags.worker_output")
  controls$module_control <- .selection_lifecycle(spec)
  req_modules <- unique(c(spec$model$modules,
                          if (!is.null(spec$selection) || !is.null(spec$random_backend)) "RoBMA",
                          if (length(spec$sampler_plan)) "BayesTools"))
  if (length(req_modules)) controls$modules <- req_modules
  controls$cores <- if (spec$parallel) .cores(spec$cores, controls$chains) else 1L
  start <- Sys.time()
  if (spec$autofit) {
    spec$autofit_control <- .autofit_settings(spec$autofit_control)
    fit <- .autofit_initial(spec, controls, start)
  } else fit <- do.call(bt_fit, c(list(model = spec$model), controls))
  object <- .new_analysis(spec, fit)
  if (spec$autofit) object <- .extend_until(object, spec$autofit_control, start, controls$cores)
  .check_chains(.analysis(object), spec$checks)
  .check_sampler(object)
  .autocompute(object)
}

.spec <- function(record) record$spec

.with_result <- function(object, name, value) {
  a <- .analysis(object)
  results <- a$results
  results[[name]] <- value
  .same_population(object, .spec(a), a$fit, results = results)
}

.cores <- function(cores, chains) {
  if (is.null(cores)) cores <- min(chains, RoBMA.get_option("max_cores"))
  if (!.positive(cores) || cores != floor(cores)) .invalid("Use a positive integer core count.")
  as.integer(min(chains, cores))
}

# Follow the public automatic extension policy in retained draws per chain.
.extension_draws <- function(n, growth) {
  target <- round(as.double(n) * (growth - 1) * 1.1, 6)
  max(1000, min(ceiling(target / 100), floor(2 * n / 100)) * 100)
}

.extend_until <- function(object, controls, start = Sys.time(), cores = 1L) {
  thresholds <- controls[intersect(names(controls),names(formals(set_convergence_checks)))]
  force(start)
  for (i in seq_len(controls$max_extend)) {
    a <- .analysis(object)
    check <- .check_chains(a, thresholds, report = FALSE)
    if (!length(check$failed) || .time_exhausted(start, controls)) break
    n <- controls$sample_extend
    if (identical(n, "auto")) {
      n <- .extension_draws(a$fit$execution$sample, check$growth)
    }
    object <- .new_analysis(a$spec, bt_refit(a$fit, n, a$controls$adapt, cores = cores,
      worker_output = RoBMA.get_option("jags.worker_output"), module_control = .selection_lifecycle(a)))
  }
  object
}

update.brma <- function(object, formula. = NULL, ..., sample_extend = NULL, adapt = NULL,
                        slab = NULL, autofit_control = NULL, convergence_checks = NULL,
                        recompute = c("all", "drop"), parallel = NULL, cores = NULL,
                        silent = NULL, evaluate = TRUE) {
  a <- .analysis(object)
  .no_dots(...)
  recompute <- match.arg(recompute)
  if (!is.null(formula.) || !isTRUE(evaluate)) .unsupported("Changing the fitted model in update()")
  spec <- a$spec
  if (!is.null(convergence_checks)) {
    checks <- .merge_controls(spec$checks, convergence_checks)
    if (!all(names(checks) %in% names(formals(set_convergence_checks)))) .invalid("Unknown convergence setting.")
    spec$checks <- do.call(set_convergence_checks, checks)
  }
  if (!is.null(slab)) {
    if (length(slab) != length(a$y)) .invalid("Supply one label per estimate.")
    spec$slab <- as.character(slab)
  }
  fit <- a$fit
  if (!is.null(parallel)) spec$parallel <- .flag(parallel, "parallel")
  if (!is.null(cores)) spec$cores <- .cores(cores, length(fit$execution$chains))
  if (!is.null(silent)) spec$controls$silent <- .flag(silent, "silent")
  workers <- if (spec$parallel) .cores(spec$cores, length(fit$execution$chains)) else 1L
  if (!is.null(autofit_control) || !is.null(sample_extend)) {
    settings <- .merge_controls(spec$autofit_control,autofit_control)
    if (!is.null(sample_extend)) settings$sample_extend <- sample_extend
    spec$autofit_control <- .autofit_settings(settings)
  }
  if (!is.null(sample_extend)) {
    if (identical(sample_extend, "auto")) {
      settings <- spec$autofit_control
      thresholds <- settings[intersect(names(settings), names(formals(set_convergence_checks)))]
      check <- .check_chains(a, thresholds, report = FALSE)
      sample_extend <- .extension_draws(fit$execution$sample, check$growth)
    }
    fit <- bt_refit(fit, sample_extend, if (is.null(adapt)) spec$controls$adapt else adapt, cores = workers,
                    silent = spec$controls$silent, worker_output = RoBMA.get_option("jags.worker_output"),
                    module_control = .selection_lifecycle(spec))
  } else {
    if (!is.null(adapt)) .invalid("An adaptation override requires sample_extend.")
    fresh <- .same_population(object, spec, fit)
    if (!is.null(convergence_checks)) .check_chains(.analysis(fresh),spec$checks)
    return(fresh)
  }
  fresh <- .new_analysis(spec, fit)
  .check_chains(.analysis(fresh), spec$checks)
  .check_sampler(fresh)
  if (recompute == "all") {
    fresh <- .refresh_evidence(fresh, a$results)
    if (inherits(object, "zplot_brma")) fresh <- .refresh_zplot(object, fresh)
  }
  fresh
}

print.RoBMA_data <- function(x, n = 6, ...) {
  print.data.frame(utils::head(as.data.frame(x),n), ...)
  invisible(x)
}

# Orthogonal rotation preserves the likelihood's reference measure. The
# single-kernel generalized diagonalization (T_h = P_h^T L_h^-1) adds a
# data-only constant Jacobian |det L_h|^-1 (exact for MCMC; post-fit
# likelihood consumers evaluate the original covariance directly).
.rotated_graph <- function(spec, code, data) {
  K <- spec$mv$kernel
  n <- length(spec$y)
  decompose <- function(V) {
    e <- eigen(V,symmetric=TRUE)
    if (spec$mv$singular) {
      tolerance <- max(e$values) * length(e$values) * .Machine$double.eps * 10
      e$values[abs(e$values)<=tolerance] <- 0
    }
    e
  }
  if (!length(K) || (length(K)==1L && identical(spec$mv$expr,"1") &&
                     all(K[[1L]]==diag(K[[1L]][1L,1L],n)))) {
    e <- decompose(spec$V)
    data$rotate <- t(e$vectors)
    data$eigenvalue <- e$values
    data$rotated <- drop(data$rotate %*% spec$y)
    data$extra <- if (length(K)) K[[1L]][1L,1L] else 0
    code <- c(sub("meanY","unrotated",code,fixed=TRUE), "for(i in 1:N){",
              "meanY[i] <- inprod(rotate[i,],unrotated[])",
              "whiteVar[i] <- eigenvalue[i]+extra*tau^2",
              "rotated[i] ~ dnorm(meanY[i],1/whiteVar[i])","}")
    return(list(code=code, data=data,
                working=list(blocks=as.list(seq_len(n)), rotation=data$rotate, predictor="meanY",
                             covariance=sprintf("whiteVar[%d]",seq_len(n)))))
  }
  # Single-kernel generalized diagonalization for PD V: T_h = P_h^T L_h^-1 gives
  # T_h (V_h + a K_h) T_h^T = I + a Delta_h with constant Jacobian |det L_h|^-1.
  if (length(K) == 1L && !isTRUE(spec$mv$singular)) {
    T_mat <- matrix(0, n, n)
    delta <- numeric(n)
    for (rows in spec$mv$partition) {
      L <- t(chol(spec$V[rows, rows, drop = FALSE]))
      Kh <- K[[1L]][rows, rows, drop = FALSE]
      S <- forwardsolve(L, t(forwardsolve(L, t(Kh))))
      S <- 0.5 * (S + t(S))
      e <- eigen(S, symmetric = TRUE)
      T_mat[rows, rows] <- crossprod(e$vectors, forwardsolve(L, diag(length(rows))))
      delta[rows] <- pmax(e$values, 0)
    }
    data$rotate <- T_mat
    data$genEig <- delta
    data$rotated <- drop(T_mat %*% spec$y)
    code <- c(sub("meanY", "unrotated", code, fixed = TRUE),
              sprintf("genScale <- pow(tau, 2) * (%s)", spec$mv$expr[1L]),
              "for(i in 1:N){",
              "meanY[i] <- inprod(rotate[i,], unrotated[])",
              "whiteVar[i] <- 1 + genEig[i] * genScale",
              "rotated[i] ~ dnorm(meanY[i], 1 / whiteVar[i])", "}")
    return(list(code = code, data = data,
                working = list(blocks = as.list(seq_len(n)), rotation = T_mat, predictor = "meanY",
                               covariance = sprintf("whiteVar[%d]", seq_len(n)))))
  }
  Q <- diag(n)
  for (rows in spec$mv$partition) {
    e <- decompose(spec$V[rows,rows,drop=FALSE])
    Q[rows,rows] <- t(e$vectors)
    spec$V[rows,rows] <- diag(e$values,length(rows))
    for (j in seq_along(K)) {
      B <- K[[j]][rows,rows,drop=FALSE]
      spec$mv$kernel[[j]][rows,rows] <- crossprod(e$vectors,B %*% e$vectors)
    }
  }
  spec$y <- drop(Q %*% spec$y)
  data$rotate <- Q
  code <- c(sub("meanY","unrotated",code,fixed=TRUE),
            "for(i in 1:N){ meanY[i] <- inprod(rotate[i,],unrotated[]) }")
  .covariance_graph(spec,code,data)
}

.sampling_factor <- function(spec) {
  if (!is.null(spec$mv$factor)) {
    if (!length(spec$mv$kernel) && any(spec$mv$factor$diagonal <= 0)) {
      .invalid("Latent sampling needs a positive conditional variance on every estimate.")
    }
    return(spec$mv$factor)
  }
  e <- eigen(spec$V, symmetric = TRUE)
  d <- if (spec$mv$singular) 0 else min(e$values) / 2
  positive <- e$values > d
  list(diagonal = rep(d, length(spec$y)),
       loading = sweep(e$vectors[,positive,drop=FALSE], 2L, sqrt(e$values[positive] - d), "*"))
}

.gaussian_intercept_monitors <- function(spec) {
  mv <- spec$mv
  if (length(mv$blocks) != 1L || !is.null(mv$structure) || !is.null(spec$component_scale) ||
      .selected(spec) || any(spec$V[row(spec$V) != col(spec$V)] != 0)) return(character())
  if (!mv$controls[[1L]]$monitor$latent) return(character())
  ids <- as.integer(mv$terms[[1L]])
  if (!all(mv$blocks[[1L]] == outer(ids,ids,"=="))) return(character())
  j <- seq_len(max(ids))
  label <- sprintf("mu__xREx__%s_xRE_Zx[%d,1]", names(mv$terms)[1L], j)
  setNames(paste0("conditionalZ", j), label)
}

# Updating metadata or removing an accelerator leaves the inferential
# population, source key, diagnostics and detached plot design intact.
.same_population <- function(object, spec, fit, results = NULL) {
  a <- .analysis(object)
  if (!identical(fit$source, a$source)) .invalid("The fitted population changed.")
  if (is.null(results)) results <- a$results
  fresh <- .new_analysis(spec, fit, results)
  if (!inherits(object, "zplot_brma")) return(fresh)
  out <- BayesTools::bt_record("zplot_brma", list(schema = object$schema, analysis = fresh$analysis, zplot = object$zplot))
  class(out) <- class(object)
  out
}

.merge_controls <- function(previous, changes) {
  if (is.null(previous)) previous <- list()
  if (is.null(changes)) return(previous)
  if (!is.list(changes) || (length(changes) && (is.null(names(changes)) || anyNA(names(changes)) ||
      any(!nzchar(names(changes))) || anyDuplicated(names(changes))))) .invalid("Use named control values.")
  previous[names(changes)] <- changes
  previous
}
