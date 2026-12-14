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
  if (is.null(spec$scale) && is.null(spec$component_scale)) code <- c(code, "for(i in 1:N){ spread[i] <- tau }")
  if (!is.null(spec$selection)) {
    graph <- .selection_graph(spec)
    coordinates <- spec$selection$coordinates
    model <- BayesTools::bt_regression(spec$design, c(code, coordinates$code, graph$code), c(data, graph$data),
      spec$priors, spec$nulls, c(bias$monitor, coordinates$monitor), scale = spec$scale,
      auxiliary = latent$laws, component_scales = spec$component_scale$roots, auxiliary_charts = coordinates$charts, aliases = aliases)
    return(list(model=model, working=graph$working))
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
    loading <- sprintf("spread[i] * sqrt(%s)", between)
    working <- list(predictor="linear", loading=loading, membership="membership[]",
                    innovations=paste0("auxiliary",latent$indices$gamma))
    code <- c(code, "for(i in 1:N){",
      sprintf("  linear[i] <- eta[i] + %s * gamma[membership[i]]", loading),
      sprintf("  within[i] <- spread[i] * sqrt(%s)", within), "}")
  } else {
    code <- c(code, "for(i in 1:N){ linear[i] <- eta[i]; within[i] <- spread[i] }")
  }
  if (!is.null(spec$weights)) {
    data$power <- spec$weights
    data$zeros <- numeric(length(spec$y))
  }
  if (spec$family != "normal") {
    data <- c(data, as.list(spec$counts))
    code <- c(code, .count_graph(spec$family, !is.null(spec$weights)))
  } else if (!.selected(spec) && !is.null(spec$V) && (length(spec$mv$blocks) || any(spec$V[row(spec$V) != col(spec$V)] != 0))) {
    graph <- if (!is.null(spec$random_backend)) .random_graph(spec) else .multivariate_graph(spec)
    working <- graph$working
    bias$monitor <- c(bias$monitor, graph$monitor)
    code <- c(code, graph$code)
    data <- c(data, graph$data)
  } else {
    data$se <- spec$se
    code <- c(code, "for(i in 1:N){ prec[i] <- 1 / (se[i]^2 + within[i]^2) }")
    if (!is.null(spec$weights) && .selected(spec) && !all(spec$bias$exempt)) {
      obs <- .observation_code(spec$bias, spec$y, spec$se, powered = TRUE)
      data <- c(data, obs$data)
      code <- c(code, obs$code)
    } else if (!is.null(spec$weights)) {
      data$y <- spec$y
      mean <- "linear[i]"
      if (!is.null(spec$bias)) {
        data$eligible <- as.numeric(!spec$bias$exempt)
        mean <- sprintf("linear[i] + %d * eligible[i] * (PET * se[i] + PEESE * se[i]^2)", spec$bias$sign)
      }
      # Relative to the known upper bound 1/(sqrt(2*pi)*se_i).
      code <- c(code, "for(i in 1:N){", paste0("weightedMean[i] <- ", mean),
        "zeros[i] ~ dpois(0.5 * power[i] * (log(1 + (within[i]/se[i])^2) + (y[i] - weightedMean[i])^2 * prec[i]))", "}")
    } else {
      obs <- .observation_code(spec$bias, spec$y, spec$se)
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
                            scale = spec$scale, auxiliary = latent$laws, component_scales = spec$component_scale$roots, aliases = aliases)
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
    data$y <- spec$y
    data$fixedPrecision <- chol2inv(chol(spec$V))
    return(list(data = data, code = c(code,"y[1:N] ~ dmnorm(meanY[],fixedPrecision[,])"),
                working = list(blocks=list(seq_along(spec$y)), covariance=spec$V, predictor="meanY")))
  }
  .covariance_graph(spec, code, data)
}

.covariance_graph <- function(spec, code, data) {
  expr <- spec$mv$expr
  code <- c(code,sprintf("kernelWeight[%d] <- %s",seq_along(expr),expr))
  for (h in seq_along(spec$mv$partition)) {
    rows <- spec$mv$partition[[h]]
    size <- length(rows)
    key <- function(prefix) paste0(prefix, h)
    data[[key("obs")]] <- spec$y[rows]
    data[[key("idx")]] <- rows
    data[[key("known")]] <- spec$V[rows,rows,drop=FALSE]
    data[[key("kernel")]] <- array(unlist(lapply(spec$mv$kernel, function(M) M[rows,rows,drop=FALSE])),
                                    c(size,size,length(expr)))
    if (is.null(spec$component_scale)) {
      field <- sprintf("spread[idx%d[i]]*spread[idx%d[j]]*inprod(kernelWeight[], kernel%d[i,j,])", h,h,h)
    } else {
      nodes <- vapply(spec$component_scale$roots, function(root) root$node, "")
      node <- nodes[spec$component_scale$kernel_root]
      field <- paste(sprintf("%s[idx%d[i]]*%s[idx%d[j]]*kernelWeight[%d]*kernel%d[i,j,%d]",
                             node,h,node,h,seq_along(node),h,seq_along(node)),collapse=" + ")
    }
    # Refer to local indices only. Each block contains a complete set
    # of observations whose joint law is independent of every other block.
    code <- c(code, sprintf("for(i in 1:%d){",size),
              sprintf("  center%d[i] <- meanY[idx%d[i]]",h,h),
              sprintf("  for(j in 1:%d){",size),
              sprintf("    total%d[i,j] <- known%d[i,j] + %s", h,h,field),
              "  }","}")
    code <- c(code, if (size==1L) {
      sprintf("obs%d[1] ~ dnorm(center%d[1],1/total%d[1,1])",h,h,h)
    } else c(sprintf("precBlock%d[1:%d,1:%d] <- inverse(total%d[,])",h,size,size,h),
             sprintf("obs%d[1:%d] ~ dmnorm(center%d[],precBlock%d[,])",h,size,h,h)))
  }
  working <- list(blocks=spec$mv$partition, predictor="meanY", rotation=data$rotate,
                  covariance=sprintf("total%d[,]", seq_along(spec$mv$partition)))
  list(data=data, code=code, working=working)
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
    spec$random_monitors <- if (!is.null(spec$random_backend)) .random_graph(spec)$monitor else .gaussian_intercept_monitors(spec)
  }
  graph <- .compile(spec)
  spec$model <- graph$model
  if (length(spec$bias_graph$odds)) {
    spec$bias$odds <- spec$bias_graph$odds
    fields <- as.list.environment(spec$model, all.names=TRUE)
    fields$monitor <- c(fields$monitor,spec$bias$odds)
    if (anyDuplicated(fields$monitor)) .invalid("Duplicate weight monitor.")
    spec$model <- bt_record("bt_model",fields)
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
  if (!is.null(spec$selection) || !is.null(spec$random_backend)) controls$modules <- "RoBMA"
  if (length(spec$sampler_plan)) controls$modules <- c(controls$modules,"BayesTools")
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
  .new_analysis(.spec(a), a$fit, results)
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

plot_models <- function(x, ...) UseMethod("plot_models")
plot_diagnostic <- function(x, ...) UseMethod("plot_diagnostic")
print.RoBMA_data <- function(x, n = 6, ...) {
  print.data.frame(utils::head(as.data.frame(x),n), ...)
  invisible(x)
}

# Orthogonal rotation preserves the likelihood's reference measure. A
# general random covariance must rotate with the outcome and location.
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
              "rotated[i] ~ dnorm(meanY[i],1/(eigenvalue[i]+extra*tau^2))","}")
    return(list(code=code, data=data,
                working=list(blocks=as.list(seq_len(n)), rotation=data$rotate, predictor="meanY",
                             covariance=sprintf("eigenvalue[%d]+extra*tau^2",seq_len(n)))))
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
.same_population <- function(object,spec,fit) {
  a <- .analysis(object)
  if (!identical(fit$source,a$source)) .invalid("The fitted population changed.")
  fresh <- .new_analysis(spec,fit,a$results)
  if (!inherits(object,"zplot_brma")) return(fresh)
  out <- BayesTools::bt_record("zplot_brma",list(schema=object$schema,analysis=fresh$analysis,zplot=object$zplot))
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
