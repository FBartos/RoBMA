# Sampling decisions refer to declarations, never to the names of
# sampled columns or a reconstruction of a JAGS expression.
.sampler_policy <- function(spec) {
  opt <- RoBMA.options()
  keys <- c("selection.sampler","sampler.gates","sampler.blocks","sampler.joint",
            "sampler.nested.weights","sampler.probabilities","selection.coarse_grid",
            "selection.coarse_min_acceptance","selection.coarse_max_rules")
  policy <- opt[keys]
  policy$all_sources_conditioned <- isTRUE(spec$selection$sampling) && !length(spec$selection$integrated)
  policy
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Coordinates of a sampler declaration
#'
#' Match each site to its prior and its contribution to the predictor.
#'
#' @section Model and estimand of coordinates of a sampler declaration:
#' Conditional on the recorded gates and bias label, parameters have the laws in
#' `model$sites` and `bias_graph`. A declared innovation has an independent
#' standard normal prior. A signed slope \eqn{b} contributes \eqn{b d_i}, with
#' `sign` included in \eqn{d_i}.
#'
#' @section Derivation:
#' 1. Read the stored terms, gates and active levels. Use `bt_sampler_scale()` for
#'    a proposal width when available.
#' 2. For PET set \eqn{d_i=\mathrm{sign}\,s_i} and for PEESE use
#'    \eqn{\mathrm{sign}\,s_i^2}. Set exempt entries to zero. The intercept
#'    displacement per unit slope is the row average `shift`.
#' 3. Identify independent normal auxiliaries from `latent$indices`. Leave sampling
#'    contexts and physical random coefficient charts to their own samplers.
#'
#' @section What must not change:
#' Widths and shifts guide proposals only. The graph supplies the likelihood and
#' prior probabilities.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-bias-model-jumps.R`
#' @noRd
.sampler_sites <- function(spec) {
  model <- spec$model
  z <- list()
  for (site in model$sites) {
    id <- site$id
    gate <- is.null(site$law)
    key <- if (gate) id else model$groups[[id]]
    location <- key %in% spec$design$terms
    role <- if (gate) "indicator" else if (location) {
      if (key=="intercept") "intercept" else "coefficient"
    } else if (id=="tau") "scale" else "parameter"
    width <- if (gate) 1 else BayesTools::bt_sampler_scale(site$law)
    if (is.null(width)) next
    z[[site$node]] <- list(node=site$node,id=id,term=key,role=role,gate=site$gate,
      active=site$active,scale=width,dimension=1L,distribution=if (gate) "bernoulli" else site$law$distribution)
  }
  for (entry in spec$bias_graph$samplers) {
    if (entry$role=="bias_slope") {
      kind <- if (length(entry$active)) spec$bias$kind[entry$active[1L]] else spec$bias$kind[1L]
      entry$shift <- spec$bias$sign * mean((!spec$bias$exempt)*spec$se^if (kind=="PET") 1 else 2)
    }
    if (entry$role=="branch" && !is.null(spec$bias$prior)) {
      entry$prior_probs <- spec$bias$prior
    }
    z[[entry$node]] <- entry
  }
  # The physical coefficient charts have a different conditional law.
  # Only direct independent innovations admit an inverse rescaling.
  if (is.null(spec$random_backend) && spec$family=="normal") {
    for (field in names(spec$latent$indices)) {
      if (field=="samplingContext") next
      for (j in spec$latent$indices[[field]]) {
        node <- paste0("auxiliary",j)
        z[[node]] <- list(node=node,term=field,role="innovation",scale=1,
                          dimension=1L,distribution="normal")
      }
    }
  }
  if (!spec$sampler_policy$sampler.gates) {
    for (key in names(z)) z[[key]]$active <- NULL
  }
  z
}

# A normal-to-normal map for all coefficients of one gated term.
# Supply the working precision and current predictor as graph parents.
# They are used for proposing only. The final density is always the
# one specified by the fitted model, including any selection weights.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Transport of a gated location term
#'
#' Pass one reversible working regression to a gate update.
#'
#' @section Model and estimand of transport of a gated location term:
#' Given the other nodes, let \eqn{b\sim N(m,D)} be an unbounded slab with a zero
#' spike. For working response `y`, design `X`, precision \eqn{P} and offset
#' \eqn{o}, the open predictor is \eqn{o+Xb}. The target uses the fitted
#' observation law.
#'
#' @section Derivation:
#' 1. Freeze the columns of the fitted design and supply the same offset for both
#'    gate states. For a mean-centered chart reconstruct the fixed predictor. Apply
#'    any rotation to both `y` and `X`.
#' 2. In the Gaussian working law, completing the square gives precision
#'    \eqn{H=D^{-1}+X^\top P X} and mean \eqn{H^{-1}(D^{-1}m+X^\top P(y-o))}. The
#'    working fields encode powers, variances, blocks or additional innovations.
#' 3. Matching standardized coordinates from the prior to this normal contributes
#'    \eqn{|H|^{-1/2}|D|^{-1/2}} to the open mass. The reverse uses the reciprocal.
#'    The full graph corrects the working law.
#'
#' @section What must not change:
#' Do not transport multiplied or aliased slopes as direct columns. The centered
#' latent prior and selection factors stay in the target.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-bias-model-jumps.R` and
#' `tests/testthat/test-stage-b-samplers.R`
#' and `maths/checks/sampler-plan.py`
#' @noRd
.location_transport <- function(spec, sites, groups, working) {
  model <- spec$model
  if (length(model$modifiers) || length(model$aliases)) return(sites)
  ids <- model$design$ids
  # The working offset must be unchanged in both directions. In a
  # mean-centered block the observation predictor subtracts a coefficient
  # that also enters the latent prior. Use only the fixed predictor for
  # proposing in that chart. Both factors remain in the acceptance ratio.
  centered_mean <- any(vapply(spec$random_backend, function(block) {
    identical(block$mode, "mean_centered")
  }, logical(1)))
  for (group in groups) {
    if (!group$method %in% c("LocationBlock","JointCluster","IndependentBiasJoint")) next
    for (gate in intersect(group$nodes,unname(model$gates))) {
      members <- Filter(function(s) identical(s$gate,gate) && identical(s$active,1L) &&
                          s$id %in% ids,sites[group$nodes])
      if (!length(members)) next
      keys <- unname(vapply(members,function(s) s$id,""))
      normal <- vapply(model$priors[keys],function(p) p$distribution=="normal" &&
                         p$lower == -Inf && p$upper == Inf,logical(1))
      zero <- vapply(model$nulls[keys],function(p) p$distribution=="point" && p$lower==0,logical(1))
      if (!all(normal & zero)) next
      for (j in seq_along(members)) {
        law <- model$priors[[keys[j]]]
        sites[[members[[j]]$node]]$transport <- c(law$parameters$mean,law$parameters$sd,j)
      }
      scalar <- is.null(spec$selection) && !length(spec$mv$blocks) && is.null(spec$V)
      spread_node <- if (!scalar && is.null(spec$component_scale)) {
        if (is.null(spec$scale)) "tau" else "spread[]"
      } else FALSE
      fixed_design <- NULL
      if (centered_mean && is.null(spec$selection)) {
        fixed_design <- list(
          X = unname(model$design$matrix),
          terms = lapply(seq_along(ids), function(col) {
            id <- ids[col]
            law <- model$priors[[id]]
            if (all(model$design$matrix[, col] == 0)) {
              list(is_fixed = TRUE, value = 0)
            } else if (identical(law$distribution, "point") && !id %in% names(model$nulls)) {
              list(is_fixed = TRUE, value = law$parameters$location)
            } else {
              list(is_fixed = FALSE, node = unname(model$bindings[[id]]))
            }
          })
        )
      }
      scalar_pred <- if (!is.null(spec$bias) && spec$family == "normal") "obsMean" else "linear"
      sites[[gate]]$working <- list(
        y=spec$y, X=model$design$matrix[,keys,drop=FALSE],
        weight=if (is.null(spec$weights)) rep(1,length(spec$y)) else spec$weights,
        se=if (!scalar) spec$se, spread=spread_node,
        predictor=if (scalar) scalar_pred else "eta",
        fixed_design=fixed_design)
      if (length(working$innovations) && all(working$innovations %in% group$nodes)) {
        w <- sites[[gate]]$working
        w$loading <- working$loading
        w$membership <- working$membership
        if (!is.null(working[["prec_blocks"]])) w$prec_blocks <- working[["prec_blocks"]]
        if (!is.null(working$blocks) && is.null(spec$weights) && !centered_mean) {
          w$blocks <- working$blocks
          w$covariance <- working$covariance
        }
        w$se <- NULL
        w$predictor <- working$predictor
        w$fixed_design <- NULL
        sites[[gate]]$working <- w
      } else if (length(working$blocks) && is.null(spec$weights) && !centered_mean) {
        w <- sites[[gate]]$working
        if (!is.null(working$rotation)) {
          w$X <- working$rotation %*% w$X
          w$y <- drop(working$rotation %*% w$y)
        }
        w$blocks <- working$blocks
        w$covariance <- working$covariance
        if (!is.null(working$eig2)) w$eig2 <- working$eig2
        if (isTRUE(working$cholesky)) w$cholesky <- TRUE
        w$predictor <- working$predictor
        w$fixed_design <- NULL
        sites[[gate]]$working <- w
      } else if (!is.null(working[["prec"]]) && is.null(spec$weights) && !centered_mean) {
        w <- sites[[gate]]$working
        w$se <- NULL
        w$predictor <- working$predictor
        w$fixed_design <- NULL
        sites[[gate]]$working <- w
      }
    }
  }
  sites
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' When to use auxiliary observations for selection
#'
#' Chooses a correction for `.sampler_groups()` from the declared model.
#'
#' @section Model and estimand of the selection sampler:
#' Given the retained effects, `.selection_graph()` uses Gaussian blocks
#' with mean \eqn{m} and covariance \eqn{C=V+\sum_j D_j K_j D_j} over the
#' integrated sources. For product selection, one block contributes
#' \eqn{\phi_C(y-m)H(y)/E[H(Y)]}, where \eqn{H} multiplies the publication
#' weights of eligible rows. Preserve this density for every branch.
#'
#' @section Derivation:
#' 1. Require integrated sampling error and at least one product selection
#'    branch. The selection plan already excludes nonunit case powers for
#'    dependent rows. Retained effects enter `selectedMean` and can be
#'    dependent across rows once averaged out.
#' 2. Keep the ordinary sampler if any block exceeds eight rows. Look for
#'    one five- to eight-row block with correlated `known` errors, without
#'    a factor or nested representation and with diagonal integrated
#'    kernels on those rows. Scaling either axis leaves their zeros intact.
#' 3. Only corrected normal groups can opt in. In those groups recheck both
#'    endpoints in `exchange_correction()`, including three- and four-row
#'    siblings. A shared integrated effect in a sibling still enters its full
#'    covariance. Integrate ineligible corrections.
#'
#' @section What must not change:
#' Use the partition for the fitted likelihood. A prediction or deletion
#' conditioning set and the location at which a mean is reported do not
#' define a sampling block.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-selection-exchange.R`
#' @noRd
.dense_selection_exchange <- function(spec) {
  s <- spec$selection
  if (is.null(s) || s$sampling ||
      !any(spec$bias$kind == "selection" & !s$best)) return(FALSE)
  # The envelope in selection_exchange.h has the same eight-row limit.
  if (any(lengths(s$partition) > 8L)) return(FALSE)
  for (rows in s$partition[lengths(s$partition) >= 5L]) {
    V <- s$known[rows, rows, drop = FALSE]
    off <- row(V) != col(V)
    if (!any(V[off] != 0)) next
    if (any(vapply(s$kernels[s$integrated], function(K) {
      any(K[rows, rows, drop = FALSE][off] != 0)
    }, TRUE))) next
    if (is.null(.publication_factor(V)) && is.null(.publication_nested(V, spec$se[rows]))) {
      return(TRUE)
    }
  }
  FALSE
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Direct random effect coordinates
#'
#' Check the parameterization assumed by the joint effect kernel.
#'
#' @section Model and estimand of direct random effect coordinates:
#' Given standard normal innovations \eqn{z}, moving a fixed coefficient by \eqn{d}
#' requires an opposite shift of the random contribution to the linear predictor.
#' An inverse rescaling assumes a common SD independent of the prior of the
#' coefficients.
#'
#' @section Derivation:
#' 1. Exclude physical random charts and row or component scales. The proposed
#'    scalar variance change would not describe those loadings.
#' 2. A divided total makes the residual SD a function of the total and its
#'    shares. It has no free `tau` site, so `.variance_tree()` cannot
#'    rescale effects or trade variances. At constant unit variance the intercept
#'    can still move against retained effects at fixed loadings, and so can a
#'    correlation, which then changes only the covariance factor. A covariance
#'    change must not also change the residual SD through `unit_variance`.
#' 3. Exclude joint inclusion priors, modifiers and aliases. The independent
#'    gate odds or the recorded design columns would otherwise be insufficient.
#'
#' @section What must not change:
#' Centering the fitted design is valid. Use its stored columns for every
#' direction, including factors and interactions.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-random-effect-moves.R`
#' @noRd
.effect_moves_supported <- function(spec) {
  is.null(spec$random_backend) && is.null(spec$component_scale) && is.null(spec$scale) &&
    is.null(spec$budget$unit_variance) && is.null(spec$model$gate_prior) &&
    !length(spec$model$modifiers) && !length(spec$model$aliases)
}

# Each paired study has its own standardized deviation in the contrast.
# Its loading is the gated tau, including zero when the gate is closed.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Study deviations in paired counts
#'
#' Identify a scalar standardized effect for every observed pair.
#'
#' @section Model and estimand of study deviations in paired counts:
#' Conditional on the midpoint \eqn{M_i} and \eqn{\theta_i\sim N(0,1)}, the two log
#' rates or log odds have predictors \eqn{M_i\pm(\eta_i+\tau\theta_i)/2}. The
#' posterior is that of `.count_graph()` with both arms included.
#'
#' @section Derivation:
#' 1. For unclustered counts with `.effect_moves_supported()`, the loading is the
#'    gated `tau`. At positive loading a change \eqn{X_i d} is canceled by
#'    \eqn{-X_i d/\tau} in the corresponding `theta`.
#' 2. A nonunit weight also contributes the marginal pair density raised to
#'    \eqn{w_i-1}. This depends on the original predictor and SD even when the
#'    sampled contrast stays fixed. Exclude such rows from this joint update by
#'    retaining the ordinary sampler for the entire fit.
#' 3. Require the automatic policy, a free SD and declared deviations. With the
#'    gate closed the loading is zero and the inverse move is skipped.
#'
#' @section What must not change:
#' Do not move a midpoint or use the half contrast as the loading.
#'
#' @section Decisions:
#' `2026-12-31-weights-repeat-estimate-effects`
#'
#' @section Checks:
#' `tests/testthat/test-random-effect-moves.R` and
#' `tests/testthat/test-count-weights.R`
#' @noRd
.paired_effect <- function(spec) {
  spec$family %in% c("binomial", "poisson") && is.null(spec$cluster) &&
    is.null(spec$weights) && .effect_moves_supported(spec) &&
    spec$sampler_policy$sampler.joint == "auto" &&
    .free_parameter(spec$model, "tau") && length(spec$latent$indices$theta) > 0L
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional updates of the fitted graph
#'
#' Assign disjoint sets of sites to the enabled joint and scalar updates.
#'
#' @section Model and estimand of conditional updates of the fitted graph:
#' The target of each group is the graph conditional on all other sites. Gaussian
#' collapse integrates active normal coefficients and declared standard normal
#' innovations. Corrected selection updates retain the normalized reporting
#' likelihood.
#'
#' @section Derivation:
#' 1. Reserve indicator readouts before assigning other groups. Use the Gaussian
#'    plan only for its declared columns and compatible scales.
#' 2. Allocate locations, bias parameters and eligible innovations using `working`.
#'    An inverse change from loading \eqn{a} to \eqn{a'} maps \eqn{z} to
#'    \eqn{az/a'} and has absolute determinant \eqn{|a/a'|^d} in dimension \eqn{d}.
#'    Disable that scale shortcut for dependent SD laws.
#' 3. Group correlated retained innovations for elliptical updates. A rotation of
#'    two independent standard normals preserves their joint prior. The slice uses
#'    the remaining likelihood.
#' 4. Assign remaining finite, gated and continuous sites. Use coarse proposals
#'    only for coupled selection blocks with the full correction.
#'
#' @section What must not change:
#' Each claimed site enters one primary group. A proposed change must retain every
#' changing prior and observation factor.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-random-effect-moves.R` and
#' `tests/testthat/test-sampler-ownership.R`
#' @noRd
.sampler_groups <- function(spec, sites, gaussian, working) {
  policy <- spec$sampler_policy
  if (policy$selection.sampler=="jags.default") return(list())
  corrected <- policy$selection.sampler=="slice.coarse" && .selected(spec) && !policy$all_sources_conditioned
  exchange <- corrected && spec$family == "normal" && .dense_selection_exchange(spec)
  joint <- policy$sampler.joint
  available <- names(sites)
  roles <- vapply(sites,function(x) x$role,"")
  terms <- vapply(sites,function(x) if (is.null(x$term)) "" else x$term,"")
  trace <- policy$sampler.probabilities
  groups <- list()
  # The moves along constant cluster effects take priors of tau and rho that do
  # not depend on each other.
  if ((.jeffreys_tau(spec) || !is.null(spec$budget$unit_variance)) && !is.null(working)) working$scale_share_mode <- -1L
  assign_group <- function(method, nodes, coarse=corrected, scale_share_mode=-1L) {
    keys <- intersect(nodes,available)
    if (!length(keys)) return()
    coarse <- coarse && !is.null(spec$selection) && any(lengths(spec$selection$partition)>1L)
    groups[[length(groups)+1L]] <<- list(method=method,nodes=keys,coarse=coarse,
                                         scale_share_mode=as.integer(scale_share_mode))
    if (coarse && exchange) groups[[length(groups)]]$exchange <<- TRUE
    available <<- setdiff(available,keys)
  }
  if (length(trace)) for (key in trace) assign_group("FiniteReadout",key,FALSE)
  if (!is.null(gaussian)) {
    slab <- gaussian$nodes
    gates <- unname(spec$model$gates[gaussian$groups])
    # All coefficient indicators are updated on the collapsed likelihood.
    # An eligible scalar SD, its gate and the share of the clusters can use
    # the same marginal target. With averaged moderators the share is sampled
    # apart: each joint draw costs more and only the share itself gains.
    share <- length(gaussian$innovations) && !(joint=="auto" && spec$averaged && spec$has_mods)
    extra <- names(sites)[terms %in% c("tau", if (share) "rho")]
    if (!is.null(spec$scale) || !all(extra %in% available) ||
        any(vapply(sites[extra],function(s) identical(s$active,0L),logical(1)))) extra <- character()
    slope <- if (!is.null(gaussian$slope)) names(sites)[roles=="bias_slope"]
    nodes <- c(slab,gates,slope,extra,gaussian$innovations)
    if (all(nodes %in% available)) assign_group("GaussianJoint",nodes,FALSE)
  }
  location <- names(sites)[terms %in% spec$design$terms]
  zero_sites <- character()
  if (is.null(spec$selection) && any(vapply(spec$random_backend, function(block) {
    identical(block$mode, "mean_centered")
  }, logical(1)))) {
    X_mat <- spec$model$design$matrix
    zero_cols <- colSums(abs(X_mat)) == 0
    if (any(zero_cols)) {
      zero_ids <- spec$model$design$ids[zero_cols]
      zero_terms <- unique(spec$model$design$terms[zero_cols])
      fully_zero_terms <- zero_terms[vapply(zero_terms, function(tm) {
        all(spec$model$design$ids[spec$model$design$terms == tm] %in% zero_ids)
      }, logical(1))]
      zero_sites <- names(sites)[vapply(sites, function(s) {
        if (s$role == "indicator") {
          !is.null(s$id) && s$id %in% fully_zero_terms
        } else {
          !is.null(s$id) && s$id %in% zero_ids
        }
      }, logical(1))]
      location <- setdiff(location, zero_sites)
    }
  }
  blocked <- length(intersect(trace,location))>0L
  prior_only_branch <- !is.null(spec$bias) && all(spec$bias$exempt) &&
    is.null(spec$selection) && !any(spec$bias$kind %in% c("PET","PEESE"))
  bias <- if (prior_only_branch) character() else names(sites)[roles %in% c("bias_slope","branch")]
  clustered <- isTRUE(spec$multilevel) || !is.null(spec$mv)
  automatic <- joint=="auto" && spec$averaged
  if (policy$selection.sampler=="slice.coarse" && spec$family=="normal" && !blocked) {
    bias_move <- !prior_only_branch && "branch" %in% available && !clustered && (joint=="bias" ||
      (automatic && !spec$has_mods)) && any(roles=="intercept")
    if (bias_move) {
      assign_group("IndependentBiasJoint",c(location,bias))
    } else if (joint %in% c("location","clustered","clustered.scale") ||
               (automatic && (clustered || spec$has_mods))) {
      method <- if (joint %in% c("clustered","clustered.scale")) "JointCluster" else "LocationBlock"
      if (!"branch" %in% trace) location <- c(location,bias)
      ssm_loc <- -1L
      if ((spec$has_mods || length(working$innovations) <= 256L) &&
          length(intersect(location,unname(spec$model$gates))) &&
          length(working$innovations) && all(working$innovations %in% available)) {
        location <- c(location,working$innovations)
        if (length(working$innovations) <= 256L && is.null(spec$component_scale) &&
            !length(spec$model$aliases) && !is.null(working$scale_share_mode) &&
            working$scale_share_mode >= 0L) {
          scale <- names(sites)[roles=="scale"]
          allocation <- intersect(available, names(sites)[terms=="rho" & roles=="parameter"])
          if (length(scale)==1L && scale %in% available &&
              ((working$scale_share_mode == 0L && !length(allocation)) ||
               (working$scale_share_mode %in% c(1L, 2L) && length(allocation) == 1L))) {
            location <- c(location, scale, allocation)
            ssm_loc <- working$scale_share_mode
          }
        }
      }
      assign_group(method,location,scale_share_mode=ssm_loc)
    }
    innovations <- intersect(available,names(sites)[roles=="innovation"])
    if (length(innovations) && (joint %in% c("location","clustered.scale") || automatic) &&
        length(innovations)<=256L && is.null(spec$component_scale) && !length(spec$model$aliases)) {
      scale <- names(sites)[roles=="scale"]
      if (length(scale)==1L && scale %in% available) {
        allocation <- intersect(available, names(sites)[terms=="rho" & roles=="parameter"])
        ssm_sc <- if (!is.null(working$scale_share_mode)) working$scale_share_mode else -1L
        if (!((ssm_sc == 0L && !length(allocation)) || (ssm_sc %in% c(1L, 2L) && length(allocation) == 1L))) {
          ssm_sc <- -1L
        }
        assign_group("LocationScale",c(scale,allocation,innovations),scale_share_mode=ssm_sc)
      }
    }
    # Coupled retained innovation blocks (e.g., phylogenetic R or structured
    # covariance factors) couple all coordinates through one rmapply node.
    # Update each coupled block jointly via exact elliptical slice sampling
    # rather than O(G) scalar RealSlicers invalidating the whole block.
    if (!is.null(spec$selection) && is.null(spec$random_backend)) {
      for (j in spec$selection$retained) {
        ids <- spec$latent$indices[[paste0("context", j)]]
        if (!length(ids)) next
        cf <- if (!is.null(spec$selection$coef_factor)) spec$selection$coef_factor[[j]] else NULL
        if (!is.null(cf)) {
          if (!cf$diag_K && length(ids) >= 16L) {
            nodes <- paste0("auxiliary", ids)
            if (all(nodes %in% available)) assign_group("EllipticalSlice", nodes)
          } else if (cf$diag_K && cf$coefficients >= 4L) {
            for (g in seq_len(cf$G)) {
              cols_g <- (g - 1L) * cf$p + seq_len(cf$p)
              nodes <- paste0("auxiliary", ids[cols_g])
              if (all(nodes %in% available)) assign_group("EllipticalSlice", nodes)
            }
          }
          next
        }
        gf <- if (!is.null(spec$selection$group_factor)) spec$selection$group_factor[[j]] else NULL
        if (!is.null(gf) && length(ids) >= 16L) {
          nodes <- paste0("auxiliary", ids)
          if (all(nodes %in% available)) assign_group("EllipticalSlice", nodes)
          next
        }
        rblks <- if (!is.null(spec$selection$retained_blocks)) spec$selection$retained_blocks[[j]] else NULL
        if (length(rblks)) {
          for (blk in rblks) {
            if (length(blk) >= 4L) {
              nodes <- paste0("auxiliary", ids[blk])
              if (all(nodes %in% available)) assign_group("EllipticalSlice", nodes)
            }
          }
        }
      }
    }
  }
  if (policy$sampler.blocks) {
    # A single selection or paired model has one global continuous block. In a
    # mixture, gate and branch updates have distinct active populations.
    if ((.selected(spec) || .paired_effect(spec)) && !spec$averaged && !policy$all_sources_conditioned) {
      global <- intersect(available,names(sites)[!roles %in% c("innovation","indicator","branch")])
      if (!is.null(spec$bias) && all(spec$bias$exempt) && is.null(spec$selection)) {
        global <- setdiff(global, names(sites)[roles == "weight"])
      }
      if (length(global)>1L) assign_group(if (corrected) "CorrectedBlock" else "FactorSlice",global)
    }
    for (term in unique(terms[roles=="coefficient"])) {
      keys <- setdiff(intersect(available,names(sites)[terms==term & roles=="coefficient"]), zero_sites)
      if (length(keys)>1L) assign_group(if (corrected) "CorrectedBlock" else "FactorSlice",keys)
    }
  }
  corr_sel_blocks <- !is.null(spec$selection) && any(vapply(spec$selection$partition, function(r) {
    if (length(r) <= 1L) return(FALSE)
    K_sub <- abs(spec$selection$known[r, r, drop = FALSE])
    if (length(spec$selection$integrated)) {
      for (q in spec$selection$integrated) {
        K_sub <- K_sub + abs(spec$selection$kernels[[q]][r, r, drop = FALSE])
      }
    }
    sum(K_sub) > sum(diag(K_sub))
  }, logical(1)))
  tree <- if (spec$family == "normal" && policy$selection.sampler == "slice.coarse" && joint != "off" &&
              !any(roles == "innovation")) .marginal_components(spec)
  if (!is.null(tree)) {
    nodes <- unname(spec$model$bindings[c(tree$root, tree$shares)])
    if (all(nodes %in% available)) {
      assign_group("VarianceComponents", nodes, FALSE)
      groups[[length(groups)]]$paths <- tree$paths
    }
  }
  for (key in available) {
    s <- sites[[key]]
    finite <- s$role %in% c("indicator","branch")
    if (finite) {
      if (corrected) assign_group("ScreenedFinite",key)
    } else if (!is.null(s$gate) && policy$sampler.gates) {
      same <- key
      if (s$role=="weight" && policy$sampler.blocks) {
        same <- names(Filter(function(b) b$role=="weight" && identical(b$active,s$active),sites))
      }
      assign_group(if (corrected) "GatedCorrectedBlock" else "GatedSlice",same)
    } else if (corrected && (s$role != "innovation" || corr_sel_blocks)) {
      assign_group(if (s$dimension>1L) "CorrectedBlock" else "CorrectedSlice",key)
    }
  }
  groups
}

# Shares of the total variance as paths through its tree: 1 for a share, -1
# for what remains, and 0 for a share of another branch. NULL if the total or
# a share is not one continuous parameter. Switches do not matter: a move
# changes the variance of a component that is in the model, given the others.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Variance shares for joint moves
#'
#' Describe the split of one total SD into variances of the random blocks.
#'
#' @section Model and estimand of variance shares for joint moves:
#' Given total SD \eqn{\tau} and fractions \eqn{h_k}, the variance assigned to
#' block \eqn{j} before any switch is
#' \eqn{w_j\tau^2\prod_{k:p_{jk}=1}h_k\prod_{k:p_{jk}=-1}(1-h_k)}. The fixed
#' multiplier is `weights` and the signs are `paths`.
#'
#' @section Derivation:
#' 1. Use the declared component paths, a single unsplit root, or the two
#'    complementary expressions in `rho`.
#' 2. At child index \eqn{i} multiply by every preceding remainder and by the
#'    current share, if one remains. Record zero on unrelated paths.
#' 3. Require free root and share coordinates. Keep fixed multipliers separate from
#'    the inverse tree, which transforms the unmultiplied leaves.
#'
#' @section What must not change:
#' Keep the original order of the blocks. A fixed variance multiplier rules out a
#' trade that equates the loading squared with a raw leaf.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-random-effect-moves.R` and `maths/checks/sampler-plan.py`
#' @noRd
.variance_tree <- function(spec, free) {
  plan <- spec$mv$component_plan
  single <- if (is.null(spec$mv)) is.null(spec$cluster) else length(spec$mv$blocks) == 1L
  paths <- if (!is.null(plan)) plan$paths else if (single) list(list()) else {
    expressions <- gsub(" ", "", if (is.null(spec$mv)) c("1 - rho", "rho") else
      if (is.null(spec$mv$shares)) spec$mv$expr else spec$mv$shares)
    lapply(match(expressions, c("rho", "1-rho")), function(k) list(list(id = "rho", index = k)))
  }
  steps <- unlist(unname(paths), recursive = FALSE)
  if (!free("tau") || anyNA(vapply(steps, function(step) step$index, 1))) return(NULL)
  shares <- list()
  for (split in unique(vapply(steps, function(step) step$id, ""))) {
    size <- max(vapply(Filter(function(step) step$id == split, steps), function(step) step$index, 1))
    for (k in seq_len(size - 1)) shares <- c(shares, list(list(split = split, index = k,
      id = if (split == "rho") "rho" else paste0(split, "share", k))))
  }
  if (!all(vapply(shares, function(share) free(share$id), TRUE))) return(NULL)
  # Constant factors of the variances
  weights <- vapply(paths, function(path) prod(vapply(path, function(step) if (is.null(step$multiplier)) 1 else step$multiplier, 1)), 1)
  signs <- matrix(0L, length(paths), length(shares))
  for (j in seq_along(paths)) for (step in paths[[j]]) for (k in seq_along(shares)) {
    if (shares[[k]]$split == step$id && shares[[k]]$index <= step$index) {
      signs[j, k] <- if (shares[[k]]$index == step$index) 1L else -1L
    }
  }
  list(root = "tau", shares = vapply(shares, function(share) share$id, ""), paths = signs, weights = weights)
}

# The variance components of a normal model that integrates all random effects.
# A total that can leave the model keeps the sampler of its gate, which draws
# from the prior while the total is out.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Integrated variance components
#'
#' Identify free variance coordinates after marginalizing the Gaussian effects.
#'
#' @section Model and estimand of integrated variance components:
#' For a Gaussian model with all effects integrated, the covariance is the sampling
#' covariance plus the sum of the active kernels times their variances. The
#' marginal sampler targets the root and shares conditional on all other
#' parameters.
#'
#' @section Derivation:
#' 1. Exclude explicit selection, retained charts, scale regression, component
#'    scales and a gated root. Obtain the split with `.variance_tree()`.
#' 2. Map each nonzero kernel to its variance owner. Use component updates only for
#'    a split in which every leaf is represented.
#'
#' @section What must not change:
#' A zero kernel provides no likelihood information about its owner. A gated root
#' keeps the update of its own gate.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-random-effect-moves.R`
#' @noRd
.marginal_components <- function(spec) {
  if (!is.null(spec$selection) || !is.null(spec$random_backend) || !is.null(spec$component_scale) ||
      !is.null(spec$scale) || !is.null(spec$model$nulls[["tau"]])) return(NULL)
  tree <- .variance_tree(spec, function(id) .free_parameter(spec$model, id))
  # The data do not inform the shares of a component that no estimate has
  kernel <- spec$mv$kernel
  owner <- if (is.null(spec$mv$owner)) seq_along(kernel) else spec$mv$owner
  present <- unique(owner[vapply(kernel, function(K) any(K != 0), TRUE)])
  if (length(tree$shares) && length(present) == nrow(tree$paths)) tree
}

# Random effects retained in the multivariate selection graph. The variance
# of a block is its position in the tree of shares.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Retained multivariate selection effects
#'
#' Map the retained sources to independent innovation coordinates.
#'
#' @section Model and estimand of retained multivariate selection effects:
#' For block \eqn{j}, the fitted contribution is a row of the random design times
#' the realized group coefficients. Standard normal innovations are transformed by
#' the given group and coefficient factors and scalar loading. The conditional
#' selection likelihood depends on this contribution.
#'
#' @section Derivation:
#' 1. Read the stored indices by group and coefficient. Supply `Z` and `contextLC`
#'    for local slopes, or a column of ones and `retScale` for group intercepts.
#' 2. Include covariance parameters only when free. Match the retained source to
#'    its own leaf and optional switch.
#' 3. For `.selection_repeated()` omit the estimate-level effect. Other repetitions
#'    use the predictor before adding that effect, so preserving the first
#'    predictor would not preserve them all.
#'
#' @section What must not change:
#' Keep group factors and coefficient correlations. An integrated source has no
#' innovation to declare.
#'
#' @section Decisions:
#' `2026-12-31-weights-repeat-estimate-effects`
#'
#' @section Checks:
#' `tests/testthat/test-random-effect-moves.R` and
#' `tests/testthat/test-selection-weights.R`
#' @noRd
.sampled_effects <- function(spec, free) {
  s <- spec$selection
  retained <- if (length(.selection_repeated(spec))) s$retained[s$keys[s$retained] != "estimate"] else s$retained
  blocks <- lapply(retained, function(j) {
    member <- s$membership[[j]]
    local <- s$coef_factor[[j]]
    known <- s$group_factor[[j]]
    nodes <- function(size) matrix(paste0("auxiliary", spec$latent$indices[[paste0("context", j)]]), ncol = size, byrow = TRUE)
    if (!is.null(local)) {
      plan <- spec$mv$component_plan
      parameters <- if (!is.null(plan)) unname(plan$ids[[j]]) else names(spec$mv$structure$laws)
      list(innovations = nodes(local$p), design = local$Z, group = local$index, leaf = j,
           group_factor = if (local$diag_K) local$g_sqrt else local$L, loading = "tau",
           factor = paste0("contextLC", j, "[]"), covariance = Filter(free, parameters))
    } else if (!is.null(member) || !is.null(known)) {
      # A block of a custom allocation can share its variance with others.
      gate <- if (!length(spec$mv$component_plan$gates)) spec$mv$switches[j]
      list(innovations = nodes(1L), design = matrix(1, length(spec$y), 1L), leaf = j, gate = if (length(gate)) unname(gate),
           group = if (is.null(member)) known$index else member, group_factor = known$L, loading = paste0("retScale", j))
    }
  })
  Filter(Negate(is.null), unname(blocks))
}

# A parameter that is continuous whenever it is in the model
.free_parameter <- function(model, id) {
  site <- Filter(function(site) identical(site$id, id) && !is.null(site$law), model$sites)
  null <- model$nulls[[id]]
  length(site) == 1L && site[[1L]]$law$distribution != "point" && (id == "tau" || is.null(site[[1L]]$gate)) &&
    (is.null(null) || (null$distribution == "point" && null$lower == 0))
}

# Joint moves of fixed effects, variances and correlations with the sampled
# random effects. Those that change the likelihood take their proposals from
# the normal model 'working'.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Study effects and the variance allocation
#'
#' Declare which sampled contributions can move jointly with regression or variance
#' parameters.
#'
#' @section Model and estimand of study effects and the variance allocation:
#' For paired counts the coefficient of `theta` is the active SD in the full
#' contrast. For scalar clustered selection the study effect is \eqn{\tau\sqrt
#' B\,z_g} with \eqn{z_g\sim N(0,1)}. Conditional on it the Gaussian variance is
#' \eqn{s_i^2+\tau^2 W} before selection. Here \eqn{B,W} are the between and within
#' shares.
#'
#' @section Derivation:
#' 1. Check `.effect_moves_supported()` and use `.free_parameter()` for independent
#'    continuous priors. A conditional Jeffreys SD does not enter the tree.
#' 2. For `.paired_effect()` use one group per pair and the sole leaf. For a single
#'    scalar selection model use the actual membership, `working$loading` and the
#'    between leaf, which is `mv$between` for a nested declaration.
#' 3. The other leaf enters `prec` through the integrated variance. Its trade with
#'    the sampled leaf uses `working` only for proposal moments. The full fitted
#'    likelihood, including the reporting probabilities, enters the acceptance
#'    ratio.
#' 4. For other retained blocks use `.sampled_effects()`. Additional repetitions
#'    disable variance changes. Allow pairwise trades only when unit multipliers
#'    and the ownership of switches justify them. Reserve requested gate readouts.
#'
#' @section What must not change:
#' Swapping the two leaves changes which SD multiplies the sampled innovation. Keep
#' the integrated variance separate and never apply the Gaussian trade to a count
#' likelihood.
#'
#' @section Decisions:
#' `2026-12-31-weights-repeat-estimate-effects`
#'
#' @section Checks:
#' `tests/testthat/test-random-effect-moves.R` and `maths/checks/sampler-plan.py`
#' @noRd
.random_effect_moves <- function(spec, working = NULL) {
  if (!.effect_moves_supported(spec)) return(NULL)
  model <- spec$model
  # The moves take priors of the variances that do not depend on each other.
  free <- function(id) !.jeffreys_tau(spec) && .free_parameter(model, id)
  # A scalar loading multiplies independent unit normals. In selection
  # models keep the integrated variance separate from the retained one.
  paired <- .paired_effect(spec)
  cluster <- identical(working$loading, "clusterLoadingScalar") &&
    .selected(spec) && !spec$averaged &&
    !length(spec$mv$switches) && is.null(spec$mv$component_plan) &&
    (is.null(spec$mv) || length(spec$mv$blocks) == 2L)
  if (paired || cluster) {
    tree <- .variance_tree(spec, free)
    if (is.null(tree)) return(NULL)
    if (paired) {
      z <- paste0("auxiliary", spec$latent$indices$theta)
      group <- seq_along(z)
      leaf <- 1L
    } else {
      z <- working$innovations
      group <- working$membership
      leaf <- if (is.null(spec$mv)) 2L else spec$mv$between
      if (length(leaf) != 1L) return(NULL)
    }
    block <- list(innovations = matrix(z, ncol = 1L), design = matrix(1, length(group), 1L),
                  group = group, leaf = leaf, loading = if (paired) "tau" else working$loading)
    return(list(scale = tree, blocks = list(block), hold = spec$sampler_policy$sampler.probabilities,
                working = if (cluster) list(y = spec$y, mean = paste0(working$predictor, "[]"), precision = "prec[]")))
  }
  blocks <- .sampled_effects(spec, free)
  if (!length(blocks)) return(NULL)
  # Additional repetitions depend on the variances, not only on the sampled effects.
  tree <- if (!length(.selection_repeated(spec))) .variance_tree(spec, free)
  if (is.null(tree)) blocks <- lapply(blocks, function(block) block[names(block) != "leaf"])
  own_switches <- !is.null(tree) && all(tree$weights == 1) && !length(spec$mv$component_plan$gates)
  if (own_switches && length(spec$mv$switches)) tree$gates <- unname(spec$mv$switches)
  # Two effects can trade variance, and also their inclusion if they have the same
  # groups, such as species with and without a phylogeny.
  pairs <- if (own_switches) {
    single <- which(vapply(blocks, function(block) is.null(block$factor), TRUE))
    if (length(single) > 1L) utils::combn(single, 2L, simplify = FALSE)
  }
  list(scale = tree, blocks = blocks, pairs = pairs,
       working = if (own_switches && identical(working[["prec"]], "prec[]") && identical(working$predictor, "selectedMean")) {
         list(y = spec$y, mean = "selectedMean[]", precision = "prec[]")
       },
       hold = spec$sampler_policy$sampler.probabilities)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Independent and clustered bias models
#'
#' Declare the switches, continuous parameters and optional study innovations of a
#' joint proposal.
#'
#' @section Model and estimand of independent and clustered bias models:
#' Given branch `branch` and the inclusion indicators, independent Gaussian rows
#' use their marginal variances. With scalar study effects the Gaussian mean is
#' \eqn{m_i+a z_{g(i)}} with independent \eqn{z_j\sim N(0,1)}. Here \eqn{m_i}
#' includes the fitted location and any signed PET or PEESE contribution. The
#' precision includes the integrated within-study variance. A selected row
#' contributes its observation density times its reporting weight divided by the
#' reporting probability.
#'
#' @section Derivation:
#' 1. `.sampler_sites()` supplies gates, the bias label and parameters. Require
#'    enabled gates, a joint update, the coarse slice policy and no requested
#'    indicator probabilities. Leave physical random charts and divided totals with
#'    their existing samplers.
#' 2. With no innovations, `mv$partition` connects rows through sampling covariance
#'    and every random kernel. `selection$partition` also connects rows selected
#'    together. Each component of both must be a singleton. The graph supplies all
#'    powers, row scales and contributions in the fitted predictor basis.
#' 3. Otherwise require precisely the innovations in the scalar `working`
#'    declaration from `.compile()`. Send the actual `membership`, `obsMean`,
#'    `prec`, signed cutoffs and weight rows. A nonconstant SD needs a direct site.
#'    Row scales, weights, exempt observations and general selection graphs keep
#'    their existing updates.
#' 4. For this automatic proposal require the ordered nine branches, five cutoffs
#'    and at most 100 cells. Each cell fixes the branch and every indicator. Draw
#'    the globals and conditionally propose the study vector. `ModeJumps::update()`
#'    scores the old and new study draws under their respective conditional
#'    proposals and uses the full fitted graph in the ratio.
#'
#' @section What must not change:
#' Do not infer independence from a diagonal sampling covariance alone. A study
#' innovation belongs to the conditional proposal exactly once. Cell limits only
#' choose a sampler.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-bias-model-jumps.R` and `maths/checks/sampler-plan.py`
#' @noRd
.bias_model_jumps <- function(spec, sites, working = NULL) {
  policy <- spec$sampler_policy
  roles <- vapply(sites, function(site) site$role, "")
  if (!any(roles == "branch") || all(roles %in% c("indicator", "branch", "innovation")) || spec$family != "normal" ||
      policy$selection.sampler != "slice.coarse" || policy$sampler.joint == "off" ||
      !policy$sampler.gates || length(policy$sampler.probabilities) ||
      !is.null(spec$budget) || !is.null(spec$random_backend)) return(NULL)
  z <- names(sites)[roles == "innovation"]
  if (!length(z)) {
    if (any(lengths(spec$mv$partition) > 1L) || any(lengths(spec$selection$partition) > 1L)) return(NULL)
    return(names(sites))
  }
  kind <- spec$bias$kind
  # A nonconstant heterogeneity needs its own stochastic site. For example,
  # JAGS samples the reciprocal instead under an inverse-gamma prior.
  tau <- spec$model$priors[["tau"]]
  if (!is.null(tau) && tau$distribution != "point" && !any(roles == "scale")) return(NULL)
  if (policy$sampler.joint != "auto" || !is.null(spec$selection) || !is.null(spec$weights) ||
      any(spec$bias$exempt) || !identical(working$loading, "clusterLoadingScalar") ||
      !identical(working$predictor, "obsMean") || !identical(z, working$innovations) ||
      !identical(as.character(kind), c("none", rep("selection", 6), "PET", "PEESE")) ||
      length(spec$model$data$cutoff) != 5L || length(kind) * 2^sum(roles == "indicator") > 100) return(NULL)
  labels <- which(kind == "selection")
  cluster <- list(innovations = z, group = as.integer(working$membership), y = spec$y, se = spec$se,
                  cuts = spec$model$data$cutoff, sign = spec$bias$sign, loading = working$loading,
                  mean = "obsMean[]", precision = "prec[]", branch = "branch", labels = labels,
                  weights = paste0("w[", labels, ",]"))
  list(nodes = names(sites)[roles != "innovation"], cluster = cluster)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Composition of posterior updates
#'
#' Combine a primary sweep with eligible additional transitions.
#'
#' @section Model and estimand of composition of posterior updates:
#' For posterior \eqn{\pi} of `model`, each enabled update must preserve \eqn{\pi}
#' including its inactive coordinates. The estimands and indicator events are those
#' of the declared graph.
#'
#' @section Derivation:
#' 1. Resolve requested events to gate or branch sites. Select a compatible
#'    Gaussian plan and assign groups with `.sampler_groups()`.
#' 2. With no groups leave the primary sampler unchanged. Otherwise bind
#'    `.location_transport()` and attach the eligible study effect moves, bias model
#'    jumps, joint Gaussian average and joint gates outside a Gaussian joint plan.
#' 3. If two transitions preserve the target, \eqn{\pi K_1K_2=(\pi K_1)K_2=\pi}.
#'    The extra kernel can be the identity for an unsupported graph.
#'
#' @section What must not change:
#' An inactive parameter may be refreshed from its prior only when the likelihood
#' is invariant to it.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-random-effect-moves.R` and
#' `tests/testthat/test-bias-model-jumps.R`
#' @noRd
.declare_samplers <- function(spec, working = NULL) {
  policy <- spec$sampler_policy
  model <- spec$model
  sites <- .sampler_sites(spec)
  finite <- vapply(sites,function(s) s$role %in% c("indicator","branch"),logical(1))
  keys <- names(sites)[finite]
  public <- vapply(sites[finite],function(s) {
    if (s$role=="branch") return("bias_indicator")
    if (s$id %in% names(spec$mv$gate_labels)) return(paste0("tau(",.gate_label(spec$mv,s$id),")_indicator"))
    id <- names(model$groups)[match(s$id,model$groups)]
    paste0(sub("\\[[0-9]+\\]$","",id),"_indicator")
  },"")
  short <- ifelse(public=="mu_intercept_indicator","mu_indicator",public)
  requested <- policy$sampler.probabilities
  if (length(requested)) {
    if (policy$selection.sampler=="jags.default") .invalid("Indicator traces need an enabled finite sampler.")
    which <- match(requested,c(keys,public,short))
    if (anyNA(which)) .invalid(paste("Unknown indicator:",paste(requested[is.na(which)],collapse=", ")))
    trace <- c(keys,keys,keys)[which]
    if (anyDuplicated(trace)) .invalid("Request each indicator only once.")
    spec$readouts <- setNames(trace,requested)
    spec$sampler_policy$sampler.probabilities <- trace
  }
  gaussian <- NULL
  if (policy$selection.sampler=="slice.coarse" &&
      (policy$sampler.joint %in% c("gaussian","location","clustered","clustered.scale") ||
       (policy$sampler.joint=="auto" && length(spec$y)<=800L))) {
    gaussian <- .gaussian_joint_plan(spec)
    # With a scale regression the heterogeneity stays outside the joint update.
    # One coefficient that is always included then has nothing to be joint with,
    # unless there are clusters or a bias slope.
    if (policy$sampler.joint=="auto" && !is.null(spec$scale) && !spec$multilevel &&
        length(gaussian$nodes)==1L && !length(gaussian$groups) && is.null(gaussian$slope)) gaussian <- NULL
    if (!is.null(gaussian) && spec$multilevel) {
      gaussian$innovations <- paste0("auxiliary", spec$latent$indices$gamma)
      gaussian$loading <- working$loading
      gaussian$membership <- working$membership
    }
  }
  groups <- .sampler_groups(spec,sites,gaussian,working)
  if (!length(groups)) return(spec)
  if (!is.null(gaussian)) {
    gaussian$y <- spec$y
    gaussian$offset <- "0"
    claimed <- unlist(lapply(groups, function(g) if (g$method=="GaussianJoint") g$nodes))
    # A single total heterogeneity that is zero whenever it is not in the model
    if (!length(gaussian$innovations) && any(vapply(sites[claimed], function(s) s$role=="scale", TRUE)) &&
        .free_parameter(model, "tau")) gaussian$variance <- spec$se^2
  }
  sites <- .location_transport(spec,sites,groups,working)
  average <- is.null(gaussian) && policy$selection.sampler == "slice.coarse" &&
    policy$sampler.joint == "auto" && policy$sampler.gates && policy$sampler.blocks &&
    !length(requested) && any(vapply(sites, function(site) site$role == "innovation", TRUE))
  spec$model <- BayesTools::bt_sampler_program(model, groups, sites, gaussian = gaussian,
    effects = if (is.null(gaussian) && policy$sampler.joint != "off") .random_effect_moves(spec, working),
    jumps = if (is.null(gaussian)) .bias_model_jumps(spec, sites, working),
    average = if (average) .gaussian_average(spec, working),
    joint_gates = if (average) .selection_gates(spec, working),
    namespace = "RoBMA", modules = "RoBMA", inactive_likelihood_invariant = TRUE,
    branches = length(spec$bias$kind), grid = policy$selection.coarse_grid,
    rules = policy$selection.coarse_max_rules, min_acceptance = policy$selection.coarse_min_acceptance)
  spec$sampler_plan <- groups
  spec
}
