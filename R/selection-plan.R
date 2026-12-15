# Resolve publication identities independently of the statistical sources.
# A random block is estimate-level iff its grouping key is one-to-one.
.selection_plan <- function(bias, data, V, se, mv, cluster, control, weights, force = FALSE) {
  branches <- bias$branches
  active <- which(bias$kind == "selection")
  if (!length(active)) return(NULL)
  roles <- function(b) c(estimate = b$model$estimate_random_effects,
    other = b$model$other_random_effects, sampling = b$model$known_sampling_variance)
  role <- roles(branches[[active[1L]]])
  if (!all(vapply(branches[active], function(b) identical(roles(b), role), logical(1)))) {
    .invalid("Selection branches must agree on which sources are integrated.")
  }
  n <- length(se)
  best <- vapply(branches, function(b) identical(b$model$weight_rule, "best"), logical(1))
  ranks <- matrix(1, length(branches), length(bias$cuts)-1L)
  publication <- variable <- NULL
  for (j in active) {
    ranks[j, ] <- bias$map[[j]]
    if (best[j]) {
      name <- branches[[j]]$model$group
      x <- if (is.null(name)) cluster else data[[name]]
      if (is.null(x) && is.null(name) && is.null(mv)) x <- seq_len(n)
      if (length(x) != n || anyNA(x) || !is.atomic(x)) {
        .invalid("Best selection needs a complete publication grouping column.")
      }
      group <- match(x, unique(x))
      if (!is.null(publication) && !identical(group, publication)) .invalid("Best branches use different publication groups.")
      publication <- group
      variable <- name
    }
  }
  if (is.null(mv)) {
    keys <- if (is.null(cluster)) "estimate" else c("estimate", "cluster")
    levels <- c("estimate", if (!is.null(cluster)) "other")
    kernels <- list(diag(n))
    if (!is.null(cluster)) kernels[[2L]] <- outer(cluster, cluster, "==") * 1
    expressions <- if (is.null(cluster)) "1" else c("1 - rho", "rho")
    owner <- seq_along(keys)
  } else {
    keys <- names(mv$blocks)
    levels <- ifelse(vapply(mv$terms, anyDuplicated, integer(1)) == 0L, "estimate", "other")
    if (sum(levels == "estimate") > 1L) .invalid("Only one estimate-level random grouping is allowed for selection.")
    kernels <- mv$kernel
    expressions <- mv$expr
    owner <- if (!is.null(mv$owner)) mv$owner else if (!is.null(mv$structure)) rep(1L, length(kernels)) else seq_along(kernels)
  }
  source_roles <- setNames(unname(role[levels]), keys)
  retained <- which(source_roles == "condition")
  integrated <- which(source_roles[owner] == "integrate")
  sampling <- role[["sampling"]] == "condition"
  simple <- !sampling && !any(best) && role[["estimate"]] == "integrate" &&
    role[["other"]] == "condition" && (is.null(V) || !any(V[row(V) != col(V)] != 0)) &&
    is.null(mv$structure) && is.null(mv$component_plan) && length(retained) <= 1L
  if (simple && !is.null(mv)) {
    simple <- all(vapply(seq_along(keys), function(j) {
      ids <- as.integer(mv$terms[[j]])
      all(mv$blocks[[j]] == outer(ids,ids,"=="))
    }, logical(1)))
  }
  overrides <- vapply(mv$controls, function(x) !is.null(x$mode) || x$monitor$coefficients, logical(1))
  if (simple && !force && !any(overrides)) return(NULL)
  if (any(weights != 1)) .invalid("Non-unit selection weights need independent product normalization.")
  if (sampling && any(vapply(branches[active], function(b) {
    isTRUE(b$weights$type == "fixed") && any(b$weights$omega == 0)
  }, logical(1)))) .invalid("Sampling conditioning requires positive publication weights.")
  known <- if (is.null(V)) diag(se^2, n) else V
  dependence <- Reduce("+", lapply(kernels[integrated], abs), init = matrix(0, n, n))
  if (!sampling) dependence <- dependence + abs(known)
  if (any(best) && any(dependence[outer(publication, publication, "!=")] != 0)) {
    .invalid("Integrated covariance connects different publication groups.")
  }
  # The observed Gaussian likelihood includes V even when errors are
  # retained. Best adds connections between independent sampling blocks.
  links <- dependence + abs(known)
  if (any(best)) links <- links + outer(publication, publication, "==")
  partition <- .dependency_blocks(links)
  # A single membership kernel has one independent standard Normal
  # per group. Restrict its graph dependencies to those groups.
  membership <- setNames(vector("list", length(keys)), keys)
  for (j in retained) {
    which_kernel <- which(owner == j)
    if (length(which_kernel) != 1L) next
    labels <- if (!is.null(mv)) mv$terms[[j]] else if (levels[j] == "estimate") seq_len(n) else cluster
    ids <- match(labels, unique(labels))
    if (all(kernels[[which_kernel]] == outer(ids,ids,"=="))) membership[[j]] <- ids
  }
  list(roles = role, best = best, ranks = ranks, control = control, publication_groups = publication,
       membership = membership,
       publication_variable = variable, partition = partition, source_roles = source_roles,
       keys = keys, owner = owner, integrated = integrated, retained = retained, sampling = sampling,
       kernels = kernels, expressions = expressions, known = known)
}

.selection_latent <- function(plan) {
  laws <- fields <- list()
  n <- nrow(plan$known)
  add <- function(key, size) {
    fields[[key]] <<- length(laws) + seq_len(size)
    ids <- sprintf("%s[%d]", key, seq_len(size))
    laws <<- c(laws, setNames(rep(list(prior("normal", list(0,1))), size), ids))
  }
  for (j in plan$retained) {
    ids <- plan$membership[[j]]
    add(paste0("context",j), if (is.null(ids)) n else max(ids))
  }
  if (plan$sampling) add("samplingContext", 2L*n)
  list(laws = laws, indices = fields)
}

.selection_options <- function(a, best) {
  p <- a$selection$control
  c(a$bias$sign, as.numeric(best), p$points_per_scramble, p$max_points_per_scramble,
    p$scrambles, p$relative_tolerance, p$seed)
}

.selection_graph <- function(a) {
  s <- a$selection
  n <- length(a$y)
  region <- a$bias$region
  region[a$bias$exempt] <- 0L
  args <- list(selectionRanks = s$ranks, threshold = a$bias$z[-c(1L,length(a$bias$z))],
               thresholdReflected = as.numeric(a$bias$reflected_flags),
               selectSE = a$se, selectEligible = as.numeric(!a$bias$exempt),
               selOptions = t(vapply(s$best, function(b) .selection_options(a, b), numeric(7))))
  code <- character()
  if (length(s$expressions)) code <- sprintf("shape[%d] <- %s", seq_along(s$expressions), s$expressions)
  addition <- ""
  cluster <- NULL
  for (j in s$retained) {
    indices <- which(s$owner == j)
    node <- if (is.null(a$component_scale)) "spread" else a$component_scale$roots[[a$component_scale$block_root[j]]]$node
    if (!is.null(s$membership[[j]])) {
      args[[paste0("group",j)]] <- s$membership[[j]]
      loading <- paste0(node, "[i]*sqrt(shape[", indices, "])")
      if (length(s$retained)==1L && is.null(a$random_backend) && !s$sampling &&
          all(lengths(s$partition)==1L) && a$has_mods && a$averaged) {
        ids <- a$latent$indices[[paste0("context",j)]]
        code <- c(code, sprintf("for(i in 1:N){ selClusterLoading[i] <- %s }", loading))
        addition <- paste0(addition, " + selClusterLoading[i]*context",j,"[group",j,"[i]]")
        cluster <- list(predictor="selectedMean", loading="selClusterLoading[]",
                        membership=s$membership[[j]], innovations=paste0("auxiliary",ids))
      } else {
        addition <- paste0(addition, " + ", loading, "*context",j,"[group",j,"[i]]")
      }
      next
    }
    key <- paste0("contextK", j)
    args[[key]] <- array(unlist(s$kernels[indices]), c(n, n, length(indices)))
    factors <- sprintf("shape[%d:%d]", min(indices), max(indices))
    code <- c(code, "for(i in 1:N){for(k in 1:N){",
      sprintf("contextM%d[i,k] <- inprod(%s,%s[i,k,])", j, factors, key), "}}",
      sprintf("contextU%d[1:N] <- rmproject(contextM%d[,], context%d[])", j, j, j))
    addition <- paste0(addition, " + ",node,"[i]*contextU",j,"[i]")
  }
  code <- c(code, sprintf("for(i in 1:N){ selectedMean[i] <- eta[i]%s + %d*selectEligible[i]*(PET*selectSE[i] + PEESE*selectSE[i]^2) }",
                          addition, a$bias$sign))
  if (length(s$integrated)) code <- c(code, sprintf("inside[%d] <- shape[%d]", seq_along(s$integrated), s$integrated))
  for (h in seq_along(s$partition)) {
    rows <- s$partition[[h]]
    size <- length(rows)
    key <- function(prefix) paste0(prefix, h)
    args[[key("obs")]] <- a$y[rows]
    args[[key("whichRow")]] <- rows
    args[[key("bin")]] <- region[rows]
    args[[key("V")]] <- s$known[rows,rows,drop=FALSE]
    element <- "0"
    if (length(s$integrated)) {
      args[[key("base")]] <- array(unlist(lapply(s$kernels[s$integrated],
        function(K) K[rows,rows,drop=FALSE])), c(size, size, length(s$integrated)))
      if (is.null(a$component_scale)) {
        element <- sprintf("spread[whichRow%d[i]]*spread[whichRow%d[k]]*inprod(inside[],base%d[i,k,])", h,h,h)
      } else {
        nodes <- vapply(a$component_scale$roots, function(root) root$node, "")
        node <- nodes[a$component_scale$kernel_root[s$integrated]]
        element <- paste(sprintf("%s[whichRow%d[i]]*%s[whichRow%d[k]]*inside[%d]*base%d[i,k,%d]",
          node,h,node,h,seq_along(node),h,seq_along(node)), collapse=" + ")
      }
    }
    code <- c(code, sprintf("for(i in 1:%d){", size),
      sprintf("mean%d[i] <- selectedMean[whichRow%d[i]]", h,h),
      sprintf("se%d[i] <- selectSE[whichRow%d[i]]", h,h),
      sprintf("for(k in 1:%d){inner%d[i,k] <- %s",size,h,element),
      sprintf("M%d[i,k] <- V%d[i,k] + inner%d[i,k]", h,h,h), "}}")
    control <- "selOptions"
    if (any(s$best) && length(unique(s$publication_groups[rows])) > 1L) {
      control <- key("publicationControl")
      settings <- args$selOptions
      settings[s$best, 2L] <- 2
      args[[control]] <- cbind(settings, matrix(s$publication_groups[rows], nrow(settings), length(rows), byrow=TRUE))
    }
    extra <- ""
    if (s$sampling) {
      code <- c(code, sprintf("for(i in 1:%d){",size),
        sprintf("innovation%d[i] <- samplingContext[whichRow%d[i]]",h,h),
        sprintf("innovation%d[i+%d] <- samplingContext[N+whichRow%d[i]]",h,size,h), "}")
      extra <- sprintf(", V%d[,],inner%d[,],innovation%d[]", h,h,h)
    }
    code <- c(code, sprintf(paste0("obs%d[1:%d] ~ %s(mean%d[],M%d[,],se%d[],threshold[],w[branch,],",
      "selectionRanks[branch,],bin%d[],%s[branch,],thresholdReflected[]%s)"), h,size,
      if (s$sampling) "drmconditioned" else "drmselected", h,h,h,h,control,extra))
  }
  if (!any(grepl("selOptions",code,fixed=TRUE))) args$selOptions <- NULL
  # A non-best branch shares the data matrix but ignores group IDs.
  for (name in grep("^publicationControl",names(args),value=TRUE)) {
    args[[name]][!s$best, 2L] <- 3
  }
  working <- if (!s$sampling) {
    list(blocks=s$partition, predictor="selectedMean", covariance=sprintf("M%d[,]",seq_along(s$partition)))
  }
  if (!is.null(cluster)) {
    # Map each 1x1 block variance back to original observation order.
    pb <- character(n)
    pb[unlist(s$partition)] <- sprintf("M%d[1,1]", seq_along(s$partition))
    cluster$prec_blocks <- pb
    working <- cluster
  }
  list(data = args, code = code, working = working)
}
