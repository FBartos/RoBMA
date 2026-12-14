# Alternate coordinate systems for the same random coefficient law.
# Release-level monitors are declared before assembling the observation
# graph. Never include these conditional children in the marginal bridge.
.block_controls <- function(settings, keys) {
  controls <- lapply(keys, function(key) {
    b <- settings$blocks[[key]]
    inherit <- function(name) if (!is.null(b[[name]])) b[[name]] else settings[[name]]
    mode <- inherit("parameterization")
    if (!is.null(mode) && (!is.character(mode) || length(mode) != 1L ||
        !mode %in% c("auto","centered","mean_centered","noncentered"))) {
      .invalid("Choose auto, noncentered, centered, or mean_centered random sampling.")
    }
    monitor <- inherit("monitor")
    levels <- inherit("new_levels")
    if (!inherits(monitor, "bt_monitor") || !inherits(levels, "bt_new_levels")) {
      .invalid("Use random_monitor and random_new_levels for random block policies.")
    }
    list(mode = mode, monitor = monitor, levels = levels)
  })
  setNames(controls, keys)
}

.random_backend <- function(spec) {
  mv <- spec$mv
  if (!length(mv$blocks)) return(NULL)
  controls <- mv$controls
  explicit <- vapply(controls, function(x) !is.null(x$mode) || x$monitor$coefficients, logical(1))
  if (!any(explicit)) return(NULL)
  if (.selected(spec)) return(.selection_backend(spec, controls))
  if (mv$singular) .invalid("Latent coefficient sampling needs nonsingular sampling errors.")
  if (mv$mode %in% c("latent", "whitened")) .invalid("Do not combine two sampling representation overrides.")
  for (j in seq_along(controls)) {
    control <- controls[[j]]
    key <- if (is.null(spec$component_scale)) "tau" else {
      spec$component_scale$roots[[spec$component_scale$block_root[j]]]$id
    }
    positive <- spec$priors[[key]]$upper > 0 && is.null(spec$nulls[[key]]) &&
      !length(mv$switches) && !any(diag(mv$blocks[[j]]) <= 0)
    if (is.null(control$mode) || control$mode == "auto") {
      control$mode <- if (positive && anyDuplicated(mv$terms[[j]]) && is.null(spec$scale) &&
        is.null(spec$component_scale)) "centered" else "noncentered"
    }
    if (control$mode != "noncentered" && !positive) {
      .invalid("Centered random coefficients require an active, strictly positive SD.")
    }
    control$root <- key
    if (!is.null(spec$component_scale)) {
      root <- spec$component_scale$roots[[spec$component_scale$block_root[j]]]
      if (length(root$axis_ids)) control$root <- paste0(root$node,"[1]")
    }
    control$spread <- if (is.null(spec$component_scale)) "spread" else
      spec$component_scale$roots[[spec$component_scale$block_root[j]]]$node
    controls[[j]] <- control
  }
  controls
}

# In a centered chart the latent density at its mean grows as the
# scale approaches zero. Start a directly sampled SD in the interior
# of its prior before the first latent update. Extensions use saved state.
.centered_starts <- function(spec) {
  starts <- list()
  for (block in spec$random_backend) {
    if (!isTRUE(block$mode %in% c("centered","mean_centered")) ||
        is.null(block$root) || !block$root %in% names(spec$model$priors)) next
    node <- spec$model$bindings[[block$root]]
    site <- spec$model$sites[[node]]
    if (is.null(site) || !is.null(site$gate)) next
    starts[[node]] <- BayesTools::bt_quantile(site$law, .5)
  }
  starts
}

.random_graph <- function(a) {
  mv <- a$mv
  data <- list()
  code <- character()
  monitor <- character()
  eta <- "linear[i]"
  for (j in seq_along(mv$blocks)) {
    kind <- a$random_backend[[j]]
    group <- as.integer(mv$terms[[j]])
    rows <- match(seq_len(max(group)), group)
    K <- mv$blocks[[j]][rows,rows,drop=FALSE]
    plan <- .effect_plan(a, j)
    Z <- if (is.null(plan)) matrix(1, length(group), 1L) else plan$Z
    pairs <- if (is.null(plan)) matrix(1L, 1, 2) else plan$pairs
    p <- ncol(Z)
    size <- p*nrow(K)
    base <- paste0("block", j)
    node <- function(id) paste0(base,id)
    data[[node("G")]] <- K
    data[[node("Z")]] <- unname(Z)
    data[[node("Group")]] <- group
    axes <- which(.block_owner(a) == j)
    matrix_ids <- matrix("0",p,p)
    matrix_ids[pairs] <- mv$expr[axes]
    matrix_ids[upper.tri(matrix_ids)] <- t(matrix_ids)[upper.tri(matrix_ids)]
    for (r in seq_len(p)) for (s in seq_len(p)) code <- c(code,
      sprintf("%s[%d,%d] <- (%s)", node("C"),r,s,matrix_ids[r,s]))
    centered <- kind$mode != "noncentered"
    scaling <- if (centered) paste0("*", kind$root, "^2") else ""
    code <- c(code, sprintf("for(g in 1:%d){ for(h in 1:%d){", nrow(K), nrow(K)),
      sprintf("for(c1 in 1:%d){ for(c2 in 1:%d){", p,p),
      sprintf("%s[(g-1)*%d+c1,(h-1)*%d+c2] <- %s[g,h]*%s[c1,c2]%s",
        node("Cov"), p,p,node("G"),node("C"),scaling), "}}}}")
    if (centered) {
      if (inherits(try(chol(K),silent=TRUE),"try-error")) .invalid("Centered random sampling needs a positive definite group covariance.")
      center <- rep("0", p)
      if (kind$mode == "mean_centered") {
        for (c in seq_len(p)) {
          match_column <- which(vapply(seq_len(ncol(a$design$matrix)), function(idx)
            all(a$design$matrix[,idx] == Z[,c]), logical(1)))
          if (length(match_column)!=1L) .invalid("Mean centering requires one matching location column per random coefficient.")
          center[c] <- paste0("coefficient", match_column)
        }
      }
      code <- c(code, sprintf("%s[%d] <- %s", node("Mean"), seq_len(size), rep(center,nrow(K))),
        sprintf("%s[1:%d,1:%d] <- inverse(%s[,])", node("Precision"),size,size,node("Cov")),
        if (size==1L) sprintf("%s[1] ~ dnorm(%s[1], %s[1,1])", node("B"),node("Mean"), node("Precision")) else
          sprintf("%s[1:%d] ~ dmnorm(%s[], %s[,])", node("B"),size,node("Mean"),node("Precision")),
        sprintf("for(l in 1:%d){ %s[l] <- (%s[l] - %s[l]) / %s }",
                size,node("Unit"),node("B"),node("Mean"),kind$root))
    } else {
      code <- c(code, sprintf("for(l in 1:%d){ %s[l] ~ dnorm(0,1) }", size,node("Raw")),
                sprintf("%s[1:%d] <- rmproject(%s[,],%s[])", node("Unit"),size,node("Cov"),node("Raw")))
    }
    for (h in seq_len(size)) {
      label <- sprintf("mu__xREx__%s",names(mv$blocks)[j])
      append <- function(field, value) {
        id <- sprintf("%s_xRE_%sx[%d,%d]",label,field,(h-1L)%/%p+1L,(h-1L)%%p+1L)
        binding <- paste0(node(field),h)
        monitor[id] <<- binding
        code <<- c(code, paste(binding,"<-",value))
      }
      if (kind$monitor$latent) {
        if (centered) append("center",sprintf("%s[%d]",node("B"),h))
        else append("Z",sprintf("%s[%d]",node("Raw"),h))
      }
      if (kind$monitor$coefficients) append("coef",sprintf("%s * %s[%d]",kind$root,node("Unit"),h))
    }
    terms <- sprintf("%s[i,%d] * %s[(%s[i]-1)*%d+%d]", node("Z"),seq_len(p),node("Unit"),
                     node("Group"),p,seq_len(p))
    eta <- paste0(eta," + ",kind$spread,"[i] * (",paste(terms,collapse=" + "),")")
  }
  if (!is.null(a$bias)) {
    data$se <- a$se
    data$eligible <- as.numeric(!a$bias$exempt)
    eta <- paste0(eta, " + ", a$bias$sign, "*eligible[i]*(PET*se[i] + PEESE*se[i]^2)")
  }
  data$sampleY <- a$y
  data$samplePrecision <- chol2inv(chol(a$V))
  code <- c(code,sprintf("for(i in 1:N){ sampledMean[i] <- %s }",eta),
            "sampleY[1:N] ~ dmnorm(sampledMean[],samplePrecision[,])")
  list(code=code, data=data, monitor=monitor,
       working=list(blocks=list(seq_along(a$y)), covariance=a$V, predictor="sampledMean"))
}

# Selection fixes the integration boundary before any choice of sampler.
# Integrated sources have no latent coordinate to translate. For a retained
# membership intercept, translate the sampled Gaussian, then recover the
# standard-normal innovation consumed by every existing likelihood path.
.selection_backend <- function(a, controls) {
  s <- a$selection
  if (is.null(s)) .invalid("A retained random sampling request needs an explicit selection plan.")
  for (j in seq_along(controls)) {
    control <- controls[[j]]
    key <- s$keys[j]
    control$retained <- j %in% s$retained
    if (!control$retained) {
      if (identical(control$mode, "mean_centered")) {
        .invalid(paste0("Mean-centered parameterization is unavailable for integrated selection source '",
          key, "'. Use 'random_block(parameterization = \"centered\")' or ",
          "'random_block(parameterization = \"noncentered\")' in 'prior_heterogeneity'."))
      }
      if (control$monitor$coefficients) .unsupported("Coefficient monitors for integrated selection sources")
      controls[[j]] <- control
      next
    }
    mode <- control$mode
    if (is.null(mode) || mode == "auto") mode <- "noncentered"
    control$mode <- mode
    if (mode != "noncentered" || control$monitor$coefficients) {
      if (is.null(s$membership[[j]]) || !is.null(.effect_plan(a, j))) {
        .unsupported("Centered sampling or coefficient monitors outside retained selection intercepts")
      }
      root <- if (is.null(a$component_scale)) "tau" else {
        a$component_scale$roots[[a$component_scale$block_root[j]]]$id
      }
      control$root <- root
      control$mean <- "0"
      if (mode == "mean_centered") {
        intercept <- which(a$design$terms == "intercept")
        if (length(intercept) != 1L) .invalid("Mean centering requires one matching location intercept.")
        control$mean <- paste0("coefficient", intercept)
      }
      if (mode != "noncentered") {
        positive <- function(law) is.null(law) || (law$lower >= 0 && law$upper > 0)
        valid <- !is.null(a$priors[[root]]) && positive(a$priors[[root]]) &&
          positive(a$nulls[[root]]) && !key %in% names(a$mv$switches)
        if (length(a$mv$blocks) == 2L && is.null(a$mv$component_plan)) {
          for (law in list(a$priors$rho, a$nulls$rho)) {
            if (!is.null(law)) valid <- valid && if (j == 1L) law$lower < 1 else law$upper > 0
          }
        }
        if (!valid) .invalid(paste("Centered sampling needs a strictly positive SD in every model for", key))
      }
    }
    controls[[j]] <- control
  }
  controls
}

.selection_coordinates <- function(a) {
  code <- character()
  monitor <- character()
  charts <- list()
  for (j in a$selection$retained) {
    control <- a$random_backend[[j]]
    if (is.null(control$root)) next
    groups <- seq_len(max(a$selection$membership[[j]]))
    axis <- which(a$selection$owner == j)
    sd <- paste0("contextSD", j)
    code <- c(code, sprintf("%s <- %s * sqrt(shape[%d])", sd, control$root, axis))
    for (g in groups) {
      node <- paste0("contextB", j, "g", g)
      id <- sprintf("context%d[%d]", j, g)
      label <- paste0("mu__xREx__", a$selection$keys[j], "_xRE_")
      if (control$mode != "noncentered") {
        charts[[id]] <- list(node = node, mean = control$mean, sd = sd)
        if (control$monitor$latent) monitor[sprintf("%scenterx[%d,1]", label, g)] <- node
      }
      if (control$monitor$coefficients) {
        effect <- paste0("contextEffect", j, "g", g)
        code <- c(code, sprintf("%s <- %s * %s", effect, sd, id))
        monitor[sprintf("%scoefx[%d,1]", label, g)] <- effect
      }
    }
  }
  list(code = code, monitor = monitor, charts = charts)
}
