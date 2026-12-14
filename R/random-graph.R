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
  if (.selected(spec)) .unsupported("A latent parameterization override in a selection model")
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
  list(code=code, data=data, monitor=monitor)
}
