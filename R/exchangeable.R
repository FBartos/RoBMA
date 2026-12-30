# Resolve units from the stored term layout. Within an interaction the
# nonexchangeable partner coefficients index separate SDs. All contrasts
# of the centered factors sharing that partner form one isotropic unit.
.factor_units <- function(d, kind) {
  if (is.null(d) || !kind %in% c("diag", "us")) return(list())
  units <- list()
  for (term in unique(d$terms)) {
    codes <- d$term_contrast[[term]]
    axes <- names(codes)[codes %in% c("meandif", "orthonormal")]
    if (!length(axes)) next
    partners <- setdiff(names(codes),axes)
    columns <- which(d$terms == term)
    parts <- strsplit(term,":",fixed=TRUE)[[1L]]
    cells <- expand.grid(lapply(d$levels[axes], seq_along), KEEP.OUT.ATTRS=FALSE)
    key <- if (length(partners)) {
      apply(d$columns[columns, partners, drop=FALSE],1L,paste,collapse=",")
    } else rep("all",length(columns))
    for (group in unique(key)) {
      ids <- columns[key==group]
      labels <- parts
      for (v in partners) {
        k <- d$columns[ids[1L],v]
        level <- if (codes[[v]] %in% c("treatment","independent")) {
          d$levels[[v]][which.max(d$contrasts[[v]][,k])]
        } else k
        labels[parts==v] <- paste0(v,"[",level,"]")
      }
      weights <- matrix(1,nrow(cells),length(ids))
      for (v in axes) {
        weights <- weights * d$contrasts[[v]][cells[[v]],d$columns[ids,v],drop=FALSE]
      }
      names <- vapply(seq_len(nrow(cells)), function(i) {
        out <- labels
        for (v in axes) out[parts==v] <- paste0(v,"[",d$levels[[v]][cells[[v]][i]],"]")
        paste(out,collapse=":")
      }, "")
      units[[length(units)+1L]] <- list(columns=ids, label=paste(labels,collapse=":"),
                                       weights=unname(weights), cells=names)
    }
  }
  units
}

.sd_labels <- function(plan) {
  if (is.null(plan$sd_labels)) plan$labels else plan$sd_labels
}

.sd_columns <- function(plan) {
  if (is.null(plan$sd_index)) seq_along(plan$labels) else which(!duplicated(plan$sd_index))
}

# Rotations of the coefficients of one term with these contrasts represent
# the same SD.
.one_sd_term <- function(plan) {
  term <- unique(plan$design$terms)
  plan$type == "id" && length(term) == 1L && any(plan$design$term_contrast[[term]] %in% c("meandif", "orthonormal"))
}

.units_differ <- function(basis, columns) {
  multiple <- abs(diag(basis))[columns]
  any(abs(multiple - multiple[1L]) > 1e-8 * multiple[1L])
}

# A level deviation adds the coefficients of a unit, which needs one scale.
.pair_units_differ <- function(basis, pair) {
  !pair$total && (.units_differ(basis, pair$left) || .units_differ(basis, pair$right))
}

# The columns that share the SD of a column
.sd_group <- function(plan, column) {
  if (.one_sd_term(plan)) return(seq_along(plan$labels))
  for (unit in plan$units) if (column %in% unit$columns) return(unit$columns)
  column
}

# The column that represents an SD in original units. Its coefficients can
# have different units, as the columns of poly(x, 2, raw = TRUE).
.sd_column <- function(plan, position) {
  column <- .sd_columns(plan)[position]
  group <- if (is.na(column)) column else .sd_group(plan, column)
  if (length(group) == 1L) return(column)
  if (.units_differ(.random_basis(plan$design), group)) {
    .unsupported("One SD in original units for coefficients with different units")
  }
  column
}

# A correlation with an exchangeable unit is meaningful for a level
# deviation or for the whole subspace, never for a chosen basis vector.
.exchangeable_pairs <- function(plan) {
  if (!length(plan$units) || plan$type!="us" || length(.sd_labels(plan))<2L) return(list())
  columns <- .sd_columns(plan)
  elements <- lapply(columns, function(j) {
    for (unit in plan$units) if (j %in% unit$columns) return(unit)
    list(columns=j, cells=plan$labels[j], label=plan$labels[j], weights=matrix(1), ordinary=TRUE)
  })
  result <- list()
  for (i in seq_len(length(elements)-1L)) for (j in seq.int(i+1L,length(elements))) {
    left <- elements[[i]]
    right <- elements[[j]]
    if (!isTRUE(left$ordinary) && (isTRUE(right$ordinary) || length(left$columns)>length(right$columns))) {
      left <- elements[[j]]
      right <- elements[[i]]
    }
    for (u in seq_along(left$cells)) for (v in seq_along(right$cells)) {
      label <- paste0("rho(",left$cells[u],",",right$cells[v],")")
      result[[label]] <- list(left=left$columns, right=right$columns, total=FALSE,
                              a=left$weights[u,], b=right$weights[v,])
    }
    if (!isTRUE(right$ordinary)) {
      label <- paste0("rho_total(",left$label,",",right$label,")")
      result[[label]] <- list(left=left$columns, right=right$columns, total=TRUE)
    }
  }
  result
}

.exchangeable_labels <- function(plan) names(.exchangeable_pairs(plan))

.unit_correlation <- function(plan, weights, basis, pair) {
  correlation <- function(x,y) {
    sx <- .covariance_product(weights, plan$pairs, x)
    sy <- .covariance_product(weights, plan$pairs, y)
    r <- rep(NA_real_, nrow(weights))
    ok <- sx>0 & sy>0
    r[ok] <- .covariance_product(weights,plan$pairs,x,y)[ok] / (sqrt(sx[ok])*sqrt(sy[ok]))
    r
  }
  X <- basis[pair$left,,drop=FALSE]
  Y <- basis[pair$right,,drop=FALSE]
  if (!pair$total) return(correlation(drop(pair$a %*% X),drop(pair$b %*% Y)))
  # With one multi-column unit the remaining axes are scalars. The
  # shared unit has identity correlation. Use the norm of the vector
  # of correlations with its orthogonal directions.
  if (nrow(Y)>1L && any(rowSums(Y!=0)!=1L)) .unsupported("A rotation mixing several exchangeable units")
  square <- numeric(nrow(weights))
  for (k in seq_len(nrow(Y))) square <- square + correlation(X[1L,],Y[k,])^2
  sqrt(square)
}

# In the identity-leading LKJ vine every signed level correlation has
# symmetric transformed Beta marginal. The squared multiple correlation
# is the squared projection onto the k-dimensional leading subspace.
.unit_law <- function(plan, label, standardized) {
  pair <- .exchangeable_pairs(plan)[[label]]
  if (is.null(pair)) .invalid("Unknown projected correlation.")
  if (!standardized && !is.null(plan$design)) {
    basis <- .random_basis(plan$design)
    if (any(rowSums(basis[c(pair$left,pair$right),,drop=FALSE]!=0)!=1L)) {
      .density_stop("The requested correlation mixes random axes. Use standardized_coefficients = TRUE.", kind="method")
    }
    if (.pair_units_differ(basis, pair)) .unsupported("A correlation in original units of coefficients with different units")
  }
  p <- length(plan$labels)
  k <- length(pair$right)
  eta <- plan$lkj_eta
  if (is.null(eta)) {
    law <- plan$laws[[plan$cor_id]]
    if (!pair$total) return(list(law=law, shift=0, slope=sign(pair$a*pair$b), total=FALSE))
    if (law$distribution=="point") return(list(law=prior("point",list(abs(law$lower))), shift=0, slope=1,total=FALSE))
    if (law$distribution!="uniform" || law$lower!= -1 || law$upper!=1) {
      .unsupported("An absolute correlation with a nonuniform scalar prior")
    }
    return(list(law=prior("uniform",list(0,1)), shift=0, slope=1, total=FALSE))
  }
  if (pair$total) {
    law <- prior("beta",list(k/2,eta+(p-k-1)/2))
    return(list(law=law, total=TRUE))
  }
  list(law=prior("beta",as.list(rep(eta+(p-2)/2,2L))),shift= -1,slope=2,total=FALSE)
}

.unit_prior <- function(plan,label,standardized) {
  info <- .unit_law(plan,label,standardized)
  if (info$total) return(.mapped_prior(info$law,"sqrt"))
  if (info$slope==1 && info$shift==0) return(info$law)
  .mapped_prior(info$law, "affine", info$slope, info$shift)
}

.unit_target <- function(a, plan, field, name, standardized, block=1L) {
  info <- .unit_law(plan,field,standardized)
  values <- if (!is.null(a$draws)) {
    scale <- .block_sd(.prediction_scales(a),block)
    if (!is.null(a$mv$components) && is.null(a$component_scale)) {
      scale <- scale * sqrt(.mv_shares(a,a$draws)[,block])
    }
    .random_measures(a,scale,standardized,all_coordinates=TRUE,block=block)[[field]]
  }
  if (!is.null(a$draws) && !length(values)) .invalid("Missing projected random correlation.")
  state <- list(id=NULL,law=info$law,rows=is.finite(values),probability=1,include=TRUE,
                fixed=info$law$distribution=="point", exchange=list(info=info,values=values))
  list(weights=setNames(1,name), gate=name, term=name, component="random", cases=list(state),
       power=1L, offset=0)
}

.unit_probability <- function(info, at) {
  if (!info$total) return(BayesTools::bt_law_probability(info$law, at, info$slope, info$shift))
  if (at<0) return(list(density=0,below=0,above=1,atom=0))
  p <- BayesTools::bt_law_probability(info$law, at^2)
  p$density <- if (at==0) {
    par <- info$law$parameters
    if (par$alpha==.5) 2/beta(.5,par$beta) else 0
  } else 2*at*p$density
  p
}
