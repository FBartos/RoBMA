# Worker records contain only integers and transition-time readouts.
# Reconstruct chain indices in the order of the JAGS sessions.
.sampler_details <- function(a) {
  runs <- a$fit$execution$reports
  if (!length(runs) || !length(a$sampler_plan)) return(list())
  detail <- traces <- list()
  groups <- vapply(a$sampler_plan,function(g) length(g$nodes),integer(1))
  starts <- cumsum(c(1L,utils::head(groups,-1L)))
  for (i in seq_along(runs)) {
    run <- runs[[i]]
    seen <- integer(length(groups))
    for (worker in run$workers) {
      for (entry in worker) {
        v <- entry[[1L]]
        group <- match(v[1L],starts)
        if (is.na(group)) .invalid("Sampler instrumentation has an undeclared source.")
        seen[group] <- seen[group]+1L
        chain <- seen[group]
        plan <- a$sampler_plan[[group]]
        if (!identical(plan$method,entry[[2L]])) .invalid("Sampler assignment changed during fitting.")
        simulated <- v[12:13]
        ordinary <- if (plan$coarse) v[6:7] - simulated else c(0, 0)
        detail[[length(detail)+1L]] <- data.frame(
          run=i, chain=chain, method=plan$method, nodes=paste(plan$nodes,collapse=","),
          dimension=v[3L], warm=v[4L], warm_accepted=v[5L], proposed=v[6L], accepted=v[7L],
          fallback=as.logical(v[8L]), redraws=v[9L], exact=v[10L], corrected=plan$coarse,
          ordinary=ordinary[1L], ordinary_accepted=ordinary[2L],
          simulated=simulated[1L], simulated_accepted=simulated[2L])
        if (plan$method=="FiniteReadout") {
          x <- entry[[3L]]
          key <- names(a$readouts)[match(plan$nodes,a$readouts)]
          if (is.null(x) || ncol(x)<run$sample*run$thin) .invalid("Incomplete finite sampler trace.")
          at <- ncol(x)-run$sample*run$thin+1L+(seq_len(run$sample)-1L)*run$thin
          if (is.null(traces[[key]])) traces[[key]] <- vector("list",run$chains)
          traces[[key]][[chain]] <- rbind(traces[[key]][[chain]],t(x[,at,drop=FALSE]))
        }
      }
    }
    if (any(seen!=run$chains)) .invalid("The JAGS sampler assignment is incomplete for this run.")
  }
  list(details=do.call(rbind,detail), probabilities=lapply(traces,function(by_chain) {
    result <- do.call(rbind,by_chain)
    if (nrow(result)!=nrow(a$draws) || any(!is.finite(result)) ||
        any(abs(rowSums(result)-1)>1e-8)) .invalid("Invalid conditional probability trace.")
    result
  }))
}

# Use the same per-direction rates for the full report and for the warning
# about the accuracy of the proposal on integrated corrections.
.correction_rates <- function(d, proposed, accepted) {
  used <- which(d$corrected & proposed > 0)
  n <- proposed[used]
  eff_dim <- pmin(as.numeric(d$dimension[used]), 4)
  eff_dim[d$method[used] == "EllipticalSlice"] <- 1
  rate <- (accepted[used] / n)^(1 / eff_dim)
  judged <- sum(rate * n)
  list(judged = judged, overall = if (length(n)) judged / sum(n) else NA_real_,
       minimum = if (any(n >= 1000)) min(rate[n >= 1000]) else NA_real_)
}

#' @title Inspect selection sampler activity
#'
#' @description Inspect correction counts in the current process or the sampler
#' record of a fitted model.
#'
#' @details Without a fit, the sampler report counts process-local corrections
#' since the last reset. With a fit it aggregates corrected samplers over chains
#' and extensions. Counts for sampling exclude adaptation and include burn-in and
#' iterations between thinned draws. For a block of d directions the judged rate
#' is the acceptance fraction raised to `1 / min(d, 4)`. Elliptical slice updates
#' use the raw rate. The overall rate weights these rates by proposal counts. The
#' minimum covers samplers with at least 1,000 proposals. Undefined rates are
#' missing. The \code{requested}, \code{effective} and \code{assignments}
#' attributes separate settings from actual sampler ownership. \code{details}
#' records the individual samplers, adaptation outcomes, exact updates and prior
#' refreshes. \code{probabilities} contains the requested transition-time
#' probabilities aligned with the retained draws. The \code{nested_weights}
#' attribute describes any shared weight coordinates.
#'
#' For each corrected sweep, `sampling_simulated` counts proposals that
#' attempted auxiliary draws for any block, even if an attempt limit led
#' to integration. The remaining corrections count as `sampling_ordinary`.
#' The corresponding accepted counts are `sampling_simulated_accepted` and
#' `sampling_ordinary_accepted`. Column names in `details` omit the
#' `sampling_` prefix. Extra shift and scale moves are excluded.
#'
#' For fits with discrete model choices the `movement` attribute contains
#' `component`, `chain`, `state`, `draws`, `switches`, `visited` and
#' `constant`. Each state's row repeats the switch count for the whole chain
#' and component. The draw counts include unvisited states with zero draws.
#' Without discrete choices the attribute is absent. A constant chain can
#' reflect overwhelming evidence or poor mixing. Inspect the other chains and
#' try alternative parameterizations before interpreting a boundary estimate.
#'
#' The `sampling_proposed` and `sampling_accepted` fields give raw counts for
#' corrected updates. Each row of `details` identifies the run, chain, method,
#' nodes and dimension, separating warm-up counts (`warm` and `warm_accepted`)
#' from `proposed` and `accepted`. The `fallback` and `corrected` flags
#' distinguish the adaptation decision from assignment to a corrected update.
#' Both `fallback_samplers` and `fallback_low_acceptance` count rows marked as
#' fallbacks. The `sampling_judged` field sums each judged rate times its
#' proposal count. The reported rates include all corrected proposals.
#' Auxiliary draws introduce additional variation, so the low acceptance
#' warning uses only corrections by integration (`sampling_ordinary`).
#' With at least 1,000 such proposals, `RoBMA_selection_sampler_low_acceptance`
#' warns if their overall or minimum judged rate falls below `min_acceptance`.
#' The minimum again requires 1,000 such proposals per sampler.
#'
#' @param clear Reset process counters. Use `FALSE` with a fit.
#'
#' @param fit A fitted analysis. Omit \code{fit} for process information.
#'
#' @return A data frame of proposals, acceptances, correction rejections and the
#' raw acceptance rate for the process. With a fit, a one-row summary of the
#' corrected samplers, acceptance checks and record completeness.
#'
#' @seealso [selection_cache_info()]
selection_sampler_info <- function(clear = FALSE, fit = NULL) {
  .flag(clear,"clear")
  if (is.null(fit)) {
    value <- BayesTools::bt_sampler_counts(clear)
    return(data.frame(component="coarse_corrected", proposed=value[1], accepted=value[2],
      correction_rejected=value[1]-value[2], acceptance_rate=if (value[1]>0) value[2]/value[1] else NA_real_))
  }
  a <- .analysis(fit)
  if (clear) .invalid("A fitted sampler record cannot be cleared.")
  reports <- .sampler_details(a)
  d <- reports$details
  used <- which(d$corrected %in% TRUE)
  n <- d$proposed[used]
  accepted <- d$accepted[used]
  rates <- .correction_rates(d, d$proposed, d$accepted)
  threshold <- a$sampler_policy$selection.coarse_min_acceptance
  effective <- if (is.null(d)) "jags.default" else if (length(used)) "slice.coarse" else "slice"
  info <- data.frame(sampler=a$sampler_policy$selection.sampler, min_acceptance=threshold,
    samplers=length(used),fallback_samplers=sum(d$fallback),fallback_low_acceptance=sum(d$fallback),
    sampling_proposed=sum(n),sampling_accepted=sum(accepted),sampling_judged=rates$judged,
    acceptance_rate=rates$overall, min_sampler_rate=rates$minimum,
    complete=length(a$sampler_plan)>0L && !is.null(d),
    sampling_ordinary=sum(d$ordinary[used]), sampling_ordinary_accepted=sum(d$ordinary_accepted[used]),
    sampling_simulated=sum(d$simulated[used]), sampling_simulated_accepted=sum(d$simulated_accepted[used]))
  attr(info,"requested") <- a$sampler_policy
  attr(info,"effective") <- effective
  attr(info,"assignments") <- a$fit$execution$samplers
  attr(info,"details") <- d
  attr(info,"movement") <- .indicator_movement(a)
  attr(info,"probabilities") <- reports$probabilities
  attr(info,"nested_weights") <- a$nested_weights
  info
}

.check_sampler <- function(object) {
  if (!length(object$analysis$sampler_plan)) return(invisible(NULL))
  info <- selection_sampler_info(fit=object)
  if (info$sampling_ordinary < 1000) return(invisible(NULL))
  d <- attr(info, "details")
  rates <- .correction_rates(d, d$ordinary, d$ordinary_accepted)
  if (any(c(rates$overall, rates$minimum) < info$min_acceptance, na.rm = TRUE)) {
    exchange <- any(vapply(object$analysis$sampler_plan, function(g) isTRUE(g$exchange), TRUE))
    advice <- if (exchange) {
      "Inspect the ordinary corrections in selection_sampler_info(fit = fit) and check effective sample sizes."
    } else {
      "Inspect selection_sampler_info(fit = fit) or refit with selection.sampler = 'slice'."
    }
    warning(warningCondition(paste("The corrected sampler has low acceptance.", advice),
      class="RoBMA_selection_sampler_low_acceptance",call=NULL))
  }
  invisible(NULL)
}

# A trace of an active slab can mix while its inclusion indicator never
# moves. Enumerate the declared states, including those absent in a chain.
.indicator_movement <- function(a) {
  groups <- unique(c(names(a$model$gates), .mixture_terms(a),
                     if (length(a$bias$kind)>1L) "bias"))
  if (!length(groups)) return(NULL)
  states <- .model_states(a)
  chains <- split(seq_along(a$chain),a$chain)
  pieces <- lapply(groups, function(key) {
    levels <- .component_states(a,key)
    do.call(rbind, lapply(seq_along(chains), function(i) {
      selected <- states[chains[[i]],key]
      count <- tabulate(match(selected,levels),length(levels))
      if (sum(count)!=length(selected)) .invalid("A sampled state has no component declaration.")
      data.frame(component=key,chain=i,state=levels,draws=count,
        switches=sum(diff(selected)!=0),visited=count>0,constant=length(unique(selected))==1L)
    }))
  })
  do.call(rbind,pieces)
}

.component_states <- function(a, key) {
  if (key=="bias") return(seq_along(a$bias$kind))
  id <- names(a$model$groups)[match(key, a$model$groups)]
  n <- function(law) if (is.null(law)) 0L else max(1L,length(law$laws))
  law <- if (identical(id, a$budget$id)) a$budget$total else a$priors[[id]]
  if (key %in% .mixture_terms(a)) return(seq_len(n(law)+n(a$nulls[[id]])))
  1:2
}
