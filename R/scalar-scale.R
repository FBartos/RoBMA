# At the original origin, SD = tau * exp(w' b). Preserve the observed
# slope vector for the posterior chart, and integrate its declared
# Normal mixture independently for the prior. The log version excludes
# structural zero-SD states, where it is undefined.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Heterogeneity at the predictor origin
#'
#' Builds scalar hypotheses for the scale intercept, its logarithm and its variance.
#'
#' @section Model and estimand of the scale intercept:
#' In a scale regression with root SD \eqn{T} and fitted slope vector
#' \eqn{\beta}, the SD at design row \eqn{z} is \eqn{T\exp(z^\top\beta)}.
#' The reported intercept is \eqn{Y=T\exp(w^\top\beta)} at the requested
#' origin. Its variance is \eqn{Y^2}. The log intercept is
#' \eqn{\log T+w^\top\beta} only where \eqn{T>0}.
#'
#' @section Derivation:
#' 1. At the fitted origin \eqn{w=0}. Otherwise take the slope entries in the
#'    first row of `.original_basis()` as `map`, treating magnitudes below
#'    \eqn{10^{-10}} as rounding error. For a predictor centered at \eqn{m}
#'    and divided by \eqn{s}, its weight is \eqn{-m/s}.
#' 2. `BayesTools::bt_linear_law()` takes the model and nonzero contrast
#'    without conditioning on slope inclusion. `BayesTools::bt_project()`
#'    takes the fit and same weights to give sampled shifts and atom flags.
#'    Exponentiate each sampled shift for the posterior `multiplier`.
#'    With `.total_division()` the slopes and the SD are dependent in the prior,
#'    and `.divided_part()` averages over both.
#' 3. For each root gate, multiply its probability by the weights returned
#'    by `BayesTools::bt_components()` for the corresponding law. Match
#'    `selected` rows by event and mixture choice. Omit a zero SD only for
#'    the log target. `.scale_total_target()` sets `power` for a total variance.
#'
#' @section What must not change:
#' Keep slope dependence within posterior rows. A log test excludes structural
#' zeros and a natural-scale test retains them.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-astra-final-fixes.R` (original origin)
#'
#' @param a Prepared analysis.
#' @param label Reported intercept label.
#' @param standardized Whether to evaluate at the fitted origin.
#' @param reference Optional component root and log flag.
#' @return Scalar cases with scale shifts and the reporting map.
#' @noRd
.scale_target <- function(a, label, standardized, reference = NULL) {
  logged <- if (is.null(reference)) label == "log_tau_intercept" else reference$logged
  id <- if (is.null(reference)) "tau" else reference$root$id
  d <- if (is.null(reference)) a$scale else reference$root$design
  map <- if (standardized) matrix(numeric(), 1L, 0L) else .scale_origin(d)
  map <- map[, colSums(abs(map)) > 0, drop = FALSE]
  shift <- NULL
  if (!standardized && ncol(map)) shift <- .origin_shift(a, map)
  branches <- list()
  for (on in c(TRUE, FALSE)) {
    law <- if (on) a$priors[[id]] else a$nulls[[id]]
    if (is.null(law)) next
    mass <- a$model$inclusion[[id]]
    cases <- BayesTools::bt_components(list(law))
    choice <- if (!is.null(a$fit)) a$fit$choices[[id]][[if (on) "on" else "off"]] else NULL
    for (j in seq_along(cases)) {
      selected <- if (is.null(a$events)) logical() else a$events[, id] == on
      if (length(choice) && length(selected)) selected <- selected & choice == j
      prob <- cases[[j]]$probability * if (on) mass else 1 - mass
      state <- .scalar_case(id, cases[[j]]$laws[[1L]], selected, prob, on)
      if (state$fixed && state$shift == 0) {
        if (logged) next
      } else state$scale_shift <- shift
      branches[[length(branches) + 1L]] <- state
    }
  }
  list(weights = setNames(1, label), gate = id, term = label, component = "scale",
       cases = branches, power = 1L, logged = logged, offset = 0)
}

# The factor of the SD at the original origin
# Model and estimand in .scale_target().
.origin_shift <- function(a, map) {
  shift <- list(weights = .contrast_row(map, 1L))
  # The prior of a part of the total averages over draws of the slopes instead.
  if (is.null(a$budget$unit_variance)) shift$prior <- BayesTools::bt_linear_law(a$model, shift$weights, conditional = FALSE)
  if (is.null(a$fit)) return(shift)
  z <- bt_project(a$fit, map)
  shift$multiplier <- exp(as.numeric(z$values))
  shift$fixed <- as.logical(z$atom)
  if (any(!is.finite(shift$multiplier) | shift$multiplier <= 0)) {
    .density_stop("The slope shift at the original origin cannot be represented.", kind = "method")
  }
  shift
}

# An SD that is a share of tau moves with the scale intercept. Without a
# divided total, a product of the share and the shift has no prior here.
# Model and estimand in .divided_part().
.shift_cases <- function(a, target, standardized) {
  if (!.scale_shifted(a, standardized)) return(target)
  if (is.null(a$budget$unit_variance)) .stop_shifted_sd()
  map <- .scale_origin(a$scale)
  shift <- .origin_shift(a, map[, colSums(abs(map)) > 0, drop = FALSE])
  target$cases <- lapply(target$cases, function(s) {
    if (s$slope != 0) s$scale_shift <- shift
    s
  })
  target
}

# The total SD or variance of several random effects at the scale intercept.
# Model and estimand in .scale_target().
.scale_total_target <- function(a, label, standardized, component, root = NULL) {
  if (!component %in% c("auto", "random", if (label == "tau2") "scale")) {
    .invalid("Use the random component for a variance allocation.")
  }
  target <- if (is.null(root)) .scale_target(a, "tau", standardized) else
    .scale_target(a, root$id, standardized, list(logged = FALSE, root = root))
  target$weights <- setNames(1, label)
  target$term <- label
  target$component <- "random"
  target$power <- if (startsWith(label, "tau2")) 2L else 1L
  target
}

.stop_shifted_sd <- function() {
  .density_stop(paste("This SD is a multiple of the scale intercept, which depends on the scale predictors.",
                      "Use standardized_coefficients = TRUE."), kind = "shifted")
}

# Predictors that are not centered move the scale intercept in original units.
# Model and estimand in .scale_target().
.scale_shifted <- function(a, standardized) {
  !standardized && length(a$scale$ids) > 1L && any(.scale_origin(a$scale) != 0)
}

# The weights of the scale slopes in the intercept in original units. A
# centered predictor leaves weights of rounding size.
# Model and estimand in .scale_target().
.scale_origin <- function(d) {
  map <- .original_basis(d)[1L, -1L, drop = FALSE]
  map[abs(map) < 1e-10] <- 0
  map
}

# The draws in which the slopes do not move the scale intercept continuously
# Model and estimand in .scale_target().
.fixed_origin <- function(a, d, standardized) {
  if (.report_standardized(d, standardized)) return(rep(TRUE, nrow(a$draws)))
  weights <- .scale_origin(d)
  if (all(weights == 0)) return(rep(TRUE, nrow(a$draws)))
  bt_project(a$fit, weights)$atom[, 1L]
}

# Exact / s-coordinate quantile-anchored integration for Y = T * exp(S),
# where T ~ law (supported on [t_lo, t_hi] subseteq [0, Inf]) and S ~ Normal(mu, sd).
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior at the original scale intercept
#'
#' Integrates a normal slope shift for scalar tests and projected prior densities.
#'
#' @section Model and estimand of a shifted SD prior:
#' Within a mixture component the root \eqn{T\ge0} is independent of
#' \eqn{S\sim N(\mu,\sigma^2)}. The original SD is \eqn{Y=T e^S}.
#' The targets are its density, atom and strict tails at \eqn{x} (`at`).
#'
#' @section Derivation:
#' 1. For a constant shift, pass the root law, threshold and scale
#'    \eqn{e^\mu} to `BayesTools::bt_law_probability()`. For continuous
#'    roots the code also treats \eqn{\sigma<10^{-10}} as zero.
#'    A fixed positive `shift` \eqn{t} gives log mean \eqn{\log t+\mu}
#'    and log SD \eqn{\sigma}. For an untruncated lognormal root add log
#'    means and log variances. A zero root stays at zero.
#' 2. Otherwise, at fixed \eqn{s} the inverse is `y_val` \eqn{=xe^{-s}}.
#'    For positive \eqn{x} and support \eqn{[L,H]} it lies inside support
#'    between `s_lo` \eqn{=l=\log(x/H)} and `s_hi` \eqn{=h=\log(x/L)}.
#'    With \eqn{\phi_S(s)=e^{-(s-\mu)^2/(2\sigma^2)}/(\sigma\sqrt{2\pi})},
#'    \deqn{P(Y<x)=P(S<l)+\int_l^h F_T(xe^{-s})\phi_S(s)\,ds,}
#'    \deqn{P(Y>x)=P(S>h)+\int_l^h [1-F_T(xe^{-s})]\phi_S(s)\,ds,}
#'    \deqn{f_Y(x)=\int_l^h f_T(xe^{-s})e^{-s}\phi_S(s)\,ds.}
#'    At zero, \eqn{f_Y(0+)=f_T(0+)E[e^{-S}]=f_T(0+)e^{-\mu+\sigma^2/2}}.
#' 3. Add `base_bel` and `base_abv` outside the integration interval.
#'    Use `BayesTools::bt_quantile()` on the root to place cuts,
#'    `BayesTools::bt_law_probability()` at the inverse for tails and
#'    `.eval_root_log_density_t()` for the normalized root density.
#'    Near natural beta or gamma endpoints divide raw tails by the retained
#'    prior mass, recovered from the normalized density constant.
#' 4. For endpoint distance \eqn{d u^q} use Jacobian \eqn{dq u^{q-1}}.
#'    Infinite tails use \eqn{d u/(1-u)} with Jacobian \eqn{d/(1-u)^2}.
#'    Check convergence and `active_mass` \eqn{=P(l<S<h)} before combining
#'    the two tails. `.scale_probability()` averages each field with the
#'    slope mixture probabilities.
#'
#' @section What must not change:
#' The density alone needs the inverse scale factor. For a log intercept
#' `.scalar_prior()` applies a further factor \eqn{e^z} at log threshold \eqn{z}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-prior-variance.R`
#'
#' @param law,mu,sd Root law, mean and SD of the normal log shift.
#' @param at Threshold on the SD scale.
#' @param fixed,shift Whether the root is fixed and its fixed value.
#' @param need Requested fields.
#' @return Named vector of density, lower tail, upper tail and atom mass.
#' @noRd
.scale_shift_law_prob <- function(law, mu, sd, at, fixed = FALSE, shift = 0, need = "all") {
  # a centered predictor leaves a shift of rounding size
  if (sd == 0 || (!fixed && sd < 1e-10)) return(unlist(BayesTools::bt_law_probability(law, at, exp(mu)), use.names = TRUE))
  if (at < 0) return(c(density = 0, below = 0, above = 1, atom = 0))
  if (fixed) {
    if (shift <= 0) {
      return(c(density = 0, below = as.numeric(shift < at), above = as.numeric(shift > at),
               atom = as.numeric(shift == at)))
    }
    center <- mu + log(shift)
    return(c(density = stats::dlnorm(at, center, sd),
             below = stats::plnorm(at, center, sd, lower.tail = TRUE),
             above = stats::plnorm(at, center, sd, lower.tail = FALSE), atom = 0))
  }
  if (at == 0) {
    d0 <- if (identical(need, "probability")) 0 else if (law$lower > 0) 0 else {
      ld0 <- BayesTools::bt_log_density(law, 0)
      if (is.infinite(ld0) && ld0 > 0) Inf else if (is.finite(ld0)) exp(ld0 - mu + sd^2 / 2) else 0
    }
    return(c(density = d0, below = 0, above = 1, atom = 0))
  }
  if (identical(law$distribution, "lognormal") && law$lower == 0 && law$upper == Inf) {
    m_tot <- law$parameters$meanlog + mu
    s_tot <- sqrt(law$parameters$sdlog^2 + sd^2)
    return(c(density = stats::dlnorm(at, m_tot, s_tot),
             below = stats::plnorm(at, m_tot, s_tot, lower.tail = TRUE),
             above = stats::plnorm(at, m_tot, s_tot, lower.tail = FALSE), atom = 0))
  }

  t_lo <- max(0, law$lower)
  t_hi <- law$upper
  s_lo <- if (is.finite(t_hi)) log(at) - log(t_hi) else -Inf
  s_hi <- if (t_lo > 0) log(at) - log(t_lo) else Inf
  base_bel <- if (is.finite(s_lo)) stats::pnorm(s_lo, mu, sd, lower.tail = TRUE) else 0
  base_abv <- if (is.finite(s_hi)) stats::pnorm(s_hi, mu, sd, lower.tail = FALSE) else 0
  active_mass <- if (!is.finite(s_lo) && !is.finite(s_hi)) {
    1
  } else if (!is.finite(s_lo)) {
    stats::pnorm(s_hi, mu, sd, lower.tail = TRUE)
  } else if (!is.finite(s_hi)) {
    stats::pnorm(s_lo, mu, sd, lower.tail = FALSE)
  } else {
    pl_abv <- stats::pnorm(s_lo, mu, sd, lower.tail = FALSE)
    ph_bel <- stats::pnorm(s_hi, mu, sd, lower.tail = TRUE)
    if (pl_abv < ph_bel) max(0, pl_abv - base_abv) else max(0, ph_bel - base_bel)
  }

  q_grid <- c(1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99,
              1 - 1e-4, 1 - 1e-6, 1 - 1e-9, 1 - 1e-12)
  t_q <- BayesTools::bt_quantile(law, q_grid)
  t_q <- t_q[is.finite(t_q) & t_q > 0]
  s_t <- log(at) - log(t_q)
  s_n <- mu + sd * c(-10, -8, -6, -4, -2.5, -1, 0, 1, 2.5, 4, 6, 8, 10)
  s_tail <- numeric(0)
  h_lo <- Inf
  h_hi <- Inf
  if (is.finite(s_lo) && mu < s_lo) {
    h_lo <- min(sd, sd^2 / (s_lo - mu))
    s_tail <- c(s_tail, s_lo + h_lo * c(0.25, 1, 2.5, 6, 15, 35))
  }
  if (is.finite(s_hi) && mu > s_hi) {
    h_hi <- min(sd, sd^2 / (mu - s_hi))
    s_tail <- c(s_tail, s_hi - h_hi * c(0.25, 1, 2.5, 6, 15, 35))
  }
  t_med <- BayesTools::bt_quantile(law, 0.5)
  s_mid <- if (is.finite(t_med) && t_med > 0) 0.5 * (mu + log(at) - log(t_med)) else mu
  s_raw <- c(s_t, s_n, s_tail, s_mid)
  s_in <- s_raw[is.finite(s_raw) & s_raw > s_lo & s_raw < s_hi]

  tail_sc <- max(sd, 1)
  cap_lo <- if (is.finite(s_lo)) s_lo else if (length(s_in)) min(s_in) else min(mu - 4 * sd, if (is.finite(s_hi)) s_hi - tail_sc else mu - 4 * sd)
  cap_hi <- if (is.finite(s_hi)) s_hi else if (length(s_in)) max(s_in) else max(mu + 4 * sd, if (is.finite(s_lo)) s_lo + tail_sc else mu + 4 * sd)
  if (cap_hi <= cap_lo) {
    if (!is.finite(s_lo)) cap_lo <- cap_hi - tail_sc
    if (!is.finite(s_hi)) cap_hi <- cap_lo + tail_sc
  }

  asymp_lo <- .root_endpoint_asymptotic(law, 1, 0, "lower")
  asymp_hi <- .root_endpoint_asymptotic(law, 1, 0, "upper")
  # s = s_lo corresponds to y = t_hi; s = s_hi corresponds to y = t_lo.
  q_l <- if (is.finite(s_lo) && is.finite(asymp_hi$order) && asymp_hi$order < 1) {
    min(64, max(2, ceiling(2 / asymp_hi$order)))
  } else 1
  q_r <- if (is.finite(s_hi) && is.finite(asymp_lo$order) && asymp_lo$order < 1) {
    min(64, max(2, ceiling(2 / asymp_lo$order)))
  } else 1

  span_fin <- cap_hi - cap_lo
  tol_b <- 1e-12 * max(1, span_fin)
  guard_l <- min(0.15 * min(1, span_fin), 0.1 * sd, 0.1 * h_lo)
  guard_r <- min(0.15 * min(1, span_fin), 0.1 * sd, 0.1 * h_hi)
  lo_g <- if (q_l > 1) cap_lo + guard_l else cap_lo + tol_b
  hi_g <- if (q_r > 1) cap_hi - guard_r else cap_hi - tol_b
  s_mid_br <- sort(unique(s_in[s_in > lo_g & s_in < hi_g]))
  raw_br <- c(cap_lo, s_mid_br, cap_hi)
  if (length(raw_br) > 2L) {
    keep_br <- rep(TRUE, length(raw_br))
    last_k <- raw_br[1L]
    min_sd <- min(sd, h_lo, h_hi)
    for (idx in 2L:(length(raw_br) - 1L)) {
      step_tol <- max(1e-14 * max(1, abs(raw_br[idx])),
                      min(1e-12 * max(1, abs(raw_br[idx])), 0.05 * min_sd))
      if (raw_br[idx] - last_k <= step_tol) {
        keep_br[idx] <- FALSE
      } else {
        last_k <- raw_br[idx]
      }
    }
    raw_br <- raw_br[keep_br]
  }
  if (length(raw_br) == 2L && is.finite(s_lo) && is.finite(s_hi)) {
    raw_br <- c(cap_lo, 0.5 * (cap_lo + cap_hi), cap_hi)
  }

  neg_log_mass_lo <- NA_real_
  neg_log_mass_hi <- NA_real_
  if (identical(law$distribution, "beta")) {
    lb_ab <- lbeta(law$parameters$alpha, law$parameters$beta)
    if (t_lo == 0 && is.finite(asymp_lo$log_c)) neg_log_mass_lo <- asymp_lo$log_c + lb_ab
    if (t_hi == 1 && is.finite(asymp_hi$log_c)) neg_log_mass_hi <- asymp_hi$log_c + lb_ab
  } else if (identical(law$distribution, "gamma") && t_lo == 0 && is.finite(asymp_lo$log_c)) {
    neg_log_mass_lo <- asymp_lo$log_c - law$parameters$shape * log(law$parameters$rate) +
      lgamma(law$parameters$shape)
  }
  span_t <- t_hi - t_lo

  eval_pts <- function(s_pts, d_s_lo, d_s_hi) {
    n_s <- length(s_pts)
    dens <- bel <- abv <- norm_d <- numeric(n_s)
    ok <- is.finite(s_pts) & d_s_lo > 0 & d_s_hi > 0
    if (!any(ok)) return(list(density = dens, below = bel, above = abv, norm = norm_d))
    idx <- which(ok)
    sv <- s_pts[idx]
    dlo_s <- d_s_lo[idx]
    dhi_s <- d_s_hi[idx]
    ln <- stats::dnorm(sv, mu, sd, log = TRUE)
    norm_d[idx] <- exp(ln)
    y_val <- at * exp(-sv)
    delta_hi <- if (is.finite(t_hi)) t_hi * (-expm1(-dlo_s)) else rep(Inf, length(sv))
    delta_lo <- if (t_lo > 0) t_lo * expm1(dhi_s) else y_val
    in_y <- is.finite(y_val) &
      (if (t_lo > 0) is.finite(delta_lo) & delta_lo > 0 else y_val > 0) &
      (!is.finite(t_hi) | (is.finite(delta_hi) & delta_hi > 0))
    if (!any(in_y)) return(list(density = dens, below = bel, above = abv, norm = norm_d))
    idx <- idx[in_y]; sv <- sv[in_y]; ln <- ln[in_y]
    y_val <- y_val[in_y]; delta_hi <- delta_hi[in_y]; delta_lo <- delta_lo[in_y]
    y_c <- pmin(t_hi, pmax(t_lo, y_val))
    if (!identical(need, "probability")) {
      lt <- .eval_root_log_density_t(
        law, 1, 0, y_c,
        asymp_hi = asymp_hi, delta_hi = delta_hi,
        asymp_lo = asymp_lo, delta_lo = delta_lo
      )
      ld <- ln - sv + lt
      ok_d <- is.finite(ld)
      if (any(ok_d)) dens[idx[ok_d]] <- exp(ld[ok_d])
    }
    if (!identical(need, "density")) {
      pt <- BayesTools::bt_law_probability(law, y_c)
      pt_b <- pt$below
      pt_a <- pt$above
      if (identical(law$distribution, "beta")) {
        a_b <- law$parameters$alpha; b_b <- law$parameters$beta
        if (is.finite(neg_log_mass_lo)) {
          use <- is.finite(delta_lo) & delta_lo > 0 & (delta_lo < 1e-6 * span_t | y_val <= 0)
          if (any(use)) {
            lp <- stats::pbeta(delta_lo[use], a_b, b_b, lower.tail = TRUE, log.p = TRUE) + neg_log_mass_lo
            pt_b[use] <- pmin(1, exp(lp))
            pt_a[use] <- pmax(0, -expm1(pmin(0, lp)))
          }
        }
        if (is.finite(neg_log_mass_hi)) {
          use <- is.finite(delta_hi) & delta_hi > 0 & (delta_hi < 1e-6 * span_t | y_val >= 1)
          if (any(use)) {
            lp <- stats::pbeta(delta_hi[use], b_b, a_b, lower.tail = TRUE, log.p = TRUE) + neg_log_mass_hi
            pt_a[use] <- pmin(1, exp(lp))
            pt_b[use] <- pmax(0, -expm1(pmin(0, lp)))
          }
        }
      } else if (identical(law$distribution, "gamma") && is.finite(neg_log_mass_lo)) {
        use <- is.finite(delta_lo) & delta_lo > 0 & (delta_lo < 1e-6 * min(1, t_hi) | y_val <= 0)
        if (any(use)) {
          lp <- stats::pgamma(delta_lo[use], law$parameters$shape, rate = law$parameters$rate,
                              lower.tail = TRUE, log.p = TRUE) + neg_log_mass_lo
          pt_b[use] <- pmin(1, exp(lp))
          pt_a[use] <- pmax(0, -expm1(pmin(0, lp)))
        }
      }
      lb <- ln + ifelse(pt_b > 0, log(pt_b), -Inf)
      la <- ln + ifelse(pt_a > 0, log(pt_a), -Inf)
      ok_b <- is.finite(lb); ok_a <- is.finite(la)
      if (any(ok_b)) bel[idx[ok_b]] <- exp(lb[ok_b])
      if (any(ok_a)) abv[idx[ok_a]] <- exp(la[ok_a])
    }
    list(density = dens, below = bel, above = abv, norm = norm_d)
  }

  nb <- length(raw_br) - 1L
  has_l <- !is.finite(s_lo)
  has_r <- !is.finite(s_hi)

  eval_gl <- function(n_half) {
    gl <- .gl_unit_rule(n_half)
    n_tot <- nb + as.integer(has_l) + as.integer(has_r)
    s_list <- dlo_list <- dhi_list <- w_list <- vector("list", n_tot)
    pos <- 0L
    if (has_l) {
      pos <- pos + 1L
      u <- gl$x
      sh <- tail_sc * u / (1 - u)
      s_list[[pos]] <- cap_lo - sh
      dlo_list[[pos]] <- rep(Inf, length(u))
      dhi_list[[pos]] <- if (is.finite(s_hi)) (s_hi - cap_lo) + sh else rep(Inf, length(u))
      w_list[[pos]] <- (tail_sc / (1 - u)^2) * gl$w
    }
    for (k in seq_len(nb)) {
      a_p <- raw_br[k]; b_p <- raw_br[k + 1L]; sp_k <- b_p - a_p
      if (sp_k <= 0) next
      pos <- pos + 1L
      if (k == 1L && is.finite(s_lo) && q_l > 1) {
        dlo_k <- sp_k * gl$x^q_l
        s_list[[pos]] <- a_p + dlo_k
        dlo_list[[pos]] <- dlo_k
        dhi_list[[pos]] <- if (is.finite(s_hi)) (s_hi - a_p) - dlo_k else rep(Inf, length(dlo_k))
        w_list[[pos]] <- sp_k * q_l * gl$x^(q_l - 1) * gl$w
      } else if (k == nb && is.finite(s_hi) && q_r > 1) {
        dhi_k <- sp_k * gl$x^q_r
        s_list[[pos]] <- b_p - dhi_k
        dlo_list[[pos]] <- if (is.finite(s_lo)) (b_p - s_lo) - dhi_k else rep(Inf, length(dhi_k))
        dhi_list[[pos]] <- dhi_k
        w_list[[pos]] <- sp_k * q_r * gl$x^(q_r - 1) * gl$w
      } else {
        u <- gl$x
        s_list[[pos]] <- a_p + sp_k * u
        dlo_list[[pos]] <- if (is.finite(s_lo)) (a_p - s_lo) + sp_k * u else rep(Inf, length(u))
        dhi_list[[pos]] <- if (is.finite(s_hi)) (s_hi - b_p) + sp_k * (1 - u) else rep(Inf, length(u))
        w_list[[pos]] <- sp_k * gl$w
      }
    }
    if (has_r) {
      pos <- pos + 1L
      u <- gl$x
      sh <- tail_sc * u / (1 - u)
      s_list[[pos]] <- cap_hi + sh
      dlo_list[[pos]] <- if (is.finite(s_lo)) (cap_hi - s_lo) + sh else rep(Inf, length(u))
      dhi_list[[pos]] <- rep(Inf, length(u))
      w_list[[pos]] <- (tail_sc / (1 - u)^2) * gl$w
    }
    s_all <- unlist(s_list[seq_len(pos)], use.names = FALSE)
    dlo_all <- unlist(dlo_list[seq_len(pos)], use.names = FALSE)
    dhi_all <- unlist(dhi_list[seq_len(pos)], use.names = FALSE)
    w_all <- unlist(w_list[seq_len(pos)], use.names = FALSE)
    vals <- eval_pts(s_all, dlo_all, dhi_all)
    add_d <- sum(vals$density * w_all)
    add_bel <- sum(vals$below * w_all)
    add_abv <- sum(vals$above * w_all)
    norm_mass <- sum(vals$norm * w_all)
    c(density = add_d, below = base_bel + add_bel, above = base_abv + add_abv,
      add_sum = add_bel + add_abv, norm_mass = norm_mass)
  }

  eval_ad <- function() {
    eval_panel <- function(fn, lo, hi) {
      mid <- 0.5 * (lo + hi)
      v_whole <- stats::integrate(fn, lo, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      v_split <- stats::integrate(fn, lo, mid, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value +
        stats::integrate(fn, mid, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      if (!is.finite(v_whole) || !is.finite(v_split) || v_whole < 0 || v_split < 0) stop("panel_invalid")
      c(whole = unname(v_whole), split = unname(v_split))
    }
    integrate_field <- function(field) {
      tot_split <- 0
      tot_err <- 0
      add_p <- function(res) {
        tot_split <<- tot_split + res[["split"]]
        tot_err <<- tot_err + abs(res[["whole"]] - res[["split"]])
      }
      if (has_l) {
        add_p(eval_panel(function(u) {
          sh <- tail_sc * u / (1 - u)
          dlo_u <- rep(Inf, length(u))
          dhi_u <- if (is.finite(s_hi)) (s_hi - cap_lo) + sh else rep(Inf, length(u))
          eval_pts(cap_lo - sh, dlo_u, dhi_u)[[field]] * tail_sc / (1 - u)^2
        }, 0, 1))
      }
      for (k in seq_len(nb)) {
        a_p <- raw_br[k]; b_p <- raw_br[k + 1L]; sp_k <- b_p - a_p
        if (sp_k <= 0) next
        if (k == 1L && is.finite(s_lo) && q_l > 1) {
          add_p(eval_panel(function(u) {
            dlo_u <- sp_k * u^q_l
            dhi_u <- if (is.finite(s_hi)) (s_hi - a_p) - dlo_u else rep(Inf, length(u))
            eval_pts(a_p + dlo_u, dlo_u, dhi_u)[[field]] * sp_k * q_l * u^(q_l - 1)
          }, 0, 1))
        } else if (k == nb && is.finite(s_hi) && q_r > 1) {
          add_p(eval_panel(function(u) {
            dhi_u <- sp_k * u^q_r
            dlo_u <- if (is.finite(s_lo)) (b_p - s_lo) - dhi_u else rep(Inf, length(u))
            eval_pts(b_p - dhi_u, dlo_u, dhi_u)[[field]] * sp_k * q_r * u^(q_r - 1)
          }, 0, 1))
        } else {
          add_p(eval_panel(function(u) {
            dlo_u <- if (is.finite(s_lo)) (a_p - s_lo) + sp_k * u else rep(Inf, length(u))
            dhi_u <- if (is.finite(s_hi)) (s_hi - b_p) + sp_k * (1 - u) else rep(Inf, length(u))
            eval_pts(a_p + sp_k * u, dlo_u, dhi_u)[[field]] * sp_k
          }, 0, 1))
        }
      }
      if (has_r) {
        add_p(eval_panel(function(u) {
          sh <- tail_sc * u / (1 - u)
          dlo_u <- if (is.finite(s_lo)) (cap_hi - s_lo) + sh else rep(Inf, length(u))
          dhi_u <- rep(Inf, length(u))
          eval_pts(cap_hi + sh, dlo_u, dhi_u)[[field]] * tail_sc / (1 - u)^2
        }, 0, 1))
      }
      if (!is.finite(tot_split) || tot_err > 1e-5 * max(1e-290, abs(tot_split))) stop("panel_mismatch")
      unname(tot_split)
    }
    tryCatch({
      d_val <- if (identical(need, "probability")) 0 else integrate_field("density")
      bel_add <- if (identical(need, "density")) 0 else integrate_field("below")
      abv_add <- if (identical(need, "density")) 0 else integrate_field("above")
      norm_m <- if (identical(need, "density") && active_mass > 1e-280) integrate_field("norm") else bel_add + abv_add
      c(density = d_val, below = base_bel + bel_add, above = base_abv + abv_add,
        add_sum = bel_add + abv_add, norm_mass = norm_m)
    }, error = function(e) c(density = NA_real_, below = NA_real_, above = NA_real_,
                             add_sum = NA_real_, norm_mass = NA_real_))
  }

  ok_check <- function(old, new, tol) {
    if (active_mass > 1e-280 &&
        (!is.finite(new[["norm_mass"]]) || abs(new[["norm_mass"]] - active_mass) > max(10 * tol, 1e-4) * active_mass)) {
      return(FALSE)
    }
    if (!identical(need, "probability")) {
      d_new <- new[["density"]]; d_old <- old[["density"]]
      if (!is.finite(d_new) || abs(d_new - d_old) > tol * max(1e-290, abs(d_new))) return(FALSE)
    }
    if (!identical(need, "density")) {
      p_new <- c(new[["below"]], new[["above"]])
      p_old <- c(old[["below"]], old[["above"]])
      if (any(!is.finite(p_new))) return(FALSE)
      tot <- sum(p_new)
      if (!is.finite(tot) || abs(tot - 1) > max(10 * tol, 1e-5)) return(FALSE)
      if (active_mass > 1e-280 &&
          (!is.finite(new[["add_sum"]]) || abs(new[["add_sum"]] - active_mass) > max(10 * tol, 1e-4) * active_mass)) {
        return(FALSE)
      }
      if (any(abs(p_new - p_old) > tol * pmax(1e-290, abs(p_new)))) return(FALSE)
    }
    TRUE
  }

  c_c <- eval_gl(48L); c_f <- eval_gl(96L)
  settled <- ok_check(c_c, c_f, 1e-6)
  if (!settled) {
    c_c <- c_f; c_f <- eval_gl(192L)
    settled <- ok_check(c_c, c_f, 1e-5)
  }
  if (!settled) {
    c_ad <- eval_ad()
    mass_ok <- active_mass <= 1e-280 || (is.finite(c_ad[["norm_mass"]]) &&
      abs(c_ad[["norm_mass"]] - active_mass) <= 1e-4 * active_mass)
    dens_ok <- identical(need, "probability") || (is.finite(c_ad[["density"]]) && mass_ok)
    prob_ok <- identical(need, "density") ||
      (is.finite(c_ad[["below"]]) && is.finite(c_ad[["above"]]) &&
       abs(c_ad[["below"]] + c_ad[["above"]] - 1) <= 1e-4 &&
       (active_mass <= 1e-280 || (is.finite(c_ad[["add_sum"]]) &&
         abs(c_ad[["add_sum"]] - active_mass) <= 1e-4 * active_mass)))
    if (dens_ok && prob_ok) {
      c_f <- c_ad
      settled <- TRUE
    }
  }
  if (!settled) .density_stop("The prior integral over the centered scale is unresolved.", kind = "method")
  if (identical(need, "density")) {
    return(c(density = unname(c_f[["density"]]), below = 0, above = 0, atom = 0))
  }
  tot_f <- unname(c_f[["below"]] + c_f[["above"]])
  c(density = unname(c_f[["density"]]), below = unname(c_f[["below"]]) / tot_f,
    above = unname(c_f[["above"]]) / tot_f, atom = 0)
}

# Model and estimand in .scale_shift_law_prob().
.scale_probability <- function(state, at, need = "all") {
  mixture <- state$scale_shift$prior
  parts <- vapply(seq_len(nrow(mixture)), function(i) {
    .scale_shift_law_prob(state$law, mixture$mean[i], mixture$sd[i], at,
                          fixed = isTRUE(state$fixed), shift = state$shift, need = need)
  }, numeric(4))
  as.list(drop(parts %*% mixture$probability))
}

