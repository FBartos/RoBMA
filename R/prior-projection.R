# Every reported law is a mixture of scaled scalar components. An exact
# point is always separate from the continuous density of the same term.
# Model and estimand in .linear_prior().
.prior_component <- function(law, mass = 1, multiplier = 1) {
  list(law = law, mass = unname(mass), multiplier = unname(multiplier))
}

# The prior of the total heterogeneity of the moderators and the random effects, and
# the declared one, which differs if excluded moderators remove their shares
# Model and estimand in .division_target().
.total_prior <- function(a, law = BayesTools::bt_total_budget_total(a$budget)) {
  p <- a$budget$total_inclusion
  c(if (p < 1) list(.prior_component(prior("point", list(0)), mass = 1 - p)), list(.prior_component(law, mass = p)))
}
.declared_total <- function(a) .total_prior(a, a$budget$total)

# Model and estimand in .linear_prior().
.coordinate_prior <- function(a, key, conditional = FALSE, multiplier = 1) {
  alt <- a$priors[[key]]
  null <- a$nulls[[key]]
  if (!inherits(alt, "bt_law")) .invalid(paste("Unknown prior coordinate", key))
  expand <- function(law, mass) {
    lapply(BayesTools::bt_components(list(law)),function(part)
      .prior_component(part$laws[[1L]], mass * part$probability, multiplier))
  }
  if (is.null(null) && inherits(alt, "budget_law") && a$budget$total_inclusion < 1 && !conditional) {
    # A moderator without a gate is excluded with the total heterogeneity.
    p <- a$budget$total_inclusion
    return(c(list(.prior_component(prior("point", list(0)), 1 - p)), expand(alt, p)))
  }
  if (is.null(null) || conditional) return(expand(alt,1))
  probability <- BayesTools::bt_model_inclusion(a$model)[[a$model$groups[[key]]]]
  c(expand(null,1-probability), expand(alt,probability))
}

# Deterministic integration in prior probability. Each dimension is an
# independent scalar source. Nodes are used only for the display curve.
# Model and estimand in .integrated_values().
.prior_nodes <- function(law, n = 48L) {
  if (is.numeric(law)) return(list(x = law, mass = 1))
  if (law$distribution == "point") return(list(x = law$lower, mass = 1))
  index <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(index, index + 1L)] <- index / sqrt(4 * index^2 - 1)
  rule <- eigen(J + t(J), symmetric = TRUE)
  # A smooth change of variables places more nodes near both endpoints.
  u <- (rule$values + 1) / 2
  p <- u^2 * (3 - 2*u)
  list(x = BayesTools::bt_quantile(law, p), mass = 6 * u * (1 - u) * rule$vectors[1L, ]^2)
}

# Model and estimand in .integrated_values().
.cross_nodes <- function(left, right, fun) {
  list(x = as.vector(outer(left$x, right$x, fun)), mass = as.vector(outer(left$mass, right$mass)))
}

# Model and estimand in .integrated_values().
.scale_curve <- function(law, nodes, label, singular = FALSE) {
  if (any(!is.finite(nodes$x) | nodes$x <= 0) || abs(sum(nodes$mass) - 1) > 1e-8) {
    .invalid("The prior scale distribution cannot be represented.")
  }
  list(distribution = "integrated", law = law, nodes = nodes, label = label,
       singular = singular, lower = if (law$lower >= 0) 0 else -Inf,
       upper = if (law$upper <= 0) 0 else Inf)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' A continuous prior mixed over scales and locations
#'
#' Provides deterministic display densities and CDFs for projected priors.
#'
#' @section Model and estimand of a scale mixture:
#' For a continuous base law \eqn{Z} independent of \eqn{(C,S)}, with
#' \eqn{S>0}, let \eqn{X=C+SZ}. The target is its prior law after
#' integrating the declared mixing variables.
#'
#' @section Derivation:
#' 1. Use the unit Legendre rule described in `.beta_product_interval_mass()`.
#'    For a mixing law with quantile \eqn{Q}, set \eqn{p=u^2(3-2u)}.
#'    `BayesTools::bt_quantile()` supplies \eqn{Q(p)}. Multiply the original
#'    weight by \eqn{dp/du=6u(1-u)}. A point needs one node of mass one.
#' 2. `.cross_nodes()` maps each pair of independent nodes through `fun` and
#'    multiplies their masses. Keep each `centers` entry paired with its
#'    corresponding scale in `nodes`.
#' 3. At nodes \eqn{(c_i,s_i)} of weights \eqn{w_i}, invert the affine map
#'    to \eqn{v_i=(x-c_i)/s_i}. Thus
#'    \deqn{F_X(x)\approx\sum_i w_i F_Z(v_i),\qquad f_X(x)\approx\sum_i w_i f_Z(v_i)/s_i.}
#'    Evaluate the base law at these inverses with `BayesTools::bt_cdf()`
#'    or `BayesTools::bt_log_density()`.
#'
#' @section What must not change:
#' Do not interpret quadrature nodes as prior atoms. The density needs the
#' reciprocal conditional SD even when centers vary.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-prior-variance.R`
#' * `tests/testthat/test-prior-display.R`
#'
#' @param law Base law with positive scales, node masses and optional centers.
#' @param x Evaluation points for density or a single CDF threshold.
#' @param density Whether to evaluate the density.
#' @return Quadrature approximation to the requested prior function.
#' @noRd
.integrated_values <- function(law, x, density) {
  nodes <- law$nodes
  centers <- if (is.null(law$centers)) rep(0, length(nodes$x)) else law$centers
  if (!density) {
    return(sum(BayesTools::bt_cdf(law$law, (x - centers) / nodes$x) * nodes$mass))
  }
  result <- numeric(length(x))
  for (start in seq.int(1L, length(nodes$x), by = 128L)) {
    use <- start:min(length(nodes$x), start + 127L)
    v <- as.vector(sweep(outer(x, centers[use], "-"), 2L, nodes$x[use], "/"))
    y <- exp(BayesTools::bt_log_density(law$law, v))
    result <- result + as.vector(matrix(y, nrow = length(x)) %*% (nodes$mass[use] / nodes$x[use]))
  }
  result
}

# Asymptotic behavior f_T(t) ~ coeff * |t - t_end|^(order - 1) at the finite
# lower or upper support endpoint of T = shift + slope * R.
# Model and estimand in .beta_product_scale_upper_density().
.root_endpoint_asymptotic <- function(root, slope, shift, side = c("lower", "upper")) {
  side <- match.arg(side)
  raw_side <- if ((side == "upper") == (slope > 0)) "upper" else "lower"
  r_end <- if (raw_side == "upper") root$upper else root$lower
  if (!is.finite(r_end)) return(list(order = Inf, coeff = 0, raw_side = raw_side, r_end = r_end, log_c = NA_real_))
  dist <- root$distribution
  ord <- 1
  coeff <- NA_real_
  log_c <- NA_real_
  if (identical(dist, "beta") && ((raw_side == "upper" && r_end == 1) || (raw_side == "lower" && r_end == 0))) {
    a <- root$parameters$alpha
    b <- root$parameters$beta
    x0 <- 0.5 * (root$lower + root$upper)
    log_c <- BayesTools::bt_log_density(root, x0) - (a - 1) * log(x0) - (b - 1) * log1p(-x0)
    ord <- if (raw_side == "upper") b else a
    coeff <- exp(log_c)
  } else if (identical(dist, "gamma") && raw_side == "lower" && r_end == 0) {
    a <- root$parameters$shape
    rate <- root$parameters$rate
    x0 <- min(1, if (is.finite(root$upper)) 0.5 * root$upper else 1)
    log_c <- BayesTools::bt_log_density(root, x0) - (a - 1) * log(x0) + rate * x0
    ord <- a
    coeff <- exp(log_c)
  } else if (identical(dist, "weibull") && raw_side == "lower" && r_end == 0) {
    kw <- root$parameters$shape
    sc <- root$parameters$scale
    x0 <- min(1, if (is.finite(root$upper)) 0.5 * root$upper else 1)
    log_c <- BayesTools::bt_log_density(root, x0) - (kw - 1) * log(x0) + (x0 / sc)^kw
    ord <- kw
    coeff <- exp(log_c)
  } else if (identical(dist, "moment") && r_end == root$parameters$location) {
    ord <- 2 * root$parameters$order + 1
    coeff <- 0
  } else {
    ld <- BayesTools::bt_log_density(root, r_end)
    if (is.finite(ld)) {
      ord <- 1
      coeff <- exp(ld)
    } else if (ld == -Inf) {
      ord <- Inf
      coeff <- 0
    } else {
      ord <- 0.5
      coeff <- Inf
    }
  }
  scale_pow <- if (is.finite(ord)) abs(slope)^ord else 1
  list(order = ord, coeff = if (is.finite(ord)) coeff / scale_pow else 0,
       raw_side = raw_side, r_end = r_end, log_c = log_c)
}

# Exact one-sided upper limit lim_{y -> t_hi^-} f_Y(y) for Y = T * sqrt(U),
# where T ~ C_T (t_hi - t)^(gamma_T - 1) and -log(U) ~ C_S s^(b_sum - 1).
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Upper limit of an allocated SD density
#'
#' Supplies one-sided limits for `.beta_product_probability()` and `.allocated_sd()`.
#'
#' @section Model and estimand of the upper endpoint density:
#' Let \eqn{Y=T\sqrt U}, where \eqn{T=b+aR} has finite upper bound
#' \eqn{H>0} and is independent of the product \eqn{U} of beta fractions
#' of shapes \eqn{\alpha_i,\beta_i}. We seek \eqn{\lim_{y\uparrow H}f_Y(y)}
#' to identify a finite boundary ordinate, a zero or a pole.
#'
#' @section Derivation:
#' 1. If the root density at distance \eqn{d} from its relevant endpoint
#'    behaves as \eqn{C_R d^{g-1}}, then \eqn{f_T(H-d)\sim C_T d^{g-1}}
#'    with `coeff` \eqn{C_T=C_R/|a|^g}. The inverse distance is \eqn{d/|a|}
#'    and the Jacobian is \eqn{1/|a|}. A negative slope exchanges endpoints.
#'    A regular positive density has `order` \eqn{g=1}. At a natural beta
#'    endpoint or gamma zero use the corresponding shape. The helper also
#'    handles Weibull zero, though `prior()` rejects Weibull laws. At a
#'    moment zero of degree \eqn{2k}, \eqn{g=2k+1}. The stored zero
#'    coefficient denotes a vanishing upper limit here.
#' 2. To retain truncation constants, subtract the log kernel from
#'    `BayesTools::bt_log_density()` at an interior `x0`. The kernels are
#'    \eqn{x^{a_0-1}(1-x)^{b_0-1}}, \eqn{x^{a_0-1}e^{-\lambda x}}
#'    and \eqn{x^{k-1}e^{-(x/s)^k}} respectively. `.eval_root_log_density_t()`
#'    uses the inverse distance in the beta kernel near the boundary.
#' 3. For \eqn{S_i=-\log U_i} the density is
#'    \eqn{e^{-\alpha_i s}(1-e^{-s})^{\beta_i-1}/B(\alpha_i,\beta_i)}.
#'    Near zero convolve the leading powers. Each convolution contributes
#'    \eqn{\int_0^s t^{p-1}(s-t)^{q-1}dt=s^{p+q-1}B(p,q)}.
#'    With `b_sum` \eqn{B_*=\sum_i\beta_i} and \eqn{S=\sum_i S_i},
#'    \deqn{f_S(s)\sim \frac{s^{B_*-1}}{\Gamma(B_*)}\prod_i\frac{\Gamma(\alpha_i+\beta_i)}{\Gamma(\alpha_i)}.}
#' 4. To first order \eqn{H-Y=(H-T)+HS/2}. Scaling the second term
#'    contributes \eqn{(2/H)^{B_*}}. Convolve once more to obtain
#'    \deqn{f_Y(H-d)\sim C_T(2/H)^{B_*}\frac{\Gamma(g)}{\Gamma(g+B_*)}\prod_i\frac{\Gamma(\alpha_i+\beta_i)}{\Gamma(\alpha_i)}\,d^{g+B_*-1}.}
#'    The sign of `expo` selects infinity, the constant `exp(log_lim)`,
#'    or zero as the exponent goes from negative to positive.
#'
#' @section What must not change:
#' Keep the affine scale power and all beta normalization constants.
#' A boundary density is distinct from an atom.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `maths/checks/prior-variance.wl`
#' * `tests/testthat/test-maths-prior-variance.R`
#'
#' @param root Law of the primitive SD coordinate.
#' @param slope,shift Affine coefficients of the root.
#' @param alpha,beta Shape vectors of the fractions.
#' @return One-sided density at the finite positive upper bound, zero for an absent bound.
#' @noRd
.beta_product_scale_upper_density <- function(root, slope, shift, alpha, beta) {
  t_ends <- sort(shift + slope * c(root$lower, root$upper))
  t_hi <- t_ends[2L]
  if (!is.finite(t_hi) || t_hi <= 0) return(0)
  asymp <- .root_endpoint_asymptotic(root, slope, shift, "upper")
  gamma_t <- asymp$order
  if (!is.finite(gamma_t)) return(0)
  b_sum <- sum(beta)
  expo <- gamma_t + b_sum - 1
  if (expo < -1e-12) return(Inf)
  if (expo > 1e-12) return(0)
  c_t <- asymp$coeff
  if (!is.finite(c_t)) return(if (is.infinite(c_t) && c_t > 0) Inf else 0)
  if (c_t <= 0) return(0)
  log_lim <- log(c_t) + b_sum * log(2 / t_hi) +
    sum(lgamma(alpha + beta) - lgamma(alpha)) + lgamma(gamma_t) - lgamma(gamma_t + b_sum)
  exp(log_lim)
}

# Exact root log density in t = shift + slope * r, avoiding 1 - delta cancellation
# at Beta endpoints when approaching a finite upper or lower support bound.
# Model and estimand in .beta_product_scale_upper_density().
.eval_root_log_density_t <- function(root, slope, shift, t_val, asymp_hi = NULL,
                                     delta_hi = NULL, asymp_lo = NULL, delta_lo = NULL) {
  r_val <- (t_val - shift) / slope
  lt <- BayesTools::bt_log_density(root, r_val) - log(abs(slope))
  if (identical(root$distribution, "beta")) {
    a <- root$parameters$alpha
    b <- root$parameters$beta
    if (!is.null(delta_hi) && !is.null(asymp_hi) && is.finite(asymp_hi$log_c)) {
      use <- is.finite(delta_hi) & delta_hi > 0 & delta_hi < 1e-3 * abs(slope)
      if (any(use)) {
        dr <- delta_hi[use] / abs(slope)
        if (asymp_hi$raw_side == "upper" && asymp_hi$r_end == 1) {
          lt[use] <- asymp_hi$log_c + (a - 1) * log1p(-dr) + (b - 1) * log(dr) - log(abs(slope))
        } else if (asymp_hi$raw_side == "lower" && asymp_hi$r_end == 0) {
          lt[use] <- asymp_hi$log_c + (a - 1) * log(dr) + (b - 1) * log1p(-dr) - log(abs(slope))
        }
      }
    }
    if (!is.null(delta_lo) && !is.null(asymp_lo) && is.finite(asymp_lo$log_c)) {
      use <- is.finite(delta_lo) & delta_lo > 0 & delta_lo < 1e-3 * abs(slope)
      if (any(use)) {
        dr <- delta_lo[use] / abs(slope)
        if (asymp_lo$raw_side == "lower" && asymp_lo$r_end == 0) {
          lt[use] <- asymp_lo$log_c + (a - 1) * log(dr) + (b - 1) * log1p(-dr) - log(abs(slope))
        } else if (asymp_lo$raw_side == "upper" && asymp_lo$r_end == 1) {
          lt[use] <- asymp_lo$log_c + (a - 1) * log1p(-dr) + (b - 1) * log(dr) - log(abs(slope))
        }
      }
    }
  } else {
    if (!is.null(delta_hi) && !is.null(asymp_hi) && is.finite(asymp_hi$log_c)) {
      use <- is.finite(delta_hi) & delta_hi > 0 & delta_hi < 1e-6 * abs(slope) & !is.finite(lt)
      if (any(use) && is.finite(asymp_hi$order) && asymp_hi$coeff > 0) {
        lt[use] <- log(asymp_hi$coeff) + (asymp_hi$order - 1) * log(delta_hi[use])
      }
    }
    if (!is.null(delta_lo) && !is.null(asymp_lo) && is.finite(asymp_lo$log_c)) {
      use <- is.finite(delta_lo) & delta_lo > 0 & delta_lo < 1e-6 * abs(slope) & !is.finite(lt)
      if (any(use) && is.finite(asymp_lo$order) && asymp_lo$coeff > 0) {
        lt[use] <- log(asymp_lo$coeff) + (asymp_lo$order - 1) * log(delta_lo[use])
      }
    }
  }
  lt
}

# Build quantile-anchored, endpoint-split integration panels on s = 2 * log(T / at)
# shared by both density and CDF integration for Y = T * sqrt(U).
# Model and estimand in .beta_product_scale_density().
.beta_product_s_spec <- function(at, root, slope, shift, t_lo, t_hi, t_q_base, t_999) {
  s_lo <- if (t_lo > at) 2 * (log(t_lo) - log(at)) else 0
  s_hi <- if (is.finite(t_hi)) 2 * (log(t_hi) - log(at)) else Inf
  finite_cap <- if (is.finite(s_hi)) s_hi else {
    s_999 <- if (is.finite(t_999) && t_999 > at) 2 * (log(t_999) - log(at)) else s_lo + 4
    max(s_lo + 4, s_999)
  }
  t_cut <- max(at, t_lo)
  t_knots <- t_q_base[t_q_base > t_cut & t_q_base < t_hi]
  if (length(t_knots) < 3L) {
    p_cut <- BayesTools::bt_cdf(root, (t_cut - shift) / slope)
    p_ext <- if (slope > 0 && p_cut < 1 - 1e-15) {
      p_cut + (1 - p_cut) * c(0.05, 0.25, 0.5, 0.75, 0.95)
    } else if (slope < 0 && p_cut > 1e-15) {
      p_cut * c(0.05, 0.25, 0.5, 0.75, 0.95)
    } else numeric(0)
    if (length(p_ext)) {
      t_ext <- sort(unique(shift + slope * BayesTools::bt_quantile(root, p_ext)))
      t_knots <- sort(unique(c(t_knots, t_ext[is.finite(t_ext) & t_ext > t_cut & t_ext < t_hi])))
    }
  }
  extra <- if (length(t_knots)) 2 * (log(t_knots) - log(at)) else numeric(0)
  if (finite_cap - s_lo > 2) extra <- c(extra, s_lo + c(0.5, 2, 6, 16))
  tol_b <- 1e-12 * max(1, finite_cap - s_lo)
  extra <- extra[is.finite(extra) & extra > s_lo + tol_b & extra < finite_cap - tol_b]
  breaks <- sort(unique(c(s_lo, extra, finite_cap)))
  if (length(breaks) == 2L && is.finite(s_hi)) {
    breaks <- c(s_lo, 0.5 * (s_lo + s_hi), s_hi)
  }
  list(at = at, s_lo = s_lo, s_hi = s_hi, finite_cap = finite_cap, breaks = breaks)
}

# Evaluate the exact density of Y = T * sqrt(U) across a vector x >= 0, where
# T = shift + slope * R has continuous law `root` and U = prod Beta(alpha, beta).
# Integrating in s = 2 * log(T / at) = -log(u) gives
#   f_Y(at) = int_{s_lo}^{s_hi} exp(s / 2) * f_T(at * exp(s / 2)) * f_S(s) ds.
# Panels are always anchored at root prior quantiles (resolving concentrated
# roots regardless of total panel span), split when both endpoints are finite so
# left and right singularities are warped on separate panels, and batched across
# all evaluation points so the C++20 LogPhiSpline is built once per resolution.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Continuous density of an allocated scale
#'
#' Evaluates prior curves and point ordinates for `.beta_product_probability()`.
#'
#' @section Model and estimand of the density after independent variance splits:
#' For an affine continuous root \eqn{T=b+aR\ge0} independent of beta
#' fractions \eqn{U_i}, the SD is \eqn{Y=T\sqrt{\prod_i U_i}}.
#' We require its normalized prior density at each requested \eqn{x}.
#'
#' @section Derivation:
#' 1. Put \eqn{S=-\sum_i\log U_i}. At fixed \eqn{s}, invert
#'    \eqn{x=t e^{-s/2}} to `t_raw` \eqn{=xe^{s/2}}. Hence
#'    \deqn{f_Y(x)=\int_{s_l}^{s_h}e^{s/2} f_T(xe^{s/2})f_S(s)\,ds,\qquad f_T(t)=f_R((t-b)/a)/|a|.}
#' 2. For \eqn{x>0} and root support \eqn{[L,H]}, `s_lo` is zero if
#'    \eqn{L\le x}, otherwise \eqn{2\log(L/x)}. `s_hi` is \eqn{2\log(H/x)}.
#'    Map root quantiles from `BayesTools::bt_quantile()` through the same
#'    log ratio for integration cuts. `BayesTools::bt_cdf()` at the inverse
#'    root cutoff locates extra quantiles in a short tail.
#' 3. Pass reduced shapes and pooled `s` nodes to
#'    `BayesTools::bt_beta_product_log_pdf()` with `log_scale` true.
#'    Add the root log density, \eqn{s/2} and log quadrature weight.
#'    Endpoint distances \eqn{w u^q} have derivative \eqn{wq u^{q-1}}.
#'    Beyond `finite_cap` add \eqn{2u/(1-u)} with derivative
#'    \eqn{2/(1-u)^2}. Sum separately for each evaluation point.
#' 4. Compare orders and retry unresolved integrals adaptively. At zero use
#'    the split density limits. At a finite upper bound use
#'    `.beta_product_scale_upper_density()`.
#'
#' @section What must not change:
#' A density in negative log fraction already includes the fraction's
#' Jacobian. Keep the separate root Jacobian \eqn{e^{s/2}}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-prior-variance.R`
#'
#' @param law Root prior, affine coefficients and beta shapes.
#' @param x SD evaluation points.
#' @return Vector of prior densities.
#' @noRd
.beta_product_scale_density <- function(law, x) {
  out <- numeric(length(x))
  if (!length(x)) return(out)
  root <- law$root
  slope <- law$slope
  shift <- law$shift
  red <- .reduce_beta_shapes(law$alpha, law$beta)
  alpha <- red$alpha
  beta <- red$beta

  t_ends <- sort(shift + slope * c(root$lower, root$upper))
  t_lo <- t_ends[1L]
  t_hi <- t_ends[2L]

  is_zero <- is.finite(x) & x == 0
  if (any(is_zero)) {
    splits <- Map(function(a, b) list(law = prior("beta", list(a, b)), reverse = FALSE), alpha, beta)
    state <- list(fixed = FALSE, law = root, slope = slope, shift = shift,
                  split = splits[[1L]],
                  secondary = if (length(splits) >= 2L) splits[[2L]] else NULL,
                  additional = if (length(splits) > 2L) splits[-(1:2)] else list())
    out[is_zero] <- if (length(splits) == 1L) .split_zero_density(state, 1L) else .multi_split_zero_density(state, 1L)
  }

  is_upper <- is.finite(t_hi) & is.finite(x) & x == t_hi
  if (any(is_upper)) {
    out[is_upper] <- .beta_product_scale_upper_density(root, slope, shift, alpha, beta)
  }

  idx_pos <- which(is.finite(x) & x > 0 & x < t_hi)
  if (!length(idx_pos)) return(out)

  b_sum <- sum(beta)
  q_s0 <- min(64, max(1, 2 / b_sum))
  asymp_lo <- .root_endpoint_asymptotic(root, slope, shift, "lower")
  asymp_hi <- .root_endpoint_asymptotic(root, slope, shift, "upper")
  q_lo <- if (is.finite(asymp_lo$order) && asymp_lo$order < 1) min(64, max(2, 2 / asymp_lo$order)) else 2
  q_hi <- if (is.finite(asymp_hi$order) && asymp_hi$order < 1) min(64, max(2, 2 / asymp_hi$order)) else 2

  q_base <- c(1e-9, 1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1 - 1e-4, 1 - 1e-6, 1 - 1e-9)
  t_q_base <- sort(unique(shift + slope * BayesTools::bt_quantile(root, q_base)))
  t_q_base <- t_q_base[is.finite(t_q_base) & t_q_base > t_lo & t_q_base < t_hi]
  t_999 <- sort(shift + slope * BayesTools::bt_quantile(root, c(0.001, 0.999)))[2L]

  specs <- lapply(x[idx_pos], .beta_product_s_spec, root = root, slope = slope, shift = shift,
                  t_lo = t_lo, t_hi = t_hi, t_q_base = t_q_base, t_999 = t_999)

  collect_nodes <- function(sub_ids, n) {
    gl <- .gl_unit_rule(n)
    m <- length(sub_ids)
    s_list <- vector("list", m)
    w_list <- vector("list", m)
    pos_list <- vector("list", m)
    at_list <- vector("list", m)
    dhi_list <- vector("list", m)
    dlo_list <- vector("list", m)
    for (j in seq_len(m)) {
      sp <- specs[[sub_ids[j]]]
      br <- sp$breaks
      nb <- length(br) - 1L
      has_inf <- !is.finite(sp$s_hi)
      n_pan <- nb + as.integer(has_inf)
      s_p <- numeric(n_pan * n)
      w_p <- numeric(n_pan * n)
      dhi_p <- rep(NA_real_, n_pan * n)
      dlo_p <- rep(NA_real_, n_pan * n)
      off <- 0L
      for (k in seq_len(nb)) {
        a_p <- br[k]
        b_p <- br[k + 1L]
        span <- b_p - a_p
        if (span <= 0) next
        slot <- (off + 1L):(off + n)
        d_s_lo_k <- NULL
        d_s_hi_k <- NULL
        if (k == 1L && sp$s_lo == 0 && q_s0 > 1) {
          s_k <- span * gl$x^q_s0
          ds_k <- span * q_s0 * gl$x^(q_s0 - 1)
          if (is.finite(sp$s_hi)) d_s_hi_k <- (sp$s_hi - b_p) + (b_p - s_k)
        } else if (k == 1L && sp$s_lo > 0) {
          d_s <- span * gl$x^q_lo
          s_k <- a_p + d_s
          ds_k <- span * q_lo * gl$x^(q_lo - 1)
          d_s_lo_k <- d_s
          if (is.finite(sp$s_hi)) d_s_hi_k <- (sp$s_hi - b_p) + (span - d_s)
        } else if (k == nb && is.finite(sp$s_hi)) {
          d_s <- span * gl$x^q_hi
          s_k <- b_p - d_s
          ds_k <- span * q_hi * gl$x^(q_hi - 1)
          d_s_hi_k <- d_s
          if (sp$s_lo > 0) d_s_lo_k <- (a_p - sp$s_lo) + (span - d_s)
        } else {
          d_l <- span * gl$x
          s_k <- a_p + d_l
          ds_k <- rep(span, n)
          if (is.finite(sp$s_hi)) d_s_hi_k <- (sp$s_hi - b_p) + (span - d_l)
          if (sp$s_lo > 0) d_s_lo_k <- (a_p - sp$s_lo) + d_l
        }
        s_p[slot] <- s_k
        w_p[slot] <- ds_k * gl$w
        if (!is.null(d_s_hi_k)) dhi_p[slot] <- t_hi * (-expm1(-0.5 * d_s_hi_k))
        if (!is.null(d_s_lo_k)) dlo_p[slot] <- t_lo * expm1(0.5 * d_s_lo_k)
        off <- off + n
      }
      if (has_inf) {
        slot <- (off + 1L):(off + n)
        u <- gl$x
        s_k <- sp$finite_cap + 2 * u / (1 - u)
        s_p[slot] <- s_k
        w_p[slot] <- (2 / (1 - u)^2) * gl$w
        if (sp$s_lo > 0) dlo_p[slot] <- t_lo * expm1(0.5 * (s_k - sp$s_lo))
        off <- off + n
      }
      if (off > 0L) {
        s_list[[j]] <- s_p[seq_len(off)]
        w_list[[j]] <- w_p[seq_len(off)]
        pos_list[[j]] <- rep.int(j, off)
        at_list[[j]] <- rep.int(sp$at, off)
        dhi_list[[j]] <- dhi_p[seq_len(off)]
        dlo_list[[j]] <- dlo_p[seq_len(off)]
      }
    }
    s_all <- unlist(s_list, use.names = FALSE)
    if (!length(s_all)) {
      return(list(s = numeric(0), base_log = numeric(0), pos = integer(0), m = m))
    }
    w_all <- unlist(w_list, use.names = FALSE)
    pos_all <- unlist(pos_list, use.names = FALSE)
    at_all <- unlist(at_list, use.names = FALSE)
    dhi_all <- unlist(dhi_list, use.names = FALSE)
    dlo_all <- unlist(dlo_list, use.names = FALSE)
    # Check support using s and stable endpoint distances rather than rounded
    # t_val <= t_hi (which can reject nodes whose positive delta_hi rounds
    # at * exp(0.5 * s) slightly above t_hi).
    t_raw <- at_all * exp(0.5 * s_all)
    in_hi <- if (is.finite(t_hi)) (is.finite(dhi_all) & dhi_all > 0) else is.finite(t_raw)
    in_lo <- if (is.finite(t_lo)) (is.na(dlo_all) & t_raw >= t_lo) | (is.finite(dlo_all) & dlo_all > 0) else is.finite(t_raw)
    ok <- is.finite(s_all) & s_all > 0 & is.finite(t_raw) & in_hi & in_lo & w_all > 0
    if (!any(ok)) {
      return(list(s = numeric(0), base_log = numeric(0), pos = integer(0), m = m))
    }
    t_val <- pmin(t_hi, pmax(t_lo, t_raw[ok]))
    lt <- .eval_root_log_density_t(root, slope, shift, t_val,
                                   asymp_hi = asymp_hi, delta_hi = dhi_all[ok],
                                   asymp_lo = asymp_lo, delta_lo = dlo_all[ok])
    base <- 0.5 * s_all[ok] + lt
    keep <- is.finite(base) & (base > -740)
    if (!any(keep)) {
      return(list(s = numeric(0), base_log = numeric(0), pos = integer(0), m = m))
    }
    idx <- which(ok)[keep]
    list(s = s_all[idx], base_log = base[keep] + log(w_all[idx]), pos = pos_all[idx], m = m)
  }

  sum_by_pos <- function(val, pos, m) {
    res <- numeric(m)
    if (!length(val)) return(res)
    fin <- is.finite(val)
    if (!any(fin)) return(res)
    agg <- rowsum(val[fin], pos[fin], reorder = FALSE)
    res[as.integer(rownames(agg))] <- agg[, 1L]
    res
  }

  # Evaluate 24-node and 48-node rules across all interior points in ONE C++ call,
  # escalating to 96 and 192 only for any points not yet settled within 1e-6.
  all_sub <- seq_along(idx_pos)
  b24 <- collect_nodes(all_sub, 24L)
  b48 <- collect_nodes(all_sub, 48L)
  n24 <- length(b24$s)
  n48 <- length(b48$s)
  if (n24 + n48 > 0L) {
    lp_both <- BayesTools::bt_beta_product_log_pdf(alpha, beta, c(b24$s, b48$s), log_scale = TRUE)
    d1 <- if (n24 > 0L) sum_by_pos(exp(b24$base_log + lp_both[seq_len(n24)]), b24$pos, length(all_sub)) else numeric(length(all_sub))
    d2 <- if (n48 > 0L) sum_by_pos(exp(b48$base_log + lp_both[(n24 + 1L):(n24 + n48)]), b48$pos, length(all_sub)) else numeric(length(all_sub))
  } else {
    d1 <- d2 <- numeric(length(all_sub))
  }

  ok12 <- is.finite(d1) & is.finite(d2) & abs(d2 - d1) <= 1e-6 * pmax(1, abs(d2))
  out[idx_pos[ok12]] <- d2[ok12]

  rem1_sub <- which(!ok12)
  if (length(rem1_sub)) {
    b96 <- collect_nodes(rem1_sub, 96L)
    d3 <- if (length(b96$s) > 0L) {
      lp96 <- BayesTools::bt_beta_product_log_pdf(alpha, beta, b96$s, log_scale = TRUE)
      sum_by_pos(exp(b96$base_log + lp96), b96$pos, length(rem1_sub))
    } else numeric(length(rem1_sub))
    ok23 <- is.finite(d3) & abs(d3 - d2[rem1_sub]) <= 1e-6 * pmax(1, abs(d3))
    out[idx_pos[rem1_sub[ok23]]] <- d3[ok23]

    rem2_sub <- rem1_sub[!ok23]
    d_prev <- d3[!ok23]
    if (length(rem2_sub)) {
      b192 <- collect_nodes(rem2_sub, 192L)
      d4 <- if (length(b192$s) > 0L) {
        lp192 <- BayesTools::bt_beta_product_log_pdf(alpha, beta, b192$s, log_scale = TRUE)
        sum_by_pos(exp(b192$base_log + lp192), b192$pos, length(rem2_sub))
      } else numeric(length(rem2_sub))
      ok34 <- is.finite(d4) & abs(d4 - d_prev) <= 1e-5 * pmax(1, abs(d4))
      out[idx_pos[rem2_sub[ok34]]] <- d4[ok34]
      rem2_sub <- rem2_sub[!ok34]
    }
    for (j in rem2_sub) {
      sp <- specs[[j]]
      at <- sp$at
      eval_s_one <- function(s, delta_hi = NULL, delta_lo = NULL) {
        res <- numeric(length(s))
        t_raw <- at * exp(0.5 * s)
        if (is.null(delta_hi) && is.finite(sp$s_hi)) {
          delta_hi <- t_hi * (-expm1(-0.5 * pmax(0, sp$s_hi - s)))
        }
        if (is.null(delta_lo) && sp$s_lo > 0) {
          delta_lo <- t_lo * expm1(0.5 * pmax(0, s - sp$s_lo))
        }
        in_hi <- if (is.finite(t_hi)) (is.finite(delta_hi) & delta_hi > 0) else is.finite(t_raw)
        in_lo <- if (is.finite(t_lo)) (if (is.null(delta_lo)) t_raw >= t_lo else (is.finite(delta_lo) & delta_lo > 0)) else is.finite(t_raw)
        ok <- is.finite(s) & s > 0 & is.finite(t_raw) & in_hi & in_lo
        if (!any(ok)) return(res)
        t_val <- pmin(t_hi, pmax(t_lo, t_raw[ok]))
        lt <- .eval_root_log_density_t(root, slope, shift, t_val,
                                       asymp_hi = asymp_hi, delta_hi = if (!is.null(delta_hi)) delta_hi[ok],
                                       asymp_lo = asymp_lo, delta_lo = if (!is.null(delta_lo)) delta_lo[ok])
        keep <- is.finite(lt) & (0.5 * s[ok] + lt > -740)
        if (!any(keep)) return(res)
        idx <- which(ok)[keep]
        ls <- BayesTools::bt_beta_product_log_pdf(alpha, beta, s[idx], log_scale = TRUE)
        val <- 0.5 * s[idx] + lt[keep] + ls
        fin <- is.finite(val)
        if (any(fin)) res[idx[fin]] <- exp(val[fin])
        res
      }
      verify_panel <- function(fn, lo, hi) {
        mid <- 0.5 * (lo + hi)
        v_whole <- stats::integrate(fn, lo, hi, rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 200L)$value
        v_split <- stats::integrate(fn, lo, mid, rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 200L)$value +
          stats::integrate(fn, mid, hi, rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 200L)$value
        if (!is.finite(v_whole) || !is.finite(v_split) ||
            abs(v_whole - v_split) > 1e-5 * max(1, abs(v_split))) {
          stop("panel_mismatch")
        }
        v_split
      }
      fallback <- tryCatch({
        br <- sp$breaks
        nb <- length(br) - 1L
        acc <- 0
        for (k in seq_len(nb)) {
          a_p <- br[k]; b_p <- br[k + 1L]; span <- b_p - a_p
          if (span <= 0) next
          if (k == 1L && sp$s_lo == 0 && q_s0 > 1) {
            acc <- acc + verify_panel(function(u) {
              s_k <- span * u^q_s0
              dhi <- if (is.finite(sp$s_hi)) t_hi * (-expm1(-0.5 * ((sp$s_hi - b_p) + (b_p - s_k)))) else NULL
              eval_s_one(s_k, delta_hi = dhi) * span * q_s0 * u^(q_s0 - 1)
            }, 0, 1)
          } else if (k == 1L && sp$s_lo > 0) {
            acc <- acc + verify_panel(function(u) {
              d_s <- span * u^q_lo
              dhi <- if (is.finite(sp$s_hi)) t_hi * (-expm1(-0.5 * ((sp$s_hi - b_p) + (span - d_s)))) else NULL
              eval_s_one(a_p + d_s, delta_hi = dhi, delta_lo = t_lo * expm1(0.5 * d_s)) * span * q_lo * u^(q_lo - 1)
            }, 0, 1)
          } else if (k == nb && is.finite(sp$s_hi)) {
            acc <- acc + verify_panel(function(u) {
              d_s <- span * u^q_hi
              dlo <- if (sp$s_lo > 0) t_lo * expm1(0.5 * ((a_p - sp$s_lo) + (span - d_s))) else NULL
              eval_s_one(b_p - d_s, delta_hi = t_hi * (-expm1(-0.5 * d_s)), delta_lo = dlo) * span * q_hi * u^(q_hi - 1)
            }, 0, 1)
          } else {
            acc <- acc + verify_panel(function(s) {
              dhi <- if (is.finite(sp$s_hi)) t_hi * (-expm1(-0.5 * ((sp$s_hi - b_p) + (b_p - s)))) else NULL
              dlo <- if (sp$s_lo > 0) t_lo * expm1(0.5 * ((a_p - sp$s_lo) + (s - a_p))) else NULL
              eval_s_one(s, delta_hi = dhi, delta_lo = dlo)
            }, a_p, b_p)
          }
        }
        if (!is.finite(sp$s_hi)) {
          acc <- acc + verify_panel(function(u) {
            s_k <- sp$finite_cap + 2 * u / (1 - u)
            dlo <- if (sp$s_lo > 0) t_lo * expm1(0.5 * (s_k - sp$s_lo)) else NULL
            eval_s_one(s_k, delta_lo = dlo) * 2 / (1 - u)^2
          }, 0, 1)
        }
        acc
      }, error = function(e) NA_real_)
      if (!is.finite(fallback)) {
        .density_stop("A nested prior density did not converge across resolutions.", kind = "method")
      }
      out[idx_pos[j]] <- fallback
    }
  }
  out
}

# Model and estimand in .beta_product_scale_density().
.beta_product_scale_density_one <- function(law, at) {
  .beta_product_scale_density(law, at)[1L]
}

# Model and estimand in .curve_range().
.beta_product_scale_range <- function(law) {
  root <- law$root
  slope <- law$slope
  shift <- law$shift
  t_q <- sort(shift + slope * BayesTools::bt_quantile(root, c(0.001, 0.999)))
  hi <- max(0, t_q[2L])
  if (!is.finite(hi) || hi <= 0) return(c(0, 1))
  lo <- if (length(law$alpha) == 1L) {
    max(0, t_q[1L]) * sqrt(stats::qbeta(0.001, law$alpha[1L], law$beta[1L]))
  } else if (.is_iid_beta_one(law$alpha, law$beta)) {
    max(0, t_q[1L]) * exp(-0.5 * stats::qgamma(0.999, length(law$alpha), law$alpha[1L]))
  } else {
    max(0, t_q[1L]) * sqrt(prod(stats::qbeta(0.01, law$alpha, law$beta)))
  }
  c(max(0, lo), hi)
}

# Model and estimand in .curve_range().
.bt_linear_curve_range <- function(law) {
  cont_cdf <- function(x) {
    p <- BayesTools::bt_linear_partition(law$model, law$weights, x,
                                         conditional = law$conditional, event = law$event)[1L]
    if (length(law$atom_locs)) {
      p <- p - sum(law$atom_probs[law$atom_locs < x])
    }
    p / law$cont_mass
  }
  lo_b <- if (is.finite(law$lower)) law$lower else {
    v <- -1
    while (cont_cdf(v) > 5e-4 && v > -1e6) v <- 2 * v
    v
  }
  hi_b <- if (is.finite(law$upper)) law$upper else {
    v <- 1
    while (cont_cdf(v) < 1 - 5e-4 && v < 1e6) v <- 2 * v
    v
  }
  find_q <- function(target, fallback) {
    f_lo <- cont_cdf(lo_b) - target
    f_hi <- cont_cdf(hi_b) - target
    if (!is.finite(f_lo) || !is.finite(f_hi) || f_lo * f_hi > 0) return(fallback)
    # The ends of a plot need no exact quantile where a probability takes long.
    tol <- if (is.null(law$drawn)) 1e-10 * max(1, hi_b - lo_b) else 1e-3 * (hi_b - lo_b)
    stats::uniroot(function(x) cont_cdf(x) - target, c(lo_b, hi_b), tol = tol)$root
  }
  valid_density <- function(x) {
    d <- tryCatch(BayesTools::bt_linear_density(law$model, law$weights, x,
                                                conditional = law$conditional, event = law$event)$density,
                  error = function(e) NA_real_)
    length(d) == 1L && is.finite(d)
  }
  q_lo <- find_q(0.001, lo_b)
  q_hi <- find_q(0.999, hi_b)
  if (is.finite(law$lower) && valid_density(law$lower)) q_lo <- law$lower
  if (is.finite(law$upper) && valid_density(law$upper)) q_hi <- law$upper
  span <- max(1e-8, hi_b - lo_b)
  if (!valid_density(q_lo)) {
    for (step in c(1e-8, 1e-6, 1e-4, 1e-2)) {
      cand <- q_lo + step * span
      if (cand < q_hi && valid_density(cand)) { q_lo <- cand; break }
    }
  }
  if (!valid_density(q_hi)) {
    for (step in c(1e-8, 1e-6, 1e-4, 1e-2)) {
      cand <- q_hi - step * span
      if (cand > q_lo && valid_density(cand)) { q_hi <- cand; break }
    }
  }
  c(q_lo, q_hi)
}

# Model and estimand in .linear_prior().
.bt_linear_prior_parts <- function(model, active, event, conditional) {
  part <- BayesTools::bt_linear_partition(model, active, numeric(0), conditional = conditional,
                                          event = event, separate_atoms = TRUE,
                                          eval_weights = list(active))
  out <- list()
  atom_locs <- numeric(0)
  atom_probs <- numeric(0)
  if (length(part$atoms)) {
    locs <- vapply(part$atoms, function(at) at$values[[1L]], numeric(1))
    probs <- vapply(part$atoms, function(at) at$probability, numeric(1))
    u_locs <- unique(locs)
    for (u in u_locs) {
      m <- sum(probs[locs == u])
      if (m > 0) {
        out[[length(out) + 1L]] <- .prior_component(prior("point", list(u)), mass = m)
        atom_locs <- c(atom_locs, u)
        atom_probs <- c(atom_probs, m)
      }
    }
  }
  p_cont <- part$continuous[1L]
  if (p_cont > 0) {
    supp <- BayesTools::bt_continuous_support(model, active, conditional, event, connected = FALSE)
    singular <- FALSE
    if (supp[1L] <= 0 && supp[2L] >= 0) {
      p0 <- tryCatch(BayesTools::bt_linear_probability(model, active, 0,
                                                       conditional = conditional, event = event),
                     error = function(e) NULL)
      singular <- !is.null(p0) && is.infinite(p0$density)
    }
    law <- list(
      distribution = "bt_linear",
      drawn = if (length(.ordered_contrast_info(model, active)$rand_units) > 1L) new.env(parent = emptyenv()),
      model = model,
      weights = active,
      conditional = conditional,
      event = event,
      cont_mass = p_cont,
      atom_locs = atom_locs,
      atom_probs = atom_probs,
      lower = supp[1L],
      upper = supp[2L],
      singular = singular,
      label = if (any(names(active) %in% model$structured$budget$ids)) "part of the total heterogeneity" else "ordered linear projection"
    )
    out[[length(out) + 1L]] <- .prior_component(law, mass = p_cont)
  }
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Working interval for a projected prior
#'
#' Chooses the source grid for `.prior_density_parts()`.
#'
#' @section Model and estimand of prior display limits:
#' For a continuous component with CDF \eqn{F}, use quantiles
#' \eqn{Q(p)=\inf\{x:F(x)\ge p\}} or finite bounds to place a plotting
#' interval. A common probability coverage for all such intervals is
#' Not stated. These are numerical limits for drawing the law.
#'
#' @section Derivation:
#' 1. For a declared law use `BayesTools::bt_law_range()` with coverage
#'    0.999 and tail IQR factor four, extending to nearby finite regular
#'    endpoints. Transform mapped limits and sort. For bounded fractions
#'    and rotations step inside the endpoints by 0.001.
#' 2. For a joint linear prior subtract lower atoms from the strict lower
#'    probability supplied by `BayesTools::bt_linear_partition()` at each
#'    cut for the same contrast and event. Divide by continuous mass.
#'    Solve for probabilities 0.001 and 0.999 and prefer finite endpoints
#'    with resolved `BayesTools::bt_linear_density()`.
#' 3. For node mixtures bracket using the component quantiles at 0.001
#'    and 0.999 and invert `.integrated_values()` at 0.01 and 0.99.
#' 4. For a shifted SD multiply corresponding root and lognormal quantiles.
#'    For an allocated SD use the upper root quantile and multiply the lower
#'    root quantile by a low square-root fraction. Use beta or reversed gamma
#'    quantiles for a reduction, otherwise the product of individual 0.01
#'    quantiles. `BayesTools::bt_quantile()` supplies root quantiles.
#'
#' @section What must not change:
#' Products of marginal quantiles are grid guides. They need not be quantiles
#' of the product and must never truncate the prior.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#' * `tests/testthat/test-explicit-sd.R`
#'
#' @param law Continuous prior descriptor.
#' @return Two source-scale display limits.
#' @noRd
.curve_range <- function(law) {
  if (law$distribution == "bt_linear") return(.bt_linear_curve_range(law))
  if (law$distribution == "beta_product_scale") return(.beta_product_scale_range(law))
  if (law$distribution == "scale_shift") {
    t_q <- BayesTools::bt_quantile(law$law, c(0.001, 0.999))
    s_q <- stats::qnorm(c(0.001, 0.999), law$center, law$width)
    return(c(max(0, t_q[1L] * exp(s_q[1L])), t_q[2L] * exp(s_q[2L])))
  }
  if (law$distribution == "derived") {
    return(if (law$sd) unname(stats::quantile(law$nodes, c(.01, .99))) else pmin(.999, pmax(-.999, c(law$lower, law$upper))))
  }
  if (law$distribution == "rotation") return(c(-.999, .999))
  if (law$distribution == "product") return(c(.001, .999))
  if (law$distribution == "mapped") {
    limits <- .curve_range(law$law)
    if (law$type %in% c("log", "square") && limits[1L] == 0 && inherits(law$law, "bt_law")) {
      limits[1L] <- BayesTools::bt_quantile(law$law, .001)
    }
    forward <- switch(law$type, sqrt = sqrt, exp = exp, log = log, square = function(v) v^2, affine = identity)
    return(range(law$offset + law$multiplier * forward(limits)))
  }
  if (law$distribution == "integrated") {
    endpoints <- outer(BayesTools::bt_quantile(law$law, c(.001, .999)), law$nodes$x)
    if (!is.null(law$centers)) endpoints <- sweep(endpoints, 2L, law$centers, "+")
    bounds <- range(endpoints)
    return(vapply(c(.01, .99), function(p) {
      stats::uniroot(function(x) .integrated_values(law, x, FALSE) - p, bounds, tol = 1e-6)$root
    }, 0))
  }
  if (inherits(law, "bt_law")) {
    limits <- BayesTools::bt_law_range(law, coverage = 0.999, tail_iqr = 4)$limits
    sup <- c(law$lower, law$upper)
    for (i in 1:2) {
      bound <- sup[i]
      if (is.finite(bound) && is.finite(BayesTools::bt_log_density(law, bound))) {
        if (abs(limits[i] - bound) <= 0.05 * max(1, diff(limits))) limits[i] <- bound
      }
    }
    return(limits)
  }
  q <- switch(law$distribution,
    cauchy = , t = , gamma = , invgamma = , moment = , invmoment = 0.01,
    0.001
  )
  limits <- BayesTools::bt_quantile(law, c(q, 1 - q))
  for (i in 1:2) {
    bound <- c(law$lower, law$upper)[i]
    if (is.finite(bound) && is.finite(BayesTools::bt_log_density(law, bound))) limits[i] <- bound
  }
  limits
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior contrast within a shrinkage unit
#'
#' Supplies the continuous structured component of `.linear_prior()`.
#'
#' @section Model and estimand of a shrinkage contrast:
#' For a unit of dimension \eqn{d} with common random scale \eqn{S},
#' let \eqn{\beta\mid S\sim N_d(0,m^2 S^2 I_d)}. The target is the
#' marginal law of \eqn{w^\top\beta}, with declared multiplier \eqn{m}.
#'
#' @section Derivation:
#' 1. Conditional variance is \eqn{m^2 S^2\sum_j w_j^2}. Thus `width`
#'    is \eqn{m\|w\|} and the law is a standard normal times `width` and
#'    the scale. For ridge use the global scale \eqn{G}. Fixed \eqn{G}
#'    gives a normal. With \eqn{G=s\sqrt{\nu/\chi^2_\nu}} independent of
#'    the normal, the ratio gives Student \eqn{t_\nu} with scale \eqn{s m\|w\|}.
#' 2. For group lasso put \eqn{S=G\sqrt L}, with
#'    \eqn{L\sim\operatorname{Gamma}((d+1)/2,1/2)} in shape-rate form.
#'    For horseshoe use \eqn{S=G L} with standard half-Cauchy \eqn{L}.
#'    With slab variance \eqn{V\sim\operatorname{InvGamma}(\nu/2,\nu s^2/2)}
#'    the effective SD is \eqn{[1/V+1/(GL)^2]^{-1/2}}.
#' 3. Cross independent nodes and use `.integrated_values()`. At zero the
#'    density is \eqn{E[1/S]/(\sqrt{2\pi}m\|w\|)}. A divergent inverse
#'    moment gives a pole even if a finite grid misses it.
#'
#' @section What must not change:
#' The dimension is that of the whole unit. A shared scale enters once.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-joint-priors.R`
#' * `tests/testthat/test-prior-display.R`
#'
#' @param law Structured prior.
#' @param unit Coefficients sharing the local scale.
#' @param weights Nonzero contrast coefficients.
#' @return Normal, Student or integrated prior.
#' @noRd
.project_shrinkage <- function(law, unit, weights) {
  size <- length(unit$ids)
  width <- sqrt(sum(weights^2)) * law$multiplier
  if (law$family == "ridge") {
    if (is.numeric(law$scale)) return(prior("normal", list(0, law$scale * width)))
    scale <- law$scale
    if (scale$distribution == "invchi" && scale$lower == 0 && scale$upper == Inf) {
      return(prior("t", list(0, scale$parameters$scale * width, scale$parameters$df)))
    }
  }
  n <- if (!is.null(law$slab_scale) && !is.numeric(law$scale)) 20L else 48L
  nodes <- .prior_nodes(law$scale, n)
  singular <- !is.numeric(law$scale) && law$scale$lower == 0 &&
    BayesTools::bt_log_density(law$scale, 0) > -Inf
  if (law$family == "lasso") {
    local <- .prior_nodes(prior("gamma", list((size + 1) / 2, .5)), n)
    nodes <- .cross_nodes(nodes, local, function(g, l) g * sqrt(l))
  } else if (law$family == "horseshoe") {
    nodes <- .cross_nodes(nodes, .prior_nodes(prior("cauchy", list(0, 1), list(0, Inf)), n), "*")
    singular <- TRUE
    if (!is.null(law$slab_scale)) {
      slab <- prior("invgamma", list(law$slab_df / 2, law$slab_scale^2 * law$slab_df / 2))
      nodes <- .cross_nodes(nodes, .prior_nodes(slab, n), function(x, v) 1 / sqrt(1/v + x^-2))
    }
  }
  .scale_curve(prior("normal", list(0, width)), nodes, law$family, singular)
}

# A contrast of increments whose shares do not matter is a multiple of the total.
# Model and estimand in .linear_prior().
.project_ordered <- function(unit, weights) {
  value <- BayesTools::bt_ordered_contrast(unit, weights)$weights
  if (value == 0) return(.prior_component(prior("point", list(0))))
  .prior_component(unit$law$total, multiplier = value)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior law of a reported contrast
#'
#' Projects location, scale and marginal contrast rows for `.prior_request()`.
#'
#' @section Model and estimand of a linear prior projection:
#' Given fitted coefficients \eqn{\beta} with their joint declared prior,
#' the quantity in row \eqn{w^\top} of `W` is \eqn{Y=w^\top\beta}.
#' For conditional display use the selected term event \eqn{E}. The
#' distribution includes both \eqn{P(Y=y\mid E)} and a continuous part.
#'
#' @section Derivation:
#' 1. Drop zero weights. An empty contrast is a point at zero. For a single
#'    coordinate, `BayesTools::bt_components()` expands its law. Multiply
#'    component masses by the owning gate's alternative or null probabilities
#'    \eqn{\pi,1-\pi}, or use the alternative alone on inclusion. Retain the
#'    signed weight as the component multiplier.
#' 2. Within an independent normal or point component the contrast has
#'    mean \eqn{\sum_j w_j\mu_j} and variance \eqn{\sum_j w_j^2\sigma_j^2}.
#'    Use a point if variance is zero. For general ordinary contrasts pass
#'    `active`, model, conditioning flag and event to `BayesTools::bt_linear_law()`
#'    for component means, SDs and probabilities. For one structured unit
#'    use its joint law under each gate, including `.project_shrinkage()`.
#' 3. For ordered increments \eqn{\beta_j=T U_j} the contrast is
#'    \eqn{T\sum_j w_j U_j}. If this factor is constant,
#'    `BayesTools::bt_ordered_contrast()` takes the unit and weights to
#'    obtain it. Otherwise retain the joint law of total and fractions.
#' 4. For a joint ordered projection `BayesTools::bt_linear_partition()`
#'    receives model, active weights and event, no cuts and separate atoms
#'    evaluated at the same weights. Sum coincident atom probabilities.
#'    Let `cont_mass` \eqn{=p_c=1-\sum_y P(Y=y\mid E)}. The remaining law uses
#'    `BayesTools::bt_continuous_support()`, `BayesTools::bt_linear_probability()`
#'    at zero to detect a pole and `BayesTools::bt_linear_density()` at each
#'    evaluation point divided by \eqn{p_c}. Restore this weight in the plot.
#'    Coordinates of a divided total (`.total_division()`) use the same calls.
#' 5. Where a coefficient contribution has a random multiplier use
#'    `.dynamic_prior()` with the original contribution weights.
#'
#' @section What must not change:
#' Keep the design coding and dependence within each unit. A common gate enters
#' only once. The continuous curve and the atoms together have mass one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#' * `tests/testthat/test-joint-priors.R`
#' * `tests/testthat/test-ordered-levels.R`
#'
#' @param a Prepared analysis.
#' @param W Matrix of contrasts, one per output.
#' @param event Term event for conditional display.
#' @param conditional Whether to condition the law.
#' @param dynamic Optional map from coefficients to stochastic sources.
#' @return Named lists of weighted prior components.
#' @noRd
.linear_prior <- function(a, W, event, conditional, dynamic = NULL) {
  result <- lapply(seq_len(nrow(W)), function(i) {
    weights <- .contrast_row(W, i)
    active <- weights[weights != 0]
    if (!length(active)) return(list(.prior_component(prior("point", list(0)))))
    ids <- names(active)
    if (any(ids %in% names(dynamic))) {
      return(list(.prior_component(.dynamic_prior(a, weights, dynamic))))
    }
    if (any(ids %in% a$budget$ids)) return(.bt_linear_prior_parts(a$model, active, event, conditional))
    joint <- function(laws) vapply(laws[ids], inherits, logical(1), "structured_law")
    structured <- joint(a$priors) | (!conditional & joint(a$nulls))
    if (any(structured)) {
      ord_only <- all(vapply(ids[structured], function(id) {
        lp <- a$priors[[id]]
        ln <- a$nulls[[id]]
        ok_p <- !inherits(lp, "structured_law") || identical(lp$distribution, "ordered")
        ok_n <- is.null(ln) || !inherits(ln, "structured_law") || identical(ln$distribution, "ordered")
        ok_p && ok_n
      }, logical(1)))
      if (ord_only) {
        # Keep exact scalar bt_law display for single-unit constant/fixed-share ordered totals;
        # use exact BayesTools::bt_linear_density for random-share levels and multi-term combinations.
        owners_ord <- unique(a$model$groups[ids])
        ord_info <- .ordered_contrast_info(a$model, active)
        if (!is.null(ord_info) || length(owners_ord) > 1L) {
          return(.bt_linear_prior_parts(a$model, active, event, conditional))
        }
      }
      owners <- unique(a$model$groups[ids])
      if (length(owners) != 1L) .unsupported("A projection over several structured priors")
      parts <- .coordinate_prior(a, ids[1L], conditional)
      for (k in seq_along(parts)) {
        law <- parts[[k]]$law
        if (inherits(law, "structured_law")) {
          units <- Filter(function(unit) unit$term == owners && any(unit$ids %in% ids) &&
            isTRUE(unit$null) == (k < length(parts)), a$model$structured$units)
          if (length(units) != 1L) .unsupported("A contrast across separate shrinkage units or ordered slices")
          projected <- if (law$distribution == "ordered") {
            .project_ordered(units[[1L]], active)
          } else .prior_component(.project_shrinkage(law, units[[1L]], active))
        } else if (length(active) == 1L) {
          projected <- .prior_component(law, multiplier = active[1L])
        } else if (law$distribution == "point") {
          projected <- .prior_component(prior("point", list(sum(active) * law$lower)))
        } else if (law$distribution == "normal" && law$lower == -Inf && law$upper == Inf) {
          projected <- .prior_component(prior("normal", list(sum(active) * law$parameters$mean,
                                                            sqrt(sum(active^2)) * law$parameters$sd)))
        } else .unsupported("A dispersed null distribution across a structured contrast")
        projected$mass <- parts[[k]]$mass
        parts[[k]] <- projected
      }
      return(parts)
    }
    if (length(active) == 1L) return(.coordinate_prior(a, names(active), conditional, active[[1L]]))
    law <- BayesTools::bt_linear_law(a$model, active, conditional = conditional, event = event)
    lapply(seq_len(nrow(law)), function(j) {
      component <- if (law$sd[j] == 0) prior("point", list(law$mean[j])) else
        prior("normal", list(law$mean[j], law$sd[j]))
      .prior_component(component, law$probability[j])
    })
  })
  setNames(result, rownames(W))
}

# Model and estimand in .mapped_density().
.square_singular_zero <- function(law) {
  zero <- .square_zero_density(law)
  if (length(zero) == 1L && !is.na(zero)) return(is.infinite(zero))
  if (isTRUE(law$singular)) return(TRUE)
  if (is.null(law$lower) || is.null(law$upper) || law$lower > 0 || law$upper <= 0) return(FALSE)
  y0 <- tryCatch(.prior_pdf(law, 0), error = function(e) NA_real_)
  length(y0) == 1L && !is.na(y0) && (y0 > 0)
}

# A monotone one-dimensional map has an analytic Jacobian. Keep these
# descriptors local to display preparation. Plot records remain data only.
# Model and estimand in .mapped_density().
.mapped_prior <- function(law, type, multiplier = 1, offset = 0) {
  forward <- switch(type, sqrt = sqrt, exp = exp, log = log, affine = identity, square = function(v) v^2)
  limits <- offset + multiplier * forward(c(law$lower, law$upper))
  if (law$distribution == "point") return(prior("point", list(limits[1L])))
  singular <- if (identical(type, "square")) {
    .square_singular_zero(law)
  } else {
    isTRUE(law$singular)
  }
  singular_upper <- if (multiplier > 0 && type %in% c("sqrt", "square", "affine", "exp", "log")) {
    isTRUE(law$singular_upper)
  } else FALSE
  inner <- .prior_label(law)
  if (grepl(" [*+-] ", inner)) inner <- paste0("(", inner, ")")
  list(distribution = "mapped", law = law, type = type, multiplier = multiplier, offset = offset,
       singular = singular, singular_upper = singular_upper,
       lower = min(limits), upper = max(limits), label = if (type == "affine") inner else paste(type, "of", inner))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Density under a monotone prior transformation
#'
#' Applies analytic transformations to the continuous components used by `.prior_density_parts()`.
#'
#' @section Model and estimand of a mapped scalar:
#' Let \eqn{X} have the declared component law and \eqn{Y=b+a g(X)}
#' with nonzero `multiplier` \eqn{a} and `offset` \eqn{b}. Use a nonnegative
#' source for the square and square root, and a positive source for the log.
#' The target is the law of \eqn{Y} on the mapped support.
#'
#' @section Derivation:
#' 1. Map both endpoints and sort. A point maps to a point of the same
#'    mass. For a continuous law put \eqn{u=(y-b)/a}, \eqn{h=g^{-1}}.
#'    The probability of an infinitesimal interval gives
#'    \deqn{f_Y(y)=f_X(h(u))|h'(u)|/|a|.}
#' 2. For identity, square root, exponential, log and square respectively
#'    the `inverse` and `jacobian` pairs are
#'    \deqn{(u,1),\quad (u^2,2u),\quad (\log u,1/u),\quad (e^u,e^u),\quad (\sqrt u,1/(2\sqrt u)).}
#'    `.prior_pdf()` dispatches to the component projection or exponentiates
#'    `BayesTools::bt_log_density()` at the inverse argument.
#' 3. For \eqn{f_X(x)\sim C x^{k-1}} as \eqn{x\downarrow0}, the square
#'    has density asymptotic to \eqn{(C/2)y^{k/2-1}}. Thus a pole occurs
#'    when \eqn{k<2}, and \eqn{C/2} is the limit for \eqn{k=2}.
#'    `.square_zero_density()` supplies it before dividing by \eqn{|a|}.
#'
#' @section What must not change:
#' Keep the absolute scale Jacobian and enforce the inverse domain.
#' A singular continuous density carries no atom by itself.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-explicit-sd.R`
#' * `tests/testthat/test-prior-display.R`
#'
#' @param law Mapped prior descriptor.
#' @param x Points on the output scale.
#' @return Continuous density on the mapped support.
#' @noRd
.mapped_density <- function(law, x) {
  u <- (x - law$offset) / law$multiplier
  y <- numeric(length(u))
  use <- x >= law$lower & x <= law$upper
  if (law$type == "exp") use <- use & u > 0
  if (!any(use)) return(y)
  u_use <- u[use]
  zero <- if (identical(law$type, "square") && any(u_use == 0)) .square_zero_density(law$law)
  if (!is.null(zero)) {
    zero_u <- u_use == 0
    out_u <- numeric(length(u_use))
    out_u[zero_u] <- zero / abs(law$multiplier)
    pos_u <- !zero_u
    if (any(pos_u)) {
      inv <- sqrt(u_use[pos_u])
      out_u[pos_u] <- .prior_pdf(law$law, inv) / (2 * inv * abs(law$multiplier))
    }
    y[use] <- out_u
    return(y)
  }
  inverse <- switch(law$type, sqrt = u_use^2, exp = log(u_use), log = exp(u_use), square = sqrt(u_use), affine = u_use)
  jacobian <- switch(law$type, sqrt = 2*u_use, exp = 1/u_use, log = exp(u_use), square = 1/(2*sqrt(u_use)), affine = 1)
  y[use] <- .prior_pdf(law$law, inverse) * jacobian / abs(law$multiplier)
  y
}

# Density of a squared SD at zero, where the change of variables gives 0 * Inf.
# Model and estimand in .mapped_density().
.square_zero_density <- function(law) {
  if (inherits(law, "bt_law")) return(.law_variance_zero_density(law))
  switch(law$distribution,
         beta_product_scale = law$zero_d2,
         derived = if (is.null(law$zero_square) || is.finite(law$zero_square) && law$zero_square > 0) {
           # The density of several independent SDs together falls at least linearly to zero
           at <- unname(stats::quantile(law$nodes, .01))
           .derived_values(law, at)$density / (2 * at)
         } else law$zero_square,
         integrated = if (!is.null(law$split)) {
           zero <- .allocated_zero_density(law, 2L)
           if (!is.na(zero)) zero
         },
         scale_shift = .law_variance_zero_density(law$law) * exp(2 * (law$width^2 - law$center)))
}

# Model and estimand in .mapped_density().
.prior_pdf <- function(law, x) {
  linear <- function(at) {
    BayesTools::bt_linear_density(law$model, law$weights, at, conditional = law$conditional, event = law$event, tails = FALSE)$density / law$cont_mass
  }
  switch(law$distribution,
         # Several ordered factors with random shares have no density of closed form.
         bt_linear = if (is.null(law$drawn)) linear(x) else .knot_curve(law, x, linear, peak = TRUE),
         integrated = if (is.null(law$split)) .integrated_values(law, x, TRUE) else .allocated_density(law, x),
         beta_product_scale = .beta_product_scale_density(law, x),
         scale_shift = vapply(x, function(at) {
           .scale_shift_law_prob(law$law, law$center, law$width, at, need = "density")[["density"]]
         }, 0),
         derived = .derived_curve(law, x),
         rotation = vapply(x, function(at) .rotation_probability(law$state, at)$density, 0),
         mapped = .mapped_density(law, x), product = .fraction_density(law, x),
         exp(BayesTools::bt_log_density(law, x)))
}

# The log-SD intercept in original predictor units adds the centering
# shift from the log-linear slopes. Preserve the points of each gate state.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Displayed law of an SD or log SD intercept
#'
#' Supplies component and common scale priors to `.prior_request()` and `.random_prior()`.
#'
#' @section Model and estimand of the prior at the scale origin:
#' With root SD \eqn{T} and slope contrast \eqn{S=w^\top\beta}, the target
#' is \eqn{T e^S} or, conditional on \eqn{T>0}, \eqn{\log T+S}.
#' The fitted origin has \eqn{S=0}, and so has the label `tau` for both values of
#' `standardized`.
#'
#' @section Derivation:
#' 1. Obtain the gated root law with `.coordinate_prior()`. For the original
#'    origin pass the slope row from `.scale_origin()` and model to
#'    `BayesTools::bt_linear_law()` without requiring slope inclusion.
#' 2. Cross each root component with each normal slope component of
#'    `center` \eqn{\mu} and `width` \eqn{\sigma}, multiplying their masses.
#'    Fixed shifts multiply by \eqn{e^\mu} or add \eqn{\mu} after logging.
#'    A positive point or untruncated lognormal root gives a normal log
#'    intercept with summed means and variances, as in `.scale_shift_law_prob()`.
#' 3. For other continuous roots retain that integral. On log units evaluate
#'    \eqn{f_{\log Y}(z)=e^z f_Y(e^z)}. Drop zero atoms only on log units
#'    and divide retained masses by their sum.
#'
#' @section What must not change:
#' Only the root gate is conditioned here. An all-zero prior has no log intercept.
#'
#' @section Decisions:
#' * `2027-01-01-adjusted-heterogeneity-at-the-mean`
#'
#' @section Checks:
#' * `tests/testthat/test-astra-final-fixes.R`
#' * `tests/testthat/test-prior-display.R`
#'
#' @param a Prepared analysis.
#' @param label Natural or log SD name.
#' @param standardized Whether to retain the fitted origin.
#' @param conditional Whether to require root inclusion.
#' @param root Optional component root.
#' @return Weighted components on the requested scale.
#' @noRd
.scale_prior <- function(a, label, standardized, conditional, root = NULL) {
  # tau is the SD at the fitted origin, and the other names the scale intercept
  if (label == "tau") standardized <- TRUE
  logged <- label == "log_tau_intercept"
  d <- if (is.null(root)) a$scale else root$design
  if (logged && is.null(d)) .invalid("A log-scale intercept needs a scale regression.")
  id <- if (is.null(root)) "tau" else root$id
  slopes <- data.frame(probability = 1, mean = 0, sd = 0)
  # The slopes and tau are not independent if they share the total heterogeneity.
  unit <- is.null(root) && !is.null(a$budget$unit_variance) && .scale_shifted(a, standardized)
  terms <- if (unit) .allocation_prior_cases(a, "exp(intercept)", conditional, standardized, "auto") else .coordinate_prior(a, id, conditional)
  if (!unit && !standardized && !is.null(d) && length(d$ids) > 1L) {
    weights <- .contrast_row(.scale_origin(a, d), 1L)
    if (any(weights != 0)) slopes <- BayesTools::bt_linear_law(a$model, weights, conditional = FALSE)
  }
  result <- list()
  for (part in terms) for (j in seq_len(nrow(slopes))) {
    law <- part$law
    center <- slopes$mean[j]
    width <- slopes$sd[j]
    multiple <- 1
    if (law$distribution == "point" && law$lower == 0) {
      if (logged) next
    } else if (width == 0) {
      if (logged) law <- .mapped_prior(law, "log", offset = center) else multiple <- exp(center)
    } else if (law$distribution == "point") {
      law <- prior(if (logged) "normal" else "lognormal", list(log(law$lower) + center, width))
    } else if (identical(law$distribution, "lognormal") && law$lower == 0 && law$upper == Inf) {
      law <- prior(if (logged) "normal" else "lognormal",
                   list(law$parameters$meanlog + center, sqrt(law$parameters$sdlog^2 + width^2)))
    } else {
      law <- list(distribution = "scale_shift", label = "original-unit SD intercept",
                  law = law, center = center, width = width, lower = 0, upper = Inf)
      if (logged) law <- .mapped_prior(law, "log")
    }
    result[[length(result) + 1L]] <- .prior_component(law, part$mass * slopes$probability[j], multiple)
  }
  if (!length(result)) .invalid("The log standard deviation is undefined in every model.")
  .weight_parts(result, 1 / sum(vapply(result, function(part) part$mass, 0)))
}

# Separate the coefficient contribution from its state source. Conditional
# on that source a combination of independent normals is Gaussian.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior of a contrast with one stochastic multiplier
#'
#' Handles supported contribution rows in `.linear_prior()`.
#'
#' @section Model and estimand of a product in a linear predictor:
#' For independent normal or fixed coefficients and one independent source
#' \eqn{S}, the target is \eqn{Y=A+SB}, where \eqn{B} sums the weighted
#' coefficients using the source and \eqn{A} sums the others.
#'
#' @section Derivation:
#' 1. For each disjoint set `moments` computes \eqn{\mu=\sum_j w_j\mu_j}
#'    and \eqn{v=\sum_j w_j^2\sigma_j^2}, assigning zero variance to points.
#' 2. Given the source, independence gives
#'    \deqn{Y\mid S=s\sim N(\mu_A+s\mu_B,v_A+s^2v_B).}
#'    Use these `centers` and SDs at the source nodes with a standard normal
#'    base in `.integrated_values()`. If both sums are constant use the
#'    affine source law or a point when \eqn{\mu_B=0}.
#' 3. For fixed \eqn{A}, nondegenerate normal \eqn{B} and atom-free
#'    \eqn{S}, the scale Jacobian gives \eqn{f_Y(A)=f_B(0)E[1/|S|]}.
#'    The finite node sum can miss a pole at \eqn{A} when this moment
#'    diverges and distort nearby densities.
#'
#' @section What must not change:
#' Use the same source value throughout the row. A source also entering as
#' a coefficient, multiple sources or gated products require a different joint law.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-prior-variance.R`
#'
#' @param a Prepared analysis.
#' @param weights Contribution weights.
#' @param dynamic Map from coefficients to source identifiers.
#' @return Prior of the contribution sum.
#' @noRd
.dynamic_prior <- function(a, weights, dynamic) {
  active <- weights[weights != 0]
  dependent <- intersect(names(active), names(dynamic))
  sources <- unique(unname(dynamic[dependent]))
  if (length(sources) != 1L || sources %in% names(active) ||
      any(c(names(active), sources) %in% names(a$nulls))) {
    .unsupported("A prior product involving several dependent sources or gate states")
  }
  moments <- function(ids) {
    mean <- variance <- 0
    for (id in ids) {
      law <- a$priors[[id]]
      if (law$distribution == "point") mean <- mean + active[[id]] * law$lower else {
        if (law$distribution != "normal" || is.finite(law$lower) || is.finite(law$upper)) {
          .unsupported("A stochastic product outside the Gaussian coefficient family")
        }
        mean <- mean + active[[id]] * law$parameters$mean
        variance <- variance + (active[[id]] * law$parameters$sd)^2
      }
    }
    list(mean = mean, variance = variance)
  }
  constant <- moments(setdiff(names(active), dependent))
  variable <- moments(dependent)
  source <- a$priors[[sources]]
  if (constant$variance == 0 && variable$variance == 0) {
    if (variable$mean == 0) return(prior("point", list(constant$mean)))
    return(.mapped_prior(source, "affine", variable$mean, constant$mean))
  }
  rule <- .prior_nodes(source, 128L)
  centers <- constant$mean + rule$x * variable$mean
  rule$x <- sqrt(constant$variance + rule$x^2 * variable$variance)
  if (all(rule$x == 0)) return(prior("point", list(constant$mean)))
  product <- .scale_curve(prior("normal", list(0, 1)), rule, "stochastic coefficient product")
  product$centers <- centers
  product
}
