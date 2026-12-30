# A tail sum of Dirichlet probabilities has a beta marginal. The coefficient
# panel and the pointwise weight band use the same local-to-common bin map.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Marginal prior of a publication weight
#'
#' Supplies coefficient panels and `.prior_weights()`.
#'
#' @section Model and estimand of the bin-specific prior mixture:
#' For branch \eqn{B} with probabilities \eqn{\pi_b}, let \eqn{W_i}
#' denote the relative weight in displayed interval \eqn{i}. Use all
#' branches or condition on selection branches \eqn{S}. In either case,
#' with `keep` \eqn{=S} denoting the retained set, compute
#' \deqn{P(W_i\in A\mid B\in S)=\sum_{b\in S}\frac{\pi_b}{\sum_{k\in S}\pi_k}P(W_i\in A\mid B=b).}
#'
#' @section Derivation:
#' 1. Use local intervals for a single branch when requested.
#'    Otherwise `bias$map` gives the corresponding local `bin` \eqn{j}.
#'    Non-selection and reference bins have a point mass at one.
#'    Fixed bins have their declared atom. Independent bins use the
#'    supplied law or its exponential image from `wf_independent()`.
#' 2. For `wf_cumulative()` write the spacings as independent unit-rate
#'    gamma variables of shapes \eqn{\alpha_k} divided by their sum.
#'    The tail and preceding sums before division are independent gammas,
#'    so their normalized tail has law
#'    \deqn{\omega_j\sim\operatorname{Beta}\left(\sum_{k=j}^K\alpha_k,\sum_{k<j}\alpha_k\right),\quad j>1.}
#' 3. Pass the point location or these two beta shapes to BayesTools
#'    `prior()` and attach `mass` to each law.
#'
#' @section What must not change:
#' These are marginal laws. Different intervals can share the same random weight.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#' * `tests/testthat/test-maths-m2.R`
#'
#' @param bias Bias plan.
#' @param local Use local cuts for one branch.
#' @param conditional Restrict to selection branches.
#' @return Components by interval with a cuts attribute.
#' @noRd
.prior_weight_components <- function(bias, local, conditional = FALSE) {
  if (!"selection" %in% bias$kind) .invalid("The model has no selection branch.")
  one <- local && length(bias$branches) == 1L
  cuts <- if (one) c(0, bias$branches[[1L]]$steps, 1) else bias$cuts
  keep <- if (conditional) which(bias$kind == "selection") else seq_along(bias$kind)
  mass <- bias$prior[keep] / sum(bias$prior[keep])
  rows <- lapply(seq_len(length(cuts) - 1L), function(i) {
    lapply(seq_along(keep), function(j) {
      k <- keep[j]
      branch <- bias$branches[[k]]
      bin <- if (branch$kind != "selection") 1L else if (one) i else bias$map[[k]][i]
      weights <- branch$weights
      law <- if (bin == 1L || weights$type == "fixed") {
        prior("point", list(if (bin == 1L) 1 else weights$omega[bin]))
      } else if (weights$type == "independent") {
        if (weights$scale == "log_omega") .mapped_prior(weights$prior, "exp") else weights$prior
      } else {
        alpha <- weights$alpha
        prior("beta", list(sum(alpha[bin:length(alpha)]), sum(alpha[seq_len(bin-1L)])))
      }
      .prior_component(law, mass[j])
    })
  })
  names(rows) <- sprintf("omega[%d]", seq_along(rows))
  attr(rows, "cuts") <- cuts
  rows
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Mean of a prior weight component
#'
#' Computes one contribution to `.prior_weights()`.
#'
#' @section Model and estimand of the component mean:
#' For the scalar prior \eqn{P} on its declared scale compute
#' \eqn{E[g(X)]=\int g(x)\,dP(x)}, where \eqn{g(x)=x} on the weight
#' scale and \eqn{g(x)=e^x} on the log scale.
#'
#' @section Derivation:
#' 1. An atom gives its location after mapping. For an ordinary beta
#'    law use \eqn{B(a+1,b)/B(a,b)=a/(a+b)}.
#' 2. For \eqn{X\sim N(m,s^2)} without truncation complete the square
#'    \deqn{x-(x-m)^2/(2s^2)=m+s^2/2-(x-m-s^2)^2/(2s^2).}
#'    The shifted normal integrates to one, leaving \eqn{\exp(m+s^2/2)}.
#' 3. Otherwise integrate `exp(log_weight + log density)` over the base
#'    support. BayesTools `bt_log_density()` receives `base` and `x`.
#'    On the log scale the inverse Jacobian \eqn{1/w} cancels
#'    \eqn{dw=e^x dx} because \eqn{w=e^x}.
#'
#' @section What must not change:
#' A finite mean is required. Preserve truncation and the scale of integration.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-m2.R`
#' * `tests/testthat/test-prior-display.R`
#'
#' @param law One prior component law.
#' @return Expected weight.
#' @noRd
.weight_expectation <- function(law) {
  if (law$distribution == "point") return(law$lower)
  if (law$distribution == "beta" && law$lower == 0 && law$upper == 1) {
    return(law$parameters$alpha / (law$parameters$alpha + law$parameters$beta))
  }
  logged <- law$distribution == "mapped"
  base <- if (logged) law$law else law
  if (logged && base$distribution == "normal" && base$lower == -Inf && base$upper == Inf) {
    return(exp(base$parameters$mean + base$parameters$sd^2 / 2))
  }
  fun <- function(x) {
    log_weight <- if (logged) x else log(x)
    exp(log_weight + BayesTools::bt_log_density(base, x))
  }
  tryCatch(stats::integrate(fun, base$lower, base$upper, rel.tol = 1e-8)$value,
           error = function(e) .unsupported("A selection prior without a numerically finite mean"))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Pointwise prior band for the weight function
#'
#' Summarizes `.prior_weight_components()` for prior displays.
#'
#' @section Model and estimand of pointwise weight summaries:
#' For each interval let \eqn{F=\sum_j a_j F_j} be the marginal prior
#' CDF after any branch conditioning. Return its mean and central
#' 95\% interval with endpoints \eqn{Q(.025),Q(.975)}, where
#' \eqn{Q(p)=\inf\{w\ge0:F(w)\ge p\}}.
#'
#' @section Derivation:
#' 1. By total expectation `y` is the sum of `mass` times the component
#'    means from `.weight_expectation()`.
#' 2. Each CDF reaches \eqn{p} by the largest component quantile. Set
#'    `right` to that maximum using BayesTools `bt_quantile()` on each
#'    base law at \eqn{p}, exponentiating for log weights.
#' 3. Bisect from zero. Evaluate BayesTools `bt_cdf()` at `mid` for direct
#'    weights and at \eqn{\log(\mathrm{mid})} for log weights. Move `right`
#'    down when the weighted CDF reaches \eqn{p} and return it after 65 steps.
#'
#' @section What must not change:
#' Invert the mixture CDF including atoms. The interval is pointwise across bins.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-m2.R`
#' * `tests/testthat/test-prior-display.R`
#'
#' @param bias Bias plan.
#' @param local Use standalone local cuts.
#' @param conditional Condition on selection branches.
#' @return Cuts and a matrix of lower limits, means and upper limits.
#' @noRd
.prior_weights <- function(bias, local, conditional = FALSE) {
  components <- .prior_weight_components(bias, local, conditional)
  rows <- lapply(components, function(parts) {
    mass <- vapply(parts, function(p) p$mass, 0)
    laws <- lapply(parts, function(p) p$law)
    means <- vapply(laws, .weight_expectation, numeric(1))
    if (any(!is.finite(means))) .unsupported("Nonfinite expected selection weights")
    q <- function(p) {
      left <- 0
      right <- max(vapply(laws, function(law) {
        if (law$distribution == "mapped") exp(BayesTools::bt_quantile(law$law, p)) else
          BayesTools::bt_quantile(law, p)
      }, 0))
      if (!is.finite(right)) .unsupported("A nonrepresentable selection quantile")
      for (iteration in seq_len(65L)) {
        mid <- left + (right-left) / 2
        probability <- vapply(laws, function(law) {
          if (law$distribution == "mapped") BayesTools::bt_cdf(law$law, log(mid)) else
            BayesTools::bt_cdf(law, mid)
        }, 0)
        if (sum(mass * probability) >= p) right <- mid else left <- mid
      }
      right
    }
    c(low = q(.025), y = sum(mass * means), high = q(.975))
  })
  structure(list(cuts = attr(components, "cuts"), bins = do.call(rbind, unname(rows))), class = "bias_prior_band")
}
