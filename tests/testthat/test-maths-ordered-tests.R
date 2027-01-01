# One observation depends only on X = T (P2 + P3). The contrast can
# still depend on the independent fraction V = P3 / (P2 + P3).
.ordered_example <- function(total) {
  ids <- c("b1", "b2", "b3")
  unit <- list(ids = ids, total = "T", shares = c("p1", "p2", "p3"),
               split = "g", term = "g", law = list(distribution = "ordered", total = total))
  design <- list(ids = ids, matrix = matrix(c(0, 1, 1), 1L, dimnames = list(NULL, ids)))
  model <- structure(list(design = design, structured = list(units = list(unit))), class = "bt_model")
  draws <- cbind(b1 = .1, b2 = .25, b3 = .15, T = .5, p1 = .2, p2 = .5, p3 = .3, tau = .3)
  a <- list(family = "normal", y = .2, se = .4, multilevel = FALSE, design = design,
            model = model, draws = draws, fit = list(model = model, events = cbind(g = TRUE)))
  list(a = a, unit = unit, alpha = c(1, 2, 1))
}

test_that("integrating the ordered total and shares gives the product density", {
  e <- .ordered_example(prior("beta", list(2, 1)))
  # T ~ Beta(2,1), U ~ Beta(3,1). Integrating 2t * 3(x/t)^2 / t
  # over t from x to 1 gives 6x(1-x). The observed SD is sqrt(.4^2+.3^2).
  likelihood <- function(x) stats::dnorm(.2, x, .5)
  z <- stats::integrate(function(x) 6 * x * (1 - x) * likelihood(x), 0, 1)$value
  tu <- .ordered_joint_tu_plan(e$a, e$unit, c(0, 2, 2), e$alpha, 0, 1L, "qCMDE",
                               mode = "target", y_target = .6)
  x <- .6 / 2
  ref <- 6 * x * (1 - x) * likelihood(x) / (2 * z)
  expect_equal(exp(tu$inverse(1L, .6)$log_density), ref, tolerance = 1e-7)

  # Y = X (3V - 1). The conditional density at zero is f_V(1/3)/(3X).
  uv <- .ordered_joint_uv_zero_plan(e$a, e$unit, c(0, -1, 2), e$alpha, 0, 1L, "qCMDE")
  num <- stats::integrate(function(x) 6 * (1 - x) * likelihood(x), 0, 1)$value
  ref <- num * stats::dbeta(1 / 3, 1, 2) / (3 * z)
  expect_equal(exp(uv$inverse(1L, 0)$log_density), ref, tolerance = 1e-7)
})

test_that("both signs of a mixed contrast agree with integration over the positive fraction", {
  e <- .ordered_example(prior("uniform", list(.25, .75)))
  # Condition on T = .5. Integrate over V, solving for U instead of V.
  z <- stats::integrate(function(u) 3 * u^2 * stats::dnorm(.2, .5 * u, .5), 0, 1)$value
  for (y in c(-.2, .2)) {
    uv <- .ordered_joint_uv_zero_plan(e$a, e$unit, c(0, -1, 2), e$alpha, 0, 1L, "qCMDE",
                                      mode = "target", y_target = y)
    edge <- (1 + 2 * y) / 3
    numerator <- function(v) {
      slope <- .5 * (3 * v - 1)
      u <- y / slope
      2 * (1 - v) * 3 * u^2 * stats::dnorm(.2, .5 * u, .5) / abs(slope)
    }
    num <- if (y < 0) stats::integrate(numerator, 0, edge) else stats::integrate(numerator, edge, 1)
    expect_equal(exp(uv$inverse(1L, y)$log_density), num$value / z, tolerance = 1e-7)
  }
})

test_that("the shared zero integral agrees with a Gaussian convolution", {
  e <- .ordered_example(prior("normal", list(.1, .7)))
  entry <- list(unit = e$unit, c_vec = c(0, 2, 2))
  out <- .ordered_joint_wu_zero_eval(e$a, 1L, list(entry), e$alpha, 2:3, 1L, 3, 1)
  # Integrate out the Normal total in the data law, then integrate over U.
  z <- stats::integrate(function(u) {
    3 * u^2 * stats::dnorm(.2, .1 * u, sqrt(.5^2 + (.7 * u)^2))
  }, 0, 1)$value
  num <- stats::integrate(function(u) 3 * u^2 / (2 * u), 0, 1)$value
  ref <- num * stats::dnorm(0, .1, .7) * stats::dnorm(.2, 0, .5) / z
  expect_equal(exp(out$log_density), ref, tolerance = 1e-8)

  override <- cbind(T = .6)
  lr <- .ordered_shared_zero_log_ratio(e$a, 1L, e$unit, entry$c_vec, e$alpha, 3, 1, override)
  avg <- function(k) stats::integrate(function(u) {
    k * u^(k - 1) * stats::dnorm(.2, .6 * u, .5)
  }, 0, 1)$value
  expect_equal(exp(lr), avg(2) / avg(3), tolerance = 1e-8)
})

test_that("a merged Gaussian plan preserves unequal branch masses and atom rows", {
  make_plan <- function(n, m) {
    x <- m + stats::qnorm((seq_len(n) - .5) / n)
    .robma_ordinate_plan(x, gaussian = cbind(rep(m, n), 1))
  }
  ia <- seq(1L, 60L, by = 3L)
  ib <- setdiff(seq_len(60L), ia)
  plan <- .merge_ordinate_plans(make_plan(20L, -1), ia, make_plan(40L, 1), ib, 60L)
  active <- seq_len(80L) %% 4L != 0L
  pop <- list(chain = rep(1L, 80L), active = active)
  y <- c(-.2, .7)
  out <- BayesTools::bt_ordinate(plan, at = y, ids = which(active), chain = pop$chain[active],
                                population = pop, control = list(samples = Inf))
  ref <- (20 * stats::dnorm(y, -1) + 40 * stats::dnorm(y, 1)) / 80
  expect_equal(out$values, ref, tolerance = 1e-10)
})
