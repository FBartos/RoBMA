test_that("merged Gaussian parameters follow the original draw order", {
  branch <- function(m) .robma_ordinate_plan(m, gaussian = cbind(m, abs(m)))
  plan <- .merge_ordinate_plans(branch(c(-1, -2)), c(1L, 4L),
                                branch(c(3, 4, 5)), c(2L, 3L, 5L), 5L)
  means <- c(-1, 3, 4, -2, 5)
  expect_identical(unname(plan$gaussian), cbind(means, abs(means), deparse.level = 0))
})

# Two independent totals T and R share U = P2 + P3 ~ Beta(3, 1).
# The observation has mean U(T + R) and SD sqrt(.4^2 + .3^2).
.shared_total_example <- function(total, other = total) {
  unit <- function(term, id, law) {
    list(ids = paste0(term, 1:3), total = id, shares = c("p1", "p2", "p3"),
         split = "g", term = term, law = list(distribution = "ordered", total = law))
  }
  units <- list(unit("g", "T", total), unit("h", "R", other))
  ids <- c(units[[1]]$ids, units[[2]]$ids)
  design <- list(ids = ids, matrix = matrix(rep(c(0, 1, 1), 2), 1L, dimnames = list(NULL, ids)))
  model <- structure(list(design = design, structured = list(units = units)), class = "bt_model")
  draws <- cbind(g1 = .1, g2 = .25, g3 = .15, T = .5, h1 = .3, h2 = .75, h3 = .45,
                 R = 1.5, p1 = .2, p2 = .5, p3 = .3, tau = .3)
  list(family = "normal", y = .9, se = .4, multilevel = FALSE, design = design,
       model = model, draws = draws, fit = list(model = model, events = cbind(g = TRUE, h = TRUE)))
}

test_that("the likelihood at zero can still depend on the shared allocation", {
  a <- .shared_total_example(prior("normal", list(.1, .7)))
  units <- a$model$structured$units
  entries <- list(list(unit = units[[1]], c_vec = c(0, 2, 2)),
                  list(unit = units[[2]], c_vec = c(0, 1, 1)))
  out <- .ordered_joint_wu_zero_eval(a, 1L, entries, c(1, 2, 1), 2:3, 1L, 3, 1)

  # W = 2T + R is independent of R - T/2 = 1.25, so W ~ N(.3, 5*.7^2)
  # and T + R = .5 + .6W. At UW = 0 the inverse derivative is 1/U.
  num <- stats::integrate(function(u) {
    3 * u * stats::dnorm(0, .3, sqrt(5) * .7) * stats::dnorm(.9, .5 * u, .5)
  }, 0, 1)$value
  den <- stats::integrate(function(u) {
    stats::dnorm(.9, (.5 + .6 * .3) * u, sqrt(.5^2 + (.6 * u)^2 * 5 * .7^2)) * 3 * u^2
  }, 0, 1)$value
  expect_equal(exp(out$log_density), num / den, tolerance = 1e-8)
})

test_that("the fixed-total inverse includes the contrast and total scales", {
  a <- .shared_total_example(prior("point", list(.5)), prior("point", list(1.5)))
  unit <- a$model$structured$units[[1]]
  plan <- .ordered_share_chart_plan(a, unit, c(0, 4, 4), c(1, 2, 1), 0, 1L,
                                    "qCMDE", mode = "fixed_total")
  # Y = 4T U = 2U, so the CDF is (y/2)^3 on [0,2].
  inv <- plan$inverse(1L, 1)
  expect_equal(exp(inv$log_jacobian), 3 / 8)
})
