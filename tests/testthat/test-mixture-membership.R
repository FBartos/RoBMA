test_that("individual mixture labels and analytic evidence use the same normalized components", {
  point <- function(x) prior("point",list(x))
  y <- c(.1,-.05,.2,.3)
  f <- BMA(yi=y,sei=rep(.25,4),measure="SMD",prior_heterogeneity=point(0),
    prior_heterogeneity_null=NULL,
    prior_effect=list(prior("normal",list(0,.35)),point(.2)),sample=2500L,
    adapt=500L,burnin=200L,chains=2L,seed=82L,convergence_checks=NULL,silent=TRUE)
  scores <- vapply(1:3,function(i) {
    V <- diag(.25^2,4) + c(0,.35,0)[i]^2
    z <- y - c(0,0,.2)[i]
    exp(-.5 * (length(y)*log(2*pi) + as.numeric(determinant(V,logarithm=TRUE)$modulus) +
                 sum(z*solve(V,z))))
  },0)
  expect_equal(logml(f),log(mean(scores)),tolerance=1e-8)
  m <- as.matrix(as_draws_matrix(f))
  id <- m[,"mu_indicator"]
  expect_lt(max(abs(tabulate(id,3)/length(id) - scores/sum(scores))), .05)
  expect_true(all(m[id==1,"mu"]==0 & is.finite(m[id==1,"mu"])))
  expect_true(all(m[id==3,"mu"]==.2))
  axis <- .model_axes(f$analysis)$intercept
  expect_equal(axis$prior,rep(1/3,3))
  expect_equal(axis$null,c(TRUE,FALSE,FALSE))
  h <- hypothesis(f,"mu > 0",include_probabilities=TRUE)
  expect_equal(h$prior_prob_alt,.75)
  expect_equal(h$posterior_prob_alt,mean(m[id!=1,"mu"]>0))
})
