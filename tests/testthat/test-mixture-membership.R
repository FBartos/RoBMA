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

test_that("a component choice remains observable without a null gate", {
  f <- BMA(yi=c(.1,-.05,.2,.3),sei=rep(.25,4),measure="SMD",
    prior_heterogeneity=prior("point",list(0)), prior_heterogeneity_null=NULL,
    prior_effect=list(prior("normal",list(0,.35)),prior("point",list(.2))),
    prior_effect_null=NULL, sample=300L, adapt=500L, burnin=100L, chains=2L, seed=82L,
    convergence_checks=NULL, silent=TRUE)
  m <- as.matrix(as_draws_matrix(f))
  id <- m[,"mu_indicator"]
  expect_true(all(m[id==2,"mu"]==.2))
  movement <- attr(selection_sampler_info(fit=f),"movement")
  expect_equal(movement$draws, as.integer(table(id,f$analysis$chain)))
  expect_false(any(movement$constant))
  expect_equal(movement$switches[1],sum(diff(id[1:300])!=0))
  # A declared state absent in the sampled chain must still be listed.
  a <- as.list.environment(f$analysis,all.names=TRUE)
  a$fit <- as.list.environment(a$fit,all.names=TRUE)
  a$fit$choices$mu_intercept$on[1:300] <- 2L
  report <- .indicator_movement(a)
  expect_equal(report$draws[1:2],c(0L,300L))
  expect_true(all(report$constant[1:2]))
})
