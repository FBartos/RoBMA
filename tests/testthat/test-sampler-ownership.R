test_that("a location gate transports all its coefficients even outside the collapsed graph", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  RoBMA.options(sampler.joint="location")
  v <- .05^2/.9
  lambda <- 5*.25^2/v
  avg <- sqrt(v/5*(1+lambda)/lambda*log1p(lambda))
  d <- data.frame(g=factor(rep(letters[1:7],each=5)))
  d$y <- rep(c(0,avg,-avg,avg,-avg,avg,-avg),each=5)+rep(c(-.06,.04,0,-.02,.04),7)
  # A constant selection tilt leaves the analytic inclusion probability
  # at one half while exercising the non-Gaussian graph path.
  f <- RoBMA(yi=y,sei=rep(sqrt(v),35),mods=~g,data=d,measure="SMD",
    set_contrast_factor_predictors="treatment",
    prior_effect=prior("point",list(0)),prior_effect_null=NULL,
    prior_mods=prior_factor("normal",list(0,.25),contrast="treatment"),
    prior_mods_null=prior("point",list(0)),
    prior_heterogeneity=prior("point",list(0)),prior_heterogeneity_null=NULL,
    prior_bias=prior_weightfunction("one-sided",.025,wf_fixed(c(1,1))),prior_bias_null=NULL,
    chains=2,sample=1000,adapt=500,burnin=100,seed=421,silent=TRUE,convergence_checks=NULL)
  a <- f$analysis
  expect_true("RoBMA::LocationBlock" %in% names(a$fit$execution$samplers))
  for (states in split(a$events[,"g"],a$chain)) {
    expect_gt(sum(diff(states)!=0),150L)
    expect_lt(abs(mean(states)-.5),.09)
  }
})

test_that("the selection block owns continuous globals including the simplex", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  fit <- function(block) {
    RoBMA.options(sampler.blocks=block)
    bselmodel(yi=c(.12,.2,-.1,.4,.45,.01,.05,.22),sei=rep(c(.15,.16),4),measure="SMD",
      steps=c(.025,.05),sample=200,chains=1,adapt=1000,burnin=100,seed=822,
      silent=TRUE,convergence_checks=NULL)
  }
  for (policy in c("slice","slice.coarse")) {
    RoBMA.options(selection.sampler=policy)
    f <- fit(TRUE)
    owners <- f$analysis$fit$execution$samplers
    expect_true(any(vapply(owners,function(s) length(s)==3L && "coefficient1" %in% s,logical(1))))
    expect_false(any(lengths(fit(FALSE)$analysis$fit$execution$samplers)==3L))
    w <- f$analysis$draws[,paste0("omega[",1:3,"]")]
    expect_true(all(w[,1]==1 & w[,2]<=1 & w[,2]>=w[,3] & w[,3]>0))
  }
})

test_that("dormant refreshes respect the fitted gate setting", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  for (enabled in c(FALSE,TRUE)) {
    RoBMA.options(sampler.gates=enabled,sampler.blocks=FALSE,sampler.joint="off",
                  sampler.nested.weights=FALSE)
    f <- RoBMA(yi=c(.12,.2,-.1,.4,.45,.01,.05,.22),sei=rep(c(.15,.16),4),measure="SMD",
      sample=100,chains=1,adapt=500,burnin=50,seed=822,silent=TRUE,convergence_checks=NULL)
    details <- attr(selection_sampler_info(fit=f),"details")
    expect_identical(sum(details$redraws)>0,enabled)
  }
})

test_that("structured indicators support both public and graph names", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  for (key in c("mu_x_indicator","bsGate1")) {
    RoBMA.options(sampler.probabilities=key)
    f <- BMA(yi=y,sei=rep(.2,8),mods=~x,data=data.frame(y=1:8/20,x=1:8),measure="SMD",
      prior_mods=prior_regularized("ridge",.3),sample=80,chains=1,adapt=500,burnin=50,
      seed=822,silent=TRUE,convergence_checks=NULL)
    values <- attr(selection_sampler_info(fit=f),"probabilities")[[key]]
    expect_equal(dim(values),c(80L,2L))
    expect_equal(rowSums(values),rep(1,80),tolerance=1e-8)
  }
})

test_that("unchanged finite proposals cannot mask poor correction acceptance", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  RoBMA.options(sampler.joint="off",selection.coarse_min_acceptance=.9,
                selection.coarse_grid=c(mean=4,variance=.3,log_weight=.15))
  fit <- RoBMA.mv(yi=y,V=matrix(c(.04,.01,.01,.04),2),random=~1|id,
    data=data.frame(y=c(.52,-.04),id=1:2),measure="SMD",
    prior_effect=prior("point",list(.18)),prior_effect_null=NULL,
    prior_heterogeneity=prior("point",list(.12)),prior_heterogeneity_null=NULL,
    prior_bias=prior_weightfunction("one-sided",.025,wf_fixed(c(1,.15)),prior_weights=.02),
    effect_direction="positive",chains=1,sample=500,adapt=2000,burnin=0,
    seed=421,silent=TRUE,parallel=FALSE,convergence_checks=NULL)
  record <- selection_sampler_info(fit=fit)
  expect_equal(record$fallback_samplers,1L)
  expect_equal(record$sampling_proposed,0)
  expect_equal(attr(record,"details")$warm,50)
})
