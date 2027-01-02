test_that("a single retained-row plan aligns outcomes, moderators, covariance and labels", {
  d <- data.frame(y=c(.2,.3,.4,.5,.6), x=c(1,2,NA,4,5), id=1:5,
                  slab=letters[1:5], unused=NA_real_)
  V <- diag((1:5)/20) + .01
  expect_warning(rows <- brma.mv(yi=y, V=V, mods=~x, random=~1|id, data=d, slab=slab,
    subset=c(5,3,1,1,2), measure="SMD", only_data=TRUE), class="RoBMA_missing_rows")
  retained <- c(1L,2L,5L)
  expect_equal(rows$yi, d$y[retained])
  expect_equal(rows$x, d$x[retained])
  expect_identical(rows$slab, d$slab[retained])
  expect_equal(attr(rows,"V"), V[retained,retained])
  expect_warning(bin <- brma.glmm(ai=c(1,2,3,NA,5), ci=1:5, n1i=rep(10,5), n2i=rep(20,5),
    mods=~x, data=d, only_data=TRUE), class="RoBMA_missing_rows")
  expect_equal(bin$x1, as.numeric(retained))
  expect_equal(bin$slab, paste("Study",1:3))
  expect_warning(poisson <- brma.glmm(x1i=1:5,x2i=5:1,t1i=c(1,NA,2,3,4),t2i=1:5,
    measure="IRR", only_data=TRUE),class="RoBMA_missing_rows")
  expect_equal(poisson$x2, c(5,3,2,1))
  expect_error(brma(y,sei=rep(.2,5),data=d,subset=c(3,0),only_data=TRUE),class="RoBMA_input_error")
})

test_that("sampling uncertainty is evaluated on retained observations in public units", {
  y <- c(.1,.2,1200)
  a <- brma(y,vi=c(.04,NA,.04),sei=c(NA,.3,.1),ni=c(NA,10,20),mods=NULL,
            subset=1:2,weights=rep(1,3),measure="SMD",only_priors=TRUE)$analysis
  expect_equal(a$se,c(.2,.3))
  expect_null(a$weights)
  expect_error(brma(y,vi=c(.04,.04,.04),sei=c(.1,.2,.2),subset=1:2,only_data=TRUE),
               "inconsistent",class="RoBMA_input_error")
  e <- tryCatch(brma(y,sei=rep(.1,3),subset=2:3,measure="SMD",only_data=TRUE),error=identity)
  expect_s3_class(e,"RoBMA_data_outside_numerical_domain")
  expect_equal(e$row,3)
  expect_equal(e$quantity,"yi")
  expect_error(brma(y,sei=c(.1,1e-7,.1),measure="GEN",only_data=TRUE),
               class="RoBMA_data_outside_numerical_domain")
  expect_equal(brma.mv(y,sei=rep(.1,3),subset=NULL,only_data=TRUE)$yi,y)
})

test_that("structured distances survive subsetting and shared empty levels fail", {
  d <- data.frame(y=1:6/10, visit=factor(rep(letters[1:3],2)), study=rep(1:2,each=3))
  x <- brma.mv(y,V=diag(.1,6),random=~ar1(visit|study),data=d,subset=visit!="b",only_data=TRUE)
  expect_identical(levels(x$visit),letters[1:3])
  expect_error(brma.mv(y,V=diag(.1,6),random=~ar1(visit|study),mods=~visit,data=d,
                       subset=visit!="b",only_data=TRUE),class="RoBMA_structured_index_level_removed")
})

test_that("single-index and observed-cell random designs have separate retention rules", {
  d <- data.frame(y=1:12/100, arm=factor(rep(c("a","b"),6)), time=rep(1:3,4),
                  study=rep(1:2,each=6), id=1:12)
  inspect <- function(random, ...) brma.mv(yi=y, V=diag(.04,12), data=d, random=random,
    measure="SMD", only_priors=TRUE, ...)$analysis
  for (form in list(~cs(arm+time|study), ~hcs(arm+time|study))) {
    a <- inspect(form)
    expect_equal(ncol(a$mv$structure$Z), 6L)
    expect_equal(rowSums(a$mv$structure$Z), rep(1,12))
    expect_equal(a$mv$structure$labels, paste0("arm:time[",c("a.1","a.2","a.3","b.1","b.2","b.3"),"]"))
  }
  expect_identical(names(inspect(~random(1|study/id,name="spatial"))$mv$blocks),
                   c("spatial_id_study","spatial_study"))
  expect_identical(inspect(~re(time|study,covariance="ar1",hom=FALSE))$mv$structure$type,"har")
  expect_error(inspect(~ar1(time+arm|study)),class="RoBMA_input_error")
  expect_error(inspect(~cs(arm+time|study), prior_informed_field="medicine", prior_unit_information_sd=.9),
               class="RoBMA_input_error")
})

test_that("a nonzero scale null is retained in the predictor", {
  d <- data.frame(y=seq(-.2,.3,length.out=12),x=1:12)
  f <- BMA(yi=y,sei=rep(.2,12),scale=~x,data=d,measure="SMD",
    prior_heterogeneity_null=prior("point",list(.2)), chains=2,sample=300,
    burnin=100,adapt=500,seed=12,silent=TRUE,convergence_checks=NULL)
  a <- f$analysis
  off <- !a$events[,"tau"]
  expect_true(any(off) && any(!off))
  expect_true(all(a$draws[off,"tau"]==.2))
})

test_that("a random-only factor takes its coding from the declared block", {
  d <- data.frame(y=1:12/100, arm=factor(rep(letters[1:3],4)), study=rep(1:4,each=3))
  build <- function(...) brma.mv(y,V=diag(.04,12),data=d,measure="SMD",random=~1+arm|study,
    set_contrast_factor_predictors="independent", only_priors=TRUE, ...)$analysis$mv$structure
  # as in a location formula, in which independent levels are added to the intercept
  expect_identical(build()$labels,c("intercept","arm[a]","arm[b]","arm[c]"))
  full <- build(prior_heterogeneity=prior_random(study=random_block(contrasts=c(arm="treatment"))))
  expect_identical(full$labels,c("intercept","arm[b]","arm[c]"))
})

test_that("legacy repeated intervals and outcome funnels preserve the requested data", {
  d <- data.frame(y=1:8/20, g=rep(1:4,each=2))
  f <- brma(y,sei=rep(.25,8),measure="SMD",data=d,cluster=g,sample=120,adapt=500,burnin=100,
            chains=1,seed=82,convergence_checks=NULL,silent=TRUE)
  h <- as.data.frame(summary_heterogeneity(f,probs=c(.1,.1)))
  expect_identical(ncol(h),6L)
  expect_equal(h[[5L]],h[[6L]])
  expect_warning(p <- prepare_plot(f,"funnel",unit="cluster"),class="RoBMA_funnel_unit")
  expect_equal(p$payload,prepare_plot(f,"funnel")$payload)
})
