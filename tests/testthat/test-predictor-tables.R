test_that("tabular moderators and scales agree with the corresponding additive formulas", {
  d <- data.frame(y=1:12/100, se=rep(c(.1,.2,.3),4), x=1:12, g=factor(rep(letters[1:3],4)))
  d$q <- sin(d$x)
  fit <- function(...) brma(yi=y, sei=se, data=d, measure="SMD", ...,
    chains=1L, sample=150L, burnin=100L, adapt=500L, seed=72L, parallel=FALSE,
    silent=TRUE, convergence_checks=NULL)
  for (coding in c("declared","R")) {
    from_formula <- fit(mods=~x+g, scale=~q, formula_parsing=coding)
    from_table <- fit(mods=d[c("x","g")], scale=cbind(q=d$q), formula_parsing=coding)
    expect_equal(from_table$analysis$design$matrix, from_formula$analysis$design$matrix)
    expect_equal(from_table$analysis$scale$matrix, from_formula$analysis$scale$matrix)
    expect_equal(as.matrix(predict(from_table)), as.matrix(predict(from_formula)))
    expect_equal(log_lik(from_table), log_lik(from_formula))
    future <- d[c(5,3),]
    expect_equal(as.matrix(predict(from_table, newdata=future)),
                 as.matrix(predict(from_formula, newdata=future)))
    expect_equal(as.matrix(predict(from_table, newdata=future, type="terms.scale")),
                 as.matrix(predict(from_formula, newdata=future, type="terms.scale")))
  }
  anonymous <- fit(mods=unname(cbind(d$x,d$q)))
  expect_identical(anonymous$analysis$design$variables,c("V1","V2"))
  expect_identical(ncol(predict(anonymous, newdata=list(V1=c(1,2), V2=c(.5,.2)))), 2L)
  expect_error(predict(anonymous, newdata=matrix(1:4,2)), class="RoBMA_input_error")
  external <- brma(yi=d$y, sei=d$se, mods=cbind(external=d$x), measure="SMD",
    chains=1L, sample=150L, burnin=100L, adapt=500L, seed=72L, parallel=FALSE,
    silent=TRUE, convergence_checks=NULL)
  panel <- prepare_plot(external, "regplot", mod="external")
  expect_equal(panel$payload$points$x,d$x)
  shared <- fit(mods=cbind(x=as.numeric(d$x)), scale=~x)
  expect_equal(prepare_plot(shared, "regplot", mod="x", pi=TRUE)$payload$points$x,d$x)
  precision <- fit(mods=cbind(sei=d$se))
  expect_equal(prepare_plot(precision, "regplot", mod="sei")$payload$points$x,d$se)
  unrelated <- fit(mods=cbind(sei=d$x))
  expect_error(prepare_plot(unrelated, "regplot", mod="sei"), "Rename", class="RoBMA_input_error")
})

test_that("table expressions bind once in data, independently across predictors", {
  d <- data.frame(y=1:12/100, se=.2, x=1:12)
  count <- 0L
  build <- function(values) {
    count <<- count + 1L
    data.frame(x=-values)
  }
  fit <- brma(yi=y, sei=se, data=d, mods=build(x), scale=~x, measure="SMD",
    standardize_continuous_predictors=FALSE, chains=1L, sample=150L,
    burnin=100L, adapt=500L, seed=73L, silent=TRUE, convergence_checks=NULL)
  expect_identical(count,1L)
  expect_equal(as.numeric(fit$analysis$design$matrix[,2]), -d$x)
  expect_equal(as.numeric(fit$analysis$scale$matrix[,2]), d$x)
  expect_error(prepare_plot(fit, "regplot", mod="x"), "Rename distinct columns", class="RoBMA_input_error")
  f <- brma(y, sei=se, mods=cbind(x,x2=x^2), scale=data.frame(x=rev(x)), data=d,
            measure="SMD", standardize_continuous_predictors=FALSE, only_priors=TRUE)
  expect_equal(as.numeric(f$analysis$design$matrix[,3]), d$x^2)
  expect_equal(as.numeric(f$analysis$scale$matrix[,2]), rev(d$x))
  expect_warning(lhs <- brma(y, sei=se, mods=y~x, data=d, measure="SMD", only_priors=TRUE),
                 class="RoBMA_predictor_response_ignored")
  expect_identical(lhs$analysis$design$variables, "x")
})

test_that("one row mask joins tabular predictors to known covariance and count rows", {
  d <- data.frame(y=1:12/100, se=.2, study=rep(letters[1:4],each=3), id=1:12,
                  ai=rep(1:3,4), ci=rep(3:1,4), n=10L, unused=NA_real_)
  V <- diag(seq_len(12)/100) + .002
  mods <- cbind(u=replace(d$id,c(1,5),NA))
  scales <- data.frame(v=replace(sin(d$id),7,NA))
  rows <- setdiff(3:11,c(5,7))
  expect_warning(m <- brma.mv(y, V=V, mods=mods, scale=list(study=scales, id=~1), subset=3:11,
    random=list(study=~1|study, id=~1|id), data=d, measure="SMD", standardize_continuous_predictors=FALSE,
    chains=1L, sample=150L, burnin=100L, adapt=500L, seed=74L, silent=TRUE, convergence_checks=NULL),
    class="RoBMA_missing_rows")
  expect_equal(m$analysis$V, V[rows,rows])
  expect_equal(as.numeric(m$analysis$design$matrix[,2]), rows)
  draws <- as.matrix(as_draws_matrix(m))
  v <- as.numeric(draws[,"log_tau_study_v"])
  intercept <- as.numeric(draws[,"log_tau_study_intercept"])
  sd <- exp(intercept + outer(v,scales$v[rows]))
  expect_lt(max(abs(as.matrix(predict(m, type="terms.scale")$study)-sd)),1e-5)
  future <- data.frame(u=1:2,v=c(-.25,.25))
  sd_new <- exp(intercept + outer(v,future$v))
  expect_lt(max(abs(as.matrix(predict(m, type="terms.scale", newdata=future)$study)-sd_new)),1e-5)
  expect_warning(g <- brma.glmm(ai=ai,ci=ci,n1i=n,n2i=n,mods=mods,scale=scales,data=d,
    subset=3:11, measure="OR", chains=1L, sample=150L, burnin=100L, adapt=500L, seed=75L,
    silent=TRUE, convergence_checks=NULL), class="RoBMA_missing_rows")
  expect_equal(g$analysis$counts$x1,d$ai[rows])
  expect_equal(g$analysis$counts$x2,d$ci[rows])
  expect_equal(as.numeric(g$analysis$design$matrix[,2]), as.numeric(scale(rows)))
  expect_equal(as.numeric(g$analysis$scale$matrix[,2]), as.numeric(scale(scales$v[rows])))
  expect_identical(ncol(predict(g,newdata=future)),2L)
})

test_that("ambiguous or malformed predictor sources produce classed failures", {
  d <- data.frame(y=1:12/100, se=.2, x=1:12, study=rep(1:4,each=3))
  inspect <- function(...) brma(y, sei=se, data=d, measure="SMD", only_priors=TRUE, ...)
  expect_error(inspect(mods=d$x), class="RoBMA_input_error")
  expect_error(inspect(scale=d$x), class="RoBMA_input_error")
  expect_error(inspect(mods=bad_name_here), class="RoBMA_input_error")
  expect_error(brma(y,sei=se,mods=x,data=d,measure="SMD",only_priors=TRUE), class="RoBMA_input_error")
  expect_error(brma(y,sei=se,scale=x,data=d,measure="SMD",only_priors=TRUE), class="RoBMA_input_error")
  expect_error(inspect(mods=cbind(x=d$x,x=d$x^2)), class="RoBMA_input_error")
  expect_error(inspect(mods=matrix(1:5,5)), class="RoBMA_input_error")
  expect_error(inspect(scale=data.frame(z=1:5)), class="RoBMA_input_error")
  expect_error(inspect(mods=data.frame(z=I(matrix(1:24,12)))), class="RoBMA_input_error")
  expect_error(brma.mv(y,V=diag(.04,12),data=d,random=~1|study,mods=data.frame(study=1:12),
                       measure="SMD",only_priors=TRUE), class="RoBMA_input_error")
})

test_that("a flat data inspection flags distinct predictor values under one name", {
  d <- data.frame(y = 1:8 / 10, se = .2, x = 1:8)
  m <- data.frame(x = d$x)
  s <- data.frame(x = rev(d$x))
  inspect <- function(scale) brma(y, sei = se, data = d, mods = m, scale = scale,
                                  subset = x > 2, measure = "SMD", only_data = TRUE)
  expect_silent(same <- inspect(m))
  expect_null(attr(same, "predictor_inputs"))
  expect_warning(view <- inspect(s), class = "RoBMA_predictor_name_conflict")
  roles <- attr(view, "predictor_inputs")
  expect_equal(view$x, m$x[3:8])
  expect_equal(roles$mods$x, m$x[3:8])
  expect_equal(roles$scale[[1L]]$x, s$x[3:8])
  expect_warning(precision <- brma(y, sei = se, data = d, mods = data.frame(sei = x),
                                   measure = "SMD", only_data = TRUE),
                 class = "RoBMA_predictor_name_conflict")
  expect_equal(precision$sei, d$se)
  expect_equal(attr(precision, "predictor_inputs")$mods$sei, d$x)
})
