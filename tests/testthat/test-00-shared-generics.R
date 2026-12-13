test_that("RoBMA methods dispatch through the BayesTools generics", {

  methods <- c(
    add_loo = "brma", add_marglik = "brma", add_waic = "brma", dffits = "brma",
    interpret = "brma", log_lik = "brma", marginal_means = "brma",
    plot_diagnostic = "brma", plot_models = "RoBMA", summary_models = "RoBMA"
  )
  for (name in names(methods)) {
    generic <- getExportedValue("RoBMA", name)
    expect_identical(generic, getExportedValue("BayesTools", name), info = name)
    first <- switch(name, dffits = "model", plot_diagnostic = , plot_models = "x", "object")
    expect_identical(names(formals(generic)), c(first, "..."), info = name)
    registered <- utils::getS3method(name, methods[[name]], envir = asNamespace("BayesTools"))
    expected <- get(paste(name, methods[[name]], sep = "."), envir = asNamespace("RoBMA"),
                    inherits = FALSE)
    expect_identical(registered, expected, info = name)
  }
})

test_that("shared model generics preserve the RoBMA default refusals", {

  expect_error(BayesTools::plot_models(NULL), "requires a fitted model-averaged RoBMA object")
  expect_error(BayesTools::interpret(NULL), "available only for fitted brma objects")
  expect_error(BayesTools::summary_models(NULL), "available only for RoBMA objects")
})
