library(testthat)
library(SmCCNet)

test_that("fastAutoSmCCNet fails fast with clear error on X/Y row mismatch", {
  set.seed(123)
  n_features <- 50
  n_samples <- 10
  data1 <- matrix(runif(n_features * n_samples, min = 0, max = 200),
                  nrow = n_features, ncol = n_samples)
  data2 <- matrix(runif(n_features * n_samples, min = 0, max = 20),
                  nrow = n_features, ncol = n_samples)
  X <- list(data1, data2)
  Y <- matrix(rnorm(n_samples), nrow = n_samples, ncol = 1)

  expect_error(
    fastAutoSmCCNet(
      X = X,
      Y = Y,
      preprocess = TRUE,
      Kfold = 4,
      subSampNum = 2,
      DataType = c("rna", "protein"),
      saving_dir = tempdir(),
      summarization = "PCA"
    ),
    "Number of rows \\(subjects\\) in X \\(50\\) must match the number of observations in Y \\(10\\)"
  )
})

test_that("fastAutoSmCCNet validates matching subject counts across X and covariates", {
  x1 <- matrix(rnorm(20 * 10), nrow = 20, ncol = 10)
  x2 <- matrix(rnorm(15 * 10), nrow = 15, ncol = 10)
  y <- rnorm(20)

  expect_error(
    fastAutoSmCCNet(
      X = list(x1, x2),
      Y = y,
      Kfold = 2,
      subSampNum = 2,
      DataType = c("rna", "protein"),
      saving_dir = tempdir()
    ),
    "same non-zero number of rows"
  )

  covar <- data.frame(age = rnorm(12))
  expect_error(
    fastAutoSmCCNet(
      X = list(x1),
      Y = y,
      AdjustedCovar = covar,
      preprocess = TRUE,
      Kfold = 2,
      subSampNum = 2,
      DataType = c("rna"),
      saving_dir = tempdir()
    ),
    "AdjustedCovar \\(12\\) must match the number of rows \\(subjects\\) in X \\(20\\)"
  )
})
