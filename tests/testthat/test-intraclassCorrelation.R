options <- analysisOptions("intraclassCorrelation")
# ==== Ensure results are unchanged on JASP debug data ====

# Set options
options$ciLevel <- 0.95
options$variables <- c("contcor1", "contcor2", "contNormal")
dataset <- "test.csv"

test_that("Intraclass Correlation 1 table results are unchanged", {
  options$iccType <- "icc1"
  options$averagedRating <- FALSE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]]
  jaspTools::expect_snapshot_table(table, "intraclass-correlation-1-table-results-are-unchanged")
})

test_that("Intraclass Correlation 2 table results are unchanged", {
  options$iccType <- "icc2"
  options$averagedRating <- FALSE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]]
  jaspTools::expect_snapshot_table(table, "intraclass-correlation-2-table-results-are-unchanged")
})

test_that("Intraclass Correlation 3 table results are unchanged", {
  options$iccType <- "icc3"
  options$averagedRating <- FALSE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]]
  jaspTools::expect_snapshot_table(table, "intraclass-correlation-3-table-results-are-unchanged")
})

test_that("Intraclass Correlation 1k table results are unchanged", {
  options$iccType <- "icc1"
  options$averagedRating <- TRUE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]]
  jaspTools::expect_snapshot_table(table, "intraclass-correlation-1k-table-results-are-unchanged")
})

test_that("Intraclass Correlation 2k table results are unchanged", {
  options$iccType <- "icc2"
  options$averagedRating <- TRUE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]]
  jaspTools::expect_snapshot_table(table, "intraclass-correlation-2k-table-results-are-unchanged")
})

test_that("Intraclass Correlation 3k table results are unchanged", {
  options$iccType <- "icc3"
  options$averagedRating <- TRUE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]]
  jaspTools::expect_snapshot_table(table, "intraclass-correlation-3k-table-results-are-unchanged")
})

# ==== Replicate Shrout & Fleiss ====

# Dataset from Shrout & Fleiss (1979)
sf_data <- matrix(c(
  9,    2,   5,    8,
  6,    1,   3,    2,
  8,    4,   6,    8,
  7,    1,   2,    6,
  10,   5,   6,    9,
  6,   2,   4,    7
), ncol = 4, byrow = TRUE)
dataset <- as.data.frame(sf_data)

# Set options
options$ciLevel <- 0.95
options$variables <- paste0("V", 1:4)

test_that("ICC coefficients match the ones published in Shrout & Fleiss (1979)", {
  # ICC coefficients from the paper
  sf_coefs <- c(
    icc1 = .17,
    icc2 = .29,
    icc3 = .71,
    icc1k = .44,
    icc2k = .62,
    icc3k = .91
  )

  jasp_coefs <- c()
  for (icc_type in names(sf_coefs)) {
    # Remove the k if it is part of icc_type
    options$iccType <- substring(icc_type, 0, 4)
    options$averagedRating <- substring(icc_type, 5) == "k"

    results <- runAnalysis("intraclassCorrelation", dataset, options)
    jasp_coefs[icc_type] <- results[["results"]][["table"]][["data"]][[1]]$ICC
  }

  # Tolerance is set to just above the rounding difference
  # because R would round 0.715 to 0.71 instead of 0.72
  expect_equal(sf_coefs, jasp_coefs, tolerance = .0051)
})

