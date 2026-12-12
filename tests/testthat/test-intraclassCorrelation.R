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
  table <- results[["results"]][["table"]][["data"]]
  jaspTools::expect_equal_tables(
    table,
    list(0.27073667055252, 0.146823952706178, "ICC1,1", 0.400742182294983)
  )
})

test_that("Intraclass Correlation 2 table results are unchanged", {
  options$iccType <- "icc2"
  options$averagedRating <- FALSE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]][["data"]]
  jaspTools::expect_equal_tables(
    table,
    list(0.273772717560708, 0.150927677929081, "ICC2,1", 0.402827567320664)
  )
})

test_that("Intraclass Correlation 3 table results are unchanged", {
  options$iccType <- "icc3"
  options$averagedRating <- FALSE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]][["data"]]
  jaspTools::expect_equal_tables(
    table,
    list(0.277235249748641, 0.152965516172874, "ICC3,1", 0.407143992802804)
  )
})

test_that("Intraclass Correlation 1k table results are unchanged", {
  options$iccType <- "icc1"
  options$averagedRating <- TRUE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]][["data"]]
  jaspTools::expect_equal_tables(
    table,
    list(0.526905000559601, 0.340488208789802, "ICC1,k", 0.667353306260078)
  )
})

test_that("Intraclass Correlation 2k table results are unchanged", {
  options$iccType <- "icc2"
  options$averagedRating <- TRUE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]][["data"]]
  jaspTools::expect_equal_tables(
    table,
    list(0.530723127116256, 0.347798264799376, "ICC2,k", 0.669276584867931)
  )
})

test_that("Intraclass Correlation 3k table results are unchanged", {
  options$iccType <- "icc3"
  options$averagedRating <- TRUE

  results <- runAnalysis("intraclassCorrelation", dataset, options)
  table <- results[["results"]][["table"]][["data"]]
  jaspTools::expect_equal_tables(
    table,
    list(0.535041192171159, 0.351394167955669, "ICC3,k", 0.673229381497943)
  )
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

runICCTable <- function(ratings, type, averaged = FALSE) {
  opts <- jaspTools::analysisOptions("intraclassCorrelation")
  opts[["variables"]] <- names(ratings)
  opts[["iccType"]] <- type
  opts[["averagedRating"]] <- averaged
  result <- jaspTools::runAnalysis("intraclassCorrelation", ratings, opts, view = FALSE)
  result[["results"]][["table"]]
}

test_that("Unrated subjects do not alter the ICC or its interval", {
  ratings <- as.data.frame(sf_data)
  ratings[1, 4] <- NA_real_
  unrated <- ratings[rep(NA_integer_, 3), ]

  withoutUnrated <- runICCTable(ratings, "icc3")
  withUnrated <- runICCTable(rbind(ratings, unrated), "icc3")
  expect_equal(withUnrated[["data"]], withoutUnrated[["data"]])
  expect_match(withUnrated[["footnotes"]][[1]][["text"]], "^6 subjects")
})

test_that("ICC(1) uses the within-subject ratings regardless of their columns", {
  ratings <- as.data.frame(sf_data)
  ratings[1, 4] <- NA_real_
  ratings[2, 2] <- NA_real_
  ratings[4, 3:4] <- NA_real_
  rearranged <- ratings
  rearranged[c(1, 3, 5), ] <- ratings[c(1, 3, 5), 4:1]

  long <- data.frame(subject = factor(rep(seq_len(nrow(ratings)), ncol(ratings))),
                     rating = unlist(ratings, use.names = FALSE))
  anovaTable <- stats::anova(stats::aov(rating ~ subject, data = long))
  observed <- rowSums(!is.na(ratings))
  effective <- (sum(observed) - sum(observed^2) / sum(observed)) / (nrow(ratings) - 1L)
  withinVariance <- anovaTable[["Mean Sq"]][2]
  betweenVariance <- (anovaTable[["Mean Sq"]][1] - withinVariance) / effective

  for (averaged in c(FALSE, TRUE)) {
    original <- runICCTable(ratings, "icc1", averaged)
    permuted <- runICCTable(rearranged, "icc1", averaged)
    expect_equal(original[["data"]], permuted[["data"]])
    expected <- betweenVariance / (betweenVariance + withinVariance / if (averaged) effective else 1)
    expect_equal(original[["data"]][[1]][["ICC"]], expected)
    expect_true(any(grepl("approximate", vapply(original[["footnotes"]], function(note) note[["text"]], ""))))
  }
})

test_that("A single rating per subject yields a clear message", {
  ratings <- data.frame(rater1 = c(5, 4, 8, NA, NA, NA), rater2 = c(NA, NA, NA, 3, 6, 9))
  table <- runICCTable(ratings, "icc2")
  expect_equal(table[["status"]], "error")
  expect_match(table[["error"]][["errorMessage"]], "requires repeated ratings")
  expect_length(table[["data"]], 0)
})

