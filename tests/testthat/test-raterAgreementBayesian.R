# ==== Bayesian Cohen's kappa and Fleiss' kappa, pairwise, with observed/chance agreement and posterior plots ====

options <- analysisOptions("raterAgreementBayesian")
options$variables <- c("V1", "V2", "V3")
options$cohensKappa <- TRUE
options$fleissKappa <- TRUE
options$observedAndChanceAgreement <- TRUE
options$posteriorPlot <- TRUE
options$setSeed <- TRUE
set.seed(1)
results <- runAnalysis("raterAgreementBayesian", testthat::test_path("binaryTestDt.csv"), options)

test_that("Bayesian Cohen's kappa table results match", {
  table <- results[["results"]][["cohensKappa"]]
  jaspTools::expect_snapshot_table(table, "bayesian-cohen-s-kappa")
})

test_that("Bayesian Fleiss' kappa table results match", {
  table <- results[["results"]][["fleissKappa"]]
  jaspTools::expect_snapshot_table(table, "bayesian-fleiss-kappa")
})

test_that("Bayesian Cohen's kappa posterior plot matches", {
  plotName <- results[["results"]][["cohensKappaPosteriorPlots"]][["collection"]][["cohensKappaPosteriorPlots_pair1"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "cohens-kappa-posterior-v1-v2")
})

test_that("Bayesian Fleiss' kappa posterior plot matches", {
  plotName <- results[["results"]][["fleissKappaPosteriorPlots"]][["collection"]][["fleissKappaPosteriorPlots_pair1"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "fleiss-kappa-posterior-v1-v2")
})

# with a negligible prior the posterior mean is close to the classical estimates:
# Cohen's kappa (psych) and, for two raters, Fleiss' kappa (irr)
test_that("Posterior means are close to the classical kappas", {
  ratings   <- read.csv(testthat::test_path("binaryTestDt.csv"))[, c("V1", "V2")]
  cohen     <- psych::cohen.kappa(ratings)$kappa
  fleiss    <- irr::kappam.fleiss(ratings)$value
  cohenRow  <- results[["results"]][["cohensKappa"]][["data"]][[1]]
  fleissRow <- results[["results"]][["fleissKappa"]][["data"]][[1]]
  expect_equal(cohenRow[["mean"]], cohen, tolerance = 0.01)
  expect_equal(fleissRow[["mean"]], fleiss, tolerance = 0.01)
})


# ==== Weighted Cohen's kappa: declared level order is used, not alphabetical label order ====
test_that("Bayesian weighted Cohen's kappa respects ordered factor levels", {
  lv <- c("low", "medium", "high") # alphabetical order would be high < low < medium
  df <- data.frame(
    r1 = factor(c("low", "medium", "high", "low", "medium", "high", "low", "high"), levels = lv, ordered = TRUE),
    r2 = factor(c("low", "high", "medium", "low", "medium", "high", "medium", "high"), levels = lv, ordered = TRUE)
  )
  options <- analysisOptions("raterAgreementBayesian")
  options$variables       <- c("r1", "r2")
  options$variables.types <- c("ordinal", "ordinal")
  options$cohensKappa     <- TRUE
  options$cohensKappaType <- "weighted"
  options$weightType      <- "quadratic"
  options$setSeed         <- TRUE
  set.seed(1)
  results <- runAnalysis("raterAgreementBayesian", df, options)
  snapshotTableNode <- results[["results"]][["cohensKappa"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "bayesian-weighted-cohen-s-kappa-respects-ordered-factor-levels")
})

test_that("Bayesian weighted Cohen's kappa requires ordinal variables", {
  options <- analysisOptions("raterAgreementBayesian")
  options$variables       <- c("V1", "V2")
  options$variables.types <- c("nominal", "nominal")
  options$cohensKappa     <- TRUE
  options$cohensKappaType <- "weighted"
  results <- runAnalysis("raterAgreementBayesian", testthat::test_path("binaryTestDt.csv"), options)
  expect_identical(results[["results"]][["cohensKappa"]][["error"]][["errorMessage"]],
                   "Weighted Cohen's kappa requires ordinal variables. Remove nominal variables or change their type.")
})


# ==== Missing values: every pair uses its own complete cases and reports its n ====
test_that("Bayesian Cohen's kappa uses pairwise complete cases", {
  df <- data.frame(r1 = c("a", "b", "a", "b", "a", NA, "b", "a"),
                   r2 = c("a", "b", "b", "b", NA, "a", "b", "a"),
                   r3 = c("a", "a", "a", "b", "a", "b", NA, "a"))
  options <- analysisOptions("raterAgreementBayesian")
  options$variables   <- c("r1", "r2", "r3")
  options$cohensKappa <- TRUE
  options$ci          <- FALSE
  options$setSeed     <- TRUE
  set.seed(1)
  results <- runAnalysis("raterAgreementBayesian", df, options)
  table <- results[["results"]][["cohensKappa"]]
  jaspTools::expect_snapshot_table(table, "bayesian-cohen-s-kappa-uses-pairwise-complete-cases")
})

test_that("Bayesian Cohen's kappa errors cleanly when rater pairs have no overlap", {
  df <- data.frame(r1 = c("a", "b", "a", NA, NA, NA), r2 = c(NA, NA, NA, "a", "b", "a"))
  options <- analysisOptions("raterAgreementBayesian")
  options$variables   <- c("r1", "r2")
  options$cohensKappa <- TRUE
  results <- runAnalysis("raterAgreementBayesian", df, options)
  expect_identical(results[["results"]][["cohensKappa"]][["error"]][["errorMessage"]],
                   "Cohen's kappa could not be computed for any rater pair: fewer than 3 jointly rated subjects/items.")
})


# ==== A pair whose ratings do not vary is skipped with a footnote; the seed is set per pair ====
test_that("Bayesian Fleiss' kappa skips pairs whose ratings do not vary", {
  df <- data.frame(r1 = c("a", "b", "a", "b", "a"),
                   r2 = c("a", "a", "a", "a", "a"),
                   r3 = c("a", "a", "a", "a", "a"))
  options <- analysisOptions("raterAgreementBayesian")
  options$variables   <- c("r1", "r2", "r3")
  options$fleissKappa <- TRUE
  options$setSeed     <- TRUE
  set.seed(1)
  results <- runAnalysis("raterAgreementBayesian", df, options)
  snapshotTableNode <- results[["results"]][["fleissKappa"]]
  table <- snapshotTableNode[["data"]]
  # r2 and r3 are identical, so with the seed set per pair r1 - r2 and r1 - r3 have identical posteriors
  jaspTools::expect_snapshot_table(snapshotTableNode, "bayesian-fleiss-kappa-skips-pairs-whose-ratings-do-not-vary")
  footnotes <- vapply(results[["results"]][["fleissKappa"]][["footnotes"]], `[[`, character(1L), "text")
  expect_true("Some rater pairs could not be computed: r2 - r3 (the ratings do not vary)." %in% footnotes)
})


# ==== Raters in rows give the same posteriors as raters in columns ====
test_that("Raters in rows match raters in columns", {
  ratings <- read.csv(testthat::test_path("binaryTestDt.csv"))[, c("V1", "V2", "V3")]
  colMode <- as.data.frame(lapply(ratings, factor, levels = c(0, 1)))
  rowMode <- as.data.frame(t(ratings))
  rowMode[] <- lapply(rowMode, factor, levels = c(0, 1))

  options <- analysisOptions("raterAgreementBayesian")
  options$cohensKappa <- TRUE
  options$setSeed     <- TRUE

  options$variables <- colnames(colMode)
  resultsColumns    <- runAnalysis("raterAgreementBayesian", colMode, options)
  options$variables     <- colnames(rowMode)
  options$dataStructure <- "ratersInRows"
  resultsRows           <- runAnalysis("raterAgreementBayesian", rowMode, options)

  estimates <- function(results) lapply(results[["results"]][["cohensKappa"]][["data"]], function(row) unlist(row[c("mean", "lower", "upper")]))
  expect_equal(estimates(resultsRows), estimates(resultsColumns))
})

test_that("An unpaired rater does not disrupt weighted kappa or shared ordinal distances", {
  ratings <- data.frame(
    A = c(rep(c(1, 2, 4, 4, 2, 1), 10), rep(NA_real_, 12)),
    B = c(rep(c(1, 4, 4, 2, 2, 2), 10), rep(NA_real_, 12)),
    Bridge = c(rep(c(1, 3, 4, 4, 2, 1), 10), rep(NA_real_, 12)),
    Isolated = c(rep(NA_real_, 60), rep(c(5, 6), 6))
  )
  opts <- analysisOptions("raterAgreementBayesian")
  opts$cohensKappa <- TRUE
  opts$cohensKappaType <- "weighted"
  opts$weightType <- "quadratic"
  opts$setSeed <- TRUE
  opts$seed <- 42
  opts$samples <- 1000
  fit <- function(data, orientation) {
    opts$variables <- names(data)
    opts$variables.types <- rep("ordinal", ncol(data))
    opts$dataStructure <- orientation
    result <- runAnalysis("raterAgreementBayesian", data, opts, view = FALSE)
    expect_identical(result[["status"]], "complete")
    result[["results"]][["cohensKappa"]]
  }
  baseline <- fit(ratings[, 1:3], "ratersInColumns")
  withIsolated <- fit(ratings, "ratersInColumns")
  expect_length(withIsolated[["data"]], 6L)
  expect_equal(withIsolated[["data"]][c(1, 2, 4)], baseline[["data"]])
  expect_true(all(vapply(withIsolated[["data"]][c(3, 5, 6)], function(row) row[["n"]] == 0L, logical(1L))))

  inRows <- fit(as.data.frame(t(ratings)), "ratersInRows")
  extract <- function(table) lapply(table[["data"]], function(row) row[c("mean", "lower", "upper", "n")])
  expect_equal(extract(inRows), extract(withIsolated))

  ratings$Separate <- c(rep(NA_real_, 60), rep(c(5, 6, 6, 5), 3))
  twoPanels <- fit(ratings, "ratersInColumns")
  expect_equal(twoPanels[["data"]][c(1, 2, 5)], baseline[["data"]])
  expect_true(is.finite(twoPanels[["data"]][[10]][["mean"]]))

  ratings$Isolated[ratings$Isolated == 5] <- 1
  ratings$Isolated[ratings$Isolated == 6] <- 5
  ratings$Separate[ratings$Separate == 5] <- 1
  ratings$Separate[ratings$Separate == 6] <- 5
  sharedEndpoint <- fit(ratings, "ratersInColumns")
  expect_equal(sharedEndpoint[["data"]][c(1, 2, 5)], baseline[["data"]])
  expect_true(is.finite(sharedEndpoint[["data"]][[10]][["mean"]]))
})

test_that("Unrelated raters do not remove shared category levels from separated panels", {
  ratings <- data.frame(
    A = c(rep(c(1, 2, 4, 5), 10), rep(NA_real_, 48)),
    B = c(rep(c(1, 4, 5, 5), 10), rep(NA_real_, 48)),
    C = c(rep(NA_real_, 40), rep(c(2, 3, 4, 2), 10), rep(NA_real_, 8)),
    D = c(rep(NA_real_, 40), rep(c(2, 4, 4, 3), 10), rep(NA_real_, 8)),
    Isolated = c(rep(NA_real_, 80), rep(c(6, 7), 4))
  )
  opts <- analysisOptions("raterAgreementBayesian")
  opts$cohensKappa <- TRUE
  opts$cohensKappaType <- "weighted"
  opts$setSeed <- TRUE
  opts$samples <- 1000
  fit <- function(data) {
    opts$variables <- names(data)
    opts$variables.types <- rep("ordinal", ncol(data))
    result <- runAnalysis("raterAgreementBayesian", data, opts, view = FALSE)
    expect_identical(result[["status"]], "complete")
    result[["results"]][["cohensKappa"]][["data"]]
  }
  pair <- function(rows, label) {
    index <- which(vapply(rows, `[[`, character(1L), "ratings") == label)
    expect_length(index, 1L)
    rows[[index[1L]]]
  }
  expected <- fit(ratings[, 1:4])
  actual <- fit(ratings)
  expect_equal(pair(actual, "A - B"), pair(expected, "A - B"))
  expect_equal(pair(actual, "C - D"), pair(expected, "C - D"))

  ratings$Partner <- c(rep(NA_real_, 80), rep(c(6, 7, 7, 6), 2))
  withThirdPanel <- fit(ratings)
  expect_equal(pair(withThirdPanel, "A - B"), pair(expected, "A - B"))
  expect_equal(pair(withThirdPanel, "C - D"), pair(expected, "C - D"))
  expect_true(is.finite(pair(withThirdPanel, "Isolated - Partner")[["mean"]]))

  ratings$Isolated[81:88] <- rep(c(1, 6), 4)
  ratings$Partner[81:88] <- rep(c(1, 6, 6, 1), 2)
  withOneSharedLabel <- fit(ratings)
  expect_equal(pair(withOneSharedLabel, "A - B"), pair(expected, "A - B"))
  expect_equal(pair(withOneSharedLabel, "C - D"), pair(expected, "C - D"))

  reordered <- fit(ratings[, c("Isolated", "Partner", "C", "D", "A", "B")])
  expect_equal(pair(reordered, "A - B"), pair(expected, "A - B"))
  expect_equal(pair(reordered, "C - D"), pair(expected, "C - D"))
})

test_that("Genuinely contradictory category orders affect only the pairs using them", {
  levelOrder <- c("low", "medium", "high")
  a <- rep(c("low", "medium", "high"), 6)
  b <- rep(c("low", "high", "high", "medium", "medium", "high"), 3)
  ratings <- data.frame(A = ordered(a, levels = levelOrder), B = ordered(b, levels = levelOrder),
                        C = ordered(a, levels = rev(levelOrder)))
  opts <- analysisOptions("raterAgreementBayesian")
  opts$variables <- names(ratings)
  opts$variables.types <- rep("ordinal", 3)
  opts$cohensKappa <- TRUE
  opts$cohensKappaType <- "weighted"
  opts$setSeed <- TRUE
  opts$samples <- 1000
  result <- runAnalysis("raterAgreementBayesian", ratings, opts, view = FALSE)
  table <- result[["results"]][["cohensKappa"]]
  expect_true(is.finite(table[["data"]][[1]][["mean"]]))
  expect_equal(vapply(table[["data"]][2:3], `[[`, character(1L), "mean"), c("", ""))
  expect_true(any(grepl("contradictory or ambiguous", vapply(table[["footnotes"]], `[[`, character(1L), "text"))))
})

test_that("The posterior density retains mass within the bounds of kappa", {
  set.seed(42)
  ratings <- cbind(rep(1:2, each = 90), c(2L, rep(1L, 89), rep(2L, 90)))
  fit <- jaspReliability:::.raterAgreementBayesianPairSamples(ratings, nLevels = 2L,
                                                            weightExponent = NULL, chance = "cohen",
                                                            prior = .001, samples = 5000L)
  for (draws in list(fit[["kappa"]], -fit[["kappa"]])) {
    plot <- jaspReliability:::.raterAgreementBayesianPosteriorPlot(draws, list(ci = TRUE, ciLevel = .95), "Cohen's kappa")
    data <- plot[["data"]]
    limits <- plot[["scales"]]$get_scales("x")$limits
    expect_true(all(c(data[["x"]], limits) >= -1 & c(data[["x"]], limits) <= 1))
    densityArea <- sum(diff(data[["x"]]) * (head(data[["y"]], -1) + tail(data[["y"]], -1)) / 2)
    expect_equal(densityArea, 1, tolerance = .025)
  }
})
