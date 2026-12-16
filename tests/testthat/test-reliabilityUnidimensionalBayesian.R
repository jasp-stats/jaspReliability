
# common options
options <- analysisOptions("reliabilityUnidimensionalBayesian")
options$variables <- c("contNormal", "contcor1", "contcor2", "facFive", "debMiss30")
# options$variables.types <- c("scale", "scale", "scale", "scale", "scale")
options$scaleAlpha <- TRUE
options$scaleLambda2 <- TRUE
options$averageInterItemCorrelation <- TRUE
options$scaleSplithalf <- TRUE
options$scaleMean <- TRUE
options$scaleVar <- TRUE
options$scaleSd <- TRUE
options$meanSdScoresMethod <- "meanScores"
options$itemCiLevel <- 0.9
options$itemDeletedOmega <- TRUE
options$itemDeletedAlpha <- TRUE
options$itemDeletedLambda2 <- TRUE
options$itemDeletedPlot <- TRUE
options$itemDeletedPlotOrdered <- TRUE
options$itemRestCorrelation <- TRUE
options$itemDeletedSplithalf <- TRUE
options$itemMean <- TRUE
options$itemVar <- TRUE
options$itemSd <- TRUE
options$posteriorPlot <- TRUE
options$posteriorPlotFixedRange <- TRUE
options$posteriorPlotPriorDisplayed <- TRUE
options$probabilityTable <- TRUE
options$probabilityTableLowerBound <- 0.1
options$probabilityTableUpperBound <- 0.3
options$posteriorPlotShaded <- TRUE
options$samples <- 200
options$rHat <- TRUE
options$effectiveSampleSize <- TRUE
options$tracePlot <- TRUE
options$setSeed <- TRUE
options$reverseScaledItems <- "debMiss30"
# options$reverseScaledItems.types <- "scale"
options$itemDeletedPlotOrderedType <- "kullbackLeibler"
options$inverseWishartPriorDf <- length(options$variables)
options$inverseWishartPriorScale <- 0.0000000001
set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalBayesian", "test.csv", options, makeTests = F)

test_that("Bayesian Individual Item Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  jaspTools::expect_snapshot_table(table, "bayesian-individual-item-reliability-statistics")
})

test_that("Coefficient alpha plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainer"]][["collection"]][["stateContainer_plotContainer_alpha"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "coefficient-alpha-scale")
})

test_that("Guttman's lambda2 scale plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainer"]][["collection"]][["stateContainer_plotContainer_lambda2"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "guttman-s-lambda2-scale")
})

test_that("Coefficient omega plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainer"]][["collection"]][["stateContainer_plotContainer_omega"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "coefficient-omega-scale")
})

test_that("Split-half coefficient plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainerTP"]][["collection"]][["stateContainer_plotContainerTP_splithalf"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "split-half-coefficient-tp")
})

test_that("Coefficient alpha plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainerItem"]][["collection"]][["stateContainer_plotContainerItem_alpha"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "coefficient-alpha-item")
})

test_that("Guttman's lambda2 plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainerItem"]][["collection"]][["stateContainer_plotContainerItem_lambda2"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "guttman-s-lambda2-item")
})

test_that("Coefficient omega plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainerItem"]][["collection"]][["stateContainer_plotContainerItem_omega"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "coefficient-omega-item")
})

test_that("Split-half coefficient plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainerItem"]][["collection"]][["stateContainer_plotContainerItem_splithalf"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "split-half-coefficient-item")
})

test_that("Coefficient alpha plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainerTP"]][["collection"]][["stateContainer_plotContainerTP_alpha"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "coefficient-alpha-tp")
})

test_that("Guttman's lambda2 plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainerTP"]][["collection"]][["stateContainer_plotContainerTP_lambda2"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "guttman-s-lambda2-tp")
})

test_that("Coefficient omega plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainerTP"]][["collection"]][["stateContainer_plotContainerTP_omega"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "coefficient-omega-tp")
})

test_that("Split-half coefficient plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainer"]][["collection"]][["stateContainer_plotContainer_splithalf"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "split-half-coefficient-scale")
})

test_that("Probability that Reliability Coefficient is Larger than 0.10 and Smaller than 0.30 table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_probabilityTable"]]
  jaspTools::expect_snapshot_table(table, "probability-that-reliability-coefficient-is-larger-0-10-and-smaller-than-0-30")
})

test_that("Bayesian Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  jaspTools::expect_snapshot_table(table, "bayesian-scale-reliability-statistics")
})


# disabled sample saving
options <- analysisOptions("reliabilityUnidimensionalBayesian")
options$variables <- c("contNormal", "contcor1", "contcor2", "facFive", "debMiss30")
options$scaleAlpha <- TRUE
options$scaleLambda2 <- TRUE
options$samples <- 200
options$samplesSavingDisabled <- TRUE
options$setSeed <- TRUE
options$reverseScaledItems <- "debMiss30"
options$inverseWishartPriorDf <- length(options$variables)
options$inverseWishartPriorScale <- 0.0000000001

set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalBayesian", "test.csv", options, makeTests = F)
test_that("Bayesian Scale Reliability Statistics table results match", {
table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
jaspTools::expect_equal_tables(table,
                               list("Coefficient <unicode>", 0.0335378719395442, 4.88588161068121e-07,
                                    0.107247682851598, "Coefficient <unicode>", 0.0379993015242684,
                                    -0.0247593284030748, 0.0925517739486723, "Guttman's <unicode>2",
                                    0.0509632083185619, 0.00211400244586848, 0.109789052574058
                               ))
})


# adjusted priors
options <- analysisOptions("reliabilityUnidimensionalBayesian")
options$variables <- c("asrm_1", "asrm_2", "asrm_3", "asrm_4", "asrm_5")
options$scaleOmega <- TRUE
options$scaleLambda2 <- TRUE
options$averageInterItemCorrelation <- TRUE
options$itemCiLevel <- 0.95
options$itemDeletedOmega <- TRUE
options$itemDeletedLambda2 <- TRUE
options$itemRestCorrelation <- TRUE
options$posteriorPlot <- TRUE
options$posteriorPlotFixedRange <- TRUE
options$posteriorPlotPriorDisplayed <- TRUE
options$probabilityTable <- TRUE
options$probabilityTableLowerBound <- 0.7
options$probabilityTableUpperBound <- 1
options$samples <- 100
options$chains <- 2
options$rHat <- TRUE
options$setSeed <- TRUE
options$naAction <- "listwise"
options$inverseWishartPriorScale <- 1
options$inverseWishartPriorDf <- 10
options$inverseGammaPriorShape <- 6
options$inverseGammaPriorScale <- 10
options$normalPriorMean <- 1

set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalBayesian", testthat::test_path("asrm_mis.csv"), options, makeTests =F)

test_that("Bayesian Individual Item Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  jaspTools::expect_snapshot_table(table, "bayesian-individual-item-reliability-statistics-2")
})

test_that("Guttman's lambda2 plot matches with adjusted priors", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainer"]][["collection"]][["stateContainer_plotContainer_lambda2"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "lambda2-prior-adjusted")
})

test_that("McDonald's omega plot matches with adjusted priors", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainer"]][["collection"]][["stateContainer_plotContainer_omega"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "omega-prior-adjusted")
})

test_that("Probability that Reliability Statistic is Larger than 0.70 and Smaller than 1.00 table results match with adjusted priors", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_probabilityTable"]]
  jaspTools::expect_snapshot_table(table, "probability-that-reliability-statistic-is-results-match-with-adjusted-priors")
})


test_that("Bayesian Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  jaspTools::expect_snapshot_table(table, "bayesian-scale-reliability-statistics-2")
})



# standardization and median
options <- analysisOptions("reliabilityUnidimensionalBayesian")
options$variables <- c("contNormal", "contcor1", "contcor2", "facFive")
options$scaleAlpha <- TRUE
options$scaleLambda2 <- TRUE
options$averageInterItemCorrelation <- TRUE
options$itemDeletedOmega <- TRUE
options$itemDeletedAlpha <- TRUE
options$itemDeletedLambda2 <- TRUE
options$posteriorPlot <- TRUE
options$posteriorPlotPriorDisplayed <- TRUE
options$probabilityTable <- TRUE
options$probabilityTableLowerBound <- 0.2
options$probabilityTableUpperBound <- 0.5
options$posteriorPlotShaded <- TRUE
options$samples <- 200
options$rHat <- TRUE
options$setSeed <- TRUE
options$inverseWishartPriorDf <- length(options$variables)
options$inverseWishartPriorScale <- 0.0000000001
options$standardizedLoadings <- TRUE
options$coefficientType <- "standardized"
options$pointEstimate <- "median"
set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalBayesian", "test.csv", options, makeTests = FALSE)

test_that("Bayesian Individual Item Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  jaspTools::expect_snapshot_table(table, "bayesian-individual-item-reliability-statistics-3")
})

test_that("Standardized Loadings of the Single-Factor Model table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_loadTable"]]
  jaspTools::expect_snapshot_table(table, "standardized-loadings-of-the-single-factor-model")
})

test_that("Coefficient alpha plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainer"]][["collection"]][["stateContainer_plotContainer_alpha"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]

  jaspTools::expect_equal_plots(testPlot, "coefficient-alpha-std")
})

test_that("Guttman's lambda2 plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainer"]][["collection"]][["stateContainer_plotContainer_lambda2"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "guttman-s-lambda2-std")
})

test_that("Coefficient omega plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainer"]][["collection"]][["stateContainer_plotContainer_omega"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "coefficient-omega-std")
})

test_that("Probability that Reliability Coefficient is Larger than 0.20 and Smaller than 0.50 table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_probabilityTable"]]
  jaspTools::expect_snapshot_table(table, "probability-that-reliability-coefficient-is-larger-0-20-and-smaller-than-0-50")
})

test_that("Bayesian Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  jaspTools::expect_snapshot_table(table, "bayesian-scale-reliability-statistics-3")
})


# fit indices
# results were compared to blavFitIndices and lavaan omegaFitMeasures with the same data but 2000 obs
options <- analysisOptions("reliabilityUnidimensionalBayesian")
options$variables <- c("asrm_1", "asrm_2", "asrm_3", "asrm_4", "asrm_5")
options$scaleOmega <- TRUE
options$samples <- 200
options$chains <- 3
options$setSeed <- TRUE
options$omegaFitMeasures <- TRUE
options$omegaFitMeasuresCutoffRmsea <- .1
options$omegaFitMeasuresCutoffCfiTli <- .85
options$omegaPosteriorPredictiveCheck <- TRUE

set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalBayesian", testthat::test_path("asrm.csv"), options, view = FALSE)

test_that("Fit Measures for the Single-Factor Model table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_fitTable"]]
  jaspTools::expect_snapshot_table(table, "fit-measures-for-the-single-factor-model")
})

test_that("Fit measures honor the selected interval level and explain estimates at mean parameters", {
  opts <- options
  opts$omegaFitMeasuresCiLevel <- .80
  opts$pointEstimate <- "median"
  opts$omegaPosteriorPredictiveCheck <- FALSE
  narrower <- runAnalysis("reliabilityUnidimensionalBayesian", testthat::test_path("asrm.csv"), opts, view = FALSE)
  measures <- c("rmsea", "cfi", "tli")

  checkIntervals <- function(fit, level) {
    expect_identical(fit[["status"]], "complete")
    fitStates <- Filter(function(state) all(measures %in% names(state)), fit[["state"]][["other"]])
    expect_length(fitStates, 1L)
    expected <- vapply(fitStates[[1L]][measures], function(draws) {
      coda::HPDinterval(coda::mcmc(as.vector(draws)), prob = level)
    }, numeric(2))
    table <- fit[["results"]][["stateContainer"]][["collection"]][["stateContainer_fitTable"]]
    actual <- vapply(measures, function(measure) vapply(table[["data"]][2:3], `[[`, numeric(1), measure), numeric(2))
    expect_equal(actual, expected)
  }

  checkIntervals(results, .90)
  checkIntervals(narrower, .80)

  medianTable <- narrower[["results"]][["stateContainer"]][["collection"]][["stateContainer_fitTable"]]
  note <- Filter(function(footnote) grepl("posterior mean model parameters", footnote[["text"]]), medianTable[["footnotes"]])
  expect_length(note, 1L)
  expect_setequal(unlist(note[[1L]][["cols"]]), c("lr", "srmr"))
})

test_that("Posterior Predictive Check Omega plot matches", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_omegaPPC"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "posterior-predictive-check-omega")
})


# item plot ordered by mean
options <- analysisOptions("reliabilityUnidimensionalBayesian")
options$variables <- c("contNormal", "contcor1", "contcor2", "facFive", "debMiss30")
options$scaleAlpha <- TRUE
options$itemDeletedAlpha <- TRUE
options$itemDeletedPlot <- TRUE
options$itemDeletedPlotOrdered <- TRUE
options$itemDeletedPlotOrderedType <- "mean"
options$inverseWishartPriorDf <- length(options$variables)
options$inverseWishartPriorScale <- 0.0000000001
options$samples <- 200
options$chains <- 2
set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalBayesian", "test.csv", options)

test_that("Cronbach's alpha plot item deleted plot matches ordered by mean", {
  plotName <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_plotContainerItem"]][["collection"]][["stateContainer_plotContainerItem_alpha"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "cronbach-s-alpha-item-mean-ordered")
})

# a missing item must never count as 0 in a sum score (jasp-issues#4726)
test_that("Bayesian sum-score statistics use complete rows under pairwise deletion", {
  missingAsZeroData <- data.frame(i1 = c(3, 4, 4, 3, 4, 4, 5, 5, 2, 5, 3, 2),
                                  i2 = c(3, NA, 5, 3, 4, 3, NA, 6, 3, 6, 3, 3),
                                  i3 = c(4, 4, 4, 3, 5, 4, 5, 5, 3, 4, 3, 4))
  optionsMis <- analysisOptions("reliabilityUnidimensionalBayesian")
  optionsMis$variables  <- c("i1", "i2", "i3")
  optionsMis$scaleOmega <- FALSE
  optionsMis$scaleMean  <- TRUE
  optionsMis$scaleSd    <- TRUE
  optionsMis$setSeed    <- TRUE
  set.seed(1)
  resultsMis <- runAnalysis("reliabilityUnidimensionalBayesian", missingAsZeroData, optionsMis, makeTests = FALSE)

  complete  <- missingAsZeroData[complete.cases(missingAsZeroData), ]
  scaleData <- resultsMis[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  estimates <- vapply(scaleData, function(x) x[["estimate"]], numeric(1))
  expect_equal(estimates, c(mean(rowSums(complete)), sd(rowSums(complete))), tolerance = 1e-10)  # 11.30, 2.791
})

# item-rest correlations are sampled from the complete rows only, so adding incomplete rows must not
# change them (the sampler reseeds before running); they used to see zero-filled rest scores
test_that("Bayesian item-rest correlations ignore incomplete rows", {
  missingAsZeroData <- data.frame(i1 = c(3, 4, 4, 3, 4, 4, 5, 5, 2, 5, 3, 2),
                                  i2 = c(3, NA, 5, 3, 4, 3, NA, 6, 3, 6, 3, 3),
                                  i3 = c(4, 4, 4, 3, 5, 4, 5, 5, 3, 4, 3, 4))
  optionsRest <- analysisOptions("reliabilityUnidimensionalBayesian")
  optionsRest$variables           <- c("i1", "i2", "i3")
  optionsRest$scaleOmega          <- FALSE
  optionsRest$itemRestCorrelation <- TRUE
  optionsRest$samples             <- 200
  optionsRest$burnin              <- 50
  optionsRest$chains              <- 2
  optionsRest$setSeed             <- TRUE
  itemRest <- function(dataset) {
    res <- runAnalysis("reliabilityUnidimensionalBayesian", dataset, optionsRest, makeTests = FALSE)
    res[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  }
  withIncomplete <- itemRest(missingAsZeroData)
  expect_equal(withIncomplete, itemRest(missingAsZeroData[complete.cases(missingAsZeroData), ]))
  expect_true(all(vapply(withIncomplete, function(x) is.numeric(x[["postMean5"]]), logical(1))))
})

test_that("Bayesian analysis without complete rows gives empty score statistics instead of an error", {
  set.seed(4726)
  factorScore    <- rnorm(40)
  plannedMissing <- as.data.frame(sapply(1:4, function(j) factorScore + rnorm(40, sd = 0.7)))
  for (i in 1:40) plannedMissing[i, (i %% 4) + 1] <- NA
  optionsPm <- analysisOptions("reliabilityUnidimensionalBayesian")
  optionsPm$variables           <- paste0("V", 1:4)
  optionsPm$scaleOmega          <- FALSE
  optionsPm$scaleMean           <- TRUE
  optionsPm$scaleSd             <- TRUE
  optionsPm$itemRestCorrelation <- TRUE
  optionsPm$samples             <- 200
  optionsPm$burnin              <- 50
  optionsPm$chains              <- 2
  resultsPm <- runAnalysis("reliabilityUnidimensionalBayesian", plannedMissing, optionsPm, makeTests = FALSE)
  expect_identical(resultsPm[["status"]], "complete")
  scaleRows <- resultsPm[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  expect_true(all(vapply(scaleRows, function(x) identical(x[["estimate"]], ""), logical(1))))
  itemTable <- resultsPm[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  expect_true(any(grepl("only 0 of 40 are complete", vapply(itemTable[["footnotes"]], `[[`, "", "text"))))
})

test_that("Bayesian omega fit measures with imputation report only SRMR", {
  set.seed(4726)
  factorScore <- rnorm(80)
  items <- as.data.frame(replicate(4, factorScore + rnorm(80, sd = 0.7)))
  items[cbind(seq_len(nrow(items)), rep(1:4, length.out = nrow(items)))] <- NA
  opts <- jaspTools::analysisOptions("reliabilityUnidimensionalBayesian")
  opts$variables <- names(items)
  opts$scaleOmega <- TRUE
  opts$omegaFitMeasures <- TRUE
  opts$pointEstimate <- "median"
  opts$samples <- 200
  opts$chains <- 2
  opts$setSeed <- TRUE

  fit <- jaspTools::runAnalysis("reliabilityUnidimensionalBayesian", items, opts, view = FALSE)
  table <- fit[["results"]][["stateContainer"]][["collection"]][["stateContainer_fitTable"]]
  expect_identical(fit[["status"]], "complete")
  expect_length(table[["data"]], 1L)
  row <- table[["data"]][[1]]
  expect_identical(row[["estimate"]], "At posterior mean parameters")
  factorStates <- Filter(function(state) all(c("loadings", "residuals", "factor_var") %in% names(state)),
                         fit[["state"]][["other"]])
  expect_length(factorStates, 1L)
  draws <- factorStates[[1L]]
  loadings <- colMeans(matrix(draws[["loadings"]], ncol = ncol(items)))
  residuals <- colMeans(matrix(draws[["residuals"]], ncol = ncol(items)))
  implied <- outer(loadings, loadings) * mean(draws[["factor_var"]]) + diag(residuals)
  observed <- cov(items, use = "pairwise.complete.obs")
  standardized <- (observed - implied) / outer(sqrt(diag(observed)), sqrt(diag(observed)))
  expect_equal(row[["srmr"]], sqrt(mean(standardized[lower.tri(standardized, diag = TRUE)]^2)))
  expect_false(any(vapply(row[c("lr", "rmsea", "cfi", "tli")], is.numeric, logical(1))))
  expect_match(table[["footnotes"]][[1]][["text"]], "unavailable with Bayesian imputation")
})

test_that("The prior probability of positive alpha includes negative draws in its denominator", {
  items <- read.csv(testthat::test_path("asrm.csv"))
  opts <- jaspTools::analysisOptions("reliabilityUnidimensionalBayesian")
  opts$variables <- names(items)
  opts$scaleOmega <- FALSE
  opts$scaleAlpha <- TRUE
  opts$probabilityTable <- TRUE
  opts$probabilityTableLowerBound <- 0
  opts$probabilityTableUpperBound <- 1
  opts$samples <- 200
  opts$chains <- 2
  opts$setSeed <- TRUE

  fit <- jaspTools::runAnalysis("reliabilityUnidimensionalBayesian", items, opts, view = FALSE)
  table <- fit[["results"]][["stateContainer"]][["collection"]][["stateContainer_probabilityTable"]]
  probability <- table[["data"]][[1]][["prior"]]
  expect_gt(probability, 0.2)
  expect_lt(probability, 0.6)
})

test_that("Bayesian omega identifies when results use a two-item model", {
  items <- read.csv(testthat::test_path("asrm.csv"))[, 1:3]
  opts <- jaspTools::analysisOptions("reliabilityUnidimensionalBayesian")
  opts$scaleOmega <- TRUE
  opts$samples <- 200
  opts$chains <- 2
  opts$setSeed <- TRUE
  fitTable <- function(variables, dropItem, outputName) {
    opts$variables <- variables
    opts$itemDeletedOmega <- dropItem
    fit <- jaspTools::runAnalysis("reliabilityUnidimensionalBayesian", items, opts, view = FALSE)
    fit[["results"]][["stateContainer"]][["collection"]][[outputName]]
  }

  scale <- fitTable(names(items)[1:2], FALSE, "stateContainer_scaleTable")
  item <- fitTable(names(items), TRUE, "stateContainer_itemTable")
  expect_true(is.finite(scale[["data"]][[1]][["estimate"]]))
  expect_true(is.finite(item[["data"]][[1]][["postMean1"]]))
  for (table in list(scale, item)) {
    notes <- vapply(table[["footnotes"]], `[[`, "", "text")
    expect_true(any(grepl("With two items.*prior determines", notes)))
  }
})

test_that("Standardized priors apply the same transformations as the posterior coefficients", {
  set.seed(42)
  correlations <- replicate(2000, stats::cov2cor(LaplacesDemon::rinvwishart(5, diag(3))), simplify = FALSE)
  for (coefficient in c("scaleAlpha", "scaleLambda2")) {
    transform <- if (coefficient == "scaleAlpha") Bayesrel:::applyalpha else Bayesrel:::applylambda2
    expected <- vapply(correlations, transform, numeric(1))
    set.seed(42)
    observed <- jaspReliability:::.samplePrior(3, coefficient, k0 = 1, df0 = 5, a0 = 2, b0 = 1, m0 = 0,
                                                standardized = TRUE)
    expect_equal(observed, expected)
  }

  set.seed(42)
  expected <- replicate(2000, {
    residuals <- 1 / stats::rgamma(3, shape = 2, rate = 1)
    loadings <- stats::rnorm(3, mean = 0, sd = sqrt(residuals))
    standardized <- loadings / sqrt(diag(tcrossprod(loadings) + diag(residuals)))
    sum(standardized)^2 / (sum(standardized)^2 + sum(1 - standardized^2))
  })
  set.seed(42)
  observed <- jaspReliability:::.samplePrior(3, "scaleOmega", k0 = 1, df0 = 5, a0 = 2, b0 = 1, m0 = 0,
                                              standardized = TRUE)
  expect_equal(observed, expected)
})
