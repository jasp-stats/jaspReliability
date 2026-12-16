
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
results <- runAnalysis("reliabilityUnidimensionalBayesian", testthat::test_path("asrm.csv"), options)

test_that("Fit Measures for the Single-Factor Model table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_fitTable"]]
  jaspTools::expect_snapshot_table(table, "fit-measures-for-the-single-factor-model")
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
