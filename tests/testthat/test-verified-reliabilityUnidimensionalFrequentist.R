context("Unidimensional Reliability Frequentist -- Verification project")

options <- analysisOptions("reliabilityUnidimensionalFrequentist")
options$scaleOmega <- TRUE
options$scaleAlpha <- TRUE
options$scaleLambda2 <- TRUE
options$scaleMean <- TRUE
options$itemDeletedOmega <- TRUE
options$itemDeletedAlpha <- TRUE
options$itemDeletedLambda2 <- TRUE
options$itemRestCorrelation <- TRUE
options$itemMean <- TRUE
options$itemSd <- TRUE
options$omegaIntervalMethod <- "analytic"
options$meanSdScoresMethod <- "meanScores"
options$hiddenScaleThreshold <- 10

options$variables <- c(paste("Question", c(1, 4:8), sep="_0"),
                       paste("Question", 10, sep="_"))

set.seed(1)
results <- jaspTools::runAnalysis("reliabilityUnidimensionalFrequentist",
                                  testthat::test_path("Reliability.csv"), options, makeTests = F)

test_that("Main (scale) table results match R, SPSS, SAS and MiniTab", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  jaspTools::expect_snapshot_table(table, "main-scale-table-results-match-r-spss-sas-and-mini-tab")
})

test_that("Frequentist Individual Item Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  jaspTools::expect_snapshot_table(table, "frequentist-individual-item-reliability-statistics")
})

