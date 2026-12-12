# analytic confidence interval
options <- analysisOptions("reliabilityUnidimensionalFrequentist")
options$scaleOmega <- FALSE
options$itemDeletedAlpha <- TRUE
options$scaleAlpha <- TRUE
options$averageInterItemCorrelation <- TRUE
options$ciLevel <- 0.9
options$omegafitMeasures <- TRUE
options$itemDeletedLambda2 <- TRUE
options$scaleLambda2 <- TRUE
options$scaleSplithalf <- TRUE
options$itemSplithalf <- TRUE
options$itemRestCorrelation <- TRUE
options$itemMean <- TRUE
options$scaleMean <- TRUE
options$scaleVar <- TRUE
options$itemSd <- TRUE
options$scaleSd <- TRUE
options$setSeed <- TRUE
options$hiddenScaleThreshold <- 10
options$variables <- c("asrm_1", "asrm_2", "asrm_3", "asrm_4", "asrm_5")
set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalFrequentist", testthat::test_path("asrm.csv"), options, makeTests = F)


test_that("Frequentist Individual Item Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  jaspTools::expect_snapshot_table(table, "frequentist-individual-item-reliability-statistics")
})

test_that("Frequentist Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  jaspTools::expect_snapshot_table(table, "frequentist-scale-reliability-statistics")
})

# special options test
options <- analysisOptions("reliabilityUnidimensionalFrequentist")
options$intervalMethod <- "bootstrapped"
options$itemDeletedAlpha <- TRUE
options$scaleAlpha <- TRUE
options$averageInterItemCorrelation <- TRUE
options$bootstrapType <- "parametric"
options$itemDeletedLambda2 <- TRUE
options$scaleLambda2 <- TRUE
options$itemRestCorrelation <- TRUE
options$itemDeletedOmega <- TRUE
options$omegaEstimationMethod <- "pfa"
options$itemMean <- TRUE
options$scaleMean <- TRUE
options$meanSdScoresMethod <- "meanScores"
options$bootstrapSamples <- 300
options$reverseScaledItems <- "debMiss30"
options$itemSd <- TRUE
options$scaleVar <- TRUE
options$itemVar <- TRUE
options$scaleSd <- TRUE
options$setSeed <- TRUE
options$hiddenScaleThreshold <- 10
options$variables <- c("contNormal", "contcor1", "contcor2", "debMiss30")
set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalFrequentist", "test.csv", options, makeTests = F)

test_that("Frequentist Individual Item Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]

  # The complete-case covariance eigenvectors can differ in sign across LAPACK builds.
  # Recompute the reference intervals with this platform's draws.
  items <- read.csv(system.file("extdata", "test.csv", package = "jaspTools"))[, options$variables]
  items$debMiss30 <- sum(range(items$debMiss30, na.rm = TRUE)) - items$debMiss30
  complete <- items[complete.cases(items), , drop = FALSE]
  means <- colMeans(complete)
  covariance <- cov(complete)
  probs <- (1 + c(-1, 1) * options$itemCiLevel) / 2
  set.seed(options$seed)
  itemRestCI <- vapply(seq_along(complete), function(item) {
    draws <- replicate(options$bootstrapSamples, {
      sample <- MASS::mvrnorm(nrow(complete), means, covariance)
      cor(sample[, item], rowSums(sample[, -item, drop = FALSE]))
    })
    quantile(draws, probs, names = FALSE)
  }, numeric(2))

  jaspTools::expect_equal_tables(table,
                                 list(3.71246492618525e-05, -0.032393035453925, -0.00527770593544932,
                                      itemRestCI[1, 1], -0.396193843016565, 0.863588070980427,
                                      0.929294394140214, 0.0192598705478673, 0.0144681758066313, 0.0162871794638591,
                                      0.173020618464123, -0.18874858754, 1.1202393681253, 1.05841360919316,
                                      0.075346314048224, 0.0573146999248539, 0.0608997002452966, itemRestCI[2, 1],
                                      0.018696667936565, 1.51175115136297, 1.22953289966677, "contNormal",
                                      0.00154980754347149, -0.0124418579566558, -0.000420287856866242,
                                      itemRestCI[1, 2], -0.145768057146445, 0.789256791250214,
                                      0.888401255768031, 0.030930851258905, 0.0233203074068998, 0.02887162264849,
                                      0.124556018058705, 0.05254867287, 1.02381744124251, 1.01183864387684,
                                      0.0795418575844302, 0.0581030751697449, 0.0652065770036478,
                                      itemRestCI[2, 2], 0.250865402886445, 1.38163078322628, 1.17542791494259,
                                      "contcor1", 0.00518404408870834, -0.00124256598622769, 0.00365304316618711,
                                      itemRestCI[1, 3], -0.127121582920542, 0.777306709422078, 0.881649992583269,
                                      0.0466790689222428, 0.0346056750405157, 0.0377062864873144,
                                      0.0334660183364017, 0.06968807084, 1.00831589303215, 1.0041493380131,
                                      0.0984160395516825, 0.0708166876811237, 0.0765991255472786,
                                      itemRestCI[2, 3], 0.266497724600542, 1.36071160825196, 1.16649543859029,
                                      "contcor2", 0.533395306905801, 0.316676004777833, 0.470440814190599,
                                      itemRestCI[1, 4], 10.3505625852996, 425.776861539385, 20.6343611856385,
                                      0.671633441261487, 0.535041083185576, 0.60068713700511, 0.122450817493202,
                                      15.9882068024571, 579.15817042274, 24.0657052758223, 0.77012646283331,
                                      0.671487308870688, 0.696679032007608, itemRestCI[2, 4], 21.6258510196147,
                                      833.857318969637, 28.8765877307143, "debMiss30"))
})

test_that("Frequentist Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  jaspTools::expect_snapshot_table(table, "frequentist-scale-reliability-statistics-2")
})


# omega test
options <- analysisOptions("reliabilityUnidimensionalFrequentist")
options$omegaFitMeasures <- TRUE
options$bootstrapSamples <- 100
options$intervalMethod <- "bootstrapped"
options$naAction <- "listwise"
options$bootstrapType <- "parametric"
options$omegaEstimationMethod <- "cfa"
options$standardizedLoadings <- TRUE
options$setSeed <- TRUE
options$hiddenScaleThreshold <- 10
options$variables <- c("asrm_1", "asrm_2", "asrm_3", "asrm_4", "asrm_5")
options$setSeed <- TRUE
set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalFrequentist", testthat::test_path("asrm_mis.csv"), options,
                       makeTests = F)

test_that("Fit Measures of Single Factor Model Fit table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_fitTable"]]
  jaspTools::expect_snapshot_table(table, "fit-measures-of-single-factor-model-fit")
})

test_that("Frequentist Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  if (jaspBase::getOS() == "linux") {
    options("jaspRoundToPrecision" = function(x) signif(round(x, digits = 2), digits = 2))
    jaspTools::expect_equal_tables(table,
                                   list("Coefficient <unicode>", 0.791710063361508, 0.688062967793139,
                                        0.044910760354745, 0.849422290392291))
    options("jaspRoundToPrecision" = NULL) # reset default
  } else if (jaspBase::getOS() == "osx") {
    jaspTools::expect_equal_tables(table,
                                   list("McDonald's <unicode>", 0.791710063361508, 0.67994307197584, 0.0454087394703138,
                                        0.848430313668237))
  }
})

test_that("Standardized Loadings of the Single-Factor Model table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_loadTable"]]
  jaspTools::expect_snapshot_table(table, "standardized-loadings-of-the-single-factor-model")
})


# standardized coefficients work
options <- analysisOptions("reliabilityUnidimensionalFrequentist")
options$itemDeletedAlpha <- TRUE
options$scaleAlpha <- TRUE
options$ciLevel <- 0.9
options$itemDeletedGreatestLowerBound <- TRUE
options$scaleGreatestLowerBound <- TRUE
options$itemDeletedLambda2 <- TRUE
options$scaleLambda2 <- TRUE
options$itemDeletedLambda6 <- TRUE
options$scaleLambda6 <- TRUE
options$itemDeletedOmega <- TRUE
options$omegaEstimationMethod <- "cfa"
options$coefficientType <- "standardized"
options$setSeed <- TRUE
options$hiddenScaleThreshold <- 10
options$variables <- c("asrm_1", "asrm_2", "asrm_3", "asrm_4")
set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalFrequentist", testthat::test_path("asrm.csv"), options,
                       makeTests = F)

test_that("Frequentist Individual Item Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  jaspTools::expect_snapshot_table(table, "frequentist-individual-item-reliability-statistics-2")
})

test_that("Frequentist Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  jaspTools::expect_snapshot_table(table, "frequentist-scale-reliability-statistics-3")
})



# check lambda2 analytic confidence interval
options <- analysisOptions("reliabilityUnidimensionalFrequentist")
options$intervalMethod <- "analytic"
options$scaleOmega <- FALSE
options$itemDeletedLambda2 <- TRUE
options$scaleLambda2 <- TRUE
options$setSeed <- TRUE
options$variables <- c("contNormal", "contcor1", "contcor2")
options$hiddenScaleThreshold <- 10
set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalFrequentist", "test.csv", options, makeTests = F)

test_that("Frequentist Individual Item Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  jaspTools::expect_snapshot_table(table, "frequentist-individual-item-reliability-statistics-3")
})

test_that("Frequentist Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  jaspTools::expect_snapshot_table(table, "frequentist-scale-reliability-statistics-4")
})

# the analytic SEs use g' VC g without forming the J^2 x J^2 matrix VC; compare with the explicit matrix
test_that("Analytic SE quadratic form matches the explicit covariance matrix of vec(S)", {
  quadFormVC <- jaspReliability:::.quadFormVC
  varCMparts <- jaspReliability:::.varCMparts

  set.seed(1)
  theta  <- rnorm(150)
  latent <- sapply(1:5, function(j) 0.7 * theta + rnorm(150, sd = 0.7))
  ordinal    <- apply(latent, 2, function(x) findInterval(x, c(-1, 0, 1)) + 1)
  continuous <- latent
  g <- rnorm(25) # not symmetric, so the transposed term of the normal-theory form is exercised

  # categorical items: VC = G Vn G' - G n n' G' / N
  parts <- varCMparts(ordinal)
  n     <- as.vector(parts[["n"]])
  Vn    <- diag(n) - tcrossprod(n) / sum(n)
  VC    <- parts[["G"]] %*% Vn %*% t(parts[["G"]]) - parts[["G"]] %*% tcrossprod(n) %*% t(parts[["G"]]) / sum(n)
  expect_equal(quadFormVC(g, ordinal, scaleThreshold = 10), as.numeric(g %*% VC %*% g), tolerance = 1e-10)

  # continuous items: VC = (I + K) (S %x% S) / (n - 1), K the commutation matrix
  commutation <- matrix(0, 25, 25)
  for (i in 1:5) for (j in 1:5) commutation[(i - 1) * 5 + j, (j - 1) * 5 + i] <- 1
  VC <- (diag(25) + commutation) %*% kronecker(var(continuous), var(continuous)) / (nrow(continuous) - 1)
  expect_equal(quadFormVC(g, continuous, scaleThreshold = 10), as.numeric(g %*% VC %*% g), tolerance = 1e-10)
})

# omega CFA fit fails (Heywood case, V1/V2 near-perfectly correlated) while other coefficients are
# selected -- used to crash with "replacement has 2 rows, data has 3" (jasp-issues#4477)
options <- analysisOptions("reliabilityUnidimensionalFrequentist")
options$scaleOmega <- TRUE
options$scaleAlpha <- TRUE
options$averageInterItemCorrelation <- TRUE
options$hiddenScaleThreshold <- 10
options$variables <- c("V1", "V2", "V3")
set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalFrequentist", testthat::test_path("reliabilityOmegaHeywood.csv"),
                       options, makeTests = F)

test_that("Analysis does not crash when omega CFA fit fails alongside other coefficients", {
  expect_identical(results$status, "complete")
})

test_that("Frequentist Scale Reliability Statistics table shows NA omega row instead of crashing", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  jaspTools::expect_snapshot_table(table, "frequentist-scale-reliability-statistics-table-na-omega-row-instead-of-crashing")
})

# a missing item must never count as 0 in a sum score, and item CIs use each item's own n
# (jasp-issues#4726); expected values are those of the 10 complete rows
missingAsZeroData <- data.frame(i1 = c(3, 4, 4, 3, 4, 4, 5, 5, 2, 5, 3, 2),
                                i2 = c(3, NA, 5, 3, 4, 3, NA, 6, 3, 6, 3, 3),
                                i3 = c(4, 4, 4, 3, 5, 4, 5, 5, 3, 4, 3, 4))
options <- analysisOptions("reliabilityUnidimensionalFrequentist")
options$variables           <- c("i1", "i2", "i3")
options$scaleOmega          <- FALSE
options$scaleMean           <- TRUE
options$scaleSd             <- TRUE
options$itemRestCorrelation <- TRUE
options$itemMean            <- TRUE
set.seed(1)
results <- runAnalysis("reliabilityUnidimensionalFrequentist", missingAsZeroData, options, makeTests = FALSE)

test_that("Sum-score statistics use complete rows under pairwise deletion", {
  complete  <- missingAsZeroData[complete.cases(missingAsZeroData), ]
  scaleData <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  estimates <- vapply(scaleData[["data"]], function(x) x[["estimate"]], numeric(1))
  expect_equal(estimates, c(mean(rowSums(complete)), sd(rowSums(complete))), tolerance = 1e-10)  # 11.30, 2.791
  expect_true(any(grepl("10 of 12 observations", vapply(scaleData[["footnotes"]], `[[`, "", "text"))))

  itemData <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  restCor  <- vapply(itemData, function(x) x[["pointEstimate5"]], numeric(1))
  expect_equal(restCor, vapply(1:3, function(i) cor(complete[, i], rowSums(complete[, -i])), numeric(1)),
               tolerance = 1e-10)  # i1: 0.8508

  # i2 has 10 observations, not 12
  i2 <- na.omit(missingAsZeroData$i2)
  expect_equal(c(itemData[[2]][["lower6"]], itemData[[2]][["upper6"]]),
               mean(i2) + c(-1, 1) * qnorm(0.975) * sd(i2) / sqrt(10), tolerance = 1e-10)  # 3.103, 4.697
})

test_that("Interval n under pairwise deletion: complete rows for scores, item's own n for items", {
  optionsN <- analysisOptions("reliabilityUnidimensionalFrequentist")
  optionsN$variables           <- c("i1", "i2", "i3")
  optionsN$scaleOmega          <- FALSE
  optionsN$scaleVar            <- TRUE
  optionsN$itemRestCorrelation <- TRUE
  optionsN$itemVar             <- TRUE
  resultsN <- runAnalysis("reliabilityUnidimensionalFrequentist", missingAsZeroData, optionsN, makeTests = FALSE)

  complete <- missingAsZeroData[complete.cases(missingAsZeroData), ]
  chisqCI  <- function(v, n) (n - 1) * v / qchisq(c(0.975, 0.025), n - 1)

  scaleRow <- resultsN[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]][[1]]
  expect_equal(c(scaleRow[["lower"]], scaleRow[["upper"]]), chisqCI(var(rowSums(complete)), 10), tolerance = 1e-10)

  itemRows <- resultsN[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  i2 <- na.omit(missingAsZeroData$i2)
  expect_equal(c(itemRows[[2]][["lower7"]], itemRows[[2]][["upper7"]]), chisqCI(var(i2), 10), tolerance = 1e-10)
  restCI <- tanh(atanh(itemRows[[1]][["pointEstimate5"]]) + c(-1, 1) * qnorm(0.975) / sqrt(10 - 3))
  expect_equal(c(itemRows[[1]][["lower5"]], itemRows[[1]][["upper5"]]), restCI, tolerance = 1e-10)
})

# the parametric bootstrap must mimic the complete-row estimator, so incomplete rows do not change it
test_that("Parametric bootstrap of item-rest correlations ignores incomplete rows", {
  optionsBoot <- analysisOptions("reliabilityUnidimensionalFrequentist")
  optionsBoot$variables           <- c("i1", "i2", "i3")
  optionsBoot$scaleOmega          <- FALSE
  optionsBoot$itemRestCorrelation <- TRUE
  optionsBoot$intervalMethod      <- "bootstrapped"
  optionsBoot$bootstrapType       <- "parametric"
  optionsBoot$bootstrapSamples    <- 200
  optionsBoot$setSeed             <- TRUE
  itemCI <- function(dataset) {
    res <- runAnalysis("reliabilityUnidimensionalFrequentist", dataset, optionsBoot, makeTests = FALSE)
    lapply(res[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]],
           function(x) c(x[["pointEstimate5"]], x[["lower5"]], x[["upper5"]]))
  }
  expect_equal(itemCI(missingAsZeroData), itemCI(missingAsZeroData[complete.cases(missingAsZeroData), ]),
               tolerance = 1e-10)
})

# planned missingness: every pair of items observed, but no respondent answered all items
test_that("No complete rows gives empty score statistics instead of an error", {
  set.seed(4726)
  factorScore    <- rnorm(40)
  plannedMissing <- as.data.frame(sapply(1:4, function(j) factorScore + rnorm(40, sd = 0.7)))
  for (i in 1:40) plannedMissing[i, (i %% 4) + 1] <- NA
  optionsPm <- analysisOptions("reliabilityUnidimensionalFrequentist")
  optionsPm$variables           <- paste0("V", 1:4)
  optionsPm$scaleMean           <- TRUE
  optionsPm$scaleVar            <- TRUE
  optionsPm$scaleSd             <- TRUE
  optionsPm$itemRestCorrelation <- TRUE
  for (method in c("chisq", "twostep")) {
    optionsPm$intervalMethodVar <- method
    resultsPm <- runAnalysis("reliabilityUnidimensionalFrequentist", plannedMissing, optionsPm, makeTests = FALSE)
    expect_identical(resultsPm[["status"]], "complete", label = method)
    scaleTable <- resultsPm[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
    scoreRows  <- Filter(function(x) x[["coefficient"]] %in% c("Mean", "Variance", "SD"), scaleTable[["data"]])
    expect_length(scoreRows, 3)
    expect_true(all(vapply(scoreRows, function(x) identical(x[["estimate"]], ""), logical(1))), label = method)
    expect_true(any(grepl("only 0 of 40 are complete", vapply(scaleTable[["footnotes"]], `[[`, "", "text"))))
    itemRows <- resultsPm[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
    expect_true(all(vapply(itemRows, function(x) identical(x[["pointEstimate5"]], ""), logical(1))), label = method)
  }
  optionsPm$intervalMethod   <- "bootstrapped"
  optionsPm$bootstrapType    <- "nonParametric"
  optionsPm$bootstrapSamples <- 100
  optionsPm$scaleSplithalf <- TRUE
  optionsPm$itemDeletedSplithalf <- TRUE
  resultsPm <- runAnalysis("reliabilityUnidimensionalFrequentist", plannedMissing, optionsPm, makeTests = FALSE)
  expect_identical(resultsPm[["status"]], "complete")
  tables <- resultsPm$results$stateContainer$collection
  splitRow <- Filter(function(row) row$coefficient == "Split-half coefficient", tables$stateContainer_scaleTable$data)[[1L]]
  expect_identical(unname(unlist(splitRow[c("estimate", "lower", "upper")])), rep("", 3))
  itemRows <- tables$stateContainer_itemTable$data
  expect_true(all(vapply(itemRows, function(row) is.numeric(row$pointEstimate4) && is.numeric(row$lower4), logical(1))))

  # the pairwise covariance matrix of these data is not positive definite, so the parametric bootstrap
  # has nothing to draw from; this used to crash inside MASS::mvrnorm()
  expect_false(jaspReliability:::.isPsdForMvrnorm(cov(plannedMissing, use = "pairwise.complete.obs")))
  optionsPm$bootstrapType <- "parametric"
  resultsPm <- runAnalysis("reliabilityUnidimensionalFrequentist", plannedMissing, optionsPm, makeTests = FALSE)
  expect_identical(resultsPm[["status"]], "validationError")
  expect_match(resultsPm[["results"]][["errorMessage"]], "not positive definite")
})

test_that("Split-half uses complete rows for its estimate and confidence interval", {
  opts <- analysisOptions("reliabilityUnidimensionalFrequentist")
  opts$variables <- names(missingAsZeroData)
  opts$scaleOmega <- FALSE
  opts$scaleSplithalf <- TRUE
  opts$bootstrapSamples <- 100
  opts$setSeed <- TRUE
  complete <- missingAsZeroData[complete.cases(missingAsZeroData), ]
  splitRow <- function(data, opts) {
    result <- runAnalysis("reliabilityUnidimensionalFrequentist", data, opts, view = FALSE)
    expect_identical(result$status, "complete")
    result$results$stateContainer$collection$stateContainer_scaleTable$data[[1L]]
  }
  expect_equal(splitRow(missingAsZeroData, opts), splitRow(complete, opts))
  opts$intervalMethod <- "bootstrapped"
  for (method in c("nonParametric", "parametric")) {
    opts$bootstrapType <- method
    expect_equal(splitRow(missingAsZeroData, opts), splitRow(complete, opts))
  }
})

test_that("Analytic PFA reports item-deleted omega estimates and explains the missing intervals", {
  opts <- analysisOptions("reliabilityUnidimensionalFrequentist")
  opts$variables <- c("Question_01", "Question_04", "Question_05", "Question_06", "Question_07", "Question_08", "Question_10")
  opts$omegaEstimationMethod <- "pfa"
  opts$itemDeletedOmega <- TRUE
  result <- runAnalysis("reliabilityUnidimensionalFrequentist", testthat::test_path("Reliability.csv"), opts, view = FALSE)
  expect_identical(result$status, "complete")
  itemTable <- result$results$stateContainer$collection$stateContainer_itemTable
  expect_true(all(vapply(itemTable$data, function(row) is.numeric(row$pointEstimate1) &&
                           identical(row$lower1, "") && identical(row$upper1, ""), logical(1))))
  expect_true(any(grepl("Analytic confidence intervals are unavailable", vapply(itemTable$footnotes, `[[`, "", "text"))))
})

test_that("Fixed reverse-scoring bounds use the scoring key when a category is unobserved", {
  data <- data.frame(i1 = c(1, 3, 4, 2, 5, 3), i2 = c(2, 4, 4, 1, 5, 2), reverse = c(5, 3, 2, 5, 2, 4))
  opts <- analysisOptions("reliabilityUnidimensionalFrequentist")
  opts$variables <- names(data)
  opts$scaleOmega <- FALSE
  opts$scaleMean <- TRUE
  opts$reverseScaledItems <- "reverse"
  run <- function(opts) runAnalysis("reliabilityUnidimensionalFrequentist", data, opts, view = FALSE)
  score <- function(result) result$results$stateContainer$collection$stateContainer_scaleTable$data[[1L]]$estimate
  expected <- mean(data$i1 + data$i2 + 6 - data$reverse)
  expect_equal(score(run(opts)), expected + 1)
  opts$reverseScoreRange <- "fixed"
  opts$reverseScoreMinimum <- 1
  opts$reverseScoreMaximum <- 5
  expect_equal(score(run(opts)), expected)
  opts$reverseScoreMinimum <- 3
  result <- run(opts)
  expect_identical(result$status, "validationError")
  expect_match(result$results$errorMessage, "outside the fixed reverse-scoring range.*reverse")
})

# at exactly 3 complete rows the scores are reported, but the Fisher-z interval of the item-rest
# correlation (standard error 1 / sqrt(n - 3)) is not defined and must stay empty, not NaN
test_that("Three complete rows: score statistics reported, analytic item-rest interval empty", {
  threeComplete <- missingAsZeroData
  threeComplete[2, "i2"] <- 4; threeComplete[7, "i2"] <- 5   # only the rows below are incomplete
  threeComplete[3, "i3"] <- 5                                 # i3 must vary within the complete rows
  for (i in 4:12) threeComplete[i, (i %% 3) + 1] <- NA
  expect_equal(sum(complete.cases(threeComplete)), 3)
  optionsThree <- analysisOptions("reliabilityUnidimensionalFrequentist")
  optionsThree$variables           <- c("i1", "i2", "i3")
  optionsThree$scaleOmega          <- FALSE
  optionsThree$scaleMean           <- TRUE
  optionsThree$scaleVar            <- TRUE
  optionsThree$scaleSd             <- TRUE
  optionsThree$itemRestCorrelation <- TRUE
  resultsThree <- runAnalysis("reliabilityUnidimensionalFrequentist", threeComplete, optionsThree, makeTests = FALSE)
  expect_identical(resultsThree[["status"]], "complete")
  scaleRows <- resultsThree[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  scores    <- rowSums(threeComplete[complete.cases(threeComplete), ])
  expect_equal(vapply(scaleRows, function(x) x[["estimate"]], numeric(1)), c(mean(scores), var(scores), sd(scores)))
  itemRows <- resultsThree[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  expect_true(all(vapply(itemRows, function(x) is.numeric(x[["pointEstimate5"]]) &&
                                                  identical(x[["lower5"]], "") && identical(x[["upper5"]], ""), logical(1))))
})
