
# JASP serializes an NA numeric cell as an empty string, so blank cells are tested for that
isBlank <- function(value) is.null(value) || identical(value, "") || (is.numeric(value) && is.na(value))

# 3-factor second-order model on the Reliability example data, with one crossloading
# item (Question_08 loads on both Factor 1 and Factor 2). Three group factors rather than two,
# because the second-order model identifies the general factor only from the correlations among
# the group factors: two of them leave omega_h determined up to a product and therefore arbitrary.
f1 <- paste0("Question_", sprintf("%02d", 1:8))
f2 <- paste0("Question_", sprintf("%02d", 8:15))
f3 <- paste0("Question_", sprintf("%02d", 16:23))

options <- analysisOptions("reliabilityMultidimensionalBayesian")
options$factors <- list(
  list(indicators = f1, name = "Factor1", title = "Factor 1"),
  list(indicators = f2, name = "Factor2", title = "Factor 2"),
  list(indicators = f3, name = "Factor3", title = "Factor 3")
)
options$modelType <- "secondOrder"
# scale coefficients are always displayed; item statistics are opt-in
options$itemRestCorrelation <- TRUE
options$probabilityTable <- TRUE
options$probabilityTableLowerBound <- 0.7
options$probabilityTableUpperBound <- 0.9
options$samples <- 200
options$burnin <- 50
options$chains <- 2
options$rHat <- TRUE
options$setSeed <- TRUE
options$seed <- 1
options$fitMeasures <- TRUE
set.seed(1)
results <- runAnalysis("reliabilityMultidimensionalBayesian", testthat::test_path("Reliability.csv"), options, makeTests = FALSE)

test_that("Analysis completes without errors", {
  expect_equal(results[["status"]], "complete")
})

test_that("Bayesian Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
    list("McDonald's <unicode><unicode>", 0.780380795351946, 0.767652027520672,
         1.01486425499288, 0.793523069431538, "McDonald's <unicode><unicode>",
         0.763660439221053, 0.749833654885959, 1.02192670654188, 0.77731844325575,
         "Average interitem correlation", 0.130074006470925, "", "",
         "", "Mean", 61.437183975107, "", "", "", "SD", 9.01983558246063,
         "", "", ""))
})

test_that("Bayesian Individual Item Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
    list("Question_01", 0.491798910912644, "Question_02", -0.105371122635483,
         "Question_03", -0.434761937472932, "Question_04", 0.533243866223406,
         "Question_05", 0.453605309151933, "Question_06", 0.477809305171136,
         "Question_07", 0.559884251471989, "Question_08", 0.493112167091624,
         "Question_09", -0.0811768317813592, "Question_10", 0.345790483737811,
         "Question_11", 0.540473158732128, "Question_12", 0.518535898276985,
         "Question_13", 0.558606070855461, "Question_14", 0.528139241251555,
         "Question_15", 0.457047628630301, "Question_16", 0.524877464899673,
         "Question_17", 0.568384535026814, "Question_18", 0.578263548919627,
         "Question_19", -0.247956846021939, "Question_20", 0.265420749483938,
         "Question_21", 0.514201155527712, "Question_22", -0.120800284171491,
         "Question_23", -0.0127987366827629))
})

test_that("Probability table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_probabilityTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
    list("McDonald's <unicode><unicode>", 1, "McDonald's <unicode><unicode>", 1))
})

test_that("Fit measures table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_fitTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
    list("Point estimate", 4503.08026459505, 0.0880965067072958, 0.0628829222721198,
         "90% CI lower bound", "", 0.0877595042082952, 0.0639588533395291,
         "90% CI upper bound", "", 0.0884781857435831, 0.0683775484070531,
         "Relative to cutoff", "", 0, ""))
})


# correlated-factors model: McDonald's omega_h is undefined and must be dropped with a footnote
optionsCorr <- options
optionsCorr$modelType <- "correlated"
set.seed(1)
resultsCorr <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", optionsCorr, makeTests = FALSE)

test_that("Correlated model omits omega_h and adds a footnote", {
  scaleTable   <- resultsCorr[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  coefficients <- vapply(scaleTable[["data"]], function(x) x[["coefficient"]], character(1))
  expect_false(any(grepl("ωₕ", coefficients)))   # no McDonald's omega_h row
  expect_true(length(scaleTable[["footnotes"]]) >= 1)
})


# bi-factor model: regression test, previously crashed in Bayesrel when param.out = TRUE
# (psis array sized without the g-factor). No crossloading: Bayesrel rejects those for bi-factor models.
optionsBif <- options
optionsBif$modelType <- "biFactor"
optionsBif$factors <- list(
  list(indicators = paste0("Question_", sprintf("%02d", 1:12)),  name = "Factor1", title = "Factor 1"),
  list(indicators = paste0("Question_", sprintf("%02d", 13:23)), name = "Factor2", title = "Factor 2")
)
set.seed(1)
resultsBif <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", optionsBif, makeTests = FALSE)

test_that("Bi-factor model runs and reports both omegas", {
  expect_equal(resultsBif[["status"]], "complete")
  scaleTable   <- resultsBif[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  coefficients <- vapply(scaleTable[["data"]], function(x) x[["coefficient"]], character(1))
  expect_true(any(grepl("ωₜ", coefficients)))
  expect_true(any(grepl("ωₕ", coefficients)))
  ests <- vapply(scaleTable[["data"]][grepl("ω", coefficients)], function(x) x[["estimate"]], numeric(1))
  expect_true(all(is.finite(ests) & ests > 0 & ests <= 1))
})


# omega-if-item-deleted: per-item refit. Use 3 factors x 3 items so dropping an item leaves valid
# (2-item) factors, every item yields a refit value, and the general factor stays identified.
optionsDel <- analysisOptions("reliabilityMultidimensionalBayesian")
optionsDel$factors <- list(
  list(indicators = paste0("Question_", sprintf("%02d", 1:3)), name = "Factor1", title = "Factor 1"),
  list(indicators = paste0("Question_", sprintf("%02d", 4:6)), name = "Factor2", title = "Factor 2"),
  list(indicators = paste0("Question_", sprintf("%02d", 7:9)), name = "Factor3", title = "Factor 3")
)
optionsDel$modelType        <- "secondOrder"
optionsDel$itemDroppedOmegaT <- TRUE
optionsDel$itemDroppedOmegaH <- TRUE
optionsDel$samples <- 100
optionsDel$burnin  <- 30
optionsDel$chains  <- 2
optionsDel$setSeed   <- TRUE
optionsDel$seed      <- 1
set.seed(1)
resultsDel <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", optionsDel, makeTests = FALSE)

test_that("Omega-if-item-deleted produces a populated item table", {
  itemTable <- resultsDel[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  expect_equal(length(itemTable), 9L)                                   # one row per item
  omtDropped <- vapply(itemTable, function(x) x[["omegaT"]], numeric(1))
  expect_true(all(is.finite(omtDropped)))                              # every item refit succeeded
})

test_that("Omega-if-item-deleted reports credible intervals bracketing the point estimate", {
  itemTable <- resultsDel[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  for (coefficient in c("omegaT", "omegaH")) {
    est   <- vapply(itemTable, function(x) x[[coefficient]],                    numeric(1))
    lower <- vapply(itemTable, function(x) x[[paste0(coefficient, "Lower")]],   numeric(1))
    upper <- vapply(itemTable, function(x) x[[paste0(coefficient, "Upper")]],   numeric(1))
    expect_true(all(is.finite(c(lower, upper))), label = coefficient)
    expect_true(all(lower <= est & est <= upper), label = coefficient)
    expect_true(all(lower >= 0 & upper <= 1), label = coefficient)
  }
})


# plots: posterior densities (prior displayed, shaded probability region, fixed x-range),
# traceplots, and the posterior predictive check. The scale table anchors the chains numerically,
# so a plot snapshot failure with a passing table points at rendering, not sampling.
# This block keeps two group factors: it tests rendering rather than the coefficients, and the
# snapshots stay comparable across changes to the analysis. With two group factors omega_h is
# unidentified and therefore not drawn, so only the omega_t plots are tested here; the omega_h
# plots are tested further down on three group factors.
optionsPlots <- analysisOptions("reliabilityMultidimensionalBayesian")
optionsPlots$factors <- list(
  list(indicators = paste0("Question_", sprintf("%02d", 1:4)), name = "Factor1", title = "Factor 1"),
  list(indicators = paste0("Question_", sprintf("%02d", 5:8)), name = "Factor2", title = "Factor 2")
)
optionsPlots$samples <- 100
optionsPlots$burnin  <- 30
optionsPlots$chains  <- 2
optionsPlots$setSeed <- TRUE
optionsPlots$seed    <- 1
# Retain the effective priors used when these plots were recorded.
optionsPlots$igScaleManifest <- 2
optionsPlots$igShapeLatent   <- 1
optionsPlots$igShapeGFactor  <- 1
optionsPlots$igScaleGFactor  <- 0.5
optionsPlots$posteriorPlot               <- TRUE
optionsPlots$posteriorPlotFixedRange     <- TRUE
optionsPlots$posteriorPlotPriorDisplayed <- TRUE
optionsPlots$posteriorPlotShaded         <- TRUE
optionsPlots$probabilityTable            <- TRUE
optionsPlots$tracePlot                   <- TRUE
optionsPlots$posteriorPredictiveCheck    <- TRUE
set.seed(1)
resultsPlots <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", optionsPlots, makeTests = FALSE)

test_that("Bayesian Scale Reliability Statistics table anchors the plot run", {
  table <- resultsPlots[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
    list("McDonald's <unicode><unicode>", 0.578143408799999, 0.556397832369372,
         0.59545593378841, "McDonald's <unicode><unicode>", "", "", "",
         "Average interitem correlation", 0.101362519780686, "", "", "Mean",
         19.4791909762738, "", "", "SD", 3.57246477368688, "", ""))
})

test_that("Posterior plot omega_t matches", {
  plotName <- resultsPlots[["results"]][["stateContainer"]][["collection"]][["stateContainer_posteriorPlots"]][["collection"]][["stateContainer_posteriorPlots_omegaT"]][["data"]]
  testPlot <- resultsPlots[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "posterior-omega-t")
})

test_that("Traceplot omega_t matches", {
  plotName <- resultsPlots[["results"]][["stateContainer"]][["collection"]][["stateContainer_tracePlots"]][["collection"]][["stateContainer_tracePlots_omegaT"]][["data"]]
  testPlot <- resultsPlots[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "trace-omega-t")
})

# omega_h is drawn once the general factor is identified, i.e. from three group factors on
optionsPlotsH <- optionsPlots
optionsPlotsH$factors <- c(optionsPlots$factors, list(
  list(indicators = paste0("Question_", sprintf("%02d", 9:12)), name = "Factor3", title = "Factor 3")))
optionsPlotsH$posteriorPredictiveCheck <- FALSE
set.seed(1)
resultsPlotsH <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", optionsPlotsH, makeTests = FALSE)

test_that("Posterior plot omega_h matches", {
  plotName <- resultsPlotsH[["results"]][["stateContainer"]][["collection"]][["stateContainer_posteriorPlots"]][["collection"]][["stateContainer_posteriorPlots_omegaH"]][["data"]]
  testPlot <- resultsPlotsH[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "posterior-omega-h-three-factors")
})

test_that("Traceplot omega_h matches", {
  plotName <- resultsPlotsH[["results"]][["stateContainer"]][["collection"]][["stateContainer_tracePlots"]][["collection"]][["stateContainer_tracePlots_omegaH"]][["data"]]
  testPlot <- resultsPlotsH[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "trace-omega-h-three-factors")
})

test_that("Posterior predictive check plot matches", {
  plotName <- resultsPlots[["results"]][["stateContainer"]][["collection"]][["stateContainer_ppcPlot"]][["data"]]
  testPlot <- resultsPlots[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "posterior-predictive-check")
})


# missing values: debMiss30 has 30% missing observations; run both Bayesian imputation and
# listwise deletion
optionsMiss <- analysisOptions("reliabilityMultidimensionalBayesian")
optionsMiss$factors <- list(
  list(indicators = c("contNormal", "contcor1"), name = "Factor1", title = "Factor 1"),
  list(indicators = c("contcor2", "debMiss30"), name = "Factor2", title = "Factor 2"),
  list(indicators = c("contGamma", "contOutlier"), name = "Factor3", title = "Factor 3")
)
optionsMiss$samples <- 100
optionsMiss$burnin  <- 30
optionsMiss$chains  <- 2
optionsMiss$setSeed <- TRUE
optionsMiss$seed    <- 1
optionsMiss$itemRestCorrelation <- TRUE
optionsMiss$naAction <- "imputation"
set.seed(1)
resultsMissImp <- runAnalysis("reliabilityMultidimensionalBayesian", "test.csv", optionsMiss, makeTests = FALSE)

test_that("Missing data with Bayesian imputation: scale table matches", {
  table <- resultsMissImp[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
    list("McDonald's <unicode><unicode>", 0.0189590941784241, 0.000798584526943168,
         0.0702009240352086, "McDonald's <unicode><unicode>", 0.0120369346226752,
         2.23975488394815e-06, 0.0483277687344087, "Average interitem correlation",
         0.036435948452956, "", "", "Mean", 10.1825294300143, "", "", "SD",
         24.5540789060966, "", ""))
})

# sum and rest scores exist only for complete rows, so under imputation the scale mean and SD and
# the item-rest correlations equal the listwise ones below; a missing item used to count as 0
# (jasp-issues#4726)
test_that("Missing data with Bayesian imputation: item-rest correlations match", {
  table <- resultsMissImp[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
    list("contNormal", -0.151944850496581, "contcor1", -0.0815927556893976,
         "contcor2", 0.0398453253170278, "debMiss30", 0.0260155552428289,
         "contGamma", 0.167208636470416, "contOutlier", 0.0343903439383511))
})

optionsMiss$naAction <- "listwise"
optionsMiss$posteriorPredictiveCheck <- TRUE
set.seed(1)
resultsMissLw <- runAnalysis("reliabilityMultidimensionalBayesian", "test.csv", optionsMiss, makeTests = FALSE)

test_that("Missing data with listwise deletion: scale table matches", {
  table <- resultsMissLw[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
    list("McDonald's <unicode><unicode>", 0.426627479189726, 0.000971124661888752,
         0.866516604110888, "McDonald's <unicode><unicode>", 0.115473157146952,
         8.82837127962123e-06, 0.342923833184272, "Average interitem correlation",
         0.0435069256927236, "", "", "Mean", 10.1825294300143, "", "", "SD",
         24.5540789060966, "", ""))
})

# listwise deletion must restrict the item-rest correlations to the complete cases the fit used
# (70 of 100 rows are complete)
test_that("Missing data with listwise deletion: item-rest correlations use complete cases", {
  table <- resultsMissLw[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
    list("contNormal", -0.151944850496581, "contcor1", -0.0815927556893976,
         "contcor2", 0.0398453253170278, "debMiss30", 0.0260155552428289,
         "contGamma", 0.167208636470416, "contOutlier", 0.0343903439383511))
})

# the synthetic datasets in the PPC must have as many rows as the fit had complete cases (70, not
# 100); simulating with the full row count shrinks the eigenvalue bands by roughly 15%
test_that("Missing data with listwise deletion: posterior predictive check uses the complete-case n", {
  plotName <- resultsMissLw[["results"]][["stateContainer"]][["collection"]][["stateContainer_ppcPlot"]][["data"]]
  ppcFrame <- resultsMissLw[["state"]][["figures"]][[plotName]][["obj"]][["data"]]
  expect_equal(ppcFrame[["eigen_value"]],
               c(579.294364694806, 11.0000135411597, 2.68537227911255,
                 1.67302612601514, 1.20324526241216, 0.267431151515681))
  expect_equal(ppcFrame[["eigen_sim_low"]],
               c(363.471299373054, 7.02188419919264, 1.82185421793439,
                 0.983610780847429, 0.650563551823208, 0.296993606521272))
  expect_equal(ppcFrame[["eigen_sim_up"]],
               c(821.562632620245, 16.9772427372411, 4.0591232914619,
                 2.04282032236123, 1.34159832204768, 0.949330504570916))
})

# listwise deletion can leave too few rows to analyse even when every column on its own has enough
# observations, so the data checks must run on the complete cases rather than on all rows
test_that("Listwise deletion with too few complete cases is rejected", {
  optionsFew <- analysisOptions("reliabilityMultidimensionalBayesian")
  optionsFew$factors <- list(
    list(indicators = c("i1", "i2"), name = "Factor1", title = "Factor 1"),
    list(indicators = c("i3", "i4"), name = "Factor2", title = "Factor 2")
  )
  optionsFew$samples  <- 100
  optionsFew$burnin   <- 20
  optionsFew$chains   <- 2
  optionsFew$setSeed  <- TRUE
  optionsFew$seed     <- 1
  optionsFew$naAction <- "listwise"

  set.seed(7)
  n  <- 30
  dt <- data.frame(i1 = rnorm(n), i2 = rnorm(n), i3 = rnorm(n), i4 = rnorm(n))
  dt$i1[1:10]  <- NA   # every column keeps at least 20 observations,
  dt$i2[11:18] <- NA   # but only two rows are complete
  dt$i3[19:24] <- NA
  dt$i4[25:28] <- NA
  expect_equal(sum(complete.cases(dt)), 2)

  resultsFew <- runAnalysis("reliabilityMultidimensionalBayesian", dt, optionsFew, makeTests = FALSE)
  expect_equal(resultsFew[["status"]], "validationError")
  expect_match(resultsFew[["results"]][["errorMessage"]], "Number of observations")
})

# a factor with a single indicator is under-identified; the model must not be handed to Bayesrel,
# which would stop with an opaque "invalid 'n' argument"
test_that("A factor with only one indicator leaves the analysis not ready", {
  optionsOne <- analysisOptions("reliabilityMultidimensionalBayesian")
  optionsOne$factors <- list(
    list(indicators = c("Question_01", "Question_02"), name = "Factor1", title = "Factor 1"),
    list(indicators = c("Question_03", "Question_04"), name = "Factor2", title = "Factor 2"),
    list(indicators = c("Question_05"),                name = "Factor3", title = "Factor 3")
  )
  optionsOne$samples <- 100
  optionsOne$burnin  <- 20
  optionsOne$chains  <- 2
  optionsOne$setSeed <- TRUE
  optionsOne$seed    <- 1

  resultsOne <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", optionsOne,
                            makeTests = FALSE)
  expect_equal(resultsOne[["status"]], "complete")

  scaleTable <- resultsOne[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  expect_null(scaleTable[["error"]])
  footnotes <- vapply(scaleTable[["footnotes"]], function(f) f[["text"]], character(1))
  expect_true(any(grepl("at least two factors with at least two items", footnotes)))
})

# with pairwise deletion the covariance matrix need not be positive semi-definite, so an observed
# eigenvalue can be negative; the y-axis must still show it instead of clipping it away
test_that("Posterior predictive check keeps observed eigenvalues inside the plot range", {
  optionsNeg <- analysisOptions("reliabilityMultidimensionalBayesian")
  optionsNeg$factors <- list(
    list(indicators = c("i1", "i2"), name = "Factor1", title = "Factor 1"),
    list(indicators = c("i3", "i4"), name = "Factor2", title = "Factor 2")
  )
  optionsNeg$samples  <- 200
  optionsNeg$burnin   <- 50
  optionsNeg$chains   <- 2
  optionsNeg$setSeed  <- TRUE
  optionsNeg$seed     <- 1
  optionsNeg$naAction <- "imputation"
  optionsNeg$posteriorPredictiveCheck <- TRUE

  set.seed(2)
  n  <- 80
  a  <- rnorm(n)
  dt <- data.frame(i1 =  a + rnorm(n, sd = .3), i2 =  a + rnorm(n, sd = .3),
                   i3 = -a + rnorm(n, sd = .3), i4 =  a + rnorm(n, sd = .3))
  dt$i1[1:20]  <- NA   # staggered missingness, so no two columns share the same respondents
  dt$i2[21:40] <- NA
  dt$i3[41:55] <- NA
  dt$i4[56:70] <- NA

  resultsNeg <- runAnalysis("reliabilityMultidimensionalBayesian", dt, optionsNeg, makeTests = FALSE)
  plotName   <- resultsNeg[["results"]][["stateContainer"]][["collection"]][["stateContainer_ppcPlot"]][["data"]]
  ppcPlot    <- resultsNeg[["state"]][["figures"]][[plotName]][["obj"]]
  ppcFrame   <- ppcPlot[["data"]]

  expect_lt(min(ppcFrame[["eigen_value"]]), 0)   # the case that used to be clipped at zero
  yLimits <- ggplot2::layer_scales(ppcPlot)$y$get_limits()
  expect_true(all(ppcFrame[["eigen_value"]] >= yLimits[1] & ppcFrame[["eigen_value"]] <= yLimits[2]))
})


# reverse-scaled items: Question_02 is recoded before the analysis and flagged in a footnote
optionsRev <- analysisOptions("reliabilityMultidimensionalBayesian")
optionsRev$factors <- list(
  list(indicators = paste0("Question_", sprintf("%02d", 1:4)),  name = "Factor1", title = "Factor 1"),
  list(indicators = paste0("Question_", sprintf("%02d", 5:8)),  name = "Factor2", title = "Factor 2"),
  list(indicators = paste0("Question_", sprintf("%02d", 9:12)), name = "Factor3", title = "Factor 3")
)
optionsRev$samples <- 100
optionsRev$burnin  <- 30
optionsRev$chains  <- 2
optionsRev$setSeed <- TRUE
optionsRev$seed    <- 1
optionsRev$reverseScaledItems  <- "Question_02"
optionsRev$itemRestCorrelation <- TRUE
set.seed(1)
resultsRev <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", optionsRev, makeTests = FALSE)

test_that("Reverse-scaled item: scale table matches", {
  table <- resultsRev[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
    list("McDonald's <unicode><unicode>", 0.67915750698157, 0.661794486190298,
         0.699260356597357, "McDonald's <unicode><unicode>", 0.645944223046968,
         0.622363192394322, 0.670197333028663, "Average interitem correlation",
         0.131480124530591, "", "", "Mean", 32.7740178918709, "", "",
         "SD", 5.08869596388986, "", ""))
})

test_that("Reverse-scaled item: item-rest correlations match and footnote is shown", {
  itemTable <- resultsRev[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  jaspTools::expect_equal_tables(itemTable[["data"]],
    list("Question_01", 0.449010913838358, "Question_02", 0.0490884658992861,
         "Question_03", -0.469882320342349, "Question_04", 0.497239560605097,
         "Question_05", 0.450668111762472, "Question_06", 0.442440207570404,
         "Question_07", 0.521075744378894, "Question_08", 0.465121574342944,
         "Question_09", -0.167026025243398, "Question_10", 0.339092272012501,
         "Question_11", 0.518948633030988, "Question_12", 0.456211948190079))
  footnotes <- vapply(itemTable[["footnotes"]], function(f) f[["text"]], character(1))
  expect_true(any(grepl("reverse", footnotes, ignore.case = TRUE)))
})


# cross-loadings with the bi-factor model. Sampling of cross-loaded items is already covered by the
# main fixture at the top of this file (Question_12 loads on both factors); Bayesrel refuses them for
# the bi-factor model, and the analysis reports that before the sampler is started.
test_that("Cross-loaded item is rejected by the bi-factor model with a clear error", {
  opts <- options
  opts$modelType <- "biFactor"
  set.seed(1)
  res <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", opts, makeTests = FALSE)
  scaleTable <- res[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  expect_match(scaleTable[["error"]][["errorMessage"]], "bi-factor model does not support")
})


# The second-order model with two group factors identifies the general factor's loadings only up
# to their product. A proper prior still yields a proper posterior for omega_h, so the coefficient
# would look like an ordinary result while being driven by the prior rather than the data; it is
# therefore left empty in every output element, as in the frequentist analysis. Only the scale
# table keeps the omega_h row, with a footnote saying why; the probability and item tables leave
# its cells empty, and the posterior and trace plots are not drawn.
optionsUnid <- analysisOptions("reliabilityMultidimensionalBayesian")
optionsUnid$factors <- list(
  list(indicators = paste0("Question_", sprintf("%02d", 1:5)),  name = "Factor1", title = "Factor 1"),
  list(indicators = paste0("Question_", sprintf("%02d", 6:10)), name = "Factor2", title = "Factor 2"))
optionsUnid$modelType        <- "secondOrder"
optionsUnid$samples          <- 200
optionsUnid$burnin           <- 50
optionsUnid$chains           <- 2
optionsUnid$setSeed          <- TRUE
optionsUnid$seed             <- 1
optionsUnid$probabilityTable <- TRUE
optionsUnid$posteriorPlot    <- TRUE
optionsUnid$tracePlot        <- TRUE
optionsUnid$itemDroppedOmegaT <- TRUE
optionsUnid$itemDroppedOmegaH <- TRUE
set.seed(1)
resultsUnid <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", optionsUnid,
                           makeTests = FALSE)
collectionUnid <- resultsUnid[["results"]][["stateContainer"]][["collection"]]

test_that("Second-order model with two group factors leaves omega_h empty and says why", {
  scaleTable   <- collectionUnid[["stateContainer_scaleTable"]]
  coefficients <- vapply(scaleTable[["data"]], function(x) x[["coefficient"]], character(1))

  expect_true(any(grepl("ωₜ", coefficients)))
  omegaH <- Filter(function(x) grepl("ωₕ", x[["coefficient"]]), scaleTable[["data"]])
  expect_equal(length(omegaH), 1)
  for (cell in c("estimate", "lower", "upper"))
    expect_true(isBlank(omegaH[[1]][[cell]]))

  notes <- paste(vapply(scaleTable[["footnotes"]], function(x) x[["text"]], character(1)), collapse = " ")
  expect_true(grepl("up to their product", notes))
})

test_that("Unidentified omega_h stays empty in the other outputs, without further footnotes", {
  probTable <- collectionUnid[["stateContainer_probabilityTable"]]
  expect_true(isBlank(Filter(function(x) grepl("ωₕ", x[["coefficient"]]), probTable[["data"]])[[1]][["posterior"]]))
  expect_true(all(vapply(Filter(function(x) grepl("ωₜ", x[["coefficient"]]), probTable[["data"]]),
                         function(x) is.finite(x[["posterior"]]), logical(1))))

  itemTable <- collectionUnid[["stateContainer_itemTable"]]
  expect_true(all(vapply(itemTable[["data"]], function(x) isBlank(x[["omegaH"]]), logical(1))))
  expect_true(all(vapply(itemTable[["data"]], function(x) is.finite(x[["omegaT"]]), logical(1))))

  notes <- paste(vapply(c(probTable[["footnotes"]], itemTable[["footnotes"]]), function(x) x[["text"]], character(1)),
                 collapse = " ")
  expect_false(grepl("Empty cells", notes))
  expect_false(grepl("up to their product", notes))

  for (plots in c("stateContainer_posteriorPlots", "stateContainer_tracePlots")) {
    plotNames <- names(collectionUnid[[plots]][["collection"]])
    expect_equal(plotNames, paste0(plots, "_omegaT"))
  }
})

test_that("Three group factors drop the identification warning", {
  optionsIdent <- optionsUnid
  optionsIdent$factors <- c(optionsUnid$factors, list(
    list(indicators = paste0("Question_", sprintf("%02d", 11:15)), name = "Factor3", title = "Factor 3")))
  set.seed(1)
  resultsIdent <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", optionsIdent,
                              makeTests = FALSE)
  scaleTable <- resultsIdent[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  notes      <- paste(vapply(scaleTable[["footnotes"]], function(x) x[["text"]], character(1)), collapse = " ")
  expect_false(grepl("up to their product", notes))
})

# a missing item must never count as 0 in a sum or rest score (jasp-issues#4726)
test_that("Scale SD and item-rest correlations ignore incomplete rows", {
  missingAsZeroData <- data.frame(a1 = c(3, 4, 4, 3, 4, 4, 5, 5, 2, 5, 3, 2),
                                  a2 = c(3, NA, 5, 3, 4, 3, NA, 6, 3, 6, 3, 3),
                                  a3 = c(4, 4, 4, 3, 5, 4, 5, 5, 3, 4, 3, 4),
                                  b1 = c(2, 3, 4, 2, 4, 3, 5, 4, 2, 5, 3, 2),
                                  b2 = c(3, 3, 5, 2, 4, 3, 4, 5, 2, 4, 2, 3),
                                  b3 = c(2, 4, 4, 3, 5, 3, 5, 4, 3, 5, 3, 2))
  optionsMis <- analysisOptions("reliabilityMultidimensionalBayesian")
  optionsMis$factors <- list(list(indicators = c("a1", "a2", "a3"), name = "Factor1", title = "Factor 1"),
                             list(indicators = c("b1", "b2", "b3"), name = "Factor2", title = "Factor 2"))
  optionsMis$itemRestCorrelation <- TRUE
  optionsMis$samples             <- 100
  optionsMis$burnin              <- 30
  optionsMis$chains              <- 2
  optionsMis$setSeed             <- TRUE
  set.seed(1)
  resultsMis <- runAnalysis("reliabilityMultidimensionalBayesian", missingAsZeroData, optionsMis, makeTests = FALSE)

  complete  <- missingAsZeroData[complete.cases(missingAsZeroData), ]
  scaleData <- resultsMis[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  scaleSd   <- Filter(function(x) x[["coefficient"]] == "SD", scaleData)[[1]][["estimate"]]
  expect_equal(scaleSd, sd(rowSums(complete)), tolerance = 1e-10)  # 5.744

  itemData <- resultsMis[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  restCor  <- vapply(itemData, function(x) x[["itemRestCorrelation"]], numeric(1))
  expect_equal(restCor, vapply(1:6, function(i) cor(complete[, i], rowSums(complete[, -i])), numeric(1)),
               tolerance = 1e-10)  # a1: 0.8850
})

test_that("Imputation with no complete rows reports B-SRMR and leaves likelihood-based indices blank", {
  set.seed(4726)
  factorScore    <- rnorm(40)
  plannedMissing <- as.data.frame(sapply(1:6, function(j) factorScore + rnorm(40, sd = 0.7)))
  names(plannedMissing) <- c("a1", "a2", "a3", "b1", "b2", "b3")
  for (i in 1:40) plannedMissing[i, (i %% 6) + 1] <- NA
  optionsPm <- analysisOptions("reliabilityMultidimensionalBayesian")
  optionsPm$factors <- list(list(indicators = c("a1", "a2", "a3"), name = "Factor1", title = "Factor 1"),
                            list(indicators = c("b1", "b2", "b3"), name = "Factor2", title = "Factor 2"))
  optionsPm$itemRestCorrelation <- TRUE
  optionsPm$fitMeasures         <- TRUE
  optionsPm$setSeed             <- TRUE
  optionsPm$samples             <- 100
  optionsPm$burnin              <- 30
  optionsPm$chains              <- 2
  resultsPm <- runAnalysis("reliabilityMultidimensionalBayesian", plannedMissing, optionsPm, view = FALSE, makeTests = FALSE)
  expect_identical(resultsPm[["status"]], "complete")

  scaleTable <- resultsPm[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  scoreRows  <- Filter(function(x) x[["coefficient"]] %in% c("Mean", "SD"), scaleTable[["data"]])
  expect_length(scoreRows, 2)
  expect_true(all(vapply(scoreRows, function(x) identical(x[["estimate"]], ""), logical(1))))
  expect_true(any(grepl("only 0 of 40 are complete", vapply(scaleTable[["footnotes"]], `[[`, "", "text"))))
  itemRows <- resultsPm[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  expect_true(all(vapply(itemRows, function(x) identical(x[["itemRestCorrelation"]], ""), logical(1))))

  fitTable <- resultsPm[["results"]][["stateContainer"]][["collection"]][["stateContainer_fitTable"]]
  fitRows  <- fitTable[["data"]]
  expect_length(fitRows, 3L)
  expect_true(all(vapply(fitRows, function(x) isBlank(x[["lr"]]) && isBlank(x[["rmsea"]]), logical(1))))
  expect_true(all(vapply(fitRows, function(x) is.finite(x[["srmr"]]), logical(1))))
  expect_match(fitTable[["footnotes"]][[1]][["text"]], "unavailable with Bayesian imputation")
})

test_that("Listwise fit measures agree with fitting the complete cases directly", {
  opts <- optionsDel
  dataset <- read.csv(testthat::test_path("Reliability.csv"))
  selected <- unlist(lapply(opts$factors, `[[`, "indicators"), use.names = FALSE)
  dataset <- dataset[complete.cases(dataset[, selected]), selected]
  dataset[seq(1, nrow(dataset), by = 4), selected[1]] <- NA_real_
  opts$naAction <- "listwise"
  opts$fitMeasures <- TRUE
  opts$itemDroppedOmegaT <- FALSE
  opts$itemDroppedOmegaH <- FALSE
  resultsListwise <- runAnalysis("reliabilityMultidimensionalBayesian", dataset, opts, view = FALSE, makeTests = FALSE)
  resultsComplete <- runAnalysis("reliabilityMultidimensionalBayesian", dataset[complete.cases(dataset), ],
                                 opts, view = FALSE, makeTests = FALSE)
  tables <- function(result) result[["results"]][["stateContainer"]][["collection"]]
  listwiseFit <- tables(resultsListwise)[["stateContainer_fitTable"]]
  expect_true(is.finite(listwiseFit[["data"]][[1]][["lr"]]))
  expect_equal(listwiseFit[["data"]], tables(resultsComplete)[["stateContainer_fitTable"]][["data"]])
})

test_that("Two-item bi-factor groups are rejected in full and item-dropped fits", {
  opts <- optionsDel
  opts$modelType <- "biFactor"
  opts$factors[[2]][["indicators"]] <- paste0("Question_", sprintf("%02d", 4:7))
  opts$factors[[3]][["indicators"]] <- paste0("Question_", sprintf("%02d", 8:11))
  resultsThree <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", opts, view = FALSE, makeTests = FALSE)
  tables <- resultsThree[["results"]][["stateContainer"]][["collection"]]
  expect_true(is.finite(tables[["stateContainer_scaleTable"]][["data"]][[1]][["estimate"]]))
  itemTable <- tables[["stateContainer_itemTable"]]
  rows <- itemTable[["data"]]
  expect_true(all(vapply(rows[1:3], function(x) isBlank(x[["omegaT"]]) && isBlank(x[["omegaH"]]), logical(1))))
  expect_true(all(vapply(rows[4:11], function(x) is.finite(x[["omegaT"]]), logical(1))))
  expect_match(itemTable[["footnotes"]][[1]][["text"]], "fewer than three items")

  opts$factors[[1]][["indicators"]] <- opts$factors[[1]][["indicators"]][1:2]
  resultsTwo <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", opts, view = FALSE, makeTests = FALSE)
  scaleTable <- resultsTwo[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  expect_match(scaleTable[["error"]][["errorMessage"]], "at least three items per group factor")
  expect_length(scaleTable[["data"]], 0L)
})

test_that("Bayesian multidimensional fits pass the specified inverse-gamma priors to the sampler", {
  opts <- optionsDel
  opts$igScaleManifest <- 4
  opts$igShapeLatent <- 3
  opts$igShapeGFactor <- 5
  opts$igScaleGFactor <- 0.75
  vars <- unlist(lapply(opts$factors, `[[`, "indicators"), use.names = FALSE)
  dataset <- read.csv(testthat::test_path("Reliability.csv"))[, vars]
  invisible(capture.output(fit <- jaspReliability:::.multiDimFitOmega(dataset, opts, function() {})))
  expect_equal(fit[["prior_params"]][c("b0", "c0", "p0", "R0")], list(b0 = 4, c0 = 3, p0 = 10, R0 = 1.5))
})

test_that("Two three-item groups are rejected in full and item-dropped bi-factor fits", {
  opts <- optionsDel
  opts$modelType <- "biFactor"
  opts$factors <- opts$factors[1:2]
  collection <- function(result) result[["results"]][["stateContainer"]][["collection"]]
  short <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", opts, view = FALSE)
  expect_match(collection(short)[["stateContainer_scaleTable"]][["error"]][["errorMessage"]], "at least four items")

  opts$factors[[2]][["indicators"]] <- c(opts$factors[[2]][["indicators"]], "Question_07")
  longer <- runAnalysis("reliabilityMultidimensionalBayesian", "Reliability.csv", opts, view = FALSE)
  tables <- collection(longer)
  expect_true(is.finite(tables[["stateContainer_scaleTable"]][["data"]][[1]][["estimate"]]))
  item <- tables[["stateContainer_itemTable"]]
  expect_true(all(vapply(item[["data"]], function(row) isBlank(row[["omegaT"]]) && isBlank(row[["omegaH"]]), logical(1))))
  expect_match(item[["footnotes"]][[1]][["text"]], "both groups.*three items")
})

test_that("Predictive check explains missing item overlap and preserves omega estimates", {
  opts <- optionsDel
  opts$itemDroppedOmegaT <- FALSE
  opts$itemDroppedOmegaH <- FALSE
  opts$fitMeasures <- TRUE
  opts$posteriorPredictiveCheck <- TRUE
  variables <- unlist(lapply(opts$factors, `[[`, "indicators"), use.names = FALSE)
  dataset <- read.csv(testthat::test_path("Reliability.csv"))[, variables]
  dataset <- head(dataset[complete.cases(dataset), ], 120)
  dataset[1:60, 1] <- NA
  dataset[61:120, 9] <- NA
  results <- runAnalysis("reliabilityMultidimensionalBayesian", dataset, opts, view = FALSE)
  tables <- results[["results"]][["stateContainer"]][["collection"]]
  expect_identical(results[["status"]], "complete")
  expect_true(is.finite(tables[["stateContainer_scaleTable"]][["data"]][[1]][["estimate"]]))
  expect_match(tables[["stateContainer_fitTable"]][["error"]][["errorMessage"]], "paired observations")
  expect_match(tables[["stateContainer_ppcPlot"]][["error"]][["errorMessage"]], "paired observations")
})
