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
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list(0.590410772412584, 0.601267685347127, 0.499746429932828, 2.47877140395024,
                                      0.781401765957935, 0.722847443345244, 0.729317086131165, 0.649992231778526,
                                      2.67948717948718, 0.904441992620488, 0.855284114277903, 0.857366486915203,
                                      0.762266302693691, 2.88020295502412, 1.07383333365897, "asrm_1",
                                      0.607066121073447, 0.611182594693247, 0.475168884559224, 2.40584963440731,
                                      0.715913141676863, 0.731880726916123, 0.734730750315596, 0.630980009291163,
                                      2.58974358974359, 0.828641470508619, 0.856695332758799, 0.858278905937945,
                                      0.748422870116717, 2.77363754507987, 0.983836265835256, "asrm_2",
                                      0.697511924639158, 0.705239284978459, 0.233284698172959, 1.74991096107246,
                                      0.773970709653438, 0.793001084660615, 0.797208661700744, 0.433320479366847,
                                      1.94871794871795, 0.895840835489655, 0.888490244682072, 0.889178038423029,
                                      0.598171292118922, 2.14752493636344, 1.06362128102266, "asrm_3",
                                      0.644062273806467, 0.663149641165271, 0.336262234815853, 2.27675483504211,
                                      0.719376699106489, 0.765425655300394, 0.77443685066795, 0.519890282401405,
                                      2.46153846153846, 0.832650402814226, 0.886789036794321, 0.885724060170629,
                                      0.665435729129832, 2.64632208803482, 0.988596023981458, "asrm_4",
                                      0.591511112232894, 0.611205509225008, 0.46192077618739, 2.64223013295526,
                                      0.843801741639071, 0.73282849740501, 0.742662751599646, 0.620653571262307,
                                      2.85897435897436, 0.97666752473882, 0.874145882577127, 0.874119993974284,
                                      0.74086071394996, 3.07571858499345, 1.15958585793662, "asrm_5"
                                 ))
})

test_that("Frequentist Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list("Cronbach's <unicode>", 0.789985434486178, 0.707653368279996,
                                      0.0500543421354605, 0.87231750069236, "Guttman's <unicode>2",
                                      0.796033564448564, 0.716973502479691, 0.0480651048053441, 0.875093626417437,
                                      "Split-half coefficient", 0.739928102144539, 0.636855845069223,
                                      0.0626634828695049, 0.843000359219856, "Average interitem correlation",
                                      0.430268419211834, 0.312408516675761, 0.0716537329552609, 0.548128321747907,
                                      "Mean", 12.5384615384615, 11.9279578200137,
                                      0.371159906537889, 13.1489652569094, "Variance", 10.7452547452547,
                                      8.401175763325, 1.73175460560579, 14.3179701120402, "SD", 3.27799553771123,
                                      2.8984781805846, 0.273114903855726, 3.78390936889881))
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
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list("Coefficient <unicode>", 0.0471510241880039, 0.00702485789714753,
                                      0.0281148884501927, 0.115136402927551, "Coefficient <unicode>",
                                      0.0338270034216142, -0.0094111158069592, 0.0232798957064179,
                                      0.0786531222994487, "Guttman's <unicode>2", 0.0392336793613145,
                                      0.0047666061688859, 0.0220147009193286, 0.0878218264568904,
                                      "Average interitem correlation", 0.184127369413486, 0.0939902180995728,
                                      0.0503714335248153, 0.286242462411683, "Mean", 4.04721938530714,
                                      2.6153706800731, 0.730548477690554, 5.47906809054119, "Variance",
                                      37.359075477919, 27.4650876381331, 6.36043139673752, 53.7886541330553,
                                      "SD", 6.11220708729007, 5.24071442058553, 0.467596023364248,
                                      7.33407486552021))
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
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_fitTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list("Chi-Square", 12.788508304247, "df", 5, "p.value", 0.0254433712709828,
                                      "RMSEA", 0.15724319758923, "Lower 90% CI RMSEA", 0.0507316506074521,
                                      "Upper 90% CI RMSEA", 0.266560548199575, "SRMR", 0.0708026289801857
                                 ))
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
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_loadTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list(0.844967739355576, "asrm_1", 0.754980853055071, "asrm_2", 0.443805410137925,
                                      "asrm_3", 0.551535460946667, "asrm_4", 0.654599358675392, "asrm_5"
                                 ))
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
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list(0.512767157451441, 0.395912376152677, 0.416710118574818, 0.642387810117694,
                                      0.609462461310165, 0.617228009973447, 0.772008462783947, 0.823012546467653,
                                      0.817745901372076, "asrm_1", 0.501955170018076, 0.438382254987982,
                                      0.439733875765864, 0.640141520920559, 0.639830176986499, 0.639938573049249,
                                      0.778327871823042, 0.841278098985017, 0.840143270332634, "asrm_2",
                                      0.688686832630021, 0.629654786651993, 0.645198187231801, 0.769749240010078,
                                      0.751857116024424, 0.759115178994372, 0.850811647390136, 0.874059445396854,
                                      0.873032170756944, "asrm_3", "", 0.457779216045379, 0.514928488572061,
                                      "", 0.682331846089402, 0.704706497328503, "", 0.906884476133425,
                                      0.894484506084945, "asrm_4"))
})

test_that("Frequentist Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list("Coefficient <unicode>", 0.743458875550109, 0.672822439743217,
                                      0.0464758999280928, 0.814095311357002, "Coefficient <unicode>",
                                      0.734183438809739, 0.618202085150078, 0.0705116563317664, 0.850164792469401,
                                      "Guttman's <unicode>2", 0.744181125723515, 0.636954210756928,
                                      0.0651893355187589, 0.851408040690102))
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
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list(0.711442852097357, 0.79299280264282, 0.874542753188283, "contNormal",
                                      -0.307281370858232, 0.0618194975467093, 0.430920365951651, "contcor1",
                                      -0.00732988641121907, 0.277152727398941, 0.561635341209102,
                                      "contcor2"))
})

test_that("Frequentist Scale Reliability Statistics table results match", {
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list("Guttman's <unicode>2", 0.60068713700511, 0.483142517715655, 0.0599728465505652,
                                      0.718231756294564))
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
  table <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list("McDonald's <unicode>", "", "", "", "",
                                      "Cronbach's <unicode>", -0.00457894213966403, -1.17517541836121,
                                      0.597254074796816, 1.16601753408189,
                                      "Average interitem correlation", -0.00992751206887806,
                                      -0.400238736783369, 0.199142039238076, 0.380383712645613))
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
