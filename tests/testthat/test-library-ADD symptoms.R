context("Library: ADD symptoms")

# This test file was auto-generated from a JASP example file.
# The JASP file is stored in inst/examples/.

test_that("standardErrorOfMeasurement results match", {

  # Load from JASP example file
  jaspFile <- testthat::test_path("..", "..", "inst", "examples", "ADD symptoms.jasp")
  opts <- jaspTools::analysisOptions(jaspFile)
  dataset <- jaspTools::extractDatasetFromJASPFile(jaspFile)

  set.seed(1)
  results <- jaspTools::runAnalysis("standardErrorOfMeasurement", dataset, opts)

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_ciPlotsContainer"]][["collection"]][["semMainContainer_ciPlotsContainer_anovaPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-1_anova")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_ciPlotsContainer"]][["collection"]][["semMainContainer_ciPlotsContainer_feldtPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-2_feldt")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_ciPlotsContainer"]][["collection"]][["semMainContainer_ciPlotsContainer_irtPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-3_irt-grm")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_ciPlotsContainer"]][["collection"]][["semMainContainer_ciPlotsContainer_mollenkopfFeldtPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-4_mollenkopf-feldt")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_ciPlotsContainer"]][["collection"]][["semMainContainer_ciPlotsContainer_thorndikePlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-5_thorndike")

  snapshotTableNode <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_ciTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "ci")

  snapshotTableNode <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_coefficientTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "coefficient")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_combinedPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-6_combined-plot")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_histPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-7_histogram-of-counts-per-sum-score-group")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_pointPlotsContainer"]][["collection"]][["semMainContainer_pointPlotsContainer_anovaPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-8_anova")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_pointPlotsContainer"]][["collection"]][["semMainContainer_pointPlotsContainer_feldtPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-9_feldt")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_pointPlotsContainer"]][["collection"]][["semMainContainer_pointPlotsContainer_irtPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-10_irt-grm")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_pointPlotsContainer"]][["collection"]][["semMainContainer_pointPlotsContainer_mollenkopfFeldtPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-11_mollenkopf-feldt")

  plotName <- results[["results"]][["semMainContainer"]][["collection"]][["semMainContainer_pointPlotsContainer"]][["collection"]][["semMainContainer_pointPlotsContainer_thorndikePlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "analysis-1_figure-12_thorndike")

})

