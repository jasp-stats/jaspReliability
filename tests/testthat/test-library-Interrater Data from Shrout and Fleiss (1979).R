context("Library: Interrater Data from Shrout and Fleiss (1979)")

# This test file was auto-generated from a JASP example file.
# The JASP file is stored in inst/examples/.

test_that("intraclassCorrelation results match", {

  # Load from JASP example file
  jaspFile <- testthat::test_path("..", "..", "inst", "examples", "Interrater Data from Shrout and Fleiss (1979).jasp")
  opts <- jaspTools::analysisOptions(jaspFile)
  dataset <- jaspTools::extractDatasetFromJASPFile(jaspFile)

  set.seed(1)
  results <- jaspTools::runAnalysis("intraclassCorrelation", dataset, opts)

  snapshotTableNode <- results[["results"]][["table"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "intraclass-correlation")

})

