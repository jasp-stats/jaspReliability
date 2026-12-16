context("Library: Fear of Statistics")

# This test file was auto-generated from a JASP example file.
# The JASP file is stored in inst/examples/.

test_that("reliabilityUnidimensionalFrequentist results match", {

  # Load from JASP example file
  jaspFile <- jaspTools::examplePath("Fear of Statistics.jasp", source = "library")
  opts <- jaspTools::analysisOptions(jaspFile)
  dataset <- jaspTools::extractDatasetFromJASPFile(jaspFile)

  set.seed(1)
  results <- jaspTools::runAnalysis("reliabilityUnidimensionalFrequentist", dataset, opts)

  snapshotTableNode <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "item")

  snapshotTableNode <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "scale")

})

