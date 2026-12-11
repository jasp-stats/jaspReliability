context("Library: ASRM - Mania Scale")

# This test file was auto-generated from a JASP example file.
# The JASP file is stored in inst/examples/.

test_that("reliabilityUnidimensionalBayesian results match", {

  # Load from JASP example file
  jaspFile <- testthat::test_path("..", "..", "inst", "examples", "ASRM - Mania Scale.jasp")
  opts <- jaspTools::analysisOptions(jaspFile)
  dataset <- jaspTools::extractDatasetFromJASPFile(jaspFile)

  set.seed(1)
  results <- jaspTools::runAnalysis("reliabilityUnidimensionalBayesian", dataset, opts)

  snapshotTableNode <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_itemTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "item")

  snapshotTableNode <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_probabilityTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "probability")

  snapshotTableNode <- results[["results"]][["stateContainer"]][["collection"]][["stateContainer_scaleTable"]]
  table <- snapshotTableNode[["data"]]
  jaspTools::expect_snapshot_table(snapshotTableNode, "scale")

})

