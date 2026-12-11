
options <- analysisOptions("blandAltman")
options$variables <- c("contcor1", "contcor2")
options$pairs <- list(c("contcor1", "contcor2"))
options$blandAltmanTable <- TRUE
options$ci <- TRUE
options$ciShading <- TRUE
results <- jaspTools::runAnalysis("blandAltman", "test.csv", options)

test_that("Bland-Altman plot matches", {
  plotName <- results[["results"]][["plotsBlandAltman"]][["collection"]][["plotsBlandAltman_contcor1 - contcor2"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "baplot")
})
# plot was verified with 'blandr::blandr.draw(debug$contcor1, debug$contcor2)'

test_that("Bland-Altman table results match", {
  table <- results[["results"]][["tabBlandAltman"]][["collection"]][["tabBlandAltman_contcor1 - contcor2"]]
  jaspTools::expect_snapshot_table(table, "bland-altman")
})
