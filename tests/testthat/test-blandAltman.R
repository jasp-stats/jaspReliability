
options <- analysisOptions("blandAltman")
options$pairs <- list(c("contcor1", "contcor2"))
options$blandAltmanTable <- TRUE
options$ci <- TRUE
options$ciShading <- TRUE
results <- jaspTools::runAnalysis("blandAltman", "test.csv", options, view = FALSE)

test_that("Bland-Altman plot matches", {
  plotName <- results[["results"]][["plotsBlandAltman"]][["collection"]][["plotsBlandAltman_contcor1 - contcor2"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "baplot")
})
# plot was verified with 'blandr::blandr.draw(debug$contcor1, debug$contcor2)'

test_that("Bland-Altman table results match", {
  table <- results[["results"]][["tabBlandAltman"]][["collection"]][["tabBlandAltman_contcor1 - contcor2"]][["data"]]
  jaspTools::expect_equal_tables(table,
                                 list(1.61924361312177, 1.33231181919255, "Mean difference + 1.96 SD",
                                      1.90617540705099, -0.01713939797, -0.182799546434097, "Mean difference",
                                      0.148520750494097, -1.65352240906177, -1.94045420299099, "Mean difference - 1.96 SD",
                                      -1.36659061513255))
})

test_that("Bland-Altman plots and tables use the number of complete measurement pairs", {
  data <- data.frame(
    original = c(116.4, 129.3, 134.2, 121.5, NA, NA, NA),
    oneOverlap = c(NA, NA, NA, 124.8, 142.2, 130.6, NA),
    noOverlap = c(NA, NA, NA, NA, 140.2, 125.1, 151.7),
    twoOverlaps = c(115.1, NA, 133.8, NA, 141.1, 129.4, NA)
  )
  options <- jaspTools::analysisOptions("blandAltman")
  options$pairs <- lapply(names(data)[-1], function(method) c("original", method))
  options$blandAltmanTable <- TRUE
  options$ci <- TRUE
  fit <- jaspTools::runAnalysis("blandAltman", data, options, view = FALSE)
  plots <- fit[["results"]][["plotsBlandAltman"]][["collection"]]
  tables <- fit[["results"]][["tabBlandAltman"]][["collection"]]

  for (method in c("noOverlap", "oneOverlap")) {
    pair <- paste("original", method, sep = " - ")
    plot <- plots[[paste0("plotsBlandAltman_", pair)]]
    table <- tables[[paste0("tabBlandAltman_", pair)]]
    n <- sum(stats::complete.cases(data[c("original", method)]))
    message <- paste0("At least two complete pairs of measurements are required. Found ", n, ".")
    expect_identical(plot[["error"]][["errorMessage"]], message)
    expect_length(table[["data"]], 0L)
    expect_identical(table[["footnotes"]][[1]][["text"]], message)
  }

  plot <- plots[["plotsBlandAltman_original - twoOverlaps"]]
  table <- tables[["tabBlandAltman_original - twoOverlaps"]]
  expect_identical(plot[["status"]], "complete")
  expect_equal(table[["data"]][[2]][["agree"]], mean(c(1.3, 0.4)))
  expect_match(table[["footnotes"]][[1]][["text"]], "2 complete pairs")
})

test_that("Bland-Altman axes span constant differences without changing the plotted points", {
  original <- c(116.4, 127.3, 129.3, 134.2, 145.4)
  data <- data.frame(original, calibrated = original + 2, duplicate = original)
  options <- jaspTools::analysisOptions("blandAltman")
  options$pairs <- list(c("original", "calibrated"), c("original", "duplicate"))
  options$ci <- TRUE
  fit <- jaspTools::runAnalysis("blandAltman", data, options, view = FALSE)
  plots <- fit[["results"]][["plotsBlandAltman"]][["collection"]]

  for (method in c("calibrated", "duplicate")) {
    plotName <- plots[[paste0("plotsBlandAltman_original - ", method)]][["data"]]
    plot <- fit[["state"]][["figures"]][[plotName]][["obj"]]
    points <- data$original - data[[method]]
    breaks <- plot$scales$get_scales("y")$breaks
    expect_lt(min(breaks), min(points))
    expect_gt(max(breaks), max(points))
    expect_false(anyDuplicated(format(breaks, digits = 7)) > 0L)
    expect_equal(plot$data$d, points)
  }
})
