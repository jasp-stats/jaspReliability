libraryExamplePath <- function(filename) {
  sourcePath <- testthat::test_path("..", "..", "inst", "examples", filename)
  if (file.exists(sourcePath))
    return(sourcePath)

  system.file("examples", filename, package = "jaspReliability", mustWork = TRUE)
}
