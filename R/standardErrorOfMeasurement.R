#
# Copyright (C) 2021 University of Amsterdam
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

#' @export
standardErrorOfMeasurementInternal <- function(jaspResults, dataset, options) {

  ready <- length(options[["variables"]]) > 1

  dataset <- .semHandleData(dataset, options, ready)

  .semErrorCheck(dataset, options, ready)

  .semCreateMainContainer(jaspResults, options)

  options <- .semOptionsHelper(options, dataset, ready)

  .semComputeCoefficients(jaspResults, dataset, options, ready)

  .semComputeSumScoresCi(jaspResults, dataset, options, ready)

  .semCoefficientsTable(jaspResults, dataset, options, ready)

  .semSumScoreCiTable(jaspResults, dataset, options, ready)

  .semHistPlot(jaspResults, options, ready)

  .semPointPlots(jaspResults, dataset, options, ready)

  .semCombinedPointPlot(jaspResults, dataset, options, ready)

  .semSumScoreCiPlots(jaspResults, dataset, options, ready)

  return()
}


#### the common functions ####
# Read in the dataset
.semHandleData <- function(dataset, options, ready) {

  if (!ready) return(dataset)

  dataset <- dataset[complete.cases(dataset), ]

  # dataset columns are by default ordered alphabetically (why???), so we change the order
  if (length(options[["variables"]]) > 0)
    dataset <- dataset[, options[["variables"]]]

  # functions work only with numeric data: the labels of the items have to be numbers
  numericLabels <- lapply(dataset, function(x) suppressWarnings(as.numeric(as.character(x))))
  notNumeric    <- vapply(numericLabels, anyNA, logical(1))
  if (any(notNumeric)) {
    .quitAnalysis(gettextf("The following variables have labels that are not numbers: %1$s. The items must be numerically coded (e.g., 0/1 or 1-5). Please change the labels to numbers in the label editor of the Data tab, or recode the variables.",
                           paste(jaspBase::decodeColNames(names(dataset)[notNumeric]), collapse = ", ")))
  }

  dataset <- as.data.frame(numericLabels)

  return(dataset)
}

# check errors
.semErrorCheck <- function(dataset, options, ready) {

  if (!ready) return()

  .hasErrors(dataset = dataset,
             type = c('missingValues', "variance", "infinity"),
             missingValues.target = options$variables,
             exitAnalysisIfErrors = TRUE)

  .semCheckBinaryCoding(dataset)

  if (options[["lord2"]] && options[["lord2NumberOfSplits"]] == "") {
    .quitAnalysis(gettext("For the Lord generalized method, the test could not be split in equally sized parts with more than 1 item per part. Consider adding or removing items."))
  }
}

# Binary items have to be coded with the same two numbers. Otherwise the sum score mixes the
# codes (and the binomial methods are reported as unavailable although all items are binary).
.semCheckBinaryCoding <- function(dataset) {

  values <- lapply(dataset, function(x) sort(unique(x)))
  if (!all(lengths(values) == 2))  # only a check for data in which every item is binary
    return()

  pairs <- vapply(values, function(v) paste(v, collapse = ", "), character(1))
  if (length(unique(pairs)) == 1)
    return()

  groups <- vapply(unique(pairs), function(pair) {
    gettextf("%1$s (values %2$s)", paste(jaspBase::decodeColNames(names(dataset)[pairs == pair]), collapse = ", "), pair)
  }, character(1))

  .quitAnalysis(gettextf("The binary items are not coded with the same two numbers: %1$s. Please use the same two numbers for all binary items (e.g., 0 and 1) in the label editor of the Data tab.",
                         paste(groups, collapse = "; ")))
}

# A note on how the items entered the sum score: the item values are used as they are coded, and
# dichotomous items count as 0/1 for the methods that need it (the higher value as 1).
.semCodingNote <- function(dataset) {

  values <- sort(unique(unlist(dataset, use.names = FALSE)))

  if (length(values) == 2 && all(values == c(0, 1)))
    return(gettextf("The items are dichotomous with the values %1$s and %2$s.", values[1], values[2]))

  if (length(values) == 2)
    return(gettextf("The items are dichotomous with the values %1$s and %2$s; where the method needs 0/1 items, %1$s is treated as 0 and %2$s as 1.",
                    values[1], values[2]))

  return(gettextf("The sum scores are computed from the item values as they are coded (observed values from %1$s to %2$s).",
                  min(values), max(values)))
}

# create Main container
.semCreateMainContainer <- function(jaspResults, options) {

  container <- jaspResults[["semMainContainer"]]
  if (!is.null(container)) {
    counts <- container[["countsState"]]
    # Older projects can retain method estimates indexed by the old score grid.
    if (is.null(counts) || !is.null(counts$object[["observedScores"]]))
      return()
  }

  semMainContainer <- createJaspContainer(dependencies = "variables")
  semMainContainer$info <- gettext("Standard error of measurement results for the selected methods.")
  jaspResults[["semMainContainer"]] <- semMainContainer

  return()
}


##### Computation #####

.semComputeCoefficients <- function(jaspResults, dataset, options, ready) {

  if (!ready) return()

  scrs <- .semCounts(dataset)
  counts <- scrs$counts
  scores <- scrs$scores
  countsState <- createJaspState(scrs, dependencies = NULL)
  nc <- length(unique(c(as.matrix(dataset)))) # may be needed for IRT

  jaspResults[["semMainContainer"]][["countsState"]] <- countsState

  # first the average sem
  if (is.null(jaspResults[["semMainContainer"]][["averageState"]])) {
    if (options[["userReliability"]]) {
      rel <- options[["reliabilityValue"]]
    } else {
      rel <- Bayesrel:::applyalpha(cov(dataset))
    }

    average <- list(est = as.numeric(sd(rowSums(dataset)) * sqrt(1 - rel)))

    averageState <- createJaspState(average, dependencies = c("userReliability", "reliabilityValue"))
    jaspResults[["semMainContainer"]][["averageState"]] <- averageState
  }

  selected <- options[["selected"]]

  if (length(selected) > 0) {
    method <- names(selected)
    # at least one method is selected
    for (i in 1:length(selected)) {
      if (is.na(selected[[i]][["name"]])) {
        .quitAnalysis(gettext("The Lord, Keats, and Lord generalized method are only available for binary data."))
      }
      if (is.null(jaspResults[["semMainContainer"]][[paste0(method[i], "State")]])) {
        out <- eval(parse(text = selected[[i]][["funString"]]))
        state <- createJaspState(out, dependencies = selected[[i]][["dependencies"]])
        jaspResults[["semMainContainer"]][[paste0(method[i], "State")]] <- state
      }
    }
  }

 return()
}

.semComputeSumScoresCi <- function(jaspResults, dataset, options, ready) {

  if (!is.null(jaspResults[["semMainContainer"]][["sumScoreState"]]) ||
      !ready) return()

  if (!options[["sumScoreCiTable"]] && !options[["sumScoreCiPlots"]]) return()

  scrs <- jaspResults[["semMainContainer"]][["countsState"]]$object

  dtFill <- list(table = data.frame(score = scrs$scores), plots = data.frame(score = scrs$scores))

  selected <- options[["selected"]]
  if (length(selected) > 0) {
    method <- names(selected)
    # at least one method is selected
    for (i in 1:length(selected)) {
      out <- jaspResults[["semMainContainer"]][[paste0(method[i], "State")]]$object

      if (!is.null(names(out))) { # then we have IRT and actually need to decide which of the scores to take
        out <- out$binned
      }

      cis <- .semComputeCis(out, scrs$scores, options[["ciLevelTable"]], options[["ciLevelPlots"]])
      dtFill[["table"]][[paste0("lower", method[i])]] <- cis[, 1]
      dtFill[["table"]][[paste0("upper", method[i])]] <- cis[, 2]
      dtFill[["plots"]][[paste0("lower", method[i])]] <- cis[, 3]
      dtFill[["plots"]][[paste0("upper", method[i])]] <- cis[, 4]
    }
  }

  ciDataState <- createJaspState(dtFill,
                                 dependencies = c("thorndike", "feldt", "mollenkopfFeldt",
                                                  "anova", "irt", "lord", "keats", "lord2", "hideTable",
                                                  "feldtNumberOfSplits", "mollenkopfFeldtNumberOfSplits",
                                                  "mollenkopfFeldtPolyDegree", "minimumGroupSize",
                                                  "lord2NumberOfSplits", "userReliability", "reliabilityValue",
                                                  "sumScoreCiTable", "sumScoreCiPlots",
                                                  "ciLevelTable", "ciLevelPlots"))
  jaspResults[["semMainContainer"]][["ciDataState"]] <- ciDataState

  return()
}

##### Output tables #####
.semCoefficientsTable <- function(jaspResults, dataset, options, ready) {

  if (!is.null(jaspResults[["semMainContainer"]][["coefficientTable"]])) return()

  coefficientTable <- createJaspTable(gettext("Standard Error of Measurement"),
                                      dependencies = c("thorndike", "feldt", "mollenkopfFeldt",
                                                       "anova", "irt", "lord", "keats", "lord2", "hideTable",
                                                       "feldtNumberOfSplits", "mollenkopfFeldtNumberOfSplits",
                                                       "mollenkopfFeldtPolyDegree", "minimumGroupSize",
                                                       "lord2NumberOfSplits", "userReliability", "reliabilityValue"))
  coefficientTable$info <- gettext("Conditional standard error of measurement (SEM) for each sum score using the selected method(s). The unconditional SEM is also shown.")
  coefficientTable$position <- 1
  jaspResults[["semMainContainer"]][["coefficientTable"]] <- coefficientTable

  coefficientTable$addColumnInfo(name = "score", title = gettext("Sum Score"), type = "string")
  coefficientTable$addColumnInfo(name = "average", title = gettext("Unconditional SEM"), type = "number")

  footnote <- ""

  if (!ready || jaspResults[["semMainContainer"]]$getError()) return()

  dtFill <- data.frame(score = "all")
  average <- jaspResults[["semMainContainer"]][["averageState"]]$object
  dtFill$average <- average$est

  if (!options[["hideTable"]]) {

    selected <- options[["selected"]]
    if (length(selected) > 0) {  # at least one method is selected

      coefficientTable <- createJaspTable(gettext("Standard Error of Measurement"))
      coefficientTable$info <- gettext("Conditional standard error of measurement (SEM) for each sum score using the selected method(s). The unconditional SEM is also shown.")
      coefficientTable$dependOn(optionsFromObject = jaspResults[["semMainContainer"]][["coefficientTable"]])
      coefficientTable$position <- 1
      jaspResults[["semMainContainer"]][["coefficientTable"]] <- coefficientTable

      coefficientTable$addColumnInfo(name = "score", title = gettext("Sum Score"), type = "string")
      coefficientTable$addColumnInfo(name = "counts", title = gettext("Counts"), type = "string")
      footnote <- gettextf("%1$s The unconditional SEM value equals %2$1.3f.", footnote, average$est)
      footnote <- paste(footnote, .semCodingNote(dataset))
      scrs <- jaspResults[["semMainContainer"]][["countsState"]]$object
      counts <- scrs$counts
      dtFill <- data.frame(score = scrs$scores)
      dtFill$counts <- counts
      ci <- format(100 * options[["ciLevel"]], digits = 3, drop0trailing = TRUE)

      method <- names(selected)

      for (i in 1:length(selected)) {
        out <- jaspResults[["semMainContainer"]][[paste0(method[i], "State")]]$object

        if (!is.null(names(out))) { # then we have IRT and actually need to decide which of the scores to take
          out <- out$binned
        }
        coefficientTable$addColumnInfo(name = method[i], title = selected[[i]][["name"]], type = "number")
        sem <- out[, 2]
        dtFill[[method[i]]] <- sem
        if (all(is.na(sem))) {
          footnote <- paste(footnote, .semMethodFailureMessage(selected[[i]], nrow(dataset), options[["minimumGroupSize"]]))
        }
      }

      if (.semAnyZeroSem(jaspResults, options)) {
        footnote <- gettextf("%1$s A conditional SEM of zero means that no variation was observed within that score group, which typically happens at the lowest and highest possible sum score; it does not indicate perfect measurement precision.", footnote)
      }
    }
  }

  coefficientTable$addFootnote(footnote)
  coefficientTable$setData(dtFill)

  return()

}

.semSumScoreCiTable <- function(jaspResults, dataset, options, ready) {
  if (!is.null(jaspResults[["semMainContainer"]][["ciTable"]]) ||
      !ready) return()

  if (!options[["sumScoreCiTable"]] || is.null(jaspResults[["semMainContainer"]][["ciDataState"]])) return()

  ciTable <- createJaspTable(gettext("Sum Score CI Table"))
  ciTable$info <- gettext("Confidence intervals for the true score at each sum score level, computed from the conditional SEM.")
  ciTable$dependOn(optionsFromObject = jaspResults[["semMainContainer"]][["coefficientTable"]],
                   options           = c("sumScoreCiTable", "ciLevelTable"))
  ciTable$position <- 2
  jaspResults[["semMainContainer"]][["ciTable"]] <- ciTable

  ciTable$addColumnInfo(name = "score", title = gettext("Sum Score"), type = "string")
  ci <- format(100 * options[["ciLevelTable"]], digits = 3, drop0trailing = TRUE)

  ciData <- jaspResults[["semMainContainer"]][["ciDataState"]]$object$table

  selected <- options[["selected"]]

  if (length(selected) > 0) { # at least one method is selected
    method <- names(selected)
    for (i in 1:length(selected)) {
      ciTable$addColumnInfo(name = paste0("lower", method[i]), title = gettextf("Lower %s%% CI", ci), type = "number",
                            overtitle = selected[[i]][["name"]])
      ciTable$addColumnInfo(name = paste0("upper", method[i]), title = gettextf("Upper %s%% CI", ci), type = "number",
                            overtitle = selected[[i]][["name"]])
      # a failed method has no SEM estimates at all; missing CI bounds alone do not tell, because
      # they are also left out where the conditional SEM is zero
      out <- jaspResults[["semMainContainer"]][[paste0(method[i], "State")]]$object
      if (!is.null(names(out))) out <- out$binned # then we have IRT
      if (is.null(out) || all(is.na(out[, 2]))) {
        ciTable$addFootnote(.semMethodFailureMessage(selected[[i]], nrow(dataset), options[["minimumGroupSize"]]))
      }
    }

    if (.semAnyZeroSem(jaspResults, options)) {
      ciTable$addFootnote(gettext("No confidence interval is reported where the conditional SEM equals zero."))
    }
  }

  ciTable$setData(ciData)

  return()
}

.semMethodFailureMessage <- function(method, n, caseMin) {
  message <- .semGroupSizeMessage(method, n, caseMin)
  if (!is.null(message))
    return(message)
  gettextf("Estimating the %1$s method failed. If possible, you might try changing the method's parameters.", method[["name"]])
}

.semGroupSizeMessage <- function(method, n, caseMin) {
  if ("minimumGroupSize" %in% method[["dependencies"]] && n < caseMin) {
    return(gettextf("The %1$s method could not form a score group of at least %2$i observations. The number of complete responses is %3$i.",
                    method[["name"]], caseMin, n))
  }
  return(NULL)
}

.semGroupSizeErrorPlot <- function(method, n, caseMin) {
  message <- .semGroupSizeMessage(method, n, caseMin)
  if (is.null(message))
    return(NULL)

  plot <- createJaspPlot(title = method[["name"]], width = 400, height = 400)
  plot$dependOn("minimumGroupSize")
  plot$setError(message)
  return(plot)
}


#### Output plots ####

.semHistPlot <- function(jaspResults, options, ready) {

  container <- jaspResults[["semMainContainer"]]
  if (!options[["histogramCounts"]] || !ready || container$getError()) return()

  if (!is.null(container[["histPlot"]]) && identical(container[["histogramVersion"]]$object, 1L))
    return()

  counts <- container[["countsState"]]$object
  scores <- counts[["scores"]]
  if (all(scores == trunc(scores))) {
    ss <- data.frame(scores = counts[["observedScores"]])
    p <- ggplot2::ggplot(ss) +
      ggplot2::geom_histogram(ggplot2::aes(scores), bins = nrow(unique(ss)), binwidth = .5)
  } else {
    gaps <- diff(scores)
    widths <- 0.5 * pmin(1, c(Inf, gaps), c(gaps, Inf))
    scoreCounts <- data.frame(score = scores, count = counts[["counts"]], width = widths)
    p <- ggplot2::ggplot(scoreCounts, ggplot2::aes(x = score, y = count)) +
      ggplot2::geom_col(ggplot2::aes(width = width), colour = "grey35", linewidth = 0.25) +
      ggplot2::geom_point(colour = "grey35", size = 1.4)
  }
  p <- p +
    ggplot2::ylab(gettext("Counts")) +
    ggplot2::xlab(gettext("Sum Score"))
  p <- p + jaspGraphs::themeJaspRaw() + jaspGraphs::geom_rangeframe()

  histPlot <- createJaspPlot(plot = p, title = gettext("Histogram of Counts per Sum Score Group"), width = 500,
                             dependencies = "histogramCounts")
  histPlot$info <- gettext("Distribution of participants across sum score groups.")
  container[["histPlot"]] <- histPlot
  container[["histogramVersion"]] <- createJaspState(1L, dependencies = "histogramCounts")

  return()

}

 .semPointPlots <- function(jaspResults, dataset, options, ready) {

  if (!is.null(jaspResults[["semMainContainer"]][["pointPlotsContainer"]]) || !options[["pointPlots"]]
      || !ready || jaspResults[["semMainContainer"]]$getError()) {return()}

  pointPlotsContainer <- createJaspContainer(title = gettext("Point Plots"))
  pointPlotsContainer$info <- gettext("Conditional SEM plotted as a function of sum score for each selected method.")
  pointPlotsContainer$dependOn(optionsFromObject = jaspResults[["semMainContainer"]][["coefficientTable"]], options = "pointPlots")
  jaspResults[["semMainContainer"]][["pointPlotsContainer"]] <- pointPlotsContainer

  selected <- options[["selected"]]
  if (length(selected) > 0) {
    method <- names(selected)
    # at least one method is selected
    for (i in 1:length(selected)) {
      plot <- .semGroupSizeErrorPlot(selected[[i]], nrow(dataset), options[["minimumGroupSize"]])
      if (!is.null(plot)) {
        pointPlotsContainer[[paste0(method[i], "Plot")]] <- plot
        next
      }
      out <- jaspResults[["semMainContainer"]][[paste0(method[i], "State")]]
      irt <- FALSE
      if (!is.null(names(out$object))) { # then we have IRT and actually need to decide which of the scores to take
        irt <- TRUE
      }

      pl <- .semMakeSinglePointPlot(resultsObject = out,
                                    title = selected[[i]][["name"]], irt = irt)
      pointPlotsContainer[[paste0(method[i], "Plot")]] <- pl
    }
  }

  return()

}

.semMakeSinglePointPlot <- function(resultsObject, title, irt = FALSE) {

  if (!irt) {
    dat <- as.data.frame(resultsObject$object)
    colnames(dat)[1:2] <- c("score", "sem")
    pl <- ggplot2::ggplot(dat) +
      ggplot2::geom_point(ggplot2::aes(x = score, y = sem), size = 2.5) +
      ggplot2::labs(x = gettext("Sum Score"), y = gettext("SEM"))
  } else {
    dat <- as.data.frame(resultsObject$object$unbinned)
    colnames(dat)[1:2] <- c("score", "sem")
    pl <- ggplot2::ggplot(dat) +
      ggplot2::geom_line(ggplot2::aes(x = score, y = sem), size = 2.5) +
      ggplot2::labs(x = gettext("Sum Score"), y = gettext("SEM"))
  }

  pl <- pl + jaspGraphs::themeJaspRaw() + jaspGraphs::geom_rangeframe()
  outPlot <- createJaspPlot(pl, title = title, width = 400)
  outPlot$dependOn(optionsFromObject = resultsObject)

  return(outPlot)

}

.semCombinedPointPlot <- function(jaspResults, dataset, options, ready) {

  if (!options[["combinedPointPlot"]]
      || !is.null(jaspResults[["semMainContainer"]][["combinedPlot"]])
      || !ready
      || jaspResults[["semMainContainer"]]$getError()) {
    return()
  }

  selected <- options[["selected"]]
  if (length(selected) > 0) { # at least one method is selected

    nit <- ncol(dataset)
    nc <- length(unique(c(as.matrix(dataset))))
    scores <- jaspResults[["semMainContainer"]][["countsState"]]$object$scores
    dt <- data.frame(score = integer(), sem = double(), Type = character())
    dtIRT <- NULL

    method <- names(selected)
    for (i in 1:length(selected)) {
      out <- jaspResults[["semMainContainer"]][[paste0(method[i], "State")]]$object
      if (!is.null(names(out))) { # then we have IRT and actually need to decide which of the scores to take
        out <- out$unbinned
        dtIRT <- data.frame(score = out[, 1], sem = out[, 2], Type = selected[[i]][["name"]])
      } else {
        dtBind <- data.frame(score = scores, sem = out[, 2], Type = selected[[i]][["name"]])
        dt <- rbind(dt, dtBind)
      }
    }

    # so that the legend does not become alphabetically ordered:
    levs <- unique(dt$Type)
    dt$Type <- factor(dt$Type, levels = levs, ordered = FALSE, labels = levs)

    pl <- ggplot2::ggplot() +
      ggplot2::geom_point(data = dt, ggplot2::aes(x = score, y = sem, shape = Type), size = 2.5) +
      ggplot2::labs(x = gettext("Sum Score"), y = gettext("SEM")) +
      ggplot2::theme(plot.margin = ggplot2::margin(t=1,r=5,b=1.5,l=1, "cm")) +
      jaspGraphs::themeJaspRaw(legend.position = "right") + jaspGraphs::geom_rangeframe()

    if (!is.null(dtIRT)) {
      pl <- pl + ggplot2::geom_line(data = dtIRT, ggplot2::aes(x = score, y = sem, linetype = ""), color = "black", linewidth = 1) +
        ggplot2::scale_linetype_discrete(name = "", labels = dtIRT[1, 3])
      # move the legend of IRT underneath the other:
      pl <- pl + ggplot2::guides(linetype = ggplot2::guide_legend(order = 0),
                                 shape = ggplot2::guide_legend(order = 1))
    }

    plot <- createJaspPlot(pl, title = gettext("Combined Plot"),
                           width = 600)
    plot$info <- gettext("Overlay of all selected methods' conditional SEM across the full range of sum scores.")
    plot$dependOn(optionsFromObject = jaspResults[["semMainContainer"]][["coefficientTable"]],
                  options           = "combinedPointPlot")
    jaspResults[["semMainContainer"]][["combinedPlot"]] <- plot
  }

  return()
}

.semSumScoreCiPlots <- function(jaspResults, dataset, options, ready) {

  if (!is.null(jaspResults[["semMainContainer"]][["ciPlotsContainer"]]) || !options[["sumScoreCiPlots"]]
      || !ready || jaspResults[["semMainContainer"]]$getError()) {return()}

  nc <- length(unique(c(as.matrix(dataset)))) # may be needed for IRT

  ciPlotsContainer <- createJaspContainer(title = gettext("Sum Score CI Plots"))
  ciPlotsContainer$info <- gettext("True-score confidence interval plotted against sum score for each selected method.")
  ciPlotsContainer$dependOn(optionsFromObject = jaspResults[["semMainContainer"]][["coefficientTable"]],
                            options           = c("sumScoreCiPlots", "ciLevelPlots",
                                                  "sumScoreCiPlotsCutoff", "sumScoreCiPlotsCutoffValue"))
  jaspResults[["semMainContainer"]][["ciPlotsContainer"]] <- ciPlotsContainer

  ciData <- jaspResults[["semMainContainer"]][["ciDataState"]]$object$plots
  scores <- jaspResults[["semMainContainer"]][["countsState"]]$object$scores

  selected <- options[["selected"]]
  if (length(selected) > 0) { # at least one method is selected

    nit <- ncol(dataset)
    nc <- length(unique(c(as.matrix(dataset))))
    scores <- jaspResults[["semMainContainer"]][["countsState"]]$object$scores
    dt <- data.frame(score = integer(), sem = double(), Type = character())
    dtIRT <- NULL

    method <- names(selected)
    for (i in 1:length(selected)) {
      plot <- .semGroupSizeErrorPlot(selected[[i]], nrow(dataset), options[["minimumGroupSize"]])
      if (!is.null(plot)) {
        ciPlotsContainer[[paste0(method[i], "Plot")]] <- plot
        next
      }

      if (method[i] == "irt") { # then we have IRT and actually need to decide which of the scores to take
        outUnbinned <- jaspResults[["semMainContainer"]][["irtState"]]$object$unbinned
        cis <- .semComputeCis(outUnbinned, outUnbinned[, 1], ciLevelTable = options[["ciLevelTable"]],
                              ciLevelPlots = options[["ciLevelPlots"]])
        lowerIrtUnbinned <- cis[, 3]
        upperIrtUnbinned <- cis[, 4]
        ciDataUse <- cbind(outUnbinned[, 1], lowerIrtUnbinned, upperIrtUnbinned)
        irt <- TRUE
      } else {
        ciDataUse <- ciData[, c("score", paste0("lower", method[i]), paste0("upper", method[i]))]
        irt <- FALSE
      }
      pl <- .semMakeSingleCiPlot(title = selected[[i]][["name"]], ciData = ciDataUse, irt = irt,
                                 cutoff = ifelse(options[["sumScoreCiPlotsCutoff"]], options[["sumScoreCiPlotsCutoffValue"]], NA))
      ciPlotsContainer[[paste0(method[i], "Plot")]] <- pl

    }
  }

  return()

}

.semMakeSingleCiPlot <- function(ciData, title, irt = FALSE, cutoff = NA) {

  if (!irt) {
    dat <- as.data.frame(ciData)
    colnames(dat)[2:3] <- c("lower", "upper")
    dat$tscore <- dat$score
    pl <- ggplot2::ggplot(dat) +
      ggplot2::geom_point(ggplot2::aes(x = score, y = tscore), size = 2.5) +
      ggplot2::geom_errorbar(ggplot2::aes(x = score, ymin = lower, ymax = upper), width = 0.5) +
      ggplot2::labs(x = gettext("Sum Score"), y = gettext("True Score Estimate"))
  } else {
    dat <- as.data.frame(ciData)
    colnames(dat) <- c("score", "lower", "upper")
    dat$tscore <- dat$score
    pl <- ggplot2::ggplot(dat) +
      ggplot2::geom_ribbon(ggplot2::aes(x = score, ymin = lower, ymax = upper), fill = "grey80") +
      ggplot2::geom_line(ggplot2::aes(x = score, y = tscore)) +
      ggplot2::labs(x = gettext("Sum Score"), y = gettext("True Score Estimate"))
  }

  if (!is.na(cutoff)) {
    pl <- pl + ggplot2::geom_hline(yintercept = cutoff, linetype = "dashed", color = "red")
  }
  pl <- pl + jaspGraphs::themeJaspRaw() + jaspGraphs::geom_rangeframe()
  outPlot <- createJaspPlot(pl, title = title, width = 400, height = 400)

  return(outPlot)

}


##### the functions to compute the sems #####

#' if not stated otherwise:
#' X is the data matrix
#' K is the number of splits
#' nc is the number of response categories
#' caseMin is the minimum number of cases in a group
#' scrs is a vector of sum scores

.semThorn <- function(X, nc, caseMin, scoresObj) {

  prep <- .semPrepareSumScores(X, K = 2)
  partSUMS <- prep$partSUMS
  out <- .semPrepareOutMatrix(ncol(X), nc, scoresObj)
  fun <- function(partSUMS, ind, cc) {
    return(sd(partSUMS[ind, 1] - partSUMS[ind, 2]))
  }

  out <- .semComputeWithCaseMin(out, scoresObj[["observedScores"]], caseMin, partSUMS, fun)
  return(out)
}

.semFeldt <- function(X, K, nc, caseMin, scoresObj) {

  prep <- .semPrepareSumScores(X, K)
  partSUMS <- prep$partSUMS
  d <- prep$d
  out <- .semPrepareOutMatrix(ncol(X), nc, scoresObj)
  fun <- function(partSUMS, ind, cc) {
    K <- ncol(partSUMS)

    col_means <- colMeans(partSUMS)    # Global marginal means (X_j)
    grand_mean <- mean(col_means)    # Global grand mean (M)
    group <- partSUMS[ind, , drop = FALSE]
    row_means <- rowMeans(group)             # Person means (X_i)

    # Construct Feldt's deviation term
    mean_diff <- group -
      matrix(row_means, length(ind), K, byrow = FALSE) -
      matrix(col_means - grand_mean, length(ind), K, byrow = TRUE)

    ret <- sqrt( d * sum(mean_diff^2) / ((K - 1) * length(ind)) )
    return(ret)
  }
  out <- .semComputeWithCaseMin(out, scoresObj[["observedScores"]], caseMin, partSUMS, fun)
  return(out)
}

.semMollenkopfFeldt <- function(X, K, nc, n_poly, scoresObj) {

  prep <- .semPrepareSumScores(X, K)
  partSUMS <- prep$partSUMS
  S <- scoresObj[["observedScores"]]
  d <- prep$d
  N <- nrow(X)
  out <- .semPrepareOutMatrix(ncol(X), nc, scoresObj)
  scores <- out[, 1]

  rawDiffK <- d * rowSums((partSUMS - matrix(colMeans(partSUMS), N, K, TRUE) - rowMeans(partSUMS) + mean(partSUMS))^2) / (K - 1)
  betaK <- coef(lm(rawDiffK ~ poly(S, n_poly, raw = TRUE)))
  scrs <- sqrt(betaK[1] + rowSums(matrix(betaK[-1], length(scores), n_poly, TRUE) * poly(scores, n_poly, raw = TRUE)))
  out[, 2] <- scrs

  return(out)
}

.semAnova <- function(X, nc, caseMin, scoresObj) {

  out <- .semPrepareOutMatrix(ncol(X), nc, scoresObj)
  # Emons (2023), Eq. 12: the general form of the ANOVA method, which also holds when
  # adjacent score groups were merged to reach the minimum group size. The second term
  # removes the true-score variance that a merged group carries; it vanishes for a
  # single score group because the sum score is constant there.
  fun <- function(X, ind, cc) {
    nit <- ncol(X)
    Z <- X[ind, , drop = FALSE]
    # equals nit * MS(items x persons) and is therefore never negative
    return(sqrt(max(0, nit / (nit - 1) * sum(diag(cov(Z))) - var(rowSums(Z)) / (nit - 1))))
  }
  out <- .semComputeWithCaseMin(out, scoresObj[["observedScores"]], caseMin, X, fun)

  return(out)
}

.semIrt <- function(X, nc, scores) {

  if (nc == 2) {
    ity <- "2PL"
  } else {
    ity <- "graded"
  }

  # Fit on ordered integer categories and use the original scores to compute the SEM.
  categoryScores <- lapply(X, function(item) sort(unique(item)))
  coded <- as.data.frame(Map(function(item, values) match(item, values) - 1L, X, categoryScores))
  res <- mirt::mirt(coded, model = 1, itemtype = ity)
  # x <- mirt::fscores(res)
  x <- seq(-5, 5, by = 0.1)

  cofs <- mirt::coef(res, IRTpars=TRUE)
  cofs$GroupPars <- NULL

  # we need to go with lists here because with ordinal items, we may encounter that
  # some items have a reduced number of answering categories because not all were chosen
  as <- sapply(cofs, function(x) x[, "a"])
  bs <- lapply(cofs, function(x) x[, grep("b", colnames(x))])

  nit <- length(as)
  outIRT <- matrix(NA, length(x), 2)

  if (nc == 2) {
    # we dont assume that for binary data items will end up with different number of answering categories
    # that would mean an item with no variance
    bs <- unlist(bs)
    # the item values are the category scores, so that the expected sum score and its SEM are on the
    # scale of the observed sum scores: number correct times the distance between the two values,
    # on top of the sum score when everything was answered with the lower value
    lo   <- min(X)
    step <- max(X) - min(X)
    for (i in 1:length(x)) {
      p <- plogis(as * (x[i] - bs))
      outIRT[i, 1] <- nit * lo + step * sum(p)
      outIRT[i, 2] <- step * sqrt(sum(p * (1 - p)))
    }

  } else {

    # prep once
    items <- lapply(1:nit, function(k) mirt::extract.item(res, k))
    for (i in 1:length(x)) {
      Theta <- matrix(x[i], ncol = 1)

      probs <- vector("list", nit)

      for (k in 1:nit) {
        # category probabilities at this theta
        P <- mirt::probtrace(items[[k]], Theta = Theta)

        # probtrace returns a 1 x nc matrix; turn into numeric vector
        probs[[k]] <- as.numeric(P)
      }

      # expected value per item: sum(category_score * prob)
      pprobs <- Map("*", probs, categoryScores)
      ev <- sapply(pprobs, sum)

      # item variances: sum((cat - EV)^2 * prob)
      dev <- Map("-", categoryScores, ev)
      dev <- lapply(dev, function(z) z^2)
      devPr <- Map("*", dev, probs)

      outIRT[i, 1] <- sum(ev)
      outIRT[i, 2] <- sqrt(sum(unlist(devPr)))
    }
  }
  colnames(outIRT) <- c("scores", "sem")
  discScores <- scores

  # because the irt method does not produce score groups but a continuous score along the scale, we need to group it
  outDt <- as.data.frame(outIRT)
  outOrdered <- outDt[order(outDt[, 1], decreasing = FALSE), ]
  uniqueOutOrdered <- unique(outOrdered)
  irtBinned <- approx(uniqueOutOrdered[, 1], uniqueOutOrdered[, 2], xout = discScores)$y
  # sum scores outside the range of the expected sum scores (the curve never reaches the lowest and
  # highest possible score) take the SEM at the nearest end of the latent trait scale
  irtBinned[discScores < min(uniqueOutOrdered[, 1])] <- uniqueOutOrdered[1, 2]
  irtBinned[discScores > max(uniqueOutOrdered[, 1])] <- uniqueOutOrdered[nrow(uniqueOutOrdered), 2]
  irtBinned[is.na(irtBinned)] <- uniqueOutOrdered[1, 2]
  outBinned <- data.frame(scores = discScores, sem = irtBinned)

  outIRT <- list(unbinned = outIRT, binned = outBinned)

  return(outIRT)

}

# The binomial methods (Lord, Keats, Lord generalized) treat the sum score as the number of
# correct responses, which only holds for items coded 0/1. The two values of dichotomous items
# can be coded otherwise (e.g. 1/2), so the items are recoded to 0/1 first. The SEM is on the
# scale of the original sum score, hence it is rescaled by the distance between the two values.
# For 0/1 data nothing changes.
.semBinaryCodes <- function(X) {
  lo <- min(X)
  hi <- max(X)
  return(list(X     = (X - lo) / (hi - lo),
              shift = ncol(X) * lo,   # sum score of a respondent who answered "0" on all items
              step  = hi - lo))       # sum score distance between two adjacent numbers correct
}

.semNumberCorrect <- function(scoresObj, bin) {
  x <- (scoresObj[["scores"]] - bin[["shift"]]) / bin[["step"]]
  # An observed binary score is an integer number correct, even with fractional codes.
  observed <- scoresObj[["counts"]] > 0L
  x[observed] <- round(x[observed])
  return(x)
}

.semLord <- function(X, scoresObj) {
  bin <- .semBinaryCodes(X)
  nit <- ncol(X)
  x <- .semNumberCorrect(scoresObj, bin)
  out_binom <- bin$step * sqrt(x * (nit - x) / (nit - 1))
  return(cbind(scoresObj$scores, out_binom))
}

.semKeats <- function(X, options, scoresObj) {

  bin <- .semBinaryCodes(X)
  nit <- ncol(X)
  x <- .semNumberCorrect(scoresObj, bin)
  S <- rowSums(bin$X)
  KR21 <- nit / (nit - 1) * (1 - (mean(S) * (nit - mean(S))) / (nit * var(S)))
  if (options[["userReliability"]]) {
    rel <- options[["reliabilityValue"]]
  } else {
    rel <- Bayesrel:::applyalpha(cov(bin$X))
  }
  correction <- (1 - rel) / (1 - KR21)
  ou_binom2 <- bin$step * sqrt(x * (nit - x) / (nit - 1) * correction)

  return(cbind(scoresObj$scores, ou_binom2))
}

# X = dataset, K = number of splits, counts = counts per score group
.semLord2 <- function(X, K, scoresObj, caseMin) {

  nc <- 2
  bin <- .semBinaryCodes(X)
  prep <- .semPrepareSumScores(bin$X, K)
  cc <- prep$cc
  partSUMS <- prep$partSUMS # number of correct responses per test part

  out <- .semPrepareOutMatrix(ncol(X), nc, scoresObj)

  fun <- function(partSUMS, ind, cc) {
    ccmat <- matrix(cc, length(ind), length(cc), byrow = TRUE)
    ret <- sqrt(mean(rowSums(partSUMS[ind, ] * (ccmat - partSUMS[ind, ]) / (ccmat - 1))))
    return(ret)
  }
  out <- .semComputeWithCaseMin(out, scoresObj[["observedScores"]], caseMin, partSUMS, fun, cc)
  out[, "sem"] <- bin$step * out[, "sem"]

  return(out)

}



#### Helper functions ####
#' X is the data matrix
#' nc is the number of response categories
#' K is the number of splits

.semSumScores <- function(X) {
  scores <- rowSums(X)
  if (all(scores == trunc(scores)))
    return(scores)

  # Group equivalent decimal totals despite rounding differences in their sums.
  magnitude <- max(abs(scores), max(abs(X)))
  round(scores, digits = 14L - floor(log10(magnitude)))
}

#' this function counts the sum scores and returns the scores and their counts
.semCounts <- function(X) {
  S <- .semSumScores(X)
  # Retain intermediate rows for whole-number scores. Fractional scores need
  # the observed values, since their spacing depends on the item coding.
  scores <- if (all(S == trunc(S))) seq.int(min(S), max(S)) else sort(unique(S))
  counts <- tabulate(match(S, scores), nbins = length(scores))
  return(list(counts = counts, scores = scores, observedScores = S))
}

#' this function prepares the sum scores for the SEM computations:
#' for some functions it implements the split and saves the sum scores of the test parts
.semPrepareSumScores <- function(X, K) {

  nit <- ncol(X)
  N <- nrow(X)

  partSUMS <- matrix(NA, N, K)

  if (K < nit) {

    k <- split(seq_len(nit), 1:K)

    for (i in 1:K) {
      partSUMS[, i] <- rowSums(X[, k[[i]], drop = FALSE])
    }

    cc <- sapply(k, length)
    d <- nit / mean(cc)

  }

  if (K == nit) {
    for (i in 1:K) {
      partSUMS[, i] <- X[, i]
    }
    cc <- rep(1, K)
    d <- nit
  }

  return(list(partSUMS = partSUMS, d = d, cc = cc))
}

#' this function prepares the output matrix for the SEM computations
.semPrepareOutMatrix <- function(nit, nc, scrs) {
  scores <- scrs$scores
  counts <- scrs$counts
  out <- matrix(NA_real_, length(scores), 4, dimnames = list(NULL, c("score", "sem", "counts", "collapsed")))
  out[, 1] <- scores
  out[, 3] <- counts
  out[, 4] <- FALSE

  return(out)
}

#' this function computes the SEMs for the different score groups
#' there is a special treatment to collapse some scores into groups if they do not reach the min size
#' out is the output matrix from the previous function
#' S is a vector with the sum scores
#' partSUMS is a matrix with the sum scores of the test parts
#' fun is the function that computes the SEM, this one differs for each method
#' cc is a vector with the number of items in each test part, this is only needed for the Lord's compound method
.semComputeWithCaseMin <- function(out, S, caseMin, partSUMS, fun, cc = NULL) {
  scores <- out[, "score"]
  counts <- out[, "counts"]
  groupEnds <- integer()
  groupCount <- 0L
  for (i in seq_along(counts)) {
    groupCount <- groupCount + counts[i]
    if (groupCount >= caseMin) {
      groupEnds <- c(groupEnds, i)
      groupCount <- 0L
    }
  }
  if (length(groupEnds) == 0L)
    return(out)

  # A short tail joins the last whole group so that no respondent belongs to two groups.
  groupEnds[length(groupEnds)] <- length(scores)
  groupStarts <- c(1L, utils::head(groupEnds, -1L) + 1L)
  for (i in seq_along(groupEnds)) {
    group <- seq.int(groupStarts[i], groupEnds[i])
    ind <- which(S %in% scores[group])
    out[group, "sem"] <- fun(partSUMS, ind, cc)
    out[group, "collapsed"] <- length(group) > 1L
  }
  return(out)
}

#' this function computes the confidence intervals for the sum scores
#' computes two CIs, one for the table and one for the plot in JASP
#' out is the output matrix from the sem functions, that is, it contains the sem values
#' scores is a vector with the sum scores
#' ciLevelTable is the confidence level for the table
#' ciLevelPlots is the confidence level for the plots
.semComputeCis <- function(out, scores, ciLevelTable, ciLevelPlots) {

  cis <- matrix(NA, nrow(out), 4)
  zValueTable <- qnorm(1 - (1 - ciLevelTable) / 2)
  zValuePlots <- qnorm(1 - (1 - ciLevelPlots) / 2)
  for (i in 1:nrow(out)) {
    # a conditional SEM of exactly zero means that no variation was observed within the
    # score group, which typically happens at the lowest and highest possible sum score;
    # the zero-width interval that follows would suggest perfect precision, so we leave
    # the bounds missing instead (see Emons, 2023)
    if (is.na(out[i, 2]) || out[i, 2] == 0) next
    cis[i, ] <- c(scores[i] - zValueTable * out[i, 2], scores[i] + zValueTable * out[i, 2],
                   scores[i] - zValuePlots * out[i, 2], scores[i] + zValuePlots * out[i, 2])
  }

  return(cis)
}

#' this function checks whether any of the selected methods yields a conditional SEM of
#' exactly zero, that is, no variation was observed within a score group; the tables
#' then carry an explanatory footnote
.semAnyZeroSem <- function(jaspResults, options) {

  selected <- options[["selected"]]
  if (length(selected) == 0) return(FALSE)

  method <- names(selected)
  for (i in seq_along(selected)) {
    out <- jaspResults[["semMainContainer"]][[paste0(method[i], "State")]]$object
    if (is.null(out)) next
    if (!is.null(names(out))) out <- out$binned # then we have IRT
    if (any(out[, 2] == 0, na.rm = TRUE)) return(TRUE)
  }

  return(FALSE)
}

#' this might be the most important function :-
.semOptionsHelper <- function(options, dataset, ready) {

  if (!ready) return(options)

  nc <- length(unique(c(as.matrix(dataset))))

  # Define the options and their corresponding pretty names
  optionsFull <- list(
    thorndike = list(name = "Thorndike",
                     funString = ".semThorn(dataset, nc = nc, caseMin = options$minimumGroupSize, scrs)",
                     dependencies = c("thorndike", "minimumGroupSize")),
    feldt = list(name = "Feldt",
                 funString = ".semFeldt(dataset, K = as.numeric(options$feldtNumberOfSplits), nc = nc, caseMin = options$minimumGroupSize, scrs)",
                 dependencies = c("feldt", "feldtNumberOfSplits", "minimumGroupSize")),
    mollenkopfFeldt = list(name = "Mollenkopf-Feldt",
                           funString = ".semMollenkopfFeldt(dataset, K = as.numeric(options$mollenkopfFeldtNumberOfSplits), nc = nc, n_poly = options$mollenkopfFeldtPolyDegree, scrs)",
                           dependencies = c("mollenkopfFeldt", "mollenkopfFeldtNumberOfSplits", "mollenkopfFeldtPolyDegree")),
    anova = list(name = "ANOVA",
                 funString = ".semAnova(dataset, nc = nc, caseMin = options$minimumGroupSize, scrs)",
                 dependencies = c("anova", "minimumGroupSize")),
    irt = list(name = ifelse(nc == 2, "IRT-2PLM", "IRT-GRM"),
               funString = ".semIrt(dataset, nc = nc, scores)",
               dependencies = "irt"),
    lord = switch(as.character(nc),
                  "2" = list(name = "Lord",
                             funString = ".semLord(dataset, scrs)",
                             dependencies = "lord"),
                  list(name = NA,
                       funString = NA,
                       dependencies = NA)),
    keats = switch(as.character(nc),
                   "2" = list(name = "Keats",
                              funString = ".semKeats(dataset, options, scrs)",
                              dependencies = c("keats", "userReliability", "reliabilityValue")),
                   list(name = NA,
                        funString = NA,
                        dependencies = NA)),
    lord2 = switch(as.character(nc),
                   "2" = list(name = gettext("Lord generalized"),
                              funString = ".semLord2(dataset, as.numeric(options$lord2NumberOfSplits), scrs, options$minimumGroupSize)",
                              dependencies = c("lord2", "lord2NumberOfSplits", "minimumGroupSize")),
                   list(name = NA,
                        funString = NA,
                        dependencies = NA))

  )

  # Initialize the output list
  outList <- list()
  # Loop through the options and append to the list if the option is selected
  for (option in names(optionsFull)) {
    if (options[[option]]) {
      outList[[option]] <- optionsFull[[option]]
    }
  }

  options[["selected"]] <- outList
  return(options)
}

