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
intraclassCorrelationInternal <- function(jaspResults, dataset, options) {

  jaspResults[["table"]] <- .handleIntraclassCorrelation(dataset, options)

  return()
}


.handleIntraclassCorrelation <- function(dataset, options) {

  jaspBase::.hasErrors(
    dataset = dataset,
    type = "infinity",
    exitAnalysisIfErrors = TRUE
  )

  # Create the JASP Table
  jaspTable <- createJaspTable(title = gettext("Intraclass Correlation"))
  jaspTable$info <- gettext("Intraclass correlation coefficients (ICC) with optional confidence intervals for assessing absolute agreement or consistency among raters.")
  jaspTable$addColumnInfo(name = "type", title = gettext("Type"), type = "string")
  jaspTable$addColumnInfo(name = "ICC", title = gettext("Point Estimate"), type = "number")
  formattedCIPercent <- format(
    100 * options[["ciLevel"]],
    digits = 3,
    drop0trailing = TRUE
  )

  if (options[["ci"]]) {
    jaspTable$addColumnInfo(
      name = "lower bound",
      title = gettextf("Lower %1$s%% CI", formattedCIPercent),
      type = "number"
    )
    jaspTable$addColumnInfo(
      name = "upper bound",
      title = gettextf("Upper %1$s%% CI", formattedCIPercent),
      type = "number"
    )
  }
  jaspTable$dependOn(
    options = c(
      "variables",
      "ci",
      "ciLevel",
      "iccType",
      "averagedRating"
    )
  )

  if (ncol(dataset) < 2L) {
    jaspTable$addFootnote(gettext("Please select at least 2 columns"))
    return(jaspTable)
  }

  # Exclude subjects who contribute no ratings before counting observations or fitting the model.
  ratingCounts <- rowSums(!is.na(dataset))
  dataset <- dataset[ratingCounts > 0L, , drop = FALSE]
  ratingCounts <- ratingCounts[ratingCounts > 0L]
  if (nrow(dataset) < 2L) {
    jaspTable$setError(gettext("Intraclass correlation requires at least two subjects with ratings."))
    return(jaspTable)
  }
  if (all(ratingCounts < 2L)) {
    jaspTable$setError(gettext("Intraclass correlation requires repeated ratings for at least one subject. Each subject has only one rating in the selected columns."))
    return(jaspTable)
  }

  type <- toupper(options[["iccType"]])
  oneWay <- type == "ICC1"
  if (oneWay) {
    totalRatings <- sum(ratingCounts)
    effectiveRatings <- (totalRatings - sum(ratingCounts^2) / totalRatings) / (nrow(dataset) - 1L)
    icc <- .iccOneWay(dataset, ratingCounts, effectiveRatings, options)
  } else {
    fit <- try(psych::ICC(dataset, alpha = 1 - options[["ciLevel"]]), silent = TRUE)
    if (inherits(fit, "try-error")) {
      jaspTable$setError(gettext("The ICC model could not be estimated. Check that multiple raters have rated some of the same subjects and that the ratings vary."))
      return(jaspTable)
    }
    resultType <- if (options[["averagedRating"]]) paste0(type, "k") else type
    icc <- fit[["results"]][fit[["results"]][["type"]] == resultType, , drop = FALSE]
  }

  if (!is.finite(icc[["ICC"]])) {
    jaspTable$setError(gettext("The ICC is undefined for the selected ratings. Check that there is variation among subjects."))
    return(jaspTable)
  }

  icc[["type"]] <- paste0(type, if (options[["averagedRating"]]) ",k" else ",1")
  cols <- c("type", "ICC")
  if (options[["ci"]])
    cols <- c(cols, "lower bound", "upper bound")
  jaspTable$setData(icc[, cols, drop = FALSE])

  jaspTable$addFootnote(gettextf(
    "%1$s subjects and %2$s raters/measurements. ICC type as referenced by Shrout & Fleiss (1979).",
    nrow(dataset), ncol(dataset)
  ))
  if (oneWay && options[["averagedRating"]] && any(ratingCounts != ncol(dataset))) {
    jaspTable$addFootnote(gettextf("The averaged ICC uses an effective number of %1$s ratings per subject.",
                                   format(effectiveRatings, digits = 3)))
  }
  unequalRatings <- if (oneWay) length(unique(ratingCounts)) > 1L else anyNA(dataset)
  if (options[["ci"]] && unequalRatings)
    jaspTable$addFootnote(gettext("The F-based confidence interval is approximate when ratings are incomplete."))

  return(jaspTable)
}

# One-way random-effects ANOVA. Rating columns are exchangeable within subjects.
# With unequal rating counts, use the effective group size and the F approximation
# of Thomas and Hultquist (1978) and Donner (1979).
.iccOneWay <- function(dataset, ratingCounts, effectiveRatings, options) {
  dfBetween <- nrow(dataset) - 1L
  dfWithin <- sum(ratingCounts) - nrow(dataset)
  subjectMeans <- rowMeans(dataset, na.rm = TRUE)
  grandMean <- stats::weighted.mean(subjectMeans, ratingCounts)
  msBetween <- sum(ratingCounts * (subjectMeans - grandMean)^2) / dfBetween
  msWithin <- sum((as.matrix(dataset) - subjectMeans)^2, na.rm = TRUE) / dfWithin

  # For an average of effectiveRatings ratings this reduces to 1 - MSW / MSB.
  k <- if (options[["averagedRating"]]) 1 else effectiveRatings
  coefficient <- function(between) (between - msWithin) / (between + (k - 1) * msWithin)
  result <- data.frame(ICC = coefficient(msBetween))
  if (options[["ci"]]) {
    alphaTail <- (1 - options[["ciLevel"]]) / 2
    result[["lower bound"]] <- coefficient(msBetween / stats::qf(alphaTail, dfBetween, dfWithin, lower.tail = FALSE))
    result[["upper bound"]] <- coefficient(msBetween * stats::qf(alphaTail, dfWithin, dfBetween, lower.tail = FALSE))
  }
  return(result)
}

