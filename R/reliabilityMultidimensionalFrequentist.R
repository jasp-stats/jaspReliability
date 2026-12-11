#' @importFrom jaspBase createJaspContainer createJaspHtml createJaspPlot createJaspState createJaspTable progressbarTick startProgressbar
#' @importFrom stats cor cov sd complete.cases quantile qnorm

# Dependencies that invalidate the fitted model (and therefore everything downstream).
# ciLevel is included because the Wald interval is produced by the fit itself; refitting is cheap.
# fitMeasures is included because the fit measures are computed by the fit, not at display time.
.multiDimFreqBaseDependencies <- c(
  "factors", "reverseScaledItems", "modelType", "naAction", "ciLevel", "fitMeasures",
  "ciMethod", "bootstrapSamples", "setSeed", "seed", "samplesSavingDisabled"
)

# the bootstrap samples are reused across confidence levels, and the resamples are fitted without
# fit measures, so they are kept outside the state container and depend on everything above except
# ciLevel and fitMeasures
.multiDimFreqBootDependencies <- setdiff(.multiDimFreqBaseDependencies, c("ciLevel", "fitMeasures"))

# the if-item-dropped refits yield omega_t and omega_h together, and neither the interval settings nor
# the fit measures enter them, so they are cached outside the state container on the options that
# change the refits only. The two if-item-dropped checkboxes are deliberately absent: they only choose
# which of the cached columns is shown.
.multiDimFreqItemDeletedDependencies <- c("factors", "reverseScaledItems", "modelType", "naAction")

#' @export
reliabilityMultidimensionalFrequentistInternal <- function(jaspResults, dataset, options) {

  allItems <- .multiDimGetItems(options)
  ready    <- .multiDimReady(options)

  # option names match the other reliability analyses, so the shared helpers only need the item list
  optTmp <- options
  optTmp[["variables"]] <- allItems

  if (ready) {
    dataset <- dataset[, allItems, drop = FALSE]
    if (length(options[["reverseScaledItems"]]) > 0L)
      dataset <- .reverseScoreItems(dataset, optTmp)
    # under listwise deletion the model sees only the complete cases, so the observation and
    # variance checks must be evaluated on those rows rather than on the full dataset
    .checkErrors(.multiDimFreqAnalysisData(dataset, options), optTmp)
  }

  model <- .multiDimFreqComputeModel(jaspResults, dataset, options, ready, allItems)

  .multiDimFreqScaleTable(jaspResults, dataset, model, options, ready)
  .multiDimFreqItemTable(jaspResults, dataset, model, options, ready, allItems)
  .multiDimFreqFitTable(jaspResults, model, options, ready)
  .multiDimFreqLoadingsTable(jaspResults, model, options, ready, allItems)

  return()
}


#### Helpers ####

.getStateContainerMDF <- function(jaspResults) {
  if (!is.null(jaspResults[["stateContainer"]]))
    return(jaspResults[["stateContainer"]])

  jaspResults[["stateContainer"]] <- createJaspContainer(dependencies = .multiDimFreqBaseDependencies)
  return(jaspResults[["stateContainer"]])
}

# descriptive statistics computed outside the factor model (scale scores, item-rest correlations)
# must use the same rows as the fit: complete cases under listwise deletion, and under FIML every
# row with at least one observed item (a respondent missing on all items contributes nothing to
# FIML either, but would otherwise turn rowMeans()/rowSums() into NaN or a silent zero score)
.multiDimFreqAnalysisData <- function(dataset, options) {
  if (options[["naAction"]] != "listwise")
    return(dataset[rowSums(!is.na(dataset)) > 0L, , drop = FALSE])
  return(dataset[complete.cases(dataset), , drop = FALSE])
}

.multiDimFreqMissing <- function(options) {
  if (options[["naAction"]] == "listwise") "listwise" else "fiml"
}

# the names shown as column headers of the loadings table, taken from the factors form so the
# table matches what the user typed rather than showing f1, f2, ...
.multiDimFreqFactorTitles <- function(options) {
  facs  <- options[["factors"]]
  keep  <- vapply(facs, function(f) length(unlist(f[["indicators"]])) > 0L, logical(1))
  vapply(facs[keep], function(f) as.character(f[["title"]]), character(1))
}

# one fit of the factor model. lavaan reports convergence and identification problems through
# warnings; these are suppressed here and reported through the diagnostics instead, so the user
# gets a translated footnote rather than raw lavaan output
.multiDimFreqFit <- function(dataset, options, modelSyntax, fitMeasures) {
  try(suppressWarnings(Bayesrel::omegasCFA(
    data         = as.data.frame(dataset),
    model        = modelSyntax,
    model.type   = options[["modelType"]],
    interval     = options[["ciLevel"]],
    missing      = .multiDimFreqMissing(options),
    fit.measures = fitMeasures
  )), silent = TRUE)
}

.multiDimFreqMinimumGroupSize <- function(options) {
  if (options[["modelType"]] == "biFactor") 3L else 2L
}

# builds the model syntax for the reduced item set used by the if-item-dropped statistics
.multiDimFreqReducedSyntax <- function(factors, item, minimumSize) {
  reduced <- lapply(factors, function(f) setdiff(unlist(f[["indicators"]]), item))
  sizes   <- lengths(reduced)
  if (any(sizes[sizes > 0L] < minimumSize))
    return(NULL)
  lines <- character(0)
  fi    <- 0L
  for (f in reduced) {
    if (length(f) == 0L) next
    fi    <- fi + 1L
    lines <- c(lines, sprintf("f%d =~ %s", fi, paste(f, collapse = " + ")))
  }
  if (fi < 2L)                            # fewer than two factors left
    return(NULL)
  return(paste(lines, collapse = "\n"))
}

.multiDimFreqOmegaTLabel <- function() gettext("McDonald's ωₜ")
.multiDimFreqOmegaHLabel <- function() gettext("McDonald's ωₕ")

# footnotes derived from the state of the fitted model; these are the conditions under which
# lavaan still returns numbers that should not be read as ordinary estimates
.multiDimFreqDiagnosticsFootnotes <- function(model, options) {
  diagnostics <- model[["fit"]][["diagnostics"]]
  if (is.null(diagnostics))
    return(character(0))

  notes <- character(0)
  if (!diagnostics[["se.available"]] && model[["ciMethod"]] == "analytic") {
    # when the general factor is known to be unidentified, that footnote already names the cause,
    # so this one only reports the consequence instead of guessing at it a second time
    notes <- c(notes, if (.multiDimGeneralFactorUnidentified(options))
      gettext("Standard errors could not be computed for this model, so no confidence intervals are reported.")
    else
      gettext("Standard errors could not be computed, so no confidence intervals are reported. The factor model is probably not identified."))
  }
  if (!diagnostics[["admissible"]])
    notes <- c(notes, gettext("The factor model solution is inadmissible, for example because of a negative variance estimate. The coefficients may fall outside the interval [0, 1]."))

  return(notes)
}


#### Compute ####

.multiDimFreqComputeModel <- function(jaspResults, dataset, options, ready, allItems) {

  if (!is.null(.getStateContainerMDF(jaspResults)[["modelObj"]]$object))
    return(.getStateContainerMDF(jaspResults)[["modelObj"]]$object)

  model <- list(modelType      = options[["modelType"]],
                k              = length(allItems),
                items          = allItems,
                ciMethod = options[["ciMethod"]])

  if (!ready)
    return(model)

  # caught here rather than by Bayesrel's own stop(), so the message is translated and actionable
  if (options[["modelType"]] == "biFactor" && .multiDimHasCrossLoadings(options)) {
    model[["error"]] <- gettext("The bi-factor model does not support items that load on more than one factor. Assign each item to a single factor, or select the second-order or correlated-factors model.")
    return(model)
  }

  # With two items on a bi-factor group, the covariance can identify at most the product of
  # its two specific loadings. Changing the loadings and residual variances can change omega_t
  # while leaving the fitted covariance unchanged.
  sizes <- vapply(options[["factors"]], function(f) length(unlist(f[["indicators"]])), integer(1))
  if (any(sizes[sizes > 0L] < .multiDimFreqMinimumGroupSize(options))) {
    model[["error"]] <- gettext("The bi-factor model requires at least three items per group factor. Add items to the group or select the second-order or correlated-factors model.")
    return(model)
  }

  fit <- .multiDimFreqFit(dataset, options, .multiDimBuildModel(options), options[["fitMeasures"]])

  if (inherits(fit, "try-error")) {
    model[["error"]] <- jaspBase::.extractErrorMessage(fit)
    return(model)
  }

  # a model the optimizer never reached produces coefficients that must not be interpreted at all,
  # so this is an error rather than a footnote
  if (!fit[["diagnostics"]][["converged"]]) {
    model[["error"]] <- gettext("The factor model did not converge, so the coefficients cannot be interpreted. Consider a different model, or check the items assigned to each factor.")
    return(model)
  }

  model[["fit"]] <- fit

  stateContainer <- .getStateContainerMDF(jaspResults)
  stateContainer[["modelObj"]] <- createJaspState(model)

  return(model)
}


# Percentile bootstrap for the omega coefficients: the Wald interval of a ratio such as omega is
# symmetric and can run outside [0, 1], so resampling is offered as an alternative. The samples
# are cached independently of ciLevel, so changing the confidence level only recomputes quantiles.
.multiDimFreqBootstrap <- function(jaspResults, dataset, options, model, ready) {

  if (options[["ciMethod"]] != "bootstrapped" || !ready || !is.null(model[["error"]]))
    return(NULL)

  if (!is.null(jaspResults[["bootSamples"]]$object))
    return(jaspResults[["bootSamples"]]$object)

  nBoot       <- options[["bootstrapSamples"]]
  modelSyntax <- .multiDimBuildModel(options)
  correlated  <- options[["modelType"]] == "correlated"
  bootData    <- .multiDimFreqAnalysisData(dataset, options)
  n           <- nrow(bootData)

  samples <- matrix(NA_real_, nBoot, 2L, dimnames = list(NULL, c("omegaT", "omegaH")))

  jaspBase::.setSeedJASP(options)
  startProgressbar(nBoot, label = gettext("Bootstrapping the omega coefficients"))

  for (i in seq_len(nBoot)) {
    resample <- bootData[sample.int(n, size = n, replace = TRUE), , drop = FALSE]
    fitBoot  <- .multiDimFreqFit(resample, options, modelSyntax, FALSE)
    # a resample that fails to converge contributes nothing rather than a misleading value
    if (!inherits(fitBoot, "try-error") && isTRUE(fitBoot[["diagnostics"]][["converged"]])) {
      samples[i, "omegaT"] <- fitBoot[["omega_t"]][["est"]]
      if (!correlated)
        samples[i, "omegaH"] <- fitBoot[["omega_h"]][["est"]]
    }
    progressbarTick()
  }

  if (options[["samplesSavingDisabled"]])
    return(samples)

  bootState <- createJaspState(samples)
  bootState$dependOn(options = .multiDimFreqBootDependencies)
  jaspResults[["bootSamples"]] <- bootState

  return(samples)
}


# omega if an item is dropped: the model is refit once per item with that item removed from its
# factor(s). Skip refits that leave a factor below the model's minimum group size.
.multiDimFreqItemDeleted <- function(jaspResults, dataset, options, allItems) {

  if (!is.null(jaspResults[["itemDeletedObj"]]$object))
    return(jaspResults[["itemDeletedObj"]]$object)

  # under listwise deletion the full model drops any row missing on any of the k items; without
  # this, a row missing only the dropped item would re-enter its refit, changing the sample along
  # with the item and making the comparison meaningless
  dataset     <- .multiDimFreqAnalysisData(dataset, options)
  k           <- length(allItems)
  omegaT      <- rep(NA_real_, k)
  omegaH      <- rep(NA_real_, k)
  minimumSize <- .multiDimFreqMinimumGroupSize(options)
  # a converged but inadmissible refit is reported with its estimates and a footnote, as for the
  # full model; the coefficient's range cannot tell, since an inadmissible solution can lie inside [0, 1]
  inadmissible <- rep(FALSE, k)

  startProgressbar(k, label = gettext("Computing item statistics (refitting the model once per item)"))

  for (i in seq_len(k)) {
    syntax <- .multiDimFreqReducedSyntax(options[["factors"]], allItems[i], minimumSize)
    if (is.null(syntax)) {
      progressbarTick()
      next
    }
    reducedData <- dataset[, setdiff(allItems, allItems[i]), drop = FALSE]
    fitReduced  <- .multiDimFreqFit(reducedData, options, syntax, FALSE)

    if (!inherits(fitReduced, "try-error") && isTRUE(fitReduced[["diagnostics"]][["converged"]])) {
      inadmissible[i] <- !isTRUE(fitReduced[["diagnostics"]][["admissible"]])
      omegaT[i] <- fitReduced[["omega_t"]][["est"]]
      if (.multiDimOmegaHEstimable(options))
        omegaH[i] <- fitReduced[["omega_h"]][["est"]]
    }
    progressbarTick()
  }

  out <- list(omegaT = omegaT, omegaH = omegaH, inadmissible = inadmissible)
  itemState <- createJaspState(out)
  itemState$dependOn(options = .multiDimFreqItemDeletedDependencies)
  jaspResults[["itemDeletedObj"]] <- itemState

  return(out)
}


#### Tables ####

.multiDimFreqScaleTable <- function(jaspResults, dataset, model, options, ready) {

  if (!is.null(.getStateContainerMDF(jaspResults)[["scaleTable"]]$object))
    return()

  scaleTable <- createJaspTable(gettext("Frequentist Scale Reliability Statistics"))
  scaleTable$dependOn(options = c("meanSdScoresMethod"))
  scaleTable$position <- 1

  ci <- format(100 * options[["ciLevel"]], digits = 3, drop0trailing = TRUE)
  scaleTable$addColumnInfo(name = "coefficient", title = gettext("Coefficient"), type = "string")
  scaleTable$addColumnInfo(name = "estimate",    title = gettext("Estimate"),    type = "number")
  scaleTable$addColumnInfo(name = "lower", title = gettext("Lower"), type = "number", overtitle = gettextf("%s%% CI", ci))
  scaleTable$addColumnInfo(name = "upper", title = gettext("Upper"), type = "number", overtitle = gettextf("%s%% CI", ci))

  stateContainer <- .getStateContainerMDF(jaspResults)
  stateContainer[["scaleTable"]] <- scaleTable

  if (!ready) {
    scaleTable$addFootnote(gettext("Please assign at least two factors with at least two items each."))
    return()
  }
  if (!is.null(model[["error"]])) {
    scaleTable$setError(model[["error"]])
    return()
  }

  fit        <- model[["fit"]]
  correlated <- options[["modelType"]] == "correlated"
  bootSamples <- .multiDimFreqBootstrap(jaspResults, dataset, options, model, ready)

  # the interval is taken from the resampling distribution when the user asked for it, and from
  # the Wald interval of the fit otherwise
  interval <- function(key, waldConf) {
    if (is.null(bootSamples))
      return(if (is.null(waldConf)) c(NA_real_, NA_real_) else waldConf)
    samp <- bootSamples[, key]
    if (all(is.na(samp)))
      return(c(NA_real_, NA_real_))
    probs <- c((1 - options[["ciLevel"]]) / 2, 1 - (1 - options[["ciLevel"]]) / 2)
    unname(quantile(samp, probs = probs, na.rm = TRUE))
  }

  rows <- list()
  addCoefRow <- function(label, key, est, waldConf) {
    ci <- interval(key, waldConf)
    list(coefficient = label, estimate = est, lower = ci[1], upper = ci[2])
  }
  addStatRow <- function(label, value) {
    list(coefficient = label, estimate = value, lower = NA_real_, upper = NA_real_)
  }

  rows[[length(rows) + 1L]] <- addCoefRow(.multiDimFreqOmegaTLabel(), "omegaT",
                                          fit[["omega_t"]][["est"]], fit[["omega_t"]][["conf"]])

  # omega_h of an unidentified general factor keeps its row but is left empty
  footnotes <- .multiDimFreqDiagnosticsFootnotes(model, options)
  if (.multiDimOmegaHEstimable(options)) {
    rows[[length(rows) + 1L]] <- addCoefRow(.multiDimFreqOmegaHLabel(), "omegaH",
                                            fit[["omega_h"]][["est"]], fit[["omega_h"]][["conf"]])
  } else if (.multiDimHasOmegaH(options)) {
    rows[[length(rows) + 1L]] <- addStatRow(.multiDimFreqOmegaHLabel(), NA_real_)
    footnotes <- c(footnotes, .multiDimOmegaHNotIdentifiedNote())
  } else {
    footnotes <- c(footnotes, .multiDimOmegaHFootnote(options))
  }

  scoreData <- .multiDimFreqAnalysisData(dataset, options)
  pairwise  <- options[["naAction"]] != "listwise"
  cc <- cor(dataset, use = if (pairwise) "pairwise.complete.obs" else "complete.obs")
  rows[[length(rows) + 1L]] <- addStatRow(gettext("Average interitem correlation"), mean(cc[lower.tri(cc)]))

  rows[[length(rows) + 1L]] <- addStatRow(gettext("Mean"), .scoreStatistic(scoreData, options[["meanSdScoresMethod"]], mean))
  rows[[length(rows) + 1L]] <- addStatRow(gettext("SD"), .scoreStatistic(scoreData, options[["meanSdScoresMethod"]], sd))
  footnotes <- c(footnotes, .incompleteScoresFootnote(scoreData))

  scaleTable$setData(do.call(rbind.data.frame, c(rows, stringsAsFactors = FALSE)))

  if (options[["ciMethod"]] == "bootstrapped" && !is.null(bootSamples)) {
    failed <- sum(is.na(bootSamples[, "omegaT"]))
    if (failed > 0L)
      footnotes <- c(footnotes, gettextf("%1$i of %2$i bootstrap samples did not converge and were excluded from the interval.",
                                         failed, nrow(bootSamples)))
  }
  for (note in footnotes[footnotes != ""])
    scaleTable$addFootnote(note)

  return()
}


.multiDimFreqItemTable <- function(jaspResults, dataset, model, options, ready, allItems) {

  showOmegaT <- options[["itemDroppedOmegaT"]]
  showOmegaH <- options[["itemDroppedOmegaH"]] && .multiDimHasOmegaH(options)
  showRest   <- options[["itemRestCorrelation"]]
  if (!(showOmegaT || showOmegaH || showRest) ||
      !is.null(.getStateContainerMDF(jaspResults)[["itemTable"]]$object))
    return()

  itemTable <- createJaspTable(gettext("Frequentist Individual Item Reliability Statistics"))
  itemTable$dependOn(options = c("itemDroppedOmegaT", "itemDroppedOmegaH", "itemRestCorrelation"))
  itemTable$position <- 2

  itemTable$addColumnInfo(name = "item", title = gettext("Item"), type = "string")
  if (showOmegaT)
    itemTable$addColumnInfo(name = "omegaT", title = gettext("McDonald's ωₜ (if item dropped)"), type = "number")
  if (showOmegaH)
    itemTable$addColumnInfo(name = "omegaH", title = gettext("McDonald's ωₕ (if item dropped)"), type = "number")
  if (showRest)
    itemTable$addColumnInfo(name = "itemRestCorrelation", title = gettext("Item-rest correlation"), type = "number")

  stateContainer <- .getStateContainerMDF(jaspResults)
  stateContainer[["itemTable"]] <- itemTable

  if (!ready)
    return()
  if (!is.null(model[["error"]])) {
    itemTable$setError(model[["error"]])
    return()
  }

  df <- data.frame(item = jaspBase::decodeColNames(allItems), stringsAsFactors = FALSE)

  footnotes <- character(0)
  if (showOmegaT || showOmegaH) {
    deleted <- .multiDimFreqItemDeleted(jaspResults, dataset, options, allItems)
    if (showOmegaT) df[["omegaT"]] <- deleted[["omegaT"]]
    if (showOmegaH) df[["omegaH"]] <- deleted[["omegaH"]]
    # the omega_h column of an unidentified model is empty for a different reason, given on the scale table
    if (anyNA(c(if (showOmegaT) df[["omegaT"]], if (showOmegaH && .multiDimOmegaHEstimable(options)) df[["omegaH"]]))) {
      emptyNote <- if (options[["modelType"]] == "biFactor")
        gettext("Empty cells indicate that the model could not be estimated without this item, for instance because a bi-factor group would be left with fewer than three items.")
      else
        gettext("Empty cells indicate that the model could not be estimated without this item, for instance because a factor would be left with fewer than two items.")
      footnotes <- c(footnotes, emptyNote)
    }
    footnotes <- c(footnotes, gettext("No confidence intervals are reported for the if-item-dropped coefficients."))
    if (any(deleted[["inadmissible"]]))
      footnotes <- c(footnotes, gettextf("The factor model solution was inadmissible when dropping the following items: %s. These coefficients may fall outside the interval [0, 1].",
                                         paste(jaspBase::decodeColNames(allItems[deleted[["inadmissible"]]]), collapse = ", ")))
  }
  if (showRest) {
    restData <- .multiDimFreqAnalysisData(dataset, options)
    df[["itemRestCorrelation"]] <- vapply(seq_along(allItems), function(i) {
      if (sum(complete.cases(restData)) < .minCompleteRows)
        return(NA_real_)
      cor(restData[, i], .restScores(restData, i), use = "pairwise.complete.obs")
    }, numeric(1))
    footnotes <- c(footnotes, .incompleteScoresFootnote(restData))
  }

  itemTable$setData(df)

  for (note in footnotes[footnotes != ""])
    itemTable$addFootnote(note)
  if (length(options[["reverseScaledItems"]]) > 0L)
    itemTable$addFootnote(.addFootnoteReverseScaledItems(options))

  return()
}


.multiDimFreqFitTable <- function(jaspResults, model, options, ready) {

  if (!options[["fitMeasures"]] || !is.null(.getStateContainerMDF(jaspResults)[["fitTable"]]$object))
    return()

  fitTable <- createJaspTable(gettext("Fit Measures of the Factor Model"))
  fitTable$dependOn(options = "fitMeasures")
  fitTable$position <- 3

  fitTable$addColumnInfo(name = "measure", title = gettext("Fit measure"), type = "string")
  fitTable$addColumnInfo(name = "value",   title = gettext("Value"),       type = "number")

  stateContainer <- .getStateContainerMDF(jaspResults)
  stateContainer[["fitTable"]] <- fitTable

  if (!ready)
    return()
  if (!is.null(model[["error"]])) {
    fitTable$setError(model[["error"]])
    return()
  }

  measures <- model[["fit"]][["model"]][["fit.measures"]]
  srmr     <- model[["fit"]][["model"]][["srmr.summary"]]
  if (is.null(measures) || is.null(srmr)) {
    fitTable$setError(gettext("The fit measures could not be computed for this factor model."))
    return()
  }

  chisqNames <- c("chisq", "df", "pvalue", "cfi", "tli",
                  "rmsea", "rmsea.ci.lower", "rmsea.ci.upper", "rmsea.pvalue", "aic", "bic")
  srmrNames  <- c("usrmr", "usrmr.ci.lower", "usrmr.ci.upper", "usrmr.closefit.pvalue")

  # lavaan fixes both interval levels at 90%, so the label is literal; the percent sign has to be
  # escaped as %% inside gettextf(), because gettext() must not carry one
  labels <- c(gettext("χ²"), gettext("df"), gettext("p"), gettext("CFI"), gettext("TLI"),
              gettext("RMSEA"), gettextf("RMSEA 90%% CI lower"), gettextf("RMSEA 90%% CI upper"),
              gettext("RMSEA p-value"), gettext("AIC"), gettext("BIC"),
              gettext("SRMR"), gettextf("SRMR 90%% CI lower"), gettextf("SRMR 90%% CI upper"),
              gettext("SRMR p-value"))

  fitTable$setData(data.frame(
    measure = labels,
    value   = c(unname(measures[chisqNames]), unname(unlist(srmr[srmrNames, ]))),
    stringsAsFactors = FALSE
  ))

  for (note in .multiDimFreqDiagnosticsFootnotes(model, options))
    fitTable$addFootnote(note)

  return()
}


# Bayesrel copies its "specific" loadings matrix into item rows positionally, assuming each
# factor's items appear in the model syntax in the same order as their column position in the
# data. A cross-loaded item that is not listed first in a factor's indicator list breaks that
# assumption, silently mislabelling other items' loadings as this item's. Looking the loadings up
# by item and factor name in the fitted lavaan object directly sidesteps the mismatch.
.multiDimFreqSpecificLoadings <- function(model, options, allItems, nFactors) {
  std          <- lavaan::parameterEstimates(model[["fit"]][["lavaan.fit"]], standardized = TRUE)
  factorLabels <- paste0(if (options[["modelType"]] == "biFactor") "s" else "f", seq_len(nFactors))

  specific <- matrix(NA_real_, length(allItems), nFactors, dimnames = list(allItems, NULL))
  for (i in seq_len(nFactors)) {
    rows           <- std[["op"]] == "=~" & std[["lhs"]] == factorLabels[i]
    loadingsByItem <- setNames(std[["std.all"]][rows], std[["rhs"]][rows])
    specific[names(loadingsByItem), i] <- loadingsByItem
  }
  return(specific)
}


.multiDimFreqLoadingsTable <- function(jaspResults, model, options, ready, allItems) {

  if (!options[["standardizedLoadings"]] ||
      !is.null(.getStateContainerMDF(jaspResults)[["loadingsContainer"]]$object))
    return()

  loadingsContainer <- createJaspContainer(gettext("Standardized Factor Loadings"))
  loadingsContainer$dependOn(options = "standardizedLoadings")
  loadingsContainer$position <- 4

  stateContainer <- .getStateContainerMDF(jaspResults)
  stateContainer[["loadingsContainer"]] <- loadingsContainer

  biFactor    <- options[["modelType"]] == "biFactor"
  secondOrder <- options[["modelType"]] == "secondOrder"
  titles      <- .multiDimFreqFactorTitles(options)

  itemTable <- createJaspTable(gettext("Item Loadings"))
  itemTable$position <- 1
  itemTable$addColumnInfo(name = "item", title = gettext("Item"), type = "string")
  if (biFactor)
    itemTable$addColumnInfo(name = "general", title = gettext("General"), type = "number")
  for (i in seq_along(titles))
    itemTable$addColumnInfo(name = paste0("factor", i), title = titles[i], type = "number")
  loadingsContainer[["itemLoadings"]] <- itemTable

  # in the second-order model the general factor loads on the group factors rather than on the
  # items, so those loadings need a table of their own
  if (secondOrder) {
    factorTable <- createJaspTable(gettext("Group Factor Loadings on the General Factor"))
    factorTable$position <- 2
    factorTable$addColumnInfo(name = "factor",  title = gettext("Factor"),  type = "string")
    factorTable$addColumnInfo(name = "loading", title = gettext("Loading"), type = "number")
    loadingsContainer[["factorLoadings"]] <- factorTable
  }

  if (!ready)
    return()
  if (!is.null(model[["error"]])) {
    itemTable$setError(model[["error"]])
    return()
  }

  loadings <- model[["fit"]][["loadings"]]
  specific <- .multiDimFreqSpecificLoadings(model, options, allItems, length(titles))

  df <- data.frame(item = jaspBase::decodeColNames(allItems), stringsAsFactors = FALSE)
  if (biFactor)
    df[["general"]] <- loadings[["general"]]
  for (i in seq_along(titles))
    df[[paste0("factor", i)]] <- specific[, i]
  itemTable$setData(df)

  if (secondOrder)
    loadingsContainer[["factorLoadings"]]$setData(data.frame(
      factor  = titles,
      # a general factor identified only up to the product of its loadings has no individual
      # loading worth reporting; the scale table's footnote already explains why
      loading = if (.multiDimGeneralFactorUnidentified(options)) NA_real_ else loadings[["general"]],
      stringsAsFactors = FALSE
    ))

  for (note in .multiDimFreqDiagnosticsFootnotes(model, options))
    itemTable$addFootnote(note)

  return()
}
