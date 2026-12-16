#' @importFrom jaspBase createJaspContainer createJaspHtml createJaspPlot createJaspState createJaspTable progressbarTick startProgressbar
#' @importFrom stats cor cov median sd complete.cases

# Dependencies that invalidate the fitted model (and therefore everything downstream).
.multiDimBaseDependencies <- c(
  "factors", "reverseScaledItems", "modelType",
  "samples", "burnin", "thinning", "chains",
  "setSeed", "seed", "naAction", "samplesSavingDisabled",
  "igShapeManifest", "igScaleManifest", "loadMeanManifest", "loadScaleManifest",
  "igShapeLatent", "igScaleLatent", "loadMeanLatent", "loadScaleLatent",
  "igShapeGFactor", "igScaleGFactor", "latentCorDf"
)

# translated coefficient labels shared by tables and plots
.multiDimOmegaTLabel <- function() gettext("McDonald's ωₜ")
.multiDimOmegaHLabel <- function() gettext("McDonald's ωₕ")

#' @export
reliabilityMultidimensionalBayesianInternal <- function(jaspResults, dataset, options) {

  allItems <- .multiDimGetItems(options)
  ready    <- .multiDimReady(options)

  # option names match the unidimensional analyses, so the shared helpers only need the item list
  optTmp <- options
  optTmp[["variables"]] <- allItems

  if (ready) {
    dataset <- dataset[, allItems, drop = FALSE]
    if (length(options[["reverseScaledItems"]]) > 0L)
      dataset <- .reverseScoreItems(dataset, optTmp)
    # under listwise deletion the model sees only the complete cases, so the observation and
    # variance checks must be evaluated on those rows rather than on the full dataset
    .checkErrors(.multiDimAnalysisData(dataset, options), optTmp, Bayes = TRUE)
  }

  model <- .multiDimComputeModel(jaspResults, dataset, options, ready, allItems)

  .multiDimScaleTable(jaspResults, dataset, model, options, ready)
  .multiDimItemTable(jaspResults, dataset, model, options, ready, allItems)
  .multiDimProbabilityTable(jaspResults, model, options, ready)
  .multiDimFitTable(jaspResults, dataset, model, options, ready)
  .multiDimPosteriorPlot(jaspResults, model, options, ready)
  .multiDimTracePlot(jaspResults, model, options, ready)
  .multiDimPPCPlot(jaspResults, dataset, model, options, ready)

  return()
}


#### Helpers ####

# all unique items across the factors form
.multiDimGetItems <- function(options) {
  facs <- options[["factors"]]
  items <- unlist(lapply(facs, function(f) unlist(f[["indicators"]])), use.names = FALSE)
  return(unique(items))
}

# a multidimensional model needs at least two factors with at least two items each
# an item assigned to more than one factor is a cross-loading; Bayesrel samples these for the
# second-order and correlated models, but stops for the bi-factor model
.multiDimHasCrossLoadings <- function(options) {
  items <- unlist(lapply(options[["factors"]], function(f) unlist(f[["indicators"]])), use.names = FALSE)
  return(anyDuplicated(items) > 0L)
}


# every factor that ends up in the model syntax needs at least two indicators: a factor with a
# single item is under-identified and makes Bayesrel stop with an opaque "invalid 'n' argument".
# Empty factors are ignored, since .multiDimBuildModel leaves them out of the syntax.
.multiDimReady <- function(options) {
  sizes <- .multiDimFactorSizes(options)
  if (length(sizes) < 2L)
    return(FALSE)
  return(all(sizes >= 2L))
}

.multiDimFactorSizes <- function(options) {
  sizes <- vapply(options[["factors"]], function(f) length(unlist(f[["indicators"]])), integer(1))
  return(sizes[sizes > 0L])
}

.multiDimBifactorError <- function(options) {
  if (options[["modelType"]] != "biFactor")
    return(NULL)

  sizes <- .multiDimFactorSizes(options)
  if (any(sizes < 3L))
    return(gettext("The bi-factor model requires at least three items per group factor. Add items to the group or select the second-order or correlated-factors model."))

  # With only two groups, one group must admit two disjoint pairs of indicators
  # to separate the general and group loadings (Fang et al., Theorem 1).
  if (length(sizes) == 2L && all(sizes == 3L))
    return(gettext("The bi-factor model with two group factors requires at least four items in one of the groups. Add an item or select another model."))

  return(NULL)
}

# The general factor of the second-order model is identified only through the correlations among
# the group factors: n group factors give n structural loadings but only n(n-1)/2 correlations, so
# with two group factors the loadings are determined up to their product alone. McDonald's omega_h
# is a function of the loadings individually, so it carries no information and is withheld;
# omega_t does not depend on the split and is unaffected.
# The two frameworks fail differently, which is why this is checked on the model rather than on the
# fit: the frequentist fit cannot invert the information matrix and reports no standard errors,
# whereas the Gibbs sampler returns an ordinary-looking posterior that follows the prior rather
# than the data. Neither is recognisable as a non-result from the output alone.
.multiDimGeneralFactorUnidentified <- function(options) {
  if (options[["modelType"]] != "secondOrder")
    return(FALSE)
  return(length(.multiDimFactorSizes(options)) < 3L)
}

# whether McDonald's omega_h exists at all for the model the user selected
.multiDimHasOmegaH <- function(options) {
  return(options[["modelType"]] != "correlated")
}

# whether McDonald's omega_h has a value to report: the model has a general factor and identifies it.
# Where it does not, the omega_h cells stay empty and only the scale table says why.
.multiDimOmegaHEstimable <- function(options) {
  return(.multiDimHasOmegaH(options) && !.multiDimGeneralFactorUnidentified(options))
}

# the reason omega_h is absent, for the footnote on the scale table
.multiDimOmegaHFootnote <- function(options) {
  return(gettext("McDonald's ωₕ is shown only for the second-order and bi-factor models, not the correlated-factors model."))
}

# footnote on the scale table where omega_h is left empty because the general factor is not identified.
# Shared by both frameworks: the Gibbs sampler would return an ordinary-looking posterior that follows
# the prior, and lavaan an arbitrary point with no standard error, so neither value is worth showing.
.multiDimOmegaHNotIdentifiedNote <- function() {
  return(gettext("McDonald's ωₕ is not reported because it is not identified with only two group factors: the loadings of the general factor are determined only up to their product, so the data carry no information about it. Assign the items to at least three group factors, or choose the bi-factor model. McDonald's ωₜ is unaffected."))
}

# build the lavaan-style group-factor model syntax used by Bayesrel::bomegas
.multiDimBuildModel <- function(options) {
  facs  <- options[["factors"]]
  lines <- character(0)
  fi    <- 0L
  for (i in seq_along(facs)) {
    inds <- unlist(facs[[i]][["indicators"]])
    if (length(inds) == 0L)
      next
    fi <- fi + 1L
    lines <- c(lines, sprintf("f%d =~ %s", fi, paste(inds, collapse = " + ")))
  }
  return(paste(lines, collapse = "\n"))
}

.getStateContainerMD <- function(jaspResults) {
  container <- jaspResults[["stateContainer"]]
  # Rebuild results saved before the current identification and fit checks.
  if (!is.null(container) && identical(container[["stateVersion"]]$object, 2L))
    return(container)

  container <- createJaspContainer(dependencies = .multiDimBaseDependencies)
  jaspResults[["stateContainer"]] <- container
  container[["stateVersion"]] <- createJaspState(2L)
  return(container)
}

# descriptive statistics computed outside the sampler (scale scores, item-rest correlations) must
# use the same rows as the fit: complete cases under listwise deletion, everything otherwise
.multiDimAnalysisData <- function(dataset, options) {
  if (options[["naAction"]] != "listwise")
    return(dataset)
  return(dataset[complete.cases(dataset), , drop = FALSE])
}

.multiDimPointEst <- function(chains, pointEstimate) {
  .getPointEstFun(pointEstimate)(as.vector(chains))
}

.multiDimRhat <- function(chains) {
  # chains is a [n.chains x n.samples] matrix
  mcmcList <- coda::as.mcmc.list(lapply(seq_len(nrow(chains)), function(i) coda::mcmc(chains[i, ])))
  coda::gelman.diag(mcmcList, autoburnin = FALSE)[["psrf"]][1, 1]
}


#### Compute ####

.multiDimComputeModel <- function(jaspResults, dataset, options, ready, allItems) {

  if (!is.null(.getStateContainerMD(jaspResults)[["modelObj"]]$object))
    return(.getStateContainerMD(jaspResults)[["modelObj"]]$object)

  model <- list(modelType = options[["modelType"]], k = length(allItems), items = allItems)

  if (!ready)
    return(model)

  # caught here rather than by Bayesrel's own stop(), so the message is translated and actionable
  if (options[["modelType"]] == "biFactor" && .multiDimHasCrossLoadings(options)) {
    model[["error"]] <- gettext("The bi-factor model does not support items that load on more than one factor. Assign each item to a single factor, or select the second-order or correlated-factors model.")
    return(model)
  }

  model[["error"]] <- .multiDimBifactorError(options)
  if (!is.null(model[["error"]]))
    return(model)

  jaspBase::.setSeedJASP(options)
  startProgressbar(options[["chains"]] * options[["samples"]],
                   label = gettext("Sampling the posterior distribution of the omega coefficients"))

  fit <- .multiDimFitOmega(dataset, options, progressbarTick)
  if (inherits(fit, "try-error")) {
    model[["error"]] <- jaspBase::.extractErrorMessage(fit)
    return(model)
  }

  model[["fit"]] <- fit

  if (!options[["samplesSavingDisabled"]]) {
    stateContainer <- .getStateContainerMD(jaspResults)
    stateContainer[["modelObj"]] <- createJaspState(model)
  }

  return(model)
}

.multiDimFitOmega <- function(dataset, options, callback) {

  missing <- if (options[["naAction"]] == "listwise") "listwise" else "impute"
  b0 <- options[["igScaleManifest"]]
  c0 <- options[["igShapeLatent"]]
  # Bayesrel 0.8.0 stores these arguments in the opposite order from their names.
  if (utils::packageVersion("Bayesrel") == "0.8.0") {
    b0 <- options[["igShapeLatent"]]
    c0 <- options[["igScaleManifest"]]
  }

  # Bayesrel uses an inverse gamma with shape p0 / 2 and scale R0 / 2 for the general factor.
  # The correlated model instead uses inverse-Wishart degrees of freedom and a default scale matrix.
  correlated <- options[["modelType"]] == "correlated"
  p0 <- if (correlated) max(options[["latentCorDf"]], length(.multiDimFactorSizes(options))) else 2 * options[["igShapeGFactor"]]
  R0 <- if (correlated) NA else 2 * options[["igScaleGFactor"]]

  try(Bayesrel::bomegas(
    data       = as.matrix(dataset),
    model      = .multiDimBuildModel(options),
    model.type = options[["modelType"]],
    n.iter     = options[["samples"]],
    n.burnin   = options[["burnin"]],
    n.chains   = options[["chains"]],
    thin       = options[["thinning"]],
    interval   = options[["ciLevel"]],
    missing    = missing,
    a0         = options[["igShapeManifest"]],
    b0         = b0,
    l0         = options[["loadMeanManifest"]],
    A0         = options[["loadScaleManifest"]],
    c0         = c0,
    d0         = options[["igScaleLatent"]],
    beta0      = options[["loadMeanLatent"]],
    B0         = options[["loadScaleLatent"]],
    p0         = p0,
    R0         = R0,
    param.out  = FALSE,   # only omega_t/omega_h/implCovs are used; TRUE also crashes bi-factor in Bayesrel <= 0.7.8
    callback   = callback,
    disableMcmcCheck = TRUE   # MCMC bounds are validated in .checkErrors
  ), silent = TRUE)

}


#### Tables ####

.multiDimScaleTable <- function(jaspResults, dataset, model, options, ready) {

  if (!is.null(.getStateContainerMD(jaspResults)[["scaleTable"]]$object))
    return()

  scaleTable <- createJaspTable(gettext("Bayesian Scale Reliability Statistics"))
  scaleTable$dependOn(options = c("meanSdScoresMethod", "ciLevel", "rHat", "pointEstimate"))
  scaleTable$position <- 1

  pointEstimate <- if (options[["pointEstimate"]] == "mean") gettext("Posterior mean") else gettext("Posterior median")
  ci  <- format(100 * options[["ciLevel"]], digits = 3, drop0trailing = TRUE)

  scaleTable$addColumnInfo(name = "coefficient", title = gettext("Coefficient"), type = "string")
  scaleTable$addColumnInfo(name = "estimate",    title = pointEstimate,          type = "number")
  scaleTable$addColumnInfo(name = "lower", title = gettext("Lower"), type = "number", overtitle = gettextf("%s%% CI", ci))
  scaleTable$addColumnInfo(name = "upper", title = gettext("Upper"), type = "number", overtitle = gettextf("%s%% CI", ci))
  if (options[["rHat"]])
    scaleTable$addColumnInfo(name = "rHat", title = gettext("R-hat"), type = "number")

  stateContainer <- .getStateContainerMD(jaspResults)
  stateContainer[["scaleTable"]] <- scaleTable

  if (!ready) {
    scaleTable$addFootnote(if (options[["modelType"]] == "biFactor")
      gettext("Please assign at least two factors with at least three items each.")
    else
      gettext("Please assign at least two factors with at least two items each."))
    return()
  }
  if (!is.null(model[["error"]])) {
    scaleTable$setError(model[["error"]])
    return()
  }

  fit       <- model[["fit"]]
  ciValue   <- options[["ciLevel"]]
  pointFun  <- options[["pointEstimate"]]
  correlated <- options[["modelType"]] == "correlated"

  rows <- list()
  footnote <- ""

  addCoefRow <- function(label, chains) {
    est  <- .multiDimPointEst(chains, pointFun)
    cred <- coda::HPDinterval(coda::mcmc(as.vector(chains)), prob = ciValue)
    row  <- list(coefficient = label, estimate = est, lower = cred[1], upper = cred[2])
    if (options[["rHat"]])
      row[["rHat"]] <- .multiDimRhat(chains)
    row
  }
  addStatRow <- function(label, value) {
    row <- list(coefficient = label, estimate = value, lower = NA_real_, upper = NA_real_)
    if (options[["rHat"]])
      row[["rHat"]] <- NA_real_
    row
  }

  # omega_t is always available; omega_h needs a general factor that the model actually identifies,
  # otherwise its row is kept but left empty
  rows[[length(rows) + 1L]] <- addCoefRow(.multiDimOmegaTLabel(), fit[["omega_t"]][["chains"]])

  if (.multiDimOmegaHEstimable(options)) {
    rows[[length(rows) + 1L]] <- addCoefRow(.multiDimOmegaHLabel(), fit[["omega_h"]][["chains"]])
  } else if (.multiDimHasOmegaH(options)) {
    rows[[length(rows) + 1L]] <- addStatRow(.multiDimOmegaHLabel(), NA_real_)
    footnote <- .multiDimOmegaHNotIdentifiedNote()
  } else {
    footnote <- .multiDimOmegaHFootnote(options)
  }

  pairwise <- options[["naAction"]] != "listwise"
  cc <- cor(dataset, use = if (pairwise) "pairwise.complete.obs" else "complete.obs")
  rows[[length(rows) + 1L]] <- addStatRow(gettext("Average interitem correlation"), mean(cc[lower.tri(cc)]))

  scoreData <- .multiDimAnalysisData(dataset, options)
  rows[[length(rows) + 1L]] <- addStatRow(gettext("Mean"), .scoreStatistic(scoreData, options[["meanSdScoresMethod"]], mean))
  rows[[length(rows) + 1L]] <- addStatRow(gettext("SD"), .scoreStatistic(scoreData, options[["meanSdScoresMethod"]], sd))

  if (length(rows) > 0L)
    scaleTable$setData(do.call(rbind.data.frame, c(rows, stringsAsFactors = FALSE)))

  if (footnote != "")
    scaleTable$addFootnote(footnote)
  scoresFootnote <- .incompleteScoresFootnote(scoreData)
  if (scoresFootnote != "")
    scaleTable$addFootnote(scoresFootnote)

  return()
}


.multiDimItemTable <- function(jaspResults, dataset, model, options, ready, allItems) {

  showOmegaT <- options[["itemDroppedOmegaT"]]
  showOmegaH <- options[["itemDroppedOmegaH"]] && .multiDimHasOmegaH(options)
  showRest   <- options[["itemRestCorrelation"]]
  if (!(showOmegaT || showOmegaH || showRest) ||
      !is.null(.getStateContainerMD(jaspResults)[["itemTable"]]$object))
    return()

  itemTable <- createJaspTable(gettext("Bayesian Individual Item Reliability Statistics"))
  itemTable$dependOn(options = c("itemDroppedOmegaT", "itemDroppedOmegaH", "itemRestCorrelation", "pointEstimate",
                                 "ciLevel"))
  itemTable$position <- 2

  pointEstimate <- if (options[["pointEstimate"]] == "mean") gettext("Posterior mean") else gettext("Posterior median")
  cred          <- format(100 * options[["ciLevel"]], digits = 3, drop0trailing = TRUE)

  # point estimate + credible interval per omega, mirroring the unidimensional Bayesian item table;
  # the item-rest correlation is a plug-in statistic, not a posterior, so it gets no interval
  addOmegaColumns <- function(prefix, overtitle) {
    itemTable$addColumnInfo(name = prefix,                 title = pointEstimate, type = "number", overtitle = overtitle)
    itemTable$addColumnInfo(name = paste0(prefix, "Lower"),
                            title = gettextf("Lower %s%% CI", cred), type = "number", overtitle = overtitle)
    itemTable$addColumnInfo(name = paste0(prefix, "Upper"),
                            title = gettextf("Upper %s%% CI", cred), type = "number", overtitle = overtitle)
  }

  itemTable$addColumnInfo(name = "item", title = gettext("Item"), type = "string")
  if (showOmegaT)
    addOmegaColumns("omegaT", gettext("McDonald's ωₜ (if item dropped)"))
  if (showOmegaH)
    addOmegaColumns("omegaH", gettext("McDonald's ωₕ (if item dropped)"))
  if (showRest)
    itemTable$addColumnInfo(name = "itemRestCorrelation", title = gettext("Item-rest correlation"), type = "number")

  stateContainer <- .getStateContainerMD(jaspResults)
  stateContainer[["itemTable"]] <- itemTable

  if (!ready)
    return()
  if (!is.null(model[["error"]])) {
    itemTable$setError(model[["error"]])
    return()
  }

  df <- data.frame(item = jaspBase::decodeColNames(allItems), stringsAsFactors = FALSE)

  footnote <- ""
  if (showOmegaT || showOmegaH) {
    del      <- .multiDimItemDeletedOmega(jaspResults, dataset, options, allItems)
    pointFun <- .getPointEstFun(options[["pointEstimate"]])
    ciValue  <- options[["ciLevel"]]

    # summarise the cached chains at display time, so switching point estimate or CI level costs no refit
    summarizeChains <- function(chains) {
      if (is.null(chains))
        return(c(NA_real_, NA_real_, NA_real_))
      cred <- coda::HPDinterval(coda::mcmc(chains), prob = ciValue)
      c(pointFun(chains), cred[1], cred[2])
    }
    addOmegaData <- function(df, prefix, chainList) {
      summaries <- vapply(chainList, summarizeChains, numeric(3))
      df[[prefix]]                  <- summaries[1, ]
      df[[paste0(prefix, "Lower")]] <- summaries[2, ]
      df[[paste0(prefix, "Upper")]] <- summaries[3, ]
      df
    }

    if (showOmegaT) df <- addOmegaData(df, "omegaT", del[["omtChains"]])
    if (showOmegaH) df <- addOmegaData(df, "omegaH", del[["omhChains"]])
    # the omega_h columns of an unidentified model are empty for a different reason, given on the scale table
    if (anyNA(c(if (showOmegaT) df[["omegaT"]], if (showOmegaH && .multiDimOmegaHEstimable(options)) df[["omegaH"]]))) {
      footnote <- if (options[["modelType"]] == "biFactor")
        gettext("Empty cells indicate that the model could not be estimated without this item. A bi-factor group would be left with fewer than three items, both groups of a two-group model would be left with only three items, or the refit failed.")
      else
        gettext("Empty cells indicate that the model could not be estimated without this item, for instance because a factor would be left with fewer than two items.")
    }
  }
  if (showRest) {
    restData <- .multiDimAnalysisData(dataset, options)
    df$itemRestCorrelation <- vapply(seq_along(allItems), function(i) {
      if (sum(complete.cases(restData)) < .minCompleteRows)
        return(NA_real_)
      cor(restData[, i], .restScores(restData, i), use = "pairwise.complete.obs")
    }, numeric(1))
  }

  itemTable$setData(df)

  if (footnote != "")
    itemTable$addFootnote(footnote)
  if (showRest && .incompleteScoresFootnote(restData) != "")
    itemTable$addFootnote(.incompleteScoresFootnote(restData))
  if (length(options[["reverseScaledItems"]]) > 0L)
    itemTable$addFootnote(.addFootnoteReverseScaledItems(options))

  return()
}


# omega-if-item-deleted for multidimensional models: Bayesrel has no built-in support, so refit the
# full Gibbs sampler once per item with that item removed from its factor(s). Skip refits
# that would fail the model's minimum item requirements.
.multiDimItemDeletedOmega <- function(jaspResults, dataset, options, allItems) {

  sc <- .getStateContainerMD(jaspResults)
  if (!is.null(sc[["itemDeletedObj"]]$object))
    return(sc[["itemDeletedObj"]]$object)

  k           <- length(allItems)
  omtChains   <- vector("list", k)
  omhChains   <- vector("list", k)
  reducedOpts <- options

  startProgressbar(k, label = gettext("Computing item statistics (refitting the model once per item)"))
  for (i in seq_len(k)) {
    item <- allItems[i]
    reducedOpts[["factors"]] <- lapply(options[["factors"]], function(f) {
      f[["indicators"]] <- setdiff(unlist(f[["indicators"]]), item)
      f
    })
    if (!.multiDimReady(reducedOpts) || !is.null(.multiDimBifactorError(reducedOpts))) {
      progressbarTick()
      next
    }
    datRed <- dataset[, setdiff(allItems, item), drop = FALSE]

    jaspBase::.setSeedJASP(options)
    fitRed <- .multiDimFitOmega(datRed, reducedOpts, function() {})

    if (!inherits(fitRed, "try-error")) {
      omtChains[[i]] <- as.vector(fitRed[["omega_t"]][["chains"]])
      if (.multiDimOmegaHEstimable(options))
        omhChains[[i]] <- as.vector(fitRed[["omega_h"]][["chains"]])
    }
    progressbarTick()
  }

  # the chains are cached rather than a point estimate, so the point-estimate type and CI level are
  # display-time choices that do not trigger k additional model refits. Every refit yields both omegas,
  # so the state depends on the container's model options only: the two if-item-dropped checkboxes
  # merely choose which columns are shown and must not invalidate the refits.
  out <- list(omtChains = omtChains, omhChains = omhChains)
  sc[["itemDeletedObj"]] <- createJaspState(out)
  return(out)
}


.multiDimProbabilityTable <- function(jaspResults, model, options, ready) {

  if (!options[["probabilityTable"]] || !is.null(.getStateContainerMD(jaspResults)[["probabilityTable"]]$object))
    return()

  if (options[["probabilityTableLowerBound"]] > options[["probabilityTableUpperBound"]]) {
    low  <- options[["probabilityTableUpperBound"]]
    high <- options[["probabilityTableLowerBound"]]
    footnote <- gettext("The bounds you entered have been rearranged in increasing order to provide meaningful results.")
  } else {
    low  <- options[["probabilityTableLowerBound"]]
    high <- options[["probabilityTableUpperBound"]]
    footnote <- ""
  }

  probabilityTable <- createJaspTable(
    gettextf("Probability that Reliability Coefficient is Larger than %1$.2f and Smaller than %2$.2f", low, high))
  probabilityTable$dependOn(options = c("probabilityTable", "probabilityTableLowerBound", "probabilityTableUpperBound"))
  probabilityTable$position <- 3
  probabilityTable$addColumnInfo(name = "coefficient", title = gettext("Coefficient"), type = "string")
  probabilityTable$addColumnInfo(name = "posterior",   title = gettext("Posterior"),   type = "number",
                                 overtitle = gettext("Probability"))

  stateContainer <- .getStateContainerMD(jaspResults)
  stateContainer[["probabilityTable"]] <- probabilityTable

  if (!ready)
    return()
  if (!is.null(model[["error"]])) {
    probabilityTable$setError(model[["error"]])
    return()
  }

  fit  <- model[["fit"]]
  rows <- list()
  probInRange <- function(chains) {
    samp <- as.vector(chains)
    mean(samp > low) - mean(samp > high)
  }
  rows[[length(rows) + 1L]] <- list(coefficient = .multiDimOmegaTLabel(), posterior = probInRange(fit[["omega_t"]][["chains"]]))
  if (.multiDimHasOmegaH(options))
    rows[[length(rows) + 1L]] <- list(coefficient = .multiDimOmegaHLabel(),
                                      posterior = if (.multiDimOmegaHEstimable(options)) probInRange(fit[["omega_h"]][["chains"]]) else NA_real_)

  if (length(rows) > 0L)
    probabilityTable$setData(do.call(rbind.data.frame, c(rows, stringsAsFactors = FALSE)))

  if (footnote != "")
    probabilityTable$addFootnote(footnote)

  return()
}


.multiDimFitTable <- function(jaspResults, dataset, model, options, ready) {

  if (!options[["fitMeasures"]] || !is.null(.getStateContainerMD(jaspResults)[["fitTable"]]$object))
    return()

  fitTable <- createJaspTable(gettext("Fit Measures of the Factor Model"))
  fitTable$dependOn(options = c("fitMeasures", "fitMeasuresCiLevel", "fitMeasuresCutoffRmsea"))
  fitTable$position <- 4

  fitTable$addColumnInfo(name = "estimate", title = gettext("Estimate"), type = "string")
  fitTable$addColumnInfo(name = "lr",    title = "B-LR",    type = "number")
  fitTable$addColumnInfo(name = "srmr",  title = "B-SRMR",  type = "number")
  fitTable$addColumnInfo(name = "rmsea", title = "B-RMSEA", type = "number")

  stateContainer <- .getStateContainerMD(jaspResults)
  stateContainer[["fitTable"]] <- fitTable

  if (!ready)
    return()
  if (!is.null(model[["error"]])) {
    fitTable$setError(model[["error"]])
    return()
  }

  ciFit    <- options[["fitMeasuresCiLevel"]]
  fitData  <- .multiDimAnalysisData(dataset, options)
  imputed  <- anyNA(fitData)
  if (imputed) {
    # multiFit's likelihood discards incomplete rows. B-SRMR uses pairwise covariances.
    observed <- cov(fitData, use = "pairwise.complete.obs")
    if (any(!is.finite(observed))) {
      fitTable$setError(gettext("B-SRMR requires at least two paired observations for each pair of items."))
      return()
    }
    implied <- model[["fit"]][["implCovs"]]
    fitOut  <- list(srmr_pointEst = .SRMR(observed, apply(implied, c(2, 3), mean)),
                    srmr_samp = apply(implied, 1, .SRMR, cdat = observed),
                    LR = NA_real_, rmsea_pointEst = NA_real_, rmsea_ci = rep(NA_real_, 2), p_rmsea = NA_real_)
  } else {
    fitOut <- try(Bayesrel::multiFit(model[["fit"]], data = as.matrix(fitData), ppc = FALSE,
                                    cutoff = options[["fitMeasuresCutoffRmsea"]], ci = ciFit), silent = TRUE)
    if (inherits(fitOut, "try-error")) {
      fitTable$setError(jaspBase::.extractErrorMessage(fitOut))
      return()
    }
  }
  srmrCi <- as.numeric(coda::HPDinterval(coda::mcmc(fitOut[["srmr_samp"]]), prob = ciFit))
  cred   <- gettextf("%1$s%% CI", format(100 * ciFit, digits = 3, drop0trailing = TRUE))

  df <- data.frame(
    estimate = c(gettext("Point estimate"), gettextf("%1$s lower bound", cred),
                 gettextf("%1$s upper bound", cred), gettext("Relative to cutoff")),
    lr    = c(fitOut[["LR"]],            NA_real_,        NA_real_,         NA_real_),
    srmr  = c(fitOut[["srmr_pointEst"]], srmrCi[1],       srmrCi[2],        NA_real_),
    rmsea = c(fitOut[["rmsea_pointEst"]], fitOut[["rmsea_ci"]][1], fitOut[["rmsea_ci"]][2], fitOut[["p_rmsea"]]),
    stringsAsFactors = FALSE
  )
  if (imputed) {
    fitTable$setData(df[1:3, ])
    fitTable$addFootnote(gettext("B-LR and B-RMSEA are unavailable with Bayesian imputation. B-SRMR compares the fitted model to the pairwise covariance matrix."))
  } else {
    fitTable$setData(df)
    fitTable$addFootnote(gettextf("'Relative to cutoff' denotes the posterior probability that the B-RMSEA is smaller than the cutoff of %1$.2f.",
                                  options[["fitMeasuresCutoffRmsea"]]))
  }

  return()
}


#### Plots ####

.multiDimPosteriorPlot <- function(jaspResults, model, options, ready) {

  if (!options[["posteriorPlot"]] || !is.null(.getStateContainerMD(jaspResults)[["posteriorPlots"]]$object))
    return()

  plotContainer <- createJaspContainer(gettext("Posterior Plots"))
  plotContainer$dependOn(options = c("posteriorPlot", "posteriorPlotFixedRange", "posteriorPlotPriorDisplayed", "posteriorPlotShaded",
                                     "probabilityTable", "probabilityTableLowerBound", "probabilityTableUpperBound",
                                     "ciLevel"))
  plotContainer$position <- 6

  if (!ready || !is.null(model[["error"]])) {
    stateContainer <- .getStateContainerMD(jaspResults)
    stateContainer[["posteriorPlots"]] <- plotContainer
    return()
  }

  fit     <- model[["fit"]]
  ciValue <- options[["ciLevel"]]

  if (options[["posteriorPlotShaded"]] && options[["probabilityTable"]]) {
    low  <- min(options[["probabilityTableLowerBound"]], options[["probabilityTableUpperBound"]])
    high <- max(options[["probabilityTableLowerBound"]], options[["probabilityTableUpperBound"]])
    shade <- c(low, high)
  } else {
    shade <- NULL
  }

  coefs <- list()
  coefs[["omegaT"]] <- list(chains = fit[["omega_t"]][["chains"]], label = .multiDimOmegaTLabel())
  if (.multiDimOmegaHEstimable(options))
    coefs[["omegaH"]] <- list(chains = fit[["omega_h"]][["chains"]], label = .multiDimOmegaHLabel())

  # prior samples of the omegas, drawn with the same prior parameterization as the Gibbs sampler
  priorSamples <- NULL
  if (options[["posteriorPlotPriorDisplayed"]]) {
    priorFun <- switch(fit[["model.type"]],
      "second-order" = Bayesrel:::omegasSecoPrior,
      "bi-factor"    = Bayesrel:::omegasBifPrior,
      "correlated"   = Bayesrel:::omegasCorrPrior)
    priorSamples <- try(priorFun(fit, nsamp = 2e3), silent = TRUE)
    if (inherits(priorSamples, "try-error"))
      priorSamples <- NULL
  }
  priorKeys <- c(omegaT = "omt_prior", omegaH = "omh_prior")

  for (nm in names(coefs)) {
    cred <- coda::HPDinterval(coda::mcmc(as.vector(coefs[[nm]][["chains"]])), prob = ciValue)
    priorDens <- if (!is.null(priorSamples))
      stats::density(priorSamples[[priorKeys[[nm]]]], from = 0, to = 1, n = 512)
    else
      NULL
    p <- .makeSinglePosteriorPlot(list(samp = coefs[[nm]][["chains"]]), cred, coefs[[nm]][["label"]],
                                  options[["posteriorPlotFixedRange"]], shade,
                                  priorTrue = !is.null(priorDens), priorSample = priorDens)
    plotObj <- createJaspPlot(plot = p, title = coefs[[nm]][["label"]])
    plotContainer[[nm]] <- plotObj
  }

  stateContainer <- .getStateContainerMD(jaspResults)
  stateContainer[["posteriorPlots"]] <- plotContainer

  return()
}


.multiDimTracePlot <- function(jaspResults, model, options, ready) {

  if (!options[["tracePlot"]] || !is.null(.getStateContainerMD(jaspResults)[["tracePlots"]]$object))
    return()

  plotContainer <- createJaspContainer(gettext("Convergence Traceplot"))
  plotContainer$dependOn(options = c("tracePlot"))
  plotContainer$position <- 7

  if (!ready || !is.null(model[["error"]])) {
    stateContainer <- .getStateContainerMD(jaspResults)
    stateContainer[["tracePlots"]] <- plotContainer
    return()
  }

  fit   <- model[["fit"]]
  coefs <- list()
  coefs[["omegaT"]] <- list(chains = fit[["omega_t"]][["chains"]], label = .multiDimOmegaTLabel())
  if (.multiDimOmegaHEstimable(options))
    coefs[["omegaH"]] <- list(chains = fit[["omega_h"]][["chains"]], label = .multiDimOmegaHLabel())

  for (nm in names(coefs)) {
    p <- .makeTracePlot(list(samp = coefs[[nm]][["chains"]]), coefs[[nm]][["label"]])
    plotObj <- createJaspPlot(plot = p, title = coefs[[nm]][["label"]], width = 400)
    plotContainer[[nm]] <- plotObj
  }

  stateContainer <- .getStateContainerMD(jaspResults)
  stateContainer[["tracePlots"]] <- plotContainer

  return()
}


.multiDimPPCPlot <- function(jaspResults, dataset, model, options, ready) {

  if (!options[["posteriorPredictiveCheck"]] || !is.null(.getStateContainerMD(jaspResults)[["ppcPlot"]]$object))
    return()

  plot <- createJaspPlot(title = gettext("Posterior Predictive Check"), width = 350)
  plot$dependOn(options = "posteriorPredictiveCheck")
  plot$position <- 8

  stateContainer <- .getStateContainerMD(jaspResults)
  stateContainer[["ppcPlot"]] <- plot

  if (!ready || !is.null(model[["error"]]))
    return()

  implCovs <- model[["fit"]][["implCovs"]]
  pairwise <- options[["naAction"]] != "listwise"
  # the synthetic datasets must match the sample the model was fitted on, otherwise the simulated
  # eigenvalue bands are too narrow; mirrors the n.data branch in Bayesrel::multiFit
  ppcData  <- .multiDimAnalysisData(dataset, options)
  cdat     <- cov(ppcData, use = if (pairwise) "pairwise.complete.obs" else "complete.obs")
  if (any(!is.finite(cdat))) {
    plot$setError(gettext("The posterior predictive check requires at least two paired observations for each pair of items."))
    return()
  }
  k        <- ncol(cdat)
  n        <- nrow(ppcData)
  nsamp    <- dim(implCovs)[1]

  eeImpl <- matrix(0, nsamp, k)
  for (i in seq_len(nsamp)) {
    dtmp <- MASS::mvrnorm(n, rep(0, k), implCovs[i, , ])
    eeImpl[i, ] <- eigen(cov(dtmp), only.values = TRUE)$values
  }

  eframe <- data.frame(number = seq_len(k), eigen_value = eigen(cdat, only.values = TRUE)$values)
  eframe$eigen_sim_low <- apply(eeImpl, 2, quantile, prob = .025)
  eframe$eigen_sim_up  <- apply(eeImpl, 2, quantile, prob = .975)

  # the observed eigenvalues must stay inside the axis range: an observed value outside the
  # simulated envelope is exactly the misfit the check is meant to reveal, and ggplot would drop it
  yBreaks <- jaspGraphs::getPrettyAxisBreaks(
    c(min(0, eframe$eigen_value, eframe$eigen_sim_low), max(eframe$eigen_value, eframe$eigen_sim_up)))

  g <- ggplot2::ggplot(eframe, mapping = ggplot2::aes(x = number, y = eigen_value)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = eigen_sim_low, ymax = eigen_sim_up), color = "grey55",
                           width = 0.2, linewidth = 1) +
    ggplot2::geom_point(size = 2.25) +
    ggplot2::scale_y_continuous(name = gettext("Eigenvalue"), breaks = yBreaks, limits = range(yBreaks)) +
    ggplot2::scale_x_continuous(name = gettext("Eigenvalue No."), breaks = seq_len(k),
                                expand = ggplot2::expansion(mult = c(.1, .1))) +
    jaspGraphs::geom_rangeframe(sides = "bl") +
    jaspGraphs::themeJaspRaw()

  plot$plotObject <- g

  return()
}
