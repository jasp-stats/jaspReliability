# jaspReliability Changelog

> **HOW TO READ AND UPDATE THIS CHANGELOG:**
> 
> This document follows a modified [Keep a Changelog](https://keepachangelog.com/) format adapted for the R/JASP ecosystem. Releases are listed in reverse chronological order (newest first).
> As an example see [jaspModuleTemplate](https://github.com/jasp-stats/jaspModuleTemplate/blob/master/NEWS.md)
> * **Adding New Changes (For Contributors):** All new commits should be logged at the very top of the file under the `# jaspModuleTemplate (development version)` header. Place your bullet point under the appropriate category (`## Added`, `## Fixed`, etc.). 
> * **Issue References:** Please reference the relevant GitHub Issue (if any) at the end of your line (e.g., `([Issue #19](https://github.com/jasp-stats/jaspModuleTemplate/issues/19)`). 
> * **Format Categories:** >   * **Added:** New template features, QML examples, or build tools.
>   * **Changed:** Updates to default configurations, boilerplate code, or dependencies. 
>   * **Fixed:** Bug fixes in the build pipeline, R wrappers, or QML layouts.
>   * **Deprecated / Removed:** Outdated template components or legacy code.


---

# jaspReliability (development version)

## Added
* Frequentist unidimensional reliability now accepts a fixed reverse-scoring range, so a response category missing from the sample does not change the scoring key.
* Added Bayesian Rater Agreement analysis: Bayesian Cohen's kappa (unweighted and weighted) and Fleiss' kappa (category proportions pooled over both raters) for every rater pair, computed from a Dirichlet posterior on the pair's agreement table, following Calle-Alonso & Pérez Sánchez (2015, [doi:10.1177/0146621614554080](https://doi.org/10.1177/0146621614554080)) as used in Pfadt et al. (2026, [doi:10.31234/osf.io/ck3js_v2](https://doi.org/10.31234/osf.io/ck3js_v2)). Reports the posterior mean, HPD credible interval, observed and chance agreement, and posterior density plots.
* Added (frequentist) Multidimensional Reliability analysis: multidimensional omega coefficients via `Bayesrel::omegasCFA`, for the second-order, bi-factor and correlated-factors models, with scale and item tables, model fit measures and standardized loadings. Confidence intervals are Wald-type by default, with an optional percentile bootstrap that refits the model per resample. Requires Bayesrel >= 0.8.0.
* Added Bayesian Multidimensional Reliability analysis: multidimensional omega coefficients via `Bayesrel::bomegas`, with scale/item tables, model fit, posterior, trace, and posterior predictive check plots ([Issue #1336](https://github.com/jasp-stats/jasp-issues/issues/1336)). The item table reports a point estimate and credible interval for both if-item-dropped omegas, and the prior on the item and structural loadings has a variance scale in addition to a mean. Requires Bayesrel >= 0.7.9.
* Dispersal prior now wired through Bayesrel prior samplers (replaces deprecated `fitCutoffNull`).

## Changed
* Aligned multidimensional option names with unidimensional counterparts for consistency.
* Renamed unidimensional reliability analyses: `unidimensionalReliabilityFrequentist` -> `reliabilityUnidimensionalFrequentist`, `unidimensionalReliabilityBayesian` -> `reliabilityUnidimensionalBayesian` (upgrade mappings added).

## Fixed
- Localize reliability and rater-agreement presentation labels while preserving programmatic estimator selection.

* Standard Error of Measurement plots a separate count for each observed fractional sum score.
* Bayesian Reliability updates standardized estimates after changes to the covariance prior and refreshes item results when split-half if item dropped is selected. Prior probabilities use the full sample of prior draws.
* Bayesian Reliability reports B-SRMR with imputation and leaves likelihood-based fit indices blank. Fit diagnostics account for the estimated factor variance and use the selected credible level. Scale and item tables explain the prior dependence of omega when the model has two items.
* Bayesian Reliability standardizes priors for standardized coefficients and refreshes the scale and item tables when the posterior point estimate changes.
* Bayesian Rater Agreement preserves weighted Cohen's kappa for pairs with a defined ordinal scale when other raters use incompatible categories. Its posterior density plots stay within the bounds of kappa.
* Rater Agreement uses subject-level standard errors for Fleiss' kappa confidence intervals. Krippendorff's alpha uses the actual number of paired ratings in its finite-sample correction and excludes items with fewer than two ratings from the estimate, bootstrap, and subject count.
* Intraclass Correlation excludes subjects with no ratings, uses a one-way model for ICC(1), and explains why a design with one rating per subject cannot estimate interrater reliability.
* Classical Multidimensional Reliability now requires at least three items per bi-factor group and skips item-dropped refits that leave a group with two items. This prevents reporting omega from an unidentified model.
* Bayesian Multidimensional Reliability applies the specified priors and checks minimum bi-factor group sizes for scale and item-dropped fits. Listwise fit measures use complete cases. With Bayesian imputation, the fit table reports B-SRMR and leaves B-LR and B-RMSEA blank, and the predictive check explains when item pairs have too little overlap.
* Bland–Altman Plots requires at least two complete measurement pairs, reports the paired sample size in the table, and keeps axis labels readable when measurements differ by a constant offset.
* Frequentist unidimensional reliability now uses the same complete observations for split-half estimates and intervals, including when an item is dropped. When a split cannot be estimated, its interval is left blank.
* Frequentist unidimensional reliability now explains that analytic intervals are unavailable for PFA omega if an item is dropped, even when the estimates are available.
* Rater Agreement: Kendall's W with a single rater reports that at least 2 raters are needed, instead of a misleading error about contradictory category orders.
* Fixed crash in frequentist unidimensional reliability when omega estimation (CFA or PFA) fails and another scale coefficient is also selected ([Issue #4477](https://github.com/jasp-stats/jasp-issues/issues/4477)).
* Unidimensional and multidimensional reliability (frequentist and Bayesian): a missing item no longer counts as 0 in the sum score. With pairwise deletion, imputation or FIML, the scale mean, variance and SD (multidimensional: mean and SD) and the item-rest correlations are now computed from the observations without missing values, and a footnote says how many were used; mean scores follow the same rule. With fewer than 3 complete observations these cells are left empty and the footnote says so. In frequentist unidimensional reliability, the item mean interval and the chi-square intervals of the item variance and SD use each item's own number of observations instead of the total number of rows, the analytic item-rest interval uses the number of complete observations, and the parametric bootstrap of the item-rest correlation draws from the complete observations ([Issue #4726](https://github.com/jasp-stats/jasp-issues/issues/4726)).
* Frequentist unidimensional reliability: with pairwise deletion, the parametric bootstrap of the coefficient intervals now explains that the pairwise covariance matrix is not positive definite and suggests the non-parametric bootstrap or listwise deletion, instead of stopping with an uninformative error ([PR #372](https://github.com/jasp-stats/jaspReliability/pull/372)).
* Multidimensional Reliability (Bayesian and frequentist): the second-order model with two group factors identifies the loadings of the general factor only up to their product, so McDonald's omega_h carries no information about the data. It is now left empty in the tables and not plotted, and a footnote on the scale table says why. Previously the Bayesian analysis reported a credible interval that looked like any other result while following the prior rather than the data, and the frequentist analysis reported a zero-width confidence interval. Omega_t is unaffected.
* Multidimensional Reliability: a factor model that did not converge is now reported as an error instead of plausible-looking coefficients, a solution without standard errors gets no confidence interval instead of a zero-width one, and an inadmissible solution is flagged in a footnote, for the if-item-dropped refits as well, where the footnote names the affected items. This relies on the diagnostics added in Bayesrel 0.8.0.
* Fixed bi-factor model crash caused by `param.out = TRUE` in `Bayesrel::bomegas`.
* Fixed missing `dependOn` declarations for point-estimate option on scale table and `latentCorDf` in base container.
* Fixed untranslated point-estimate column title in scale/item tables.
* Rater Agreement: declared factor level order is now authoritative for weighted Cohen's kappa and ordinal Krippendorff's alpha even when the labels look numeric (e.g. levels "1","3","2" declaring low < medium < high); numeric sorting is only used for columns with no declared order. Contradictory numeric-looking declared orders across raters now show the common-scale error instead of being silently sorted.
* Rater Agreement: pairwise weighted Cohen's kappa now uses the full declared common scale for every rater pair, so a pair that never observes an interior category still gets that category's correct distance/weight instead of a rescaled subset.
* Rater Agreement: Kendall's W (table and bootstrap CI) now rejects raters-in-rows data whose merged ordinal scale is ambiguous, matching the existing policy for weighted Cohen's kappa and ordinal Krippendorff's alpha; previously the result depended on the order of the subject columns.
* Standard Error of Measurement: the ANOVA method now applies the general form of Emons (2023, Eq. 12) to merged score groups. Only Eq. 9 was used before, which holds when a score group contains a single sum score; in groups merged to reach the minimum group size the estimate kept the group's true-score variance and was inflated by `var(sum score in group) / (number of items - 1)`. The conditional SEM consequently drifted upward with the minimum group size and did not reduce to the alpha-based SEM when all scores formed one group. Score groups that were not merged are unaffected ([PR #354](https://github.com/jasp-stats/jaspReliability/pull/354)).
* Standard Error of Measurement: no confidence interval is reported where the conditional SEM is exactly zero, which typically happens at the lowest or highest possible sum score, where a score group shows no variation. The previous zero-width interval implied perfect measurement precision. Affects the ANOVA, Thorndike, Lord and Keats methods; the conditional SEM values themselves are unchanged ([PR #354](https://github.com/jasp-stats/jaspReliability/pull/354)).
* Standard Error of Measurement: variables with text labels now give an error that names them and explains that the items must be numerically coded and how to relabel them in the label editor, instead of "Missing values encountered" ([PR #354](https://github.com/jasp-stats/jaspReliability/pull/354)).
* Standard Error of Measurement: binary items that are coded with different numbers (e.g. some with 0/1 and some with 1/2) now give an error that names the items and their values; previously the sum score silently mixed the codes and the binomial methods were reported as unavailable. The table footnote now also states how the items entered the sum score (observed value range, or the two values of dichotomous items) ([PR #354](https://github.com/jasp-stats/jaspReliability/pull/354)).
* Standard Error of Measurement: the Lord, Keats and Lord generalized methods now give correct conditional SEM values for dichotomous items that are not coded 0/1 (e.g. 1/2). Previously Lord and Lord generalized returned NaN and Keats returned wrong values for such items; 0/1 coded items are unchanged ([PR #354](https://github.com/jasp-stats/jaspReliability/pull/354)).
* Standard Error of Measurement: the IRT method now uses the item values as category scores, so its SEM is read off at the observed sum scores whatever the item codes are. Previously the IRT values were placed as if the items were coded 0, 1, 2, ...: for items not coded from 0 (e.g. 1-5) every sum score showed the SEM of a lower score and the highest scores showed a constant fallback value, and unequally spaced codes were misaligned as well. A sum score above the highest expected score now takes the SEM at the upper end of the latent scale instead of the lower end, so the IRT column no longer depends on the direction in which the items are coded; items coded from 0 are otherwise unchanged ([PR #354](https://github.com/jasp-stats/jaspReliability/pull/354)).
* Standard Error of Measurement retains fractional sum scores and fits IRT using all observed response categories. Keats estimates and intervals update when the reliability override changes.
* Standard Error of Measurement pools adjacent scores without reusing respondents. An unattainable group minimum now produces a diagnostic for the affected methods, and Feldt handles a group with one respondent.
* Fixed Bayesian unidimensional reliability plots failing to convert to interactive (plotly) versions: Greek-letter axis labels (McDonald's ω, Cronbach's α, Guttman's λ₂) are now plain unicode instead of plotmath expressions.
* Fixed the frequentist unidimensional reliability analysis becoming very slow or appearing to hang with many items (e.g. 60 binary items) when analytic intervals are used for Cronbach's α, Guttman's λ2, average interitem correlation or split-half: the standard errors no longer build the J² × J² covariance matrix of the sample covariances. Results are unchanged ([Issue #4645](https://github.com/jasp-stats/jasp-issues/issues/4645)).

---

# jaspReliability 0.97.1

## Added
* Rater Agreement: added Kendall's W coefficient with bootstrap CI support.
* Rater Agreement: added the F test for Kendall's W alongside the chi-square test ([Issue #2151](https://github.com/jasp-stats/jasp-issues/issues/2151)).

## Fixed
* Rater Agreement: declared ordinal level order is now respected (Kendall's W, Krippendorff's alpha, weighted Cohen's kappa), including with raters in rows and when raters use different subsets of the categories; validation runs on the analyzed (complete/pairwise) data; degenerate inputs (all-missing, constant ratings, single category, one rater) show clear errors instead of failing or reporting invalid results.
* Rater Agreement: Krippendorff's alpha is validated on the ratings that actually enter a coincidence (subjects rated at least twice); previously such data could report a non-estimable coefficient together with a bootstrap confidence interval.
* Rater Agreement: Fleiss' kappa standard errors are computed from the Fleiss, Nee & Landis (1979) formulas instead of being reconstructed from rounded output.

## Changed
* Rater Agreement: grouped bootstrap samples, CI level, and seed into an "Advanced Options" section; removed pre-checked defaults for all coefficients; added placeholder table prompting users to select a coefficient when variables are assigned.
* Rater Agreement: the tie correction for Kendall's W is enabled by default, and bootstrap confidence intervals are only available for the tie-corrected coefficient, because resampling with replacement introduces ties.
* Rater Agreement: weighted Cohen's kappa and ordinal Krippendorff's alpha require the raters to share one ordinal scale. When the declared category orders are contradictory or do not determine a unique order, an error is shown instead of an order-dependent result.
* Rater Agreement: Cohen's kappa validates and reports each rater pair on its own pairwise-complete data. Pairs with fewer than three jointly rated subjects, without variation, or with a non-estimable coefficient are excluded from the average kappa and listed in a note. Pair rows are ordered V1-V2, V1-V3, V1-V4, ...

---

# jaspModuleTemplate 0.2.0
## Added
* Added NEWS.md
* Added workflow to remind users to update their `NEWS.md`.
* Added workflow to auto-bump version when user does not do so.

---

# jaspModuleTemplate 0.1.0

## Added
* Initial examples to showcase JASP module development

## Changed
* Use best practices for checking input ([Issue #19](https://github.com/jasp-stats/jaspModuleTemplate/issues/19)).
* The main results table now defaults to displaying 95% Confidence Intervals for effect sizes.

## Fixed
* Remove deprecated dependencies from qml files ([Issue #14](https://github.com/jasp-stats/jaspModuleTemplate/issues/14)).
