# Changelog

## 1.1.0 (26 December 2026)

Changes since version 1.0.0 (12 December 2026): an audit of the whole package in December 2026.
The archived version 1.0.0 has every defect listed here. **To find out whether a stored result is
affected, look for its model in the two tables of section A**: a line applies only if every part of
its condition holds. In the checks of the audit (several hundred models of all families) all other
results stayed the same, bit for bit or to at least five digits.
Update CDM and [Tools](https://github.com/czaj/Tools) together.

- [A. Results to estimate again, numbers to replace](#a-results-to-estimate-again-numbers-to-replace)
- [B. What was corrected](#b-what-was-corrected)
- [C. New errors, warnings, files and fields](#c-new-errors-warnings-files-and-fields)
- [D. Changed defaults, and how to get the old ones](#d-changed-defaults-and-how-to-get-the-old-ones)
- [E. Documentation and tests](#e-documentation-and-tests)

### A. Results to estimate again, numbers to replace

"Since" is the date of the public version that brought the defect ("first version": 11 April 2025).
The last column has the largest effects seen, mostly in simulated data; other data can differ.

**Estimate again**

| Model | Affected results | Since | Effect |
|---|---|---|---|
| **Hurdle** (`CDM_hurdle`) | a participation covariate in the thousands - an income in PLN, a calendar year - in `Xh` or, without `Xh`, in `Xa` | 29 August 2026 | the participation equation stopped 3 to 10 standard errors short of its maximum, mostly without a message. Its estimates, standard errors and p-values are wrong, and with them E[Y], the surplus per person and the marginal effects |
| Hurdle | LL at constants only and McFadden's pseudo-R² of every model | 29 August 2026 | pseudo-R² 0.43 instead of 0.06. Estimates and log-likelihood are right |
| Hurdle | parameters held fixed (`BActive`) | 29 August 2026 | counted in k, AIC and BIC; standard error and p-value of zero |
| **Right-censored models** | an observation at the censoring point that the model finds nearly impossible (many trips, small fitted mean) | first version | Poisson: LL 23 points below the maximum, estimates off by 0.18, standard errors 1e-6 instead of 0.03; with endogenous stratification 885 points. Often exit flag 5. On-site Negative Binomial: standard errors off by up to 55% although the estimates are right |
| **Negative Binomial**, all variants | counts with little or no overdispersion: `ln alpha` below about -5 | first version | rounding noise in the standard errors of all parameters: off by up to 59%, in right-censored models by up to 91%. With `ln alpha` below -25 the reported optimum can be a false one. Or report the Poisson model, if `CDM_compare` finds it adequate |
| All | a covariate or travel cost in the hundreds or thousands, or an exit flag other than 1 | first version | the optimizer can stop before the maximum: surplus off by up to 17%. Nothing said so; `CDM:NotConverged` does now (section C) |
| All | `BActive` with starting values of your own (`b0`), when a model with as many parameters had been estimated in the same session, or when `b0` had the wrong length | first version | the parameter was held at another value than the one asked for |
| All | `NumGrad = 1` with `HessEstFix = 0`, the default of that time | first version | standard errors 5% to 300% off, or `NaN`; estimates are right |
| All | `HessEstFix = 3`, also through `NumGrad = 1`, with a variable of about 1e6 that was not divided before the estimation | first version | standard errors up to 93% off; right with values up to 1e5 |
| All | `OptimOpt.Algorithm = 'trust-region'`, `Hessian = 'user-supplied'` and `ApproxHess = 0` | first version | BHHH standard errors labelled "analytical": half of the right ones for a Poisson model of overdispersed counts |
| All | unequal weights (`INPUT.W`) and BHHH standard errors: `HessEstFix = 1` or `2`, or `trust-region` with a user-supplied Hessian and `HessEstFix = 0` | first version | too small, about 1/sqrt(mean of the squared weights) of the right ones: the weights were squared in the BHHH matrix. 7% with weights between 0.4 and 1.6. Estimates are right, and so are the default and the robust standard errors |
| Panels (`NCT` > 1) | weights that differ between the observations of a respondent | first version | the weight of the first observation was used for all |
| All | `INPUT.Xnb` given while `NB = 0` | first version | pseudo-R² against a Poisson instead of a Negative Binomial null model |
| **Hybrid** (`CDM_hybrid`) | first indicator of a factor worded against most of its other indicators | 16 October 2026 | a wrong optimum, LL 10 to 79 points too low: loading of the first indicator zero, sign of the latent effect reversed, no standard errors |
| Hybrid | `StepTolerance` or `OptimalityTolerance` in `EstimOpt`, called as `CDM_hybrid(INPUT,Results,EstimOpt,...)` | 16 October 2026 | all model options were ignored: a Poisson model without truncation; or the call stopped |
| Simulation studies | `CDM_post` called inside the loop | 29 August 2026 | it reset the random number stream: every replication after the first call used the same random numbers |

**Numbers to replace** - no new estimation: load the stored result and call the function again. (Only
hurdle models with `Xnb` or `Censored` estimated with version 1.0.0 have to be estimated again first.)

| Function | Affected numbers | Since | Effect |
|---|---|---|---|
| **`CDM_post`**, `Margins` | average marginal effects and elasticities, with their standard errors, of variables that stand in two equations: hurdle models - every variable, unless `Xh` leaves it out; ZIP and ZINB - variables of `Xa` that are in `Xzinf`; truncated and on-site Negative Binomial models - variables of `Xa` that are in `Xnb` | 29 August 2026 | only the part through the count equation was reported: travel cost -0.041 instead of -0.058, elasticity -0.58 instead of -1.07 |
| `CDM_post` | E[Y], surplus per person, `Margins` of zero-inflated NB-P models | 29 August 2026 | wrong by a factor of 5 and more |
| `CDM_post` | called with a second argument that holds options of the model: hurdle models, or `EstimOpt` changed since the estimation | 29 August 2026 | the results of another model: E[Y] 1.45 instead of 0.98 |
| `CDM_post`, `CountFit` | `df` and `pValue` of every model with more than one or two parameters | 29 August 2026 | correct models rejected in 10% (two parameters) to 88% (nine) of samples at the nominal 5% |
| `CDM_post` | intervals of E[Y] and surplus per person, standard errors in `Margins`, when the data hardly identify an equation: truncated and on-site Negative Binomial models with a standard error of `ln alpha` above 1; ZIP and ZINB without an excess of zeros (inflation constant of -5 and less, with a large standard error) | 29 August 2026 | far too wide: ZIP 3 to 4 times, with a lower end near zero; truncated models up to 1e135, or `Inf` |
| **`CDM_compare`** | Poisson against a Negative Binomial model with more regressors, with `Xnb`, or NB-P | 29 August 2026 | p-values too small: additional regressors were taken for overdispersion |
| `CDM_compare` | log-series, selected-normal and count-only against other hybrid models | 16 October 2026 | a p-value where no regular test exists |
| `CDM`, printed table and workbook | "Descriptive statistics" of models with a travel cost | 15 November 2026 | the smallest eigenvalue of the Hessian stood under that label (estimate again for a clean table) |
| `CDM` | consumer surplus, if `NamesA` had the wrong number of names and `TC_par_index` was not set | 29 August 2026 | read from the wrong column: take -1/coefficient of the travel cost |
| `CDM_hybrid_output` | sheets "Word 2dp" and "Word 4dp" of a workbook without a quadrature check | 16 October 2026 | raw optimizer parameters with standard errors that the table withholds |

### B. What was corrected

- **`CDM_post`**: a variable moves in every equation that holds it, also in another unit (a + c*x). In the simulation an equation that the data hardly identify is held at its estimate. The caller's random number stream is left alone, intervals are labelled with the level actually used, a covariance matrix that is not positive definite no longer stops the function, and only `NSim`, `CIlevel`, `Display` and `TC_par_index` are taken from the second argument.
- **`CDM_hurdle`**: participation estimated on standardized covariates; several observations per respondent (`NCT` > 1) and covariates of overdispersion (`Xnb`) work; constants-only model of the hurdle; counts stored as censored, so that the predicted frequencies sum to one.
- **`CDM`**: the call `CDM(INPUT,EstimOpt,OptimOpt)` of the header works; `ConstVarActive = 1` works (it stopped, or held the parameters at zero); starting values you supply come before the global `B_backup`; `Xzinf` left in `INPUT` is ignored when `Zinf = 0`; the optimizer survives trial points that overflow; a held parameter has no standard error, nor does the surplus of a held travel cost.
- **BHHH matrix of a weighted model**: the sum of w·s·s′ over the scores s, as in the Hessian (it was w²·s·s′, the middle of the robust covariance matrix, which has not changed). With weights 1, 2, 3 the standard errors are now those of the model with repeated rows. The matrix that `trust-region` gets with a user-supplied Hessian is as before; with weights it serves the search only. `Results.jacobian` holds the weighted scores w·s as before; to reproduce an old number: `J = Results.jacobian; sqrt(diag(inv(J'*J)))`.
- **`LL_CDM`**: probabilities and gradients without rounding noise next to the Poisson boundary and for improbable censored observations; `RealMin` has no effect any more.
- **`DataCleanCDM`**: `EstimOpt.StepTolerance` works; `Display = 0` also silences the optimizer; a panel with missing observations can be cleaned a second time, for the next model; weights on rows that are removed do not count.
- **`CDM_compare`**: with q more regressors in the Negative Binomial model the test uses the mixture of chi2(q) and chi2(q+1); the log-likelihoods are printed in the order of the arguments, with the names of their models.
- **`CDM_hybrid`**, `DataCleanCDM_hybrid`: loadings start with the sign of the data; `CDM_hybrid(INPUT,Results,EstimOpt)` is recognized.
- Names of variables may be string arrays, cell arrays of strings or character matrices, with `%` and `\` in them.

### C. New errors, warnings, files and fields

- **Input that is now refused**: `CDM:SampleSize` - rows of `Y` do not equal `NP*NCT`; `CDM:Options` - `Truncated`, `Zinf` or `Censored` outside its range; `CDM:Weights` - weights that differ within a respondent or are missing; `CDM:RankDeficientDesign` - now also for the participation equation of a hurdle model, such as a complete set of dummies; `CDM:StartingValues` - no finite log-likelihood or gradient at the start; `CDM:Arguments`; a negative cost per km in `TravelCost`.
- **Warnings**: `CDM:NotConverged` - the estimates are more than 0.1 standard errors from the maximum, or the model fits worse than its constants-only model (both parts of a hurdle). With a travel cost in the hundreds divide it by 10 or 100, or set `EstimOpt.StepTolerance = 1e-12`. `CDM:StartingValues` - starting values of the wrong length although `BActive` holds a parameter.
- **Standard errors**: with `HessEstFix = 0` and `NumGrad = 1`, `ConstVarActive = 1`, `ApproxHess = 0`, L-BFGS, or weights and a user-supplied Hessian the optimizer has no Hessian that gives valid ones; the Hessian is then calculated at the estimates, with a message. A parameter the likelihood does not respond to has a standard error of `NaN` instead of 0.
- **File names**: the trips part of a hurdle model is saved as `HURDLE_<tag>_results_<ProjectName>.xlsx`; it used to overwrite the workbook of the plain model. An unchecked hybrid workbook has no Word sheets; its local standard errors stand in the footer.
- **New fields**: `Results.OutputFile`, `Results.OutputLog`; `Margins.Discrete`, the change of E[Y] when a 0/1 variable goes from 0 to 1 (`Margins.AME` stays the derivative); of a hurdle model `exitf` (participation, trips), `Binary.MaxNewtonStepSE`, `DesignCheck.Xh`. `CountFit.df` is the number of cells less one.
- Random numbers drawn after a call of `CDM_post`, and so the results of simulations, differ from earlier runs. A run with `Display = 0` no longer writes `B_backup`.

### D. Changed defaults, and how to get the old ones

Values that you set yourself are kept.

| What | Now | Before | The old behaviour |
|---|---|---|---|
| **Starting values from the global `B_backup`** | Values that you put into it are used, as before. The parameters that an estimation left there are used only when the same model is estimated again with the same data and options and its results in `Results`; otherwise one line says that they would fit. Needs Tools of 25 December 2026 or later | every later model with as many parameters started from them, whatever its data: a result could depend on what had been estimated before it in the session | `EstimOpt.UseBackup = 1`. Scripts that go on after an interrupted estimation, or that catch an error and try again with the last `B_backup`, need it. `UseBackup = 0`: only values of your own |
| **Results files**, `EstimOpt.xlsOverwrite` (`CDM`, `CDM_hurdle`, `CDM_hybrid`, `CDM_hybrid_output`) | 0: an existing file is kept, the new one is saved as `<name>(1).xlsx`, `<name>(2).xlsx`, ... The line "Results saved to:" and `Results.OutputFile` have the name. Only a run that goes on from the previous run of the same model with other settings of the optimizer replaces the file of that run | 1: a truncated or censored model replaced the workbook of the plain model of the same project, and a repeated run the earlier results, without a word | `EstimOpt.xlsOverwrite = 1`; `CDM_demo` does so for its own files |
| **Standard errors**, `EstimOpt.HessEstFix` | 5: the observed Hessian, calculated at the estimates from the analytical gradient (3, from the log-likelihood, with `NumGrad = 1`). The participation equation of a hurdle model likewise | 0: the Hessian retained from the optimization. With the default algorithm the numbers are the same to about five digits (at most 4e-6 apart in 90 models; for a variable with values of 1e5 or 1e6 the old ones were 2e-4 to 3e-3 off), but with `trust-region` and a user-supplied Hessian they were BHHH standard errors, and with L-BFGS `CDM` stopped | `EstimOpt.HessEstFix = 0` |

### E. Documentation and tests

- README: batch runs, output files, all options, required toolboxes; the options and results of `CDM_post`; the citation link of Englin and Shonkwiler (1995). HYBRID.md: how to check the quadrature and release the standard errors of a table. AGENTS.md: rules and a complete example for AI coding agents.
- `CDM_demo` saves one workbook per model.
- Tests: 246 checks (128 before), in a temporary folder; `tests/run_CDM_tests.m` runs them all.

## 1.0.0 (12 December 2026)

First archived version, [doi:10.5281/zenodo.25133480](https://doi.org/10.5281/zenodo.25133480).
