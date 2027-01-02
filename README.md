# CDM

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25133480.svg)](https://doi.org/10.5281/zenodo.25133480)

Count Data Models

This is a package of Matlab scripts and functions that allow for the estimation of count data models, in particular for single-site travel cost method (TCM) studies of recreation demand. The dependent variable is a count — the number of trips a respondent takes — and the package covers the sampling schemes that on-site and off-site recreation surveys typically produce.

**CDM is for power users:** researchers who model recreation trips and other counts regularly and want full control over the variance function, the correction for on-site sampling, the covariates of overdispersion and the standard errors. You write models as short scripts, and the output tells you how far to trust the estimates. If this is your first model, start with `CDM_demo.m`, which goes through the whole family of models on simulated data.

**Results from earlier versions.** Several results were corrected in December 2026, among them the marginal effects and elasticities of hurdle models, zero-inflated models and truncated Negative Binomial models with covariates of overdispersion, the pseudo-R² of hurdle models, the test of the count fit, and standard errors of Negative Binomial and censored models in special cases. Section A of the [CHANGELOG](CHANGELOG.md) says which stored results to estimate again and which numbers to replace.

This package includes the following models:
- Poisson regression
- Negative Binomial regression: NB2 (variance λ + αλ²), NB1 (variance λ(1+α)) and NB-P (variance λ + αλ^P, with the power estimated)
- Zero-inflated Poisson (ZIP) and Negative Binomial (ZINB)
- Hurdle models: a binary participation equation plus a zero-truncated count
- Hybrid Poisson/NB2 and the selected NB2 log-series boundary, with latent motivations and ordinal measurements

`CDM_hybrid` jointly estimates trip counts, latent structural equations and
ordinal indicators. It supports population samples and marginally corrected
zero-truncated samples, latent interactions and a restricted model for testing
the count-factor link. A separate sensitivity places the normal latent law
among visitors (`LatentDistribution='selected'`). Fixed normal-grid integration
is available alongside Gauss-Hermite. Start with `CDM_demo_hybrid` and [the hybrid guide](HYBRID.md).
This extension accepts raw respondent-level matrices directly; do not pass
them through `DataCleanCDM`.

The ordinary count-model families support the following options; the hybrid
extension's supported specifications are listed separately in [HYBRID.md](HYBRID.md):
- zero truncation (on-site samples, where non-visitors are unobserved)
- zero truncation with endogenous stratification (on-site samples, where the probability of being sampled is proportional to the number of trips)
- right censoring at a user-specified count
- covariates of overdispersion (the NB dispersion parameter can be made a function of explanatory variables)
- weighted maximum likelihood
- analytical gradients, several Hessian and standard error options (including robust standard errors)
- equality restrictions on parameters

The models are estimated using the maximum likelihood method, with analytical gradients. The ordinary count models report consumer surplus per trip alongside the coefficients. The hybrid extension reports its joint-model results separately and does not automatically calculate welfare.

All three Negative Binomial parameterisations are the same likelihood with θ = λ<sup>2−P</sup>/α: NB2 is P = 2, NB1 is P = 1, and NB-P estimates P. Since NB-P nests the other two, it is the honest way to choose between them — but the power is not always well identified, so check its standard error.

## Getting started

Add the `CDM` and [`Tools`](https://github.com/czaj/Tools) folders to your Matlab path. **`Tools` is a hard dependency** — CDM carries no output code of its own, so the printed tables, the `.xlsx` export, the numerical differentiation and the Hessian diagnostics all come from `Tools`, exactly as in the [`DCE`](https://github.com/czaj/DCE) package.

```matlab
addpath('...\CDM')
addpath(genpath('...\Tools'))
```

MATLAB's Optimization Toolbox and Statistics and Machine Learning Toolbox are required (the optimizers; `normcdf`, `quantile`, `chi2cdf` in the tables, in `CDM_post` and in `CDM_compare`). The hybrid model needs the Optimization Toolbox only.

`CDM_demo.m` walks through the whole family of models on simulated data and is the fastest way to see what the package does.

A minimal session looks like this:

```matlab
INPUT.Y  = trips;              % counts, one row per observation
INPUT.Xa = [ones(n,1), tc, income];   % explanatory variables, including the constant

EstimOpt.NP  = n;              % number of respondents
EstimOpt.NCT = 1;              % observations per respondent
EstimOpt.NB  = 1;              % 0 = Poisson, 1 = Negative Binomial
EstimOpt.NamesA = {'Cons';'Travel cost';'Income'};
EstimOpt.TC_par_index = 2;     % which parameter of Xa is the travel cost

[INPUT,Results,EstimOpt,OptimOpt] = DataCleanCDM(INPUT,EstimOpt);
Results.NB = CDM(INPUT,Results,EstimOpt,OptimOpt);
```

`DataCleanCDM` sets up an `output/` folder next to the calling script, starts a diary of the session there, fills in the estimation defaults, handles weights and missing data, and estimates the constants-only model (returned as `Results.CDM0`) whose log-likelihood gives McFadden's pseudo-R². `CDM` estimates the model you specified, prints the results and saves them to `output/` as an `.xlsx` file named after the model — `NB_results_demo.xlsx`, `ZINB_results_demo.xlsx` and so on. All of that comes from `Tools`, shared with the `DCE` package.

Note that `DataCleanCDM` returns a fresh `Results`, so when you estimate several models in one script keep your own accumulator:

```matlab
[INPUT,Res0,EstimOpt,OptimOpt] = DataCleanCDM(INPUT,EstimOpt);
Results.CDM0 = Res0.CDM0;
Results.NB = CDM(INPUT,Results,EstimOpt,OptimOpt);
```

## Batch runs

Everything runs under `matlab -batch`: nothing asks for input and no figure is opened. Four things make a batch run predictable:

- set `EstimOpt.OutputDir` (and a `ProjectName` per model — truncated and censored variants of one family share a file name, and the second one is saved as `POISS_results_demo(1).xlsx`; `Results.OutputFile` has the name);
- a model starts from its own default values, whatever was estimated before it in the session. Starting values come from `Results.<model>.b0` or, without it, from the global `B_backup`, if you put values into it (see [Starting values](#starting-values));
- with `EstimOpt.Display = 0` no table is printed and no workbook is written — the returned structure is the only result. `DataCleanCDM` still opens the text log and says where it is, unless `EstimOpt.SaveTxtOutput = 0`, and reports removed observations and rescaled weights;
- bring the explanatory variables to a similar order of magnitude. With a travel cost in the hundreds of units (a coefficient of the order 0.01 or less) the optimizer can stop early, above all in a Poisson model; divide it by 10 or 100, or set `EstimOpt.StepTolerance = 1e-12`. `CDM` raises the warning `CDM:NotConverged` when the remaining Newton step exceeds 0.1 standard errors (`Results.diagnostics.MaxNewtonStepSE`) or when the model fits worse than the constants-only model (`CDM_hurdle` raises it for either of its two parts), and `Results.exitf` is worth a look whenever it is not 1.

Input that cannot be right is refused with an identifier a script can test for: `CDM:SampleSize` (rows of `Y` against `NP*NCT`), `CDM:Options` (`Truncated`, `Zinf`, `Censored` outside their range), `CDM:Weights` (weights that differ within a respondent, or are missing), `CDM:RankDeficientDesign`, `CDM:StartingValues` (the log-likelihood or its gradient is not finite at the starting values; as a warning: starting values of the wrong length were dropped although `BActive` holds a parameter at its starting value). Variable names may be cell arrays or string arrays. `INPUT.Xzinf` is ignored when `Zinf = 0`; `INPUT.Xnb`, on the other hand, switches the model to Negative Binomial even when `NB = 0` — remove it from `INPUT` for a Poisson model.

[AGENTS.md](AGENTS.md) has a complete example and the rules for AI coding agents.

## Data

| field | description |
| --- | --- |
| `INPUT.Y` | counts (non-negative integers), `NCT*NP` rows |
| `INPUT.Xa` | explanatory variables of the count equation — include your own constant |
| `INPUT.Xnb` | optional covariates of overdispersion; a constant is prepended automatically |
| `INPUT.Xzinf` | optional covariates of the zero-inflation equation; a constant is prepended automatically |
| `INPUT.W` | optional weights, one per respondent (or the respondent's weight repeated on each of its rows); rescaled to unit mean |
| `INPUT.MissingInd` | optional 0/1 indicator; flagged observations are removed |

## Model options

Set these in `EstimOpt` before calling `DataCleanCDM`.

| option | description |
| --- | --- |
| `NP` | number of respondents |
| `NCT` | observations per respondent (1 for a cross-section) |
| `NB` | 0 = Poisson (default), 1 = Negative Binomial |
| `NBtype` | 2 = NB2, variance λ + αλ² (default); 1 = NB1, variance λ(1+α); 3 = NB-P, variance λ + αλ^P with `P` estimated |
| `Zinf` | 1 for a zero-inflated model; without `INPUT.Xzinf` the inflation probability is a constant |
| `probit` | 1 to use a probit rather than a logit inflation equation |
| `Truncated` | 0 = none (default), 1 = zero truncation, 2 = zero truncation with endogenous stratification |
| `Censored` | right-censoring point; observations above it are censored (with a warning) |
| `NamesA`, `NamesNB`, `NamesZinf` | variable labels for the output |
| `TC_par_index` | index of the travel cost parameter in `Xa`, used for consumer surplus. If it is not set, the first column whose name in `NamesA` contains cost, koszt, price or fee is taken (names inside words count: "Coffee"); without such a name no surplus is reported |
| `AllowRankDeficient` | 1 to downgrade the rank check on the explanatory variables from an error to a warning |
| `Display` | 1 (default) prints the results, 0 runs quietly |
| `ProjectName` | appended to the name of the saved `.xlsx` file |
| `OutputDir` | folder for the `.xlsx` file and the log; default: `output` next to the calling script |
| `OutputFilePrefix` | replaces the default file name `<model>_results_<ProjectName>` |
| `xlsOverwrite` | 0 (default) keeps an existing `.xlsx` file and adds `(1)`, `(2)`, ... to the name of the new one; 1 replaces it |
| `SaveTxtOutput` | 0 to switch off the text log (diary) of the screen output |

## Estimation options

These are shared with the [`DCE`](https://github.com/czaj/DCE) package and behave the same way.

| option | description |
| --- | --- |
| `NumGrad` | 0 = analytical gradient (default), 1 = numerical (the standard errors then come from a numerical Hessian, `HessEstFix = 3`) |
| `HessEstFix` | the matrix whose inverse gives the standard errors; the `Hessian` row of the output names it. 5 (default) = the observed Hessian at the estimates, by central differences of the analytical gradient; 3 (default with `NumGrad = 1`) = the observed Hessian by differences of the log-likelihood; 1 = BHHH, 2 = BHHH with high-precision scores; 4 = analytical (not derived for count models — falls back to 3); 0 = the Hessian retained from the optimization: with the default algorithm the observed Hessian too, from less accurate forward differences, but BHHH with `OptimOpt.Algorithm = 'trust-region'` and a user-supplied Hessian (with `ConstVarActive = 1`, `NumGrad = 1`, L-BFGS, or weights and a user-supplied Hessian there is no valid one, and 5 or 3 is used, with a message) |
| `ApproxHess` | 1 (default) for a BHHH approximation of the user-supplied Hessian, used when `OptimOpt.Algorithm = 'trust-region'` and `OptimOpt.Hessian = 'user-supplied'`; 0 for an analytical one is not derived for count models — the optimizer then gets BHHH as well, which is not used for the standard errors |
| `RobustStd` | 1 for sandwich (robust) standard errors, clustered by respondent. With weights this is the covariance matrix for sampling weights: the scores in the middle are multiplied by the weights. The information matrices of `HessEstFix`, BHHH included, have the weights once |
| `RealMin` | kept for older scripts, no effect on the results any more: it put a floor under the probability of the censored cell, which is now computed in logs where it would underflow |
| `BActive` | vector of ones; 0 holds that parameter at its starting value (supply starting values as `Results.<model>.b0`, e.g. `Results.NB.b0`) |
| `UseBackup` | 1 to start from the parameters that an earlier or interrupted estimation left in the global `B_backup`, 0 never to do so, see [Starting values](#starting-values) |
| `ConstVarActive` | 1 to impose the `BActive` restrictions through constrained optimization (`fmincon`) instead |
| `FunctionTolerance`, `StepTolerance`, `OptimalityTolerance` | passed on to the optimizer; `eps` sets all three |

## Starting values

In this order:

1. `Results.<model>.b0` (e.g. `Results.NB.b0`), one value per parameter: the count equation, the overdispersion equation, the power of NB-P, the inflation equation.
2. The global variable `B_backup`, when the number of its elements is right:
   - values that you put there (`global B_backup; B_backup = [1.8;-0.05;0.3];` or `B_backup = Results.POISS.bhat;`);
   - the parameters of the first run, when the same model is estimated again with the same data and options and its results are in `Results`: the second run goes on from the first, for example with another algorithm;
   - other parameters that an estimation left there only with `EstimOpt.UseBackup = 1`. A run with `Display = 1` keeps those of every iteration in `B_backup`, so that an interrupted estimation is not lost. Without the option one line of the output says that they would fit; the start of a model does not depend on what was estimated before it. A script that catches an error and tries again with the last `B_backup` needs `EstimOpt.UseBackup = 1`.

   With `EstimOpt.UseBackup = 0` only values of your own are used.
3. A linear regression of ln(Y + 0.5) on `Xa`, zeros for the other equations and 2 for the power of NB-P.

This needs Tools of 25 December 2026 or later. With an older version everything that is in `B_backup` is used when it fits: clear it before every model (`B_backup = [];`).

## Results

`CDM` returns a structure with, among others:

| field | description |
| --- | --- |
| `bhat`, `std`, `R` | estimates, standard errors and p-values |
| `DetailsA` | the count equation |
| `DetailsNB` | the overdispersion equation (NB only) |
| `DetailsZinf` | the zero-inflation equation (ZIP/ZINB only) |
| `DetailsCS` | consumer surplus per trip, −1/β<sub>tc</sub>, with a delta-method standard error |
| `stats` | LL, LL of the constants-only model, McFadden's pseudo-R², (unused), AIC/n, BIC/n, n, r, k |
| `LLdetailed` | weighted log-likelihood per observation |
| `HessDiagnostics` | rank, condition number and inversion method of the Hessian |
| `diagnostics` | quality of the covariance matrix: median SE(BHHH)/SE(H), smallest eigenvalue of the observed Hessian, max abs. gradient, largest Newton step in standard errors, parameters without a finite standard error. Printed under the `Hessian` row of the output and written to `.xlsx`; a median ratio outside [0.8, 1.25] raises a warning, because the information matrix equality then fails and the standard errors are not fit for a table |
| `LL`, `hess`, `ihess` | log-likelihood and the (inverse) Hessian |
| `exitf` | exit flag of the optimizer |
| `R_out` | the formatted output table, as written to `.xlsx` (only with `Display = 1`) |
| `OutputFile`, `OutputLog` | full paths of the saved `.xlsx` file and of the text log (only with `Display = 1`), see [Output files](#output-files) |

Note that the intercept of the overdispersion equation is reported without significance stars: H<sub>0</sub>: ln α = 0 is not the Poisson boundary, so the usual test does not answer the question people expect it to. Covariates of overdispersion are reported with ordinary tests.

## Output files

`CDM` saves its table as `<TAG>_results_<ProjectName>.xlsx` (`<TAG>_results.xlsx` without `EstimOpt.ProjectName`) in `EstimOpt.OutputDir`; `EstimOpt.OutputFilePrefix` replaces the whole name. `<TAG>` is `POISS`, `NB`, `NB1`, `NBP`, `ZIP`, `ZINB`, `ZINB1` or `ZINBP`; truncated and censored models use the tag of the plain model. The workbook has the sheets `Results`, `Script`, `Log`, `Word 2dp` and `Word 4dp`. An existing file is kept and the new one gets `(1)`, `(2)`, ... added to its name; `EstimOpt.xlsOverwrite = 1` replaces it. Only a run that goes on from the previous run of the same model with other settings of the optimizer (see [Starting values](#starting-values)) replaces the file of that run. `DataCleanCDM` starts the text log, `<script>_<yyyyMMdd_HHmmss>.txt`, in the same folder.

The last lines printed by an estimation are

```
Results saved to: C:\project\output\POISS_results_demo.xlsx
Screen output saved to: C:\project\output\myscript_20261224_141500.txt
```

and the same paths are in `Results.OutputFile` and `Results.OutputLog` (empty if the file could not be written or no log is kept). Both need Tools of 24.12.2026 or later; with an older Tools CDM works without them. The paths are those of the file that was written, `(1)` included. `CDM_hurdle` saves the trips part as `HURDLE_<TAG>_results_<ProjectName>.xlsx`; the participation equation is printed only. `CDM_post`, `CDM_compare`, `CDM_checkdesign` and `TravelCost` print and return their results and write no files.

## Hurdle models

`CDM_hurdle` estimates a two-part model: a binary equation for whether the respondent participates at all, and a zero-truncated count for how many trips a participant takes.

```matlab
INPUT.Xh = [];               % participation covariates; defaults to Xa
EstimOpt.NamesH = {'Travel cost';'Income'};
Results.Hurdle = CDM_hurdle(INPUT,Results,EstimOpt,OptimOpt);
```

For recreation demand this is usually better motivated than zero inflation: not going at all is a different decision from deciding how often to go, rather than a hidden class. The log-likelihood separates,

```
LL = sum_{y=0} log(1-P) + sum_{y>0} [ log(P) + log f(y | y>0) ]
```

and the two parts share no parameters, so each is maximised on its own and the information matrix is block diagonal. The result is shaped like any other CDM result — the participation equation is stored in the zero-inflation slot, so `CDM_post` and `CDM_compare` work on it unchanged, and expected trips come out as P·E[Y|Y>0]. The trips part is estimated by `CDM` and is in `Results.Hurdle.Count`, the participation part in `Results.Hurdle.Binary`. The participation equation is estimated on standardized covariates (and reported in the units of `Xh`), so an income in the thousands does no harm there; the tolerances in `EstimOpt` apply to the trips part only.

Weighted hurdle models: the trips part rescales the weights to unit mean among the participants, the participation part uses unit mean in the whole sample. The estimates are those of the weighted model, but its log-likelihood, AIC and BIC cannot be compared with those of other weighted models, and the standard errors of the trips part refer to the number of participants.

## Travel cost

`TravelCost` builds the travel cost variable. The money part is uncontroversial; the value of travel time is not, which is why the rule is an explicit choice and why the default returns a whole sensitivity panel rather than one number.

```matlab
Trip = struct('Distance',dist,'CostPerKm',0.35,'Time',dist/70,'Wage',wage);
[TC,D] = TravelCost(Trip);              % columns for 0, 1/4, 1/3 and 1/2 of the wage
INPUT.Xa = [ones(n,1), TC(:,3), inc];   % 1/3 of the wage
```

| `Opt.TimeRule` | what it does |
| --- | --- |
| `'fraction'` | a fraction of the wage — one column per value in `Opt.TimeFraction`, default `[0 1/4 1/3 1/2]` |
| `'full'` | the full wage rate |
| `'full_or_zero'` | the full wage for respondents who would have preferred a shorter trip, nothing for those who would not. Needs `Trip.ValuesTime`. Travel that someone would not shorten is not time given up, so charging them for it overstates the price they faced |
| `'none'` | money cost only |

Distance and time are doubled unless `Trip.RoundTrip = 1`. `Trip.OnSiteTime` is valued by the same rule.

## Post-estimation

`CDM_post` turns a fitted model into the numbers a travel cost study actually reports, and prints them:

```matlab
Results.NB = CDM_post(Results.NB);
Results.NB = CDM_post(Results.NB,struct('NSim',5000));   % more Krinsky-Robb draws
```

The second argument sets `NSim` (1000 draws by default), `CIlevel` (0.95), `Display` and `TC_par_index`. Other fields are ignored: the model is the one in the results.

| what | detail |
| --- | --- |
| `EY` | expected trips per observation, matched to the sampling scheme — `lambda` for a general population sample, `lambda/(1-P(0))` under zero truncation, `E[Y^2]/E[Y]` under endogenous stratification (see `CDM_EY`) |
| `CS.PerTrip` | consumer surplus per trip, −1/β<sub>tc</sub>, with a delta-method standard error, a Krinsky-Robb interval and the interval obtained by inverting the confidence interval on β (the exact interval for a ratio with a constant numerator) |
| `CS.PerPerson` | seasonal surplus per person, E[Y]·(−1/β<sub>tc</sub>), with a Krinsky-Robb interval. In the simulation the dispersion of a truncated model, or the zero inflation, is held at its estimate when the data hardly identify it (standard error of ln θ, or ln q, above one for the average observation) |
| `Margins` | average marginal effects on E[Y] (`Margins.AME`), elasticities (`Margins.Elasticity`, strictly positive regressors only) and, for 0/1 variables, the change of E[Y] from 0 to 1 (`Margins.Discrete`), each with a Krinsky-Robb standard error. They are total effects: a variable moves in every equation that holds it — in a hurdle model also in the participation equation, in ZIP/ZINB in the inflation equation, in truncated NB models in the overdispersion equation — also when it stands there in another unit (a + c·x). Squares, logarithms and interactions of a variable are not followed, nor are the other dummies of a set (regions, say) |
| `CountFit` | observed against predicted count frequencies and a Pearson chi-square over the cells with an expected count of at least one. Predicted probabilities come from the estimated likelihood, so truncation, stratification, censoring and zero inflation are all handled consistently. The p-value refers to χ²(cells − 1): the parameters are estimated from the individual data and do not cost a degree of freedom each (Chernoff and Lehmann 1954), which makes the test conservative. It is not meant for weighted data |

Right censoring deliberately does not enter `E[Y]`: it describes how trips were recorded, not how many were taken, and welfare measures need the latent expectation.

`CDM_compare` tests one model against another and picks the right test:

```matlab
CDM_compare(Results.POISS,Results.NB);   % likelihood ratio, boundary-corrected
CDM_compare(Results.POISS,Results.ZIP);  % Voung, non-nested
```

Poisson is Negative Binomial with α = 0, which sits on the boundary of the parameter space, so the likelihood ratio statistic follows an equal mixture of a point mass at zero and χ²(1) — using plain χ²(1) makes the test about twice as conservative as it should be. If the Negative Binomial model also has q regressors in the mean that the Poisson model lacks, the mixture is that of χ²(q) and χ²(q+1), and a rejection is not evidence of overdispersion alone. Against NB-P, or a model with covariates of overdispersion, the statistic is reported without a p-value: under Poisson those parameters are not identified. Zero inflation is not identified under its own null, so `CDM_compare` falls back to the Voung test there. Hybrid models of different kinds (log-series, latent factors defined among visitors, other indicators, a count-only model) are compared without a p-value, see [HYBRID.md](HYBRID.md).

## Before it estimates anything

`CDM` and `CDM_hurdle` screen the explanatory variables of every equation through `CDM_checkdesign` before estimating (for the participation equation of a hurdle model: `Xh` with the constant that `CDM_hurdle` adds). A rank-deficient design is refused, the columns responsible are named, and the condition index and the variance inflation factor of the travel cost parameter are reported when they are large enough to matter.

This is not fussiness. A collinear design does not stop a count model from converging — the log-likelihood is the log-likelihood of the same fitted model and the fit statistics are right — but the optimiser splits the shared direction between the collinear columns arbitrarily, and consumer surplus is −1/β read from one of them. Duplicating the travel cost column in an otherwise sound design leaves the log-likelihood identical to three decimals and changes the reported surplus from 1.567 to 47.978. Near-duplication is worse, because it does not even produce the `NaN` standard error that exact duplication does: at r = 0.999 the same surplus comes out as 0.035. Nothing downstream noticed, because nothing downstream had any way to.

Set `EstimOpt.AllowRankDeficient = 1` if the design is deliberate — for instance when parameters are being constrained through `BActive`.

## Tests

`tests/run_CDM_tests.m` runs the package test suite: analytical against numerical gradients over the whole grid of model specifications, the structural paths of `CDM` and `DataCleanCDM`, parameter recovery on simulated data, and the post-estimation results — including a check of every expected-trip formula against Monte Carlo.

```matlab
run_CDM_tests
```

From the command line: `matlab -batch "cd('<path>/CDM/tests'); run_CDM_tests"` — it exits with an error if a check fails. `Tools` has to be on the path or sit next to the `CDM` folder.

#
The codes are published under a Creative Commons Attribution 4.0 License. This means that you are free to use, share, or modify these codes for any purpose, even commercially. See the citation guidance in this README for the software and the methods you used.

We provide these codes for two reasons:
- Evolution - feel free to study, apply, extend, and build upon what we have accomplished.
- Efficiency - we have put considerable effort into making the codes fast and efficient. We hope to receive feedback; if you have any suggestions for improving these codes or simply making them more elegant – please let us know

The codes come with no warranty – we try to make them error free and as researcher friendly as possible; however, certain errors may remain. The demos and documentation are rather scant; if you want to use these codes, be prepared to spend a significant amount of time understanding them.

You may want to begin by adding the CDM and [Tools](https://github.com/czaj/Tools) folders to your Matlab path and checking out `CDM_demo.m`, or refer to http://czaj.org/research/supplementary-materials for software codes that accompany our papers.

## How to cite

Czajkowski, M., Budziński, W., & Skrzypek, K. (2026). *CDM: count data models for recreation demand in MATLAB* (Version v1.1.0) [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.25133480](https://doi.org/10.5281/zenodo.25133480)

Give the version you used and the year of its release. The DOI above covers all versions and resolves to the latest one; the DOI of each release is listed on its Zenodo page. If you used code between releases, give the commit permalink. Source code: [czaj/CDM](https://github.com/czaj/CDM).

- **On-site trip counts: truncation and endogenous stratification.** Shaw (1988). [On-site samples' regression: Problems of non-negative integers, truncation, and endogenous stratification](https://doi.org/10.1016/0304-4076(88)90003-6).

- **Recreation demand: an application with individual values of travel time.** Czajkowski et al. (2019). [The Individual Travel Cost Method with Consumer-Specific Values of Travel Time Savings](https://doi.org/10.1007/s10640-019-00355-6).

For truncated, endogenously stratified recreation counts with unobserved heterogeneity, cite [Englin & Shonkwiler (1995), Estimating social welfare using count data models](https://doi.org/10.2307/2109996). For the latent-factor extension, give the CDM commit and identify the sampling correction and latent distribution used, as described in [HYBRID.md](HYBRID.md).
