# Instructions for AI coding agents

CDM is a MATLAB package for count data models of recreation demand (single-site travel cost method): Poisson and Negative Binomial (NB2, NB1, NB-P), optionally zero-inflated, zero-truncated (with or without endogenous stratification), right-censored; hurdle models; post-estimation (consumer surplus, marginal effects, count fit, model comparison); and a hybrid count model with latent variables. `README.md` lists the options, the function headers are the reference, `HYBRID.md` covers `CDM_hybrid`.

## Dependencies

- MATLAB with Optimization Toolbox and Statistics and Machine Learning Toolbox.
- The [Tools](https://github.com/czaj/Tools) repository, on the path with its subfolders. CDM does not run without it.

```matlab
addpath('<path>/CDM')
addpath(genpath('<path>/Tools'))
```

## Minimal example, safe for `matlab -batch`

```matlab
rng(1,'twister');                         % simulated data - replace with your own
n = 2000;
tc = 5 + 45*rand(n,1); income = randn(n,1);
lambda = exp(1.8 - 0.05*tc + 0.3*income);
trips = nbinrnd(2, 2./(2+lambda));

INPUT = struct('Y',trips,'Xa',[ones(n,1), tc, income]);   % the constant goes into Xa
EstimOpt = struct('NP',n,'NCT',1,'NB',1,'TC_par_index',2,'ProjectName','example', ...
    'NamesA',{{'Cons';'Travel cost';'Income'}},'OutputDir',fullfile(pwd,'output'));

[INPUT,Results,EstimOpt,OptimOpt] = DataCleanCDM(INPUT,EstimOpt);
Results.NB = CDM(INPUT,Results,EstimOpt,OptimOpt);   % table on screen, output/NB_results_example.xlsx
Results.NB = CDM_post(Results.NB);                    % consumer surplus, marginal effects, count fit
```

Estimates are in `Results.NB.bhat`, standard errors in `.std`, p-values in `.R(:,3)`, the blocks of the table in `.DetailsA`, `.DetailsNB`, `.DetailsZinf`, `.DetailsCS` (columns: estimate, unused, standard error, p-value), fit statistics in `.stats` (LL, LL at constants only, McFadden's pseudo-R2, unused, AIC/n, BIC/n, n, respondents, parameters), the formatted table in `.R_out`.

## Where the output goes

- With `EstimOpt.Display = 1` (default) `CDM` prints the table and writes `<OutputDir>/<tag>_results[_<ProjectName>].xlsx`; the tag is `POISS`, `NB`, `NB1`, `NBP`, `ZIP`, `ZINB`, `ZINB1` or `ZINBP`. Truncated and censored variants share the tag of their family: give every model its own `ProjectName` (or `OutputFilePrefix`). An existing file of the same name is kept and the new one becomes `<name>(1).xlsx`, so take the path from `Results.OutputFile`. Do not set `EstimOpt.xlsOverwrite = 1`, which replaces the file, without the user's consent.
- Set `EstimOpt.OutputDir` yourself. The default is an `output` folder next to the calling script, which depends on how the script was started.
- `DataCleanCDM` also starts a text log of the screen output in `OutputDir` (`EstimOpt.SaveTxtOutput = 0` switches it off).
- With `EstimOpt.Display = 0` no table is printed and no workbook is written; the returned structure is the only result. `DataCleanCDM` still opens the text log and says where it is (`SaveTxtOutput = 0` stops that), and reports removed observations and rescaled weights.
- `CDM_hurdle` prints the combined table on screen only; the workbook written during a hurdle run, `HURDLE_<tag>_results[_<ProjectName>].xlsx` (its path is in `Results.OutputFile` of the hurdle result), holds the trips part - quote the participation equation from the log or from `Results.Binary`. `CDM_post` and `CDM_compare` print and return, they write no file.

## Telling the user where the results are

After you estimate a model for the user, always tell the user where the results are: give a link to the results file (the path on the line `Results saved to:` at the end of the output, also in `Results.OutputFile`) and, when the user may want the full screen output, to the log (`Screen output saved to:`, `Results.OutputLog`). Quote estimates from that file or from the returned struct, with standard errors and significance stars (*** p<0.01, ** p<0.05, * p<0.10).

## Rules

- Always call `DataCleanCDM` first and pass its four outputs on. `EstimOpt.NP` (respondents) and `EstimOpt.NCT` (observations per respondent, 1 for a cross-section) are required, and `INPUT.Y` must have `NP*NCT` rows.
- `DataCleanCDM` returns a fresh `Results` holding the constants-only model `CDM0`. To keep several models, copy it into your own structure: `[INPUT,Res0,EstimOpt,OptimOpt] = DataCleanCDM(INPUT,EstimOpt); Results.CDM0 = Res0.CDM0;`. Call `DataCleanCDM` again whenever the model family or the sample changes, so that the pseudo-R2 refers to the right constants-only model.
- What an earlier estimation left in the global `B_backup` is not used as starting values unless you ask for it with `EstimOpt.UseBackup = 1`, or estimate the same model again with its first results in `Results` (README.md, "Starting values"). To go on after an interrupted run, or in a `catch` block that tries again, set `EstimOpt.UseBackup = 1`. Values that you put into `B_backup` yourself are used when their number is right, so leave it alone otherwise.
- Constants: put your own into `Xa`; do not put one into `Xnb`, `Xzinf` or `Xh` (it is added, and a supplied one is dropped).
- Bring the explanatory variables to a similar order of magnitude: a travel cost in the hundreds of units (a coefficient of the order 0.01 or less) is enough for the optimizer to stop early, above all in a Poisson model. Divide it by 10 or 100, or set `EstimOpt.StepTolerance = 1e-12`. After every estimation check that `Results.exitf` is 1 (2 and 5 need a look at the log; a hurdle result has two flags, participation and trips) and that no warning `CDM:NotConverged` was raised (it also covers a model that fits worse than its constants-only model); `Results.diagnostics.MaxNewtonStepSE` should be far below 0.1.
- One `INPUT` reused for several models: `INPUT.Xzinf` is ignored when `Zinf = 0`, but `INPUT.Xnb` switches the model to Negative Binomial even when `NB = 0`. Remove `Xnb` from `INPUT` before a Poisson model.
- Weights (`INPUT.W`) are per respondent and are rescaled to unit mean. The default standard errors then are still the inverse-Hessian ones: say so when you report a weighted model, and use robust standard errors only when the user asks for them.
- Errors that mean "the input cannot be right" have identifiers: `CDM:SampleSize`, `CDM:Options`, `CDM:Weights`, `CDM:RankDeficientDesign`, `CDM:StartingValues`. Do not work around them with `AllowRankDeficient` or by changing the data silently; tell the user.
- Starting values: `Results.<tag>.b0 = [...]` before the call (same tag as above). Equality restrictions: `EstimOpt.BActive` with 0 for a parameter held at its starting value.
- `Truncated = 1` or `2` needs a sample without zeros; `Zinf = 1` cannot be combined with truncation - use `CDM_hurdle(INPUT,Results,EstimOpt,OptimOpt)` (with `Truncated = 0` in `DataCleanCDM`, the data contain the zeros).
- A Negative Binomial model on data without overdispersion ends with a very negative `ln alpha` (-12, say), a standard error of that parameter in the hundreds or none at all, and the Poisson log-likelihood. Report the Poisson model then; `CDM_compare(Results.POISS,Results.NB)` is the test.
- A standard error that is `NaN`, or a message that the Hessian is "rank deficient or ill-conditioned", means the Hessian was not positive definite. Do not quote the other standard errors of that model either (they come from a generalized inverse and can be wrong); find the cause - the Poisson boundary, collinear columns, an unidentified parameter - and tell the user.
- Set `EstimOpt.TC_par_index` explicitly. Without it the travel cost column is guessed from `NamesA` (cost, koszt, price, fee), and consumer surplus is `-1/beta` of that column.
- `CDM_post`: `Margins` are total effects on E[Y], through every equation that holds the variable; the derivative in `Margins.AME`, for a 0/1 variable quote the change from 0 to 1 in `Margins.Discrete`. A square, logarithm or interaction of the variable stays where it is, so do not quote `Margins` for such a variable. The p-value in `CountFit` is conservative and not meant for weighted data; do not choose a model by it alone.
- `CDM_hybrid` takes raw matrices: do not pass them through `DataCleanCDM`. Read `HYBRID.md` first; its tables withhold standard errors (`NaN`) until the quadrature has been checked: refit with more nodes, compare, set `Results.QuadratureChecked = true; Results.QuadratureStable = true;` and call `CDM_hybrid_output(Results)` (the lines are in `HYBRID.md`). Do not set the two fields without the comparison, and do not quote the local standard errors from the footer.
- Stored results of earlier versions: look the model up in section A of `CHANGELOG.md` before you compare with them or cite them. Marginal effects of a hurdle model computed before 25 December 2026 are wrong: call `CDM_post` again.
- Every change of behaviour gets an entry in the section "Unreleased" of `CHANGELOG.md`: a defect that changed results is one line of section A, with the model, the exact condition, since when, and the size of the effect.
- Do not change the Tools repository from here; report problems in it separately.

## Conventions of the package owner

- Standard errors come from the inverse of the observed Hessian, calculated at the estimates (the default: `HessEstFix = 5`, or 3 with a numerical gradient). Do not switch on robust standard errors (`RobustStd = 1`), BHHH (`HessEstFix = 1, 2`) or anything else unless the user asks. An `EstimOpt` saved with results of an earlier version holds `HessEstFix = 0`, the default of that time: remove the field before you use it for a new model.
- Significance stars: `***` p<0.01, `**` p<0.05, `*` p<0.10. Report estimates that are not significant as well. The intercept of the overdispersion equation (`ln alpha`) carries no stars on purpose.

## Tests

```
matlab -batch "cd('<path>/CDM/tests'); run_CDM_tests"
```

runs the whole suite (one to two minutes) and exits with an error if a check fails. `Tools` must be on the path or sit next to the `CDM` folder. Add a check to the matching `tests/test_CDM_*.m` for every defect you fix.
