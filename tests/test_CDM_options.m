function nFail = test_CDM_options(verbose)
% test_CDM_options exercises the structural paths of CDM/DataCleanCDM that are
% not covered by the likelihood grid: parameter indexing, Hessian options,
% Display, overdispersion covariates, weights and missing data.
%
% Returns the number of unexpected failures. Checks tagged KNOWN document open
% issues from the audit and are reported without failing the suite.

if nargin < 1 || isempty(verbose)
    verbose = 1;
end
cdm_test_paths;
cleanupOutput = onCleanup(@() cdm_test_outdir('remove')); %#ok<NASGU> the tests write to a temporary folder

global B_backup %#ok<GVMIS>
B_backup = [];

nFail = 0;
nKnown = 0;
nPass = 0;

    function report(id,name,ok,known,detail)
        if ok
            nPass = nPass + 1; tag = 'ok';
            if known, tag = ['ok (' id ' appears fixed - update KNOWN)']; end
        elseif known
            nKnown = nKnown + 1; tag = ['KNOWN ' id];
        else
            nFail = nFail + 1; tag = ['FAIL ' id];
        end
        if verbose
            fprintf('  %-10s %-52s %s\n',tag,name,detail);
        end
    end

if verbose
    fprintf('test_CDM_options\n');
end

rng(31415)
n = 1200;
Xa = [ones(n,1),unifrnd(-1,1,n,1)];
beta = [1;-0.6];
Lam = exp(Xa*beta);


%% B3 - the count equation must read only b(1:NVarA)
% Trailing parameters belong to other blocks (overdispersion, zero inflation,
% and anything added later). Appending one must not move the likelihood.
ok = true; detail = '';
try
    for Truncated = [0 1 2]
        Y = poissrnd(Lam);
        if Truncated > 0, Y = max(Y,1); end
        Y = min(Y,6);
        E = struct('NB',0,'Zinf',0,'Truncated',Truncated,'Censored',6, ...
            'NVarA',2,'NVarNB',0,'NVarZinf',0,'RealMin',0);
        f1 = LL_CDM(Y,Xa,zeros(n,0),zeros(n,0),E,beta);
        f2 = LL_CDM(Y,Xa,zeros(n,0),zeros(n,0),E,[beta;99]);
        if ~isequal(f1,f2)
            ok = false;
            detail = sprintf('Truncated=%d: LL moved by %.4g',Truncated,max(abs(f1-f2)));
            break
        end
    end
catch ME
    ok = false; detail = ME.message;
end
report('B3','count equation ignores trailing parameters',ok,false,detail);


%% B1 - RealMin must clamp at realmin, not at the flag value
ok = true; detail = '';
try
    Y = min(max(nbinrnd(2,2./(2+Lam)),1),6);
    E = struct('NB',1,'Zinf',0,'Truncated',1,'Censored',6, ...
        'NVarA',2,'NVarNB',1,'NVarZinf',0,'RealMin',0);
    f0 = LL_CDM(Y,Xa,ones(n,1),zeros(n,0),E,[beta;0.2]);
    E.RealMin = 1;
    f1 = LL_CDM(Y,Xa,ones(n,1),zeros(n,0),E,[beta;0.2]);
    ok = max(abs(f0-f1)) < 1e-12;
    detail = sprintf('max |dLL| between RealMin 0/1 = %.3g',max(abs(f0-f1)));
catch ME
    ok = false; detail = ME.message;
end
report('B1','zero-truncated censored NB invariant to RealMin',ok,false,detail);


%% B10 - DataCleanCDM must not override EstimOpt.Display
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0;
    [~,~,EO] = cdm_test_clean(INPUT,EstimOpt);
    ok = EO.Display == 0;
    detail = sprintf('Display after DataCleanCDM = %d',EO.Display);
catch ME
    ok = false; detail = ME.message;
end
report('B10','EstimOpt.Display = 0 is preserved',ok,false,detail);


%% B6 - HessEstFix = 4 must not crash
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.HessEstFix = 4;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    OO = quietOptim(OO);
    R = CDM(IN,Res,EO,OO);
    ok = all(isfinite(R.std));
    detail = sprintf('max s.e. = %.4f',max(R.std));
catch ME
    ok = false; detail = ME.message;
end
report('B6','HessEstFix = 4 falls back to a numerical Hessian',ok,false,detail);


%% B17 - the Hessian quality diagnostics are computed and printed
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 1; EstimOpt.HessEstFix = 0;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    OO = quietOptim(OO);
    R = CDM(IN,Res,EO,OO);
    D = R.diagnostics;
    ok = isfinite(D.MedianSERatioBHHH) && isfinite(D.MinEigHessian) && ...
        isfinite(D.MaxAbsGradient) && isfinite(D.MaxNewtonStepSE) && ...
        D.NNonFiniteSE == 0 && any(strcmp(R.R_out(:,1),'Median SE(BHHH)/SE(H)'));
    detail = sprintf('median SE(BHHH)/SE(H) = %.4f, min eig = %.4g, max|g| = %.3g', ...
        D.MedianSERatioBHHH,D.MinEigHessian,D.MaxAbsGradient);
catch ME
    ok = false; detail = ME.message;
end
report('B17','Hessian diagnostics computed, stored and printed',ok,false,detail);


%% B4 - covariates of overdispersion
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = nbinrnd(2,2./(2+Lam));
    INPUT.Xnb = unifrnd(-1,1,n,1);
    INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.NB = 1; EstimOpt.Display = 0;
    EstimOpt.NamesA = {'Cons';'Var1'};
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    OO = quietOptim(OO);
    R = CDM(IN,Res,EO,OO);
    % NVarNB is resolved inside CDM (it prepends a constant to INPUT.Xnb)
    nExpected = R.EstimOpt.NVarA + R.EstimOpt.NVarNB;
    ok = numel(R.bhat) == nExpected && numel(R.EstimOpt.NamesNB) == R.EstimOpt.NVarNB ...
        && all(isfinite(R.std));
    detail = sprintf('%d of %d parameters, %d labels',numel(R.bhat),nExpected,numel(R.EstimOpt.NamesNB));
catch ME
    ok = false; detail = ME.message;
end
report('B4','NVarNB > 1 (covariates of overdispersion)',ok,false,detail);


%% B7 - respondent weights with NCT > 1
ok = true; detail = '';
try
    clear INPUT EstimOpt
    nn = 300; nct = 4; N = nn*nct;
    INPUT.Xa = [ones(N,1),unifrnd(-1,1,N,1)];
    INPUT.Y = poissrnd(exp(INPUT.Xa*beta));
    INPUT.MissingInd = zeros(N,1);
    INPUT.W = repelem(unifrnd(0.5,1.5,nn,1),nct,1);
    EstimOpt.NP = nn; EstimOpt.NCT = nct; EstimOpt.Display = 0;
    base.Xa = INPUT.Xa; base.Y = INPUT.Y; base.MissingInd = INPUT.MissingInd;

    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    Rw = CDM(IN,Res,EO,quietOptim(OO));

    % no weights at all
    [IN,Res,EO,OO] = cdm_test_clean(base,EstimOpt);
    Rn = CDM(IN,Res,EO,quietOptim(OO));

    % constant weights must reproduce the unweighted fit exactly
    INPUTc = base; INPUTc.W = 3*ones(N,1);
    [IN,Res,EO,OO] = cdm_test_clean(INPUTc,EstimOpt);
    Rc = CDM(IN,Res,EO,quietOptim(OO));

    reachedLik = ~all(Rw.INPUT.W == 1);
    constSame = max(abs(Rc.bhat - Rn.bhat)) < 1e-6;
    weightsBite = max(abs(Rw.bhat - Rn.bhat)) > 1e-4;

    ok = reachedLik && constSame && weightsBite;
    detail = sprintf('reached likelihood %d, constant weights neutral %d (d=%.1g), varying weights move bhat %d (d=%.3g)', ...
        reachedLik,constSame,max(abs(Rc.bhat-Rn.bhat)),weightsBite,max(abs(Rw.bhat-Rn.bhat)));
catch ME
    ok = false; detail = ME.message;
end
report('B7','weights survive DataCleanCDM -> CDM with NCT > 1',ok,false,detail);


%% B5 - partially missing panel observations
ok = true; detail = '';
try
    clear INPUT EstimOpt
    nn = 300; nct = 4; N = nn*nct;
    INPUT.Xa = [ones(N,1),unifrnd(-1,1,N,1)];
    INPUT.Y = poissrnd(exp(INPUT.Xa*beta));
    INPUT.MissingInd = zeros(N,1); INPUT.MissingInd(2:7:N) = 1;
    EstimOpt.NP = nn; EstimOpt.NCT = nct; EstimOpt.Display = 0;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    OO = quietOptim(OO);
    R = CDM(IN,Res,EO,OO);
    ok = isfinite(R.LL) && ~any(isnan(IN.Y));
    detail = sprintf('LL = %.4f, NaN rows left = %d',R.LL,sum(isnan(IN.Y)));
catch ME
    ok = false; detail = ME.message;
end
report('B5','missing observations removed when NCT > 1',ok,false,detail);


%% B9 - the dependent variable must be validated, not silently mis-handled
ok = true; detail = '';
try
    clear INPUT EstimOpt
    Yraw = poissrnd(Lam);
    nAbove = sum(Yraw > 6);
    base.Xa = Xa; base.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.Censored = 6;

    % (a) Y above the censoring point is censored by CDM, not treated as uncensored
    INPUT = base; INPUT.Y = Yraw;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    Rraw = CDM(IN,Res,EO,quietOptim(OO));

    INPUT = base; INPUT.Y = min(Yraw,6);
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    Rcens = CDM(IN,Res,EO,quietOptim(OO));

    okA = abs(Rraw.LL - Rcens.LL) < 1e-6;

    % (b) non-integer and negative counts are rejected
    okB = errorsOut(@() runCDM(base,Yraw + 0.5,EstimOpt));
    okC = errorsOut(@() runCDM(base,Yraw - 1,EstimOpt));

    % (c) a zero-truncated model with zeros in the data is rejected
    EstimOptT = EstimOpt; EstimOptT.Truncated = 1; EstimOptT.Censored = 0;
    okD = errorsOut(@() runCDM(base,Yraw,EstimOptT));

    ok = okA && okB && okC && okD;
    detail = sprintf('%d obs above the cut censored (dLL = %.2g); rejects non-integer %d, negative %d, zeros under truncation %d', ...
        nAbove,Rraw.LL-Rcens.LL,okB,okC,okD);
catch ME
    ok = false; detail = ME.message;
end
report('B9','Y is validated and censored at EstimOpt.Censored',ok,false,detail);


%% B8 / B16 - the likelihood must stay finite in the corners of the parameter space
ok = true; detail = '';
try
    worst = 0;
    % (a) near-Poisson NB: theta = exp(-ln alpha) overflows gamma() past ln alpha = -5.2
    Yc = min(poissrnd(Lam),6);
    for lnAlpha = [-3 -6 -9]
        E = struct('NB',1,'Zinf',0,'Truncated',0,'Censored',6, ...
            'NVarA',2,'NVarNB',1,'NVarZinf',0,'RealMin',0);
        [f,g] = LL_CDM(Yc,Xa,ones(n,1),zeros(n,0),E,[beta;lnAlpha]);
        if ~all(isfinite(f)) || ~all(isfinite(g(:)))
            ok = false;
            detail = sprintf('non-finite LL/gradient at ln(alpha) = %d',lnAlpha);
            break
        end
        worst = max(worst,max(abs(g(:))));
    end

    % (b) zero-truncated Poisson at a tiny lambda: 1-exp(-lambda) cancels catastrophically
    if ok
        Xsmall = [ones(n,1),zeros(n,1)];
        E = struct('NB',0,'Zinf',0,'Truncated',1,'Censored',0, ...
            'NVarA',2,'NVarNB',0,'NVarZinf',0,'RealMin',0);
        for lnLam = [-8 -16 -30]
            [f,g] = LL_CDM(ones(n,1),Xsmall,zeros(n,0),zeros(n,0),E,[lnLam;0]);
            if ~all(isfinite(f)) || ~all(isfinite(g(:)))
                ok = false;
                detail = sprintf('non-finite LL/gradient at log(lambda) = %d',lnLam);
                break
            end
        end
    end

    if ok
        detail = sprintf('finite down to ln(alpha) = -9 and log(lambda) = -30 (max |g| = %.3g)',worst);
    end
catch ME
    ok = false; detail = ME.message;
end
report('B8/B16','likelihood finite at extreme theta and lambda',ok,false,detail);


%% A1 - EstimOpt.StepTolerance must reach the optimizer
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.StepTolerance = 1e-9;
    [~,~,~,OO] = cdm_test_clean(INPUT,EstimOpt);
    ok = OO.StepTolerance == 1e-9;
    detail = sprintf('OptimOpt.StepTolerance = %g',OO.StepTolerance);
catch ME
    ok = false; detail = ME.message;
end
report('A1','EstimOpt.StepTolerance reaches the optimizer',ok,false,detail);


%% A2 - the documented three-argument call
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    OO = quietOptim(OO);
    B_backup = []; R4 = CDM(IN,Res,EO,OO);
    B_backup = []; R3 = CDM(IN,EO,OO);
    ok = isequal(R3.bhat,R4.bhat) && isequal(R3.std,R4.std) && isempty(R3.stats);
    detail = sprintf('same estimates as the four-argument call %d, stats empty %d', ...
        isequal(R3.bhat,R4.bhat),isempty(R3.stats));
catch ME
    ok = false; detail = ME.message;
end
report('A2','CDM(INPUT,EstimOpt,OptimOpt) runs without earlier results',ok,false,detail);


%% A3 - NumGrad = 1 must not change the standard errors
% The Hessian retained from optimization differences the gradient it is given; with
% a numerical gradient the standard errors were off by tens of percent.
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = nbinrnd(2,2./(2+Lam)); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.NB = 1;
    B_backup = [];
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    Ra = CDM(IN,Res,EO,quietOptim(OO));
    B_backup = [];
    EstimOpt.NumGrad = 1;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    Rn = CDM(IN,Res,EO,quietOptim(OO));
    rel = max(abs(Rn.std-Ra.std)./Ra.std);
    ok = rel < 1e-3 && max(abs(Rn.bhat-Ra.bhat)) < 1e-4;
    detail = sprintf('max rel. difference of s.e. %.2g, HessEstFix used %d',rel,Rn.EstimOpt.HessEstFix);
catch ME
    ok = false; detail = ME.message;
end
report('A3','NumGrad = 1 gives the same standard errors',ok,false,detail);


%% A4 - ConstVarActive = 1 (fmincon) against the BActive route (fminunc)
% Both hold the parameters with BActive = 0 at their initial values.
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.BActive = [1 0];
    B_backup = [];
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    Res.POISS.b0 = [0.8;-0.5];
    Ru = CDM(IN,Res,EO,quietOptim(OO));
    B_backup = [];
    EstimOpt.ConstVarActive = 1;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    Res.POISS.b0 = [0.8;-0.5];
    Rc = CDM(IN,Res,EO,quietOptim(OO));
    ok = abs(Rc.bhat(2)+0.5) < 1e-8 && abs(Ru.bhat(2)+0.5) < 1e-12 && ...
        abs(Rc.bhat(1)-Ru.bhat(1)) < 1e-4 && abs(Rc.std(1)-Ru.std(1))/Ru.std(1) < 1e-2 && isnan(Rc.std(2));
    detail = sprintf('b = [%.5f %.5f] (fminunc route [%.5f %.5f]), s.e. %.5f (%.5f)', ...
        Rc.bhat(1),Rc.bhat(2),Ru.bhat(1),Ru.bhat(2),Rc.std(1),Ru.std(1));
catch ME
    ok = false; detail = ME.message;
end
report('A4','ConstVarActive = 1 agrees with the BActive route',ok,false,detail);


%% A5 - the footer keeps the Hessian diagnostics next to the descriptive statistics
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 1;
    EstimOpt.NamesA = {'Cons';'Travel cost'}; EstimOpt.TC_par_index = 2;
    B_backup = [];
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    R = CDM(IN,Res,EO,quietOptim(OO));
    labels = R.R_out(:,1);
    labels = labels(cellfun(@ischar,labels));
    want = {'Median SE(BHHH)/SE(H)','Min eigenvalue of H','Max abs. gradient', ...
        'Max Newton step (SE)','Parameters without SE','Descriptive statistics'};
    ok = all(ismember(want,labels));
    detail = sprintf('%d of %d footer labels present',sum(ismember(want,labels)),numel(want));
catch ME
    ok = false; detail = ME.message;
end
report('A5','descriptive statistics do not overwrite the diagnostics',ok,false,detail);


%% A6 - a sample size that does not match NP*NCT is refused with a clear error
ok = true; detail = '';
try
    id1 = ''; id2 = '';
    try
        cdm_test_clean(struct('Xa',Xa(1:10,:),'Y',ones(10,1)),struct('NP',n,'NCT',1,'Display',0));
    catch ME
        id1 = ME.identifier;
    end
    try
        cdm_test_clean(struct('Xa',Xa,'Y',ones(n,1)),struct('Display',0));
    catch ME
        id2 = ME.identifier;
    end
    ok = strcmp(id1,'CDM:SampleSize') && strcmp(id2,'CDM:SampleSize');
    detail = sprintf('wrong NP: %s, no NP/NCT: %s',id1,id2);
catch ME
    ok = false; detail = ME.message;
end
report('A6','sample size is checked against NP*NCT',ok,false,detail);


%% A7 - the constants-only model of NB-P is the constants-only NB2
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = nbinrnd(2,2./(2+Lam)); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.NB = 1; EstimOpt.NBtype = 3;
    B_backup = [];
    [~,Res3] = cdm_test_clean(INPUT,EstimOpt);
    EstimOpt.NBtype = 2;
    [~,Res2] = cdm_test_clean(INPUT,EstimOpt);
    ok = numel(Res3.CDM0.bhat) == 2 && abs(Res3.CDM0.LL-Res2.CDM0.LL) < 1e-8;
    detail = sprintf('%d parameters, LL0 %.6f (NB2 %.6f)',numel(Res3.CDM0.bhat),Res3.CDM0.LL,Res2.CDM0.LL);
catch ME
    ok = false; detail = ME.message;
end
report('A7','constants-only NB-P is estimated as NB2',ok,false,detail);


%% A8 - the Negative Binomial likelihood at the Poisson boundary
% For ln(alpha) far below zero the NB terms used to cancel into noise: off by tens of
% units at -30, exactly zero (a false optimum) below -37, NaN below -709.
ok = true; detail = '';
try
    Y = poissrnd(Lam);
    Ep = struct('NB',0,'Zinf',0,'Truncated',0,'Censored',0, ...
        'NVarA',2,'NVarNB',0,'NVarZinf',0,'RealMin',0);
    llP = -sum(LL_CDM(Y,Xa,zeros(n,0),zeros(n,0),Ep,beta));
    worst = 0; gmax = 0;
    for NBtype = [2 1 3]
        En = Ep; En.NB = 1; En.NBtype = NBtype; En.NVarNB = 1;
        for la = [-20 -30 -40 -100 -800]
            b = [beta;la];
            if NBtype == 3, b = [b;1.5]; end %#ok<AGROW>
            [f,g] = LL_CDM(Y,Xa,ones(n,1),zeros(n,0),En,b);
            worst = max(worst,abs(-sum(f)-llP));
            gmax = max(gmax,max(abs(sum(g(:,3:end),1))));
            if any(~isfinite(f)) || any(~isfinite(g(:))), worst = Inf; end
        end
    end
    ok = worst < 1e-3 && gmax == 0;
    detail = sprintf('max |LL - Poisson LL| = %.2g down to ln(alpha) = -800, dispersion gradient there %g',worst,gmax);
catch ME
    ok = false; detail = ME.message;
end
report('A8','NB likelihood stays at its Poisson limit near the boundary',ok,false,detail);


%% A9 - EstimOpt.Display = 0 keeps the optimizer quiet as well
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.SaveTxtOutput = 0;
    B_backup = [];
    txt = evalc('[IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt); R = CDM(IN,Res,EO,OO);');
    ok = isempty(strtrim(txt)) && all(isfinite(R.std));
    detail = sprintf('%d characters printed',numel(strtrim(txt)));
catch ME
    ok = false; detail = ME.message;
end
report('A9','Display = 0 prints nothing, optimizer included',ok,false,detail);


%% A10 - INPUT.Xzinf left over from an earlier model while Zinf = 0
% It is not part of the model: no parameters, no block in the output, and starting
% values of the right length are accepted.
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    INPUT.Xzinf = unifrnd(-1,1,n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 1; EstimOpt.Zinf = 0;
    B_backup = [];
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    Res.POISS.b0 = [0.9;-0.5];
    R = CDM(IN,Res,EO,quietOptim(OO));
    ok = numel(R.bhat) == 2 && R.EstimOpt.NVarZinf == 0 && isequal(R.b0_old,[0.9;-0.5]) && ~isfield(R,'DetailsZinf');
    detail = sprintf('%d parameters, NVarZinf %d, supplied starting values used %d', ...
        numel(R.bhat),R.EstimOpt.NVarZinf,isequal(R.b0_old,[0.9;-0.5]));
catch ME
    ok = false; detail = ME.message;
end
report('A10','INPUT.Xzinf is ignored when Zinf = 0',ok,false,detail);


%% A11 - option values outside their range are refused, and say which option
ok = true; detail = '';
try
    INb = struct('Xa',Xa,'MissingInd',zeros(n,1));
    badOpt = {'Truncated',3; 'Zinf',2; 'Censored',7.5};
    ids = cell(1,size(badOpt,1));
    for q = 1:size(badOpt,1)
        EOq = struct('NP',n,'NCT',1,'Display',0);
        EOq.(badOpt{q,1}) = badOpt{q,2};
        try
            runCDM(INb,max(poissrnd(Lam),1),EOq);
            ids{q} = 'accepted';
        catch ME
            ids{q} = ME.identifier;
        end
    end
    ok = all(strcmp(ids,'CDM:Options'));
    detail = sprintf('Truncated = 3: %s, Zinf = 2: %s, Censored = 7.5: %s',ids{:});
catch ME
    ok = false; detail = ME.message;
end
report('A11','invalid Truncated, Zinf and Censored are refused',ok,false,detail);


%% A12 - names given as string arrays
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = nbinrnd(2,2./(2+Lam)); INPUT.MissingInd = zeros(n,1);
    INPUT.Xnb = unifrnd(-1,1,n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 1; EstimOpt.NB = 1;
    EstimOpt.NamesA = ["Cons";"Travel cost"]; EstimOpt.NamesNB = "Zvar";
    B_backup = [];
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    R = CDM(IN,Res,EO,quietOptim(OO));
    labels = R.R_out(:,1);
    labels = labels(cellfun(@ischar,labels));
    want = {'Cons','Travel cost','Zvar'};
    ok = all(ismember(want,labels)) && R.EstimOpt.TC_par_index == 2;
    detail = sprintf('%d of 3 names in the table, travel cost found by name %d', ...
        sum(ismember(want,labels)),R.EstimOpt.TC_par_index == 2);
catch ME
    ok = false; detail = ME.message;
end
report('A12','names as string arrays',ok,false,detail);


%% A13 - observation-level weights that differ within a respondent
% Weights are kept per respondent; the first row's weight used to be taken silently.
ok = true; detail = '';
try
    INw = struct('Xa',Xa,'Y',poissrnd(Lam),'W',unifrnd(0.5,1.5,n,1));
    idW = '';
    try
        cdm_test_clean(INw,struct('NP',n/2,'NCT',2,'Display',0));
    catch ME
        idW = ME.identifier;
    end
    INw.W = repelem(unifrnd(0.5,1.5,n/2,1),2); % the same weight on both rows of a respondent
    INw2 = cdm_test_clean(INw,struct('NP',n/2,'NCT',2,'Display',0));
    ok = strcmp(idW,'CDM:Weights') && numel(INw2.W) == n/2;
    detail = sprintf('weights varying within respondents: %s; repeated weights kept per respondent %d', ...
        idW,numel(INw2.W) == n/2);
catch ME
    ok = false; detail = ME.message;
end
report('A13','weights that differ within a respondent are refused',ok,false,detail);


%% A14 - a collinearity warning that quotes a variable name with a percent sign
ok = true; detail = '';
try
    INc = struct('Xa',[Xa,Xa(:,2)+1e-3*randn(n,1)],'Y',poissrnd(Lam));
    EOc = struct('Display',1,'TC_par_index',2,'NamesA',{{'Cons';'100% cost';'Copy'}});
    txt = evalc('CDM_checkdesign(INc,EOc);');
    ok = contains(txt,'(100% cost)') && contains(txt,'inflation factor');
    detail = sprintf('%d characters of warnings, name printed intact %d',numel(txt),contains(txt,'(100% cost)'));
catch ME
    ok = false; detail = ME.message;
end
report('A14','warning text survives a % in a variable name',ok,false,detail);


%% A15 - a fit that stops away from the maximum is flagged
% From a poor starting point fminunc meets its relative gradient tolerance at once and
% reports success. Either the estimates reach the maximum, or CDM has to say so.
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0;
    B_backup = [];
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    warnState = warning('error','CDM:NotConverged');
    flaggedGood = false; flaggedBad = false; llBad = NaN;
    try
        Rgood = CDM(IN,Res,EO,quietOptim(OO));
    catch ME
        flaggedGood = strcmp(ME.identifier,'CDM:NotConverged');
        if ~flaggedGood, warning(warnState); rethrow(ME); end
    end
    B_backup = [];
    Res.POISS.b0 = [6;6];
    try
        Rbad = CDM(IN,Res,EO,quietOptim(OO));
        llBad = Rbad.LL;
    catch ME
        flaggedBad = strcmp(ME.identifier,'CDM:NotConverged');
        if ~flaggedBad, warning(warnState); rethrow(ME); end
    end
    warning(warnState);
    ok = ~flaggedGood && (flaggedBad || abs(llBad-Rgood.LL) < 1e-3);
    detail = sprintf('default start flagged %d; start [6 6]: flagged %d, LL %.4g (maximum %.4f)',flaggedGood,flaggedBad,llBad,Rgood.LL);
catch ME
    ok = false; detail = ME.message;
end
report('A15','stopping away from the maximum raises CDM:NotConverged',ok,false,detail);


%% A16 - starting values supplied for the model come before the global backup
% As in the DCE models. The backup used to win, so the leftover of an earlier model
% with as many parameters replaced the values the user asked for.
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    Res.POISS.b0 = [0.9;-0.5];
    B_backup = [0.2;0.1];
    Rs = CDM(IN,Res,EO,quietOptim(OO));
    Res = rmfield(Res,'POISS');
    B_backup = [0.2;0.1];
    Rb = CDM(IN,Res,EO,quietOptim(OO)); % nothing supplied: the backup is the start
    B_backup = [];
    ok = isequal(Rs.b0_old,[0.9;-0.5]) && isequal(Rb.b0_old,[0.2;0.1]);
    detail = sprintf('start %s with supplied values, %s without',mat2str(Rs.b0_old',2),mat2str(Rb.b0_old',2));
catch ME
    ok = false; detail = ME.message; B_backup = [];
end
report('A16','supplied starting values come before B_backup',ok,false,detail);


%% A17 - a backup at which the likelihood is not finite is not used
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    B_backup = [];
    Rclean = CDM(IN,Res,EO,quietOptim(OO));
    B_backup = [800;800]; % exp() overflows there
    Rstale = CDM(IN,Res,EO,quietOptim(OO));
    B_backup = [];
    ok = isequal(Rstale.bhat,Rclean.bhat) && isequal(Rstale.b0_old,Rclean.b0_old);
    detail = sprintf('same start and estimates as without the backup: %d',ok);
catch ME
    ok = false; detail = ME.message; B_backup = [];
end
report('A17','a backup with a non-finite likelihood is dropped',ok,false,detail);


%% A18 - the objective handed to the optimizer is never NaN or Inf
% A trial point where exp() overflows is reported as far worse than any admissible
% point, with a zero gradient, so that the line search shortens its step.
ok = true; detail = '';
try
    Y = poissrnd(Lam);
    E = struct('NB',0,'Zinf',0,'Truncated',0,'Censored',0,'NVarA',2,'NVarNB',0, ...
        'NVarZinf',0,'RealMin',0,'NumGrad',0,'BActive',[1 1]);
    OOp = struct('GradObj','on','Hessian','off','FinDiffType','forward');
    [fGood,gGood] = LL_CDM_MATlike(Y,Xa,zeros(n,0),zeros(n,0),ones(n,1),E,OOp,beta);
    [fBad,gBad] = LL_CDM_MATlike(Y,Xa,zeros(n,0),zeros(n,0),ones(n,1),E,OOp,[800;800]);
    ok = isfinite(fGood) && any(gGood ~= 0) && isfinite(fBad) && all(gBad == 0) && fBad > 1e6*abs(fGood);
    detail = sprintf('objective %.4g at an admissible point, %.4g where exp() overflows',fGood,fBad);
catch ME
    ok = false; detail = ME.message;
end
report('A18','no NaN or Inf reaches the optimizer',ok,false,detail);


%% A19 - a start at which the log-likelihood is finite but its gradient is not
% The optimizer was handed a zero gradient there and stopped at once: exit flag 1, a
% log-likelihood of -1e10 per observation. Supplied values are refused, a backup dropped.
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = max(nbinrnd(2,2./(2+Lam)),1); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.NB = 1; EstimOpt.Truncated = 1;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    B_backup = []; Rclean = CDM(IN,Res,EO,quietOptim(OO));
    bBad = [20;0;30]; % lambda and alpha far too large
    B_backup = bBad; Rstale = CDM(IN,Res,EO,quietOptim(OO)); B_backup = [];
    Res.NB.b0 = bBad; idS = 'accepted';
    try
        CDM(IN,Res,EO,quietOptim(OO));
    catch ME
        idS = ME.identifier;
    end
    ok = strcmp(idS,'CDM:StartingValues') && isequal(Rstale.bhat,Rclean.bhat);
    detail = sprintf('supplied: %s, as a backup: same estimates as a clean start %d',idS,isequal(Rstale.bhat,Rclean.bhat));
catch ME
    ok = false; detail = ME.message; B_backup = [];
end
report('A19','a start with a non-finite gradient is not used',ok,false,detail);


%% A20 - trial points that overflow, censored Negative Binomial, very poor start
% betainc stops on the NaN of lambda/(theta+lambda); and the value that replaces the
% log-likelihood of such a point must never look like an improvement on the start.
ok = true; detail = '';
try
    Y = min(poissrnd(Lam),6);
    E = struct('NB',1,'NBtype',2,'Zinf',0,'Truncated',0,'Censored',6,'NVarA',2,'NVarNB',1, ...
        'NVarZinf',0,'RealMin',0,'NumGrad',0,'BActive',[1 1 1]);
    OOp = struct('GradObj','on','Hessian','off','FinDiffType','forward');
    [fBad,gBad] = LL_CDM_MATlike(Y,Xa,ones(n,1),zeros(n,0),ones(n,1),E,OOp,[800;800;0]);
    fWorse = LL_CDM_MATlike(Y,Xa,ones(n,1),zeros(n,0),ones(n,1),E,OOp,[800;800;0],1e60);
    ok = isfinite(fBad) && all(gBad == 0) && fWorse == 1e60;
    detail = sprintf('objective %.4g, %.4g with a start of that order',fBad,fWorse);
catch ME
    ok = false; detail = ME.message;
end
report('A20','censored NB: an overflowing trial point is survived',ok,false,detail);


%% A21 - a log-likelihood below that of the constants-only model is flagged
% From ln(alpha) = -25 the NB2 stays at the Poisson boundary, where the gradient for
% ln(alpha) is zero; the Hessian is singular there, so the Newton step cannot tell.
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = nbinrnd(1,1./(1+Lam)); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.NB = 1;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    warnState = warning; warning('off','hessianInverse:IllConditioned'); warning('off','CDM:NotConverged');
    lastwarn(''); B_backup = [];
    R = CDM(IN,Res,EO,quietOptim(OO)); [~,idGood] = lastwarn;
    Res.NB.b0 = [1;-0.6;-25]; lastwarn('');
    Rb = CDM(IN,Res,EO,quietOptim(OO)); [~,idBad] = lastwarn;
    warning(warnState);
    ok = isempty(idGood) && (strcmp(idBad,'CDM:NotConverged') || abs(Rb.LL-R.LL) < 1e-3);
    detail = sprintf('LL %.2f from ln(alpha) = -25 (constants only %.2f, maximum %.2f): %s',Rb.LL,Rb.stats(2),R.LL,idBad);
catch ME
    ok = false; detail = ME.message;
end
report('A21','a fit below the constants-only model is flagged',ok,false,detail);


%% A22 - option values: Inf, integer classes, empty
ok = true; detail = '';
try
    INb = struct('Xa',Xa,'MissingInd',zeros(n,1)); Y = poissrnd(Lam); idInf = 'accepted';
    try
        runCDM(INb,Y,struct('NP',n,'NCT',1,'Display',0,'Censored',Inf));
    catch ME
        idInf = ME.identifier;
    end
    B_backup = [];
    INb.Y = Y;
    [IN,Res,EO,OO] = cdm_test_clean(INb,struct('NP',n,'NCT',1,'Display',0,'Censored',6));
    R1 = CDM(IN,Res,EO,quietOptim(OO));
    [IN,Res,EO,OO] = cdm_test_clean(INb,struct('NP',n,'NCT',1,'Display',0,'Censored',int32(6),'NB',[],'Zinf',[]));
    R2 = CDM(IN,Res,EO,quietOptim(OO));
    ok = strcmp(idInf,'CDM:Options') && isequal(R1.bhat,R2.bhat) && isequal(R1.std,R2.std);
    detail = sprintf('Censored = Inf: %s; int32(6) with NB = [] and Zinf = []: same results %d',idInf,isequal(R1.bhat,R2.bhat));
catch ME
    ok = false; detail = ME.message;
end
report('A22','Censored = Inf, int32 and empty options',ok,false,detail);


%% A23 - names in a cell array of strings
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 1; EstimOpt.NamesA = {"Cons";"Travel cost"};
    B_backup = [];
    [~,IN,Res,EO,OO] = evalc('cdm_test_clean(INPUT,EstimOpt)');
    [~,R] = evalc('CDM(IN,Res,EO,quietOptim(OO))');
    ok = iscellstr(R.EstimOpt.NamesA) && R.EstimOpt.TC_par_index == 2 && any(strcmp(R.R_out(:,1),'Travel cost')); %#ok<ISCLSTR>
    detail = sprintf('travel cost found by name %d',R.EstimOpt.TC_par_index == 2);
catch ME
    ok = false; detail = ME.message;
end
report('A23','names in a cell array of strings',ok,false,detail);


%% A24 - weights on rows that are removed as missing
% NaN or 0 on those rows says nothing about the respondent's weight
ok = true; detail = '';
try
    nResp = n/3; wResp = unifrnd(0.5,1.5,nResp,1); wRep = repelem(wResp,3,1);
    miss = zeros(n,1); miss(1:7:n) = 1; miss(4:6) = 1; % first rows as well, and one whole respondent
    INw = struct('Xa',Xa,'Y',poissrnd(Lam),'W',wRep,'MissingInd',miss);
    EO3 = struct('NP',nResp,'NCT',3,'Display',0);
    [~,INref] = evalc('cdm_test_clean(INw,EO3)');
    same = false(1,2); vals = [NaN 0];
    for q = 1:2
        INw.W = wRep; INw.W(miss == 1) = vals(q);
        [~,INq] = evalc('cdm_test_clean(INw,EO3)');
        same(q) = isequal(INq.W,INref.W);
    end
    INw.W = wResp; INw.W(9) = NaN; idN = 'accepted';
    try
        evalc('cdm_test_clean(INw,EO3)');
    catch ME
        idN = ME.identifier;
    end
    ok = all(same) && strcmp(idN,'CDM:Weights');
    detail = sprintf('NaN on missing rows %d, 0 on missing rows %d, a respondent without a weight: %s',same(1),same(2),idN);
catch ME
    ok = false; detail = ME.message;
end
report('A24','weights on missing rows are not looked at',ok,false,detail);


%% A25 - consumer surplus of a travel cost coefficient that is held fixed
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.TC_par_index = 2; EstimOpt.BActive = [1 0];
    B_backup = [];
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    Res.POISS.b0 = [1;-0.5];
    R = CDM(IN,Res,EO,quietOptim(OO));
    ok = R.DetailsCS(1) == 2 && all(isnan(R.DetailsCS([3 4])));
    detail = sprintf('CS %g, s.e. %g, p-value %g',R.DetailsCS([1 3 4]));
catch ME
    ok = false; detail = ME.message;
end
report('A25','no s.e. for the surplus of a fixed coefficient',ok,false,detail);


%% A26 - three arguments that are not (INPUT,EstimOpt,OptimOpt)
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0;
    [IN,Res,EO] = cdm_test_clean(INPUT,EstimOpt);
    id3 = 'accepted';
    try
        CDM(IN,Res,EO); % the optimizer options are missing
    catch ME
        id3 = ME.identifier;
    end
    ok = strcmp(id3,'CDM:Arguments');
    detail = id3;
catch ME
    ok = false; detail = ME.message;
end
report('A26','a call without the optimizer options says so',ok,false,detail);


%% A27 - a censored cell in the upper tail at the Poisson boundary
% betainc switches to an approximation when the sum of its parameters exceeds 1e7: with
% theta between 1e7 and exp(17) the log-probability of 60 or more trips at a mean of 10 was
% off by 2.9, that of 365 or more at a mean of 31 by 49, with a zero gradient.
ok = true; detail = '';
try
    worstV = 0; worstG = 0;
    for cell27 = {[60 10],[365 31]}
        C27 = cell27{1}(1); X27 = [1,log(cell27{1}(2));1,0]; Y27 = [C27;1]; b27 = [0;1]; % the first row is the cell
        for Truncated = [0 1 2]
            Ep = struct('NB',0,'Zinf',0,'Truncated',Truncated,'Censored',C27, ...
                'NVarA',2,'NVarNB',0,'NVarZinf',0,'RealMin',0);
            [fP,gP] = LL_CDM(Y27,X27,zeros(2,0),zeros(2,0),Ep,b27);
            for NBtype = [2 1 3]
                En = Ep; En.NB = 1; En.NBtype = NBtype; En.NVarNB = 1;
                for la = [-15.5 -16.2 -16.8 -18 -40]
                    b = [b27;la]; if NBtype == 3, b = [b;1.5]; end %#ok<AGROW>
                    [f,g] = LL_CDM(Y27,X27,ones(2,1),zeros(2,0),En,b);
                    worstV = max(worstV,abs(f(1)-fP(1))); worstG = max(worstG,max(abs(g(1,1:2)-gP(1,:))));
                end
            end
        end
    end
    ok = worstV < 0.05 && worstG < 0.05;
    detail = sprintf('largest distance from the Poisson: log-probability %.2g, gradient %.2g',worstV,worstG);
catch ME
    ok = false; detail = ME.message;
end
report('A27','censored cell of the NB at the Poisson boundary',ok,false,detail);


%% A28 - standard errors of a Negative Binomial model without overdispersion
% There the likelihood hardly responds to ln(alpha). Terms of the order theta*log(theta)
% left rounding errors in the derivatives, and the finite differences behind the Hessian
% multiplied them by 1e8: standard errors of beta were off by up to 90 percent. The model is
% the Poisson at such estimates, so the standard errors of the Poisson have to come out.
ok = true; detail = '';
streamState = rng;
rng(101,'twister')
try
    worst = 0; nBound = 0; nFlat = 0;
    for rep = 1:30
        clear INPUT
        m = 300+100*mod(rep,6);
        INPUT.Xa = [ones(m,1),2*rand(m,1)-1,randn(m,1)*0.5];
        INPUT.Y = poissrnd(exp(INPUT.Xa*[1;-0.6;0.3])); INPUT.MissingInd = zeros(m,1);
        for run28 = 1:1+2*(rep <= 6) % NB1 from the default start; NB2 and NB1 from the boundary
            EstimOpt = struct('NP',m,'NCT',1,'Display',0,'NB',1,'NBtype',1+(run28 == 2));
            B_backup = [];
            [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
            if run28 > 1, Res.NB.b0 = [1;-0.6;0.3;-20]; Res.NB1.b0 = Res.NB.b0; end
            w0 = warning('off','all');
            R = CDM(IN,Res,EO,quietOptim(OO));
            warning(w0);
            if R.bhat(4) > -9, continue, end % some overdispersion in this sample
            lamHat = exp(IN.Xa*R.bhat(1:3));
            s = sqrt(diag(inv(IN.Xa'*(IN.Xa.*lamHat))));
            worst = max(worst,max(abs(R.std(1:3)./s-1)));
            nBound = nBound + (run28 == 1);
            nFlat = nFlat + (run28 > 1 && isnan(R.std(4)));
        end
    end
    ok = worst < 1e-3 && nBound > 10 && nFlat == 12;
    detail = sprintf('s.e. of beta within %.2g of the Poisson ones in %d + 12 models, ln(alpha) held at the boundary without s.e. in %d of 12',worst,nBound,nFlat);
catch ME
    ok = false; detail = ME.message;
end
rng(streamState)
report('A28','standard errors without overdispersion',ok,false,detail);


%% A33 - the travel cost column is not guessed from names that do not fit the columns
% One name forgotten: the names are replaced by numbers, and the surplus was read from the
% column that follows the travel cost.
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = [Xa(:,1),randn(n,1)*0.3,Xa(:,2)]; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.NamesA = {'Cons';'Travel cost'};
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    B_backup = []; R = CDM(IN,Res,EO,quietOptim(OO));
    EO.NamesA = {'Cons';'Income';'Travel cost'};
    B_backup = []; Rfull = CDM(IN,Res,EO,quietOptim(OO));
    ok = R.EstimOpt.TC_par_index == 0 && ~isfield(R,'DetailsCS') && Rfull.EstimOpt.TC_par_index == 3;
    detail = sprintf('two names for three columns: column %d; three names: column %d',R.EstimOpt.TC_par_index,Rfull.EstimOpt.TC_par_index);
catch ME
    ok = false; detail = ME.message;
end
report('A33','travel cost not guessed from names that do not fit',ok,false,detail);


%% A34 - BActive with starting values of the wrong length
% They are dropped, and the parameter is held at another value than the one supplied
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.BActive = [1 0];
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    ids = cell(1,2); held = zeros(1,2); starts = {[1;-0.5;0],[1;-0.5]};
    w0 = warning('off','CDM:StartingValues');
    for q = 1:2
        B_backup = []; lastwarn(''); Res.POISS.b0 = starts{q};
        R = CDM(IN,Res,EO,quietOptim(OO)); [~,ids{q}] = lastwarn; held(q) = R.bhat(2);
    end
    warning(w0);
    ok = strcmp(ids{1},'CDM:StartingValues') && isempty(ids{2}) && held(2) == -0.5;
    detail = sprintf('three values for two parameters: held at %.3f, %s; two values: held at %.3f',held(1),ids{1},held(2));
catch ME
    ok = false; detail = ME.message;
end
report('A34','a held parameter whose starting value is dropped',ok,false,detail);


%% A35 - ApproxHess = 0, an analytical Hessian for trust-region
% There is none for count models: the optimizer got BHHH, and its standard errors were
% printed as "user-supplied, analytical". On overdispersed counts they are half of the others.
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = nbinrnd(1,1./(1+Lam)); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    w0 = warning('off','hessianDiagnostics:InformationMatrixEquality');
    B_backup = []; Rq = CDM(IN,Res,EO,quietOptim(OO));
    OOt = quietOptim(OO); OOt.Algorithm = 'trust-region'; OOt.Hessian = 'user-supplied';
    EO.Display = 1; EO.ApproxHess = 0; B_backup = [];
    [txt,Rt] = evalc('CDM(IN,Res,EO,OOt)');
    warning(w0);
    row = Rt.R_out{find(strcmp(Rt.R_out(:,1),'Hessian'),1),2};
    rel = max(abs(Rt.std./Rq.std-1));
    ok = rel < 1e-3 && contains(row,'user-supplied, BHHH') && ~contains(row,'analytically') && contains(txt,'Analytical Hessian not available');
    detail = sprintf('s.e. within %.1g of the default ones, labelled "%s"',rel,row);
catch ME
    ok = false; detail = ME.message;
end
report('A35','ApproxHess = 0 is not labelled analytical',ok,false,detail);


%% A36 - DataCleanCDM called again on a panel that it has cleaned
% For the next model family, as README.md prescribes. With some observations of a respondent
% missing it stopped with CDM:SampleSize.
ok = true; detail = '';
try
    nResp = n/4; miss = zeros(n,1); miss(1:9:n) = 1; miss(5:8) = 1; % one respondent without any observation
    IN0 = struct('Xa',Xa,'Y',nbinrnd(2,2./(2+Lam)),'W',unifrnd(0.5,1.5,nResp,1),'MissingInd',miss);
    EO0 = struct('NP',nResp,'NCT',4,'Display',0);
    [~,IN1,~,EO1] = evalc('cdm_test_clean(IN0,EO0)'); % Poisson first
    EO1.NB = 1; EO0.NB = 1;
    [~,IN2,Res2,EO2,OO2] = evalc('cdm_test_clean(IN1,EO1)'); % the same data for an NB model
    [~,INr,Resr,EOr,OOr] = evalc('cdm_test_clean(IN0,EO0)'); % ... from the raw data
    B_backup = []; Ra = CDM(IN2,Res2,EO2,quietOptim(OO2));
    B_backup = []; Rb = CDM(INr,Resr,EOr,quietOptim(OOr));
    EOw = EO2; EOw.NP = nResp; idS = 'accepted'; % a wrong number of respondents is still refused
    try, evalc('cdm_test_clean(IN2,EOw)'); catch ME, idS = ME.identifier; end
    ok = isequal(EO2.NCTMiss,EOr.NCTMiss) && EO2.NP == nResp-1 && isequal(Ra.bhat,Rb.bhat) && isequal(Ra.std,Rb.std) && ...
        isequaln(Ra.stats,Rb.stats) && strcmp(idS,'CDM:SampleSize');
    detail = sprintf('second call: LL %.4f, on the raw data %.4f; wrong NP: %s',Ra.LL,Rb.LL,idS);
catch ME
    ok = false; detail = ME.message;
end
report('A36','DataCleanCDM on a panel it has cleaned',ok,false,detail);


%% A32 - the same with right-censored counts
% The probability of the censored cell came from betainc, whose small errors at a large theta
% filled the row of ln(alpha) in the Hessian: standard errors of beta off by up to 90 percent in
% every second sample, without a warning. They have to be those of the censored Poisson model.
ok = true; detail = '';
streamState = rng;
try
    worst = 0; nBound = 0; m = 1000;
    for rep = 1:8
        rng(95000+rep,'twister')
        clear INPUT
        INPUT.Xa = [ones(m,1),4+36*rand(m,1),randn(m,1)];
        Yp = poissrnd(exp(INPUT.Xa*[1.6;-0.045;0.25]));
        for run32 = 1:3 % NB2, NB1, NB2 for an on-site sample
            INPUT.Y = Yp+(run32 == 3);
            EstimOpt = struct('NP',m,'NCT',1,'Display',0,'Censored',4,'Truncated',2*(run32 == 3),'NBtype',2-(run32 == 2));
            B_backup = [];
            [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
            Rp = CDM(IN,Res,EO,quietOptim(OO));
            EstimOpt.NB = 1; w0 = warning('off','all'); B_backup = [];
            [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
            R = CDM(IN,Res,EO,quietOptim(OO));
            warning(w0);
            if R.LL-Rp.LL > 1e-3, continue, end % some overdispersion in this sample
            worst = max(worst,max(abs(R.std(1:3)./Rp.std(1:3)-1))); nBound = nBound+1;
        end
    end
    % the probability itself, next to the theta at which the sum takes over from betainc: two,
    % one and no censored observations
    worstP = 0;
    for lnTheta = [8 9.2 9.22 12 15]
        for tr = [0 1 2]
            E = struct('NB',1,'NBtype',2,'Zinf',0,'Truncated',tr,'Censored',4,'NVarA',2,'NVarNB',1,'NVarZinf',0,'RealMin',0);
            X32 = [1 0;1 -3;1 1]; lam = exp(X32*[0.5;1]); th = exp(lnTheta);
            pk = zeros(3,4); % products instead of gamma functions, exact for a large theta
            for k32 = 0:3
                pk(:,k32+1) = exp(sum(log1p((0:k32-1)/th))-gammaln(k32+1)+k32*log(lam)-(k32+th)*log1p(lam/th));
            end
            switch tr
                case 0, pC = 1-sum(pk,2);
                case 1, pC = (1-sum(pk,2))./(1-pk(:,1));
                case 2, pC = 1-pk*(0:3)'./lam;
            end
            for rows = {1:3,2:3,3}
                r = rows{1}'; y = 4*ones(numel(r),1); y(end+1) = 1; x = [X32(r,:);1 0]; %#ok<AGROW>
                f = LL_CDM(y,x,ones(numel(y),1),zeros(numel(y),0),E,[0.5;1;-lnTheta]);
                worstP = max(worstP,max(abs(exp(-f(1:end-1))./pC(r)-1)));
            end
            f = LL_CDM([1;2],[1 0;1 1],ones(2,1),zeros(2,0),E,[0.5;1;-lnTheta]); ok = ok && all(isfinite(f));
        end
    end
    ok = ok && worst < 1e-3 && nBound >= 8 && worstP < 1e-6;
    detail = sprintf('s.e. of beta within %.2g of the censored Poisson ones in %d models, probability within %.1g',worst,nBound,worstP);
catch ME
    ok = false; detail = ME.message;
end
rng(streamState)
report('A32','standard errors without overdispersion, censored',ok,false,detail);


%% A29 - ConstVarActive = 1: standard errors from a numerical Hessian
% With more than one free parameter the approximation that fmincon returns is not good enough
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = [Xa,randn(n,1)*0.5]; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; EstimOpt.BActive = [1 0 1];
    s = zeros(3,2);
    for con = [0 1]
        EstimOpt.ConstVarActive = con; B_backup = [];
        [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
        Res.POISS.b0 = [0.8;-0.5;0.1];
        R = CDM(IN,Res,EO,quietOptim(OO));
        s(:,con+1) = R.std;
    end
    ok = all(abs(s([1 3],2)./s([1 3],1)-1) < 1e-4) && all(isnan(s(2,:)));
    detail = sprintf('s.e. [%.6f %.6f], BActive route [%.6f %.6f]',s([1 3],2),s([1 3],1));
catch ME
    ok = false; detail = ME.message;
end
report('A29','standard errors of the constrained route',ok,false,detail);


%% A30 - the constants-only model keeps the warnings about its Hessian to itself
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = nbinrnd(1,1./(1+Lam)); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0; % a Poisson model of overdispersed counts
    w0 = warning('on','all'); wBefore = warning; B_backup = [];
    txt = evalc('[IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);');
    same = isequal(wBefore,warning);
    warning(w0);
    ok = isempty(strtrim(txt)) && same;
    detail = sprintf('%d characters printed, warning states as before %d',numel(strtrim(txt)),same);
catch ME
    ok = false; detail = ME.message;
end
report('A30','DataCleanCDM is quiet about the constants-only model',ok,false,detail);


%% A31 - a wrong number of names is reported as such
ok = true; detail = '';
try
    clear INPUT EstimOpt
    INPUT.Xa = [Xa,randn(n,1)*0.5]; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 1; EstimOpt.NamesA = {'Cons';'Travel cost'};
    B_backup = [];
    txt = evalc('[IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt); CDM(IN,Res,EO,quietOptim(OO));');
    ok = contains(txt,'2 name(s) for 3 column(s)') && ~contains(txt,'unspecified');
    detail = sprintf('both counts in the message %d',contains(txt,'2 name(s) for 3 column(s)'));
catch ME
    ok = false; detail = ME.message;
end
report('A31','too few names for the columns of Xa',ok,false,detail);


%% A37 - one respondent whom a right-censored on-site model finds nearly impossible
% With P(Y >= C) between 1e-8 and 1e-4 the rounding errors of the sums over k < C, divided by it,
% went into the Hessian: the standard errors of all parameters were off by up to 50 percent.
% Reference: the numerical Hessian of the log-likelihood (HessEstFix = 3).
ok = true; detail = '';
streamState = rng;
try
    worst = 0; m = 1000;
    for rep = 1:6
        rng(3000+rep,'twister')
        clear INPUT
        INPUT.Xa = [ones(m,1),4+30*rand(m,1),randn(m,1)]; INPUT.Xa(1,:) = [1,30+6*rep,0];
        p = 1./(1+0.1*exp(INPUT.Xa*[1.5;-0.05;0.2])); % NB2, alpha = 0.1: an on-site count less one is NB with theta+1
        INPUT.Y = min(1+nbinrnd(11,p),12); INPUT.Y(1) = 12;
        EstimOpt = struct('NP',m,'NCT',1,'Display',0,'NB',1,'Truncated',2,'Censored',12);
        s = zeros(4,2);
        for q = 1:2
            EstimOpt.HessEstFix = 3*(q-1); B_backup = [];
            [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
            R = CDM(IN,Res,EO,quietOptim(OO)); s(:,q) = R.std;
        end
        worst = max([worst;abs(s(:,1)./s(:,2)-1)]);
    end
    ok = worst < 1e-3;
    detail = sprintf('s.e. within %.2g of those from the numerical Hessian',worst);
catch ME
    ok = false; detail = ME.message;
end
rng(streamState)
report('A37','an improbable respondent in a censored on-site sample',ok,false,detail);


%% A38 - standard errors between overdispersion and the Poisson boundary
% ln(alpha) of -5 to -9: the curvature with respect to it is of the order 1e-3 and less, which
% was the size of the noise. The three samples had the standard errors of beta off by 9 to 25 percent.
ok = true; detail = '';
streamState = rng;
try
    cases = {4015,0.002,2,4,1; 4005,0.01,0,4,2; 4012,0,1,8,1}; % seed, alpha, truncation, censoring, NB type
    rel = NaN(1,3);
    for q = 1:3
        [seed,a,tr,C,type] = cases{q,:};
        rng(seed,'twister'); m = 1000;
        clear INPUT
        INPUT.Xa = [ones(m,1),4+36*rand(m,1),randn(m,1)]; lam = exp(INPUT.Xa*[1.6;-0.045;0.25]);
        if a == 0, y = poissrnd(lam); else, y = nbinrnd(1/a,1./(1+a*lam)); end
        if tr == 2, y = y+1; elseif tr == 1, INPUT.Xa = INPUT.Xa(y > 0,:); y = y(y > 0); end
        INPUT.Y = y; m = numel(y);
        EstimOpt = struct('NP',m,'NCT',1,'Display',0,'NB',1,'NBtype',type,'Truncated',tr,'Censored',C);
        w0 = warning('off','all'); B_backup = [];
        [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
        R = CDM(IN,Res,EO,quietOptim(OO));
        warning(w0);
        H = zeros(4); % central differences of the gradient, with a step that is large enough
        for j = 1:4
            e = double((1:4)' == j); h = 1e-4; if j == 2, h = 1e-5; end
            [~,gp] = LL_CDM(R.INPUT.Y,R.INPUT.Xa,R.INPUT.Xnb,R.INPUT.Xzinf,R.EstimOpt,R.bhat+h*e);
            [~,gm] = LL_CDM(R.INPUT.Y,R.INPUT.Xa,R.INPUT.Xnb,R.INPUT.Xzinf,R.EstimOpt,R.bhat-h*e);
            H(:,j) = sum(gp-gm,1)'/(2*h);
        end
        s = sqrt(diag(inv((H+H')/2)));
        rel(q) = max(abs(R.std(1:3)./s(1:3)-1));
    end
    ok = all(rel < 2e-3);
    detail = sprintf('s.e. of beta within %.1g, %.1g and %.1g',rel);
catch ME
    ok = false; detail = ME.message;
end
rng(streamState)
report('A38','standard errors close to the Poisson boundary',ok,false,detail);


%% A39 - the default of HessEstFix
% The observed Hessian, calculated at the estimates: 5, from the analytical gradient, or 3, from
% the log-likelihood, with NumGrad = 1. A value given by the user is kept.
ok = true; detail = '';
try
    INb = struct('Xa',Xa,'Y',poissrnd(Lam),'MissingInd',zeros(n,1));
    given = {{},{'NumGrad',1},{'HessEstFix',0},{'HessEstFix',1},{'HessEstFix',2},{'HessEstFix',3},{'HessEstFix',5},{'HessEstFix',5,'NumGrad',1},{'HessEstFix',7}};
    want = [5 5; 3 3; 0 0; 1 1; 2 2; 3 3; 5 5; 5 3; 5 5]; got = NaN(size(want)); row = cell(size(want,1),1); w0 = warning('off','hessianDiagnostics:InformationMatrixEquality');
    for q = 1:numel(given)
        [~,IN,Res,EO,OO] = evalc('cdm_test_clean(INb,struct(''NP'',n,''NCT'',1,''Display'',1,given{q}{:}))');
        B_backup = []; [~,R] = evalc('CDM(IN,Res,EO,quietOptim(OO))');
        got(q,:) = [EO.HessEstFix,R.EstimOpt.HessEstFix]; row{q} = R.R_out{find(strcmp(R.R_out(:,1),'Hessian'),1),2};
    end
    warning(w0);
    ok = isequal(got,want) && contains(row{1},'central differences of the analytical gradient') && contains(row{2},'numerically') && ...
        contains(row{3},'retained from optimization') && contains(row{4},'BHHH');
    detail = sprintf('after DataCleanCDM %s, used %s, default "%s"',mat2str(got(:,1)'),mat2str(got(:,2)'),row{1});
catch ME
    ok = false; detail = ME.message;
end
report('A39','default Hessian for the standard errors',ok,false,detail);


%% A40 - the default standard errors do not depend on the optimizer
% trust-region with the user-supplied Hessian and L-BFGS keep no observed Hessian: BHHH, whose
% standard errors are half of the others for overdispersed counts, and none at all
ok = true; detail = '';
try
    INb = struct('Xa',Xa,'Y',nbinrnd(1,1./(1+Lam)),'MissingInd',zeros(n,1)); w0 = warning('off','hessianDiagnostics:InformationMatrixEquality');
    [IN,Res,EO,OO] = cdm_test_clean(INb,struct('NP',n,'NCT',1,'Display',0));
    OO = quietOptim(OO); rel = zeros(1,5);
    for q = 1:5 % the default; trust-region; L-BFGS, also with HessEstFix = 0; trust-region with the Hessian of the optimizer
        OOq = OO; if q == 2 || q == 5, OOq.Algorithm = 'trust-region'; OOq.Hessian = 'user-supplied'; elseif q > 2, OOq.HessianApproximation = 'lbfgs'; end
        EOq = EO; if q > 3, EOq.HessEstFix = 0; end
        B_backup = []; R = CDM(IN,Res,EOq,OOq);
        rel(q) = max(abs(R.std./sqrt(diag(inv(Xa'*(Xa.*exp(Xa*R.bhat)))))-1)); % the Hessian of the Poisson model
    end
    warning(w0);
    ok = all(rel(1:4) < 1e-6) && rel(5) > 0.2;
    detail = sprintf('distance from the analytical Hessian: default %.1g, trust-region %.1g, L-BFGS %.1g, %.1g; trust-region with HessEstFix = 0 (BHHH) %.2f',rel);
catch ME
    ok = false; detail = ME.message;
end
report('A40','default standard errors for every algorithm',ok,false,detail);


%% A41 - BHHH with weights
% A respondent with the weight 3 is three respondents: the same standard errors as with repeated
% rows (weights are rescaled to unit mean, hence the factor). The weights used to be squared.
ok = true; detail = '';
try
    wt = randi(3,n,1); INb = struct('Xa',Xa,'Y',nbinrnd(2,2./(2+Lam)),'W',wt); rep = repelem((1:n)',wt); INr = struct('Xa',Xa(rep,:),'Y',INb.Y(rep));
    fac = sqrt(numel(rep)/n); fix41 = {{'HessEstFix',1},{'HessEstFix',2},{}}; rel = zeros(1,3); squared = zeros(1,3);
    for q = 1:3
        [~,IN,Res,EO,OO] = evalc('cdm_test_clean(INb,struct(''NP'',n,''NCT'',1,''Display'',0,''NB'',1,fix41{q}{:}))'); OO = quietOptim(OO); OO.OptimalityTolerance = 1e-8; OO.StepTolerance = 1e-12;
        B_backup = []; Rw = CDM(IN,Res,EO,OO);
        [IN,Res,EO] = cdm_test_clean(INr,struct('NP',numel(rep),'NCT',1,'Display',0,'NB',1,fix41{q}{:}));
        B_backup = []; Rr = CDM(IN,Res,EO,OO);
        rel(q) = max(abs(Rw.std./(fac*Rr.std)-1));
        [~,sc] = LL_CDM(Rw.INPUT.Y,Rw.INPUT.Xa,Rw.INPUT.Xnb,Rw.INPUT.Xzinf,Rw.EstimOpt,Rw.bhat); sc = sc.*Rw.INPUT.W;
        squared(q) = max(abs(sqrt(diag(inv(sc'*sc)))./Rw.std-1));
    end
    % the Hessian supplied to the optimizer has the weights squared: not used for standard errors, also with HessEstFix = 0
    [~,IN,Res,EO,OO] = evalc('cdm_test_clean(INb,struct(''NP'',n,''NCT'',1,''Display'',0,''NB'',1,''HessEstFix'',0))'); OO = quietOptim(OO); OO.OptimalityTolerance = 1e-8; OO.StepTolerance = 1e-12;
    OO.Algorithm = 'trust-region'; OO.Hessian = 'user-supplied'; B_backup = []; Rt = CDM(IN,Res,EO,OO); relT = max(abs(Rt.std./Rw.std-1));
    ok = all(rel < 1e-4) && all(squared(1:2) > 0.02) && Rt.EstimOpt.HessEstFix == 5 && relT < 1e-3;
    detail = sprintf('distance from the model of the repeated rows: HessEstFix 1, 2 %.1g, %.1g, default %.1g; trust-region with HessEstFix = 0 uses %d, %.1g from the default',rel,Rt.EstimOpt.HessEstFix,relT);
catch ME
    ok = false; detail = ME.message;
end
report('A41','BHHH standard errors with weights',ok,false,detail);


%% A42 - robust standard errors with weights
% The scores times the weights in the middle, the information with the weights once outside: the
% covariance matrix for sampling weights
ok = true; detail = '';
try
    INb = struct('Xa',Xa,'Y',nbinrnd(1,1./(1+Lam)),'W',unifrnd(0.2,3,n,1)); w0 = warning('off','hessianDiagnostics:InformationMatrixEquality'); rel = zeros(1,2);
    for q = 1:2 % observed Hessian and BHHH outside
        [~,IN,Res,EO,OO] = evalc('cdm_test_clean(INb,struct(''NP'',n,''NCT'',1,''Display'',0,''RobustStd'',1,''HessEstFix'',9-4*q))');
        B_backup = []; R = CDM(IN,Res,EO,quietOptim(OO)); w = R.INPUT.W; lam = exp(Xa*R.bhat); sc = Xa.*(R.INPUT.Y-lam);
        if q == 1, A = Xa'*(Xa.*(w.*lam)); else, A = sc'*(sc.*w); end
        V = A\((sc.*w)'*(sc.*w))/A; rel(q) = max(abs(R.std./sqrt(diag(V))-1));
    end
    warning(w0);
    ok = all(rel < 1e-5);
    detail = sprintf('distance from an own calculation %.1g, %.1g (BHHH outside)',rel);
catch ME
    ok = false; detail = ME.message;
end
report('A42','robust standard errors with weights',ok,false,detail);


%% A43 - an existing results file is kept
% Truncated and censored models have the file name of the plain model of the family: the second
% one replaced the workbook of the first without a word.
ok = true; detail = '';
try
    INb = struct('Xa',Xa,'Y',poissrnd(Lam),'MissingInd',zeros(n,1)); keepDir = fullfile(cdm_test_outdir,'keep'); path43 = cell(1,4); said = false(1,4); LLs = zeros(1,4);
    for q = 1:4 % the model, a censored one twice, the last one with the permission to replace
        E43 = struct('NP',n,'NCT',1,'Display',1,'ProjectName','keep','OutputDir',keepDir,'Censored',4*(q > 1)); if q == 4, E43.xlsOverwrite = 1; end
        [~,IN,Res,EO,OO] = evalc('cdm_test_clean(INb,E43)');
        B_backup = []; [txt,R] = evalc('CDM(IN,Res,EO,quietOptim(OO))');
        path43{q} = R.OutputFile; txt = strtrim(strsplit(txt,newline)); said(q) = any(strcmp(txt,['Results saved to: ' R.OutputFile]));
        C = readcell(R.OutputFile,'Sheet','Results'); LLs(q) = C{find(strcmp(C(:,1),'LL at convergence'),1),2}-R.LL;
        if q == 3, C = readcell(path43{1},'Sheet','Results'); LL1 = C{find(strcmp(C(:,1),'LL at convergence'),1),2}; end
        if q == 1, LL1ref = R.LL; end
    end
    names = cellfun(@(x) x(numel(keepDir)+2:end),path43,'UniformOutput',false);
    ok = isequal(names,{'POISS_results_keep.xlsx','POISS_results_keep(1).xlsx','POISS_results_keep(2).xlsx','POISS_results_keep.xlsx'}) && ...
        all(said) && max(abs(LLs)) < 1e-6 && abs(LL1-LL1ref) < 1e-6 && numel(dir(fullfile(keepDir,'*.xlsx'))) == 3;
    detail = sprintf('%s; path printed %d, log-likelihood of the first model still in its file %d',strjoin(names,', '),all(said),abs(LL1-LL1ref) < 1e-6);
catch ME
    ok = false; detail = ME.message;
end
report('A43','an existing results file is kept',ok,false,detail);


%% A44 - what an earlier estimation left in the global B_backup
% Every later model with as many parameters used to start there, whatever its data. It is used
% when the same model is estimated again, and on request (EstimOpt.UseBackup = 1); values that
% the user put into B_backup are used as before (A16).
ok = true; detail = 'not checked: Tools before 2026-12-25 cannot tell them from the values of the user';
if exist('startFromBackup','file') == 2
    try
        IN0 = struct('Xa',Xa,'Y',poissrnd(Lam),'MissingInd',zeros(n,1)); INy = IN0; INy.Y = poissrnd(exp(Xa*[0.5;0.4])); INx = IN0; INx.Xa(:,2) = randn(n,1);
        [IN,Res,EO,OO] = cdm_test_clean(IN0,struct('NP',n,'NCT',1,'Display',0)); INy = cdm_test_clean(INy,EO); INx = cdm_test_clean(INx,EO);
        OO.OutputFcn = @outputf; OOt = OO; OOt.Algorithm = 'trust-region'; OOt.Hessian = 'user-supplied'; OOi = OO; OOi.OutputFcn = {@outputf,@interruptAt3};
        cens = setfield(EO,'Censored',6); never = setfield(EO,'UseBackup',0); ask = setfield(EO,'UseBackup',1); %#ok<SFLD>
        cases = {IN,1,EO,1,'the same model again';INy,1,EO,0,'other counts';INx,1,EO,0,'another variable';IN,1,cens,0,'another option';IN,1,never,0,'UseBackup = 0'; ...
            IN,0,EO,0,'first results not passed on';INy,0,ask,1,'UseBackup = 1';INy,2,EO,1,'B_backup = Results.POISS.bhat';IN,3,EO,0,'interrupted';IN,3,ask,1,'interrupted, UseBackup = 1'};
        good = false(size(cases,1),1);
        for q = 1:size(cases,1) % the first run with the trust-region algorithm, the second one with the default
            B_backup = []; Res44 = Res;
            if cases{q,2} == 3
                try, evalc('CDM(IN,Res,EO,OOi)'); catch ME, if ~strcmp(ME.message,'interrupted'), rethrow(ME), end, end
                left = B_backup;
            else
                [~,R1] = evalc('CDM(IN,Res,EO,OOt)'); left = R1.bhat;
                if cases{q,2} == 1, Res44.POISS = R1; elseif cases{q,2} == 2, B_backup = R1.bhat; end
            end
            [~,R] = evalc('CDM(cases{q,1},Res44,cases{q,3},OO)');
            own = R.INPUT.Xa\log(R.INPUT.Y+0.5); if cases{q,4}, own = left; end
            good(q) = max(abs(R.b0_old-own)) < 1e-12 && max(abs(left-IN.Xa\log(IN.Y+0.5))) > 1e-3;
        end
        % the lines that say so
        EO.Display = 1; EO.OutputDir = cdm_test_outdir; B_backup = [];
        EO.ProjectName = 'backup'; [~,R1] = evalc('CDM(IN,Res,EO,OO)'); txtOther = evalc('CDM(INy,Res,EO,OO);');
        Res.POISS = evalc2(@() CDM(IN,Res,EO,OO)); [txtAgain,R2] = evalc('CDM(IN,Res,EO,OO)');
        said = [contains(txtOther,'EstimOpt.UseBackup = 1'),contains(txtAgain,'continues from the previous run')];
        % the second run replaces the workbook of the first one, not that of another estimation with the same name
        own = strcmp(R2.OutputFile,Res.POISS.OutputFile) && ~strcmp(R2.OutputFile,R1.OutputFile);
        B_backup = []; ok = all(good) && all(said) && own;
        detail = sprintf('%d of %d situations as described, lines printed %d %d, own workbook replaced %d; wrong: %s',sum(good),numel(good),said,own,strjoin(cases(~good,5)',', '));
    catch ME
        ok = false; detail = ME.message; B_backup = [];
    end
end
report('A44','B_backup of an earlier estimation only on request',ok,false,detail);


%% A45 - variables in large units, also with the hessianFromGradient of an older Tools
% Its step, about 6e-6, is too long for the coefficient of a variable with values of 1e5 and more:
% the default standard errors were 10% off and useless, without a message. Those of HessEstFix = 3
% were useless with values of about 1e6.
ok = true; detail = '';
try
    old = tempname; mkdir(old); fid = fopen(fullfile(old,'hessianFromGradient.m'),'w'); % the function of Tools before 2026-12-25
    fprintf(fid,'%s\n','function H = hessianFromGradient(g,b,active)','b = b(:); n = numel(b); H = zeros(n);', ...
        'for j = find(active(:) ~= 0)'', s = eps^(1/3)*max(abs(b(j)),1); p = b; q = b; p(j) = b(j)+s; q(j) = b(j)-s; H(:,j) = (g(p)-g(q))/(p(j)-q(j)); end','H = (H+H'')/2;','end');
    fclose(fid); w0 = warning; warning('off','all'); inFront = onCleanup(@() afterA45(old,w0)); rel = zeros(3,3);
    for older = 1:3 % 5 with the Tools on the path and with the older one, 3
        if older == 2, addpath(old); clear hessianFromGradient, end
        for q = 1:3
            unit = 10^(q+2)*10; Xu = [Xa(:,1),Xa(:,2)*unit]; INb = struct('Xa',Xu,'Y',poissrnd(Lam)); % 1e4, 1e5, 1e6
            [IN,Res,EO,OO] = cdm_test_clean(INb,struct('NP',n,'NCT',1,'Display',0,'StepTolerance',1e-12,'HessEstFix',5-2*(older == 3)));
            B_backup = []; R = CDM(IN,Res,EO,quietOptim(OO)); D = diag([1,1/unit]); H = Xu'*(Xu.*exp(Xu*R.bhat));
            rel(older,q) = max(abs(R.std./(D*sqrt(diag(inv(D*H*D))))-1));
        end
    end
    clear inFront
    ok = all(rel(:) < 1e-5);
    detail = sprintf('distance from the analytical Hessian, units of 1e4, 1e5, 1e6: %.1g, %.1g, %.1g, with the older hessianFromGradient %.1g, %.1g, %.1g, HessEstFix = 3 %.1g, %.1g, %.1g',rel');
catch ME
    ok = false; detail = ME.message;
end
report('A45','default standard errors, variables in large units',ok,false,detail);


if verbose
    fprintf('test_CDM_options: %d passed, %d known issues, %d failed\n',nPass,nKnown,nFail);
    if nFail == 0
        disp('test_CDM_options passed')
    end
end
end


function OptimOpt = quietOptim(OptimOpt)
OptimOpt.Display = 'off';
OptimOpt.OutputFcn = [];
OptimOpt.Diagnostics = 'off';
end


function afterA45(folder,warnings)
rmpath(folder); [~,~] = rmdir(folder,'s'); clear hessianFromGradient
warning(warnings);
end


function stop = interruptAt3(~,state,~)
% stands for ctrl-c or an error in the middle of an estimation
stop = false;
if state.iteration == 3
    error('interrupted')
end
end


function R = evalc2(fun) %#ok<INUSD> used in evalc
[~,R] = evalc('fun()');
end


function runCDM(base,Y,EstimOpt)
% runCDM estimates one model - used to check that bad input is rejected.
INPUT = base;
INPUT.Y = Y;
[IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
CDM(IN,Res,EO,quietOptim(OO));
end


function tf = errorsOut(fun)
% errorsOut is true when fun() raises an error.
tf = false;
try
    fun();
catch
    tf = true;
end
end
