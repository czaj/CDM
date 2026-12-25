function nFail = test_CDM_models(verbose)
% test_CDM_models checks the model variants added on top of the Poisson/NB core:
% NB1, the hurdle model, and the travel cost helper.
%
% Returns the number of failures.

if nargin < 1 || isempty(verbose)
    verbose = 1;
end
cdm_test_paths;
cleanupOutput = onCleanup(@() cdm_test_outdir('remove')); %#ok<NASGU> the tests write to a temporary folder

global B_backup B_backup_auto %#ok<GVMIS>

nFail = 0;
nPass = 0;

    function report(name,ok,detail)
        if ok
            nPass = nPass + 1; tag = 'ok';
        else
            nFail = nFail + 1; tag = 'FAIL';
        end
        if verbose
            fprintf('  %-6s %-44s %s\n',tag,name,detail);
        end
    end

if verbose
    fprintf('test_CDM_models\n');
end

rng(20260829)
n = 5000;
Xa = [ones(n,1),unifrnd(5,50,n,1),unifrnd(-1,1,n,1)];
beta = [1.8;-0.05;0.3];
Lam = exp(Xa*beta);

    function [R,err] = fitCDM(Y,extraOpt,Xzinf)
        R = []; err = '';
        try
            B_backup = [];
            IN = struct('Xa',Xa,'Y',Y,'MissingInd',zeros(n,1));
            if nargin > 2 && ~isempty(Xzinf), IN.Xzinf = Xzinf; end
            EO = struct('NP',n,'NCT',1,'Display',0, ...
                'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
            f = fieldnames(extraOpt);
            for q = 1:numel(f), EO.(f{q}) = extraOpt.(f{q}); end
            [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
            OO.Display = 'off'; OO.OutputFcn = [];
            R = CDM(IN,Res,EO,OO);
        catch ME
            err = ME.message;
        end
    end

%% NB1 recovers its parameters and is distinguishable from NB2
alphaTrue = 0.8;
thNB1 = Lam/alphaTrue; % NB1: variance lambda*(1+alpha)
Y1 = nbinrnd(thNB1,thNB1./(thNB1+Lam));

[R1,err] = fitCDM(Y1,struct('NB',1,'NBtype',1));
ok = isempty(err);
detail = err;
if ok
    tb = abs(R1.bhat(1:3)-beta)./R1.std(1:3);
    ta = abs(R1.bhat(4)-log(alphaTrue))/R1.std(4);
    ok = max([tb;ta]) < 4;
    detail = sprintf('beta %s, ln(alpha) %.3f (true %.3f), max |t| %.2f', ...
        mat2str(R1.bhat(1:3)',3),R1.bhat(4),log(alphaTrue),max([tb;ta]));
end
report('NB1 recovers beta and ln(alpha)',ok,detail);

% NB1 must beat NB2 on NB1 data
[R2,err2] = fitCDM(Y1,struct('NB',1,'NBtype',2));
ok = isempty(err) && isempty(err2) && R1.LL > R2.LL;
report('NB1 fits NB1 data better than NB2',ok, ...
    sprintf('LL NB1 %.1f vs NB2 %.1f',R1.LL,R2.LL));

% and the reverse on NB2 data
thNB2 = 2*ones(n,1);
Y2 = nbinrnd(thNB2,thNB2./(thNB2+Lam));
[R1b,~] = fitCDM(Y2,struct('NB',1,'NBtype',1));
[R2b,~] = fitCDM(Y2,struct('NB',1,'NBtype',2));
ok = ~isempty(R1b) && ~isempty(R2b) && R2b.LL > R1b.LL;
report('NB2 fits NB2 data better than NB1',ok, ...
    sprintf('LL NB2 %.1f vs NB1 %.1f',R2b.LL,R1b.LL));

%% NB-P estimates the power and nests NB1 and NB2
Ptrue = 1.5;
thP = Lam.^(2-Ptrue)/alphaTrue;
Yp = nbinrnd(thP,thP./(thP+Lam));

[Rp1,errp] = fitCDM(Yp,struct('NB',1,'NBtype',3));
ok = isempty(errp);
detail = errp;
if ok
    Phat = Rp1.bhat(end);
    ok = abs(Phat-Ptrue)/Rp1.std(end) < 4 && all(isfinite(Rp1.std));
    detail = sprintf('P %.3f (true %.3f), s.e. %.3f',Phat,Ptrue,Rp1.std(end));
end
report('NB-P recovers the power P',ok,detail);

% NB-P nests both, so on NB-P data it must fit at least as well as either
[Rp2,~] = fitCDM(Yp,struct('NB',1,'NBtype',2));
[Rp3,~] = fitCDM(Yp,struct('NB',1,'NBtype',1));
ok = ~isempty(Rp1) && ~isempty(Rp2) && ~isempty(Rp3) && ...
     Rp1.LL >= Rp2.LL - 1e-6 && Rp1.LL >= Rp3.LL - 1e-6;
report('NB-P fits at least as well as NB1 and NB2',ok, ...
    sprintf('LL NB-P %.1f, NB2 %.1f, NB1 %.1f',Rp1.LL,Rp2.LL,Rp3.LL));

% and on NB2 data the estimated power should sit near 2
[Rp4,~] = fitCDM(Y2,struct('NB',1,'NBtype',3));
ok = ~isempty(Rp4) && abs(Rp4.bhat(end)-2)/Rp4.std(end) < 4;
report('NB-P lands near P = 2 on NB2 data',ok, ...
    sprintf('P %.3f (s.e. %.3f)',Rp4.bhat(end),Rp4.std(end)));

% NB1 with censoring now has an analytical gradient, so it must not need NumGrad
[Rc,errc] = fitCDM(min(max(Y1,1),8),struct('NB',1,'NBtype',1,'Truncated',1,'Censored',8));
if isempty(Rc)
    ok = false; detail = errc;
else
    ok = Rc.EstimOpt.NumGrad == 0 && all(isfinite(Rc.std));
    detail = sprintf('NumGrad %d, max s.e. %.4f',Rc.EstimOpt.NumGrad,max(Rc.std));
end
report('NB1 with censoring keeps the analytical gradient',ok,detail);

%% Hurdle model
deltaTrue = [0.6;-0.03;0.5];
Ppart = 1./(1+exp(-Xa*deltaTrue));
part = binornd(1,Ppart);
Yt = poissrnd(Lam);
while any(Yt == 0), Yt(Yt == 0) = poissrnd(Lam(Yt == 0)); end
Yh = part.*Yt;

ok = true; detail = '';
Rh = [];
try
    B_backup = [];
    IN = struct('Xa',Xa,'Y',Yh,'MissingInd',zeros(n,1));
    EO = struct('NP',n,'NCT',1,'Display',0, ...
        'NamesA',{{'Cons';'Travel cost';'Income'}}, ...
        'NamesH',{{'Travel cost';'Income'}},'TC_par_index',2);
    [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
    OO.Display = 'off'; OO.OutputFcn = [];
    EO.Display = 0;
    Rh = CDM_hurdle(IN,Res,EO,OO);

    tCount = abs(Rh.Count.bhat(1:3)-beta)./Rh.Count.std(1:3);
    tBin = abs(Rh.Binary.bhat-deltaTrue)./Rh.Binary.std;
    ok = max([tCount;tBin]) < 4;
    detail = sprintf('count max |t| %.2f, participation max |t| %.2f',max(tCount),max(tBin));
catch ME
    ok = false; detail = ME.message;
end
report('hurdle recovers both equations',ok,detail);

% the two parts must add up
ok = false; detail = '';
if ~isempty(Rh)
    ok = abs(Rh.LL-(Rh.Binary.LL+Rh.Count.LL)) < 1e-8 && ...
         abs(sum(Rh.LLdetailed)-Rh.LL) < 1e-6;
    detail = sprintf('LL %.4f = %.4f + %.4f, LLdetailed sums to %.4f', ...
        Rh.LL,Rh.Binary.LL,Rh.Count.LL,sum(Rh.LLdetailed));
end
report('hurdle log-likelihood separates cleanly',ok,detail);

% both exit flags are at the top level of the result, participation first
ok = ~isempty(Rh) && isfield(Rh,'exitf') && isequal(Rh.exitf,[Rh.Binary.exitf,Rh.Count.exitf]);
detail = '';
if ok, detail = ['exitf = ' mat2str(Rh.exitf)]; end
report('hurdle result has the exit flags of both parts',ok,detail);

% the null of a hurdle model is the observed share of participants plus a
% constants-only zero-truncated count fitted to the participants
ok = false; detail = '';
if ~isempty(Rh) && ~isempty(Rh.stats)
    yPos = Yh(Yh > 0); share = mean(Yh > 0);
    nll0 = @(c) -sum(yPos*c-exp(c)-gammaln(yPos+1)-log(-expm1(-exp(c))));
    c0 = fminsearch(nll0,log(mean(yPos)),optimset('TolX',1e-10,'TolFun',1e-10));
    LL0own = n*(share*log(share)+(1-share)*log(1-share))-nll0(c0);
    ok = abs(Rh.stats(2)-LL0own) < 1e-3 && abs(Rh.Count.stats(2)+nll0(c0)) < 1e-3 && ...
         abs(Rh.stats(3)-(1-Rh.LL/LL0own)) < 1e-6;
    detail = sprintf('LL0 %.3f (own %.3f), pseudo-R2 %.4f',Rh.stats(2),LL0own,Rh.stats(3));
end
report('hurdle null model is the constants-only hurdle',ok,detail);

% post-estimation on a hurdle: the zero cell must be predicted, not skipped
ok = false; detail = '';
if ~isempty(Rh)
    try
        Rh.EstimOpt.Display = 0;
        Rh = CDM_post(Rh,struct('NSim',200,'Display',0));
        obs0 = Rh.CountFit.Observed(1);
        pre0 = Rh.CountFit.Predicted(1);
        csTrue = -1/beta(2);
        ok = Rh.CountFit.k(1) == 0 && abs(obs0-pre0) < 0.02 && ...
             csTrue >= Rh.CS.PerTrip(3) && csTrue <= Rh.CS.PerTrip(5);
        detail = sprintf('P(Y=0) observed %.4f vs predicted %.4f, CS/trip %.2f (true %.2f)', ...
            obs0,pre0,Rh.CS.PerTrip(1),csTrue);
    catch ME
        detail = ME.message;
    end
end
report('hurdle post-estimation predicts the zeros',ok,detail);

% the participation equation holds the same variables by default, and the effect of a variable
% on E[Y] = P*E[Y|Y>0] runs through both parts
ok = false; detail = '';
if ~isempty(Rh) && isfield(Rh,'Margins')
    eyHurdle = @(X) exp(X*Rh.Count.bhat)./(-expm1(-exp(X*Rh.Count.bhat)))./(1+exp(-X*Rh.Binary.bhat));
    own = [mean(eyHurdle(Xa+[0 1e-4 0])-eyHurdle(Xa-[0 1e-4 0]));mean(eyHurdle(Xa+[0 0 1e-4])-eyHurdle(Xa-[0 0 1e-4]))]/2e-4;
    ok = max(abs(Rh.Margins.AME(2:3,1)./own-1)) < 1e-6;
    detail = sprintf('travel cost %.4f (own %.4f), income %.4f (%.4f)',Rh.Margins.AME(2,1),own(1),Rh.Margins.AME(3,1),own(2));
end
report('hurdle marginal effects run through both parts',ok,detail);

% CDM_post called with the options of the estimation: they say Truncated = 0 and Zinf = 0, the
% hurdle has both set, and the next model may have changed them again
ok = false; detail = '';
try
    Q1 = CDM_post(Rh,struct('NSim',60));
    Q2 = CDM_post(Rh,struct('NSim',60,'NB',1,'NBtype',1,'Truncated',0,'Zinf',0,'Censored',5,'probit',1,'NVarA',2));
    ok = isequaln(Q1.EY,Q2.EY) && isequaln(Q1.CS,Q2.CS) && isequaln(Q1.Margins,Q2.Margins) && isequaln(Q1.CountFit,Q2.CountFit);
    detail = sprintf('E[Y] %.4f with NSim alone, %.4f with model options next to it',Q1.CS.EYmean,Q2.CS.EYmean);
catch ME
    detail = ME.message;
end
report('CDM_post keeps the model of the results',ok,detail);

%% Travel cost helper
ok = true; detail = '';
try
    Trip = struct();
    Trip.Distance = unifrnd(5,200,n,1);
    Trip.Time = Trip.Distance/70;
    Trip.CostPerKm = 0.35;
    Trip.Wage = unifrnd(15,60,n,1);
    Trip.ValuesTime = binornd(1,0.6,n,1);

    tcNone = TravelCost(Trip,struct('TimeRule','none','Display',0));
    tcFull = TravelCost(Trip,struct('TimeRule','full','Display',0));
    tcMix  = TravelCost(Trip,struct('TimeRule','full_or_zero','Display',0));
    tcFrac = TravelCost(Trip,struct('TimeRule','fraction','TimeFraction',[0 0.5 1],'Display',0));

    v = Trip.ValuesTime == 1;
    ok = all(tcNone <= tcMix & tcMix <= tcFull) ...
        && all(abs(tcMix(~v)-tcNone(~v)) < 1e-12) ...
        && all(abs(tcMix(v)-tcFull(v)) < 1e-12) ...
        && size(tcFrac,2) == 3 ...
        && all(abs(tcFrac(:,1)-tcNone) < 1e-12) ...
        && all(abs(tcFrac(:,3)-tcFull) < 1e-12) ...
        && abs(mean(Trip.Distance*2*0.35)-mean(tcNone)) < 1e-8;
    detail = sprintf('mean money %.2f, full wage %.2f, full-or-zero %.2f', ...
        mean(tcNone),mean(tcFull),mean(tcMix));
catch ME
    ok = false; detail = ME.message;
end
report('travel cost rules are internally consistent',ok,detail);

% the rule must be refused when the indicator it needs is missing
ok = false; detail = '';
try
    Trip2 = rmfield(Trip,'ValuesTime');
    try
        TravelCost(Trip2,struct('TimeRule','full_or_zero','Display',0));
        detail = 'accepted a full_or_zero call without Trip.ValuesTime';
    catch
        ok = true; detail = 'missing Trip.ValuesTime is rejected';
    end
catch ME
    detail = ME.message;
end
report('full_or_zero requires its indicator',ok,detail);

% a negative cost per km is an input error, like a negative distance
ok = false; detail = '';
try
    Trip3 = Trip; Trip3.CostPerKm = -0.35;
    try
        TravelCost(Trip3,struct('TimeRule','none','Display',0));
        detail = 'accepted a negative cost per km';
    catch
        ok = true; detail = 'negative Trip.CostPerKm is rejected';
    end
catch ME
    detail = ME.message;
end
report('travel cost refuses a negative cost per km',ok,detail);

%% Hurdle with NB-P counts
% the participation block sits behind the power P, and post-estimation has to find it there
ok = false; detail = '';
try
    B_backup = [];
    Ytp = nbinrnd(thP,thP./(thP+Lam));
    while any(Ytp == 0)
        i0 = Ytp == 0;
        Ytp(i0) = nbinrnd(thP(i0),thP(i0)./(thP(i0)+Lam(i0)));
    end
    IN = struct('Xa',Xa,'Y',part.*Ytp,'MissingInd',zeros(n,1));
    EO = struct('NP',n,'NCT',1,'Display',0,'NB',1,'NBtype',3, ...
        'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
    [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
    OO.Display = 'off'; OO.OutputFcn = [];
    Rhp = CDM_hurdle(IN,Res,EO,OO);
    Rhp = CDM_post(Rhp,struct('NSim',100,'Display',0));
    Pfit = 1./(1+exp(-Xa*Rhp.Binary.bhat));
    eyOwn = Pfit.*CDM_EY(Rhp.Count.bhat,Xa,ones(n,1),zeros(n,0),Rhp.Count.EstimOpt);
    ok = max(abs(Rhp.EY-eyOwn)./eyOwn) < 1e-10 && abs(sum(Rhp.CountFit.Predicted)-1) < 0.02;
    detail = sprintf('E[Y] %.4f (P*E[Y|Y>0] %.4f, sample %.4f), predicted frequencies sum to %.4f', ...
        mean(Rhp.EY),mean(eyOwn),mean(IN.Y),sum(Rhp.CountFit.Predicted));
catch ME
    detail = ME.message;
end
report('hurdle with NB-P counts: post-estimation',ok,detail);

%% Hurdle with covariates of overdispersion
% post-estimation needs the overdispersion covariates of every respondent, not only
% of the participants the count part was estimated on
ok = false; detail = '';
try
    B_backup = [];
    IN = struct('Xa',Xa,'Y',part.*Ytp,'Xnb',Xa(:,3),'MissingInd',zeros(n,1));
    EO = struct('NP',n,'NCT',1,'Display',0,'NB',1, ...
        'NamesA',{{'Cons';'Travel cost';'Income'}},'NamesNB',{{'Income'}}, ...
        'NamesH',["Travel cost";"Income"],'TC_par_index',2); % NamesH as a string array on purpose
    [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
    OO.Display = 'off'; OO.OutputFcn = [];
    Rhx = CDM_hurdle(IN,Res,EO,OO);
    Rhx = CDM_post(Rhx,struct('NSim',100,'Display',0));
    Pfit = 1./(1+exp(-Xa*Rhx.Binary.bhat));
    eyOwn = Pfit.*CDM_EY(Rhx.Count.bhat,Xa,[ones(n,1),Xa(:,3)],zeros(n,0),Rhx.Count.EstimOpt);
    ok = isequal(size(Rhx.INPUT.Xnb),[n 2]) && max(abs(Rhx.EY-eyOwn)./eyOwn) < 1e-10 && ...
        iscellstr(Rhx.EstimOpt.NamesZinf) && isequal(Rhx.EstimOpt.NamesZinf,{'Cons';'Travel cost';'Income'}); %#ok<ISCLSTR>
    detail = sprintf('E[Y] %.4f (P*E[Y|Y>0] %.4f, sample %.4f)',mean(Rhx.EY),mean(eyOwn),mean(IN.Y));
catch ME
    detail = ME.message;
end
report('hurdle with covariates of overdispersion: post-estimation',ok,detail);

%% Hurdle with right-censored counts
% observed and predicted frequencies have to refer to the same cells: 0, 1, ..., C
ok = false; detail = '';
try
    B_backup = [];
    IN = struct('Xa',Xa,'Y',Yh,'MissingInd',zeros(n,1));
    EO = struct('NP',n,'NCT',1,'Display',0,'Censored',6, ...
        'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
    [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
    OO.Display = 'off'; OO.OutputFcn = [];
    Rhc = CDM_hurdle(IN,Res,EO,OO);
    Rhc = CDM_post(Rhc,struct('NSim',100,'Display',0));
    tot = sum(Rhc.CountFit.Predicted);
    ok = Rhc.CountFit.k(end) == 6 && abs(tot-1) < 1e-8 && abs(sum(Rhc.CountFit.Observed)-1) < 1e-12;
    detail = sprintf('cells 0..%d, predicted frequencies sum to %.6f',Rhc.CountFit.k(end),tot);
catch ME
    detail = ME.message;
end
report('hurdle with censored counts: count fit on the censored cells',ok,detail);

%% Right censoring with an outlier at the censoring point
% One respondent with a small fitted mean reports "12 or more" trips. The gradient of
% that cell used to be rounding noise divided by a probability of 1e-14: the optimizer
% stopped short of the maximum and the standard errors came out thousands of times too
% small. Checked against the same likelihood written with gammainc.
Yo = min(poissrnd(Lam),12);
[~,far] = min(Lam);
Yo(far) = 12;
[Ro,erro] = fitCDM(Yo,struct('Censored',12));
ok = isempty(erro); detail = erro;
if ok
    nllRef = @(b) -sum((Yo < 12).*(Yo.*(Xa*b)-exp(Xa*b)-gammaln(Yo+1)) + ...
        (Yo >= 12).*log(gammainc(exp(Xa*b),12,'lower')));
    k = numel(Ro.bhat); h = 1e-4*max(1,abs(Ro.bhat));
    gRef = zeros(k,1); Href = zeros(k);
    for j = 1:k
        ej = zeros(k,1); ej(j) = h(j);
        gRef(j) = (nllRef(Ro.bhat+ej)-nllRef(Ro.bhat-ej))/(2*h(j));
        for q = 1:k
            eq = zeros(k,1); eq(q) = h(q);
            Href(j,q) = (nllRef(Ro.bhat+ej+eq)-nllRef(Ro.bhat+ej-eq)-nllRef(Ro.bhat-ej+eq)+nllRef(Ro.bhat-ej-eq))/(4*h(j)*h(q));
        end
    end
    seRef = sqrt(diag(inv((Href+Href')/2)));
    stepSE = max(abs(Href\gRef)./seRef); % distance to the maximum, in standard errors
    ok = Ro.exitf == 1 && abs(Ro.LL+nllRef(Ro.bhat)) < 1e-6 && stepSE < 1e-2 && ...
        max(abs(Ro.std-seRef)./seRef) < 1e-2;
    detail = sprintf('exit flag %d, P(Y>=12) of the outlier %.1e, Newton step %.1e s.e., s.e. %s (reference %s)', ...
        Ro.exitf,gammainc(exp(Xa(far,:)*Ro.bhat),12,'lower'),stepSE,mat2str(Ro.std',3),mat2str(seRef',3));
end
report('censored Poisson with an outlier at the censoring point',ok,detail);

%% Right censoring at 365 trips
% P(Y >= 365) underflows at any starting value of this Poisson model; its logarithm does
% not. The estimation used to stop at the start, or with RealMin = 1 to run without the
% respondent, whose log-likelihood was then a constant.
ok = false; detail = '';
try
    Yd = poissrnd(Lam); [~,far] = max(Lam); Yd(far) = 365;
    [Rd,errd] = fitCDM(Yd,struct('Censored',365));
    [Rd1,errd1] = fitCDM(Yd,struct('Censored',365,'RealMin',1));
    if isempty(errd) && isempty(errd1)
        k = 365:1500; lamFar = exp(Xa(far,:)*Rd.bhat);
        logf = k*log(lamFar)-lamFar-gammaln(k+1); m = max(logf);
        llOwn = sum(Yd([1:far-1,far+1:n]).*(Xa([1:far-1,far+1:n],:)*Rd.bhat)-exp(Xa([1:far-1,far+1:n],:)*Rd.bhat)- ...
            gammaln(Yd([1:far-1,far+1:n])+1)) + m+log(sum(exp(logf-m)));
        ok = abs(Rd.LL-llOwn) < 1e-6 && Rd.diagnostics.MaxNewtonStepSE < 0.01 && isequal(Rd.bhat,Rd1.bhat);
        detail = sprintf('LL %.4f (own %.4f), log P(Y>=365) of the respondent %.0f, Newton step %.1e s.e.', ...
            Rd.LL,llOwn,m+log(sum(exp(logf-m))),Rd.diagnostics.MaxNewtonStepSE);
    else
        detail = [errd errd1];
    end
catch ME
    detail = ME.message;
end
report('censoring at 365 trips: probability below 1e-308',ok,detail);

%% Hurdle with Negative Binomial counts, started from a stale backup
% B_backup holds the estimates of an NB model on the full sample, zeros included - what
% it holds after such a model was estimated with Display = 1. The optimizer's first step
% from there overflows exp(), and the run used to stop with "returned NaN".
ok = false; detail = '';
try
    B_backup = [];
    IN = struct('Xa',Xa,'Y',part.*Ytp,'MissingInd',zeros(n,1));
    EO = struct('NP',n,'NCT',1,'Display',0,'NB',1,'ProjectName','hurdlefile', ...
        'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
    [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
    OO.Display = 'off'; OO.OutputFcn = [];
    Rfull = CDM(IN,Res,EO,OO);
    B_backup = [];
    Rhclean = CDM_hurdle(IN,Res,EO,OO);
    B_backup = Rfull.bhat;
    Rhstale = CDM_hurdle(IN,Res,EO,OO);
    B_backup = [];
    dStale = max(abs(Rhstale.Count.bhat-Rhclean.Count.bhat)./Rhclean.Count.std);
    ok = abs(Rhstale.LL-Rhclean.LL) < 1e-4 && dStale < 1e-2;
    detail = sprintf('LL %.4f from the stale backup, %.4f from a clean start; estimates %.1e s.e. apart', ...
        Rhstale.LL,Rhclean.LL,dStale);
catch ME
    detail = ME.message; B_backup = [];
end
report('hurdle NB started from a stale B_backup',ok,detail);

% the trips part is saved under a name of its own, not under that of a plain NB model
ok = false; detail = '';
if exist('Rhclean','var') == 1 && isfield(Rhclean,'Count') && isfield(Rhclean.Count.EstimOpt,'OutputFilePrefix')
    ok = strcmp(Rhclean.Count.EstimOpt.OutputFilePrefix,'HURDLE_NB_results_hurdlefile');
    detail = ['file name ' Rhclean.Count.EstimOpt.OutputFilePrefix '.xlsx'];
end
report('hurdle trips part has a workbook name of its own',ok,detail);

%% Hurdle with several observations per respondent
% DataCleanCDM leaves one weight per respondent, also when none were supplied. With
% NCT > 1 the trips part stopped on them ("Incorrect size of the weights vector").
ok = false; detail = '';
try
    nResp = n/4; wResp = unifrnd(0.5,1.5,nResp,1);
    B_backup = [];
    IN = struct('Xa',Xa,'Y',Yh,'W',wResp);
    EO = struct('NP',nResp,'NCT',4,'Display',0, ...
        'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
    [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
    OO.Display = 'off'; OO.OutputFcn = [];
    Rpan = CDM_hurdle(IN,Res,EO,OO);
    % the same rows and weights as a cross-section have the same likelihood
    B_backup = [];
    IN = struct('Xa',Xa,'Y',Yh,'W',repelem(wResp,4,1));
    EO = struct('NP',n,'NCT',1,'Display',0, ...
        'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
    [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
    OO.Display = 'off'; OO.OutputFcn = [];
    Rcs = CDM_hurdle(IN,Res,EO,OO);
    nTrips = sum(any(reshape(Yh,4,nResp) > 0,1)); % respondents with at least one trip
    ok = abs(Rpan.LL-Rcs.LL) < 1e-6 && max(abs(Rpan.bhat-Rcs.bhat)) < 1e-6 && ...
        Rpan.stats(8) == nResp && Rpan.Count.EstimOpt.NP == nTrips;
    detail = sprintf('LL %.4f (cross-section %.4f), %d respondents, %d of them in the trips part (%d)', ...
        Rpan.LL,Rcs.LL,Rpan.stats(8),Rpan.Count.EstimOpt.NP,nTrips);
catch ME
    detail = ME.message;
end
report('hurdle with NCT > 1 and respondent weights',ok,detail);

%% Hurdle with an income in PLN
% The participation equation used to stop up to ten standard errors short of the maximum when a
% covariate was in the thousands, with exit flag 2 and without a message.
ok = false; detail = '';
try
    incP = lognrnd(log(4200),0.45,n,1); unit = [1 1000]; Rin = cell(1,2);
    Yin = double(rand(n,1) < 1./(1+exp(-(0.1-0.025*Xa(:,2)+0.0002*incP)))).*Yt;
    for q = 1:2
        B_backup = [];
        IN = struct('Xa',Xa,'Y',Yin,'Xh',[Xa(:,2),incP/unit(q)]);
        EO = struct('NP',n,'NCT',1,'Display',0,'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
        [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
        OO.Display = 'off'; OO.OutputFcn = [];
        Rin{q} = CDM_hurdle(IN,Res,EO,OO);
    end
    Xh1 = [ones(n,1),Xa(:,2),incP]; P1 = 1./(1+exp(-Xh1*Rin{1}.Binary.bhat)); % one Newton step from the estimates
    stepSE = max(abs((Xh1'*(Xh1.*(P1.*(1-P1))))\(Xh1'*((Yin > 0)-P1)))./Rin{1}.Binary.std);
    dUnit = max(abs(Rin{1}.Binary.bhat.*[1;1;1000]-Rin{2}.Binary.bhat)./Rin{2}.Binary.std);
    ok = stepSE < 1e-3 && dUnit < 1e-3 && max(abs(Rin{1}.Binary.std.*[1;1;1000]./Rin{2}.Binary.std-1)) < 1e-3 && ...
        Rin{1}.Binary.MaxNewtonStepSE < 1e-3;
    detail = sprintf('distance to the maximum %.1e s.e., from the estimates in thousands of PLN %.1e s.e.',stepSE,dUnit);
catch ME
    detail = ME.message;
end
report('hurdle participation with a covariate in the thousands',ok,detail);

%% Hurdle with a collinear participation equation
% A complete set of dummies next to the constant that CDM_hurdle adds was estimated all the
% same, with standard errors of zero, in the hundreds or complex.
ok = false; detail = '';
try
    region = double(repmat((1:4)',n/4,1) == 1:4);
    designs = {struct('Xa',Xa,'Xh',[Xa(:,2),region]),struct('Xa',[region,Xa(:,2:3)]),struct('Xa',Xa,'Xh',[Xa(:,2),region(:,2:4)])};
    ids = {'accepted','accepted','accepted'}; txt = '';
    for q = 1:3 % in Xh; in the default Xh, for an Xa without a constant; one dummy left out
        B_backup = []; IN = designs{q}; IN.Y = Yh;
        EO = struct('NP',n,'NCT',1,'Display',0,'TC_par_index',5-3*(q ~= 2),'NamesH',{{'Travel cost','North','South','East','West'}});
        [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
        OO.Display = 'off'; OO.OutputFcn = [];
        try
            Rq = CDM_hurdle(IN,Res,EO,OO);
        catch ME
            ids{q} = ME.identifier; if q == 1, txt = ME.message; end
        end
    end
    ok = all(strcmp(ids(1:2),'CDM:RankDeficientDesign')) && strcmp(ids{3},'accepted') && contains(txt,'CDM_hurdle adds') && ...
        any(cellfun(@(x) contains(txt,x),{'Cons','North','South','East','West'})) && isreal(Rq.std) && isfield(Rq.DesignCheck,'Xh');
    detail = sprintf('in Xh: %s, in the default Xh: %s, one dummy left out: %s',ids{:});
catch ME
    detail = ME.message;
end
report('hurdle refuses a collinear participation equation',ok,detail);

%% Hurdle with a parameter held fixed
% it is not estimated: not counted in k (AIC, BIC) and without a standard error
ok = false; detail = '';
try
    B_backup = [];
    IN = struct('Xa',Xa,'Y',Yh);
    EO = struct('NP',n,'NCT',1,'Display',0,'BActive',[1;1;0], ...
        'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
    [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
    OO.Display = 'off'; OO.OutputFcn = [];
    Res.POISS.b0 = [1.7;-0.04;0.25];
    Rfix = CDM_hurdle(IN,Res,EO,OO);
    ok = Rfix.bhat(3) == 0.25 && Rfix.stats(9) == 5 && isequal(find(isnan(Rfix.std)),3) && isnan(Rfix.R(3,3));
    detail = sprintf('k = %d, s.e. %s',Rfix.stats(9),mat2str(Rfix.std',3));
catch ME
    detail = ME.message;
end
report('hurdle with a parameter held fixed: k and standard errors',ok,detail);

%% Covariates of overdispersion without EstimOpt.NB = 1
% CDM then estimates a Negative Binomial model; the constants-only model for the
% pseudo-R2 and the name of the hurdle workbook have to be Negative Binomial as well
ok = false; detail = '';
try
    LL0 = zeros(2,2); tag = cell(1,2);
    for q = 1:2
        B_backup = [];
        IN = struct('Xa',Xa,'Y',part.*Ytp,'Xnb',Xa(:,3));
        EO = struct('NP',n,'NCT',1,'Display',0,'NB',q-1, ...
            'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
        [~,IN,Res,EO,OO] = evalc('cdm_test_clean(IN,EO)');
        OO.Display = 'off'; OO.OutputFcn = [];
        [~,Rq] = evalc('CDM_hurdle(IN,Res,EO,OO)');
        LL0(q,:) = [Res.CDM0.LL,Rq.stats(2)]; tag{q} = Rq.Count.EstimOpt.OutputFilePrefix;
    end
    ok = max(abs(LL0(1,:)-LL0(2,:))) < 1e-6 && strcmp(tag{1},tag{2});
    detail = sprintf('LL0 %.2f / %.2f with NB = 0, %.2f / %.2f with NB = 1, file %s',LL0(1,:),LL0(2,:),tag{1});
catch ME
    detail = ME.message;
end
report('INPUT.Xnb with NB = 0: Negative Binomial null model',ok,detail);

%% Where the results of a hurdle model are
ok = false; detail = '';
try
    B_backup = [];
    IN = struct('Xa',Xa,'Y',Yh);
    EO = struct('NP',n,'NCT',1,'Display',1,'ProjectName','hurdlepath', ...
        'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
    [~,IN,Res,EO,OO] = evalc('cdm_test_clean(IN,EO)');
    OO.Display = 'off'; OO.OutputFcn = [];
    [txt,Rfile] = evalc('CDM_hurdle(IN,Res,EO,OO)');
    txt = strtrim(strsplit(txt,newline));
    k = find(startsWith(txt,'k (parameters):'),1,'last'); % the end of the hurdle table
    [~,Rfile2] = evalc('CDM_hurdle(IN,Res,EO,OO)'); % the same name once more: the first workbook is kept
    ok = exist(Rfile.OutputFile,'file') == 2 && any(strcmp(txt(k:end),['Results saved to: ' Rfile.OutputFile])) && ...
        strcmp(Rfile2.OutputFile,strrep(Rfile.OutputFile,'.xlsx','(1).xlsx')) && exist(Rfile2.OutputFile,'file') == 2;
    detail = [Rfile.OutputFile,', the next one ',Rfile2.OutputFile(numel(fileparts(Rfile2.OutputFile))+2:end)];
catch ME
    detail = ME.message;
end
report('hurdle result says where its workbook is',ok,detail);

%% A second run of the same hurdle model
% With the results of the first run in Results the trips part goes on from them, as a model of
% CDM does; another hurdle model starts from its own values.
ok = true; detail = 'not checked: Tools before 2026-12-25';
if exist('startFromBackup','file') == 2
    try
        B_backup = [];
        IN = struct('Xa',Xa,'Y',Yh);
        EO = struct('NP',n,'NCT',1,'Display',0,'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
        [IN,Res,EO,OO] = cdm_test_clean(IN,EO); OO.Display = 'off'; OO.OutputFcn = @outputf;
        [~,R1] = evalc('CDM_hurdle(IN,Res,EO,OO)');
        Res.mine = R1; [~,R2] = evalc('CDM_hurdle(IN,Res,EO,OO)');
        INo = IN; INo.Y = flipud(IN.Y); [~,R3] = evalc('CDM_hurdle(INo,Res,EO,OO)'); % other data
        pos = INo.Y > 0; own = INo.Xa(pos,:)\log(INo.Y(pos)+0.5);
        ok = max(abs(R2.Count.b0_old-R1.Count.bhat)) < 1e-12 && abs(R2.LL-R1.LL) < 1e-6 && max(abs(R3.Count.b0_old-own)) < 1e-9;
        detail = sprintf('the same model goes on %d, other data start anew %d',max(abs(R2.Count.b0_old-R1.Count.bhat)) < 1e-12,max(abs(R3.Count.b0_old-own)) < 1e-9);
    catch ME
        ok = false; detail = ME.message;
    end
    B_backup = [];
end
report('hurdle: a second run goes on from the first',ok,detail);

%% The session after an error in the constants-only model
% The global B_backup and three warnings are set aside for that model; an error in it
% must not leave them so
ok = false; detail = '';
try
    B_backup = [];
    IN = struct('Xa',Xa,'Y',Yh);
    EO = struct('NP',n,'NCT',1,'Display',0,'NamesA',{{'Cons';'Travel cost';'Income'}},'TC_par_index',2);
    [INok,Res,EOok,OO] = cdm_test_clean(IN,EO);
    warnBefore = warning; stopped = [false,false];
    B_backup = [7;7;7]; autoKept = B_backup_auto; B_backup_auto = [7;7;6];
    IN.Y(2) = 1.5; % not a count
    try, cdm_test_clean(IN,EO); catch, stopped(1) = true; end
    kept1 = isequal(B_backup,[7;7;7]) && isequal(B_backup_auto,[7;7;6]) && isequal(warning,warnBefore);
    INok.Y(2) = 1.5;
    try, CDM_hurdle(INok,Res,EOok,OO); catch, stopped(2) = true; end
    kept2 = isequal(B_backup,[7;7;7]) && isequal(B_backup_auto,[7;7;6]) && isequal(warning,warnBefore);
    warning(warnBefore); B_backup = []; B_backup_auto = autoKept;
    ok = all(stopped) && kept1 && kept2;
    detail = sprintf('B_backup and warnings unchanged: DataCleanCDM %d, CDM_hurdle %d',kept1,kept2);
catch ME
    detail = ME.message; B_backup = [];
end
report('session unchanged after an error in the null model',ok,detail);

if verbose
    fprintf('test_CDM_models: %d passed, %d failed\n',nPass,nFail);
    if nFail == 0
        disp('test_CDM_models passed')
    end
end
end
