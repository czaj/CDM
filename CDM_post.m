function Results = CDM_post(Results,EstimOpt)
% CDM_post post-estimation results for a count data model: consumer surplus,
% average marginal effects, elasticities and the fit to the count distribution.
%
% Syntax:   Results = CDM_post(Results)
%           Results = CDM_post(Results,EstimOpt)
%
% Results must come from CDM or CDM_hurdle. The model is the one in Results; these four
% options can be set in the second argument, everything else in it is ignored (so that
% the EstimOpt of the estimation can be passed as it is, with NSim added):
%
%   NSim        number of Krinsky-Robb draws (default 1e3)
%   CIlevel     confidence level for the simulated intervals (default 0.95)
%   Display     0 to compute quietly
%   TC_par_index  index of the travel cost parameter (default: that of the model, set
%                 by the user or found by its name, see CDM); 0 skips consumer surplus
%
% Adds to Results:
%   EY          expected trips per observation, at the estimates
%   CS          consumer surplus per trip and per person, with delta-method and
%               Krinsky-Robb intervals, plus the sample aggregate:
%                 CS.PerTrip        [value, delta-method s.e., lower, median, upper]
%                 CS.PerPerson      [value, NaN, lower, median, upper]
%                 CS.PerTripFieller [lower, upper], the interval on beta inverted
%                 CS.EYmean, CS.EYsim  mean E[Y] and its [lower, median, upper]
%               lower, median and upper are Krinsky-Robb quantiles at CIlevel
%   Margins     effects on E[Y] averaged over the sample, with Krinsky-Robb standard
%               errors: [value, s.e.] per column of Xa, Margins.Names the labels
%                 Margins.AME         the derivative dE[Y]/dx
%                 Margins.Elasticity  the elasticity of E[Y], for positive variables
%                 Margins.Discrete    E[Y] at x = 1 less E[Y] at x = 0, for 0/1 variables
%   CountFit    observed against predicted count frequencies (k, Observed, Predicted)
%               and Pearson's statistic over the cells with an expected count of one or
%               more (Chi2), with df = cells-1 and its p-value (pValue)
%
% The effects are total effects. A variable moves in every equation that holds it: in the
% count equation, in the participation equation of a hurdle model (which holds all of Xa
% by default), in the zero-inflation equation and in the overdispersion equation. For a
% hurdle or a zero-inflated model, with P the probability of taking part (Cameron and
% Trivedi 2013, Regression Analysis of Count Data, ch. 3 and 4),
%   dE[Y]/dx = dP/dx * E[Y|taking part] + P * dE[Y|taking part]/dx
% A column of Xnb, Xzinf or Xh belongs to a column of Xa when it holds the same variable,
% if need be in another unit (a + c*x). Other functions of a variable - a square, a
% logarithm, an interaction, in Xa as well - stay where they are, and so do the other dummies
% of a set (regions, say): Margins.Discrete is not the change from one region to another. A
% variable that is not in Xa has no row in Margins.
%
% The degrees of freedom of the count fit do not fall with the number of parameters: these
% are estimated by maximum likelihood from the individual data, not from the frequencies.
% The statistic then lies between chi2(cells-1-k) and chi2(cells-1) (Chernoff and Lehmann
% 1954, Annals of Mathematical Statistics 25, 579-586), with covariates near the latter or
% below it. The p-value is that of chi2(cells-1), the conservative bound: a small one speaks
% against the model, a large one is weak evidence for it. For a test that takes the
% estimation into account (Andrews 1988) see Cameron and Trivedi (2013, sec. 5.3). With
% weights (INPUT.W) the statistic has no chi2 distribution.
%
% Consumer surplus per trip is -1/beta_tc (Hellerstein and Mendelsohn 1993). Per
% person it is E[Y]/(-beta_tc), where E[Y] follows the sampling scheme - see
% CDM_EY. Krinsky-Robb intervals are reported alongside the delta method because
% the delta method is unreliable for a ratio whose denominator is estimated. In the draws an
% equation that the data hardly identify is held at its estimate: the dispersion of a truncated
% model, or the zero inflation, when the standard error of ln(theta), or ln(q), is above one for
% the average observation. The simpler model is worth a test then (CDM_compare).
%
% See also CDM, CDM_EY, CDM_compare
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org
% Website: http://czaj.org/#

if nargin < 2 || isempty(EstimOpt)
    EstimOpt = struct();
end
EO = Results.EstimOpt;
% Not the options of the model (NB, Truncated, Zinf, Censored, probit, ...). An EstimOpt that says
% something else - set for the next model already, or as it was before CDM_hurdle set Truncated
% and Zinf - used to replace them, and the results were those of another model.
fn = {'NSim','CIlevel','Display','TC_par_index'};
for i = 1:numel(fn)
    if isfield(EstimOpt,fn{i})
        EO.(fn{i}) = EstimOpt.(fn{i});
    end
end
if ~isfield(EO,'NSim') || isempty(EO.NSim)
    EO.NSim = 1e3;
end
if ~isfield(EO,'CIlevel') || isempty(EO.CIlevel)
    EO.CIlevel = 0.95;
end
if ~isfield(EO,'Display')
    EO.Display = 1;
end
alpha = (1-EO.CIlevel)/2;

IN = Results.INPUT;
b = Results.bhat(:);
W = IN.W(:);
W = W/sum(W); % weights that average to one observation

if ~isfield(IN,'Xnb'),   IN.Xnb   = zeros(size(IN.Y,1),0); end
if ~isfield(IN,'Xzinf'), IN.Xzinf = zeros(size(IN.Y,1),0); end

%% Krinsky-Robb draws of the parameter vector

% Fixed seed, so the draws are reproducible across runs. The caller's stream is put
% back on exit - otherwise every random number drawn after CDM_post (the next
% replication of a simulation study, say) would restart from this seed. It is the stream
% object itself that is put back: rng(state) would install a copy, and a caller who works
% with a RandStream of his own (one substream per replication) would no longer reach it.
callerStream = RandStream.getGlobalStream;
putBack = onCleanup(@() RandStream.setGlobalStream(callerStream)); %#ok<NASGU>
rng(EO.NSim + 20260829,'twister');
V = Results.ihess;
V(~isfinite(V)) = 0;
V = (V+V')/2;
% Normal draws of ln(theta), and of the index of the inflation equation, make sense while their
% standard errors are small. The dispersion is hardly identified next to the Poisson boundary
% (counts without overdispersion) and in the log-series limit of a truncated sample with a long
% tail, the inflation probability q when there is no excess of zeros. The draws then range over
% many orders of magnitude (q: from zero to one), and with them E[Y] - which the data determine
% all the same. Such an equation is held at its estimate, see holdUnidentified.
A = []; % the Hessian, needed there for a robust covariance matrix
if isfield(EO,'RobustStd') && EO.RobustStd == 1
    A = zeros(numel(b));
    part = Results;
    if isfield(Results,'Count') % a hurdle model: the trips part, participation is never robust
        part = Results.Count;
    end
    if isfield(part,'hess')
        free = find(part.EstimOpt.BActive == 1);
        A(free,free) = part.hess;
    end
end
if EO.NB == 1 && EO.Truncated > 0 % otherwise E[Y] does not depend on the dispersion
    k = EO.NVarA+(1:EO.NVarNB);
    G = IN.Xnb; % gradient of -ln(theta)
    if isequal(EO.NBtype,3) % theta = lambda^(2-P)/alpha, the power P follows ln(alpha)
        k = [k,k(end)+1];
        G = [G,IN.Xa*b(1:EO.NVarA)];
    end
    V = holdUnidentified(V,k,G,W,A);
end
if EO.Zinf == 1
    k = numel(b)-EO.NVarZinf+1:numel(b);
    v = IN.Xzinf*b(k);
    if isfield(EO,'probit') && EO.probit == 1
        G = sqrt(2/pi)./erfcx(-v/sqrt(2)).*IN.Xzinf; % gradient of ln(q)
    else
        G = 1./(1+exp(v)).*IN.Xzinf;
    end
    V = holdUnidentified(V,k,G,W,A);
end
[L,p] = chol(V,'lower');
if p ~= 0
    L = chol(nearestSPD(V))'; % the form that nearestSPD tests; 'lower' can fail for the same matrix
end
Bsim = b + L*randn(numel(b),EO.NSim);

%% Expected trips and consumer surplus

Results.EY = CDM_EY(b,IN.Xa,IN.Xnb,IN.Xzinf,EO);

TCidx = 0;
if isfield(EO,'TC_par_index') && ~isempty(EO.TC_par_index)
    TCidx = EO.TC_par_index;
end

EYsim = zeros(EO.NSim,1);
CSsim = NaN(EO.NSim,2);
for r = 1:EO.NSim
    EYr = CDM_EY(Bsim(:,r),IN.Xa,IN.Xnb,IN.Xzinf,EO);
    EYsim(r) = W'*EYr;
    if TCidx > 0
        csTrip = -1/Bsim(TCidx,r);
        CSsim(r,:) = [csTrip, EYsim(r)*csTrip];
    end
end

Results.CS = struct();
Results.CS.EYmean = W'*Results.EY;
Results.CS.EYsim = quantile(EYsim,[alpha 0.5 1-alpha]);

if TCidx > 0 && TCidx <= EO.NVarA
    bTC = b(TCidx);
    seTC = sqrt(Results.ihess(TCidx,TCidx));
    csTrip = -1/bTC;
    csTripSE = sqrt(Results.ihess(TCidx,TCidx)/bTC^4); % delta method
    csPers = Results.CS.EYmean*csTrip;

    Results.CS.PerTrip = [csTrip, csTripSE, quantile(CSsim(:,1),[alpha 0.5 1-alpha])];
    Results.CS.PerPerson = [csPers, NaN, quantile(CSsim(:,2),[alpha 0.5 1-alpha])];
    % Inverting the confidence interval on beta is the exact interval for a ratio
    % with a constant numerator, i.e. what Fieller reduces to in this case.
    bCI = bTC + norminv([1-alpha alpha])*seTC;
    Results.CS.PerTripFieller = sort(-1./bCI); % -1/beta rises with beta, so a negative beta flips the ends
    Results.CS.Aggregate = sum(IN.W(:))*csPers/numel(IN.W); % per respondent, weighted
    Results.CS.TCname = char(EO.NamesA(TCidx));
end

%% Average marginal effects and elasticities on E[Y]

isConst = all(IN.Xa == IN.Xa(1,:),1);
okElast = all(IN.Xa > 0,1); % an elasticity is only meaningful for a strictly positive regressor
isDummy = all(IN.Xa == 0 | IN.Xa == 1,1) & ~isConst;
NVarA = EO.NVarA;
AMEsim = zeros(EO.NSim,NVarA);
ELAsim = zeros(EO.NSim,NVarA);
DISsim = NaN(EO.NSim,NVarA);
step = 1e-5*max(1,std(IN.Xa,0,1));

% E[Y] when variable j moves by h (one step for all, or one per observation), in all the
% equations that hold it. Moved in Xa alone, as it used to be, a variable that is in the
% participation or in the inflation equation as well keeps only a part of its effect.
inA = eye(NVarA);
inNB = zeros(NVarA,size(IN.Xnb,2));
inZinf = zeros(NVarA,size(IN.Xzinf,2));
for j = find(~isConst)
    inNB(j,:) = sameVariable(IN.Xa(:,j),IN.Xnb);
    inZinf(j,:) = sameVariable(IN.Xa(:,j),IN.Xzinf);
end
EYmoved = @(bb,j,h) CDM_EY(bb,IN.Xa+h*inA(j,:),IN.Xnb+h*inNB(j,:),IN.Xzinf+h*inZinf(j,:),EO);

for r = 1:EO.NSim
    br = Bsim(:,r);
    EYr = CDM_EY(br,IN.Xa,IN.Xnb,IN.Xzinf,EO);
    for j = 1:NVarA
        if isConst(j)
            AMEsim(r,j) = NaN; ELAsim(r,j) = NaN;
            continue
        end
        d = (EYmoved(br,j,step(j))-EYmoved(br,j,-step(j)))/(2*step(j));
        AMEsim(r,j) = W'*d;
        if okElast(j)
            ELAsim(r,j) = W'*(d.*IN.Xa(:,j)./EYr);
        else
            ELAsim(r,j) = NaN;
        end
        if isDummy(j)
            DISsim(r,j) = W'*(EYmoved(br,j,1-IN.Xa(:,j))-EYmoved(br,j,-IN.Xa(:,j)));
        end
    end
end

AME = zeros(NVarA,1); ELA = zeros(NVarA,1); DIS = NaN(NVarA,1);
EYb = Results.EY;
for j = 1:NVarA
    if isConst(j)
        AME(j) = NaN; ELA(j) = NaN;
        continue
    end
    d = (EYmoved(b,j,step(j))-EYmoved(b,j,-step(j)))/(2*step(j));
    AME(j) = W'*d;
    if okElast(j)
        ELA(j) = W'*(d.*IN.Xa(:,j)./EYb);
    else
        ELA(j) = NaN;
    end
    if isDummy(j)
        DIS(j) = W'*(EYmoved(b,j,1-IN.Xa(:,j))-EYmoved(b,j,-IN.Xa(:,j)));
    end
end

Results.Margins = struct('AME',[AME,std(AMEsim,0,1)'], ...
                         'Elasticity',[ELA,std(ELAsim,0,1)'], ...
                         'Discrete',[DIS,std(DISsim,0,1)'], ...
                         'Names',{EO.NamesA});

%% Fit to the count distribution

% P(Y = k) comes straight from the estimated likelihood, so every variant -
% truncation, stratification, censoring, zero inflation - is handled consistently.
isHurdle = isfield(EO,'Hurdle') && EO.Hurdle == 1;
kMin = double(EO.Truncated > 0 && ~isHurdle); % a hurdle model does predict zeros
kMax = max(IN.Y);
kk = kMin:kMax;
Pk = zeros(numel(kk),1);
EOk = EO;
if isHurdle % LL_CDM would apply inflation to a truncated density; P(0) = 1-P
    EOk.Zinf = 0;
    bzinf = b(end-EO.NVarZinf+1:end); % the participation block is last, also after the P of NB-P
    if isfield(EO,'probit') && EO.probit == 1
        Ppart = 1-normcdf(IN.Xzinf*bzinf);
    else
        Ppart = 1-1./(1+exp(-IN.Xzinf*bzinf));
    end
end
for i = 1:numel(kk)
    if isHurdle
        if kk(i) == 0
            Pk(i) = W'*(1-Ppart);
        else
            Pk(i) = W'*(Ppart.*exp(-LL_CDM(kk(i)*ones(size(IN.Y)),IN.Xa,IN.Xnb,IN.Xzinf,EOk,b)));
        end
    else
        Pk(i) = W'*exp(-LL_CDM(kk(i)*ones(size(IN.Y)),IN.Xa,IN.Xnb,IN.Xzinf,EO,b));
    end
end
nObs = numel(IN.Y);
Obs = zeros(numel(kk),1);
for i = 1:numel(kk)
    Obs(i) = sum(IN.W(IN.Y == kk(i)))/sum(IN.W);
end
Exp = Pk;
keep = Exp*nObs >= 1; % cells too thin for a chi-square contribution
chi2 = nObs*sum((Obs(keep)-Exp(keep)).^2./Exp(keep));
df = sum(keep)-1; % the parameters are not estimated from these frequencies, see the header
if df < 1
    df = NaN;
end

Results.CountFit = struct('k',kk(:),'Observed',Obs,'Predicted',Exp, ...
    'Chi2',chi2,'df',df,'pValue',1-chi2cdf(chi2,df));

%% Print

if EO.Display ~= 0
    fprintf('\n')
    cprintf('*Black','Post-estimation results \n')
    fprintf('%-30s%12.4f\n','Expected trips E[Y]:',Results.CS.EYmean)
    fprintf('%-30s%22s\n',sprintf('  simulated %g%% interval:',100*EO.CIlevel), ...
        sprintf('[%.4f, %.4f]',Results.CS.EYsim(1),Results.CS.EYsim(3)))

    if isfield(Results.CS,'PerTrip')
        fprintf('\n')
        cprintf('*Black','Consumer surplus \n')
        fprintf('%-30s%12s\n','travel cost variable:',Results.CS.TCname)
        fprintf('%-16s%12s%12s%22s%22s\n','','value','s.e.',sprintf('Krinsky-Robb %g%%',100*EO.CIlevel),'inverted CI on beta')
        fprintf('%-16s%12.4f%12.4f%22s%22s\n','per trip', ...
            Results.CS.PerTrip(1),Results.CS.PerTrip(2), ...
            sprintf('[%.3f, %.3f]',Results.CS.PerTrip(3),Results.CS.PerTrip(5)), ...
            sprintf('[%.3f, %.3f]',Results.CS.PerTripFieller(1),Results.CS.PerTripFieller(2)))
        fprintf('%-16s%12.4f%12s%22s\n','per person', ...
            Results.CS.PerPerson(1),'-', ...
            sprintf('[%.3f, %.3f]',Results.CS.PerPerson(3),Results.CS.PerPerson(5)))
    else
        fprintf('\n')
        cprintf(rgb('DarkOrange'),'Consumer surplus not reported - set EstimOpt.TC_par_index \n')
    end

    fprintf('\n')
    cprintf('*Black','Average marginal effects on E[Y] \n')
    fprintf('%-30s%12s%10s%12s%10s\n','var.','dE[Y]/dx','s.e.','elasticity','s.e.')
    for j = 1:NVarA
        if isnan(AME(j))
            continue
        end
        if isnan(ELA(j))
            fprintf('%-30s%12.4f%10.4f%12s%10s\n',char(EO.NamesA(j)),AME(j),Results.Margins.AME(j,2),'-','-')
        else
            fprintf('%-30s%12.4f%10.4f%12.4f%10.4f\n',char(EO.NamesA(j)), ...
            AME(j),Results.Margins.AME(j,2),ELA(j),Results.Margins.Elasticity(j,2))
        end
    end
    if any(isDummy)
        fprintf('%-30s%12s%10s\n','0/1 variables','0 -> 1','s.e.')
        for j = find(isDummy)
            fprintf('%-30s%12.4f%10.4f\n',char(EO.NamesA(j)),DIS(j),Results.Margins.Discrete(j,2))
        end
    end
    also = any(inNB,2) | any(inZinf,2);
    if any(also) % a hurdle model, say - a transformed copy of a variable would be missing here
        fprintf('in more than one equation, all counted: %s\n',strjoin(cellstr(EO.NamesA(also)),', '))
    end

    fprintf('\n')
    cprintf('*Black','Fit to the count distribution \n')
    fprintf('%-8s%14s%14s\n','y','observed','predicted')
    for i = 1:min(numel(kk),11)
        fprintf('%-8d%14.4f%14.4f\n',kk(i),Obs(i),Exp(i))
    end
    if numel(kk) > 11
        fprintf('%-8s%14.4f%14.4f\n',['>' num2str(kk(11))],sum(Obs(12:end)),sum(Exp(12:end)))
    end
    fprintf('%-8s%14s%14.4f  (df %d, p %.4f)\n','Pearson','chi2',chi2,df,Results.CountFit.pValue)
    fprintf('\n')
end
end


function c = sameVariable(x,X)
% sameVariable finds the columns of X that hold the variable x, if need be in another unit:
% a + c*x. It returns c for each column, 0 for the columns that hold something else.
dx = x-mean(x);
dX = X-mean(X,1);
c = (dx'*dX)/(dx'*dx);
c(max(abs(dX-dx*c),[],1) > 1e-6*max(abs(dX),[],1)) = 0;
end


function V = holdUnidentified(V,k,G,W,A)
% holdUnidentified holds the parameters k of one equation at their estimates in the draws when
% ln(theta), or ln(q), has a standard error above one for the average observation: theta or q
% itself is then smaller than its standard error. G is the gradient of ln(theta) or ln(q) with
% respect to the parameters k. (A negative variance, from a Hessian that is not positive
% definite, counts by its size.) The other parameters get the covariance matrix of the model in
% which these are fixed: from the inverse Hessian it is their covariance given these; a robust
% one is built again from the Hessian A, which is empty otherwise.
if ~(W'*sqrt(abs(sum((G*V(k,k)).*G,2))) > 1)
    return
end
others = setdiff(1:size(V,1),k);
if isempty(A)
    V(others,others) = V(others,others) - V(others,k)*pinv(V(k,k))*V(k,others);
elseif any(any(V(others,k)))
    others = others(any(A(others,:),2)); % not the parameters held fixed by BActive
    B = A*V*A;
    V(others,others) = A(others,others)\B(others,others)/A(others,others);
end
V(k,:) = 0;
V(:,k) = 0;
V = (V+V')/2;
end
