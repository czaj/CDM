function Results = CDM_hurdle(INPUT,Results_old,EstimOpt,OptimOpt)
% CDM_hurdle estimates a two-part (hurdle) count data model.
%
% Syntax:   Results = CDM_hurdle(INPUT,Results_old,EstimOpt,OptimOpt)
%
% The first part is a binary model of whether the respondent participates at all;
% the second is a zero-truncated count model for how many trips a participant
% takes. For recreation demand this is usually better motivated than zero
% inflation: not going at all is a different decision from deciding how often to
% go, rather than a hidden class.
%
% The log-likelihood separates,
%
%   LL = sum_{y=0} log(1-P) + sum_{y>0} [ log(P) + log f(y | y>0) ]
%
% and the two parts share no parameters, so each is maximised on its own and the
% information matrix is block diagonal. That is not a shortcut - it is what the
% model implies.
%
% INPUT:
%    Y, Xa, Xnb, W, MissingInd - as for CDM
%    Xh - covariates of participation; a constant is prepended. Defaults to Xa,
%         which is the usual specification
%
% EstimOpt:
%    NB, NBtype, Censored, weights and the estimation options behave as in CDM
%    and apply to the count part. Truncated is forced to 1 - that is the model.
%    probit - 1 for a probit participation equation, otherwise logit
%    NamesH - names of the participation covariates (without the constant)
%
% The result is shaped like a CDM result, with the participation equation stored
% in the zero-inflation slot (P = 1-q), so CDM_post and CDM_compare work on it
% unchanged. Expected trips are P*E[Y|Y>0], which is what CDM_EY already returns
% for this combination.
% The two parts are in Results.Binary and Results.Count (the latter a complete CDM
% result, with its diagnostics); Results.exitf holds both exit flags, participation
% first. The warning CDM:NotConverged covers both parts (Results.Binary.MaxNewtonStepSE,
% Results.Count.diagnostics.MaxNewtonStepSE). The participation equation is estimated on
% standardized covariates, so the unit of Xh does not matter; EstimOpt.eps and the other
% tolerances apply to the trips part only. Its standard errors are those of the observed
% Hessian at the estimates (with HessEstFix = 0 the one retained from the optimization);
% HessEstFix = 1 to 3 and RobustStd apply to the trips part only.
%
% See also CDM, CDM_post, CDM_compare, CDM_EY
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org
% Website: http://czaj.org/#

if nargin < 4
    error('Too few input arguments for CDM_hurdle(INPUT,Results_old,EstimOpt,OptimOpt)')
end
global B_backup B_backup_auto %#ok<GVMIS>
if ~isfield(EstimOpt,'Display')
    EstimOpt.Display = 1;
end

Y = INPUT.Y(:);
d = double(Y > 0); % participation indicator
n = numel(Y);

if isfield(INPUT,'Xh') && ~isempty(INPUT.Xh)
    Xh = INPUT.Xh;
else
    Xh = INPUT.Xa;
end
isConst = all(Xh == Xh(1,:),1);
Xh(:,isConst) = [];
Xh = [ones(n,1),Xh]; % the package owns the constant, as it does for Xnb and Xzinf
NVarH = size(Xh,2);

% Same design screen as CDM - the count part of a hurdle model reads its
% consumer surplus from one coefficient in exactly the same way - and the
% participation equation, with its constant.
EstimOptC = EstimOpt;
if isfield(EstimOpt,'NamesH') && ~isempty(EstimOpt.NamesH) && numel(cellstr(string(EstimOpt.NamesH))) == NVarH-1
    EstimOptC.NamesH = [{'Cons'};reshape(cellstr(string(EstimOpt.NamesH)),[],1)];
end
DesignCheck = CDM_checkdesign(INPUT,EstimOptC,Xh);

% Respondents: with NCT > 1 a respondent has several rows, and DataCleanCDM leaves one
% weight per respondent (cf. CDM)
NCTMiss = ones(n,1);
if isfield(EstimOpt,'NCTMiss') && sum(EstimOpt.NCTMiss(:)) == n
    NCTMiss = EstimOpt.NCTMiss(:);
end
resp = repelem((1:numel(NCTMiss))',NCTMiss); % the respondent of every row

if isfield(INPUT,'W') == 0 || isempty(INPUT.W)
    W = ones(n,1);
elseif numel(INPUT.W) == n
    W = INPUT.W(:);
elseif numel(INPUT.W) == numel(NCTMiss)
    W = INPUT.W(:);
    W = W(resp);
    W = n*W/sum(W);
    INPUT.W = W; % the trips part is given the rows of the participants below
else
    error('Incorrect size of the weights vector - expected %d (one per observation) or %d (one per respondent)',n,numel(NCTMiss))
end

useProbit = isfield(EstimOpt,'probit') && EstimOpt.probit == 1;

if EstimOpt.Display ~= 0
    disp(' ');
    disp('__________________________________________________________________________________________________________________');
    disp(' ');
    if useProbit
        disp('Estimating hurdle model: probit participation ...')
    else
        disp('Estimating hurdle model: logit participation ...')
    end
end

%% Part one - participation

Opt = optimoptions('fminunc','Algorithm','quasi-newton','GradObj','on', ...
    'Display','off','MaxIter',1e4,'MaxFunEvals',1e5);
dh0 = zeros(NVarH,1);
dh0(1) = log(max(mean(d),1e-3)/max(1-mean(d),1e-3)); % start at the observed share

% The stopping rules of fminunc are absolute for parameters below one: with an income in the
% thousands it stopped several standard errors short of the maximum. The equation is estimated
% on standardized columns, Xh*T, and its parameters are put back in the units of Xh.
T = diag([1,1./std(Xh(:,2:end),0,1)]);
T(1,2:end) = -mean(Xh(:,2:end),1)./std(Xh(:,2:end),0,1);
Xs = Xh*T;
[dhat,nLLh,exitH,~,gradH,hessH] = fminunc(@(D) binaryLL(D,d,Xs,W,useProbit),dh0,Opt);
if ~isfield(EstimOpt,'HessEstFix') || ~isequal(EstimOpt.HessEstFix,0) % evaluated anew at the estimates, as in the trips part
    hessH = hessianFromGradient(@(D) binaryGradient(D,d,Xs,W,useProbit),dhat);
end
dhat = T*dhat;

Results.DesignCheck = DesignCheck;
Results.Binary = struct();
Results.Binary.bhat = dhat;
Results.Binary.LL = -nLLh;
Results.Binary.exitf = exitH;
[ihessH,Results.Binary.HessDiagnostics] = hessianInverse(hessH,'hurdle participation');
Results.Binary.MaxNewtonStepSE = max(abs(ihessH*gradH)./sqrt(diag(ihessH))); % as CDM does for the trips part
if Results.Binary.MaxNewtonStepSE > 0.1
    warning('CDM:NotConverged',['hurdle participation: the reported estimates are not at the maximum of the log-likelihood - ', ...
        'a Newton step would still move a parameter by %.2g standard errors (largest absolute gradient %.3g, exit flag %d).'], ...
        Results.Binary.MaxNewtonStepSE,max(abs(gradH)),exitH);
end
ihessH = T*ihessH*T';
Results.Binary.ihess = (ihessH+ihessH')/2;
Results.Binary.std = sqrt(diag(Results.Binary.ihess));
Results.Binary.std(imag(Results.Binary.std) ~= 0) = NaN; % as in CDM: no standard error from a negative variance
Results.Binary.probit = useProbit;

%% Part two - trips, conditional on participating

INPUT2 = INPUT;
keep = d == 1;
flds = fieldnames(INPUT2);
for i = 1:numel(flds)
    tmp = INPUT2.(flds{i});
    if size(tmp,1) == n
        INPUT2.(flds{i}) = tmp(keep,:);
    end
end
if isfield(INPUT2,'Xh')
    INPUT2 = rmfield(INPUT2,'Xh');
end

EstimOpt2 = EstimOpt;
EstimOpt2.Truncated = 1;   % this is the model
EstimOpt2.Zinf = 0;
nPos = accumarray(resp(keep),1,[numel(NCTMiss),1]); % rows with at least one trip, per respondent
nPos = nPos(nPos > 0);
EstimOpt2.NP = numel(nPos);
EstimOpt2.NCT = 1;
EstimOpt2.NObs = sum(keep);
EstimOpt2.NCTMiss = nPos;
if isfield(INPUT2,'MissingInd')
    INPUT2.MissingInd = zeros(sum(keep),1);
end

% Constants-only model of the count part, for McFadden's pseudo-R2. The one that
% comes with Results_old (DataCleanCDM) was fitted to the whole sample, zeros
% included and without truncation - that is not the null of a zero-truncated count
% on the participants. It is re-estimated here the way DataCleanCDM does it.
Results_old2 = Results_old;
if isstruct(Results_old) && isfield(Results_old,'CDM0')
    INPUT_0 = struct('Y',INPUT2.Y,'Xa',ones(sum(keep),1));
    if isfield(INPUT2,'W')
        INPUT_0.W = INPUT2.W;
    end
    EstimOpt_0 = EstimOpt2;
    EstimOpt_0.ConstVarActive = 0;
    EstimOpt_0.BActive = [];
    EstimOpt_0.NVarA = 1;
    EstimOpt_0.Display = 0;
    if isfield(INPUT2,'Xnb') && ~isempty(INPUT2.Xnb)
        EstimOpt_0.NB = 1; % CDM estimates a Negative Binomial model whenever INPUT.Xnb is given
    end
    if isfield(EstimOpt_0,'NBtype') && isequal(EstimOpt_0.NBtype,3)
        EstimOpt_0.NBtype = 2; % alpha and P are not identified separately without covariates
    end
    OptimOpt_0 = optimoptions('fminunc');
    OptimOpt_0.Algorithm = 'quasi-newton';
    OptimOpt_0.GradObj = 'off';
    OptimOpt_0.Hessian = 'off';
    OptimOpt_0.Display = 'off';
    OptimOpt_0.FunValCheck= 'off';
    OptimOpt_0.Diagnostics = 'off';
    warnState = warning; % the null model is there for its log-likelihood alone
    warning('off','hessianDiagnostics:InformationMatrixEquality');
    warning('off','hessianInverse:IllConditioned');
    warning('off','hessianInverse:InvalidInference');
    backupKept = {B_backup,B_backup_auto}; % they are not meant for the null model, see DataCleanCDM
    B_backup = [];
    B_backup_auto = 'aside';
    try
        Results_old2.CDM0 = CDM(INPUT_0,[],EstimOpt_0,OptimOpt_0);
    catch ME % leave the session as it was
        B_backup = backupKept{1};
        B_backup_auto = backupKept{2};
        warning(warnState);
        rethrow(ME)
    end
    B_backup = backupKept{1};
    B_backup_auto = backupKept{2};
    warning(warnState);
end

% The trips parts of earlier hurdle models among the results: a second run of the same model
% goes on from the first one, as a second run of CDM does (see startFromBackup of Tools)
if isstruct(Results_old)
    for f = fieldnames(Results_old)'
        if isstruct(Results_old.(f{1})) && isfield(Results_old.(f{1}),'Count')
            Results_old2.(['Trips',num2str(numel(fieldnames(Results_old2)))]) = Results_old.(f{1}).Count;
        end
    end
end

% The trips part is estimated through CDM, which would save its table under the name of
% the plain model - POISS_results_<project>.xlsx, over the workbook of a Poisson model
% of the same project. It gets a name of its own, unless the user has chosen one.
if ~isfield(EstimOpt2,'OutputFilePrefix') || isempty(EstimOpt2.OutputFilePrefix)
    countTag = 'POISS';
    if (isfield(EstimOpt2,'NB') && isequal(EstimOpt2.NB,1)) || (isfield(INPUT2,'Xnb') && ~isempty(INPUT2.Xnb))
        countTag = 'NB';
        if isfield(EstimOpt2,'NBtype') && isequal(EstimOpt2.NBtype,1)
            countTag = 'NB1';
        elseif isfield(EstimOpt2,'NBtype') && isequal(EstimOpt2.NBtype,3)
            countTag = 'NBP';
        end
    end
    EstimOpt2.OutputFilePrefix = ['HURDLE_',countTag,'_results'];
    if isfield(EstimOpt2,'ProjectName') && ~isempty(EstimOpt2.ProjectName)
        EstimOpt2.OutputFilePrefix = [EstimOpt2.OutputFilePrefix,'_',char(string(EstimOpt2.ProjectName))];
    end
end

Results.Count = CDM(INPUT2,Results_old2,EstimOpt2,OptimOpt);

%% Assemble, in the shape of a CDM result

NVarA = Results.Count.EstimOpt.NVarA;
NVarNB = Results.Count.EstimOpt.NVarNB;

% P = 1-q, so storing -dhat in the zero-inflation slot makes q = 1-P
Results.bhat = [Results.Count.bhat; -dhat];
kCount = numel(Results.Count.bhat);
Results.ihess = zeros(kCount+NVarH);
Results.ihess(1:kCount,1:kCount) = Results.Count.ihess;
Results.ihess(kCount+1:end,kCount+1:end) = Results.Binary.ihess; % block diagonal by construction
Results.std = [Results.Count.std; Results.Binary.std]; % NaN for a parameter held fixed (BActive) or without one
Results.R = [Results.bhat,Results.std,pv(Results.bhat,Results.std)];

Results.LL = Results.Binary.LL + Results.Count.LL;
Results.exitf = [Results.Binary.exitf,Results.Count.exitf]; % participation, trips: both optimizations have to have ended well
Results.LLdetailed = zeros(n,1);
Ph = participationProb(dhat,Xh,useProbit);
Results.LLdetailed(~keep) = W(~keep).*log(max(1-Ph(~keep),realmin));
Results.LLdetailed(keep) = W(keep).*log(max(Ph(keep),realmin)) + Results.Count.LLdetailed;

EstimOpt.Truncated = 1;
EstimOpt.Zinf = 1;      % the participation equation lives in the inflation slot
EstimOpt.Hurdle = 1;
EstimOpt.NB = Results.Count.EstimOpt.NB;
EstimOpt.NBtype = Results.Count.EstimOpt.NBtype;
EstimOpt.Censored = Results.Count.EstimOpt.Censored;
EstimOpt.RealMin = Results.Count.EstimOpt.RealMin;
EstimOpt.NVarA = NVarA;
EstimOpt.NVarNB = NVarNB;
EstimOpt.NVarZinf = NVarH;
EstimOpt.NObs = n;
EstimOpt.Params = Results.Count.EstimOpt.Params + NVarH; % parameters held fixed (BActive) are not counted
EstimOpt.probit = useProbit;
EstimOpt.NamesA = Results.Count.EstimOpt.NamesA;
EstimOpt.NamesNB = Results.Count.EstimOpt.NamesNB;
EstimOpt.TC_par_index = Results.Count.EstimOpt.TC_par_index;

if isfield(EstimOpt,'NamesH') && ~isempty(EstimOpt.NamesH) && (isstring(EstimOpt.NamesH) || ischar(EstimOpt.NamesH))
    EstimOpt.NamesH = cellstr(EstimOpt.NamesH); % string array or char matrix
elseif isfield(EstimOpt,'NamesH') && iscell(EstimOpt.NamesH) && any(cellfun(@isstring,EstimOpt.NamesH(:)))
    EstimOpt.NamesH = cellfun(@(x) char(string(x)),EstimOpt.NamesH,'UniformOutput',false);
end
if isfield(EstimOpt,'NamesH') && ~isempty(EstimOpt.NamesH) && numel(EstimOpt.NamesH) == NVarH-1
    EstimOpt.NamesZinf = [{'Cons'};EstimOpt.NamesH(:)];
else
    EstimOpt.NamesZinf = [{'Cons'};cellstr(num2str((1:NVarH-1)'))];
end

INPUT.Xzinf = Xh;
XnbCount = Results.Count.INPUT.Xnb; % constant first; the count part only saw participants
if size(XnbCount,1) == n
    INPUT.Xnb = XnbCount;
elseif NVarNB > 1
    % Covariates of overdispersion: CDM_post and CDM_EY evaluate the count part for
    % every respondent, so they need the same columns for the whole sample. CDM
    % dropped the columns that are constant among the participants, hence 'keep'.
    XnbAll = INPUT.Xnb;
    XnbAll(:,all(XnbAll(keep,:) == XnbAll(find(keep,1),:),1)) = [];
    INPUT.Xnb = [ones(n,1),XnbAll];
elseif NVarNB > 0
    INPUT.Xnb = ones(n,1);
else
    INPUT.Xnb = zeros(n,0);
end
INPUT.W = W;
if EstimOpt.Censored > 0
    % As in CDM, the stored counts are the censored ones. CDM_post builds the observed
    % and the predicted frequencies from them, and with the raw counts it added the
    % probabilities of the counts above the censoring point to that of the censored cell.
    INPUT.Y = min(INPUT.Y,EstimOpt.Censored);
end

Results.INPUT = INPUT;
Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;
if isfield(Results.Count,'OutputFile') % the workbook written by the trips part, and the log
    Results.OutputFile = Results.Count.OutputFile;
    Results.OutputLog = Results.Count.OutputLog;
end

% constants-only hurdle, for McFadden's pseudo-R2
share = sum(W.*d)/sum(W);
LL0h = sum(W.*(d*log(max(share,realmin)) + (1-d)*log(max(1-share,realmin))));
if isfield(Results_old2,'CDM0') && isfield(Results_old2.CDM0,'LL')
    LL0 = LL0h + Results_old2.CDM0.LL;
    k = EstimOpt.Params;
    Results.stats = [Results.LL; LL0; 1-Results.LL/LL0; NaN; ...
        (2*k-2*Results.LL)/n; (log(n)*k-2*Results.LL)/n; n; EstimOpt.NP; k];
else
    Results.stats = [];
end

%% Print

if EstimOpt.Display ~= 0
    fprintf('\n')
    cprintf('*Black','Hurdle model \n')
    fprintf('%-30s%14s%12s%10s\n','','coef.','st.err.','p-value')
    cprintf('*Black','Participation \n')
    for i = 1:NVarH
        fprintf('%-30s%14.4f%12.4f%10.4f\n',char(EstimOpt.NamesZinf(i)), ...
            dhat(i),Results.Binary.std(i),pv(dhat(i),Results.Binary.std(i)))
    end
    cprintf('*Black','Trips, given participation \n')
    for i = 1:NVarA
        fprintf('%-30s%14.4f%12.4f%10.4f\n',char(EstimOpt.NamesA(i)), ...
            Results.Count.bhat(i),Results.Count.std(i),pv(Results.Count.bhat(i),Results.Count.std(i)))
    end
    for i = 1:NVarNB
        fprintf('%-30s%14.4f%12.4f%10s\n',['alpha: ' char(EstimOpt.NamesNB(i))], ...
            Results.Count.bhat(NVarA+i),Results.Count.std(NVarA+i),'-')
    end
    fprintf('\n')
    fprintf('%-30s%14.4f\n','LL participation:',Results.Binary.LL)
    fprintf('%-30s%14.4f\n','LL trips:',Results.Count.LL)
    fprintf('%-30s%14.4f\n','LL total:',Results.LL)
    if ~isempty(Results.stats)
        fprintf('%-30s%14.4f\n','McFadden pseudo-R2:',Results.stats(3))
        fprintf('%-30s%14.4f\n','AIC/n:',Results.stats(5))
    end
    fprintf('%-30s%14d\n','k (parameters):',EstimOpt.Params)
    fprintf('\n')
    if isfield(Results,'OutputFile') && exist('printOutputLinks','file') == 2
        printOutputLinks(Results.OutputFile,Results.OutputLog); % again, as the last lines of the output
    end
end
end


function P = participationProb(D,Xh,useProbit)
if useProbit
    P = normcdf(Xh*D);
else
    P = 1./(1+exp(-Xh*D));
end
P = min(max(P,realmin),1-eps);
end


function g = binaryGradient(D,d,Xh,W,useProbit)
[~,g] = binaryLL(D,d,Xh,W,useProbit);
end


function [nLL,g] = binaryLL(D,d,Xh,W,useProbit)
% Negative weighted log-likelihood of the participation equation, with gradient.
P = participationProb(D,Xh,useProbit);
nLL = -sum(W.*(d.*log(P) + (1-d).*log(1-P)));
if nargout > 1
    if useProbit
        dens = normpdf(Xh*D);
        res = dens.*(d-P)./(P.*(1-P));
    else
        res = d-P;
    end
    g = -(Xh'*(W.*res));
end
end
