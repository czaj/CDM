function nFail = test_CDM_gradients(verbose)
% test_CDM_gradients compares the analytical gradient of LL_CDM against central
% differences over the full grid of NB x NBtype x Zinf x Truncated x Censored x
% RealMin, where NBtype is 2 (NB2), 1 (NB1) or 3 (NB-P).
%
% Returns the number of unexpected failures. Combinations listed in KNOWN below
% are reported but not counted - they document open issues in the audit.

if nargin < 1 || isempty(verbose)
    verbose = 1;
end
cdm_test_paths;

% Open issues - reported as KNOWN, do not fail the suite.
% {NB, NBtype, Zinf, Truncated, Censored, id, note}
% Empty: every combination on the grid matches the numerical gradient, including
% NB1 and NB-P with censoring.
KNOWN = cell(0,7);

n = 2000;
NVarA = 3;
tol = 1e-4;

nFail = 0;
nKnown = 0;
nPass = 0;

if verbose
    fprintf('%-4s %-5s %-5s %-4s %-4s %-5s %13s %12s   %s\n', ...
        'NB','type','Zinf','Trun','Cens','RMin','max rel. err','sum LL','status');
end

for NBpair = [0 2; 1 2; 1 1; 1 3]' % NB and NBtype; NBtype is irrelevant for Poisson
    NB = NBpair(1); NBtype = NBpair(2);
    for Zinf = [0 1]
        for Truncated = [0 1 2]
            for Censored = [0 6]
                for RealMin = [0 1]

                    % zero inflation with zero truncation is not identified - skip
                    if Zinf == 1 && Truncated > 0
                        continue
                    end

                    rng(20260827); % same data for every cell of the grid

                    Xa = [ones(n,1),unifrnd(-1,1,n,1),unifrnd(0,2,n,1)];
                    beta = [1;-0.7;0.4];
                    Lam = exp(Xa*beta);

                    EstimOpt = struct('NB',NB,'Zinf',Zinf,'Truncated',Truncated, ...
                        'Censored',Censored,'NVarA',NVarA,'RealMin',RealMin,'NBtype',NBtype);

                    b = beta;
                    if NB == 1
                        Xnb = ones(n,1);
                        b = [b;0.2];
                        if NBtype == 3
                            b = [b;1.5]; % the power P is estimated
                        end
                        if NBtype == 1
                            th = Lam/0.8; % NB1: theta = lambda/alpha
                        elseif NBtype == 3
                            Ptrue = 1.5;
                            th = Lam.^(2-Ptrue)/0.8; % NB-P: theta = lambda^(2-P)/alpha
                        else
                            th = 2*ones(n,1); % NB2: theta constant
                        end
                        Y = nbinrnd(th,th./(th+Lam));
                    else
                        Xnb = zeros(n,0);
                        Y = poissrnd(Lam);
                    end
                    EstimOpt.NVarNB = size(Xnb,2);

                    if Zinf == 1
                        Xzinf = [ones(n,1),unifrnd(-1,1,n,1)];
                        b = [b;0.3;-0.2];
                        Y = Y.*binornd(1,0.7,n,1);
                    else
                        Xzinf = zeros(n,0);
                    end
                    EstimOpt.NVarZinf = size(Xzinf,2);

                    if Truncated > 0
                        Y = max(Y,1);
                    end
                    if Censored > 0
                        Y = min(Y,Censored);
                    end

                    [isKnown,auditId,note] = lookupKnown(KNOWN,NB,NBtype,Zinf,Truncated,Censored);
                    status = 'ok';
                    relErr = NaN;
                    sumLL = NaN;

                    try
                        [f,g] = LL_CDM(Y,Xa,Xnb,Xzinf,EstimOpt,b);
                        sumLL = -sum(f);
                        ga = sum(g,1)';

                        gn = zeros(numel(b),1);
                        for k = 1:numel(b)
                            h = 1e-6*max(1,abs(b(k)));
                            bp = b; bp(k) = bp(k)+h;
                            bm = b; bm(k) = bm(k)-h;
                            gn(k) = (sum(LL_CDM(Y,Xa,Xnb,Xzinf,EstimOpt,bp)) ...
                                   - sum(LL_CDM(Y,Xa,Xnb,Xzinf,EstimOpt,bm)))/(2*h);
                        end
                        relErr = max(abs(ga-gn)./max(1,abs(gn)));

                        if ~all(isfinite(f))
                            status = 'LL NOT FINITE';
                        elseif relErr > tol
                            status = 'GRAD MISMATCH';
                        end
                    catch ME
                        status = ['ERROR: ' ME.message];
                    end

                    if strcmp(status,'ok')
                        nPass = nPass + 1;
                        if isKnown
                            status = ['ok (' auditId ' appears fixed - update KNOWN)'];
                        end
                    elseif isKnown
                        nKnown = nKnown + 1;
                        status = ['KNOWN ' auditId ': ' status];
                    else
                        nFail = nFail + 1;
                        status = ['FAIL: ' status];
                    end

                    if verbose
                        fprintf('%-4d %-5d %-5d %-4d %-4d %-5d %13.3e %12.4f   %s\n', ...
                            NB,NBtype,Zinf,Truncated,Censored,RealMin,relErr,sumLL,status);
                        if isKnown && contains(status,'KNOWN')
                            fprintf('%56s %s\n','',note);
                        end
                    end

                end
            end
        end
    end
end

%% The censored cell far in the upper tail
% Observations at the censoring point with a small fitted mean - outliers with many
% trips. Value and gradient against the tail probability in closed form: gammainc for
% Poisson, betainc for the Negative Binomial (under stratification Y-1 has theta+1).
% The sums over k < C lose everything there: gradients of 1e15 and more where 29 is
% right, and under NB with stratification a log-probability stuck near -36 or -Inf.
Ct = 30;
XaT = [ones(6,1),[2.6;1.2;0;-1.5;-3;1]]; % lambda from 13 down to 0.05 at the censoring point
YT = [Ct;Ct;Ct;Ct;Ct;3];                 % the last row is below it
if verbose
    fprintf('\n%-4s %-5s %-4s %13s %13s   %s\n','NB','type','Trun','rel. err LL','rel. err g','censored cell in the tail');
end
for NBpair = [0 2; 1 2; 1 1; 1 3]'
    for Truncated = [0 1 2]
        EstimOpt = struct('NB',NBpair(1),'Zinf',0,'Truncated',Truncated,'Censored',Ct, ...
            'NVarA',2,'NVarNB',NBpair(1),'NVarZinf',0,'RealMin',0,'NBtype',NBpair(2));
        b = [0;1]; XnbT = zeros(6,0);
        if NBpair(1) == 1
            b = [b;log(0.5)]; XnbT = ones(6,1); %#ok<AGROW>
            if NBpair(2) == 3, b = [b;1.4]; end %#ok<AGROW>
        end
        status = 'ok';
        try
            [fT,gT] = LL_CDM(YT,XaT,XnbT,zeros(6,0),EstimOpt,b);
            ref = tailReference(b,XaT(1:5,:),NBpair(1),NBpair(2),Truncated,Ct);
            gRef = zeros(5,numel(b));
            for j = 1:numel(b)
                bp = b; bp(j) = bp(j)+1e-6; bm = b; bm(j) = bm(j)-1e-6;
                gRef(:,j) = (tailReference(bp,XaT(1:5,:),NBpair(1),NBpair(2),Truncated,Ct) - ...
                    tailReference(bm,XaT(1:5,:),NBpair(1),NBpair(2),Truncated,Ct))/2e-6;
            end
            errV = max(abs(fT(1:5)-ref)./abs(ref));
            errG = max(max(abs(gT(1:5,:)-gRef)./max(abs(gRef),1e-6)));
            if ~(isreal(fT) && all(isfinite(fT)) && errV < 1e-8 && errG < tol)
                status = 'FAIL';
            end
        catch ME
            errV = NaN; errG = NaN; status = ['FAIL: ' ME.message];
        end
        if strcmp(status,'ok'), nPass = nPass + 1; else, nFail = nFail + 1; end
        if verbose
            fprintf('%-4d %-5d %-4d %13.3e %13.3e   %s\n',NBpair(1),NBpair(2),Truncated,errV,errG,status);
        end
    end
end

%% The censored cell where its probability underflows
% With "365 trips or more" as the censoring point P(Y >= C) is below 1e-308 for a Poisson
% mean of 10 and less; its logarithm is an ordinary number. Value and gradient against the
% sum over k >= C in logs.
Ct = 365;
XaU = [ones(4,1),[2.3;0;-3;1]]; % lambda 10, 1 and 0.05 at the censoring point
YU = [Ct;Ct;Ct;3];              % the last row is below it
for NBpair = [0 2; 1 2; 1 1; 1 3]'
    for Truncated = [0 1 2]
        EstimOpt = struct('NB',NBpair(1),'Zinf',0,'Truncated',Truncated,'Censored',Ct, ...
            'NVarA',2,'NVarNB',NBpair(1),'NVarZinf',0,'RealMin',0,'NBtype',NBpair(2));
        b = [0;1]; XnbU = zeros(4,0);
        if NBpair(1) == 1
            b = [b;log(0.05)]; XnbU = ones(4,1); %#ok<AGROW>
            if NBpair(2) == 3, b = [b;1.4]; end %#ok<AGROW>
        end
        status = 'ok';
        try
            [fT,gT] = LL_CDM(YU,XaU,XnbU,zeros(4,0),EstimOpt,b);
            ref = logTailReference(b,XaU(1:3,:),NBpair(1),NBpair(2),Truncated,Ct);
            gRef = zeros(3,numel(b));
            for j = 1:numel(b)
                bp = b; bp(j) = bp(j)+1e-5; bm = b; bm(j) = bm(j)-1e-5;
                gRef(:,j) = (logTailReference(bp,XaU(1:3,:),NBpair(1),NBpair(2),Truncated,Ct) - ...
                    logTailReference(bm,XaU(1:3,:),NBpair(1),NBpair(2),Truncated,Ct))/2e-5;
            end
            errV = max(abs(fT(1:3)-ref)./abs(ref));
            errG = max(max(abs(gT(1:3,:)-gRef)./max(abs(gRef),1)));
            if ~(isreal(fT) && all(isfinite(fT)) && errV < 1e-9 && errG < tol)
                status = 'FAIL';
            end
        catch ME
            errV = NaN; errG = NaN; status = ['FAIL: ' ME.message];
        end
        if strcmp(status,'ok'), nPass = nPass + 1; else, nFail = nFail + 1; end
        if verbose
            fprintf('%-4d %-5d %-4d %13.3e %13.3e   %s\n',NBpair(1),NBpair(2),Truncated,errV,errG,status);
        end
    end
end

%% The Negative Binomial at a large theta
% Next to the Poisson boundary terms of the order theta*log(theta) cancel. The rounding
% errors are small, but the Hessian, a finite difference of the gradient, divides them by
% 1e-8. Reference without that cancellation: gamma(theta+k)/gamma(theta)/theta^k is the
% product of 1+j/theta over j < k, psi(theta+k)-psi(theta) the sum of 1/(theta+j).
th = exp(14.9); k = (0:40)'; j = (0:39)';
lnRatio = [0;cumsum(log1p(j/th))]; dPsi = [0;cumsum(1./(th+j))];
for Truncated = [0 1 2]
    status = 'ok'; errV = 0; errG = 0;
    EstimOpt = struct('NB',1,'Zinf',0,'Truncated',Truncated,'Censored',0, ...
        'NVarA',1,'NVarNB',1,'NVarZinf',0,'RealMin',0,'NBtype',2);
    for lam = [0.05 1 10]
        use = k > 0 | Truncated == 0; y = k(use); m = numel(y);
        ref = lnRatio(use) - gammaln(y+1) + y*log(lam) - (th+y)*log1p(lam/th);
        gRef = th*(dPsi(use) - log1p(lam/th) + (lam-y)/(th+lam)); % with respect to ln(theta) = -ln(alpha)
        if Truncated == 1
            p0 = exp(-th*log1p(lam/th));
            ref = ref - log(1-p0);
            gRef = gRef + p0/(1-p0)*th*(lam/(th+lam) - log1p(lam/th));
        elseif Truncated == 2
            ref = ref + log(y) - log(lam);
        end
        try
            [fT,gT] = LL_CDM(y,ones(m,1),ones(m,1),zeros(m,0),EstimOpt,[log(lam);-log(th)]);
            errV = max([errV;abs(-fT-ref)]); errG = max([errG;abs(gT(:,2)-gRef)]);
        catch ME
            status = ['FAIL: ' ME.message];
        end
    end
    if ~(errV < 1e-11 && errG < 1e-11), status = 'FAIL'; end
    if strcmp(status,'ok'), nPass = nPass + 1; else, nFail = nFail + 1; end
    if verbose
        fprintf('%-4d %-5d %-4d %13.3e %13.3e   %s\n',1,2,Truncated,errV,errG,status);
    end
end

%% Noise of the gradient, as the Hessian sees it
% fminunc differences the gradient with a step of 1.5e-8. Rounding errors divided by a small
% probability of the censored cell, or larger than the curvature with respect to ln(alpha), made
% the standard errors wrong: in an on-site sample one improbable respondent was enough.
% Reference: central differences of the same gradient with a step of 1e-4.
streamState = rng; rng(3,'twister')
m = 300; XaN = [ones(m,1),randn(m,1)]; lamN = exp(XaN*[0.6;0.5]);
for Truncated = [0 1 2]
    noise = 0; status = 'ok';
    for Ct = [0 4 15]
        YN = poissrnd(lamN) + (Truncated > 0);
        if Ct > 0, YN = min(YN,Ct); YN(1:10) = Ct; end
        for lnTheta = [3.4 5.2 7 9 14]
            for NBtype = [2 1]
                EstimOpt = struct('NB',1,'Zinf',0,'Truncated',Truncated,'Censored',Ct, ...
                    'NVarA',2,'NVarNB',1,'NVarZinf',0,'RealMin',0,'NBtype',NBtype);
                b = [0.6;0.5;-lnTheta]; Hf = zeros(3); Hc = zeros(3);
                try
                    for i = 1:3
                        e = double((1:3)' == i); h = sqrt(eps)*max(abs(b(i)),1); bp = b+h*e;
                        Hf(:,i) = (sumGrad(YN,XaN,EstimOpt,bp)-sumGrad(YN,XaN,EstimOpt,b))/(bp(i)-b(i));
                        Hc(:,i) = (sumGrad(YN,XaN,EstimOpt,b+1e-4*e)-sumGrad(YN,XaN,EstimOpt,b-1e-4*e))/2e-4;
                    end
                    s = 1./sqrt(diag(Hc(1:2,1:2))); % in units of the standard errors of beta
                    noise = max([noise;abs(Hf(1,2)-Hc(1,2))*s(1)*s(2);abs(Hf(1:2,3)-Hc(1:2,3)).*s;abs(Hf(3,3)-Hc(3,3))]);
                catch ME
                    status = ['FAIL: ' ME.message];
                end
            end
        end
    end
    if ~(noise < 1e-3), status = 'FAIL'; end
    if strcmp(status,'ok'), nPass = nPass + 1; else, nFail = nFail + 1; end
    if verbose
        fprintf('noise of the Hessian of NB models, truncation %d: %9.2e   %s\n',Truncated,noise,status);
    end
end
rng(streamState)

if verbose
    fprintf('\ntest_CDM_gradients: %d passed, %d known issues, %d failed\n',nPass,nKnown,nFail);
end
if nFail == 0 && verbose
    disp('test_CDM_gradients passed')
end
end


function [isKnown,auditId,note] = lookupKnown(KNOWN,NB,NBtype,Zinf,Truncated,Censored)
isKnown = false;
auditId = '';
note = '';
for i = 1:size(KNOWN,1)
    if KNOWN{i,1} == NB && KNOWN{i,2} == NBtype && KNOWN{i,3} == Zinf && ...
            KNOWN{i,4} == Truncated && KNOWN{i,5} == Censored
        isKnown = true;
        auditId = KNOWN{i,6};
        note = KNOWN{i,7};
        return
    end
end
end


function r = tailReference(b,Xa,NB,NBtype,Truncated,C)
% tailReference returns -log P(Y >= C) per row, in closed form.
lam = exp(Xa*b(1:2));
if NB == 0
    switch Truncated
        case 0, r = -log(gammainc(lam,C,'lower'));
        case 1, r = -log(gammainc(lam,C,'lower')) + log(-expm1(-lam));
        case 2, r = -log(gammainc(lam,C-1,'lower')); % Y-1 is Poisson
    end
    return
end
switch NBtype
    case 2, th = exp(-b(3))*ones(size(lam));
    case 1, th = lam*exp(-b(3));
    case 3, th = lam.^(2-b(4))*exp(-b(3));
end
x = lam./(th+lam);
switch Truncated
    case 0, r = -log(betainc(x,C,th));
    case 1, r = -log(betainc(x,C,th)) + log(-expm1(th.*log1p(-x)));
    case 2, r = -log(betainc(x,C-1,th+1)); % Y-1 is Negative Binomial with theta+1
end
end


function r = logTailReference(b,Xa,NB,NBtype,Truncated,C)
% logTailReference returns -log P(Y >= C) per row, summed over k >= C in logs.
eta = Xa*b(1:2); lam = exp(eta); r = zeros(size(eta));
k = C:C+3000;
for i = 1:numel(eta)
    if NB == 0
        logf = k*eta(i) - lam(i) - gammaln(k+1); logp0 = -lam(i);
    else
        switch NBtype
            case 2, th = exp(-b(3));
            case 1, th = lam(i)*exp(-b(3));
            case 3, th = lam(i)^(2-b(4))*exp(-b(3));
        end
        c = cumsum(log1p((0:k(end)-1)/th)); % log of gamma(th+k)/(gamma(th)*th^k)
        logf = c(k) + k*eta(i) - gammaln(k+1) - (th+k)*log1p(lam(i)/th); logp0 = -th*log1p(lam(i)/th);
    end
    if Truncated == 2, logf = logf + log(k) - eta(i); end % size-biased
    m = max(logf);
    r(i) = -m - log(sum(exp(logf-m)));
    if Truncated == 1, r(i) = r(i) + log(-expm1(logp0)); end
end
end


function g = sumGrad(Y,Xa,EstimOpt,b)
% sumGrad is the gradient that the optimizer is given: LL_CDM summed over the observations.
n = numel(Y);
[~,g] = LL_CDM(Y,Xa,ones(n,1),zeros(n,0),EstimOpt,b);
g = sum(g,1)';
end
