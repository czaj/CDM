function nFail = test_CDM_post(verbose)
% test_CDM_post checks the post-estimation results: the expected-trip formulas
% behind consumer surplus, the recovery of consumer surplus on simulated data,
% and the model comparison tests.
%
% Returns the number of failures.

if nargin < 1 || isempty(verbose)
    verbose = 1;
end
cdm_test_paths;
cleanupOutput = onCleanup(@() cdm_test_outdir('remove')); %#ok<NASGU> the tests write to a temporary folder

global B_backup %#ok<GVMIS>

nFail = 0;
nPass = 0;

    function report(name,ok,detail)
        if ok
            nPass = nPass + 1; tag = 'ok';
        else
            nFail = nFail + 1; tag = 'FAIL';
        end
        if verbose
            fprintf('  %-6s %-46s %s\n',tag,name,detail);
        end
    end

if verbose
    fprintf('test_CDM_post\n');
end

%% CDM_EY against Monte Carlo, one variant at a time
% Constant lambda (and theta) so the sample mean of a large draw is the check.
rng(20260829)
m = 4e5;
lam = 2.3; th = 1.7;
Xa1 = ones(1,1); Xnb1 = ones(1,1);
E = struct('NVarA',1,'NVarNB',0,'NVarZinf',0,'NB',0,'Zinf',0,'Truncated',0);

    function checkEY(name,EstimOptCase,bvec,draw)
        Ehat = CDM_EY(bvec,Xa1,Xnb1,zeros(1,0),EstimOptCase);
        mc = mean(draw);
        rel = abs(Ehat-mc)/mc;
        report(name,rel < 0.01,sprintf('formula %.4f vs Monte Carlo %.4f (%.2f%%)',Ehat,mc,100*rel));
    end

% Poisson, no truncation
checkEY('E[Y] Poisson',E,log(lam),poissrnd(lam,m,1));

% Poisson, zero-truncated
Ep = E; Ep.Truncated = 1;
yt = poissrnd(lam,m,1);
while any(yt == 0), yt(yt == 0) = poissrnd(lam,sum(yt == 0),1); end
checkEY('E[Y|Y>0] zero-truncated Poisson',Ep,log(lam),yt);

% Poisson, endogenous stratification: Y-1 is Poisson
Ep2 = E; Ep2.Truncated = 2;
checkEY('E*[Y] stratified Poisson',Ep2,log(lam),poissrnd(lam,m,1)+1);

% Negative Binomial, no truncation
En = E; En.NB = 1; En.NVarNB = 1;
bn = [log(lam);-log(th)]; % theta = exp(-gamma)
checkEY('E[Y] Negative Binomial',En,bn,nbinrnd(th,th/(th+lam),m,1));

% NB, zero-truncated
En1 = En; En1.Truncated = 1;
yn = nbinrnd(th,th/(th+lam),m,1);
while any(yn == 0), yn(yn == 0) = nbinrnd(th,th/(th+lam),sum(yn == 0),1); end
checkEY('E[Y|Y>0] zero-truncated NB',En1,bn,yn);

% NB, endogenous stratification: size-biased, drawn by resampling with weight y
En2 = En; En2.Truncated = 2;
yb = nbinrnd(th,th/(th+lam),m,1);
idx = randsample(m,m,true,yb);
checkEY('E*[Y] stratified NB',En2,bn,yb(idx));

% Zero-inflated NB-P: the power P sits between the alpha block and the inflation
% block, so the inflation parameters have to be read past it
Pz = 1.3; qz = 0.3;
Ez = En; Ez.NBtype = 3; Ez.Zinf = 1; Ez.NVarZinf = 1;
thz = lam^(2-Pz)*th; % theta = lambda^(2-P)/alpha, with alpha = 1/th
bz = [log(lam);-log(th);Pz;log(qz/(1-qz))];
yz = nbinrnd(thz,thz/(thz+lam),m,1).*(rand(m,1) >= qz);
Ehat = CDM_EY(bz,Xa1,Xnb1,ones(1,1),Ez);
rel = abs(Ehat-mean(yz))/mean(yz);
report('E[Y] zero-inflated NB-P',rel < 0.01,sprintf('formula %.4f vs Monte Carlo %.4f (%.2f%%)',Ehat,mean(yz),100*rel));

% Zero-truncated NB next to the Poisson boundary: E[Y|Y>0] has to go to the Poisson
% value lambda/(1-exp(-lambda)) instead of losing its digits (or its sign) to rounding
lamSmall = exp(-15);
Eb = CDM_EY([log(lamSmall);-20],Xa1,Xnb1,zeros(1,0),En1);
Ep0 = lamSmall/(-expm1(-lamSmall));
report('E[Y|Y>0] zero-truncated NB at the Poisson boundary',abs(Eb-Ep0)/Ep0 < 1e-8, ...
    sprintf('formula %.10f vs Poisson limit %.10f',Eb,Ep0));

% also where alpha itself is zero in double precision (theta = Inf)
Ez0 = CDM_EY([0;-800],Xa1,Xnb1,zeros(1,0),En1);
report('E[Y|Y>0] zero-truncated NB at ln(alpha) = -800',abs(Ez0-1/(-expm1(-1))) < 1e-12, ...
    sprintf('formula %.10f vs Poisson limit %.10f',Ez0,1/(-expm1(-1))));

%% Marginal effects on E[Y]
% A variable has to move in every equation that holds it. E[Y] is computed here from the
% probability functions, for parameters that are set and not estimated.
rng(4242)
m = 120;
Xm = [ones(m,1),unifrnd(5,40,m,1),unifrnd(1,4,m,1),double(rand(m,1) < 0.4)]; % the last one is a dummy
bA = [1.2;-0.04;0.2;0.35];
Em = struct('NVarA',4,'NVarNB',0,'NVarZinf',0,'NB',0,'NBtype',2,'Zinf',0,'Truncated',0,'Censored',0, ...
    'RealMin',0,'Display',0,'TC_par_index',2,'NamesA',{{'Cons';'Travel cost';'Income';'Member'}});
hurdleOpt = struct('Zinf',1,'Truncated',1,'Hurdle',1); bH = -[0.8;-0.03;0.3;0.4]; % P = 1-q
variants = { ... name, options, Xnb, Xzinf, parameters
    'Poisson',struct(),zeros(m,0),zeros(m,0),bA; ...
    'hurdle Poisson, logit, default Xh',hurdleOpt,zeros(m,0),Xm,[bA;bH]; ...
    'hurdle NB2, probit, Xh in other units',mergeOpt(hurdleOpt,struct('NB',1,'probit',1)),ones(m,1),[ones(m,1),Xm(:,2)/100,1-Xm(:,4)],[bA;-0.5;-[0.2;-1.5;-0.3]]; ...
    'zero-inflated Poisson',struct('Zinf',1),zeros(m,0),Xm(:,[1 2 4]),[bA;-1;0.03;-0.5]; ...
    'zero-truncated NB2, variables in Xnb',struct('NB',1,'Truncated',1),Xm(:,[1 3 4]),zeros(m,0),[bA;-1;0.4;0.5]; ...
    'on-site NB1, variables in Xnb',struct('NB',1,'NBtype',1,'Truncated',2),Xm(:,[1 3 4]),zeros(m,0),[bA;-1;0.4;0.5]};

    function S = mergeOpt(S,T)
        for name = fieldnames(T)', S.(name{1}) = T.(name{1}); end
    end

    function E = meanOf(b,E1,X,Xnb1,Xz1)
        % E[Y] summed over the probabilities of 0, 1, 2, ...
        lam1 = exp(X*b(1:4)); kk = 0:600; % long enough for the heaviest tail here
        if E1.NB == 1
            th1 = exp(-Xnb1*b(4+(1:E1.NVarNB))); if E1.NBtype == 1, th1 = th1.*lam1; end
            f = nbinpdf(repmat(kk,m,1),repmat(th1,1,numel(kk)),repmat(th1./(th1+lam1),1,numel(kk)));
        else
            f = poisspdf(repmat(kk,m,1),repmat(lam1,1,numel(kk)));
        end
        switch E1.Truncated
            case 0, E = f*kk';
            case 1, E = (f*kk')./(1-f(:,1));
            case 2, E = (f*(kk.^2)')./(f*kk');
        end
        if E1.Zinf == 1
            v = Xz1*b(4+E1.NVarNB+1:end);
            if isfield(E1,'probit'), E = normcdf(-v).*E; else, E = E./(1+exp(v)); end
        end
    end

for q = 1:size(variants,1)
    ok = false; detail = '';
    try
        E1 = mergeOpt(Em,variants{q,2}); Xnb1 = variants{q,3}; Xz1 = variants{q,4}; b1 = variants{q,5};
        E1.NVarNB = size(Xnb1,2); E1.NVarZinf = size(Xz1,2); E1.Params = numel(b1);
        V1 = 1e-6*eye(numel(b1));
        R1 = struct('bhat',b1,'ihess',V1,'EstimOpt',E1, ...
            'INPUT',struct('Y',mod((1:m)',5)+1,'Xa',Xm,'Xnb',Xnb1,'Xzinf',Xz1,'W',ones(m,1)));
        R1 = CDM_post(R1,struct('NSim',500));
        own = NaN(4,4); % derivative, elasticity, 0 -> 1, delta-method s.e. of the derivative
        for j = 2:4
            sNB = 0*Xnb1(1,:); sZ = 0*Xz1(1,:); % how the other matrices follow variable j
            for c = 1:numel(sNB), if isequal(Xnb1(:,c),Xm(:,j)), sNB(c) = 1; end, end
            for c = 1:numel(sZ)
                if isequal(Xz1(:,c),Xm(:,j)), sZ(c) = 1; elseif isequal(Xz1(:,c),Xm(:,j)/100), sZ(c) = 1/100; elseif isequal(Xz1(:,c),1-Xm(:,j)), sZ(c) = -1; end
            end
            EYat = @(b,h) meanOf(b,E1,Xm+h*((1:4) == j),Xnb1+h*sNB,Xz1+h*sZ);
            dEY = @(b) (EYat(b,1e-4)-EYat(b,-1e-4))/2e-4;
            own(j,1) = mean(dEY(b1));
            if all(Xm(:,j) > 0), own(j,2) = mean(dEY(b1).*Xm(:,j)./EYat(b1,0)); end
            if j == 4, own(j,3) = mean(EYat(b1,1-Xm(:,j))-EYat(b1,-Xm(:,j))); end
            J = zeros(1,numel(b1));
            for c = 1:numel(b1), e = zeros(numel(b1),1); e(c) = 1e-4; J(c) = (mean(dEY(b1+e))-mean(dEY(b1-e)))/2e-4; end
            own(j,4) = sqrt(J*V1*J');
        end
        got = [R1.Margins.AME(:,1),R1.Margins.Elasticity(:,1),R1.Margins.Discrete(:,1),R1.Margins.AME(:,2)];
        rel = max(abs(got./own-1),[],1); % NaN where neither is defined
        ok = isequal(isnan(got(2:4,:)),isnan(own(2:4,:))) && all(rel(1:3) < 1e-5) && rel(4) < 0.15;
        detail = sprintf('dE[Y]/dcost %.4f (own %.4f), member 0 -> 1 %.4f (%.4f), s.e. within %.0f%%',got(2,1),own(2,1),got(4,3),own(4,3),100*rel(4));
    catch ME
        detail = ME.message;
    end
    report(['effects on E[Y]: ' variants{q,1}],ok,detail);
end

% Equations that the data hardly identify. Normal draws of ln(alpha), or of the index of the inflation
% equation, with a standard error of 2, 10 or 1000 range over many orders of magnitude, and with them E[Y]:
% surplus per person of an on-site sample [61.6, 7e135]. The covariance matrices are the
% inverted information matrices of the models at the parameters below.
ok = false; detail = '';
try
    Eb1 = mergeOpt(Em,struct('Truncated',2,'Params',4)); Eb2 = mergeOpt(Eb1,struct('NB',1,'NVarNB',1,'Params',5));
    INb = struct('Y',mod((1:m)',5)+1,'Xa',Xm,'Xnb',zeros(m,0),'Xzinf',zeros(m,0),'W',ones(m,1));
    Vb = diag([4e-3,4e-6,4e-4,4e-3]);
    Rb1 = CDM_post(struct('bhat',bA,'ihess',Vb,'EstimOpt',Eb1,'INPUT',INb),struct('NSim',2000));
    INb.Xnb = ones(m,1); far = zeros(2,3); sLn = [431,8,2.5]; gLn = [-14.8,-5.8,-4.8];
    for q = 1:3 % next to the Poisson boundary the intervals are those of the Poisson model
        Rb2 = CDM_post(struct('bhat',[bA;gLn(q)],'ihess',blkdiag(Vb,sLn(q)^2),'EstimOpt',Eb2,'INPUT',INb),struct('NSim',2000));
        far(1,q) = max(abs(Rb2.CS.PerPerson([1 3 5])./Rb1.CS.PerPerson([1 3 5])-1));
        far(2,q) = max(abs(Rb2.Margins.AME(2:4,2)./Rb1.Margins.AME(2:4,2)-1));
    end
    ok = all(far(1,:) < 0.05) && all(far(2,:) < 0.15);
    detail = sprintf('surplus per person within %.1f%% of the Poisson interval, s.e. within %.0f%%',100*max(far(1,:)),100*max(far(2,:)));
catch ME
    detail = ME.message;
end
report('intervals of an NB model at the Poisson boundary',ok,detail);

ok = false; detail = '';
try
    % the log-series limit: only alpha*lambda is identified, the constant and ln(alpha) move in opposite directions
    Eb3 = mergeOpt(Eb2,struct('Truncated',1)); w = [1;0;0;0;-1];
    Vl = blkdiag(Vb,1e-4)+12^2*(w*w');
    Rl = CDM_post(struct('bhat',[bA-[9;0;0;0];9],'ihess',Vl,'EstimOpt',Eb3,'INPUT',INb),struct('NSim',2000));
    relS = Rl.CS.PerPerson([3 5])/Rl.CS.PerPerson(1);
    % zero inflation without an excess of zeros: q = 0.003 with a standard error of 0.012
    Ez1 = mergeOpt(Em,struct('Zinf',1,'NVarZinf',1,'Params',5)); Ez0 = mergeOpt(Em,struct('Params',4));
    INz = struct('Y',mod((1:m)',5),'Xa',Xm,'Xnb',zeros(m,0),'Xzinf',ones(m,1),'W',ones(m,1));
    Rz1 = CDM_post(struct('bhat',[bA;-5.8],'ihess',blkdiag(Vb,4^2),'EstimOpt',Ez1,'INPUT',INz),struct('NSim',2000));
    Rz0 = CDM_post(struct('bhat',bA,'ihess',Vb,'EstimOpt',Ez0,'INPUT',setfield(INz,'Xzinf',zeros(m,0))),struct('NSim',2000)); %#ok<SFLD>
    relZ = max(abs(Rz1.CS.PerPerson([3 5])./Rz0.CS.PerPerson([3 5])-1));
    % the same with a robust covariance matrix, whose scores are correlated: it has to be the
    % sandwich of the model without inflation
    Hr = blkdiag(inv(Vb),1/16); Hr(1,5) = 0.2; Hr(5,1) = 0.2; Sr = 2*Hr; Sr(1,5) = 0.9*sqrt(Sr(1,1)*Sr(5,5)); Sr(5,1) = Sr(1,5);
    Er = mergeOpt(Ez1,struct('RobustStd',1,'BActive',ones(1,5)));
    Rr1 = CDM_post(struct('bhat',[bA;-5.8],'ihess',Hr\Sr/Hr,'hess',Hr,'EstimOpt',Er,'INPUT',INz),struct('NSim',2000));
    Rr0 = CDM_post(struct('bhat',bA,'ihess',2*Vb,'EstimOpt',Ez0,'INPUT',setfield(INz,'Xzinf',zeros(m,0))),struct('NSim',2000)); %#ok<SFLD>
    relZ = max([relZ,abs(Rr1.CS.PerPerson([3 5])./Rr0.CS.PerPerson([3 5])-1)]);
    % a dispersion that is identified takes part in the draws as before
    Vo = blkdiag(Vb,0.3^2); Ro = CDM_post(struct('bhat',[bA;-0.7],'ihess',Vo,'EstimOpt',Eb2,'INPUT',INb),struct('NSim',2000));
    s0 = rng; rng(2000+20260829,'twister'); B = [bA;-0.7]+chol(Vo,'lower')*randn(5,2000); rng(s0);
    own = quantile(mean(1+exp(Xm*B(1:4,:)).*(1+exp(B(5,:))),1)./(-B(2,:)),[0.025 0.975]);
    ok = relS(1) > 0.8 && relS(2) < 1.3 && relZ < 0.015 && max(abs(Ro.CS.PerPerson([3 5])./own-1)) < 1e-10;
    detail = sprintf('log-series: %.2f to %.2f of the estimate; no excess of zeros: within %.1f%% of the Poisson interval',relS,100*relZ);
catch ME
    detail = ME.message;
end
report('intervals with a hardly identified equation',ok,detail);

%% Consumer surplus recovered on simulated data
rng(777)
n = 4000;
Xa = [ones(n,1),unifrnd(5,50,n,1),unifrnd(-1,1,n,1)];
beta = [1.8;-0.05;0.3];
Lam = exp(Xa*beta);
csTrue = -1/beta(2);

ok = true; detail = '';
try
    B_backup = [];
    clear INPUT EstimOpt
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0;
    EstimOpt.NamesA = {'Cons';'Travel cost';'Income'};
    EstimOpt.TC_par_index = 2;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    OO.Display = 'off'; OO.OutputFcn = [];
    R = CDM(IN,Res,EO,OO);
    R.EstimOpt.Display = 0;
    R = CDM_post(R,struct('NSim',300,'Display',0));

    eyTrue = mean(Lam);
    inTrip = csTrue >= R.CS.PerTrip(3) && csTrue <= R.CS.PerTrip(5);
    inPers = eyTrue*csTrue >= R.CS.PerPerson(3) && eyTrue*csTrue <= R.CS.PerPerson(5);
    inEY = eyTrue >= R.CS.EYsim(1) && eyTrue <= R.CS.EYsim(3);
    ok = inTrip && inPers && inEY;
    detail = sprintf('CS/trip %.2f (true %.2f), CS/person %.2f (true %.2f), E[Y] %.3f (true %.3f)', ...
        R.CS.PerTrip(1),csTrue,R.CS.PerPerson(1),eyTrue*csTrue,R.CS.EYmean,eyTrue);
    Rpoiss = R;
catch ME
    ok = false; detail = ME.message; Rpoiss = [];
end
report('consumer surplus inside the 95% interval',ok,detail);

% the predicted count distribution must integrate to one
ok = false; detail = '';
if ~isempty(Rpoiss)
    tot = sum(Rpoiss.CountFit.Predicted);
    ok = abs(tot-1) < 0.02;
    detail = sprintf('predicted frequencies sum to %.4f',tot);
end
report('predicted count distribution sums to one',ok,detail);

% CDM_post seeds its Krinsky-Robb draws; the caller's random stream must come back untouched
ok = false; detail = '';
if ~isempty(Rpoiss)
    try
        stateBefore = rng; % no reseeding here: the checks below keep their own draws
        % another NSim than above: the stream was left in the state that NSim = 300 leads
        % to, and seeding it the same way again would end in that very state
        Rrep = CDM_post(Rpoiss,struct('NSim',250,'Display',0));
        stateAfter = rng;
        Rrep2 = CDM_post(Rpoiss,struct('NSim',250,'Display',0));
        ok = isequal(stateBefore,stateAfter) && isequal(Rrep.CS.PerTrip,Rrep2.CS.PerTrip);
        detail = sprintf('stream restored %d, same intervals on a second call %d', ...
            isequal(stateBefore,stateAfter),isequal(Rrep.CS.PerTrip,Rrep2.CS.PerTrip));
    catch ME
        detail = ME.message;
    end
end
report('CDM_post leaves the caller''s random stream alone',ok,detail);

% ... and it is the caller's stream object that comes back, not a copy of its state: a
% simulation that draws every replication from a substream of its own stream keeps it
ok = false; detail = '';
if ~isempty(Rpoiss)
    own = RandStream('mrg32k3a','Seed',5);
    suiteStream = RandStream.setGlobalStream(own);
    try
        own.Substream = 3;
        expected = rand(1,2); % the first two draws of substream 3
        own.Substream = 3;
        first = rand;
        CDM_post(Rpoiss,struct('NSim',50,'Display',0));
        second = rand;
        same = RandStream.getGlobalStream == own;
        own.Substream = 4; next = rand; % the caller moves on: the global stream has to follow
        own.Substream = 4; ok = same && isequal([first,second],expected) && next == rand(own) && own.Substream == 4;
        detail = sprintf('same stream object %d, draws of substream 3 unbroken %d',same,isequal([first,second],expected));
    catch ME
        detail = ME.message;
    end
    RandStream.setGlobalStream(suiteStream);
end
report('CDM_post puts back a RandStream of the caller',ok,detail);

% the printed intervals carry the confidence level that was asked for
ok = false; detail = '';
if ~isempty(Rpoiss)
    txt = evalc('CDM_post(Rpoiss,struct(''NSim'',50,''CIlevel'',0.9,''Display'',1));');
    ok = contains(txt,'simulated 90% interval') && contains(txt,'Krinsky-Robb 90%') && ~contains(txt,'95%');
    detail = sprintf('90%% in the labels %d',ok);
end
report('CDM_post labels the intervals with CIlevel',ok,detail);

% A covariance matrix that is not positive definite is replaced by the nearest one that is. The
% factorization of that one could still fail: "Matrix must be positive definite".
ok = false; detail = '';
streamState = rng; rng(77,'twister')
try
    nStop = 0; nNot = 0;
    for q = 1:80
        [Qr,~] = qr(randn(4)); Vq = Qr*diag(10.^(-2-4*rand(4,1)).*[1;1;1;-1])*Qr'; Vq = (Vq+Vq')/2;
        [~,p] = chol(Vq); nNot = nNot+(p > 0);
        try
            CDM_post(struct('bhat',bA,'ihess',Vq,'EstimOpt',Eb1,'INPUT',setfield(INb,'Xnb',zeros(m,0))),struct('NSim',2)); %#ok<SFLD>
        catch
            nStop = nStop+1;
        end
    end
    ok = nStop == 0 && nNot == 80;
    detail = sprintf('%d matrices that are not positive definite, %d stopped',nNot,nStop);
catch ME
    detail = ME.message;
end
rng(streamState)
report('covariance matrix that is not positive definite',ok,detail);

%% Size of the count-fit test
% The model is right in every sample, so the test should reject it in 5 percent of them, or
% less (it is conservative). A degree of freedom less for every parameter, as it used to be,
% rejected this model in three samples out of four.
ok = false; detail = '';
streamState = rng; rng(20261225)
try
    nRep = 40; nS = 500; pFit = NaN(nRep,1); dfFit = pFit;
    XS = [ones(nS,1),randn(nS,7)]; bS = [0.8;0.2*(-0.8).^(0:6)'];
    for q = 1:nRep
        B_backup = [];
        [IN,Res,EO,OO] = cdm_test_clean(struct('Xa',XS,'Y',poissrnd(exp(XS*bS))),struct('NP',nS,'NCT',1,'Display',0));
        OO.Display = 'off'; OO.OutputFcn = [];
        Rs = CDM_post(CDM(IN,Res,EO,OO),struct('NSim',2));
        pFit(q) = Rs.CountFit.pValue; dfFit(q) = Rs.CountFit.df-(sum(Rs.CountFit.Predicted*nS >= 1)-1);
    end
    ok = mean(pFit < 0.05) <= 0.15 && all(dfFit == 0);
    detail = sprintf('a correct model with 8 parameters is rejected in %d of %d samples',sum(pFit < 0.05),nRep);
catch ME
    detail = ME.message;
end
rng(streamState) % the checks below keep their own draws
report('count-fit test does not reject correct models',ok,detail);

%% Model comparison
ok = true; detail = '';
try
    B_backup = [];
    clear INPUT EstimOpt
    th2 = 1.5;
    INPUT.Xa = Xa; INPUT.Y = nbinrnd(th2,th2./(th2+Lam)); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0;
    EstimOpt.NamesA = {'Cons';'Travel cost';'Income'};

    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    OO.Display = 'off'; OO.OutputFcn = [];
    Rp = CDM(IN,Res,EO,OO);

    B_backup = [];
    EstimOpt.NB = 1;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    OO.Display = 'off'; OO.OutputFcn = [];
    Rn = CDM(IN,Res,EO,OO);

    T = CDM_compare(Rp,Rn,0);
    ok = T.pValue < 0.01 && contains(T.type,'boundary-corrected');
    detail = sprintf('LR %.1f, p %.2g on overdispersed data',T.statistic,T.pValue);
catch ME
    ok = false; detail = ME.message;
end
report('LR test detects overdispersion',ok,detail);

% Poisson against NB models that add more than ln(alpha): regressors in the mean, covariates
% of overdispersion, the power P. The test used one degree of freedom for all of them.
ok = false; detail = '';
streamState = rng; rng(202)
try
    nC = 1200; XC = [ones(nC,1),5+45*rand(nC,1),randn(nC,2)];
    YC = poissrnd(exp(XC*[1.5;-0.03;0.2;0.15])); % no overdispersion
    base = struct('NP',nC,'NCT',1,'Display',0); nb = {'NB',1};
    fits = { ... regressors, covariates of overdispersion, options
        XC(:,1:2),[],{}; XC,[],{}; XC,[],nb; XC,XC(:,3:4),nb; XC,[],[nb,{'NBtype',1}]; XC,[],[nb,{'NBtype',3}]};
    F = cell(1,6); w0 = warning('off','all');
    for q = 1:6
        B_backup = []; EO = base; IN = struct('Xa',fits{q,1},'Y',YC);
        for c = 1:2:numel(fits{q,3}), EO.(fits{q,3}{c}) = fits{q,3}{c+1}; end
        if ~isempty(fits{q,2}), IN.Xnb = fits{q,2}; end
        [IN,Res,EO,OO] = cdm_test_clean(IN,EO);
        OO.Display = 'off'; OO.OutputFcn = [];
        F{q} = CDM(IN,Res,EO,OO);
    end
    warning(w0);
    T1 = CDM_compare(F{2},F{3},0); T2 = CDM_compare(F{2},F{5},0); % NB2, NB1
    T3 = CDM_compare(F{1},F{3},0); % two regressors more
    T4 = CDM_compare(F{2},F{4},0); T5 = CDM_compare(F{2},F{6},0); % Xnb, NB-P
    pOwn = 0.5*(1-chi2cdf(T3.statistic,2))+0.5*(1-chi2cdf(T3.statistic,3));
    try, CDM_compare(F{2},CDM_compareStub(F{1}),0); refused = false; catch, refused = true; end
    ok = T1.df == 1 && T2.df == 1 && T1.pValue > 0.05 && contains(T1.conclusion,'Poisson is adequate') && ...
        T3.df == 3 && abs(T3.pValue-pOwn) < 1e-12 && T3.pValue < 0.01 && ~startsWith(T3.conclusion,'overdispersion') && ...
        T4.df == 3 && isnan(T4.pValue) && T5.df == 2 && isnan(T5.pValue) && refused;
    detail = sprintf('two regressors more: LR %.1f, df %d; two covariates in Xnb: LR %.2f, df %d, p %g; NB-P: df %d, p %g', ...
        T3.statistic,T3.df,T4.statistic,T4.df,T4.pValue,T5.df,T5.pValue);
catch ME
    detail = ME.message;
end
rng(streamState)
report('LR test of Poisson against larger NB models',ok,detail);

% the log-likelihoods are printed in the order of the arguments, not by size
ok = false; detail = '';
try
    big = Rn; big.LL = Rp.LL-1; % a model that failed to converge, say
    txt = evalc('CDM_compare(Rp,big);');
    ok = ~isempty(regexp(txt,sprintf('LL restricted: +%.4f\\s+LL unrestricted: +%.4f',Rp.LL,big.LL),'once'));
    detail = sprintf('restricted %.4f, unrestricted %.4f',Rp.LL,big.LL);
catch ME
    detail = ME.message;
end
report('CDM_compare says which log-likelihood is which',ok,detail);

% Voung: on data with a genuine excess of zeros, the zero-inflated model must win
ok = true; detail = '';
try
    B_backup = [];
    clear INPUT EstimOpt
    Xz = unifrnd(-1,1,n,1); % covariates only - CDM prepends the constant
    q = 1./(1+exp(-[ones(n,1),Xz]*[0.3;-0.8]));
    INPUT.Xa = Xa; INPUT.Y = poissrnd(Lam).*binornd(1,1-q); INPUT.MissingInd = zeros(n,1);
    EstimOpt.NP = n; EstimOpt.NCT = 1; EstimOpt.Display = 0;
    EstimOpt.NamesA = {'Cons';'Travel cost';'Income'};

    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    OO.Display = 'off'; OO.OutputFcn = [];
    Rp = CDM(IN,Res,EO,OO);

    B_backup = [];
    INPUT.Xzinf = Xz; EstimOpt.Zinf = 1;
    [IN,Res,EO,OO] = cdm_test_clean(INPUT,EstimOpt);
    OO.Display = 'off'; OO.OutputFcn = [];
    Rz = CDM(IN,Res,EO,OO);

    evalc('T = CDM_compare(Rp,Rz,0);'); % voung_test prints unconditionally
    ok = isscalar(T.statistic) && T.statistic < -1.96 && contains(T.conclusion,'zero-inflated');
    detail = sprintf('Voung %.2f -> %s',T.statistic,T.conclusion);
catch ME
    ok = false; detail = ME.message;
end
report('Voung test detects zero inflation',ok,detail);

% in either order of the arguments the log-likelihoods carry the names of their models
ok = false; detail = '';
try
    txt = evalc('CDM_compare(Rz,Rp);');
    ok = ~isempty(regexp(txt,sprintf('LL zero-inflated model: +%.4f\\s+LL plain model: +%.4f',Rz.LL,Rp.LL),'once')) && contains(txt,'favours the zero-inflated');
    detail = sprintf('zero-inflated %.4f, plain %.4f',Rz.LL,Rp.LL);
catch ME
    detail = ME.message;
end
report('Voung test names the models',ok,detail);

    function R = CDM_compareStub(R)
        % a Poisson result with fewer regressors, declared to be an NB model
        R.EstimOpt.NB = 1; R.EstimOpt.NVarNB = 1; R.EstimOpt.NBtype = 2;
    end

if verbose
    fprintf('test_CDM_post: %d passed, %d failed\n',nPass,nFail);
    if nFail == 0
        disp('test_CDM_post passed')
    end
end
end
