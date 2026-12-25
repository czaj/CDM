function [f,g] = LL_CDM(Y,Xa,Xnb, Xzinf,EstimOpt,b)
%upper censoring possible -> Censored = upper limit
%possible truncation Truncated = 1
%possible endogenous truncation (trunc + strat) Truncated = 2
%WIP! Zinf = 1 makes the model zero inflated (logit is default, probit in
%progress (probit ==1)

Zinf = EstimOpt.Zinf;
NB = EstimOpt.NB;
Truncated = EstimOpt.Truncated;
NVarA = EstimOpt.NVarA;
NVarNB = EstimOpt.NVarNB;
NVarZinf = EstimOpt.NVarZinf;
Censored = EstimOpt.Censored;
if isfield(EstimOpt,'NBtype') && ~isempty(EstimOpt.NBtype)
    NBtype = EstimOpt.NBtype; % 2 = NB2 (default), 1 = NB1, 3 = NB-P
else
    NBtype = 2;
end

% All three parameterisations are NB2 with theta = lambda^(2-P)/alpha:
%   NB2   P = 2   Var = lambda + alpha*lambda^2
%   NB1   P = 1   Var = lambda*(1+alpha)
%   NB-P  P free  Var = lambda + alpha*lambda^P
% powerTheta is 2-P, the exponent with which lambda enters theta. It is the only
% thing that distinguishes them, in the likelihood and in the gradient alike.
nExtra = 0;
powerTheta = 0;
if NB == 1
    switch NBtype
        case 1
            powerTheta = 1;
        case 3
            nExtra = 1; % P is estimated, and sits right after the alpha block
            powerTheta = 2 - b(NVarA+NVarNB+1);
        otherwise
            powerTheta = 0;
    end
end
RealMin = EstimOpt.RealMin; 

% Censoring masks, built once - they were re-evaluated on every use before.
if Censored > 0
    iC = (Y == Censored); % observations at the censoring point
    iU = ~iC;             % observations below it
else
    iC = false(size(Y));
    iU = true(size(Y));
end

%loglik
if NB == 0
    if Censored ==0
        fit = Xa*b(1:NVarA);
        if Truncated == 0
            f = (fit).*Y - gammaln(Y+1) - exp(fit);
        elseif Truncated == 2
            f = (fit).*(Y-1) - gammaln(Y) - exp(fit);
        elseif Truncated ==1
            f = (fit).*Y - gammaln(Y+1) - exp(fit) - log(-expm1(-exp(fit)));
        end
    else % Censored >0
        f = zeros(length(Y),1);

        ba = b(1:NVarA);
        cXa = Xa(iC,:);
        fitc = cXa*ba;   % linear index at the censoring point
        clam = exp(fitc);
        fitu = Xa(iU,:)*ba; % linear index below it
        lamu = exp(fitu);
        Yu = Y(iU);
        
        if Truncated == 0
            %if Y< C
            f(iU) = fitu.*Yu - gammaln(Yu+1) - lamu;

            %if Y=C
            vec = 0:(Censored - 1);
            vec = vec(ones(length(clam),1),:);
            fitc = fitc(:,ones(Censored,1));
            ftmp = gammainc(clam,Censored,'lower'); % = 1 - sum_{k<C} Poisson(k)

            if RealMin ~= 0
                ftmp = max(ftmp,realmin);
            end
            lnP = logTail(ftmp,cXa*ba,[],Censored,false);
            f(iC) = lnP;

        elseif Truncated == 2
            %if Y< C
            f(iU) = fitu.*(Yu-1) - gammaln(Yu) - lamu;

            %if Y=C
            vec = 0:(Censored - 2);
            vec = vec(ones(length(clam),1),:);

            fitc = fitc(:,ones(Censored-1,1));
            ftmp = gammainc(clam,Censored-1,'lower'); % Y-1 is Poisson under stratification

            if RealMin ~= 0
                ftmp = max(ftmp,realmin);
            end
            lnP = logTail(ftmp,cXa*ba,[],Censored-1,false);
            f(iC) = lnP;

        elseif Truncated ==1
            f(iU) = fitu.*Yu - gammaln(Yu+1) - lamu - log(-expm1(-lamu));
            
            %for Y=C
            vec = 0:(Censored - 1);
            vec = vec(ones(length(clam),1),:);
            fitc = fitc(:,ones(Censored,1));
            ftmp = gammainc(clam,Censored,'lower');

            if RealMin ~= 0
                ftmp = max(ftmp,realmin);
            end
            lnP = logTail(ftmp,cXa*ba,[],Censored,false);
            f(iC) = lnP - log(-expm1(-clam));
            
        end

    end


elseif NB == 1
    fit = Xa*b(1:NVarA);
    % fit2 is -log(theta) throughout, which is what lets all three
    % parameterisations share every branch below.
    fit2 = Xnb*b(NVarA+1:NVarA+NVarNB) - powerTheta*fit;
    % Next to the Poisson boundary the terms of order theta*log(theta) below cancel
    % into rounding noise: at ln(alpha) = -30 the log-likelihood of a sample is off by
    % tens of units, below -37 it is exactly 0 with a zero gradient (a false optimum
    % that beats every real one) and below -709 it is NaN. Two measures against that:
    % - above theta = exp(16) theta is held there: the likelihood stays at its Poisson
    %   limit, and the capped observations stop moving with the dispersion parameters
    %   (dTheta = 0 below). Not higher: betainc, which gives the censored cell, switches
    %   to an approximation once the sum of its parameters exceeds 1e7 (exp(16) = 8.9e6),
    %   and in the tail that is off by several log units;
    % - from thetaLarge on the probabilities and their derivatives come from nbLargeTheta,
    %   where nothing cancels. Noise of the order 1e-8 in the gradient is harmless to the
    %   estimates, but the Hessian, a finite difference of the gradient, divides it by the
    %   step of 1e-8: the standard errors of a model without overdispersion were noise,
    %   those of beta included.
    thetaCapped = fit2 < -16;
    fit2(thetaCapped) = -16;
    theta = exp(-fit2);
    large = iU & theta > thetaLarge;

    if Censored ==0
        if Truncated == 0
            f = gammaln(theta+Y)-gammaln(theta)-gammaln(Y+1)-theta.*fit2 + Y.*fit - (Y+theta).*log(theta + exp(fit));

        elseif Truncated == 1
            % logThetaLam is log(theta/(theta+lambda)).  Written that way round it
            % underflows: once lambda/theta is below the double-precision epsilon
            % the ratio rounds to exactly 1, its logarithm to exactly 0, and the
            % truncation correction to log(0) = -Inf, which stops the optimiser
            % with "Supplied function returned Inf or -Inf".  A zero-truncated NB
            % with a wide-ranging price variable reaches small lambda routinely
            % while the optimiser is searching.  log1p does the subtraction before
            % the logarithm and is exact to 1e-25.
            LamT = exp(fit);
            logThetaLam = log1p(-LamT./(theta + LamT));

            f = gammaln(theta+Y)-gammaln(theta)-gammaln(Y+1)-theta.*fit2 + Y.*fit - (Y+theta).*log(theta + exp(fit)) - log(-expm1(theta.*logThetaLam));
        elseif Truncated == 2

            f = gammaln(theta+Y)-gammaln(theta)-gammaln(Y+1)-theta.*fit2 + Y.*fit - (Y+theta).*log(theta + exp(fit)) + log(Y) - fit;
        end

    else % Censored >0
        f = zeros(length(Y),1);

        cfit = fit(iC);
        cfit2 = fit2(iC);
        ctheta = theta(iC);

        vec = 0:(Censored - 1);
        vec = vec(ones(length(cfit),1),:);

        % P(Y >= C) for a Negative Binomial is the regularized incomplete beta.
        % Computing it directly avoids the cancellation in 1 - sum_k P(k), which
        % underflows to exactly zero once the censoring point sits far in the tail
        % and then feeds -Inf to the optimizer.
        cLam1 = exp(cfit);
        cTh1 = ctheta;
        xC = cLam1./(cTh1+cLam1);
        xC(isnan(xC)) = 1; % exp() overflowed at a trial point of the optimizer; betainc stops on a NaN
        survC = betainc(xC,Censored,cTh1);
        % For a large theta betainc is off by 1e-9 to 1e-8 of the probability, by an amount that
        % changes with theta. The log-likelihood does not notice, but the Hessian divides the
        % change of the gradient by a step of 1e-8: the row of ln(alpha) was noise, and it spoilt
        % the standard errors of beta. nbSurvival sums the probabilities instead.
        sumC = cTh1 > thetaLarge & isfinite(cLam1);
        if any(sumC)
            survC(sumC) = nbSurvival(cfit(sumC),cTh1(sumC),Censored,false);
        end

        cfit = cfit(:,ones(Censored,1));
        cfit2 = cfit2(:,ones(Censored,1));
        ctheta = ctheta(:,ones(Censored,1));


        if Truncated == 0
            %if Y< C
            f(iU) = gammaln(theta(iU)+Y(iU))-gammaln(theta(iU))-gammaln(Y(iU)+1)-theta(iU).*fit2(iU) ...
                + Y(iU).*fit(iU) - (Y(iU)+theta(iU)).*log(theta(iU) + exp(fit(iU)));

            %if Y= C

            ftmp = survC;

            if RealMin ~= 0
                ftmp = max(ftmp,realmin);
            end
            lnP = logTail(ftmp,cfit(:,1),cTh1,Censored,false);
            f(iC) = lnP;

        elseif Truncated == 2
            %if Y< C
            f(iU) = gammaln(theta(iU)+Y(iU))-gammaln(theta(iU))-gammaln(Y(iU)+1)...
                -theta(iU).*fit2(iU) + Y(iU).*fit(iU)...
                - (Y(iU)+theta(iU)).*log(theta(iU) + exp(fit(iU)))...
                + log(Y(iU)) - fit(iU);

            %if Y= C
            ftmp = 1 - sum(exp(gammaln(ctheta+vec)- gammaln(ctheta) - gammaln(vec+1)...
                - ctheta.*cfit2 + vec .* cfit - (ctheta+vec).*log(ctheta+exp(cfit)) + log(vec) - cfit),2);
            % Far in the upper tail this difference is rounding noise: it bottoms out near
            % 1e-16 (a log of -36 where -48 or -100 is right) or falls to zero. Y-1 is
            % Negative Binomial with theta+1 and the same success probability, so the tail
            % is an incomplete beta here as well. For a large theta the terms of the sum themselves
            % carry noise of the order 1e-8, which would pass for a probability of that size,
            % so the incomplete beta is used throughout.
            if Censored > 1
                survS = betainc(xC,Censored-1,cTh1+1);
                tailC = survS < tailSmall | cTh1 > thetaLarge;
                ftmp(tailC) = survS(tailC);
                if any(sumC) % see survC
                    ftmp(sumC) = nbSurvival(cfit(sumC,1),cTh1(sumC),Censored,true);
                end
            end

            if RealMin ~= 0
                ftmp = max(ftmp,realmin);
            end
            lnP = logTail(ftmp,cfit(:,1),cTh1,Censored,true);
            f(iC) = lnP;


        elseif Truncated == 1
            %if Y< C
%             cfit = cfit(:,1:end-1);
%             cfit2 = cfit2(:,1:end-1);
%             ctheta = ctheta(:,1:end-1);

            % See the note on logThetaLam in the uncensored branch above.
            LamT = exp(fit);
            logThetaLam = log1p(-LamT./(theta + LamT));
            f(iU) = gammaln(theta(iU)+Y(iU))-gammaln(theta(iU))-gammaln(Y(iU)+1)...
                -theta(iU).*fit2(iU) + Y(iU).*fit(iU)...
                - (Y(iU)+theta(iU)).*log(theta(iU) + exp(fit(iU)))...
                - log(-expm1(theta(iU).*logThetaLam(iU)));
            
            %if Y=C
            % - log(1-(ThetaLam).^(theta))
            
%             cThetaLam = ThetaLam(iC);
            trunc_corr = -expm1(theta(iC).*logThetaLam(iC));
            ftmp = survC;
           
%                 vec = 1:(Censored - 1);
%             vec = vec(ones(length(cfit),1),:);
%             ftmp = 1 - sum(exp(gammaln(ctheta+vec)-gammaln(ctheta)-gammaln(vec+1)...
%                 -ctheta.*cfit2 + vec.*cfit - (vec+ctheta).*log(ctheta + exp(cfit))),2)./trunc_corr;
    

% Without censoring
%             ThetaLam = theta./(exp(fit) + theta);
%             f = gammaln(theta+Y)-gammaln(theta)-gammaln(Y+1)-theta.*fit2 + Y.*fit - (Y+theta).*log(theta + exp(fit)) - log(-expm1(theta.*log(ThetaLam)));

% Without truncation
%             f(iU) = gammaln(theta(iU)+Y(iU))-gammaln(theta(iU))-gammaln(Y(iU)+1)-theta(iU).*fit2(iU) ...
%                 + Y(iU).*fit(iU) - (Y(iU)+theta(iU)).*log(theta(iU) + exp(fit(iU)));
% 
%             ftmp = 1 - sum( exp( gammaln(ctheta+vec)- gammaln(ctheta) - gammaln(vec+1)...
%                 - ctheta.*cfit2 + vec .* cfit - (ctheta+vec).*log(ctheta+exp(cfit))),2);

            if RealMin ~= 0
                ftmp = max(ftmp,realmin);
            end
            lnP = logTail(ftmp,cfit(:,1),cTh1,Censored,false);
            f(iC) = lnP - log(trunc_corr);

        end
% elseif NB==2 not coded, but is in Wiktor's code
    end

    if any(large) % the uncensored observations once more, see above
        f(large) = nbLargeTheta(Y(large),fit(large),theta(large));
        if Truncated == 1
            f(large) = f(large) - log(-expm1(-theta(large).*log1p(exp(fit(large))./theta(large))));
        elseif Truncated == 2
            f(large) = f(large) + log(Y(large)) - fit(large);
        end
    end
    
end

if Zinf == 1
    bzinf = b(NVarA+NVarNB+nExtra+1:NVarA+NVarNB+nExtra+NVarZinf);
    if isfield(EstimOpt, 'probit') && EstimOpt.probit == 1
        q = normcdf(Xzinf*bzinf);
    else
        q = exp(Xzinf*bzinf)./(1+exp(Xzinf*bzinf));
    end
    f0 = f(Y == 0);
    f(Y == 0) = log((1-q(Y==0)).*exp(f0) + q(Y==0));
    f(Y > 0) = log(1-q(Y>0)) + f(Y>0);

end
f = -f;


if nargout == 2
    Lam = exp(Xa*b(1:NVarA));
    if NB == 0
        if Censored ==0
            if Truncated ==0
                g = Xa.*Y - Lam.*Xa;
                g = -g;
            elseif  Truncated ==1
                truncation_correction = Lam .* exp(-Lam) ./ (-expm1(-Lam));
                g = Xa .* (Y - Lam - truncation_correction);
                g = -g;
%                 f = (fit).*Y - gammaln(Y+1) - exp(fit) - log(-expm1(-exp(fit)));
            elseif  Truncated ==2
                g = Xa.*(Y - 1) - Lam.*Xa;
                g = -g;
            end
        else % Censored >0
            g = zeros(length(Y),EstimOpt.NVarA);

            if Truncated ==0

                %for Y<C
                g(iU,:) = Xa(iU,:).*Y(iU) - Lam(iU).*Xa(iU,:);
                %for Y=C
                cLam = Lam(iC,:);
                gtmp = sum(exp(vec.*fitc -cLam-gammaln(vec+1)) .* (cLam(:,ones(Censored,1))-vec),2);
                gtmp = gtmp./ftmp;
                % In the upper tail the sum above is rounding noise divided by a tiny ftmp
                % (1e15 and more where the derivative is 29). It telescopes to C*f(C).
                tailC = ftmp < tailSmall;
                if any(tailC)
                    gtmp(tailC) = exp(Censored*log(cLam(tailC)) - cLam(tailC) - gammaln(Censored) - lnP(tailC));
                end

                g(iC,:) = gtmp.*cXa;

                g = -g;

            elseif  Truncated ==2
                %for Y<C

                g(iU,:) = Xa(iU,:).*(Y(iU)-1) - Lam(iU).*Xa(iU,:);
                %for Y=C
                cLam = Lam(iC,:);

                gtmp = sum(exp(vec.*fitc -cLam-gammaln(vec+1)) .* (cLam(:,ones(Censored-1,1))-vec),2);
                gtmp = gtmp./ftmp;
                tailC = ftmp < tailSmall; % as above; here the sum telescopes to (C-1)*f(C-1)
                if any(tailC)
                    gtmp(tailC) = exp((Censored-1)*log(cLam(tailC)) - cLam(tailC) - gammaln(Censored-1) - lnP(tailC));
                end

                g(iC,:) = gtmp.*cXa;
                g = -g;


            elseif  Truncated ==1
                truncation_correction = Lam .* exp(-Lam) ./ (-expm1(-Lam));

                %for Y<C
                g(iU,:) = Xa(iU,:) .* (Y(iU,:) - Lam(iU,:) - truncation_correction(iU,:));
                
                %for Y=C
                cLam = Lam(iC,:);
            
                gtmp = sum(exp(vec.*fitc -cLam-gammaln(vec+1)) .*(cLam(:,ones(Censored,1))-vec),2);
%                 gtmp = sum(exp(vec.*fitc -cLam-gammaln(vec+1)) .* (cLam(:,ones(Censored,1))-vec),2);
%                 ftmp = (1 - sum(exp(vec.*fitc - clam - gammaln(vec+1)),2))./(1 - exp(-clam));
                gtmp = gtmp./ftmp;
                tailC = ftmp < tailSmall; % as above
                if any(tailC)
                    gtmp(tailC) = exp(Censored*log(cLam(tailC)) - cLam(tailC) - gammaln(Censored) - lnP(tailC));
                end
                gtmp = gtmp - truncation_correction(iC,:);

                g(iC,:) = gtmp.*cXa;

                g = -g;

            end

        end
        
    else %if NB==1
        if Censored ==0
%         if Truncated == 0
            %derivative with respect to beta
            g = Xa.*Y - (Y + theta) .* Lam.*Xa./(theta+Lam) ;
            % dnb collects everything that reaches the likelihood through theta.
            % The gamma-gradient is dnb.*Xnb because d(log theta)/d(gamma) = -Xnb;
            % under NB1 the same channel is open to beta, where d(log theta)/d(beta) = Xa.
            dnb  = theta.*(-psi(theta+Y) + psi(theta)-1 + fit2 + log(theta+Lam) + (theta+Y)./(theta+Lam));
            if any(large)
                [~,dLarge] = nbLargeTheta(Y(large),fit(large),theta(large));
                dnb(large) = -dLarge;
            end

            if Truncated == 2
                g = g - Xa;

            elseif Truncated ==1

                % Same stable form as in the likelihood: every appearance of
                % ThetaLam here is a power of it or its logarithm, so all of them
                % go through logThetaLam.
                logThetaLam = log1p(-Lam./(theta + Lam));

                gtmp = exp((theta+1).*logThetaLam)./(-expm1(theta.*logThetaLam));
                gtmp = gtmp.*Xa.*Lam;
                g = g - gtmp;

                dtr = exp(theta.*logThetaLam).*(Lam + (theta+Lam).*logThetaLam);
                dtr = dtr./((theta+Lam).*(-expm1(theta.*logThetaLam)));
                dtr(large) = truncLargeTheta(Lam(large),theta(large));
                dnb = dnb - dtr.*theta;
            end
            dTheta = dnb; % gnb = dTheta.*Xnb, since d(log theta)/d(gamma) = -Xnb

        else % Censored >0
            txnb = theta.*Xnb;

            % NB pmf at the censored cell, for k = 0 ... Censored-1. Everything goes
            % through gammaln: gamma(theta) overflows to Inf for theta > 171, which is
            % reached at ln(alpha) < -5.2, i.e. exactly when the data are near-Poisson.
            clam = exp(cfit);
            u = ctheta./(ctheta+clam);
            fk = exp(gammaln(ctheta+vec) - gammaln(ctheta) - gammaln(vec+1) ...
                + ctheta.*log(u) + vec.*cfit - vec.*log(ctheta+clam));

            % d log f(k) / d beta = u*(k-lambda)                  (times Xa)
            % d log f(k) / d s    = -theta*dlnf_ds, s = Xnb*gamma (times Xnb)
            dlnf_ds = psi(ctheta+vec) - psi(ctheta) + log(u) + 1 - u - vec./(ctheta+clam);
            largeC = ctheta(:,1) > thetaLarge;
            if any(largeC)
                [lnfk,dLarge] = nbLargeTheta(vec(largeC,:),cfit(largeC,:),ctheta(largeC,:));
                fk(largeC,:) = exp(lnfk);
                dlnf_ds(largeC,:) = dLarge./ctheta(largeC,:);
            end

            % Y<C
            g = zeros(length(Y),EstimOpt.NVarA);
            g(iU,:) = Xa(iU,:).*Y(iU) - (Y(iU)...
                + theta(iU)).*Lam(iU).*Xa(iU,:)./(theta(iU)+Lam(iU)) ;
            
            gnb = zeros(length(Y),EstimOpt.NVarNB);
            gnb_tmp  = -psi(theta(iU)+Y(iU))+psi(theta(iU))-1+fit2(iU)...
                +log(theta(iU)+Lam(iU))+ (theta(iU)+Y(iU))./(theta(iU)+Lam(iU));
            dTheta = zeros(length(Y),1);
            dTheta(iU) = theta(iU).*gnb_tmp;
            if any(large)
                [~,dLarge] = nbLargeTheta(Y(large),fit(large),theta(large));
                dTheta(large) = -dLarge;
            end
                
            if Truncated == 2
                % Endogenous stratification (on-site sample): the censored cell mixes
                % the size-biased masses P*(k) = k*f(k)/lambda, not f(k). Both the
                % weights and the per-k derivative w.r.t. beta change accordingly:
                %   d log P*(k) / d beta = u*(k-lambda) - 1
                %   d log P*(k) / d s    = d log f(k) / d s   (log k - log lambda is free of gamma)
                pk = fk.*vec./clam;

                % Y<C
                g(iU,:) = g(iU,:) - Xa(iU,:);

                % Y=C: d log ftmp / d beta = [ sum_k P*(k) + u*sum_k P*(k)*(lambda-k) ] / ftmp
                gtmp = (sum(pk,2) + u(:,1).*sum(pk.*(clam-vec),2))./ftmp;
                g(iC,:) = gtmp.*Xa(iC,:);

                % Y=C: d log ftmp / d s = theta * sum_k P*(k)*dlnf_ds / ftmp
                gtmp = ctheta(:,1).*sum(pk.*dlnf_ds,2)./ftmp;
                dTheta(iC) = gtmp;
                [g(iC,:),dTheta(iC)] = censoredTail(g(iC,:),dTheta(iC),ftmp,lnP,Xa(iC,:),ctheta(:,1),clam(:,1),cfit(:,1),Censored,true);

            else % Truncated == 0 or 1 - the censored cell mixes the plain NB masses
                % d log ftmp / d beta = u * sum_k f(k)*(lambda-k) / ftmp
                gtmp = u(:,1).*sum(fk.*(clam-vec),2)./ftmp;
                g(iC,:) = gtmp.*Xa(iC,:);

                % d log ftmp / d s = theta * sum_k f(k)*dlnf_ds / ftmp
                gtmp = ctheta(:,1).*sum(fk.*dlnf_ds,2)./ftmp;
                dTheta(iC) = gtmp;
                [g(iC,:),dTheta(iC)] = censoredTail(g(iC,:),dTheta(iC),ftmp,lnP,Xa(iC,:),ctheta(:,1),clam(:,1),cfit(:,1),Censored,false);

                if Truncated == 1
                    % The zero-truncation correction -log(1-u^theta) has the same form
                    % for both groups, so it is subtracted from every row.
                    logThetaLam = log1p(-Lam./(theta + Lam));

                    gtrunc = exp((theta+1).*logThetaLam)./(-expm1(theta.*logThetaLam));
                    gtrunc = gtrunc.*Xa.*Lam;
                    g = g - gtrunc;

                    gtruncnb = exp(theta.*logThetaLam).*(Lam + (theta+Lam).*logThetaLam);
                    gtruncnb = gtruncnb./((theta+Lam).*(-expm1(theta.*logThetaLam)));
                    largeT = theta > thetaLarge;
                    gtruncnb(largeT) = truncLargeTheta(Lam(largeT),theta(largeT));
                    dTheta = dTheta - gtruncnb.*theta;
                end
            end
        end


    dTheta(thetaCapped) = 0; % theta is held at its cap for these observations
    gnb = dTheta.*Xnb;
    if powerTheta ~= 0 % lambda enters theta, so beta reaches it too
        g = g - powerTheta*dTheta.*Xa;
    end
    if nExtra == 1 % d(log theta)/d(P) = -log(lambda)
        gP = dTheta.*fit;
    else
        gP = zeros(length(Y),0);
    end

    g = -[g, gnb, gP];
%     g

    end
    
    if Zinf ==1
    %for probit
        if isfield(EstimOpt, 'probit') && EstimOpt.probit == 1
            gzinf = normpdf(Xzinf*bzinf).*Xzinf;
        else
            gzinf = q.*(1-q).*Xzinf;
        end
        L = exp(-f);
        g(Y == 0,:) = exp(f0).*(1-q(Y == 0)).*g(Y == 0,:)./L(Y == 0);
        gzinf(Y>0,:) = gzinf(Y>0,:)./(1-q(Y > 0));
        gzinf(Y == 0,:) = gzinf(Y == 0,:).*(exp(f0)-1)./L(Y == 0);
        g = [g, gzinf];
    end
    
end


function [gC,dThetaC] = censoredTail(gC,dThetaC,ftmp,lnP,XaC,th,lam,fit,C,stratified)
% censoredTail recomputes the derivatives of the censored cell, log P(Y >= C), of a
% Negative Binomial model for the observations where that probability is tiny. The sums
% over k < C used for the others are then rounding noise divided by a very small number:
% 1e6 and more where the derivative is 25.
%   beta        the sum telescopes to the derivative of an incomplete beta,
%               C*f(C)/P(Y >= C), or its size-biased counterpart under stratification
%   dispersion  sum_{k<C} f(k)*dlnf_ds(k) = -sum_{k>=C} f(k)*dlnf_ds(k), because the
%               masses sum to one; the upper sum does not cancel against anything
% gC is the derivative with respect to beta at fixed theta (times Xa), dThetaC the
% derivative with respect to s = Xnb*gamma - the same quantities as in the main function.
% lnP is the logarithm of ftmp, see logTail.
tail = find(ftmp < tailSmall);
if isempty(tail)
    return
end
u = th./(th+lam);
logx = fit - log(th+lam); % log of lambda/(theta+lambda)
for i = tail'
    logr = logx(i) + max(0,log((th(i)+C)/(C+1))); % the terms fall off like x^k, for a large theta more slowly at first
    nTerms = min(ceil(log(1e-20)/min(logr,-1e-4)) + 50,2e5);
    k = C + (0:nTerms);
    if th(i) > thetaLarge
        [logf,dlnf] = nbLargeTheta(k,fit(i),th(i));
    else
        logf = gammaln(th(i)+k) - gammaln(th(i)) - gammaln(k+1) + th(i)*log(u(i)) + k*logx(i);
        dlnf = th(i)*(psi(th(i)+k) - psi(th(i)) + log(u(i)) + 1 - u(i) - k/(th(i)+lam(i)));
    end
    logNum = logf(1) + log(C); % C*f(C)
    if stratified
        logf = logf + log(k) - fit(i); % P*(k) = k*f(k)/lambda
        logNum = logNum + log(C-1) - fit(i);
    end
    gC(i,:) = exp(logNum - lnP(i)).*XaC(i,:);
    dThetaC(i) = -sum(exp(logf - lnP(i)).*dlnf);
end


function lnP = logTail(ftmp,fit,th,C,stratified)
% logTail is the logarithm of ftmp, the probability P(Y >= C) of the censored cell. That
% probability underflows sooner than one might think - a Poisson mean of 10 and a censoring
% point of 365 trips give 1e-418 - and log(0) = -Inf ended the estimation (a floor at
% realmin, EstimOpt.RealMin = 1, left the observation without any influence instead). The
% logarithm is then summed over k >= C in logs. th = [] stands for the Poisson.
lnP = log(ftmp);
for i = find(ftmp < 1e-290)'
    if isempty(th)
        nTerms = ceil(log(1e-20)/min(fit(i)-log(C),-1e-3)) + 50; % each term is less than lambda/C times the last
        k = C + (0:nTerms);
        logf = k*fit(i) - exp(fit(i)) - gammaln(k+1);
    else
        logSum = log(th(i)+exp(fit(i)));
        logr = fit(i) - logSum + max(0,log((th(i)+C)/(C+1))); % as in censoredTail
        nTerms = min(ceil(log(1e-20)/min(logr,-1e-4)) + 50,2e5);
        k = C + (0:nTerms);
        if th(i) > thetaLarge
            logf = nbLargeTheta(k,fit(i),th(i));
        else
            logf = gammaln(th(i)+k) - gammaln(th(i)) - gammaln(k+1) + th(i)*(log(th(i))-logSum) + k*(fit(i)-logSum);
        end
        if stratified
            logf = logf + log(k) - fit(i); % P*(k) = k*f(k)/lambda
        end
    end
    m = max(logf);
    lnP(i) = m + log(sum(exp(logf-m)));
end


function p = nbSurvival(fit,theta,C,stratified)
% nbSurvival is the probability P(Y >= C) of the censored cell for a large theta: one minus the
% probabilities below C or, where that difference would lose digits, the sum from C upwards.
k = 0:(C-1);
k = k(ones(length(fit),1),:);
logf = nbLargeTheta(k,fit(:,ones(C,1)),theta(:,ones(C,1)));
if stratified
    logf = logf + log(k) - fit(:,ones(C,1)); % P*(k) = k*f(k)/lambda
end
p = 1 - sum(exp(logf),2);
for i = find(p < 1e-2)'
    p(i) = exp(logTail(0,fit(i),theta(i),C,stratified));
end


function [lnf,dlnf] = nbLargeTheta(k,fit,theta)
% nbLargeTheta is the logarithm of the Negative Binomial probability of k at a large theta,
% and its derivative with respect to log(theta). The terms of order theta*log(theta) are
% taken out by hand, with Stirling's series for ln(gamma) and psi (the first term left out is
% of the order k/theta^6); what remains is the Poisson probability and
% corrections of the order k^2/theta.
r = exp(fit)./theta;
lnf = (theta+k-0.5).*log1p(k./theta) - k - k./(12*theta.*(theta+k)) ...
    + k.*(3*theta.^2+3*theta.*k+k.^2)./(360*(theta.*(theta+k)).^3) - gammaln(k+1) + k.*fit - (theta+k).*log1p(r);
if nargout > 1
    % psi(theta+k) - psi(theta) is log1p(k/theta) and these terms:
    dPsi = k./(2*theta.*(theta+k)) + k.*(2*theta+k)./(12*theta.^2.*(theta+k).^2) ...
        - k.*(2*theta+k).*(2*theta.^2+2*theta.*k+k.^2)./(120*(theta.*(theta+k)).^4);
    dlnf = theta.*(log1pRest((k-exp(fit))./(theta+exp(fit))) + dPsi); % log1p(k/theta) and log1p(r) in one
end


function t = thetaLarge
% thetaLarge is the theta from which on the main function and the tail functions use
% nbLargeTheta. The two forms agree there to 1e-12. It used to be 1e4: up to there the curvature
% with respect to ln(alpha) can be smaller than the noise of the Hessian.
t = 200;


function p = tailSmall
% tailSmall is the probability P(Y >= C) below which the derivatives of the censored cell come
% from closed forms and from sums over k >= C. The sums over k < C are off by 1e-16 to 1e-12,
% which is divided by P and, in the Hessian, by a step of 1e-8. At 1e-8, as it used to be,
% one improbable respondent (P = 1e-7) could spoil the standard errors of an on-site sample.
p = 1e-4;


function d = truncLargeTheta(lam,theta)
% truncLargeTheta is the term of the zero-truncation in the derivative with respect to
% log(theta), P(0)/(1-P(0)) * (ln(theta/(theta+lambda)) + lambda/(theta+lambda)), at a large theta
v = lam./(theta+lam);
lnP0 = theta.*log1p(-v);
d = exp(lnP0).*log1pRest(-v)./(-expm1(lnP0));


function y = log1pRest(x)
% log1pRest is log(1+x) - x, by its series where the two terms would cancel
y = log1p(x) - x;
small = abs(x) < 0.05;
xs = x(small);
s = 0;
for m = 14:-1:2
    s = (-1)^(m+1)/m + xs.*s;
end
y(small) = xs.^2.*s;
