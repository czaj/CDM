function Test = CDM_compare(Results1,Results2,Display)
% CDM_compare tests one estimated count data model against another.
%
% Syntax:   Test = CDM_compare(ResultsRestricted,ResultsUnrestricted)
%           Test = CDM_compare(Results1,Results2,Display)
%
% Which test is run depends on how the two models relate:
%
%   Poisson inside Negative Binomial - a likelihood ratio test on the boundary of
%     the parameter space. Poisson is NB with alpha = 0, which sits on the edge of
%     the admissible set, so the statistic is distributed as an equal mixture of a
%     point mass at zero and chi2(1). Using plain chi2(1) makes the test roughly
%     twice as conservative as it should be. When the NB model also has q regressors
%     in the mean that the Poisson model lacks, the mixture is that of chi2(q) and
%     chi2(q+1) (Self and Liang 1987, JASA 82, 605-610), and a rejection is not
%     evidence of overdispersion alone. With covariates of overdispersion (INPUT.Xnb)
%     and for NB-P the statistic is reported without a p-value: under Poisson their
%     parameters are not identified, so it has no chi2 distribution. Test the NB
%     model with a constant ln(alpha) against Poisson, then the two NB models.
%
%   zero-inflated against its plain counterpart - these are not nested in the
%     usual sense (the inflation probability is unidentified when there is no
%     excess of zeros), so the Voung test for non-nested models is used instead.
%     It needs Results.LLdetailed, which CDM always stores.
%
%   hybrid models (CDM_hybrid) of different kinds - no p-value. The log-series model is
%     the NB2 model for alpha to infinity and not a Poisson model, normal factors in
%     the population and among visitors are not nested, and a joint likelihood of
%     counts and indicators cannot be compared with that of the counts alone or with
%     one of other indicators (see HYBRID.md). Hybrid models of one kind are tested
%     like the ordinary ones.
%
%   anything else - a likelihood ratio test with chi2(dk), reported with a warning
%     that nesting is assumed rather than checked.
%
% See also CDM, CDM_post
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org
% Website: http://czaj.org/#

if nargin < 3 || isempty(Display)
    Display = 1;
end

E1 = Results1.EstimOpt;
E2 = Results2.EstimOpt;
LL1 = Results1.LL;
LL2 = Results2.LL;
k1 = E1.Params;
k2 = E2.Params;

Test = struct('type','','statistic',NaN,'df',NaN,'pValue',NaN,'conclusion','');

sameCount = isequal(E1.Truncated,E2.Truncated) && isequal(E1.Censored,E2.Censored);

labels = {'LL restricted:','LL unrestricted:'};

if ~isequal(hybridKind(E1),hybridKind(E2))
    Test.type = 'none, hybrid models of different kinds';
    Test.statistic = 2*(LL2-LL1);
    Test.conclusion = 'no regular likelihood ratio test - report the log-likelihoods, see HYBRID.md';
    labels = {'LL model 1:','LL model 2:'};

elseif sameCount && E1.Zinf == E2.Zinf && E1.NB == 0 && E2.NB == 1
    % Poisson nested in NB, on the boundary alpha = 0
    LR = 2*(LL2-LL1);
    LR = max(LR,0);
    dk = k2-k1; % ln(alpha) and the regressors that the Poisson model does not have
    if dk <= 0
        error('CDM_compare: pass the restricted model first - it must have fewer parameters')
    end
    Test.statistic = LR; Test.df = dk;
    if E2.NVarNB > 1 || isequal(E2.NBtype,3)
        p = NaN; % covariates of ln(alpha) and the power P are not identified under Poisson
        Test.type = 'LR, Poisson vs Negative Binomial with Xnb or NB-P';
    elseif dk == 1
        p = 0.5*(1-chi2cdf(LR,1)); % 0.5*chi2(0) + 0.5*chi2(1)
        Test.type = 'LR, Poisson vs Negative Binomial (boundary-corrected)';
    else
        p = 0.5*(1-chi2cdf(LR,dk-1)) + 0.5*(1-chi2cdf(LR,dk));
        Test.type = 'LR, Poisson vs Negative Binomial with more regressors (boundary-corrected)';
    end
    Test.pValue = p;
    if isnan(p)
        Test.conclusion = 'no chi2 distribution - test the NB model with a constant ln(alpha) against Poisson first';
    elseif p < 0.05 && dk > 1
        Test.conclusion = 'reject the Poisson model with fewer regressors: overdispersion, the regressors, or both';
    elseif p < 0.05
        Test.conclusion = 'overdispersion: reject Poisson in favour of NB';
    elseif dk > 1
        Test.conclusion = 'the Poisson model with fewer regressors is adequate';
    else
        Test.conclusion = 'no evidence of overdispersion: Poisson is adequate';
    end

elseif sameCount && E1.NB == E2.NB && E1.Zinf ~= E2.Zinf
    % zero inflation is not identified under the null - Voung rather than LR
    if ~isfield(Results1,'LLdetailed') || ~isfield(Results2,'LLdetailed')
        error('CDM_compare: the Voung test needs Results.LLdetailed from both models')
    end
    labels = {'LL plain model:','LL zero-inflated model:'}; % voung_test prints 'model 1' and 'model 2' of its own
    if E1.Zinf == 1 % the plain model has to go first for the sign convention below
        [Results1,Results2] = deal(Results2,Results1);
        [k1,k2] = deal(k2,k1);
        labels = labels([2 1]);
    end
    Test.type = 'Voung, plain vs zero-inflated (non-nested)';
    V = voung_test(Results1.LLdetailed,Results2.LLdetailed,k1,k2); % returns [statistic, p]
    Test.statistic = V(1);
    Test.pValue = V(2);
    if Test.statistic < -1.96
        Test.conclusion = 'favours the zero-inflated model';
    elseif Test.statistic > 1.96
        Test.conclusion = 'favours the plain model';
    else
        Test.conclusion = 'neither model is favoured';
    end

else
    dk = k2-k1;
    if dk <= 0
        error('CDM_compare: pass the restricted model first - it must have fewer parameters')
    end
    LR = max(2*(LL2-LL1),0);
    Test.type = 'LR (nesting assumed, not verified)';
    Test.statistic = LR; Test.df = dk;
    Test.pValue = 1-chi2cdf(LR,dk);
    Test.conclusion = 'check that the models really are nested';
end

if Display ~= 0
    fprintf('\n')
    cprintf('*Black',['Model comparison: ',Test.type,' \n'])
    fprintf('%-26s%12.4f\n',labels{1},LL1) % in the order of the arguments
    fprintf('%-26s%12.4f\n',labels{2},LL2)
    fprintf('%-26s%12.4f\n','statistic:',Test.statistic)
    if ~isnan(Test.df)
        fprintf('%-26s%12d\n','df:',Test.df)
    end
    fprintf('%-26s%12.4f\n','p-value:',Test.pValue)
    fprintf('%-26s%s\n','conclusion:',Test.conclusion)
    fprintf('\n')
end
end


function kind = hybridKind(E)
% hybridKind says of a hybrid model (CDM_hybrid) what has to agree for a likelihood ratio
% test: [hybrid, log-series, normal factors among visitors, number of indicators]. It is zero
% for the ordinary models.
kind = [0 0 0 0];
if isfield(E,'HybridVersion')
    kind(1) = 1;
    kind(2) = isfield(E,'LogSeries') && any(E.LogSeries);
    kind(3) = isfield(E,'LatentDistribution') && strcmp(E.LatentDistribution,'selected');
    if isfield(E,'NVarMea')
        kind(4) = E.NVarMea;
    end
end
end
