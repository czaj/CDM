% function [LL,g,h]= LL_CDM_MATlike(Y,Xa,Xnb,W,EstimOpt,OptimOpt,b0)
function [LL,g,h]= LL_CDM_MATlike(Y,Xa,Xnb,Xzinf,W,EstimOpt,OptimOpt,b0,LLunusable)
% LL_CDM_MATlike wraps LL_CDM for fminunc/fmincon: it sums the weighted
% log-likelihood and, when asked, returns the gradient and a BHHH Hessian for the
% search: the outer product of the weighted scores. With unequal weights it is not
% the information matrix (CDM does not take standard errors from it then).
% LLunusable (optional) is the value reported for a point that cannot be evaluated.
%
% See also CDM, LL_CDM
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org
% Website: http://czaj.org/#

LLfun = @(B) LL_CDM(Y,Xa,Xnb, Xzinf, EstimOpt,B);
if nargin < 9 || isempty(LLunusable)
    LLunusable = 1e10*numel(Y);
end


if isequal(OptimOpt.GradObj,'on')
    if EstimOpt.NumGrad == 0
        [f,j] = LLfun(b0);
        j(:,EstimOpt.BActive ==0) = 0;
        f = f.*W;
        j = j.*W(:, ones(1, size(j,2)));
        g = sum(j,1)'; ...
        if isequal(OptimOpt.Hessian,'user-supplied') == 1
            h = j'*j;
        end
    else % elseif EstimOpt.NumGrad == 1 
        f = LLfun(b0);  
        j = numdiff(LLfun,f,b0,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);...
        f = f.*W;
        j = j.*W(:, ones(1, size(j,2)));
        g = sum(j,1)';   
        if isequal(OptimOpt.Hessian,'user-supplied') == 1
            h = j'*j;
        end
    end
    
else % No gradient
    EstimOpt.NumGrad = 1;
    f = LLfun(b0).*W;
end
LL = sum(f);

% A trial point the likelihood cannot represent - exp() overflowed in a line search
% step, say - is reported as far worse than any admissible point, with a zero gradient,
% so that the optimizer shortens its step. Handed on as NaN or Inf it stopped the
% estimation ("Supplied function ... returned NaN ... FMINUNC cannot continue").
unusable = ~isreal(LL) || ~isfinite(LL);
if exist('g','var')
    unusable = unusable || ~isreal(g) || any(~isfinite(g));
end
if unusable
    LL = LLunusable;
    if exist('g','var')
        g = zeros(numel(b0),1);
    end
    if exist('h','var')
        h = zeros(numel(b0));
    end
end
