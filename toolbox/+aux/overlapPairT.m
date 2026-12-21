function [wJgivenI,wIgivenJ,omega,info] = overlapPairT( ...
    muI,SI,nuI,piI,muJ,SJ,nuJ,piJ,varargin)
%overlapPairT computes pairwise overlap for two multivariate t components.
%
% Required input arguments:
%
% muI : Vector of length p. Location of component i. A row or column
%       vector is accepted.
%
% SI : p-by-p matrix. Positive definite scatter matrix of component i.
%
% nuI : positive scalar. Degrees of freedom of component i. Inf specifies
%       the normal limit.
%
% piI : positive scalar. Prior probability of component i. The two priors
%       need not sum to one.
%
% muJ : Vector of length p. Location of component j. A row or column
%       vector is accepted.
%
% SJ : p-by-p matrix. Positive definite scatter matrix of component j.
%
% nuJ : Positive scalar. Degrees of freedom of component j. Inf specifies
%       the normal limit.
%
% piJ : Positive scalar. Prior probability of component j.
%
% Optional input arguments:
%
% NumDirections : Scalar. Number of angular directions used when p>=2.
%                 The default is 2048. For p=1 the two directions on S^0
%                 are integrated exactly.
%
% RootTolerance : Positive scalar. Relative tolerance used for radial root
%                 isolation and score comparisons. The default is 1e-10.
%
% Output:
%
% wJgivenI : Scalar. Probability that an observation from component i is
%            assigned to component j:
%            Pr_i{piJ*fJ(X) > piI*fI(X)}.
%
% wIgivenJ : Scalar. Probability that an observation from component j is
%            assigned to component i:
%            Pr_j{piI*fI(X) > piJ*fJ(X)}.
%
% omega : Scalar. Pairwise overlap, defined as wJgivenI+wIgivenJ.
%
% info : Structure with the following fields:
%        DirectionRule: angular integration rule used.
%        NumDirections: number of directions used.
%        Deterministic: true because the direction rule is deterministic.
%        MeanRootsJgivenI, MaxRootsJgivenI: mean and maximum root counts
%           for observations generated from component i.
%        MeanRootsIgivenJ, MaxRootsIgivenJ: corresponding root counts for
%           observations generated from component j.
%        No angular integration error estimate is returned.
%
% More About:
%
% The scale matrices SI and SJ are the scatter matrices in the multivariate
% t densities. For finite degrees of freedom, the radial CDF under
% component i is evaluated as an F_{p,nuI} CDF; when nuI=Inf, the normal
% limit uses a chi-square CDF. The routine conditions on a direction and
% isolates the positive roots of the score difference along each radial
% ray. The directional average uses an exact two-point rule for p=1, a
% periodic trapezoidal rule for p=2, and an unscrambled Sobol net mapped to
% the sphere for p>=3. Increase NumDirections to assess angular
% convergence; the result is deterministic for fixed inputs.
%
% If both component densities are identical and their priors are equal,
% ties are assigned with probability 1/2 to each component. With unequal
% priors, the component with the larger prior receives the entire tie.
%
% Examples:
%
% muI = [0; 0];
% SI = eye(2);
% nuI = 5;
% piI = 0.4;
% muJ = [1; 0];
% SJ = [1 0.3; 0.3 1.5];
% nuJ = 8;
% piJ = 0.6;
% [wJgivenI,wIgivenJ,omega,info] = overlapPairT( ...
%     muI,SI,nuI,piI,muJ,SJ,nuJ,piJ,'NumDirections',4096);
%
% See also: overlap, overlapT, MixSim, MixSimT, overlapPairT_validation
%
% This function belongs to the FSDA toolbox category: CLUS-MixSim.

% Copyright 2026.

parser = inputParser;
parser.FunctionName = 'overlapPairT';
addParameter(parser,'NumDirections',2048, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && ...
    x >= 8 && x == floor(x));
addParameter(parser,'RootTolerance',1e-10, ...
    @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
parse(parser,varargin{:});
numDirections = parser.Results.NumDirections;
rootTol = parser.Results.RootTolerance;

% Validate and standardize the component parameters.
if ~isnumeric(muI) || ~isvector(muI) || isempty(muI) || ...
        ~isreal(muI) || any(~isfinite(muI(:)))
    error('FSDA:overlapPairT:WrongMean','muI must be a finite real vector.');
end
muI = muI(:);
p = length(muI);
if ~isnumeric(muJ) || ~isvector(muJ) || length(muJ) ~= p || ...
        ~isreal(muJ) || any(~isfinite(muJ(:)))
    error('FSDA:overlapPairT:WrongMean','muJ must be a finite real vector of the same length as muI.');
end
muJ = muJ(:);

nuI = validateNu(nuI,'nuI');
nuJ = validateNu(nuJ,'nuJ');
piI = validatePrior(piI,'piI');
piJ = validatePrior(piJ,'piJ');
SI = validateScatter(SI,p,'SI');
SJ = validateScatter(SJ,p,'SJ');

LI = chol(SI,'lower');
LJ = chol(SJ,'lower');
logdetI = 2*sum(log(diag(LI)));
logdetJ = 2*sum(log(diag(LJ)));
baseI = componentLogBase(nuI,p,piI,logdetI);
baseJ = componentLogBase(nuJ,p,piJ,logdetJ);

% A positive-measure tie occurs when both component densities are identical.
% Assigning half to each direction is the symmetric tie-breaking convention.
if nuI == nuJ && isequal(muI,muJ) && isequal(SI,SJ)
    if piI == piJ
        wJgivenI = 0.5;
        wIgivenJ = 0.5;
    elseif piJ > piI
        wJgivenI = 1;
        wIgivenJ = 0;
    else
        wJgivenI = 0;
        wIgivenJ = 1;
    end
    omega = wJgivenI + wIgivenJ;
    info = struct('DirectionRule','identical-component tie rule', ...
        'NumDirections',0,'Deterministic',true, ...
        'MeanRootsJgivenI',0,'MaxRootsJgivenI',0, ...
        'MeanRootsIgivenJ',0,'MaxRootsIgivenJ',0);
    return
end

[U,directionRule] = deterministicSphereDirections(p,numDirections);

[wJgivenI,rootsI] = directionalProbability( ...
    muI,SI,nuI,baseI,muJ,SJ,nuJ,baseJ,U,rootTol);
[wIgivenJ,rootsJ] = directionalProbability( ...
    muJ,SJ,nuJ,baseJ,muI,SI,nuI,baseI,U,rootTol);

omega = wJgivenI + wIgivenJ;
info = struct;
info.DirectionRule = directionRule;
info.NumDirections = size(U,1);
info.Deterministic = true;
info.MeanRootsJgivenI = mean(rootsI);
info.MaxRootsJgivenI = max(rootsI);
info.MeanRootsIgivenJ = mean(rootsJ);
info.MaxRootsIgivenJ = max(rootsJ);

end

function nu = validateNu(nu,name)
if ~isnumeric(nu) || ~isscalar(nu) || ~isreal(nu) || isnan(nu) || nu <= 0
    error('FSDA:overlapPairT:WrongNu','%s must be a positive finite scalar or Inf.',name);
end
end

function prior = validatePrior(prior,name)
if ~isnumeric(prior) || ~isscalar(prior) || ~isreal(prior) || ...
        ~isfinite(prior) || prior <= 0
    error('FSDA:overlapPairT:WrongPrior','%s must be a positive finite scalar.',name);
end
end

function S = validateScatter(S,p,name)
if ~isnumeric(S) || ~isreal(S) || ~isequal(size(S),[p p]) || ...
        any(~isfinite(S(:)))
    error('FSDA:overlapPairT:WrongScatter','%s must be a finite real p-by-p matrix.',name);
end
symTol = 1e-10*max(1,norm(S,'fro'));
if norm(S-S','fro') > symTol
    error('FSDA:overlapPairT:NotSymmetric','%s must be symmetric.',name);
end
S = (S+S')/2;
[~,flag] = chol(S);
if flag ~= 0
    error('FSDA:overlapPairT:NotPositiveDefinite','%s must be positive definite.',name);
end
end

function value = componentLogBase(nu,p,prior,logdetS)
if isinf(nu)
    logNormalizer = -0.5*p*log(2*pi);
else
    logNormalizer = gammaln((nu+p)/2) - gammaln(nu/2) ...
        - 0.5*p*log(nu*pi);
end
value = log(prior) + logNormalizer - 0.5*logdetS;
end

function [U,rule] = deterministicSphereDirections(p,n)
if p == 1
    U = [-1;1];
    rule = 'exact two-point sphere S^0';
elseif p == 2
    theta = 2*pi*((0:n-1)'+0.5)/n;
    U = [cos(theta),sin(theta)];
    rule = 'periodic trapezoidal rule on S^1';
else
    % The unscrambled Sobol net is deterministic. The normal transform
    % gives rotationally invariant directions after normalization. The
    % all-0.5 Sobol point maps to the zero normal vector, so it is skipped;
    % any zero-norm rows are also filtered before normalization.
    U = zeros(n,p);
    nStored = 0;
    skip = 2;
    while nStored < n
        nNeeded = n-nStored;
        sob = sobolset(p,'Skip',skip);
        points = net(sob,nNeeded+1);
        skip = skip + size(points,1);
        points = min(max(points,eps),1-eps);
        Z = norminv(points,0,1);
        norms = sqrt(sum(Z.^2,2));
        validRows = find(norms > 0 & isfinite(norms));
        nAdd = min(nNeeded,length(validRows));
        if nAdd > 0
            rows = validRows(1:nAdd);
            U(nStored+(1:nAdd),:) = Z(rows,:)./norms(rows);
            nStored = nStored+nAdd;
        end
    end
    rule = 'unscrambled Sobol net mapped to S^{p-1}';
end
end

function [probability,rootCounts] = directionalProbability( ...
    muI,SI,nuI,baseI,muJ,SJ,nuJ,baseJ,U,rootTol)
p = length(muI);
LI = chol(SI,'lower');
delta = muI-muJ;
SJdelta = SJ\delta;
SJLI = SJ\LI;
M = LI'*SJLI;
M = (M+M')/2;
ell = LI'*SJdelta;
q0 = delta'*SJdelta;
baseDifference = baseJ-baseI;

directionProb = zeros(size(U,1),1);
rootCounts = zeros(size(U,1),1);
for k = 1:size(U,1)
    u = U(k,:)';
    q2 = u'*M*u;
    % With identical scatter matrices this coefficient is exactly one.
    % Enforce the identity to avoid a roundoff-sized quadratic term that
    % would otherwise create a spurious score limit at extreme radii.
    if isequal(SI,SJ)
        q2 = 1;
    end
    q1 = u'*ell;
    % q_j(r) = q2*r^2 + 2*q1*r + q0.
    score = @(r) scoreDifference(r,q2,q1,q0, ...
        nuI,nuJ,p,baseDifference);
    rootsR = isolateRadialRoots(score,q2,q1,q0, ...
        nuI,nuJ,p,baseI,baseJ,rootTol);
    rootCounts(k) = length(rootsR);
    directionProb(k) = radialPositiveIntervalProbability( ...
        score,rootsR,p,nuI);
end
probability = mean(directionProb);
probability = min(max(probability,0),1);
end

function value = scoreDifference(r,q2,q1,q0,nuI,nuJ,p,baseDifference)
qJ = q2*r*r + 2*q1*r + q0;
qJ = max(qJ,0);
if isinf(nuI) && isinf(nuJ)
    % Combine the two quadratic terms before evaluating the score. This
    % avoids cancellation when q2 is close to one.
    qDifference = (q2-1)*(r*r) + 2*q1*r + q0;
    value = baseDifference - 0.5*qDifference;
    return
elseif ~isinf(nuI) && ~isinf(nuJ) && nuI == nuJ
    % For a common degrees of freedom, combine the logarithms as a single
    % log1p expression. The difference qJ-r^2 is evaluated as a polynomial
    % so the O(1/r) tail term is retained when q2=1.
    qDifference = (q2-1)*(r*r) + 2*q1*r + q0;
    radialDenominator = nuI + r*r;
    ratioChange = qDifference/radialDenominator;
    if ratioChange > -0.5
        logRatio = log1p(ratioChange);
    else
        logRatio = log(nuJ+qJ) - log(radialDenominator);
    end
    value = baseDifference - 0.5*(nuI+p)*logRatio;
    return
end
if isinf(nuJ)
    scoreJ = -0.5*qJ;
else
    scoreJ = -0.5*(nuJ+p)*log1p(qJ/nuJ);
end
if isinf(nuI)
    scoreI = -0.5*r*r;
else
    scoreI = -0.5*(nuI+p)*log1p((r*r)/nuI);
end
value = baseDifference + scoreJ - scoreI;
end

function rootsR = isolateRadialRoots(score,q2,q1,q0, ...
    nuI,nuJ,p,baseI,baseJ,tol)
% The derivative of the score difference is a rational function. Its
% numerator has degree at most three, so its positive roots partition the
% radial line into monotone intervals. Isolating one score root per such
% interval avoids relying on a fixed radial grid.
[numI,denI] = radialScoreDerivative(nuI,p,1,0,0);
[numJ,denJ] = radialScoreDerivative(nuJ,p,q2,q1,q0);
derivativeNumerator = subtractPolynomials(conv(numJ,denI), ...
    conv(numI,denJ));
derivativeNumerator = trimLeadingZeros(derivativeNumerator);

critical = [];
if length(derivativeNumerator) > 1 && any(derivativeNumerator ~= 0)
    candidate = roots(derivativeNumerator);
    for j = 1:length(candidate)
        if abs(imag(candidate(j))) <= 1e-8*(1+abs(real(candidate(j)))) && ...
                real(candidate(j)) > 0 && isfinite(real(candidate(j)))
            critical(end+1,1) = real(candidate(j)); %#ok<AGROW>
        end
    end
end
critical = uniqueSortedWithTolerance(critical,tol);

rootsR = [];
scoreTol = tol*(1+abs(baseI)+abs(baseJ));
points = [0;critical];
values = zeros(size(points));
for j = 1:length(points)
    values(j) = score(points(j));
    if j > 1 && abs(values(j)) <= scoreTol
        rootsR(end+1,1) = points(j); %#ok<AGROW>
    end
end

% Each finite interval is monotone. A sign change therefore contains one root.
for j = 1:length(points)-1
    lo = points(j);
    hi = points(j+1);
    flo = values(j);
    fhi = values(j+1);
    if flo*fhi < 0
        rootsR(end+1,1) = bisectScoreRoot(score,lo,hi,flo,tol); %#ok<AGROW>
    end
end

% The final interval extends to infinity. Its limiting sign is available
% analytically, which lets us bracket a possible final crossing.
if isempty(critical)
    lo = 0;
    flo = score(0);
else
    lo = critical(end);
    flo = score(lo);
end
if abs(flo) > scoreTol
    [tailSign,tailValue] = scoreTail(nuI,nuJ,p,q2,q1,q0,baseI,baseJ);
    if tailSign ~= 0 && sign(flo) ~= tailSign
        hi = max(1,lo+max(1,lo));
        fhi = score(hi);
        maxRadius = 1e150;
        while sign(fhi) ~= tailSign && hi < maxRadius
            hi = min(2*hi+1,maxRadius);
            fhi = score(hi);
        end
        if sign(fhi) == tailSign
            rootsR(end+1,1) = bisectScoreRoot(score,lo,hi,flo,tol); %#ok<AGROW>
        else
            error('FSDA:overlapPairT:RootBracket', ...
                ['Could not bracket the final radial root within the ' ...
                'numerically supported radial range (q2=%.16g, q1=%.16g, ' ...
                'q0=%.16g, nuI=%.16g, nuJ=%.16g, scoreAtLastCritical=%.16g, ' ...
                'tailSign=%d).'], ...
                q2,q1,q0,nuI,nuJ,flo,tailSign);
        end
    elseif tailSign == 0 && abs(tailValue) <= scoreTol
        % A zero limiting score does not imply a finite root on the monotone
        % tail; any finite tangency was already retained above.
    end
end
rootsR = uniqueSortedWithTolerance(rootsR,tol);
end

function [numerator,denominator] = radialScoreDerivative(nu,p,q2,q1,q0)
if isinf(nu)
    numerator = [-q2,-q1];
    denominator = 1;
else
    A = 0.5*(nu+p);
    numerator = [-2*A*q2,-2*A*q1];
    denominator = [q2,2*q1,nu+q0];
end
end

function [tailSign,tailValue] = scoreTail(nuI,nuJ,p,q2,q1,q0,baseI,baseJ)
tailValue = NaN;
if ~isinf(nuI) && ~isinf(nuJ)
    if nuI > nuJ
        tailSign = 1;
    elseif nuI < nuJ
        tailSign = -1;
    else
        A = 0.5*(nuI+p);
        tailValue = baseJ-baseI-A*log(q2);
        if tailValue ~= 0
            tailSign = sign(tailValue);
        elseif q1 ~= 0
            % The limiting constant is zero. The leading 1/r term in the
            % score difference is -2*A*q1/(q2*r).
            tailSign = sign(-q1);
        else
            % With q1=0, the leading possible term is of order 1/r^2.
            tailSign = sign(nuI*(q2-1)-q0);
        end
    end
elseif isinf(nuI) && ~isinf(nuJ)
    tailSign = 1;
elseif ~isinf(nuI) && isinf(nuJ)
    tailSign = -1;
else
    % Both components are normal. The score difference is a quadratic in r.
    c2 = 0.5*(1-q2);
    c1 = -q1;
    c0 = baseJ-baseI-0.5*q0;
    if c2 ~= 0
        tailSign = sign(c2);
    elseif c1 ~= 0
        tailSign = sign(c1);
    else
        tailValue = c0;
        tailSign = sign(c0);
    end
end
end

function probability = radialPositiveIntervalProbability(score,rootsR,p,nu)
breaks = [0;rootsR(:);Inf];
probability = 0;
for j = 1:length(breaks)-1
    lo = breaks(j);
    hi = breaks(j+1);
    if isinf(hi)
        probe = lo + max(1,lo);
    else
        probe = lo + (hi-lo)/2;
    end
    if score(probe) > 0
        probability = probability + radialCDF(hi,p,nu) ...
            - radialCDF(lo,p,nu);
    end
end
probability = min(max(probability,0),1);
end

function value = radialCDF(r,p,nu)
if isinf(r)
    value = 1;
elseif r <= 0
    value = 0;
elseif isinf(nu)
    value = chi2cdf(r*r,p);
else
    % For a standard p-variate t, R^2/p has an F_{p,nu} distribution.
    value = fcdf((r*r)/p,p,nu);
end
end

function root = bisectScoreRoot(score,lo,hi,flo,tol)
for iter = 1:200
    mid = lo + (hi-lo)/2;
    fmid = score(mid);
    if fmid == 0 || (hi-lo) <= tol*max(1,abs(mid))
        root = mid;
        return
    end
    if sign(fmid) == sign(flo)
        lo = mid;
        flo = fmid;
    else
        hi = mid;
    end
end
root = lo + (hi-lo)/2;
end

function out = subtractPolynomials(a,b)
n = max(length(a),length(b));
a = [zeros(1,n-length(a)),a];
b = [zeros(1,n-length(b)),b];
out = a-b;
end

function c = trimLeadingZeros(c)
if isempty(c) || all(c == 0)
    c = 0;
    return
end
c = c/max(abs(c));
first = find(c ~= 0,1,'first');
c = c(first:end);
end

function values = uniqueSortedWithTolerance(values,tol)
if isempty(values)
    values = zeros(0,1);
    return
end
values = sort(values(:));
keep = true(size(values));
last = 1;
for j = 2:length(values)
    if abs(values(j)-values(last)) <= tol*max(1,abs(values(last)))
        keep(j) = false;
    else
        last = j;
    end
end
values = values(keep);
end

