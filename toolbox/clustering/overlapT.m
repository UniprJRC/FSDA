function [OmegaMap, BarOmega, MaxOmega, StdOmega, rcMax, summary] = overlapT(k, v, Pi, Mu, S, nu, varargin)
%overlapT computes pairwise overlap probabilities for mixtures with Student-t and normal components.
%
%<a href="matlab: docsearchFS('overlapT')">Link to the help function</a>
%
%  Required input arguments:
%
%  k  : number of components (groups). Integer. Scalar greater than or equal
%       to 2.
%               Data Types - int16|int32|int64|single|double
%  v  : dimensionality (number of variables). Positive integer scalar.
%               Data Types - int16|int32|int64|single|double
%  Pi : mixing proportions. Vector of length k containing positive
%       proportions. The sum of the elements of Pi is 1.
%               Data Types - double
%  Mu : component locations. Matrix of size k-by-v. Each row contains the
%       location of one component.
%               Data Types - double
%  S  : scatter or covariance matrices. 3D array of size v-by-v-by-k.
%       S(:,:,j) is the scatter matrix for a Student-t component and the
%       covariance matrix for a normal component.
%               Data Types - double
%  nu : degrees of freedom. Positive scalar or vector of length k. A finite
%       value specifies a Student-t component; Inf specifies a normal
%       component.
%               Data Types - double
%
%  Optional input arguments:
%
%  NumDirections : number of angular directions for pairs containing at
%       least one finite nu. Integer scalar. Default is 1024. The angular
%       rule is exact when v=1.
%               Example - 'NumDirections', 2048
%               Data Types - double
%  RootTolerance : relative tolerance used for radial root isolation.
%       Scalar. Default is 1e-10.
%               Example - 'RootTolerance', 1e-8
%               Data Types - double
%
%  Output:
%
%  OmegaMap : map of conditional misclassification probabilities. Matrix. Matrix
%       of size k-by-k. OmegaMap(i,j) = w_{j|i} is the probability that an
%       observation from component i is assigned to component j. The
%       diagonal elements are equal to 1.
%
%  BarOmega : average overlap. Scalar. Average of the k*(k-1)/2 pairwise
%       overlaps.
%
%  MaxOmega : maximum overlap. Scalar. Maximum of
%       OmegaMap(i,j)+OmegaMap(j,i), for i ~= j.
%
%  StdOmega : std overlap. Scalar. Standard deviation of the k*(k-1)/2 pairwise overlaps.
%
%  rcMax : largest overlap pair. Vector. Column vector of length 2 containing
%       the indices of the components producing MaxOmega.
%
%  summary : summary structure. structure. Structure containing fields
%            summary.BarOmega=average overlap
%            summary.MaxOmega=max. overlap
%            summary.StdOmega=std overlap.
%            summary.rcMax=pair with largest overlap.
%
%  More About:
%
%  For pairs of normal components, the exact calculation in overlap is
%  used. For pairs containing a finite-nu component, the radial calculation
%  in aux.overlapPairT is used. It is exact over directions when v=1 and
%  uses numerical angular integration when v>=2. The calculation is
%  deterministic for fixed inputs. No angular integration error estimate is
%  returned.
%
%  For a Student-t component with degrees of freedom nu(j), the covariance
%  matrix is nu(j)/(nu(j)-2)*S(:,:,j) when nu(j)>2. When nu(j)<=2, the
%  covariance matrix does not exist.
%
% See also: overlap, aux.overlapPairT, MixSimT, MixSim
%
% References:
%
% Andrews, J. L., Wickins, J. R., Boers, N. M. and McNicholas, P. D. (2018),
% tEIGEN: An R package for model-based clustering and classification via the
% multivariate t distribution, Journal of Statistical Software, Vol. 83,
% No. 7, pp. 1-32. doi:10.18637/jss.v083.i07.
%
% Maitra, R. and Melnykov, V. (2010), Simulating data to study performance
% of finite mixture modeling and clustering algorithms, The Journal of
% Computational and Graphical Statistics, Vol. 19, pp. 354-376.
%
% Melnykov, V., Chen, W.-C. and Maitra, R. (2012), MixSim: An R Package
% for Simulating Data to Study Performance of Clustering Algorithms,
% Journal of Statistical Software, Vol. 51, pp. 1-25.
%
% Riani, M., Cerioli, A., Perrotta, D. and Torti, F. (2015), Simulating
% mixtures of multivariate data with fixed cluster overlap in FSDA,
% Advances in Data Analysis and Classification, Vol. 9, pp. 461-481.
%
% Required Toolboxes: Statistics and Machine Learning Toolbox
%
% Copyright 2026.
% Written by FSDA team
%
%<a href="matlab: docsearchFS('overlapT')">Link to the help function</a>
%
%$LastChangedDate::                      $: Date of the last commit

% Examples:

%{
    %% Compute the pairwise overlaps for a Student-t and normal mixture.
    k = 2;
    v = 2;
    Pi = [0.4 0.6];
    Mu = [0 0; 1 0];
    S = cat(3,eye(2),[1 0.3;0.3 1.5]);
    nu = [5 Inf];
    [OmegaMap, BarOmega, MaxOmega, StdOmega, rcMax, summary] = ...
        overlapT(k,v,Pi,Mu,S,nu,'NumDirections',2048);

    disp(OmegaMap)
    disp(summary)
%}

%{
    %% With normal components, overlapT uses the exact calculation in overlap.
    k = 2;
    v = 2;
    Pi = [0.5 0.5];
    Mu = [0 0; 2 0];
    S = cat(3,eye(2),eye(2));
    nu = Inf;
    [OmegaMapT, BarOmegaT, MaxOmegaT] = overlapT(k,v,Pi,Mu,S,nu);
    [OmegaMap, BarOmega, MaxOmega] = overlap(k,v,Pi,Mu,S);
%}

%{
    %% Iris data: use the known species labels and degrees of freedom from tEIGEN.
    % Loads meas and species from Fisher iris
    load fisheriris                 
    componentNames = {'setosa','versicolor','virginica'};
    k = numel(componentNames);
    v = size(meas,2);
    Pi = zeros(1,k);
    Mu = zeros(k,v);
    V = zeros(v,v,k);
    for j = 1:k
        id = strcmp(species,componentNames{j});
        Pi(j) = sum(id)/numel(species);
        Mu(j,:) = mean(meas(id,:),1);
        V(:,:,j) = cov(meas(id,:));
    end
    
    % Mu and V use the true species labels; the degrees of freedom below
    % are taken from the separate tEIGEN mixture fits.
    % The component-specific tEIGEN estimates are ordered by their dominant
    % species assignments: setosa, versicolor, and virginica. The common-df
    % fit estimates one shared value for all three components.
    nuSpecific = [71.119328 53.063960 4.915117];
    nuCommon = 12.177970*ones(1,k);

    % V contains the within-species sample covariances. Convert each one to
    % the Student-t scatter matrix so that the fitted t covariance equals V.
    SSpecific = zeros(v,v,k);
    SCommon = zeros(v,v,k);
    for j = 1:k
        SSpecific(:,:,j) = ((nuSpecific(j)-2)/nuSpecific(j))*V(:,:,j);
        SCommon(:,:,j) = ((nuCommon(j)-2)/nuCommon(j))*V(:,:,j);
    end
    
    [OmegaMapSpecific, BarOmegaSpecific, MaxOmegaSpecific, ...
        StdOmegaSpecific, rcMaxSpecific, summarySpecific] = ...
        overlapT(k,v,Pi,Mu,SSpecific,nuSpecific,'NumDirections',16384);
    [OmegaMapCommon, BarOmegaCommon, MaxOmegaCommon, ...
        StdOmegaCommon, rcMaxCommon, summaryCommon] = ...
        overlapT(k,v,Pi,Mu,SCommon,nuCommon,'NumDirections',16384);
    
    % Rows and columns of each map follow componentNames.
    disp(componentNames')
    disp('Overlap map specific df')
    disp(array2table(OmegaMapSpecific,"RowNames",componentNames,"VariableNames",componentNames))
    disp(summarySpecific)
    disp('Overlap map common df')
    disp(array2table(OmegaMapCommon,"RowNames",componentNames,"VariableNames",componentNames))
    disp(summaryCommon)
%}

%% Beginning of code

if nargin < 6
    error('FSDA:overlapT:MissingInputs', ...
        'Not all input terms have been supplied (at least 6 input terms are needed)')
end

if ~isnumeric(k) || ~isscalar(k) || ~isreal(k) || ...
        ~isfinite(k) || k < 2 || k ~= floor(k)
    error('FSDA:overlapT:WrongK', ...
        'k must be an integer scalar greater than or equal to 2.');
end
if ~isnumeric(v) || ~isscalar(v) || ~isreal(v) || ...
        ~isfinite(v) || v < 1 || v ~= floor(v)
    error('FSDA:overlapT:WrongV', ...
        'v must be a positive integer scalar.');
end
if ~isnumeric(Pi) || ~isvector(Pi) || numel(Pi) ~= k || ...
        ~isreal(Pi) || any(~isfinite(Pi(:))) || any(Pi(:) <= 0)
    error('FSDA:overlapT:WrongPi', ...
        'Pi must be a positive finite vector with k elements.');
end
Pi = Pi(:);
if abs(sum(Pi)-1) > 1e-10
    error('FSDA:overlapT:WrongPi', ...
        'The elements of Pi must sum to 1.');
end
if ~isnumeric(Mu) || ~isreal(Mu) || ~isequal(size(Mu),[k v]) || ...
        any(~isfinite(Mu(:)))
    error('FSDA:overlapT:WrongMu', ...
        'Mu must be a finite real k-by-v matrix.');
end
if ~isnumeric(S) || ~isreal(S) || ndims(S) > 3 || ...
        size(S,1) ~= v || size(S,2) ~= v || size(S,3) ~= k || ...
        any(~isfinite(S(:)))
    error('FSDA:overlapT:WrongS', ...
        'S must be a finite real v-by-v-by-k array.');
end
if ~isnumeric(nu) || ~isreal(nu) || isempty(nu) || ...
        ~(isscalar(nu) || numel(nu) == k)
    error('FSDA:overlapT:WrongNu', ...
        'nu must be a positive scalar or a vector of length k.');
end
if isscalar(nu)
    nu = repmat(nu,k,1);
else
    nu = nu(:);
end
if any(isnan(nu)) || any(nu <= 0)
    error('FSDA:overlapT:WrongNu', ...
        'Degrees of freedom must be positive finite values or Inf.');
end

parser = inputParser;
parser.FunctionName = 'overlapT';
addParameter(parser,'NumDirections',1024, ...
    @(x) isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && ...
    x >= 8 && x == floor(x));
addParameter(parser,'RootTolerance',1e-10, ...
    @(x) isnumeric(x) && isscalar(x) && isreal(x) && ...
    isfinite(x) && x > 0);
parse(parser,varargin{:});
numDirections = parser.Results.NumDirections;
rootTol = parser.Results.RootTolerance;

% Preserve the exact Gaussian calculation when every component is normal.
if all(isinf(nu))
    [OmegaMap, BarOmega, MaxOmega, StdOmega, rcMax] = ...
        overlap(k,v,Pi,Mu,S);
else
    OmegaMap = eye(k);
    nPairs = k*(k-1)/2;
    pairValues = zeros(nPairs,1);
    pairIndex = zeros(nPairs,2);
    counter = 0;

    for i = 1:k-1
        for j = i+1:k
            if isinf(nu(i)) && isinf(nu(j))
                % Keep normal-normal pairs exact, including in mixed mixtures.
                pairPi = Pi([i j]);
                pairPi = pairPi/sum(pairPi);
                pairMu = Mu([i j],:);
                pairS = S(:,:,[i j]);
                pairMap = overlap(2,v,pairPi,pairMu,pairS);
                wJgivenI = pairMap(1,2);
                wIgivenJ = pairMap(2,1);
            else
                [wJgivenI,wIgivenJ] = aux.overlapPairT( ...
                    Mu(i,:),S(:,:,i),nu(i),Pi(i), ...
                    Mu(j,:),S(:,:,j),nu(j),Pi(j), ...
                    'NumDirections',numDirections, ...
                    'RootTolerance',rootTol);
            end
            OmegaMap(i,j) = wJgivenI;
            OmegaMap(j,i) = wIgivenJ;
            counter = counter+1;
            pairValues(counter) = wJgivenI+wIgivenJ;
            pairIndex(counter,:) = [i j];
        end
    end

    [MaxOmega,indexMax] = max(pairValues);
    BarOmega = mean(pairValues);
    StdOmega = std(pairValues);
    rcMax = pairIndex(indexMax,:)';
end
summary = struct('BarOmega',BarOmega,'MaxOmega',MaxOmega, ...
    'StdOmega',StdOmega,'rcMax',rcMax);
end
%FScategory:CLUS-MixSim
