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
%  S  : scatter or covariance matrices. Positive-definite 3D array of size
%       v-by-v-by-k. S(:,:,j) is the scatter matrix for a Student-t
%       component and the covariance matrix for a normal component.
%               Data Types - double
%  nu : degrees of freedom. Positive scalar or vector of length k. A finite
%       value specifies a Student-t component; Inf specifies a normal
%       component.
%               Data Types - double
%
%  Optional input arguments:
%
%  NumDirections : number of angular directions used for pairs with unequal
%       degrees of freedom or one Student-t and one normal component.
%       Integer scalar greater than or equal to 8. Default is 1024. The
%       angular rule is exact when v=1. This option is not used for
%       normal-normal pairs or equal-finite-nu Student-t pairs.
%               Example - 'NumDirections', 2048
%               Data Types - double
%  RootTolerance : positive relative tolerance used to isolate radial score
%       boundary roots for unequal-nu and mixed Student-t/normal pairs.
%       Default is 1e-10. This option is not used by the Davies branch.
%               Example - 'RootTolerance', 1e-8
%               Data Types - double
%  NumLaguerreNodes : number of generalized Gauss-Laguerre nodes used for
%       equal-finite-nu Student-t pairs. Integer scalar greater than or
%       equal to 8. Default is 128.
%               Example - 'NumLaguerreNodes', 256
%               Data Types - double
%  DaviesTolerance : tolerance passed to ncx2mixtcdf for each conditional
%       Gaussian quadratic-form probability in the equal-finite-nu branch.
%       Must be strictly between 0 and 1. Default is 1e-8.
%               Example - 'DaviesTolerance', 1e-9
%               Data Types - double
%  DaviesLimit : maximum number of integration terms passed to ncx2mixtcdf
%       in the equal-finite-nu branch. Positive integer scalar. Default is
%       1e6.
%               Example - 'DaviesLimit', 1e7
%               Data Types - double
%
%  Output:
%
%  OmegaMap : map of pairwise conditional misclassification probabilities.
%       Matrix of size k-by-k. OmegaMap(i,j) = w_{j|i} is the probability
%       that an observation from component i is assigned to component j
%       when i and j are compared. The diagonal elements are equal to 1.
%       For k>2 these are pairwise comparisons, not full-mixture
%       classification probabilities.
%
%  BarOmega : average overlap. Scalar. Average of the k*(k-1)/2 pairwise
%       overlaps.
%
%  MaxOmega : maximum overlap. Scalar. Maximum of
%       OmegaMap(i,j)+OmegaMap(j,i), for i ~= j.
%
%  StdOmega : standard deviation of overlap. Scalar. std across the k*(k-1)/2 pairwise overlaps,
%       using MATLAB's default sample-standard-deviation convention.
%
%  rcMax : largest overlap pair. Vector. Column vector of length 2 containing
%       the indices of the components producing MaxOmega.
%
%  summary : structure with fields BarOmega, MaxOmega, StdOmega, and rcMax,
%       containing the corresponding scalar summaries and maximizing pair.
%            summary.BarOmega=average overlap
%            summary.MaxOmega=max. overlap
%            summary.StdOmega=std overlap.
%
%  More About:
%
%  The pairwise overlap is the sum of the two directional probabilities,
%  as defined in Eq. (3) of the paper MRPT. OmegaMap(i,j)
%  stores the probability that component j wins against component i under
%  the source distribution of i. For more than two components, this is a
%  pairwise score comparison, not the error probability of the full
%  K-component classifier.
%
%  The routine dispatches each pair as follows:
%    * Normal-normal pairs use overlap, the exact Gaussian calculation.
%    * Student-t pairs with the same finite degrees of freedom use the
%      quadratic score comparison in Eq. (11) and scale-mixture integral in
%      Eq. (12). The conditional Gaussian quadratic form is given in
%      Eqs. (13) and (14), and its probability is evaluated by ncx2mixtcdf
%      using Davies' characteristic-function inversion. The outer gamma
%      integral is approximated by generalized Gauss-Laguerre quadrature
%      (Eq. (15)).
%    * Unequal-finite-nu Student-t pairs use the score event in Eq. (17).
%      Student-t/normal pairs use the mixed score in Eq. (21) and directional
%      events in Eq. (22). Both use the shared radial-angular representation
%      in Eq. (25):
%      radial winning intervals are found by root isolation, their
%      probabilities are source-CDF increments, and the directional average
%      is evaluated numerically. Proposition 7 gives the root bound.
%
%  The angular rule is exact in one dimension. For v=2 it uses a periodic
%  trapezoidal rule; for v>=3 it uses a deterministic unscrambled Sobol
%  direction set. In dimensions above one the result is deterministic for
%  fixed inputs and NumDirections, but no certified angular error estimate
%  is returned. RootTolerance controls radial-root isolation; it does not
%  bound angular integration error. DaviesTolerance and DaviesLimit control
%  the conditional quadratic-form calculation, while NumLaguerreNodes
%  controls the outer gamma-scale quadrature. These settings are numerical
%  controls, not a certified error bound for the final overlap.
%  All option values are validated on entry, even if a selected pairwise
%  method does not use a particular option.
%
%  The paper MRPT also gives exact CDF reductions for special configurations,
%  including equal-prior common-scatter Student-t pairs and concentric,
%  proportional-scatter pairs. This routine does not detect these cases as
%  separate branches: equal finite degrees of freedom still use Davies,
%  and unequal degrees of freedom or mixed Student-t/normal pairs still use
%  the radial-angular method. Normal-normal pairs remain on the exact
%  overlap branch.
%
%  For a Student-t component with degrees of freedom nu(j), S(:,:,j) is a
%  scatter matrix; its covariance is nu(j)/(nu(j)-2)*S(:,:,j) when nu(j)>2.
%  When nu(j)<=2, the covariance does not exist. For a normal component,
%  S(:,:,j) is its covariance matrix.
%
% See also: overlap, ncx2mixtcdf, aux.overlapPairT, MixSimT, MixSim
%
% References:
%
% Andrews, J. L., Wickins, J. R., Boers, N. M. and McNicholas, P. D. (2018),
% tEIGEN: An R package for model-based clustering and classification via the
% multivariate t distribution, Journal of Statistical Software, Vol. 83,
% No. 7, pp. 1-32. doi:10.18637/jss.v083.i07.
%
% Davies, R. B. (1973), Numerical inversion of a characteristic function,
% Biometrika, Vol. 60, pp. 415-417.
%
% Davies, R. B. (1980), The distribution of a linear combination of
% chi-square random variables, Applied Statistics, Vol. 29, pp. 323-333.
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
% Melnykov, V., Wang, Y., Melnykov, Y., Torti, F., Perrotta, D. 
% and Riani, M. (2024), On Simulating Skewed and Cluster-Weighted Data for
% Studying Performance of Clustering Algorithms, Journal of Computational
% and Graphical Statistics, 33(1), 303–309.
%
% Melnykov, V., Riani, M., Perrotta, D. and Torti, F. (2027), Pairwise
% Overlap in Multivariate Student Mixtures: Deterministic Evaluation,
% Radial Reductions, and Target Calibration, manuscript submitted for
% publication. [MRPT]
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
    % Compare Davies and directional calculations for equal finite df.
    k = 2;
    v = 2;
    Pi = [0.35 0.65];
    Mu = [-1.0 0.0; 1.25 0.9];
    S = cat(3,[1.00 0.35;0.35 0.80], ...
        [0.75 -0.18;-0.18 1.25]);
    nu = [5 5];

    % overlapT selects the Davies calculation for this equal-nu pair.
    tic
    [OmegaDavies,BarOmegaDavies] = overlapT( ...
        k,v,Pi,Mu,S,nu,'NumLaguerreNodes',128);
    timeDavies = toc;

    % Evaluate the same pair with the directional method.
    tic
    [w2given1,w1given2] = aux.overlapPairT( ...
        Mu(1,:),S(:,:,1),nu(1),Pi(1), ...
        Mu(2,:),S(:,:,2),nu(2),Pi(2), ...
        'NumDirections',16384,'RootTolerance',1e-10);
    timeDirectional = toc;

    OmegaDirectional = [1 w2given1;w1given2 1];
    BarOmegaDirectional = w2given1+w1given2;
    fprintf('BarOmega: Davies %.8g; directional %.8g\n', ...
        BarOmegaDavies,BarOmegaDirectional);
    fprintf('Maximum map difference: %.3g\n', ...
        max(abs(OmegaDavies(:)-OmegaDirectional(:))));
    fprintf('Elapsed time: Davies %.3g s; directional %.3g s\n', ...
        timeDavies,timeDirectional);
    disp(OmegaDavies)
    disp(OmegaDirectional)
%}

%{
    %% Compare Davies and directional methods for five equal-nu components.
    k = 5;
    v = 2;
    Pi = [0.15 0.20 0.25 0.18 0.22];
    Mu = [-2.0 -0.5;
          -0.8  1.5;
           0.8 -1.6;
           2.0  0.6;
           0.2  2.2];

    S = zeros(v,v,k);
    S(:,:,1) = [1.00  0.20;  0.20 0.85];
    S(:,:,2) = [0.90 -0.15; -0.15 1.20];
    S(:,:,3) = [1.10  0.25;  0.25 0.90];
    S(:,:,4) = [0.80  0.10;  0.10 1.30];
    S(:,:,5) = [1.20 -0.20; -0.20 0.85];
    nu = 5*ones(1,k);

    % overlapT uses Davies for all equal-nu pairs.
    tic
    [OmegaDavies,BarOmegaDavies] = overlapT( ...
        k,v,Pi,Mu,S,nu,'NumLaguerreNodes',128);
    timeDavies = toc;

    % Compute the same pairwise overlaps directly with the directional method.
    OmegaDirectional = eye(k);
    pairValues = zeros(k*(k-1)/2,1);
    counter = 0;

    tic
    for i = 1:k-1
        for j = i+1:k
            [wJgivenI,wIgivenJ] = aux.overlapPairT( ...
                Mu(i,:),S(:,:,i),nu(i),Pi(i), ...
                Mu(j,:),S(:,:,j),nu(j),Pi(j), ...
                'NumDirections',8192,'RootTolerance',1e-10);

            OmegaDirectional(i,j) = wJgivenI;
            OmegaDirectional(j,i) = wIgivenJ;
            counter = counter+1;
            pairValues(counter) = wJgivenI+wIgivenJ;
        end
    end
    timeDirectional = toc;

    BarOmegaDirectional = mean(pairValues);
    fprintf('BarOmega: Davies %.8g; directional %.8g\n', ...
        BarOmegaDavies,BarOmegaDirectional);
    fprintf('Maximum map difference: %.3g\n', ...
        max(abs(OmegaDavies(:)-OmegaDirectional(:))));
    fprintf('Elapsed time: Davies %.3g s; directional %.3g s\n', ...
        timeDavies,timeDirectional);

    disp('Davies overlap map')
    disp(OmegaDavies)
    disp('Directional overlap map')
    disp(OmegaDirectional)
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
    % Equal finite df are routed through the Davies calculation.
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
v = double(v);
if ~isnumeric(Pi) || ~isvector(Pi) || numel(Pi) ~= k || ...
        ~isreal(Pi) || any(~isfinite(Pi(:))) || any(Pi(:) <= 0)
    error('FSDA:overlapT:WrongPi', ...
        'Pi must be a positive finite vector with k elements.');
end
Pi = double(Pi(:));
if abs(sum(Pi)-1) > 1e-10
    error('FSDA:overlapT:WrongPi', ...
        'The elements of Pi must sum to 1.');
end
if ~isnumeric(Mu) || ~isreal(Mu) || ~isequal(size(Mu),[k v]) || ...
        any(~isfinite(Mu(:)))
    error('FSDA:overlapT:WrongMu', ...
        'Mu must be a finite real k-by-v matrix.');
end
Mu = double(Mu);
if ~isnumeric(S) || ~isreal(S) || ndims(S) > 3 || ...
        size(S,1) ~= v || size(S,2) ~= v || size(S,3) ~= k || ...
        any(~isfinite(S(:)))
    error('FSDA:overlapT:WrongS', ...
        'S must be a finite real v-by-v-by-k array.');
end
S = double(S);
for component = 1:k
    Scomponent = S(:,:,component);
    symmetryTolerance = 100*eps*max(norm(Scomponent,'fro'),realmin);
    if norm(Scomponent-Scomponent','fro') > symmetryTolerance
        error('FSDA:overlapT:WrongS', ...
            'S(:,:, %d) must be symmetric.',component);
    end
    % Remove only round-off-level asymmetry before the Cholesky check and
    % before passing the matrix to overlap or the radial calculation.
    Scomponent = (Scomponent+Scomponent')/2;
    [~,cholFlag] = chol(Scomponent,'lower');
    if cholFlag ~= 0
        error('FSDA:overlapT:WrongS', ...
            'S(:,:, %d) must be positive definite.',component);
    end
    S(:,:,component) = Scomponent;
end
if ~isnumeric(nu) || ~isreal(nu) || isempty(nu) || ...
        ~(isscalar(nu) || (isvector(nu) && numel(nu) == k))
    error('FSDA:overlapT:WrongNu', ...
        'nu must be a positive scalar or a vector of length k.');
end
nu = double(nu);
if isscalar(nu)
    nu = repmat(nu,k,1);
else
    nu = nu(:);
end
if any(isnan(nu)) || any(nu <= 0)
    error('FSDA:overlapT:WrongNu', ...
        'Degrees of freedom must be positive finite values or Inf.');
end

numDirectionsdef = 1024;
rootToldef = 1e-10;
numLaguerreNodesdef = 128;
daviesToldef = 1e-8;
daviesLimitdef = 1e6;
options = struct('NumDirections',numDirectionsdef, ...
    'RootTolerance',rootToldef, ...
    'NumLaguerreNodes',numLaguerreNodesdef, ...
    'DaviesTolerance',daviesToldef, ...
    'DaviesLimit',daviesLimitdef);

[varargin{:}] = convertStringsToChars(varargin{:});
UserOptions = varargin(1:2:length(varargin));
if ~isempty(UserOptions)

    % Check that every option is followed by a value.
    if length(varargin) ~= 2*length(UserOptions)
        error('FSDA:overlapT:WrongInputOpt', ...
            ['Number of supplied options is invalid. Probably values ', ...
             'for some parameters are missing.']);
    end

    % Check that option names are character vectors and are recognized.
    if ~all(cellfun(@ischar,UserOptions))
        error('FSDA:overlapT:WrongInputOpt', ...
            'Option names must be character vectors or string scalars.');
    end
    inpchk = isfield(options,UserOptions);
    WrongOptions = UserOptions(inpchk==0);
    if ~isempty(WrongOptions)
        disp(strcat('Non existent user option found->',char(WrongOptions{:})))
        error('FSDA:overlapT:NonExistInputOpt', ...
            'In total %d non-existent user options found.',length(WrongOptions));
    end

    % Store the values supplied by the user in the options structure.
    for ii = 1:2:length(varargin)
        options.(varargin{ii}) = varargin{ii+1};
    end
end

numDirections = options.NumDirections;
rootTol = options.RootTolerance;
numLaguerreNodes = options.NumLaguerreNodes;
daviesTol = options.DaviesTolerance;
daviesLimit = options.DaviesLimit;

% Validate the option values.
if ~isnumeric(numDirections) || ~isscalar(numDirections) || ...
        ~isreal(numDirections) || ~isfinite(numDirections) || ...
        numDirections < 8 || numDirections ~= floor(numDirections)
    error('FSDA:overlapT:WrongNumDirections', ...
        'NumDirections must be an integer scalar greater than or equal to 8.');
end
if ~isnumeric(rootTol) || ~isscalar(rootTol) || ~isreal(rootTol) || ...
        ~isfinite(rootTol) || rootTol <= 0
    error('FSDA:overlapT:WrongRootTolerance', ...
        'RootTolerance must be a positive finite scalar.');
end
if ~isnumeric(numLaguerreNodes) || ~isscalar(numLaguerreNodes) || ...
        ~isreal(numLaguerreNodes) || ~isfinite(numLaguerreNodes) || ...
        numLaguerreNodes < 8 || numLaguerreNodes ~= floor(numLaguerreNodes)
    error('FSDA:overlapT:WrongNumLaguerreNodes', ...
        ['NumLaguerreNodes must be an integer scalar greater than or ', ...
         'equal to 8.']);
end
if ~isnumeric(daviesTol) || ~isscalar(daviesTol) || ...
        ~isreal(daviesTol) || ~isfinite(daviesTol) || ...
        daviesTol <= 0 || daviesTol >= 1
    error('FSDA:overlapT:WrongDaviesTolerance', ...
        'DaviesTolerance must be a finite scalar between 0 and 1.');
end
if ~isnumeric(daviesLimit) || ~isscalar(daviesLimit) || ...
        ~isreal(daviesLimit) || ~isfinite(daviesLimit) || ...
        daviesLimit < 1 || daviesLimit ~= floor(daviesLimit)
    error('FSDA:overlapT:WrongDaviesLimit', ...
        'DaviesLimit must be a positive integer scalar.');
end

% If all components are normal, preserve overlap's exact Gaussian route.
% Its directional probability is the Gaussian comparison in
% Eq. (28) in the paper MRPT.
if all(isinf(nu))
    [OmegaMap, BarOmega, MaxOmega, StdOmega, rcMax] = ...
        overlap(k,v,Pi,Mu,S);
else
    OmegaMap = eye(k);
    nPairs = k*(k-1)/2;
    pairValues = zeros(nPairs,1);
    pairIndex = zeros(nPairs,2);
    counter = 0;
    laguerreNuCache = zeros(0,1);
    laguerreRules = cell(0,2);

    for i = 1:k-1
        for j = i+1:k
            if isinf(nu(i)) && isinf(nu(j))
                % Keep normal-normal pairs exact, including in mixed mixtures.
                % Rescaling these two priors does not change their score
                % boundary and gives overlap the required pairwise mixture.
                pairPi = Pi([i j]);
                pairPi = pairPi/sum(pairPi);
                pairMu = Mu([i j],:);
                pairS = S(:,:,[i j]);
                pairMap = overlap(2,v,pairPi,pairMu,pairS);
                wJgivenI = pairMap(1,2);
                wIgivenJ = pairMap(2,1);
            elseif isfinite(nu(i)) && nu(i) == nu(j)
                % For equal finite nu, Eq. (11) gives a quadratic score
                % event. This branch conditions on the source gamma scale
                % (Eq. (12)) and evaluates the conditional Gaussian
                % quadratic-form probability in Eq. (14) by
                % Davies' method. NumDirections is not used in this branch.
                ruleIndex = find(laguerreNuCache == nu(i),1);
                if isempty(ruleIndex)
                    [laguerreNodes,laguerreWeights] = ...
                        generalizedLaguerreGammaRule(numLaguerreNodes,nu(i)/2);
                    laguerreNuCache(end+1,1) = nu(i); %#ok<AGROW>
                    laguerreRules{end+1,1} = laguerreNodes; %#ok<AGROW>
                    laguerreRules{end,2} = laguerreWeights;
                    ruleIndex = numel(laguerreNuCache);
                end
                [wJgivenI,wIgivenJ] = commonNuPairDavies( ...
                    Mu(i,:),S(:,:,i),Pi(i),Mu(j,:),S(:,:,j),Pi(j),nu(i), ...
                    laguerreRules{ruleIndex,1},laguerreRules{ruleIndex,2}, ...
                    daviesTol,daviesLimit);
            else % unequal finite nu or one finite nu and one Inf
                % These unequal-df and mixed-family pairs use the shared
                % radial-angular method, Eq. (25). Their score comparisons
                % are in Eq. (17) for unequal finite df and Eqs. (21)--(22)
                % for mixed pairs. Radial roots are isolated as described in
                % Proposition 7.
                [wJgivenI,wIgivenJ] = aux.overlapPairT( ...
                    Mu(i,:),S(:,:,i),nu(i),Pi(i), ...
                    Mu(j,:),S(:,:,j),nu(j),Pi(j), ...
                    'NumDirections',numDirections, ...
                    'RootTolerance',rootTol);
            end
            OmegaMap(i,j) = wJgivenI;
            OmegaMap(j,i) = wIgivenJ;
            counter = counter+1;
            % An unordered pair contributes omega_ij = w_{j|i}+w_{i|j},
            % exactly as defined in Eq. (3).
            pairValues(counter) = wJgivenI+wIgivenJ;
            pairIndex(counter,:) = [i j];
        end
    end

    [MaxOmega,indexMax] = max(pairValues);
    BarOmega = mean(pairValues);
    StdOmega = std(pairValues);
    rcMax = pairIndex(indexMax,:)';
end
% BarOmega, MaxOmega, and StdOmega summarize the pairwise quantities from
% Eq. (3); StdOmega uses MATLAB's sample convention.
summary = struct('BarOmega',BarOmega,'MaxOmega',MaxOmega, ...
    'StdOmega',StdOmega,'rcMax',rcMax);
end

function [wJgivenI,wIgivenJ] = commonNuPairDavies( ...
    muI,SI,piI,muJ,SJ,piJ,nu,nodes,weights,daviesTol,daviesLimit)
% commonNuPairDavies evaluates both directions by gamma-scale quadrature.
% The pairwise score event, scale-mixture integral, and quadrature are in
% Eqs. (11), (12), and (15), respectively.
wJgivenI = commonNuDirectionDavies( ...
    muI,SI,piI,muJ,SJ,piJ,nu,nodes,weights,daviesTol,daviesLimit);
wIgivenJ = commonNuDirectionDavies( ...
    muJ,SJ,piJ,muI,SI,piI,nu,nodes,weights,daviesTol,daviesLimit);
end

function probability = commonNuDirectionDavies( ...
    muI,SI,piI,muJ,SJ,piJ,nu,nodes,weights,daviesTol,daviesLimit)
% commonNuDirectionDavies integrates a conditional Gaussian quadratic tail.
% The matrix, linear term, and constant correspond to the quadratic-form
% parameters in Eqs. (13) and (14); coefficients are scaled together to
% avoid overflow without changing the event.
p = numel(muI);
LI = chol(SI,'lower');
LJ = chol(SJ,'lower');
delta = muI-muJ;
SJdelta = SJ\delta(:);
B = LI'*(SJ\LI);
B = (B+B')/2;
b = LI'*SJdelta;
e = delta*SJdelta;

logAi = log(piI)-sum(log(diag(LI)));
logAj = log(piJ)-sum(log(diag(LJ)));
exponent = (nu+p)/2;
logRho = (logAi-logAj)/exponent;

% Rescale the score inequality by max(1,rho) to avoid overflow.
if logRho >= 0
    aI = exp(-logRho);
    aJ = 1;
else
    aI = 1;
    aJ = exp(logRho);
end
M = aI*eye(p)-aJ*B;
M = (M+M')/2;

tau = 2*nodes/nu;
conditionalProbability = zeros(size(tau));
for m = 1:numel(tau)
    ell = -aJ*sqrt(tau(m))*b;
    constant = -tau(m)*(aJ*e+nu*(aJ-aI));
    conditionalProbability(m) = gaussianQuadraticRightTail( ...
        M,ell,constant,daviesTol,daviesLimit);
end
% The weighted sum is the generalized Gauss-Laguerre approximation in
% Eq. (15) for this source direction.
probability = sum(weights(:).*conditionalProbability(:));
probability = min(max(probability,0),1);
end

function probability = gaussianQuadraticRightTail(M,ell,constant,daviesTol,daviesLimit)
% gaussianQuadraticRightTail computes P(Z'*M*Z+2*ell'*Z+constant > 0).
% This is the conditional event in Eq. (14).
% Diagonalization writes it as a weighted noncentral-chi-square sum plus an
% independent normal term for numerically zero eigenvalues; ncx2mixtcdf
% evaluates the resulting generalized Gaussian quadratic-form tail.
M = (M+M')/2;
[O,D] = eig(M);
lambda = diag(D);
eta = O'*ell;
eigenTolerance = 100*numel(lambda)*eps(max(1,norm(M,'fro')));
nonzero = abs(lambda) > eigenTolerance;
sigma = 2*norm(eta(~nonzero));

if ~any(nonzero)
    if sigma > 0
        probability = normcdf(constant/sigma);
    elseif constant > 0
        probability = 1;
    elseif constant < 0
        probability = 0;
    else
        probability = 0.5;
    end
    return
end

lambdaNZ = lambda(nonzero);
etaNZ = eta(nonzero);
shift = constant-sum((etaNZ.^2)./lambdaNZ);
degreesOfFreedom = ones(size(lambdaNZ));
noncentrality = (etaNZ./lambdaNZ).^2;
[cdfValue,daviesTrace,ifault] = ncx2mixtcdf(-shift,degreesOfFreedom, ...
    lambdaNZ,noncentrality,'sigma',sigma,'lim',daviesLimit, ...
    'tol',daviesTol);
if ifault == 1 || ifault == 3 || ifault == 4 || ~isfinite(cdfValue)
    error('FSDA:overlapT:DaviesFailure', ...
        ['ncx2mixtcdf did not return a usable value for a common-nu ', ...
         'pair (ifault=%d). Increase DaviesLimit or relax ', ...
         'DaviesTolerance, and inspect ncx2mixtcdf ifault documentation.'], ...
         ifault);
elseif ifault == 2
    error('FSDA:overlapT:DaviesRoundoff', ...
        ['ncx2mixtcdf reported potentially significant round-off for a ', ...
         'common-nu pair (ifault=2). Davies trace: %s'], ...
         mat2str(daviesTrace,4));
end
probability = 1-min(max(cdfValue,0),1);
end

function [nodes,weights] = generalizedLaguerreGammaRule(n,alpha)
% generalizedLaguerreGammaRule returns normalized nodes and weights for
% x^(alpha-1)*exp(-x)/Gamma(alpha), using the Golub-Welsch construction.
% Here alpha=nu/2 and the rule approximates Eq. (15).
index = (0:n-1)';
jacobi = diag(2*index+alpha);
if n > 1
    offIndex = (1:n-1)';
    offDiagonal = sqrt(offIndex.*(offIndex+alpha-1));
    jacobi = jacobi+diag(offDiagonal,1)+diag(offDiagonal,-1);
end
[eigenvectors,eigenvalues] = eig((jacobi+jacobi')/2);
[nodes,order] = sort(diag(eigenvalues));
weights = (eigenvectors(1,order)').^2;
weights = weights/sum(weights);
end

%FScategory:CLUS-MixSim
