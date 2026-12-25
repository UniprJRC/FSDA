function [out]  = MixSimT(k,v,nu,varargin)
%MixSimT generates k multivariate t components in v dimensions with given overlap
%
%<a href="matlab: docsearchFS('MixSimT')">Link to the help function</a>
%
%
%  Required input arguments:
%
%            k: number of groups (components). Scalar.
%               Desired number of groups.
%               Data Types - int16|int32|int64|single|double
%            v: number of dimensions (variables). Scalar.
%               Desired number of variables.
%               Data Types - int16|int32|int64|single|double
%           nu: degrees of freedom. Scalar or vector of length k.
%               If nu is a scalar, the same degrees of freedom are used for
%               all components. If nu is a vector, nu(j) is the degrees of
%               freedom of component j. Inf specifies a normal component.
%               Data Types - double
%
%  Optional input arguments:
%
%    BarOmega : Requested average overlap. Scalar in [0,2].
%               If MaxOmega is not specified, BarOmega is the target used
%               to calibrate the mixture. The default value is ''.
%               Example - 'BarOmega',0.05
%               Data Types - double
%    MaxOmega : Requested maximum overlap. Scalar in [0,2].
%               If BarOmega is empty, MaxOmega is the target used to
%               calibrate the mixture. If neither BarOmega nor MaxOmega is
%               specified, the default value is 0.15.
%               Example - 'MaxOmega',0.05
%               Data Types - double
%         sph : Scatter matrices. Scalar logical or structure.
%               When sph is a logical value:
%               sph=false (default) ==> non-spherical scatter matrices;
%               sph=true            ==> spherical scatter matrices.
%               The options hom, ecc and restrfactor have an effect only
%               when sph is a logical value.
%               When sph is a structure, it can contain the following fields.
%               sph.pars = a 3-letter character in the set:
%                'VVE','EVE','VVV','EVV','VEE','EEE','VEV','EEV','VVI',
%                'EVI','VEI','EEI','VII','EII', which specifies the type of
%                parsimonious Gaussian clustering model to generate.
%               sph.exactrestriction = logical. If true, the scatter
%                matrices are generated with the exact restrictions in
%                sph.cdet, sph.shw and sph.shb. If false, the restrictions
%                are treated as upper bounds, as in MixSim.
%               sph.cdet = scalar restriction factor for determinants
%                across groups.
%               sph.shw = scalar restriction factor for shape matrices
%                within each group.
%               sph.shb = scalar restriction factor for shape matrices
%                across groups.
%               Example - 'sph',false
%               Data Types - boolean or structure
%         hom : Equal scatter matrices. Scalar logical.
%               If hom=true, the same scatter matrix is generated for all
%               components. This option has an effect only when sph is a
%               logical value. Default is false.
%               Example - 'hom',true
%               Data Types - logical
%         ecc : Maximum eccentricity. Scalar in (0,1].
%               This option has an effect only when sph=false. The default
%               value is 0.9.
%               Example - 'ecc',0.8
%               Data Types - double
%  restrfactor: Eigenvalue restriction factor. Scalar greater than or equal
%               to 1. It limits the ratio between the largest and smallest
%               eigenvalues of the generated scatter matrices. This option
%               has an effect only when sph is a logical value. The default
%               value is ''.
%               Example - 'restrfactor',8
%               Data Types - double
%       PiLow : Smallest mixing proportion. Scalar in [0,1].
%               If the requested lower bound cannot be satisfied, equal
%               mixing proportions are used. The default value is 0.
%               Example - 'PiLow',0.1
%               Data Types - double
%         int : Simulation interval for the component locations. Vector of
%               length 2. The locations are generated uniformly on a
%               hypercube whose sides are specified by int. The default
%               value is [0 1].
%               Example - 'int',[0 2]
%               Data Types - double
%        resN : Number of mixture resimulations. Scalar.
%               Maximum number of generated mixtures tried to meet the
%               requested overlap target or targets. The default value is
%               10.
%               Example - 'resN',20
%               Data Types - double
%         tol : Tolerance for the requested overlap target or targets.
%               Scalar. The default value is 1e-5. This tolerance applies
%               to the overlap value computed with the selected angular
%               rule; it is not an error bound for the angular integration.
%               Example - 'tol',1e-4
%               Data Types - double
% NumDirections : Number of directions used by overlapT when v>=2.
%               Scalar integer. The default value is 1024. For v=1 the
%               directional calculation is exact.
%               Example - 'NumDirections',4096
%               Data Types - double
% RootTolerance : Relative tolerance used to isolate radial roots in
%               overlapT. The default value is 1e-10.
%               Example - 'RootTolerance',1e-8
%               Data Types - double
% MaxIterations : Maximum number of bisection iterations used in each
%               scatter-scale search. The default value is 30.
%               Example - 'MaxIterations',40
%               Data Types - double
%     Display : Level of display. Character.
%               'off' displays no output;
%               'notify' (default) displays a message when a generated
%               mixture does not meet all requested overlap targets;
%               'iter' displays the result of each resimulation.
%               Example - 'Display','off'
%               Data Types - character
%
%       Remark: The user should only specify the input arguments that need
%               to change from their default values. Each option name must
%               be followed by its value. The order of the options is
%               arbitrary.
%       Remark: If neither BarOmega nor MaxOmega is specified, the function
%               generates a mixture with MaxOmega=0.15.
%       Remark: When both BarOmega and MaxOmega are specified, the common
%               scatter multiplier is first calibrated to MaxOmega. The two
%               components attaining the maximum are then held fixed while
%               a second common multiplier is applied to the other
%               components to target BarOmega. The full overlap map is
%               recomputed and both targets must be met. The second
%               adjustment can change equality or restriction properties
%               of the generated scatter matrices.
%       Remark: StdOmega is computed and returned, but it cannot currently
%               be specified as a target.
%
%  Output:
%
%         out: structure which contains the following fields
%            out.Pi  = vector of length k containing the mixing
%                      proportions. sum(out.Pi)=1
%            out.Mu  = k-by-v matrix containing the component locations.
%                      Each row is the location vector of one component.
%             out.S  = v-by-v-by-k array containing the scatter matrices
%                      of the components. For a component with finite
%                      degrees of freedom nu>2, the covariance matrix is
%                      nu/(nu-2)*S. If nu<=2, the covariance does not exist.
%                      For a normal component, S is the covariance matrix.
%            out.Nu  = vector of length k containing the component degrees
%                      of freedom. Inf denotes a normal component.
%       out.OmegaMap = k-by-k matrix of conditional misclassification
%                      probabilities. OmegaMap(i,j)=w_{j|i}; the diagonal
%                      elements are equal to 1.
%       out.BarOmega = scalar. Average of the k*(k-1)/2 pairwise overlaps.
%       out.MaxOmega = scalar. Maximum pairwise overlap.
%       out.StdOmega = scalar. Standard deviation of the pairwise overlaps.
%         out.rcMax = vector of length 2 containing the indices of the
%                      components producing out.MaxOmega.
%   out.ScaleFactor = scalar common multiplier applied to the generated
%                      scatter matrices to calibrate the primary target.
%   out.ComponentScaleFactors = vector of length k with secondary
%                      component multipliers applied after ScaleFactor.
%                      It is all ones when only one target is specified.
%   out.Calibration = structure containing the requested and achieved
%                      target, tolerance, number of directions and
%                      iterations, resimulation count, and status message.
%                      It also contains the primary search's final log-scale
%                      bracket, bisection step count and log-bracket
%                      half-width when a sign-changing bracket is refined.
%          out.fail = flag value. 0 indicates that all requested overlap
%                      targets were met; 1 indicates that at least one
%                      target was not met.
%
%  More About:
%
%  The density of component $j$ with location $\mu_j$, scatter matrix $S_j$
%  and degrees of freedom $nu_j$ is
%
%  \[
%  f_j(x)=
%  \frac{\Gamma((\nu_j+v)/2)}
%       {\Gamma(\nu_j/2)(\nu_j\pi)^{v/2}|S_j|^{1/2}}
%  \left(1+\frac{(x-\mu_j)'S_j^{-1}(x-\mu_j)}{\nu_j}\right)^{-(\nu_j+v)/2}.
%  \]
%
%  When $\nu_j$=Inf, the component is normal with covariance matrix $S_j$.
%
%  Given two components $i$ and $j$ with mixing proportions $\pi_i$ and
%  $\pi_j$, the conditional misclassification probability $w_{j|i}$ is
%
%  \[
%  w_{j|i}=\Pr_i\{\pi_j f_j(X)>\pi_i f_i(X)\}.
%  \]
%
%  The pairwise overlap is $w_{j|i}+w_{i|j}$. OmegaMap contains the conditional
%  misclassification probabilities, with OmegaMap(i,j)=$w_{j|i}$. These
%  probabilities are computed by overlapT. Normal-normal pairs use the exact
%  Gaussian calculation in overlap; pairs containing a finite-nu component
%  use the directional radial calculation in overlapPairT. The directional
%  average is exact for v=1 and numerical for v>=2. Increase NumDirections
%  to assess angular refinement. No angular integration error estimate is
%  returned.
%
%  The function generates mixing proportions, locations and scatter
%  matrices. With one overlap target, a common scatter multiplier is
%  calibrated to that target. With both targets, a common multiplier first
%  calibrates MaxOmega. The scatter matrices of the two components attaining
%  this maximum are then held fixed, and a second multiplier is applied to
%  the other components to calibrate BarOmega. The full overlap map is
%  checked after this adjustment. If both targets cannot be met, a new
%  mixture is generated. The searches use bracketed bisection; monotonicity
%  is not guaranteed for every unequal-df mixture. For a sign-changing
%  primary bracket, the returned common scale is the exponential of the
%  final log-bracket midpoint. The log-scale distance to any root retained
%  in that bracket is at most half its final width. This bound concerns the
%  computed overlap objective and does not certify bracket detection or the
%  angular integration error.
%
%  Ties between identical component densities are split equally when their
%  mixing proportions are equal. Otherwise, the component with the larger
%  mixing proportion receives the tie.
%
%  See also: MixSim, overlap, overlapT, simdataset
%
%  References:
%
%  Maitra, R. and Melnykov, V. (2010), Simulating data to study performance
%  of finite mixture modeling and clustering algorithms, The Journal of
%  Computational and Graphical Statistics, Vol. 19, pp. 354-376.
%
%  Melnykov, V., Chen, W.-C. and Maitra, R. (2012), MixSim: An R Package
%  for Simulating Data to Study Performance of Clustering Algorithms,
%  Journal of Statistical Software, Vol. 51, pp. 1-25.
%
%  Riani, M., Cerioli, A., Perrotta, D. and Torti, F. (2015), Simulating
%  mixtures of multivariate data with fixed cluster overlap in FSDA,
%  Advances in Data Analysis and Classification, Vol. 9, pp. 461-481.
%
% Melnykov, V., Riani, M., Perrotta, D. and Torti, F. (2027), Pairwise
% Overlap in Multivariate Student Mixtures: Deterministic Evaluation,
% Radial Reductions, and Target Calibration, manuscript submitted for
% publication. [MRPT]
%
% Copyright 2026.
% Written by FSDA team
%
%<a href="matlab: docsearchFS('MixSimT')">Link to the help function</a>
%
%$LastChangedDate::                      $: Date of the last commit
%

% Examples:
%
%{
    %% Generate 3 groups in 4 dimensions with a common degrees of freedom.
    % Use a maximum overlap equal to 0.15.
    rng(21,'twister')
    out=MixSimT(3,4,8)
    disp(out.OmegaMap)
%}
%
%{
    % Generate 4 groups in 3 dimensions with different degrees of freedom.
    % We include a normal component. 
    % Specify average and maximum overlap.
    rng(22,'twister')
    nu=[4 8 Inf 12];
    out=MixSimT(4,3,nu,'BarOmega',0.08,'MaxOmega',0.20, ...
        'NumDirections',4096,'resN',20,'Display','iter')
    disp(out.Nu')
    disp(out.OmegaMap)
    disp(out.BarOmega)
    disp(out.MaxOmega)
%}
%
%{
    % Generate spherical components with equal scatter matrices.
    rng(23,'twister')
    out=MixSimT(3,5,[5 9 15],'MaxOmega',0.12, ...
        'sph',true,'hom',true,'PiLow',0.10,'int',[-2 2]);
    disp(out.Pi)
    disp(out.S)
%}
%
%{
    % Generate observations from the mixture returned by MixSimT.
    rng(24,'twister')
    out=MixSimT(3,2,[5 9 Inf],'MaxOmega',0.18,'NumDirections',2048);
    n=600;
    counts=mnrnd(n,out.Pi');
    X=zeros(n,2);
    id=zeros(n,1);
    first=1;
    for j=1:3
        nj=counts(j);
        rows=first:(first+nj-1);
        if nj>0
            L=chol(out.S(:,:,j),'lower');
            Z=randn(nj,2)*L';
            if isfinite(out.Nu(j))
                radialScale=sqrt(out.Nu(j)./chi2rnd(out.Nu(j),nj,1));
                Z=bsxfun(@times,Z,radialScale);
            end
            X(rows,:)=bsxfun(@plus,Z,out.Mu(j,:));
            id(rows)=j;
        end
        first=first+nj;
    end
    % X contains the simulated observations and id their component labels.
%}

%% Beginning of code

if nargin<3
    error('FSDA:MixSimT:MissingInputs', ...
        'k, v, and nu must be specified.');
end

if ~isnumeric(k) || ~isscalar(k) || ~isfinite(k) || k<2 || k~=floor(k)
    error('FSDA:MixSimT:Wrongk', ...
        'k must be an integer greater than 1.');
end
if ~isnumeric(v) || ~isscalar(v) || ~isfinite(v) || v<1 || v~=floor(v)
    error('FSDA:MixSimT:Wrongv', ...
        'v must be a positive integer.');
end
if ~isnumeric(nu) || ~isreal(nu) || ~isvector(nu) || isempty(nu) || ...
        any(isnan(nu(:))) || any(nu(:)<=0) || any(nu(:)==-Inf)
    error('FSDA:MixSimT:WrongNu', ...
        'nu must contain positive degrees of freedom or Inf.');
end
if isscalar(nu)
    nu = repmat(nu,k,1);
elseif numel(nu)==k
    nu = nu(:);
else
    error('FSDA:MixSimT:WrongNu', ...
        'nu must be scalar or have one value per component.');
end

BarOmegadef = [];
MaxOmegadef = [];
sphdef = false;
homdef = false;
eccdef = 0.9;
restrfactordef = [];
PiLowdef = 0;
intdef = [0 1];
resNdef = 10;
toldef = 1e-5;
NumDirectionsdef = 1024;
RootTolerancedef = 1e-10;
MaxIterationsdef = 30;

options=struct('BarOmega',BarOmegadef,'MaxOmega',MaxOmegadef, ...
    'sph',sphdef,'hom',homdef,'ecc',eccdef, ...
    'restrfactor',restrfactordef,'PiLow',PiLowdef,'int',intdef, ...
    'resN',resNdef,'tol',toldef,'NumDirections',NumDirectionsdef, ...
    'RootTolerance',RootTolerancedef,'MaxIterations',MaxIterationsdef, ...
    'Display','notify');

[varargin{:}] = convertStringsToChars(varargin{:});
UserOptions=varargin(1:2:length(varargin));
if ~isempty(UserOptions)
    if length(varargin) ~= 2*length(UserOptions)
        error('FSDA:MixSimT:WrongInputOpt', ...
            ['Number of supplied options is invalid. Probably values ' ...
            'for some parameters are missing.']);
    end
    if any(~cellfun(@ischar,UserOptions))
        error('FSDA:MixSimT:WrongInputOpt', ...
            'Option names must be character vectors or string scalars.');
    end
    inpchk=isfield(options,UserOptions);
    WrongOptions=UserOptions(inpchk==0);
    if ~isempty(WrongOptions)
        disp(strcat('Non existent user option found->',char(WrongOptions{1})))
        error('FSDA:MixSimT:NonExistInputOpt', ...
            'In total %d non-existent user options found.',length(WrongOptions));
    end
end

if nargin > 3
    for i=1:2:length(varargin)
        options.(varargin{i})=varargin{i+1};
    end
end

if ~(isempty(options.BarOmega) || ...
        (isnumeric(options.BarOmega) && isscalar(options.BarOmega) && ...
        isreal(options.BarOmega) && isfinite(options.BarOmega)))
    error('FSDA:MixSimT:WrongBarOmega', ...
        'BarOmega must be empty or a finite real numeric scalar.');
end
if ~(isempty(options.MaxOmega) || ...
        (isnumeric(options.MaxOmega) && isscalar(options.MaxOmega) && ...
        isreal(options.MaxOmega) && isfinite(options.MaxOmega)))
    error('FSDA:MixSimT:WrongMaxOmega', ...
        'MaxOmega must be empty or a finite real numeric scalar.');
end
if ~((islogical(options.sph) && isscalar(options.sph)) || ...
        (isstruct(options.sph) && isscalar(options.sph)))
    error('FSDA:MixSimT:WrongSph', ...
        'sph must be a logical scalar or a scalar structure.');
end
if ~(islogical(options.hom) && isscalar(options.hom))
    error('FSDA:MixSimT:WrongHom', ...
        'hom must be a logical scalar.');
end
if ~(isnumeric(options.ecc) && isscalar(options.ecc) && ...
        isreal(options.ecc) && isfinite(options.ecc) && ...
        options.ecc>0 && options.ecc<=1)
    error('FSDA:MixSimT:WrongEcc', ...
        'ecc must be a finite scalar in the interval (0,1].');
end
if ~(isempty(options.restrfactor) || ...
        (isnumeric(options.restrfactor) && isscalar(options.restrfactor) && ...
        isreal(options.restrfactor) && isfinite(options.restrfactor) && ...
        options.restrfactor>=1))
    error('FSDA:MixSimT:WrongRestrictionFactor', ...
        'restrfactor must be empty or a finite scalar greater than or equal to 1.');
end
if ~(isnumeric(options.PiLow) && isscalar(options.PiLow) && ...
        isreal(options.PiLow) && isfinite(options.PiLow) && ...
        options.PiLow>=0 && options.PiLow<=1)
    error('FSDA:MixSimT:WrongPiLow', ...
        'PiLow must be a finite scalar in the interval [0,1].');
end
if ~(isnumeric(options.int) && isreal(options.int) && ...
        isvector(options.int) && numel(options.int)==2 && ...
        all(isfinite(options.int)) && options.int(1)<options.int(2))
    error('FSDA:MixSimT:WrongInt', ...
        'int must contain two finite increasing values.');
end
if ~(isnumeric(options.resN) && isscalar(options.resN) && ...
        isreal(options.resN) && isfinite(options.resN) && ...
        options.resN>=1 && options.resN==floor(options.resN))
    error('FSDA:MixSimT:WrongResN', ...
        'resN must be a positive integer.');
end
if ~(isnumeric(options.tol) && isscalar(options.tol) && ...
        isreal(options.tol) && isfinite(options.tol) && options.tol>0)
    error('FSDA:MixSimT:WrongTolerance', ...
        'tol must be a finite positive scalar.');
end
if ~(isnumeric(options.NumDirections) && ...
        isscalar(options.NumDirections) && isreal(options.NumDirections) && ...
        isfinite(options.NumDirections) && options.NumDirections>=8 && ...
        options.NumDirections==floor(options.NumDirections))
    error('FSDA:MixSimT:WrongNumDirections', ...
        'NumDirections must be an integer greater than or equal to 8.');
end
if ~(isnumeric(options.RootTolerance) && ...
        isscalar(options.RootTolerance) && isreal(options.RootTolerance) && ...
        isfinite(options.RootTolerance) && options.RootTolerance>0)
    error('FSDA:MixSimT:WrongRootTolerance', ...
        'RootTolerance must be a finite positive scalar.');
end
if ~(isnumeric(options.MaxIterations) && ...
        isscalar(options.MaxIterations) && isreal(options.MaxIterations) && ...
        isfinite(options.MaxIterations) && options.MaxIterations>=1 && ...
        options.MaxIterations==floor(options.MaxIterations))
    error('FSDA:MixSimT:WrongMaxIterations', ...
        'MaxIterations must be a positive integer.');
end
if ~ischar(options.Display) || ...
        ~any(strcmpi(options.Display,{'off','notify','iter'}))
    error('FSDA:MixSimT:WrongDisplay', ...
        'Display must be ''off'', ''notify'', or ''iter''.');
end
options.Display = lower(options.Display);

if isempty(options.BarOmega) && isempty(options.MaxOmega)
    options.MaxOmega = 0.15;
end
if ~isempty(options.BarOmega) && (options.BarOmega<0 || options.BarOmega>2)
    error('FSDA:MixSimT:WrongBarOmega', ...
        'BarOmega must be in the interval [0,2].');
end
if ~isempty(options.MaxOmega) && (options.MaxOmega<0 || options.MaxOmega>2)
    error('FSDA:MixSimT:WrongMaxOmega', ...
        'MaxOmega must be in the interval [0,2].');
end
if ~isempty(options.BarOmega) && ~isempty(options.MaxOmega)
    if options.MaxOmega<options.BarOmega || ...
            options.MaxOmega>options.BarOmega*k*(k-1)/2
        error('FSDA:MixSimT:IncompatibleTargets', ...
            'The requested average and maximum overlaps are incompatible.');
    end
end
if isstruct(options.sph) && ~isempty(options.restrfactor)
    error('FSDA:MixSimT:RestrictionWithGPCM', ...
        'restrfactor is available when sph is a logical value.');
end

if ~isempty(options.BarOmega) && ~isempty(options.MaxOmega)
    targetName = 'MaxOmega';
    target = options.MaxOmega;
elseif ~isempty(options.BarOmega)
    targetName = 'BarOmega';
    target = options.BarOmega;
else
    targetName = 'MaxOmega';
    target = options.MaxOmega;
end

bestResult = [];
bestScore = Inf;
success = false;
for isamp=1:options.resN
    Pi = genPi(k,options.PiLow);
    Mu = genMu(v,k,options.int(1),options.int(2));
    S0 = generateScatters(v,k,Pi,options);

    bothTargets = ~isempty(options.BarOmega) && ~isempty(options.MaxOmega);
    if bothTargets
        [scaleFactor,componentScaleFactors,OmegaMap,summary,searchInfo] = ...
            calibrateBothTargets(Mu,S0,nu,Pi,options);
        secondaryScale = searchInfo.SecondaryScale;
        secondaryBracketed = searchInfo.SecondaryBracketed;
        secondaryIterations = searchInfo.SecondaryIterations;
        primaryIterations = searchInfo.PrimaryIterations;
        searchBracketed = searchInfo.Bracketed;
    else
        [scaleFactor,OmegaMap,summary,searchInfo] = calibrateScale( ...
            Mu,S0,nu,Pi,targetName,target,options);
        componentScaleFactors = ones(k,1);
        secondaryScale = 1;
        secondaryBracketed = true;
        secondaryIterations = 0;
        primaryIterations = searchInfo.Iterations;
        searchBracketed = searchInfo.Bracketed;
    end
    S = S0;
    for jj=1:k
        S(:,:,jj) = scaleFactor*componentScaleFactors(jj)*S0(:,:,jj);
    end
    targetPassed = abs(summary.(targetName)-target)<=options.tol;
    extraPassed = true;
    if bothTargets
        extraPassed = abs(summary.BarOmega-options.BarOmega)<=options.tol;
    end
    success = targetPassed && extraPassed;

    if bothTargets
        attemptScore = abs(summary.MaxOmega-options.MaxOmega) + ...
            abs(summary.BarOmega-options.BarOmega);
    else
        attemptScore = abs(summary.(targetName)-target);
    end
    candidate = struct('Pi',Pi(:),'Mu',Mu,'S',S,'Nu',nu, ...
        'OmegaMap',OmegaMap,'BarOmega',summary.BarOmega, ...
        'MaxOmega',summary.MaxOmega,'StdOmega',summary.StdOmega, ...
        'rcMax',summary.rcMax,'ScaleFactor',scaleFactor, ...
        'ComponentScaleFactors',componentScaleFactors(:), ...
        'Calibration',struct('TargetName',targetName, ...
        'TargetValue',target,'AchievedValue',summary.(targetName), ...
        'Tolerance',options.tol,'NumDirections',options.NumDirections, ...
        'Iterations',searchInfo.Iterations,'Resimulations',isamp, ...
        'Bracketed',searchBracketed,'PrimaryIterations',primaryIterations, ...
        'PrimaryFinalLogBracket',searchInfo.FinalLogBracket, ...
        'PrimaryBisectionSteps',searchInfo.BisectionSteps, ...
        'PrimaryLogBracketHalfWidth',searchInfo.LogBracketHalfWidth, ...
        'PrimarySignChangingBracket',searchInfo.SignChangingBracket, ...
        'SecondaryIterations',secondaryIterations, ...
        'SecondaryScale',secondaryScale, ...
        'SecondaryBracketed',secondaryBracketed, ...
        'BarOmegaTarget',options.BarOmega, ...
        'MaxOmegaTarget',options.MaxOmega, ...
        'BarOmegaAbsDifference',abs(summary.BarOmega-options.BarOmega), ...
        'MaxOmegaAbsDifference',abs(summary.MaxOmega-options.MaxOmega), ...
        'Passed',success, ...
        'Message',searchInfo.Message));
    if success || attemptScore < bestScore || isempty(bestResult)
        bestResult = candidate;
        bestScore = attemptScore;
    end

    if strcmp(options.Display,'iter')
        if bothTargets
            fprintf(['Attempt %d/%d: scale=%.6g, secondaryScale=%.6g, ' ...
                'BarOmega=%.6g ' ...
                '(target=%.6g, absDiff=%.3g), MaxOmega=%.6g ' ...
                '(target=%.6g, absDiff=%.3g), passed=%d\n'], ...
                isamp,options.resN,scaleFactor,secondaryScale, ...
                summary.BarOmega,options.BarOmega, ...
                abs(summary.BarOmega-options.BarOmega), ...
                summary.MaxOmega,options.MaxOmega, ...
                abs(summary.MaxOmega-options.MaxOmega),success);
        else
            fprintf('Attempt %d/%d: scale=%.6g, %s=%.6g, target=%.6g, passed=%d\n', ...
                isamp,options.resN,scaleFactor,targetName, ...
                summary.(targetName),target,success);
        end
    elseif ~success && strcmp(options.Display,'notify')
        fprintf('MixSimT: attempt %d did not meet all requested overlap targets.\n',isamp);
    end
    if success
        break
    end
end

out = bestResult;
out.fail = double(~success);
if ~success && ~strcmp(options.Display,'off')
    warning('FSDA:MixSimT:OverlapNotReached', ...
        'Requested overlap target(s) were not met in %d attempts.',options.resN);
end

end

function S = generateScatters(v,k,Pi,options)
sph = options.sph;
if islogical(sph)
    if sph
        S = genSphSigma(v,k,options.hom);
    else
        S = genSigmaEcc(v,k,options.ecc,options.hom);
    end
else
    S = genSigmaGPCM(v,k,sph);
    exactRestriction = isfield(sph,'exactrestriction') && ...
        isequal(sph.exactrestriction,true);
    if ~exactRestriction
        S = restrSigmaGPCM(S,Pi,sph,true);
    end
end

if islogical(sph) && ~isempty(options.restrfactor)
    eigenvectors = zeros(v,v,k);
    eigenvalues = zeros(v,k);
    for j=1:k
        [U,L] = eig((S(:,:,j)+S(:,:,j)')/2);
        eigenvectors(:,:,j) = U;
        eigenvalues(:,j) = diag(L);
    end
    eigenvalues(eigenvalues<0) = 0;
    eigenvalues = restreigen(eigenvalues,Pi,options.restrfactor);
    for j=1:k
        S(:,:,j) = eigenvectors(:,:,j)*diag(eigenvalues(:,j))* ...
            eigenvectors(:,:,j)';
        S(:,:,j) = (S(:,:,j)+S(:,:,j)')/2;
    end
end
end

function [scaleFactor,OmegaMap,summary,info] = calibrateScale( ...
    Mu,S0,nu,Pi,targetName,target,options)

scaleMin = 1e-8;
scaleMax = 1e8;
scale = 1;
emptyLogBracket = [NaN NaN];
[map0,~,~,~,~,sum0] = overlapT( ...
    length(Pi),size(Mu,2),Pi,Mu,S0,nu, ...
    'NumDirections',options.NumDirections, ...
    'RootTolerance',options.RootTolerance);
obj0 = sum0.(targetName);
bestScale = scale;
bestMap = map0;
bestSummary = sum0;
bestDiff = abs(obj0-target);
iterations = 0;

if bestDiff<=options.tol
    scaleFactor = scale;
    OmegaMap = map0;
    summary = sum0;
    info = struct('Iterations',iterations,'Bracketed',true, ...
        'FinalLogBracket',emptyLogBracket,'BisectionSteps',0, ...
        'LogBracketHalfWidth',NaN,'SignChangingBracket',false, ...
        'Message','Target met at initial scale; no sign-changing bracket was refined.');
    return
end

if obj0<target
    lower = scale;
    lowerValue = obj0;
    upper = scale;
    upperValue = obj0;
    bracketed = false;
    while upper<scaleMax
        upper = min(2*upper,scaleMax);
        [map,~,~,~,~,sumNow] = overlapT( ...
            length(Pi),size(Mu,2),Pi,Mu,upper*S0,nu, ...
            'NumDirections',options.NumDirections, ...
            'RootTolerance',options.RootTolerance);
        iterations = iterations+1;
        value = sumNow.(targetName);
        if abs(value-target)<bestDiff
            bestScale=upper; bestMap=map; bestSummary=sumNow;
            bestDiff=abs(value-target);
        end
        if value==target
            scaleFactor=upper;
            OmegaMap=map;
            summary=sumNow;
            info=struct('Iterations',iterations,'Bracketed',true, ...
                'FinalLogBracket',[log(upper) log(upper)], ...
                'BisectionSteps',0,'LogBracketHalfWidth',0, ...
                'SignChangingBracket',false, ...
                'Message','Target attained at a scale-search endpoint.');
            return
        elseif value>target
            upperValue=value;
            bracketed=true;
            break
        end
        lower=upper;
        lowerValue=value;
    end
else
    upper = scale;
    upperValue = obj0;
    lower = scale;
    lowerValue = obj0;
    bracketed = false;
    while lower>scaleMin
        lower = max(lower/2,scaleMin);
        [map,~,~,~,~,sumNow] = overlapT( ...
            length(Pi),size(Mu,2),Pi,Mu,lower*S0,nu, ...
            'NumDirections',options.NumDirections, ...
            'RootTolerance',options.RootTolerance);
        iterations = iterations+1;
        value = sumNow.(targetName);
        if abs(value-target)<bestDiff
            bestScale=lower; bestMap=map; bestSummary=sumNow;
            bestDiff=abs(value-target);
        end
        if value==target
            scaleFactor=lower;
            OmegaMap=map;
            summary=sumNow;
            info=struct('Iterations',iterations,'Bracketed',true, ...
                'FinalLogBracket',[log(lower) log(lower)], ...
                'BisectionSteps',0,'LogBracketHalfWidth',0, ...
                'SignChangingBracket',false, ...
                'Message','Target attained at a scale-search endpoint.');
            return
        elseif value<target
            lowerValue=value;
            bracketed=true;
            break
        end
        upper=lower;
        upperValue=value;
    end
end

if ~bracketed
    scaleFactor=bestScale;
    OmegaMap=bestMap;
    summary=bestSummary;
    info=struct('Iterations',iterations,'Bracketed',false, ...
        'FinalLogBracket',emptyLogBracket,'BisectionSteps',0, ...
        'LogBracketHalfWidth',NaN,'SignChangingBracket',false, ...
        'Message','Target was not bracketed over the supported scale range.');
    return
end

% Refine the retained sign-changing bracket in log scale. The reported
% scale is the midpoint of the final retained log bracket.
xLower=log(lower);
xUpper=log(upper);
fLower=lowerValue-target;
fUpper=upperValue-target;
bisectionSteps=0;
lastScale=NaN;
lastMap=[];
lastSummary=[];
exactRoot=false;
for ib=1:options.MaxIterations
    xMid=(xLower+xUpper)/2;
    scaleMid=exp(xMid);
    [mapMid,~,~,~,~,sumMid] = overlapT( ...
        length(Pi),size(Mu,2),Pi,Mu,scaleMid*S0,nu, ...
        'NumDirections',options.NumDirections, ...
        'RootTolerance',options.RootTolerance);
    iterations = iterations+1;
    valueMid=sumMid.(targetName);
    fMid=valueMid-target;
    diffMid=abs(valueMid-target);
    lastScale=scaleMid;
    lastMap=mapMid;
    lastSummary=sumMid;
    if fMid==0
        xLower=xMid;
        xUpper=xMid;
        fLower=0;
        fUpper=0;
        exactRoot=true;
        break
    elseif diffMid<=options.tol
        break
    elseif sign(fMid)==sign(fLower)
        xLower=xMid;
        fLower=fMid;
    else
        xUpper=xMid;
        fUpper=fMid;
    end
    bisectionSteps=bisectionSteps+1;
    if (xUpper-xLower)<1e-10
        break
    end
end

finalLogBracket=[xLower xUpper];
logBracketHalfWidth=(xUpper-xLower)/2;
if exactRoot
    xFinal=xLower;
else
    xFinal=(xLower+xUpper)/2;
end
scaleFactor=exp(xFinal);
if ~isempty(lastSummary) && scaleFactor==lastScale
    OmegaMap=lastMap;
    summary=lastSummary;
else
    [OmegaMap,~,~,~,~,summary] = overlapT( ...
        length(Pi),size(Mu,2),Pi,Mu,scaleFactor*S0,nu, ...
        'NumDirections',options.NumDirections, ...
        'RootTolerance',options.RootTolerance);
    iterations=iterations+1;
end
bestDiff=abs(summary.(targetName)-target);
if bestDiff<=options.tol
    message='Target met within the requested tolerance.';
else
    message='Scale search stopped before reaching the target tolerance.';
end
info=struct('Iterations',iterations,'Bracketed',true, ...
    'FinalLogBracket',finalLogBracket,'BisectionSteps',bisectionSteps, ...
    'LogBracketHalfWidth',logBracketHalfWidth, ...
    'SignChangingBracket',~exactRoot && fLower*fUpper<0, ...
    'Message',message,'LowerObjective',fLower+target, ...
    'UpperObjective',fUpper+target);
end

function [scaleFactor,componentScaleFactors,OmegaMap,summary,info] = ...
    calibrateBothTargets(Mu,S0,nu,Pi,options)
% calibrateBothTargets first calibrates MaxOmega, then adjusts the remaining
% components to target BarOmega while keeping the maximum-overlap pair fixed.

[scaleFactor,~,summary,primaryInfo] = calibrateScale( ...
    Mu,S0,nu,Pi,'MaxOmega',options.MaxOmega,options);
Sbase = scaleFactor*S0;
[componentScaleFactors,OmegaMap,summary,secondaryInfo] = ...
    calibrateAverageSelective(Mu,Sbase,nu,Pi,summary,options);

info=struct('Iterations',primaryInfo.Iterations+secondaryInfo.Iterations, ...
    'Bracketed',primaryInfo.Bracketed && secondaryInfo.Bracketed, ...
    'FinalLogBracket',primaryInfo.FinalLogBracket, ...
    'BisectionSteps',primaryInfo.BisectionSteps, ...
    'LogBracketHalfWidth',primaryInfo.LogBracketHalfWidth, ...
    'SignChangingBracket',primaryInfo.SignChangingBracket, ...
    'PrimaryIterations',primaryInfo.Iterations, ...
    'SecondaryIterations',secondaryInfo.Iterations, ...
    'SecondaryScale',secondaryInfo.Scale, ...
    'SecondaryBracketed',secondaryInfo.Bracketed, ...
    'Message',[primaryInfo.Message ' ' secondaryInfo.Message]);
end

function [componentScaleFactors,OmegaMap,summary,info] = ...
    calibrateAverageSelective(Mu,Sbase,nu,Pi,summaryAtMax,options)
% calibrateAverageSelective adjusts components outside the maximum pair.

k=length(Pi);
componentScaleFactors=ones(k,1);
[bestMap,~,~,~,~,bestSummary] = overlapT( ...
    length(Pi),size(Mu,2),Pi,Mu,Sbase,nu, ...
    'NumDirections',options.NumDirections, ...
    'RootTolerance',options.RootTolerance);
summary=bestSummary;
bestScore=abs(summary.MaxOmega-options.MaxOmega)+ ...
    abs(summary.BarOmega-options.BarOmega);
fixed=false(k,1);
fixed(summaryAtMax.rcMax)=true;
free=find(~fixed);
iterations=0;
brackets=zeros(0,2);
bestScale=1;
exactPassed=abs(summary.BarOmega-options.BarOmega)<=options.tol && ...
    abs(summary.MaxOmega-options.MaxOmega)<=options.tol;

if exactPassed
    OmegaMap=bestMap;
    info=struct('Scale',1,'Iterations',iterations,'Bracketed',true, ...
        'Message','Both overlap targets met after maximum calibration.');
    return
end
if isempty(free)
    OmegaMap=bestMap;
    info=struct('Scale',1,'Iterations',iterations,'Bracketed',false, ...
        'Message','No unfixed components are available for average calibration.');
    return
end
if abs(summaryAtMax.MaxOmega-options.MaxOmega)>options.tol
    OmegaMap=bestMap;
    info=struct('Scale',1,'Iterations',iterations,'Bracketed',false, ...
        'Message','The maximum-overlap target was not reached; secondary calibration was skipped.');
    return
end

f0=summary.BarOmega-options.BarOmega;
if abs(f0)<=options.tol
    OmegaMap=bestMap;
    info=struct('Scale',1,'Iterations',iterations,'Bracketed',true, ...
        'Message','Average overlap already meets its target.');
    return
end

% Expand in both directions on the log scale. A sign-changing bracket is
% needed because overlap need not be monotone for unequal-df components.
qDownPrevious=1;
fDownPrevious=f0;
qUpPrevious=1;
fUpPrevious=f0;
for iexpand=1:10
    qValues=[2^(-iexpand) 2^iexpand];
    fValues=zeros(1,2);
    for iq=1:2
        q=qValues(iq);
        Stry=applySelectiveScale(Sbase,free,q);
        [mapTry,~,~,~,~,sumTry] = overlapT( ...
            length(Pi),size(Mu,2),Pi,Mu,Stry,nu, ...
            'NumDirections',options.NumDirections, ...
            'RootTolerance',options.RootTolerance);
        iterations=iterations+1;
        score=abs(sumTry.MaxOmega-options.MaxOmega)+ ...
            abs(sumTry.BarOmega-options.BarOmega);
        if score<bestScore
            bestScore=score;
            bestScale=q;
            bestMap=mapTry;
            bestSummary=sumTry;
        end
        fValues(iq)=sumTry.BarOmega-options.BarOmega;
        if abs(fValues(iq))<=options.tol && ...
                abs(sumTry.MaxOmega-options.MaxOmega)<=options.tol
            componentScaleFactors(free)=q;
            OmegaMap=mapTry;
            summary=sumTry;
            info=struct('Scale',q,'Iterations',iterations, ...
                'Bracketed',true, ...
                'Message','Both overlap targets met by the secondary component adjustment.');
            return
        end
        if iq==1
            if fValues(iq)*fDownPrevious<0
                brackets(end+1,:)=[q qDownPrevious]; %#ok<AGROW>
            end
            qDownPrevious=q;
            fDownPrevious=fValues(iq);
        else
            if fValues(iq)*fUpPrevious<0
                brackets(end+1,:)=[qUpPrevious q]; %#ok<AGROW>
            end
            qUpPrevious=q;
            fUpPrevious=fValues(iq);
        end
    end
    if ~isempty(brackets)
        break
    end
end

if isempty(brackets)
    componentScaleFactors(free)=bestScale;
    OmegaMap=bestMap;
    summary=bestSummary;
    info=struct('Scale',bestScale,'Iterations',iterations, ...
        'Bracketed',false, ...
        'Message','Average-overlap target was not bracketed by the secondary scale search.');
    return
end

% Try brackets nearest to one first, minimizing the secondary adjustment.
midpoints=sqrt(brackets(:,1).*brackets(:,2));
[~,order]=sort(abs(log(midpoints)));
for ib=1:length(order)
    qLower=min(brackets(order(ib),:));
    qUpper=max(brackets(order(ib),:));
    SLower=applySelectiveScale(Sbase,free,qLower);
    [~,~,~,~,~,sumLower] = overlapT( ...
        length(Pi),size(Mu,2),Pi,Mu,SLower,nu, ...
        'NumDirections',options.NumDirections, ...
        'RootTolerance',options.RootTolerance);
    iterations=iterations+1;
    fLower=sumLower.BarOmega-options.BarOmega;
    for iter=1:options.MaxIterations
        qMid=exp((log(qLower)+log(qUpper))/2);
        SMid=applySelectiveScale(Sbase,free,qMid);
        [mapMid,~,~,~,~,sumMid] = overlapT( ...
            length(Pi),size(Mu,2),Pi,Mu,SMid,nu, ...
            'NumDirections',options.NumDirections, ...
            'RootTolerance',options.RootTolerance);
        iterations=iterations+1;
        fMid=sumMid.BarOmega-options.BarOmega;
        score=abs(sumMid.MaxOmega-options.MaxOmega)+ ...
            abs(sumMid.BarOmega-options.BarOmega);
        if score<bestScore
            bestScore=score;
            bestScale=qMid;
            bestMap=mapMid;
            bestSummary=sumMid;
        end
        if abs(fMid)<=options.tol && ...
                abs(sumMid.MaxOmega-options.MaxOmega)<=options.tol
            bestScale=qMid;
            bestMap=mapMid;
            bestSummary=sumMid;
            bestScore=score;
            break
        end
        if fMid*fLower>0
            qLower=qMid;
            fLower=fMid;
        else
            qUpper=qMid;
        end
        if abs(log(qUpper/qLower))<=1e-10 || fMid==0
            break
        end
    end
    if abs(bestSummary.BarOmega-options.BarOmega)<=options.tol && ...
            abs(bestSummary.MaxOmega-options.MaxOmega)<=options.tol
        break
    end
end

componentScaleFactors(free)=bestScale;
OmegaMap=bestMap;
summary=bestSummary;
passed=abs(summary.BarOmega-options.BarOmega)<=options.tol && ...
    abs(summary.MaxOmega-options.MaxOmega)<=options.tol;
if passed
    message='Both overlap targets met by the secondary component adjustment.';
else
    message='Average target was bracketed, but no secondary scale met both targets.';
end
info=struct('Scale',bestScale,'Iterations',iterations, ...
    'Bracketed',true,'Message',message);
end

function S=applySelectiveScale(Sbase,free,q)
% applySelectiveScale multiplies only the non-fixed component scatters.
S=Sbase;
for jj=free(:)'
    S(:,:,jj)=q*Sbase(:,:,jj);
end
end

function Pigen=genPi(k,PiLow)
% genPi generates vector of mixing proportions
%
%  Required input arguments:
% 		k       : scalar, number of components
% 		PiLow   : scalar, smallest possible mixing proportion
%
%  OUTPUT parameters
%
% 		Pigen : vector of length k containing mixing proportions
%               Vector Pigen satisfies the following constraints:
%               sum(Pigen)=1
%               min(Pigen)>=PiLow
%
%  For example Pigen=genPi(4,0.24)
%  produces Pigen=
%    0.2440
%    0.2517
%    0.2565
%    0.2478
%
flag = 0;

if PiLow >= 1 || PiLow <= 0
    if PiLow < 0 || PiLow >= 1
        disp('Warning: PiLow is out of range... generated equal mixing proportions...');
    end
    Pigen=zeros(k,1);
    Pigen=Pigen+1/k;

else

    Pigen = randg(1,k,1);

    s=sum(Pigen);

    for j=1:k
        Pigen(j) = PiLow + Pigen(j) / s * (1 - k * PiLow);
        if (Pigen(j) < PiLow)
            flag = 1;
            break
        end
    end
    if (flag == 1)
        warning('FSDA:MixSim:WrongPiLow','PiLow is too high... generated equal mixing proportions...');
        Pigen=zeros(k,1)+1/k;
    end
end
end



function Mugen=genMu(p, k, Lbound, Ubound)
% genMu generates matrix of means of size k-by-p
%
%  Required input arguments:
%               p - number of dimensions
%               k - number of components
%          Lbound - lower bound for the hypercube
%          Ubound - upper bound for the hypercube
%
%  OUTPUT parameters
% 		Mu - matrix of means of size k-by-p

Mugen = Lbound + (Ubound-Lbound)*rand(k,p);
end


function VC=genSigma(v)
% genSigma generates covariance matrix based on (v + 1) observations
%  Required input arguments:
% 		v - number of dimensions
%
%  OUTPUT parameters
%
% 		VC - v-by-v covariance matrix based on v+1 observations
% 		extracted from normal distribution
n = v + 1;

mu=zeros(v,1);
x=zeros(n,v);


for ii=1:n
    for jj=1:v

        x(ii,jj)= randn(1);
        mu(jj) = mu(jj) + x(ii,jj);
    end
end

mu=mu/n;

VC=zeros(v);

for ii=1:n
    for jj=1:v
        for kk=1:v
            VC(jj,kk) = VC(jj,kk) + (x(ii,jj) - mu(jj)) * (x(ii,kk) - mu(kk));
        end
    end
end

VC=VC/(n-1);
% Note that VC is simply cov(X)
end
function S=genSigmaEcc(v, k, emax, hom)
% genSigmaEcc generates covariance matrix with a level of
% eccentricity not greater than emax
%
%  Required input arguments:
%
% 		v    - scalar, number of dimensions
% 		k    - scalar, number of components
% 		emax - scalar which defines maximum eccentricity
%       hom  - scalar which specifies whether homogeneous (equal) or
%              heterogeneous (different) covariance matrices must
%              be generated. hom=1 implies homogeneous clusters
%
%  OUTPUT parameters
%          S - array of size v-by-v-by-k containing the k
%          variance-covariance matrices of the k groups
%
%    Remark: this procedure calls VC=genSigma and then checks
%    whether the eigenvalues of VC satisfy a predetermined level of
%    eccentricity

% S = 3d array which contains the covariance matriced of the groups
S=zeros(v,v,k);

if hom == 0

    for kk=1:k

        VC=genSigma(v);
        S(:,:,kk)=VC;

        [V,L] = eig(VC);
        Eig=diag(L);
        minL=min(Eig);
        maxL=max(Eig);

        % e = eccentricity
        e = sqrt(1 - minL / maxL);

        if (e > emax)
            L=zeros(v);

            for ii=1:v
                Eig(ii) = maxL * (1 - emax * emax * (maxL - Eig(ii)) / (maxL - minL));
                L(ii,ii)=Eig(ii);
            end
            R=V*L*V';

            % The two former instructions could be vectrorised as
            % follows (but it does not seem necessary)
            % Eig=maxL * (1 - emax^2* (maxL - Eig) / (maxL - minL));
            % R=V*diag(Eig)*V';
            S(:,:,kk)=R;
        end
    end
else % homogeneous clusters

    VC=genSigma(v);
    for kk=1:k
        S(:,:,kk)=VC;
    end

    [V,L] = eig(VC);
    Eig=diag(L);
    minL=min(Eig);
    maxL=max(Eig);


    % e = eccentricity
    e = sqrt(1 - minL / maxL);

    % If some simulated dispersion matrices have e>emax specified
    % by ecc all eigenvalues will be scaled in order to have
    % enew=emax;
    if (e > emax)
        L=zeros(v);

        for ii=1:v
            Eig(ii) = maxL * (1 - (emax^2) * (maxL - Eig(ii)) / (maxL - minL));
            L(ii,ii)=Eig(ii);
        end

        R=V*L*(V');
        for kk=1:k
            S(:,:,kk)=R;
        end
    end
end
end



function S=genSphSigma(v,k,hom)
%Generates spherical covariance matrices
%
%  Required input arguments:
%
% 		v    - scalar, number of dimensions
% 		k    - scalar, number of components
%       hom  - scalar which specifies whether homogeneous (equal) or
%              heterogeneous (different) covariance matrices must
%              be generated. hom=1 implies homogeneous clusters
%
%  OUTPUT parameters
%
% 		S :  3D array of size v-by-v-by-k containing the k
% 		variance-covariance matrices
%       if hom ==1
%       S(:,:,j) = \sigma^2 I_v
%       else
%       S(:,:,j) = \sigma^2_j I_v
%
S=zeros(v,v,k);

eyep=eye(v);
r = rand(1);

for kkk=1:k
    if hom == 0
        r = rand(1);
    end
    LL=r*eyep;

    S(:,:,kkk)=LL;
end

end

%FScategory:CLUS-MixSim
