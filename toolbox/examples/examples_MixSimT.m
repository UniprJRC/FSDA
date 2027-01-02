%% examples_MixSimT
%examples_MixSimT illustrates overlap calculation and mixture generation
% for multivariate Student t and normal components.
%
% MixSimT generates component locations, scatter matrices, mixing
% proportions and degrees of freedom while controlling average and/or
% maximum pairwise overlap. A component with nu=Inf is normal. The returned
% scatter matrix is the covariance matrix for a normal component; for a
% Student t component with nu>2, its covariance matrix is nu/(nu-2) times
% the scatter matrix.
%
% Normal-normal pairs are computed by overlap. Equal finite-nu Student-t
% pairs use the scale-mixture calculation with Davies inversion and
% generalized Gauss-Laguerre quadrature. Unequal-nu and mixed Student-t/
% normal pairs use deterministic radial-angular integration. Increase
% NumDirections to assess angular refinement for the latter pairs.
%
% See also: MixSimT, overlapT, aux.overlapPairT
%
% Copyright 2026.
% Written by FSDA team

%% Generate three Student t components with a common degrees of freedom
clearvars; close all;
rng(21,'twister')

out1 = MixSimT(3,4,8,'MaxOmega',0.15);

disp('Mixing proportions')
disp(out1.Pi)
disp('Degrees of freedom')
disp(out1.Nu')
disp('Conditional misclassification probabilities')
disp(out1.OmegaMap)
disp('Average, maximum and standard deviation of pairwise overlap')
disp([out1.BarOmega out1.MaxOmega out1.StdOmega])
disp('Components attaining the maximum overlap')
disp(out1.rcMax')

n = 500;
[X1,~,idLabel1] = simdataset(n,out1.Pi,out1.Mu,out1.S,'nu',out1.Nu);
spmplot(X1,'group',idLabel1,'dispopt','box')
sgtitle(sprintf(['Three t_8 components; n=%d; target MaxOmega=0.15; ' ...
    'achieved MaxOmega=%.3f'],n,out1.MaxOmega))

%% Generate a mixture with Student t and normal components
% Specify both average and maximum overlap. Inf denotes a normal component.
clearvars; close all;
rng(22,'twister')

nu = [4 8 Inf 12];
out2 = MixSimT(4,3,nu,'BarOmega',0.08,'MaxOmega',0.20, ...
    'NumDirections',1024,'Display','iter');

disp('Degrees of freedom and achieved overlap targets')
disp(out2.Nu')
disp([out2.BarOmega out2.MaxOmega])
disp('Calibration summary')
disp(out2.Calibration)

n = 600;
[X2,~,idLabel2] = simdataset(n,out2.Pi,out2.Mu,out2.S,'nu',out2.Nu);
spmplot(X2,'group',idLabel2,'dispopt','box')
sgtitle(sprintf(['Mixed t/normal mixture; n=%d; nu=[4 8 Inf 12]; ' ...
    'targets (BarOmega,MaxOmega)=(0.08,0.20); achieved=(%.3f,%.3f)'], ...
    n,out2.BarOmega,out2.MaxOmega))

%% Compute overlap for a specified mixture
% This example calls overlapT directly, without generating the mixture.
clearvars; close all;

Pi = [0.35 0.40 0.25];
Mu = [0 0; 1 0; 0 1.4];
S = cat(3,eye(2),[1 0.3; 0.3 1.5],0.7*eye(2));
nu = [5 Inf 10];

[OmegaMap,BarOmega,MaxOmega,StdOmega,rcMax,summary] = ...
    overlapT(3,2,Pi,Mu,S,nu,'NumDirections',2048);

disp('Conditional misclassification probabilities')
disp(OmegaMap)
disp('Pairwise overlap summary')
disp(summary)
disp([BarOmega MaxOmega StdOmega])
disp('Components attaining the maximum overlap')
disp(rcMax')

%% Generate and plot spherical components with equal scatter matrices
clearvars; close all;
rng(23,'twister')

out3 = MixSimT(3,3,[5 9 15],'MaxOmega',0.12, ...
    'sph',true,'hom',true,'PiLow',0.10,'int',[-2 2]);

disp('Mixing proportions')
disp(out3.Pi)
disp('Generated scatter matrices')
disp(out3.S)
disp('Achieved maximum overlap')
disp(out3.MaxOmega)

n = 500;
[X3,~,idLabel3] = simdataset(n,out3.Pi,out3.Mu,out3.S,'nu',out3.Nu);
spmplot(X3,'group',idLabel3,'dispopt','box')
sgtitle(sprintf(['Spherical components with equal scatter; n=%d; ' ...
    'nu=[5 9 15]; target MaxOmega=0.12; achieved=%.3f'], ...
    n,out3.MaxOmega))

%% Add outliers to a generated mixture and display the result
% simdataset uses the supplied degrees of freedom for the mixture sample;
% noiseunits adds 30 outlying observations.
clearvars; close all;
rng(24,'twister')

out4 = MixSimT(3,2,[5 9 Inf],'MaxOmega',0.18,'NumDirections',1024);
n = 500;
[X4,id4,idLabel4] = simdataset(n,out4.Pi,out4.Mu,out4.S, ...
    'nu',out4.Nu,'noiseunits',30);
spmplot(X4,'group',idLabel4,'dispopt','box')
nOutliers = sum(id4 < 0);
sgtitle(sprintf(['Mixed t/normal mixture; n=%d plus %d outliers; ' ...
    'nu=[5 9 Inf]; target MaxOmega=0.18; achieved=%.3f'], ...
    n,nOutliers,out4.MaxOmega))

%% Compare t_5 and normal mixtures at the same target maximum overlap
clearvars; close all;
rng(1125,'twister')

out5 = MixSimT(3,2,5,'MaxOmega',0.15);
n = 500;
[X5,~,idLabel5] = simdataset(n,out5.Pi,out5.Mu,out5.S,'nu',out5.Nu);
spmplot(X5,'group',idLabel5,'dispopt','box')
sgtitle(sprintf(['t_5 mixture; n=%d; target MaxOmega=0.15; ' ...
    'achieved=%.3f'],n,out5.MaxOmega))

rng(1125,'twister')
out6 = MixSimT(3,2,Inf,'MaxOmega',0.15);
[X6,~,idLabel6] = simdataset(n,out6.Pi,out6.Mu,out6.S,'nu',out6.Nu);
figure
spmplot(X6,'group',idLabel6,'dispopt','box')
sgtitle(sprintf(['Normal mixture; n=%d; target MaxOmega=0.15; ' ...
    'achieved=%.3f'],n,out6.MaxOmega))

%% Calibrate to an average overlap target only
% When only BarOmega is supplied, MixSimT calibrates the average pairwise
% overlap and reports the resulting maximum overlap as an additional summary.
clearvars; close all;
rng(26,'twister')

out7 = MixSimT(4,2,[4 7 Inf 12],'BarOmega',0.10, ...
    'PiLow',0.10,'NumDirections',2048);

disp('Requested and achieved average overlap')
disp([0.10 out7.BarOmega])
disp('Achieved maximum and standard deviation of pairwise overlap')
disp([out7.MaxOmega out7.StdOmega])
disp('Calibration summary')
disp(out7.Calibration)

n = 600;
[X7,~,idLabel7] = simdataset(n,out7.Pi,out7.Mu,out7.S,'nu',out7.Nu);
spmplot(X7,'group',idLabel7,'dispopt','box')
sgtitle(sprintf(['Average-overlap target; n=%d; nu=[4 7 Inf 12]; ' ...
    'target BarOmega=0.10; achieved BarOmega=%.3f; MaxOmega=%.3f'], ...
    n,out7.BarOmega,out7.MaxOmega))

%% Generate and plot a five-component mixture in three dimensions
% The degree-of-freedom vector assigns a different tail weight to each
% component; Inf denotes the Gaussian component.
clearvars; close all;
rng(27,'twister')

nu8 = [4 6 9 15 Inf];
out8 = MixSimT(5,3,nu8,'MaxOmega',0.20, ...
    'NumDirections',2048,'resN',20);

disp('Mixing proportions and component degrees of freedom')
disp([out8.Pi(:) out8.Nu(:)])
disp('Conditional misclassification probability map')
disp(out8.OmegaMap)
disp('Average, maximum and standard deviation of pairwise overlap')
disp([out8.BarOmega out8.MaxOmega out8.StdOmega])
disp('Components attaining the maximum overlap')
disp(out8.rcMax')
disp('Calibration status (zero means the requested target was met)')
disp(out8.fail)

n = 750;
[X8,~,idLabel8] = simdataset(n,out8.Pi,out8.Mu,out8.S,'nu',out8.Nu);
spmplot(X8,'group',idLabel8,'dispopt','box')
sgtitle(sprintf(['Five-component mixture in three dimensions; n=%d; ' ...
    'nu=[4 6 9 15 Inf]; target MaxOmega=0.20; achieved=%.3f'], ...
    n,out8.MaxOmega))

%% Compare Davies and directional overlap calculations for equal finite df
% overlapT selects the Davies scale-mixture calculation for this pair.
% The auxiliary directional calculation provides an independent numerical
% check at the specified number of directions.
clearvars; close all;

k = 2;
v = 2;
Pi = [0.40 0.60];
Mu = [-1.0 0.0; 1.25 0.9];
S = zeros(v,v,k);
S(:,:,1) = [1.00 0.35; 0.35 0.80];
S(:,:,2) = [0.75 -0.18; -0.18 1.25];
nu = [7 7];

[OmegaDavies,BarDavies] = overlapT(k,v,Pi,Mu,S,nu, ...
    'NumLaguerreNodes',128,'DaviesTolerance',1e-8);

[w2given1,w1given2] = aux.overlapPairT( ...
    Mu(1,:),S(:,:,1),nu(1),Pi(1), ...
    Mu(2,:),S(:,:,2),nu(2),Pi(2), ...
    'NumDirections',16384,'RootTolerance',1e-10);
OmegaDirectional = [1 w2given1; w1given2 1];
BarDirectional = w2given1 + w1given2;

fprintf('BarOmega from Davies (128 nodes): %.9f\n',BarDavies)
fprintf('BarOmega from directional integration (16384 directions): %.9f\n', ...
    BarDirectional)
fprintf('Maximum difference between the two overlap maps: %.3g\n', ...
    max(abs(OmegaDavies(:)-OmegaDirectional(:))))
disp('Davies overlap map')
disp(OmegaDavies)
disp('Directional overlap map')
disp(OmegaDirectional)

%% Assess angular refinement for a high-dimensional mixed pair
% A finite-nu component paired with a normal component uses the directional
% calculation. Compare two direction counts while keeping the mixture fixed.
clearvars; close all;

k = 2;
v = 10;
Pi = [0.45 0.55];
Mu = [zeros(1,v); 1.5*ones(1,v)/sqrt(v)];
S = zeros(v,v,k);
S(:,:,1) = diag(linspace(0.7,1.3,v));
S(:,:,2) = diag(linspace(1.3,0.7,v));
nu = [5 Inf];

directionCounts = [1024 4096];
OmegaByDirections = cell(numel(directionCounts),1);
BarByDirections = zeros(numel(directionCounts),1);
for r = 1:numel(directionCounts)
    [OmegaByDirections{r},BarByDirections(r)] = overlapT( ...
        k,v,Pi,Mu,S,nu,'NumDirections',directionCounts(r), ...
        'RootTolerance',1e-10);
end

fprintf('BarOmega with %d directions: %.9f\n', ...
    directionCounts(1),BarByDirections(1))
fprintf('BarOmega with %d directions: %.9f\n', ...
    directionCounts(2),BarByDirections(2))
fprintf('Maximum map change: %.3g\n', ...
    max(abs(OmegaByDirections{1}(:)-OmegaByDirections{2}(:))))
disp('Overlap map with the finer directional rule')
disp(OmegaByDirections{2})

%% MCD for the t distribution with a dense contaminant
% 80% of the data come from a t_5 population and 20% from a concentrated
% normal population. The MCD fits the dominant component and declares the
% second one as outliers.
clearvars; close all;
rng(200,'twister')
n  = 500;
v  = 3;
nu = 5;
Pi = [0.80 0.20];
Mu = [0 0 0; 8*[1 -1 1]/sqrt(3)];                   % distance 8
S  = cat(3,[1 0.6 0.3; 0.6 1 0.4; 0.3 0.4 1], ...   % scatter of the t_5
    0.5*eye(v));                           % dense contaminant
% Overlap between the two components (same computation used by MixSimT)
[~,BarOmega] = overlapT(2,v,Pi,Mu,S,[nu Inf],'NumDirections',4096);
[X,id,idLabel] = simdataset(n,Pi,Mu,S,'nu',[nu Inf]);
spmplot(X,'group',idLabel,'dispopt','box')
sgtitle(sprintf('80%% t_5 plus 20%% normal; overlap=%.5f',BarOmega))
% MCD with the consistency factor and cutoff of the t distribution
[~,REW] = mcd(X,'modelT',nu,'msg',0);
flag = false(n,1);
flag(REW.outliers) = true;
fprintf('Contaminant detected          : %.3f\n',mean(flag(id==2)))
fprintf('t units declared as outliers  : %.3f\n',mean(flag(id==1)))
figure
malindexplot(REW.md,v,'conflev',0.975,'modelT',nu)
title('Reweighted t MCD distances')
group = repmat("Fitted by t MCD",n,1);
group(flag) = "Declared outlier";
figure
spmplot(X,'group',group,'dispopt','box')

%% The same experiment with the mixture generated by MixSimT
% Instead of choosing locations and scatter matrices, we choose the overlap.
% MixSimT cannot fix unequal proportions: Pi and the contaminant scatter are
% set afterwards, therefore the overlap is recomputed with overlapT.
clearvars; close all;
rng(200,'twister')
n  = 500;
v  = 3;
nu = 5;
out = MixSimT(2,v,[nu Inf],'MaxOmega',0.001,'sph',true,'hom',true);
Pi = [0.80 0.20];
S  = out.S;
S(:,:,2) = 0.5*S(:,:,2);                            % dense contaminant
[~,BarOmega] = overlapT(2,v,Pi,out.Mu,S,out.Nu,'NumDirections',4096);
[X,id,idLabel] = simdataset(n,Pi,out.Mu,S,'nu',out.Nu);
spmplot(X,'group',idLabel,'dispopt','box')
sgtitle(sprintf('MixSimT: t_5 plus normal; overlap=%.5f',BarOmega))
[~,REW] = mcd(X,'modelT',nu,'msg',0);
flag = false(n,1);
flag(REW.outliers) = true;
fprintf('Contaminant detected          : %.3f\n',mean(flag(id==2)))
fprintf('t units declared as outliers  : %.3f\n',mean(flag(id==1)))
figure
malindexplot(REW.md,v,'conflev',0.975,'modelT',nu)
title('Reweighted t MCD distances')
group = repmat("Fitted by t MCD",n,1);
group(flag) = "Declared outlier";
figure
spmplot(X,'group',group,'dispopt','box')
