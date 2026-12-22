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
% For pairs containing a finite-nu component, overlapT uses deterministic
% angular integration when the dimension is at least two. Increase
% NumDirections to assess the effect of angular refinement.
%
% See also: MixSimT, overlapT, overlapPairT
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
rng(25,'twister')

out5 = MixSimT(3,2,5,'MaxOmega',0.15);
n = 500;
[X5,~,idLabel5] = simdataset(n,out5.Pi,out5.Mu,out5.S,'nu',out5.Nu);
spmplot(X5,'group',idLabel5,'dispopt','box')
sgtitle(sprintf(['t_5 mixture; n=%d; target MaxOmega=0.15; ' ...
    'achieved=%.3f'],n,out5.MaxOmega))

rng(25,'twister')
out6 = MixSimT(3,2,Inf,'MaxOmega',0.15);
[X6,~,idLabel6] = simdataset(n,out6.Pi,out6.Mu,out6.S,'nu',out6.Nu);
figure
spmplot(X6,'group',idLabel6,'dispopt','box')
sgtitle(sprintf(['Normal mixture; n=%d; target MaxOmega=0.15; ' ...
    'achieved=%.3f'],n,out6.MaxOmega))
