% CLUSTERING
%
% File names, description, category and date last modified
%
%   Name                          - Description                                                                                               - Category       - Date last modified
%------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
%   ClusterRelabel                - Enables to control the labels of the clusters which contain predefined units                              - UTISTAT        - 2026 Dec 02
%   ctlcurves                     - Computes Classification Trimmed Likelihood Curves                                                         - CLUS-RobClaMULT- 2026 Dec 17
%   dempk                         - Performs a merging of components found by tkmeans                                                         - CLUS-RobClaMULT- 2026 Dec 17
%   FSMmmdrs                      - Performs random start monitoring of minimum Mahalanobis distance                                          - CLUS-RobClaMULT- 2026 Dec 17
%   FSRmdrrs                      - Performs random start monitoring of minimum deletion residual                                             - CLUS-RobClaREG - 2026 Dec 17
%   genSigmaGPCM                  - Generates covariance matrix for the 14 Gaussian Parsimonious Clustering Models                            - CLUS-RobClaMULT- 2026 Dec 02
%   GowerIndex                    - Computes matrix of similarity indexes using Gower metric                                                  - CLUS-RobClaMULT- 2026 Dec 17
%   Kentcap                       - Computes the boundary of the confidence region of a Kent distribution on S^2                              - CLUS-Sphere    - 2026 Dec 02
%   KentlogC                      - Computes the log of the Kent distribution normalizing constant log c(kappa,beta)                          - CLUS-Sphere    - 2026 Dec 02
%   KentMstep                     - Estimates the parameters of a Kent distribution from a (weighted) sample                                  - CLUS-Sphere    - 2026 Dec 17
%   Kentrnd                       - Generates random unit vectors from the Kent distribution on S^2                                           - CLUS-Sphere    - 2026 Dec 02
%   lga                           - Performs linear grouping analysis                                                                         - CLUS-RobClaREG - 2026 Dec 17
%   logBesseli                    - Computes the logarithm of the modified Bessel function of the first kind                                  - CLUS-Sphere    - 2026 Dec 02
%   logKentpdf                    - Computes the log-density of the Kent distribution on S^2                                                  - CLUS-Sphere    - 2026 Dec 02
%   logvMFpdf                     - Computes the log-density of the von Mises-Fisher distribution                                             - CLUS-Sphere    - 2026 Dec 02
%   MixSim                        - Generates k clusters in v dimensions with given overlap                                                   - CLUS-MixSim    - 2026 Dec 21
%   MixSimreg                     - Generates k regression hyperplanes in p dimensions with given overlap                                     - CLUS-MixSim    - 2026 Dec 17
%   MixSimT                       - Generates k multivariate t components in v dimensions with given overlap                                  - CLUS-MixSim    - 2026 Dec 25
%   overlap                       - Computes the exact overlap given the parameters of the mixture                                            - CLUS-MixSim    - 2026 Dec 23
%   overlapmap                    - Produces an interactive overlap map                                                                       - CLUS-RobClaMULT- 2026 Dec 17
%   overlapT                      - Computes pairwise overlap probabilities for mixtures with Student-t and normal components                 - CLUS-MixSim    - 2026 Dec 25
%   restrcommonpc                 - Forces a common set of principal directions across the k groups                                           - CLUS-RobClaMULT- 2026 Dec 02
%   restrdeter                    - Computes determinant restriction                                                                          - CLUS-RobClaMULT- 2026 Dec 02
%   restrdeterGPCM                - Applies determinant restrictions for the 14 GPCM                                                          - CLUS-RobClaMULT- 2026 Dec 02
%   restreigen                    - Computes eigenvalues restriction (without Dykstra algorithm)                                              - CLUS-RobClaMULT- 2026 Dec 02
%   restreigeneasy                - Computes eigenvalues restriction (without Dykstra algorithm)                                              - CLUS-RobClaMULT- 2026 Dec 02
%   restreigenmemopt              - Computes eigenvalues restriction (without Dykstra algorithm)                                              - CLUS-RobClaMULT- 2026 Dec 02
%   restrKappa                    - Restricts the vMF concentration parameters across groups                                                  - CLUS-Sphere    - 2026 Dec 02
%   restrKent                     - Applies the concentration restriction to a set of Kent mixture components                                 - CLUS-Sphere    - 2026 Dec 02
%   restrshapeExact               - Computes constrained Gamma (shape) matrix with exact constraints                                          - CLUS-RobClaMULT- 2026 Dec 02
%   restrshapeGPCM                - Produces the restricted shape matrix for the 14 GPCM                                                      - CLUS-RobClaMULT- 2026 Dec 02
%   restrSigmaGPCM                - Computes constrained covariance matrices for the 14 GPCM specifications                                   - CLUS-RobClaMULT- 2026 Dec 02
%   rlga                          - Performs robust linear grouping analysis                                                                  - CLUS-RobClaREG - 2026 Dec 17
%   simdataset                    - Simulates and-or contaminates a dataset from a finite mixture model with Gaussian or Student t components - CLUS-MixSim    - 2026 Dec 22
%   simdatasetreg                 - Simulates a regression dataset given the parameters of a mixture regression model                         - CLUS-MixSim    - 2026 Dec 17
%   tclust                        - Computes trimmed clustering with scatter restrictions                                                     - CLUS-RobClaMULT- 2026 Dec 17
%   tclustcpc                     - Performs tclust with optional common principal component constraints                                      - CLUS-RobClaMULT- 2026 Dec 17
%   tclusteda                     - Computes tclust for a series of values of the trimming factor                                             - CLUS-RobClaMULT- 2026 Dec 17
%   tclustIC                      - Computes tclust for different number of groups k and restriction factors c                                - CLUS-RobClaMULT- 2026 Dec 17
%   tclustICgpcm                  - Computes tclust for different number of groups k and restr. factors $c_{det}$ and $c_{shw}$               - CLUS-RobClaMULT- 2026 Dec 17
%   tclustICsol                   - Extracts a set of best relevant solutions                                                                 - CLUS-RobClaMULT- 2026 Dec 17
%   tclustICsolGPCM               - Extracts a set of best relevant solutions from 3D array computed using function tclustICgpcm              - CLUS-RobClaMULT- 2026 Dec 17
%   tclustkent                    - Computes trimmed clustering for spherical data using mixtures of Kent distributions                       - CLUS-Sphere    - 2026 Dec 17
%   tclustreg                     - Performs robust linear grouping analysis                                                                  - CLUS-RobClaREG - 2026 Dec 17
%   tclustregeda                  - Performs robust linear grouping analysis for a series of values of the trimming factor                    - CLUS-RobClaREG - 2026 Dec 17
%   tclustregIC                   - Computes tclustreg for different number of groups k and restriction factors c                             - CLUS-RobClaREG - 2026 Dec 17
%   tclustvmf                     - Computes trimmed clustering for directional data using mixtures of von Mises-Fisher distributions         - CLUS-Sphere    - 2026 Dec 17
%   tkmeans                       - Computes trimmed k-means                                                                                  - CLUS-RobClaMULT- 2026 Dec 17
%   txmerge                       - Performs a (hierarchical) merging of the inflated number of components found by tkmeans or tclust         - CLUS-RobClaMULT- 2026 Dec 17
%   vMFcap                        - Computes the boundary of a von Mises-Fisher confidence cap in any dimension                               - CLUS-Sphere    - 2026 Dec 05
%   vMFkappa                      - Estimates the von Mises-Fisher concentration parameter from the mean resultant length                     - CLUS-Sphere    - 2026 Dec 05
%   vMFlogC                       - Computes the log of the von Mises-Fisher normalizing constant Cp(kappa)                                   - CLUS-Sphere    - 2026 Dec 02
%   vMFrnd                        - Generates random unit vectors from the von Mises-Fisher distribution in any dimension                     - CLUS-Sphere    - 2026 Dec 17
