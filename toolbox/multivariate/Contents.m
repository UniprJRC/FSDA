% MULTIVARIATE
%
% File names, description, category and date last modified
%
%   Name               - Description                                                                                       - Category            - Date last modified
%------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
%   barnardtest        - Barnard's unconditional test                                                                      - MULT-Categorical    - 2026 Dec 02
%   biplotFS           - Calls biplotAPP.mlapp to show a dynamic biplot                                                    - VIS-Mult            - 2026 Dec 02
%   boxtest            - Performs Box test of equality of covariance matrices                                              - MULT-Multivariate   - 2026 Dec 02
%   CorAna             - Performs correspondence analysis                                                                  - MULT-Categorical    - 2026 Dec 02
%   corrNominal        - Measures strength of association between two unordered (nominal) categorical variables            - MULT-Categorical    - 2026 Dec 02
%   corrOrdinal        - Measures strength of association between two ordered categorical variables                        - MULT-Categorical    - 2026 Dec 02
%   CressieRead        - Computes the power divergence family                                                              - MULT-Categorical    - 2026 Dec 02
%   FSCorAna           - Performs automatic outlier based on the forward search in correspondence analysis                 - MULT-Multivariate   - 2026 Dec 02
%   FSCorAnaeda        - Performs forward search in correspondence analysis with exploratory data analysis purposes        - MULT-Multivariate   - 2026 Dec 02
%   FSCorAnaenv        - Computes the empirical envelopes of Min MD outside subset and inertia explained during the search - MULT-Multivariate   - 2026 Dec 02
%   FSM                - Computes forward search estimator in multivariate analysis                                        - MULT-Multivariate   - 2026 Dec 02
%   FSMbsb             - Gives the units belonging to subset at step(s) msel of the forward search                         - MULT-Multivariate   - 2026 Dec 02
%   FSMeda             - Performs forward search in multivariate analysis with exploratory data analysis purposes          - MULT-Multivariate   - 2026 Dec 02
%   FSMedaeasy         - Is exactly equal to FSMeda but it is much less efficient                                          - MULT-Multivariate   - 2026 Dec 02
%   FSMenvmmd          - Computes the theoretical envelopes of Minimum MD outside subset during the search                 - MULT-Multivariate   - 2026 Dec 02
%   FSMfan             - Computes confirmatory lrt of a suggested transformation                                           - MULT-Transformations- 2026 Dec 02
%   FSMinvmmd          - Converts values of minimum Mahalanobis distance into confidence levels                            - MULT-Multivariate   - 2026 Dec 02
%   FSMmmd             - Monitors minMD                                                                                    - MULT-Multivariate   - 2026 Dec 02
%   FSMmmdeasy         - Is exactly equal to FSMmmd but it is much less efficient                                          - MULT-Multivariate   - 2026 Dec 02
%   FSMtra             - Computes MLE of transformation parameters                                                         - MULT-Transformations- 2026 Dec 02
%   geoplotFS          - Calls geoplotAPP.mlapp to show an interactive geoplot with polygons                               - VIS-Mult            - 2026 Dec 02
%   mcd                - Computes Minimum Covariance Determinant                                                           - MULT-Multivariate   - 2026 Dec 02
%   mcdCorAna          - Computes Minimum Covariance Determinant in correspondence analysis                                - MULT-Multivariate   - 2026 Dec 02
%   mcdeda             - Monitors Minimum Covariance Determinant for a series of values of bdp                             - MULT-Multivariate   - 2026 Dec 02
%   mdEM               - EM algorithm for data with missing values (no trimming)                                           - MULT-MissingData    - 2026 Dec 02
%   mdImputeCondMean   - Replace NaNs in Y by E[y_mis | y_obs, mu, Sigma] under MVN(mu,Sigma)                              - MULT-MissingData    - 2026 Dec 02
%   mdJJtest           - Jamshidian-Jalal test for MCAR in incomplete continuous data                                      - MULT-MissingData    - 2026 Dec 05
%   mdLiYutest         - Li-Yu nonparametric test for Missing Completely At Random (MCAR)                                  - MULT-MissingData    - 2026 Dec 02
%   mdMAARtest         - Diagnostic tests for Missing Always At Random (MAAR)                                              - MULT-MissingData    - 2026 Dec 02
%   mdMARsimulate      - Generates missing values under a MAR logistic mechanism                                           - MULT-MissingData    - 2026 Dec 02
%   mdMCARtest         - Bootstrap test for change in Mahalanobis distances under MCAR                                     - MULT-MissingData    - 2026 Dec 02
%   mdMDPtest          - Mahalanobis Distance Perturbation test for MCAR                                                   - MULT-MissingData    - 2026 Dec 02
%   mdPartialMD        - Computes squared Mahalanobis distances using only observed entries                                - MULT-MissingData    - 2026 Dec 02
%   mdPartialMD2full   - Rescale partial squared Mahalanobis distances to the full-dimensional scale                       - MULT-MissingData    - 2026 Dec 02
%   mdTEM              - EM algorithm with trimming (TEM) for data with missing values                                     - MULT-MissingData    - 2026 Dec 02
%   MMmult             - Computes MM estimators in multivariate analysis with auxiliary S-scale                            - MULT-Multivariate   - 2026 Dec 02
%   MMmultcore         - Computes multivariate MM estimators for a selected fixed scale                                    - MULT-Multivariate   - 2026 Dec 02
%   MMmulteda          - Computes MM estimators in multivariate analysis for a series of values of eff                     - MULT-Multivariate   - 2026 Dec 02
%   mve                - Computes Minimum volume ellipsoid                                                                 - MULT-Multivariate   - 2026 Dec 02
%   mveeda             - Monitors Minimum volume ellipsoid for a series of values of bdp                                   - MULT-Multivariate   - 2026 Dec 02
%   pcaFS              - Performs Principal Component Analysis (PCA) on raw data                                           - MULT-Multivariate   - 2026 Dec 02
%   rcontFS            - Generates a random two-way table with given marginal totals                                       - MULT-Categorical    - 2026 Dec 02
%   SDest              - Computes Stahel-Donoho robust estimator of dispersion-location                                    - MULT-Multivariate   - 2026 Dec 02
%   Smult              - Computes S estimators in multivariate analysis                                                    - MULT-Multivariate   - 2026 Dec 02
%   Smulteda           - Computes S estimators in multivariate analysis for a series of values of bdp                      - MULT-Multivariate   - 2026 Dec 02
%   SparseTableTest    - Computes independence test for large and sparse contingency tables                                - MULT-Categorical    - 2026 Dec 02
%   unibiv             - Has the purpose of detecting univariate and bivariate outliers                                    - MULT-Multivariate   - 2026 Dec 02
