function out = SkewedOutlierDetection(Y, varargin)
%SkewedOutlierDetection detects univariate outliers in skewed distributions
%
%<a href="matlab: docsearchFS('SkewedOutlierDetection')">Link to the help page for this function</a>
%
%  Required input arguments:
%
%   Y :           Input data. Vector.
%                 A numeric vector of length n >= 5 containing the
%                 univariate sample to analyse. Missing values (NaN) are
%                 not allowed.
%                 Data Types - single | double
%
%  Optional input arguments:
%
%   skw_method :  Skewness-adjusted fencing rule. Character.
%                 Specifies the method used to place the lower and upper
%                 outlier fences. The following values are accepted:
%
%                 'hubert'      - Hubert & Vandervieren (2008) medcouple
%                                 adjustment. The medcouple (MC) is
%                                 estimated via the FSDA function
%                                 medcouple.m (Brys et al. 2004), called
%                                 with default options (fast O(n log n)
%                                 algorithm). Fences are:
%                                   L = Q1 - k_low  * exp(a*MC) * IQR
%                                   U = Q3 + k_high * exp(b*MC) * IQR
%                                 with a = -4, b = 3 when MC >= 0 and
%                                 a = -3, b = 4 when MC < 0.
%
%                 'tukey'       - Symmetric Tukey boxplot rule (default).
%                                   L = Q1 - k * IQR
%                                   U = Q3 + k * IQR
%
%                 'carling'     - Carling (2000) median-centred fences:
%                                   L = Median - k * IQR
%                                   U = Median + k * IQR
%
%                 'kimber'      - Kimber (1990) half-IQR fences:
%                                   L = Q1 - k_low  * 2*(Median - Q1)
%                                   U = Q3 + k_high * 2*(Q3 - Median)
%
%                 'walker'      - Walker et al. (2018) Bowley-skewness
%                                 adjustment. Bowley = (Q3+Q1-2*Med)/(IQR)
%                                   L = Q1 - k_low  * IQR * (1-B)/(1+B)
%                                   U = Q3 + k_high * IQR * (1+B)/(1-B)
%
%                 'iftikhar'    - Iftikhar and Asad (2020) octile-based
%                                 fences centred at the outer octiles
%                                 (Q12.5 and Q87.5) with half-octile
%                                 spread.
%
%                 'junsawang'   - Junsawang et al. (2021) exponential
%                                 skewness adjustment on the semi-IQR
%                                 ratios.
%
%                 'bhattacharya'- Bhattacharya et al. (2023) extreme-value
%                                 method (Trim Hill estimator). Detects
%                                 upper outliers from the original data
%                                 and lower outliers from 1/Y. Does NOT
%                                 use the fence multiplier (size_correction
%                                 and conservative_factor are ignored).
%
%                 'bruffaerts'  - Bruffaerts et al. (2014) g-and-h
%                                 transformation to normality combined with
%                                 a tail-probability threshold. Does NOT
%                                 use the fence multiplier (size_correction
%                                 and conservative_factor are ignored).
%
%                 Example - 'skw_method', 'hubert'
%                 Data Types - char
%
%   size_correction : Sample-size correction for the fence multiplier k.
%                 Character.
%                 Specifies how the multiplier k (and its asymmetric
%                 variants k_low, k_high) is determined as a function of
%                 sample size n.  Ignored when skw_method is
%                 'bhattacharya' or 'bruffaerts'.
%                 The following values are accepted:
%
%                 'tukey'   - Classic Tukey constant k = 1.5 regardless of
%                             n (default).
%
%                 'empirical_consideration'
%                           - Log-linear size scaling proposed as an
%                             empirical heuristic:
%                               k = 1.5 * (1 + 0.1 * log(n/10))
%
%                 'chauvenet_non_normal_unknown_distr'
%                           - Non-parametric Chauvenet rule (Lin et al.,
%                             2026). The multipliers k_low and k_high are
%                             set to the empirical quantile distances
%                             corresponding to the expected number of
%                             observations outside the fence under the
%                             sample distribution:
%                               k_low  = (Q25 - Q_{0.25/n}) / IQR
%                               k_high = (Q_{1-0.25/n} - Q75) / IQR
%
%                 'chauvenet_non_normal_known_distr'
%                           - Parametric Chauvenet rule (Lin et al.,
%                             2026). The best-fitting parametric
%                             distribution is selected among {lognormal,
%                             gamma, Weibull, Fisk} by minimum
%                             Anderson-Darling statistic, and the same
%                             formula as above is applied to theoretical
%                             quantiles from that distribution.
%
%                 Example - 'size_correction', 'empirical_consideration'
%                 Data Types - char
%
%   conservative_factor : Conservative scaling of the fence multiplier.
%                 Positive scalar.
%                 A scalar c > 0 by which the final multipliers k_low and
%                 k_high are both multiplied after the size correction has
%                 been applied, i.e.:
%                   k_low_final  = c * k_low
%                   k_high_final = c * k_high
%                 Values c > 1 widen the fences (more conservative, fewer
%                 outliers); values 0 < c < 1 tighten them.
%                 Default value: 1 (no additional scaling).
%                 Example - 'conservative_factor', 1.2
%                 Data Types - single | double
%
%  Output:
%
%   out :         Detection results. Structure.
%                 Structure containing the following fields:
%
%   out.Lower         = Lower outlier fence. Scalar.
%                       Values in Y strictly below this threshold are
%                       flagged as lower outliers.
%
%   out.Upper         = Upper outlier fence. Scalar.
%                       Values in Y strictly above this threshold are
%                       flagged as upper outliers.
%
%   out.UpperVal      = Largest non-outlying observation. Scalar.
%                       The maximum value in Y that does not exceed
%                       out.Upper, i.e., max(Y(Y <= out.Upper)).
%                       Useful for drawing the whisker of a boxplot.
%
%   out.LowerOutliers = Lower outlier values. Vector.
%                       The subset of Y strictly below out.Lower, sorted
%                       in ascending order.  Empty if none exist.
%
%   out.UpperOutliers = Upper outlier values. Vector.
%                       The subset of Y strictly above out.Upper, sorted
%                       in ascending order.  Empty if none exist.
%
%   out.Outliers      = Combined outlier logical index. Logical vector.
%                       Logical vector of length n, true for each element
%                       of Y identified as an outlier (either lower or
%                       upper).
%
%   out.Method        = Skewness method used. Char.
%                       The value of skw_method that was applied.
%
%   out.FenceCoeff    = Size-correction method used. Char.
%                       The value of size_correction that was applied, or
%                       'not_applicable' for bhattacharya / bruffaerts.
%
%   out.kLow          = Lower fence multiplier. Scalar.
%                       The final value of k_low (after size correction and
%                       conservative factor). Set to NaN for bhattacharya
%                       and bruffaerts.
%
%   out.kHigh         = Upper fence multiplier. Scalar.
%                       The final value of k_high (after size correction
%                       and conservative factor). Set to NaN for
%                       bhattacharya and bruffaerts.
%
% More About:
%
% This function provides a unified interface to eight outlier-fencing
% strategies designed for skewed univariate distributions, all sharing the
% same general structure:
%
%   outlier  iff  Y < L  or  Y > U
%
% where the fences L and U are anchored at order statistics (quantiles,
% median) and separated from them by a multiple of a spread measure
% (IQR or a half-spread).
%
% The methods differ in (a) how they adjust for skewness and (b) what
% spread and location measures they use.  A unified sample-size correction
% scheme (size_correction) modulates the fence multiplier k across all
% fence-based methods.
%
% ** Fence-based methods (use k_low / k_high) **
%
%  Tukey (1977): The classical boxplot rule.  Symmetric around the IQR,
%  with k = 1.5 for mild and k = 3 for extreme outliers.  Assumes
%  approximate normality.
%
%  Hubert & Vandervieren (2008): Generalises Tukey by replacing the
%  symmetric coefficient with an exponential function of the medcouple
%  (MC), a robust skewness measure bounded in [-1, 1].  When MC = 0 the
%  rule reduces exactly to Tukey.  The medcouple is computed by calling
%  the FSDA function medcouple.m (Brys et al. 2004), which implements
%  the fast O(n log n) algorithm and relies on quickselectFS /
%  quickselectFSw for efficient median and weighted-median computation.
%
%  Carling (2000): Replaces Q1/Q3 anchors with the median, yielding
%  fences symmetric about the median at distance k * IQR.
%
%  Kimber (1990): Uses the two semi-IQR halves (Median-Q1) and (Q3-Median)
%  as separate spread measures, providing automatic asymmetry.
%
%  Walker et al. (2018): Scales each half of the IQR by Bowley's
%  coefficient of skewness B = (Q3+Q1-2*Median)/IQR.
%
%  Iftikhar and Asad (2020): Anchors fences at the outer octiles Q12.5
%  and Q87.5, using the corresponding half-octile spreads.
%
%  Junsawang et al. (2021): Applies an exponential function of the ratio
%  of the semi-IQR halves, weighted by Bowley skewness.
%
% ** Distribution-fitting methods (do not use k) **
%
%  Bhattacharya et al. (2023): Applies the Trim Hill extreme-value
%  estimator (a bias-corrected Hill estimator) to both tails of the
%  empirical distribution to identify upper outliers from Y and lower
%  outliers from 1/Y.  Requires no distributional assumption.
%
%  Bruffaerts et al. (2014): Transforms the data to approximate normality
%  via a g-and-h distribution fit, then applies a tail-probability
%  threshold (alpha = 0.001) to identify outliers in the transformed
%  space.
%
% See also: medcouple, quickselectFS, quickselectFSw, grpstatsFS, FSReda
%
% References:
%
%  Tukey, J.W. (1977), Exploratory Data Analysis, Addison-Wesley.
%
%  Kimber, A.C. (1990), "Exploratory data analysis for possibly censored
%  data from skewed distributions", Applied Statistics, Vol. 39,
%  pp. 21-30.
%
%  Carling, K. (2000), "Resistant outlier rules and the non-Gaussian case",
%  Computational Statistics & Data Analysis, Vol. 33, pp. 249-258.
%
%  Brys, G., Hubert, M. and Struyf, A. (2004), "A robust measure of
%  skewness", Journal of Computational and Graphical Statistics,
%  Vol. 13(4), pp. 996-1017.
%
%  Hubert, M. and Vandervieren, E. (2008), "An adjusted boxplot for
%  skewed distributions", Computational Statistics & Data Analysis,
%  Vol. 52, pp. 5186-5201.
%
%  Walker, M.L., Dovoedo, Y.H., Chakraborti, S. and Hilton, C.W. (2018),
%  "An improved boxplot for univariate data", The American Statistician,
%  Vol. 72, pp. 348-353.
%
%  Iftikhar, A. and Asad, Z. (2020), "Outliers detection in skewed
%  distributions: split sample skewness based boxplot",
%  Communications in Statistics - Theory and Methods, Vol. 50(22),
%  pp. 5171-5188. doi:10.1080/03610926.2020.1804588
%
%  Junsawang, P., Promwongsa, M. and Srisodaphol, W. (2021), "Robust
%  outliers detection method for skewed distribution", Thailand
%  Statistician, Vol. 19(3), pp. 450-471.
%
%  Bruffaerts, C., Verardi, V. and Vermandele, C. (2014), "A generalized
%  boxplot for skewed and heavy-tailed distributions", Statistics &
%  Probability Letters, Vol. 95, pp. 110-117.
%
%  Bhattacharya, S., Kamper, F. and Beirlant, J. (2023), "Outlier
%  detection based on extreme value theory and applications",
%  Scandinavian Journal of Statistics, Vol. 50(3), pp. 1466-1502.
%  doi:10.1111/sjos.12665
%
%  Lin, H., Zhang, R. and Tong, T. (2026), "When Tukey meets Chauvenet:
%  a new boxplot criterion for outlier detection", Journal of
%  Computational and Graphical Statistics, Vol. 35(1), pp. 198-211.
%  doi:10.1080/10618600.2025.2520577
%
% Copyright 2008-2024.
% Written by FSDA team
%
%
%<a href="matlab: docsearchFS('SkewedOutlierDetection')">Link to the help page for this function</a>
%
%$LastChangedDate:: 2024-01-01 00:00:00 #$: Date of the last commit

% Examples:

%{
    %% SkewedOutlierDetection with default options.
    % Generate a right-skewed sample from a lognormal distribution,
    % apply the default Tukey rule with no size correction, and plot
    % the result.
    rng(123);
    Y = lognrnd(0, 1, 200, 1);
    out = SkewedOutlierDetection(Y);
    disp(out)
%}

%{
    %% Hubert medcouple adjustment on a lognormal sample.
    % This example shows how to use the Hubert skewness-adjusted rule
    % combined with the empirical size correction.
    rng(42);
    Y = lognrnd(1, 0.8, 500, 1);
    out = SkewedOutlierDetection(Y, ...
        'skw_method',       'hubert', ...
        'size_correction',  'empirical_consideration', ...
        'conservative_factor', 1.0);
    fprintf('Lower fence: %.4f\n', out.Lower);
    fprintf('Upper fence: %.4f\n', out.Upper);
    fprintf('Number of upper outliers: %d\n', numel(out.UpperOutliers));
    fprintf('Number of lower outliers: %d\n', numel(out.LowerOutliers));
%}

%{
    %% Comparison of all fence-based methods.
    % Apply every fence-based skewness method to the same dataset and
    % collect the resulting bounds in a table for visual comparison.
    rng(0);
    Y = gamrnd(2, 3, 300, 1);
    methods = {'tukey','hubert','carling','kimber','walker', ...
               'iftikhar','junsawang'};
    Lower = zeros(numel(methods), 1);
    Upper = zeros(numel(methods), 1);
    for k = 1:numel(methods)
        res = SkewedOutlierDetection(Y, 'skw_method', methods{k});
        Lower(k) = res.Lower;
        Upper(k) = res.Upper;
    end
    T = table(methods', Lower, Upper, 'VariableNames', {'Method','Lower','Upper'});
    disp(T)
%}

%{
    %% Bhattacharya extreme-value method.
    % The Bhattacharya method does not use a multiplier; size_correction
    % and conservative_factor are therefore ignored.
    rng(7);
    Y = lognrnd(0, 1.5, 300, 1);
    out = SkewedOutlierDetection(Y, 'skw_method', 'bhattacharya');
    disp('Outliers detected by Bhattacharya method:')
    disp(Y(out.Outliers))
%}

%{
    %% Bhattacharya method correctly flags injected extreme values.
    % We draw a clean lognormal sample and then inject three extreme
    % observations well into the upper tail. The Bhattacharya Trim-Hill
    % estimator should identify those injected values as upper outliers
    % while leaving the bulk of the data unflagged.
    rng(42);
    n_clean  = 200;
    Y_clean  = lognrnd(1, 0.5, n_clean, 1);   % lognormal, mu=1, sigma=0.5
    % Inject three values well beyond the natural upper tail.
    % The 99th percentile of lognormal(1,0.5) is about 20, so values
    % of 150, 200, 300 are unambiguously extreme (more than 7 sigma out).
    Y_inject = [150; 200; 300];
    Y        = [Y_clean; Y_inject];

    out = SkewedOutlierDetection(Y, 'skw_method', 'bhattacharya');

    fprintf('Upper fence : %.4f\n', out.Upper);
    fprintf('Lower fence : %.4f\n', out.Lower);
    fprintf('Upper outliers detected (%d):\n', numel(out.UpperOutliers));
    disp(out.UpperOutliers)
    fprintf('Lower outliers detected (%d):\n', numel(out.LowerOutliers));
    disp(out.LowerOutliers)

    % Verify that all three injected values are flagged
    if ~all(ismember(Y_inject, out.UpperOutliers))
        disp('Not all injected outliers were detected.');
    else
        disp('All injected upper outliers correctly identified.')
    end
%}

%{
    %% Bruffaerts g-and-h method with conservative factor.
    % The Bruffaerts method fits a g-and-h distribution and uses a tail
    % probability of alpha = 0.001.  The conservative_factor is ignored.
    rng(99);
    Y = [lognrnd(0, 0.6, 250, 1); 50; 60];   % inject two obvious outliers
    out = SkewedOutlierDetection(Y, 'skw_method', 'bruffaerts');
    fprintf('Upper fence: %.4f  -  outliers above it: %s\n', ...
        out.Upper, num2str(out.UpperOutliers(:)'))
%}

%{
    %% Effect of sample size on the number of outliers: Tukey vs Chauvenet correction.
    % With Tukey's fixed multiplier k=1.5, the probability that any single
    % clean normal observation is flagged as an outlier is about 0.7%,
    % regardless of n. The expected number of false flags therefore grows
    % linearly with n, so a large clean sample will routinely produce many
    % spurious outliers. The empirical Chauvenet size correction (Lin et
    % al. 2026) adjusts k upward as n grows to keep the per-observation
    % outside rate approximately constant at 0.25/n. This example draws
    % clean normal samples of increasing size, runs both rules, and counts
    % the number of flagged observations in each case. The fixed-k count
    % grows with n while the Chauvenet count stays near zero.
    rng(99);
    sizes  = [50, 100, 200, 500, 1000, 5000];
    kH     = zeros(numel(sizes),1);
    nOut_chau  = zeros(numel(sizes),1);
    nOut_fixed = zeros(numel(sizes),1);
    for ii = 1:numel(sizes)
        n = sizes(ii);
        Y = randn(n, 1);   % clean standard normal – no true outliers
        oc = SkewedOutlierDetection(Y, 'skw_method', 'tukey', ...
            'size_correction', 'chauvenet_non_normal_unknown_distr');
        kH(ii)         = oc.kHigh;
        nOut_chau(ii)  = sum(oc.Outliers);   % oc.Outliers is a logical vector
        of = SkewedOutlierDetection(Y, 'skw_method', 'tukey', ...
            'size_correction', 'tukey');
        nOut_fixed(ii) = sum(of.Outliers);
    end
    T = table(sizes(:), kH, nOut_chau, nOut_fixed, ...
        'VariableNames', {'n', 'kHigh_Chau', 'nOut_Chauvenet', 'nOut_Tukey'});
    disp(T)
    % Expected: kHigh_Chau grows with n; nOut_Chauvenet stays near 0;
    % nOut_Tukey grows roughly as 0.007*n.
%}

%{
    %% Thinning a left-side concentration to restore correct outlier detection. 
    % Consider a right-skewed distribution (e.g. lognormal) with a moderate
    % medcouple (MC ~ 0.3) and a few extreme observations in the far right
    % tail. The Hubert fence Q3 + 1.5*exp(3*MC)*IQR is correctly placed and
    % flags only those few genuine outliers. Now suppose a dense cluster of
    % observations is added on the left side of the body, as often happens in
    % environmental or industrial data where many instruments report near-
    % threshold readings. This cluster inflates the apparent MC (the IQR
    % narrows because Q3 is dragged leftward while the right tail is
    % unchanged), causing the upper fence to tighten dramatically and flag
    % a large number of ordinary body observations as spurious outliers.
    % The FSDA function wthin.m (Baddeley, 2007) assigns each observation a
    % retention weight inversely proportional to the local density; the dense
    % left cluster is therefore sub-sampled, the IQR and MC return toward
    % their true values, and the fence moves back to a sensible position on
    % the right side of the distribution. The figure shows the KDE before and
    % after thinning, the Hubert upper fence, and the flagged observations. 
    rng(7);

    % --- Right-skewed body with genuine upper outliers ------------------
    n_body  = 400;
    Y_body  = lognrnd(1.5, 1.0, n_body, 1);   % lognormal body, right-skewed
    Y_out   = [80; 100; 120];                   % 3 genuine upper outliers

    % --- Add a dense left-side cluster ----------------------------------
    % The cluster sits just above Q25 of the body, compressing the IQR.
    n_clust = 400;
    mu_c    = quantile(Y_body, 0.25) + 0.5;    % just inside the left IQR
    Y_left  = max(mu_c + 0.4 * randn(n_clust, 1), 0.1);
    Y_mix   = [Y_left; Y_body; Y_out];

    % --- Without thinning -----------------------------------------------
    out_raw    = SkewedOutlierDetection(Y_mix, 'skw_method', 'hubert');
    nUpper_raw = numel(out_raw.UpperOutliers);
    nGenuine   = sum(out_raw.UpperOutliers >= min(Y_out));
    nSpurious  = nUpper_raw - nGenuine;
    fprintf('Without thinning:\n');
    fprintf('  IQR = %.3f  (compressed by left cluster)\n', iqr(Y_mix));
    fprintf('  Upper fence : %.2f\n', out_raw.Upper);
    fprintf('  Upper flags : %d  (genuine: %d, spurious: %d)\n', ...
        nUpper_raw, nGenuine, nSpurious);

    % --- Density-based thinning -----------------------------------------
    [Wt, ~]  = wthin(Y_mix, 'retainby', 'comp2one');
    Wt_logi  = logical(Wt);
    Y_thin   = Y_mix(Wt_logi);
    fprintf('\nAfter thinning (retained %d of %d):\n', numel(Y_thin), numel(Y_mix));
    fprintf('  Left cluster retained : %d of %d  (%.0f%%)\n', ...
        sum(Wt_logi(1:n_clust)),              n_clust, ...
        100*mean(Wt_logi(1:n_clust)));
    fprintf('  Body  retained        : %d of %d  (%.0f%%)\n', ...
        sum(Wt_logi(n_clust+1:n_clust+n_body)), n_body, ...
        100*mean(Wt_logi(n_clust+1:n_clust+n_body)));

    % --- After thinning -------------------------------------------------
    out_thin    = SkewedOutlierDetection(Y_thin, 'skw_method', 'hubert');
    nUpper_thin = numel(out_thin.UpperOutliers);
    nGenuine_t  = sum(out_thin.UpperOutliers >= min(Y_out));
    fprintf('\nAfter thinning:\n');
    fprintf('  IQR = %.3f  (expanded after cluster removed)\n', iqr(Y_thin));
    fprintf('  Upper fence : %.2f\n', out_thin.Upper);
    fprintf('  Upper flags : %d  (genuine: %d, spurious: %d)\n', ...
        nUpper_thin, nGenuine_t, nUpper_thin - nGenuine_t);

    % --- Two-panel KDE figure -------------------------------------------
    xmax = max(Y_mix) + 5;
    xgrd = linspace(0, xmax, 600);
    [f_raw,  xi_raw]  = ksdensity(Y_mix,  xgrd, 'BoundaryCorrection','reflection');
    [f_thin, xi_thin] = ksdensity(Y_thin, xgrd, 'BoundaryCorrection','reflection');

    getH = @(xi, f, vals) interp1(xi, f, min(vals, xmax-1), 'linear', 0) + 0.001;
    yH_raw  = getH(xi_raw,  f_raw,  out_raw.UpperOutliers);
    yH_thin = getH(xi_thin, f_thin, out_thin.UpperOutliers);

    figure('Name','Thinning left cluster for outlier detection', ...
           'Position', [100 100 900 380]);

    ax1 = subplot(1,2,1);
    hold(ax1,'on');
    fill(ax1, [xi_raw, fliplr(xi_raw)], [f_raw, zeros(1,numel(xi_raw))], ...
        [0.75 0.87 0.95], 'EdgeColor','none', 'FaceAlpha',0.75);
    plot(ax1, xi_raw, f_raw, 'Color',[0.15 0.40 0.70], 'LineWidth',1.8);
    xline(ax1, out_raw.Upper, 'r-', 'LineWidth',1.8, ...
        'Label', sprintf(' U=%.1f', out_raw.Upper), ...
        'LabelVerticalAlignment','middle', 'FontSize',8);
    if ~isempty(out_raw.UpperOutliers)
        plot(ax1, out_raw.UpperOutliers, yH_raw, 'rx', 'MarkerSize',9, 'LineWidth',2);
    end
    xlim(ax1, [0 xmax]);
    xlabel(ax1,'Y');  ylabel(ax1,'Density');
    title(ax1, sprintf('(1) Without thinning\n%d upper flags (%d spurious)', ...
        nUpper_raw, nSpurious));
    box(ax1,'on');

    ax2 = subplot(1,2,2);
    hold(ax2,'on');
    fill(ax2, [xi_thin, fliplr(xi_thin)], [f_thin, zeros(1,numel(xi_thin))], ...
        [0.80 0.93 0.80], 'EdgeColor','none', 'FaceAlpha',0.75);
    plot(ax2, xi_thin, f_thin, 'Color',[0.10 0.45 0.15], 'LineWidth',1.8);
    xline(ax2, out_thin.Upper, 'r-', 'LineWidth',1.8, ...
        'Label', sprintf(' U=%.1f', out_thin.Upper), ...
        'LabelVerticalAlignment','middle', 'FontSize',8);
    if ~isempty(out_thin.UpperOutliers)
        plot(ax2, out_thin.UpperOutliers, yH_thin, 'rx', 'MarkerSize',9, 'LineWidth',2);
    end
    xlim(ax2, [0 xmax]);
    xlabel(ax2,'Y');  ylabel(ax2,'Density');
    title(ax2, sprintf('(2) After wthin thinning\n%d upper flags (%d genuine)', ...
        nUpper_thin, nGenuine_t));
    box(ax2,'on');

    sgtitle('Left-side concentration compresses IQR and lowers Hubert fence; thinning restores it', ...
        'FontWeight','bold', 'FontSize',11);
%}

%% Beginning of code

% -------------------------------------------------------------------------
% Input validation
% -------------------------------------------------------------------------
if nargin < 1
    error('FSDA:SkewedOutlierDetection:MissingInputs', ...
        'Y must be supplied as the first argument.');
end

Y = Y(:);    % ensure column vector

if ~isnumeric(Y) || ~isvector(Y)
    error('FSDA:SkewedOutlierDetection:WrongInput', ...
        'Y must be a numeric vector.');
end

if any(isnan(Y))
    error('FSDA:SkewedOutlierDetection:NaNInput', ...
        'Y contains NaN values. Remove or impute them before calling this function.');
end

n = numel(Y);
if n < 5
    error('FSDA:SkewedOutlierDetection:SmallSample', ...
        'Y must contain at least 5 observations (n = %d supplied).', n);
end

% -------------------------------------------------------------------------
% Default options
% -------------------------------------------------------------------------
options = struct( ...
    'skw_method',          'tukey', ...
    'size_correction',     'tukey', ...
    'conservative_factor', 1.0);

% -------------------------------------------------------------------------
% Parse optional name-value arguments
% -------------------------------------------------------------------------
[varargin{:}] = convertStringsToChars(varargin{:});
UserOptions = varargin(1:2:end);

if ~isempty(UserOptions)
    % Check that optional arguments are valid field names
    checkField = fieldnames(options);
    WrongOptions = setdiff(UserOptions, checkField);
    if ~isempty(WrongOptions)
        error('FSDA:SkewedOutlierDetection:WrongInputOpt', ...
            ['Non-existent user option(s): ' strjoin(WrongOptions, ', ') ...
            '\nValid options are: ' strjoin(checkField, ', ')]);
    end
    % Override defaults
    for i = 1:2:length(varargin)
        options.(varargin{i}) = varargin{i+1};
    end
end

skw_method          = lower(options.skw_method);
size_correction     = lower(options.size_correction);
conservative_factor = options.conservative_factor;

% Validate conservative_factor
if ~isscalar(conservative_factor) || conservative_factor <= 0
    error('FSDA:SkewedOutlierDetection:WrongInputOpt', ...
        'conservative_factor must be a positive scalar.');
end

% Valid method names
valid_skw = {'tukey','hubert','carling','kimber','walker', ...
    'iftikhar','junsawang','bhattacharya','bruffaerts'};
valid_siz = {'tukey','empirical_consideration', ...
    'chauvenet_non_normal_unknown_distr', ...
    'chauvenet_non_normal_known_distr'};

if ~ismember(skw_method, valid_skw)
    error('FSDA:SkewedOutlierDetection:WrongInputOpt', ...
        ['Unknown skw_method ''%s''.\nValid choices: ' ...
        strjoin(valid_skw, ', ')], skw_method);
end

if ~ismember(size_correction, valid_siz)
    error('FSDA:SkewedOutlierDetection:WrongInputOpt', ...
        ['Unknown size_correction ''%s''.\nValid choices: ' ...
        strjoin(valid_siz, ', ')], size_correction);
end

% -------------------------------------------------------------------------
% Step 1 – Compute fence multipliers k_low and k_high
%          (skipped for bhattacharya / bruffaerts)
% -------------------------------------------------------------------------
k_low  = NaN;
k_high = NaN;

if ~ismember(skw_method, {'bhattacharya','bruffaerts'})

    switch size_correction

        case 'tukey'
            k_low  = 1.5;
            k_high = 1.5;

        case 'empirical_consideration'
            k_low  = 1.5 * (1 + 0.1 * log(n / 10));
            k_high = k_low;

        case 'chauvenet_non_normal_unknown_distr'
            q25 = quantile(Y, 0.25);
            q75 = quantile(Y, 0.75);
            den = max(q75 - q25, eps('double'));
            k_low  = (q25 - quantile(Y, 0.25 / n))      / den;
            k_high = (quantile(Y, 1 - 0.25 / n) - q75)  / den;

        case 'chauvenet_non_normal_known_distr'
            [k_low, k_high] = computeParametricChauvenet(Y, n);

    end

    % Apply conservative scaling
    k_low  = k_low  * conservative_factor;
    k_high = k_high * conservative_factor;

end

% -------------------------------------------------------------------------
% Step 2 – Compute outlier fences via the chosen skewness method
% -------------------------------------------------------------------------
lower_fence = NaN;
upper_fence = NaN;

switch skw_method

    % -- Hubert & Vandervieren (2008) medcouple adjustment ----------------
    case 'hubert'
        q1   = quantile(Y, 0.25);
        q3   = quantile(Y, 0.75);
        iqr  = q3 - q1;
        % Call the FSDA medcouple function (must be on the MATLAB path).
        % Default options: fast O(n log n) algorithm (mcm = 0),
        % weighted median via quickselectFSw (wmm = 0).
        mcs  = medcouple(Y);
        if mcs >= 0
            lower_fence = q1 - k_low  * exp(-4 * mcs) * iqr;
            upper_fence = q3 + k_high * exp( 3 * mcs) * iqr;
        else
            lower_fence = q1 - k_low  * exp(-3 * mcs) * iqr;
            upper_fence = q3 + k_high * exp( 4 * mcs) * iqr;
        end

        % -- Classic symmetric Tukey rule -------------------------------------
    case 'tukey'
        q1  = quantile(Y, 0.25);
        q3  = quantile(Y, 0.75);
        iqr = q3 - q1;
        lower_fence = q1 - k_low  * iqr;
        upper_fence = q3 + k_high * iqr;

        % -- Carling (2000) median-centred fences -----------------------------
    case 'carling'
        med = median(Y);
        q1  = quantile(Y, 0.25);
        q3  = quantile(Y, 0.75);
        iqr = q3 - q1;
        lower_fence = med - k_low  * iqr;
        upper_fence = med + k_high * iqr;

        % -- Kimber (1990) half-IQR fences ------------------------------------
    case 'kimber'
        med = median(Y);
        q1  = quantile(Y, 0.25);
        q3  = quantile(Y, 0.75);
        lower_fence = q1 - k_low  * 2 * (med - q1);
        upper_fence = q3 + k_high * 2 * (q3  - med);

        % -- Walker et al. (2018) Bowley-skewness adjustment ------------------
    case 'walker'
        med    = median(Y);
        q1     = quantile(Y, 0.25);
        q3     = quantile(Y, 0.75);
        iqr    = q3 - q1;
        bowley = (q3 + q1 - 2 * med) / max(iqr, eps('double'));
        % protect against degenerate Bowley values
        if abs(1 + bowley) < 1e-10
            rl = 0;
        else
            rl = (1 - bowley) / (1 + bowley);
        end
        if abs(1 - bowley) < 1e-10
            ru = 0;
        else
            ru = (1 + bowley) / (1 - bowley);
        end
        lower_fence = q1 - k_low  * iqr * rl;
        upper_fence = q3 + k_high * iqr * ru;

        % -- Iftikhar et al. (2021) octile-based fences -----------------------
    case 'iftikhar'
        q1l  = quantile(Y, 0.125);
        q3r  = quantile(Y, 0.875);
        iqrl = quantile(Y, 0.375) - q1l;
        iqrr = q3r - quantile(Y, 0.625);
        lower_fence = q1l - k_low  * iqrl;
        upper_fence = q3r + k_high * iqrr;

        % -- Junsawang et al. (2015) semi-IQR exponential adjustment ----------
    case 'junsawang'
        med    = median(Y);
        q1     = quantile(Y, 0.25);
        q3     = quantile(Y, 0.75);
        iqr    = q3 - q1;
        siqrl  = max(med - q1, 1e-10);
        siqru  = max(q3  - med, 1e-10);
        denom  = max(iqr, 1e-10);
        delta  = (q3 + q1 - 2 * med) / denom;
        exp_arg = min(siqrl * delta / siqru, 700);   % guard overflow
        lower_fence = q1 - k_low  * exp(exp_arg) * iqr;
        upper_fence = q3 + k_high * exp(exp_arg) * iqr;

        % -- Bhattacharya et al. (2014) Trim-Hill extreme-value method --------
    case 'bhattacharya'
        [lower_fence, upper_fence] = computeBhattacharya(Y);
        size_correction = 'not_applicable';

        % -- Bruffaerts et al. (2014) g-and-h transformation method ----------
    case 'bruffaerts'
        [lower_fence, upper_fence] = computeBruffaerts(Y);
        size_correction = 'not_applicable';

end

% -------------------------------------------------------------------------
% Step 3 – Assemble output structure
% -------------------------------------------------------------------------
% UpperVal: largest non-outlying observation (useful for boxplot whisker).
% Guard against the case where the fence is Inf (no upper outliers).
if isinf(upper_fence) && upper_fence > 0
    upper_val = max(Y);
else
    upper_val = max(Y(Y <= upper_fence));
end

out.Lower         = lower_fence;
out.Upper         = upper_fence;
out.UpperVal      = upper_val;
out.LowerOutliers = sort(Y(Y < lower_fence));
out.UpperOutliers = sort(Y(Y > upper_fence));
out.Outliers      = (Y < lower_fence) | (Y > upper_fence);
out.Method        = skw_method;
out.FenceCoeff    = size_correction;
out.kLow          = k_low;
out.kHigh         = k_high;

end   % end main function


% =========================================================================
%                        LOCAL / NESTED FUNCTIONS
% =========================================================================


% -------------------------------------------------------------------------
%  computeParametricChauvenet  –  Fit best parametric distribution and
%  return k_low / k_high via the theoretical Chauvenet quantiles.
% -------------------------------------------------------------------------
function [k_low, k_high] = computeParametricChauvenet(Y, n)

dist_names = {'lognormal', 'gamma', 'weibull', 'tlocationscale'};

best_ad  = Inf;
best_pd  = [];

for d = 1:numel(dist_names)
    try
        pd  = fitdist(Y, dist_names{d});
        % Anderson-Darling statistic (manual computation)
        ad  = adStatistic(Y, pd);
        if ad < best_ad
            best_ad = ad;
            best_pd = pd;
        end
    catch   %#ok<CTCH>
        % distribution could not be fitted – skip
    end
end

if isempty(best_pd)
    % Fallback to classic Tukey if no distribution fitted
    warning('FSDA:SkewedOutlierDetection:FitFailed', ...
        ['No parametric distribution could be fitted. ' ...
        'Falling back to Tukey k = 1.5.']);
    k_low  = 1.5;
    k_high = 1.5;
    return
end

q25       = quantile(Y, 0.25);
q75       = quantile(Y, 0.75);
q025_n    = icdf(best_pd, 0.25 / n);
q1_025_n  = icdf(best_pd, 1 - 0.25 / n);
q25_th    = icdf(best_pd, 0.25);
q75_th    = icdf(best_pd, 0.75);

den       = max(q75_th - q25_th, eps('double'));
k_low     = (q25_th  - q025_n)   / den;
k_high    = (q1_025_n - q75_th)  / den;

% Also update empirical reference if theoretical quartiles differ much
% from empirical ones (robustness guard)
den_emp  = max(q75 - q25, eps('double'));
k_low    = max(k_low,  (q25  - quantile(Y, 0.25 / n)) / den_emp);
k_high   = max(k_high, (quantile(Y, 1 - 0.25 / n) - q75) / den_emp);

end


% -------------------------------------------------------------------------
%  adStatistic  –  Anderson-Darling goodness-of-fit statistic for a
%  fitted probability distribution object.
% -------------------------------------------------------------------------
function ad = adStatistic(data, pd)

x  = sort(data(:));
n  = numel(x);
F  = cdf(pd, x);
% Clip to avoid log(0)
F  = min(max(F, 1e-10), 1 - 1e-10);
i  = (1:n)';
ad = -n - sum((2*i - 1) / n .* (log(F) + log(1 - flipud(F))));

end


% -------------------------------------------------------------------------
%  computeBhattacharya  –  Extreme-value outlier detection via the
%  bias-corrected Trim-Hill estimator (Bhattacharya et al. 2014).
%
%  NOTE: MATLAB does not permit nested functions inside a local function.
%  All helpers (jitterForHill, trimHill, trimHillGen, biasTrimHillGen,
%  bhattTcompute, bhattOutlierDetect, bhattOutlierPooled) are therefore
%  defined as separate local functions at file scope and called explicitly.
% -------------------------------------------------------------------------
function [lower_fence, upper_fence] = computeBhattacharya(Y)

Y_sorted   = sort(Y);
n          = numel(Y_sorted);

Ytouse     = jitterForHill(Y_sorted);
Y_inv      = sort(1 ./ Ytouse);
Yinv_touse = jitterForHill(Y_inv);

K0_upper = bhattOutlierPooled(Ytouse,     0.1);
K0_lower = bhattOutlierPooled(Yinv_touse, 0.1);

% K0 = 0 means no outliers detected on that side; use Inf / -Inf as fence.
% K0 = number of outliers detected by the pooled Trim-Hill procedure.
% The fence is set to the largest NON-outlying observation so that all K0
% detected outliers fall strictly above (or below) it.
% Y_sorted is ascending: the K0 upper outliers are the K0 largest values,
% i.e. Y_sorted(n-K0+1 : n). The fence is Y_sorted(n-K0), one step below.
if K0_upper == 0
    upper_fence = Inf;
else
    % Fence = largest non-outlier; the K0_upper largest values are above it.
    upper_fence = Y_sorted(max(1, n - K0_upper));
end

if K0_lower == 0
    lower_fence = -Inf;
else
    % Fence = smallest non-outlier; the K0_lower smallest values are below it.
    lower_fence = Y_sorted(min(n, K0_lower + 1));
end

end


% -------------------------------------------------------------------------
%  jitterForHill  –  Add tiny jitter to break exact ties.
%  Hill-type estimators require strictly positive and distinct order
%  statistics; this function shifts tied values by a fraction of the
%  minimum non-zero gap so that all values become unique.
% -------------------------------------------------------------------------
function Ytouse = jitterForHill(Ys)

Ys = Ys(:);
d  = diff(Ys);
d  = d(d ~= 0);

if isempty(d)
    % All values identical: use index-proportional tiny offsets
    Ytouse = Ys(:) + (0:numel(Ys)-1)' * 1e-10;
    return;
end

min_d  = min(abs(d));
eps_j  = 0.1 * min_d;
rk     = tiedrank(Ys) - 1;        % 0-based rank to avoid shifting first obs
Ytouse = Ys(:) + eps_j * rk(:);   % guarantee column output

end


% -------------------------------------------------------------------------
%  trimHill  –  Single-window Trim-Hill log-ratio statistic.
%  X must be sorted in DESCENDING order and contain no ties.
% -------------------------------------------------------------------------
function val = trimHill(X, k0, k)

val = ((k0 + 1) / (k - k0)) * log(X(k0 + 1) / X(k + 1)) + ...
    (1 / (k - k0)) * sum(log(X(k0 + 2 : k) / X(k + 1)));

end


% -------------------------------------------------------------------------
%  trimHillGen  –  Generalised Trim-Hill statistic (bias-aware version).
% -------------------------------------------------------------------------
function val = trimHillGen(X, k0, k, tol)

if nargin < 4
    tol = 1e-6;
end

H  = arrayfun(@(j) trimHill(X, k0, j), (k0 + 1):k);  % row vector
UH = X(k0 + 2 : k + 1)' .* H;   % X slice forced to row; both row vectors

% Replace exact zeros to avoid log(0)
idx_nz = find(UH ~= 0, 1);
if ~isempty(idx_nz)
    UH(UH == 0) = UH(idx_nz) * tol;
else
    UH(:) = tol;
end

jj  = (k0 + 2) : k;                        % row vector, length k - k0 - 1
Z1  = jj .* (log(UH(1:end-1)) - log(UH(2:end)));   % all row vectors
val = mean(Z1);

end


% -------------------------------------------------------------------------
%  biasTrimHillGen  –  Bias-corrected generalised Trim-Hill statistic.
% -------------------------------------------------------------------------
function val = biasTrimHillGen(X, k0, k)

if k0 > 0
    val = trimHillGen(X(k0 + 1 : end), 0, k - k0);
else
    val = trimHillGen(X, 0, k);
end

end


% -------------------------------------------------------------------------
%  bhattTcompute  –  Sequence of T-statistics over k0 = 0 … k-1.
%  (Named bhattTcompute to avoid any name clash with other local fns.)
% -------------------------------------------------------------------------
function Tk0k = bhattTcompute(X, k)

E    = arrayfun(@(k0) trimHill(X, k0, k), 0:(k - 1));
cnt  = 1:(k - 1);
Tk0k = ((k - cnt) ./ (k - cnt + 1)) .* (E(cnt + 1) ./ E(cnt));

end


% -------------------------------------------------------------------------
%  bhattOutlierDetect  –  Number of upper outliers for given (k, xi_hat).
% -------------------------------------------------------------------------
function k0hat = bhattOutlierDetect(X, k, k0max, xi_hat, a, level)

if nargin < 5, a     = 1.2;  end
if nargin < 6, level = 0.05; end

xi_m = min(0, xi_hat);
Tk0k = bhattTcompute(X, k);
K0   = 0:(k - 2);

if xi_m == 0
    adj = k * (1 - Tk0k(K0 + 1));
else
    v   = (k ./ (K0 + 1)).^(1 - xi_m) .* ...
        (1 - Tk0k(K0 + 1)) .* (xi_m / (1 - xi_m));
    adj = ((K0 + 1) / xi_m) .* log(1 + max(v, -0.9999));
end

U        = expcdf(adj, 1);
C        = 2 * abs(U - 0.5);
C        = C(end:-1:1);
w0       = a .^ (1:(k - 1));
w        = abs(log(1 - level)) * w0 / sum(w0);
feasible = intersect((k - 1):-1:(k - k0max), find(abs(log(C)) ./ w < 1));

if isempty(feasible)
    k0hat = 0;
else
    k0hat = max(k - feasible);
end

end


% -------------------------------------------------------------------------
%  bhattOutlierPooled  –  Pooled Shrijita procedure: aggregate k0.hat over
%  a grid of (alpha, beta) pairs and return the modal estimate.
% -------------------------------------------------------------------------
function K0 = bhattOutlierPooled(Ys, beta_max)

Z   = sort(Ys(:), 'descend');   % column vector required by trimHill indexing
nZ  = numel(Z);
S1  = 0.05 : 0.01 : 0.60;
S2  = 0    : 0.01 : beta_max;
s1  = numel(S1);
s2  = numel(S2);
Out = zeros(s1, s2);

gamma_max = 0.1;

for ii = 1:s1
    for jj = 1:s2
        alpha = S1(ii);
        beta  = S2(jj);
        k     = ceil(alpha * nZ);
        k0    = floor(beta  * k);
        if k <= k0 + 1 || k > nZ - 1
            continue;
        end
        xi_hat       = double(trimHillGen(Z, k0, k) < 0) * ...
            biasTrimHillGen(Z, k0, k);
        Out(ii, jj)  = bhattOutlierDetect(Z, k, floor(gamma_max * k), xi_hat);
    end
end

K0 = mode(Out(:));

end


% -------------------------------------------------------------------------
%  computeBruffaerts  –  g-and-h outlier detection (Bruffaerts et al. 2014)
% -------------------------------------------------------------------------
function [lower_fence, upper_fence] = computeBruffaerts(Y)

alpha   = 0.001;   % tail probability threshold
p       = 0.01;    % percentage for Tukey g-h estimate
N_sim   = 1000000; % Monte Carlo sample size for quantile estimation

med = median(Y);
q1  = quantile(Y, 0.25);
q3  = quantile(Y, 0.75);
iqr = max(q3 - q1, eps('double'));

% Step 1 – standardise, rank and probit-transform
epsilon = 0.1;
X_star  = (Y - med) / iqr;
R_clean = X_star - min(X_star) + epsilon;
span    = min(R_clean) + max(R_clean);
R_tilde = R_clean / span;
W_clean = norminv(R_tilde);

% Step 2 – scale W to pseudo-standard form
q25W    = quantile(W_clean, 0.25);
q75W    = quantile(W_clean, 0.75);
iqrW    = max(q75W - q25W, eps('double'));
medW    = median(W_clean);
W_star  = (W_clean - medW) / (iqrW / 1.3426);

% Step 3 – estimate g and h (Tukey's g-and-h parameterisation)
zp         = norminv(p);
qp_Ws      = quantile(W_star, p);
q1mp_Ws    = quantile(W_star, 1 - p);
g_num      = -qp_Ws / q1mp_Ws;
if g_num <= 0
    g_num = eps('double');
end
g  = (1 / zp) * log(g_num);
h  = (2 * log(-g * ((qp_Ws * q1mp_Ws) / (q1mp_Ws + qp_Ws)))) / (zp^2);
h  = max(h, 0);   % h must be non-negative for heavy tails

% Step 4 – Monte Carlo quantiles of the g-and-h distribution
rng(123456, 'twister');
Z_norm = randn(N_sim, 1);
if abs(g) < 1e-6
    T_gh = Z_norm .* exp(h * Z_norm.^2 / 2);   % h-distribution limit
else
    T_gh = (1 / g) * (exp(g * Z_norm) - 1) .* exp(h * Z_norm.^2 / 2);
end
xi_star_l = quantile(T_gh, alpha / 2);
xi_star_u = quantile(T_gh, 1 - alpha / 2);

% Step 5 – back-transform to original scale
lower_fence = med + ((normcdf(medW + (iqrW * xi_star_l / 1.3426)) * span) ...
    + min(X_star) - epsilon) * iqr;
upper_fence = med + ((normcdf(medW + (iqrW * xi_star_u / 1.3426)) * span) ...
    + min(X_star) - epsilon) * iqr;

end
%FScategory:UTISTAT
