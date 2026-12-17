function [outFORE] = forecastTS(outEST,varargin)
%forecastTS produces forecast for a time series fitted with LTSts
%
%<a href="matlab: docsearchFS('forecastTS')">Link to the help function</a>
%
% forecastTS produces forecasts with confidence bands for a time series
% with trend (up to third order), seasonality (constant or of varying
% amplitude) with a different number of harmonics, level shift and
% explanatory variables.
%
%  Required input arguments:
%
%  outEST :     A structure containing the output of routine LTSts.
%               Structure.
%               Structure containing the following fields.
%          outEST.B =   Matrix containing estimated beta coefficients,
%                       (including the intercept when options.intercept=true)
%                       standard errors, t-stat and p-values
%                       The content of matrix B is as follows:
%                       1st col = beta coefficients
%                        The order of the beta coefficients is as follows:
%                        1) trend elements (if present). If the trend is
%                        of order two there are r+1 coefficients if the
%                        intercept is present otherwise there are just r
%                        components;
%                        2) linear part of seasonal component 2, 4, 6, ...,
%                        s-2, s-1 coefficients (if present);
%                        3) coefficients associated with the matrix of
%                        explanatory variables and/or autoregressive part
%                        which have a potential effect on the time series
%                        under study (X);
%                        4) non linear part of seasonal component, that is
%                        varying amplitude. If varying amplitude is of order
%                        k there are k coefficients (if present);
%                        5) level shift component (if present). In this case
%                        there are two coefficients, the second (which is
%                        also the last element of vector beta) is an integer
%                        which specifies the time in which level shift takes
%                        place and the first (which is also the penultimate
%                        element of vector beta) is a real number which
%                        identifies the magnitude of the upward (downward)
%                        level shift;
%                       2nd col = standard errors;
%                       3rd col = t-statistics;
%                       4th col = p values.
%          outEST.posLS = scalar associated with best tentative level shift
%                       position. If this field does not exist, forecasts
%                       are done assuming no level shift.
%         outEST.invXX = $cov(\beta)/\hat \sigma^2$. p-by-p, square matrix.
%                       If the model is linear out.invXX  is equal to
%                       $(X'X)^{-1}$, else out.invXX is equal to $(A'A)^{-1}$
%                       where $A$ is the matrix of partial derivatives. More
%                       precisely:
%                       \[
%                       a_{i,j}=\frac{\partial \eta_i(x_i, \hat \beta)}{\partial \hat \beta_j}
%                       \]
%                       where
%                       \begin{eqnarray}
%                       y_i & = & \eta(x_i,\beta)+ \epsilon_i  \\
%                           & = & \eta_i +\epsilon_i \\
%                           & = & \eta(x_i,\hat \beta)+ e_i  \\
%                           & = & \hat \eta_i + e_i
%                       \end{eqnarray}
%         outEST.yhat = vector of n fitted values after final (NLS=non
%                       linear least squares) step:
%                       $ (\hat \eta_1, \hat \eta_2, \ldots, \hat \eta_T)'$
%        outEST.scale = Final scale estimate of the residuals
%                     \[
%                     \hat \sigma = cor \times \sum_{i \in S_m} [y_i- \eta(x_i,\hat \beta)]^2/(m-p)
%                     \]
%                     where $S_m$ is a set of cardinality $m$ which
%                     contains the units not declared as outliers and $p$
%                     is the total number of estimated parameters and cor
%                     is a correction factor to make the estimator
%                     consistent.
%                     REMARK: structure outEST can be conveniently created
%                     by function LTSts.
%                 Data Types - struct
%
%
%  Optional input arguments:
%
%      model :  model type. Structure. A structure which specifies the model
%               used to simulate the time series. The structure contains
%               the following fields:
%               model.trend = scalar (order of the trend component).
%                       trend = 1 implies linear trend with intercept,
%                       trend = 2 implies quadratic trend, etc.
%                       Alternatively, trend='HP' uses the fitted HP trend
%                       in outEST and extends its last slope linearly.
%               model.lambdaHP = positive scalar or empty. For an HP trend,
%                       the fitted lambda in outEST.hp is used when empty.
%                       If this field is empty the simulated time series
%                       will not contain a trend. The default value
%                       of model.trend is 1.
%               model.s = scalar greater than zero which specifies the
%                       length of the seasonal period. For monthly
%                       data (default) s=12, for quarterly data s=4, ...
%                       The default value of model.s is 12 (that is monthly
%                       data are assumed)
%               model.seasonal = scalar (integer specifying number of
%                        frequencies, i.e. harmonics, in the seasonal
%                        component. Possible values for seasonal are
%                        $1, 2, ..., [s/2]$, where $[s/2]=floor(s/2)$.
%                        For example:
%                        if seasonal = 1 (default) we have:
%                        $\beta_1 \cos( 2 \pi t/s) + \beta_2 sin ( 2 \pi t/s)$;
%                        if seasonal = 2 we have:
%                        $\beta_1 \cos( 2 \pi t/s) + \beta_2 \sin ( 2 \pi t/s)
%                        + \beta_3 \cos(4 \pi t/s) + \beta_4 \sin (4 \pi t/s)$.
%                        Note that when $s$ is even the sine term disappears
%                        for $j=s/2$ and so the maximum number of
%                        trigonometric parameters is $s-1$.
%                        If seasonal is a number greater than 100 then it
%                        is possible to specify how the seasonal component
%                        grows over time.
%                        For example, seasonal = 101 implies a seasonal
%                        component which just uses one frequency
%                        which grows linearly over time as follows:
%                        $(1+\beta_3 t)\times ( \beta_1 cos( 2 \pi t/s) +
%                        \beta_2 \sin ( 2 \pi t/s))$.
%                        For example, seasonal = 201 implies a seasonal
%                        component which just uses one frequency
%                        which grows in a quadratic way over time as
%                        follows:
%                        $(1+\beta_3 t + \beta_4  t^2)\times( \beta_1 \cos(
%                        2 \pi t/s) + \beta_2 \sin ( 2 \pi t/s))$.
%                       If this field is an empty double (default) the
%                       simulated time series will not contain a seasonal
%                       component.
%               model.seasonalType and model.seasonalTimeOrder are the
%                       legacy seasonal aliases. model.seasonality is the
%                       nested seasonal structure also used by LTSts; when
%                       nonempty, its supplied fields take precedence over
%                       the aliases. The specification is resolved by
%                       aux.resolveLTStsSeasonality. Dummy polynomial and
%                       penalized profiles use the same seasonal contrasts
%                       and basis as LTSts. For penalized evolution, future
%                       annual profiles continue in the null space of the
%                       difference penalty: order 1 holds the last profile,
%                       and order 2 extrapolates linearly from the last two.
%               model.X  = explanatory variables. Matrix of size
%                       (length(y)+nfore)-by-nexpl.
%                       If model.X is a matrix of size (length(y)+nfore)-by-nexpl, it
%                       contains the values of nexpl extra covariates which
%                       affect y for periods 1:(length(y)+nfore) where
%                       nfore is the requested number of forecasts. If this
%                       field is an empty double (default) there is no
%                       effect of explanatory variables.
%               model.ARp = vector with non negative integer numbers
%                       specifying the autoregressive
%                       components. For example:
%                        model.ARp=[1 2] means a AR(2) process;
%                        model.ARp=2 means just the lag 2 component;
%                        model.ARp=[1 2 5 8] means AR(2) + lag 5 + lag 8;
%                        model.ARp=0 (default) means no autoregressive component.
%               model.ARtentout = matrix of size r-by-2 containing the list
%                       of the units declared as outliers (first column)
%                       and corresponding fitted values (second column) or
%                       empty scalar. If model.ARtentout is not empty, when
%                       the autoregressive component is present, the y
%                       values which are used to compute the autoregressive
%                       component are replaced by model.tentout(:,2) for
%                       the units contained in model.tentout(:,1)
%                 Example - 'model', model
%                 Data Types - struct
%
%       nfore  : number of forecasts. Scalar.
%               Positive integer which defines the number of forecasts. The
%               default value of nfore is 24.
%               Example - 'nfore',12
%               Data Types - double
%
%   validation : terminal holdout length. Nonnegative integer scalar.
%               When validation=x>0, the last x observations of outEST.y
%               are held out. LTSts is refitted using only the preceding
%               observations, and forecastTS predicts the held-out period.
%               In this mode, x sets the forecast horizon; nfore is ignored.
%               The model structure must be supplied explicitly. If model.X
%               is nonempty, it must contain the covariates through the end
%               of the held-out period. These covariates are treated as
%               known at the forecast origin, so the evaluation is
%               conditional on their supplied values.
%               Example - 'validation',12
%               Data Types - double
%
%   fitOptions : LTSts options used for the refit. Scalar structure whose
%               fields and values are passed to LTSts, except model and
%               plots. The model is supplied by the model option and plots
%               are disabled during the refit. If empty, LTSts defaults are
%               used.
%               Example - 'fitOptions',struct('nsamp',200,'bdp',0.25)
%               Data Types - struct
%
%      conflev : confidence level for the confidence bands. Scalar.
%                A number between 0 and 1 which defines the confidence
%                level which is used to produce the bands. The default
%                value of conflev is 0.99.
%               Example - 'conflev',0.999
%               Data Types - double
%
%   Prediction : Type of interval. Character vector or string.
%                'curve' (default) gives confidence bounds for the fitted
%                response curve. 'observation' gives prediction bounds
%                for individual responses and includes future innovation
%                variability, propagated through the autoregressive model
%                when present. In sample, observation bounds are
%                one-step conditional bounds given the observed lagged
%                responses. See the MathWorks <a href="https://www.mathworks.com/help/releases/R2026b/stats/linearmodel.predict.html#namevaluepairarguments">predict documentation</a>
%                for the same distinction in linear regression. The
%                interval calculations here are specific to the robust
%                time-series model used by LTSts.
%                Example - 'Prediction','observation'
%                Data Types - char or string
%
%   bandPeriod : Period over which intervals are returned and plotted.
%                'forecast' (default) returns bands only for forecasts.
%                'fittedAndForecast' also returns bands for fitted values.
%                When both periods are shown, the fitted-period band is
%                shaded blue-gray and the forecast band a light warm color.
%                For an HP trend, fitted-period bands condition on the
%                estimated HP trend profile; uncertainty in that
%                in-sample profile is not included.
%                Example - 'bandPeriod','fittedAndForecast'
%                Data Types - char or string
%
%   bandStyle : Confidence-band display style. Character vector or string.
%               'shaded' (default) displays the selected interval as a
%               light shaded region with boundary lines. 'lines' displays
%               only the lower and upper limits. This option affects
%               forecast and holdout-validation plots; it does not change
%               the limits returned in outFORE.confband.
%               Example - 'bandStyle','lines'
%               Data Types - char or string
%
%       plots : Plots on the screen. Scalar.
%               If plots == 1 a plot with the real time series with fitted
%               values and forecasts (with confidence bands) will appear on
%               the screen. This plot is tagged forecastTS.
%               The default value of plot is 0, that is no plot is shown on
%               the screen.
%               If plots == 2 an additional plot which shows the
%               contribution of the different underlying components to
%               fitted and forecasts will also appear on the screen. This
%               plot is tagged decompTS. Forecast plots retain a small
%               automatic right margin when the forecast horizon is short
%               relative to the fitted sample.
%               show the contribution given to outFORE.signal by
%               outFORE.trend, outFORE.seasonal, outFORE.lshift,
%               outFORE.Xexpl and outFORE.XAR. In all the underlying
%               components (except trend) we impose the sum to zero
%               constraint in the period 1:Tround where
%               Tround=length(y)-mod(length(y),s);
%               When outEST contains RowTimes from a timetable, both plots
%               use those times and the corresponding forecast times.
%               When validation>0, plots==1 shows the holdout observations
%               with the refitted forecasts and confidence limits; plots==2
%               also shows the fitted component decomposition.
%               The forecast and validation legends are clickable and
%               include the confidence or prediction bands that are shown.
%                 Example - 'plots',1
%                 Data Types - double
%
%     titl     : Title. String. A label for the title (default: 'Double wedge
%                plot').
%                Example - 'titl','Plot with two wedges'
%                Data Types - char
%
%
%   StartDate : The time of the first observation.
%               Numeric vector of length 2. Vector with two integers, which
%               specify a natural time unit and a (1-based) number of
%               samples into the time unit. For example, if model.s=12
%               (that is the data are monthly) and the first observation
%               starts in March 2016, then StartDate=[2016,3]; Similarly,
%               if model.s=4 (that is the data are quarterly) and the first
%               observation starts in the second quarter or year 2014, then
%               StartDate=[2014,2]. The second element identifies the first
%               sample period and must be between 1 and model.s. For weekly
%               data with model.s=52, week 1 is anchored at January 1. The
%               information in option StartDate is also used for other
%               frequencies, with samples evenly spaced over a mean year.
%               These dates are used only when outEST does not contain
%               timetable RowTimes.
%               Timetable RowTimes take precedence over this option.
%                 Example - 'StartDate',[2016,3]
%                 Data Types - double
%
%
% FileNameOutput : save simulated time series to txt file. Character.
%               If FileNameOutput is empty (default) nothing is saved on
%               the disk, else FileNameOutput will contain the path where
%               to save the file on the disk.
%               Example - 'FileNameOutput',['C:' filesep 'myoutput' fielsep 'savesimdata.txt']
%               Data Types - Character
%
%  dispresults : Display results of final fit. Boolean. If dispresults is
%               true, labels of coefficients, estimated coefficients,
%               standard errors, tstat and p-values are shown on the
%               screen in a fully formatted way. The default value of
%               dispresults is false.
%               Example - 'dispresults',true
%               Data Types - logical
%
%  Output:
%
%     outFORE:   structure which contains the following fields:
%
%                outFORE.signal = vector containing predictive values in
%                   sample and out of sample. Its length is length(y)+nfore
%                   in ordinary forecasting and length(outEST.y) when
%                   validation>0.
%                   Predictive values = TR+SE+XAR+Xexpl+LS.
%                   Note that  outFORE.signal =outFORE.trend+outFORE.seasonal
%                   +outFORE.lshift+outFORE.Xexpl+outFORE.XAR. The single
%                   components which make up the overall estimated values
%                   are given below.
%                outFORE.trend = vector with the same length as signal, containing
%                   estimated trend (TR) in sample and out of sample.
%                   For model.trend='HP', the fitted HP profile is extended
%                   using its final slope.
%                   If this component is not present, it is equal to 0.
%                outFORE.seasonal = vector with the same length as signal, containing
%                   estimated seasonal component (SE) in sample and out of sample.
%                   If this component is not present, it is equal to 0.
%                outFORE.lshift = vector with the same length as signal, containing
%                   level shift (LS) in sample and out of sample.
%                   If this component is not present, it is equal to 0.
%                outFORE.Xexpl = vector with the same length as signal
%                   containing the effect of the explanatory variables (Xexpl).
%                   If this component is not present, it is equal to 0.
%                outFORE.XAR = vector with the same length as signal
%                   containing the effect of the explanatory variables (Xexpl).
%                   If this component is not present, it is equal to 0.
%                outFORE.confband = matrix with two columns and one row per
%                   value in outFORE.signal. It contains the selected
%                   confidence or prediction bounds. The interval type is
%                   specified by Prediction, and its temporal coverage by
%                   bandPeriod. Rows outside the selected period are NaN.
%                outFORE.validation = structure returned when validation>0.
%                   It contains the held-out actual values, forecasts,
%                   forecast errors (actual minus forecast), confidence
%                   limits, dates, indices, and summary measures RMSE, MAE,
%                   mean error, interval coverage and mean interval width.
%                   The ordinary forecast fields then describe the fit to
%                   the training prefix followed by forecasts over the
%                   held-out observations.
%                outFORE.hp = HP forecast metadata, including lambda and
%                   the method used to extend the fitted trend. Present
%                   only when model.trend='HP'.
%               outFORE.datesnumeric = vector with one value per point in
%                   outFORE.signal
%                   containing serial dates for datetime inputs, elapsed
%                   seconds for duration RowTimes, or time indexes when
%                   calendar times are unavailable.
%               outFORE.dates = vector with one value per point in
%                   outFORE.signal
%                   containing the timetable RowTimes, including the
%                   extrapolated forecast times, when outEST was fitted to
%                   a timetable. Otherwise it contains the dates implied by
%                   StartDate or the numeric time indexes.
%               outFORE.X= data matrix X containing trend, seasonal, expl and
%                       lshift, if the model is linear or linearized
%                       version of $\eta(x_i, \beta)$ if the model is non
%                       linear containing in the columns partial
%                       derivatives evaluated in correspondence of
%                       outEST.B(:,1) with respect to each parameter. In other
%                       words, the $i,j$-th element of outFORE.X is
%                       \[
%                       \frac{\partial \eta_i(x_i, \hat \beta)}{\partial \hat \beta_j}
%                       \]
%                       $j=1, 2, \ldots, p$, $i=1, 2, \ldots, T$.
%                       The number of rows in this matrix equals the length
%                       of outFORE.signal.
%                       The field is present only if option
%                       yxsave is set to 1.
%
%
% See also LTSts, wedgeplot, simulateTS, LTStsVarSel
%
% References:
%
% Rousseeuw, P.J., Perrotta D., Riani M. and Hubert, M. (2018), Robust
% Monitoring of Many Time Series with Application to Fraud Detection,
% "Econometrics and Statistics". [RPRH]
%
%
% Required Toolboxes: Optimization Toolbox, Statistics and Machine Learning Toolbox
%
% Copyright 2008-2025.
% Written by Marco Riani, Domenico Perrotta, Peter Rousseeuw and Mia Hubert
%
%
%<a href="matlab: docsearchFS('forecastTS')">Link to the help function</a>
%
%$LastChangedDate:: 2018-02-19 17:38:15 #$: Date of the last commit

% Examples:

%{
    %% Linear time varying seasonal component.
    close all
    rng('default')
    rng(1)
    model=struct;
    model.trend=1;
    model.seasonal=103;
    modelSIM=model;
    modelSIM.trendb=[0 0];
    modelSIM.seasonalb=40*[0.1 -0.5 0.2 -0.3 0.3 -0.1 0.222];
    modelSIM.signal2noiseratio=20;
    T=100;
    % Simulate
    outSIM=simulateTS(T,'model',modelSIM,'plots',1);
    ySIM=outSIM.y;
    % Estimate
    outEST=LTSts(ySIM,'model',model,'plots',1);
    % Forecast
    outFORE=forecastTS(outEST,'model',model,'plots',1);
%}

%{
    %% Quadratic trend and constant seasonal.
    close all
    rng(1)
    model=struct;
    model.trend=2;
    model.seasonal=3;
    modelSIM=model;
    modelSIM.trendb=[100 10 -0.05];
    modelSIM.seasonalb=400*[0.1 -0.5 0.2 -0.3 0.3 -0.1];
    modelSIM.signal2noiseratio=1;
    T=100;
    % Simulate
    outSIM=simulateTS(T,'model',modelSIM,'plots',1);
    ySIM=outSIM.y;
    % Estimate
    outEST=LTSts(ySIM,'model',model,'plots',1);
    % Forecast
    outFORE=forecastTS(outEST,'model',model,'plots',1);
%}

%{
    %% Simulated time series with quadratic trend, fixed seasonal and level shift.
    % A time series of 100 observations is simulated from a model which
    % contains a quadratic trend, a seasonal component with two harmonics
    % no explanatory variables and a level shift in position 30 with size
    % 5000 and a signal to noise ratio equal to 20
    close all
    rng(1)
    model=struct;
    model.trend=2;
    model.seasonal=2;
    model.lshift=30;
    modelSIM=model;

    modelSIM.trendb=[5,10,-3];
    modelSIM.seasonalb=100*[2 4 0.1 8];
    modelSIM.signal2noiseratio=20;
    modelSIM.lshiftb=10000;

    T=100;
    % Simulate
    outSIM=simulateTS(T,'model',modelSIM,'plots',1);
    ySIM=outSIM.y;
    % Estimate
    %  model.lshift=5:T-5 implies that LS is investigated from position 
    % $5, 6, 7, ..., T-5$,
    model.lshift=5:T-5;
    outEST=LTSts(ySIM,'model',model,'plots',1,'msg',0);
    % Forecast
    outFORE=forecastTS(outEST,'model',model,'plots',1);
%}

%{
    %% Contaminated airline data (1).
    % Load the data.
    %   1949 1950 1951 1952 1953 1954 1955 1956 1957 1958 1959 1960
    y = [112  115  145  171  196  204  242  284  315  340  360  417   % Jan
        118  126  150  180  196  188  233  277  301  318  342  391    % Feb
        132  141  178  193  236  235  267  317  356  362  406  419    % Mar
        129  135  163  181  235  227  269  313  348  348  396  461    % Apr
        121  125  172  183  229  234  270  318  355  363  420  472    % May
        135  149  178  218  243  264  315  374  422  435  472  535    % Jun
        148  170  199  230  264  302  364  413  465  491  548  622    % Jul
        148  170  199  242  272  293  347  405  467  505  559  606    % Aug
        136  158  184  209  237  259  312  355  404  404  463  508    % Sep
        119  133  162  191  211  229  274  306  347  359  407  461    % Oct
        104  114  146  172  180  203  237  271  305  310  362  390    % Nov
        118  140  166  194  201  229  278  306  336  337  405  432 ]; % Dec
    y=y(:);
    % Contaminate the first 20 observations
    y(1:20)=y(1:20)+200;
    close all
    % Model with linear trend, three harmonics for seasonal component and
    % varying amplitude using a linear trend. Search for a level shift
    model=struct;
    model.trend=1;              % linear trend
    model.s=12;                 % monthly time series
    model.seasonal=103;         % three harmonics with linear time varying seasonality
    model.lshift=10:140;            % search for level shift
    out=LTSts(y,'model',model,'plots',1,'dispresults',true,'msg',0);

    % 3 years forecasts
    nfore=36;
    StartDate=[1949 1];
    conflev=0.999; % Wide confidence level for the forecast
    outFORE=forecastTS(out,'model',model,'nfore',nfore,'StartDate',StartDate,'conflev',conflev);
%}

%{
    %% Contaminated airline data (2).
    close all
    % In this example we estimate a model without the seasonal component
    %   1949 1950 1951 1952 1953 1954 1955 1956 1957 1958 1959 1960
    y = [112  115  145  171  196  204  242  284  315  340  360  417   % Jan
        118  126  150  180  196  188  233  277  301  318  342  391    % Feb
        132  141  178  193  236  235  267  317  356  362  406  419    % Mar
        129  135  163  181  235  227  269  313  348  348  396  461    % Apr
        121  125  172  183  229  234  270  318  355  363  420  472    % May
        135  149  178  218  243  264  315  374  422  435  472  535    % Jun
        148  170  199  230  264  302  364  413  465  491  548  622    % Jul
        148  170  199  242  272  293  347  405  467  505  559  606    % Aug
        136  158  184  209  237  259  312  355  404  404  463  508    % Sep
        119  133  162  191  211  229  274  306  347  359  407  461    % Oct
        104  114  146  172  180  203  237  271  305  310  362  390    % Nov
        118  140  166  194  201  229  278  306  336  337  405  432 ]; % Dec
    y=y(:);
    % Contaminate the first 20 observations
    y(1:20)=y(1:20)+200;

    % Model with linear trend and no seasonal component. Search for a level shift
    model=struct;
    model.trend=1;              % linear trend
    model.s=12;                 % monthly time series
    model.seasonal=0;          % no seasonal component
    model.lshift=10:(length(y)-10);            % search for level shift
    out=LTSts(y,'model',model,'plots',1,'dispresults',true,'msg',0);

    % 3 years forecasts
    nfore=36;
    StartDate=[1949 1];
    conflev=0.999; % Wide confidence level for the forecast
    outFORE=forecastTS(out,'model',model,'nfore',nfore,'StartDate',StartDate,'conflev',conflev);
%}

%{
    % Example with simulated data.
    % Simulate data with linear trend, time varying seasonal component, and
    % level shift
    rng(1)
    model=struct;
    model.trend=1;
    model.trendb=[1 1];
    model.seasonal=103;
    model.seasonalb=40*[0.5 -0.5 0.3 -0.3 0.1 -0.1 0.222];
    model.lshift=40;
    model.lshiftb=13000;
    model.signal2noiseratio=20;
    T=150;
    FileNameOutput=[pwd filesep 'ysimout.txt'];
    outSIM=simulateTS(T,'model',model,'FileNameOutput',FileNameOutput,...
        'plots',true,'samescale',true);
    y=outSIM.y;
    % Data contamination
    y(131:140)=y(131:140)-29000;

    % Estimation
    modelEST=struct;
    modelEST.trend=1;
    modelEST.seasonal=103;
    modelEST.lshift=30:(length(y)-30);    
    outEST=LTSts(y,'model',modelEST,'dispresults',true,'plots',0);

    % Forecasting
    % nfore= number of forecasts;
    nfore=36;
    % Forecasts with a 99.9 per cent confidence level
    OUTfore=forecastTS(outEST,'model',modelEST,'nfore',nfore,'conflev',0.999);
%}

%{
    % Example of forecasting in a model with explanatory variables.
    % Simulated data with linear trend, varying seasonal and 1
    % explanatory variable.
    rng(1000)
    model=struct;
    model.trend=1;
    model.trendb=[5,1000];
    model.seasonal=102;
    model.seasonalb=100*[2 4 0.1 8 0.001];
    model.signal2noiseratio=10;
    T=120;
    Xall=1e+2*randn(T,1);
    model.X=Xall;
    model.Xb=100;
    out=simulateTS(T,'model',model,'plots',1);
    % Fit a model using just the first 100 obs
    yall=out.y;
    Tred=100;
    y=yall(1:Tred);
    X=Xall(1:Tred,:);
    model=struct;
    model.trend=1;
    model.seasonal=102;
    % Potential level shift position is investigated in positions:
    % t=11, t=11, ..., t=T-11.
    model.lshift=-1;
    model.X=X;
    out=LTSts(y,'model',model,'plots',1,'dispresults',true);
    % Note that in this case all the 120 values of Xall are supplied and
    % the number of forecasts is 20
    model.X=Xall;
    forecastTS(out,'model',model,'nfore',20)
%}

%{
    %% Forecast with autoregressive components and expl var.
    % Simulated data with linear trend, varying seasonal and AR(2)
    rng(1000)
    model=struct;
    model.trend=1;
    model.trendb=[5,1000];
    model.seasonal=102;
    model.seasonalb=100*[2 4 0.1 8 0.001];
    model.signal2noiseratio=10;
    model.ARp=[1 2];
    model.ARb=[0.2 0.7];
    model.ARIMAX=true;
    T=100;
    out=simulateTS(T,'model',model,'plots',1);
    % Fit a model imposing linear trend, seasonal component and AR(2)
    y=out.y;
    nfore=20;
    Xall=1e+2*randn(T+nfore,1);
    X=Xall(1:T,:);
    model=struct;
    model.trend=1;
    model.seasonal=102;
    % No level shift
    model.lshift=0;
    % Add a non important expl. variable
    model.X=X;
    model.ARp=[1 2];
    out=LTSts(y,'model',model,'plots',1,'dispresults',true);
    % Note that in this case all the 120 values of Xall are supplied and
    % the number of forecasts is 20
    model.X=Xall;
    forecastTS(out,'model',model,'nfore',20)
%}

%{
    % Check accuracy of forecasts.
    % AR(2) model with fixed seasonal
    rng(1000)
    model=struct;
    model.trend=1;
    model.trendb=[5,0.01];
    model.seasonal=2;
    model.seasonalb=0.1*[2 4 0.1 2];
    model.signal2noiseratio=10;
    model.ARp=[1 2];
    model.ARb=[0.2 0.3];
    model.ARIMAX=true;
    T=150;
    out=simulateTS(T,'model',model,'plots',1);
    yall=out.y;
    % Fit a model imposing linear trend, seasonal component and AR(2)
    y=out.y(1:100);
    nfore=50;
    model=struct;
    model.trend=1;
    model.seasonal=2;
    % No level shift
    model.lshift=0;
    model.ARp=[1 2];
    out=LTSts(y,'model',model,'plots',1,'dispresults',true);
    % Note that in this case all the 120 values of Xall are supplied and
    % the number of forecasts is 20
    forecastTS(out,'model',model,'nfore',50,'conflev',0.75)
    hold('on')
    plot(1:length(yall),yall)
%}

%{
    % Another Example of both explanatory variables and AR component.
    % AR(2) model with fixed seasonal
    rng(1000)
    model=struct;
    model.trend=1;
    model.trendb=[5,0.01];
    model.seasonal=2;
    model.seasonalb=0.1*[2 4 0.1 2];
    model.signal2noiseratio=10;
    model.ARp=[1 2];
    model.ARb=[0.2 0.3];
    model.ARIMAX=true;
    T=150;
    out=simulateTS(T,'model',model,'plots',1);
    yall=out.y;
    X=randn(T,3);
    % Fit a model imposing linear trend, seasonal component and AR(2)
    Treduced=100;
    y=out.y(1:Treduced);
    nfore=50;
    model=struct;
    model.trend=1;
    model.seasonal=2;
    % No level shift
    model.lshift=0;
    model.ARp=[1 2];
    model.X=X(1:Treduced,:);
    out=LTSts(y,'model',model,'plots',1,'dispresults',true);
    % Now forecasts
    % Note that the full set of rows of  X is supplied
    model.X=X;
    forecastTS(out,'model',model,'nfore',50,'conflev',0.75)
    hold('on')
    plot(1:length(yall),yall)
%}

%{
    %% Forecast with penalized seasonal profiles and display the values.
    % The fitted seasonal profile is allowed to evolve smoothly from year to
    % year. The table displays the 12 forecasts and their confidence limits.
    rng(1)
    T=120;
    s=12;
    nYears=T/s;
    modelSIM=struct;
    modelSIM.trend=1;
    modelSIM.trendb=[5 0.2];
    modelSIM.s=s;
    modelSIM.seasonal=1;
    modelSIM.seasonality=struct('type','harmonic','harmonics',1, ...
        'evolution','penalized','lambda',10,'differenceOrder',2);
    modelSIM.seasonalb=[8+linspace(-2,2,nYears)' ...
        -4+linspace(1,-1,nYears)'];
    modelSIM.signal2noiseratio=20;
    outSIM=simulateTS(T,'model',modelSIM,'plots',0);

    modelFIT=struct;
    modelFIT.trend=1;
    modelFIT.s=s;
    modelFIT.seasonal=1;
    modelFIT.seasonality=modelSIM.seasonality;
    modelFIT.lshift=0;
    modelFIT.X=[];
    outEST=LTSts(outSIM.y,'model',modelFIT,'nsamp',200, ...
        'plots',0,'msg',0);

    nfore=12;
    outFORE=forecastTS(outEST,'model',modelFIT,'nfore',nfore, ...
        'plots',1);
    forecastRows=(length(outSIM.y)+1):length(outFORE.signal);
    forecastValues=outFORE.signal(forecastRows);
    forecastLimits=outFORE.confband(forecastRows,:);
    forecastTable=table((1:nfore)',forecastValues, ...
        forecastLimits(:,1),forecastLimits(:,2), ...
        'VariableNames',{'Horizon','Forecast','LowerLimit','UpperLimit'});
    disp(forecastTable)
%}

%{
    %% Forecast a fitted HP trend and display values and confidence limits.
    rng(1)
    T=120;
    s=12;
    t=(1:T)';
    modelSIM=struct;
    modelSIM.trend='HP';
    modelSIM.lambdaHP=1600;
    modelSIM.trendb=4+0.18*t+0.012*t.^2+3*sin(2*pi*t/T);
    modelSIM.s=s;
    modelSIM.seasonal=1;
    modelSIM.seasonality=struct('type','harmonic','harmonics',1, ...
        'evolution','penalized','lambda',10,'differenceOrder',2);
    modelSIM.seasonalb=[8 -4; 7 -3; 6 -2; 5 -1; 4 0; 3 1; ...
        2 2; 3 1; 4 0; 5 -1];
    modelSIM.signal2noiseratio=20;
    outSIM=simulateTS(T,'model',modelSIM,'plots',0);

    modelFIT=struct;
    modelFIT.trend='HP';
    modelFIT.s=s;
    modelFIT.seasonal=1;
    modelFIT.seasonality=modelSIM.seasonality;
    modelFIT.lshift=0;
    modelFIT.X=[];
    outEST=LTSts(outSIM.y,'model',modelFIT,'nsamp',200, ...
        'plots',0,'msg',0);
    nfore=12;
    outFORE=forecastTS(outEST,'model',modelFIT,'nfore',nfore, ...
        'plots',1);
    forecastRows=(T+1):(T+nfore);
    forecastTable=table((1:nfore)',outFORE.signal(forecastRows), ...
        outFORE.confband(forecastRows,1),outFORE.confband(forecastRows,2), ...
        'VariableNames',{'Horizon','Forecast','LowerLimit','UpperLimit'});
    disp(forecastTable)
%}

%% Terminal holdout validation
% Refit LTSts on the first 108 observations and forecast the final 12.
% The validation structure reports forecast errors and summary measures.
%{
    rng(1701,'twister')
    T=120;
    t=(1:T)';
    y=5+0.08*t+8*sin(2*pi*t/12)+10*randn(T,1);

    modelFIT=struct('trend','HP','s',12,'seasonal',1, ...
        'X',[],'lshift',0);
    outFIT=LTSts(y,'model',modelFIT,'nsamp',200, ...
        'plots','components','msg',0);

    outVALID=forecastTS(outFIT,'model',modelFIT,'validation',12, ...
        'fitOptions',struct('nsamp',200,'msg',0), ...
        'conflev',0.95,'plots',1);
    disp(outVALID.validation.metrics)
%}

%% Terminal holdout validation with a timetable and evolving seasonality
% This example reserves the final two years for evaluation. forecastTS
% refits LTSts using only the observations before the holdout, then forecasts
% the held-out period. The timetable RowTimes are retained in the validation
% results and are used on the plot's time axis. This is a single terminal
% holdout, not a sequence of rolling forecast origins.
%{
    close all
    rng(1801,'twister')
    T=168;
    s=12;
    nTest=24;
    t=(1:T)';
    nYears=T/s;
    rowTimes=datetime(2012,1,1)+calmonths((0:T-1)');

    % Generate an HP trend, smoothly evolving monthly dummy seasonality,
    % and Gaussian noise.
    modelSIM=struct;
    modelSIM.trend='HP';
    modelSIM.lambdaHP=1600;
    modelSIM.trendb=8+0.04*t+0.0002*t.^2+ ...
        1.2*sin(2*pi*t/96);
    modelSIM.s=s;
    modelSIM.seasonal=1;
    modelSIM.seasonality=struct('type','dummy', ...
        'evolution','penalized','lambda',10,'differenceOrder',2);
    seasonalBase=[6 -3 4 -5 1 3 -4 5 -5 3 -2];
    seasonalSlope=[0.4 -0.3 0.2 -0.2 0.3 -0.2 0.1 -0.3 ...
        0.2 -0.1 0.2];
    yearCoordinate=linspace(-1,1,nYears)';
    modelSIM.seasonalb=bsxfun(@plus,seasonalBase, ...
        yearCoordinate*seasonalSlope);
    modelSIM.signal2noiseratio=20;
    outSIM=simulateTS(T,'model',modelSIM,'plots',0);

    % Supply the response to LTSts as a timetable so the original monthly
    % RowTimes are available to forecastTS during validation.
    yTT=timetable(rowTimes,outSIM.y(:), ...
        'VariableNames',{'Response'});
    modelFIT=struct;
    modelFIT.trend='HP';
    modelFIT.lambdaHP=modelSIM.lambdaHP;
    modelFIT.s=s;
    modelFIT.seasonal=1;
    modelFIT.seasonality=modelSIM.seasonality;
    modelFIT.X=[];
    modelFIT.lshift=0;
    modelFIT.ARp=0;
    modelFIT.ARtentout=[];
    outFIT=LTSts(yTT,'model',modelFIT,'nsamp',150, ...
        'plots',0,'msg',0);

    % validation=24 makes the last 24 months unavailable to the refit.
    % forecastTS returns their dates, forecasts, intervals, and errors.
    outVALID=forecastTS(outFIT,'model',modelFIT, ...
        'validation',nTest, ...
        'fitOptions',struct('nsamp',250,'msg',0), ...
        'conflev',0.95,'plots',1, ...
        'titl','Timetable holdout validation');
    validationTable=table(outVALID.validation.dates, ...
        outVALID.validation.actual,outVALID.validation.forecast, ...
        outVALID.validation.confband(:,1), ...
        outVALID.validation.confband(:,2), ...
        outVALID.validation.error, ...
        'VariableNames',{'Date','Actual','Forecast','Lower95', ...
        'Upper95','ActualMinusForecast'});
    disp(validationTable)
    disp(outVALID.validation.metrics)
%}

%% Beginning of code

if nargin<1
    error('FSDA:forecastTS:MissingInputs','Input structure is missing');
end

% Set up values for default model
modeldef          = struct;
modeldef.trend    = 1;
modeldef.lambdaHP = [];
modeldef.s        = 12;       % monthly time series
modeldef.seasonal = [];
modeldef.seasonalType = 'harmonic';
modeldef.seasonalTimeOrder = 1;
modeldef.seasonality = [];     % nested seasonal specification
modeldef.X        = [];       % no explanatory variables
modeldef.lshift   = [];       % no level shift
modeldef.ARp      = 0;        % no autoregressive component
modeldef.ARtentout  = [];

nocheck           = false;
plots             = 1;
FileNameOutput    = '';
StartDate         = '';
dispresults       = false;
nfore             = 24;    % number of forecasts
validation        = 0;     % no holdout validation
fitOptions        = struct; % LTSts options for validation refits
conflev           = 0.99;  % default confidence level for the forecasts
Prediction        = 'curve'; % confidence bounds for the fitted response curve
bandPeriod        = 'forecast'; % return bands for the forecast period only
bandStyle         = 'shaded'; % shaded forecast interval by default
titl              = 'Fit and forecasts from LTS'; %default title for the plot

options=struct('model',modeldef,...
    'dispresults',dispresults,'nfore',nfore,'plots',plots,'titl',titl,...
    'FileNameOutput',FileNameOutput,'StartDate',StartDate,'conflev',conflev,...
    'validation',validation,'fitOptions',fitOptions,'Prediction',Prediction,...
    'bandPeriod',bandPeriod,'bandStyle',bandStyle);


%% User options
[varargin{:}] = convertStringsToChars(varargin{:});
UserOptions=varargin(1:2:length(varargin));
modelWasSupplied=any(strcmp(UserOptions,'model'));
if ~isempty(UserOptions)

    % Check if number of supplied options is valid
    if length(varargin) ~= 2*length(UserOptions)
        error('FSDA:forecastTS:WrongInputOpt','Number of supplied options is invalid. Probably values for some parameters are missing.');
    end

    % Check if all the specified optional arguments were present in
    % structure options Remark: the nocheck option has already been dealt
    % by routine chkinputR
    inpchk=isfield(options,UserOptions);
    WrongOptions=UserOptions(inpchk==0);
    if ~isempty(WrongOptions)
        disp(strcat('Non existent user option found->', char(WrongOptions{:})))
        error('FSDA:forecastTS:NonExistInputOpt','In total %d non-existent user options found.', length(WrongOptions));
    end

    % Write in structure 'options' the options chosen by the user
    for i=1:2:length(varargin)
        options.(varargin{i})=varargin{i+1};
    end
    plots=options.plots;
    dispresults=options.dispresults;
    nfore=options.nfore;
    FileNameOutput=options.FileNameOutput;
    StartDate=options.StartDate;
    conflev=options.conflev;
    titl = options.titl;
    validation=options.validation;
    fitOptions=options.fitOptions;
    Prediction=options.Prediction;
    bandPeriod=options.bandPeriod;
    bandStyle=options.bandStyle;
end

if isstring(Prediction) && isscalar(Prediction)
    Prediction=char(Prediction);
end
if ~(ischar(Prediction) && size(Prediction,1)==1 && ...
        any(strcmpi(Prediction,{'curve','observation'})))
    error('FSDA:forecastTS:InvalidPrediction', ...
        'Prediction must be either ''curve'' or ''observation''.')
end
Prediction=lower(Prediction);

if isstring(bandPeriod) && isscalar(bandPeriod)
    bandPeriod=char(bandPeriod);
end
if ~(ischar(bandPeriod) && size(bandPeriod,1)==1 && ...
        any(strcmpi(bandPeriod,{'forecast','fittedAndForecast'})))
    error('FSDA:forecastTS:InvalidBandPeriod', ...
        ['bandPeriod must be either ''forecast'' or ' ...
        '''fittedAndForecast''.'])
end
if strcmpi(bandPeriod,'fittedAndForecast')
    bandPeriod='fittedAndForecast';
else
    bandPeriod='forecast';
end

if isstring(bandStyle) && isscalar(bandStyle)
    bandStyle=char(bandStyle);
end
if ~(ischar(bandStyle) && size(bandStyle,1)==1 && ...
        any(strcmpi(bandStyle,{'shaded','lines'})))
    error('FSDA:forecastTS:InvalidBandStyle', ...
        'bandStyle must be either ''shaded'' or ''lines''.')
end
bandStyle=lower(bandStyle);

% Use distinct but light fills for intervals on either side of the forecast
% origin. Matching boundary colors keep the two bands identifiable in both
% shaded and lines-only plots.
fittedBandFillColor=[0.86 0.92 0.97];
forecastBandFillColor=[1.00 0.90 0.82];
fittedBandLineColor=[0.18 0.42 0.62];
forecastBandLineColor=[0.80 0.20 0.15];
bandFillColors={fittedBandFillColor,forecastBandFillColor};
bandLineColors={fittedBandLineColor,forecastBandLineColor};

if ~(isnumeric(validation) && isreal(validation) && isscalar(validation) && ...
        isfinite(validation) && validation>=0 && validation==fix(validation))
    error('FSDA:forecastTS:InvalidValidation', ...
        'validation must be a nonnegative integer scalar.')
end
if ~(isstruct(fitOptions) && isscalar(fitOptions))
    error('FSDA:forecastTS:InvalidFitOptions', ...
        'fitOptions must be a scalar structure.')
end
if validation==0 && ~isempty(fieldnames(fitOptions))
    error('FSDA:forecastTS:UnusedFitOptions', ...
        'fitOptions can be used only when validation is positive.')
end

% Default values for the optional parameters are set inside structure
% 'options'
if ~isequal(options.model,modeldef)
    fld=fieldnames(options.model);

    if nocheck == false
        % Check if user options inside options.model are valid options
        aux.chkoptions(modeldef,fld)
    end
    for i=1:length(fld)
        modeldef.(fld{i})=options.model.(fld{i});
    end

end

model = modeldef;

% Optional terminal holdout validation. The supplied LTSts output is used
% only as a container for the original response and time index: all model
% coefficients are re-estimated on the training prefix.
if validation>0
    if ~modelWasSupplied
        error('FSDA:forecastTS:MissingValidationModel', ...
            ['Specify the original model structure when validation is ' ...
            'requested.'])
    end

    if ~isfield(outEST,'y') || isempty(outEST.y)
        error('FSDA:forecastTS:MissingValidationResponse', ...
            'outEST must contain the original response in outEST.y.')
    end
    yFull=outEST.y(:);
    nFull=numel(yFull);
    nforeValidation=validation;
    nTrain=nFull-nforeValidation;
    if nTrain<2
        error('FSDA:forecastTS:InvalidValidation', ...
            'validation must leave at least two training observations.')
    end

    if ~isempty(model.ARtentout)
        error('FSDA:forecastTS:ValidationARTentativeOutliers', ...
            ['Automatic validation does not accept model.ARtentout. ' ...
            'Its fitted-value replacements must be recomputed using only ' ...
            'the training data at each forecast origin.'])
    end

    modelForValidation=model;
    if ~isempty(modelForValidation.seasonality) && ...
            ~isfield(options.model,'seasonal') && ...
            isstruct(modelForValidation.seasonality) && ...
            isscalar(modelForValidation.seasonality) && ...
            ~isfield(modelForValidation.seasonality,'harmonics')
        % Match LTSts' default harmonic count for nested seasonal models.
        modelForValidation.seasonal=1;
    end
    validationSeasonality=aux.resolveLTStsSeasonality(modelForValidation);
    if ~isfield(options.model,'seasonal') && ...
            isempty(modelForValidation.seasonal) && ...
            ~validationSeasonality.isModern && ...
            validationSeasonality.isDummy
        modelForValidation.seasonal=1;
        validationSeasonality=aux.resolveLTStsSeasonality(modelForValidation);
    end
    modelForValidation.seasonal=validationSeasonality.legacyCode;
    modelForValidation.seasonalType=validationSeasonality.type;
    modelForValidation.seasonalTimeOrder=validationSeasonality.timeOrder;

    modelTrain=modelForValidation;
    modelForecast=modelForValidation;
    if ~isempty(model.X)
        if ~(isnumeric(model.X) && ismatrix(model.X) && ...
                size(model.X,1)>=nFull)
            error('FSDA:forecastTS:InvalidValidationX', ...
                ['For validation, nonempty model.X must be a numeric ' ...
                'matrix with at least one row per observation in outEST.y.'])
        end
        modelForecast.X=model.X(1:nFull,:);
        modelTrain.X=model.X(1:nTrain,:);
    end

    % Candidate level shifts after the training origin are unavailable.
    if isnumeric(modelTrain.lshift) && isvector(modelTrain.lshift) && ...
            ~isempty(modelTrain.lshift) && all(modelTrain.lshift(:)>0)
        availableShiftPositions=modelTrain.lshift( ...
            modelTrain.lshift<=nTrain);
        if isempty(availableShiftPositions)
            error('FSDA:forecastTS:ValidationLSOutsideTraining', ...
                ['All fixed level-shift candidate positions are after the ' ...
                'validation origin. Use candidate positions within the ' ...
                'training prefix or set model.lshift=-1.'])
        end
        modelTrain.lshift=availableShiftPositions;
    elseif isempty(modelTrain.lshift)
        modelTrain.lshift=0;
    end

    fitOptionNames=fieldnames(fitOptions);
    if any(strcmpi(fitOptionNames,'model'))
        error('FSDA:forecastTS:InvalidFitOptions', ...
            'Specify the model through the model option, not fitOptions.model.')
    end
    if isfield(fitOptions,'intercept') && ...
            ~(isscalar(fitOptions.intercept) && ...
            (isequal(fitOptions.intercept,true) || ...
            (isnumeric(fitOptions.intercept) && ...
            fitOptions.intercept==1)))
        error('FSDA:forecastTS:InvalidFitOptions', ...
            ['forecastTS validation requires intercept=true because its ' ...
            'forecast design includes the model level.'])
    end
    fitOptionValues=struct2cell(fitOptions);
    fitArgs=cell(1,2*numel(fitOptionNames));
    fitArgs(1:2:end)=fitOptionNames';
    fitArgs(2:2:end)=fitOptionValues';
    % Plots are suppressed while fitting each validation model.
    fitArgs=[fitArgs {'plots',0,'model',modelTrain}];

    if isfield(outEST,'rowTimes') && ~isempty(outEST.rowTimes)
        rowTimes=outEST.rowTimes(:);
        if numel(rowTimes)~=nFull
            error('FSDA:forecastTS:InvalidRowTimes', ...
                'outEST.rowTimes must have the same length as outEST.y.')
        end
        yTraining=timetable(rowTimes(1:nTrain),yFull(1:nTrain), ...
            'VariableNames',{'Response'});
    else
        rowTimes=[];
        yTraining=yFull(1:nTrain);
    end

    outTrain=LTSts(yTraining,fitArgs{:});
    outFORE=forecastTS(outTrain,'model',modelForecast, ...
        'nfore',nforeValidation,'conflev',conflev,'plots',0, ...
        'titl',titl,'StartDate',StartDate,'FileNameOutput',FileNameOutput, ...
        'dispresults',dispresults,'Prediction',Prediction, ...
        'bandPeriod',bandPeriod,'bandStyle',bandStyle);

    validationIndex=(nTrain+1:nFull)';
    actual=yFull(validationIndex);
    forecast=outFORE.signal(validationIndex);
    forecastError=actual-forecast;
    forecastBand=outFORE.confband(validationIndex,:);
    validPair=isfinite(actual) & isfinite(forecast);
    validBand=validPair & all(isfinite(forecastBand),2);

    if any(validPair)
        rmse=sqrt(mean(forecastError(validPair).^2));
        mae=mean(abs(forecastError(validPair)));
        meanError=mean(forecastError(validPair));
    else
        rmse=NaN;
        mae=NaN;
        meanError=NaN;
    end
    if any(validBand)
        intervalCoverage=mean(actual(validBand)>=forecastBand(validBand,1) & ...
            actual(validBand)<=forecastBand(validBand,2));
        meanIntervalWidth=mean(forecastBand(validBand,2)- ...
            forecastBand(validBand,1));
    else
        intervalCoverage=NaN;
        meanIntervalWidth=NaN;
    end

    % Use the actual held-out RowTimes rather than extrapolated times.
    if ~isempty(rowTimes)
        outFORE.dates=rowTimes;
        if isdatetime(rowTimes)
            outFORE.datesnumeric=datenum(rowTimes);
        else
            outFORE.datesnumeric=seconds(rowTimes);
        end
    end
    validationDates=outFORE.dates(validationIndex);
    outFORE.validation=struct('trainingSize',nTrain, ...
        'horizon',nforeValidation,'indices',validationIndex, ...
        'dates',validationDates,'actual',actual,'forecast',forecast, ...
        'error',forecastError,'confband',forecastBand, ...
        'metrics',struct('n',sum(validPair),'RMSE',rmse,'MAE',mae, ...
        'MeanError',meanError,'IntervalCoverage',intervalCoverage, ...
        'nInterval',sum(validBand), ...
        'MeanIntervalWidth',meanIntervalWidth), ...
        'fitOptions',fitOptions);

    if plots==1 || plots==2
        figure('Name',[char(titl) ' - validation'],'NumberTitle','off');
        set(gcf,'Tag','forecastTS')
        hold on
        validationX=outFORE.datesnumeric(:);
        if strcmp(bandPeriod,'fittedAndForecast')
            validationPlotRows=(1:nFull)';
            validationPlotBand=outFORE.confband;
        else
            validationPlotRows=validationIndex;
            validationPlotBand=forecastBand;
        end
        validationPlotMask=all(isfinite(validationPlotBand),2);
        validationBandGroupMasks={ ...
            validationPlotMask & validationPlotRows<=nTrain, ...
            validationPlotMask & validationPlotRows>nTrain};
        if strcmp(Prediction,'curve')
            bandType=[num2str(100*conflev) '% curve confidence limits'];
        else
            bandType=[num2str(100*conflev) ...
                '% observation prediction limits'];
        end
        validationBandLabels={['Fitted-period ' bandType]; ...
            ['Forecast ' bandType]};
        if strcmp(bandStyle,'shaded')
            for iBandGroup=1:2
                groupMask=validationBandGroupMasks{iBandGroup};
                validationBandStarts=find(groupMask & ...
                    [true; ~groupMask(1:end-1)]);
                validationBandEnds=find(groupMask & ...
                    [~groupMask(2:end); true]);
                for iBand=1:numel(validationBandStarts)
                    bandRows=validationBandStarts(iBand): ...
                        validationBandEnds(iBand);
                    if numel(bandRows)>1
                        plotRows=validationPlotRows(bandRows);
                        fill([validationX(plotRows); ...
                            flipud(validationX(plotRows))], ...
                            [validationPlotBand(bandRows,1); ...
                            flipud(validationPlotBand(bandRows,2))], ...
                            bandFillColors{iBandGroup},'EdgeColor','none', ...
                            'DisplayName', ...
                            validationBandLabels{iBandGroup}, ...
                            'HandleVisibility','off');
                    else
                        plotRow=validationPlotRows(bandRows(1));
                        if plotRow>1
                            halfWidth=abs(validationX(plotRow)- ...
                                validationX(plotRow-1))/2;
                        elseif numel(validationX)>1
                            halfWidth=abs(validationX(2)- ...
                                validationX(1))/2;
                        else
                            halfWidth=0.5;
                        end
                        if ~(isfinite(halfWidth) && halfWidth>0)
                            halfWidth=0.5;
                        end
                        xCenter=validationX(plotRow);
                        yLower=validationPlotBand(bandRows(1),1);
                        yUpper=validationPlotBand(bandRows(1),2);
                        fill([xCenter-halfWidth; xCenter+halfWidth; ...
                            xCenter+halfWidth; xCenter-halfWidth], ...
                            [yLower; yLower; yUpper; yUpper], ...
                            bandFillColors{iBandGroup},'EdgeColor','none', ...
                            'DisplayName', ...
                            validationBandLabels{iBandGroup}, ...
                            'HandleVisibility','off');
                    end
                end
            end
        end
        hTraining=plot(validationX(1:nTrain),yFull(1:nTrain), ...
            'b-', ...
            'DisplayName','Training observations');
        hFitted=plot(validationX(1:nTrain),outFORE.signal(1:nTrain),'k--', ...
            'DisplayName','Fitted values');
        hHeldOut=plot(validationX(validationIndex),actual,'bo', ...
            'MarkerFaceColor','w', ...
            'DisplayName','Held-out observations');
        hForecast=plot(validationX(validationIndex),forecast,'r-', ...
            'LineWidth',1.4,'DisplayName','Forecast');
        validationLegendHandles=[hTraining; hFitted; hHeldOut; hForecast];
        validationLegendLabels={'Training observations';'Fitted values'; ...
            'Held-out observations';'Forecast'};
        for iBandGroup=1:2
            groupIndices=find(validationBandGroupMasks{iBandGroup});
            if ~isempty(groupIndices)
                if numel(groupIndices)==1
                    xCenter=validationX( ...
                        validationPlotRows(groupIndices));
                    yLimits=validationPlotBand(groupIndices,:);
                    hBand=plot([xCenter xCenter],yLimits,'--', ...
                        'Color',bandLineColors{iBandGroup}, ...
                        'DisplayName', ...
                        validationBandLabels{iBandGroup});
                else
                    hBand=plot( ...
                        validationX(validationPlotRows(groupIndices)), ...
                        validationPlotBand(groupIndices,:),'--', ...
                        'Color',bandLineColors{iBandGroup}, ...
                        'DisplayName', ...
                        validationBandLabels{iBandGroup});
                end
                set(hBand,'DisplayName', ...
                    validationBandLabels{iBandGroup});
                if numel(hBand)>1
                    set(hBand(2:end),'HandleVisibility','off')
                end
                validationLegendHandles(end+1,1)=hBand(1);
                validationLegendLabels{end+1,1}= ...
                    validationBandLabels{iBandGroup};
            end
        end
        xline(validationX(nTrain),'Color',[0.4 0.4 0.4], ...
            'HandleVisibility','off');
        validationRightPad=shortForecastRightPadding( ...
            validationX,nTrain,nforeValidation);
        if validationRightPad>0
            validationXLimits=xlim;
            validationXLimits(2)=max(validationXLimits(2), ...
                validationX(end)+validationRightPad);
            xlim(validationXLimits)
        end
        grid on
        if isdatetime(outFORE.dates)
            datetick('x','mmm-yy','keeplimits')
            xlabel('Time')
        elseif isduration(outFORE.dates)
            xlabel('Time (seconds)')
        else
            xlabel('Time index')
        end
        ylabel('Series value')
        title([char(titl) ' - terminal holdout validation'], ...
            'Interpreter','none')
        clickableMultiLegend(gca,validationLegendHandles, ...
            validationLegendLabels,'Location','northwest', ...
            'Interpreter','none')

        if plots==2
            componentValues={outFORE.trend,outFORE.seasonal, ...
                outFORE.Xexpl,outFORE.XAR,outFORE.lshift};
            componentLabels={'Trend','Seasonal', ...
                'Explanatory-variable contribution', ...
                'Autoregressive contribution','Level shift'};
            componentAvailable=[true,numel(outFORE.seasonal)>1, ...
                numel(outFORE.Xexpl)>1,numel(outFORE.XAR)>1, ...
                numel(outFORE.lshift)>1];
            componentValues=componentValues(componentAvailable);
            componentLabels=componentLabels(componentAvailable);
            figure('Name',[char(titl) ' - validation decomposition'], ...
                'NumberTitle','off');
            set(gcf,'Tag','decompTS')
            tiledlayout(numel(componentValues),1,'TileSpacing','compact');
            for ic=1:numel(componentValues)
                nexttile
                plot(validationX,componentValues{ic},'LineWidth',1.1)
                xline(validationX(nTrain),'Color',[0.4 0.4 0.4]);
                if validationRightPad>0
                    validationXLimits=xlim;
                    validationXLimits(2)=max(validationXLimits(2), ...
                        validationX(end)+validationRightPad);
                    xlim(validationXLimits)
                end
                if isdatetime(outFORE.dates)
                    datetick('x','mmm-yy','keeplimits')
                end
                ylabel(componentLabels{ic},'Interpreter','none')
                grid on
            end
            if isdatetime(outFORE.dates)
                xlabel('Time')
            elseif isduration(outFORE.dates)
                xlabel('Time (seconds)')
            else
                xlabel('Time index')
            end
        end
    end
    return
end
modelForSeasonality=model;
if ~isempty(model.seasonality) && ...
        ~isfield(options.model,'seasonal') && ...
        isstruct(model.seasonality) && isscalar(model.seasonality) && ...
        ~isfield(model.seasonality,'harmonics')
    % LTSts defaults the harmonic count to one when the nested form omits it.
    modelForSeasonality.seasonal=1;
end
seasonalitySpec=aux.resolveLTStsSeasonality(modelForSeasonality);
if ~isfield(options.model,'seasonal') && ...
        isempty(model.seasonal) && ~seasonalitySpec.isModern && ...
        seasonalitySpec.isDummy
    % A dummy seasonal alias inherits LTSts' default seasonal indicator.
    modelForSeasonality.seasonal=1;
    seasonalitySpec=aux.resolveLTStsSeasonality(modelForSeasonality);
end
model.seasonal=seasonalitySpec.legacyCode;
model.seasonalType=seasonalitySpec.type;
model.seasonalTimeOrder=seasonalitySpec.timeOrder;

% Get model parameters
trendSpec=aux.resolveLTStsTrend(model);
trendHPYN=trendSpec.isHP;
if trendHPYN && isfield(outEST,'hp') && isfield(outEST.hp,'lambda')
    lambdaInModel=[];
    if isfield(options.model,'lambdaHP')
        lambdaInModel=options.model.lambdaHP;
    end
    if isempty(lambdaInModel)
        trendSpec.lambda=outEST.hp.lambda;
    elseif abs(lambdaInModel-outEST.hp.lambda)> ...
            10*eps(max(abs([lambdaInModel outEST.hp.lambda])))
        error('FSDA:forecastTS:InconsistentHPLambda', ...
            'model.lambdaHP must match the value used to fit outEST.')
    end
end
if trendHPYN
    trend=0;
    model.lambdaHP=trendSpec.lambda;
else
    trend=trendSpec.order;
end
s        = model.s;           % get periodicity of time series
seasonal = seasonalitySpec.legacyCode; % resolved legacy harmonic code

if isfield(outEST,'posLS')
    lshift   = outEST.posLS;
else
    lshift=0;
end

y=outEST.y;
n=length(y);
T = n+nfore;
nYearsHist=ceil(n/s);

% seq is the vector which will contain linear time trend
seq   = (1:T)';
one   = ones(T,1);

% Construct the matrices which are fixed in each step of the minimization
% procedure
Seq = [one seq seq.^2 seq.^3];

% Define the polynomial trend design, or retain the estimated HP profile.
if trendHPYN
    Xtrend=zeros(T,0);
    ntrend=0;
    if ~isfield(outEST,'trend') || numel(outEST.trend)~=n
        error('FSDA:forecastTS:MissingHPTrend', ...
            'An HP fit must provide outEST.trend with one value per observation.')
    end
    hpTrendHist=outEST.trend(:);
    if n>=2
        hpSlope=hpTrendHist(end)-hpTrendHist(end-1);
    else
        hpSlope=0;
    end
    hpTrendForecast=[hpTrendHist; hpTrendHist(end)+(1:nfore)'*hpSlope];
else
    Xtrend=Seq(:,1:trend+1);
    ntrend=size(Xtrend,2);
    hpTrendForecast=[];
end

% Seasonal component
seasonalPenaltyActive=seasonalitySpec.enabled && ...
    strcmp(seasonalitySpec.evolution,'penalized');
if (seasonalPenaltyActive || ...
        (seasonalitySpec.isDummy && seasonalitySpec.enabled)) && ...
        ~(isnumeric(s) && isscalar(s) && isfinite(s) && ...
        s>=2 && s==fix(s))
    if seasonalPenaltyActive
        error('FSDA:forecastTS:WrongInput', ...
            'Penalized seasonality requires an integer seasonal period s >= 2.')
    else
        error('FSDA:forecastTS:WrongInput', ...
            'Dummy seasonality requires an integer seasonal period s >= 2.')
    end
end
seasonalProfileBasis=[];
seasonalBasisDimension=0;
if seasonalPenaltyActive
    if nYearsHist<=seasonalitySpec.differenceOrder
        error('FSDA:forecastTS:WrongInput', ...
            'The series must contain more years than the seasonal differenceOrder.')
    end
    if seasonalitySpec.isDummy
        ncontrast=s-1;
        seasonalProfileBasis=[eye(ncontrast); zeros(1,ncontrast)]- ...
            (ones(s,1)/s)*ones(1,ncontrast);
    else
        if ~(isnumeric(seasonalitySpec.harmonics) && ...
                isscalar(seasonalitySpec.harmonics) && ...
                seasonalitySpec.harmonics>=1 && ...
                seasonalitySpec.harmonics<=floor(s/2))
            error('FSDA:forecastTS:WrongInput', ...
                'Harmonic count must be between 1 and floor(s/2).')
        end
        seasonalProfileBasis=zeros(s,2*seasonalitySpec.harmonics);
        phase=(1:s)';
        for j=1:seasonalitySpec.harmonics
            seasonalProfileBasis(:,2*j-1:2*j)= ...
                [cos(j*2*pi*phase/s) sin(j*2*pi*phase/s)];
        end
        if mod(s,2)==0 && seasonalitySpec.harmonics==s/2
            seasonalProfileBasis=seasonalProfileBasis(:,1:end-1);
        end
    end
    seasonalBasisDimension=size(seasonalProfileBasis,2);
    seasonIndex=mod(seq-1,s)+1;
    yearIndex=floor((seq-1)/s);
    Xseaso=sparse(T,nYearsHist*seasonalBasisDimension);
    for iy=0:nYearsHist-1
        rows=find(yearIndex==iy);
        cols=iy*seasonalBasisDimension+(1:seasonalBasisDimension);
        Xseaso(rows,cols)=seasonalProfileBasis(seasonIndex(rows),:);
    end
    futureYears=unique(yearIndex(yearIndex>=nYearsHist));
    for iy=futureYears(:)'
        rows=find(yearIndex==iy);
        seasonalRows=seasonalProfileBasis(seasonIndex(rows),:);
        h=iy-(nYearsHist-1);
        lastCols=(nYearsHist-1)*seasonalBasisDimension+ ...
            (1:seasonalBasisDimension);
        if seasonalitySpec.differenceOrder==1
            Xseaso(rows,lastCols)=seasonalRows;
        else
            previousCols=(nYearsHist-2)*seasonalBasisDimension+ ...
                (1:seasonalBasisDimension);
            Xseaso(rows,lastCols)=(1+h)*seasonalRows;
            Xseaso(rows,previousCols)=-h*seasonalRows;
        end
    end
    if seasonalitySpec.isDummy
        seasonal=1;
    end
    nseaso=size(Xseaso,2);
    varampl=0;
elseif seasonalitySpec.isDummy && seasonalitySpec.enabled
    if ~(isnumeric(seasonal) && isscalar(seasonal) && ...
            isfinite(seasonal) && ismember(seasonal,[0 1]))
        error('FSDA:forecastTS:WrongInput', ...
            'For dummy seasonality, seasonal must be 0 or 1.')
    end
    if seasonal>0
        seasonal=1;
        ncontrast=s-1;
        seasonIndex=mod(seq-1,s)+1;
        seasonIndicators=sparse(seq,seasonIndex,1,T,s);
        seasonContrast=[eye(ncontrast); zeros(1,ncontrast)]- ...
            (ones(s,1)/s)*ones(1,ncontrast);
        XseasonContrast=seasonIndicators*seasonContrast;
        yearIndex=floor((seq-1)/s);
        yearScale=max(nYearsHist-1,1);
        yearCoordinate=(yearIndex-(nYearsHist-1)/2)/yearScale;
        seasonalTimeOrder=seasonalitySpec.timeOrder;
        Xseaso=zeros(T,ncontrast*(seasonalTimeOrder+1));
        for ig=0:seasonalTimeOrder
            cols=ig*ncontrast+(1:ncontrast);
            Xseaso(:,cols)=bsxfun(@times,XseasonContrast, ...
                yearCoordinate.^ig);
        end
        nseaso=size(Xseaso,2);
        varampl=0;
    else
        Xseaso=[];
        nseaso=0;
        varampl=0;
    end
elseif seasonal >0
    sstring=num2str(seasonal);
    if seasonal>100
        varampl=str2double(sstring(1));
        seasonal=str2double(sstring(2:3));
    else
        varampl=0;
    end

    if seasonal < 1 || seasonal >floor(s/2)
        error('FSDA:forecastTS:WrongInput',['Seasonal component must be an integer between 1 and ' num2str(floor(s/2))])
    end

    Xseaso=zeros(T,seasonal*2);
    for j=1:seasonal
        Xseaso(:,2*j-1:2*j)=[cos(j*2*pi*seq/s) sin(j*2*pi*seq/s)];
    end
    % Remark: when s is even the sine term disappears for j=s/2 and so the
    % maximum number of trigonometric terms is s-1
    if seasonal==(s/2)
        Xseaso=Xseaso(:,1:end-1);
    end
    nseaso=size(Xseaso,2);
else
    Xseaso=[];
    nseaso=0;
    varampl=0;
end

X = model.X;
XUser = X;

% Order of the autoregressive component
ARp = model.ARp;
if length(ARp)>6
    disp('Number of autoregressive component is too big and can create model instability: it is set to 6');
    ARp=ARp(1:6);
end
hasAR = ~isempty(ARp) && any(ARp>0);
if hasAR

    yToUseforLagged=y;
    if ~isempty(model.ARtentout)
        yToUseforLagged(model.ARtentout(:,1))=model.ARtentout(:,2);
    end

    % Ylagged = matrix which contains lagged values of Y
    Ylagged=zeros(T,length(ARp));
    for j=1:length(ARp)
        lagj=ARp(j);
        Ylagged(1:n,j)=[yToUseforLagged(1:lagj); yToUseforLagged(1:end-lagj)];
    end
    X=[Ylagged X];
end

isemptyX=isempty(X);
if isemptyX
    % nexpl = number of potential explanatory variables
    nexpl=0;
else
    nexpl=size(X,2);
end

% Define the explanatory variable associated to the level shift component
if lshift>0
    % Xlshift = explanatory variable associated with
    % level shift Xlshift is 0 up to lsh-1 and 1 from
    % lsh to T
    Xlshift= [zeros(outEST.posLS-1,1);ones(T-outEST.posLS+1,1)];
else
    Xlshift =[];
end

% pini = number of parameters in the linear model without level shifts nor
% varying amplitude
% ntrend = number of trend parameters,
% nseaso = number of parameters associated with the harmonics,
% nexpl = number of explanatory variables,
pini=ntrend+nseaso+nexpl;

% p = total number of parameters in the model
% nini +
% varampl = number of parameters involving time varying trend,
% + 2 additional parameters is there is a level shift component
p=pini+varampl+(lshift>0);

% Now compute again vector yhat using final vector betaout
bsb=seq;
betaout=outEST.B(:,1);

if length(betaout)~=p
    disp('Warning: number of supplied regression parameters is not in agreement with those of input structure model')
    disp(['Number of supplied regression parameters=' num2str(length(betaout))])
    disp(['Number of parameters in input structure model=' num2str(p)])
    disp('...')
    error('FSDA:forecastTS:WrongInput','Wrong input model')
end

[yhat,yhattrend,yhatseaso,yhatX,yhatlshift]=lik(betaout);


% Autoregressive recursion
if hasAR
    % Separate autoregressive and other explanatory-variable contributions.

    % Find final fitted values
    % yFore contains in the first n positions the real values of the time
    % series and in the n+fore positions the preliminary forecasts based
    % on all components of the time series excluding the autoregressive
    % part
    yhatini=yhat;
    yFore=yhat;
    yFore(1:n)=y;
    yhatfinal=yhat;

    % Extract vector of ARp coefficients and reconstruct the in-sample
    % autoregressive contribution from the lagged-response design matrix.
    bARp=betaout(ntrend+nseaso+1:ntrend+nseaso+length(ARp));
    yhatXAR=zeros(T,1);
    yhatXAR(1:n)=Ylagged(1:n,:)*bARp;

    % XUser contains only user-supplied explanatory variables. The AR lags
    % were prepended to X above and must not be included in this component.
    if isempty(XUser)
        yhatXexpl=0;
    else
        bX=betaout(ntrend+nseaso+length(ARp)+1: ...
            ntrend+nseaso+nexpl);
        yhatXexpl=XUser*bX;
    end
    % For the forecast use previous estimated values if the autoregressive
    % coefficients multiply y_{n+1}, y_{n+2} ... of real values of the time
    % series if the autoregressive coefficients multiply y_{n}, y_{n-1} ..
    for i=1:nfore
        for j=1:length(ARp)
            lagj=ARp(j);
            yhatfinal(n+i)=yhatfinal(n+i) +bARp(j)*yFore(n+i-lagj);
        end
        yFore(n+i)=yhatfinal(n+i);
    end

    yhat=yhatfinal;
else
    % In this case there is no autoregressive part
    bARp=zeros(0,1);
    yhatXAR=0;
    yhatXexpl=yhatX;
end

% Impose the sum to 0 constraint for the different underlying components of
% the times series in the interval 1:n-mod(n,s). For example if n=52 and
% s=12 (monthly time series) we impose the sum to zero constraint for the
% underlying components for the first 4 years. In this case n-mod(n,s)=48
Tround=n-mod(n,s);

if Tround>0 && ~isempty(yhatseaso) && yhatseaso(1)~=0
    yhatseasoMEAN=mean(yhatseaso(1:Tround));
    yhatseaso=yhatseaso-yhatseasoMEAN;
    yhatseasoFORE=yhatseaso(n+1:end);
else
    yhatseasoMEAN=0;
    yhatseasoFORE=0;
end

if hasAR
    if Tround>0
        yhatXARMEAN=mean(yhatXAR(1:Tround));
    else
        yhatXARMEAN=0;
    end
    yhatXAR=yhatXAR-yhatXARMEAN;
    ARpresent=true;
else
    yhatXARMEAN=0;
    ARpresent=false;
end

if numel(yhatXexpl)>1
    if Tround>0
        yhatXexplMEAN=mean(yhatXexpl(1:Tround));
    else
        yhatXexplMEAN=0;
    end
    yhatXexpl=yhatXexpl-yhatXexplMEAN;
    yhatXexplFORE=yhatXexpl(n+1:end);
else
    yhatXexplMEAN=0;
    yhatXexplFORE=0;
end

if Tround>0 && ~isempty(yhatlshift) && yhatlshift(1)~=0
    yhatlshiftMEAN=mean(yhatlshift(1:Tround));
    yhatlshift=yhatlshift-yhatlshiftMEAN;
    yhatlshiftFORE=yhatlshift(n+1:end);
else
    yhatlshiftMEAN=0;
    yhatlshiftFORE=0;
end

yhattrend=yhattrend+yhatseasoMEAN+yhatXARMEAN+yhatXexplMEAN+yhatlshiftMEAN;

% The if which follows is just to insert inside yhatXAR(n+1:end) the
% remaining part of the decomposition
if ARpresent==true
    yhatXAR(n+1:end)= yhat(n+1:end)-yhattrend(n+1:end)-yhatseasoFORE-yhatlshiftFORE-yhatXexplFORE;
end

% yfitFS = likyhat(betaout,Xtrendf);
yfitFS = yhat;

if varampl==0
    J=[Xtrend Xseaso X Xlshift];
else
    fdiffstep=[];
    % If there is the autoregressive component the Jacobian is based on the
    % initial signal before the autoregressive recursion
    if hasAR
        J = getjacobianFS(betaout,fdiffstep,@lik,yhatini);
    else
        J = getjacobianFS(betaout,fdiffstep,@lik,yfitFS);
    end
end

confband=NaN(length(yhat),2);
if ~isempty(conflev)
    invXX=outEST.invXX;
    covarianceAvailable=isequal(size(invXX),[size(J,2) size(J,2)]);
    reconstructPenalizedVariance=seasonalPenaltyActive && ...
        ~covarianceAvailable;
    if strcmp(bandPeriod,'fittedAndForecast')
        bandRows=(1:length(yhat))';
    else
        bandRows=(n+1:n+nfore)';
    end
    forecastVariance=[];

    if reconstructPenalizedVariance
        % LTSts does not return a coefficient covariance matrix for penalized
        % seasonal profiles. Construct the conditional sandwich covariance
        % from the final reweighted inliers and the same seasonal penalty.
        % This conditions on the selected inlier set and lambda; it does not
        % account for penalty bias or model-selection uncertainty.
        if ~isfield(outEST,'weights') || numel(outEST.weights)~=n
            error('FSDA:forecastTS:MissingPenalizedWeights', ...
                ['Forecast intervals for penalized seasonality require ' ...
                'the final LTSts reweighting weights.'])
        end
        fitWeights=outEST.weights(:);
        fitUnits=find(isfinite(y(:)) & fitWeights>0);
        if isempty(fitUnits)
            error('FSDA:forecastTS:EmptyPenalizedFit', ...
                'No finite inliers are available to compute forecast intervals.')
        end

        Jfit=J(fitUnits,:);
        if trendHPYN
            % Profile the HP trend out of the coefficient information, as
            % LTSts does when it fits the HP trend and seasonal penalty
            % jointly.
            Dtrend=diff(speye(n),2,1);
            Wtrend=sparse(fitUnits,fitUnits, ...
                ones(numel(fitUnits),1),n,n);
            trendNormal=Wtrend+trendSpec.lambda*(Dtrend'*Dtrend);
            embeddedJ=zeros(n,size(Jfit,2));
            embeddedJ(fitUnits,:)=Jfit;
            projectedJ=trendNormal\embeddedJ;
            profiledJ=Jfit-projectedJ(fitUnits,:);
            dataCrossProduct=Jfit'*profiledJ;
            dataCrossProduct=(dataCrossProduct+dataCrossProduct')/2;
        else
            dataCrossProduct=Jfit'*Jfit;
        end
        Dseason=diff(speye(nYearsHist), ...
            seasonalitySpec.differenceOrder,1);
        seasonalPenalty=seasonalitySpec.lambda* ...
            kron(Dseason'*Dseason, ...
            sparse(seasonalProfileBasis'*seasonalProfileBasis));
        penaltyMatrix=sparse(size(J,2),size(J,2));
        seasonalCols=ntrend+(1:nseaso);
        penaltyMatrix(seasonalCols,seasonalCols)=seasonalPenalty;
        normalMatrix=dataCrossProduct+penaltyMatrix;
        normalMatrix=(normalMatrix+normalMatrix')/2;

        normalInverse=normalMatrix\eye(size(normalMatrix,1));
        effectiveDF=trace(normalInverse*dataCrossProduct);
        if trendHPYN && isfield(outEST,'dfe') && ~isempty(outEST.dfe)
            forecastDfe=outEST.dfe;
        else
            forecastDfe=length(fitUnits)-effectiveDF;
            if trendHPYN
                forecastDfe=forecastDfe-2;
            end
        end
        targetJ=J(bandRows,:);
        if trendHPYN
            forecastVariance=diag(targetJ*normalInverse* ...
                dataCrossProduct*normalInverse*targetJ');
        else
            inverseTimesTargetJ=normalInverse*targetJ';
            fittedInlierPerturbations=Jfit*inverseTimesTargetJ;
            forecastVariance=sum(fittedInlierPerturbations.^2,1)';
        end
    elseif isfield(outEST,'dfe') && ~isempty(outEST.dfe)
        forecastDfe=outEST.dfe;
    else
        forecastDfe=n-length(betaout);
    end

    if ~seasonalPenaltyActive && ~covarianceAvailable
        error('FSDA:forecastTS:InvalidCovariance', ...
            'The covariance matrix in outEST.invXX has an incompatible size.')
    end
    if ~(isscalar(forecastDfe) && isfinite(forecastDfe) && forecastDfe>0)
        error('FSDA:forecastTS:InvalidDegreesOfFreedom', ...
            'The residual degrees of freedom for forecast intervals must be positive.')
    end

    quant=tinv(1-(1-conflev)/2,forecastDfe);
    arImpulseResponse=zeros(nfore,1);
    arImpulseResponse(1)=1;
    if hasAR
        for h=2:nfore
            for j=1:numel(ARp)
                lagj=ARp(j);
                if lagj>0 && lagj<h
                    arImpulseResponse(h)=arImpulseResponse(h)+ ...
                        bARp(j)*arImpulseResponse(h-lagj);
                end
            end
        end
    end
    responseInnovationMultiplier=zeros(nfore,1);
    hpProcessMultiplier=zeros(nfore,1);
    for h=1:nfore
        responseInnovationMultiplier(h)= ...
            sum(arImpulseResponse(1:h).^2);
        if trendHPYN
            % Propagate second-difference HP innovations through the AR
            % recursion. Without AR terms this reduces to sum((1:h).^2).
            for k=1:h
                r=k:h;
                psiWeights=arImpulseResponse(h-r+1);
                hpWeight=sum(psiWeights(:).*(r(:)-k+1));
                hpProcessMultiplier(h)=hpProcessMultiplier(h)+hpWeight^2;
            end
        end
    end

    for iband=1:numel(bandRows)
        i=bandRows(iband);
        hpProcessVariance=0;
        responseInnovationVariance=0;
        if i>n && trendHPYN
            horizon=i-n;
            hpProcessVariance=outEST.scale^2/trendSpec.lambda* ...
                hpProcessMultiplier(horizon);
        end
        if strcmp(Prediction,'observation')
            if i<=n
                % In-sample bounds are conditional on observed lagged
                % responses, so only the one-step response innovation is
                % added here.
                responseInnovationVariance=outEST.scale^2;
            else
                horizon=i-n;
                responseInnovationVariance=outEST.scale^2* ...
                    responseInnovationMultiplier(horizon);
            end
        end
        if reconstructPenalizedVariance
            forecastMeanVariance=outEST.scale^2* ...
                max(forecastVariance(iband),0);
        else
            forecastMeanVariance=outEST.scale^2* ...
                max(J(i,:)*invXX*(J(i,:)'),0);
        end
        se=quant*sqrt(forecastMeanVariance+hpProcessVariance+ ...
            responseInnovationVariance);
        confband(i,1)=yhat(i)-se;
        confband(i,2)=yhat(i)+se;
    end
end

outFORE=struct;
outFORE.signal=yhat;
outFORE.trend=yhattrend;
outFORE.seasonal=yhatseaso;
outFORE.X=yhatX;
outFORE.lshift=yhatlshift;
outFORE.XAR=yhatXAR;
outFORE.Xexpl=yhatXexpl;
if trendHPYN
    outFORE.hp=struct('lambda',trendSpec.lambda, ...
        'forecastMethod','linear-extension-of-final-HP-slope');
end
if strcmp(seasonalitySpec.type,'none')
    seasonalEvolutionOutput='none';
else
    seasonalEvolutionOutput=seasonalitySpec.evolution;
end
if seasonalPenaltyActive
    seasonalDegreeOutput=[];
    seasonalLambdaOutput=seasonalitySpec.lambda;
    seasonalDifferenceOrderOutput=seasonalitySpec.differenceOrder;
else
    if seasonalitySpec.isDummy
        seasonalDegreeOutput=seasonalitySpec.timeOrder;
    elseif nseaso>0
        seasonalDegreeOutput=seasonalitySpec.degree;
    else
        seasonalDegreeOutput=0;
    end
    seasonalLambdaOutput=[];
    seasonalDifferenceOrderOutput=[];
end
if seasonalitySpec.isDummy || nseaso==0
    seasonalHarmonicsOutput=[];
else
    seasonalHarmonicsOutput=seasonalitySpec.harmonics;
end
outFORE.seasonality=struct('type',seasonalitySpec.type, ...
    'evolution',seasonalEvolutionOutput, ...
    'harmonics',seasonalHarmonicsOutput, ...
    'degree',seasonalDegreeOutput, ...
    'lambda',seasonalLambdaOutput, ...
    'differenceOrder',seasonalDifferenceOrderOutput);

outFORE.confband=confband;
outFORE.predictionType=Prediction;
outFORE.bandPeriod=bandPeriod;

yhatwithbands=[yhat confband];

% Write to file the simulated data
if ~isempty(FileNameOutput)
    dlmwrite(FileNameOutput,yhatwithbands,'delimiter','\t','precision','%.12f')
end

% Label the x axis using timetable RowTimes, StartDate, or time indexes.
hasDateAxis=false;
if isfield(outEST,'rowTimes') && ~isempty(outEST.rowTimes)
    observedTimes=outEST.rowTimes(:);
    if numel(observedTimes)~=n
        error('FSDA:forecastTS:InvalidRowTimes', ...
            'outEST.rowTimes must have the same length as outEST.y.')
    end

    if isdatetime(observedTimes)
        lastTime=observedTimes(end);
        if n>=2
            previousTime=observedTimes(end-1);
            observedDays=dateshift(observedTimes,'start','day');
            daySteps=days(diff(observedDays));
            regularDayStep=~isempty(daySteps) && ...
                all(daySteps==daySteps(1)) && daySteps(1)>0;

            if regularDayStep
                % Calendar-day steps preserve local wall time across DST.
                futureTimes=lastTime+caldays(daySteps(1)*(1:nfore)');
            else
                % Detect a regular calendar-month cadence from the full
                % history, not just the final pair of observations.
                monthIndex=12*(year(observedTimes)-year(observedTimes(1)))+ ...
                    month(observedTimes)-month(observedTimes(1));
                monthSteps=diff(monthIndex);
                regularMonthStep=~isempty(monthSteps) && ...
                    all(monthSteps==monthSteps(1)) && monthSteps(1)>0;
                calendarDay=[];
                timeOfDay=observedTimes-dateshift(observedTimes,'start','day');
                sameTimeOfDay=all(timeOfDay==timeOfDay(1));

                if regularMonthStep && sameTimeOfDay
                    monthEndDay=day(dateshift(observedTimes,'end','month'));
                    observedDay=day(observedTimes);
                    for candidateDay=1:31
                        expectedDay=min(candidateDay*ones(size(monthEndDay)), ...
                            monthEndDay);
                        if all(observedDay==expectedDay)
                            calendarDay=candidateDay;
                            break
                        end
                    end
                end

                if ~isempty(calendarDay)
                    % Generate future month starts, then restore the
                    % observed day-of-month pattern (including month-end).
                    firstOfMonth=dateshift(lastTime,'start','month');
                    firstOfMonth=dateshift(firstOfMonth,'start','day');
                    futureMonthStarts=firstOfMonth+ ...
                        calmonths(monthSteps(1)*(1:nfore)');
                    futureMonthEndDay=day( ...
                        dateshift(futureMonthStarts,'end','month'));
                    futureDay=min(calendarDay*ones(nfore,1), ...
                        futureMonthEndDay);
                    if isempty(lastTime.TimeZone)
                        futureTimes=datetime(year(futureMonthStarts), ...
                            month(futureMonthStarts),futureDay, ...
                            repmat(hour(lastTime),nfore,1), ...
                            repmat(minute(lastTime),nfore,1), ...
                            repmat(second(lastTime),nfore,1));
                    else
                        futureTimes=datetime(year(futureMonthStarts), ...
                            month(futureMonthStarts),futureDay, ...
                            repmat(hour(lastTime),nfore,1), ...
                            repmat(minute(lastTime),nfore,1), ...
                            repmat(second(lastTime),nfore,1), ...
                            'TimeZone',lastTime.TimeZone);
                    end
                else
                    % For other datetime cadences, extend the last elapsed
                    % interval as a fallback.
                    timeStep=lastTime-previousTime;
                    futureTimes=lastTime+timeStep.*(1:nfore)';
                end
            end
        elseif s==52
            futureTimes=lastTime+calweeks((1:nfore)');
        elseif s==12
            futureTimes=lastTime+calmonths((1:nfore)');
        elseif s==4
            futureTimes=lastTime+calmonths(3*(1:nfore)');
        else
            error('FSDA:forecastTS:CannotInferDateStep', ...
                ['At least two timetable RowTimes are required to infer ' ...
                'the forecast time step.'])
        end
        dates=[observedTimes; futureTimes];
        datesnumeric=datenum(dates);
        hasDateAxis=true;
    elseif isduration(observedTimes)
        if n<2
            error('FSDA:forecastTS:CannotInferDateStep', ...
                ['At least two timetable RowTimes are required to infer ' ...
                'the forecast time step.'])
        end
        timeStep=observedTimes(end)-observedTimes(end-1);
        futureTimes=observedTimes(end)+timeStep.*(1:nfore)';
        dates=[observedTimes; futureTimes];
        datesnumeric=seconds(dates);
    else
        error('FSDA:forecastTS:InvalidRowTimes', ...
            'outEST.rowTimes must contain datetime or duration values.')
    end
elseif ~isempty(StartDate)
    if ~(isnumeric(StartDate) && isvector(StartDate) && ...
            numel(StartDate)==2 && all(isfinite(StartDate)) && ...
            all(StartDate==floor(StartDate)))
        error('FSDA:forecastTS:WrongStartDate', ...
            'StartDate must be a two-element integer vector [year,period].')
    end
    StartDate=StartDate(:)';
    if StartDate(2)<1 || StartDate(2)>s
        error('FSDA:forecastTS:WrongStartDate', ...
            'The StartDate period must be between 1 and model.s.')
    end

    periodOffset=StartDate(2)-1+(0:T-1)';
    monthsPerPeriod=12/s;
    if s<=12 && abs(monthsPerPeriod-round(monthsPerPeriod))< ...
            10*eps(max(1,monthsPerPeriod))
        monthsPerPeriod=round(monthsPerPeriod);
        monthIndex=12*(StartDate(1)-1)+ ...
            monthsPerPeriod*periodOffset;
        dateYears=floor(monthIndex/12)+1;
        dateMonths=mod(monthIndex,12)+1;
        dates=datetime(dateYears,dateMonths,ones(T,1));
    elseif s==52
        % Week 1 is anchored at January 1 of StartDate(1).
        dates=datetime(StartDate(1),1,1)+calweeks(periodOffset);
    elseif s==365 || s==366
        dates=datetime(StartDate(1),1,1)+caldays(periodOffset);
    else
        % For other frequencies, place samples evenly across a mean year.
        dates=datetime(StartDate(1),1,1)+days(periodOffset*365.2425/s);
    end
    datesnumeric=datenum(dates);
    hasDateAxis=true;
else
    datesnumeric=(1:T)';
    dates=datesnumeric;
end

% Store both the date values and the numeric coordinates used for plotting.
outFORE.dates=dates;
outFORE.datesnumeric=datesnumeric;

% Store linearized version of \eta(X,\hat \beta)
outFORE.X=J(1:n,:);

if dispresults

    b_trend = {'b_trend1'; 'b_trend2'; 'b_trend3'; 'b_trend4'};
    b_seaso = {'b_cos1'; 'b_sin1'; 'b_cos2'; 'b_sin2'; ...
        'b_cos3'; 'b_sin3'; 'b_cos4'; 'b_sin4'; ...
        'b_cos5'; 'b_sin5'; 'b_cos6'};
    b_AR =    {'b_AR1'; 'b_AR2'; 'b_AR3'; 'b_AR4'; 'b_AR5'; 'b_AR6'};
    b_X  =    {'b_X1'; 'b_X2'; 'b_X3'; 'b_X4'; 'b_X5'; 'b_X6'};
    if ARp>0
        b_expl=[b_AR(1:ARp); b_X(1:nexpl-ARp)];
    else
        b_expl=b_X;
    end
    b_varampl={'b_varampl'; 'b_varamp2'; 'b_varamp3'};
    b_lshift={'b_lshift'; 't_lshift'};

    if seasonalPenaltyActive
        seasonalLabels=cell(nseaso,1);
        for iy=1:nYearsHist
            for ib=1:seasonalBasisDimension
                ilab=(iy-1)*seasonalBasisDimension+ib;
                seasonalLabels{ilab}=sprintf('b_seas_y%d_c%d',iy,ib);
            end
        end
        lab=[b_trend(1:ntrend); seasonalLabels];
    elseif seasonalitySpec.isDummy && seasonal>0
        seasonalLabels=cell(nseaso,1);
        for ig=0:seasonalitySpec.timeOrder
            for ic=1:s-1
                ilab=ig*(s-1)+ic;
                seasonalLabels{ilab}=sprintf('b_seas_c%d_g%d',ic,ig);
            end
        end
        lab=[b_trend(1:ntrend); seasonalLabels];
    elseif seasonal>0
        if 2*seasonal==s
            lab=[b_trend(1:ntrend); b_seaso];
        else
            lab=[b_trend(1:ntrend); b_seaso(1:2*seasonal)];
        end
    else
        lab=b_trend(1:ntrend);
    end

    if nexpl>0
        lab=[lab;b_expl(1:nexpl)];
    end
    if varampl>0
        lab=[lab;b_varampl(1:varampl)];
    end
    if lshift>0
        lab=[lab; b_lshift(1)];
    end

    bhat=outEST.B(:,1);
    se=outEST.B(:,2);
    tstat=outEST.B(:,3);
    pval=outEST.B(:,4);
    if verLessThan ('matlab','8.2.0')
        disp('           Coeff.     SE         t-stat       p-values');
        disp( [char(lab) num2str([bhat se tstat pval])]);
    else
        disp([table(lab) table(bhat) table(se) table(tstat) table(pval)]);
    end
    if lshift>0
        disp(['Level shift position t=' num2str(outEST.posLS)])
    end
end

if plots==1 || plots==2

    % some general plot settings
    vlt15 = verLessThan('matlab', '7.15');
    clr = 'bkrgmcy';
    syb = {'-','--','-.',':','-','--','-.'};
    FontSize    = 14;
    SizeAxesNum = 14;

    % slightly increase the range of the time series axis values
    % Ignore missing responses when setting the plot limits.
    plotY=y(isfinite(y));
    if isempty(plotY)
        plotY=yhat(1:n);
    end
    plotValues=[yhat(:); confband(:)];
    plotY=[plotY(:); plotValues(isfinite(plotValues))];
    mine = min(plotY(:));
    maxe = max(plotY(:));
    deltay = (maxe-mine)*0.1;
    yaxlim = [mine - deltay ; maxe + deltay];

    figure('Name',titl,'NumberTitle','off');
    yfore=yhat;
    forecastRightPad=shortForecastRightPadding( ...
        datesnumeric,n,nfore);
    bandPlotMask=all(isfinite(confband),2);
    bandPlotRows=(1:numel(bandPlotMask))';
    bandPlotGroupMasks={bandPlotMask & bandPlotRows<=n, ...
        bandPlotMask & bandPlotRows>n};
    if strcmp(Prediction,'curve')
        bandType=[num2str(100*conflev) '% curve confidence limits'];
    else
        bandType=[num2str(100*conflev) ...
            '% observation prediction limits'];
    end
    bandLabels={['Fitted-period ' bandType]; ...
        ['Forecast ' bandType]};
    forecastLegendHandles=gobjects(0,1);
    forecastLegendLabels=cell(0,1);
    bandPlotGroupStarts=cell(1,2);
    bandPlotGroupEnds=cell(1,2);
    for iBandGroup=1:2
        groupMask=bandPlotGroupMasks{iBandGroup};
        bandPlotGroupStarts{iBandGroup}=find(groupMask & ...
            [true; ~groupMask(1:end-1)]);
        bandPlotGroupEnds{iBandGroup}=find(groupMask & ...
            [~groupMask(2:end); true]);
    end
    hold('on')
    if strcmp(bandStyle,'shaded')
        for iBandGroup=1:2
            for iBand=1:numel(bandPlotGroupStarts{iBandGroup})
                bandRows=bandPlotGroupStarts{iBandGroup}(iBand): ...
                    bandPlotGroupEnds{iBandGroup}(iBand);
                if numel(bandRows)>1
                    xBand=datesnumeric(bandRows);
                    xBand=xBand(:);
                    fill([xBand; flipud(xBand)], ...
                        [confband(bandRows,1); ...
                        flipud(confband(bandRows,2))], ...
                        bandFillColors{iBandGroup},'EdgeColor','none', ...
                        'DisplayName',bandLabels{iBandGroup}, ...
                        'HandleVisibility','off');
                else
                    pointRow=bandRows(1);
                    if pointRow>1
                        halfWidth=abs(datesnumeric(pointRow)- ...
                            datesnumeric(pointRow-1))/2;
                    elseif numel(datesnumeric)>1
                        halfWidth=abs(datesnumeric(2)- ...
                            datesnumeric(1))/2;
                    else
                        halfWidth=0.5;
                    end
                    if ~(isfinite(halfWidth) && halfWidth>0)
                        halfWidth=0.5;
                    end
                    xCenter=datesnumeric(pointRow);
                    yLower=confband(pointRow,1);
                    yUpper=confband(pointRow,2);
                    fill([xCenter-halfWidth; xCenter+halfWidth; ...
                        xCenter+halfWidth; xCenter-halfWidth], ...
                        [yLower; yLower; yUpper; yUpper], ...
                        bandFillColors{iBandGroup},'EdgeColor','none', ...
                        'DisplayName',bandLabels{iBandGroup}, ...
                        'HandleVisibility','off');
                end
            end
        end
    end
    % Plot original time series
    hObserved=plot(datesnumeric(1:n),y,'Color',clr(1), ...
        'LineStyle',syb{1},'LineWidth',1, ...
        'DisplayName','Observed');
    hold('on')
    % plot the estimated values
    hFitted=plot(datesnumeric(1:n),yfore(1:n),'Color',clr(2), ...
        'LineStyle',syb{2},'LineWidth',1.5, ...
        'DisplayName','Fitted values');
    % plot the forecasts
    hForecast=plot(datesnumeric(n+1:n+nfore),yfore(n+1:end), ...
        'Color',clr(3),'LineStyle',syb{2},'LineWidth',2, ...
        'DisplayName','Forecast');
    forecastLegendHandles=[hObserved; hFitted; hForecast];
    forecastLegendLabels={'Observed';'Fitted values';'Forecast'};

    % plot the signal (TR+LS+X)
    % plot(datesnumeric,outFORE.trend+outFORE.lshift+outFORE.X,'color','m')

    for iBandGroup=1:2
        groupIndices=find(bandPlotGroupMasks{iBandGroup});
        if ~isempty(groupIndices)
            if numel(groupIndices)==1
                xCenter=datesnumeric(groupIndices);
                yLimits=confband(groupIndices,:);
                hBand=plot([xCenter xCenter],yLimits, ...
                    'Color',bandLineColors{iBandGroup}, ...
                    'LineStyle',syb{3},'LineWidth',2, ...
                    'DisplayName',bandLabels{iBandGroup});
            else
                hBand=plot(datesnumeric(groupIndices), ...
                    confband(groupIndices,:), ...
                    'Color',bandLineColors{iBandGroup}, ...
                    'LineStyle',syb{3},'LineWidth',2, ...
                    'DisplayName',bandLabels{iBandGroup});
            end
            set(hBand,'DisplayName',bandLabels{iBandGroup});
            if numel(hBand)>1
                set(hBand(2:end),'HandleVisibility','off')
            end
            forecastLegendHandles(end+1,1)=hBand(1);
            forecastLegendLabels{end+1,1}=bandLabels{iBandGroup};
        end
    end
    n05=0.5*sum(datesnumeric(n:n+1));
    xline(n05,'color','r')
    if forecastRightPad>0
        forecastXLimits=xlim;
        forecastXLimits(2)=max(forecastXLimits(2), ...
            datesnumeric(end)+forecastRightPad);
        xlim(forecastXLimits)
    end
    if hasDateAxis
        datetick('x','mmm-yy','keeplimits');
        if ~verLessThanFS('8.4')
            set(gca,'XTickLabelRotation',90);
        end
    end

    % ax=axis;
    % ylimits=ax(3:4);
    % line(0.5*sum(datesnumeric(n:n+1))*ones(2,1),ylimits,'color','r')

    xlabel('Time or index number','FontSize',FontSize,'interpreter','none');
    ylabel('Real and fitted values','FontSize',FontSize,'interpreter','none');

    if ~vlt15
        set(gca,'FontSize',SizeAxesNum,'Ylim' , yaxlim,'Box','on','BoxStyle','full');
    else
        set(gca,'FontSize',SizeAxesNum,'Ylim' , yaxlim,'Box','on');
    end

    title(titl,'interpreter','none','FontSize',FontSize+2);

    clickableMultiLegend(gca,forecastLegendHandles, ...
        forecastLegendLabels,'Location','northwest', ...
        'Interpreter','none');

    set(gcf,'Tag','forecastTS');
end

% if plots==2 show the decomposition of the forecasts in terms of the
% underlying components
if  plots==2
    lwd=1;
    figure('Name',[char(titl) ' - decomposition'],'NumberTitle','off')
    % Plot the different components of the time series (including forecast period)
    nexttile
    hold('on')
    if strcmp(bandStyle,'shaded')
        for iBandGroup=1:2
            for iBand=1:numel(bandPlotGroupStarts{iBandGroup})
                bandRows=bandPlotGroupStarts{iBandGroup}(iBand): ...
                    bandPlotGroupEnds{iBandGroup}(iBand);
                if numel(bandRows)>1
                    xBand=datesnumeric(bandRows);
                    xBand=xBand(:);
                    fill([xBand; flipud(xBand)], ...
                        [confband(bandRows,1); ...
                        flipud(confband(bandRows,2))], ...
                        bandFillColors{iBandGroup},'EdgeColor','none', ...
                        'HandleVisibility','off');
                    hold('on')
                else
                    pointRow=bandRows(1);
                    if pointRow>1
                        halfWidth=abs(datesnumeric(pointRow)- ...
                            datesnumeric(pointRow-1))/2;
                    elseif numel(datesnumeric)>1
                        halfWidth=abs(datesnumeric(2)- ...
                            datesnumeric(1))/2;
                    else
                        halfWidth=0.5;
                    end
                    if ~(isfinite(halfWidth) && halfWidth>0)
                        halfWidth=0.5;
                    end
                    xCenter=datesnumeric(pointRow);
                    yLower=confband(pointRow,1);
                    yUpper=confband(pointRow,2);
                    fill([xCenter-halfWidth; xCenter+halfWidth; ...
                        xCenter+halfWidth; xCenter-halfWidth], ...
                        [yLower; yLower; yUpper; yUpper], ...
                        bandFillColors{iBandGroup},'EdgeColor','none', ...
                        'HandleVisibility','off');
                    hold('on')
                end
            end
        end
    end
    plot(datesnumeric(1:n),y,'Color',clr(1),'LineStyle',syb{1},'LineWidth',1);

    % plot(datesnumeric, yall, 'b','LineWidth',lwd)
    plot(datesnumeric,outFORE.signal,'k--','LineWidth',lwd)
    for iBandGroup=1:2
        groupIndices=find(bandPlotGroupMasks{iBandGroup});
        if ~isempty(groupIndices)
            if numel(groupIndices)==1
                xCenter=datesnumeric(groupIndices);
                yLimits=confband(groupIndices,:);
                plot([xCenter xCenter],yLimits,'--', ...
                    'Color',bandLineColors{iBandGroup},'LineWidth',lwd)
            else
                plot(datesnumeric(groupIndices),confband(groupIndices,:), ...
                    '--','Color',bandLineColors{iBandGroup}, ...
                    'LineWidth',lwd)
            end
        end
    end
    xline(n05)
    title('Real and fitted values')
    ax=axis;
    ylimits=ax(3:4);
    xlimits=datesnumeric([1 end]);
    if forecastRightPad>0
        xlimits(2)=xlimits(2)+forecastRightPad;
    end
    const=mean(outFORE.signal(1:n));
    xlim(xlimits)
    if hasDateAxis
        datetick('x','mmm-yy','keeplimits');
    end
    nexttile
    % Time series decomposition
    plot(datesnumeric,outFORE.trend,'k--','LineWidth',lwd)
    xline(n05)
    title('Trend')
    ylim(ylimits)
    xlim(xlimits)
    if hasDateAxis
        datetick('x','mmm-yy','keeplimits');
    end

    if numel(outFORE.seasonal)>1
        nexttile
        plot(datesnumeric,outFORE.seasonal,'k--','LineWidth',lwd)
        xline(n05)
        title('(Time varying) seasonal')
        ylim(ylimits-const)
        xlim(xlimits)
        if hasDateAxis
            datetick('x','mmm-yy','keeplimits');
        end
    end

    if length(outFORE.Xexpl)>1
        nexttile
        plot(datesnumeric,outFORE.Xexpl,'k--','LineWidth',lwd)
        xline(n05)
        title('Explanatory-variable contribution')
        ylim(ylimits-const)
        xlim(xlimits)
        if hasDateAxis
            datetick('x','mmm-yy','keeplimits');
        end
    end

    if length(outFORE.XAR)>1
        nexttile
        plot(datesnumeric,outFORE.XAR,'k--','LineWidth',lwd)
        xline(n05)
        title('Autoregressive component')
        ylim(ylimits-const)
        xlim(xlimits)
        if hasDateAxis
            datetick('x','mmm-yy','keeplimits');
        end
    end

    if length(outFORE.lshift)>1
        nexttile
        plot(datesnumeric,outFORE.lshift,'k--','LineWidth',lwd)
        xline(n05)
        title('Level shift component')
        ylim(ylimits-const)
        xlim(xlimits)
        if hasDateAxis
            datetick('x','mmm-yy','keeplimits');
        end
    end
    set(gcf,'Tag','decompTS');
end

    function padding=shortForecastRightPadding(xcoords,nObserved,nForecast)
        % Add plot-only room after a short horizon so its bands and point
        % markers do not sit against the right edge of the axes.
        padding=0;
        if nObserved<2 || nForecast<1 || ...
                nForecast>max(2,0.1*nObserved) || ...
                numel(xcoords)<nObserved
            return
        end
        observedX=xcoords(1:nObserved);
        timeSteps=abs(diff(observedX(:)));
        timeSteps=timeSteps(isfinite(timeSteps) & timeSteps>0);
        if isempty(timeSteps)
            return
        end
        typicalStep=median(timeSteps);
        historicalSpan=abs(observedX(end)-observedX(1));
        padding=max(0.05*historicalSpan,2*typicalStep);
        if ~(isfinite(padding) && padding>0)
            padding=2*typicalStep;
        end
    end

    function [yhat,yhattrend,yhatseaso,yhatX,yhatlshift]=lik(beta0)

        if trendHPYN
            yhattrend=hpTrendForecast(bsb);
        else
            yhattrend=Xtrend(bsb,:)*beta0(1:ntrend);
        end
        npar=ntrend;

        if nseaso>0
            yhatseaso=Xseaso(bsb,:)*beta0(npar+1:npar+nseaso);
            npar=npar+nseaso;
            if varampl>0
                Xtre=1+Seq(bsb,2:varampl+1)*beta0((npar+1+nexpl):(npar+varampl+nexpl));
                yhatseaso=Xtre.*yhatseaso;
                npar=npar+varampl;
            end
        else
            yhatseaso=0;
        end

        if isemptyX
            yhatX=0;
        else
            % Note the order of coefficients is trend, linear part of
            % seasonal component, expl variables, non linear part of
            % seasonal component, level shift
            yhatX=X(bsb,:)*beta0(npar+1-varampl:npar+nexpl-varampl);
            npar=npar+nexpl;
        end

        if lshift >0
            %  \beta_(npar+1)* I(t \geq \beta_(npar+2)) where beta_(npar+1)
            %  is a real number and \beta_(npar+2) is a integer which
            %  denotes the period in which level shift shows up
            yhatlshift=beta0(npar+1)*Xlshift(bsb);
        else
            yhatlshift=0;
        end

        % Fitted values from trend (yhattrend), (time varying) seasonal
        % (yhatseaso), explanatory variables or AR components (yhatX) and
        % level shift component (yhatlshift)
        yhat=yhattrend+yhatseaso+yhatX+yhatlshift;
    end


    function J = getjacobianFS(beta,fdiffstep,modelFS,yfit)
        function yplus = call_model_nested(betaNew)
            yplus = modelFS(betaNew);
        end
        J = statjacobianFS(@call_model_nested, beta, fdiffstep, yfit);
    end % function getjacobian

    function J = statjacobianFS(func, theta, DerivStep, y0)
        %STATJACOBIAN Estimate the Jacobian of a function

        % J is a matrix with one row per observation and one column per model
        % parameter. J(i,j) is an estimate of the derivative of the i'th
        % observation with respect to the j'th parameter.

        % For performance reasons, very little error checking is done on the input
        % arguments. This function makes the following assumptions about inputs:
        %
        % * func is the model function and is a valid function handle that accepts
        %   a single input argument of the same size as theta.
        % * theta is vector or matrix of parameter values. If a matrix, each row
        %   represents a different group or observation (see "Grouping Note" below)
        %   and each column represents a different model parameter.
        % * DerivStep (optional) controls the finite difference step size. It may
        %   be empty, scalar, or a vector of positive numbers with the number of
        %   elements equal to the number model parameters.
        % * y0 (optional) is the model function evaluated at theta. A value of []
        %   is equivalent to omitting the argument and results in the model being
        %   evaluated one additional time.
        %
        % Example 1: NLINFIT
        %   NLINFIT is used to estimate the parameters b(1) and b(2) for the model
        %   @(b,T) b(1)*sin(b(2)*T), given data at T=1:5. NLINFIT needs the
        %   Jacobian of the model function with respect to b(1) and b(2) at each T.
        %   To do this, it constructs a new function handle that is only a function
        %   of b and that "burns-in" the value of T (e.g. model2 = @(b) model1(b,T)).
        %   It then calls STATJACOBIAN with the new function handle to obtain a
        %   matrix J, where J(i,j) is an estimate of the derivative of the model
        %   with respect to the j'th parameter evaluated at T(i) and b.
        %
        % Example 2: NLMEFIT or NLMEFITSA with group-specific parameters
        %   NLMEFIT requires the Jacobian of the model function with respect to two
        %   parameters evaluated at group-specific values. (Group-specific
        %   parameters can arise, for example, from using the default FEConstDesign
        %   and REConstDesign options.) NLMEFIT calls STATJACOBIAN passing in a
        %   matrix of parameter values theta, with one row per group, where
        %   theta(i,j) represents a parameter value for i'th group and j'th
        %   parameter. STATJACOBIAN returns a matrix J, where J(i,j) is an estimate
        %   of the derivative of the model with respect to the j'th parameter,
        %   evaluated for observation i with parameter values theta(rowIdx(i),:),
        %   which are the parameter values for the observation's group.
        %
        % Example 3: NLMEFIT with observation-specific parameters
        %   NLMEFIT requires the Jacobian of the model function with respect to two
        %   parameters evaluated at observation-specific values. (Observation-
        %   specific parameters can arise, for example, from using the FEObsDesign
        %   or REObsDesign options.) NLMEFIT calls STATJACOBIAN passing in a matrix
        %   of parameter values theta, with one row per observation, where
        %   theta(i,j) represents a parameter value for the i'th observation and
        %   j'th parameter. In this case, rowIdx is 1:N, where N is the number of
        %   observations. STATJACOBIAN returns a matrix J, where J(i,j) is an
        %   estimate of the derivative of the model with respect to the j'th
        %   parameter, evaluated for observation i with parameter values
        %   theta(i,:), which are the parameter values for the observation.

        % Use the appropriate class for variables.
        classname = class(theta);

        % Handle optional arguments, starting with y0 since it will be needed to
        % determine the appropriate size for a default groups.
        if nargin < 4 || isempty(y0)
            y0 = func(theta);
        end

        % When there is only one group, ensure that theta is a row vector so
        % that vectorization works properly. Also ensure that the underlying
        % function is called with an input with the original size of theta.
        thetaOriginalSize = size(theta);
        theta = reshape(theta, 1, []);

        func = @(theta) func(reshape(theta, thetaOriginalSize));

        % All observations belong to a single group; scalar expansion allows us
        % to vectorize using a scalar index.
        rowIdx = 1;

        [numThetaRows, numParams] = size(theta);

        if nargin < 3 || isempty(DerivStep)
            % Best practice for forward/backward differences:
            DerivStep = repmat(sqrt(eps(classname)), 1, numParams);
            % However, NLINFIT's default is eps^(1/3).
        elseif isscalar(DerivStep)
            DerivStep = repmat(DerivStep, 1, numParams);
        end

        delta = zeros(numThetaRows, numParams, classname);
        J = zeros(numel(y0), numParams, classname);
        for ii = 1:numParams
            % Calculate delta(:,ii), but remember to set it back to 0 at the end of the loop.
            delta(:,ii) = DerivStep(ii) * theta(:,ii);
            deltaZero = delta(:,ii) == 0;
            if any(deltaZero)
                % Use the norm as the "scale", or 1 if the norm is 0.
                nTheta = sqrt(sum(theta(deltaZero,:).^2, 2));
                delta(deltaZero,ii) = DerivStep(ii) * (nTheta + (nTheta==0));
            end
            thetaNew = theta + delta;
            yplus = func(thetaNew);
            dy = yplus(:) - y0(:);
            J(:,ii) = dy./delta(rowIdx,ii);
            delta(:,ii) = 0;
        end
    end
end
%FScategory:REG-Regression

