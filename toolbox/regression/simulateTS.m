function [out] = simulateTS(T,varargin)
%simulateTS simulates a time series with trend, time varying seasonal, level shift and irregular component.
%
%<a href="matlab: docsearchFS('simulateTS')">Link to the help function</a>
%
% simulateTS simulates a time series with trend (up to third order),
% seasonality (constant or of varying amplitude) with a different number of
% harmonics and a level shift. Moreover, it is possible to add to the
% series the effect of explanatory variables.
%
%  Required input arguments:
%
%         T  :  time series length. Scalar. T is a positive integer
%               which defines the length of the simulated time series.
%
%  Optional input arguments:
%
%      model :  model type. Structure. A structure that specifies the model
%               used to simulate the time series. The structure contains
%               the following fields:
%               model.trend = scalar (order of the trend component), empty,
%                       or 'HP'. Numeric orders are from 0 to 3. For an HP
%                       trend, model.trendb may be a T-vector containing
%                       the supplied trend profile, or [level slope] for
%                       an affine profile. The default affine profile is
%                       used when trendb is empty.
%                       trend = 1 implies linear trend with intercept,
%                       trend = 2 implies quadratic trend, etc.
%                       If this field is empty, the simulated time series
%                       will not contain a trend. The default value
%                       of model.trend is 1.
%               model.trendb = vector of doubles containing the beta
%                       coefficients for the trend. For example, model.trend=1
%                       and model.trendb=[3.2 2] generate a linear trend
%                       of the kind 3.2+2*t.
%                       If this field is an empty double, the simulated time
%                       series will not contain a numeric polynomial trend.
%                       For an HP trend, an empty trendb uses [0 1] as its
%                       affine starting profile.
%               model.lambdaHP = positive scalar or empty. For an HP trend,
%                       the default is 1600*(model.s/4)^4, as in LTSts.
%                       The simulator uses the supplied trend profile
%                       directly; lambdaHP is stored for fit/forecast parity.
%               model.s = scalar greater than zero which specifies the
%                       length of the seasonal period. For monthly
%                       data (default) s=12, for quarterly data s=4, ...
%                       The default value of model.s is 12, which is for
%                       monthly data.
%               model.seasonal = scalar. Integer specifying the number of
%                        frequencies, i.e. harmonics, in the seasonal
%                        component. Possible values are $1, 2, ..., [s/2]$,
%                        where $[s/2]=floor(s/2)$.
%                        For example:
%                        if seasonal = 1 (default) we have:
%                        $\beta_1 \cos( 2 \pi t/s) + \beta_2 \sin (2 \pi t/s)$;
%                        if seasonal = 2 we have:
%                        $\beta_1 \cos( 2 \pi t/s) + \beta_2 \sin (2 \pi t/s)
%                        + \beta_3 \cos(4 \pi t/s) + \beta_4 \sin (4 \pi t/s)$.
%                        Note that when $s$ is even, the sine term disappears
%                        for $j=s/2$ and so the maximum number of
%                        trigonometric parameters is $s-1$.
%                        If seasonal is a number greater than 100, then it
%                        is possible to specify how the seasonal component
%                        grows over time.
%                        For example, seasonal = 101 implies a seasonal
%                        component that just uses one frequency,
%                        which grows linearly over time as follows:
%                        $(1+\beta_3 t)\times ( \beta_1 cos( 2 \pi t/s) +
%                        \beta_2 \sin ( 2 \pi t/s))$.
%                        For example, seasonal = 201 implies a seasonal
%                        component that just uses one frequency,
%                        which grows in a quadratic way over time as
%                        follows:
%                        $(1+\beta_3 t + \beta_4  t^2)\times( \beta_1 \cos(
%                        2 \pi t/s) + \beta_2 \sin ( 2 \pi t/s))$.
%                       If this field is an empty double (default), the
%                       simulated time series will not contain a seasonal
%                       component.
%               model.seasonalType and model.seasonalTimeOrder are the
%                       legacy seasonal aliases. model.seasonality is the
%                       nested seasonal structure also used by LTSts; when
%                       nonempty, its supplied fields take precedence over
%                       the aliases. The specification is resolved by
%                       aux.resolveLTStsSeasonality.
%               model.seasonalb = vector of doubles containing the beta
%                       coefficients for the seasonal component.
%                       For example, model.seasonal = 201 and model
%                       model.trendb = [1.2 2.3 3.4 4.5] generates a
%                       seasonal component of the kind:
%                        $(1+ 3.4 t + 4.5  t^2)\times( 1.2 \cos(
%                        2 \pi t/s) + 2.3 \sin ( 2 \pi t/s))$.
%                       If this field is an empty double (default), the
%                       simulated time series will not contain a seasonal
%                       component.
%                       For dummy seasonality, the coefficients use the
%                       centered seasonal-contrast design described for
%                       LTSts. For penalized evolution, coefficients are
%                       supplied by year and seasonal-basis coordinate.
%                       A matrix has one row per year; a vector is supplied
%                       in year-block order.
%               model.X  = scalar or matrix of size T-by-nexpl. If model.X
%                       is a matrix of size T-by-nexpl, it contains the
%                       values of nexpl extra covariates that
%                       affect y. If model.X is a scalar equal to k,
%                       where k=1, 2, ... k explanatory variables using
%                       random numbers from the normal distribution are
%                       generated. If this field is an empty double
%                       (default), the simulated time series will not
%                       contain explanatory variables.
%               model.Xb = vector of doubles containing the beta
%                       coefficients for the explanatory variables.
%                       For example, model.X = 2 and model.Xb = [4,5]
%                       generate two additional explanatory variables
%                       of the kind: $ 4*randn(T,1) + 5*randn(T,1) $.
%                       If this field is an empty double (default), the
%                       simulated time series will not contain explanatory
%                       variables.
%               model.ARIMAX = boolean variable (true/false) that specifies
%                       the model for the AR component (when present). If
%                       true, then the autoregressive component involves
%                       the dependent variable, as in expression (1) of
%                       https://it.mathworks.com/help/econ/convert-between-armax-and-regarima-models.html#btw30mu
%                       with N(L)=1. If false, then the autoregressive
%                       component involves the residual term, as in
%                       expression (2) of the same page with A(L)=1. If
%                       this field is empty or not present, the default
%                       value is false.
%               model.ARp = vector with non-negative integer numbers
%                       specifying the autoregressive
%                       components. For example:
%                        model.ARp=[1 2] means a AR(2) process;
%                        model.ARp=2 means just the lag 2 component;
%                        model.ARp=[1 2 5 8] means AR(2) + lag 5 + lag 8;
%                        model.ARp=0 (default) means no autoregressive component.
%               model.ARb = vector of doubles containing the beta
%                       coefficients for the autoregressive component. For
%                       example model.ARb = [0.5 -0.2] in combination with
%                       model.ARp=[1 2] and ARIMAX=true generates an AR(2)
%                       time series of the kind: $y_t = 0.5 y_{t-1} - 0.2
%                       y_{t-2}$ + seasonal + lshift + $\epsilon_t$.
%                       model.ARb must have the same number of elements of
%                       model.ARp. If this field is an empty double
%                       (default), the simulated time series will not have
%                       an autoregressive component.
%               model.lshift = scalar greater than 0, which specifies the
%                       position where to include a level shift component.
%                       If this field is an empty double (default), the
%                       simulated time series will not contain a level shift.
%               model.lshiftb = scalar double, which specifies the magnitude
%                       of the level shift component.
%                       For example, model.lshift = 26 and model.lshiftb = 3
%                       generates the following explanatory variable
%                        $ [zeros(25,1) + 3*ones(T-25+1,1)] $.
%                       If this field is an empty double (default), the
%                       simulated time series will not contain a level
%                       shift.
%               model.nsim = scalar that defines the number of time series
%                       to simulate. If this field is empty or not present,
%                       the default value of 1 is used.
%               model.residuals = T x nsim matrix of doubles of length T
%                       containing the values of the residuals to use in the
%                       simulation. Default value is [].
%                model.sigmaeps = scalar that defines the standard error of
%                       the residuals. If model.residuals is not empty, the
%                       value of model.sigmaeps will be ignored. Default
%                       value is [].
%                model.signal2noiseratio = scalar that defines the ratio
%                       between the variance of the systematic part of the
%                       model (signal) and the variance of the noise
%                       (irregular model). The greater is this value, the
%                       smaller is the effect of the irregular component.
%                       If one between model.residuals and model.sigmaeps
%                       is not empty, the value of model.signal2noiseratio
%                       will be ignored. If both model.residuals and
%                       model.sigmaeps are empty and model.ARIMAX is true,
%                       then an algorithm will search the best value of the
%                       standard error of the residuals that guarantees the
%                       desired model.signal2noiseratio. If this field is
%                       empty or not present, the default value of 1 is used.
%                 Example - 'model', model
%                 Data Types - struct
%               Remark: the default model is for monthly data with a linear
%               trend with slope 1 and intercept 0, no seasonal, no
%               level shift and a signal to noise ratio equal to 1, that is:
%                               model=struct;
%                               model.s=[];
%                               model.trend=1;
%                               model.trendb=[0 1];
%                               model.X=[];
%                               model.lshift=[];
%                               model.signal2noiseratio=1;
%
%       plots : Plots on the screen. Scalar.
%               If plots == 1, a panel plot appears with the simulated
%               series, its deterministic signal, and each nonzero trend,
%               seasonal, level-shift, explanatory-variable, and irregular
%               component. Components with zero contribution are omitted.
%               The irregular component is shown even when explanatory
%               variables are present.
%               The default value of plot is 0, that is no plot is shown on
%               the screen.
%                 Example - 'plots',1
%                 Data Types - double
%
%   StartDate : The time of the first observation.
%               Numeric vector of length 2. Vector with two integers, which
%               specify a natural time unit and a (1-based) number of
%               samples into the time unit. For example, if model.s=12
%               (that is the data are monthly) and the first observation
%               starts in March 2016, then StartDate=[2016,3]; similarly,
%               if models.s=4 (that is the data are quarterly) and the first
%               observation starts in the second quarter or year 2014, then
%               StartData=[2014,2]. The information in option StartDate
%               will be used to create in the output the dates inside the
%               time series object.
%                 Example - 'StartDate',[2016,3]
%                 Data Types - double
%
%   RowTimes : Observation times for the simulated series. Vector of length
%               T containing datetime, duration, or numeric values. When
%               supplied, these values are used on all plots and returned
%               in out.rowTimes. RowTimes and StartDate cannot be used
%               together. The simulated values in out.y remain numeric.
%                 Example - 'RowTimes',datetime(2016,1,1)+calmonths(0:T-1)
%                 Data Types - datetime, duration, or double
%
%      nocheck: Check input arguments. Boolean. If nocheck is true, no
%               check is performed on supplied input. Otherwise (default),
%               every input of the structure model is checked.
%               Example - 'nocheck',false
%               Data Types - double
%
% FileNameOutput : save simulated time series to txt file. Character.
%               If FileNameOutput is empty (default), nothing is saved on
%               the disk, else FileNameOutput will contain the path where
%               to save the file on the disk.
%               Example - 'FileNameOutput',['C:' filesep 'myoutput' filesep 'savesimdata.txt']
%               Data Types - Character
%
% samescale :   same ylim in the output plot. Logical.
%               If true (default), all underlying components of the time
%               series are shown in the plot with the same scale.
%               Example - 'samescale',false
%               Data Types - logical
%
%  Output:
%
%         out:   structure that contains the following fields:
%
%                out.y = the simulated time series.
%                   Matrix of dimension T x nsim. Without an autoregressive
%                   component, out.y is the sum of signal and irregular
%                   components. With an autoregressive component, it is the
%                   sum of signal, autoregressive contribution, and
%                   innovations.
%                out.signal = deterministic signal (TR+SE+X+LS).
%                   Column vector of length T. When an autoregressive
%                   component is present, it is not included in out.signal.
%                out.AR = autoregressive contribution (AR).
%                   Matrix of dimension T x nsim. It is zero when no
%                   nonzero autoregressive coefficients are specified. If
%                   an autoregressive component is present, it is defined
%                   so that out.y = out.signal + out.AR + out.irregular.
%                out.trend = trend (TR).
%                   Column vector of length T, which contains the trend
%                   component.
%                out.seasonal = (time varying) seasonal (SE).
%                   Column vector of length T, which contains the seasonal
%                   component. If there is no seasonal component:
%                   outyhatseaso=0.
%                out.X = explanatory variables (X).
%                   Column vector of length T, which contains the component
%                   associated to the explanatory variables.
%                   If there is no explanatory variable, out.X=0.
%                out.lshift = level shift (LS).
%                   Column vector of length T, which contains the level
%                   shift component.
%                   If there is no level shift component out.lshift=0.
%                out.irregular = irregular component (I).
%                   Matrix of dimension T x nsim. When an autoregressive
%                   component is present, this contains the innovations.
%                   Without an autoregressive component, it contains the
%                   residual component. When the signal to noise ratio tends
%                   to infinity, the irregular component tends to 0.
%                out.model = structure. The model used to simulate the time
%                   series.
%                out.rowTimes = the supplied RowTimes vector; empty when
%                   RowTimes is not supplied.
%
% See also LTSts, wedgeplot
%
% References:
%
% Rousseeuw, P.J., Perrotta D., Riani M. and Hubert, M. (2018), Robust
% Monitoring of Many Time Series with Application to Fraud Detection,
% "Econometrics and Statistics". [RPRH]
%
%
% Required Toolboxes: Econometrics Toolbox
%
% Copyright 2008-2025.
% Written by Marco Riani, Domenico Perrotta, Peter Rousseeuw and Mia Hubert
%
%
%<a href="matlab: docsearchFS('simulateTS')">Link to the help function</a>
%
%$LastChangedDate:: 2018-02-19 17:38:15 #$: Date of the last commit

% Examples:

%{
    %% Simulated time series with linear trend.
    % A time series of 100 observations is simulated from a model that
    % contains a linear trend (with slope 1 and intercept 0), no seasonal
    % component, no explanatory variables and a signal to noise ratio equal
    % to 1 (the default).
    out=simulateTS(100,'plots',1);
%}

%{
    % Same as above, but without homogenizing the y-scale.
    close;
    out=simulateTS(100,'plots',1,'samescale',false);
%}


%{
    %% Simulated time series with a linear time varying seasonal component.
    % A time series of 100 observations is simulated from a model that
    % contains no trend, a linear time varying seasonal component with
    % three harmonics, no explanatory variables and a signal to noise ratio
    % equal to 20.
    rng('default')
    rng(1)
    model=struct;
    model.trend=[];
    model.trendb=[];
    model.seasonal=103;
    model.seasonalb=40*[0.1 -0.5 0.2 -0.3 0.3 -0.1 0.222];
    model.signal2noiseratio=20;
    T=100;
    out=simulateTS(T,'model',model,'plots',1);
%}

%{
    %% Simulated time series with a quadratic time varying seasonal component.
    % A time series of 100 observations is simulated from a model that
    % contains no trend, a quadratic time varying seasonal component with
    % one harmonic, no explanatory variables and a signal to noise ratio
    % equal to 20.
    rng(1)
    model=struct;
    model.trend=[];
    model.trendb=[];
    model.seasonal=201;
    model.seasonalb=40*[0.1 -0.5 10.222 -10];
    model.signal2noiseratio=20;
    T=100;
    out=simulateTS(T,'model',model,'plots',1);
%}

%{
    %% Simulated time series with quadratic trend, fixed seasonal and level shift.
    % A time series of 100 observations is simulated from a model that
    % contains a quadratic trend, a seasonal component with two harmonics,
    % no explanatory variables and a level shift in position 30 with size
    % 5000 and a signal to noise ratio equal to 20.
    rng(1)
    model=struct;
    model.trend=2;
    model.trendb=[5,10,-3];
    model.seasonal=2;
    model.seasonalb=100*[2 4 0.1 8];
    model.signal2noiseratio=20;
    model.lshift=30;
    model.lshiftb=5000;
    T=100;
    out=simulateTS(T,'model',model,'plots',1);
%}

%{
    %% Simulated time series with quadratic trend, fixed seasonal and LS.
    % A time series of 100 observations is simulated from a model
    % that contains a quadratic trend, a linear time varying seasonal
    % component with two harmonics, no explanatory variables and a level
    % shift in position 30 with size -10000 and a signal to noise ratio
    % equal to 20.
    rng(1)
    model=struct;
    model.trend=2;
    model.trendb=[5,10,-3];
    model.seasonal=102;
    model.seasonalb=100*[2 4 0.1 8 0.001];
    model.signal2noiseratio=20;
    model.lshift=30;
    model.lshiftb=-10000;
    T=100;
    out=simulateTS(T,'model',model,'plots',1);
%}

%{
    %% Simulated time series with quadratic trend, fixed seasonal, LS and two explanatory variables.
    % A time series of 100 observations is simulated from a model
    % that contains a quadratic trend, a linear time varying seasonal
    % component with two harmonics, two explanatory variables and a level
    % shift in position 30 with size -40000 and a signal to noise ratio
    % equal to 10.
    rng(1)
    model=struct;
    model.trend=2;
    model.trendb=[5,10,-3];
    model.seasonal=102;
    model.seasonalb=100*[2 4 0.1 8 0.001];
    model.signal2noiseratio=10;
    model.lshift=30;
    model.lshiftb=-40000;
    model.X=2;
    model.Xb=[10000 20000];
    T=100;
    out=simulateTS(T,'model',model,'plots',1);
%}

%{
    % Example of the use of option FileNameOutput.
    % In this example, the simulated time series is saved into a file named
    % ysimout.txt in the current folder.
    FileNameOutput=[pwd filesep 'ysimout.txt'];
    T=100;
    out=simulateTS(T,'FileNameOutput',FileNameOutput);
%}

%{
    %% Example of the use of option StartDate.
    % Suppose that the initial observation refers to February 2016.
    StartDate=[2016 2];
    % The x axis of the plots contains the dates using format mmm-yy.
    rng(1)
    model=struct;
    model.trend=2;
    model.trendb=[5,10,-3];
    model.seasonal=102;
    model.seasonalb=100*[2 4 0.1 8 0.001];
    model.signal2noiseratio=10;
    model.lshift=30;
    model.lshiftb=-40000;
    model.X=2;
    model.Xb=[10000 20000];
    T=100;
    out=simulateTS(T,'model',model,'plots',1,'StartDate',StartDate);
%}

%{
    % Example of the use of option samescale.
    % Use a different scale for each panel in the output plot.
    rng(1)
    model=struct;
    model.trend=2;
    model.trendb=[5,10,-3];
    model.seasonal=102;
    model.seasonalb=100*[2 4 0.1 8 0.001];
    model.signal2noiseratio=10;
    model.lshift=30;
    model.lshiftb=-40000;
    model.X=2;
    model.Xb=[10000 20000];
    T=100;
    out=simulateTS(T,'model',model,'plots',1,'samescale',false);
%}

%{
    % Simulated data with linear trend and errors with AR(2) component.
    % No seasonal component.
    rng('default')
    rng(100)
    model=struct;
    model.trend=1;
    model.trendb=[5,1000];
    model.seasonal='';
    model.signal2noiseratio=10;
    model.ARp=[1 2];
    model.ARb=[0.2 0.7];
    T=100;
    out=simulateTS(T,'model',model,'plots',1);
    y=out.y;

    % The lines below just work if the econometric toolbox is present.
    % The autocorrelation function of y shows just two peaks in
    % correspondence of the first two lags.
    if exist('parcorr','file')>0
        figure
        parcorr(out.y)
    end
%}

%{
    % Example of simulation and fitting.
    % Simulated data with linear trend, errors with AR(2) component and 1
    % explanatory variable.
    rng(100)
    model=struct;
    model.trend=1;
    model.trendb=[5,1000];
    model.seasonal='';
    model.signal2noiseratio=10;
    model.ARp=[1 2];
    model.ARb=[0.2 0.7];
    T=100;
    X=1e+2*randn(T,1);
    model.X=X;
    model.Xb=100;
    out=simulateTS(T,'model',model,'plots',1);
    y=out.y;
    % Fit a model with linear trend, AR(3) and the true expl. variable
    model=struct;
    model.trend=1;
    model.seasonal=0;
    model.lshift=0;
    model.X=X;
    model.ARp=[1 2 3];
    out=LTSts(y,'model',model,'plots',1,'dispresults',true);
%}

%{
    %% Simulate a polynomial seasonal-dummy component.
    % The 12 monthly effects are represented by centered contrasts. Their
    % amplitudes change linearly across years (degree 1).
    rng(1)
    T=120;
    s=12;
    model=struct;
    model.trend=1;
    model.trendb=[2 0.15];
    model.s=s;
    model.seasonal=1;
    model.seasonality=struct('type','dummy', ...
        'evolution','polynomial','degree',1);
    monthlyContrast=[8 -3 5 -7 2 4 -4 6 -5 3 -2];
    model.seasonalb=[monthlyContrast 0.8*monthlyContrast];
    model.signal2noiseratio=20;
    outSIM=simulateTS(T,'model',model,'plots',1);
%}

%{
    %% Simulate penalized harmonic seasonal profiles.
    % The two Fourier coefficients are allowed to vary by year, with a
    % second-difference penalty controlling their smoothness over time.
    rng(1)
    T=120;
    s=12;
    nYears=T/s;
    model=struct;
    model.trend=1;
    model.trendb=[5 0.2];
    model.s=s;
    model.seasonal=1;
    model.seasonality=struct('type','harmonic','harmonics',1, ...
        'evolution','penalized','lambda',10,'differenceOrder',2);
    model.seasonalb=[8+linspace(-2,2,nYears)' ...
        -4+linspace(1,-1,nYears)'];
    model.signal2noiseratio=20;
    outSIM=simulateTS(T,'model',model,'plots',1);
%}

%{
    %% Simulate a supplied HP trend profile with seasonal effects.
    % trendb is a T-vector containing the true trend profile for this
    % simulation. The HP smoothing parameter is retained in model metadata.
    rng(1)
    T=120;
    s=12;
    t=(1:T)';
    model=struct;
    model.trend='HP';
    model.lambdaHP=1600;
    model.trendb=5+0.2*t+0.015*t.^2+4*sin(2*pi*t/T);
    model.s=s;
    model.seasonal=1;
    model.seasonality=struct('type','dummy','evolution','polynomial', ...
        'degree',1);
    model.seasonalb=[8 -3 5 -7 2 4 -4 6 -5 3 -2 ...
        0.8 -0.3 0.5 -0.7 0.2 0.4 -0.4 0.6 -0.5 0.3 -0.2];
    model.signal2noiseratio=20;
    outSIM=simulateTS(T,'model',model,'plots',1);
%}

%% Beginning of code

% seq is the vector that will contain linear time trend.
seq   = (1:T)';
one   = ones(T,1);

if nargin<1
    error('FSDA:simulateTS:MissingInputs','Input time series is missing');
end

% Set up values for default model
modeldef          = struct;
modeldef.trend    = 1;        % linear trend with intercept
modeldef.trendb   = [0;1];    % coefficients for the trend
modeldef.lambdaHP = [];       % HP smoothing parameter
modeldef.s        = 12;       % monthly time series
modeldef.seasonal = [];       % no seasonal component
modeldef.seasonalType = 'harmonic';
modeldef.seasonalTimeOrder = 1;
modeldef.seasonality = [];     % nested seasonal specification
modeldef.seasonalb= [];       %
modeldef.X        = [];       % no explanatory variables
modeldef.Xb       = [];       %
modeldef.lshift   = [];       % no level shift
modeldef.lshiftb  = [];       %
modeldef.ARIMAX   = false;    % autoregressive component on the residuals
modeldef.ARp      = [];       % no autoregressive component
modeldef.ARb      = [];       %
modeldef.nsim     = 1;        % simulate only 1 time series
modeldef.residuals= [];       % T x nsim matrix of residuals
modeldef.sigmaeps = [];       % std err of residuals
modeldef.signal2noiseratio=[]; % ratio between variances of signal and irregular parts
nocheck           = false;
plots             = 0;
FileNameOutput    = '';
StartDate         = '';
RowTimes          = [];

options=struct('model',modeldef,...
    'nocheck',nocheck,'plots',plots,...
    'FileNameOutput',FileNameOutput,...
    'StartDate',StartDate,'RowTimes',RowTimes,'samescale',true);


%% User options

[varargin{:}] = convertStringsToChars(varargin{:});
UserOptions=varargin(1:2:length(varargin));
if ~isempty(UserOptions)

    % Check if number of supplied options is valid.
    if length(varargin) ~= 2*length(UserOptions)
        error('FSDA:simulateTS:WrongInputOpt','Number of supplied options is invalid. Probably values for some parameters are missing.');
    end

    % Check if all the specified optional arguments were present in
    % structure options. Remark: the nocheck option has already been dealt
    % by routine chkinputR.
    inpchk=isfield(options,UserOptions);
    WrongOptions=UserOptions(inpchk==0);
    if ~isempty(WrongOptions)
        disp(strcat('Non-existent user option found->', char(WrongOptions{:})))
        error('FSDA:simulateTS:NonExistInputOpt','In total %d non-existent user options found.', length(WrongOptions));
    end

    % Write in structure 'options' the options chosen by the user.
    for i=1:2:length(varargin)
        options.(varargin{i})=varargin{i+1};
    end
    nocheck         = options.nocheck;
    plots           = options.plots;
    FileNameOutput  = options.FileNameOutput;
    StartDate       = options.StartDate;
    RowTimes        = options.RowTimes;
    samescale       = options.samescale;
end

if ~isempty(RowTimes)
    RowTimes=aux.validateRowTimes(RowTimes,T,'simulateTS');
    if ~isempty(StartDate)
        error('FSDA:simulateTS:ConflictingTimeOptions', ...
            'Use RowTimes or StartDate, not both.')
    end
end

% Default values for the optional parameters are set in structure 'options'.
if ~isequal(options.model,modeldef)
    fld=fieldnames(options.model);

    if nocheck == false
        % Check if user options inside options.model are valid options.
        aux.chkoptions(modeldef,fld)
    end
    for i=1:length(fld)
        modeldef.(fld{i})=options.model.(fld{i});
    end

end

%% Get model parameters

model    = modeldef;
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
trend    = model.trend;       % get kind of trend
trendb   = model.trendb;      % coefficients for trend
s        = model.s;           % get periodicity of time series
trendSpec=aux.resolveLTStsTrend(model);
seasonal = seasonalitySpec.legacyCode; % resolved legacy harmonic code
seasonalb= model.seasonalb;   % coefficients for seasonal component
X        = model.X;
Xb       = model.Xb;
lshift   = model.lshift;      % get level shift
lshiftb  = model.lshiftb;     % get coefficient of level shift
ARIMAX   = model.ARIMAX;      % model for AR component
ARp      = model.ARp;         % lags of the autoregressive component
ARb      = model.ARb;         % coefficients of the autoregressive component
residuals= model.residuals;   % T x nsim matrix of residuals
sigmaeps = model.sigmaeps;    % std err of the residuals
signal2noiseratio=model.signal2noiseratio;
nsim     = model.nsim;

Seq = [one seq seq.^2 seq.^3];

if nocheck == false
    % Check if the optional user parameters are valid.
    if s <=0
        error('FSDA:simulateTS:WrongInput',['s=' num2str(s) 'is the periodicity of the time series (cannot be negative)'])
    end
end

%% checks on the trend component
if ~isempty(trend)
    if trendSpec.isHP
        if isempty(trendb)
            trendb=[0;1];
        end
        if isvector(trendb) && numel(trendb)==T
            yhattrend=trendb(:);
        elseif isvector(trendb) && numel(trendb)==2
            yhattrend=Seq(:,1:2)*trendb(:);
        else
            trendbDescription=formatCoefficientVector('trendb',trendb);
            error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
                ['The requested trend is an HP trend. model.trendb must ' ...
                'contain either a T=%d-element trend profile or the two ' ...
                'coefficients [level, slope].\n' ...
                '\nReceived %d coefficients: %s.\n' ...
                'Provide trendb as a T-element profile or [level, slope].'], ...
                T,numel(trendb),trendbDescription),80))
        end
        model.trendb=trendb;
        model.lambdaHP=trendSpec.lambda;
    else
        if isempty(trendb)
            error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
                ['The requested trend has polynomial degree %d and ' ...
                'requires %d coefficients.\n' ...
                'Expected form: %s.\n' ...
                '\nReceived trendb = [].\n' ...
                'Provide trendb = %s.'], ...
                trendSpec.order,trendSpec.order+1, ...
                polynomialCoefficientTemplate(trendSpec.order), ...
                polynomialCoefficientVectorTemplate(trendSpec.order+1)),80))
        end
        if numel(trendb)~=trendSpec.order+1
            expectedTrendCoefficients=trendSpec.order+1;
            if numel(trendb)>expectedTrendCoefficients
                usedTrendb=trendb(1:expectedTrendCoefficients);
                trendFormula=polynomialCoefficientFormula(usedTrendb,'t');
                unusedTrendb=formatUnusedCoefficients( ...
                    'trendb',trendb,expectedTrendCoefficients+1);
                errorMessage=sprintf([ ...
                    'The requested trend has polynomial degree %d and ' ...
                    'requires %d coefficients.\n' ...
                    'The trend is specified as %s.\n\n' ...
                    '%s\n\n' ...
                    'Provide trendb = %s.'], ...
                    trendSpec.order,expectedTrendCoefficients, ...
                    trendFormula,unusedTrendb, ...
                    polynomialCoefficientVectorTemplate( ...
                    expectedTrendCoefficients));
            else
                missingTrendb=expectedTrendCoefficients-numel(trendb);
                missingTrendTerms=polynomialMissingCoefficientDescription( ...
                    trendb,trendSpec.order);
                errorMessage=sprintf([ ...
                    'The requested trend has polynomial degree %d and ' ...
                    'requires %d coefficients, but trendb contains %d.\n' ...
                    'Expected form: %s.\n\n' ...
                    'The supplied coefficients specify %s.\n' ...
                    'Missing %d coefficient(s): %s.\n' ...
                    '\n' ...
                    'Provide trendb = %s.'], ...
                    trendSpec.order,expectedTrendCoefficients,numel(trendb), ...
                    polynomialCoefficientTemplate(trendSpec.order), ...
                    polynomialCoefficientFormula(trendb,'t'), ...
                    missingTrendb,missingTrendTerms, ...
                    polynomialCoefficientVectorTemplate( ...
                    expectedTrendCoefficients));
            end
            error('FSDA:simulateTS:WrongInput', ...
                '%s',wrapErrorMessage(errorMessage,80))
        end
        Xtrend = Seq(:,1:trendSpec.order+1);
        yhattrend=Xtrend*trendb(:);
    end
else
    % Controls on the trend component
    if ~isempty(trendb)
        error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
            ['A trend is not requested, but trendb contains %d coefficient(s): %s.\n' ...
            'These coefficients are unused.\n\nSpecify model.trend or set trendb = [].'], ...
            numel(trendb),formatCoefficientVector('trendb',trendb)),80))
    end

    Xtrend=Seq(:,1);
    trendb=0;
    yhattrend=zeros(T,1);
end

%% checks on the explanatory variables
% Define nexpl = number of explanatory variables.
isemptyX=isempty(X);
if isemptyX
    % nexpl = number of potential explanatory variables.
    nexpl=0;
elseif isscalar(X)
    nexpl=X;
    X=randn(T,nexpl);
else
    nexpl=size(X,2);
end

if nocheck == false
    % Controls on the explanatory variables component.
    if isempty(X) && ~isempty(Xb)
        error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
            ['No explanatory-variable columns are requested because model.X is empty.\n' ...
            'All %d coefficient(s) in %s are unused.\n\n' ...
            'Specify model.X with one column per coefficient, or set model.Xb = [].'], ...
            numel(Xb),formatCoefficientVector('model.Xb',Xb)),80))
    end

    if isempty(Xb) && ~isempty(X)
        error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
            ['The requested explanatory-variable component has %d column(s) ' ...
            'and requires one coefficient per column.\n' ...
            '\nMissing coefficients: %s.\n\n' ...
            'Provide model.Xb = %s.'], ...
            nexpl,formatMissingDesignCoefficients('Xb',nexpl,'X'), ...
            coefficientVectorTemplate(nexpl)),80))
    end

    if ~isempty(X) && numel(Xb)~=nexpl
        if numel(Xb)>nexpl
            unusedXb=formatUnusedCoefficients('Xb',Xb,nexpl+1);
            xFormula=explanatoryCoefficientFormula(X,Xb(1:nexpl));
            errorMessage=sprintf([ ...
                'The requested explanatory-variable component has %d column(s) ' ...
                'and requires %d coefficients.\n' ...
                'The supplied coefficients specify %s.\n\n' ...
                '%s\n\n' ...
                'Provide model.Xb = %s.'], ...
                nexpl,nexpl,xFormula,unusedXb,coefficientVectorTemplate(nexpl));
        else
            missingXb=formatMissingDesignCoefficients( ...
                'Xb',nexpl,'X',numel(Xb)+1);
            errorMessage=sprintf([ ...
                'The requested explanatory-variable component has %d column(s) ' ...
                'and requires %d coefficients, but Xb contains %d.\n' ...
                '\n' ...
                'The supplied coefficients specify %s.\n' ...
                'Missing coefficient(s): %s.\n' ...
                '\nProvide model.Xb = %s.'], ...
                nexpl,nexpl,numel(Xb), ...
                explanatoryCoefficientFormula(X,Xb),missingXb, ...
                coefficientVectorTemplate(nexpl));
        end
        error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(errorMessage,80))
    end

    % Controls on level shift component.
    if isempty(lshift) && ~isempty(lshiftb)
        error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
            ['A level shift is not requested because model.lshift is empty.\n' ...
            'The coefficient(s) in %s are unused.\n\n' ...
            'Specify model.lshift or set model.lshiftb = [].'], ...
            formatCoefficientVector('model.lshiftb',lshiftb)),80))
    end

    if isempty(lshiftb) && ~isempty(lshift)
        error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
            ['The requested level shift at position %g requires one scalar ' ...
            'coefficient, model.lshiftb.\n' ...
            '\nMissing coefficient: lshiftb(1), the level-shift magnitude.\n\n' ...
            'Provide model.lshiftb = betaLS.'],lshift),80))
    end

    if ~isempty(lshiftb) && numel(lshiftb)~=1
        if numel(lshiftb)>1
            unusedLshiftb=formatUnusedCoefficients('lshiftb',lshiftb,2);
            error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
                ['The requested level shift at position %g has one level-shift ' ...
                'term and requires a scalar coefficient.\n' ...
                'The level shift is specified using lshiftb(1) = %s.\n' ...
                '\n%s\n\n' ...
                'Provide model.lshiftb = betaLS.'], ...
                lshift,formatCoefficientValue(lshiftb(1)),unusedLshiftb),80))
        else
            error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
                ['The requested level shift requires one scalar coefficient, ' ...
                'but model.lshiftb has an invalid size.\n' ...
                'Provide model.lshiftb = betaLS.']),80))
        end
    end

    if ~isempty(lshift) && lshift<=1 && lshift> T
        error('FSDA:simulateTS:WrongInput','Level shift must be an interger in the range 1 T')
    end

end


%% checks on the seasonal component
if seasonal==0; seasonal=[]; end
varampl=0;
seasonalBasisDimension=0;
seasonalPenaltyActive=seasonalitySpec.enabled && ...
    strcmp(seasonalitySpec.evolution,'penalized');
if (seasonalPenaltyActive || ...
        (seasonalitySpec.isDummy && seasonalitySpec.enabled)) && ...
        ~(isnumeric(s) && isscalar(s) && isfinite(s) && ...
        s>=2 && s==fix(s))
    if seasonalPenaltyActive
        error('FSDA:simulateTS:WrongInput', ...
            'Penalized seasonality requires an integer seasonal period s >= 2.')
    else
        error('FSDA:simulateTS:WrongInput', ...
            'Dummy seasonality requires an integer seasonal period s >= 2.')
    end
end
nYears=ceil(T/s);

if seasonalPenaltyActive
    if nYears<=seasonalitySpec.differenceOrder
        error('FSDA:simulateTS:WrongInput', ...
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
            error('FSDA:simulateTS:WrongInput', ...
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
    Xseaso=sparse(T,nYears*seasonalBasisDimension);
    for iy=0:nYears-1
        rows=find(yearIndex==iy);
        cols=iy*seasonalBasisDimension+(1:seasonalBasisDimension);
        Xseaso(rows,cols)=seasonalProfileBasis(seasonIndex(rows),:);
    end
    if seasonalitySpec.isDummy
        seasonal=1;
    end
    nseaso=size(Xseaso,2);
elseif seasonalitySpec.isDummy && seasonalitySpec.enabled
    if ~(isnumeric(seasonal) && isscalar(seasonal) && ...
            isfinite(seasonal) && ismember(seasonal,[0 1]))
        error('FSDA:simulateTS:WrongInput', ...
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
        yearScale=max(nYears-1,1);
        yearCoordinate=(yearIndex-(nYears-1)/2)/yearScale;
        seasonalTimeOrder=seasonalitySpec.timeOrder;
        Xseaso=zeros(T,ncontrast*(seasonalTimeOrder+1));
        for ig=0:seasonalTimeOrder
            cols=ig*ncontrast+(1:ncontrast);
            Xseaso(:,cols)=bsxfun(@times,XseasonContrast, ...
                yearCoordinate.^ig);
        end
        seasonalBasisDimension=size(Xseaso,2);
        nseaso=size(Xseaso,2);
    else
        nseaso=0;
        Xseaso=[];
    end
elseif ~isempty(seasonal) && seasonal >0
    sstring=num2str(seasonal);
    if seasonal>100
        varampl=str2double(sstring(1));
        seasonal=str2double(sstring(2:3));
    else
        varampl=0;
    end

    if seasonal < 1 || seasonal >floor(s/2)
        error('FSDA:simulateTS:WrongInput',['Seasonal component must be an integer between 1 and ' num2str(floor(s/2))])
    end

    Xseaso=zeros(T,seasonal*2);
    for j=1:seasonal
        Xseaso(:,2*j-1:2*j)=[cos(j*2*pi*seq/s) sin(j*2*pi*seq/s)];
    end
    % Remark: when s is even, the sine term disappears for j=s/2 and so the
    % maximum number of trigonometric terms is s-1.
    if seasonal==(s/2)
        Xseaso=Xseaso(:,1:end-1);
    end
    nseaso=size(Xseaso,2);
else
    Xseaso=[];
    nseaso=0;
end

if seasonalPenaltyActive && ~isempty(seasonalb) && ~isvector(seasonalb)
    if ~isequal(size(seasonalb),[nYears seasonalBasisDimension])
        error('FSDA:simulateTS:WrongInput','%s', ...
            wrapErrorMessage(seasonalCoefficientShapeMessage( ...
            seasonalitySpec,s,T,nYears,seasonalBasisDimension,seasonalb),80))
    end
    seasonalb=reshape(seasonalb',[],1);
end

if nocheck == false
    % Controls on the seasonal component.
    if isempty(seasonal) && ~isempty(seasonalb)
        error('FSDA:simulateTS:WrongInput','%s', ...
            wrapErrorMessage(seasonalNotRequestedMessage(seasonalb),80))
    end

    if isempty(seasonalb) && ~isempty(seasonal)
        error('FSDA:simulateTS:WrongInput','%s', ...
            wrapErrorMessage(seasonalCoefficientMismatchMessage(seasonalitySpec,s,T,nYears, ...
            nseaso,varampl,seasonalBasisDimension,seasonalPenaltyActive, ...
            seasonalb),80))
    end

    if ~isempty(seasonal) && numel(seasonalb)~=nseaso+varampl
        error('FSDA:simulateTS:WrongInput','%s', ...
            wrapErrorMessage(seasonalCoefficientMismatchMessage(seasonalitySpec,s,T,nYears, ...
            nseaso,varampl,seasonalBasisDimension,seasonalPenaltyActive, ...
            seasonalb),80))
    end
end


%% checks on the AR component
if isscalar(ARp) && ARp==0; ARp=[]; end
if nocheck == false
    % Controls on the AR component.
    if isempty(ARp) && ~isempty(ARb)
        error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
            ['No autoregressive lags are requested because model.ARp is empty.\n' ...
            'All %d coefficient(s) in %s are unused.\n\n' ...
            'Specify model.ARp or set model.ARb = [].'], ...
            numel(ARb),formatCoefficientVector('model.ARb',ARb)),80))
    end

    if isempty(ARb) && ~isempty(ARp)
        error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(sprintf( ...
            ['The requested autoregressive component has lags %s and requires ' ...
            'one coefficient per lag.\n' ...
            '\nMissing coefficients: %s.\n\n' ...
            'Provide model.ARb = %s in the same order as model.ARp.'], ...
            mat2str(ARp(:).'),formatARMissingCoefficients(ARp,1), ...
            formatARCoefficientTemplate(ARp)),80))
    end

    if ~isempty(ARp) && numel(ARb)~=numel(ARp)
        if numel(ARb)>numel(ARp)
            unusedARb=formatUnusedCoefficients('ARb',ARb,numel(ARp)+1);
            usedARb=ARb(1:numel(ARp));
            arFormula=arCoefficientFormula(ARp,usedARb,ARIMAX);
            errorMessage=sprintf([ ...
                'The requested autoregressive component has %d lag(s) and ' ...
                'requires %d coefficients.\n' ...
                'The AR component is specified as %s.\n\n' ...
                '%s\n\n' ...
                'Provide model.ARb = %s in the same order as model.ARp.'], ...
                numel(ARp),numel(ARp),arFormula,unusedARb, ...
                formatARCoefficientTemplate(ARp));
        else
            missingARb=formatARMissingCoefficients(ARp,numel(ARb)+1);
            errorMessage=sprintf([ ...
                'The requested autoregressive component has %d lag(s) and ' ...
                'requires %d coefficients, but ARb contains %d.\n' ...
                '\n' ...
                'The supplied coefficients specify %s.\n' ...
                'Missing coefficient(s): %s.\n' ...
                '\nProvide model.ARb = %s in the same order as model.ARp.'], ...
                numel(ARp),numel(ARp),numel(ARb), ...
                arCoefficientFormula(ARp,ARb,ARIMAX),missingARb, ...
                formatARCoefficientTemplate(ARp));
        end
        error('FSDA:simulateTS:WrongInput','%s',wrapErrorMessage(errorMessage,80))
    end
end


%% checks on residuals definition
if isempty(residuals)
    if isempty(sigmaeps) && isempty(signal2noiseratio)
        signal2noiseratio=1; % No input for residual -> default setting.
        disp(['None of the inputs for simulating residuals has been specified. ' ...
            'The default value signal2noiseratio=1 will be considered.'])
    elseif ~isempty(sigmaeps) && ~isempty(signal2noiseratio)
        disp(['Warning: both sigmaeps and signal2noiseratio have been specified. ' ...
            'The value of signal2noiseratio will be ignored.'])
    end
else
    if nocheck == false
        if size(residuals,1)~=T || size(residuals,2)~=nsim
            disp('Warning: The residual matrix must be T x nsim')
            error('FSDA:simulateTS:WrongInput','Specify a residual matrix with the correct dimension')
        end
    end
    if ~isempty(sigmaeps) || ~isempty(signal2noiseratio)
        disp(['Warning: even though one between sigmaeps and signal2noiseratio has been specified, ' ...
            'only the input residuals will be considered in the simulation.'])
    end
end


%%  Define the explanatory variable associated to the level shift component
if lshift>0
    if lshift>T-1
        disp('Warning: position of level shift cannot be greater than T-1')
        error('FSDA:simulateTS:WrongInput','Wrong position of level shift component')
    end
    % Xlshift = explanatory variable associated with level shift Xlshift is
    % 0 up to lsh-1 and 1 from lsh to T.
    Xlshift= [zeros(lshift-1,1);ones(T-lshift+1,1)];
end

if varampl>0
    seasonalb_linpart=seasonalb(1:end-varampl);
    seasonalb_nonlinpart=seasonalb(end-varampl+1:end);
else
    seasonalb_linpart=seasonalb;
    seasonalb_nonlinpart=[];
end

%% Compute the underlying components of the signal of the time series
% beta0 = vector that will contain all the coefficients of the model.
% The order of the coefficients is:
% - trend component,
% - linear part of the seasonal component,
% - explanatory variables,
% - non linear part of the seasonal component,
% - level shift,
% - beta=[trendb(:); seasonalb_linpart(:); Xb(:); seasonalb_nonlinpart(:); lshiftb(:)];

if ~trendSpec.isHP && ~isempty(trend)
    yhattrend = Xtrend * trendb(:);
end

if seasonal > 0
    yhatseaso = Xseaso * seasonalb_linpart(:);

    if varampl > 0
        Xtre      = 1 + Seq(:,2:varampl+1)*seasonalb_nonlinpart(:);
        yhatseaso = Xtre .* yhatseaso;
    end
else
    yhatseaso=0;
end

if isemptyX
    yhatX=0;
else
    % Note the order of coefficients is trend, linear part of seasonal
    % component, expl variables, non linear part of seasonal component,
    % level shift.
    yhatX = X*Xb(:);
end

if lshift >0
    yhatlshift = lshiftb * Xlshift;
else
    yhatlshift=0;
end

% Simulated values, formed by: trend (yhattrend), (time varying) seasonal
% (yhatseaso), explanatory variables (yhatX) and level shift (yhatlshift)
signal = yhattrend + yhatseaso + yhatX + yhatlshift;

%% Final simulated time series y, with or without autoregressive component
if isempty(ARb)
    % No autoregressive part.
    if isempty(residuals)
        % Calculate the std err of the residuals (if not provided).
        if isempty(sigmaeps)
            varsignal = var(signal);
            if varsignal>0
                sigmaeps= sqrt(varsignal/signal2noiseratio);
            else
                sigmaeps= sqrt(1/signal2noiseratio);
            end
        end
        % Simulate the irregular component.
        residuals = sigmaeps * randn(T,nsim);
    end
    % y is the final simulated time series (signal + irregular component).
    irregular = residuals;
    y = signal*ones(1,nsim) + irregular;
else
    % Add autoregressive part to the irregular.
    % Be reasonable with the number of autoregressive components.
    if length(ARb)>6
        disp('Number of autoregressive components is too big and can create model instability: it is set to 6');
        ARp=ARp(1:6);
        ARb=ARb(1:6);
    end
    ARb_all=zeros(1,max(ARp));
    ARb_all(ARp)=ARb;
    if ARIMAX==false
        % AR components on residuals.
        % Calculate the std err of the residuals (if not provided).
        if isempty(residuals)
            if isempty(sigmaeps)
                varsignal = var(signal);
                if varsignal>0
                    sigmaeps= sqrt(varsignal/signal2noiseratio);
                else
                    sigmaeps= sqrt(1/signal2noiseratio);
                end
            end
        end
        if exist('regARIMA','file') && isempty(residuals)>0
            % Use the Econometric toolbox if present: regARIMA.
            Mdl1 = regARIMA('Intercept',0,'AR',num2cell(ARb_all),'Beta',1,'Variance',sigmaeps^2);
            % arima generates ARIMAX models:
            % Mdl1 = arima('AR',num2cell(ARb), 'Beta',1,'Variance',sigmaeps^2);
            [y , irregular] = simulate(Mdl1,T,'X',signal,'NumPaths',nsim);
        else
            % Simulate the data y(t) without the Econometrics toolbox.
            % For more details see files:
            % R2019b\toolbox\econ\econ\@regARIMA\simulate.m
            % R2019b\toolbox\econ\econ\@ARIMA\simulate.m
            % R2019b\toolbox\econ\econ\+internal\+econ\simulateStandardizedVariates.m
            LagsAR = 1:length(ARb_all);
            LagsMA = 0;
            coefficients = [0  ARb_all  1];  % ARIMA coefficient vector
            I      = ones(1,nsim);
            maxPQ  = length(ARb_all);
            Y      = zeros(T+maxPQ,nsim);
            E      = Y;
            if isempty(residuals)
                Z      = randn(T,nsim);
                E((maxPQ + 1:end),:)=Z * sigmaeps;
            else
                E((maxPQ + 1:end),:)=residuals;
            end
            for t = (maxPQ + 1):T+maxPQ
                data   = [I;  Y(t - LagsAR,:);  E(t - LagsMA,:)];
                Y(t,:) = coefficients * data;
            end
            Y = Y(maxPQ + 1:T+maxPQ,:);
            irregular = E(maxPQ+1:T+maxPQ,:);
            y = signal*ones(1,nsim) + Y;
        end
    else
        % AR components on dependent variable.
        if ~isempty(residuals) % residuals provided.
            [y,irregular,~]=simulateARIMAX(T,nsim,ARb_all,residuals,signal);
        elseif ~isempty(sigmaeps) % sigmaeps fixed.
            [y,irregular,~]=simulateARIMAX(T,nsim,ARb_all,sigmaeps,signal);
        else % search sigmaeps depending on signal2noiseratio.
            varSignal=var(signal);
            if varSignal>eps
                disp('Iterative search of sigmaeps depending on the desired signal2noise ratio.')
                S2NR=zeros(1000,1);
                se=zeros(1001,1);
                se(1)=varSignal;
                niter=0;
                conv=0;
                while conv==0 && niter<1000
                    niter=niter+1;
                    [y,irregular,S2NR(niter)]=simulateARIMAX(T,nsim,ARb_all,se(niter),signal);
                    if abs(S2NR(niter)-signal2noiseratio)/signal2noiseratio<1e-5
                        conv=1;
                        sigmaeps=se(niter);
                    else
                        c=S2NR(niter)/signal2noiseratio;
                        se(niter+1)=se(niter)*c;
                        if se(niter+1)>10e50
                            conv=-1;
                        end
                    end
                end
                if conv==1
                    disp(['After ' num2str(niter) ' iterations, the desired value of signal2noise ratio has been reached with sigmaeps = ' num2str(sigmaeps)])
                elseif conv==-1
                    rows=(S2NR>eps);
                    [~,pos]=min(abs(signal2noiseratio-S2NR(rows)));
                    disp('Warning: the desired signal2noiseratio is too low, impossible to obtain without sigmaeps going to infinity.')
                    disp(['The value of signal2noise ratio closest to the desired one is ' num2str(S2NR(pos)) ', obtained with sigmaeps = ' num2str(se(pos))])
                else
                    [~,pos]=min(abs(signal2noiseratio-S2NR));
                    sigmaeps=se(pos);
                    disp(['After ' num2str(niter) ' iterations, the value of signal2noise ratio closest to the desired one is ' num2str(S2NR(pos)) ','])
                    disp(['obtained with sigmaeps = ' num2str(sigmaeps)])
                end
            else
                disp('The signal has no variance. Simulations are generated with sigmaeps = 1.')
                [y,irregular,~]=simulateARIMAX(T,nsim,ARb_all,1,signal);
            end
        end

    end
end


%% Output structure
out=struct;
out.y=y;
out.signal=signal;
out.trend=yhattrend;
out.seasonal=yhatseaso;
out.X=yhatX;
out.lshift=yhatlshift;
out.irregular=irregular;
if isempty(ARb) || ~any(ARb(:)~=0)
    out.AR=zeros(T,nsim);
else
    out.AR=bsxfun(@minus,bsxfun(@minus,y,signal),irregular);
end
out.model = model;
out.rowTimes=[];

% Write to file the simulated data
if ~isempty(FileNameOutput)
    writematrix(y,FileNameOutput,'delimiter',';')
end

% label the x axis using appropriate dates.
if ~isempty(RowTimes)
    datesnumeric=RowTimes;
    out.rowTimes=RowTimes;
elseif ~isempty(StartDate)
    IniYear=StartDate(1);
    FinalYear=IniYear+ceil(T/s);
    [years, months] = meshgrid(IniYear:FinalYear, 1:12/s:12);
    years=years(1:T);
    months=months(1:T);
    % Convert date and time to serial date number:
    % datesnumeric=datenum(years(:), months(:), 1);
    datesnumeric=datetime(years(:), months(:), 1);
    % datetime(StartDate(1),StartDate(2),1)+calmonths(0:(T-1))
else
    datesnumeric=1:T;
end

%% Create plots
if plots==1
    % if nsim>1, we plot only the first simulated series
    % some general plot settings
    vlt15 = verLessThan('matlab', '7.15');
    %clr = 'bkrgmcy';
    %syb = {'-','--','-.',':','-','--','-.'};
    FontSize    = 12;
    SizeAxesNum = 12;

    % Separate the autoregressive contribution from the innovations. This
    % decomposition is Y = signal + AR contribution + innovations.
    autoregressivePlot=out.AR(:,1);
    irregularPlot=irregular(:,1);
    hasARmodel=~isempty(ARb) && any(ARb(:)~=0);
    hasAutoregressive=hasARmodel && any(autoregressivePlot(:)~=0);

    if samescale
        % yscale to keep uniform across the plots
        [minV,maxV]=minmax(y(:,1),signal,yhattrend,yhatseaso, ...
            yhatlshift,yhatX,autoregressivePlot,irregularPlot);
    end

    % Minimum value for xlim.
    if isempty(RowTimes) && isempty(StartDate)
        minxlim=1;
        maxxlim=T;
    else
        minxlim=min(datesnumeric);
        maxxlim=max(datesnumeric);
    end

    % Decide which components have a nonzero contribution in the simulation.
    hasTrend=any(yhattrend(:)~=0);
    hasSeasonal=any(yhatseaso(:)~=0);
    hasLevelShift=any(yhatlshift(:)~=0);
    hasExplanatory=any(yhatX(:)~=0);
    hasSignal=any(signal(:)~=0);
    hasIrregular=any(irregularPlot(:)~=0);

    panelValues={y(:,1)};
    panelTitles={'Final simulated data'};
    if hasSignal
        signalComponents={};
        if hasTrend
            signalComponents{end+1}='TR';
        end
        if hasSeasonal
            signalComponents{end+1}='SE';
        end
        if hasLevelShift
            signalComponents{end+1}='LS';
        end
        if hasExplanatory
            signalComponents{end+1}='X';
        end
        panelValues{end+1}=signal(:);
        panelTitles{end+1}=['Signal (' strjoin(signalComponents,'+') ')'];
    end
    if hasTrend
        panelValues{end+1}=yhattrend(:);
        panelTitles{end+1}='Trend (TR)';
    end
    if hasSeasonal
        panelValues{end+1}=yhatseaso(:);
        panelTitles{end+1}='Seasonal (SE)';
    end
    if hasLevelShift
        panelValues{end+1}=yhatlshift(:);
        panelTitles{end+1}='Level shift (LS)';
    end
    if hasExplanatory
        panelValues{end+1}=yhatX(:);
        panelTitles{end+1}='Explanatory variables (X)';
    end
    if hasAutoregressive
        panelValues{end+1}=autoregressivePlot(:);
        panelTitles{end+1}='Autoregressive component (AR)';
    end
    if hasIrregular
        panelValues{end+1}=irregularPlot(:);
        panelTitles{end+1}='Irregular (I)';
    end

    nPlotPanels=numel(panelTitles);
    nPlotColumns=ceil(sqrt(nPlotPanels));
    nPlotRows=ceil(nPlotPanels/nPlotColumns);
    for ipanel=1:nPlotPanels
        ax=subplot(nPlotRows,nPlotColumns,ipanel);
        plot(ax,datesnumeric,panelValues{ipanel});
        if samescale
            ylim(ax,[minV,maxV]);
        elseif strcmp(panelTitles{ipanel},'Level shift (LS)')
            % Add a small margin so a one-sided level shift does not touch
            % the top or bottom of its panel. Include zero in the limits.
            lsValues=panelValues{ipanel};
            lsValues=lsValues(isfinite(lsValues));
            if ~isempty(lsValues)
                lsMin=min([0;lsValues(:)]);
                lsMax=max([0;lsValues(:)]);
                lsRange=lsMax-lsMin;
                if lsRange>0
                    lsPadding=0.05*lsRange;
                    ylim(ax,[lsMin-lsPadding,lsMax+lsPadding]);
                end
            end
        end
        title(ax,panelTitles{ipanel},'Interpreter','none', ...
            'FontSize',FontSize+2);
        xlim(ax,[minxlim,maxxlim]);
        if ~isempty(StartDate) && isempty(RowTimes)
            if ~verLessThanFS('8.4')
                set(ax,'XTickLabelRotation',90);
            end
            datetick(ax,'x','mmm-yy','keepticks');
        elseif isdatetime(datesnumeric) && ~isempty(RowTimes)
            if ~verLessThanFS('8.4')
                set(ax,'XTickLabelRotation',90);
            end
        end
        if ~vlt15
            set(ax,'FontSize',SizeAxesNum,'Box','on','BoxStyle','full');
        else
            set(ax,'FontSize',SizeAxesNum,'Box','on');
        end
    end

end
    function [minV,maxV]=minmax(varargin)
        % returns the minimum and the maximum of all vectors in varargin,
        % omitting vectors with only one value (scalars).
        N = nargin;
        minmaxout = nan(N,2);
        for i1 = 1:N
            p1 = varargin{i1};
            if length(p1)>1
                minmaxout(i1,:) = [min(p1) max(p1)];
            end
        end
        minV = min(minmaxout(:,1),[],'omitnan');
        maxV = max(minmaxout(:,2),[],'omitnan');
    end
end


function text=formatCoefficientVector(fieldName,coefficients)
text=[fieldName ' = ' formatCoefficientArray(coefficients)];
end

function text=formatCoefficientArray(coefficients)
if isnumeric(coefficients) || islogical(coefficients)
    text=mat2str(coefficients(:).',15);
elseif ischar(coefficients)
    text=['''' coefficients ''''];
else
    text=['<' class(coefficients) ' value>'];
end
end

function text=formatCoefficientValue(value)
if isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value)
    text=sprintf('%.15g',value);
elseif isnumeric(value) || islogical(value)
    text=mat2str(value,15);
else
    text=['<' class(value) ' value>'];
end
end

function text=formatUnusedCoefficients(fieldName,coefficients,firstUnused)
values=coefficients(:);
lastUnused=numel(values);
if firstUnused>lastUnused
    text='No unused coefficients.';
    return
end
if lastUnused-firstUnused+1<=8
    entries=cell(1,lastUnused-firstUnused+1);
    for j=firstUnused:lastUnused
        entries{j-firstUnused+1}=sprintf('%s(%d) = %s', ...
            fieldName,j,formatCoefficientValue(values(j)));
    end
    text=['Unused coefficient(s): ' strjoin(entries,', ') '.'];
else
    text=sprintf('Unused coefficients %s(%d:%d) = %s.', ...
        fieldName,firstUnused,lastUnused, ...
        formatCoefficientArray(values(firstUnused:lastUnused)));
end
end

function text=coefficientVectorTemplate(numberCoefficients)
if numberCoefficients==0
    text='[]';
elseif numberCoefficients<=6
    names=cell(1,numberCoefficients);
    for j=1:numberCoefficients
        names{j}=sprintf('beta%d',j);
    end
    text=['[' strjoin(names,', ') ']'];
else
    text=sprintf('[beta1, beta2, ..., beta%d]',numberCoefficients);
end
end

function text=polynomialCoefficientVectorTemplate(degreePlusOne)
if degreePlusOne<=6
    names=cell(1,degreePlusOne);
    for j=1:degreePlusOne
        names{j}=sprintf('beta%d',j);
    end
    text=['[' strjoin(names,', ') ']'];
else
    text=sprintf('[beta1, beta2, ..., beta%d]',degreePlusOne);
end
end

function text=polynomialCoefficientTemplate(degree)
terms=cell(1,degree+1);
for j=0:degree
    if j==0
        terms{j+1}=sprintf('beta%d',j+1);
    elseif j==1
        terms{j+1}=sprintf('beta%d*t',j+1);
    else
        terms{j+1}=sprintf('beta%d*t^%d',j+1,j);
    end
end
text=strjoin(terms,' + ');
end

function text=polynomialMissingCoefficientDescription(coefficients,degree)
firstMissing=numel(coefficients)+1;
lastExpected=degree+1;
terms=cell(1,lastExpected-firstMissing+1);
for index=firstMissing:lastExpected
    power=index-1;
    if power==0
        term='constant term';
    elseif power==1
        term='t term';
    else
        term=sprintf('t^%d term',power);
    end
    terms{index-firstMissing+1}=sprintf('trendb(%d) for the %s', ...
        index,term);
end
text=strjoin(terms,', ');
end

function text=polynomialCoefficientFormula(coefficients,variable)
coefficients=coefficients(:);
terms={};
for index=1:numel(coefficients)
    value=coefficients(index);
    if isreal(value) && value==0
        continue
    end
    power=index-1;
    if power==0
        basis='';
    elseif power==1
        basis=variable;
    else
        basis=sprintf('%s^%d',variable,power);
    end
    term=numericCoefficientTerm(value,basis);
    if isempty(terms)
        if isreal(value) && value<0
            terms{end+1}=['-' term]; %#ok<AGROW>
        else
            terms{end+1}=term; %#ok<AGROW>
        end
    elseif isreal(value) && value<0
        terms{end+1}=[' - ' term]; %#ok<AGROW>
    else
        terms{end+1}=[' + ' term]; %#ok<AGROW>
    end
end
if isempty(terms)
    text='0';
else
    text=[terms{:}];
end
end

function text=numericCoefficientTerm(value,basis)
valueText=formatCoefficientValue(abs(value));
if isempty(basis)
    text=valueText;
else
    text=[valueText '*' basis];
end
end

function text=formatMissingDesignCoefficients(fieldName,numberColumns,designName,firstMissing)
if nargin<4
    firstMissing=1;
end
lastMissing=numberColumns;
if firstMissing>lastMissing
    text='none';
elseif lastMissing-firstMissing+1<=8
    entries=cell(1,lastMissing-firstMissing+1);
    for index=firstMissing:lastMissing
        entries{index-firstMissing+1}=sprintf( ...
            '%s(%d) for %s(:,%d)',fieldName,index,designName,index);
    end
    text=strjoin(entries,', ');
else
    text=sprintf('%s(%d:%d), one coefficient for each remaining column of %s', ...
        fieldName,firstMissing,lastMissing,designName);
end
end

function text=explanatoryCoefficientFormula(X,coefficients)
coefficients=coefficients(:);
numberTerms=min(size(X,2),numel(coefficients));
terms=cell(1,numberTerms);
for index=1:numberTerms
    terms{index}=numericCoefficientTerm(coefficients(index), ...
        sprintf('X(:,%d)',index));
end
text=joinSignedTerms(terms,coefficients(1:numberTerms));
if isempty(text)
    text='0';
end
end

function text=joinSignedTerms(terms,coefficients)
if isempty(terms)
    text='';
    return
end
text=terms{1};
if isreal(coefficients(1)) && coefficients(1)<0
    text=['-' text];
end
for index=2:numel(terms)
    if isreal(coefficients(index)) && coefficients(index)<0
        text=[text ' - ' terms{index}]; %#ok<AGROW>
    else
        text=[text ' + ' terms{index}]; %#ok<AGROW>
    end
end
end

function text=formatARMissingCoefficients(ARp,firstMissing)
lastMissing=numel(ARp);
if firstMissing>lastMissing
    text='none';
elseif lastMissing-firstMissing+1<=8
    entries=cell(1,lastMissing-firstMissing+1);
    for index=firstMissing:lastMissing
        entries{index-firstMissing+1}=sprintf( ...
            'ARb(%d) is paired with lag %g (model.ARp(%d))', ...
            index,ARp(index),index);
    end
    text=strjoin(entries,', ');
else
    text=sprintf('ARb(%d:%d), corresponding to the remaining lags in model.ARp', ...
        firstMissing,lastMissing);
end
end

function text=formatARCoefficientTemplate(ARp)
names=cell(1,numel(ARp));
for index=1:numel(ARp)
    names{index}=sprintf('phi_%g',ARp(index));
end
if isempty(names)
    text='[]';
elseif numel(names)<=6
    text=['[' strjoin(names,', ') ']'];
else
    text=sprintf('[phi_%g, phi_%g, ..., phi_%g]', ...
        ARp(1),ARp(2),ARp(end));
end
end

function text=arCoefficientFormula(ARp,coefficients,ARIMAX)
coefficients=coefficients(:);
numberTerms=min(numel(ARp),numel(coefficients));
if ARIMAX
    lagVariable='y';
else
    lagVariable='e';
end
terms=cell(1,numberTerms);
for index=1:numberTerms
    terms{index}=numericCoefficientTerm(coefficients(index), ...
        sprintf('%s(t-%g)',lagVariable,ARp(index)));
end
text=joinSignedTerms(terms,coefficients(1:numberTerms));
if isempty(text)
    text='0';
end
end

function text=seasonalNotRequestedMessage(seasonalb)
text=sprintf([ ...
    'The requested seasonal specification has no seasonal component.\n' ...
    'All %d coefficient(s) in %s are unused.\n\n' ...
    'Specify a seasonal component or set model.seasonalb = [].'], ...
    numel(seasonalb),formatCoefficientVector('model.seasonalb',seasonalb));
end

function info=seasonalCoefficientInfo(seasonalitySpec,s,T,nYears, ...
    nseaso,varampl,seasonalBasisDimension,seasonalPenaltyActive)
info=struct;
info.s=s;
info.T=T;
info.nYears=nYears;
info.isDummy=seasonalitySpec.isDummy;
info.isPenalized=seasonalPenaltyActive;
info.harmonics=seasonalitySpec.harmonics;
info.degree=seasonalitySpec.timeOrder;
info.nBasis=seasonalBasisDimension;
info.nHarmonicCoefficients=nseaso;
info.kind='harmonic';

if info.isPenalized
    info.kind='penalized';
    info.expectedCount=nYears*seasonalBasisDimension;
    if info.isDummy
        component='dummy seasonal profiles';
        basis='centered seasonal contrasts';
    else
        component=sprintf('%d-harmonic seasonal profiles',info.harmonics);
        basis='harmonic basis coefficients';
    end
    info.description=sprintf( ...
        'period s=%g, %s with penalized year-to-year evolution', ...
        s,component);
    info.form=sprintf([ ...
        'seasonal(t) is the seasonal-basis profile for year(t) and ' ...
        'phase(t), using %s'],basis);
    info.template=sprintf([ ...
        'a %d-by-%d matrix (years by seasonal-basis coefficients), or ' ...
        'a vector of %d entries in year-block order'], ...
        nYears,seasonalBasisDimension,info.expectedCount);
elseif info.isDummy
    info.kind='dummy';
    info.degree=seasonalitySpec.timeOrder;
    ncontrast=s-1;
    info.nBasis=ncontrast;
    info.expectedCount=ncontrast*(info.degree+1);
    if info.degree==0
        evolution='fixed';
    else
        evolution=sprintf('polynomial evolution of degree %d',info.degree);
    end
    info.description=sprintf( ...
        'period s=%g, dummy seasonality with %s',s,evolution);
    degreeTerms=cell(1,info.degree+1);
    for j=0:info.degree
        if j==0
            degreeTerms{j+1}='beta_0';
        elseif j==1
            degreeTerms{j+1}='u(t)*beta_1';
        else
            degreeTerms{j+1}=sprintf('u(t)^%d*beta_%d',j,j);
        end
    end
    info.form=sprintf([ ...
        'seasonal(t) = C(phase(t),:) * (%s), where C is the centered ' ...
        'seasonal-contrast basis'],strjoin(degreeTerms,' + '));
    info.template=sprintf([ ...
        'a vector of %d coefficients in degree-block order, with %d ' ...
        'centered contrast coefficients per degree block'], ...
        info.expectedCount,ncontrast);
    info.provide=sprintf('seasonalb = %s in degree-block order', ...
        coefficientVectorTemplate(info.expectedCount));
else
    info.kind='harmonic';
    info.degree=varampl;
    info.expectedCount=nseaso+varampl;
    if info.degree==0
        evolution='fixed';
    else
        evolution=sprintf('polynomial evolution of degree %d',info.degree);
    end
    info.description=sprintf( ...
        'period s=%g, harmonic seasonality with %s and %s profile', ...
        s,harmonicCountDescription(info.harmonics),evolution);
    harmonicForm=harmonicSeasonalFormulaTemplate(s,info.harmonics);
    if info.degree==0
        info.form=harmonicForm;
    else
        amplitudeTerms=cell(1,info.degree+1);
        amplitudeTerms{1}='1';
        for j=1:info.degree
            powerName=sprintf('beta%d',nseaso+j);
            if j==1
                amplitudeTerms{j+1}=[powerName '*t'];
            else
                amplitudeTerms{j+1}=sprintf('%s*t^%d',powerName,j);
            end
        end
        info.form=sprintf('(%s) * (%s)', ...
            strjoin(amplitudeTerms,' + '),harmonicForm);
    end
    info.template=coefficientVectorTemplate(info.expectedCount);
    info.provide=['seasonalb = ' info.template];
end
if info.isPenalized
    info.provide=sprintf([ ...
        'model.seasonalb as a %d-by-%d matrix or a %d-entry vector ' ...
        'in year-block order'],nYears,seasonalBasisDimension, ...
        info.expectedCount);
end
end

function text=seasonalCoefficientMismatchMessage(seasonalitySpec,s,T,nYears, ...
    nseaso,varampl,seasonalBasisDimension,seasonalPenaltyActive,seasonalb)
info=seasonalCoefficientInfo(seasonalitySpec,s,T,nYears,nseaso,varampl, ...
    seasonalBasisDimension,seasonalPenaltyActive);
received=numel(seasonalb);
if received<info.expectedCount
    missing=seasonalMissingCoefficientDescription(info,received+1);
    countExplanation=seasonalCoefficientCountExplanation(info);
    if received==0
        suppliedText='No seasonal coefficients were supplied.';
    else
        suppliedForm=seasonalSuppliedForm(info,seasonalb);
        suppliedText=sprintf( ...
            'The supplied coefficients specify the partial seasonal form %s.', ...
            suppliedForm);
    end
    text=sprintf([ ...
        'The requested seasonal specification is %s.\n' ...
        'Expected seasonal form: %s.\n\n' ...
        '%s\n\n' ...
        'Required layout: %s.\n' ...
        'Received %s (%d coefficient(s)).\n' ...
        '%s\n\n' ...
        'Missing coefficient(s): %s.\n' ...
        'Provide %s.'], ...
        info.description,info.form,countExplanation,info.template, ...
        formatCoefficientVector('seasonalb',seasonalb),received, ...
        suppliedText,missing,info.provide);
elseif received>info.expectedCount
    usedCoefficients=seasonalb(1:info.expectedCount);
    suppliedForm=seasonalSuppliedForm(info,usedCoefficients);
    unused=formatUnusedCoefficients('seasonalb',seasonalb, ...
        info.expectedCount+1);
    evolutionHint='';
    if ~seasonalitySpec.isModern && ...
            strcmpi(seasonalitySpec.type,'harmonic') && ...
            seasonalitySpec.timeOrder>0 && ...
            seasonalitySpec.harmonics>=1
        evolvingSeasonalCode=100*seasonalitySpec.timeOrder+ ...
            seasonalitySpec.harmonics;
        evolutionHint=sprintf([ ...
            'Note: seasonalTimeOrder applies to dummy seasonality. For ' ...
            'degree-%d harmonic evolution, use model.seasonal = %d or ' ...
            'model.seasonality = struct(''type'',''harmonic'',''degree'',%d).'], ...
            seasonalitySpec.timeOrder,evolvingSeasonalCode, ...
            seasonalitySpec.timeOrder);
        evolutionHint=sprintf('%s\n\n',evolutionHint);
    end
    text=sprintf([ ...
        'The requested seasonal specification is %s.\n' ...
        'Expected seasonal form: %s.\n\n' ...
        'It requires %d coefficients; the seasonalb layout is %s.\n' ...
        'The seasonal component is specified as %s.\n\n' ...
        '%s\n\n' ...
        '%s' ...
        'Provide %s.'], ...
        info.description,info.form,info.expectedCount,info.template, ...
        suppliedForm,unused,evolutionHint,info.provide);
else
    text=sprintf([ ...
        'The requested seasonal specification is %s and requires %d ' ...
        'coefficients in this layout: %s.'], ...
        info.description,info.expectedCount,info.template);
end
end

function text=seasonalCoefficientCountExplanation(info)
if info.isPenalized
    text=sprintf([ ...
        'T/s = %d/%g = %.6g, so ceil(T/s) = %d seasonal years are ' ...
        'needed. Each year has %d basis coefficient(s), so %d*%d = %d ' ...
        'coefficients are needed.'], ...
        info.T,info.s,info.T/info.s,info.nYears,info.nBasis, ...
        info.nYears,info.nBasis,info.expectedCount);
elseif info.isDummy
    nBlocks=info.degree+1;
    if info.degree==0
        blockDescription='beta_0';
    elseif info.degree==1
        blockDescription='beta_0 and u(t)*beta_1';
    else
        blockDescription=sprintf('beta_0 through u(t)^%d*beta_%d', ...
            info.degree,info.degree);
    end
    text=sprintf([ ...
        'With s=%g, centering imposes a zero-sum constraint, leaving ' ...
        's-1 = %d independent seasonal contrasts per degree block.\n' ...
        'Degree %d uses %d blocks (%s), so %d*%d = %d coefficients ' ...
        'are needed.'], ...
        info.s,info.nBasis, ...
        info.degree,nBlocks,blockDescription,nBlocks,info.nBasis, ...
        info.expectedCount);
else
    text=sprintf([ ...
        'The seasonal basis has %d coefficient(s). Polynomial amplitude ' ...
        'evolution adds %d coefficient(s), giving %d in total.'], ...
        info.nHarmonicCoefficients,info.degree,info.expectedCount);
end
end

function text=seasonalCoefficientShapeMessage(seasonalitySpec,s,T,nYears, ...
    seasonalBasisDimension,seasonalb)
expectedCount=nYears*seasonalBasisDimension;
lastYearObservations=T-(nYears-1)*s;
yearExplanation=sprintf([ ...
    'T/s = %d/%g = %.6g, so ceil(T/s) = %d seasonal years; each ' ...
    'year needs one row of coefficients.'], ...
    T,s,T/s,nYears);
if lastYearObservations<s
    yearExplanation=sprintf([ ...
        '%s The final year has %d observations, but still needs its ' ...
        'own seasonal profile.'],yearExplanation,lastYearObservations);
end
if seasonalitySpec.isDummy
    seasonalType='dummy';
    basisExplanation=sprintf([ ...
        'Dummy seasonality uses s-1 = %d centered contrasts per year, ' ...
        'so %d columns are needed.'],s-1,seasonalBasisDimension);
else
    seasonalType='harmonic';
    numberHarmonics=seasonalitySpec.harmonics;
    if mod(s,2)==0 && numberHarmonics==s/2
        basisExplanation=sprintf([ ...
            '%d harmonics give %d basis coefficients per year; the sine ' ...
            'term at the Nyquist frequency is omitted, so %d columns ' ...
            'are needed.'],numberHarmonics,seasonalBasisDimension, ...
            seasonalBasisDimension);
    elseif numberHarmonics==1
        basisExplanation=sprintf([ ...
            'One harmonic has two basis coefficients per year: cosine ' ...
            'and sine, so %d columns are needed.'],seasonalBasisDimension);
    else
        basisExplanation=sprintf([ ...
            '%d harmonics give %d cosine/sine basis coefficients per year, ' ...
            'so %d columns are needed.'],numberHarmonics, ...
            seasonalBasisDimension,seasonalBasisDimension);
    end
end
text=sprintf([ ...
    'For penalized %s seasonality with period s=%g and T=%d:\n' ...
    '%s\n' ...
    '%s\n' ...
    'Therefore seasonalb must be %d-by-%d (years by basis coefficients), ' ...
    'or a %d-element vector in year-block order.\n\n' ...
    'Received matrix size %d-by-%d (%d entries).'], ...
    seasonalType,s,T,yearExplanation,basisExplanation,nYears, ...
    seasonalBasisDimension,expectedCount,size(seasonalb,1), ...
    size(seasonalb,2),numel(seasonalb));
if numel(seasonalb)>expectedCount
    text=sprintf('%s\nIt has %d extra entries.',text, ...
        numel(seasonalb)-expectedCount);
elseif numel(seasonalb)<expectedCount
    text=sprintf('%s\nIt has %d fewer entries than required.',text, ...
        expectedCount-numel(seasonalb));
else
    text=sprintf('%s\nThe entry count is correct, but the matrix shape is not.',text);
end
text=sprintf([ ...
    '%s\n\nUse a matrix of size %d-by-%d or a vector of length %d ' ...
    'in year-block order for seasonalb.'], ...
    text,nYears,seasonalBasisDimension,expectedCount);
end

function text=seasonalMissingCoefficientDescription(info,firstMissing)
lastMissing=info.expectedCount;
numberMissing=lastMissing-firstMissing+1;
if numberMissing<=0
    text='none';
elseif numberMissing<=6
    entries=cell(1,numberMissing);
    for index=firstMissing:lastMissing
        entries{index-firstMissing+1}=sprintf('seasonalb(%d), %s', ...
            index,seasonalCoefficientLabel(info,index));
    end
    text=strjoin(entries,'; ');
else
    text=sprintf('seasonalb(%d:%d), in the specified seasonal-basis layout', ...
        firstMissing,lastMissing);
end
end

function text=seasonalCoefficientLabel(info,index)
switch info.kind
    case 'harmonic'
        q=info.nHarmonicCoefficients;
        if index<=q
            labels=harmonicCoefficientLabels(info.s,info.harmonics);
            text=labels{index};
        else
            degree=index-q;
            if degree==1
                text=sprintf('beta%d, the coefficient of t in the seasonal amplitude',index);
            else
                text=sprintf('beta%d, the coefficient of t^%d in the seasonal amplitude',index,degree);
            end
        end
    case 'dummy'
        ncontrast=info.s-1;
        degreeBlock=floor((index-1)/ncontrast);
        contrastIndex=mod(index-1,ncontrast)+1;
        text=sprintf('degree block %d, centered seasonal contrast %d', ...
            degreeBlock,contrastIndex);
    otherwise
        yearIndex=floor((index-1)/info.nBasis)+1;
        basisIndex=mod(index-1,info.nBasis)+1;
        text=sprintf('year %d, seasonal-basis coefficient %d', ...
            yearIndex,basisIndex);
end
end

function text=seasonalSuppliedForm(info,coefficients)
switch info.kind
    case 'harmonic'
        text=harmonicSeasonalFormula(coefficients,info.s, ...
            info.harmonics,info.degree,info.nHarmonicCoefficients);
    case 'dummy'
        text=sprintf([ ...
            'a partial centered-contrast seasonal profile using %d of %d ' ...
            'coefficients in degree-block order'], ...
            numel(coefficients),info.expectedCount);
    otherwise
        text=sprintf([ ...
            'partial year-by-year seasonal profiles using %d of %d ' ...
            'seasonal-basis coefficients in year-block order'], ...
            numel(coefficients),info.expectedCount);
end
end

function labels=harmonicCoefficientLabels(s,numberHarmonics)
numberCoefficients=harmonicBasisCount(s,numberHarmonics);
labels=cell(1,numberCoefficients);
index=1;
for harmonic=1:numberHarmonics
    labels{index}=sprintf('beta%d, cosine coefficient for harmonic %d', ...
        index,harmonic);
    index=index+1;
    if ~(mod(s,2)==0 && harmonic==s/2)
        labels{index}=sprintf('beta%d, sine coefficient for harmonic %d', ...
            index,harmonic);
        index=index+1;
    end
end
end

function numberCoefficients=harmonicBasisCount(s,numberHarmonics)
numberCoefficients=2*numberHarmonics;
if mod(s,2)==0 && numberHarmonics==s/2
    numberCoefficients=numberCoefficients-1;
end
end

function text=harmonicSeasonalFormulaTemplate(s,numberHarmonics)
terms=cell(1,harmonicBasisCount(s,numberHarmonics));
index=1;
for harmonic=1:numberHarmonics
    phase=harmonicPhaseExpression(harmonic,s);
    terms{index}=sprintf('beta%d*cos(%s)',index,phase);
    index=index+1;
    if ~(mod(s,2)==0 && harmonic==s/2)
        terms{index}=sprintf('beta%d*sin(%s)',index,phase);
        index=index+1;
    end
end
if numel(terms)<=6
    text=strjoin(terms,' + ');
else
    text=sprintf('the Fourier sum for harmonics 1 through %d with period %g', ...
        numberHarmonics,s);
end
end

function text=harmonicSeasonalFormula(coefficients,s,numberHarmonics, ...
    degree,numberHarmonicCoefficients)
coefficients=coefficients(:);
terms={};
index=1;
for harmonic=1:numberHarmonics
    if index<=min(numel(coefficients),numberHarmonicCoefficients)
        phase=harmonicPhaseExpression(harmonic,s);
        basis=sprintf('cos(%s)',phase);
        terms{end+1}=numericCoefficientTerm(coefficients(index),basis); %#ok<AGROW>
        index=index+1;
    else
        index=index+1;
    end
    if ~(mod(s,2)==0 && harmonic==s/2)
        if index<=min(numel(coefficients),numberHarmonicCoefficients)
            phase=harmonicPhaseExpression(harmonic,s);
            basis=sprintf('sin(%s)',phase);
            terms{end+1}=numericCoefficientTerm(coefficients(index),basis); %#ok<AGROW>
            index=index+1;
        else
            index=index+1;
        end
    end
end
harmonicFormula=joinSignedTerms(terms,coefficients(1:min( ...
    numel(coefficients),numberHarmonicCoefficients)));
if isempty(harmonicFormula)
    harmonicFormula='0';
end
if degree>0
    amplitudeTerms={'1'};
    for j=1:degree
        coefficientIndex=numberHarmonicCoefficients+j;
        if coefficientIndex<=numel(coefficients)
            coefficientText=formatCoefficientValue(coefficients(coefficientIndex));
            if isreal(coefficients(coefficientIndex)) && ...
                    coefficients(coefficientIndex)<0
                signText=' - ';
                coefficientText=formatCoefficientValue( ...
                    abs(coefficients(coefficientIndex)));
            else
                signText=' + ';
            end
        else
            signText=' + ';
            coefficientText=sprintf('beta%d',coefficientIndex);
        end
        if j==1
            term=[coefficientText '*t'];
        else
            term=sprintf('%s*t^%d',coefficientText,j);
        end
        amplitudeTerms{end+1}=[signText term]; %#ok<AGROW>
    end
    amplitudeFormula=[amplitudeTerms{:}];
    text=sprintf('(%s) * (%s)',amplitudeFormula,harmonicFormula);
else
    text=harmonicFormula;
end
end

function text=harmonicCountDescription(numberHarmonics)
if numberHarmonics==1
    text='1 harmonic';
else
    text=sprintf('%d harmonics',numberHarmonics);
end
end

function text=harmonicPhaseExpression(harmonic,s)
if harmonic==1
    text=sprintf('2*pi*t/%g',s);
else
    text=sprintf('2*pi*%d*t/%g',harmonic,s);
end
end

function wrapped=wrapErrorMessage(message,maxWidth)
% Keep coefficient diagnostics readable in the MATLAB Command Window.
if nargin<2 || isempty(maxWidth)
    maxWidth=80;
end
paragraphs=regexp(message,'\n','split');
wrappedLines={};
for iparagraph=1:numel(paragraphs)
    paragraph=strtrim(paragraphs{iparagraph});
    if isempty(paragraph)
        wrappedLines{end+1}=''; %#ok<AGROW>
        continue
    end
    words=regexp(paragraph,'\s+','split');
    currentLine='';
    for iword=1:numel(words)
        word=words{iword};
        if isempty(currentLine)
            if length(word)<=maxWidth
                currentLine=word;
            else
                for istart=1:maxWidth:length(word)
                    chunkEnd=min(istart+maxWidth-1,length(word));
                    chunk=word(istart:chunkEnd);
                    if chunkEnd<length(word)
                        wrappedLines{end+1}=chunk; %#ok<AGROW>
                    else
                        currentLine=chunk;
                    end
                end
            end
        elseif length(currentLine)+1+length(word)<=maxWidth
            currentLine=[currentLine ' ' word]; %#ok<AGROW>
        else
            wrappedLines{end+1}=currentLine; %#ok<AGROW>
            currentLine='';
            if length(word)<=maxWidth
                currentLine=word;
            else
                for istart=1:maxWidth:length(word)
                    chunkEnd=min(istart+maxWidth-1,length(word));
                    chunk=word(istart:chunkEnd);
                    if chunkEnd<length(word)
                        wrappedLines{end+1}=chunk; %#ok<AGROW>
                    else
                        currentLine=chunk;
                    end
                end
            end
        end
    end
    if ~isempty(currentLine)
        wrappedLines{end+1}=currentLine; %#ok<AGROW>
    end
end
wrapped=strjoin(wrappedLines,sprintf('\n'));
end


function [Y,irregular,s2nr]=simulateARIMAX(T,nsim,ARcoeff,errorDef,signal)
ARterms=zeros(length(ARcoeff),nsim);
coefficients = [1 ARcoeff];  % ARIMA coefficient vector.
Y=zeros(T,nsim);
if max(size(errorDef))==1
    Z=randn(T,nsim);
    irregular =Z*errorDef;
    varNoise=errorDef^2;
else
    irregular=errorDef;
    varNoise=mean(var(irregular));
end
for t = 1:T
    data   = [signal(t)*ones(1,nsim); ARterms];
    Y(t,:) = coefficients*data +irregular(t,:);
    ARterms=[Y(t,:); ARterms(1:end-1,:)];
end
varSignal=mean(var(Y-irregular));
s2nr=varSignal/varNoise;
end



%FScategory:REG-Regression

