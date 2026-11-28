function trendSpec=resolveLTStsTrend(model)
%resolveLTStsTrend Resolve the polynomial or Hodrick-Prescott trend.
%   trendSpec=aux.resolveLTStsTrend(model) applies the trend syntax and
%   lambdaHP default used by LTSts to companion time-series functions.

if ~isstruct(model) || ~isscalar(model)
    error('FSDA:resolveLTStsTrend:WrongInput', ...
        'The model specification must be a scalar structure.')
end

if isfield(model,'trend')
    trendInput=model.trend;
else
    trendInput=1;
end

trendSpec=struct('input',trendInput,'isHP',false,'order',[], ...
    'lambda',[],'hasTrend',~isempty(trendInput));

if (ischar(trendInput) && isrow(trendInput)) || ...
        (isstring(trendInput) && isscalar(trendInput))
    if strcmpi(trendInput,'HP')
        trendSpec.isHP=true;
        trendSpec.hasTrend=true;
    else
        error('FSDA:resolveLTStsTrend:WrongInput', ...
            'Trend must be numeric from 0 to 3 or ''HP''.')
    end
elseif isempty(trendInput)
    trendSpec.order=[];
    return
elseif isnumeric(trendInput) && isscalar(trendInput) && ...
        isfinite(trendInput) && ismember(trendInput,0:3)
    trendSpec.order=double(trendInput);
    return
else
    error('FSDA:resolveLTStsTrend:WrongInput', ...
        'Trend must be numeric from 0 to 3 or ''HP''.')
end

if trendSpec.isHP
    if isfield(model,'s') && ~isempty(model.s)
        s=model.s;
    else
        s=12;
    end
    if ~(isnumeric(s) && isscalar(s) && isfinite(s) && s>0)
        error('FSDA:resolveLTStsTrend:WrongInput', ...
            'model.s must be a positive finite scalar.')
    end
    if isfield(model,'lambdaHP')
        lambdaHP=model.lambdaHP;
    else
        lambdaHP=[];
    end
    if isempty(lambdaHP)
        lambdaHP=1600*(s/4)^4;
    end
    if ~(isnumeric(lambdaHP) && isscalar(lambdaHP) && ...
            isfinite(lambdaHP) && lambdaHP>0)
        error('FSDA:resolveLTStsTrend:WrongInput', ...
            'model.lambdaHP must be a positive finite scalar or empty.')
    end
    trendSpec.lambda=lambdaHP;
end
end
