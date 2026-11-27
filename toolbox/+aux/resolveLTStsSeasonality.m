function spec = resolveLTStsSeasonality(model)
%resolveLTStsSeasonality Resolve legacy and nested seasonal model settings.
%   This private helper keeps the seasonal syntax and validation shared by
%   LTSts and the related time-series functions.

if ~isstruct(model) || ~isscalar(model)
    error('FSDA:LTSts:WrongInput','The model specification must be a scalar structure.')
end

if isfield(model,'seasonal')
    seasonal=model.seasonal;
else
    seasonal=1;
end
if isfield(model,'seasonalType')
    seasonalType=model.seasonalType;
else
    seasonalType='harmonic';
end
if isfield(model,'seasonalTimeOrder')
    seasonalTimeOrder=model.seasonalTimeOrder;
else
    seasonalTimeOrder=1;
end
if isfield(model,'seasonality')
    seasonalitySpec=model.seasonality;
else
    seasonalitySpec=[];
end

seasonalEvolution='polynomial';
seasonalPenaltyLambda=[];
seasonalPenaltyOrder=2;
seasonalityModern=~isempty(seasonalitySpec);

if seasonalityModern
    if ~isstruct(seasonalitySpec) || ~isscalar(seasonalitySpec)
        error('FSDA:LTSts:WrongInput', ...
            'model.seasonality must be an empty value or a scalar structure.')
    end
    allowedSeasonalityFields={'type','harmonics','evolution','degree', ...
        'lambda','differenceOrder'};
    suppliedFields=fieldnames(seasonalitySpec);
    badFields=setdiff(suppliedFields,allowedSeasonalityFields);
    if ~isempty(badFields)
        error('FSDA:LTSts:WrongInput', ...
            'Unknown model.seasonality field: %s.',badFields{1})
    end

    if isfield(seasonalitySpec,'type')
        seasonalType=seasonalitySpec.type;
    else
        seasonalType='harmonic';
    end
    if isstring(seasonalType) && isscalar(seasonalType)
        seasonalType=char(seasonalType);
    end
    if ~(ischar(seasonalType) && isrow(seasonalType) && ...
            any(strcmpi(seasonalType,{'harmonic','dummy','none'})))
        error('FSDA:LTSts:WrongInput', ...
            ['model.seasonality.type must be ''harmonic'', ''dummy'' ' ...
            'or ''none''.'])
    end

    if isfield(seasonalitySpec,'evolution')
        seasonalEvolution=seasonalitySpec.evolution;
    end
    if isstring(seasonalEvolution) && isscalar(seasonalEvolution)
        seasonalEvolution=char(seasonalEvolution);
    end
    if ~(ischar(seasonalEvolution) && isrow(seasonalEvolution) && ...
            any(strcmpi(seasonalEvolution,{'polynomial','penalized'})))
        error('FSDA:LTSts:WrongInput', ...
            ['model.seasonality.evolution must be ''polynomial'' ' ...
            'or ''penalized''.'])
    end
    seasonalEvolution=lower(seasonalEvolution);

    if strcmpi(seasonalType,'none')
        seasonal=0;
    elseif strcmpi(seasonalType,'harmonic')
        % If omitted, harmonics and polynomial degree inherit the legacy
        % model.seasonal value, which keeps default model structures useful.
        legacySeasonal=seasonal;
        legacyDegree=0;
        if isnumeric(legacySeasonal) && isscalar(legacySeasonal) && ...
                isfinite(legacySeasonal) && legacySeasonal>=100
            legacyDegree=floor(legacySeasonal/100);
            legacySeasonal=mod(legacySeasonal,100);
        end
        if isfield(seasonalitySpec,'harmonics')
            seasonal=seasonalitySpec.harmonics;
        else
            seasonal=legacySeasonal;
        end
        if ~(isnumeric(seasonal) && isscalar(seasonal) && ...
                isfinite(seasonal) && seasonal>=1 && seasonal==fix(seasonal))
            error('FSDA:LTSts:WrongInput', ...
                ['model.seasonality.harmonics must be a positive ' ...
                'integer for harmonic seasonality.'])
        end
        if strcmp(seasonalEvolution,'polynomial')
            if isfield(seasonalitySpec,'degree')
                seasonalTimeOrder=seasonalitySpec.degree;
            else
                seasonalTimeOrder=legacyDegree;
            end
            if ~(isnumeric(seasonalTimeOrder) && ...
                    isscalar(seasonalTimeOrder) && ...
                    isfinite(seasonalTimeOrder) && ...
                    ismember(seasonalTimeOrder,[0 1 2]))
                error('FSDA:LTSts:WrongInput', ...
                    'model.seasonality.degree must be 0, 1 or 2.')
            end
            % Reuse the existing harmonic/ALS implementation. Its legacy
            % encoding is G*100+B, where G is the degree and B the number
            % of harmonics.
            if seasonalTimeOrder>0
                seasonal=100*seasonalTimeOrder+seasonal;
            end
        end
    elseif strcmpi(seasonalType,'dummy')
        % The nested type itself activates dummy seasonality. Legacy
        % model.seasonal is not used as an on/off switch in this interface.
        seasonal=1;
        if strcmp(seasonalEvolution,'polynomial')
            if isfield(seasonalitySpec,'degree')
                seasonalTimeOrder=seasonalitySpec.degree;
            else
                seasonalTimeOrder=0;
            end
        end
    end

    if strcmp(seasonalEvolution,'penalized') && ...
            ~strcmpi(seasonalType,'none')
        if ~isfield(seasonalitySpec,'lambda')
            error('FSDA:LTSts:WrongInput', ...
                ['model.seasonality.lambda is required when ' ...
                'evolution=''penalized''.'])
        end
        seasonalPenaltyLambda=seasonalitySpec.lambda;
        if isfield(seasonalitySpec,'differenceOrder')
            seasonalPenaltyOrder=seasonalitySpec.differenceOrder;
        end
        if isfield(seasonalitySpec,'degree')
            error('FSDA:LTSts:WrongInput', ...
                ['Do not specify model.seasonality.degree when ' ...
                'evolution=''penalized''.'])
        end
        if ~(isnumeric(seasonalPenaltyLambda) && ...
                isscalar(seasonalPenaltyLambda) && ...
                isfinite(seasonalPenaltyLambda) && seasonalPenaltyLambda>0)
            error('FSDA:LTSts:WrongInput', ...
                'model.seasonality.lambda must be a positive finite scalar.')
        end
        if ~(isnumeric(seasonalPenaltyOrder) && ...
                isscalar(seasonalPenaltyOrder) && ...
                isfinite(seasonalPenaltyOrder) && ...
                ismember(seasonalPenaltyOrder,[1 2]))
            error('FSDA:LTSts:WrongInput', ...
                'model.seasonality.differenceOrder must be 1 or 2.')
        end
    elseif strcmp(seasonalEvolution,'polynomial') && ...
            (isfield(seasonalitySpec,'lambda') || ...
            isfield(seasonalitySpec,'differenceOrder'))
        error('FSDA:LTSts:WrongInput', ...
            ['Specify degree for polynomial evolution, or lambda and ' ...
            'differenceOrder for penalized evolution, but not both.'])
    end
end

if isstring(seasonalType) && isscalar(seasonalType)
    seasonalType=char(seasonalType);
end
if ~(ischar(seasonalType) && isrow(seasonalType) && ...
        any(strcmpi(seasonalType,{'harmonic','dummy','none'})))
    error('FSDA:LTSts:WrongInput', ...
        'The seasonal type must be ''harmonic'', ''dummy'' or ''none''.')
end
seasonalDummy=strcmpi(seasonalType,'dummy');
if strcmpi(seasonalType,'none')
    seasonal=0;
end
if strcmp(seasonalEvolution,'polynomial') && ...
        ~(isnumeric(seasonalTimeOrder) && isscalar(seasonalTimeOrder) && ...
        isfinite(seasonalTimeOrder) && ...
        ismember(seasonalTimeOrder,[0 1 2]))
    error('FSDA:LTSts:WrongInput', ...
        'The seasonal polynomial degree must be 0, 1 or 2.')
end
if strcmp(seasonalEvolution,'polynomial')
    seasonalTimeOrder=double(seasonalTimeOrder);
end

% Return both the canonical seasonal specification and the legacy numeric
% code used by the existing harmonic implementation.
spec=struct;
spec.type=lower(seasonalType);
spec.evolution=seasonalEvolution;
spec.isDummy=seasonalDummy;
spec.isModern=seasonalityModern;
spec.legacyCode=seasonal;
spec.timeOrder=seasonalTimeOrder;
spec.lambda=seasonalPenaltyLambda;
spec.differenceOrder=seasonalPenaltyOrder;
spec.enabled=false;
spec.harmonics=[];
spec.degree=[];

if isnumeric(seasonal) && isscalar(seasonal) && isfinite(seasonal)
    spec.enabled=~strcmpi(seasonalType,'none') && seasonal>0;
    if strcmpi(seasonalType,'harmonic')
        if seasonal>=100
            spec.harmonics=mod(seasonal,100);
            spec.degree=floor(seasonal/100);
        else
            spec.harmonics=seasonal;
            spec.degree=0;
        end
    elseif strcmpi(seasonalType,'dummy')
        if strcmp(seasonalEvolution,'polynomial')
            spec.degree=seasonalTimeOrder;
        end
    end
end

if strcmp(seasonalEvolution,'penalized')
    spec.degree=[];
end
end
